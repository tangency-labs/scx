// Written for solidcorex. Apache-2.0.
//! SolidCraft's STEP tests (PF3018 batch B20, SolidCraft at 3ca17ff6e4), restated over scx's
//! STEP reader and writer: files written here entity by entity (a cube on offset planes, a
//! mapped cube placed three times, seam-only balls, rings and voids, a spherical band, a
//! spindle-torus pin end, a torus as a revolved spline circle, two rings each a torus less a
//! disc, a face on a surface the reader does not know, knots past their multiplicity, periodic
//! spline tubes, spline edges a hair off their plane, a quadratic trim) read to their closed
//! forms; bodies made here, written and read back, keep their volumes, faces and placements;
//! SolidCraft's synthetic parts read to the generator's formula truth. Every file is written by
//! these tests or copied from SolidCraft's test data (tests/data/NOTICE).
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, Size, blend};
use scx_bodyq::{Running, iso_through, tight_body_box};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{Exchange, P21Error, parse};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, Child, Colour, Part, WriteError, WriteOptions, Written, write};
use scx_step::{
    BuildError, Built, Import, Note, ProvedTo, ReadOptions, SolidOrSheet, World, import,
};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_tess::{TessSpec, tessellate};

type V = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-12)
}

fn unit(a: V) -> V {
    let l = f64::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    [a[0] / l, a[1] / l, a[2] / l]
}

fn p3(a: V) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

/// A frame at `o` with normal `z` and first axis `x` (normalised here).
fn frame(o: V, z: V, x: V) -> Frame {
    let (z, x) = (unit(z), unit(x));
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: V) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The volume, area and centroid of `b` from the mass integrals.
fn measure(b: &Brep) -> (f64, f64, V) {
    let spec =
        MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
    let m = mass(
        b,
        &spec,
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let c = [
        m.first.x / m.volume,
        m.first.y / m.volume,
        m.first.z / m.volume,
    ];
    (m.volume, m.area, c)
}

fn vol(b: &Brep) -> f64 {
    measure(b).0
}

/// A full check finds nothing and the body is a solid.
#[track_caller]
fn sound(what: &str, b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// SolidCraft's `box_solid(lo, hi)`.
fn box_solid(lo: V, hi: V) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    run(|cx| scx_make::block(&at(lo), size, cx).unwrap().body)
}

/// A first axis across `axis`.
fn across(axis: V) -> V {
    if axis[0].abs() < 0.9 {
        [0.0, axis[2], -axis[1]]
    } else {
        [-axis[1], axis[0], 0.0]
    }
}

/// SolidCraft's `cylinder(base, axis, r, h)`.
fn cylinder(base: V, axis: V, r: f64, h: f64) -> Brep {
    run(|cx| {
        scx_make::cylinder(&frame(base, axis, across(axis)), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

/// SolidCraft's `sphere(centre, r)`.
fn sphere(c: V, r: f64) -> Brep {
    run(|cx| scx_make::sphere(&at(c), mm(r), cx).unwrap().body)
}

/// SolidCraft's `torus(centre, major, minor)` about Z.
fn torus(c: V, major: f64, minor: f64) -> Brep {
    run(|cx| {
        scx_make::torus(&at(c), mm(major), mm(minor), cx)
            .unwrap()
            .body
    })
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The points of an edge's curve at `n + 1` even steps of its interval.
fn edge_points(b: &Brep, e: EdgeId, n: usize) -> Vec<Point3> {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (0..=n)
            .map(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * k as f64 / n as f64;
                curve.point(t)
            })
            .collect(),
        EdgeShape::Collapsed => Vec::new(),
    }
}

/// The edges every one of whose sampled points passes `keep`.
fn edges_where(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .map(|e| e.id())
        .filter(|&e| {
            let pts = edge_points(b, e, 8);
            !pts.is_empty() && pts.iter().all(|p| keep(*p))
        })
        .collect()
}

/// The one edge through `q` (within 1e-9) whose middle lies there or which passes it at
/// one of 64 even steps: SolidCraft's pick by a point on the edge.
fn edge_at(b: &Brep, q: V) -> EdgeId {
    let q = p3(q);
    let found: Vec<EdgeId> = b
        .edges()
        .map(|e| e.id())
        .filter(|&e| {
            edge_points(b, e, 64)
                .iter()
                .any(|p| (*p - q).length() < 1e-9)
        })
        .collect();
    assert_eq!(found.len(), 1, "edges at {q:?}: {found:?}");
    found[0]
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    run(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// SolidCraft's `fillet(body, picks, r)`.
fn fillet(b: &Brep, picks: &[V], r: f64) -> Brep {
    let edges = picks.iter().map(|&q| edge_at(b, q)).collect();
    blended(b, edges, Size::Radius(mm(r)), Section::Circle)
}

/// `b` under the row-vector matrix `m` (SolidCraft's `transform_matrix`).
fn moved(b: &Brep, m: [[f64; 4]; 4]) -> Result<Brep, String> {
    let doc = Document::default();
    let map = Affine::try_from(m).map_err(|e| format!("{e:?}"))?;
    let mut d = b.edit();
    d.transform(&map, &doc).map_err(|e| format!("{e:?}"))?;
    d.finish(&doc)
        .map(|f| f.0)
        .map_err(|u| format!("{:?}", u.cause))
}

fn scaled(b: &Brep, x: f64, y: f64, z: f64) -> Result<Brep, String> {
    moved(
        b,
        [
            [x, 0.0, 0.0, 0.0],
            [0.0, y, 0.0, 0.0],
            [0.0, 0.0, z, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ],
    )
}

/// `bodies` written to STEP as one part.
fn written(bodies: &[(&str, &Brep)]) -> Result<Written, WriteError> {
    let bodies: Vec<Body<'_>> = bodies.iter().map(|(n, b)| Body::new(n, b)).collect();
    run(|cx| scx_step::write::write_bodies("part", &bodies, &WriteOptions::default(), cx))
}

fn step_text(b: &Brep) -> String {
    written(&[("body", b)]).unwrap().into_parts().0.text
}

fn exchange(text: &str) -> Exchange {
    match parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{}", e.one_line(), &text[..text.len().min(4000)]),
    }
}

fn import_with(text: &str, opts: &ReadOptions) -> Import {
    let ex = exchange(text);
    run(|cx| import(&ex, opts, cx)).unwrap()
}

fn import_text(text: &str) -> Import {
    import_with(text, &ReadOptions::default())
}

/// Nothing unbuilt and no finding on any body (SolidCraft's `warnings.is_empty()`).
#[track_caller]
fn clean(imp: &Import, what: &str) {
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    for b in &imp.built {
        assert!(
            b.findings.list.is_empty(),
            "{what}: {}: {:?}",
            b.name,
            b.findings.list
        );
    }
}

/// The one body of `imp`, a closed solid, clean.
#[track_caller]
fn the_solid<'a>(imp: &'a Import, what: &str) -> &'a Built {
    clean(imp, what);
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = &imp.built[0];
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    b
}

/// SolidCraft's `round_trip`: `b` written and read back as one clean solid of the same
/// volume and area, from no more faces than the body has.
#[track_caller]
fn round_trip(b: &Brep, what: &str) -> Brep {
    let imp = import_text(&step_text(b));
    let back = the_solid(&imp, what);
    assert!(back.faces.len() <= b.faces().count(), "{what}");
    let ((v0, a0, _), (v1, a1, _)) = (measure(b), measure(&back.body));
    assert!(rel(v1, v0) < 1e-7, "{what}: volume {v1} vs {v0}");
    assert!(rel(a1, a0) < 1e-7, "{what}: area {a1} vs {a0}");
    back.body.clone()
}

/// The closed one-body file `text`: volume and area against the closed forms.
#[track_caller]
fn closed_measures(text: &str, volume: f64, area: f64, what: &str) {
    let imp = import_text(text);
    let b = the_solid(&imp, what);
    sound(what, &b.body);
    let (v, a, _) = measure(&b.body);
    assert!(rel(v, volume) < 1e-6, "{what}: volume {v} vs {volume}");
    assert!(rel(a, area) < 1e-6, "{what}: area {a} vs {area}");
}

fn count(text: &str, entity: &str) -> usize {
    text.matches(entity).count()
}

// ---------------------------------------------------------------------------------------
// SolidCraft's hand-written files.

const HEAD: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
const TAIL: &str = "ENDSEC;\nEND-ISO-10303-21;\n";
const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";

/// SolidCraft's `context(id, unit)`: a context at `#id` stating 1e-6 of `unit` and radians.
fn context(id: u64, unit: &str) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''));\n#{}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{},'','');\n#{}={unit};\n#{}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n",
        id + 1,
        id + 2,
        id + 3,
        id + 1,
        id + 2,
        id + 2,
        id + 3
    )
}

/// SolidCraft's `cube_entities`: a hand-written unit cube brep (`#100`, `#101`), points
/// `#200`, vertices `#210`, lines `#300`, edges `#320`, directions and vectors `#340` to
/// `#363`, face `f` from `400 + 20 f` (its plane at `+10`, the face at `+11`).
fn cube_entities() -> String {
    let mut s = String::new();
    let pts = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    ];
    for (i, (x, y, z)) in pts.iter().enumerate() {
        s += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,{z}.));\n#{}=VERTEX_POINT('',#{});\n",
            200 + i,
            210 + i,
            200 + i
        );
    }
    let edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    for (k, (a, b)) in edges.iter().enumerate() {
        let (p, q) = (pts[*a], pts[*b]);
        let d = (q.0 - p.0, q.1 - p.1, q.2 - p.2);
        s += &format!(
            "#{}=DIRECTION('',({}.,{}.,{}.));\n#{}=VECTOR('',#{},1.);\n",
            340 + 2 * k,
            d.0,
            d.1,
            d.2,
            341 + 2 * k,
            340 + 2 * k
        );
        s += &format!(
            "#{}=LINE('',#{},#{});\n#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            300 + k,
            200 + a,
            341 + 2 * k,
            320 + k,
            210 + a,
            210 + b,
            300 + k
        );
    }
    type Face<'a> = (&'a [(usize, bool)], (i32, i32, i32), (i32, i32, i32));
    let faces: [Face<'_>; 6] = [
        (
            &[(3, false), (2, false), (1, false), (0, false)],
            (0, 0, 0),
            (0, 0, -1),
        ),
        (
            &[(4, true), (5, true), (6, true), (7, true)],
            (0, 0, 1),
            (0, 0, 1),
        ),
        (
            &[(0, true), (9, true), (4, false), (8, false)],
            (0, 0, 0),
            (0, -1, 0),
        ),
        (
            &[(1, true), (10, true), (5, false), (9, false)],
            (1, 0, 0),
            (1, 0, 0),
        ),
        (
            &[(2, true), (11, true), (6, false), (10, false)],
            (1, 1, 0),
            (0, 1, 0),
        ),
        (
            &[(3, true), (8, true), (7, false), (11, false)],
            (0, 1, 0),
            (-1, 0, 0),
        ),
    ];
    let mut face_ids = Vec::new();
    for (f, (lp, o, n)) in faces.iter().enumerate() {
        let base = 400 + f * 20;
        let mut oes = Vec::new();
        for (j, (e, fwd)) in lp.iter().enumerate() {
            s += &format!(
                "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                base + j,
                320 + e,
                if *fwd { ".T." } else { ".F." }
            );
            oes.push(format!("#{}", base + j));
        }
        s += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        s += &format!(
            "#{}=CARTESIAN_POINT('',({}.,{}.,{}.));\n#{}=DIRECTION('',({}.,{}.,{}.));\n",
            base + 7,
            o.0,
            o.1,
            o.2,
            base + 8,
            n.0,
            n.1,
            n.2
        );
        s += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
            base + 9,
            base + 7,
            base + 8,
            base + 10,
            base + 9
        );
        s += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            base + 11,
            base + 6,
            base + 10
        );
        face_ids.push(format!("#{}", base + 11));
    }
    s += &format!(
        "#100=CLOSED_SHELL('',({}));\n#101=MANIFOLD_SOLID_BREP('Cube',#100);\n",
        face_ids.join(",")
    );
    s
}

/// The cube of [`cube_entities`] in a millimetre representation, with `edit` applied to its
/// entities first.
fn cube_file(edit: impl Fn(String) -> String) -> String {
    let mut t = String::from(HEAD);
    t += &edit(cube_entities());
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n";
    t += &context(20, MM);
    t += TAIL;
    t
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::offset_surface_cube_import_is_closed_and_editable`: each
/// of the cube's planes moved half a file unit inward, then out again by two nested quarter
/// unit offsets, in centimetres: the unit cube, 1000 mm^3, closed with six faces; a 2 mm
/// hole through it takes `40 pi` more.
#[test]
fn offset_surface_cube_import_is_closed_and_editable() {
    let mut entities = cube_entities();
    let origins = [
        (0.0, 0.0, 0.5),
        (0.0, 0.0, 0.5),
        (0.0, 0.5, 0.0),
        (0.5, 0.0, 0.0),
        (1.0, 0.5, 0.0),
        (0.5, 1.0, 0.0),
    ];
    for (f, (x, y, z)) in origins.into_iter().enumerate() {
        let base = 400 + f * 20;
        let extra = 1000 + f * 10;
        let plane = format!("#{}=PLANE('',#{});", base + 10, base + 9);
        assert!(entities.contains(&plane));
        entities = entities.replace(
            &plane,
            &format!("#{}=OFFSET_SURFACE('',#{},0.25,.F.);", base + 10, extra + 3),
        );
        entities += &format!(
            "#{extra}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));\n#{}=AXIS2_PLACEMENT_3D('',#{extra},#{},$);\n#{}=PLANE('',#{});\n#{}=OFFSET_SURFACE('',#{},0.25,.F.);\n",
            extra + 1,
            base + 8,
            extra + 2,
            extra + 1,
            extra + 3,
            extra + 2
        );
    }
    entities += &context(10, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))");
    entities += "#9=ADVANCED_BREP_SHAPE_REPRESENTATION('Offsets',(#101),#10);\n";
    let imp = import_text(&format!("{HEAD}{entities}{TAIL}"));
    let b = the_solid(&imp, "offsets");
    assert_eq!(b.faces.len(), 6);
    sound("offsets", &b.body);
    assert!(rel(vol(&b.body), 1000.0) < 1e-9, "{}", vol(&b.body));
    let cut = op(
        &b.body,
        &cylinder([5.0, 5.0, -1.0], [0.0, 0.0, 1.0], 2.0, 12.0),
        BooleanOp::Subtract,
    );
    assert!(rel(vol(&cut), 1000.0 - 40.0 * PI) < 1e-9, "{}", vol(&cut));
}

/// SolidCraft's `mapped_cube_row(extra)`: the unit cube in its own representation (`#60`),
/// mapped into the part `row` (`#70`) at x = 0, 30, 60 and (`#5033`) 30 again.
fn mapped_cube_row(extra: &str) -> String {
    let mut mapped = String::new();
    for (i, x) in [0, 30, 60, 30].iter().enumerate() {
        let b = 5000 + i * 10;
        mapped += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,0.,0.));\n#{}=AXIS2_PLACEMENT_3D('',#{},$,$);\n",
            b,
            b + 1,
            b
        );
        mapped += &format!(
            "#{}=REPRESENTATION_MAP(#4000,#60);\n#{}=MAPPED_ITEM('',#{},#{});\n",
            b + 2,
            b + 3,
            b + 2,
            b + 1
        );
    }
    format!(
        "{HEAD}{}#4001=CARTESIAN_POINT('',(0.,0.,0.));\n#4000=AXIS2_PLACEMENT_3D('',#4001,$,$);\n#60=SHAPE_REPRESENTATION('cube',(#101,#4000),$);\n{mapped}#70=SHAPE_REPRESENTATION('row',(#5003,#5013,#5023,#5033,#4000),$);\n#80=PRODUCT_CONTEXT('',#81,'mechanical');\n#81=APPLICATION_CONTEXT('x');\n#82=PRODUCT_DEFINITION_CONTEXT('part definition',#81,'design');\n#83=PRODUCT('row','row','',(#80));\n#84=PRODUCT_DEFINITION_FORMATION('','',#83);\n#85=PRODUCT_DEFINITION('design','',#84,#82);\n#86=PRODUCT_DEFINITION_SHAPE('','',#85);\n#87=SHAPE_DEFINITION_REPRESENTATION(#86,#70);\n{extra}{TAIL}",
        cube_entities()
    )
}

/// The second product of SolidCraft's `MAPPED_CUBE_PRODUCT`: it owns the mapped shape.
const MAPPED_CUBE_PRODUCT: &str = "#91=PRODUCT('cube','cube','',(#80));\n#92=PRODUCT_DEFINITION_FORMATION('','',#91);\n#93=PRODUCT_DEFINITION('design','',#92,#82);\n#94=PRODUCT_DEFINITION_SHAPE('','',#93);\n#95=SHAPE_DEFINITION_REPRESENTATION(#94,#60);\n";

/// The cube read from `text` (no units: millimetres assumed): built once, and the distinct
/// translations of its placements, each a pure move along x. Returns the placements' count.
fn mapped_cube_xs(text: &str) -> (Import, Vec<f64>, usize) {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(text, &opts);
    let b = the_solid(&imp, "mapped cube");
    assert!(rel(vol(&b.body), 1.0) < 1e-12);
    let placed: Vec<_> = imp.read.products.placements_of(b.entity).collect();
    let mut xs: Vec<f64> = placed
        .iter()
        .map(|p| match &p.world {
            World::Placed(a) => {
                let t = a.translation_part();
                assert!(t.y.abs() < 1e-12 && t.z.abs() < 1e-12, "{t:?}");
                assert!(
                    (a.apply(Point3::new(1.0, 1.0, 1.0)) - Point3::new(t.x + 1.0, 1.0, 1.0))
                        .length()
                        < 1e-12
                );
                t.x
            }
            World::Unplaced(u) => panic!("unplaced: {u:?}"),
        })
        .collect();
    xs.sort_by(f64::total_cmp);
    xs.dedup();
    let n = placed.len();
    (imp, xs, n)
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::one_solid_mapped_several_times_in_a_part_comes_in_at_each_placement`:
/// the cube mapped at x = 0, 30, 60 (and 30 twice) is built once and placed at each.
#[test]
fn one_solid_mapped_several_times_in_a_part_comes_in_at_each_placement() {
    let (_, xs, n) = mapped_cube_xs(&mapped_cube_row(""));
    assert_eq!(xs, [0.0, 30.0, 60.0]);
    // The file maps it four times; the fourth repeats the second's placement.
    assert_eq!(n, 4);
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::mapped_template_product_adds_no_standalone_cube`: a second
/// product owning the mapped shape is the template of the copies, not a cube of its own: the
/// placements stay at x = 0, 30 and 60, and the one root is `row`.
#[test]
fn mapped_template_product_adds_no_standalone_cube() {
    let (imp, xs, n) = mapped_cube_xs(&mapped_cube_row(MAPPED_CUBE_PRODUCT));
    assert_eq!(xs, [0.0, 30.0, 60.0]);
    let tree = &imp.read.products;
    let roots: Vec<&str> = tree
        .instances
        .iter()
        .filter(|i| i.parent.is_none())
        .map(|i| tree.parts[i.part].name.as_str())
        .collect();
    assert_eq!((roots, n), (vec!["row"], 4), "{tree:#?}");
}

/// SolidCraft's `seam_sphere_step`: one spherical face bounded by one meridian edge used both
/// ways, from the north pole to `end_angle` from it.
fn seam_sphere_step(
    center: V,
    radius: f64,
    axis: V,
    reference: V,
    azimuth: f64,
    reverse_edge: bool,
    end_angle: f64,
) -> String {
    let cross = |a: V, b: V| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let comb = |a: V, s: f64, b: V, t: f64| {
        [
            a[0] * s + b[0] * t,
            a[1] * s + b[1] * t,
            a[2] * s + b[2] * t,
        ]
    };
    let seam = comb(
        reference,
        fmath::cos(azimuth),
        cross(axis, reference),
        fmath::sin(azimuth),
    );
    let dir = comb(axis, fmath::cos(end_angle), seam, fmath::sin(end_angle));
    let end = comb(center, 1.0, dir, radius);
    let north = comb(center, 1.0, axis, radius);
    let circle_axis = cross(axis, seam);
    let point = |p: V| format!("({:.16},{:.16},{:.16})", p[0], p[1], p[2]);
    let (start, finish, sense, first, second) = if reverse_edge {
        (9, 7, "F", 15, 14)
    } else {
        (7, 9, "T", 14, 15)
    };
    format!(
        "{HEAD}#1=CARTESIAN_POINT('',{});\n#2=DIRECTION('',{});\n#3=DIRECTION('',{});\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#5=SPHERICAL_SURFACE('',#4,{radius:.16});\n#6=CARTESIAN_POINT('',{});\n#7=VERTEX_POINT('',#6);\n#8=CARTESIAN_POINT('',{});\n#9=VERTEX_POINT('',#8);\n#10=DIRECTION('',{});\n#11=AXIS2_PLACEMENT_3D('',#1,#10,#12);\n#12=DIRECTION('',{});\n#13=CIRCLE('',#11,{radius:.16});\n#16=EDGE_CURVE('',#{start},#{finish},#13,.{sense}.);\n#14=ORIENTED_EDGE('',*,*,#16,.T.);\n#15=ORIENTED_EDGE('',*,*,#16,.F.);\n#17=EDGE_LOOP('',(#{first},#{second}));\n#18=FACE_OUTER_BOUND('',#17,.T.);\n#19=ADVANCED_FACE('',(#18),#5,.T.);\n#20=CLOSED_SHELL('',(#19));\n#21=MANIFOLD_SOLID_BREP('Ball',#20);\n#22=SHAPE_REPRESENTATION('',(#21),$);\n{TAIL}",
        point(center),
        point(axis),
        point(reference),
        point(north),
        point(end),
        point(circle_axis),
        point(seam),
    )
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::seam_only_sphere_void_is_turned_inside_out`: a 5 mm ball
/// with a 2 mm ball-shaped void, the void's shell (faces out of it) used through an
/// `ORIENTED_CLOSED_SHELL` `.F.`: the ball less the void, `4/3 pi (125 - 8)`, area
/// `4 pi (25 + 4)`.
#[test]
fn seam_only_sphere_void_is_turned_inside_out() {
    let renumber = |text: &str, by: u64| {
        let mut out = String::new();
        let mut chars = text.chars().peekable();
        while let Some(c) = chars.next() {
            out.push(c);
            if c == '#' {
                let mut n = String::new();
                while let Some(d) = chars.next_if(char::is_ascii_digit) {
                    n.push(d);
                }
                out += &(n.parse::<u64>().unwrap() + by).to_string();
            }
        }
        out
    };
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let inner = seam_sphere_step([0.0; 3], 2.0, z, x, 0.0, false, PI);
    let inner = &inner[inner.find("#1=").unwrap()..inner.find("#21=").unwrap()];
    let outer = seam_sphere_step([0.0; 3], 5.0, z, x, 1.0, false, PI);
    let brep = "#21=MANIFOLD_SOLID_BREP('Ball',#20);\n";
    assert!(outer.contains(brep));
    let void = format!(
        "{}#200=ORIENTED_CLOSED_SHELL('',*,#120,.F.);\n#21=BREP_WITH_VOIDS('Hollow',#20,(#200));\n",
        renumber(inner, 100)
    );
    let text = outer.replacen(brep, &void, 1);
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(&text, &opts);
    let b = the_solid(&imp, "hollow ball");
    sound("hollow ball", &b.body);
    let (v, a, _) = measure(&b.body);
    let want = 4.0 / 3.0 * PI * (125.0 - 8.0);
    assert!(rel(v, want) < 1e-9, "volume {v} vs {want}");
    let area = 4.0 * PI * (25.0 + 4.0);
    assert!(rel(a, area) < 1e-9, "area {a} vs {area}");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::spherical_band_with_a_placement_pole_on_its_inner_rim_stays_closed`:
/// a radius-5 ball sliced at z = 3 and z = 4, its sphere's placement putting the south
/// parameter pole on the upper rim: a closed slice of three faces, `38 pi / 3` (the zone
/// `pi (25 h - (4^3 - 3^3) / 3)`, h = 1) and area `2 pi 5 + 16 pi + 9 pi = 35 pi`.
#[test]
fn spherical_band_with_a_placement_pole_on_its_inner_rim_stays_closed() {
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(-0.6,0.,-0.8));
#3=DIRECTION('',(0.,-1.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=SPHERICAL_SURFACE('',#4,5.);
#6=DIRECTION('',(0.,0.,1.));
#7=DIRECTION('',(1.,0.,0.));
#8=CARTESIAN_POINT('',(0.,0.,3.));
#9=CARTESIAN_POINT('',(0.,0.,4.));
#10=AXIS2_PLACEMENT_3D('',#8,#6,#7);
#11=AXIS2_PLACEMENT_3D('',#9,#6,#7);
#12=CIRCLE('',#10,4.);
#13=CIRCLE('',#11,3.);
#14=CARTESIAN_POINT('',(0.,4.,3.));
#15=CARTESIAN_POINT('',(0.,-4.,3.));
#16=CARTESIAN_POINT('',(3.,0.,4.));
#17=CARTESIAN_POINT('',(-3.,0.,4.));
#18=VERTEX_POINT('',#14);
#19=VERTEX_POINT('',#15);
#20=VERTEX_POINT('',#16);
#21=VERTEX_POINT('',#17);
#22=EDGE_CURVE('',#18,#19,#12,.T.);
#23=EDGE_CURVE('',#19,#18,#12,.T.);
#24=EDGE_CURVE('',#20,#21,#13,.T.);
#25=EDGE_CURVE('',#21,#20,#13,.T.);
#26=ORIENTED_EDGE('',*,*,#22,.T.);
#27=ORIENTED_EDGE('',*,*,#23,.T.);
#28=ORIENTED_EDGE('',*,*,#24,.F.);
#29=ORIENTED_EDGE('',*,*,#25,.F.);
#30=EDGE_LOOP('',(#26,#27));
#31=EDGE_LOOP('',(#29,#28));
#32=FACE_OUTER_BOUND('',#30,.T.);
#33=FACE_BOUND('',#31,.T.);
#34=ADVANCED_FACE('',(#32,#33),#5,.T.);
#35=FACE_OUTER_BOUND('',#30,.F.);
#36=FACE_OUTER_BOUND('',#31,.F.);
#37=PLANE('',#10);
#38=PLANE('',#11);
#39=ADVANCED_FACE('',(#35),#37,.F.);
#40=ADVANCED_FACE('',(#36),#38,.T.);
#41=CLOSED_SHELL('',(#34,#39,#40));
#42=MANIFOLD_SOLID_BREP('Spherical slice',#41);
#43=SHAPE_REPRESENTATION('',(#42),$);
{TAIL}"
    );
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(&text, &opts);
    let b = the_solid(&imp, "band");
    assert_eq!(b.faces.len(), 3);
    sound("band", &b.body);
    let (v, a, _) = measure(&b.body);
    assert!(rel(v, 38.0 * PI / 3.0) < 1e-9, "{v}");
    assert!(rel(a, 35.0 * PI) < 1e-9, "{a}");
}

/// Row PF3779 (step-review-1): a closed cylinder (r 5, h 10) whose side face is bounded by its
/// two rim circles, each a loop of its own, and its seam written as a third loop, the seam
/// line out and back, touching both rims' vertices. The seam loop is the face's seam: one
/// closed solid, `250 pi`, area `2 pi 5 10 + 2 pi 25`. The pin builds the same (785.398).
#[test]
fn cylinder_seam_written_as_its_own_loop_is_the_seam() {
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,5.);
#6=CARTESIAN_POINT('',(0.,0.,10.));
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#8=CIRCLE('',#4,5.);
#9=CIRCLE('',#7,5.);
#10=CARTESIAN_POINT('',(5.,0.,0.));
#11=CARTESIAN_POINT('',(5.,0.,10.));
#12=VERTEX_POINT('',#10);
#13=VERTEX_POINT('',#11);
#14=VECTOR('',#2,1.);
#15=LINE('',#10,#14);
#16=EDGE_CURVE('',#12,#12,#8,.T.);
#17=EDGE_CURVE('',#13,#13,#9,.T.);
#18=EDGE_CURVE('',#12,#13,#15,.T.);
#19=ORIENTED_EDGE('',*,*,#16,.T.);
#20=ORIENTED_EDGE('',*,*,#17,.F.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#18,.F.);
#23=EDGE_LOOP('',(#19));
#24=EDGE_LOOP('',(#20));
#25=EDGE_LOOP('',(#21,#22));
#26=FACE_BOUND('',#23,.T.);
#27=FACE_BOUND('',#24,.T.);
#28=FACE_BOUND('',#25,.T.);
#29=ADVANCED_FACE('',(#26,#27,#28),#5,.T.);
#30=PLANE('',#4);
#31=PLANE('',#7);
#32=ORIENTED_EDGE('',*,*,#16,.F.);
#33=ORIENTED_EDGE('',*,*,#17,.T.);
#34=EDGE_LOOP('',(#32));
#35=EDGE_LOOP('',(#33));
#36=FACE_OUTER_BOUND('',#34,.T.);
#37=FACE_OUTER_BOUND('',#35,.T.);
#38=ADVANCED_FACE('',(#36),#30,.F.);
#39=ADVANCED_FACE('',(#37),#31,.T.);
#40=CLOSED_SHELL('',(#29,#38,#39));
#41=MANIFOLD_SOLID_BREP('Can',#40);
#42=SHAPE_REPRESENTATION('',(#41),$);
{TAIL}"
    );
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(&text, &opts);
    let b = the_solid(&imp, "can");
    sound("can", &b.body);
    let (v, a, _) = measure(&b.body);
    assert!(rel(v, 250.0 * PI) < 1e-9, "{v}");
    assert!(rel(a, 150.0 * PI) < 1e-9, "{a}");
}

/// Row PF3779 (step-review-1), docs/12 `sphere-seam-loop-read-as-slit`: a ball of radius 5 less
/// the cap past x = 3 (height 2), its sphere face bounded by the cap's circle and by a
/// meridian from pole to pole on the far side, written out and back as a loop of its own. That loop touches no other loop, so it stays a slit the seam pass completes: the
/// ball's side, `4/3 pi 125 - pi 4 (15 - 2) / 3 = 448 pi / 3`, area `2 pi 5 8 + 16 pi`. The pin
/// drops the loop and keeps the cap's side (`52 pi / 3`).
#[test]
fn sphere_with_a_cap_hole_and_a_pole_to_pole_seam_loop_keeps_the_ball_side() {
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=SPHERICAL_SURFACE('',#4,5.);
#6=DIRECTION('',(0.,1.,0.));
#7=AXIS2_PLACEMENT_3D('',#1,#6,#3);
#8=CIRCLE('',#7,5.);
#9=CARTESIAN_POINT('',(3.,0.,0.));
#10=AXIS2_PLACEMENT_3D('',#9,#3,#6);
#11=CIRCLE('',#10,4.);
#12=CARTESIAN_POINT('',(0.,0.,5.));
#13=CARTESIAN_POINT('',(0.,0.,-5.));
#14=CARTESIAN_POINT('',(3.,4.,0.));
#15=VERTEX_POINT('',#12);
#16=VERTEX_POINT('',#13);
#17=VERTEX_POINT('',#14);
#18=EDGE_CURVE('',#16,#15,#8,.T.);
#19=EDGE_CURVE('',#17,#17,#11,.T.);
#20=ORIENTED_EDGE('',*,*,#18,.T.);
#21=ORIENTED_EDGE('',*,*,#18,.F.);
#22=ORIENTED_EDGE('',*,*,#19,.F.);
#23=EDGE_LOOP('',(#20,#21));
#24=EDGE_LOOP('',(#22));
#25=FACE_BOUND('',#23,.T.);
#26=FACE_BOUND('',#24,.T.);
#27=ADVANCED_FACE('',(#25,#26),#5,.T.);
#28=PLANE('',#10);
#29=ORIENTED_EDGE('',*,*,#19,.T.);
#30=EDGE_LOOP('',(#29));
#31=FACE_OUTER_BOUND('',#30,.T.);
#32=ADVANCED_FACE('',(#31),#28,.T.);
#33=CLOSED_SHELL('',(#27,#32));
#34=MANIFOLD_SOLID_BREP('Ball',#33);
#35=SHAPE_REPRESENTATION('',(#34),$);
{TAIL}"
    );
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(&text, &opts);
    let b = the_solid(&imp, "ball");
    sound("ball", &b.body);
    let (v, a, _) = measure(&b.body);
    assert!(rel(v, 448.0 * PI / 3.0) < 1e-9, "{v}");
    assert!(rel(a, 96.0 * PI) < 1e-9, "{a}");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::seam_only_torus_imports_as_a_whole_ring`: one toroidal
/// face (R 10, r 3) bounded by its tube circle and its outer circle, each used out and back
/// (in either order), or by the tube's circle cut short at 2.5 rad used out and back (a slit):
/// the whole ring, `2 pi^2 R r^2`, area `4 pi^2 R r`.
#[test]
fn seam_only_torus_imports_as_a_whole_ring() {
    let (major, minor) = (10.0_f64, 3.0_f64);
    let outer = major + minor;
    let (end_x, end_z) = (major + minor * fmath::cos(2.5), minor * fmath::sin(2.5));
    let tube = format!(
        "#14=CARTESIAN_POINT('',({major:.16},0.,0.));\n#15=DIRECTION('',(0.,-1.,0.));\n#16=AXIS2_PLACEMENT_3D('',#14,#15,#3);\n#17=CIRCLE('',#16,{minor:.16});\n"
    );
    let ring = format!("#18=CIRCLE('',#4,{outer:.16});\n#19=EDGE_CURVE('',#11,#11,#18,.T.);\n");
    let cases = [
        (
            "tube then ring",
            format!(
                "{tube}#20=EDGE_CURVE('',#11,#11,#17,.T.);\n{ring}#30=EDGE_LOOP('',(#21,#22,#23,#24));\n"
            ),
        ),
        (
            "ring then tube",
            format!(
                "{tube}#20=EDGE_CURVE('',#11,#11,#17,.T.);\n{ring}#30=EDGE_LOOP('',(#22,#21,#24,#23));\n"
            ),
        ),
        (
            "a slit along the tube",
            format!(
                "#12=CARTESIAN_POINT('',({end_x:.16},0.,{end_z:.16}));\n#13=VERTEX_POINT('',#12);\n{tube}#20=EDGE_CURVE('',#11,#13,#17,.T.);\n#30=EDGE_LOOP('',(#21,#23));\n"
            ),
        ),
    ];
    for (what, edges) in cases {
        let mut t = String::from(HEAD);
        t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";
        t += &format!(
            "#5=TOROIDAL_SURFACE('',#4,{major:.16},{minor:.16});\n#10=CARTESIAN_POINT('',({outer:.16},0.,0.));\n#11=VERTEX_POINT('',#10);\n"
        );
        t += &edges;
        t += "#21=ORIENTED_EDGE('',*,*,#20,.T.);\n#22=ORIENTED_EDGE('',*,*,#19,.T.);\n#23=ORIENTED_EDGE('',*,*,#20,.F.);\n#24=ORIENTED_EDGE('',*,*,#19,.F.);\n";
        t += "#31=FACE_OUTER_BOUND('',#30,.T.);\n#32=ADVANCED_FACE('',(#31),#5,.T.);\n#33=CLOSED_SHELL('',(#32));\n#34=MANIFOLD_SOLID_BREP('Ring',#33);\n";
        t += "#35=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#34),#70);\n";
        t += &context(70, MM);
        t += TAIL;
        closed_measures(
            &t,
            2.0 * PI * PI * major * minor * minor,
            4.0 * PI * PI * major * minor,
            what,
        );
    }
}

/// SolidCraft's `two_rings_step(lens)`: tori A (R 20) at the origin and B (R 30) at x = 52,
/// both r 5, joined: one face on each bounded by the two Hermite-cubic halves of the curve
/// where they meet (24 Bezier pieces each), each loop round the disc of its torus inside the
/// other (`lens` false: the rest of each torus; true: the discs, the overlap itself).
fn two_rings_step(lens: bool) -> String {
    let (ra, rb, r, cb) = (20.0_f64, 30.0_f64, 5.0_f64, 52.0_f64);
    let on_a = |u: f64, v: f64| {
        [
            (ra + r * fmath::cos(v)) * fmath::cos(u),
            (ra + r * fmath::cos(v)) * fmath::sin(u),
            r * fmath::sin(v),
        ]
    };
    let in_b = |p: V| fmath::powi(fmath::hypot(p[0] - cb, p[1]) - rb, 2) + p[2] * p[2] - r * r;
    let v0 = fmath::acos((cb - ra - rb) / (2.0 * r));
    let longitude = |v: f64| {
        let (mut lo, mut hi) = (0.0_f64, FRAC_PI_2);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if in_b(on_a(mid, v)) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let curve = |t: f64| {
        let u = if fmath::cos(t).abs() < 1e-12 {
            0.0
        } else if fmath::cos(t) > 0.0 {
            longitude(v0 * fmath::sin(t))
        } else {
            -longitude(v0 * fmath::sin(t))
        };
        on_a(u, v0 * fmath::sin(t))
    };
    let slope = |t: f64| {
        let h = 1e-4;
        let (p, q) = (curve(t - h), curve(t + h));
        [
            (q[0] - p[0]) / (2.0 * h),
            (q[1] - p[1]) / (2.0 * h),
            (q[2] - p[2]) / (2.0 * h),
        ]
    };
    let mut lines: Vec<String> = Vec::new();
    fn add(lines: &mut Vec<String>, body: String) -> usize {
        lines.push(format!("#{}={body};\n", lines.len() + 1));
        lines.len()
    }
    fn point(lines: &mut Vec<String>, p: V) -> usize {
        add(
            lines,
            format!(
                "CARTESIAN_POINT('',({:.16},{:.16},{:.16}))",
                p[0], p[1], p[2]
            ),
        )
    }
    fn direction(lines: &mut Vec<String>, d: V) -> usize {
        add(
            lines,
            format!("DIRECTION('',({:.1},{:.1},{:.1}))", d[0], d[1], d[2]),
        )
    }
    let pieces: usize = 24;
    let edge = |lines: &mut Vec<String>, t0: f64| {
        let step = PI / pieces as f64;
        let mut ids = Vec::new();
        for i in 0..pieces {
            let (ta, tb) = (t0 + step * i as f64, t0 + step * (i + 1) as f64);
            let (pa, pb, da, db) = (curve(ta), curve(tb), slope(ta), slope(tb));
            let third = step / 3.0;
            let four = [
                pa,
                [
                    pa[0] + da[0] * third,
                    pa[1] + da[1] * third,
                    pa[2] + da[2] * third,
                ],
                [
                    pb[0] - db[0] * third,
                    pb[1] - db[1] * third,
                    pb[2] - db[2] * third,
                ],
                pb,
            ];
            for (k, q) in four.into_iter().enumerate() {
                if i > 0 && k == 0 {
                    continue;
                }
                ids.push(point(lines, q));
            }
        }
        let mut multiplicities = vec!["4".to_string()];
        multiplicities.extend((1..pieces).map(|_| "3".to_string()));
        multiplicities.push("4".to_string());
        let knots: Vec<String> = (0..=pieces).map(|k| format!("{k}.0")).collect();
        let refs: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
        let spline = add(
            lines,
            format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
                refs.join(","),
                multiplicities.join(","),
                knots.join(",")
            ),
        );
        (spline, curve(t0), curve(t0 + PI))
    };
    let (c1, bottom, top) = edge(&mut lines, -FRAC_PI_2);
    let (c2, _, _) = edge(&mut lines, FRAC_PI_2);
    let vb = point(&mut lines, bottom);
    let vb = add(&mut lines, format!("VERTEX_POINT('',#{vb})"));
    let vt = point(&mut lines, top);
    let vt = add(&mut lines, format!("VERTEX_POINT('',#{vt})"));
    let e1 = add(&mut lines, format!("EDGE_CURVE('',#{vb},#{vt},#{c1},.T.)"));
    let e2 = add(&mut lines, format!("EDGE_CURVE('',#{vt},#{vb},#{c2},.T.)"));
    let torus = |lines: &mut Vec<String>, centre: V, major: f64| {
        let (c, z, x) = (
            point(lines, centre),
            direction(lines, [0.0, 0.0, 1.0]),
            direction(lines, [1.0, 0.0, 0.0]),
        );
        let frame = add(lines, format!("AXIS2_PLACEMENT_3D('',#{c},#{z},#{x})"));
        add(
            lines,
            format!("TOROIDAL_SURFACE('',#{frame},{major:.1},{r:.1})"),
        )
    };
    let (ta, tb) = (
        torus(&mut lines, [0.0, 0.0, 0.0], ra),
        torus(&mut lines, [cb, 0.0, 0.0], rb),
    );
    let (a_uses, b_uses) = if lens {
        ([(e1, 'T'), (e2, 'T')], [(e2, 'F'), (e1, 'F')])
    } else {
        ([(e1, 'F'), (e2, 'F')], [(e2, 'T'), (e1, 'T')])
    };
    let face = |lines: &mut Vec<String>, uses: [(usize, char); 2], surface: usize| {
        let oriented: Vec<String> = uses
            .iter()
            .map(|&(e, s)| {
                format!(
                    "#{}",
                    add(lines, format!("ORIENTED_EDGE('',*,*,#{e},.{s}.)"))
                )
            })
            .collect();
        let lp = add(lines, format!("EDGE_LOOP('',({}))", oriented.join(",")));
        let bound = add(lines, format!("FACE_BOUND('',#{lp},.T.)"));
        add(
            lines,
            format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"),
        )
    };
    let (fa, fb) = (face(&mut lines, a_uses, ta), face(&mut lines, b_uses, tb));
    let shell = add(&mut lines, format!("CLOSED_SHELL('',(#{fa},#{fb}))"));
    let solid = add(&mut lines, format!("MANIFOLD_SOLID_BREP('rings',#{shell})"));
    let ctx = lines.len() as u64 + 2;
    add(
        &mut lines,
        format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{ctx})"),
    );
    let mut t = String::from(HEAD);
    t += &lines.concat();
    t += &context(ctx, MM);
    t += TAIL;
    t
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::two_rings_written_as_a_torus_less_a_disc_each_import_whole`
/// (#20550): the two rings joined, two faces each with one loop and no seam, read whole; the
/// same faces with the loops the other way are the overlap. Truth: the join and the overlap
/// add up to both whole tori, `2 pi^2 r^2 (R1 + R2) = 2500 pi^2` and area
/// `4 pi^2 r (R1 + R2) = 1000 pi^2` (inclusion and exclusion), and the overlap is the one the
/// boolean of the two made tori gives (SolidCraft's integration: 1051.39224, 635.62684).
#[test]
fn two_rings_written_as_a_torus_less_a_disc_each_import_whole() {
    let mut got = Vec::new();
    for (what, lens) in [("the rings joined", false), ("their overlap", true)] {
        let imp = import_text(&two_rings_step(lens));
        let b = the_solid(&imp, what);
        assert_eq!(b.faces.len(), 2, "{what}");
        assert_eq!(b.body.faces().count(), 2, "{what}");
        if !lens {
            // The overlap's full check is two_rings_overlap_passes_the_full_check.
            sound(what, &b.body);
        }
        got.push(measure(&b.body));
    }
    // The file's edges are 24 Hermite pieces up to about 3e-5 off the tori (the check's
    // bracket): the faces' areas are the file's to that gap times the edges' 200 mm, 1e-5
    // relative; the volumes, a sliver of the gap squared, are tighter.
    let (joined, lens) = (got[0], got[1]);
    assert!(
        rel(joined.0 + lens.0, 2500.0 * PI * PI) < 1e-8,
        "{} + {}",
        joined.0,
        lens.0
    );
    assert!(
        rel(joined.1 + lens.1, 1000.0 * PI * PI) < 1e-6,
        "{} + {}",
        joined.1,
        lens.1
    );
    let both = op(
        &torus([0.0; 3], 20.0, 5.0),
        &torus([52.0, 0.0, 0.0], 30.0, 5.0),
        BooleanOp::Intersect,
    );
    let (v, a, _) = measure(&both);
    // SolidCraft's integration: the volume to its 12 digits, the area to 1e-7 (the boolean's
    // 635.6268478 against its 635.6268412).
    assert!(
        rel(v, 1_051.392_239_630) < 1e-9 && rel(a, 635.626_841_190) < 1e-7,
        "{v} {a}"
    );
    assert!(rel(lens.0, v) < 1e-8, "{} vs {v}", lens.0);
    assert!(rel(lens.1, a) < 1e-5, "{} vs {a}", lens.1);
}

/// The overlap of [`two_rings_written_as_a_torus_less_a_disc_each_import_whole`], as read, is
/// a sound solid: its two faces meet only along their edge.
#[test]
#[ignore = "PF3211: the Full check runs 204 s and leaves FacesCross undecided (Exhausted)"]
fn two_rings_overlap_passes_the_full_check() {
    let imp = import_text(&two_rings_step(true));
    sound("their overlap", &the_solid(&imp, "their overlap").body);
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::surface_of_revolution_sense_follows_iso`: a cylinder whose
/// side is a `SURFACE_OF_REVOLUTION` of a line, `.T.`: `250 pi` outward; the same face `.F.` is
/// inside out, so it is not read as that solid. (SolidCraft's `step_orientation_errors` lint and
/// its schema-4 reread are its own.)
#[test]
fn surface_of_revolution_sense_follows_iso() {
    let mut t = String::from(HEAD);
    t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS1_PLACEMENT('',#1,#2);\n";
    t += "#5=CARTESIAN_POINT('',(5.,0.,0.));\n#6=VECTOR('',#2,1.);\n#7=LINE('',#5,#6);\n#8=SURFACE_OF_REVOLUTION('',#7,#4);\n";
    t += "#10=CARTESIAN_POINT('',(5.,0.,10.));\n#11=VERTEX_POINT('',#5);\n#12=VERTEX_POINT('',#10);\n";
    t += "#13=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#14=CIRCLE('',#13,5.);\n#15=CARTESIAN_POINT('',(0.,0.,10.));\n#16=AXIS2_PLACEMENT_3D('',#15,#2,#3);\n#17=CIRCLE('',#16,5.);\n";
    t += "#20=EDGE_CURVE('',#11,#11,#14,.T.);\n#21=EDGE_CURVE('',#12,#12,#17,.T.);\n#22=EDGE_CURVE('',#11,#12,#7,.T.);\n";
    t += "#30=ORIENTED_EDGE('',*,*,#20,.T.);\n#31=ORIENTED_EDGE('',*,*,#22,.T.);\n#32=ORIENTED_EDGE('',*,*,#21,.F.);\n#33=ORIENTED_EDGE('',*,*,#22,.F.);\n";
    t += "#34=EDGE_LOOP('',(#30,#31,#32,#33));\n#35=FACE_OUTER_BOUND('',#34,.T.);\n#36=ADVANCED_FACE('',(#35),#8,.T.);\n";
    t += "#40=PLANE('',#13);\n#41=ORIENTED_EDGE('',*,*,#20,.F.);\n#42=EDGE_LOOP('',(#41));\n#43=FACE_OUTER_BOUND('',#42,.T.);\n#44=ADVANCED_FACE('',(#43),#40,.F.);\n";
    t += "#50=PLANE('',#16);\n#51=ORIENTED_EDGE('',*,*,#21,.T.);\n#52=EDGE_LOOP('',(#51));\n#53=FACE_OUTER_BOUND('',#52,.T.);\n#54=ADVANCED_FACE('',(#53),#50,.T.);\n";
    t += "#60=CLOSED_SHELL('',(#36,#44,#54));\n#61=MANIFOLD_SOLID_BREP('Cyl',#60);\n#62=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#61),#70);\n";
    t += &context(70, MM);
    t += TAIL;
    let want = PI * 25.0 * 10.0;
    closed_measures(
        &t,
        want,
        2.0 * PI * 25.0 + 2.0 * PI * 5.0 * 10.0,
        "cylinder",
    );
    let flipped = t.replace(
        "#36=ADVANCED_FACE('',(#35),#8,.T.);",
        "#36=ADVANCED_FACE('',(#35),#8,.F.);",
    );
    let bad = import_text(&flipped);
    let as_read = bad.built.first().map(|b| {
        let v = scx_mass::volume(
            &b.body,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|v| v.value)
        .unwrap_or(0.0);
        (b.findings.list.len(), b.notes.len(), v)
    });
    match as_read {
        None => assert!(!bad.unbuilt.is_empty()),
        Some((findings, notes, v)) => assert!(
            findings > 0 || notes > 0 || rel(v, want) > 1e-2,
            "the inside-out side read as the cylinder: {v}"
        ),
    }
}

/// How a torus-capped cylinder ([`torus_capped_cylinder`]) ends: SolidCraft's `Tip`.
enum Tip {
    /// The tube on to where it meets the axis, a vertex at height `apex` on the axis
    /// reached by the tube's meridian as the torus face's seam, or (`seam` false) not.
    Pole { apex: f64, seam: bool },
}

/// SolidCraft's `torus_capped_cylinder`: a cylinder about Z of radius `major + minor` from
/// z = -2 to 0, its top the torus `torus` (at #5 on placement #4) ending as `tip` says.
fn torus_capped_cylinder(torus: &str, major: f64, minor: f64, tip: Tip) -> String {
    let outer = major + minor;
    let mut t = String::from(HEAD);
    t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";
    t += &format!("{torus}\n#6=CYLINDRICAL_SURFACE('',#4,{outer:.16});\n");
    t += "#7=CARTESIAN_POINT('',(0.,0.,-2.));\n#8=AXIS2_PLACEMENT_3D('',#7,#2,#3);\n#9=PLANE('',#8);\n";
    t += &format!(
        "#13=CARTESIAN_POINT('',({outer:.16},0.,-2.));\n#14=VERTEX_POINT('',#13);\n#15=CARTESIAN_POINT('',({outer:.16},0.,0.));\n#16=VERTEX_POINT('',#15);\n"
    );
    t += &format!(
        "#19=CIRCLE('',#8,{outer:.16});\n#20=EDGE_CURVE('',#14,#14,#19,.T.);\n#21=CIRCLE('',#4,{outer:.16});\n#22=EDGE_CURVE('',#16,#16,#21,.T.);\n"
    );
    t += "#25=VECTOR('',#2,1.);\n#26=LINE('',#13,#25);\n#27=EDGE_CURVE('',#14,#16,#26,.T.);\n";
    t += "#40=ORIENTED_EDGE('',*,*,#20,.F.);\n#41=EDGE_LOOP('',(#40));\n#42=FACE_OUTER_BOUND('',#41,.T.);\n#43=ADVANCED_FACE('',(#42),#9,.F.);\n";
    t += "#44=ORIENTED_EDGE('',*,*,#20,.T.);\n#45=ORIENTED_EDGE('',*,*,#27,.T.);\n#46=ORIENTED_EDGE('',*,*,#22,.F.);\n#47=ORIENTED_EDGE('',*,*,#27,.F.);\n";
    t += "#48=EDGE_LOOP('',(#44,#45,#46,#47));\n#49=FACE_OUTER_BOUND('',#48,.T.);\n#50=ADVANCED_FACE('',(#49),#6,.T.);\n#51=ORIENTED_EDGE('',*,*,#22,.T.);\n";
    let Tip::Pole { apex, seam } = tip;
    if seam {
        t += &format!("#17=CARTESIAN_POINT('',(0.,0.,{apex:.16}));\n#18=VERTEX_POINT('',#17);\n");
        t += &format!(
            "#28=CARTESIAN_POINT('',({major:.16},0.,0.));\n#29=DIRECTION('',(0.,-1.,0.));\n#30=AXIS2_PLACEMENT_3D('',#28,#29,#3);\n#31=CIRCLE('',#30,{minor:.16});\n#32=EDGE_CURVE('',#16,#18,#31,.T.);\n"
        );
        t += "#52=ORIENTED_EDGE('',*,*,#32,.T.);\n#54=ORIENTED_EDGE('',*,*,#32,.F.);\n";
        t += "#55=EDGE_LOOP('',(#51,#52,#54));\n";
    } else {
        t += "#55=EDGE_LOOP('',(#51));\n";
    }
    t += "#56=FACE_OUTER_BOUND('',#55,.T.);\n#57=ADVANCED_FACE('',(#56),#5,.T.);\n";
    t += "#62=CLOSED_SHELL('',(#43,#50,#57));\n#63=MANIFOLD_SOLID_BREP('Pin',#62);\n#64=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#63),#70);\n";
    t += &context(70, MM);
    t += TAIL;
    t
}

/// SolidCraft's `pin_end`: the volume and area of a spindle torus's pin end (major `R` below
/// the minor `r`): in the meridian plane the disc of radius r about (R, 0) above z = 0 and
/// right of the axis, which the tube meets at `c = sqrt(r^2 - R^2)`.
fn pin_end(major: f64, r: f64) -> (f64, f64) {
    let c = f64::sqrt(r * r - major * major);
    let s = |a: f64| 0.5 * (a * f64::sqrt((r * r - a * a).max(0.0)) + r * r * fmath::asin(a / r));
    let volume = PI
        * (major * major * c + r * r * c - fmath::powi(c, 3) / 3.0 + 2.0 * major * s(c))
        + 4.0 * PI * major * (s(r) - s(c));
    (volume, 2.0 * PI * r * (major * fmath::acos(-major / r) + c))
}

/// [`pin_end`] on its cylinder from z = -2: its volume and area.
fn pin_with_cylinder(major: f64, minor: f64) -> (f64, f64) {
    let (v, a) = pin_end(major, minor);
    let outer = major + minor;
    (
        v + 2.0 * PI * outer * outer,
        a + 4.0 * PI * outer + PI * outer * outer,
    )
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::spindle_torus_pin_tip_imports_whole`: a spindle torus
/// (major 1, minor 2) as a pin's end from the cylinder over the tube's top down to the pole
/// in its dimple at z = sqrt 3, written as a `TOROIDAL_SURFACE` and as a
/// `DEGENERATE_TOROIDAL_SURFACE` (its apple), with a seam to the pole and with the rim its one
/// bound: `V = 18 pi + 3 sqrt 3 pi + 8 pi^2 / 3`, area `21 pi + 4 pi (2 pi / 3 + sqrt 3)`.
#[test]
fn spindle_torus_pin_tip_imports_whole() {
    let s3 = f64::sqrt(3.0);
    let (volume, area) = pin_with_cylinder(1.0, 2.0);
    assert!(rel(volume, 18.0 * PI + 3.0 * s3 * PI + 8.0 * PI * PI / 3.0) < 1e-12);
    assert!(rel(area, 21.0 * PI + 4.0 * PI * (2.0 * PI / 3.0 + s3)) < 1e-12);
    for torus in [
        "#5=TOROIDAL_SURFACE('',#4,1.,2.);",
        "#5=DEGENERATE_TOROIDAL_SURFACE('',#4,1.,2.,.T.);",
    ] {
        for seam in [true, false] {
            let t = torus_capped_cylinder(torus, 1.0, 2.0, Tip::Pole { apex: s3, seam });
            closed_measures(&t, volume, area, &format!("{torus} seam {seam}"));
        }
    }
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::torus_written_as_a_revolution_of_a_spline_circle_imports_whole`:
/// a quarter of a torus (R 2, r 1) written as a `SURFACE_OF_REVOLUTION` of its tube circle as
/// four rational quadratic arcs, on a cylinder of radius 2 from z = 0 to 1 over a ring floor:
/// `2 pi (2 - 4 / (3 pi)) (pi / 4)`, area `3 pi + 4 pi + 2 pi (pi - 1)`.
#[test]
fn torus_written_as_a_revolution_of_a_spline_circle_imports_whole() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut t = String::from(HEAD);
    t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";
    t += "#7=CARTESIAN_POINT('',(2.,0.,0.));\n#8=DIRECTION('',(0.,-1.,0.));\n#9=AXIS2_PLACEMENT_3D('',#7,#8,#3);\n";
    let points = [
        (3., 0.),
        (3., 1.),
        (2., 1.),
        (1., 1.),
        (1., 0.),
        (1., -1.),
        (2., -1.),
        (3., -1.),
        (3., 0.),
    ];
    for (i, (x, z)) in points.iter().enumerate() {
        t += &format!("#{}=CARTESIAN_POINT('',({x:.1},0.,{z:.1}));\n", 101 + i);
    }
    t += "#100=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#101,#102,#103,#104,#105,#106,#107,#108,#109),.UNSPECIFIED.,.U.,.U.)B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()";
    t += &format!(
        "RATIONAL_B_SPLINE_CURVE((1.,{w:.16},1.,{w:.16},1.,{w:.16},1.,{w:.16},1.))REPRESENTATION_ITEM(''));\n"
    );
    t += "#110=AXIS1_PLACEMENT('',#1,#2);\n#5=SURFACE_OF_REVOLUTION('',#100,#110);\n#6=CYLINDRICAL_SURFACE('',#4,2.);\n";
    t += "#10=CARTESIAN_POINT('',(2.,0.,1.));\n#11=VERTEX_POINT('',#10);\n#12=VERTEX_POINT('',#7);\n#13=CARTESIAN_POINT('',(1.,0.,0.));\n#14=VERTEX_POINT('',#13);\n";
    t += "#16=CARTESIAN_POINT('',(0.,0.,1.));\n#17=AXIS2_PLACEMENT_3D('',#16,#2,#3);\n#18=CIRCLE('',#17,2.);\n#19=EDGE_CURVE('',#11,#11,#18,.T.);\n";
    t += "#20=CIRCLE('',#4,2.);\n#21=EDGE_CURVE('',#12,#12,#20,.T.);\n#22=CIRCLE('',#4,1.);\n#23=EDGE_CURVE('',#14,#14,#22,.T.);\n";
    t += "#24=VECTOR('',#2,1.);\n#25=LINE('',#7,#24);\n#26=EDGE_CURVE('',#12,#11,#25,.T.);\n#30=CIRCLE('',#9,1.);\n#31=EDGE_CURVE('',#11,#14,#30,.T.);\n";
    t += "#50=ORIENTED_EDGE('',*,*,#21,.T.);\n#51=ORIENTED_EDGE('',*,*,#26,.T.);\n#52=ORIENTED_EDGE('',*,*,#19,.F.);\n#53=ORIENTED_EDGE('',*,*,#26,.F.);\n";
    t += "#54=EDGE_LOOP('',(#50,#51,#52,#53));\n#55=FACE_OUTER_BOUND('',#54,.T.);\n#56=ADVANCED_FACE('',(#55),#6,.T.);\n";
    t += "#40=DIRECTION('',(0.,0.,-1.));\n#41=AXIS2_PLACEMENT_3D('',#1,#40,#3);\n#42=PLANE('',#41);\n";
    t += "#43=ORIENTED_EDGE('',*,*,#21,.F.);\n#44=EDGE_LOOP('',(#43));\n#45=FACE_OUTER_BOUND('',#44,.T.);\n";
    t += "#46=ORIENTED_EDGE('',*,*,#23,.T.);\n#47=EDGE_LOOP('',(#46));\n#48=FACE_BOUND('',#47,.T.);\n#49=ADVANCED_FACE('',(#45,#48),#42,.T.);\n";
    t += "#60=ORIENTED_EDGE('',*,*,#19,.T.);\n#61=ORIENTED_EDGE('',*,*,#31,.T.);\n#62=ORIENTED_EDGE('',*,*,#23,.F.);\n#63=ORIENTED_EDGE('',*,*,#31,.F.);\n";
    t += "#64=EDGE_LOOP('',(#60,#61,#62,#63));\n#65=FACE_OUTER_BOUND('',#64,.T.);\n#66=ADVANCED_FACE('',(#65),#5,.T.);\n";
    t += "#70=CLOSED_SHELL('',(#56,#49,#66));\n#71=MANIFOLD_SOLID_BREP('Quarter',#70);\n#72=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#71),#80);\n";
    t += &context(80, MM);
    t += TAIL;
    let volume = 2.0 * PI * (2.0 - 4.0 / (3.0 * PI)) * (PI / 4.0);
    let area = PI * 3.0 + 2.0 * PI * 2.0 + 2.0 * PI * (PI - 1.0);
    // The weights are 1/sqrt 2 to 16 digits: the tube is its circle to about 1e-16.
    closed_measures(&t, volume, area, "quarter torus");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::unsupported_face_is_left_out_and_reported`: the cube with
/// one face on a `CURVE_BOUNDED_SURFACE`, which the reader does not build: the solid is refused
/// naming that face, and kept as surfaces it is a sheet of the other five faces with that one
/// listed as left out.
#[test]
fn unsupported_face_is_left_out_and_reported() {
    let t = cube_file(|c| {
        assert!(c.contains("#410=PLANE('',#409);"));
        c.replace(
            "#410=PLANE('',#409);",
            "#410=CURVE_BOUNDED_SURFACE('',#409,(),.F.);",
        )
    });
    let refused = import_text(&t);
    assert!(refused.built.is_empty(), "{:?}", refused.built.len());
    assert_eq!(refused.unbuilt.len(), 1);
    assert_eq!(refused.unbuilt[0].entity, 101);
    let why = format!("{:?}", refused.unbuilt[0].why);
    assert!(why.contains("411") || why.contains("410"), "{why}");
    let kept = import_with(&t, &ReadOptions::default().keeping_refused_as_surfaces());
    assert!(kept.unbuilt.is_empty(), "{:?}", kept.unbuilt);
    assert_eq!(kept.built.len(), 1);
    let b = &kept.built[0];
    assert_eq!(b.name, "Cube");
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(b.body.faces().count(), 5);
    let s = b.surfaces.as_ref().expect("kept as surfaces");
    assert_eq!(s.left_out.len(), 1, "{:?}", s.left_out);
    let out = format!("{:?}", s.left_out[0]);
    assert!(out.contains("411") || out.contains("410"), "{out}");
    let (_, a, _) = measure(&b.body);
    assert!(rel(a, 5.0) < 1e-9, "{a}");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::knot_multiplicities_are_checked_before_they_are_expanded`:
/// the cube's first edge on a degree-1 spline between its two corners, with knots as the
/// case says: 1,000,000 knots of multiplicity 64, or of 2 (a list longer than the four a
/// degree-1 curve of two points takes, refused before any multiplicity is read: the pin's
/// #32001/#32070), two of 64 or two of 3 (past degree + 1), or three of 2 (2 + 2 + 2 is 6, not
/// 4) are refused without expanding them, each by its own cause; two of 2 and four of 1 read as
/// the cube.
#[test]
fn knot_multiplicities_are_checked_before_they_are_expanded() {
    let file = |n: usize, mult: usize| {
        let knots: Vec<String> = (0..n).map(|i| format!("{i}.")).collect();
        let mults: Vec<String> = std::iter::repeat_n(mult.to_string(), n).collect();
        cube_file(move |c| {
            let line = "#300=LINE('',#200,#341);";
            assert!(c.contains(line));
            c.replace(
                line,
                &format!(
                    "#300=B_SPLINE_CURVE_WITH_KNOTS('',1,(#200,#201),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.);",
                    mults.join(","),
                    knots.join(",")
                ),
            )
        })
    };
    for (n, mult) in [(2, 2), (4, 1)] {
        let imp = import_text(&file(n, mult));
        let b = the_solid(&imp, "spline edge");
        assert!(rel(vol(&b.body), 1.0) < 1e-12, "{n} x {mult}");
    }
    let count = EntityCause::Invalid(InvalidValue::KnotCount);
    let multiplicity = EntityCause::BadParam {
        index: 6,
        expected: "knot multiplicities from 1 to the degree + 1",
    };
    for (n, mult, cause) in [
        (1_000_000, 64, &count),
        (1_000_000, 2, &count),
        (2, 64, &multiplicity),
        (2, 3, &multiplicity),
        (3, 2, &count),
    ] {
        let imp = import_text(&file(n, mult));
        assert!(imp.built.is_empty(), "{n} x {mult}: built");
        assert_eq!(imp.unbuilt.len(), 1, "{n} x {mult}");
        // refused on the spline, met while reading the edge on it
        let want = P21Error::entity(300, cause.clone()).within(320);
        assert_eq!(
            imp.unbuilt[0].why,
            BuildError::Malformed(Box::new(want)),
            "{n} x {mult}"
        );
    }
}

/// Weights of a rational quadratic full circle through nine control points (12 digits, as
/// SolidCraft's file writes them).
const CIRCLE_WEIGHTS: &str =
    "1.,0.707106781187,1.,0.707106781187,1.,0.707106781187,1.,0.707106781187,1.";
/// Angle knots of a closed quadratic circle written periodic, the end knots once.
const PERIODIC_MULTS: &str = "1,2,2,2,2,2,1";
const PERIODIC_KNOTS: &str =
    "-4.712388980385,-3.14159265359,-1.570796326795,0.,1.570796326795,3.14159265359,4.712388980385";

/// Nine control points of a quadratic circle of radius `r` about (`x`, 0, `z`), from angle 0.
fn circle_net(first: u64, x: f64, r: f64, z: f64) -> (String, Vec<String>) {
    let (mut s, mut ids) = (String::new(), Vec::new());
    for i in 0..9u64 {
        let a = i as f64 * std::f64::consts::FRAC_PI_4;
        let q = if i % 2 == 1 {
            r * std::f64::consts::SQRT_2
        } else {
            r
        };
        s += &format!(
            "#{}=CARTESIAN_POINT('',({:?},{:?},{z:?}));\n",
            first + i,
            x + q * fmath::cos(a),
            q * fmath::sin(a)
        );
        ids.push(format!("#{}", first + i));
    }
    (s, ids)
}

/// SolidCraft's `periodic_knot_tube`: a tube face of radius `r`, length `h` about the Z axis
/// through (`x`, 0, 0), a rational degree (1, 2) B-spline surface on the periodic angle knots,
/// bounded by its two rims and a seam. Entities from `first`; returns them and the face's id.
fn periodic_knot_tube(first: u64, x: f64, r: f64, h: f64) -> (String, u64) {
    let id = |k: u64| first + k;
    let (net0, row0) = circle_net(id(40), x, r, 0.0);
    let (net1, row1) = circle_net(id(50), x, r, h);
    let (p0, p1, v0, v1) = (id(0), id(1), id(2), id(3));
    let (c0, c1, up, down, ref_dir) = (id(4), id(5), id(6), id(7), id(8));
    let (a0, a1, rim0, rim1) = (id(9), id(10), id(11), id(12));
    let (e0, e1, along, seam_line, seam) = (id(13), id(14), id(15), id(16), id(17));
    let (o0, o1, o2, o3, lp, bound, surface, face) = (
        id(18),
        id(19),
        id(20),
        id(21),
        id(22),
        id(23),
        id(24),
        id(25),
    );
    let mut s = net0 + &net1;
    let xr = x + r;
    s += &format!(
        "#{p0}=CARTESIAN_POINT('',({xr:?},0.,0.));\n#{p1}=CARTESIAN_POINT('',({xr:?},0.,{h:?}));\n"
    );
    s += &format!("#{v0}=VERTEX_POINT('',#{p0});\n#{v1}=VERTEX_POINT('',#{p1});\n");
    s += &format!(
        "#{c0}=CARTESIAN_POINT('',({x:?},0.,0.));\n#{c1}=CARTESIAN_POINT('',({x:?},0.,{h:?}));\n"
    );
    s += &format!(
        "#{up}=DIRECTION('',(0.,0.,1.));\n#{down}=DIRECTION('',(0.,0.,-1.));\n#{ref_dir}=DIRECTION('',(1.,0.,0.));\n"
    );
    s += &format!(
        "#{a0}=AXIS2_PLACEMENT_3D('',#{c0},#{up},#{ref_dir});\n#{a1}=AXIS2_PLACEMENT_3D('',#{c1},#{down},#{ref_dir});\n"
    );
    s += &format!("#{rim0}=CIRCLE('',#{a0},{r:?});\n#{rim1}=CIRCLE('',#{a1},{r:?});\n");
    s += &format!(
        "#{e0}=EDGE_CURVE('',#{v0},#{v0},#{rim0},.T.);\n#{e1}=EDGE_CURVE('',#{v1},#{v1},#{rim1},.T.);\n"
    );
    s += &format!(
        "#{along}=VECTOR('',#{up},1.);\n#{seam_line}=LINE('',#{p0},#{along});\n#{seam}=EDGE_CURVE('',#{v0},#{v1},#{seam_line},.T.);\n"
    );
    s += &format!(
        "#{o0}=ORIENTED_EDGE('',*,*,#{e0},.F.);\n#{o1}=ORIENTED_EDGE('',*,*,#{seam},.T.);\n#{o2}=ORIENTED_EDGE('',*,*,#{e1},.F.);\n#{o3}=ORIENTED_EDGE('',*,*,#{seam},.F.);\n"
    );
    s += &format!(
        "#{lp}=EDGE_LOOP('',(#{o0},#{o1},#{o2},#{o3}));\n#{bound}=FACE_BOUND('',#{lp},.T.);\n"
    );
    s += &format!(
        "#{surface}=(BOUNDED_SURFACE()B_SPLINE_SURFACE(1,2,(({}),({})),.UNSPECIFIED.,.F.,.T.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((2,2),({PERIODIC_MULTS}),(0.,{:?}),({PERIODIC_KNOTS}),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE((({CIRCLE_WEIGHTS}),({CIRCLE_WEIGHTS})))REPRESENTATION_ITEM('')SURFACE());\n",
        row0.join(","),
        row1.join(","),
        h / r
    );
    s += &format!("#{face}=ADVANCED_FACE('',(#{bound}),#{surface},.T.);\n");
    (s, face)
}

/// Two periodic-knot tubes 700 mm apart in one surface model, in one open shell (as SolidCraft
/// writes them) or each in its own: read as the file's two faces, each a cylinder's side
/// (`2 pi r h` each, the weights' 12 digits the circle to within 1e-12 of r), every face
/// meshed.
fn periodic_knot_tubes_read_and_mesh(one_shell: bool) {
    let (r, h) = (1.7, 1.5);
    let (a, fa) = periodic_knot_tube(100, 0.0, r, h);
    let (b, fb) = periodic_knot_tube(200, 700.0, r, h);
    let shells = if one_shell {
        format!("#1=OPEN_SHELL('',(#{fa},#{fb}));\n#2=SHELL_BASED_SURFACE_MODEL('Tubes',(#1));\n")
    } else {
        format!(
            "#1=OPEN_SHELL('',(#{fa}));\n#4=OPEN_SHELL('',(#{fb}));\n#2=SHELL_BASED_SURFACE_MODEL('Tubes',(#1,#4));\n"
        )
    };
    let text = format!("{HEAD}{a}{b}{shells}#3=SHAPE_REPRESENTATION('',(#2),$);\n{TAIL}");
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(&text, &opts);
    clean(&imp, "tubes");
    assert_eq!(imp.built.len(), 1);
    let tubes = &imp.built[0];
    // One shell over two tubes 700 mm apart is two sheets, said so, and the gap is far past
    // the file's uncertainty, so no hint to close gaps (PF3814).
    let splits: Vec<_> = tubes
        .notes
        .iter()
        .filter(|n| matches!(n, Note::SheetSplit { .. }))
        .collect();
    if one_shell {
        assert!(
            matches!(
                splits[..],
                [Note::SheetSplit {
                    pieces: 2,
                    within_uncertainty: false,
                    ..
                }]
            ),
            "{splits:?}"
        );
    } else {
        assert!(splits.is_empty(), "{splits:?}");
    }
    assert_eq!(tubes.kind, SolidOrSheet::Sheet);
    assert!(tubes.surfaces.is_none());
    let faces: Vec<u64> = tubes.faces.iter().map(|f| f.0).collect();
    assert_eq!(faces, [fa, fb]);
    let (_, area, _) = measure(&tubes.body);
    let want = 2.0 * std::f64::consts::TAU * r * h;
    assert!(rel(area, want) < 1e-9, "area {area} vs {want}");
    let spec = TessSpec::new(mm(1.0), Document::default().resolution()).unwrap();
    let mesh = tessellate(&tubes.body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let has = mesh.faces_with_triangles(tubes.body.face_slots());
    assert!(
        tubes
            .body
            .faces()
            .all(|f| has[scx_tess::face_index(f.id()).index()])
    );
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::periodic_knot_tube_faces_import_and_mesh`, the tubes each in
/// an open shell of its own (a connected face set, as ISO 10303-42 asks): see
/// [`periodic_knot_tubes_read_and_mesh`]. SolidCraft's own file, one open shell over both, is
/// [`periodic_knot_tubes_in_one_open_shell_read_and_mesh`].
#[test]
fn periodic_knot_tube_faces_import_and_mesh() {
    periodic_knot_tubes_read_and_mesh(false);
}

/// SolidCraft's file for [`periodic_knot_tube_faces_import_and_mesh`] as written: both tubes in
/// one `OPEN_SHELL`. SolidCraft reads the two faces as one sheet; scx refuses the shell as not
/// connected.
#[test]
fn periodic_knot_tubes_in_one_open_shell_read_and_mesh() {
    periodic_knot_tubes_read_and_mesh(true);
}

/// SolidCraft's `patch_with_edges_raised(dz, flat)` (flat): the 30 x 30 plane patch bounded by
/// four cubic splines through its sides' points raised by `dz`.
fn flat_patch_with_edges_raised(dz: f64) -> String {
    let mut t = String::from(HEAD);
    t += "#10=PLANE('',#13);\n#11=CARTESIAN_POINT('',(0.,0.,0.));\n#12=DIRECTION('',(0.,0.,1.));\n#14=DIRECTION('',(1.,0.,0.));\n#13=AXIS2_PLACEMENT_3D('',#11,#12,#14);\n";
    let sides: [[(usize, usize); 4]; 4] = [
        [(0, 0), (1, 0), (2, 0), (3, 0)],
        [(3, 0), (3, 1), (3, 2), (3, 3)],
        [(3, 3), (2, 3), (1, 3), (0, 3)],
        [(0, 3), (0, 2), (0, 1), (0, 0)],
    ];
    let p = |(i, j): (usize, usize)| format!("({}.,{}.,{:?})", i * 10, j * 10, dz);
    for (k, side) in sides.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=VERTEX_POINT('',#{});\n",
            200 + k,
            p(side[0]),
            210 + k,
            200 + k
        );
        let pts: Vec<String> = (0..4).map(|m| format!("#{}", 300 + k * 4 + m)).collect();
        for (m, &q) in side.iter().enumerate() {
            t += &format!("#{}=CARTESIAN_POINT('',{});\n", 300 + k * 4 + m, p(q));
        }
        t += &format!(
            "#{}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n",
            400 + k,
            pts.join(",")
        );
    }
    for k in 0..4 {
        t += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n",
            500 + k,
            210 + k,
            210 + (k + 1) % 4,
            400 + k,
            510 + k,
            500 + k
        );
    }
    t += "#520=EDGE_LOOP('',(#510,#511,#512,#513));\n#521=FACE_OUTER_BOUND('',#520,.T.);\n#522=ADVANCED_FACE('',(#521),#10,.T.);\n";
    t += "#530=OPEN_SHELL('',(#522));\n#531=SHELL_BASED_SURFACE_MODEL('Dome',(#530));\n#532=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#531),#540);\n";
    t += &context(540, MM);
    t += TAIL;
    t
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::spline_edges_off_their_plane_by_less_than_the_file_states_get_their_closed_form`:
/// the square patch's four spline sides 0.8e-6 mm off its plane, inside the file's 1e-6 mm:
/// the sheet reads, its area the square's 900, every edge within its tolerance of the plane.
#[test]
fn spline_edges_off_their_plane_by_less_than_the_file_states_get_their_closed_form() {
    let imp = import_text(&flat_patch_with_edges_raised(0.8e-6));
    clean(&imp, "patch");
    assert_eq!(imp.built.len(), 1);
    let b = &imp.built[0];
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(b.faces.len(), 1);
    for r in &b.raised {
        assert!(r.after >= r.before, "{r:?}");
    }
    let (_, a, _) = measure(&b.body);
    assert!(rel(a, 900.0) < 1e-9, "{a}");
}

/// SolidCraft's `two_instance_assembly`: the unit cube in centimetres as part `Block`, used
/// twice in a millimetre assembly, at the origin and at (100, 0, 0) turned a quarter about Z.
fn two_instance_assembly() -> String {
    let product = |pd: u64, name: &str| {
        format!(
            "#{}=PRODUCT('{name}','{name}','',(#{}));\n#{}=PRODUCT_CONTEXT('',#9,'mechanical');\n#{}=PRODUCT_DEFINITION_FORMATION('','',#{});\n#{pd}=PRODUCT_DEFINITION('design','',#{},#8);\n#{}=PRODUCT_DEFINITION_SHAPE('','',#{pd});\n",
            pd + 1,
            pd + 2,
            pd + 2,
            pd + 3,
            pd + 1,
            pd + 3,
            pd + 4
        )
    };
    let mut t = String::from(HEAD);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &cube_entities();
    t += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))");
    t += &context(30, MM);
    t += &product(50, "Block");
    t += &product(70, "Assembly");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101,#65),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
    t += "#65=AXIS2_PLACEMENT_3D('',#66,$,$);\n#66=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#80=SHAPE_REPRESENTATION('',(#81,#84),#30);\n#81=AXIS2_PLACEMENT_3D('',#82,$,$);\n#82=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#84=AXIS2_PLACEMENT_3D('',#85,#86,#87);\n#85=CARTESIAN_POINT('',(100.,0.,0.));\n#86=DIRECTION('',(0.,0.,1.));\n#87=DIRECTION('',(0.,1.,0.));\n";
    t += "#88=SHAPE_DEFINITION_REPRESENTATION(#74,#80);\n";
    for (k, item) in [(0u64, 81u64), (1, 84)] {
        let n = 600 + k * 10;
        t += &format!("#{n}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{k}','Block:{k}','',#70,#50,$);\n");
        t += &format!("#{}=PRODUCT_DEFINITION_SHAPE('','',#{n});\n", n + 1);
        t += &format!(
            "#{}=ITEM_DEFINED_TRANSFORMATION('','',#65,#{item});\n",
            n + 2
        );
        t += &format!(
            "#{}=(REPRESENTATION_RELATIONSHIP('','',#60,#80)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{})SHAPE_REPRESENTATION_RELATIONSHIP());\n",
            n + 3,
            n + 2
        );
        t += &format!(
            "#{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});\n",
            n + 3 + 1,
            n + 3,
            n + 1
        );
    }
    t += TAIL;
    t
}

/// The box `[lo, hi]` of `b`'s vertices under `a`.
fn placed_box(b: &Brep, a: &Affine) -> (V, V) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in b.vertices() {
        let p = a.apply(v.point());
        for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[k] = lo[k].min(x);
            hi[k] = hi[k].max(x);
        }
    }
    (lo, hi)
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::repeated_items_are_shared_and_one_use_items_are_not`: a flat
/// file of two boxes reads as two closed bodies of 2000 mm^3; the centimetre cube used twice in
/// an assembly is built once and placed twice, 1000 mm^3, the second turned a quarter at
/// (100, 0, 0): x 90 to 100, y 0 to 10. (SolidCraft's reader's `once` table is its own.)
#[test]
fn repeated_items_are_shared_and_one_use_items_are_not() {
    let a = box_solid([0.0; 3], [10.0, 10.0, 10.0]);
    let b = box_solid([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]);
    let flat = import_text(
        &written(&[("a", &a), ("b", &b)])
            .unwrap()
            .into_parts()
            .0
            .text,
    );
    clean(&flat, "flat");
    assert_eq!(flat.built.len(), 2);
    assert!(flat.built.iter().all(|b| b.kind == SolidOrSheet::Solid));
    let v: f64 = flat.built.iter().map(|b| vol(&b.body)).sum();
    assert!(rel(v, 2000.0) < 1e-12, "{v}");
    let imp = import_text(&two_instance_assembly());
    let cube = the_solid(&imp, "assembly");
    assert_eq!(cube.name, "Cube");
    assert!(rel(vol(&cube.body), 1000.0) < 1e-12);
    let placed: Vec<&Affine> = imp
        .read
        .products
        .placements_of(cube.entity)
        .map(|p| p.world.placed().unwrap())
        .collect();
    assert_eq!(placed.len(), 2);
    let mut boxes: Vec<(V, V)> = placed.iter().map(|a| placed_box(&cube.body, a)).collect();
    boxes.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));
    let near = |p: V, q: V| (0..3).all(|k| (p[k] - q[k]).abs() < 1e-9);
    assert!(
        near(boxes[0].0, [0.0; 3]) && near(boxes[0].1, [10.0; 3]),
        "{boxes:?}"
    );
    assert!(
        near(boxes[1].0, [90.0, 0.0, 0.0]) && near(boxes[1].1, [100.0, 10.0, 10.0]),
        "{boxes:?}"
    );
}

// ---------------------------------------------------------------------------------------
// Bodies made here, written and read back.

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::several_bodies_and_names`: two boxes written as one part
/// read back as two bodies with their names, 2000 mm^3 together.
#[test]
fn several_bodies_and_names() {
    let a = box_solid([0.0; 3], [10.0, 10.0, 10.0]);
    let b = box_solid([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]);
    let imp = import_text(
        &written(&[("first", &a), ("second", &b)])
            .unwrap()
            .into_parts()
            .0
            .text,
    );
    clean(&imp, "two boxes");
    let names: Vec<&str> = imp.built.iter().map(|b| b.name.as_str()).collect();
    assert_eq!(names, ["first", "second"]);
    let v: f64 = imp.built.iter().map(|b| vol(&b.body)).sum();
    assert!(rel(v, 2000.0) < 1e-12, "{v}");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::imported_bodies_take_features`: a 40 x 30 x 10 plate read
/// back takes a round of 2 on its top front edge (`12000 - 40 (4 - pi)`) and a hole of
/// radius 5 through it (`- 250 pi`).
#[test]
fn imported_bodies_take_features() {
    let plate = box_solid([0.0; 3], [40.0, 30.0, 10.0]);
    let body = round_trip(&plate, "plate");
    let rounded = fillet(&body, &[[20.0, 0.0, 10.0]], 2.0);
    sound("rounded", &rounded);
    let v_fillet = 40.0 * (4.0 - PI);
    assert!(
        rel(vol(&rounded), 12000.0 - v_fillet) < 1e-9,
        "{}",
        vol(&rounded)
    );
    let pin = cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 5.0, 12.0);
    let holed = op(&rounded, &pin, BooleanOp::Subtract);
    sound("holed", &holed);
    let want = 12000.0 - v_fillet - PI * 25.0 * 10.0;
    assert!(rel(vol(&holed), want) < 1e-9, "{}", vol(&holed));
}

/// The material a bore of radius `rb` along x from x = 0, its axis through (0, `y0`, 0),
/// takes out of the ball of radius `r` about the origin (the bore reaching past the ball):
/// over the bore's disc, the ball's half chord `sqrt(r^2 - y^2 - z^2)`, by the midpoint rule in
/// polar coordinates about the bore's axis.
fn bore_in_ball(r: f64, rb: f64, y0: f64) -> f64 {
    let n = 2000;
    let mut sum = 0.0;
    for i in 0..n {
        let rho = rb * (i as f64 + 0.5) / n as f64;
        for j in 0..n {
            let phi = std::f64::consts::TAU * (j as f64 + 0.5) / n as f64;
            let (y, z) = (y0 + rho * fmath::cos(phi), rho * fmath::sin(phi));
            sum += f64::sqrt(r * r - y * y - z * z) * rho;
        }
    }
    sum * (rb / n as f64) * (std::f64::consts::TAU / n as f64)
}

/// The overlap of the ring (R `big`, r `small`, about Z at the origin) and the ball of
/// radius `rs` about (`big`, 0, 0): over the ring's meridian disc, `rho` times the angle about
/// Z within which (rho, phi, z) lies in the ball, by the midpoint rule.
fn ball_in_ring(big: f64, small: f64, rs: f64) -> f64 {
    let n = 3000;
    let h = 2.0 * small / n as f64;
    let mut sum = 0.0;
    for i in 0..n {
        let rho = big - small + h * (i as f64 + 0.5);
        for j in 0..n {
            let z = -small + h * (j as f64 + 0.5);
            if (rho - big) * (rho - big) + z * z > small * small {
                continue;
            }
            let c = (rho * rho + z * z + big * big - rs * rs) / (2.0 * big * rho);
            if c < 1.0 {
                sum += rho * 2.0 * fmath::acos(c.max(-1.0));
            }
        }
    }
    sum * h * h
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::round_trip_spheres_with_faces_cut_or_joined_into_them`
/// (#16872): a ball (r 5) bored beside its seam (r 1 along x at y = 2) and through its centre
/// (r 3), a rod (r 3) with the ball on its end, and a ring (R 20, r 3) with the ball on it,
/// each read back whole. Truth for the first and last: the ball less the bore's material
/// (SolidCraft's 509.392), the ring and ball less their overlap (3820.759), both by
/// quadrature here.
#[test]
fn round_trip_spheres_with_faces_cut_or_joined_into_them() {
    let ball = || sphere([0.0; 3], 5.0);
    let x = [1.0, 0.0, 0.0];
    let bored = op(
        &ball(),
        &cylinder([0.0, 2.0, 0.0], x, 1.0, 10.0),
        BooleanOp::Subtract,
    );
    let want = 500.0 * PI / 3.0 - bore_in_ball(5.0, 1.0, 2.0);
    assert!(rel(want, 509.392) < 1e-5, "{want}");
    assert!(rel(vol(&bored), want) < 1e-6, "{} vs {want}", vol(&bored));
    round_trip(&bored, "bored beside the seam");
    let through = op(
        &ball(),
        &cylinder([0.0; 3], x, 3.0, 10.0),
        BooleanOp::Subtract,
    );
    round_trip(&through, "bored through");
    let rod = op(
        &cylinder([-20.0, 0.0, 0.0], x, 3.0, 20.0),
        &ball(),
        BooleanOp::Union,
    );
    round_trip(&rod, "rod");
    let joined = op(
        &torus([0.0; 3], 20.0, 3.0),
        &sphere([20.0, 0.0, 0.0], 5.0),
        BooleanOp::Union,
    );
    let want = 360.0 * PI * PI + 500.0 * PI / 3.0 - ball_in_ring(20.0, 3.0, 5.0);
    assert!(rel(want, 3820.759) < 1e-5, "{want}");
    assert!(rel(vol(&joined), want) < 1e-5, "{} vs {want}", vol(&joined));
    round_trip(&joined, "ring and ball");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::round_trip_balls_joined_on_an_edge_of_a_block`
/// (#31934, row PF4956): a ball (r 2) joined to a 20 mm block with its centre on one of the
/// block's edges keeps the part of it that stands out through a STEP round trip: three quarters
/// of the ball, or five eighths on the lower edge of a 45 degree chamfer (3 deep on the block,
/// 2 on the narrow chamfer). One or both poles of its sphere lie on the block's faces there, so
/// the ball's face is bounded through a pole, and the pin read it back as the other part of the
/// sphere, a dent, the volume short by the whole ball. Each is written and read back as one
/// clean solid of the same volume and area, and the made body holds the closed form.
///
/// The pin's three hollowed cases (the chamfered block shelled closed by 0.5, 1 and 1.5 first,
/// volumes 1148.385, 2153.989 and 3056.545) are not here: this crate has no shell (scx-offset).
#[test]
fn round_trip_balls_joined_on_an_edge_of_a_block() {
    let block = box_solid([0.0; 3], [20.0, 20.0, 20.0]);
    let on_edge = |b: &Brep, d: f64| {
        let e = edge_at(b, [10.0, 0.0, 20.0]);
        blended(
            b,
            vec![e],
            Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
        )
    };
    let (chamfered, narrow) = (on_edge(&block, 3.0), on_edge(&block, 2.0));
    let ball = 4.0 / 3.0 * PI * 8.0;
    for (body, centre, volume) in [
        (&block, [10.0, 0.0, 0.0], 8000.0 + 0.75 * ball),
        (&block, [10.0, 0.0, 20.0], 8000.0 + 0.75 * ball),
        (&block, [0.0, 0.0, 10.0], 8000.0 + 0.75 * ball),
        (&block, [20.0, 20.0, 10.0], 8000.0 + 0.75 * ball),
        (&chamfered, [10.0, 0.0, 17.0], 7910.0 + 0.625 * ball),
        (&narrow, [10.0, 0.0, 18.0], 7960.0 + 0.625 * ball),
    ] {
        let joined = op(body, &sphere(centre, 2.0), BooleanOp::Union);
        assert!(
            rel(vol(&joined), volume) < 1e-6,
            "at {centre:?}: made {} vs {volume}",
            vol(&joined)
        );
        round_trip(&joined, &format!("ball on an edge at {centre:?}"));
    }
}

/// The 60 x 20 slot (two half discs of radius 10 about x = 10 and 50 joined by lines),
/// extruded 4.
fn slot_plate() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let region = Region::new(
        vec![
            Segment::line(p(10.0, -10.0), p(50.0, -10.0)),
            Segment::arc(p(50.0, 0.0), p(50.0, -10.0), p(50.0, 10.0), Sense::Forward),
            Segment::line(p(50.0, 10.0), p(10.0, 10.0)),
            Segment::arc(p(10.0, 0.0), p(10.0, 10.0), p(10.0, -10.0), Sense::Forward),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    run(|cx| {
        extrude(&region, &at([0.0; 3]), Span::new(mm(0.0), mm(4.0)), cx)
            .unwrap()
            .body
    })
}

/// The x of every `CARTESIAN_POINT` of `text` (control points and placements included) lies
/// within the part's 0 to 60.
#[track_caller]
fn points_within_the_part(text: &str) {
    let ex = exchange(text);
    for (id, e) in ex.instances() {
        if e.name() == "CARTESIAN_POINT" {
            let x = e.params()[1].as_list().unwrap()[0].as_f64().unwrap();
            assert!((-1e-6..=60.0 + 1e-6).contains(&x), "#{id}: x = {x}");
        }
    }
}

const SLOT_TOP: [V; 4] = [
    [30.0, -10.0, 4.0],
    [30.0, 10.0, 4.0],
    [0.0, 0.0, 4.0],
    [60.0, 0.0, 4.0],
];

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::rounded_slot_exports_cylinders`: the slot plate rounded
/// 1 along its top outline writes no point outside the part and reads back as the plate less
/// the round's section swept along the outline (Pappus: the section's centroid runs
/// `r (10 - 3 pi) / (3 (4 - pi))` inside the edge round the arcs).
#[test]
fn rounded_slot_exports_cylinders() {
    let b = fillet(&slot_plate(), &SLOT_TOP, 1.0);
    let text = step_text(&b);
    points_within_the_part(&text);
    let back = round_trip(&b, "rounded slot");
    let section = 1.0 - PI / 4.0;
    let centroid = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want =
        (800.0 + PI * 100.0) * 4.0 - section * (80.0 + std::f64::consts::TAU * (10.0 - centroid));
    assert!(rel(vol(&back), want) < 1e-9, "{} vs {want}", vol(&back));
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::ramp_cut_slot_exports_sheets_bounded_by_their_faces`
/// (#1198): the slot plate rounded along its top and bottom outlines with a ramp cut across
/// one end writes every surface cut down to its face (no point past the part's ends) and
/// reads back whole.
#[test]
fn ramp_cut_slot_exports_sheets_bounded_by_their_faces() {
    let bottom: Vec<V> = SLOT_TOP.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let rounded = fillet(&fillet(&slot_plate(), &SLOT_TOP, 1.0), &bottom, 1.0);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let ramp = Region::new(
        vec![
            Segment::line(p(40.0, 4.0), p(62.0, 2.0)),
            Segment::line(p(62.0, 2.0), p(62.0, 6.0)),
            Segment::line(p(62.0, 6.0), p(40.0, 6.0)),
            Segment::line(p(40.0, 6.0), p(40.0, 4.0)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    // SolidCraft's plane through (0, -6, 0) with axes X and Z: its normal is -Y.
    let side = frame([0.0, -6.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let tool = run(|cx| {
        extrude(&ramp, &side, Span::new(mm(-12.0), mm(0.0)), cx)
            .unwrap()
            .body
    });
    let b = op(&rounded, &tool, BooleanOp::Subtract);
    sound("ramp cut", &b);
    points_within_the_part(&step_text(&b));
    round_trip(&b, "ramp cut slot");
}

/// SolidCraft's `three_quarter_ring`: the rectangle x 5 to 25, z 0 to 5 turned 3/2 pi about Z.
fn three_quarter_ring() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let rect = Region::new(
        vec![
            Segment::line(p(5.0, 0.0), p(25.0, 0.0)),
            Segment::line(p(25.0, 0.0), p(25.0, 5.0)),
            Segment::line(p(25.0, 5.0), p(5.0, 5.0)),
            Segment::line(p(5.0, 5.0), p(5.0, 0.0)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    // The profile in the XZ plane, turned about its y axis, world Z.
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turn = Turn::Partial {
        from: 0.0,
        to: 1.5 * PI,
    };
    run(|cx| revolve(&rect, &xz, turn, cx).unwrap().body)
}

/// The three-quarter ring's closed form: `3/4 pi (25^2 - 5^2) 5`.
const RING_VOLUME: f64 = 0.75 * PI * 600.0 * 5.0;

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::revolved_faces_scaled_across_the_axis_round_trip`
/// (robustness seeds 19, 24): the ring scaled 1.5 across its axis and 0.5 along it keeps its
/// faces surfaces of revolution: `1.125` times the ring, and it round trips.
#[test]
fn revolved_faces_scaled_across_the_axis_round_trip() {
    let ring = three_quarter_ring();
    assert!(rel(vol(&ring), RING_VOLUME) < 1e-12, "{}", vol(&ring));
    let b = scaled(&ring, 1.5, 1.5, 0.5).unwrap();
    sound("scaled ring", &b);
    assert!(rel(vol(&b), RING_VOLUME * 1.125) < 1e-9, "{}", vol(&b));
    round_trip(&b, "scaled ring");
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::revolved_faces_skewed_never_panic_on_export`: the ring
/// stretched 1.5 along x alone is no revolution: the map or the write may refuse it, typed,
/// never with a panic, and whatever is written reads back as the same solid.
#[test]
fn revolved_faces_skewed_never_panic_on_export() {
    let r = std::panic::catch_unwind(|| {
        let b = scaled(&three_quarter_ring(), 1.5, 1.0, 1.0)?;
        assert!(rel(vol(&b), RING_VOLUME * 1.5) < 1e-9, "{}", vol(&b));
        let w = written(&[("ring", &b)]).map_err(|e| format!("{e:?}"))?;
        Ok::<_, String>((b, w.clone().into_parts().0.text))
    });
    match r.expect("never a panic") {
        Err(e) => assert!(!e.is_empty()),
        Ok((b, text)) => {
            let imp = import_text(&text);
            let back = the_solid(&imp, "skewed ring");
            assert!(rel(vol(&back.body), vol(&b)) < 1e-7);
        }
    }
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::variable_linear_fillet_step_roundtrip_recognises_cone_without_raising_edges`:
/// the 40 x 30 x 20 box's top front edge rounded from 2 at x = 0 to 5 at x = 40 (a rolling
/// ball, straight law: its face a cone) writes and reads back clean: seven faces, one a cone,
/// nothing raised, the same volume.
#[test]
fn variable_linear_fillet_step_roundtrip_recognises_cone_without_raising_edges() {
    let bx = box_solid([0.0; 3], [40.0, 30.0, 20.0]);
    let e = edge_at(&bx, [20.0, 0.0, 20.0]);
    let edge = bx.edge(e).unwrap();
    let start = *edge
        .ends()
        .iter()
        .find(|v| (bx.vertex(**v).unwrap().point() - Point3::new(0.0, 0.0, 20.0)).length() < 1e-9)
        .unwrap();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[mm(2.0), mm(5.0)],
        start,
    )
    .unwrap();
    let part = blended(&bx, vec![e], Size::law(law), Section::Circle);
    sound("variable round", &part);
    let imp = import_text(&step_text(&part));
    let back = the_solid(&imp, "variable round");
    assert!(back.raised.is_empty(), "{:?}", back.raised);
    sound("read back", &back.body);
    assert_eq!(back.body.faces().count(), 7);
    let cones = back
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .count();
    assert_eq!(cones, 1);
    assert!(rel(vol(&back.body), vol(&part)) < 1e-9);
}

/// SolidCraft `kernel-solidcore/src/tests.rs::a_cylinder_rim_round_goes_to_step_as_its_torus`: a round of 2.5 on
/// the top rim of a cylinder (r 10, h 8) is written as one `TOROIDAL_SURFACE` and no
/// B-spline, and both it and its read-back have Pappus's volume
/// `pi R^2 h - 2 pi (R - r (10 - 3 pi) / (3 (4 - pi))) (1 - pi / 4) r^2`.
#[test]
fn a_cylinder_rim_round_goes_to_step_as_its_torus() {
    let (big, height, r) = (10.0, 8.0, 2.5);
    let puck = cylinder([0.0; 3], [0.0, 0.0, 1.0], big, height);
    let rim = edges_where(&puck, |p| (p.z - height).abs() < 1e-9);
    assert_eq!(rim.len(), 1);
    let round = blended(&puck, rim, Size::Radius(mm(r)), Section::Circle);
    let text = step_text(&round);
    assert_eq!(count(&text, "TOROIDAL_SURFACE"), 1, "{text}");
    assert_eq!(count(&text, "B_SPLINE_SURFACE"), 0, "{text}");
    let back = round_trip(&round, "rim round");
    let pappus = PI * big * big * height
        - 2.0 * PI * (big - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI))) * (1.0 - PI / 4.0) * r * r;
    assert!(
        rel(vol(&round), pappus) < 1e-9 && rel(vol(&back), pappus) < 1e-9,
        "{} {} {pappus}",
        vol(&round),
        vol(&back)
    );
}

/// SolidCraft `kernel-solidcore/src/tests.rs::chamfer_and_step`: a 20 mm cube chamfered 2 on an edge
/// (`8000 - 2 * 20`) is written as a STEP solid and reads back.
#[test]
fn chamfer_and_step() {
    let b = box_solid([0.0; 3], [20.0, 20.0, 20.0]);
    let e = edge_at(&b, [20.0, 10.0, 20.0]);
    let c = blended(
        &b,
        vec![e],
        Size::Chamfer(Chamfer::Equal(mm(2.0))),
        Section::Chord,
    );
    assert!(rel(vol(&c), 8000.0 - 40.0) < 1e-12, "{}", vol(&c));
    let s = step_text(&c);
    assert!(s.starts_with("ISO-10303-21;"));
    assert!(s.contains("MANIFOLD_SOLID_BREP"));
    round_trip(&c, "chamfered cube");
}

/// SolidCraft `kernel-solidcore/tests/measure_after_step_round_trip.rs::a_tube_measures_the_same_after_a_step_round_trip`:
/// a 42.4 x 2.6 handrail tube along (4274.44, 0, 2730.16), at y = 447 and at the report's own
/// base: built and read back it is `pi (21.2^2 - 18.6^2) len`, the same area, and the same
/// centroid to 1e-6 of its length.
#[test]
fn a_tube_measures_the_same_after_a_step_round_trip() {
    let d: V = [9079.496433 - 4805.058271, 0.0, 6471.008415 - 3740.849768];
    let len = f64::sqrt(d[0] * d[0] + d[2] * d[2]);
    let axis = [d[0] / len, 0.0, d[2] / len];
    for base in [[0.0, 447.0, 0.0], [4805.058271, 447.0, 3740.849768]] {
        let outer = cylinder(base, axis, 21.2, len);
        let inner = cylinder(
            [base[0] - axis[0], base[1], base[2] - axis[2]],
            axis,
            18.6,
            len + 2.0,
        );
        let tube = op(&outer, &inner, BooleanOp::Subtract);
        let built = measure(&tube);
        let imp = import_text(&step_text(&tube));
        let back = measure(&the_solid(&imp, "tube").body);
        let exact = PI * (21.2 * 21.2 - 18.6 * 18.6) * len;
        assert!(
            rel(built.0, exact) < 1e-9,
            "built at {base:?}: {} against {exact}",
            built.0
        );
        assert!(
            rel(back.0, exact) < 1e-9,
            "read back at {base:?}: {} against {exact}",
            back.0
        );
        assert!(
            rel(back.1, built.1) < 1e-9,
            "read back at {base:?}: area {} against {}",
            back.1,
            built.1
        );
        let off = f64::sqrt((0..3).map(|k| fmath::powi(back.2[k] - built.2[k], 2)).sum());
        assert!(
            off < 1e-6 * len,
            "read back at {base:?}: centre {:?} against {:?}",
            back.2,
            built.2
        );
    }
}

/// The spheroid of semi-axes 0.1, 0.1, 0.125 (a half ellipse turned about Z, as scx does not
/// stretch a ball) and its closed-form volume `4/3 pi 0.1^2 0.125`.
fn tiny_spheroid() -> (Brep, f64) {
    let expected = 4.0 / 3.0 * PI * 0.001 * 1.25;
    let p = |x: f64, y: f64| Point2::new(x, y);
    let half = Region::new(
        vec![
            Segment::line(p(0.0, -0.125), p(0.0, 0.125)),
            Segment::ellipse(
                p(0.0, 0.0),
                Vec2::new(0.0, 0.125),
                0.8,
                [p(0.0, 0.125), p(0.0, -0.125)],
                Sense::Reversed,
            ),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    // The half ellipse in x >= 0 of the frame whose y axis is world Z.
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let spheroid = run(|cx| revolve(&half, &xz, Turn::Full, cx).unwrap().body);
    assert!(rel(vol(&spheroid), expected) < 1e-9, "{}", vol(&spheroid));
    (spheroid, expected)
}

/// The issue's placement, as rows of a row-vector matrix.
const ISSUE: [[f64; 4]; 4] = [
    [0.6, 0.8, 0.0, 0.0],
    [-0.224, 0.168, 0.96, 0.0],
    [0.768, -0.576, 0.28, 0.0],
    [100_000.0, -200_000.0, 50_000.0, 1.0],
];

/// SolidCraft `kernel-solidcore/tests/measure_after_step_round_trip.rs::tiny_ellipsoid_step_round_trip_far_from_origin`
/// (#29923): the tiny spheroid turned and moved by the issue's rows, the same turn at the
/// origin, and a second turn 100 m out, reads back with `4/3 pi 0.1^2 0.125` to 1e-9.
#[test]
fn tiny_ellipsoid_step_round_trip_far_from_origin() {
    let (spheroid, expected) = tiny_spheroid();
    let at_origin = [ISSUE[0], ISSUE[1], ISSUE[2], [0.0, 0.0, 0.0, 1.0]];
    let other = [
        [0.6, 0.8, 0.0, 0.0],
        [-0.48, 0.36, 0.8, 0.0],
        [0.64, -0.48, 0.6, 0.0],
        [100_000.0, 100_000.0, 100_000.0, 1.0],
    ];
    for placed in [ISSUE, at_origin, other] {
        let body = moved(&spheroid, placed).unwrap();
        sound("placed spheroid", &body);
        let imp = import_text(&step_text(&body));
        assert!(
            imp.unbuilt.is_empty() && imp.built.len() == 1,
            "{:?}",
            imp.unbuilt
        );
        let v = vol(&imp.built[0].body);
        assert!(
            rel(v, expected) <= 1e-9,
            "at {:?}: {v} vs {expected}",
            placed[3]
        );
    }
}

/// The spheroid at the issue's placement is sound as made, so it reads back with no finding
/// (at the origin and at the other placement it does).
#[test]
fn tiny_ellipsoid_far_from_origin_reads_back_without_findings() {
    let body = moved(&tiny_spheroid().0, ISSUE).unwrap();
    sound("placed spheroid", &body);
    the_solid(&import_text(&step_text(&body)), "spheroid");
}

/// SolidCraft `kernel-solidcore/src/step_out.rs::islands_are_solids_of_their_own_not_voids`: a 30 mm plate
/// with a 10 mm square hole and a 6 mm island inside it, 2 thick, is written as two
/// `MANIFOLD_SOLID_BREP`s and no void, `(800 + 36) 2` together; a box with a closed cavity is
/// written with one `BREP_WITH_VOIDS`.
#[test]
fn islands_are_solids_of_their_own_not_voids() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let square = |a: f64, b: f64| {
        vec![
            Segment::line(p(a, a), p(b, a)),
            Segment::line(p(b, a), p(b, b)),
            Segment::line(p(b, b), p(a, b)),
            Segment::line(p(a, b), p(a, a)),
        ]
    };
    let res = Document::default().resolution();
    let plate = Region::new(square(0.0, 30.0), vec![square(10.0, 20.0)], res).unwrap();
    let island = Region::new(square(12.0, 18.0), vec![], res).unwrap();
    let span = Span::new(mm(0.0), mm(2.0));
    let made = |r: &Region| run(|cx| extrude(r, &at([0.0; 3]), span, cx).unwrap().body);
    let body = op(&made(&plate), &made(&island), BooleanOp::Union);
    let text = step_text(&body);
    assert_eq!(count(&text, "MANIFOLD_SOLID_BREP("), 2, "{text}");
    assert_eq!(count(&text, "BREP_WITH_VOIDS"), 0);
    let imp = import_text(&text);
    clean(&imp, "islands");
    let v: f64 = imp.built.iter().map(|b| vol(&b.body)).sum();
    assert!(rel(v, (800.0 + 36.0) * 2.0) < 1e-12, "{v}");
    let hollow = op(
        &box_solid([0.0; 3], [10.0, 10.0, 10.0]),
        &box_solid([3.0; 3], [7.0; 3]),
        BooleanOp::Subtract,
    );
    let text = step_text(&hollow);
    assert_eq!(count(&text, "BREP_WITH_VOIDS"), 1, "{text}");
    round_trip(&hollow, "hollow box");
}

/// SolidCraft `kernel-solidcore/src/step_out.rs::exported_face_ids_find_the_same_faces_after_import`: each face
/// of a 10 x 20 x 30 box is written as an `ADVANCED_FACE` the write names, and the face read
/// from that entity is the box's face: on its plane, through the face's centre.
#[test]
fn exported_face_ids_find_the_same_faces_after_import() {
    let size = [10.0, 20.0, 30.0];
    let body = box_solid([0.0; 3], size);
    let w = written(&[("box", &body)]).unwrap();
    let ids = &w.faces[0][0];
    assert_eq!(ids.len(), 6);
    let imp = import_text(&w.clone().into_parts().0.text);
    let read = the_solid(&imp, "box");
    for &(face, entity) in ids {
        let Surface::Plane(made) = body.face(face).unwrap().surface() else {
            panic!("a box face")
        };
        let n = *made.frame().z();
        let mut centre = [5.0, 10.0, 15.0];
        let axis = (0..3).find(|&k| [n.x, n.y, n.z][k].abs() > 0.5).unwrap();
        centre[axis] = if [n.x, n.y, n.z][axis] > 0.0 {
            size[axis]
        } else {
            0.0
        };
        let matches: Vec<_> = read.faces.iter().filter(|f| f.0 == entity).collect();
        assert_eq!(matches.len(), 1, "one read face for #{entity}");
        let got = read.body.face(matches[0].1).unwrap();
        let Surface::Plane(plane) = got.surface() else {
            panic!("#{entity} read on a plane")
        };
        let (o, z) = (plane.frame().origin(), *plane.frame().z());
        let off = (p3(centre) - o).dot(z);
        assert!(off.abs() < 1e-9, "#{entity}: {off}");
        let along = |v: Vec3| [v.x, v.y, v.z][axis].abs();
        assert!((along(z) - 1.0).abs() < 1e-12);
        // The face's own corners span the box's side about that centre.
        let verts: Vec<Point3> = got
            .loops()
            .flat_map(|l| l.uses())
            .flat_map(|u| edge_points(&read.body, u.record().edge, 1))
            .collect();
        let mid = verts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, p| {
            s + (*p - Point3::new(0.0, 0.0, 0.0))
        }) / verts.len() as f64;
        assert!(
            (Point3::new(0.0, 0.0, 0.0) + mid - p3(centre)).length() < 1e-9,
            "#{entity}"
        );
    }
}

/// SolidCraft `kernel-solidcore/src/step_out.rs::equal_diameter_perpendicular_intersecting_holes_step_export`
/// (#22220): two holes of radius 5 crossing at right angles through a 40 mm block, made as
/// cylinders and as extruded circles: every `ELLIPSE` written has `semi_axis_1 >=
/// semi_axis_2 > 0`, every face one outer bound and closed loops, and the file reads back with
/// the body's faces and the Steinmetz volume `40^3 - 2 pi r^2 40 + 16 r^3 / 3`.
#[test]
fn equal_diameter_perpendicular_intersecting_holes_step_export() {
    let (r, side) = (5.0_f64, 40.0_f64);
    let expected = fmath::powi(side, 3) - 2.0 * PI * r * r * side + 16.0 * fmath::powi(r, 3) / 3.0;
    let block = box_solid([0.0; 3], [side; 3]);
    let one = op(
        &block,
        &cylinder([20.0, 20.0, -5.0], [0.0, 0.0, 1.0], r, 50.0),
        BooleanOp::Subtract,
    );
    let prim = op(
        &one,
        &cylinder([-5.0, 20.0, 20.0], [1.0, 0.0, 0.0], r, 50.0),
        BooleanOp::Subtract,
    );
    let centred = box_solid([-20.0; 3], [20.0; 3]);
    let circle = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let span = Span::new(mm(-25.0), mm(25.0));
    let sk_z = run(|cx| extrude(&circle, &at([0.0; 3]), span, cx).unwrap().body);
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let sk_y = run(|cx| extrude(&circle, &xz, span, cx).unwrap().body);
    let sketched = op(
        &op(&centred, &sk_z, BooleanOp::Subtract),
        &sk_y,
        BooleanOp::Subtract,
    );
    for (label, body) in [("primitives", prim), ("sketched", sketched)] {
        assert!(rel(vol(&body), expected) < 1e-9, "{label}: {}", vol(&body));
        let text = step_text(&body);
        let ex = exchange(&text);
        let get = |id: u64| -> &Instance { ex.get(id).unwrap() };
        let rid = |p: &Param| p.as_ref_id().unwrap();
        let mut ellipses = 0;
        for (_, e) in ex.instances().filter(|(_, e)| e.name() == "ELLIPSE") {
            let (a, b) = (
                e.params()[2].as_f64().unwrap(),
                e.params()[3].as_f64().unwrap(),
            );
            assert!(a >= b && b > 0.0, "{label}: ELLIPSE semi axes {a} < {b}");
            ellipses += 1;
        }
        eprintln!("{label}: {ellipses} ELLIPSE entities");
        for (_, face) in ex.instances().filter(|(_, e)| e.name() == "ADVANCED_FACE") {
            let bounds = face.params()[1].as_list().unwrap();
            let outer = bounds
                .iter()
                .filter(|b| get(rid(b)).name() == "FACE_OUTER_BOUND")
                .count();
            assert_eq!(outer, 1, "{label}: a face without one FACE_OUTER_BOUND");
            for b in bounds {
                let lp = get(rid(&get(rid(b)).params()[1]));
                if lp.name() != "EDGE_LOOP" {
                    continue;
                }
                let ends: Vec<(u64, u64)> = lp.params()[1]
                    .as_list()
                    .unwrap()
                    .iter()
                    .map(|oe| {
                        let oe = get(rid(oe));
                        let ec = get(rid(&oe.params()[3]));
                        let (s, e) = (rid(&ec.params()[1]), rid(&ec.params()[2]));
                        if oe.params()[4].as_bool().unwrap() {
                            (s, e)
                        } else {
                            (e, s)
                        }
                    })
                    .collect();
                for i in 0..ends.len() {
                    assert_eq!(
                        ends[i].1,
                        ends[(i + 1) % ends.len()].0,
                        "{label}: a loop open at {i}"
                    );
                }
            }
        }
        let imp = import_text(&text);
        let back = the_solid(&imp, label);
        assert_eq!(back.body.faces().count(), body.faces().count(), "{label}");
        assert!(
            rel(vol(&back.body), expected) < 1e-9,
            "{label}: {}",
            vol(&back.body)
        );
    }
}

/// SolidCraft `kernel-solidcore/src/step_out.rs::assembly_names_colours_round_trip`: a root `Root Ä` holding a
/// red `Base` box and a `Pin` part used twice (moved 5 up; turned a quarter about Z and moved
/// 50 along x) is written with two occurrences and reads back: the box and the shaft each built
/// once, the shaft placed twice (z 5 to 13; centred at (50, 0, 4)), the names and the colour
/// kept; a part inside itself is refused. (A scaling placement cannot be asked for: a child
/// is placed by a frame.)
#[test]
fn assembly_names_colours_round_trip() {
    let bx = box_solid([0.0; 3], [10.0, 20.0, 5.0]);
    let pin = cylinder([0.0; 3], [0.0, 0.0, 1.0], 2.0, 8.0);
    let red = Colour::opaque([1.0, 0.0, 0.0]).unwrap();
    let shift = at([0.0, 0.0, 5.0]);
    let rot90 = frame([50.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let parts = [
        Part {
            name: "Root Ä",
            part_number: "",
            revision: "",
            bodies: vec![Body {
                colour: Some(&red),
                ..Body::new("Base", &bx)
            }],
            children: vec![
                Child {
                    name: "Pin:1",
                    ..Child::new(1, shift)
                },
                Child {
                    name: "Pin:2",
                    ..Child::new(1, rot90)
                },
            ],
            ..Part::default()
        },
        Part {
            name: "Pin",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Shaft", &pin)],
            children: vec![],
            ..Part::default()
        },
    ];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    assert_eq!(
        count(
            &w.clone().into_parts().0.text,
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
        ),
        2
    );
    let ex = exchange(&w.clone().into_parts().0.text);
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    clean(&imp, "assembly");
    let names: Vec<&str> = imp.built.iter().map(|b| b.name.as_str()).collect();
    assert_eq!(names, ["Base", "Shaft"]);
    let look = scx_step::presentation::presentation(&ex);
    assert_eq!(look.styles[&imp.built[0].entity].colour, [1.0, 0.0, 0.0]);
    let tree = &imp.read.products;
    let root = tree.instances.iter().find(|i| i.parent.is_none()).unwrap();
    assert_eq!(tree.parts[root.part].name, "Root Ä");
    assert_eq!(
        tree.instances.iter().filter(|i| i.parent.is_some()).count(),
        2
    );
    let shaft = &imp.built[1];
    let mut placed: Vec<(V, V, V)> = tree
        .placements_of(shaft.entity)
        .map(|p| {
            let a = p.world.placed().unwrap();
            let (lo, hi) = placed_box(&shaft.body, a);
            let c = a.apply(Point3::new(0.0, 0.0, 4.0));
            (lo, hi, [c.x, c.y, c.z])
        })
        .collect();
    assert_eq!(placed.len(), 2);
    placed.sort_by(|p, q| p.2[0].total_cmp(&q.2[0]));
    assert!(
        (placed[0].0[2] - 5.0).abs() < 1e-9 && (placed[0].1[2] - 13.0).abs() < 1e-9,
        "{placed:?}"
    );
    let c = placed[1].2;
    assert!(
        (c[0] - 50.0).abs() < 1e-9 && c[1].abs() < 1e-9 && (c[2] - 4.0).abs() < 1e-9,
        "{c:?}"
    );
    let own = [Part {
        name: "A",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("B", &bx)],
        children: vec![Child::new(0, shift)],
        ..Part::default()
    }];
    let e = run(|cx| write(&own, 0, &WriteOptions::default(), cx)).unwrap_err();
    assert_eq!(e, WriteError::Recursive);
}

// ---------------------------------------------------------------------------------------
// SolidCraft's synthetic parts and kernel case 3098.

/// `truth.json` of SolidCraft's tests/synthetic-step (the generator's formulas): file, body,
/// faces, open, box (min, max) and volume where the formulas give one.
type Truth = (
    &'static str,
    &'static str,
    usize,
    bool,
    [f64; 6],
    Option<f64>,
);

#[rustfmt::skip]
const SYNTHETIC: [Truth; 18] = [
    ("cr_mix_0054", "cr_mix_0054_b01", 6, false, [0.0, 0.0, 0.0, 20.0, 15.0, 10.0], Some(3000.0)),
    ("cr_mix_0054", "cr_mix_0054_b02", 4, false, [15.0, -10.0, 0.0, 35.0, 10.0, 10.0], Some(3090.0668137679036)),
    ("cr_mix_0054", "cr_mix_0054_b03", 3, false, [40.0, -10.0, 0.0, 60.0, 10.0, 4.0], Some(821.0028801381326)),
    ("cr_mix_0054", "cr_mix_0054_b04", 3, false, [67.0, -8.0, 0.0, 83.0, 8.0, 14.0], Some(2278.7018714037963)),
    ("cr_mix_0054", "cr_mix_0054_b05", 7, false, [100.0, 0.0, 0.0, 130.0, 30.0, 5.0], Some(4248.6725877128165)),
    ("cr_mix_0054", "cr_mix_0054_b06", 6, false, [125.0, 0.0, 0.0, 145.0, 15.0, 10.0], Some(3000.0)),
    ("cr_mix_0054", "cr_mix_0054_b07", 12, false, [150.0, 0.0, 0.0, 170.0, 20.0, 20.0], Some(7488.0)),
    ("cr_mix_0054", "cr_mix_0054_b08", 3, true, [175.0, 0.0, 0.0, 195.0, 15.0, 10.0], None),
    ("cr_mix_0054", "cr_mix_0054_b09", 3, false, [190.0, -10.0, 0.0, 210.0, 10.0, 8.0], Some(2513.2741228718346)),
    ("cr_mix_0076", "cr_mix_0076_b01", 6, false, [0.0, 0.0, 0.0, 20.0, 15.0, 10.0], Some(3000.0)),
    ("cr_plate_0012", "cr_plate_0012_b01", 10, false, [0.0, 0.0, 0.0, 50.0, 40.0, 6.0], Some(10691.107778664977)),
    ("cr_plate_0014", "cr_plate_0014_b01", 36, false, [0.0, 0.0, 0.0, 50.0, 40.0, 4.0], Some(6798.148450283725)),
    ("cr_shaft_0000", "cr_shaft_0000_b01", 8, false, [-11.0, -11.0, 0.0, 11.0, 11.0, 22.0], Some(6457.696593745605)),
    ("cr_shaft_0002", "cr_shaft_0002_b01", 8, false, [-6.0, -6.0, 0.0, 6.0, 6.0, 22.0], Some(1822.7122064072817)),
    ("cr_spline_block_0020", "cr_spline_block_0020_b01", 6, false, [0.0, 0.0, 0.0, 40.0, 25.0, 12.0], Some(12000.0)),
    ("cr_spline_block_0022", "cr_spline_block_0022_b01", 6, false, [0.0, 0.0, 0.0, 40.0, 25.0, 14.0], None),
    ("cr_washer_0006", "cr_washer_0006_b01", 6, false, [-10.0, -10.0, 0.0, 10.0, 10.0, 7.0], Some(1747.559553133865)),
    ("cr_washer_0008", "cr_washer_0008_b01", 6, false, [-15.0, -15.0, 0.0, 15.0, 15.0, 7.0], Some(3911.8527668800475)),
];

fn synthetic_file(name: &str) -> String {
    let path = format!(
        "{}/tests/data/synthetic-step/{name}.step",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// SolidCraft `kernel-solidcore/src/step_in/tests.rs::synthetic_parts_read_back_their_formula_truth`: ten
/// synthetic parts (plates, shafts, washers, spline blocks, mixes), each written from
/// formulas: every body reads with nothing left out, closed or open as the generator says,
/// with its face count, its box to 1e-6 of its size and its volume to 1e-6.
#[test]
fn synthetic_parts_read_back_their_formula_truth() {
    let mut files: Vec<&str> = SYNTHETIC.iter().map(|t| t.0).collect();
    files.dedup();
    assert_eq!(files.len(), 10);
    for file in files {
        let imp = import_text(&synthetic_file(file));
        assert!(imp.unbuilt.is_empty(), "{file}: {:?}", imp.unbuilt);
        let truths: Vec<_> = SYNTHETIC.iter().filter(|t| t.0 == file).collect();
        assert_eq!(imp.built.len(), truths.len(), "{file}");
        for &&(_, label, faces, open, bbox, volume) in &truths {
            let b = imp
                .built
                .iter()
                .find(|b| b.name == label)
                .unwrap_or_else(|| panic!("{file}: no body {label}"));
            assert!(b.findings.list.is_empty(), "{label}: {:?}", b.findings.list);
            let kind = if open {
                SolidOrSheet::Sheet
            } else {
                SolidOrSheet::Solid
            };
            assert_eq!(b.kind, kind, "{label}");
            assert_eq!(b.body.faces().count(), faces, "{label}: faces");
            let got = run(|cx| tight_body_box(&b.body, cx)).unwrap();
            let (lo, hi) = (
                p3([bbox[0], bbox[1], bbox[2]]),
                p3([bbox[3], bbox[4], bbox[5]]),
            );
            let size = (hi - lo).length();
            // The tight box is the true one grown by each entity's recorded accuracy and the
            // zone (scx-bodyq tight.rs): a face whose rim records a gap grows it by both.
            let rim = b
                .body
                .faces()
                .filter_map(|f| f.rim_accuracy())
                .map(|a| a.length().mm())
                .reduce(f64::max);
            let grown = rim.map_or(0.0, |r| r + b.body.resolution().zone().mm());
            // the box grows only outward: `out` is the outward sign of each corner's coordinates
            for (g, w, out) in [(got.min(), lo, -1.0), (got.max(), hi, 1.0)] {
                // an outward offset less the documented growth, an inward one held as it is
                let less = |d: f64| {
                    if d * out > 0.0 {
                        d.signum() * (d.abs() - grown).max(0.0)
                    } else {
                        d
                    }
                };
                let off = g - w;
                let off = Vec3::new(less(off.x), less(off.y), less(off.z));
                assert!(
                    off.length() <= size * 1e-6,
                    "{label}: box corner {g:?} vs {w:?}, grown by {grown:e}"
                );
            }
            if let Some(volume) = volume {
                assert!(
                    rel(vol(&b.body), volume) < 1e-6,
                    "{label}: volume {} vs {volume}",
                    vol(&b.body)
                );
            }
        }
    }
}

/// SolidCraft `kernel-solidcore/tests/step_export_bytes.rs::the_tiny_knot_span_block_exports_its_knots_scaled_exactly_and_reads_back_as_the_block`:
/// kernel case 3098, a 30 x 20 x 10 block whose 12 edges are degree-1 splines on the knots
/// (0, 1e-7), read and written again. SolidCraft writes splines whose knots are the file's times
/// a power of two exactly; scx writes no spline at all, each of the 12 edges being the `LINE` it
/// is, so no knot of the file is left to scale. The
/// file reads back as the block, `V = 6000`, `A = 2200`, box [0, 30] x [0, 20] x [0, 10], 6
/// faces, 12 edges, 8 vertices.
#[test]
fn the_tiny_knot_span_block_exports_its_knots_scaled_exactly_and_reads_back_as_the_block() {
    let path = format!(
        "{}/tests/data/tiny_knot_span_block.step",
        env!("CARGO_MANIFEST_DIR")
    );
    let imp = import_text(&std::fs::read_to_string(path).unwrap());
    let block = the_solid(&imp, "case 3098");
    let out = step_text(&block.body);
    let ex = exchange(&out);
    let named = |name: &str| ex.instances().filter(|(_, e)| e.name() == name).count();
    assert_eq!(named("EDGE_CURVE"), 12);
    assert_eq!(named("LINE"), 12);
    assert!(!out.contains("B_SPLINE_CURVE"), "a spline is written");
    let again = import_text(&out);
    let b = the_solid(&again, "case 3098 again");
    let (v, a, _) = measure(&b.body);
    assert!(rel(v, 6000.0) <= 1e-9, "volume {v}");
    assert!(rel(a, 2200.0) <= 1e-9, "area {a}");
    assert_eq!(
        (
            b.body.faces().count(),
            b.body.edges().count(),
            b.body.vertices().count()
        ),
        (6, 12, 8)
    );
    let got = run(|cx| tight_body_box(&b.body, cx)).unwrap();
    // The certified box holds the block and stands off it by no more than the resolution.
    let res = Document::default().resolution().zone().mm();
    for (g, w) in [(got.min(), [0.0; 3]), (got.max(), [30.0, 20.0, 10.0])] {
        let (g, lo) = ([g.x, g.y, g.z], w == [0.0; 3]);
        for k in 0..3 {
            let out = if lo { w[k] - g[k] } else { g[k] - w[k] };
            assert!(
                (0.0..=1.01 * res).contains(&out),
                "box {:?} .. {:?}",
                got.min(),
                got.max()
            );
        }
    }
}

// ---------------------------------------------------------------------------------------
// The iso line across a quadratic trim.

/// SolidCraft `kernel-solidcore/src/tests.rs::iso_line_crosses_a_quadratic_trim_twice_within_one_sample_step`
/// (the face built from its record there, from a STEP sheet here): the plane patch x 0 to 1000,
/// bounded below by the parabola `y = 1000 ((t - c)^2 - r^2)`, `x = 1000 t` (c = 33/128,
/// r = 1/256; its two roots between adjacent samples 16/64 and 17/64), as a quadratic spline
/// and the same parabola rational (weights 1, 2, 4); the line along x at y = 1 and 0 inside
/// the face is the one piece between the parabola's crossings, `1000 c -+ 1000 sqrt(r^2 +
/// y / 1000)`; below the parabola's lowest point the line misses the face; at y = 900 it is
/// the top boundary.
#[test]
fn iso_line_crosses_a_quadratic_trim_twice_within_one_sample_step() {
    let c: f64 = 33.0 / 128.0;
    let r: f64 = 1.0 / 256.0;
    let y0 = 1000.0 * (c * c - r * r);
    let y1 = 1000.0 * ((1.0 - c) * (1.0 - c) - r * r);
    let corners = [[0.0, y0], [1000.0, y1], [1000.0, 900.0], [0.0, 900.0]];
    let apex = [500.0, y0 - 1000.0 * c];
    for weights in [None, Some([1.0, 2.0, 4.0])] {
        let mut t = String::from(HEAD);
        t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#5=PLANE('',#4);\n";
        for (k, q) in corners.iter().enumerate() {
            t += &format!(
                "#{}=CARTESIAN_POINT('',({:?},{:?},0.));\n#{}=VERTEX_POINT('',#{});\n",
                10 + k,
                q[0],
                q[1],
                20 + k,
                10 + k
            );
        }
        t += &format!(
            "#30=CARTESIAN_POINT('',({:?},{:?},0.));\n",
            apex[0], apex[1]
        );
        t += &match weights {
            None => "#40=B_SPLINE_CURVE_WITH_KNOTS('',2,(#10,#30,#11),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);\n".to_owned(),
            Some(w) => format!(
                "#40=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#10,#30,#11),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({:?},{:?},{:?}))REPRESENTATION_ITEM(''));\n",
                w[0], w[1], w[2]
            ),
        };
        for k in 1..4 {
            t += &format!(
                "#{}=B_SPLINE_CURVE_WITH_KNOTS('',1,(#{},#{}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n",
                40 + k,
                10 + k,
                10 + (k + 1) % 4
            );
        }
        for k in 0..4 {
            t += &format!(
                "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n",
                50 + k,
                20 + k,
                20 + (k + 1) % 4,
                40 + k,
                60 + k,
                50 + k
            );
        }
        t += "#70=EDGE_LOOP('',(#60,#61,#62,#63));\n#71=FACE_OUTER_BOUND('',#70,.T.);\n#72=ADVANCED_FACE('',(#71),#5,.T.);\n";
        t += "#73=OPEN_SHELL('',(#72));\n#74=SHELL_BASED_SURFACE_MODEL('Patch',(#73));\n#75=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#74),#80);\n";
        t += &context(80, MM);
        t += TAIL;
        let imp = import_text(&t);
        clean(&imp, "patch");
        let b = &imp.built[0];
        let face = b.faces[0].1;
        // The running parameter along world x.
        let along_x = |pieces: &[scx_bodyq::IsoPiece]| {
            pieces.iter().all(|p| {
                let (a, z) = (
                    p.curve.point(p.interval.min()),
                    p.curve.point(p.interval.max()),
                );
                (a.y - z.y).abs() < 1e-9 && (a.x - z.x).abs() > 1e-6
            })
        };
        let line = |at: V| {
            [Running::U, Running::V]
                .into_iter()
                .map(|running| {
                    iso_through(
                        &b.body,
                        face,
                        p3(at),
                        running,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                })
                .find(|got| got.as_ref().map_or(true, |p| !p.is_empty() && along_x(p)))
                .unwrap()
        };
        for y in [1.0, 0.0] {
            let pieces = line([1000.0 * c, y, 0.0]).unwrap();
            let half = 1000.0 * f64::sqrt(r * r + y / 1000.0);
            assert_eq!(pieces.len(), 1, "{weights:?} y {y}");
            let p = &pieces[0];
            let mut xs = [
                p.curve.point(p.interval.min()).x,
                p.curve.point(p.interval.max()).x,
            ];
            xs.sort_by(f64::total_cmp);
            assert!(
                (xs[0] - (1000.0 * c - half)).abs() < 1e-7
                    && (xs[1] - (1000.0 * c + half)).abs() < 1e-7,
                "{weights:?} y {y}: {xs:?}"
            );
        }
        assert!(line([1000.0 * c, -0.02, 0.0]).is_err(), "{weights:?}");
        let top = line([500.0, 900.0, 0.0]).unwrap();
        assert_eq!(top.len(), 1);
        let p = &top[0];
        let (a, z) = (
            p.curve.point(p.interval.min()),
            p.curve.point(p.interval.max()),
        );
        let mut xs = [a.x, z.x];
        xs.sort_by(f64::total_cmp);
        assert!(xs[0].abs() < 1e-9 && (xs[1] - 1000.0).abs() < 1e-9 && (a.y - 900.0).abs() < 1e-9);
    }
}

// ---------------------------------------------------------------------------------------
// Dimensions the writer writes or refuses.

mod dimensions {
    use super::*;
    use scx_step::pmi::{Dimension, Item, Limits, Location, Measured, On, Pmi};

    fn block() -> Brep {
        box_solid([0.0; 3], [40.0, 30.0, 10.0])
    }

    /// The face of `b` on the plane `axis = v`.
    fn plane(b: &Brep, axis: usize, v: f64) -> scx_brep::FaceId {
        b.faces()
            .find(|f| match f.surface() {
                Surface::Plane(p) => {
                    let (o, z) = (p.frame().origin(), *p.frame().z());
                    ([o.x, o.y, o.z][axis] - v).abs() < 1e-9
                        && ([z.x, z.y, z.z][axis].abs() - 1.0).abs() < 1e-12
                }
                _ => false,
            })
            .unwrap()
            .id()
    }

    fn on(item: Item) -> On {
        On { body: 0, item }
    }

    fn dim(measured: Measured<On>, value: f64, limits: Option<Limits>) -> Dimension<On> {
        Dimension {
            limits,
            ..Dimension::new(measured, value)
        }
    }

    fn export(b: &Brep, dimensions: Vec<Dimension<On>>) -> Result<Written, WriteError> {
        let part = Part {
            name: "Part",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Block", b)],
            children: Vec::new(),
            pmi: Pmi {
                dimensions,
                ..Pmi::default()
            },
            ..Part::default()
        };
        run(|cx| {
            write(
                &[part],
                0,
                &WriteOptions::default()
                    .without_validation()
                    .refusing_unwritable(),
                cx,
            )
        })
    }

    fn angle(b: &Brep, value: f64, limits: Option<Limits>) -> Dimension<On> {
        dim(
            Measured::Angle {
                from: vec![on(Item::Face(plane(b, 2, 0.0)))],
                to: vec![on(Item::Face(plane(b, 0, 0.0)))],
            },
            value,
            limits,
        )
    }

    /// SolidCraft `kernel-solidcore/src/step_out.rs::angles_are_written_as_angular_locations_in_the_exports_angle_unit`:
    /// an angle between two faces is an `ANGULAR_LOCATION`, `.SMALL.` under 180°, `.EQUAL.` at
    /// 180° and `.LARGE.` above; an angle not in (0, 360°) or carrying an ISO 286 class refuses
    /// the write. (Its relation to the faces, the radian items and the limits are
    /// write/pmi.rs's `an_angle_between_two_edges_is_an_angular_location_in_radians`.)
    #[test]
    fn angles_are_written_as_angular_locations_in_the_exports_angle_unit() {
        let b = block();
        let dev = Some(Limits::Deviations {
            upper: 0.5f64.to_radians(),
            lower: -0.25f64.to_radians(),
        });
        for (value, selection) in [(FRAC_PI_2, "SMALL"), (PI, "EQUAL"), (1.5 * PI, "LARGE")] {
            let (file, _provenance) = export(&b, vec![angle(&b, value, dev.clone())])
                .unwrap()
                .into_parts();
            let (_, loc) = file
                .exchange
                .instances()
                .find(|(_, e)| e.name() == "ANGULAR_LOCATION")
                .unwrap();
            assert_eq!(loc.params()[4].as_enum(), Some(selection), "{value}");
            assert_eq!(import_text(&file.text).built.len(), 1);
        }
        for value in [0.0, -FRAC_PI_2, 2.0 * PI, f64::NAN] {
            let e = export(&b, vec![angle(&b, value, dev.clone())]);
            assert!(
                matches!(e, Err(WriteError::Pmi { .. })),
                "{value}: {:?}",
                e.map(|w| w.clone().into_parts().0.text.len())
            );
        }
        let fit = Some(Limits::Fit {
            deviation: "H".into(),
            grade: "7".into(),
        });
        let e = export(&b, vec![angle(&b, FRAC_PI_2, fit)]);
        assert!(
            matches!(e, Err(WriteError::Pmi { .. })),
            "a class on an angle"
        );
    }

    /// A distance from the corner at the origin to the box's right face (x = 40).
    fn from_corner(b: &Brep, vertex: scx_brep::VertexId) -> Dimension<On> {
        dim(
            Measured::Distance {
                location: Location::Linear,
                from: vec![on(Item::Vertex(vertex))],
                to: vec![on(Item::Face(plane(b, 0, 40.0)))],
            },
            40.0,
            None,
        )
    }

    fn corner(b: &Brep) -> scx_brep::VertexId {
        b.vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 0.0)).length() < 1e-9)
            .unwrap()
            .id()
    }

    /// SolidCraft `kernel-solidcore/src/step_out.rs::a_distance_from_a_vertex_names_the_exported_vertex_point`:
    /// a distance from the block's corner names the very `VERTEX_POINT` the write gives for
    /// that vertex, in the representation holding its faces; the file reads back.
    #[test]
    fn a_distance_from_a_vertex_names_the_exported_vertex_point() {
        let b = block();
        let v = corner(&b);
        let w = export(&b, vec![from_corner(&b, v)]).unwrap();
        assert_eq!(w.vertices[0][0].len(), b.vertices().count());
        let written = w.vertices[0][0].iter().find(|x| x.0 == v).unwrap().1;
        let ex = &w.clone().into_parts().0.exchange;
        let (_, loc) = ex
            .instances()
            .find(|(_, e)| e.name() == "DIMENSIONAL_LOCATION")
            .unwrap();
        let aspect = loc.params()[2].as_ref_id().unwrap();
        let usages: Vec<(u64, u64)> = ex
            .instances()
            .filter(|(_, e)| {
                e.name() == "GEOMETRIC_ITEM_SPECIFIC_USAGE"
                    && e.params()[2].as_ref_id() == Some(aspect)
            })
            .map(|(_, u)| {
                (
                    u.params()[3].as_ref_id().unwrap(),
                    u.params()[4].as_ref_id().unwrap(),
                )
            })
            .collect();
        let [(rep, item)] = usages.as_slice() else {
            panic!("one usage: {usages:?}")
        };
        assert_eq!(*item, written);
        assert_eq!(ex.get(*item).unwrap().name(), "VERTEX_POINT");
        assert_eq!(
            ex.get(*rep).unwrap().name(),
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
        );
        assert_eq!(import_text(&w.clone().into_parts().0.text).built.len(), 1);
    }

    /// SolidCraft `kernel-solidcore/src/step_out.rs::dimensions_that_cannot_be_written_refuse_the_export`: a
    /// distance with no feature at one end, a zero length, an upper deviation below the lower
    /// and a deviation that is not a number each refuse the whole write; the same dimension
    /// written as given is written. (An edge the body does not have cannot be asked for by
    /// id here; write/pmi.rs refuses an item of a body not written.)
    #[test]
    fn dimensions_that_cannot_be_written_refuse_the_export() {
        let b = block();
        let v = corner(&b);
        assert!(export(&b, vec![from_corner(&b, v)]).is_ok());
        let mut no_end = from_corner(&b, v);
        if let Measured::Distance { to, .. } = &mut no_end.measured {
            to.clear();
        }
        let mut zero = from_corner(&b, v);
        zero.value = Some(0.0);
        let mut upside_down = from_corner(&b, v);
        upside_down.limits = Some(Limits::Deviations {
            upper: -0.1,
            lower: 0.1,
        });
        let mut nan = from_corner(&b, v);
        nan.limits = Some(Limits::Deviations {
            upper: f64::NAN,
            lower: 0.0,
        });
        for (what, d) in [
            ("no feature at one end", no_end),
            ("zero value", zero),
            ("upper below lower", upside_down),
            ("not a number", nan),
        ] {
            let e = export(&b, vec![d]);
            match e {
                Err(WriteError::Pmi { cause, .. }) => eprintln!("{what}: {}", cause.name()),
                other => panic!(
                    "{what}: {:?}",
                    other.map(|w| w.clone().into_parts().0.text.len())
                ),
            }
        }
    }
}

// Probe tests of step-review-1 (PF3815): seam loops on other closed surfaces.
// ---- step-review-1 probes (not for commit) ----
fn sr_run(name: &str, text: &str, vol: f64, area: f64) {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(text, &opts);
    eprintln!(
        "SR {name}: unbuilt {:?}",
        imp.unbuilt
            .iter()
            .map(|u| format!("{:?}", u.why))
            .collect::<Vec<_>>()
    );
    let b = the_solid(&imp, name);
    sound(name, &b.body);
    let (v, a, _) = measure(&b.body);
    eprintln!(
        "SR {name}: vol {v} want {vol} rel {} area {a} want {area} rel {}",
        rel(v, vol),
        rel(a, area)
    );
    assert!(rel(v, vol) < 1e-9 && rel(a, area) < 1e-9);
}

#[test]
fn sr_cone_seam_loop() {
    let k = fmath::atan(0.2);
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CONICAL_SURFACE('',#4,3.,{k:.17});
#6=CARTESIAN_POINT('',(0.,0.,10.));
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#8=CIRCLE('',#4,3.);
#9=CIRCLE('',#7,5.);
#10=CARTESIAN_POINT('',(3.,0.,0.));
#11=CARTESIAN_POINT('',(5.,0.,10.));
#12=VERTEX_POINT('',#10);
#13=VERTEX_POINT('',#11);
#50=DIRECTION('',(0.2,0.,1.));
#14=VECTOR('',#50,1.);
#15=LINE('',#10,#14);
#16=EDGE_CURVE('',#12,#12,#8,.T.);
#17=EDGE_CURVE('',#13,#13,#9,.T.);
#18=EDGE_CURVE('',#12,#13,#15,.T.);
#19=ORIENTED_EDGE('',*,*,#16,.T.);
#20=ORIENTED_EDGE('',*,*,#17,.F.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#18,.F.);
#23=EDGE_LOOP('',(#19));
#24=EDGE_LOOP('',(#20));
#25=EDGE_LOOP('',(#21,#22));
#26=FACE_BOUND('',#23,.T.);
#27=FACE_BOUND('',#24,.T.);
#28=FACE_BOUND('',#25,.T.);
#29=ADVANCED_FACE('',(#26,#27,#28),#5,.T.);
#30=PLANE('',#4);
#31=PLANE('',#7);
#32=ORIENTED_EDGE('',*,*,#16,.F.);
#33=ORIENTED_EDGE('',*,*,#17,.T.);
#34=EDGE_LOOP('',(#32));
#35=EDGE_LOOP('',(#33));
#36=FACE_OUTER_BOUND('',#34,.T.);
#37=FACE_OUTER_BOUND('',#35,.T.);
#38=ADVANCED_FACE('',(#36),#30,.F.);
#39=ADVANCED_FACE('',(#37),#31,.T.);
#40=CLOSED_SHELL('',(#29,#38,#39));
#41=MANIFOLD_SOLID_BREP('Frustum',#40);
#42=SHAPE_REPRESENTATION('',(#41),$);
{TAIL}"
    );
    sr_run(
        "frustum",
        &text,
        490.0 * PI / 3.0,
        PI * 8.0 * 104f64.sqrt() + 34.0 * PI,
    );
}

/// Cylinder seam loop on the far side (y = 5), not at the placement's x.
#[test]
fn sr_cylinder_seam_loop_off_ref() {
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,5.);
#6=CARTESIAN_POINT('',(0.,0.,10.));
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#8=CIRCLE('',#4,5.);
#9=CIRCLE('',#7,5.);
#10=CARTESIAN_POINT('',(0.,5.,0.));
#11=CARTESIAN_POINT('',(0.,5.,10.));
#12=VERTEX_POINT('',#10);
#13=VERTEX_POINT('',#11);
#14=VECTOR('',#2,1.);
#15=LINE('',#10,#14);
#16=EDGE_CURVE('',#12,#12,#8,.T.);
#17=EDGE_CURVE('',#13,#13,#9,.T.);
#18=EDGE_CURVE('',#12,#13,#15,.T.);
#19=ORIENTED_EDGE('',*,*,#16,.T.);
#20=ORIENTED_EDGE('',*,*,#17,.F.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#18,.F.);
#23=EDGE_LOOP('',(#19));
#24=EDGE_LOOP('',(#20));
#25=EDGE_LOOP('',(#21,#22));
#26=FACE_BOUND('',#23,.T.);
#27=FACE_BOUND('',#24,.T.);
#28=FACE_BOUND('',#25,.T.);
#29=ADVANCED_FACE('',(#26,#27,#28),#5,.T.);
#30=PLANE('',#4);
#31=PLANE('',#7);
#32=ORIENTED_EDGE('',*,*,#16,.F.);
#33=ORIENTED_EDGE('',*,*,#17,.T.);
#34=EDGE_LOOP('',(#32));
#35=EDGE_LOOP('',(#33));
#36=FACE_OUTER_BOUND('',#34,.T.);
#37=FACE_OUTER_BOUND('',#35,.T.);
#38=ADVANCED_FACE('',(#36),#30,.F.);
#39=ADVANCED_FACE('',(#37),#31,.T.);
#40=CLOSED_SHELL('',(#29,#38,#39));
#41=MANIFOLD_SOLID_BREP('Can',#40);
#42=SHAPE_REPRESENTATION('',(#41),$);
{TAIL}"
    );
    sr_run("can", &text, 250.0 * PI, 150.0 * PI);
}

/// Quarter torus elbow (R 10, r 3): side bounded by two tube circles, each a loop, and the
/// outer equator arc between them written out and back as a third loop.
#[test]
fn sr_torus_seam_loop() {
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=TOROIDAL_SURFACE('',#4,10.,3.);
#60=CARTESIAN_POINT('',(10.,0.,0.));
#61=DIRECTION('',(0.,-1.,0.));
#62=AXIS2_PLACEMENT_3D('',#60,#61,#3);
#63=CIRCLE('',#62,3.);
#64=CARTESIAN_POINT('',(0.,10.,0.));
#65=DIRECTION('',(1.,0.,0.));
#66=DIRECTION('',(0.,1.,0.));
#67=AXIS2_PLACEMENT_3D('',#64,#65,#66);
#68=CIRCLE('',#67,3.);
#69=CIRCLE('',#4,13.);
#10=CARTESIAN_POINT('',(13.,0.,0.));
#11=CARTESIAN_POINT('',(0.,13.,0.));
#12=VERTEX_POINT('',#10);
#13=VERTEX_POINT('',#11);
#16=EDGE_CURVE('',#12,#12,#63,.T.);
#17=EDGE_CURVE('',#13,#13,#68,.T.);
#18=EDGE_CURVE('',#12,#13,#69,.T.);
#19=ORIENTED_EDGE('',*,*,#16,.F.);
#20=ORIENTED_EDGE('',*,*,#17,.T.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#18,.F.);
#23=EDGE_LOOP('',(#19));
#24=EDGE_LOOP('',(#20));
#25=EDGE_LOOP('',(#21,#22));
#26=FACE_BOUND('',#23,.T.);
#27=FACE_BOUND('',#24,.T.);
#28=FACE_BOUND('',#25,.T.);
#29=ADVANCED_FACE('',(#26,#27,#28),#5,.T.);
#70=PLANE('',#62);
#71=DIRECTION('',(-1.,0.,0.));
#72=AXIS2_PLACEMENT_3D('',#64,#71,#66);
#73=PLANE('',#72);
#32=ORIENTED_EDGE('',*,*,#16,.T.);
#33=ORIENTED_EDGE('',*,*,#17,.F.);
#34=EDGE_LOOP('',(#32));
#35=EDGE_LOOP('',(#33));
#36=FACE_OUTER_BOUND('',#34,.T.);
#37=FACE_OUTER_BOUND('',#35,.T.);
#38=ADVANCED_FACE('',(#36),#70,.T.);
#39=ADVANCED_FACE('',(#37),#73,.T.);
#40=CLOSED_SHELL('',(#29,#38,#39));
#41=MANIFOLD_SOLID_BREP('Elbow',#40);
#42=SHAPE_REPRESENTATION('',(#41),$);
{TAIL}"
    );
    sr_run("elbow", &text, 45.0 * PI * PI, 30.0 * PI * PI + 18.0 * PI);
}

/// PF3208 re-seat: a sphere band between two coaxial latitudes (z = -3 and z = 4 on r 5)
/// whose sphere is placed with poles on x (off the rims' axis): band volume pi (25 h - (b^3 - a^3)/3).
#[test]
fn sr_sphere_band_tilted_placement() {
    let text = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#80=DIRECTION('',(0.,1.,0.));
#81=AXIS2_PLACEMENT_3D('',#1,#3,#80);
#5=SPHERICAL_SURFACE('',#81,5.);
#6=CARTESIAN_POINT('',(0.,0.,-3.));
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#60=CARTESIAN_POINT('',(0.,0.,4.));
#61=AXIS2_PLACEMENT_3D('',#60,#2,#3);
#8=CIRCLE('',#7,4.);
#9=CIRCLE('',#61,3.);
#10=CARTESIAN_POINT('',(4.,0.,-3.));
#11=CARTESIAN_POINT('',(3.,0.,4.));
#12=VERTEX_POINT('',#10);
#13=VERTEX_POINT('',#11);
#16=EDGE_CURVE('',#12,#12,#8,.T.);
#17=EDGE_CURVE('',#13,#13,#9,.T.);
#19=ORIENTED_EDGE('',*,*,#16,.T.);
#20=ORIENTED_EDGE('',*,*,#17,.F.);
#23=EDGE_LOOP('',(#19));
#24=EDGE_LOOP('',(#20));
#26=FACE_BOUND('',#23,.T.);
#27=FACE_BOUND('',#24,.T.);
#29=ADVANCED_FACE('',(#26,#27),#5,.T.);
#30=PLANE('',#7);
#31=PLANE('',#61);
#32=ORIENTED_EDGE('',*,*,#16,.F.);
#33=ORIENTED_EDGE('',*,*,#17,.T.);
#34=EDGE_LOOP('',(#32));
#35=EDGE_LOOP('',(#33));
#36=FACE_OUTER_BOUND('',#34,.T.);
#37=FACE_OUTER_BOUND('',#35,.T.);
#38=ADVANCED_FACE('',(#36),#30,.F.);
#39=ADVANCED_FACE('',(#37),#31,.T.);
#40=CLOSED_SHELL('',(#29,#38,#39));
#41=MANIFOLD_SOLID_BREP('Band',#40);
#42=SHAPE_REPRESENTATION('',(#41),$);
{TAIL}"
    );
    // zone z in [-3, 4], h 7: pi (25*7 - (64 + 27)/3); area 2 pi 5 7 + 16 pi + 9 pi
    sr_run(
        "band",
        &text,
        PI * (175.0 - 91.0 / 3.0),
        70.0 * PI + 25.0 * PI,
    );
}

/// SolidCraft's `cut_ball_with_slit` (#34295, row PF5714): the ball of radius 5 cut flat at
/// x = 3, its sphere face bounded by the cut's rim and by a slit along the meridian circle
/// through (-5, 0, 0), from `angles[0]` to the last angle (`(5 cos a, 0, -5 sin a)`), out and
/// back. `bounds` orders the sphere face's two bounds, `s` the slit and `c` the rim, upper case
/// for the one marked outer; `cap` keeps the cap past the cut instead of the ball.
fn cut_ball_with_slit(angles: &[f64], bounds: &str, cap: bool) -> String {
    let (rim, flat, side) = if cap {
        (".T.", ".F.", ".F.")
    } else {
        (".F.", ".T.", ".T.")
    };
    let mut t = format!(
        "{HEAD}#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=SPHERICAL_SURFACE('',#4,5.);
#6=DIRECTION('',(0.,1.,0.));
#7=AXIS2_PLACEMENT_3D('',#1,#6,#3);
#8=CIRCLE('',#7,5.);
#9=CARTESIAN_POINT('',(3.,0.,0.));
#10=AXIS2_PLACEMENT_3D('',#9,#3,#6);
#11=CIRCLE('',#10,4.);
#12=CARTESIAN_POINT('',(3.,4.,0.));
#13=VERTEX_POINT('',#12);
#14=EDGE_CURVE('',#13,#13,#11,.T.);
#15=ORIENTED_EDGE('',*,*,#14,{rim});
#16=EDGE_LOOP('',(#15));
#17=ORIENTED_EDGE('',*,*,#14,{flat});
#18=EDGE_LOOP('',(#17));
#19=FACE_OUTER_BOUND('',#18,.T.);
#20=PLANE('',#10);
#21=ADVANCED_FACE('',(#19),#20,{side});
"
    );
    for (k, a) in angles.iter().enumerate() {
        let v = 100 + 10 * k;
        t += &format!(
            "#{v}=CARTESIAN_POINT('',({:.15},0.,{:.15}));\n#{}=VERTEX_POINT('',#{v});\n",
            5.0 * fmath::cos(*a),
            -5.0 * fmath::sin(*a),
            v + 1
        );
        if k > 0 {
            t += &format!("#{}=EDGE_CURVE('',#{},#{},#8,.T.);\n", v + 2, v - 9, v + 1);
            t += &format!(
                "#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.F.);\n",
                v + 3,
                v + 2,
                v + 4,
                v + 2
            );
        }
    }
    let steps = 1..angles.len();
    let uses: Vec<String> = steps
        .clone()
        .map(|k| format!("#{}", 103 + 10 * k))
        .chain(steps.rev().map(|k| format!("#{}", 104 + 10 * k)))
        .collect();
    t += &format!("#30=EDGE_LOOP('',({}));\n", uses.join(","));
    for (k, b) in bounds.chars().enumerate() {
        let name = if b.is_uppercase() {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        let on = if b.eq_ignore_ascii_case(&'s') { 30 } else { 16 };
        t += &format!("#{}={name}('',#{on},.T.);\n", 31 + k);
    }
    t += "#33=ADVANCED_FACE('',(#31,#32),#5,.T.);\n#34=CLOSED_SHELL('',(#33,#21));\n#35=MANIFOLD_SOLID_BREP('Ball',#34);\n#36=SHAPE_REPRESENTATION('',(#35),$);\n";
    t + TAIL
}

/// The faces, edges and vertices of `b`, and its edges by role: rims (a use on each of two
/// faces), seams (two uses on one face, run opposite ways) and pole edges (collapsed). Every
/// edge with a curve has exactly two uses.
#[track_caller]
fn topology(what: &str, b: &Brep) -> [usize; 6] {
    let (mut rims, mut seams, mut poles) = (0, 0, 0);
    for e in b.edges() {
        let fins: Vec<_> = e.fins().collect();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            poles += 1;
            continue;
        }
        let [p, q] = fins.as_slice() else {
            panic!("{what}: edge {:?} has {} uses", e.id(), fins.len());
        };
        if p.face == q.face {
            assert_ne!(
                p.sense,
                q.sense,
                "{what}: seam {:?} run one way twice",
                e.id()
            );
            seams += 1;
        } else {
            rims += 1;
        }
    }
    [
        b.faces().len(),
        b.edges().len(),
        b.vertices().count(),
        rims,
        seams,
        poles,
    ]
}

/// Row PF5714 (SolidCraft's `a_cut_ball_whose_sphere_face_has_a_slit_imports_on_the_slits_side`,
/// #34295): the cut ball's sphere face with a slit beside the rim, every way SolidCraft writes it,
/// and t2's two cut balls whose slit turns are no poles (review 1218zzDR).
/// A slit along the whole meridian from pole to pole, clear of the rim, is the sphere's seam
/// (the pin's `mark_seam_outer`): the face keeps it, whichever bound comes first or is marked
/// outer. Any other slit lies on the face and says which side of the rim the face is (the pin's
/// `complete_sphere_round_slit`): the sphere is seated with its upper pole at the middle of the
/// slit's first edge, and the slit is left out. The ball, `4/3 pi 125 - pi 2^2 (15 - 2) / 3 =
/// 448 pi / 3`, area `2 pi 5 8 + 16 pi = 96 pi`.
///
/// Topology `[faces, edges, vertices, rims, seams, pole edges]`, every edge counted. A face
/// whose seated lower pole is on its side of the rim (both poles on the face) gets the
/// meridian from pole to pole: the rim, the seam and a collapsed edge at each pole, 4 edges;
/// the rim's vertex and the two poles, 3 vertices (5 and 4 with the seam in two edges). A face
/// whose seated lower pole is past the rim, in the cap, is the cap round the upper pole: the
/// rim, its seam to the pole and the pole's edge, 3; the rim's vertex and the pole, 2. Pin
/// counts (edges with a curve only): 2 and 3 vertices for the whole seam, 2 and 2 for each part
/// of it, including the part from a pole (its middle at `(pi/2 + 4)/2` seats the lower pole at
/// x = 4.69, in the cap).
#[test]
fn a_cut_ball_whose_sphere_face_has_a_slit_imports_on_the_slits_side() {
    let seam = [FRAC_PI_2, 3.0 * FRAC_PI_2];
    let ball = (448.0 * PI / 3.0, 96.0 * PI);
    let whole = [2, 4, 3, 1, 1, 2];
    let cap = [2, 3, 2, 1, 1, 1];
    // t2's first: both turns at x = -3, so a turn seats the opposite pole on the rim.
    let k = fmath::acos(0.6);
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for (what, angles, bounds, counts, kept) in [
        (
            "the seam, as the issue writes it",
            &seam[..],
            "sc",
            whole,
            true,
        ),
        ("the rim first", &seam, "cs", whole, true),
        ("the rim marked outer", &seam, "sC", whole, true),
        ("the seam marked outer", &seam, "Sc", whole, true),
        (
            "the seam in two edges",
            &[FRAC_PI_2, 3.0, 3.0 * FRAC_PI_2],
            "sc",
            [2, 5, 4, 1, 2, 2],
            true,
        ),
        ("a part of the seam", &[2.5, 4.0], "sc", cap, false),
        (
            "a part of the seam, marked outer",
            &[2.5, 4.0],
            "Sc",
            cap,
            false,
        ),
        (
            "a part of the seam from a pole",
            &[FRAC_PI_2, 4.0],
            "cs",
            cap,
            false,
        ),
        ("t2: turns at x = -3", &[PI - k, PI + k], "sc", cap, false),
        (
            "t2: turns at x = -3, split at pi",
            &[PI - k, PI, PI + k],
            "sc",
            cap,
            false,
        ),
        // t2's second: the turns are antipodes but no poles, and the slit passes the file's
        // south pole: the middle of its first piece seats both poles on the face.
        ("t2: antipodal turns", &[1.2, 1.2 + PI], "sc", whole, false),
        (
            "t2: antipodal turns, split at 2.4",
            &[1.2, 2.4, 1.2 + PI],
            "sc",
            whole,
            false,
        ),
    ] {
        let imp = import_with(&cut_ball_with_slit(angles, bounds, false), &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, ball.0) < 1e-9, "{what}: volume {v} vs {}", ball.0);
        assert!(rel(a, ball.1) < 1e-9, "{what}: area {a} vs {}", ball.1);
        assert_eq!(topology(what, &b.body), counts, "{what}");
        let dropped = b
            .notes
            .iter()
            .any(|n| matches!(n, Note::SlitDropped { .. }));
        assert_eq!(dropped, !kept, "{what}: {:?}", b.notes);
    }
}

/// Row PF5714: a slit beside the rim of the cap past the cut (`cap`): the rim runs
/// counter-clockwise about the sphere's own axis, round the cap, so no seat of the sphere on
/// the slit makes it a hole and the face is the cap as its rim reads it (the pin's first test
/// of each loop), the slit left out all the same (the pin's `drop_inner_slits`). The slit in
/// the cap; and t2's contradictory file, the slit at x < 0, off the cap (review 1218zzDR: a
/// rejected seat must leave the build as it was; it left a loose vertex). The cap: `pi 2^2 (15 -
/// 2) / 3 = 52 pi / 3`, area `2 pi 5 2 + 16 pi = 36 pi`. Topology as in
/// [`a_cut_ball_whose_sphere_face_has_a_slit_imports_on_the_slits_side`]: the rim and its
/// vertex, no seam (the pin's 1 and 1).
#[test]
fn a_cut_ball_cap_with_a_slit_beside_its_rim_is_the_cap() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for (what, angles) in [
        ("a slit in the cap", &[-0.3, 0.4][..]),
        ("a slit off the cap", &[2.5, 4.0]),
    ] {
        let imp = import_with(&cut_ball_with_slit(angles, "sc", true), &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, 52.0 * PI / 3.0) < 1e-9, "{what}: volume {v}");
        assert!(rel(a, 36.0 * PI) < 1e-9, "{what}: area {a}");
        assert!(
            b.notes
                .iter()
                .any(|n| matches!(n, Note::SlitDropped { edges: 1, .. })),
            "{what}: {:?}",
            b.notes
        );
        // The rim alone bounds the cap, a patch no seam crosses: the pin's counts.
        assert_eq!(topology(what, &b.body), [2, 1, 1, 1, 0, 0], "{what}");
    }
}

/// Row PF5714, t2's review 1218zzEE: the cut ball with the sphere's axis along x (its
/// placement `(#1, #3, #6)`), so the rim already winds round the file's own axis and says the
/// face's side; the slit, clear of the poles, is an inner slit all the same and is left out
/// (the pin's `drop_inner_slits` runs whatever completed the face). The ball and the cap as
/// in [`a_cut_ball_whose_sphere_face_has_a_slit_imports_on_the_slits_side`] and
/// [`a_cut_ball_cap_with_a_slit_beside_its_rim_is_the_cap`]; the face is the cap round a pole
/// of x its rim bounds, seamed from the rim to that pole: the rim, the seam and the pole's
/// edge, the rim's vertex and the pole. And t2's slit in the cap through the pole at (5, 0, 0),
/// its one edge split at the pole by the seam pass, so two edges go.
#[test]
fn a_cut_ball_whose_rim_winds_round_the_sphere_axis_leaves_its_slit_out() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let ball = (448.0 * PI / 3.0, 96.0 * PI);
    let cap = (52.0 * PI / 3.0, 36.0 * PI);
    for (what, angles, past, (vol, area), edges) in [
        (
            "the ball, a slit off the axis",
            &[2.25, 2.95][..],
            false,
            ball,
            1,
        ),
        ("the cap, a slit off the axis", &[0.2, 0.4], true, cap, 1),
        (
            "the cap, a slit through its pole",
            &[-0.3, 0.4],
            true,
            cap,
            2,
        ),
    ] {
        let text = cut_ball_with_slit(angles, "sc", past).replace(
            "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
            "#4=AXIS2_PLACEMENT_3D('',#1,#3,#6);",
        );
        let imp = import_with(&text, &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, vol) < 1e-9, "{what}: volume {v} vs {vol}");
        assert!(rel(a, area) < 1e-9, "{what}: area {a} vs {area}");
        assert_eq!(topology(what, &b.body), [2, 3, 2, 1, 1, 1], "{what}");
        let dropped: Vec<usize> = b
            .notes
            .iter()
            .filter_map(|n| match n {
                Note::SlitDropped { edges, .. } => Some(*edges),
                _ => None,
            })
            .collect();
        assert_eq!(dropped, [edges], "{what}: {:?}", b.notes);
    }
}

/// Row PF5714, t2's review 1218zzEN: the cap of the ball with the sphere's axis along x whose
/// rim loop already holds the seam, the rim and then a meridian edge to the pole at (5, 0, 0)
/// and back, with the short slit in the cap beside it. The repeated edge settles the face
/// without the slit, which is left out all the same, the seam kept: the cap of
/// [`a_cut_ball_cap_with_a_slit_beside_its_rim_is_the_cap`] with its rim, its seam and the
/// pole's edge, one drop of the slit's one edge. Without the slit (the control) nothing is
/// dropped.
#[test]
fn a_cut_ball_cap_whose_rim_loop_holds_its_seam_leaves_a_slit_beside_it_out() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let seamed = "#200=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#201=CIRCLE('',#200,5.);
#202=CARTESIAN_POINT('',(5.,0.,0.));
#203=VERTEX_POINT('',#202);
#204=EDGE_CURVE('',#203,#13,#201,.T.);
#205=ORIENTED_EDGE('',*,*,#204,.F.);
#206=ORIENTED_EDGE('',*,*,#204,.T.);
#16=EDGE_LOOP('',(#15,#205,#206));";
    for (what, slit) in [("the slit beside the seam", true), ("no slit", false)] {
        let mut text = cut_ball_with_slit(&[0.2, 0.4], "cs", true)
            .replace(
                "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
                "#4=AXIS2_PLACEMENT_3D('',#1,#3,#6);",
            )
            .replace("#16=EDGE_LOOP('',(#15));", seamed);
        if !slit {
            text = text.replace(
                "#33=ADVANCED_FACE('',(#31,#32),#5,.T.);",
                "#33=ADVANCED_FACE('',(#31),#5,.T.);",
            );
        }
        let imp = import_with(&text, &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, 52.0 * PI / 3.0) < 1e-9, "{what}: volume {v}");
        assert!(rel(a, 36.0 * PI) < 1e-9, "{what}: area {a}");
        assert_eq!(topology(what, &b.body), [2, 3, 2, 1, 1, 1], "{what}");
        let dropped: Vec<(u64, usize)> = b
            .notes
            .iter()
            .filter_map(|n| match n {
                Note::SlitDropped { face, edges } => Some((*face, *edges)),
                _ => None,
            })
            .collect();
        let want: &[(u64, usize)] = if slit { &[(33, 1)] } else { &[] };
        assert_eq!(dropped, want, "{what}: {:?}", b.notes);
    }
}

/// Row PF5714, t2's review 1218zzEE: the cut ball whose slit is the whole seam, with a second
/// slit beside it, out and back on one edge along the equator from (0, 5, 0) to (-3, 4, 0),
/// clear of the seam and of the rim. The seam is verified and kept; only the other slit is an
/// inner slit, left out: its one edge, its two vertices. The ball and its counts as in
/// [`a_cut_ball_whose_sphere_face_has_a_slit_imports_on_the_slits_side`], whichever bound is
/// first or marked outer. And t2's contradictory mark: a slit marked outer from pole to pole
/// through (5, 0, 0) crosses the rim, so it is no seam; it loses the mark and is left out as
/// it is unmarked.
#[test]
fn a_cut_ball_keeps_its_seam_and_leaves_out_a_slit_beside_it() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let ball = (448.0 * PI / 3.0, 96.0 * PI);
    let seam = [FRAC_PI_2, 3.0 * FRAC_PI_2];
    let extra = "#200=CIRCLE('',#4,5.);
#201=CARTESIAN_POINT('',(0.,5.,0.));
#202=VERTEX_POINT('',#201);
#203=CARTESIAN_POINT('',(-3.,4.,0.));
#204=VERTEX_POINT('',#203);
#205=EDGE_CURVE('',#202,#204,#200,.T.);
#206=ORIENTED_EDGE('',*,*,#205,.T.);
#207=ORIENTED_EDGE('',*,*,#205,.F.);
#208=EDGE_LOOP('',(#206,#207));
#209=FACE_BOUND('',#208,.T.);
#33=ADVANCED_FACE('',(#31,#32,#209),#5,.T.);";
    for bounds in ["sc", "cs", "Sc"] {
        let what = format!("the seam and a slit beside it, {bounds}");
        let text = cut_ball_with_slit(&seam, bounds, false)
            .replace("#33=ADVANCED_FACE('',(#31,#32),#5,.T.);", extra);
        let imp = import_with(&text, &opts);
        let b = the_solid(&imp, &what);
        sound(&what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, ball.0) < 1e-9, "{what}: volume {v}");
        assert!(rel(a, ball.1) < 1e-9, "{what}: area {a}");
        assert_eq!(topology(&what, &b.body), [2, 4, 3, 1, 1, 2], "{what}");
        let dropped: Vec<usize> = b
            .notes
            .iter()
            .filter_map(|n| match n {
                Note::SlitDropped { edges, .. } => Some(*edges),
                _ => None,
            })
            .collect();
        assert_eq!(dropped, [1], "{what}: {:?}", b.notes);
    }
    for bounds in ["sc", "Sc"] {
        let what = format!("a meridian slit across the rim, {bounds}");
        let imp = import_with(
            &cut_ball_with_slit(&[-FRAC_PI_2, FRAC_PI_2], bounds, false),
            &opts,
        );
        let b = the_solid(&imp, &what);
        sound(&what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, ball.0) < 1e-9, "{what}: volume {v}");
        assert!(rel(a, ball.1) < 1e-9, "{what}: area {a}");
        let left = b
            .notes
            .iter()
            .any(|n| matches!(n, Note::SeamMarkLeft { .. }));
        assert_eq!(left, bounds == "Sc", "{what}: {:?}", b.notes);
        assert!(
            b.notes
                .iter()
                .any(|n| matches!(n, Note::SlitDropped { .. })),
            "{what}: {:?}",
            b.notes
        );
    }
}

/// Row PF5714 (SolidCraft's `a_bored_ball_and_a_cut_ellipsoid_with_their_seam_as_a_bound_import_whole`,
/// #34295): the cut ball with a blind bore of radius 3 along x from x = 4 down to x = 0 in place
/// of the flat, so no flat face lies beside the sphere's and only the slit says which side of
/// the rim it is. With the seam or a part of it the ball is left: `4/3 pi 125` less the cap past
/// x = 4, `pi 1^2 (15 - 1) / 3`, and less the bore, `36 pi`: `126 pi`; area
/// `2 pi 5 9 + 2 pi 3 4 + 9 pi = 123 pi`.
#[test]
fn a_bored_ball_with_its_seam_or_a_part_of_it_as_a_bound_imports_whole() {
    let bore = "#40=CARTESIAN_POINT('',(0.,3.,0.));
#41=VERTEX_POINT('',#40);
#42=AXIS2_PLACEMENT_3D('',#1,#3,#6);
#43=CIRCLE('',#42,3.);
#44=EDGE_CURVE('',#41,#41,#43,.T.);
#45=VECTOR('',#3,1.);
#46=LINE('',#40,#45);
#47=EDGE_CURVE('',#41,#13,#46,.T.);
#48=ORIENTED_EDGE('',*,*,#44,.F.);
#49=ORIENTED_EDGE('',*,*,#47,.T.);
#50=ORIENTED_EDGE('',*,*,#47,.F.);
#51=EDGE_LOOP('',(#48,#49,#17,#50));
#52=FACE_OUTER_BOUND('',#51,.T.);
#53=CYLINDRICAL_SURFACE('',#42,3.);
#54=ADVANCED_FACE('',(#52),#53,.F.);
#55=ORIENTED_EDGE('',*,*,#44,.T.);
#56=EDGE_LOOP('',(#55));
#57=FACE_OUTER_BOUND('',#56,.T.);
#58=PLANE('',#42);
#59=ADVANCED_FACE('',(#57),#58,.T.);
#34=CLOSED_SHELL('',(#33,#54,#59));
";
    let bored = |angles: &[f64]| {
        cut_ball_with_slit(angles, "sc", false)
            .replace("(3.,0.,0.)", "(4.,0.,0.)")
            .replace("#11=CIRCLE('',#10,4.)", "#11=CIRCLE('',#10,3.)")
            .replace("(3.,4.,0.)", "(4.,3.,0.)")
            .replace("#34=CLOSED_SHELL('',(#33,#21));\n", bore)
    };
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for (what, angles) in [
        ("bored, its seam a bound", &[FRAC_PI_2, 3.0 * FRAC_PI_2][..]),
        ("bored, a part of the seam", &[2.5, 4.0]),
    ] {
        let imp = import_with(&bored(angles), &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        assert!(rel(v, 126.0 * PI) < 1e-9, "{what}: volume {v}");
        assert!(rel(a, 123.0 * PI) < 1e-9, "{what}: area {a}");
    }
}

/// The area of the spheroid `(x^2 + y^2) / 25 + z^2 / 9 = 1` on the side `x <= 3` (row PF5745's
/// cut ellipsoid, its rim aside), by quadrature. With `p(u, v) = (5 cos v cos u, 5 cos v sin u,
/// 3 sin v)` the area element is `cos v sqrt(225 cos^2 v + 625 sin^2 v) du dv`, and at latitude
/// `v` the side `x <= 3` keeps `2 pi` of longitude where `cos v <= 0.6`, else
/// `2 pi - 2 acos(0.6 / cos v)`. Composite Simpson over the latitudes on each side of the
/// rim's top, `v0 = acos(0.6)`; inside it `v = v0 sin s`, which makes the `sqrt` at `v0`
/// smooth.
fn cut_spheroid_side_area() -> f64 {
    let element = |v: f64| {
        let (c, s) = (fmath::cos(v), fmath::sin(v));
        let kept = if c <= 0.6 {
            2.0 * PI
        } else {
            2.0 * PI - 2.0 * fmath::acos((0.6 / c).min(1.0))
        };
        c * (225.0 * c * c + 625.0 * s * s).sqrt() * kept
    };
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let n = 4000;
        let h = (b - a) / n as f64;
        let mut sum = f(a) + f(b);
        for i in 1..n {
            sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        sum * h / 3.0
    };
    let v0 = fmath::acos(0.6);
    // Symmetric in v: twice the upper half.
    let inner = simpson(
        &|s: f64| element(v0 * fmath::sin(s)) * v0 * fmath::cos(s),
        0.0,
        FRAC_PI_2,
    );
    let outer = simpson(&element, v0, FRAC_PI_2);
    2.0 * (inner + outer)
}

/// Row PF5745's cut ellipsoid (SolidCraft's `cut_ball_with_slit`, squashed to 3/5 along z):
/// the sphere face a `SURFACE_OF_REVOLUTION` of the ellipse `#8` (semi-axes 5 along x, 3 along
/// z, frame normal +y, so `(5 cos t, 0, -3 sin t)`) about z, the rim the ellipse of semi-axes 4
/// and 2.4 in the plane x = 3, the seam the half ellipse from the south pole `#100` to the
/// north pole `#110` through (-5, 0, 0), written as a bound of its own beside the rim. `bounds`
/// as `cut_ball_with_slit`'s; `vertex` the rim's vertex `#12`; the whole part turned by the
/// rotation `(x, y, z) -> (c x + s z, y, c z - s x)` for `(c, s)` (t2 1218zzFT).
fn cut_ellipsoid(bounds: &str, vertex: [f64; 3], (c, s): (f64, f64)) -> String {
    let turn = |[x, y, z]: [f64; 3]| [c * x + s * z, y, c * z - s * x];
    let point = |n: u32, p: [f64; 3]| {
        let [x, y, z] = turn(p);
        format!("#{n}=CARTESIAN_POINT('',({x:.17},{y:.17},{z:.17}));")
    };
    let direction = |n: u32, p: [f64; 3]| {
        let [x, y, z] = turn(p);
        format!("#{n}=DIRECTION('',({x:.17},{y:.17},{z:.17}));")
    };
    let text = cut_ball_with_slit(&[FRAC_PI_2, 3.0 * FRAC_PI_2], bounds, false)
        .replace(
            "#5=SPHERICAL_SURFACE('',#4,5.)",
            "#60=AXIS1_PLACEMENT('',#1,#2);\n#5=SURFACE_OF_REVOLUTION('',#8,#60)",
        )
        .replace("#8=CIRCLE('',#7,5.)", "#8=ELLIPSE('',#7,5.,3.)")
        .replace("#11=CIRCLE('',#10,4.)", "#11=ELLIPSE('',#10,4.,2.4)");
    let lines: Vec<String> = text
        .lines()
        .map(|l| match l.split('=').next() {
            Some("#2") => direction(2, [0.0, 0.0, 1.0]),
            Some("#3") => direction(3, [1.0, 0.0, 0.0]),
            Some("#9") => point(9, [3.0, 0.0, 0.0]),
            Some("#12") => point(12, vertex),
            Some("#100") => point(100, [0.0, 0.0, -3.0]),
            Some("#110") => point(110, [0.0, 0.0, 3.0]),
            _ => l.to_owned(),
        })
        .collect();
    lines.join("\n") + "\n"
}

/// Row PF5745 (SolidCraft's `a_bored_ball_and_a_cut_ellipsoid_with_their_seam_as_a_bound_import_whole`,
/// third case, #34295): [`cut_ellipsoid`]. The seam is the face's outer bound (the pin's
/// `mark_seam_outer` on a surface of revolution), so the ball's side is kept: 3/5 of
/// `448 pi / 3`; area the spheroid's side by quadrature plus the flat `pi 4 2.4`. Topology as the
/// sphere's: the seam and the rim, two poles and the rim's vertex. The same solid whichever
/// bound comes first, wherever the rim's vertex lies (t2 1218zzFE), and turned about y (t2
/// 1218zzFT: (12, 5)/13, (15, 8)/17 and (40, 9)/41 were refused, LoopOrientation, while the
/// profile's side was chosen from the drawn seam).
#[test]
fn a_cut_ellipsoid_with_its_seam_as_a_bound_imports_whole() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let area = cut_spheroid_side_area() + PI * 4.0 * 2.4;
    let (rim, on_plane, upright) = ([3.0, 4.0, 0.0], [3.0, 0.0, 2.4], (1.0, 0.0));
    let mut cases = vec![
        ("an ellipsoid, its seam a bound", "sc", rim, upright),
        ("the rim first", "cs", rim, upright),
        ("the seam marked outer", "Sc", rim, upright),
        ("the rim marked outer", "sC", rim, upright),
        (
            "the rim's vertex on the profile's plane",
            "sc",
            on_plane,
            upright,
        ),
        (
            "the rim's vertex on the profile's plane, the rim first",
            "cs",
            on_plane,
            upright,
        ),
    ];
    for (c, s) in [
        (4.0, 3.0, 5.0),
        (12.0, 5.0, 13.0),
        (15.0, 8.0, 17.0),
        (40.0, 9.0, 41.0),
    ]
    .map(|(c, s, h)| (c / h, s / h))
    {
        cases.push(("turned", "sc", rim, (c, s)));
        cases.push(("turned, the rim first", "cs", rim, (c, s)));
    }
    for (what, bounds, vertex, turn) in cases {
        let what = format!("{what} {turn:?}");
        let imp = import_with(&cut_ellipsoid(bounds, vertex, turn), &opts);
        let b = the_solid(&imp, &what);
        sound(&what, &b.body);
        let (v, a, _) = measure(&b.body);
        let volume = 0.6 * 448.0 * PI / 3.0;
        assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
        assert!(rel(a, area) < 1e-8, "{what}: area {a} vs {area}");
        assert_eq!(topology(&what, &b.body), [2, 4, 3, 1, 1, 2], "{what}");
    }
}

/// An import of `text` under `proofs`.
fn import_under(text: &str, opts: &ReadOptions, proofs: Proofs) -> Import {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(&exchange(text), opts, &mut cx).unwrap()
}

/// SolidCraft's third case as its importer asks for it: gaps closed, a refused solid kept as
/// surfaces, proved to the file's uncertainty. One solid of 3/5 of `448 pi / 3`, in either
/// mode, nothing kept as surfaces, and no note SolidCraft words as a warning its test refuses:
/// no face turned over (a `TurnedFace` without the whole shell turned back).
#[test]
fn a_cut_ellipsoid_with_its_seam_as_a_bound_imports_as_solidcraft_asks() {
    let opts = ReadOptions::default()
        .assuming_units(scx_p21::units::Units::default())
        .closing_gaps()
        .keeping_refused_as_surfaces()
        .proving_to(ProvedTo::Source);
    let text = cut_ellipsoid("sc", [3.0, 4.0, 0.0], (1.0, 0.0));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{proofs:?}");
        let imp = import_under(&text, &opts, proofs);
        let b = the_solid(&imp, &what);
        sound(&what, &b.body);
        let (v, _, _) = measure(&b.body);
        assert!(rel(v, 0.6 * 448.0 * PI / 3.0) < 1e-9, "{what}: volume {v}");
        assert!(
            !b.notes.iter().any(|n| matches!(
                n,
                Note::TurnedFace { .. } | Note::TurnedEdge { .. } | Note::TurnedShell { .. }
            )),
            "{what}: {:?}",
            b.notes
        );
        assert!(b.raised.is_empty(), "{what}: {:?}", b.raised);
    }
}

/// t2 1218zzFT: [`cut_ellipsoid`]'s face profiled by its ellipse trimmed north to south through
/// +x (`#37`, the conic's own way, t from -pi/2 to pi/2), whose equator's tangent runs down, so
/// the surface's own normal points in; the face's sense false keeps the solid's outward face.
/// The trim's way is kept, so the same solid in either bound order. Controls: the trim from
/// south to north through -x (t from pi/2 to 3 pi/2, its own normal out) with the face's sense
/// true, and the north-to-south trim on the ellipse's frame turned half a turn about z (normal
/// -y, reference -x: `(-5 cos t, 0, -3 sin t)`, so through -x, its own normal in), sense false.
#[test]
fn a_cut_ellipsoid_whose_profile_is_trimmed_keeps_the_trims_way() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let area = cut_spheroid_side_area() + PI * 4.0 * 2.4;
    let trim = |from: u32, to: u32| {
        format!(
            "#37=TRIMMED_CURVE('',#8,(#{from}),(#{to}),.T.,.CARTESIAN.);\n\
             #5=SURFACE_OF_REVOLUTION('',#37,#60)"
        )
    };
    for (what, bounds, from, to, sense, frame) in [
        ("north to south through +x", "sc", 110, 100, ".F.", false),
        (
            "north to south through +x, the rim first",
            "cs",
            110,
            100,
            ".F.",
            false,
        ),
        ("south to north through -x", "sc", 100, 110, ".T.", false),
        (
            "south to north through -x, the rim first",
            "cs",
            100,
            110,
            ".T.",
            false,
        ),
        (
            "north to south through -x on the turned frame",
            "sc",
            110,
            100,
            ".F.",
            true,
        ),
        (
            "north to south through -x on the turned frame, the rim first",
            "cs",
            110,
            100,
            ".F.",
            true,
        ),
    ] {
        let mut text = cut_ellipsoid(bounds, [3.0, 4.0, 0.0], (1.0, 0.0))
            .replace("#5=SURFACE_OF_REVOLUTION('',#8,#60)", &trim(from, to))
            .replace(
                "#33=ADVANCED_FACE('',(#31,#32),#5,.T.)",
                &format!("#33=ADVANCED_FACE('',(#31,#32),#5,{sense})"),
            );
        if frame {
            // The trim's own ellipse on a frame turned half a turn about z; the seam's stays.
            text = text
                .replace("#37=TRIMMED_CURVE('',#8,", "#37=TRIMMED_CURVE('',#73,")
                .replace(
                    "#30=EDGE_LOOP",
                    "#71=DIRECTION('',(0.,-1.,0.));\n#72=DIRECTION('',(-1.,0.,0.));\n\
                 #74=AXIS2_PLACEMENT_3D('',#1,#71,#72);\n#73=ELLIPSE('',#74,5.,3.);\n#30=EDGE_LOOP",
                );
        }
        assert!(text.contains("#37=TRIMMED_CURVE"), "{what}: no trim");
        let imp = import_with(&text, &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        let volume = 0.6 * 448.0 * PI / 3.0;
        assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
        assert!(rel(a, area) < 1e-8, "{what}: area {a} vs {area}");
        assert_eq!(topology(what, &b.body), [2, 4, 3, 1, 1, 2], "{what}");
    }
}

/// t2 1218zzGD: a tilted ellipse (semi-axes 5 and 3, reference `(40, 0, 9) / 41` in the plane
/// `y = 0`) trimmed north pole to south pole through `+x`, turned about `z`, cut by the plane
/// `z = 0` whose outside points down; the rim's vertex `(RIM_X, 0, 0)`.
const TILTED_CUT_ELLIPSOID: &str = r"ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','hand','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#6=DIRECTION('',(0.,1.,0.));
#61=DIRECTION('',(0.97560975609756095,0.,0.21951219512195122));
#7=AXIS2_PLACEMENT_3D('',#1,#6,#61);
#8=ELLIPSE('',#7,5.,3.);
#60=AXIS1_PLACEMENT('',#1,#2);
#100=CARTESIAN_POINT('',(0.,0.,-3.04735634797316157));
#110=CARTESIAN_POINT('',(0.,0.,3.04735634797316157));
#37=TRIMMED_CURVE('',#8,(#110),(#100),.T.,.CARTESIAN.);
#5=SURFACE_OF_REVOLUTION('',#37,#60);
#11=CIRCLE('',#4,4.79868703504135308);
#12=CARTESIAN_POINT('',(RIM_X,0.,0.));
#13=VERTEX_POINT('',#12);
#14=EDGE_CURVE('',#13,#13,#11,.T.);
#15=ORIENTED_EDGE('',*,*,#14,.T.);
#16=EDGE_LOOP('',(#15));
#17=ORIENTED_EDGE('',*,*,#14,.F.);
#18=EDGE_LOOP('',(#17));
#19=FACE_OUTER_BOUND('',#18,.T.);
#20=PLANE('',#4);
#21=ADVANCED_FACE('',(#19),#20,.F.);
#31=FACE_OUTER_BOUND('',#16,.T.);
#33=ADVANCED_FACE('',(#31),#5,.F.);
#34=CLOSED_SHELL('',(#33,#21));
#35=MANIFOLD_SOLID_BREP('Ball',#34);
#36=SHAPE_REPRESENTATION('',(#35),$);
ENDSEC;
END-ISO-10303-21;
";

/// [`TILTED_CUT_ELLIPSOID`]'s truth: the volume and the centroid's height of the `+x` half's
/// turn above `z = 0`, by Green's theorem in the meridian plane (`pi` times the integral of
/// `x^2 dz`, and of `x^2 z dz`, along the arc from the rim to the north pole; the axis and the
/// cut add nothing; Simpson, 2000 steps, `1e-13`), and the north pole's height
/// `25215 / (41 sqrt(40729))` (where `200 cos t + 27 sin t = 0`).
fn tilted_cut_truth() -> (f64, f64, f64) {
    let (volume, rise) = tilted_cut_part(fmath::atan2(-200.0, 27.0));
    (volume, rise, 25215.0 / (41.0 * 40729.0_f64.sqrt()))
}

/// [`tilted_cut_truth`]'s volume and centroid height for the `+x` half's arc from the rim to
/// its point at `b`: to the north pole above the cut, or past `pi` to the south pole below it.
fn tilted_cut_part(b: f64) -> (f64, f64) {
    let x = |t: f64| (200.0 * fmath::cos(t) + 27.0 * fmath::sin(t)) / 41.0;
    let z = |t: f64| (45.0 * fmath::cos(t) - 120.0 * fmath::sin(t)) / 41.0;
    let dz = |t: f64| (-45.0 * fmath::sin(t) - 120.0 * fmath::cos(t)) / 41.0;
    let a = fmath::atan2(45.0, 120.0);
    let n = 2000_u32;
    let h = (b - a) / f64::from(n);
    let simpson = |f: &dyn Fn(f64) -> f64| {
        let w = |i: u32| match i {
            0 => 1.0,
            i if i == n => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        (0..=n).map(|i| w(i) * f(a + h * f64::from(i))).sum::<f64>() * h / 3.0
    };
    let volume = PI * simpson(&|t| x(t) * x(t) * dz(t));
    let rise = PI * simpson(&|t| x(t) * x(t) * z(t) * dz(t)) / volume;
    (volume.abs(), rise)
}

/// Row PF5745 r6 (t2 1218zzGD): [`TILTED_CUT_ELLIPSOID`] with its rim's vertex at either of
/// two `x` one ulp apart. Centred on the axis, the ellipse's two halves are equally wide at
/// `z = 0`, so the rim lies on either half turned; the trim writes the `+x` half, which meets
/// the axis above the cut at its north pole `25215 / (41 sqrt(40729))` (where
/// `200 cos t + 27 sin t = 0`). The solid is
/// that half's turn above the plane: by Green's theorem in the meridian plane (the axis and the
/// cut add nothing) its volume is `pi` times the integral of `x^2 dz`, and its moment about the
/// plane `pi` times that of `x^2 z dz`, along the arc from the rim to the north pole (Simpson,
/// 2000 steps, `1e-13`). Before, the rounded residuals of the rim turned onto each half chose
/// the `-x` half at one of the two: the same volume, reflected, its pole at `z < 0`. The pin
/// (6b3886e7c2) builds both upright: volume 189.07642557879149, centroid `z` 1.317933715023781.
/// The trim written south to north against the basis is the same piece run the other way, its
/// surface's own normal turned, so the face's sense true.
#[test]
fn a_tilted_cut_ellipsoid_keeps_its_written_half_either_side_of_an_ulp() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let (volume, rise, pole) = tilted_cut_truth();
    for rim in ["4.79868703504135308", "4.79868703504135219"] {
        for (way, trim, sense) in [
            ("north to south", "(#110),(#100),.T.", ".F."),
            (
                "south to north against the basis",
                "(#100),(#110),.F.",
                ".T.",
            ),
        ] {
            let what = format!("rim x {rim}, {way}");
            let text = TILTED_CUT_ELLIPSOID
                .replace("RIM_X", rim)
                .replace("(#110),(#100),.T.", trim)
                .replace(
                    "#33=ADVANCED_FACE('',(#31),#5,.F.)",
                    &format!("#33=ADVANCED_FACE('',(#31),#5,{sense})"),
                );
            assert!(text.contains(trim), "{what}: no trim");
            let imp = import_with(&text, &opts);
            let b = the_solid(&imp, &what);
            sound(&what, &b.body);
            let (v, _, c) = measure(&b.body);
            assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
            assert!(
                (c[2] - rise).abs() < 1e-9,
                "{what}: centroid z {} vs {rise}",
                c[2]
            );
            let points: Vec<Point3> = b.body.vertices().map(|v| v.point()).collect();
            assert!(
                points
                    .iter()
                    .any(|p| (*p - Point3::new(0.0, 0.0, pole)).length() < 1e-9),
                "{what}: no north pole at +{pole}: {points:?}"
            );
            assert!(
                points.iter().all(|p| p.z > -1e-9),
                "{what}: a vertex below the cut: {points:?}"
            );
        }
    }
}

/// [`TILTED_CUT_ELLIPSOID`] mirrored in `z = 0`: every point's and direction's `z` negated.
/// The plane's normal is its placement's axis, mirrored; a revolution's own normal `du x dv`
/// is mirrored and turned (its axis and its curve both run the other way), so the mirror of
/// the solid also turns the revolved face's sense.
fn mirrored_in_z(text: &str) -> String {
    text.replace(
        "#2=DIRECTION('',(0.,0.,1.))",
        "#2=DIRECTION('',(0.,0.,-1.))",
    )
    .replace(
        "(0.97560975609756095,0.,0.21951219512195122)",
        "(0.97560975609756095,0.,-0.21951219512195122)",
    )
    .replace("(0.,0.,-3.04735634797316157)", "(0.,0.,MINUS)")
    .replace(
        "(0.,0.,3.04735634797316157)",
        "(0.,0.,-3.04735634797316157)",
    )
    .replace("(0.,0.,MINUS)", "(0.,0.,3.04735634797316157)")
}

/// Row PF5745 r7 (t2 1218zzGS): [`TILTED_CUT_ELLIPSOID`] with its surface turning the whole
/// ellipse (`#8`, no piece written), the rim's vertex at either of two `x` one ulp apart. The
/// rim lies on either half turned (both are `4.7987` wide at `z = 0`), so the face's boundary
/// does not tell the halves apart, and the halves are different surfaces (each the other's
/// mirror in `z = 0`). The half is the one whose shell, as the file writes the faces' sides,
/// bounds its region from outside: here the `+x` half, the upper solid ([`tilted_cut_truth`]),
/// at both `x`. Before, the halves were ranked by the rim's rounded residuals, and at `...219`
/// the `-x` half was turned and the shell turned round to hide it: the solid reflected
/// (centroid `z` -1.3179, `TurnedShell`). The pin (6b3886e7c2) builds the upper solid at both.
/// The file mirrored in `z = 0` ([`mirrored_in_z`]: the cap's outward normal up, the ellipse's
/// reference `(40, 0, -9) / 41`, the revolved face's sense true) is the lower solid, its
/// centroid and pole negated (the pin: centroid `z` -1.3179337150237802), so a preference for
/// `+z` cannot pass. With only the face's sense turned, the `-x` half is the one that bounds
/// from outside: its turn above the cut, the `+x` half's below it mirrored (by the same
/// quadrature; volume 120.2, centroid `z` +1.018). The pin turns the shell there instead: the
/// `+x` half's lower part, centroid `z` -1.018, under a cap whose outward normal points down.
#[test]
fn a_tilted_cut_ellipsoid_on_its_whole_ellipse_keeps_its_side_either_side_of_an_ulp() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let (volume, rise, pole) = tilted_cut_truth();
    // The `-x` half's turn above the cut: the `+x` half's below it, mirrored.
    let (other, below) = tilted_cut_part(fmath::atan2(-200.0, 27.0) + PI);
    let other_rise = -below;
    assert!(other_rise > 1.0 && other < volume, "{other} {other_rise}");
    for rim in ["4.79868703504135308", "4.79868703504135219"] {
        let whole = TILTED_CUT_ELLIPSOID.replace("RIM_X", rim).replace(
            "#5=SURFACE_OF_REVOLUTION('',#37,#60)",
            "#5=SURFACE_OF_REVOLUTION('',#8,#60)",
        );
        assert!(whole.contains("('',#8,#60)"), "{rim}: no whole ellipse");
        for (way, mirror) in [("cap down", false), ("mirrored, cap up", true)] {
            let what = format!("rim x {rim}, {way}");
            let text = if mirror {
                mirrored_in_z(&whole).replace(
                    "#33=ADVANCED_FACE('',(#31),#5,.F.)",
                    "#33=ADVANCED_FACE('',(#31),#5,.T.)",
                )
            } else {
                whole.clone()
            };
            let up = if mirror { -1.0 } else { 1.0 };
            let imp = import_with(&text, &opts);
            let b = the_solid(&imp, &what);
            sound(&what, &b.body);
            assert!(
                !b.notes
                    .iter()
                    .any(|n| matches!(n, Note::TurnedShell { .. })),
                "{what}: {:?}",
                b.notes
            );
            let (v, _, c) = measure(&b.body);
            assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
            assert!(
                (c[2] - up * rise).abs() < 1e-9,
                "{what}: centroid z {} vs {}",
                c[2],
                up * rise
            );
            let points: Vec<Point3> = b.body.vertices().map(|v| v.point()).collect();
            assert!(
                points
                    .iter()
                    .any(|p| (*p - Point3::new(0.0, 0.0, up * pole)).length() < 1e-9),
                "{what}: no pole at {}: {points:?}",
                up * pole
            );
            assert!(
                points.iter().all(|p| up * p.z > -1e-9),
                "{what}: a vertex past the cut: {points:?}"
            );
        }
        let what = format!("rim x {rim}, the face's sense turned");
        let turned = whole.replace(
            "#33=ADVANCED_FACE('',(#31),#5,.F.)",
            "#33=ADVANCED_FACE('',(#31),#5,.T.)",
        );
        assert!(turned.contains("#5,.T.)"), "{what}: no sense");
        let imp = import_with(&turned, &opts);
        let b = the_solid(&imp, &what);
        sound(&what, &b.body);
        assert!(
            !b.notes
                .iter()
                .any(|n| matches!(n, Note::TurnedShell { .. })),
            "{what}: {:?}",
            b.notes
        );
        let (v, _, c) = measure(&b.body);
        assert!(rel(v, other) < 1e-9, "{what}: volume {v} vs {other}");
        assert!(
            (c[2] - other_rise).abs() < 1e-9,
            "{what}: centroid z {} vs {other_rise}",
            c[2]
        );
        let points: Vec<Point3> = b.body.vertices().map(|v| v.point()).collect();
        assert!(
            points
                .iter()
                .any(|p| (*p - Point3::new(0.0, 0.0, pole)).length() < 1e-9),
            "{what}: no north pole: {points:?}"
        );
        assert!(
            points.iter().all(|p| p.z > -1e-9),
            "{what}: a vertex below the cut: {points:?}"
        );
    }
}

/// Row PF5811: row PF5745's cut ellipsoid with its seam drawn on the `+y` meridian (an
/// ellipse of semi-axes 5 and 3 in the plane `x = 0`), off the generator's plane. The drawn
/// seam then does not place the turn, which starts where the geometry puts it, on the rim's
/// side (`+x`): the rim crosses the turn's start, and its pcurve runs on past the net's one
/// turn, as on the pin's periodic spline. Truth as row PF5745's: the ball's side, 3/5 of
/// `448 pi / 3`, the spheroid's side by quadrature plus the flat `pi 4 2.4`, the same topology.
/// The pin (probe a04dce878a) builds both orders: volume 89.6 pi, area 222.036917339010.
/// [`TILTED_CUT_ELLIPSOID`] on its whole ellipse (`#8`, no piece written), the rim at `rim`.
fn tilted_whole(rim: &str) -> String {
    let whole = TILTED_CUT_ELLIPSOID.replace("RIM_X", rim).replace(
        "#5=SURFACE_OF_REVOLUTION('',#37,#60)",
        "#5=SURFACE_OF_REVOLUTION('',#8,#60)",
    );
    assert!(whole.contains("('',#8,#60)"), "{rim}: no whole ellipse");
    whole
}

/// The volume and centroid height of the solid turned from the meridian arc of the ellipse
/// `x = ax cos t + bx sin t`, `z = az cos t + bz sin t` (centred on the axis, in the `xz`
/// plane) between its crossing of `z = 0` at `x > 0` and its pole above (Green's theorem in
/// the meridian plane, as [`tilted_cut_part`]: `pi` times the integrals of `x^2 dz` and
/// `x^2 z dz`; Simpson, 2000 steps).
fn upper_part([ax, az, bx, bz]: [f64; 4]) -> (f64, f64) {
    let x = |t: f64| ax * fmath::cos(t) + bx * fmath::sin(t);
    let z = |t: f64| az * fmath::cos(t) + bz * fmath::sin(t);
    let dz = |t: f64| -az * fmath::sin(t) + bz * fmath::cos(t);
    // `z = 0` at `atan2(az, -bz)` and that plus `pi`; the pole `x = 0` likewise.
    let rim = [fmath::atan2(az, -bz), fmath::atan2(az, -bz) + PI]
        .into_iter()
        .find(|&t| x(t) > 0.0)
        .unwrap();
    let pole = [fmath::atan2(ax, -bx), fmath::atan2(ax, -bx) + PI]
        .into_iter()
        .map(|t| rim + (t - rim + PI).rem_euclid(2.0 * PI) - PI)
        .find(|&t| z(t) > 0.0)
        .unwrap();
    let n = 2000_u32;
    let h = (pole - rim) / f64::from(n);
    let simpson = |f: &dyn Fn(f64) -> f64| {
        let w = |i: u32| match i {
            0 => 1.0,
            i if i == n => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        (0..=n)
            .map(|i| w(i) * f(rim + h * f64::from(i)))
            .sum::<f64>()
            * h
            / 3.0
    };
    let volume = PI * simpson(&|t| x(t) * x(t) * dz(t));
    let rise = PI * simpson(&|t| x(t) * x(t) * z(t) * dz(t)) / volume;
    (volume.abs(), rise)
}

/// The one solid of `text`: Full clean, no shell turned; its volume and centroid height.
#[track_caller]
fn upright_solid(text: &str, what: &str) -> (f64, f64) {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(text, &opts);
    let b = the_solid(&imp, what);
    sound(what, &b.body);
    assert!(
        !b.notes
            .iter()
            .any(|n| matches!(n, Note::TurnedShell { .. })),
        "{what}: {:?}",
        b.notes
    );
    let (v, _, c) = measure(&b.body);
    (v, c[2])
}

/// Row PF5745 r8 (t2 1218zzHF, case 1): [`TILTED_CUT_ELLIPSOID`] on its whole ellipse made
/// upright (`#61` along `+-x`, the ellipse `5 x 3` in the `xz` plane) and cut at its equator
/// (`#11`'s radius and `#12`'s `x` 5). Negating `#61` only shifts the ellipse's parameter by
/// `pi`: the same locus, run the same way, the same rim, cap and senses. The cap's outward
/// normal points down, so both files are the upper half-ellipsoid: volume `(2/3) pi 25 x 3 =
/// 50 pi`, centroid `z = 3 x 3 / 8 = 1.125`. The two halves sweep one locus, but their
/// parameterizations give it opposite normals, so the face's sense selects the upper part on
/// one half and the lower on the other; r7 took the generator's own half and turned the shell
/// when it disagreed (`-x`: centroid `-1.125`, `TurnedShell`). The half is now the one that
/// runs from the rim into the region the cap bounds. Also with `#61 = +-(1, 0, 1e-7)` and the
/// rim at `4.999999999999956` (t2's variant), its truth by quadrature ([`upper_part`]).
#[test]
fn an_upright_cut_ellipsoid_is_its_upper_half_whichever_way_its_reference_points() {
    let fifty_pi = 50.0 * PI;
    for (x, rim) in [("1.", "5."), ("-1.", "5.")] {
        let what = format!("#61 = ({x}, 0, 0)");
        let text = tilted_whole(rim)
            .replace(
                "#61=DIRECTION('',(0.97560975609756095,0.,0.21951219512195122))",
                &format!("#61=DIRECTION('',({x},0.,0.))"),
            )
            .replace(
                "#11=CIRCLE('',#4,4.79868703504135308)",
                "#11=CIRCLE('',#4,5.)",
            );
        assert!(
            text.contains(&format!("#61=DIRECTION('',({x},0.,0.))")),
            "{what}: no #61"
        );
        let (v, cz) = upright_solid(&text, &what);
        assert!(rel(v, fifty_pi) < 1e-9, "{what}: volume {v} vs {fifty_pi}");
        assert!((cz - 1.125).abs() < 1e-9, "{what}: centroid z {cz}");
    }
    let rim = "4.999999999999956";
    for sign in [1.0, -1.0] {
        let what = format!("#61 = {sign} (1, 0, 1e-7)");
        let r = if sign > 0.0 {
            "(1.,0.,1.E-07)"
        } else {
            "(-1.,0.,-1.E-07)"
        };
        let text = tilted_whole(rim)
            .replace(
                "#61=DIRECTION('',(0.97560975609756095,0.,0.21951219512195122))",
                &format!("#61=DIRECTION('',{r})"),
            )
            .replace(
                "#11=CIRCLE('',#4,4.79868703504135308)",
                &format!("#11=CIRCLE('',#4,{rim})"),
            );
        assert!(text.contains(r), "{what}: no #61");
        let k = 1.0 / fmath::hypot(1.0, 1e-7);
        let (xx, xz) = (sign * k, sign * 1e-7 * k);
        // `y = z x x` for the placement's `z = (0, 1, 0)`: `(xz, 0, -xx)`.
        let (volume, rise) = upper_part([5.0 * xx, 5.0 * xz, 3.0 * xz, -3.0 * xx]);
        assert!(rel(volume, fifty_pi) < 1e-6 && (rise - 1.125).abs() < 1e-6);
        let (v, cz) = upright_solid(&text, &what);
        assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
        assert!(
            (cz - rise).abs() < 1e-9,
            "{what}: centroid z {cz} vs {rise}"
        );
    }
}

/// [`upright_solid`] for a rim whose arcs are off one circle within the allowance: the one
/// solid of two faces, no shell turned, checked Full: Solid, no findings, nothing unchecked,
/// and at most the one pair undecided there, the cap and the revolved face (faces 0 and 1,
/// `SsiRefused`, the intersector refusing the procedural operand 1; row PF6028; t2 1220zzJK,
/// 1220zzJU): their circle has a closed form where it surely is one touch (row PF12005).
#[track_caller]
fn upright_solid_off_one_circle(text: &str, what: &str) -> (f64, f64) {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = import_with(text, &opts);
    let b = the_solid(&imp, what);
    assert!(
        !b.notes
            .iter()
            .any(|n| matches!(n, Note::TurnedShell { .. })),
        "{what}: {:?}",
        b.notes
    );
    let r = run(|cx| scx_check::check(&b.body, cx, Scope::Full)).unwrap();
    assert!(
        r.class == Class::Solid
            && r.list.is_empty()
            && r.unchecked.is_empty()
            && match r.undecided.as_slice() {
                [] => true,
                [
                    scx_check::Undecided::SsiRefused {
                        a,
                        b,
                        cause: scx_ssi::SsiError::Procedural { operand: 1 },
                    },
                ] => a.index() == 0 && b.index() == 1,
                _ => false,
            },
        "{what}: {r:?}"
    );
    assert_eq!(b.body.faces().count(), 2, "{what}");
    let (v, _, c) = measure(&b.body);
    (v, c[2])
}

/// [`TILTED_CUT_ELLIPSOID`] on its whole ellipse made upright, `#61 = (x, 0, 0)`, cut at its
/// equator (`#11`'s radius and `#12`'s `x` 5): the file of
/// [`an_upright_cut_ellipsoid_is_its_upper_half_whichever_way_its_reference_points`].
fn upright_whole(x: &str) -> String {
    let text = tilted_whole("5.")
        .replace(
            "#61=DIRECTION('',(0.97560975609756095,0.,0.21951219512195122))",
            &format!("#61=DIRECTION('',({x},0.,0.))"),
        )
        .replace(
            "#11=CIRCLE('',#4,4.79868703504135308)",
            "#11=CIRCLE('',#4,5.)",
        );
    assert!(
        text.contains(&format!("#61=DIRECTION('',({x},0.,0.))")) && text.contains("#4,5.)"),
        "{x}: not upright"
    );
    text
}

/// Row PF5745 r9 (t2 1218zzIA): the upright cut ellipsoid of
/// [`upright_whole`] with its shell's faces listed cap first, and with its rim split into two
/// arcs of `#11` (through `(5, 0, 0)` and `(-5, 0, 0)`), on both references: the cap is a
/// disk whose one loop is the whole rim, used against the revolved face's uses, so each is
/// the upper half-ellipsoid, `50 pi` with centroid `z = 1.125`, whichever face is read first.
#[test]
fn an_upright_cut_ellipsoid_is_its_upper_half_cap_first_and_with_its_rim_in_two_arcs() {
    let fifty_pi = 50.0 * PI;
    for x in ["1.", "-1."] {
        let whole = upright_whole(x);
        let cap_first = whole.replace(
            "#34=CLOSED_SHELL('',(#33,#21))",
            "#34=CLOSED_SHELL('',(#21,#33))",
        );
        let split = whole
            .replace(
                "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n#72=CARTESIAN_POINT('',(-5.,0.,0.));\n\
                 #73=VERTEX_POINT('',#72);\n#74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                 #75=ORIENTED_EDGE('',*,*,#74,.T.);\n#77=ORIENTED_EDGE('',*,*,#74,.F.);",
            )
            .replace("#16=EDGE_LOOP('',(#15));", "#16=EDGE_LOOP('',(#15,#75));")
            .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
        assert!(cap_first.contains("(#21,#33)") && split.contains("(#15,#75)"));
        let split_cap_first = split.replace(
            "#34=CLOSED_SHELL('',(#33,#21))",
            "#34=CLOSED_SHELL('',(#21,#33))",
        );
        for (which, text) in [
            ("cap first", &cap_first),
            ("rim in two arcs", &split),
            ("rim in two arcs, cap first", &split_cap_first),
        ] {
            let what = format!("#61 = ({x}, 0, 0), {which}");
            let (v, cz) = upright_solid(text, &what);
            assert!(rel(v, fifty_pi) < 1e-9, "{what}: volume {v} vs {fifty_pi}");
            assert!((cz - 1.125).abs() < 1e-9, "{what}: centroid z {cz}");
        }
    }
}

/// Row PF5745 r9 (t2 1218zzIA, the rim's reading): [`upright_whole`] with its rim `#11` written
/// as a rational quadratic B-spline circle of three `120` degree arcs (middle weights `1/2`)
/// whose knots `0, 0.1, 0.2, 1` crowd the first two arcs into a fifth of the parameter, so
/// the first quarter of it runs past `240` degrees (t2 1220zzIS's knots; r9's `0.3, 0.35`
/// kept the first quarter in the first arc). A rim is read only from a circle the edge's
/// curve is, so this is either read as that circle (the upper half-ellipsoid, `50 pi`,
/// centroid `1.125`) or refused (`EitherHalf`); never the other half.
#[test]
fn an_upright_cut_ellipsoid_whose_rim_is_a_nonuniform_rational_circle_is_never_its_lower_half() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let s3 = 8.660_254_037_844_386;
    let h3 = 4.330_127_018_922_193;
    for x in ["1.", "-1."] {
        let text = upright_whole(x).replace(
            "#11=CIRCLE('',#4,5.);",
            &format!(
                "#81=CARTESIAN_POINT('',(5.,0.,0.));\n#82=CARTESIAN_POINT('',(5.,{s3},0.));\n\
                 #83=CARTESIAN_POINT('',(-2.5,{h3},0.));\n#84=CARTESIAN_POINT('',(-10.,0.,0.));\n\
                 #85=CARTESIAN_POINT('',(-2.5,-{h3},0.));\n#86=CARTESIAN_POINT('',(5.,-{s3},0.));\n\
                 #11=(BOUNDED_CURVE() B_SPLINE_CURVE(2,(#81,#82,#83,#84,#85,#86,#81),\
                 .CIRCULAR_ARC.,.T.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,2,2,3),(0.,0.1,0.2,1.),\
                 .UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() \
                 RATIONAL_B_SPLINE_CURVE((1.,0.5,1.,0.5,1.,0.5,1.)) REPRESENTATION_ITEM(''));"
            ),
        );
        assert!(text.contains("(0.,0.1,0.2,1.)"), "{x}: no spline rim");
        let what = format!("#61 = ({x}, 0, 0), rational rim");
        let ex = exchange(&text);
        let r = read(&ex, &opts).unwrap();
        let doc = Document::default();
        let settings = Settings::new();
        let stop = Stop::new();
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match build(&ex, &r.bodies[0], &mut cx) {
            Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
            Err(e) => panic!("{what}: {e}"),
            Ok(b) => {
                let (v, _, c) = measure(&b.body);
                assert!(rel(v, 50.0 * PI) < 1e-9, "{what}: volume {v}");
                assert!((c[2] - 1.125).abs() < 1e-9, "{what}: centroid z {}", c[2]);
            }
        }
    }
}

/// Row PF5745 r10 (t2 1220zzIS, rim order): the two-arc rim of
/// [`an_upright_cut_ellipsoid_is_its_upper_half_cap_first_and_with_its_rim_in_two_arcs`]
/// with its second vertex `#72` at `x = -(5 + d)` and its second arc `#74` on its own circle,
/// centred at `(-d, 0, 0)`, radius `5 + d`, square to the axis and run forward: its first
/// point is `5 + 2d` off the axis. The rim loop `#16` starts at either arc, the cap's loop
/// as written. For `d` within the accuracy (`1e-5`) every arc is within it of one common
/// rim, so each order is the upper half-ellipsoid (to `d`); r9 read the rim from the first
/// arc only and refused one order at `d = 6e-6` and `9e-6` (t2's table). Off one circle the
/// Full check leaves the cap's meeting with the revolved face undecided
/// ([`upright_solid_off_one_circle`]).
#[test]
fn an_upright_cut_ellipsoid_whose_rim_arcs_are_near_one_circle_is_its_upper_half_from_either_arc() {
    let fifty_pi = 50.0 * PI;
    for d in [0.0, 4e-6, 6e-6, 9e-6] {
        let text = upright_whole("1.")
            .replace(
                "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                &format!(
                    "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n#72=CARTESIAN_POINT('',({x:.12},0.,0.));\n\
                     #73=VERTEX_POINT('',#72);\n#91=CARTESIAN_POINT('',({o:.12},0.,0.));\n\
                     #92=AXIS2_PLACEMENT_3D('',#91,#2,#3);\n#93=CIRCLE('',#92,{r:.12});\n\
                     #74=EDGE_CURVE('',#73,#13,#93,.T.);\n\
                     #75=ORIENTED_EDGE('',*,*,#74,.T.);\n#77=ORIENTED_EDGE('',*,*,#74,.F.);",
                    x = -(5.0 + d),
                    o = -d,
                    r = 5.0 + d
                ),
            )
            .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
        assert!(text.contains("#93=CIRCLE"), "{d}: no second arc");
        for order in ["(#15,#75)", "(#75,#15)"] {
            let what = format!("d {d:e}, rim loop {order}");
            let file = text.replace(
                "#16=EDGE_LOOP('',(#15));",
                &format!("#16=EDGE_LOOP('',{order});"),
            );
            assert!(file.contains(order), "{what}");
            let (v, cz) = if d == 0.0 {
                upright_solid(&file, &what)
            } else {
                upright_solid_off_one_circle(&file, &what)
            };
            assert!(rel(v, fifty_pi) < 1e-5, "{what}: volume {v} vs {fifty_pi}");
            assert!((cz - 1.125).abs() < 1e-5, "{what}: centroid z {cz}");
        }
    }
}

/// Row PF5745 r11 (t2 1220zzJK, a tilted disk): the two-arc rim of
/// [`an_upright_cut_ellipsoid_is_its_upper_half_cap_first_and_with_its_rim_in_two_arcs`],
/// both arcs on `#11` (radius 5 about the origin), with `#4` tilted to normal
/// `(1.4e-6, 0, 1)` (reference `(1, 0, -1.4e-6)`) and the vertices on it (`#12` at
/// `(5, 0, -7e-6)`, `#72` at `(-5, 0, 7e-6)`); the cap's plane `#20` on the same directions
/// through `(0, 0, g)`. The arcs lie within `7e-6` of the horizontal common rim. With
/// `g = 0` the cap holds the whole common circle (`5 x 1.4e-6`), and both starting arcs and
/// both references are the upper half-ellipsoid. With `g = +-5e-6` the common circle, which
/// no edge is on, reaches `1.2e-5` from the plane, so the disk does not decide; but each arc is
/// `5e-6` from the plane and on the ellipsoid within `7e-6`, so the whole solid is inside the
/// ellipsoid, and that does (row PF7601): the same upper half, less `25 pi g`. Before, both
/// orders were refused here, and r10 refused one order or the other (t2's table).
#[test]
fn a_cut_ellipsoid_on_a_tilted_cap_is_decided_alike_from_either_arc() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for x in ["1.", "-1."] {
        for g in ["0.", "5.E-06", "-5.E-06"] {
            let text = upright_whole(x)
                .replace(
                    "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
                    "#4=AXIS2_PLACEMENT_3D('',#1,#94,#95);\n\
                     #94=DIRECTION('',(1.4E-06,0.,1.));\n#95=DIRECTION('',(1.,0.,-1.4E-06));",
                )
                .replace(
                    "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                    "#12=CARTESIAN_POINT('',(5.,0.,-7.E-06));",
                )
                .replace(
                    "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                    "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n\
                     #72=CARTESIAN_POINT('',(-5.,0.,7.E-06));\n#73=VERTEX_POINT('',#72);\n\
                     #74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                     #75=ORIENTED_EDGE('',*,*,#74,.T.);\n#77=ORIENTED_EDGE('',*,*,#74,.F.);",
                )
                .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));")
                .replace(
                    "#20=PLANE('',#4);",
                    &format!(
                        "#20=PLANE('',#97);\n#96=CARTESIAN_POINT('',(0.,0.,{g}));\n\
                         #97=AXIS2_PLACEMENT_3D('',#96,#94,#95);"
                    ),
                );
            assert!(
                text.contains("#94,#95);\n#94")
                    && text.contains("(5.,0.,-7.E-06)")
                    && text.contains("#73=VERTEX_POINT")
                    && text.contains("(#77,#17)")
                    && text.contains("#20=PLANE('',#97)"),
                "{x} {g}: not tilted"
            );
            for order in ["(#15,#75)", "(#75,#15)"] {
                let what = format!("#61 = ({x}, 0, 0), g {g}, rim loop {order}");
                let file = text.replace(
                    "#16=EDGE_LOOP('',(#15));",
                    &format!("#16=EDGE_LOOP('',{order});"),
                );
                assert!(file.contains(order), "{what}");
                if g == "0." {
                    let (v, cz) = upright_solid(&file, &what);
                    assert!(rel(v, 50.0 * PI) < 1e-5, "{what}: volume {v}");
                    assert!((cz - 1.125).abs() < 1e-5, "{what}: centroid z {cz}");
                    continue;
                }
                let imp = import_with(&file, &opts);
                let b = the_solid(&imp, &what);
                assert!(
                    !b.notes
                        .iter()
                        .any(|n| matches!(n, Note::TurnedShell { .. })),
                    "{what}: {:?}",
                    b.notes
                );
                let r = run(|cx| scx_check::check(&b.body, cx, Scope::Full)).unwrap();
                assert!(
                    r.class == Class::Solid && r.list.is_empty() && r.unchecked.is_empty(),
                    "{what}: {r:?}"
                );
                let (v, _, c) = measure(&b.body);
                let want = PI * (50.0 - 25.0 * g.parse::<f64>().unwrap());
                assert!((v - want).abs() < 1e-3, "{what}: volume {v} of {want}");
                assert!((c[2] - 1.125).abs() < 1e-5, "{what}: centroid z {}", c[2]);
            }
        }
    }
}

/// Row PF5745 r12 (t2 1220zzJU, the rim's encodings): the tilted rim of
/// [`a_cut_ellipsoid_on_a_tilted_cap_is_decided_alike_from_either_arc`] (`#11` about `#4`,
/// normal `(1.4e-6, 0, 1)`) and the cap's plane through the origin, written four ways: one
/// closed edge from `(0, 5, 0)`, one from `(5, 0, -7e-6)`, two arcs split there and at
/// `(0, -5, 0)`, two arcs split at the diagonals `+-(3.5355, 3.5355, -4.95e-6)`, each loop
/// from either arc. On the cap tilted the other way (`#97` normal `(-1e-6, 0, 1)`) the rim
/// reaches `5 x 2.4e-6 = 1.2e-5` off it at `+-x`, past the allowance, so every encoding is
/// refused (`EitherHalf`); r11 asked only the points its edges gave and built the first and
/// the fourth. On the cap on `#4`'s own directions every encoding is the upper half, checked
/// Full: clean for a closed edge; a split rim may leave the cap and revolved-face pair
/// undecided, the intersector unresolved (row PF6028).
#[test]
fn a_cut_ellipsoid_on_a_tilted_cap_is_decided_alike_however_its_rim_is_split() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let (dx, dy, dz) = (
        "3.535533905929273",
        "3.535533905932738",
        "4.949747468300982E-06",
    );
    let encodings = [
        ("closed from (0, 5, 0)", "(0.,5.,0.)", None),
        ("closed from (5, 0, -7e-6)", "(5.,0.,-7.E-06)", None),
        ("split at +-y", "(0.,5.,0.)", Some("(0.,-5.,0.)".to_owned())),
        (
            "split at the diagonals",
            &*format!("({dx},{dy},-{dz})"),
            Some(format!("(-{dx},-{dy},{dz})")),
        ),
    ];
    for x in ["1.", "-1."] {
        for (cap, directions) in [("tilted against", "#98,#99"), ("on the rim's", "#94,#95")] {
            let base = upright_whole(x)
                .replace(
                    "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
                    "#4=AXIS2_PLACEMENT_3D('',#1,#94,#95);\n\
                     #94=DIRECTION('',(1.4E-06,0.,1.));\n#95=DIRECTION('',(1.,0.,-1.4E-06));",
                )
                .replace(
                    "#20=PLANE('',#4);",
                    &format!(
                        "#20=PLANE('',#97);\n#96=CARTESIAN_POINT('',(0.,0.,0.));\n\
                         #97=AXIS2_PLACEMENT_3D('',#96,{directions});\n\
                         #98=DIRECTION('',(-1.E-06,0.,1.));\n#99=DIRECTION('',(1.,0.,1.E-06));"
                    ),
                );
            assert!(base.contains("#94,#95);\n#94") && base.contains("#20=PLANE('',#97)"));
            for (how, start, other) in &encodings {
                let text = base.replace(
                    "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                    &format!("#12=CARTESIAN_POINT('',{start});"),
                );
                assert!(
                    text.contains(&format!("#12=CARTESIAN_POINT('',{start})")),
                    "{how}"
                );
                let files: Vec<(String, String)> = match other {
                    None => vec![(String::new(), text)],
                    Some(other) => {
                        let split = text
                            .replace(
                                "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                                &format!(
                                    "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n\
                                     #72=CARTESIAN_POINT('',{other});\n\
                                     #73=VERTEX_POINT('',#72);\n\
                                     #74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                                     #75=ORIENTED_EDGE('',*,*,#74,.T.);\n\
                                     #77=ORIENTED_EDGE('',*,*,#74,.F.);"
                                ),
                            )
                            .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
                        assert!(split.contains("(#77,#17)"), "{how}");
                        ["(#15,#75)", "(#75,#15)"]
                            .into_iter()
                            .map(|order| {
                                (
                                    format!(", rim loop {order}"),
                                    split.replace(
                                        "#16=EDGE_LOOP('',(#15));",
                                        &format!("#16=EDGE_LOOP('',{order});"),
                                    ),
                                )
                            })
                            .collect()
                    }
                };
                for (order, file) in files {
                    let what = format!("#61 = ({x}, 0, 0), cap {cap} tilt, {how}{order}");
                    if directions == "#94,#95" {
                        // Full: clean for one closed edge; split (at `+-y` or the diagonals), the
                        // cap and the revolved face's one pair may be left undecided, the
                        // intersector unresolved at `(0, +-5, 0)` (PF6028).
                        let imp = import_with(&file, &opts);
                        let b = the_solid(&imp, &what);
                        assert!(
                            !b.notes
                                .iter()
                                .any(|n| matches!(n, Note::TurnedShell { .. })),
                            "{what}: {:?}",
                            b.notes
                        );
                        let r = run(|cx| scx_check::check(&b.body, cx, Scope::Full)).unwrap();
                        assert!(
                            r.class == Class::Solid
                                && r.list.is_empty()
                                && r.unchecked.is_empty()
                                && match r.undecided.as_slice() {
                                    [] => true,
                                    [
                                        scx_check::Undecided::SsiRefused {
                                            a: fa,
                                            b: fb,
                                            cause: scx_ssi::SsiError::Unresolved { .. },
                                        },
                                    ] =>
                                        how.starts_with("split")
                                            && fa.index() == 0
                                            && fb.index() == 1,
                                    _ => false,
                                },
                            "{what}: {r:?}"
                        );
                        let (v, _, c) = measure(&b.body);
                        let cz = c[2];
                        assert!(rel(v, 50.0 * PI) < 1e-5, "{what}: volume {v}");
                        assert!((cz - 1.125).abs() < 1e-5, "{what}: centroid z {cz}");
                        continue;
                    }
                    let ex = exchange(&file);
                    let r = read(&ex, &opts).unwrap();
                    let doc = Document::default();
                    let settings = Settings::new();
                    let stop = Stop::new();
                    let mut scratch = Scratch::default();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    match build(&ex, &r.bodies[0], &mut cx) {
                        Err(BuildError::EitherHalf { face, .. }) => {
                            assert_eq!(face, 33, "{what}");
                        }
                        Err(e) => panic!("{what}: {e}"),
                        Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
                    }
                }
            }
        }
    }
}

/// Row PF5745 r13 (t2 1220zzKN, a rim far from the origin): the tilted rim of
/// [`a_cut_ellipsoid_on_a_tilted_cap_is_decided_alike_however_its_rim_is_split`] with the
/// whole part moved to `z = 10000` (`#1`, and the cap's `#96`) and the cap tilted
/// `-5.9999995e-7` (`#98`, `#99`): the rim's whole circle reaches just within the allowance of
/// the cap, `5 x (1.4e-6 + 6e-7)`. Written as one closed edge from `(0, 5, 10000)`, or split
/// there and at `(0, -5, 10000)` from either arc, on both references, it is the upper
/// half-ellipsoid; r12 also asked the plane at the split arcs' middles made in world space,
/// where `10000 - (10000 - 7e-6)` rounds past the allowance, and refused the split. Written as
/// one closed edge from its written vertex `(5, 0, 9999.999993)`, whose stored point is past
/// the allowance off the cap, it is refused (`EitherHalf`).
#[test]
fn a_cut_ellipsoid_far_from_the_origin_is_decided_alike_however_its_rim_is_split() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for x in ["1.", "-1."] {
        let base = upright_whole(x)
            .replace(
                "#1=CARTESIAN_POINT('',(0.,0.,0.));",
                "#1=CARTESIAN_POINT('',(0.,0.,10000.));",
            )
            .replace(
                "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
                "#4=AXIS2_PLACEMENT_3D('',#1,#94,#95);\n\
                 #94=DIRECTION('',(1.4E-06,0.,1.));\n#95=DIRECTION('',(1.,0.,-1.4E-06));",
            )
            .replace(
                "#20=PLANE('',#4);",
                "#20=PLANE('',#97);\n#96=CARTESIAN_POINT('',(0.,0.,10000.));\n\
                 #97=AXIS2_PLACEMENT_3D('',#96,#98,#99);\n\
                 #98=DIRECTION('',(-5.9999995E-07,0.,1.));\n\
                 #99=DIRECTION('',(1.,0.,5.9999995E-07));",
            );
        assert!(
            base.contains("#1=CARTESIAN_POINT('',(0.,0.,10000.))"),
            "{x}: not moved"
        );
        assert!(
            base.contains("#97=AXIS2_PLACEMENT_3D('',#96,#98,#99)"),
            "{x}: no cap"
        );
        let from = |start: &str| {
            let text = base.replace(
                "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                &format!("#12=CARTESIAN_POINT('',{start});"),
            );
            assert!(
                text.contains(&format!("#12=CARTESIAN_POINT('',{start})")),
                "{start}"
            );
            text
        };
        let closed = from("(0.,5.,10000.)");
        let split = closed
            .replace(
                "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n\
                 #72=CARTESIAN_POINT('',(0.,-5.,10000.));\n#73=VERTEX_POINT('',#72);\n\
                 #74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                 #75=ORIENTED_EDGE('',*,*,#74,.T.);\n#77=ORIENTED_EDGE('',*,*,#74,.F.);",
            )
            .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
        assert!(split.contains("(#77,#17)"), "{x}: not split");
        let mut builds = vec![(format!("#61 = ({x}, 0, 0), closed from +y"), closed)];
        for order in ["(#15,#75)", "(#75,#15)"] {
            builds.push((
                format!("#61 = ({x}, 0, 0), split at +-y, rim loop {order}"),
                split.replace(
                    "#16=EDGE_LOOP('',(#15));",
                    &format!("#16=EDGE_LOOP('',{order});"),
                ),
            ));
        }
        for (what, file) in &builds {
            let imp = import_with(file, &opts);
            let b = the_solid(&imp, what);
            assert!(
                !b.notes
                    .iter()
                    .any(|n| matches!(n, Note::TurnedShell { .. })),
                "{what}: {:?}",
                b.notes
            );
            let (v, _, c) = measure(&b.body);
            assert!(rel(v, 50.0 * PI) < 1e-5, "{what}: volume {v}");
            assert!(
                (c[2] - 10001.125).abs() < 1e-5,
                "{what}: centroid z {}",
                c[2]
            );
        }
        let what = format!("#61 = ({x}, 0, 0), closed from (5, 0, 9999.999993)");
        let file = from("(5.,0.,9999.999993)");
        let ex = exchange(&file);
        let r = read(&ex, &opts).unwrap();
        let doc = Document::default();
        let settings = Settings::new();
        let stop = Stop::new();
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match build(&ex, &r.bodies[0], &mut cx) {
            Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
            Err(e) => panic!("{what}: {e}"),
            Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
        }
    }
}

/// Row PF5745 r14 (t2 1220zzKS, the crossing asked by height and radius): [`upright_whole`]
/// moved to `y = C` (`#1`, so the axis, the ellipse and the cap), for `C` 0 and 50000, its
/// rim `#11` of radius `4.9999900000001`, within the allowance `1e-5` of the conic's 5, with
/// its vertex at `4.999995`. Written as one closed edge from its vertex on `x` or on `y`, or
/// split there into a quarter and three quarters in either loop order, on both references,
/// it is the upper half-ellipsoid: the half is asked once, at the common rim's height and
/// radius over the axis's point, so no vertex's azimuth (whose world `y` rounds at 50000) has
/// a say. Its control, the rim of radius `5.000012`, past the allowance of the conic though
/// its vertex at `5.000006` is within it of both, is refused (`EitherHalf`) in every encoding.
/// The rim `4.99999000001`, `1e-11` inside, builds alike too (t2 1220zzL6).
#[test]
fn a_cut_ellipsoid_far_along_y_is_decided_alike_from_either_vertex() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for x in ["1.", "-1."] {
        for c in [0.0_f64, 50000.0] {
            for (radius, at, fits) in [
                ("4.9999900000001", 4.999995, true),
                ("4.99999000001", 4.999995, true),
                ("5.000012", 5.000006, false),
            ] {
                let base = upright_whole(x)
                    .replace(
                        "#1=CARTESIAN_POINT('',(0.,0.,0.));",
                        &format!("#1=CARTESIAN_POINT('',(0.,{c:.12},0.));"),
                    )
                    .replace(
                        "#11=CIRCLE('',#4,5.);",
                        &format!("#11=CIRCLE('',#4,{radius});"),
                    );
                assert!(base.contains(&format!("#4,{radius})")), "{x} {c}: radius");
                let on_x = format!("({at:.12},{c:.12},0.)");
                let on_y = format!("(0.,{:.12},0.)", c + at);
                let from = |start: &str| {
                    let text = base.replace(
                        "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                        &format!("#12=CARTESIAN_POINT('',{start});"),
                    );
                    assert!(
                        text.contains(&format!("#12=CARTESIAN_POINT('',{start})")),
                        "{start}"
                    );
                    text
                };
                let split = from(&on_x)
                    .replace(
                        "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                        &format!(
                            "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n\
                             #72=CARTESIAN_POINT('',{on_y});\n#73=VERTEX_POINT('',#72);\n\
                             #74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                             #75=ORIENTED_EDGE('',*,*,#74,.T.);\n\
                             #77=ORIENTED_EDGE('',*,*,#74,.F.);"
                        ),
                    )
                    .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
                assert!(split.contains("(#77,#17)"), "{x} {c}: not split");
                let mut builds = vec![
                    (
                        format!("#61 = ({x}, 0, 0), C {c}, rim {radius} closed from x"),
                        from(&on_x),
                    ),
                    (
                        format!("#61 = ({x}, 0, 0), C {c}, rim {radius} closed from y"),
                        from(&on_y),
                    ),
                ];
                for order in ["(#15,#75)", "(#75,#15)"] {
                    builds.push((
                        format!("#61 = ({x}, 0, 0), C {c}, rim {radius} split at x, y, {order}"),
                        split.replace(
                            "#16=EDGE_LOOP('',(#15));",
                            &format!("#16=EDGE_LOOP('',{order});"),
                        ),
                    ));
                }
                for (what, file) in &builds {
                    if fits {
                        let imp = import_with(file, &opts);
                        let b = the_solid(&imp, what);
                        assert!(
                            !b.notes
                                .iter()
                                .any(|n| matches!(n, Note::TurnedShell { .. })),
                            "{what}: {:?}",
                            b.notes
                        );
                        let (v, _, m) = measure(&b.body);
                        assert!(rel(v, 50.0 * PI) < 1e-4, "{what}: volume {v}");
                        assert!((m[1] - c).abs() < 1e-3, "{what}: centroid y {}", m[1]);
                        assert!((m[2] - 1.125).abs() < 1e-4, "{what}: centroid z {}", m[2]);
                        continue;
                    }
                    let ex = exchange(file);
                    let r = read(&ex, &opts).unwrap();
                    let doc = Document::default();
                    let settings = Settings::new();
                    let stop = Stop::new();
                    let mut scratch = Scratch::default();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    match build(&ex, &r.bodies[0], &mut cx) {
                        Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
                        Err(e) => panic!("{what}: {e}"),
                        Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
                    }
                }
            }
        }
    }
}

/// Row PF5745 r15 (t2 1220zzKY, the side read relative to the axis): [`upright_whole`] moved
/// to `x = C` (`#1`, so the axis, the ellipse and the cap), for `C` 0 and 50000, its rim `#11`
/// of radius 5, written from `X = (C + 5, 0, 0)` or from `Y = (C, 4.9999900000001, 0)`, within
/// the allowance `1e-5` of the circle and the conic. Closed from either, or split at both
/// into a quarter and three quarters in either loop order, on both references, it is the
/// upper half-ellipsoid: centroid `z = +1.125`, its shell not turned. r14 turned `Y` onto each
/// meridian as a world point, where at `C = 50000` the gap `9.99999990014544e-6` rounds to
/// `1.0000003385357559e-5`, so neither half held it and, on the `-x` reference, the face was
/// made on the lower half (`-1.125`, `TurnedShell`, the same volume) without the disk's vote.
#[test]
fn a_cut_ellipsoid_far_along_x_is_its_upper_half_from_either_vertex() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for x in ["1.", "-1."] {
        for c in [0.0_f64, 50000.0] {
            let base = upright_whole(x).replace(
                "#1=CARTESIAN_POINT('',(0.,0.,0.));",
                &format!("#1=CARTESIAN_POINT('',({c:.1},0.,0.));"),
            );
            assert!(
                base.contains(&format!("#1=CARTESIAN_POINT('',({c:.1},0.,0.))")),
                "{x} {c}: not moved"
            );
            let on_x = format!("({:.1},0.,0.)", c + 5.0);
            let on_y = format!("({c:.1},4.9999900000001,0.)");
            let from = |start: &str| {
                let text = base.replace(
                    "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                    &format!("#12=CARTESIAN_POINT('',{start});"),
                );
                assert!(
                    text.contains(&format!("#12=CARTESIAN_POINT('',{start})")),
                    "{start}"
                );
                text
            };
            let split = from(&on_x)
                .replace(
                    "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                    &format!(
                        "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n\
                         #72=CARTESIAN_POINT('',{on_y});\n#73=VERTEX_POINT('',#72);\n\
                         #74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                         #75=ORIENTED_EDGE('',*,*,#74,.T.);\n\
                         #77=ORIENTED_EDGE('',*,*,#74,.F.);"
                    ),
                )
                .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
            assert!(split.contains("(#77,#17)"), "{x} {c}: not split");
            let mut builds = vec![
                (
                    format!("#61 = ({x}, 0, 0), C {c}, closed from X"),
                    from(&on_x),
                ),
                (
                    format!("#61 = ({x}, 0, 0), C {c}, closed from Y"),
                    from(&on_y),
                ),
            ];
            for order in ["(#15,#75)", "(#75,#15)"] {
                builds.push((
                    format!("#61 = ({x}, 0, 0), C {c}, split at X, Y, {order}"),
                    split.replace(
                        "#16=EDGE_LOOP('',(#15));",
                        &format!("#16=EDGE_LOOP('',{order});"),
                    ),
                ));
            }
            for (what, file) in &builds {
                let imp = import_with(file, &opts);
                let b = the_solid(&imp, what);
                assert!(
                    !b.notes
                        .iter()
                        .any(|n| matches!(n, Note::TurnedShell { .. })),
                    "{what}: {:?}",
                    b.notes
                );
                let (v, _, m) = measure(&b.body);
                assert!(rel(v, 50.0 * PI) < 1e-4, "{what}: volume {v}");
                assert!((m[0] - c).abs() < 1e-3, "{what}: centroid x {}", m[0]);
                assert!(m[2] > 0.0, "{what}: the lower half, centroid z {}", m[2]);
                assert!((m[2] - 1.125).abs() < 1e-4, "{what}: centroid z {}", m[2]);
            }
        }
    }
}

/// Row PF5745 r16 (t2 1220zzKZ, a tie at the allowance): [`upright_whole`] with `#11` of radius
/// 5 at `x = C` (`#1`), written from `X = (C + 5, 0, 0)` or from `Y = (C, y, 0)`, `y` within
/// three units in the last place of `4.99999`, the edge of the allowance `1e-5` of the circle and
/// the conic. Its meridian `#61` is `+-x`, or turned about `z`: `#6 = (-12, 5, 0)` with `#61 =
/// (-5, -12, 0)` or `(5, 12, 0)`. Closed from either, or split at both in either loop order,
/// for `C` 0 and 50000, it is the upper half-ellipsoid: centroid `z = +1.125`, its shell not
/// turned. r15 read `Y` at `4.99999` on the turned meridian as just past the allowance of both
/// halves (its vectors round apart by `5e-15`), so the face was made on the half nearer by
/// rounding, the lower one, without the disk's vote; one place on, `4.999990000000001`, both
/// halves held it and the disk chose the upper.
#[test]
fn a_cut_ellipsoid_is_its_upper_half_wherever_at_the_allowance_its_vertex_lies() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let meridians = [
        ("+x", "(0.,1.,0.)", "(1.,0.,0.)"),
        ("-x", "(0.,1.,0.)", "(-1.,0.,0.)"),
        ("turned", "(-12.,5.,0.)", "(-5.,-12.,0.)"),
        ("turned back", "(-12.,5.,0.)", "(5.,12.,0.)"),
    ];
    let edge = 4.99999_f64;
    for (name, six, sixty_one) in meridians {
        let turned = upright_whole("1.")
            .replace(
                "#6=DIRECTION('',(0.,1.,0.));",
                &format!("#6=DIRECTION('',{six});"),
            )
            .replace(
                "#61=DIRECTION('',(1.,0.,0.))",
                &format!("#61=DIRECTION('',{sixty_one})"),
            );
        assert!(
            turned.contains(&format!("#6=DIRECTION('',{six});"))
                && turned.contains(&format!("#61=DIRECTION('',{sixty_one})")),
            "{name}: not turned"
        );
        for c in [0.0_f64, 50000.0] {
            let base = turned.replace(
                "#1=CARTESIAN_POINT('',(0.,0.,0.));",
                &format!("#1=CARTESIAN_POINT('',({c:.1},0.,0.));"),
            );
            assert!(
                base.contains(&format!("#1=CARTESIAN_POINT('',({c:.1},0.,0.))")),
                "{name} {c}: not moved"
            );
            for k in -3_i64..=3 {
                let y = f64::from_bits(edge.to_bits().wrapping_add_signed(k));
                let on_x = format!("({:.1},0.,0.)", c + 5.0);
                let on_y = format!("({c:.1},{y:?},0.)");
                let from = |start: &str| {
                    let text = base.replace(
                        "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                        &format!("#12=CARTESIAN_POINT('',{start});"),
                    );
                    assert!(
                        text.contains(&format!("#12=CARTESIAN_POINT('',{start})")),
                        "{start}"
                    );
                    text
                };
                let split = from(&on_x)
                    .replace(
                        "#14=EDGE_CURVE('',#13,#13,#11,.T.);",
                        &format!(
                            "#14=EDGE_CURVE('',#13,#73,#11,.T.);\n\
                             #72=CARTESIAN_POINT('',{on_y});\n#73=VERTEX_POINT('',#72);\n\
                             #74=EDGE_CURVE('',#73,#13,#11,.T.);\n\
                             #75=ORIENTED_EDGE('',*,*,#74,.T.);\n\
                             #77=ORIENTED_EDGE('',*,*,#74,.F.);"
                        ),
                    )
                    .replace("#18=EDGE_LOOP('',(#17));", "#18=EDGE_LOOP('',(#77,#17));");
                assert!(split.contains("(#77,#17)"), "{name} {c}: not split");
                let mut builds = vec![
                    (
                        format!("{name}, C {c}, y {y:?}, closed from X"),
                        from(&on_x),
                    ),
                    (
                        format!("{name}, C {c}, y {y:?}, closed from Y"),
                        from(&on_y),
                    ),
                ];
                for order in ["(#15,#75)", "(#75,#15)"] {
                    builds.push((
                        format!("{name}, C {c}, y {y:?}, split at X, Y, {order}"),
                        split.replace(
                            "#16=EDGE_LOOP('',(#15));",
                            &format!("#16=EDGE_LOOP('',{order});"),
                        ),
                    ));
                }
                for (what, file) in &builds {
                    let imp = import_with(file, &opts);
                    let b = the_solid(&imp, what);
                    assert!(
                        !b.notes
                            .iter()
                            .any(|n| matches!(n, Note::TurnedShell { .. })),
                        "{what}: {:?}",
                        b.notes
                    );
                    let (v, _, m) = measure(&b.body);
                    assert!(rel(v, 50.0 * PI) < 1e-4, "{what}: volume {v}");
                    assert!((m[0] - c).abs() < 1e-3, "{what}: centroid x {}", m[0]);
                    assert!(m[2] > 0.0, "{what}: the lower half, centroid z {}", m[2]);
                    assert!((m[2] - 1.125).abs() < 1e-4, "{what}: centroid z {}", m[2]);
                }
            }
        }
    }
}

/// Row PF5745 r17 (t2 1220zzL1, the axis written far along itself): the axis `#60` placed at
/// `#90 = (0, 0, C)` for `C` 0, 50000, 20000000 and 200000000, the conic, rim, cap and
/// senses as written. On [`tilted_whole`] with its cap at `z = h` (`#4` at `#91`), the rim the
/// circle of radius `R` there, written from `(R, 0, h)` or `1e-6` inside it, is on one half
/// only (the other's radius there is `256 h / 365`, just past the allowance, away): each
/// placement is the same clean upper solid, no shell turned, nothing fitted. On
/// [`upright_whole`], the rim at the conic's equator (radius 5, and `4.9999900000001` from
/// `4.999995`) is the same upper half-ellipsoid; a rim past the allowance of the conic,
/// `5.0000100005` from `5.000005` and `5.000012` from `5.000006`, is refused (`EitherHalf`) at
/// every placement. r16's slack grew with the axis point's distance from the conic.
#[test]
fn a_cut_ellipsoid_is_decided_alike_wherever_its_axis_is_written() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let placed = |text: &str, c: &str| {
        let t = text.replace(
            "#60=AXIS1_PLACEMENT('',#1,#2);",
            &format!("#60=AXIS1_PLACEMENT('',#90,#2);\n#90=CARTESIAN_POINT('',(0.,0.,{c}));"),
        );
        assert!(t.contains("('',#90,#2)"), "{c}: not placed");
        t
    };
    let tilted = |h: &str, r: &str, at: &str| {
        let t = tilted_whole(at)
            .replace(
                &format!("#12=CARTESIAN_POINT('',({at},0.,0.));"),
                &format!("#12=CARTESIAN_POINT('',({at},0.,{h}));"),
            )
            .replace(
                "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
                &format!(
                    "#4=AXIS2_PLACEMENT_3D('',#91,#2,#3);\n#91=CARTESIAN_POINT('',(0.,0.,{h}));"
                ),
            )
            .replace(
                "#11=CIRCLE('',#4,4.79868703504135308)",
                &format!("#11=CIRCLE('',#4,{r})"),
            );
        assert!(
            t.contains(&format!("({at},0.,{h})"))
                && t.contains("('',#91,#2,#3)")
                && t.contains(&format!("#4,{r})")),
            "{h} {r}: not tilted"
        );
        t
    };
    let upright = |r: &str, at: &str| {
        let t = upright_whole("1.")
            .replace("#11=CIRCLE('',#4,5.)", &format!("#11=CIRCLE('',#4,{r})"))
            .replace(
                "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                &format!("#12=CARTESIAN_POINT('',({at},0.,0.));"),
            );
        assert!(
            t.contains(&format!("#4,{r})"))
                && t.contains(&format!("#12=CARTESIAN_POINT('',({at},0.,0.))")),
            "{r}: not set"
        );
        t
    };
    let valid = [
        (
            "tilted, rim from (R, 0, h)",
            tilted(
                "0.000014259238281250004",
                "4.798692035491425",
                "4.798692035491425",
            ),
        ),
        (
            "tilted, rim from 1e-6 inside",
            tilted(
                "0.000015683610189257817",
                "4.798692534986717",
                "4.798691534986717",
            ),
        ),
        ("upright, rim 5", upright("5.", "5.")),
        (
            "upright, rim 4.9999900000001",
            upright("4.9999900000001", "4.999995"),
        ),
    ];
    let outside = [
        (
            "upright, rim 5.0000100005",
            upright("5.0000100005", "5.000005"),
        ),
        ("upright, rim 5.000012", upright("5.000012", "5.000006")),
    ];
    let k = 1.0 / 41.0;
    let (tv, tz) = upper_part([
        5.0 * 40.0 * k,
        5.0 * 9.0 * k,
        3.0 * 9.0 * k,
        -3.0 * 40.0 * k,
    ]);
    for (name, text) in &valid {
        let mut first: Option<(f64, f64)> = None;
        let mut notes0: Option<String> = None;
        // Only the rim within the allowance of the conic, not on it, has its edge fitted to
        // the face (as in r14's control).
        let fitted = name.ends_with("4.9999900000001");
        for c in ["0.", "50000.", "20000000.", "200000000."] {
            let what = format!("{name}, axis at z = {c}");
            let imp = import_with(&placed(text, c), &opts);
            let b = the_solid(&imp, &what);
            assert!(
                !b.notes.iter().any(|n| matches!(n, Note::TurnedShell { .. })
                    || (!fitted && matches!(n, Note::Fitted { .. }))),
                "{what}: {:?}",
                b.notes
            );
            let notes = format!(
                "{:?}",
                b.notes
                    .iter()
                    .map(core::mem::discriminant)
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                notes0.get_or_insert_with(|| notes.clone()),
                &notes,
                "{what}: {:?}",
                b.notes
            );
            let (v, _, m) = measure(&b.body);
            let (want_v, want_z) = if name.starts_with("tilted") {
                (tv, tz)
            } else {
                (50.0 * PI, 1.125)
            };
            assert!(rel(v, want_v) < 1e-4, "{what}: volume {v} vs {want_v}");
            assert!(
                (m[2] - want_z).abs() < 1e-3,
                "{what}: centroid z {} vs {want_z}",
                m[2]
            );
            let (v0, z0) = *first.get_or_insert((v, m[2]));
            assert!(
                rel(v, v0) < 1e-7 && (m[2] - z0).abs() < 1e-7,
                "{what}: {v}, {} vs {v0}, {z0} at 0",
                m[2]
            );
        }
    }
    for (name, text) in &outside {
        for c in ["0.", "50000.", "20000000.", "200000000."] {
            let what = format!("{name}, axis at z = {c}");
            let ex = exchange(&placed(text, c));
            let r = read(&ex, &opts).unwrap();
            let doc = Document::default();
            let settings = Settings::new();
            let stop = Stop::new();
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match build(&ex, &r.bodies[0], &mut cx) {
                Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
                Err(e) => panic!("{what}: {e}"),
                Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
            }
        }
    }
}

/// Row PF5745 r18 (t2 1220zzL3, heights and offsets read about the conic's centre): the
/// axis's point `#90` written along the same axis ever farther, the conic, rim, cap and
/// senses as written. On [`upright_whole`] with its cap at `z = h` (`#4` at `#91`) and its rim
/// the circle of radius `R` there from `(X, 0, h)`: the flat `5 x 0.002` spheroid cut at
/// `h = 0.001`, `R = X = 5 sqrt 3 / 2`, and the `5 x 3` one at `h = 1.500000012` with a rim
/// `9.995e-6` inside the conic are the same upper solid at each placement. So is a rim
/// `1.0005e-5` outside along its radius, which is `7.2e-6` from the leaning conic (row PF7601;
/// refused before, the gap read along the radius), and the rim `2e-5` outside, `1.44e-5` from
/// it, is refused at each. r17 formed the rim's height from the axis's point and took the
/// conic's centre's height off it, so at `z = 2e8` the flat cut's height came back as
/// `0.0009999871` (a `1.86e-5` miss) and the `5 x 3` rims swapped. On the same ellipsoid turned
/// onto the axis `(1, 0, 3)` (`#2`, with `#3` and `#61` `(3, 0, -1)`), its point slid along it
/// to `(1e7, 0, 3e7)` and beyond, the rim `4.9999900000001` from `(0, 4.999995, 0)` is the
/// upper half-ellipsoid and the rim `5.0000100005` from `(0, 5.000005, 0)` is refused at each:
/// r17 projected the conic's centre off the axis by the rounded unit axis, `3.7e-9` off where
/// it is on it, and found one half off the rim and the other on it.
#[test]
fn a_cut_ellipsoid_is_decided_alike_however_far_along_its_axis_its_point_is_written() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let placed = |text: &str, at: &str| {
        let t = text.replace(
            "#60=AXIS1_PLACEMENT('',#1,#2);",
            &format!("#60=AXIS1_PLACEMENT('',#90,#2);\n#90=CARTESIAN_POINT('',{at});"),
        );
        assert!(t.contains("('',#90,#2)"), "{at}: not placed");
        t
    };
    let level = |semi: &str, h: &str, r: &str, x: &str| {
        let t = upright_whole("1.")
            .replace(
                "#8=ELLIPSE('',#7,5.,3.);",
                &format!("#8=ELLIPSE('',#7,5.,{semi});"),
            )
            .replace(
                "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);",
                &format!(
                    "#4=AXIS2_PLACEMENT_3D('',#91,#2,#3);\n#91=CARTESIAN_POINT('',(0.,0.,{h}));"
                ),
            )
            .replace("#11=CIRCLE('',#4,5.)", &format!("#11=CIRCLE('',#4,{r})"))
            .replace(
                "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                &format!("#12=CARTESIAN_POINT('',({x},0.,{h}));"),
            );
        assert!(
            t.contains(&format!("#7,5.,{semi})"))
                && t.contains("('',#91,#2,#3)")
                && t.contains(&format!("#4,{r})"))
                && t.contains(&format!("#12=CARTESIAN_POINT('',({x},0.,{h}))")),
            "{semi} {h} {r} {x}: not set"
        );
        t
    };
    let turned = |r: &str, y: &str| {
        let t = upright_whole("1.")
            .replace(
                "#2=DIRECTION('',(0.,0.,1.));",
                "#2=DIRECTION('',(1.,0.,3.));",
            )
            .replace(
                "#3=DIRECTION('',(1.,0.,0.));",
                "#3=DIRECTION('',(3.,0.,-1.));",
            )
            .replace(
                "#61=DIRECTION('',(1.,0.,0.))",
                "#61=DIRECTION('',(3.,0.,-1.))",
            )
            .replace("#11=CIRCLE('',#4,5.)", &format!("#11=CIRCLE('',#4,{r})"))
            .replace(
                "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                &format!("#12=CARTESIAN_POINT('',(0.,{y},0.));"),
            );
        assert!(
            t.contains("(1.,0.,3.)")
                && t.contains("#3=DIRECTION('',(3.,0.,-1.))")
                && t.contains("#61=DIRECTION('',(3.,0.,-1.))")
                && t.contains(&format!("#4,{r})"))
                && t.contains(&format!("(0.,{y},0.)")),
            "{r} {y}: not turned"
        );
        t
    };
    let along_z = [
        "(0.,0.,0.)",
        "(0.,0.,50000.)",
        "(0.,0.,20000000.)",
        "(0.,0.,200000000.)",
    ];
    let along_u = [
        "(0.,0.,0.)",
        "(50000.,0.,150000.)",
        "(10000000.,0.,30000000.)",
        "(66000000.,0.,198000000.)",
    ];
    let unit = 1.0 / 10f64.sqrt();
    // Each: its file, the axis's unit direction, the placements, and the volume and
    // centroid height along the axis wanted (`None`: refused).
    type Case<'a> = (
        &'a str,
        String,
        [f64; 3],
        &'a [&'a str; 4],
        Option<(f64, f64, f64)>,
    );
    let cases: Vec<Case> = vec![
        (
            "5 x 0.002 cut at h = 0.001",
            level("0.002", "0.001", "4.330127018922193", "4.330127018922193"),
            [0.0, 0.0, 1.0],
            &along_z,
            // `25 pi ((c - h) - (c^3 - h^3) / 3 c^2)` with `c = 0.002`, and the cap's centroid
            // `5.625e-7 / 4.1667e-4`.
            Some((25.0 * PI * (0.001 - 7e-9 / 1.2e-5), 0.00135, 1e-5)),
        ),
        (
            "5 x 3 cut at h = 1.500000012, rim 9.995e-6 inside",
            level(
                "3.",
                "1.500000012",
                "4.3301170123751875",
                "4.330122009875188",
            ),
            [0.0, 0.0, 1.0],
            &along_z,
            // The same, `c = 3`, `h = 1.5`: the cap's centroid `1.265625 / 0.625`.
            Some((25.0 * PI * (1.5 - (27.0 - 3.375) / 27.0), 2.025, 1e-3)),
        ),
        (
            "5 x 3 cut at h = 1.500000012, rim 1.0005e-5 outside along the radius",
            level(
                "3.",
                "1.500000012",
                "4.330137012375188",
                "4.330132009875188",
            ),
            [0.0, 0.0, 1.0],
            &along_z,
            // 7.2e-6 from the ellipsoid, which leans there.
            Some((25.0 * PI * (1.5 - (27.0 - 3.375) / 27.0), 2.025, 1e-3)),
        ),
        (
            "5 x 3 cut at h = 1.500000012, rim 2e-5 outside along the radius",
            level(
                "3.",
                "1.500000012",
                "4.330147007375188",
                "4.330137007375187",
            ),
            [0.0, 0.0, 1.0],
            &along_z,
            // 1.44e-5 from the ellipsoid.
            None,
        ),
        (
            "turned onto (1, 0, 3), rim 4.9999900000001",
            turned("4.9999900000001", "4.999995"),
            [unit, 0.0, 3.0 * unit],
            &along_u,
            Some((50.0 * PI, 1.125, 1e-3)),
        ),
        (
            "turned onto (1, 0, 3), rim 4.99999000001",
            turned("4.99999000001", "4.999995"),
            [unit, 0.0, 3.0 * unit],
            &along_u,
            Some((50.0 * PI, 1.125, 1e-3)),
        ),
        (
            "turned onto (1, 0, 3), rim 5.0000100005",
            turned("5.0000100005", "5.000005"),
            [unit, 0.0, 3.0 * unit],
            &along_u,
            None,
        ),
    ];
    for (name, text, axis, placements, want) in &cases {
        let mut first: Option<(f64, [f64; 3], String)> = None;
        for at in placements.iter() {
            let what = format!("{name}, axis's point {at}");
            let file = placed(text, at);
            let Some((want_v, want_rise, near)) = want else {
                let ex = exchange(&file);
                let r = read(&ex, &opts).unwrap();
                let doc = Document::default();
                let settings = Settings::new();
                let stop = Stop::new();
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                match build(&ex, &r.bodies[0], &mut cx) {
                    Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
                    Err(e) => panic!("{what}: {e}"),
                    Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
                }
                continue;
            };
            let imp = import_with(&file, &opts);
            let b = the_solid(&imp, &what);
            assert!(
                !b.notes
                    .iter()
                    .any(|n| matches!(n, Note::TurnedShell { .. })),
                "{what}: {:?}",
                b.notes
            );
            let (v, _, m) = measure(&b.body);
            let rise = m[0] * axis[0] + m[1] * axis[1] + m[2] * axis[2];
            assert!(rel(v, *want_v) < 1e-4, "{what}: volume {v} vs {want_v}");
            assert!(
                (rise - want_rise).abs() < *near,
                "{what}: centroid {m:?}, {rise} along the axis"
            );
            let notes = format!(
                "{:?}",
                b.notes
                    .iter()
                    .map(core::mem::discriminant)
                    .collect::<Vec<_>>()
            );
            let (v0, m0, n0) = first.get_or_insert_with(|| (v, m, notes.clone()));
            assert!(
                rel(v, *v0) < 1e-7 && (0..3).all(|i| (m[i] - m0[i]).abs() < 1e-7),
                "{what}: {v} {m:?} vs {v0} {m0:?} at the first placement"
            );
            assert_eq!(n0, &notes, "{what}: {:?}", b.notes);
        }
    }
}

/// t2 1220zzL4: [`upright_whole`] with the ellipse `500 x 0.002` (and `5 x 0.002`), its rim
/// at the equator `1.2e-5` (`1.00002e-5`) wider than the whole surface, the rim's vertex
/// within `6e-6` of each curve, is refused: r18 widened the allowance by its rounding over
/// the rise and built it. And the ellipsoid turned onto `(1, 0, 3)` with its centre (`#7`) at
/// `(C, 0, 0)` and the axis's and the rim's point (`#1`) at `(C - 2^-33, 0, 0)`, the rim
/// `4.999990000111441` from `(C - 2^-33, 4.999995, 0)`, is the same upper half at `C = 0` and
/// `C = 2^20`: r18 rebuilt the foot of the centre on the axis as a world point, which at
/// `2^20` rounds `1.2e-11` off the axis, and found one half off the rim.
#[test]
fn a_cut_ellipsoid_is_decided_against_the_allowance_and_wherever_it_is_moved() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let refused = |file: &str, what: &str| {
        let ex = exchange(file);
        let r = read(&ex, &opts).unwrap();
        let doc = Document::default();
        let settings = Settings::new();
        let stop = Stop::new();
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match build(&ex, &r.bodies[0], &mut cx) {
            Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
            Err(e) => panic!("{what}: {e}"),
            Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
        }
    };
    for (semi, r, x) in [
        ("500.,0.002", "500.000012", "500.000006"),
        ("5.,0.002", "5.0000100002", "5.000005"),
    ] {
        let t = upright_whole("1.")
            .replace(
                "#8=ELLIPSE('',#7,5.,3.);",
                &format!("#8=ELLIPSE('',#7,{semi});"),
            )
            .replace("#11=CIRCLE('',#4,5.)", &format!("#11=CIRCLE('',#4,{r})"))
            .replace(
                "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                &format!("#12=CARTESIAN_POINT('',({x},0.,0.));"),
            );
        assert!(
            t.contains(&format!("#7,{semi})"))
                && t.contains(&format!("#4,{r})"))
                && t.contains(&format!("#12=CARTESIAN_POINT('',({x},0.,0.))")),
            "{semi}: not set"
        );
        refused(&t, &format!("{semi}, rim {r}"));
    }
    let moved = |c: &str, foot: &str| {
        let t = upright_whole("1.")
            .replace(
                "#2=DIRECTION('',(0.,0.,1.));",
                "#2=DIRECTION('',(1.,0.,3.));",
            )
            .replace(
                "#3=DIRECTION('',(1.,0.,0.));",
                "#3=DIRECTION('',(3.,0.,-1.));",
            )
            .replace(
                "#61=DIRECTION('',(1.,0.,0.))",
                "#61=DIRECTION('',(3.,0.,-1.))",
            )
            .replace(
                "#1=CARTESIAN_POINT('',(0.,0.,0.));",
                &format!("#1=CARTESIAN_POINT('',({foot},0.,0.));"),
            )
            .replace(
                "#7=AXIS2_PLACEMENT_3D('',#1,#6,#61);",
                &format!(
                    "#7=AXIS2_PLACEMENT_3D('',#92,#6,#61);\n#92=CARTESIAN_POINT('',({c},0.,0.));"
                ),
            )
            .replace(
                "#11=CIRCLE('',#4,5.)",
                "#11=CIRCLE('',#4,4.999990000111441)",
            )
            .replace(
                "#12=CARTESIAN_POINT('',(5.,0.,0.));",
                &format!("#12=CARTESIAN_POINT('',({foot},4.999995,0.));"),
            );
        assert!(
            t.contains("#2=DIRECTION('',(1.,0.,3.))")
                && t.contains("#3=DIRECTION('',(3.,0.,-1.))")
                && t.contains("#61=DIRECTION('',(3.,0.,-1.))")
                && t.contains(&format!("#1=CARTESIAN_POINT('',({foot},0.,0.))"))
                && t.contains("('',#92,#6,#61)")
                && t.contains("#4,4.999990000111441)")
                && t.contains(&format!("({foot},4.999995,0.)")),
            "{c}: not moved"
        );
        t
    };
    let mut first: Option<(f64, f64)> = None;
    for (c, foot) in [
        ("0.", "-1.16415321826934814453125E-10"),
        ("1048576.", "1048575.999999999883584678173065185546875"),
    ] {
        let what = format!("centre at x = {c}");
        let imp = import_with(&moved(c, foot), &opts);
        let b = the_solid(&imp, &what);
        let (v, _, m) = measure(&b.body);
        // The upper half-ellipsoid, `50 pi`, its centroid `9 / 8` along the axis.
        let unit = 1.0 / 10f64.sqrt();
        let x: f64 = c.parse().unwrap();
        let rise = (m[0] - x) * unit + m[2] * 3.0 * unit;
        assert!(rel(v, 50.0 * PI) < 1e-4, "{what}: volume {v}");
        assert!(
            (rise - 1.125).abs() < 1e-3,
            "{what}: centroid {m:?}, {rise}"
        );
        let (v0, r0) = first.get_or_insert((v, rise));
        assert!(
            rel(v, *v0) < 1e-6 && (rise - *r0).abs() < 1e-5,
            "{what}: {v} {rise}"
        );
    }
}

/// [`upright_whole`]'s rim made the hole of a plane: `#19` an inner bound of `#21`, now sense
/// true (normal `+z`), whose outer bound is a circle of radius 8, closed below by a cylinder
/// of radius 8 down to `z = -6` (normal outward) and a floor there (normal down), each edge
/// used both ways by its two faces. The revolved face meets the plane's inner bound as
/// written whichever half it is on: on one it is a dome over the hole, on the other a recess
/// under it, and both are solids ([`an_annulus_on_a_whole_ellipse_is_refused`]).
fn annulus(x: &str, generator: &str) -> String {
    let text = upright_whole(x)
        .replace(
            "#19=FACE_OUTER_BOUND('',#18,.T.);",
            "#19=FACE_BOUND('',#18,.T.);",
        )
        .replace(
            "#21=ADVANCED_FACE('',(#19),#20,.F.);",
            "#21=ADVANCED_FACE('',(#49,#19),#20,.T.);\n\
             #41=CIRCLE('',#4,8.);\n#42=CARTESIAN_POINT('',(8.,0.,0.));\n\
             #43=VERTEX_POINT('',#42);\n#44=EDGE_CURVE('',#43,#43,#41,.T.);\n\
             #45=ORIENTED_EDGE('',*,*,#44,.T.);\n#46=ORIENTED_EDGE('',*,*,#44,.F.);\n\
             #47=EDGE_LOOP('',(#45));\n#48=EDGE_LOOP('',(#46));\n\
             #49=FACE_OUTER_BOUND('',#47,.T.);\n\
             #50=CARTESIAN_POINT('',(0.,0.,-6.));\n#51=AXIS2_PLACEMENT_3D('',#50,#2,#3);\n\
             #52=CIRCLE('',#51,8.);\n#53=CARTESIAN_POINT('',(8.,0.,-6.));\n\
             #54=VERTEX_POINT('',#53);\n#55=EDGE_CURVE('',#54,#54,#52,.T.);\n\
             #56=ORIENTED_EDGE('',*,*,#55,.T.);\n#57=ORIENTED_EDGE('',*,*,#55,.F.);\n\
             #58=EDGE_LOOP('',(#56));\n#59=EDGE_LOOP('',(#57));\n\
             #62=FACE_BOUND('',#48,.T.);\n#63=FACE_BOUND('',#58,.T.);\n\
             #64=CYLINDRICAL_SURFACE('',#4,8.);\n\
             #65=ADVANCED_FACE('',(#62,#63),#64,.T.);\n\
             #66=FACE_OUTER_BOUND('',#59,.T.);\n#67=PLANE('',#51);\n\
             #68=ADVANCED_FACE('',(#66),#67,.F.);",
        )
        .replace(
            "#34=CLOSED_SHELL('',(#33,#21))",
            "#34=CLOSED_SHELL('',(#33,#21,#65,#68))",
        )
        .replace(
            "#100=CARTESIAN_POINT('',(0.,0.,-3.04735634797316157))",
            "#100=CARTESIAN_POINT('',(0.,0.,-3.))",
        )
        .replace(
            "#110=CARTESIAN_POINT('',(0.,0.,3.04735634797316157))",
            "#110=CARTESIAN_POINT('',(0.,0.,3.))",
        )
        .replace(
            "#5=SURFACE_OF_REVOLUTION('',#8,#60)",
            &format!("#5=SURFACE_OF_REVOLUTION('',{generator},#60)"),
        );
    assert!(
        text.contains("(#33,#21,#65,#68)")
            && text.contains("FACE_BOUND('',#18,.T.)")
            && text.contains(&format!("('',{generator},#60)")),
        "annulus {x} on {generator}"
    );
    text
}

/// Row PF5745 r9 (t2 1218zzIA, the annulus): [`annulus`] on the whole ellipse `#8` has two
/// solids, the cylinder's `384 pi` with the dome's `50 pi` (`434 pi`) or less the recess's
/// (`334 pi`), and the plane's normal does not choose between them: it has material beyond
/// the rim, so it is no disk. The whole input is refused (`EitherHalf`); r8 took the recess.
/// So on both references, with the plane read first, and in every mode. The two written pieces (`#61 = +x`)
/// are the controls: `#37` from `#110` (`z = 3`) to `#100` (`z = -3`)
/// runs through `+x` and is the dome, `434 pi` with centroid `z = -2.524769585`; from `#100`
/// to `#110` through `-x` it is the recess, `334 pi`, centroid `-3.280688623` (t2's).
#[test]
fn an_annulus_on_a_whole_ellipse_is_refused() {
    use scx_step::{build, read};
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    for x in ["1.", "-1."] {
        let whole = annulus(x, "#8");
        let plane_first = whole.replace("(#33,#21,#65,#68)", "(#21,#65,#68,#33)");
        assert!(plane_first.contains("(#21,#65,#68,#33)"));
        for ((which, text), proofs) in [("as written", &whole), ("plane first", &plane_first)]
            .into_iter()
            .flat_map(|t| [Proofs::Prove, Proofs::Defer, Proofs::Sample].map(|p| (t, p)))
        {
            let what = format!("annulus, #61 = ({x}, 0, 0), {which}, {proofs:?}");
            let ex = exchange(text);
            let r = read(&ex, &opts).unwrap();
            let doc = Document::default();
            let mut settings = Settings::new();
            settings.proofs = proofs;
            let stop = Stop::new();
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match build(&ex, &r.bodies[0], &mut cx) {
                Err(BuildError::EitherHalf { face, .. }) => assert_eq!(face, 33, "{what}"),
                Err(e) => panic!("{what}: {e}"),
                Ok(b) => panic!("{what}: built, volume {}", measure(&b.body).0),
            }
        }
    }
    let (cylinder, dome) = (384.0 * PI, 50.0 * PI);
    for (piece, volume) in [
        (
            "TRIMMED_CURVE('',#8,(#110),(#100),.T.,.CARTESIAN.)",
            cylinder + dome,
        ),
        (
            "TRIMMED_CURVE('',#8,(#100),(#110),.T.,.CARTESIAN.)",
            cylinder - dome,
        ),
    ] {
        let text = annulus("1.", "#37").replace(
            "#37=TRIMMED_CURVE('',#8,(#110),(#100),.T.,.CARTESIAN.)",
            &format!("#37={piece}"),
        );
        assert!(text.contains(piece), "{piece}");
        // The dome adds `50 pi` at `1.125`, the recess takes it away at `-1.125`.
        let rise = (cylinder * -3.0 + dome * 1.125) / volume;
        let (v, cz) = upright_solid(&text, piece);
        assert!(rel(v, volume) < 1e-9, "{piece}: volume {v} vs {volume}");
        assert!(
            (cz - rise).abs() < 1e-9,
            "{piece}: centroid z {cz} vs {rise}"
        );
    }
}

/// The inner shell of t2 1218zzHF's case 3: [`TILTED_CUT_ELLIPSOID`]'s whole-ellipse shell
/// with ids `+200`, scaled by `1/4` about the origin and moved `+1` along `z`, its revolved
/// face's sense true, wrapped in an `ORIENTED_CLOSED_SHELL` that reverses it (`#236`).
const TILTED_CAVITY: &str = r"#201=CARTESIAN_POINT('',(0.,0.,1.));
#202=DIRECTION('',(0.,0.,1.));
#203=DIRECTION('',(1.,0.,0.));
#204=AXIS2_PLACEMENT_3D('',#201,#202,#203);
#206=DIRECTION('',(0.,1.,0.));
#261=DIRECTION('',(0.97560975609756095,0.,0.21951219512195122));
#207=AXIS2_PLACEMENT_3D('',#201,#206,#261);
#208=ELLIPSE('',#207,1.25,0.75);
#260=AXIS1_PLACEMENT('',#201,#202);
#205=SURFACE_OF_REVOLUTION('',#208,#260);
#211=CIRCLE('',#204,1.1996717587603383);
#212=CARTESIAN_POINT('',(1.1996717587603383,0.,1.));
#213=VERTEX_POINT('',#212);
#214=EDGE_CURVE('',#213,#213,#211,.T.);
#215=ORIENTED_EDGE('',*,*,#214,.T.);
#216=EDGE_LOOP('',(#215));
#217=ORIENTED_EDGE('',*,*,#214,.F.);
#218=EDGE_LOOP('',(#217));
#219=FACE_OUTER_BOUND('',#218,.T.);
#220=PLANE('',#204);
#221=ADVANCED_FACE('',(#219),#220,.F.);
#231=FACE_OUTER_BOUND('',#216,.T.);
#233=ADVANCED_FACE('',(#231),#205,.T.);
#234=CLOSED_SHELL('',(#233,#221));
#236=ORIENTED_CLOSED_SHELL('',*,#234,.F.);
";

/// Row PF5745 r8 (t2 1218zzHF, case 3): [`TILTED_CUT_ELLIPSOID`] on its whole ellipse (the
/// upper solid, [`tilted_cut_truth`]) with a cavity: its shell scaled by `1/4`, moved up 1,
/// its revolved face's sense turned and the shell reversed in a `BREP_WITH_VOIDS`
/// ([`TILTED_CAVITY`]). The cavity is the region its shell bounds as written, before the
/// reversal: the face's turned sense puts it on the `-x` half, its turn above the cap
/// (`120.2007604332 / 64`, [`tilted_cut_part`]), while the outer shell keeps the `+x` half.
/// Each shell is decided on its own; r7's two whole-body builds (every face on one half, or
/// every face on the other) could not make this mixed choice and refused `EitherHalf`.
/// Volume `189.0764255788 - 120.2007604332 / 64 = 187.1982886970` (t2's, also by negating
/// the inner `#261`).
#[test]
fn a_cut_ellipsoid_with_a_cut_ellipsoid_cavity_on_the_other_half_imports() {
    let (outer, _, _) = tilted_cut_truth();
    let (other, _) = tilted_cut_part(fmath::atan2(-200.0, 27.0) + PI);
    let volume = outer - other / 64.0;
    assert!((volume - 187.198_288_697).abs() < 1e-9, "{volume}");
    for rim in ["4.79868703504135308", "4.79868703504135219"] {
        let what = format!("rim x {rim}, cavity");
        let text = tilted_whole(rim).replace(
            "#35=MANIFOLD_SOLID_BREP('Ball',#34);",
            &format!("{TILTED_CAVITY}#35=BREP_WITH_VOIDS('Ball',#34,(#236));"),
        );
        assert!(text.contains("BREP_WITH_VOIDS"), "{what}");
        let (v, _) = upright_solid(&text, &what);
        assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
    }
}

/// Row PF5745 r8 (t2 1218zzHF, case 1): the half of a face on either half is decided once,
/// before any surface is made on it, so a build under a tight budget is the same whichever
/// half the generator runs first. [`TILTED_CUT_ELLIPSOID`] on its whole ellipse with the
/// face's sense true (the `-x` half's upper part), and the same with the ellipse's reference
/// negated (the halves swapped), each built under Prove at budgets from 1000 doubling to
/// one that builds: every build is the solid ([`tilted_cut_part`]), or a refusal of the
/// budget's (never `EitherHalf`, never another solid), and both reach the solid.
#[test]
fn a_face_on_either_half_under_a_tight_budget_is_the_same_whichever_half_runs_first() {
    use scx_num::cert::Proofs;
    use scx_step::{build, read};
    let (other, below) = tilted_cut_part(fmath::atan2(-200.0, 27.0) + PI);
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let turned = tilted_whole("4.79868703504135308").replace(
        "#33=ADVANCED_FACE('',(#31),#5,.F.)",
        "#33=ADVANCED_FACE('',(#31),#5,.T.)",
    );
    let swapped = turned.replace(
        "#61=DIRECTION('',(0.97560975609756095,0.,0.21951219512195122))",
        "#61=DIRECTION('',(-0.97560975609756095,0.,-0.21951219512195122))",
    );
    assert!(turned.contains("#5,.T.)") && swapped.contains("(-0.975"));
    for (which, text) in [("as written", &turned), ("reference negated", &swapped)] {
        let ex = exchange(text);
        let r = read(&ex, &opts).unwrap();
        let mut budget = 1000_u64;
        loop {
            let what = format!("{which}, budget {budget}");
            let doc = Document::default();
            let mut settings = Settings::new();
            settings.proofs = Proofs::Prove;
            settings.budget = budget;
            let stop = Stop::new();
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match build(&ex, &r.bodies[0], &mut cx) {
                Ok(b) => {
                    assert!(budget > 1000, "{what}: built at the first budget");
                    let (v, _, c) = measure(&b.body);
                    assert!(rel(v, other) < 1e-9, "{what}: volume {v} vs {other}");
                    assert!((c[2] + below).abs() < 1e-9, "{what}: centroid z {}", c[2]);
                    break;
                }
                Err(e) => {
                    assert!(!matches!(e, BuildError::EitherHalf { .. }), "{what}: {e}");
                    assert!(budget < 1 << 40, "{what}: never built: {e}");
                    budget *= 2;
                }
            }
        }
    }
}

#[test]
fn a_cut_ellipsoid_whose_rim_crosses_the_turns_start_imports_whole() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let area = cut_spheroid_side_area() + PI * 4.0 * 2.4;
    for (what, bounds) in [("seam on +y", "sc"), ("seam on +y, the rim first", "cs")] {
        let text = cut_ellipsoid_seam_on_y(bounds);
        assert!(text.contains("#70,.T.)"), "{what}: the seam moved");
        let imp = import_with(&text, &opts);
        let b = the_solid(&imp, what);
        sound(what, &b.body);
        let (v, a, _) = measure(&b.body);
        let volume = 0.6 * 448.0 * PI / 3.0;
        assert!(rel(v, volume) < 1e-9, "{what}: volume {v} vs {volume}");
        assert!(rel(a, area) < 1e-8, "{what}: area {a} vs {area}");
        assert_eq!(topology(what, &b.body), [2, 4, 3, 1, 1, 2], "{what}");
    }
}

/// [`a_cut_ellipsoid_whose_rim_crosses_the_turns_start_imports_whole`]'s part: the cut ellipsoid
/// with its seam drawn on the generator turned to +y, so the rim crosses the turn's start.
fn cut_ellipsoid_seam_on_y(bounds: &str) -> String {
    cut_ball_with_slit(&[FRAC_PI_2, 3.0 * FRAC_PI_2], bounds, false)
        .replace(
            "#5=SPHERICAL_SURFACE('',#4,5.)",
            "#60=AXIS1_PLACEMENT('',#1,#2);\n#5=SURFACE_OF_REVOLUTION('',#8,#60)",
        )
        .replace("#8=CIRCLE('',#7,5.)", "#8=ELLIPSE('',#7,5.,3.)")
        .replace("#11=CIRCLE('',#10,4.)", "#11=ELLIPSE('',#10,4.,2.4)")
        .replace("5.000000000000000));", "3.));")
        .replace(
            "#112=EDGE_CURVE('',#101,#111,#8,.T.)",
            "#112=EDGE_CURVE('',#101,#111,#70,.T.)",
        )
        .replace(
            "#30=EDGE_LOOP",
            "#68=DIRECTION('',(1.,0.,0.));\n#69=AXIS2_PLACEMENT_3D('',#1,#68,#6);\n\
             #70=ELLIPSE('',#69,5.,3.);\n#30=EDGE_LOOP",
        )
}

/// The edges of `b` whose gap from a face was left to its fitted pcurve.
fn left_to_fit(b: &Brep) -> usize {
    b.edges()
        .filter(|e| {
            e.accuracy()
                .is_some_and(|r| r.basis.deferred() == Some(Owed::StepEdgeGap))
        })
        .count()
}

/// Row PF5824 (`Owed::StepEdgeGap`): under Sample an edge's gap from a procedural face (a
/// surface of revolution) is left to its fitted pcurve, as the pin takes the trim fit's distance
/// on import for every face it reads, a revolution on its spline form. The proved search of the
/// rim across the revolution's turn start was 1.1G instructions of a 1.89G import (pin 0.72G).
/// The cut ellipsoid, whole and with its seam on +y: the sampled solid is Prove's (volume
/// `0.6 448 pi / 3`, area, topology, sound), the seam and the rim on the revolution record the
/// deferral, and none does under Prove.
#[test]
fn a_sampled_cut_ellipsoid_leaves_its_revolutions_edge_gaps_to_the_fit() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let area = cut_spheroid_side_area() + PI * 4.0 * 2.4;
    let volume = 0.6 * 448.0 * PI / 3.0;
    for (what, text) in [
        ("whole", cut_ellipsoid("sc", [3.0, 4.0, 0.0], (1.0, 0.0))),
        ("seam on +y", cut_ellipsoid_seam_on_y("sc")),
    ] {
        let [prove, sample] =
            [Proofs::Prove, Proofs::Sample].map(|p| import_under(&text, &opts, p));
        let (p, s) = (the_solid(&prove, what), the_solid(&sample, what));
        for (mode, b) in [("prove", p), ("sample", s)] {
            sound(what, &b.body);
            let (v, a, _) = measure(&b.body);
            assert!(
                rel(v, volume) < 1e-9,
                "{what} {mode}: volume {v} vs {volume}"
            );
            assert!(rel(a, area) < 1e-8, "{what} {mode}: area {a} vs {area}");
            assert_eq!(topology(what, &b.body), [2, 4, 3, 1, 1, 2], "{what} {mode}");
        }
        assert_eq!(left_to_fit(&p.body), 0, "{what}");
        assert_eq!(left_to_fit(&s.body), 2, "{what}: the seam and the rim");
    }
}

/// Row PF5824's twin: the cut ellipsoid's rim drawn `4e-4` wide of the revolution (its axes
/// `1e-4` of themselves long). The fit cannot place it within the zone, so the sampled body is
/// built again with its gaps proved: the rim records the gap Prove gives it, with Prove's raise,
/// and owes no deferral. A sampled build never keeps an edge off its procedural face.
#[test]
fn a_sampled_cut_ellipsoid_proves_a_rim_standing_off_its_revolution() {
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let wide = 1.0 + 1e-4;
    let text = cut_ellipsoid("sc", [3.0, 4.0 * wide, 0.0], (1.0, 0.0)).replace(
        "#11=ELLIPSE('',#10,4.,2.4)",
        &format!("#11=ELLIPSE('',#10,{:.17},{:.17})", 4.0 * wide, 2.4 * wide),
    );
    assert!(
        text.contains("#11=ELLIPSE('',#10,4.000"),
        "the rim was not widened"
    );
    let [prove, sample] = [Proofs::Prove, Proofs::Sample].map(|p| import_under(&text, &opts, p));
    let accuracies = |b: &Built| {
        let mut a: Vec<f64> = b
            .body
            .edges()
            .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
            .filter(|&a| a > 0.0)
            .collect();
        a.sort_by(f64::total_cmp);
        a
    };
    let raised = |b: &Built| b.raised.iter().map(|r| r.after).collect::<Vec<_>>();
    let (p, s) = (the_solid(&prove, "prove"), the_solid(&sample, "sample"));
    assert_eq!(left_to_fit(&s.body), 0);
    assert_eq!(accuracies(s), accuracies(p));
    assert_eq!(raised(s), raised(p));
    let rim = accuracies(p);
    assert!(
        rim.iter().any(|&g| (1e-4..=4.1e-4).contains(&g)),
        "the rim's gap: {rim:?}"
    );
}
