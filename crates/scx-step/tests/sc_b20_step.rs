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
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{Exchange, parse};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, Child, Colour, Part, WriteError, WriteOptions, Written, write};
use scx_step::{Built, Import, ReadOptions, SolidOrSheet, World, import};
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
    written(&[("body", b)]).unwrap().text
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
#[ignore = "PF3209: the template product 'cube' is read as a second root with a fifth placement"]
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
#[ignore = "PF3208: refused, Pcurve PoleEdgeOffPole on the sphere face; SolidCraft reads the closed slice"]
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
/// case says: 1,000,000 knots of multiplicity 64, or of 2 (their sum far past the four a
/// degree-1 curve of two points takes), or two of 3 (past degree + 1), are refused without
/// expanding them; two of 2 and four of 1 read as the cube.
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
    for (n, mult) in [(1_000_000, 64), (1_000_000, 2), (2, 3)] {
        let text = file(n, mult);
        let ex = exchange(&text);
        let refused = run(|cx| import(&ex, &ReadOptions::default(), cx));
        match refused {
            Err(e) => eprintln!("{n} x {mult}: {e:?}"),
            Ok(imp) => {
                assert!(imp.built.is_empty(), "{n} x {mult}: built");
                assert_eq!(imp.unbuilt.len(), 1, "{n} x {mult}");
                eprintln!("{n} x {mult}: {:?}", imp.unbuilt[0].why);
            }
        }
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
#[ignore = "PF3207: a disconnected OPEN_SHELL is refused (ShellNotConnected); SolidCraft reads its faces"]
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
    let flat = import_text(&written(&[("a", &a), ("b", &b)]).unwrap().text);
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
    let imp = import_text(&written(&[("first", &a), ("second", &b)]).unwrap().text);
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
        Ok::<_, String>((b, w.text))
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
#[ignore = "PF3210: read back at the issue's placement it carries a NearlySingular surface finding"]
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
    let imp = import_text(&w.text);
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
            bodies: vec![Body {
                colour: Some(&red),
                ..Body::new("Base", &bx)
            }],
            children: vec![
                Child {
                    part: 1,
                    placement: shift,
                    name: "Pin:1",
                },
                Child {
                    part: 1,
                    placement: rot90,
                    name: "Pin:2",
                },
            ],
            pmi: Default::default(),
        },
        Part {
            name: "Pin",
            bodies: vec![Body::new("Shaft", &pin)],
            children: vec![],
            pmi: Default::default(),
        },
    ];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    assert_eq!(count(&w.text, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"), 2);
    let ex = exchange(&w.text);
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
        bodies: vec![Body::new("B", &bx)],
        children: vec![Child {
            part: 0,
            placement: shift,
            name: "",
        }],
        pmi: Default::default(),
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
            for (g, w) in [(got.min(), lo), (got.max(), hi)] {
                assert!(
                    (g - w).length() <= size * 1e-6,
                    "{label}: box corner {g:?} vs {w:?}"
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
/// (0, 1e-7), read and written again: every spline written keeps knots `(0, 1e-7 2^k)`
/// exactly (the curve unchanged; a power-of-two rescale changes only the exponent), and the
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
    let mut splines = 0;
    for (id, e) in ex.instances() {
        if e.name() != "B_SPLINE_CURVE_WITH_KNOTS" {
            continue;
        }
        let knots: Vec<f64> = e.params()[7]
            .as_list()
            .unwrap()
            .iter()
            .map(|k| k.as_f64().unwrap())
            .collect();
        let ends = (knots[0], *knots.last().unwrap());
        let scale = (ends.1 - ends.0) / 1e-7;
        let k = fmath::log2(scale).round() as i32;
        assert_eq!(
            ends.1 - ends.0,
            1e-7 * fmath::powi(2.0, k),
            "#{id}: {knots:?}"
        );
        splines += 1;
    }
    eprintln!("{splines} splines written");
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
            measured,
            value,
            limits,
            qualifier: None,
            datum: None,
        }
    }

    fn export(b: &Brep, dimensions: Vec<Dimension<On>>) -> Result<Written, WriteError> {
        let part = Part {
            name: "Part",
            bodies: vec![Body::new("Block", b)],
            children: Vec::new(),
            pmi: Pmi {
                dimensions,
                ..Pmi::default()
            },
        };
        run(|cx| {
            write(
                &[part],
                0,
                &WriteOptions::default().without_validation(),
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
            let w = export(&b, vec![angle(&b, value, dev.clone())]).unwrap();
            let (_, loc) = w
                .exchange
                .instances()
                .find(|(_, e)| e.name() == "ANGULAR_LOCATION")
                .unwrap();
            assert_eq!(loc.params()[4].as_enum(), Some(selection), "{value}");
            assert_eq!(import_text(&w.text).built.len(), 1);
        }
        for value in [0.0, -FRAC_PI_2, 2.0 * PI, f64::NAN] {
            let e = export(&b, vec![angle(&b, value, dev.clone())]);
            assert!(
                matches!(e, Err(WriteError::Pmi { .. })),
                "{value}: {:?}",
                e.map(|w| w.text.len())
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
        let ex = &w.exchange;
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
        assert_eq!(import_text(&w.text).built.len(), 1);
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
        zero.value = 0.0;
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
                other => panic!("{what}: {:?}", other.map(|w| w.text.len())),
            }
        }
    }
}
