// Written for solidcorex (docs/research/74-step6-idiom-prep.md §64).
//! The writer (SP3). A body written and read back keeps its topology, its geometry within the
//! context's uncertainty and its signed volume; the file's own entities, read without this
//! crate's reader, say every face's normal points out of the material and its loops run
//! counter-clockwise about it; the validation properties are the body's. The truths are closed
//! forms (a box's 30, a cylinder's pi r^2 h) and the file's entity graph, never a number the
//! pin wrote.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, PROJECTED_GAP_WIDTH};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Owed, Reads, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{Exchange, parse};
use scx_step::material::{self as material, Stated, Target};
use scx_step::presentation::presentation;
use scx_step::validation::{self, Quantity};
use scx_step::write::{
    BadColour, Body, BodyCause, Child, Colour, ContextUncertainty, FaceName, Material, Omitted,
    Part, WriteError, WriteOptions, Written, write, write_bodies,
};
use scx_step::{Import, ImportReport, ImportWarning, Note, ReadOptions, Uncertainty, import, read};
use scx_testkit::bodies::{Kind, loose};

#[path = "write/assembly.rs"]
mod assembly;

#[path = "write/attributes.rs"]
mod attributes;

#[path = "write/ball_rims.rs"]
mod ball_rims;
#[path = "write/construction.rs"]
mod construction;
#[path = "write/counterbore.rs"]
mod counterbore;
#[path = "write/curves.rs"]
mod curves;
#[path = "write/damaged_faces.rs"]
mod damaged_faces;
#[path = "write/everything.rs"]
mod everything;
#[path = "write/general.rs"]
mod general;
#[path = "write/length_unit.rs"]
mod length_unit;
#[path = "write/mesh.rs"]
mod mesh;
#[path = "write/mesh_links.rs"]
mod mesh_links;
#[path = "write/notes.rs"]
mod notes;
#[path = "write/occurrence_styles.rs"]
mod occurrence_styles;
#[path = "write/pmi.rs"]
mod pmi;
#[path = "x/same_file.rs"]
mod same_file;
#[path = "write/scans.rs"]
mod scans;
#[path = "write/shared_plate.rs"]
mod shared_plate;
#[path = "write/surfaces.rs"]
mod surfaces;
#[path = "write/symbols.rs"]
mod symbols;
#[path = "x/unit_lengths.rs"]
mod unit_lengths;
#[path = "write/weights.rs"]
mod weights;

type V = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: V, z: V, x: V) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: V) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// Runs `f` with a context in the default document.
fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn doc() -> Document {
    Document::default()
}

fn block(o: V, size: V) -> Brep {
    scx_make::block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `(volume, area, first moments)` of `b` from the mass integrals, about the origin.
fn measure(b: &Brep) -> (f64, f64, V) {
    run(|cx| {
        let spec =
            MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
        let m = mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        (m.volume, m.area, [m.first.x, m.first.y, m.first.z])
    })
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} vs {b}");
}

fn written(body: &Brep, name: &str) -> Written {
    run(|cx| {
        write_bodies(
            "part",
            &[Body::new(name, body)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
}

fn read_back(text: &str) -> (Exchange, Import) {
    let ex = parse(text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert_all_used(&imp.read.report);
    (ex, imp)
}

/// What the crate writes, one of its readers takes: no content is reported unused.
fn assert_all_used(report: &ImportReport) {
    let unused = |w: &&ImportWarning| matches!(w, ImportWarning::Unused { .. });
    let unused: Vec<_> = report.warnings.iter().filter(unused).collect();
    assert!(unused.is_empty(), "{unused:?}");
}

/// Writes `body`, reads it back, and checks what every round trip keeps: one body built, none
/// turned or recognised (so the file's `same_sense`, loops and shell senses agree), the same
/// volume and area within the mass integrals' own estimates, and the context's uncertainty
/// the document's resolution. Returns the file and the built body.
fn round_trip(body: &Brep, name: &str) -> (Exchange, Brep) {
    let w = written(body, name);
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    assert_eq!(
        ex,
        w.clone().into_parts().0.exchange,
        "parse(write(x)) == x"
    );
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let built = &imp.built[0];
    assert_eq!(built.name, name);
    let turned: Vec<_> = built
        .notes
        .iter()
        .filter(|n| !matches!(n, Note::PastRatio { .. }))
        .collect();
    assert!(
        turned.is_empty(),
        "the reader had to turn or recognise: {turned:?}"
    );
    // The findings the body itself has: none, and the radial orders the check leaves
    // undecided (faces tangent along an edge of four uses).
    let own = run(|cx| scx_check::check(body, cx, scx_check::Scope::Import)).unwrap();
    assert!(own.list.is_empty(), "{own:?}");
    let undecided = |f: &scx_check::Findings| -> Vec<_> {
        f.undecided.iter().map(core::mem::discriminant).collect()
    };
    assert!(
        built.findings.list.is_empty() && undecided(&built.findings) == undecided(&own),
        "{:?} against the body's own {own:?}",
        built.findings
    );
    assert!(
        imp.read.report.raised.is_empty(),
        "{:?}",
        imp.read.report.raised
    );
    let (v0, a0, f0) = measure(body);
    let (v1, a1, f1) = measure(&built.body);
    close(v1, v0, 1e-7);
    close(a1, a0, 1e-7);
    for i in 0..3 {
        close(f1[i], f0[i], 1e-6);
    }
    assert_eq!(
        imp.read.bodies[0].context.uncertainty,
        Uncertainty::Stated(doc().resolution().zone().mm())
    );
    (ex, built.body.clone())
}

// ---- the file read without the reader: the entity graph's own signed volume -------------

fn get(ex: &Exchange, id: u64) -> &Instance {
    ex.get(id).unwrap_or_else(|| panic!("no #{id}"))
}

fn rid(p: &Param) -> u64 {
    p.as_ref_id().unwrap()
}

fn reals(p: &Param) -> V {
    let l = p.as_list().unwrap();
    [
        l[0].as_f64().unwrap(),
        l[1].as_f64().unwrap(),
        l[2].as_f64().unwrap(),
    ]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A `CARTESIAN_POINT`'s or `DIRECTION`'s coordinates.
fn coords(ex: &Exchange, id: u64) -> V {
    reals(&ex.get(id).unwrap().params()[1])
}

/// An `AXIS2_PLACEMENT_3D`'s origin, axis and reference direction.
fn placement(ex: &Exchange, id: u64) -> (V, V, V) {
    let p = ex.get(id).unwrap().params();
    (
        coords(ex, rid(&p[1])),
        unit(coords(ex, rid(&p[2]))),
        unit(coords(ex, rid(&p[3]))),
    )
}

/// The largest distance of the `EDGE_CURVE` `edge` from the `PLANE` of the `ADVANCED_FACE`
/// `face`, in closed form from the file's exact curves: a line's is at an end; a circle's,
/// a sinusoid in the angle, at an end or where it peaks within the arc.
fn edge_off_plane(ex: &Exchange, face: u64, edge: u64) -> f64 {
    let plane = ex.get(rid(&ex.get(face).unwrap().params()[2])).unwrap();
    assert_eq!(plane.name(), "PLANE");
    let (o, n, _) = placement(ex, rid(&plane.params()[1]));
    let off = |p: V| dot(sub(p, o), n);
    let e = ex.get(edge).unwrap().params();
    let vertex = |p: &Param| coords(ex, rid(&ex.get(rid(p)).unwrap().params()[1]));
    let ends = [vertex(&e[1]), vertex(&e[2])];
    let at_ends = off(ends[0]).abs().max(off(ends[1]).abs());
    let curve = ex.get(rid(&e[3])).unwrap();
    match curve.name() {
        "LINE" => at_ends,
        "CIRCLE" => {
            let (c, z, x) = placement(ex, rid(&curve.params()[1]));
            let r = curve.params()[2].as_f64().unwrap();
            let y = cross(z, x);
            let angle = |p: V| {
                let d = sub(p, c);
                fmath::atan2(dot(d, y), dot(d, x))
            };
            // The arc runs anticlockwise about the axis from its first end to its second
            // where the edge agrees with the circle.
            let [a, b] = if e[4].as_bool().unwrap() {
                ends
            } else {
                [ends[1], ends[0]]
            };
            let t0 = angle(a);
            let span = (angle(b) - t0).rem_euclid(TAU);
            // off(c + r (cos t x + sin t y)) = off(c) + k cos(t - phi).
            let (nx, ny) = (dot(n, x) * r, dot(n, y) * r);
            let (k, phi) = (fmath::hypot(nx, ny), fmath::atan2(ny, nx));
            [(phi, off(c) + k), (phi + PI, off(c) - k)]
                .into_iter()
                .filter(|&(t, _)| (t - t0).rem_euclid(TAU) <= span)
                .fold(at_ends, |m, (_, d)| m.max(d.abs()))
        }
        other => panic!("{other} edge {edge}"),
    }
}

/// The reader's notes on a body whose opened mouth stands the zone off a plane (PF2786,
/// PF2887; ruling 12-11 on opened-mouth edges at the zone): past-ratio notes and exact
/// projections only, no fit. Each projected edge's gap off the plane, from the file's exact
/// curves, is within the zone, and its certified bound is that gap to within the gap
/// search's width ([`PROJECTED_GAP_WIDTH`] of the zone; row PF2932 owes the closed form).
/// Returns the projected uses.
fn mouth_projected(ex: &Exchange, notes: &[Note]) -> usize {
    let zone = doc().resolution().zone().mm();
    let width = zone * PROJECTED_GAP_WIDTH;
    let mut projected = 0;
    for n in notes {
        match n {
            Note::PastRatio { .. } => {}
            Note::Projected { face, edge, bound } => {
                let gap = edge_off_plane(ex, *face, *edge);
                assert!(gap <= zone, "{n:?}: {gap:e} off the plane");
                assert!(*bound - gap <= width, "{n:?}: {gap:e} off the plane");
                projected += 1;
            }
            other => panic!("the reader had to fit, turn or recognise: {other:?}"),
        }
    }
    projected
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V) -> V {
    let n = dot(a, a).sqrt();
    [a[0] / n, a[1] / n, a[2] / n]
}

fn vertex(ex: &Exchange, id: u64) -> V {
    let p = get(ex, id).params();
    reals(&get(ex, rid(&p[1])).params()[1])
}

/// `(origin, z, x)` of an `AXIS2_PLACEMENT_3D`.
fn axis(ex: &Exchange, id: u64) -> (V, V, V) {
    let p = get(ex, id).params();
    let dir = |i: usize| reals(&get(ex, rid(&p[i])).params()[1]);
    (
        reals(&get(ex, rid(&p[1])).params()[1]),
        unit(dir(2)),
        unit(dir(3)),
    )
}

/// A face as the file states it: its normal out of the material, its bounds (each the polygon
/// of its edges' vertices in the order the bound runs) and its surface.
struct FaceIn {
    surface: u64,
    same_sense: bool,
    loops: Vec<(bool, Vec<V>)>,
}

fn face(ex: &Exchange, id: u64) -> FaceIn {
    let p = get(ex, id).params();
    let mut loops = Vec::new();
    for b in p[1].as_list().unwrap() {
        let bi = get(ex, rid(b));
        let outer = bi.name() == "FACE_OUTER_BOUND";
        let orientation = bi.params()[2].as_bool().unwrap();
        let lp = get(ex, rid(&bi.params()[1]));
        let mut points = Vec::new();
        if lp.name() == "VERTEX_LOOP" {
            points.push(vertex(ex, rid(&lp.params()[1])));
        } else {
            for oe in lp.params()[1].as_list().unwrap() {
                let oe = get(ex, rid(oe)).params();
                let along = oe[4].as_bool().unwrap();
                let e = get(ex, rid(&oe[3])).params();
                let same = e[4].as_bool().unwrap();
                let from = if along == same { &e[1] } else { &e[2] };
                points.push(vertex(ex, rid(from)));
            }
        }
        if !orientation {
            points.reverse();
        }
        loops.push((outer, points));
    }
    FaceIn {
        surface: rid(&p[2]),
        same_sense: p[3].as_bool().unwrap(),
        loops,
    }
}

/// The signed volume of a closed shell by the divergence theorem over its planar faces
/// (`V = 1/3 sum p0 . A`, `A` the face's area vector from its bounds): the sum of the shell's
/// faces, each with its loops counter-clockwise about the normal it states.
fn planar_volume(ex: &Exchange, shell: u64) -> f64 {
    let mut volume = 0.0;
    for f in get(ex, shell).params()[1].as_list().unwrap() {
        let f = face(ex, rid(f));
        let s = get(ex, f.surface);
        assert_eq!(s.name(), "PLANE", "planar bodies only");
        let (_, z, _) = axis(ex, rid(&s.params()[1]));
        let e = if f.same_sense { z } else { z.map(|c| -c) };
        let (mut area, mut p0) = ([0.0; 3], None);
        for (_, pts) in &f.loops {
            p0 = p0.or_else(|| pts.first().copied());
            for (i, p) in pts.iter().enumerate() {
                let q = pts[(i + 1) % pts.len()];
                let c = cross(*p, q);
                for k in 0..3 {
                    area[k] += 0.5 * c[k];
                }
            }
        }
        assert!(
            dot(area, e) > 0.0,
            "the loops run clockwise about the face's normal"
        );
        volume += dot(p0.unwrap(), area) / 3.0;
    }
    volume
}

/// The signed volume of a `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`: the outer shell's, and
/// each void's (negative: its normals point into the void).
fn solid_volume(ex: &Exchange, solid: u64) -> f64 {
    let p = get(ex, solid).params();
    let mut v = planar_volume(ex, rid(&p[1]));
    if get(ex, solid).name() == "BREP_WITH_VOIDS" {
        for o in p[2].as_list().unwrap() {
            let o = get(ex, rid(o)).params();
            assert_eq!(o[3].as_bool(), Some(true));
            v += planar_volume(ex, rid(&o[2]));
        }
    }
    v
}

fn solids(ex: &Exchange) -> Vec<u64> {
    ex.instances()
        .filter(|(_, e)| matches!(e.name(), "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"))
        .map(|(id, _)| id)
        .collect()
}

/// For a convex solid about `c0`: every face's stated normal at each of its vertices (from the
/// STEP surface's own formula, and the face's `same_sense`) points away from `c0`.
fn normals_point_out(ex: &Exchange, solid: u64, c0: V) {
    let shell = rid(&get(ex, solid).params()[1]);
    for f in get(ex, shell).params()[1].as_list().unwrap() {
        let f = face(ex, rid(f));
        let s = get(ex, f.surface);
        let sp = s.params();
        let (o, z, _) = axis(ex, rid(&sp[1]));
        let radial = |p: V| {
            let d = sub(p, o);
            let r = d.map(|_| 0.0);
            let along = dot(d, z);
            let _ = r;
            sub(d, z.map(|c| c * along))
        };
        for (_, pts) in &f.loops {
            for &p in pts {
                let n = match s.name() {
                    "PLANE" => z,
                    "CYLINDRICAL_SURFACE" => radial(p),
                    "SPHERICAL_SURFACE" => sub(p, o),
                    "CONICAL_SURFACE" => {
                        let rho = radial(p);
                        if dot(rho, rho) < 1e-18 {
                            continue;
                        }
                        let a = sp[3].as_f64().unwrap();
                        let d = unit(rho);
                        sub(d, z.map(|c| c * fmath::tan(a)))
                    }
                    "TOROIDAL_SURFACE" => {
                        let d = unit(radial(p));
                        let big = sp[2].as_f64().unwrap();
                        sub(p, [o[0] + big * d[0], o[1] + big * d[1], o[2] + big * d[2]])
                    }
                    other => panic!("{other}"),
                };
                if dot(n, n) < 1e-18 {
                    continue;
                }
                let e = if f.same_sense { n } else { n.map(|c| -c) };
                assert!(
                    dot(e, sub(p, c0)) > 0.0,
                    "{} face's normal points into the material at {p:?}",
                    s.name()
                );
            }
        }
    }
}

// ---- the tests -------------------------------------------------------------------------

#[test]
fn a_box_written_has_a_positive_signed_volume_from_its_own_entities() {
    let b = block([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]);
    let (ex, built) = round_trip(&b, "Box");
    let s = solids(&ex);
    assert_eq!(s.len(), 1);
    close(solid_volume(&ex, s[0]), 30.0, 1e-12);
    // 6 faces, 12 edges, 8 vertices, as the source has them.
    assert_eq!(built.faces().len(), 6);
    assert_eq!(built.edges().len(), 12);
    assert_eq!(built.vertices().len(), 8);
    let count = |n: &str| ex.instances().filter(|(_, e)| e.name() == n).count();
    assert_eq!(
        (
            count("ADVANCED_FACE"),
            count("EDGE_CURVE"),
            count("VERTEX_POINT")
        ),
        (6, 12, 8)
    );
    close(measure(&built).0, 30.0, 1e-9);
}

#[test]
fn a_box_with_a_cavity_is_written_as_a_void_and_its_signed_volume_is_the_difference() {
    let outer = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let cavity = block([3.0, 3.0, 3.0], [3.0, 3.0, 3.0]);
    let body = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (ex, _) = round_trip(&body, "Hollow");
    let s = solids(&ex);
    assert_eq!(s.len(), 1);
    assert_eq!(get(&ex, s[0]).name(), "BREP_WITH_VOIDS");
    close(solid_volume(&ex, s[0]), 1000.0 - 27.0, 1e-12);
}

#[test]
fn a_plate_with_a_round_hole_turns_faces_whose_normal_points_into_the_material() {
    let plate = block([0.0, 0.0, 0.0], [20.0, 20.0, 4.0]);
    let pin = scx_make::cylinder(
        &at([10.0, 10.0, -1.0]),
        mm(3.0),
        mm(6.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let body = run(|cx| boolean(&plate, &pin, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (_, built) = round_trip(&body, "Plate");
    close(measure(&built).0, 20.0 * 20.0 * 4.0 - PI * 9.0 * 4.0, 1e-7);
}

#[test]
fn a_cylinder_a_cone_a_ball_and_a_torus_keep_their_closed_form_volumes_and_face_outward() {
    let frame = at([0.5, -1.0, 2.0]);
    let cases: Vec<(&str, Brep, f64, V)> = vec![
        (
            "Cylinder",
            scx_make::cylinder(&frame, mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            PI * 4.0 * 5.0,
            [0.5, -1.0, 4.5],
        ),
        (
            "Frustum",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(1.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
            [0.5, -1.0, 3.5],
        ),
        (
            "Cone",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(0.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 9.0 * 4.0 / 3.0,
            [0.5, -1.0, 2.8],
        ),
        (
            "Ball",
            scx_make::sphere(&frame, mm(2.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            4.0 / 3.0 * PI * (2.5_f64 * 2.5 * 2.5),
            [0.5, -1.0, 2.0],
        ),
        (
            "Torus",
            scx_make::torus(&frame, mm(5.0), mm(1.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            2.0 * PI * PI * 5.0 * 1.5 * 1.5,
            [0.5, -1.0, 2.0],
        ),
    ];
    for (name, body, volume, c0) in cases {
        let (ex, built) = round_trip(&body, name);
        close(measure(&built).0, volume, 1e-6);
        let s = solids(&ex);
        assert_eq!(s.len(), 1, "{name}");
        normals_point_out(&ex, s[0], c0);
    }
}

fn ball(f: &Frame, r: f64) -> Brep {
    scx_make::sphere(f, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// How many `VERTEX_LOOP`, `EDGE_CURVE`, `FACE_BOUND` and `FACE_OUTER_BOUND` the file has.
fn boundaries(ex: &Exchange) -> [usize; 4] {
    [
        "VERTEX_LOOP",
        "EDGE_CURVE",
        "FACE_BOUND",
        "FACE_OUTER_BOUND",
    ]
    .map(|n| ex.instances().filter(|(_, e)| e.name() == n).count())
}

/// SolidCraft's `a_whole_sphere_is_written_bounded_by_a_vertex_at_its_pole` (#36265): a whole
/// sphere's seam is no edge of the ball, and a reader that finds no face inside a boundary along
/// one edge and back takes the file for empty. The face has one bound, the pole along its
/// axis (centre + radius x axis), and reads back as the ball it was.
#[test]
fn a_whole_sphere_is_written_bounded_by_its_pole() {
    for (c, z, x) in [
        ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        ([300.0, -200.0, 100.0], [0.6, 0.0, 0.8], [0.0, 1.0, 0.0]),
    ] {
        let body = ball(&frame(c, z, x), 12.5);
        let w = written(&body, "Ball");
        assert_eq!(w.edges, [[[]]], "the seam has no EDGE_CURVE");
        assert_eq!(w.vertices[0][0].len(), 1, "one pole");
        let (ex, built) = round_trip(&body, "Ball");
        assert_eq!(boundaries(&ex), [1, 0, 1, 0], "{z:?}");
        let f = face(&ex, w.faces[0][0][0].1);
        assert_eq!(f.loops.len(), 1);
        let pole = [0, 1, 2].map(|i| c[i] + 12.5 * z[i]);
        let off = sub(f.loops[0].1[0], pole);
        assert!(dot(off, off).sqrt() < 1e-9, "{z:?}: {off:?}");
        close(measure(&built).0, 4.0 / 3.0 * PI * 12.5 * 12.5 * 12.5, 1e-9);
    }
}

/// SolidCraft's `whole_spheres_are_written_bounded_by_a_pole_and_read_back` and
/// `spheres_with_a_hole_are_written_as_they_were` (#36265): a ball, a hollow ball and a ball
/// void in a box have a pole for each whole sphere's bound; a sphere whose hole misses the seam
/// (its rim is a loop of its own) keeps its edges, and so does a ball on a rod. One whose hole
/// cuts the seam has a pole too (#417, [`ball_rims`]). A drilled ball is a ring `h` high each way,
/// `4/3 pi h^3`, its sphere `4 pi R h` and its wall `4 pi r h`.
#[test]
fn spheres_with_no_hole_clear_of_their_seam_are_bounded_by_a_pole() {
    let o = at([0.0; 3]);
    let op = |a: &Brep, b: &Brep, how| run(|cx| boolean(a, b, how, cx)).unwrap().body;
    let rod = |z: V, from: f64| {
        let x = if z[0] == 0.0 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        scx_make::cylinder(
            &frame(z.map(|c| c * from), z, x),
            mm(3.0),
            mm(40.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    let (volume, area) = (
        |r: f64| 4.0 / 3.0 * PI * r * r * r,
        |r: f64| 4.0 * PI * r * r,
    );
    let (big, r) = (10.5_f64, 3.0_f64);
    let h = (big * big - r * r).sqrt();
    let ring = (volume(h), 4.0 * PI * h * (big + r));
    let (y, x) = ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    // The ball on a rod from its centre: the ball, the 40 long rod, less the rod's part inside
    // it, a cylinder h long and the cap beyond.
    let cap = PI * (big - h) * (big - h) * (3.0 * big - (big - h)) / 3.0;
    let stuck = (
        volume(big) + PI * r * r * (40.0 - h) - cap,
        area(big) - 2.0 * PI * big * (big - h) + 2.0 * PI * r * (40.0 - h) + PI * r * r,
    );
    let cube = block([-20.0; 3], [40.0; 3]);
    let sub_ = BooleanOp::Subtract;
    let cases = [
        ("ball", ball(&o, 12.5), (volume(12.5), area(12.5)), 1, 1),
        (
            "hollow ball",
            op(&ball(&o, 12.5), &ball(&o, 10.0), sub_),
            (volume(12.5) - volume(10.0), area(12.5) + area(10.0)),
            2,
            2,
        ),
        (
            "void in a box",
            op(&cube, &ball(&o, 10.0), sub_),
            (64_000.0 - volume(10.0), 9600.0 + area(10.0)),
            7,
            1,
        ),
        (
            "hole clear of the seam",
            op(&ball(&o, big), &rod(y, -20.0), sub_),
            ring,
            2,
            0,
        ),
        (
            "hole across the seam",
            op(&ball(&o, big), &rod(x, -20.0), sub_),
            ring,
            2,
            1,
        ),
        (
            "ball on a rod",
            op(&ball(&o, big), &rod(y, 0.0), BooleanOp::Union),
            stuck,
            3,
            0,
        ),
    ];
    for (case, body, (volume, area), faces, poles) in cases {
        assert_eq!(body.faces().count(), faces, "{case}");
        // (The reader may draw its own seam on a sphere with a hole, and says so.)
        let (ex, imp) = read_back(&written(&body, case).into_parts().0.text);
        assert_eq!(boundaries(&ex)[0], poles, "{case}");
        assert!(imp.unbuilt.is_empty(), "{case}: {:?}", imp.unbuilt);
        assert_eq!(imp.built.len(), 1, "{case}");
        let built = &imp.built[0].body;
        assert_eq!(built.faces().count(), faces, "{case}");
        let (v, a, _) = measure(built);
        close(v, volume, 1e-7);
        close(a, area, 1e-7);
    }
}

/// SolidCraft's `a_whole_spheres_seam_that_carries_something_stays_an_edge` (#36265), its half on
/// a seam cut in two: the vertex on it is there for a reason the sphere does not give, so both
/// halves are written. (The other half is `pmi::pmi_on_a_whole_spheres_seam_has_it_written`.)
#[test]
fn a_whole_spheres_seam_cut_in_two_stays_edges() {
    let body = ball(&at([0.0; 3]), 5.0);
    let seam = body
        .edges()
        .find(|e| e.ends()[0] != e.ends()[1])
        .unwrap()
        .id();
    let mut d = body.edit();
    d.split_edge(seam, 0.5 * PI).unwrap();
    let (split, _) = d.finish(&doc()).unwrap();
    let w = written(&split, "Ball");
    let ex = parse(&w.into_parts().0.text).unwrap().exchange;
    assert_eq!(boundaries(&ex), [0, 2, 0, 1]);
}

#[test]
fn the_context_states_the_resolution_and_a_worse_entity_is_listed_by_its_entity() {
    let b = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let zone = doc().resolution().zone().mm();
    let bad = 12.0 * zone;
    // One vertex recorded as worse than the resolution.
    let mut d = b.edit();
    let v = b.vertices().next().unwrap().id();
    let rec = Recorded {
        acc: Accuracy::new(mm(bad)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::EndsAtVertex(EdgeEnd::Start),
            bound: mm(bad),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(rec));
    let (marked, _) = d.finish(&doc()).unwrap();
    let w = written(&marked, "Marked");
    assert_eq!(w.uncertainty, zone);
    assert_eq!(w.accuracies.len(), 1);
    assert_eq!(w.accuracies[0].accuracy, bad);
    let id = w.vertices[0][0].iter().find(|(x, _)| *x == v).unwrap().1;
    assert_eq!(w.accuracies[0].entity, id);
    // The file's context says the resolution; Loosest says the worst.
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert_eq!(
        imp.read.bodies[0].context.uncertainty,
        Uncertainty::Stated(zone)
    );
    let loose = run(|cx| {
        write_bodies(
            "p",
            &[Body::new("Marked", &marked)],
            &WriteOptions::default().stating(ContextUncertainty::Loosest),
            cx,
        )
    })
    .unwrap();
    assert_eq!(loose.uncertainty, bad);
    let imp = read(
        &parse(&loose.clone().into_parts().0.text).unwrap().exchange,
        &ReadOptions::default(),
    )
    .unwrap();
    assert_eq!(imp.bodies[0].context.uncertainty, Uncertainty::Stated(bad));
}

/// A 20 x 30 x 10 block whose upright edge at (20, 30) is cut by a plane, 5 mm along both sides at
/// the bottom and so far at the top that the cut's edge there is `short` mm long; and its volume,
/// the block less the cut's triangles over the height.
fn block_with_a_short_edge(short: f64) -> (Brep, f64) {
    let near = short * std::f64::consts::FRAC_1_SQRT_2;
    let corners = [
        [0.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [20.0, 25.0, 0.0],
        [15.0, 30.0, 0.0],
        [0.0, 30.0, 0.0],
        [0.0, 0.0, 10.0],
        [20.0, 0.0, 10.0],
        [20.0, 30.0 - near, 10.0],
        [20.0 - near, 30.0, 10.0],
        [0.0, 30.0, 10.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let mut faces = vec![vec![4, 3, 2, 1, 0], vec![5, 6, 7, 8, 9]];
    faces.extend((0..5).map(|k| {
        let next = (k + 1) % 5;
        vec![k, next, next + 5, k + 5]
    }));
    let body = scx_make::polyhedron(&corners, &faces, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let cut = 10.0 * (25.0 + 5.0 * near + near * near) / 6.0;
    (body, 6000.0 - cut)
}

/// An edge longer than the resolution is an edge, whatever accuracy the file states: a block with
/// one edge just above it, written with the default and with the loosest uncertainty, that one
/// as the block is and with a vertex elsewhere recorded a hundred times worse, comes back with
/// the edge, as long as it was, and every other.
#[test]
fn an_edge_just_above_the_resolution_is_there_after_reading() {
    let zone = doc().resolution().zone().mm();
    let bad = 100.0 * zone;
    for over in [1.001, 1.1, 1.9] {
        let short = over * zone;
        let (body, volume) = block_with_a_short_edge(short);
        // The vertex at the origin, away from the short edge.
        let mut d = body.edit();
        let far = body
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 0.0)).length() == 0.0)
            .unwrap()
            .id();
        let rec = Recorded {
            acc: Accuracy::new(mm(bad)).unwrap(),
            basis: Basis::Certified(Cert {
                claim: Claim::EndsAtVertex(EdgeEnd::Start),
                bound: mm(bad),
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        };
        d.vertex_mut(far).unwrap().accuracy = Some(Arc::new(rec));
        let (marked, _) = d.finish(&doc()).unwrap();
        for (body, stating, stated) in [
            (&body, ContextUncertainty::Resolution, zone),
            (&body, ContextUncertainty::Loosest, zone),
            (&marked, ContextUncertainty::Resolution, zone),
            (&marked, ContextUncertainty::Loosest, bad),
        ] {
            let what = format!("{short} mm in a file stating {stated} mm");
            let opts = WriteOptions::default().stating(stating);
            let w = run(|cx| write_bodies("part", &[Body::new("Block", body)], &opts, cx)).unwrap();
            assert_eq!(w.uncertainty, stated, "{what}");
            let (_, imp) = read_back(&w.into_parts().0.text);
            assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
            assert_eq!(imp.built.len(), 1, "{what}");
            let built = &imp.built[0];
            assert_eq!(
                imp.read.bodies[0].context.uncertainty,
                Uncertainty::Stated(stated),
                "{what}"
            );
            assert!(built.notes.is_empty(), "{what}: {:?}", built.notes);
            let b = &built.body;
            assert_eq!(
                [b.faces().len(), b.edges().len(), b.vertices().len()],
                [7, 15, 10],
                "{what}"
            );
            let at = |v| b.vertex(v).unwrap().point();
            let lengths: Vec<f64> = b
                .edges()
                .map(|e| e.ends().map(at))
                .map(|[p, q]| (p - q).length())
                .filter(|l| *l < 1.0)
                .collect();
            assert_eq!(lengths.len(), 1, "{what}: {lengths:?}");
            assert!((lengths[0] - short).abs() <= 1e-13, "{what}: {lengths:?}");
            close(measure(b).0, volume, 1e-12);
        }
    }
}

#[test]
fn one_context_serves_every_body_of_the_document() {
    let a = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = scx_make::cylinder(
        &at([5.0, 0.0, 0.0]),
        mm(1.0),
        mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let w = run(|cx| {
        write_bodies(
            "p",
            &[Body::new("A", &a), Body::new("B", &b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let contexts = w
        .clone()
        .into_parts()
        .0
        .exchange
        .instances()
        .filter(|(_, e)| e.has("GEOMETRIC_REPRESENTATION_CONTEXT"))
        .count();
    assert_eq!(contexts, 1);
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert_eq!(imp.built.len(), 2);
}

#[test]
fn validation_properties_are_the_bodys_volume_area_and_centroid() {
    let b = block([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]);
    let w = written(&b, "Box");
    assert_eq!(w.validation.len(), 1);
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let props = validation::read(&ex);
    let figures: Vec<Quantity> = props.iter().map(|s| s.quantity).collect();
    let [
        Quantity::Volume(volume),
        Quantity::Area(area),
        Quantity::Centre(c),
    ] = figures[..]
    else {
        panic!("{figures:?}")
    };
    assert!(props.iter().all(|s| s.definition == props[0].definition));
    close(volume, 30.0, 1e-9);
    close(area, 62.0, 1e-9);
    for (got, want) in c.iter().zip([2.0, -0.5, 6.5]) {
        close(*got, want, 1e-9);
    }
    // And they agree with the mass integrals of the body read back.
    let (_, built) = round_trip(&b, "Box");
    let (v, a, _) = measure(&built);
    close(volume, v, 1e-7);
    close(area, a, 1e-7);
    // Off, none is written.
    let w = run(|cx| {
        write_bodies(
            "p",
            &[Body::new("Box", &b)],
            &WriteOptions::default().without_validation(),
            cx,
        )
    })
    .unwrap();
    assert!(validation::read(&w.clone().into_parts().0.exchange).is_empty());
}

#[test]
fn a_cavity_body_has_the_volume_of_its_material_in_its_validation_properties() {
    let outer = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let cavity = block([3.0, 3.0, 3.0], [3.0, 3.0, 3.0]);
    let body = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let w = written(&body, "Hollow");
    let figures: Vec<Quantity> = validation::read(&w.clone().into_parts().0.exchange)
        .iter()
        .map(|s| s.quantity)
        .collect();
    let [
        Quantity::Volume(volume),
        Quantity::Area(area),
        Quantity::Centre(c),
    ] = figures[..]
    else {
        panic!("{figures:?}")
    };
    close(volume, 973.0, 1e-9);
    close(area, 600.0 + 54.0, 1e-9);
    // The cavity is off centre, so the centroid moves away from it: (5*1000 - 4.5*27)/973.
    close(c[0], (5.0 * 1000.0 - 4.5 * 27.0) / 973.0, 1e-9);
}

/// A body of `kind` whose curved face's trims stand 1e-5 off its edges, each gap recorded with `basis`.
/// A sampled record is the gap itself, with none of the fixture's room (a thousandth): no search can
/// tell the two apart, so it stays unproved (row PF8739).
fn stood_off(kind: Kind, basis: Basis) -> Brep {
    stood_off_by(kind, basis, 1e-5)
}

fn stood_off_by(kind: Kind, basis: Basis, offset: f64) -> Brep {
    let room = if matches!(basis, Basis::Sampled { .. }) {
        1.001
    } else {
        1.0
    };
    let mut d = loose(kind, 0, 2, offset).unwrap();
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        for u in (d.face_mut(f).unwrap().loops.iter_mut()).flat_map(|l| &mut l.uses) {
            let made = u.bound.take();
            u.bound = made.map(|r| {
                let acc = Accuracy::new(mm(r.acc.length().mm() / room)).unwrap();
                Arc::new(Recorded { acc, basis })
            });
        }
    }
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

fn gap_proved() -> Basis {
    Basis::Certified(Cert {
        claim: Claim::PcurveOnSurface,
        bound: mm(1e-5),
        method: Method::Interval,
        reads: Reads::NONE,
    })
}

const GAP_SAMPLED: Basis = Basis::Sampled {
    owed: Owed::CurveOnSurface,
};

/// The write of `b` with its figures asked at `accuracy`, and the figures its file states.
fn figures_at(b: &Brep, accuracy: f64) -> (Written, Vec<validation::Stated>) {
    let mut opts = WriteOptions::default();
    opts.validation = Some(RelAccuracy::new(accuracy).unwrap());
    let w = run(|cx| write_bodies("p", &[Body::new("B", b)], &opts, cx)).unwrap();
    let stated = validation::read(&parse(&w.clone().into_parts().0.text).unwrap().exchange);
    (w, stated)
}

/// Row PF7143 (t2 1268W): an area whose error is no bound is not written: a cone's wall closed onto edges
/// 1e-5 off it is read about the apex, where no turn of the surface is bounded. The report names the
/// part, with the figures. A cylinder's, with its gaps proved, is written, and owes nothing.
#[test]
fn an_area_no_bound_stands_behind_is_not_in_the_file() {
    for (kind, debt) in [(Kind::Cylinder, None), (Kind::Cone, Some(Owed::StripArea))] {
        let what = kind.name();
        let (w, stated) = figures_at(&stood_off(kind, gap_proved()), 1e-2);
        let v = match (&w.validation[..], &w.omitted[..]) {
            ([v], []) if debt.is_none() => v,
            ([], [(0, Omitted::Inexact(v))]) if debt.is_some() => v,
            _ => panic!("{what}: {:?} {:?}", w.validation, w.omitted),
        };
        assert_eq!(stated.len(), if debt.is_none() { 3 } else { 0 }, "{what}");
        assert_eq!((v.area_owed, v.gaps_proved), (debt, true), "{what}");
        assert!(
            v.area_error <= 1e-2 * v.area && v.volume.is_some(),
            "{what}"
        );
        assert!(!w.provenance().sampled.contains_key(&Owed::FigureGaps));
    }
}

/// Row PF8739: a body whose gaps are only sampled has its volume, area and centroid in the file, and the
/// file's own lines say that they rest on sampling. The figures are the proved twin's. (Asked for no more
/// than 1e-2, a bound a hair past the record is narrow enough, and the gaps are proved.)
#[test]
fn figures_on_sampled_gaps_are_written_and_the_file_says_so() {
    let (w, stated) = figures_at(&stood_off(Kind::Cylinder, GAP_SAMPLED), 1e-6);
    assert_eq!((stated.len(), &w.omitted[..]), (3, &[][..]), "{stated:?}");
    assert!(!w.validation[0].gaps_proved && w.validation[0].area_owed.is_none());
    let (twin, _) = figures_at(&stood_off(Kind::Cylinder, gap_proved()), 1e-6);
    let (v, t) = (w.validation[0], twin.validation[0]);
    assert_eq!(
        (v.volume, v.area, v.centroid),
        (t.volume, t.area, t.centroid)
    );
    assert_eq!(w.provenance().sampled.get(&Owed::FigureGaps), Some(&1));
    assert!(w.clone().into_parts().0.text.contains("figure_gaps 1"));
}

/// Row PF8739: no figure is in a file whose error, the sampled gaps counted, is past the accuracy asked: a
/// cylinder's gaps are widened by a twentieth at a time until its figures are left out. The last body
/// written is within the accuracy, the first left out is just past it, and only its gaps take it there.
#[test]
fn figures_whose_sampled_gaps_are_just_past_the_accuracy_are_left_out() {
    let accuracy = 1e-6;
    // A centroid's error is held against the body's size (row PF8662).
    let reached = |v: &scx_step::write::Validation| {
        let scalars = (v.volume_error / v.volume.unwrap()).max(v.area_error / v.area);
        scalars.max(v.centroid_error / v.size)
    };
    let (mut offset, mut written) = (1e-4, 0);
    let past = loop {
        assert!(offset < 1e-2, "never left out");
        let (w, stated) = figures_at(&stood_off_by(Kind::Cylinder, GAP_SAMPLED, offset), accuracy);
        let owed = w.provenance().sampled.get(&Owed::FigureGaps).copied();
        match (&w.validation[..], &w.omitted[..]) {
            ([v], []) => {
                assert!(
                    !v.gaps_proved && reached(v) <= accuracy,
                    "{offset:e}: {v:?}"
                );
                assert_eq!((stated.len(), owed), (3, Some(1)), "{offset:e}");
                written += 1;
            }
            ([], [(0, Omitted::Inexact(v))]) => {
                // a debt only for figures the file holds
                assert_eq!((stated.len(), owed), (0, None), "{offset:e}");
                break *v;
            }
            other => panic!("{offset:e}: {other:?}"),
        }
        offset *= 1.05;
    };
    assert!(written > 0, "{past:?}");
    assert!(!past.gaps_proved && past.area_owed.is_none(), "{past:?}");
    let off = reached(&past);
    assert!(off > accuracy && off < 1.2 * accuracy, "{off:e}");
}

#[test]
fn an_assembly_places_each_child_where_its_frame_says() {
    let unit = block([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let turned = frame([10.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let lifted = at([0.0, 0.0, 7.0]);
    let parts = [
        Part {
            name: "Root",
            part_number: "",
            revision: "",
            bodies: vec![],
            children: vec![
                Child::new(1, turned),
                Child {
                    name: "second",
                    ..Child::new(1, lifted)
                },
            ],
            ..Part::default()
        },
        Part {
            name: "Brick",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Brick", &unit)],
            children: vec![],
            ..Part::default()
        },
    ];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    // The body is built once and placed twice.
    assert_eq!(imp.built.len(), 1);
    let body = imp.built[0].entity;
    let placed: Vec<_> = imp.read.products.placements_of(body).collect();
    assert_eq!(placed.len(), 2);
    let origin = |p: &scx_step::PlacedBody| {
        let a = p.world.placed().unwrap();
        (
            a.apply(Point3::new(0.0, 0.0, 0.0)),
            a.apply(Point3::new(1.0, 0.0, 0.0)),
        )
    };
    let mut found = placed.iter().map(|p| origin(p)).collect::<Vec<_>>();
    found.sort_by(|a, b| a.0.x.partial_cmp(&b.0.x).unwrap());
    // The lifted brick: origin (0,0,7), its x axis along x.
    assert!((found[0].0 - Point3::new(0.0, 0.0, 7.0)).length() < 1e-12);
    assert!((found[0].1 - Point3::new(1.0, 0.0, 7.0)).length() < 1e-12);
    // The turned brick: origin (10,0,0), its x axis along y.
    assert!((found[1].0 - Point3::new(10.0, 0.0, 0.0)).length() < 1e-12);
    assert!((found[1].1 - Point3::new(10.0, 1.0, 0.0)).length() < 1e-12);
    assert!(
        ex.instances()
            .any(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                && e.params()[0].as_str() == Some("Brick:1"))
    );
    assert!(
        ex.instances()
            .any(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                && e.params()[0].as_str() == Some("second"))
    );
}

/// #23253: each `ADVANCED_FACE` is written with the name given for its part, body and face,
/// and nothing else in the file changes; a quote in a name is doubled.
#[test]
fn named_faces_are_written_with_their_names_and_nothing_else_changes() {
    let unit = block([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let parts = [
        Part {
            name: "Root",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Air", &unit), Body::new("Steel", &unit)],
            children: vec![Child::new(1, at([5.0, 0.0, 0.0]))],
            ..Part::default()
        },
        Part {
            name: "Insert",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Magnet", &unit)],
            children: vec![],
            ..Part::default()
        },
    ];
    let plain = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let faces = |p: usize, b: usize| plain.faces[p][b].clone();
    let (root, insert) = (faces(0, 0), faces(1, 0));
    let names = [
        (0, 0, root[2], "outer"),
        (0, 0, root[4], "outer"),
        (1, 0, insert[1], "probe's face"),
        // An empty name leaves the face unnamed.
        (0, 1, faces(0, 1)[0], ""),
    ];
    let opts =
        WriteOptions::default().naming_faces(names.iter().map(|&(part, body, f, name)| FaceName {
            part,
            body,
            face: f.0,
            name: name.to_owned(),
        }));
    let named = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(named.faces, plain.faces);
    let mut expected = plain.clone().into_parts().0.text.clone();
    for (id, encoded) in [
        (root[2].1, "outer"),
        (root[4].1, "outer"),
        (insert[1].1, "probe''s face"),
    ] {
        let prefix = format!("#{id}=ADVANCED_FACE(''");
        assert!(expected.contains(&prefix), "{prefix}");
        expected = expected.replace(&prefix, &format!("#{id}=ADVANCED_FACE('{encoded}'"));
    }
    assert_eq!(named.clone().into_parts().0.text, expected);
    // The reader gets the faces back by name.
    let ex = parse(&named.clone().into_parts().0.text).unwrap().exchange;
    let face_name = |id: u64| ex.get(id).unwrap().params()[0].as_str().unwrap().to_owned();
    assert_eq!(face_name(insert[1].1), "probe's face");
}

#[test]
fn the_files_that_cannot_be_written_are_typed_errors() {
    fn part<'a>(unit: &'a Brep, children: Vec<Child<'a>>) -> Part<'a> {
        Part {
            name: "P",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("B", unit)],
            children,
            ..Part::default()
        }
    }
    let unit = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let opts = WriteOptions::default();
    // A root that is not a part, and parts with nothing in them.
    assert_eq!(
        run(|cx| write(&[], 0, &opts, cx)).unwrap_err(),
        WriteError::Nothing
    );
    let empty = Part::default();
    assert_eq!(
        run(|cx| write(&[empty], 0, &opts, cx)).unwrap_err(),
        WriteError::Nothing
    );
    // A child that is not a part, and a part inside itself.
    let bad = [part(&unit, vec![Child::new(3, at([0.0; 3]))])];
    assert_eq!(
        run(|cx| write(&bad, 0, &opts, cx)).unwrap_err(),
        WriteError::BadReference { part: 0 }
    );
    let own = [part(&unit, vec![Child::new(0, at([0.0; 3]))])];
    let e = run(|cx| write(&own, 0, &opts, cx)).unwrap_err();
    assert_eq!(e, WriteError::Recursive);
    assert_eq!(e.name(), "step_write_recursive");
}

#[test]
fn the_same_body_written_twice_is_the_same_bits() {
    let b = scx_make::torus(
        &at([0.0; 3]),
        mm(5.0),
        mm(1.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(
        written(&b, "T").into_parts().0.text,
        written(&b, "T").into_parts().0.text
    );
}

/// A mirror image turns every quadric's sense ([`scx_num::frame::Sense::Reversed`]) and its
/// frame left-handed: the writer must state the same points and the face's normal out of the
/// material all the same.
#[test]
fn a_mirrored_body_is_written_with_its_reversed_surfaces_facing_out() {
    use scx_num::math::Affine;
    let mirror = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.3, -0.4)).unwrap();
    let frame = at([0.5, -1.0, 2.0]);
    let cases: Vec<(&str, Brep, f64, V)> = vec![
        (
            "Cylinder",
            scx_make::cylinder(&frame, mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            PI * 4.0 * 5.0,
            [0.5, -1.0, 4.5],
        ),
        (
            "Frustum",
            scx_make::cone(
                &frame,
                [mm(1.0), mm(3.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
            [0.5, -1.0, 4.0],
        ),
        (
            "Ball",
            scx_make::sphere(&frame, mm(2.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            4.0 / 3.0 * PI * (2.5_f64 * 2.5 * 2.5),
            [0.5, -1.0, 2.0],
        ),
        (
            "Torus",
            scx_make::torus(&frame, mm(5.0), mm(1.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            2.0 * PI * PI * 5.0 * 1.5 * 1.5,
            [0.5, -1.0, 2.0],
        ),
    ];
    for (name, body, volume, c0) in cases {
        let mut d = body.edit();
        d.transform(&mirror, &doc()).unwrap();
        let (m, _) = d.finish(&doc()).unwrap();
        use scx_num::frame::Sense::Reversed;
        use scx_surface::Surface as S;
        assert!(
            m.faces().any(|f| match f.surface() {
                S::Cylinder(c) => c.sense() == Reversed,
                S::Cone(c) => c.sense() == Reversed,
                S::Sphere(c) => c.sense() == Reversed,
                S::Torus(c) => c.sense() == Reversed,
                _ => false,
            }),
            "{name}: the mirror left every sense forward"
        );
        let (ex, built) = round_trip(&m, name);
        close(measure(&built).0, volume, 1e-6);
        let c = mirror.apply(Point3::new(c0[0], c0[1], c0[2]));
        let s = solids(&ex);
        normals_point_out(&ex, s[0], [c.x, c.y, c.z]);
    }
}

#[test]
fn a_horn_torus_written_and_read_back_keeps_its_closed_form_volume_and_area() {
    // SP9: the writer gives a DEGENERATE_TOROIDAL_SURFACE, the reader the horn torus.
    let b = scx_make::torus(
        &at([0.0; 3]),
        mm(2.0),
        mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let w = written(&b, "horn");
    assert!(
        w.clone()
            .into_parts()
            .0
            .text
            .contains("DEGENERATE_TOROIDAL_SURFACE")
    );
    assert!(!w.clone().into_parts().0.text.contains("=TOROIDAL_SURFACE"));
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    assert_eq!(
        ex,
        w.clone().into_parts().0.exchange,
        "parse(write(x)) == x"
    );
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let built = &imp.built[0].body;
    // The pole is a pinch (two lobes meet there), the one finding a horn torus has, as the
    // made body's has.
    assert!(matches!(
        imp.built[0].findings.list[..],
        [scx_check::Finding::VertexNotManifold { pieces: 2, .. }]
    ));
    assert_eq!(
        (built.faces().len(), built.shells().len()),
        (b.faces().len(), b.shells().len())
    );
    let (v, a, _) = measure(built);
    close(v, 2.0 * PI * PI * 2.0 * 4.0, 1e-8);
    close(a, 4.0 * PI * PI * 2.0 * 2.0, 1e-8);
}

/// Every `EDGE_CURVE` of a written file has exactly two uses: the file's own entity graph.
fn edges_have_two_uses(ex: &Exchange) {
    let mut uses = std::collections::BTreeMap::<u64, usize>::new();
    for (_, inst) in ex.instances() {
        if inst.name() == "ORIENTED_EDGE" {
            *uses.entry(rid(&inst.params()[3])).or_default() += 1;
        }
    }
    assert!(!uses.is_empty());
    assert!(uses.values().all(|&n| n == 2), "{uses:?}");
}

/// `body`, which has one edge of four uses, written: one `EDGE_CURVE` more than the body has
/// edges (one for each wedge of material at the line), each used twice.
fn four_uses_written(body: &Brep, name: &str) -> Written {
    assert_eq!(body.edges().filter(|e| e.fins().len() == 4).count(), 1);
    let w = written(body, name);
    assert_eq!(w.edges[0][0].len(), body.edges().count() + 1);
    edges_have_two_uses(&w.clone().into_parts().0.exchange);
    w
}

#[test]
fn a_solid_with_an_edge_of_four_uses_is_written_as_two_manifold_edges() {
    // Research 88 `BB1`: two blocks united along one shared edge, which the Boolean builds
    // as an edge of four uses (D5, BO31), as it does where a bore runs within the resolution
    // of a tube's wall. A `MANIFOLD_SOLID_BREP` uses each edge twice: the line is written
    // as two `EDGE_CURVE`s on the same two vertices, one for each wedge of material (the pin
    // splits it the same way, `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary`).
    let a = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = block([1.0, 1.0, 0.0], [1.0, 1.0, 1.0]);
    let body = run(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let w = four_uses_written(&body, "touch");
    // The wedges meet only along the line, whose two edges the file does not join: the two
    // blocks read back as two solids, of the faces and the volume the body has.
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 2);
    assert!(imp.built.iter().all(|b| b.findings.list.is_empty()));
    let faces: usize = imp.built.iter().map(|b| b.body.faces().len()).sum();
    assert_eq!(faces, body.faces().len());
    let volume: f64 = imp.built.iter().map(|b| measure(&b.body).0).sum();
    close(volume, measure(&body).0, 1e-7);
    close(volume, 2.0, 1e-7);
    // Each block alone writes, and the two apart write as two solids.
    let apart = block([1.5, 1.5, 0.0], [1.0, 1.0, 1.0]);
    let two = run(|cx| boolean(&a, &apart, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let (ex, _) = read_back(&written(&two, "apart").into_parts().0.text);
    assert_eq!(solids(&ex).len(), 2);
}

/// `block` less a cylinder, the Boolean's body; the cylinder's frame is at `o`.
fn block_less_cylinder(size: V, o: V, radius: f64, height: f64) -> Brep {
    let a = block([0.0; 3], size);
    let hole = scx_make::cylinder(
        &at(o),
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    run(|cx| boolean(&a, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_hole_tangent_to_the_outline_is_written_as_a_manifold_boundary() {
    // The pin's `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary`. The wall
    // between the hole and the outside is thinner than the resolution along the tangent line,
    // and the Boolean opens it there (PF2786, Brett's sub-resolution ruling 12-10 (a), (b)):
    // the body is a manifold, so the file is too, every `EDGE_CURVE` of two uses, and reads
    // back to the same faces and edges. (Before PF2786 the line was one edge of four uses,
    // written as two; `a_solid_with_an_edge_of_four_uses_is_written_as_two_manifold_edges`
    // still writes those.)
    // The mouth's edges are Measured (the zone off the plane), so the reader writes their
    // pcurves as their exact projections. Truth: the block less the hole's cylinder, from the
    // closed form, within the mouth's recorded bound.
    let body = block_less_cylinder([31.0, 29.0, 10.0], [5.0, 14.5, -1.0], 5.0, 12.0);
    assert!(body.edges().all(|e| e.fins().len() == 2));
    let [r] = body.removed() else {
        panic!("removed {:?}", body.removed());
    };
    let w = written(&body, "tangent");
    edges_have_two_uses(&w.clone().into_parts().0.exchange);
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let [read] = &imp.built[..] else {
        panic!("{} bodies", imp.built.len());
    };
    // The mouth's edges stand where the surfaces part by the zone, Measured, so the reader
    // projects them onto the plane; nothing is fitted or turned.
    assert!(mouth_projected(&w.clone().into_parts().0.exchange, &read.notes) > 0);
    let built = &read.body;
    assert_eq!(built.faces().len(), body.faces().len());
    assert_eq!(built.edges().count(), body.edges().count());
    let want = 31.0 * 29.0 * 10.0 - PI * 25.0 * 10.0;
    let got = measure(built).0;
    assert!(
        (got - want).abs() <= r.bound + 1e-7 * want,
        "{got} vs {want} within {}",
        r.bound
    );
}

#[test]
fn a_blind_hole_tangent_to_a_side_is_written_as_a_manifold_boundary() {
    // The pin's `a_blind_hole_tangent_to_a_side_leaves_the_side_a_crack`: a blind hole whose
    // side touches the block's side along a line from the hole's flat end to the top. The wall
    // between them is thinner than the resolution beside the line, and the Boolean opens it,
    // the mouth closing on the hole's end rim (PF2887, Brett's sub-resolution ruling 12-10
    // (a), (b)): the body is a manifold, written with every `EDGE_CURVE` of two uses, and reads
    // back to the same faces and edges. Before PF2887 the line was one edge of four uses, the
    // side one face on both sides of it, written as two edges the reader joined (PF1070;
    // still written and joined by `a_prism_of_a_pinched_profile_is_written_as_a_manifold_boundary`).
    // The pin keeps the crack. Truth: the closed form, within the mouth's recorded bound.
    let body = block_less_cylinder([30.0, 20.0, 10.0], [10.0, 15.0, 2.0], 5.0, 9.0);
    assert!(body.edges().all(|e| e.fins().len() == 2));
    let [r] = body.removed() else {
        panic!("removed {:?}", body.removed());
    };
    let w = written(&body, "blind");
    edges_have_two_uses(&w.clone().into_parts().0.exchange);
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let [read] = &imp.built[..] else {
        panic!("{} bodies", imp.built.len());
    };
    // The mouth's lines stand the zone off the side, and the end rim's arcs between them come
    // within the zone of it: the reader projects all four onto the side's plane, nothing fitted
    // (ruling 12-11 on opened-mouth edges at the zone).
    assert_eq!(
        mouth_projected(&w.clone().into_parts().0.exchange, &read.notes),
        4
    );
    let built = &read.body;
    assert_eq!(built.faces().len(), body.faces().len());
    assert_eq!(built.edges().count(), body.edges().count());
    let want = 6000.0 - PI * 25.0 * 8.0;
    let got = measure(built).0;
    assert!(
        (got - want).abs() <= r.bound + 1e-7 * want,
        "{got} vs {want} within {}",
        r.bound
    );
}

#[test]
fn a_prism_of_a_pinched_profile_is_written_as_a_manifold_boundary() {
    // PF1155 (PF75 #24571): a 40 x 20 rectangle less an r 5 disc touching its right side
    // from inside, read by `find_profiles` (a region pinched at the touch point) and extruded
    // 10. The solid touches itself along the touch line: one edge of four fins there, whose
    // cap vertices each loop of the cap passes. The file has the pin's form, two edges on the
    // line, one for each wedge of material; the reader joins them (PF1070). Truth: the closed
    // form 10 (800 - 25 pi), and the body's own faces and edges.
    use scx_num::budget::Budget;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::{Segment, find_profiles};
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::from(a), Point2::from(b));
    for sense in [Sense::Forward, Sense::Reversed] {
        let drawing = [
            l([0.0, 0.0], [40.0, 0.0]),
            l([40.0, 0.0], [40.0, 10.0]),
            l([40.0, 10.0], [40.0, 20.0]),
            l([40.0, 20.0], [0.0, 20.0]),
            l([0.0, 20.0], [0.0, 0.0]),
            Segment::circle(Point2::new(35.0, 10.0), 5.0, sense),
        ];
        let found = find_profiles(
            &drawing,
            doc().resolution(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let region = found
            .profiles
            .iter()
            .map(|p| &p.region)
            .find(|r| !r.pinches().is_empty())
            .unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(10.0));
        let body = scx_make::extrude(region, &at([0.0; 3]), span, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let _ = four_uses_written(&body, "pinched");
        let (_, built) = round_trip(&body, "pinched");
        assert_eq!(built.faces().len(), body.faces().len(), "{sense:?}");
        assert_eq!(built.edges().count(), body.edges().count(), "{sense:?}");
        assert_eq!(
            built.vertices().count(),
            body.vertices().count(),
            "{sense:?}"
        );
        close(measure(&built).0, 10.0 * (800.0 - PI * 25.0), 1e-7);
    }
}

/// One segment of a revolved region: `(centre, start, end)`, `None` centre a line.
type Seg = (Option<[f64; 2]>, [f64; 2], [f64; 2]);

/// A planar region of lines and arcs (`(centre, start, end)`, counter-clockwise; `None` centre a
/// line), in the frame's `x` (radius) and `y` (along the axis), revolved about the frame's `z`.
fn revolved(segs: &[Seg], turn: scx_make::Turn) -> Brep {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let outer = segs
        .iter()
        .map(|&(c, a, b)| match c {
            None => Segment::line(Point2::from(a), Point2::from(b)),
            Some(c) => Segment::arc(
                Point2::from(c),
                Point2::from(a),
                Point2::from(b),
                Sense::Forward,
            ),
        })
        .collect();
    let region = Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    scx_make::revolve(
        &region,
        &frame([3.0, -2.0, 1.5], [1.0, 2.0, 3.0], [-3.0, 0.5, 1.0]),
        turn,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// Row `PF1080a`: revolve's spindle torus parts (its procedural revolution of the arc, proved
/// a spindle torus by `Revolution::spindle`) are written as `DEGENERATE_TOROIDAL_SURFACE`
/// with `select_outer` true for the apple and false for the lemon, never as a B-spline net,
/// and read back as the same solid (volume, area and first moments; a face whose `same_sense`
/// were wrong would fail the import check or turn the volume): the apple of a disc over the
/// axis (whole turn), a band of an apple between two half planes (part of a turn, the arc short
/// of the axis), half a lemon closed by the disc in its widest circle (whole turn), and a whole
/// lemon, one face between two poles (its loop on the copy of `u` below the net's own, read
/// there since PF1163).
#[test]
fn a_spindle_torus_part_is_written_as_its_degenerate_torus() {
    use scx_make::Turn;
    let s3 = 3.0_f64.sqrt();
    let cases = [
        (
            "apple",
            revolved(
                &[
                    (Some([4.0, 0.0]), [0.0, -3.0], [0.0, 3.0]),
                    (None, [0.0, 3.0], [0.0, -3.0]),
                ],
                Turn::Full,
            ),
            ".T.",
        ),
        (
            "apple band",
            revolved(
                &[
                    (Some([1.0, 0.0]), [1.0, -2.0], [1.0, 2.0]),
                    (None, [1.0, 2.0], [1.0, -2.0]),
                ],
                Turn::Partial { from: 0.0, to: 2.0 },
            ),
            ".T.",
        ),
        (
            "half lemon",
            revolved(
                &[
                    (Some([-1.0, 0.0]), [0.0, -s3], [1.0, 0.0]),
                    (None, [1.0, 0.0], [0.0, 0.0]),
                    (None, [0.0, 0.0], [0.0, -s3]),
                ],
                Turn::Full,
            ),
            ".F.",
        ),
        (
            "lemon",
            revolved(
                &[
                    (Some([-1.0, 0.0]), [0.0, -s3], [0.0, s3]),
                    (None, [0.0, s3], [0.0, -s3]),
                ],
                Turn::Full,
            ),
            ".F.",
        ),
    ];
    for (name, body, flag) in cases {
        let w = written(&body, name);
        assert!(
            w.clone()
                .into_parts()
                .0
                .text
                .lines()
                .any(|l| l.contains("DEGENERATE_TOROIDAL_SURFACE") && l.contains(flag)),
            "{name}: no DEGENERATE_TOROIDAL_SURFACE with select_outer {flag}"
        );
        assert!(
            !w.clone().into_parts().0.text.contains("B_SPLINE_SURFACE"),
            "{name}: a net written"
        );
        // The reader makes the part as its exact NURBS form and fits the pcurves of edges that
        // are no iso line of it (proved, noted `Fitted`); nothing is turned or recognised.
        let (ex, imp) = read_back(&w.clone().into_parts().0.text);
        assert_eq!(
            ex,
            w.clone().into_parts().0.exchange,
            "{name}: parse(write(x)) == x"
        );
        assert!(imp.unbuilt.is_empty(), "{name}: {:?}", imp.unbuilt);
        assert_eq!(imp.built.len(), 1, "{name}");
        let built = &imp.built[0];
        assert!(
            built.notes.iter().all(|n| matches!(
                n,
                Note::PastRatio { .. } | Note::Fitted { proved: true, .. }
            )),
            "{name}: {:?}",
            built.notes
        );
        assert!(
            built.findings.list.is_empty(),
            "{name}: {:?}",
            built.findings
        );
        let (v0, a0, f0) = measure(&body);
        let (v1, a1, f1) = measure(&built.body);
        close(v1, v0, 1e-7);
        close(a1, a0, 1e-7);
        for i in 0..3 {
            close(f1[i], f0[i], 1e-6);
        }
    }
}

/// The pin's `a_far_from_origin_cylindrical_cavity_keeps_its_void_orientation` (#23916,
/// #23913, PF58): a cylinder (radius 2.25, height 5) at (500, 400, 300) less a cylindrical
/// cavity (radius 1.2, height 3) centred in it, its axis along the outer one's or leaning
/// 7:24, written and read back with the void's `ORIENTED_CLOSED_SHELL` flag as written or
/// flipped: one solid whose volume is the closed form `pi (2.25^2 5 - 1.2^2 3)`, never the
/// outer volume plus the void's.
#[test]
fn a_far_from_origin_cylindrical_cavity_keeps_its_void_orientation() {
    let o = [500.0, 400.0, 300.0];
    let expected = PI * (2.25 * 2.25 * 5.0 - 1.2 * 1.2 * 3.0);
    let outer = scx_make::cylinder(&at(o), mm(2.25), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for tilted in [false, true] {
        // The cavity's centre stays at the outer cylinder's (500, 400, 302.5), its base half
        // its height behind along its axis.
        let place = if tilted {
            frame(
                [499.58, 400.0, 301.06],
                [0.28, 0.0, 0.96],
                [0.96, 0.0, -0.28],
            )
        } else {
            frame([500.0, 400.0, 301.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
        };
        let cavity = scx_make::cylinder(&place, mm(1.2), mm(3.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let body = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let w = written(&body, "far_cavity");
        assert!(
            w.clone()
                .into_parts()
                .0
                .text
                .contains("ORIENTED_CLOSED_SHELL"),
            "tilted={tilted}"
        );
        for flip in [false, true] {
            let text = if flip {
                w.clone()
                    .into_parts()
                    .0
                    .text
                    .lines()
                    .map(|l| {
                        if !l.contains("ORIENTED_CLOSED_SHELL") {
                            return l.to_owned();
                        }
                        if l.contains(".T.)") {
                            l.replace(".T.)", ".F.)")
                        } else {
                            l.replace(".F.)", ".T.)")
                        }
                    })
                    .collect::<Vec<_>>()
                    .join("\n")
            } else {
                w.clone().into_parts().0.text.clone()
            };
            let (_, imp) = read_back(&text);
            let case = format!("tilted={tilted} flip={flip}");
            assert!(imp.unbuilt.is_empty(), "{case}: {:?}", imp.unbuilt);
            assert_eq!(imp.built.len(), 1, "{case}");
            let v = measure(&imp.built[0].body).0;
            assert!(
                (v - expected).abs() <= 1e-4,
                "{case}: volume {v} != {expected}"
            );
        }
    }
}

/// `b` written, with its first `ADVANCED_FACE`'s surface wrapped in a
/// `RECTANGULAR_TRIMMED_SURFACE` of senses `(us, vs)`, the face's `same_sense` turned when the
/// senses differ (the trimmed surface's normal is then the basis's reversed).
fn trimmed_face(b: &Brep, us: bool, vs: bool) -> String {
    let text = written(b, "trimmed").into_parts().0.text;
    let next = text
        .split('#')
        .filter_map(|s| s.split('=').next()?.trim().parse::<u64>().ok())
        .max()
        .unwrap()
        + 1;
    let at = text.find("ADVANCED_FACE(").unwrap();
    let end = at + text[at..].find(';').unwrap();
    let face = &text[at..end];
    // ADVANCED_FACE('',(bounds),#surface,.T.)
    let (head, sense) = face.rsplit_once(',').unwrap();
    let (bounds, surface) = head.rsplit_once(',').unwrap();
    let same = sense.starts_with(".T.");
    let turned = same == (us == vs);
    let flag = |b: bool| if b { ".T." } else { ".F." };
    let new_face = format!("{bounds},#{next},{})", flag(turned));
    let wrap = format!(
        "#{next}=RECTANGULAR_TRIMMED_SURFACE('',{surface},-1.E3,1.E3,-1.E3,1.E3,{},{});\n",
        flag(us),
        flag(vs)
    );
    let mut out = String::with_capacity(text.len() + wrap.len());
    out.push_str(&text[..at]);
    out.push_str(&new_face);
    out.push_str(&text[end..]);
    let data = out.find("DATA;").unwrap() + "DATA;".len();
    out.insert_str(data, &format!("\n{wrap}"));
    out
}

/// PF1476: a face on a `RECTANGULAR_TRIMMED_SURFACE` is built on its basis (the pin's
/// `map_surface_in`), where the import used to wait (`step_waits_trimmed_surface`). Senses that
/// differ turn the trimmed surface's normal (ISO 10303-42), so the file's turned `same_sense`
/// still faces out; equal senses keep it. Each reads back as the block, its closed-form volume.
#[test]
fn a_face_on_a_rectangular_trimmed_surface_is_built_on_its_basis() {
    let b = block([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]);
    for (us, vs) in [(true, true), (false, true), (true, false), (false, false)] {
        let text = trimmed_face(&b, us, vs);
        assert!(text.contains("RECTANGULAR_TRIMMED_SURFACE"), "{text}");
        let (_, imp) = read_back(&text);
        assert!(imp.unbuilt.is_empty(), "{us} {vs}: {:?}", imp.unbuilt);
        assert_eq!(imp.built.len(), 1);
        // read as written: no face turned to agree with its loops
        let turned: Vec<_> = imp.built[0]
            .notes
            .iter()
            .filter(|n| !matches!(n, Note::PastRatio { .. }))
            .collect();
        assert!(turned.is_empty(), "{us} {vs}: {turned:?}");
        let (v, a, _) = measure(&imp.built[0].body);
        close(v, 30.0, 1e-9);
        close(a, 2.0 * (6.0 + 10.0 + 15.0), 1e-9);
    }
}

/// The `MANIFOLD_SOLID_BREP` of the solid named `name`.
fn solid_named(ex: &Exchange, name: &str) -> u64 {
    ex.instances()
        .find(|(_, e)| {
            e.name() == "MANIFOLD_SOLID_BREP"
                && e.params().first() == Some(&Param::Str(name.into()))
        })
        .map(|(id, _)| id)
        .unwrap()
}

/// A body's colour, a face's own colour and a layer (SolidCraft's `step_out` export, the pin's
/// `ExportBody`) are written as styled items and a layer assignment, and the reader's
/// presentation gives them back: the colour, its name and opacity on the body's solid, the
/// face's colour on its `ADVANCED_FACE`, one layer holding both bodies' solids. The file still
/// reads back as two bodies.
#[test]
fn colours_and_layers_round_trip_through_the_reader() {
    let a = block([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let b = block([5.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let red = Colour::new([1.0, 0.0, 0.0], 0.25, "Signal").unwrap();
    let top = a.faces().last().unwrap().id();
    let green = [(top, Colour::opaque([0.0, 0.5, 0.0]).unwrap())];
    let bodies = [
        Body {
            colour: Some(&red),
            faces: &green,
            layer: "Frame/Rails",
            ..Body::new("A", &a)
        },
        Body {
            layer: " Frame/Rails ",
            ..Body::new("B", &b)
        },
    ];
    let w = run(|cx| write_bodies("p", &bodies, &WriteOptions::default(), cx)).unwrap();
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let look = presentation(&ex);
    let (sa, sb) = (solid_named(&ex, "A"), solid_named(&ex, "B"));
    let body = &look.styles[&sa];
    assert_eq!(body.colour, [1.0, 0.0, 0.0]);
    assert_eq!(body.name.as_deref(), Some("Signal"));
    assert_eq!(body.opacity, Some(0.25));
    assert!(!look.styles.contains_key(&sb), "B has no colour");
    // ISO 10303-46: a side style's elements are the fill and a rendering, which alone takes the
    // transparency, of the body's own colour.
    let one = |name: &str| {
        let mut of = ex.instances().filter(|(_, e)| e.name() == name);
        let found = of.next().unwrap();
        assert!(of.next().is_none(), "two {name}");
        found
    };
    let (transparent, _) = one("SURFACE_STYLE_TRANSPARENT");
    let (rendering, e) = one("SURFACE_STYLE_RENDERING_WITH_PROPERTIES");
    assert_eq!(e.params()[0], Param::Enum("NORMAL_SHADING".into()));
    let colour = ex.get(e.params()[1].as_ref_id().unwrap()).unwrap();
    assert_eq!(colour.params()[0].as_str(), Some("Signal"));
    assert_eq!(e.params()[2], Param::List(vec![Param::Ref(transparent)]));
    let sides: Vec<&Param> = ex
        .instances()
        .filter(|(_, e)| e.name() == "SURFACE_SIDE_STYLE")
        .flat_map(|(_, e)| e.params()[1].as_list().unwrap())
        .collect();
    assert_eq!(
        sides.len(),
        3,
        "the red's fill and rendering, the green's fill"
    );
    assert!(sides.contains(&&Param::Ref(rendering)));
    assert!(!sides.contains(&&Param::Ref(transparent)));
    // A file of ours from before, its transparency an element of the side style itself, still
    // gives the same look.
    let text = w.clone().into_parts().0.text;
    let (new, old) = (format!("#{rendering})"), format!("#{transparent})"));
    assert_eq!(
        text.matches(&new).count(),
        1,
        "the side style alone names it"
    );
    let before = text
        .replace(&new, &old)
        .lines()
        .filter(|l| {
            !l.starts_with(&format!("#{rendering}=")) && !l.starts_with(&format!("#{rendering} ="))
        })
        .collect::<Vec<_>>()
        .join("\n");
    let before = parse(&before).unwrap().exchange;
    assert!(
        !before
            .instances()
            .any(|(_, e)| e.name() == "SURFACE_STYLE_RENDERING_WITH_PROPERTIES")
    );
    let was = &presentation(&before).styles[&sa];
    assert_eq!(
        (was.colour, was.name.as_deref(), was.opacity),
        ([1.0, 0.0, 0.0], Some("Signal"), Some(0.25))
    );
    let face = w.faces[0][0].iter().find(|f| f.0 == top).unwrap().1;
    let own = &look.styles[&face];
    assert_eq!(
        (own.colour, own.name.as_deref(), own.opacity),
        ([0.0, 0.5, 0.0], None, None)
    );
    assert_eq!(look.styles.len(), 2);
    assert_eq!(look.layers.len(), 1);
    assert_eq!(look.layers[0].name, "Frame/Rails");
    assert_eq!(look.layers[0].items, vec![sa, sb]);
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert_eq!(imp.built.len(), 2);
}

/// A colour component or opacity that is not a number from 0 to 1 cannot be made (the pin
/// refuses it at export, `ExportError::Colour`), and a face colour for a face the body does
/// not have is refused (the pin's `ExportError::Face`).
#[test]
fn bad_colours_and_faces_are_refused() {
    for (i, bad) in [
        [f64::NAN, 0.0, 0.0],
        [0.0, 1.5, 0.0],
        [0.0, 0.0, -0.1],
        [f64::INFINITY, 0.0, 0.0],
    ]
    .into_iter()
    .enumerate()
    {
        let at = [0, 1, 2, 0][i];
        assert_eq!(
            Colour::opaque(bad),
            Err(BadColour::Component(at)),
            "{bad:?}"
        );
    }
    for opacity in [f64::NAN, 2.0, -1.0] {
        assert_eq!(
            Colour::new([0.0; 3], opacity, ""),
            Err(BadColour::Opacity),
            "{opacity}"
        );
    }
    let ok = Colour::new([0.0, 0.5, 1.0], 0.0, "").unwrap();
    assert_eq!(
        (ok.rgb(), ok.opacity(), ok.name()),
        ([0.0, 0.5, 1.0], 0.0, "")
    );
    let small = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let outer = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let cavity = block([3.0, 3.0, 3.0], [3.0, 3.0, 3.0]);
    let hollow = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let missing = hollow
        .faces()
        .map(|f| f.id())
        .find(|&f| small.face(f).is_none())
        .unwrap();
    let faces = [(missing, ok)];
    let got = run(|cx| {
        write_bodies(
            "p",
            &[Body {
                faces: &faces,
                ..Body::new("B", &small)
            }],
            &WriteOptions::default(),
            cx,
        )
    });
    let Err(WriteError::Body {
        part: 0,
        body: 0,
        cause,
    }) = got
    else {
        panic!("{got:?}")
    };
    assert_eq!(cause.name(), "step_write_not_its_face");
    assert!(matches!(cause, BodyCause::NotItsFace { .. }));
}

/// A part whose bodies share a material states it on its product definition, and one whose
/// bodies differ states each on a shape aspect of that body's solid; both read back as written
/// ([`material::read`]) and the file still imports every body. A body with no material writes no
/// material property, and a density that is not a number above 0 is refused (row PF4945, the
/// pin's `materials_are_written_as_the_parts_or_each_bodys`, #25702; SolidCraft's
/// `a_bodys_material_goes_out_and_comes_back`).
#[test]
fn materials_are_written_as_the_parts_or_each_bodys() {
    let a = block([0.0, 0.0, 0.0], [10.0, 20.0, 30.0]);
    let b = block([40.0, 0.0, 0.0], [4.0, 4.0, 8.0]);
    let c = block([60.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let steel = Material {
        name: "Steel".into(),
        density: 7.85,
    };
    let brass = Material {
        name: "Brass".into(),
        density: 8.5,
    };
    fn made<'a>(name: &'a str, body: &'a Brep, m: Option<&'a Material>) -> Body<'a> {
        Body {
            material: m,
            ..Body::new(name, body)
        }
    }
    let text_of = |bodies: &[Body<'_>]| {
        run(|cx| write_bodies("p", bodies, &WriteOptions::default(), cx))
            .map(|w| w.into_parts().0.text)
    };
    let first = |ex: &Exchange, kind: &str| {
        ex.instances()
            .find(|(_, e)| e.name() == kind)
            .map(|(id, _)| id)
            .unwrap()
    };

    let text = text_of(&[made("A", &a, Some(&steel)), made("B", &b, Some(&steel))]).unwrap();
    let ex = parse(&text).unwrap().exchange;
    assert_eq!(
        material::read(&ex),
        vec![Stated {
            target: Target::Definition(first(&ex, "PRODUCT_DEFINITION")),
            name: Some("Steel".into()),
            density: Some(7.85),
            name_too_long: false,
        }]
    );
    assert!(text.contains("POSITIVE_RATIO_MEASURE(7.85)"), "{text}");
    assert!(!text.contains("SHAPE_ASPECT"), "{text}");
    assert_eq!(read_back(&text).1.built.len(), 2);

    let text = text_of(&[
        made("A", &a, Some(&steel)),
        made("B", &b, Some(&brass)),
        made("C", &c, None),
    ])
    .unwrap();
    let ex = parse(&text).unwrap().exchange;
    let definition = Some(first(&ex, "PRODUCT_DEFINITION"));
    assert_eq!(
        material::read(&ex),
        vec![
            Stated {
                target: Target::Items {
                    definition,
                    items: vec![solid_named(&ex, "A")]
                },
                name: Some("Steel".into()),
                density: Some(7.85),
                name_too_long: false,
            },
            Stated {
                target: Target::Items {
                    definition,
                    items: vec![solid_named(&ex, "B")]
                },
                name: Some("Brass".into()),
                density: Some(8.5),
                name_too_long: false,
            },
        ]
    );
    // One unit for both densities (the validation properties write area and volume units of
    // their own): one gram, and both measures in it.
    assert_eq!(text.matches(".GRAM.").count(), 1, "{text}");
    let units: Vec<&Param> = ex
        .instances()
        .filter(|(_, e)| {
            e.name() == "MEASURE_REPRESENTATION_ITEM"
                && e.params().first() == Some(&Param::Str("density measure".into()))
        })
        .map(|(_, e)| &e.params()[2])
        .collect();
    assert_eq!(units.len(), 2, "{text}");
    assert_eq!(units[0], units[1], "{text}");
    assert_eq!(read_back(&text).1.built.len(), 3);

    let plain = text_of(&[made("A", &a, None)]).unwrap();
    assert!(
        !plain.contains("material property") && !plain.contains("MASS_UNIT"),
        "{plain}"
    );
    assert_eq!(material::read(&parse(&plain).unwrap().exchange), Vec::new());

    for density in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let bad = Material {
            name: "Bad".into(),
            density,
        };
        let got = text_of(&[made("A", &a, None), made("B", &b, Some(&bad))]);
        let Err(WriteError::Body {
            part: 0,
            body: 1,
            cause,
        }) = got
        else {
            panic!("{density}: {got:?}")
        };
        assert_eq!(cause, BodyCause::Density, "{density}");
        assert_eq!(cause.name(), "step_write_density");
    }
}

/// A planar region `[x0, x1] x [y0, y1]` of four lines.
fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> scx_planar::Region {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let p = |x: f64, y: f64| Point2::new(x, y);
    let l = Segment::line;
    Region::new(
        vec![
            l(p(x0, y0), p(x1, y0)),
            l(p(x1, y0), p(x1, y1)),
            l(p(x1, y1), p(x0, y1)),
            l(p(x0, y1), p(x0, y0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

/// How many times each `EDGE_CURVE` is used by the faces of `shell` (a closed or open shell):
/// the file's own entity graph.
fn shell_edge_uses(ex: &Exchange, shell: u64) -> std::collections::BTreeMap<u64, usize> {
    let mut uses = std::collections::BTreeMap::new();
    for f in get(ex, shell).params()[1].as_list().unwrap() {
        for b in get(ex, rid(f)).params()[1].as_list().unwrap() {
            let lp = get(ex, rid(&get(ex, rid(b)).params()[1]));
            for oe in lp.params()[1].as_list().unwrap() {
                *uses.entry(rid(&get(ex, rid(oe)).params()[3])).or_default() += 1;
            }
        }
    }
    uses
}

/// The two vertex points of an `EDGE_CURVE`, ordered.
fn edge_ends(ex: &Exchange, edge: u64) -> [V; 2] {
    let p = get(ex, edge).params();
    let mut ends = [vertex(ex, rid(&p[1])), vertex(ex, rid(&p[2]))];
    ends.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ends
}

/// The file of `body`, which holds `solids` solids of volume `each` and one
/// `SHELL_BASED_SURFACE_MODEL` of one `OPEN_SHELL` of one face: every edge of every solid's
/// shell has exactly two uses in that shell, and the sheet's face is on the solids' edges where
/// it meets them. Returns the file and the sheet shell.
fn solids_and_a_sheet(body: &Brep, name: &str, each: Option<&[f64]>) -> (Exchange, u64) {
    let w = written(body, name);
    let ex = w.clone().into_parts().0.exchange;
    let ids = solids(&ex);
    if let Some(each) = each {
        // Planar solids: the file's own signed volumes.
        assert_eq!(ids.len(), each.len());
        let mut volumes: Vec<f64> = ids.iter().map(|&s| solid_volume(&ex, s)).collect();
        volumes.sort_by(|a, b| a.partial_cmp(b).unwrap());
        for (v, want) in volumes.iter().zip(each) {
            close(*v, *want, 1e-9);
        }
    }
    for &s in &ids {
        let uses = shell_edge_uses(&ex, rid(&get(&ex, s).params()[1]));
        assert!(uses.values().all(|&n| n == 2), "{uses:?}");
    }
    let models: Vec<u64> = ex
        .instances()
        .filter(|(_, e)| e.name() == "SHELL_BASED_SURFACE_MODEL")
        .map(|(id, _)| id)
        .collect();
    assert_eq!(models.len(), 1);
    let shells = get(&ex, models[0]).params()[1].as_list().unwrap().to_vec();
    assert_eq!(shells.len(), 1);
    let shell = rid(&shells[0]);
    assert_eq!(get(&ex, shell).name(), "OPEN_SHELL");
    assert_eq!(get(&ex, shell).params()[1].as_list().unwrap().len(), 1);
    (ex, shell)
}

#[test]
fn a_sheet_on_an_edge_of_two_solids_is_written_beside_them_and_each_solid_whole() {
    // PT1002 (the tangent-hole cases) `sector`: two unit blocks that meet along the line
    // (1, 1, z), 0 <= z <= 1, and a unit sheet that leaves the same line into the gap beside
    // both. The line has five uses: four solid, one sheet. Truth: two solids of volume 1, the
    // sheet's area 1; the solids' wedges are two manifold edges as without the sheet, and the
    // sheet's face lies on the line's endpoints.
    let a = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = block([1.0, 1.0, 0.0], [1.0, 1.0, 1.0]);
    let two = run(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // The sheet: along world z from the line, toward +x -y (into the empty quadrant).
    let f = frame([1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let sheet = scx_make::sheet(
        &[rectangle(0.0, 0.0, 1.0, 1.0)],
        &f,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    for (x, y) in [(&two, &sheet), (&sheet, &two)] {
        let body = run(|cx| boolean(x, y, BooleanOp::Union, cx)).unwrap().body;
        let radial: Vec<usize> = body
            .edges()
            .map(|e| e.fins().len())
            .filter(|&n| n > 2)
            .collect();
        assert_eq!(radial, [5]);
        let (ex, shell) = solids_and_a_sheet(&body, "touch", Some(&[1.0, 1.0]));
        // The sheet's four edges: one is the line, a solid edge on the same two vertices.
        let uses = shell_edge_uses(&ex, shell);
        assert_eq!(uses.len(), 4);
        let line = [[1.0, 1.0, 0.0], [1.0, 1.0, 1.0]];
        let on_line: Vec<u64> = uses
            .keys()
            .copied()
            .filter(|&e| edge_ends(&ex, e) == line)
            .collect();
        assert_eq!(on_line.len(), 1);
        let solid_edges = solids(&ex)
            .iter()
            .flat_map(|&s| shell_edge_uses(&ex, rid(&get(&ex, s).params()[1])).into_keys())
            .filter(|&e| edge_ends(&ex, e) == line)
            .count();
        assert_eq!(solid_edges, 2);
    }
}

#[test]
fn a_sheet_through_a_tangent_hole_is_written_beside_the_manifold_solid() {
    // PT1002: a 31 x 29 x 10 block less the r 5 bore tangent to its x = 0 side (the pin's
    // `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary`), united with a 10 x
    // 10 sheet on the plane y = 14.5 across the bore, from the tangent line to the bore's far
    // wall. The wall between the bore and the outside is thinner than the resolution along
    // the tangent line, and is opened there (PF2786): the sheet's edge at x = 0 lies in the
    // mouth, no edge of the solid, and its edge at x = 10 lies on the bore's far wall, three
    // uses (two solid, one sheet). (Before PF2786 the tangent line had five uses: four solid,
    // one sheet; `a_sheet_on_an_edge_of_two_solids_is_written_beside_them_and_each_solid_whole`
    // still writes such a line.) Truth: the closed form 31 x 29 x 10 - 10 pi 25 for the solid
    // within the mouth's recorded bound; the sheet is one face.
    let solid = block_less_cylinder([31.0, 29.0, 10.0], [5.0, 14.5, -1.0], 5.0, 12.0);
    let f = frame([0.0, 14.5, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let sheet = scx_make::sheet(
        &[rectangle(0.0, -10.0, 10.0, 0.0)],
        &f,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    for (x, y) in [(&solid, &sheet), (&sheet, &solid)] {
        let body = run(|cx| boolean(x, y, BooleanOp::Union, cx)).unwrap().body;
        let [r] = body.removed() else {
            panic!("removed {:?}", body.removed());
        };
        assert_eq!(r.how, scx_brep::op::Removal::Opened);
        assert!(body.edges().all(|e| e.fins().len() <= 3));
        let (ex, shell) = solids_and_a_sheet(&body, "tangent", None);
        // The bore is curved: the volume is read back, the solid whole beside its sheet.
        let (_, imp) = read_back(&written(&body, "tangent").into_parts().0.text);
        assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
        let volume: f64 = imp.built.iter().map(|b| measure(&b.body).0).sum();
        let want = 31.0 * 29.0 * 10.0 - PI * 25.0 * 10.0;
        assert!(
            (volume - want).abs() <= r.bound + 1e-7 * want,
            "{volume} vs {want} within {}",
            r.bound
        );
        let solid_edges_on = |line: [[f64; 3]; 2]| {
            shell_edge_uses(&ex, rid(&get(&ex, solids(&ex)[0]).params()[1]))
                .into_keys()
                .filter(|&e| edge_ends(&ex, e) == line)
                .count()
        };
        let sheet_edges_on = |line: [[f64; 3]; 2]| {
            shell_edge_uses(&ex, shell)
                .into_keys()
                .filter(|&e| edge_ends(&ex, e) == line)
                .count()
        };
        // The tangent line, in the mouth: the sheet's edge alone.
        let mouth = [[0.0, 14.5, 0.0], [0.0, 14.5, 10.0]];
        assert_eq!((sheet_edges_on(mouth), solid_edges_on(mouth)), (1, 0));
        // The far wall's line: the sheet's edge and one edge of the solid.
        let far = [[10.0, 14.5, 0.0], [10.0, 14.5, 10.0]];
        assert_eq!((sheet_edges_on(far), solid_edges_on(far)), (1, 1));
    }
}

/// A ball resting on a block or against a rod touches it at one point, and each of the two faces
/// has that point as a loop of its own, written as a `VERTEX_LOOP`. The two solids are read back
/// whole, wherever the ball's axis points, and again from what is written of them.
#[test]
fn a_ball_that_touches_another_body_is_read_back() {
    let block_volume = 20.0 * 20.0 * 5.0;
    for (z, x) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0]),
    ] {
        let ball = ball(&frame([0.0, 0.0, 3.0], z, x), 3.0);
        let rod = scx_make::cylinder(
            &frame([-10.0, 0.0, -2.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            mm(2.0),
            mm(20.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        for (what, other, volume) in [
            (
                "block",
                block([-10.0, -10.0, -5.0], [20.0, 20.0, 5.0]),
                block_volume,
            ),
            ("rod", rod, 80.0 * PI),
        ] {
            let what = format!("{what}, axis {z:?}");
            let both = run(|cx| boolean(&other, &ball, BooleanOp::Union, cx))
                .unwrap()
                .body;
            let want = volume + 36.0 * PI;
            close(measure(&both).0, want, 1e-9);
            let mut text = written(&both, "Both").into_parts().0.text;
            for time in ["once", "twice"] {
                let (_, imp) = read_back(&text);
                assert!(imp.unbuilt.is_empty(), "{what}, {time}: {:?}", imp.unbuilt);
                for b in &imp.built {
                    assert!(b.findings.list.is_empty(), "{what}, {time}");
                }
                let sum: f64 = imp.built.iter().map(|b| measure(&b.body).0).sum();
                close(sum, want, 1e-9);
                let bodies: Vec<Body<'_>> = imp
                    .built
                    .iter()
                    .map(|b| Body::new("Part", &b.body))
                    .collect();
                text = run(|cx| write_bodies("part", &bodies, &WriteOptions::default(), cx))
                    .unwrap()
                    .into_parts()
                    .0
                    .text;
            }
        }
    }
}
