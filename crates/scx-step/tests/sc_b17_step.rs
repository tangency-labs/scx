// Written for solidcorex. Apache-2.0.
//! SolidCraft's STEP tests (PF3018 batch B17, SolidCraft at 3ca17ff6e4), restated over scx's STEP writer and reader:
//! files written here entity by entity (a cone bounded by its base circle alone, balls written
//! as a cap and the rest, as halves with no seams and as one face bounded by a pole's vertex
//! loop and the rims of holes, a small cylinder and a spline face under a coarse uncertainty)
//! read to their closed forms; bodies written and read back keep their lumps, seams and
//! volumes, join a plate, mesh closed and take further cuts. Every file here is written by
//! these tests.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Finding, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, area, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Built, Import, Note, ReadOptions, SolidOrSheet, import};
use scx_surface::Surface;
use scx_surface::blend::Section;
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
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

fn v3(a: V) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn p3(a: V) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

/// A frame at `o` with normal `z` and first axis `x` (normalised here).
fn frame(o: V, z: V, x: V) -> Frame {
    Frame::new(p3(o), v3(unit(z)), v3(unit(x))).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Each face's area, in face id order.
fn face_areas(b: &Brep) -> Vec<f64> {
    b.faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect()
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
    run(|cx| {
        scx_make::block(&frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), size, cx)
            .unwrap()
            .body
    })
}

/// SolidCraft's `cube(h)`: the cube from `-h` to `h` on each axis.
fn cube(h: f64) -> Brep {
    box_solid([-h; 3], [h; 3])
}

/// SolidCraft's `cylinder(base, axis, r, h)`.
fn cylinder(base: V, axis: V, r: f64, h: f64) -> Brep {
    let x = if axis[0].abs() < 0.9 {
        [0.0, axis[2], -axis[1]]
    } else {
        [-axis[1], axis[0], 0.0]
    };
    run(|cx| {
        scx_make::cylinder(&frame(base, axis, x), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edge whose curve passes through `q` at its middle.
fn edge_at(b: &Brep, q: V) -> EdgeId {
    let q = p3(q);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// SolidCraft's `fillet(body, picks, r)`.
fn fillet(b: &Brep, picks: &[V], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: picks.iter().map(|&q| edge_at(b, q)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    run(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `b` written to STEP as one part.
fn step_text(b: &Brep) -> String {
    run(|cx| {
        write_bodies(
            "part",
            &[Body::new("body", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text
}

/// The text read and built whole.
fn import_text(text: &str) -> Import {
    let ex = match parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{text}", e.one_line()),
    };
    run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap()
}

/// Nothing unbuilt and no finding on any body (SolidCraft's `warnings.is_empty()`).
#[track_caller]
fn clean(imp: &Import) {
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    for b in &imp.built {
        assert!(
            b.findings.list.is_empty(),
            "{}: {:?}",
            b.name,
            b.findings.list
        );
    }
}

/// SolidCraft's `step_round_trip`: `b` written and read back, the one body built clean.
fn step_round_trip(b: &Brep) -> Brep {
    let imp = import_text(&step_text(b));
    clean(&imp);
    assert_eq!(imp.built.len(), 1);
    imp.built[0].body.clone()
}

/// The one body of `imp`, a closed solid.
#[track_caller]
fn the_solid<'a>(imp: &'a Import, what: &str) -> &'a Built {
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = &imp.built[0];
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    b
}

/// The body meshed at `chord`: every face has triangles, and every side of a triangle is
/// used twice, once each way (closed and consistently turned).
#[track_caller]
fn meshes_closed(b: &Brep, chord: f64, what: &str) {
    let spec = TessSpec::new(mm(chord), Document::default().resolution()).unwrap();
    let mesh = tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert!(!mesh.triangles.is_empty(), "{what}");
    let has = mesh.faces_with_triangles(b.face_slots());
    assert!(
        b.faces().all(|f| has[scx_tess::face_index(f.id()).index()]),
        "{what}: a face has no triangles"
    );
    let mut sides: BTreeMap<(u32, u32), (usize, i32)> = BTreeMap::new();
    for t in &mesh.triangles {
        assert!(
            t[0] != t[1] && t[1] != t[2] && t[2] != t[0],
            "{what}: {t:?}"
        );
        for k in 0..3 {
            let (a, z) = (t[k], t[(k + 1) % 3]);
            let s = sides.entry((a.min(z), a.max(z))).or_default();
            s.0 += 1;
            s.1 += if a < z { 1 } else { -1 };
        }
    }
    assert!(
        sides.values().all(|s| *s == (2, 0)),
        "{what}: a mesh side is not used twice, once each way"
    );
}

// ---------------------------------------------------------------------------------------
// Files written entity by entity.

/// A STEP data section written one entity at a time (SolidCraft's `Entities`).
#[derive(Default)]
struct E(Vec<String>);

impl E {
    fn add(&mut self, e: impl Into<String>) -> usize {
        self.0.push(e.into());
        self.0.len()
    }
    fn pt(&mut self, p: V) -> usize {
        self.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ))
    }
    fn dir(&mut self, d: V) -> usize {
        self.add(format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]))
    }
    fn axis(&mut self, o: V, z: V, x: V) -> usize {
        let (o, z, x) = (self.pt(o), self.dir(z), self.dir(x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: V) -> usize {
        let p = self.pt(p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    fn line_edge(&mut self, (va, pa): (usize, V), (vb, pb): (usize, V)) -> usize {
        let d = unit([pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]]);
        let (o, d) = (self.pt(pa), self.dir(d));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.T.)"))
    }
    /// A loop of `(edge, orientation)` uses as a face bound (outer or not, its flag).
    fn bound(&mut self, uses: &[(usize, bool)], outer: bool, forward: bool) -> usize {
        let oes: Vec<String> = uses
            .iter()
            .map(|&(e, o)| {
                format!(
                    "#{}",
                    self.add(format!("ORIENTED_EDGE('',*,*,#{e},{})", tf(o)))
                )
            })
            .collect();
        let l = self.add(format!("EDGE_LOOP('',({}))", oes.join(",")));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{l},{})", tf(forward)))
    }
    fn face(&mut self, bounds: &[usize], surface: usize, same: bool) -> usize {
        let b: Vec<String> = bounds.iter().map(|b| format!("#{b}")).collect();
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            b.join(","),
            tf(same)
        ))
    }
    /// The file of one closed solid of `faces`, in millimetres and radians, its uncertainty
    /// `uncertainty` mm.
    fn solid(mut self, faces: &[usize], uncertainty: f64) -> String {
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list.join(",")));
        let brep = self.add(format!("MANIFOLD_SOLID_BREP('part',#{shell})"));
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty:E}),#{mm},\
             'distance_accuracy_value','')"
        ));
        let ctx = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{brep}),#{ctx})"
        ));
        let body: String = self
            .0
            .iter()
            .enumerate()
            .map(|(i, e)| format!("#{}={e};\n", i + 1))
            .collect();
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('t','',(''),(''),'','hand','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n\
             {body}ENDSEC;\nEND-ISO-10303-21;\n"
        )
    }
}

fn tf(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

/// SolidCraft's `crates/kernel-solidcore/src/step_in/conic_tests.rs::a_cone_bounded_only_by_its_base_circle_reaches_its_point` (#258): a cone to a
/// point (radius 6, height 15) written with no vertex at its point: the cone face's only loop
/// is its base circle, or that circle and a `VERTEX_LOOP` at the point. It reads as the cone,
/// `pi r^2 h / 3`, reaching its point at `z = h`.
#[test]
fn a_cone_bounded_only_by_its_base_circle_reaches_its_point() {
    let (r, h) = (6.0f64, 15.0f64);
    for apex_loop in [false, true] {
        let mut w = E::default();
        // the cone's frame at the base, its axis down, its half-angle atan(r / h): it widens
        // from the point at z = h to radius r at z = 0
        let a = w.axis([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let cone = w.add(format!(
            "CONICAL_SURFACE('',#{a},{r:?},{:?})",
            fmath::atan(r / h)
        ));
        let up = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let plane = w.add(format!("PLANE('',#{up})"));
        let circle = w.add(format!("CIRCLE('',#{up},{r:?})"));
        let v = w.vertex([r, 0.0, 0.0]);
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"));
        let base_bound = w.bound(&[(rim, false)], true, true);
        let base = w.face(&[base_bound], plane, false);
        let side_bound = w.bound(&[(rim, true)], true, true);
        let side = if apex_loop {
            let apex = w.vertex([0.0, 0.0, h]);
            let vl = w.add(format!("VERTEX_LOOP('',#{apex})"));
            let point = w.add(format!("FACE_BOUND('',#{vl},.T.)"));
            w.face(&[side_bound, point], cone, true)
        } else {
            w.face(&[side_bound], cone, true)
        };
        let imp = import_text(&w.solid(&[base, side], 1e-6));
        let what = format!("vertex loop {apex_loop}");
        let b = the_solid(&imp, &what);
        let (got, exact) = (vol(&b.body), PI * r * r * h / 3.0);
        assert!(rel(got, exact) < 2e-3, "{what}: volume {got} vs {exact}");
        let bx = run(|cx| scx_bodyq::tight_body_box(&b.body, cx)).unwrap();
        // the box is grown by at most the document's resolution
        assert!(
            (bx.max().z - h).abs() < 1e-5 + 1e-7,
            "{what}: reaches z = {}, not {h}",
            bx.max().z
        );
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/step_in/tests.rs::a_ball_written_as_a_cap_and_the_rest_round_it_imports_whole` (#15046): a ball
/// of radius 5 written as two faces on its sphere sharing one loop off the sphere's axis, the
/// cap beyond the circle x = 3 (radius 4 about +x) and the rest round it; also with the loop's
/// senses the other way round, and with the rest on a sphere of its own about +y. Each reads
/// as the closed ball of two faces, area `4 pi r^2` and volume `4/3 pi r^3`, each face its own
/// zone: the cap's `2 pi r 2` and the rest's `2 pi r 8`. (SolidCraft also counts the edges and
/// vertices its seam adds and checks each face's display mesh; here each face's area is
/// measured exactly instead.)
#[test]
fn a_ball_written_as_a_cap_and_the_rest_round_it_imports_whole() {
    cap_and_rest(false);
}

/// The balls of [`a_ball_written_as_a_cap_and_the_rest_round_it_imports_whole`] pass a full
/// check.
/// (Row PF3090: the import charts the rest on a sphere of its own frame, tilted from the
/// cap's, and the check reads the two as one sphere.)
#[test]
fn a_ball_written_as_a_cap_and_the_rest_passes_a_full_check() {
    cap_and_rest(true);
}

/// Faces of one sphere written on tilted frames that do overlap are not read clean (row
/// PF3090's probe): on a ball of radius 5, the cap beyond x = 3 (on a frame about +z) and the
/// sphere short of x = 4 (on a frame about +y), joined rim to rim by a cone, share the zone
/// 3 < x < 4, so each face's rim runs inside the other, and the full check finds the two
/// crossing (decided, nothing left undecided).
#[test]
fn overlapping_faces_of_one_sphere_on_tilted_frames_are_not_clean() {
    let r = 5.0_f64;
    let mut w = E::default();
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let about_z = w.add(format!("SPHERICAL_SURFACE('',#{a},{r:?})"));
    let a = w.axis([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let about_y = w.add(format!("SPHERICAL_SURFACE('',#{a},{r:?})"));
    let rim = |w: &mut E, x: f64| {
        let rho = (r * r - x * x).sqrt();
        let ca = w.axis([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let circle = w.add(format!("CIRCLE('',#{ca},{rho:?})"));
        let v = w.vertex([x, rho, 0.0]);
        (w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)")), v)
    };
    let ((c3, v3), (c4, v4)) = (rim(&mut w, 3.0), rim(&mut w, 4.0));
    let b = w.bound(&[(c3, true)], true, true);
    let cap = w.face(&[b], about_z, true);
    let b = w.bound(&[(c4, false)], true, true);
    let short = w.face(&[b], about_y, true);
    let ca = w.axis([4.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let cone = w.add(format!("CONICAL_SURFACE('',#{ca},3.,{:?})", PI / 4.0));
    let seam = w.line_edge((v3, [3.0, 4.0, 0.0]), (v4, [4.0, 3.0, 0.0]));
    let b = w.bound(
        &[(c3, false), (seam, true), (c4, true), (seam, false)],
        true,
        true,
    );
    let wall = w.face(&[b], cone, true);
    let imp = import_text(&w.solid(&[cap, wall, short], 1e-6));
    let b = &the_solid(&imp, "overlapping").body;
    let spheres: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(|f| f.id())
        .collect();
    assert_eq!(spheres.len(), 2);
    let f = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    let pair = |a: FaceId, b: FaceId| spheres.contains(&a) && spheres.contains(&b);
    assert!(
        f.list
            .iter()
            .any(|x| matches!(x, Finding::FacesCross { a, b, .. } if pair(*a, *b))),
        "{f:?}"
    );
    assert!(f.undecided.is_empty(), "{f:?}");
}

/// The balls written as a cap and the rest: measured, or (`full_check`) checked.
fn cap_and_rest(full_check: bool) {
    let r = 5.0_f64;
    let (area, volume) = (4.0 * PI * r * r, 4.0 / 3.0 * PI * r * r * r);
    for (what, cap_sense, own_sphere) in [
        ("as the issue writes it", true, false),
        ("the loop's senses the other way round", false, false),
        ("the rest on its own sphere about +y", true, true),
    ] {
        let mut w = E::default();
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},{r:?})"));
        let ca = w.axis([3.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let circle = w.add(format!("CIRCLE('',#{ca},4.)"));
        let v = w.vertex([3.0, 4.0, 0.0]);
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"));
        let b = w.bound(&[(rim, cap_sense)], true, true);
        let cap = w.face(&[b], sphere, true);
        let rest_on = if own_sphere {
            let a = w.axis([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
            w.add(format!("SPHERICAL_SURFACE('',#{a},{r:?})"))
        } else {
            sphere
        };
        let b = w.bound(&[(rim, !cap_sense)], true, true);
        let rest = w.face(&[b], rest_on, true);
        let imp = import_text(&w.solid(&[cap, rest], 1e-6));
        if full_check {
            sound(what, &the_solid(&imp, what).body);
            continue;
        }
        clean(&imp);
        let b = the_solid(&imp, what);
        assert_eq!(b.body.faces().len(), 2, "{what}");
        let (got_a, got_v) = (surface_area(&b.body), vol(&b.body));
        assert!(rel(got_a, area) < 1e-6, "{what}: area {got_a} vs {area}");
        assert!(
            rel(got_v, volume) < 1e-6,
            "{what}: volume {got_v} vs {volume}"
        );
        let mut zones = face_areas(&b.body);
        zones.sort_by(f64::total_cmp);
        for (got, exact) in zones
            .into_iter()
            .zip([2.0 * PI * r * 2.0, 2.0 * PI * r * 8.0])
        {
            assert!(
                rel(got, exact) < 1e-6,
                "{what}: a face's area {got}, its zone's {exact}"
            );
        }
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/step_in/tests.rs::a_balls_halves_with_seams_off_each_others_quarter_lines_each_form_within_one_turn`:
/// a ball (radius 10, axis z) between the planes y = -6 and y = 6, its halves z > 0 and
/// z < 0 meeting on the equator, neither with a seam; the upper loop starts at (8, -6, 0), the
/// lower at (8, 6, 0) or (-8, -6, 0), so their seams are 73.7 degrees apart. Volume
/// `pi (r^2 2c - 2c^3/3)`, area `4 pi r c + 2 pi (r^2 - c^2)`, each half the zone `pi r 2c`.
/// (SolidCraft also checks the span of each half's NURBS form; scx keeps the sphere.)
#[test]
fn a_balls_halves_with_seams_off_each_others_quarter_lines_have_their_areas() {
    let (r, c) = (10.0f64, 6.0f64);
    let rr = (r * r - c * c).sqrt();
    for lower_first in [0usize, 2] {
        let mut w = E::default();
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},{r:?})"));
        let pts = [[rr, -c, 0.0], [rr, c, 0.0], [-rr, c, 0.0], [-rr, -c, 0.0]];
        let vs = pts.map(|p| w.vertex(p));
        let top = w.axis([0.0, c, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let bottom = w.axis([0.0, -c, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let equator = w.add(format!("CIRCLE('',#{a},{r:?})"));
        let c_top = w.add(format!("CIRCLE('',#{top},{rr:?})"));
        let c_bottom = w.add(format!("CIRCLE('',#{bottom},{rr:?})"));
        let e = |w: &mut E, a: usize, b: usize, k: usize| {
            w.add(format!("EDGE_CURVE('',#{},#{},#{k},.T.)", vs[a], vs[b]))
        };
        let e40 = e(&mut w, 0, 1, equator);
        let e41 = e(&mut w, 2, 3, equator);
        let e42 = e(&mut w, 1, 2, c_top);
        let e43 = e(&mut w, 2, 1, c_top);
        let e44 = e(&mut w, 0, 3, c_bottom);
        let e45 = e(&mut w, 3, 0, c_bottom);
        let b = w.bound(
            &[(e40, true), (e42, true), (e41, true), (e44, false)],
            true,
            true,
        );
        let upper = w.face(&[b], sphere, true);
        let lower: [(usize, bool); 4] = [(e40, false), (e45, false), (e41, false), (e43, true)];
        let order: Vec<_> = (0..4).map(|k| lower[(lower_first + k) % 4]).collect();
        let b = w.bound(&order, true, true);
        let lower = w.face(&[b], sphere, true);
        let up = w.axis([0.0, c, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let plane = w.add(format!("PLANE('',#{up})"));
        let b = w.bound(&[(e43, false), (e42, false)], true, true);
        let top_face = w.face(&[b], plane, true);
        let plane = w.add(format!("PLANE('',#{bottom})"));
        let b = w.bound(&[(e44, true), (e45, true)], true, true);
        let bottom_face = w.face(&[b], plane, true);
        let imp = import_text(&w.solid(&[upper, lower, top_face, bottom_face], 1e-6));
        let what = format!("lower loop from {lower_first}");
        let b = the_solid(&imp, &what);
        let volume = PI * (r * r * 2.0 * c - 2.0 * c * c * c / 3.0);
        let area = 4.0 * PI * r * c + 2.0 * PI * rr * rr;
        let (got_v, got_a) = (vol(&b.body), surface_area(&b.body));
        assert!(
            rel(got_v, volume) < 1e-6,
            "{what}: volume {got_v} vs {volume}"
        );
        assert!(rel(got_a, area) < 1e-6, "{what}: area {got_a} vs {area}");
        let zone = PI * r * 2.0 * c;
        let halves: Vec<f64> = b
            .body
            .faces()
            .zip(face_areas(&b.body))
            .filter(|(f, _)| matches!(f.surface(), Surface::Sphere(_)))
            .map(|(_, a)| a)
            .collect();
        assert_eq!(halves.len(), 2, "{what}");
        for a in halves {
            assert!(rel(a, zone) < 1e-6, "{what}: a half's area {a} of {zone}");
        }
        sound(&what, &b.body);
    }
}

/// The files of [`a_ball_with_holes_clear_of_its_seam_written_with_a_pole_vertex_loop_imports_whole`]
/// (SolidCraft's `PoleLoopBall`): a ball about `centre` whose sphere (axis +z, reference +x)
/// is one face bounded by a `VERTEX_LOOP` at its north pole and one loop for each rim of a
/// hole, with no seam edge, as OpenCASCADE writes a sphere whose holes all miss its seam.
struct PoleLoopBall {
    w: E,
    centre: V,
    radius: f64,
    /// The sphere face's bounds, the pole's vertex loop first.
    bounds: Vec<usize>,
    faces: Vec<usize>,
}

impl PoleLoopBall {
    fn new(centre: V, radius: f64) -> Self {
        let mut w = E::default();
        let pole = w.vertex([centre[0], centre[1], centre[2] + radius]);
        let l = w.add(format!("VERTEX_LOOP('',#{pole})"));
        let bound = w.add(format!("FACE_BOUND('',#{l},.T.)"));
        Self {
            w,
            centre,
            radius,
            bounds: vec![bound],
            faces: Vec::new(),
        }
    }

    /// A closed circle of `r` about `o`, round `z` from `x`, on one vertex.
    fn circle(&mut self, o: V, z: V, x: V, r: f64) -> (usize, usize) {
        let v = self
            .w
            .vertex([o[0] + r * x[0], o[1] + r * x[1], o[2] + r * x[2]]);
        let a = self.w.axis(o, z, x);
        let c = self.w.add(format!("CIRCLE('',#{a},{r:?})"));
        (self.w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)")), v)
    }

    /// A round hole of radius `r` along the unit `d` (`x` a unit direction square to it), from
    /// the sphere at +`d` down to the sphere at -`d` (`floor` `None`), or to a flat floor at
    /// `floor` along `d` from the centre. The rims are full circles on one vertex each and the
    /// wall one cylinder face with one seam line, facing its axis.
    fn bore(&mut self, d: V, x: V, r: f64, floor: Option<f64>) {
        let h = (self.radius * self.radius - r * r).sqrt();
        let low = floor.unwrap_or(-h);
        let c = self.centre;
        let at = |s: f64| [c[0] + s * d[0], c[1] + s * d[1], c[2] + s * d[2]];
        let (top, v_top) = self.circle(at(h), d, x, r);
        let (bottom, v_bottom) = self.circle(at(low), d, x, r);
        let foot = at(low);
        let from = self
            .w
            .pt([foot[0] + r * x[0], foot[1] + r * x[1], foot[2] + r * x[2]]);
        let along = self.w.dir(d);
        let vector = self.w.add(format!("VECTOR('',#{along},1.)"));
        let line = self.w.add(format!("LINE('',#{from},#{vector})"));
        let seam = self
            .w
            .add(format!("EDGE_CURVE('',#{v_bottom},#{v_top},#{line},.T.)"));
        // A hole's rim runs clockwise about the sphere's outward normal: against the circle
        // at +d, and with it at -d.
        let rim = self.w.bound(&[(top, false)], false, true);
        self.bounds.push(rim);
        let a = self.w.axis(at(low), d, x);
        let cylinder = self.w.add(format!("CYLINDRICAL_SURFACE('',#{a},{r:?})"));
        let wall = self.w.bound(
            &[(top, false), (seam, false), (bottom, true), (seam, true)],
            false,
            false,
        );
        let wall = self.w.face(&[wall], cylinder, false);
        self.faces.push(wall);
        match floor {
            None => {
                let rim = self.w.bound(&[(bottom, true)], false, true);
                self.bounds.push(rim);
            }
            Some(_) => {
                let plane = self.w.add(format!("PLANE('',#{a})"));
                let disc = self.w.bound(&[(bottom, true)], false, true);
                let disc = self.w.face(&[disc], plane, true);
                self.faces.push(disc);
            }
        }
    }

    /// On a ball about the origin, a square pocket 2 `half` wide about the -y axis, from the
    /// sphere in to a flat floor at y = -`floor`: its rim four arcs of the sphere's circles in
    /// the planes x = +-`half` and z = +-`half`, its walls and floor planes. Each face's loop
    /// is put counter-clockwise about the normal out of the solid.
    fn square_pocket(&mut self, half: f64, floor: f64) {
        let s = (self.radius * self.radius - 2.0 * half * half).sqrt();
        let corners = [[1.0, 1.0], [1.0, -1.0], [-1.0, -1.0], [-1.0, 1.0]];
        let points: Vec<V> = corners
            .iter()
            .map(|c| [half * c[0], -s, half * c[1]])
            .chain(corners.iter().map(|c| [half * c[0], -floor, half * c[1]]))
            .collect();
        let vertices: Vec<usize> = points.iter().map(|p| self.w.vertex(*p)).collect();
        let sub = |a: V, b: V| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let cross = |a: V, b: V| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let dot = |a: V, b: V| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        // The edges, each between two corners: a rim arc runs the short way round its
        // circle, whose centre is the sphere's centre dropped on the arc's plane.
        let mut edges: Vec<(usize, usize, usize)> = Vec::new();
        for k in 0..4 {
            let (i, j) = (k, (k + 1) % 4);
            let (p, q) = (points[i], points[j]);
            let centre = if p[0] == q[0] {
                [p[0], 0.0, 0.0]
            } else {
                [0.0, 0.0, p[2]]
            };
            let (rp, rq) = (sub(p, centre), sub(q, centre));
            let a = self.w.axis(centre, unit(cross(rp, rq)), unit(rp));
            let c = self
                .w
                .add(format!("CIRCLE('',#{a},{:?})", dot(rp, rp).sqrt()));
            edges.push((
                i,
                j,
                self.w.add(format!(
                    "EDGE_CURVE('',#{},#{},#{c},.T.)",
                    vertices[i], vertices[j]
                )),
            ));
        }
        for (i, j) in [
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ] {
            let e = self
                .w
                .line_edge((vertices[i], points[i]), (vertices[j], points[j]));
            edges.push((i, j, e));
        }
        // The corners' cycle run counter-clockwise about `normal`, as edge uses.
        let cycle = |around: [usize; 4], normal: V| -> Vec<(usize, bool)> {
            let turn = cross(
                sub(points[around[1]], points[around[0]]),
                sub(points[around[2]], points[around[1]]),
            );
            let mut around = around.to_vec();
            if dot(turn, normal) < 0.0 {
                around.reverse();
            }
            (0..4)
                .map(|k| {
                    let (a, b) = (around[k], around[(k + 1) % 4]);
                    edges
                        .iter()
                        .find_map(|&(i, j, e)| {
                            if (i, j) == (a, b) {
                                Some((e, true))
                            } else if (i, j) == (b, a) {
                                Some((e, false))
                            } else {
                                None
                            }
                        })
                        .unwrap()
                })
                .collect()
        };
        let rim = cycle([0, 1, 2, 3], [0.0, 1.0, 0.0]);
        let rim = self.w.bound(&rim, false, true);
        self.bounds.push(rim);
        // The floor faces the opening, and each wall the pocket's axis.
        let plane_face = |ball: &mut Self, around: [usize; 4], normal: V, x: V| {
            let uses = cycle(around, normal);
            let b = ball.w.bound(&uses, true, true);
            let a = ball.w.axis(points[around[0]], normal, x);
            let plane = ball.w.add(format!("PLANE('',#{a})"));
            let face = ball.w.face(&[b], plane, true);
            ball.faces.push(face);
        };
        plane_face(self, [4, 5, 6, 7], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        for k in 0..4 {
            let j = (k + 1) % 4;
            let middle = [
                0.5 * (points[k][0] + points[j][0]),
                0.0,
                0.5 * (points[k][2] + points[j][2]),
            ];
            plane_face(
                self,
                [k, j, j + 4, k + 4],
                unit([-middle[0], 0.0, -middle[2]]),
                [0.0, 1.0, 0.0],
            );
        }
    }

    /// The file: the sphere's face with its bounds, then the holes' faces, one closed solid,
    /// its uncertainty 1e-7 mm.
    fn file(mut self) -> String {
        let a = self.w.axis(self.centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = self
            .w
            .add(format!("SPHERICAL_SURFACE('',#{a},{:?})", self.radius));
        let bounds = self.bounds.clone();
        let face = self.w.face(&bounds, sphere, true);
        let mut faces = vec![face];
        faces.extend(&self.faces);
        self.w.solid(&faces, 1e-7)
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/step_in/tests.rs::a_ball_with_holes_clear_of_its_seam_written_with_a_pole_vertex_loop_imports_whole`
/// (#7075): a ball with holes that all miss its sphere's seam, as OpenCASCADE writes it: the
/// sphere one face bounded by a `VERTEX_LOOP` at the north pole and one loop for each hole's
/// rim, with no seam edge. The face is the sphere less its holes.
///
/// A hole of radius r right through a ball of radius R leaves `4/3 pi h^3` with
/// `h = sqrt(R^2 - r^2)` (the napkin ring), under the sphere's zone `4 pi R h` and the wall
/// `4 pi r h`. A blind one, to a flat floor at a from the centre, takes the cylinder
/// `pi r^2 (h - a)` and the cap `pi (R - h)^2 (2R + h) / 3` from the ball, and for the cap's
/// `2 pi R (R - h)` of sphere leaves the wall `2 pi r (h - a)` and the floor `pi r^2`. The square
/// pocket (4 x 4, its floor 6 from the centre, its rim's corners at `s = sqrt(R^2 - 8)` and its
/// rim reaching R) takes between `16 (s - 6)` and `16 (R - 6)` from the ball; for a patch of
/// sphere between 16 and `16 R / s` it leaves walls between `16 (s - 6)` and `16 (R - 6)` and the
/// floor's 16. (SolidCraft also checks the wording of its import note; scx's build has no
/// such note, and a clean build with nothing unbuilt stands for it.)
#[test]
fn a_ball_with_holes_clear_of_its_seam_written_with_a_pole_vertex_loop_imports_whole() {
    let (radius, r) = (10.5_f64, 3.0_f64);
    let h = (radius * radius - r * r).sqrt();
    let ball = (
        4.0 / 3.0 * PI * radius * radius * radius,
        4.0 * PI * radius * radius,
    );
    let through = (4.0 / 3.0 * PI * h * h * h, 4.0 * PI * h * (radius + r));
    let blind = |a: f64| {
        let cap = radius - h;
        (
            ball.0 - PI * r * r * (h - a) - PI * cap * cap * (2.0 * radius + h) / 3.0,
            ball.1 - 2.0 * PI * radius * cap + 2.0 * PI * r * (h - a) + PI * r * r,
        )
    };
    let tilted = unit([-0.2, 1.0, 0.3]);
    let across = unit([tilted[1], -tilted[0], 0.0]);
    let slanted = unit([-1.0, 0.3, 0.4]);
    let beside = unit([slanted[1], -slanted[0], 0.0]);
    type Bore = (V, V, Option<f64>);
    type Bounds = ((f64, f64), (f64, f64));
    let (origin, far) = ([0.0; 3], [3000.0, -2000.0, 1000.0]);
    let exact = |(v, a): (f64, f64)| -> Bounds {
        (
            (v * (1.0 - 1e-6), v * (1.0 + 1e-6)),
            (a * (1.0 - 1e-6), a * (1.0 + 1e-6)),
        )
    };
    let y = [0.0, 1.0, 0.0];
    let z = [0.0, 0.0, 1.0];
    let both = (
        blind(6.0).0 + blind(5.0).0 - ball.0,
        blind(6.0).1 + blind(5.0).1 - ball.1,
    );
    let cases: Vec<(&str, V, Vec<Bore>, usize, Bounds)> = vec![
        (
            "a hole through along +y",
            origin,
            vec![(y, z, None)],
            2,
            exact(through),
        ),
        (
            "a hole through, tilted",
            origin,
            vec![(tilted, across, None)],
            2,
            exact(through),
        ),
        (
            "a hole through, tilted, far from the origin",
            far,
            vec![(tilted, across, None)],
            2,
            exact(through),
        ),
        (
            "a hole through along +x, far from the origin",
            far,
            vec![([1.0, 0.0, 0.0], z, None)],
            2,
            exact(through),
        ),
        (
            "a hole through along +x",
            origin,
            vec![([1.0, 0.0, 0.0], z, None)],
            2,
            exact(through),
        ),
        (
            "two blind holes",
            origin,
            vec![(y, z, Some(6.0)), (slanted, beside, Some(5.0))],
            5,
            exact(both),
        ),
        (
            "one blind hole along +y",
            origin,
            vec![(y, z, Some(6.0))],
            3,
            exact(blind(6.0)),
        ),
        (
            "one blind hole along -z",
            origin,
            vec![([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], Some(6.0))],
            3,
            exact(blind(6.0)),
        ),
    ];
    let mut failed = Vec::new();
    let mut check = |case: &str, text: String, faces: usize, ((v0, v1), (a0, a1)): Bounds| {
        let ex = parse(&text).unwrap().exchange;
        match run(|cx| import(&ex, &ReadOptions::default(), cx)) {
            Err(e) => failed.push(format!("{case}: {e:?}")),
            Ok(imp) => {
                let one = imp.built.len() == 1 && imp.unbuilt.is_empty();
                let b = imp.built.first();
                let solid = b.is_some_and(|b| b.kind == SolidOrSheet::Solid);
                let found = b.map_or(0, |b| b.findings.list.len());
                let m = b
                    .filter(|_| solid)
                    .map(|b| (b.body.faces().len(), vol(&b.body), surface_area(&b.body)));
                let fits =
                    m.is_some_and(|(f, v, a)| f == faces && v0 < v && v < v1 && a0 < a && a < a1);
                if !one || !solid || found != 0 || !fits {
                    failed.push(format!(
                        "{case}: one {one}, solid {solid}, findings {found}, {m:?} against \
                         {faces} faces, volume {v0}..{v1}, area {a0}..{a1}: {:?}",
                        imp.unbuilt
                    ));
                }
            }
        }
    };
    for (case, centre, bores, faces, bounds) in cases {
        let mut file = PoleLoopBall::new(centre, radius);
        for (d, x, floor) in bores {
            file.bore(d, x, r, floor);
        }
        check(case, file.file(), faces, bounds);
    }
    let s = (radius * radius - 8.0).sqrt();
    let mut file = PoleLoopBall::new(origin, radius);
    file.square_pocket(2.0, 6.0);
    let volume = (ball.0 - 16.0 * (radius - 6.0), ball.0 - 16.0 * (s - 6.0));
    let area = (
        ball.1 - 16.0 * radius / s + 16.0 * (s - 6.0) + 16.0,
        ball.1 - 16.0 + 16.0 * (radius - 6.0) + 16.0,
    );
    check("a square pocket along -y", file.file(), 6, (volume, area));
    assert!(failed.is_empty(), "{failed:#?}");
}

impl PoleLoopBall {
    /// The same ball with no vertex loop at its pole: the sphere's face is bounded by rims
    /// alone.
    fn bounded_by_rims(centre: V, radius: f64) -> Self {
        Self {
            bounds: Vec::new(),
            ..Self::new(centre, radius)
        }
    }

    /// A flat cut across the unit `d` (`x` a unit direction square to it) at `h` from the
    /// centre.
    fn cut(&mut self, d: V, x: V, h: f64) {
        let c = self.centre;
        let at = [c[0] + h * d[0], c[1] + h * d[1], c[2] + h * d[2]];
        let (rim, _) = self.circle(at, d, x, (self.radius * self.radius - h * h).sqrt());
        let hole = self.w.bound(&[(rim, false)], false, true);
        self.bounds.push(hole);
        let a = self.w.axis(at, d, x);
        let plane = self.w.add(format!("PLANE('',#{a})"));
        let disc = self.w.bound(&[(rim, true)], false, true);
        let disc = self.w.face(&[disc], plane, true);
        self.faces.push(disc);
    }

    /// A round hole along the unit `d` that narrows from radius `r` at the sphere to `foot` at
    /// a flat floor, at `floor` along `d` from the centre: its wall one cone face (a cylinder's
    /// where the two are the same) between its two rims, written without a seam line.
    fn tapered(&mut self, d: V, x: V, [r, foot]: [f64; 2], floor: f64) {
        let h = (self.radius * self.radius - r * r).sqrt();
        let c = self.centre;
        let at = |s: f64| [c[0] + s * d[0], c[1] + s * d[1], c[2] + s * d[2]];
        let (top, _) = self.circle(at(h), d, x, r);
        let (bottom, _) = self.circle(at(floor), d, x, foot);
        let hole = self.w.bound(&[(top, false)], false, true);
        self.bounds.push(hole);
        let a = self.w.axis(at(floor), d, x);
        // A cone is placed at its smaller end, its axis the way it widens.
        let wall = if r == foot {
            self.w.add(format!("CYLINDRICAL_SURFACE('',#{a},{r:?})"))
        } else if r > foot {
            let half = fmath::atan2(r - foot, h - floor);
            self.w
                .add(format!("CONICAL_SURFACE('',#{a},{foot:?},{half:?})"))
        } else {
            let a = self.w.axis(at(h), d.map(|c| -c), x);
            let half = fmath::atan2(foot - r, h - floor);
            self.w
                .add(format!("CONICAL_SURFACE('',#{a},{r:?},{half:?})"))
        };
        let upper = self.w.bound(&[(top, true)], false, true);
        let lower = self.w.bound(&[(bottom, false)], false, true);
        let wall = self.w.face(&[upper, lower], wall, false);
        let plane = self.w.add(format!("PLANE('',#{a})"));
        let disc = self.w.bound(&[(bottom, true)], false, true);
        let disc = self.w.face(&[disc], plane, true);
        self.faces.extend([wall, disc]);
    }
}

/// The one solid of `text`, read with no finding, nothing left unbuilt and no note of a turned
/// face; else why not.
fn whole_solid(text: &str) -> Result<Brep, String> {
    let ex = parse(text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).map_err(|e| format!("{e:?}"))?;
    let turned = imp
        .built
        .iter()
        .flat_map(|b| &b.notes)
        .any(|n| matches!(n, Note::TurnedFace { .. }));
    match &imp.built[..] {
        [b] if b.kind == SolidOrSheet::Solid
            && imp.unbuilt.is_empty()
            && b.findings.list.is_empty()
            && !turned =>
        {
            Ok(b.body.clone())
        }
        built => Err(format!(
            "{} built, turned {turned}, findings {:?}, unbuilt {:?}",
            built.len(),
            built.iter().map(|b| &b.findings.list).collect::<Vec<_>>(),
            imp.unbuilt
        )),
    }
}

/// SolidCraft's `step_in/tests.rs::a_ball_with_holes_written_without_a_seam_imports_whole`
/// (#34324): the ball of the test above with no vertex loop at its pole, so nothing but the way
/// the rims run says which side of them the sphere's face is. One rim is settled by the face
/// beside it (a plane's, a cylinder's or a cone's, with a seam line or between its two rims
/// alone); two rims or more bound one face only, the sphere less what they enclose.
///
/// The ball of radius R loses, for a hole of radius r from the sphere at `h = sqrt(R^2 - r^2)`
/// to a floor of radius f at a from the centre, the cap `pi (R - h)^2 (2R + h) / 3` and the
/// frustum `pi (h - a)(r^2 + r f + f^2) / 3`; its surface loses the cap's `2 pi R (R - h)` for
/// the wall's `pi (r + f) sqrt((h - a)^2 + (r - f)^2)` and the floor's `pi f^2`. A flat cut is
/// the hole whose floor is its rim's plane.
///
/// Added to SolidCraft's cases: a blind hole over the sphere's own pole, a hole and a cut whose
/// rims pass through that pole, and a hole right through.
#[test]
fn a_ball_with_holes_written_without_a_seam_imports_whole() {
    type Holes<'a> = &'a dyn Fn(&mut PoleLoopBall);
    // Its name, the ball's centre, its holes, its faces, and the volume and area each takes.
    type Case<'a> = (&'a str, V, Holes<'a>, usize, Vec<(f64, f64)>);
    let (radius, r) = (10.5_f64, 3.0_f64);
    let hole = |r: f64, foot: f64, floor: f64| {
        let h = (radius * radius - r * r).sqrt();
        let cap = radius - h;
        let slant = ((h - floor) * (h - floor) + (r - foot) * (r - foot)).sqrt();
        (
            PI * cap * cap * (2.0 * radius + h) / 3.0
                + PI * (h - floor) * (r * r + r * foot + foot * foot) / 3.0,
            PI * (r + foot) * slant + PI * foot * foot - 2.0 * PI * radius * cap,
        )
    };
    let flat = |at: f64| {
        let r = (radius * radius - at * at).sqrt();
        hole(r, r, at)
    };
    let tilted = unit([-0.2, 1.0, 0.3]);
    let across = unit([tilted[1], -tilted[0], 0.0]);
    let slanted = unit([-1.0, 0.3, 0.4]);
    let beside = unit([slanted[1], -slanted[0], 0.0]);
    let third = unit([
        tilted[1] * across[2] - tilted[2] * across[1],
        tilted[2] * across[0] - tilted[0] * across[2],
        tilted[0] * across[1] - tilted[1] * across[0],
    ]);
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let minus = |a: V| a.map(|c| -c);
    let (origin, far) = ([0.0; 3], [3000.0, -2000.0, 1000.0]);
    let cos = |degrees: f64| fmath::sin_cos(degrees.to_radians()).1;
    // A rim of radius r through the sphere's own pole: about the direction leaning from the
    // axis by the angle the rim is seen at from the centre.
    let h = (radius * radius - r * r).sqrt();
    let leaning = [r / radius, 0.0, h / radius];
    let through = (
        hole(r, r, -h).0 + hole(r, r, h).0,
        hole(r, r, -h).1 - PI * r * r - 2.0 * PI * radius * (radius - h),
    );
    let cases: [Case<'_>; 16] = [
        (
            "a blind hole",
            origin,
            &|b| b.bore(y, z, r, Some(6.0)),
            3,
            vec![hole(r, r, 6.0)],
        ),
        (
            "a blind hole, tilted, far from the origin",
            far,
            &|b| b.bore(tilted, across, r, Some(6.0)),
            3,
            vec![hole(r, r, 6.0)],
        ),
        (
            "its wall without a seam",
            origin,
            &|b| b.tapered(y, z, [r, r], 6.0),
            3,
            vec![hole(r, r, 6.0)],
        ),
        (
            "a hole that narrows",
            origin,
            &|b| b.tapered(slanted, beside, [r, 1.0], 6.0),
            3,
            vec![hole(r, 1.0, 6.0)],
        ),
        (
            "a hole that widens",
            origin,
            &|b| b.tapered(slanted, beside, [r, 4.0], 6.0),
            3,
            vec![hole(r, 4.0, 6.0)],
        ),
        (
            "two flat cuts",
            origin,
            &|b| {
                b.cut(x, y, 8.0);
                b.cut(y, z, 8.0);
            },
            3,
            vec![flat(8.0), flat(8.0)],
        ),
        (
            "two blind holes",
            origin,
            &|b| {
                b.bore(y, z, r, Some(6.0));
                b.bore(slanted, beside, r, Some(5.0));
            },
            5,
            vec![hole(r, r, 6.0), hole(r, r, 5.0)],
        ),
        (
            "a narrowing hole and a cut far larger",
            origin,
            &|b| {
                b.tapered(tilted, across, [r, 1.0], 6.0);
                b.cut(minus(slanted), beside, 1.0);
            },
            4,
            vec![hole(r, 1.0, 6.0), flat(1.0)],
        ),
        (
            "a cut on each of four sides",
            origin,
            &|b| {
                for d in [x, y, minus(x), minus(y)] {
                    b.cut(d, z, 8.0);
                }
            },
            5,
            vec![flat(8.0); 4],
        ),
        (
            "a blind hole on each of six sides, off the sphere's axis",
            origin,
            &|b| {
                for (d, e) in [(tilted, across), (across, third), (third, tilted)] {
                    b.tapered(d, e, [r, r], 8.0);
                    b.tapered(minus(d), e, [r, r], 8.0);
                }
            },
            13,
            vec![hole(r, r, 8.0); 6],
        ),
        // About the first cut, along +x, the others together reach every angle: four of them
        // 30 degrees from the plane square to +x on its side, each 25 degrees from centre to
        // rim, and four 30 degrees from it on the other side, in between. So the seam starts
        // from another cut.
        (
            "nine cuts",
            origin,
            &|b| {
                b.cut(x, y, radius * cos(20.0));
                for k in 0..8 {
                    let up = if k % 2 == 0 { 0.5 } else { -0.5 };
                    let (s, c) = fmath::sin_cos((22.5 + 45.0 * f64::from(k)).to_radians());
                    let level = 0.75_f64.sqrt();
                    b.cut([up, level * s, level * c], [0.0, c, -s], radius * cos(25.0));
                }
            },
            10,
            core::iter::once(flat(radius * cos(20.0)))
                .chain(vec![flat(radius * cos(25.0)); 8])
                .collect(),
        ),
        (
            "a cut flat",
            origin,
            &|b| b.cut(y, z, 8.0),
            2,
            vec![flat(8.0)],
        ),
        (
            "a blind hole over the pole",
            origin,
            &|b| b.bore(z, x, r, Some(6.0)),
            3,
            vec![hole(r, r, 6.0)],
        ),
        (
            "a blind hole whose rim passes through the pole",
            origin,
            &|b| b.bore(leaning, y, r, Some(6.0)),
            3,
            vec![hole(r, r, 6.0)],
        ),
        (
            "a cut whose rim passes through the pole",
            origin,
            &|b| b.cut(leaning, y, h),
            2,
            vec![flat(h)],
        ),
        (
            "a hole right through",
            origin,
            &|b| b.bore(y, z, r, None),
            2,
            vec![through],
        ),
    ];
    let mut failed = Vec::new();
    for (case, centre, holes, faces, taken) in cases {
        let mut file = PoleLoopBall::bounded_by_rims(centre, radius);
        holes(&mut file);
        let volume =
            4.0 / 3.0 * PI * fmath::powi(radius, 3) - taken.iter().map(|t| t.0).sum::<f64>();
        let area = 4.0 * PI * radius * radius + taken.iter().map(|t| t.1).sum::<f64>();
        match whole_solid(&file.file()) {
            Err(e) => failed.push(format!("{case}: {e}")),
            Ok(b) => {
                let (n, v, a) = (b.faces().len(), vol(&b), surface_area(&b));
                if n != faces || rel(v, volume) >= 1e-6 || rel(a, area) >= 1e-6 {
                    failed.push(format!(
                        "{case}: {n} faces of {faces}, volume {v} of {volume}, area {a} of {area}"
                    ));
                }
            }
        }
    }
    // The pocket's walls are cut by the sphere: its volume lies between its prism's to the
    // rim's corners, at sqrt(R^2 - 8), and to the sphere's top.
    let mut file = PoleLoopBall::bounded_by_rims(origin, radius);
    file.square_pocket(2.0, 6.0);
    let whole = 4.0 / 3.0 * PI * fmath::powi(radius, 3);
    let (least, most) = (
        whole - 16.0 * (radius - 6.0),
        whole - 16.0 * ((radius * radius - 8.0).sqrt() - 6.0),
    );
    match whole_solid(&file.file()) {
        Ok(b) if b.faces().len() == 6 && (least..most).contains(&vol(&b)) => {}
        Ok(b) => failed.push(format!(
            "a square pocket: {} faces, volume {} in {least}..{most}",
            b.faces().len(),
            vol(&b)
        )),
        Err(e) => failed.push(format!("a square pocket: {e}")),
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The saved ball of radius 5 with a blind hole of radius 3 to its centre (SolidCraft's
/// `step_ball_blind_hole_saved`, #34324), its sphere bounded by the hole's rim alone: the ball
/// less the cap past the rim's plane at 4, `162 pi`, less the hole's `36 pi`: `126 pi`.
#[test]
fn a_ball_with_a_blind_hole_to_its_centre_written_without_a_seam_has_its_volume() {
    let mut file = PoleLoopBall::bounded_by_rims([0.0; 3], 5.0);
    file.bore([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 3.0, Some(0.0));
    let b = whole_solid(&file.file()).unwrap();
    assert!(rel(vol(&b), 126.0 * PI) < 1e-6, "volume {}", vol(&b));
}

/// Half a ball, cut by a plane through both poles of its sphere: the rim is a great circle
/// through them, and the face is the half the rim and the disk beside it say.
#[test]
fn half_a_ball_split_through_its_poles_imports_whole() {
    for (d, x) in [
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (unit([1.0, 2.0, 0.0]), [0.0, 0.0, 1.0]),
    ] {
        let mut file = PoleLoopBall::bounded_by_rims([0.0; 3], 5.0);
        file.cut(d, x, 0.0);
        let b = whole_solid(&file.file()).unwrap_or_else(|e| panic!("{d:?}: {e}"));
        let half = 250.0 * PI / 3.0;
        assert!(rel(vol(&b), half) < 1e-6, "{d:?}: volume {}", vol(&b));
    }
}

/// SolidCraft's
/// `step_in/tests.rs::a_revolved_ellipse_cut_flat_and_written_without_a_seam_imports_whole`
/// (#34324): a ball of radius 5 squashed to 3/5 along its axis, a revolved ellipse, cut flat by
/// planes parallel to the axis and written with no seam. The seam it gets lies on a quarter
/// line of the revolution, the first that the cuts leave clear: they are put across the first,
/// the second and the third, and across two at once. Squashing scales every volume by 3/5: the
/// ball less the cap past a plane at 3 from the centre is `448 pi / 3`, and less those past two
/// planes at 4, `472 pi / 3`.
#[test]
fn a_revolved_ellipse_cut_flat_and_written_without_a_seam_imports_whole() {
    let (whole, two) = (0.6 * 448.0 * PI / 3.0, 0.6 * 472.0 * PI / 3.0);
    let mut failed = Vec::new();
    for (what, cuts, volume) in [
        ("across the profile", &[(0.0_f64, 3.0_f64)][..], whole),
        ("a quarter turn on", &[(90.0, 3.0)], whole),
        ("half a turn on", &[(180.0, 3.0)], whole),
        ("across two quarter lines", &[(45.0, 3.0)], whole),
        ("two cuts", &[(0.0, 4.0), (90.0, 4.0)], two),
    ] {
        let mut w = E::default();
        let a = w.axis([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let profile = w.add(format!("ELLIPSE('',#{a},5.,3.)"));
        let o = w.pt([0.0; 3]);
        let z = w.dir([0.0, 0.0, 1.0]);
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        let surface = w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"));
        let (mut bounds, mut faces) = (Vec::new(), Vec::new());
        for &(angle, h) in cuts {
            let (s, c) = fmath::sin_cos(angle.to_radians());
            let (d, along) = ([c, s, 0.0], [-s, c, 0.0]);
            let r = (25.0 - h * h).sqrt();
            let at = [h * c, h * s, 0.0];
            let a = w.axis(at, d, along);
            let rim = w.add(format!("ELLIPSE('',#{a},{r:?},{:?})", 0.6 * r));
            let v = w.vertex([at[0] + r * along[0], at[1] + r * along[1], 0.0]);
            let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{rim},.T.)"));
            let plane = w.add(format!("PLANE('',#{a})"));
            let disc = w.bound(&[(rim, true)], false, true);
            faces.push(w.face(&[disc], plane, true));
            bounds.push(w.bound(&[(rim, false)], false, true));
        }
        faces.push(w.face(&bounds, surface, true));
        match whole_solid(&w.solid(&faces, 1e-7)) {
            Ok(b) if rel(vol(&b), volume) < 1e-6 => {}
            Ok(b) => failed.push(format!("{what}: volume {} of {volume}", vol(&b))),
            Err(e) => failed.push(format!("{what}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A block being written, its corners by three bits (x, y, z; 0 the lower), each placed by
/// `at`, a turn.
struct Block<F> {
    ends: [[f64; 2]; 3],
    at: F,
    corners: Vec<usize>,
    edges: BTreeMap<(usize, usize), usize>,
}

/// The block's sides: each one's corners anticlockwise from outside, and its outward normal.
const SIDES: [([usize; 4], V); 6] = [
    ([0, 4, 6, 2], [-1.0, 0.0, 0.0]),
    ([1, 3, 7, 5], [1.0, 0.0, 0.0]),
    ([0, 1, 5, 4], [0.0, -1.0, 0.0]),
    ([2, 6, 7, 3], [0.0, 1.0, 0.0]),
    ([0, 2, 3, 1], [0.0, 0.0, -1.0]),
    ([4, 5, 7, 6], [0.0, 0.0, 1.0]),
];

impl<F: Fn(V) -> V> Block<F> {
    fn new(w: &mut E, ends: [[f64; 2]; 3], at: F) -> Self {
        let mut block = Self {
            ends,
            at,
            corners: Vec::new(),
            edges: BTreeMap::new(),
        };
        block.corners = (0..8).map(|k| w.vertex(block.corner(k))).collect();
        block
    }

    fn corner(&self, k: usize) -> V {
        (self.at)(core::array::from_fn(|i| self.ends[i][k >> i & 1]))
    }

    /// The uses of the edges round side `k` of [`SIDES`], anticlockwise from outside.
    fn ring(&mut self, w: &mut E, k: usize) -> Vec<(usize, bool)> {
        let ring = SIDES[k].0;
        (0..4)
            .map(|i| {
                let (p, q) = (ring[i], ring[(i + 1) % 4]);
                let (lo, hi) = (p.min(q), p.max(q));
                let (a, b) = (self.corner(lo), self.corner(hi));
                let (va, vb) = (self.corners[lo], self.corners[hi]);
                let e = *self
                    .edges
                    .entry((lo, hi))
                    .or_insert_with(|| w.line_edge((va, a), (vb, b)));
                (e, p == lo)
            })
            .collect()
    }

    /// Side `k` of [`SIDES`], whole.
    fn side(&mut self, w: &mut E, k: usize) -> usize {
        let l = self.ring(w, k);
        let (ring, n) = SIDES[k];
        let (a, b) = (self.corner(ring[0]), self.corner(ring[1]));
        let a = w.axis(a, (self.at)(n), unit(core::array::from_fn(|i| b[i] - a[i])));
        let plane = w.add(format!("PLANE('',#{a})"));
        let l = w.bound(&l, true, true);
        w.face(&[l], plane, true)
    }
}

/// A sphere of radius 5 about `c` as a rational spline patch, exact and with no pole:
/// `(2 u, 2 v, up (1 - u^2 - v^2)) 5 / (1 + u^2 + v^2)` for `u` and `v` within `m`, `up` one or
/// minus one, in eight spans each way whose joints are double knots; each point placed by `at`.
/// Its normal, `S_u x S_v`, points to the sphere's centre where `inward`.
fn sphere_patch(w: &mut E, c: V, up: f64, m: f64, inward: bool, at: impl Fn(V) -> V) -> usize {
    const SPANS: usize = 8;
    // The control values of `u` and `u^2`.
    let cut = |i: usize| -m + 2.0 * m * i as f64 / SPANS as f64;
    let (mut line, mut square) = (Vec::new(), Vec::new());
    for i in 0..SPANS {
        let (a, b) = (cut(i), cut(i + 1));
        line.extend([a, 0.5 * (a + b)]);
        square.extend([a * a, a * b]);
    }
    line.push(m);
    square.push(m * m);
    let n = line.len();
    let (mut rows, mut weights) = (Vec::new(), Vec::new());
    for i in 0..n {
        let (mut row, mut own) = (Vec::new(), Vec::new());
        for j in 0..n {
            // `S_u x S_v` points along `up` at the middle, out, where `up` is one.
            let (u, v) = if (up > 0.0) == inward { (j, i) } else { (i, j) };
            let k = 1.0 + square[u] + square[v];
            let p = at([
                c[0] + 10.0 * line[u] / k,
                c[1] + 10.0 * line[v] / k,
                c[2] + up * 5.0 * (1.0 - square[u] - square[v]) / k,
            ]);
            row.push(format!("#{}", w.pt(p)));
            own.push(format!("{k:?}"));
        }
        rows.push(format!("({})", row.join(",")));
        weights.push(format!("({})", own.join(",")));
    }
    let times: Vec<&str> = (0..=SPANS)
        .map(|i| if i % SPANS == 0 { "3" } else { "2" })
        .collect();
    let knots: Vec<String> = (0..=SPANS)
        .map(|i| format!("{:?}", i as f64 / SPANS as f64))
        .collect();
    let (times, knots) = (times.join(","), knots.join(","));
    w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS(({times}),({times}),({knots}),({knots}),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        weights.join(",")
    ))
}

/// A block with a round dimple in its top, or a dome on it, of a sphere of radius 5 written as a
/// spline patch and read as the sphere, whose poles and seam are then where the reader puts
/// them: the block is turned so that a pole is at the cap's middle, inside its rim, on it,
/// outside it, and a quarter turn off. Where the patch's normal points in, the sphere read is a
/// hollow one, its poles changed over: its face is the cap all the same, and not the rest of the
/// sphere round it, which main made of the caps deeper than half the ball. The block is
/// `20 x 20 x 10`, a cap of depth d is `pi d^2 (15 - d) / 3`.
#[test]
fn a_cap_on_a_spline_sphere_is_the_cap_wherever_the_poles_are() {
    let mut failed = Vec::new();
    for (dome, depth, inward) in [false, true].into_iter().flat_map(|dome| {
        [2.0_f64, 5.0, 8.0]
            .into_iter()
            .flat_map(move |d| [(dome, d, true), (dome, d, false)])
    }) {
        // Half the angle the cap is seen at from the sphere's centre.
        let half = fmath::atan2((depth * (10.0 - depth)).sqrt(), 5.0 - depth);
        for turn in [0.0, 0.5 * half, half, 0.5 * (half + PI), 0.5 * PI] {
            let (sin, cos) = fmath::sin_cos(turn);
            let at = |p: V| [cos * p[0] + sin * p[2], p[1], cos * p[2] - sin * p[0]];
            let up = if dome { 1.0 } else { -1.0 };
            let mut w = E::default();
            let ends = [[-10.0, 10.0], [-10.0, 10.0], [-10.0, 0.0]];
            let mut block = Block::new(&mut w, ends, at);
            let mut faces: Vec<usize> = (0..5).map(|k| block.side(&mut w, k)).collect();
            let a = w.axis([0.0; 3], at([0.0, 0.0, 1.0]), at([1.0, 0.0, 0.0]));
            let r = (depth * (10.0 - depth)).sqrt();
            let circle = w.add(format!("CIRCLE('',#{a},{r:?})"));
            let v = w.vertex(at([r, 0.0, 0.0]));
            let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"));
            let plane = w.add(format!("PLANE('',#{a})"));
            let l = block.ring(&mut w, 5);
            let (outer, hole) = (
                w.bound(&l, true, true),
                w.bound(&[(rim, false)], false, true),
            );
            faces.push(w.face(&[outer, hole], plane, true));
            let m = 1.15 * fmath::tan(0.5 * half);
            let sphere = sphere_patch(&mut w, [0.0, 0.0, up * (depth - 5.0)], up, m, inward, at);
            let cap = w.bound(&[(rim, true)], true, true);
            faces.push(w.face(&[cap], sphere, dome != inward));
            let volume = 4000.0 + up * PI * depth * depth * (15.0 - depth) / 3.0;
            let what = format!("dome {dome}, depth {depth}, inward {inward}, turned {turn}");
            match whole_solid(&w.solid(&faces, 1e-7)) {
                Ok(b) if b.faces().len() == 7 && rel(vol(&b), volume) < 1e-6 => {}
                Ok(b) => failed.push(format!("{what}: volume {} of {volume}", vol(&b))),
                Err(e) => failed.push(format!("{what}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The ball of radius 5 squashed to 3/5 along z, its ellipse turned whole about z, written in
/// `w`: the half its faces are on is for them to say. The ellipse's parameter starts at x = 5,
/// or at x = -5 where `far`: one curve, run one way, so one surface.
fn squashed_ball(w: &mut E, far: bool) -> usize {
    let start = if far { -1.0 } else { 1.0 };
    let a = w.axis([0.0; 3], [0.0, -1.0, 0.0], [start, 0.0, 0.0]);
    let profile = w.add(format!("ELLIPSE('',#{a},5.,3.)"));
    let o = w.pt([0.0; 3]);
    let z = w.dir([0.0, 0.0, 1.0]);
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    w.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
}

/// A blind round hole in the side of a squashed ball (row PF7600): its rim is on no plane and
/// the wall beside it is round. The hole has radius 1, along x to a floor at x = 2; it takes
/// the integral over its disk of `5 sqrt(1 - y^2/25 - z^2/9) - 2` from the ball's `100 pi`,
/// 305.0354915 left (a sum over rings here; an independent quadrature agrees to ten digits).
/// The rim is the periodic cubic through 128 of its points, so off the true one by about
/// `(2 pi / 128)^4`.
#[test]
fn a_squashed_ball_with_a_round_hole_in_its_side_imports_whole() {
    const N: usize = 128;
    const RINGS: u32 = 2000;
    let x_at = |y: f64, z: f64| 5.0 * (1.0 - y * y / 25.0 - z * z / 9.0).sqrt();
    let on: Vec<V> = (0..N)
        .map(|i| {
            let (z, y) = fmath::sin_cos(TAU * i as f64 / N as f64);
            [x_at(y, z), y, z]
        })
        .collect();
    // The control points of the periodic cubic through them: `(c- + 4 c + c+) / 6` each.
    let mut c = on.clone();
    for _ in 0..80 {
        c = (0..N)
            .map(|i| {
                let (a, b) = (c[(i + N - 1) % N], c[(i + 1) % N]);
                core::array::from_fn(|k| (6.0 * on[i][k] - a[k] - b[k]) / 4.0)
            })
            .collect();
    }
    let mix = |a: V, b: V, s: f64| -> V { core::array::from_fn(|k| a[k] * (1.0 - s) + b[k] * s) };
    let mut net = vec![on[0], mix(c[0], c[1], 1.0 / 3.0)];
    net.extend(&c[1..]);
    net.extend([mix(c[N - 1], c[0], 2.0 / 3.0), on[0]]);

    let file = |far: bool| {
        let mut w = E::default();
        let ball = squashed_ball(&mut w, far);
        let list = |v: Vec<String>| v.join(",");
        let points = list(net.iter().map(|&p| format!("#{}", w.pt(p))).collect());
        let knots = list(
            (0..=N)
                .map(|i| format!("{:?}", i as f64 / N as f64))
                .collect(),
        );
        let times = list(
            (0..=N)
                .map(|i| if i % N == 0 { "4" } else { "1" }.into())
                .collect(),
        );
        let rim = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({points}),.UNSPECIFIED.,.T.,.F.,({times}),({knots}),.UNSPECIFIED.)"
    ));
        let v = w.vertex(on[0]);
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{rim},.T.)"));
        let a = w.axis([2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let foot = w.add(format!("CIRCLE('',#{a},1.)"));
        let v = w.vertex([2.0, 1.0, 0.0]);
        let foot = w.add(format!("EDGE_CURVE('',#{v},#{v},#{foot},.T.)"));
        let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{a},1.)"));
        let plane = w.add(format!("PLANE('',#{a})"));
        let hole = w.bound(&[(rim, false)], false, true);
        let (upper, lower) = (
            w.bound(&[(rim, true)], false, true),
            w.bound(&[(foot, false)], false, true),
        );
        let floor = w.bound(&[(foot, true)], false, true);
        let faces = [
            w.face(&[hole], ball, true),
            w.face(&[upper, lower], wall, false),
            w.face(&[floor], plane, true),
        ];
        w.solid(&faces, 1e-6)
    };
    let mut taken = 0.0;
    for i in 0..RINGS {
        let r = (f64::from(i) + 0.5) / f64::from(RINGS);
        for j in 0..64 {
            let (z, y) = fmath::sin_cos(TAU * (f64::from(j) + 0.5) / 64.0);
            taken += (x_at(r * y, r * z) - 2.0) * r;
        }
    }
    let volume = 100.0 * PI - taken * TAU / 64.0 / f64::from(RINGS);
    assert!((volume - 305.035_491_5).abs() < 1e-6, "{volume}");
    for far in [false, true] {
        let b = whole_solid(&file(far)).unwrap_or_else(|e| panic!("far {far}: {e}"));
        assert_eq!(b.faces().len(), 3);
        assert!(
            rel(vol(&b), volume) < 1e-6,
            "far {far}: {} of {volume}",
            vol(&b)
        );
    }
}

/// A blind round hole down the axis of a squashed ball, of radius 1 to a floor at z = 1: its
/// rim is a circle round the axis with a round wall beside it, not a disk. The hole takes
/// `2 pi` times the integral of `r (3 sqrt(1 - r^2 / 25) - 1)` to 1, `50 pi (1 - 0.96^1.5) - pi`,
/// from the ball's `100 pi`.
#[test]
fn a_squashed_ball_with_a_hole_down_its_axis_imports_whole() {
    for far in [false, true] {
        let mut w = E::default();
        let ball = squashed_ball(&mut w, far);
        let ring = |w: &mut E, z: f64| {
            let a = w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let c = w.add(format!("CIRCLE('',#{a},1.)"));
            let v = w.vertex([1.0, 0.0, z]);
            (w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)")), a)
        };
        let (rim, _) = ring(&mut w, 3.0 * 0.96_f64.sqrt());
        let (foot, a) = ring(&mut w, 1.0);
        let wall = w.add(format!("CYLINDRICAL_SURFACE('',#{a},1.)"));
        let plane = w.add(format!("PLANE('',#{a})"));
        let hole = w.bound(&[(rim, false)], false, true);
        let (upper, lower) = (
            w.bound(&[(rim, true)], false, true),
            w.bound(&[(foot, false)], false, true),
        );
        let floor = w.bound(&[(foot, true)], false, true);
        let faces = [
            w.face(&[hole], ball, true),
            w.face(&[upper, lower], wall, false),
            w.face(&[floor], plane, true),
        ];
        let volume = PI * (101.0 - 50.0 * (1.0 - 0.96 * 0.96_f64.sqrt()));
        let b = whole_solid(&w.solid(&faces, 1e-7)).unwrap_or_else(|e| panic!("far {far}: {e}"));
        assert_eq!(b.faces().len(), 3);
        assert!(
            rel(vol(&b), volume) < 1e-6,
            "far {far}: {} of {volume}",
            vol(&b)
        );
    }
}

/// A squashed ball cut by a plane through (0, 0, 1) that leans on its axis (row PF7601), on the
/// side the plane's normal points from. Stretched back to the ball of radius 5, the plane is at
/// some h from its centre, so what is left is 3/5 of the ball less the cap past h,
/// `pi (5 - h)^2 (10 + h) / 3`: 222.4121009 at 20 degrees.
#[test]
fn a_squashed_ball_cut_by_a_leaning_plane_imports_whole() {
    let mut failed = Vec::new();
    for (degrees, far) in [
        (5.0_f64, false),
        (20.0, false),
        (20.0, true),
        (50.0, true),
        (85.0, false),
    ] {
        let (nx, nz) = fmath::sin_cos(degrees.to_radians());
        let l = fmath::hypot(nx, 0.6 * nz);
        let (ux, uz) = (nx / l, 0.6 * nz / l);
        // The plane is `n . p = nz`: at h = nz / l from the centre in the ball.
        let h = nz / l;
        let r = (25.0 - h * h).sqrt();
        let at = [h * ux, 0.0, 0.6 * h * uz];
        let short = r * fmath::hypot(uz, 0.6 * ux);
        let mut w = E::default();
        let ball = squashed_ball(&mut w, far);
        // Its longer axis is along y, square to the lean.
        let a = w.axis(at, [nx, 0.0, nz], [0.0, 1.0, 0.0]);
        let rim = w.add(format!("ELLIPSE('',#{a},{r:?},{short:?})"));
        let v = w.vertex([at[0], r, at[2]]);
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{rim},.T.)"));
        let plane = w.add(format!("PLANE('',#{a})"));
        let (inner, disc) = (
            w.bound(&[(rim, false)], false, true),
            w.bound(&[(rim, true)], false, true),
        );
        let faces = [w.face(&[inner], ball, true), w.face(&[disc], plane, true)];
        let volume = 0.6 * PI * (500.0 - (5.0 - h) * (5.0 - h) * (10.0 + h)) / 3.0;
        match whole_solid(&w.solid(&faces, 1e-7)) {
            Ok(b) if b.faces().len() == 2 && rel(vol(&b), volume) < 1e-6 => {}
            Ok(b) => failed.push(format!(
                "{degrees}, far {far}: volume {} of {volume}",
                vol(&b)
            )),
            Err(e) => failed.push(format!("{degrees}, far {far}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A block with a bowl in its top, the squashed ball's side between planes at 3 on either side
/// of its centre, the lower the bowl's flat floor: `13 x 20 x 20` less `0.6 x 132 pi`. The shell
/// reaches past the ball, so it does not say which half of the ellipse the bowl's face is on;
/// its two rims do, whichever way its sense is written and wherever the ellipse starts.
#[test]
fn a_bowl_of_a_squashed_ball_with_a_flat_floor_imports_whole() {
    let mut failed = Vec::new();
    for (far, sense) in [(false, false), (false, true), (true, false), (true, true)] {
        let what = format!("far {far}, sense {sense}");
        let mut w = E::default();
        let ball = squashed_ball(&mut w, far);
        let rim = |w: &mut E, x: f64| {
            let a = w.axis([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            let e = w.add(format!("ELLIPSE('',#{a},4.,2.4)"));
            let v = w.vertex([x, 4.0, 0.0]);
            let e = w.add(format!("EDGE_CURVE('',#{v},#{v},#{e},.T.)"));
            (e, w.add(format!("PLANE('',#{a})")))
        };
        let ((mouth, top), (foot, floor)) = (rim(&mut w, 3.0), rim(&mut w, -3.0));
        let mut block = Block::new(&mut w, [[-10.0, 3.0], [-10.0, 10.0], [-10.0, 10.0]], |p| p);
        let mut faces: Vec<usize> = [0, 2, 3, 4, 5].map(|k| block.side(&mut w, k)).into();
        let l = block.ring(&mut w, 1);
        let (outer, hole) = (
            w.bound(&l, true, true),
            w.bound(&[(mouth, false)], false, true),
        );
        faces.push(w.face(&[outer, hole], top, true));
        let disc = w.bound(&[(foot, true)], false, true);
        faces.push(w.face(&[disc], floor, true));
        let (upper, lower) = (
            w.bound(&[(mouth, true)], false, true),
            w.bound(&[(foot, false)], false, true),
        );
        faces.push(w.face(&[upper, lower], ball, sense));
        let volume = 5200.0 - 0.6 * 132.0 * PI;
        match whole_solid(&w.solid(&faces, 1e-7)) {
            Ok(b) if b.faces().len() == 8 && rel(vol(&b), volume) < 1e-6 => {}
            Ok(b) => failed.push(format!("{what}: volume {} of {volume}", vol(&b))),
            Err(e) => failed.push(format!("{what}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// SolidCraft's
/// `step_in/tests.rs::a_domed_peg_whose_domes_rim_is_written_the_wrong_way_keeps_its_dome`
/// (#34324): a peg of radius 3 and height 4 with a dome of a sphere of radius 5, the sphere's
/// axis across the peg. The sphere's rim runs anticlockwise about the outward normal round the
/// dome, or is written clockwise, as the rest of the sphere's would be. The wall is the right
/// way round and runs the rim the same way as the sphere's face there, so the dome stays and
/// its face is noted as turned: the cylinder's `36 pi` and the cap's `pi (3 * 5 - 1) / 3`, so
/// `122 pi / 3`.
#[test]
fn a_domed_peg_whose_domes_rim_is_written_the_wrong_way_keeps_its_dome() {
    for (what, way) in [
        ("the right way round", true),
        ("the wrong way round", false),
    ] {
        let mut b = PoleLoopBall::bounded_by_rims([0.0; 3], 5.0);
        let (d, x) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let (top, _) = b.circle([0.0, 4.0, 0.0], d, x, 3.0);
        let (bottom, _) = b.circle([0.0; 3], d, x, 3.0);
        let rim = b.w.bound(&[(top, way)], false, true);
        b.bounds.push(rim);
        let a = b.w.axis([0.0; 3], d, x);
        let cylinder = b.w.add(format!("CYLINDRICAL_SURFACE('',#{a},3.)"));
        let plane = b.w.add(format!("PLANE('',#{a})"));
        let upper = b.w.bound(&[(top, false)], false, true);
        let lower = b.w.bound(&[(bottom, true)], false, true);
        let base = b.w.bound(&[(bottom, false)], false, true);
        let wall = b.w.face(&[upper, lower], cylinder, true);
        let base = b.w.face(&[base], plane, false);
        b.faces.extend([wall, base]);
        let ex = parse(&b.file()).unwrap().exchange;
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let built = the_solid(&imp, what);
        let turned = built
            .notes
            .iter()
            .filter(|n| matches!(n, Note::TurnedFace { .. }))
            .count();
        assert_eq!(turned, usize::from(!way), "{what}: {:?}", built.notes);
        let volume = vol(&built.body);
        assert!(
            rel(volume, 122.0 * PI / 3.0) < 1e-6,
            "{what}: volume {volume}"
        );
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/body_lump_tests.rs::nested_voids_survive_step_round_trip_and_further_cuts`: the cube of half
/// size 50 hollowed by the cube of 40, joined with the island cube of 20 hollowed by the cube
/// of 10, written and read back: two lumps of `56000` and `488000`. A 20 x 4 x 4 box through
/// the island (x 5..25) cuts only x 10..20 of it: `544000 - 160`, and (15, 0, 0) is left out.
#[test]
fn nested_voids_survive_step_round_trip_and_further_cuts() {
    let hollow = op(&cube(50.0), &cube(40.0), BooleanOp::Subtract);
    let joined = op(&cube(20.0), &hollow, BooleanOp::Union);
    let body = op(&joined, &cube(10.0), BooleanOp::Subtract);
    let imp = import_text(&step_text(&body));
    clean(&imp);
    let doc = Document::default();
    let mut lumps = Vec::new();
    for b in &imp.built {
        let ids: Vec<_> = b.body.lumps().collect();
        for id in ids {
            lumps.push(b.body.part(&[id], &doc).unwrap().0);
        }
    }
    assert_eq!(lumps.len(), 2);
    let mut volumes: Vec<f64> = lumps.iter().map(vol).collect();
    volumes.sort_by(f64::total_cmp);
    for (got, want) in volumes.iter().zip([56_000.0, 488_000.0]) {
        assert!((got - want).abs() < 1e-3, "{volumes:?}");
    }
    let opening = box_solid([5.0, -2.0, -2.0], [25.0, 2.0, 2.0]);
    let mut cut_volume = 0.0;
    for lump in &lumps {
        let cut = op(lump, &opening, BooleanOp::Subtract);
        if cut.lumps().next().is_some() {
            cut_volume += vol(&cut);
            let at = classify_point(
                &cut,
                Point3::new(15.0, 0.0, 0.0),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(
                matches!(at, PointClass::In(r) if !cut.lumps().any(|l| l == r)),
                "{at:?}"
            );
        }
    }
    assert!((cut_volume - 543_840.0).abs() < 1e-3, "{cut_volume}");
}

/// SolidCraft's `crates/kernel-solidcore/src/coplanar_tests.rs::a_step_round_tripped_hollow_rounded_tube_with_coaxial_holes_joins_a_plate`
/// (#22137): a hollow rounded tube with a 12 mm hole on its contact face, joined after a STEP
/// round trip with a plate carrying a coaxial 8 mm hole and reaching past the tube's fillets:
/// one lump of the two volumes, clean.
#[test]
fn a_step_round_tripped_hollow_rounded_tube_with_coaxial_holes_joins_a_plate() {
    let outer = box_solid([-80.0, -150.0, -50.0], [0.0, 150.0, 50.0]);
    let outer = fillet(
        &outer,
        &[
            [0.0, 0.0, 50.0],
            [0.0, 0.0, -50.0],
            [-80.0, 0.0, 50.0],
            [-80.0, 0.0, -50.0],
        ],
        4.5,
    );
    let cavity = box_solid([-77.0, -160.0, -47.0], [-3.0, 160.0, 47.0]);
    let tube = op(&outer, &cavity, BooleanOp::Subtract);
    let tube_hole = cylinder([-10.0, 0.0, 0.0], [1.0, 0.0, 0.0], 6.0, 20.0);
    let tube = op(&tube, &tube_hole, BooleanOp::Subtract);
    let plate = box_solid([0.0, -60.0, -56.0], [32.0, 60.0, 56.0]);
    let plate_hole = cylinder([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0], 4.0, 42.0);
    let plate = op(&plate, &plate_hole, BooleanOp::Subtract);
    let tube_s = step_round_trip(&tube);
    let plate_s = step_round_trip(&plate);
    let want = vol(&tube_s) + vol(&plate_s);
    let joined = op(&tube_s, &plate_s, BooleanOp::Union);
    let got = vol(&joined);
    assert!((got - want).abs() < want * 1e-4, "{got} vs {want}");
    assert_eq!(joined.lumps().count(), 1);
    sound("joined", &joined);
}

/// SolidCraft's `crates/kernel-solidcore/src/coplanar_tests.rs::a_step_round_tripped_rounded_box_joins_a_plate_extending_past_its_fillets`
/// (#22137): a block whose x = 0 face meets two tangent R 4.5 fillets, joined after a STEP
/// round trip with a plate on x >= 0 reaching past the tangent lines, either way round and
/// for two plate widths: one lump of the two volumes, clean.
#[test]
fn a_step_round_tripped_rounded_box_joins_a_plate_extending_past_its_fillets() {
    let base = box_solid([-80.0, -150.0, -50.0], [0.0, 150.0, 50.0]);
    let rounded = fillet(&base, &[[0.0, 0.0, 50.0], [0.0, 0.0, -50.0]], 4.5);
    let rounded_s = step_round_trip(&rounded);
    let rounded_vol = vol(&rounded_s);
    for width in [32.0, 15.0] {
        let plate = box_solid([0.0, -60.0, -56.0], [width, 60.0, 56.0]);
        let plate_s = step_round_trip(&plate);
        let want = rounded_vol + vol(&plate_s);
        for (a, b) in [(&rounded_s, &plate_s), (&plate_s, &rounded_s)] {
            let joined = op(a, b, BooleanOp::Union);
            let got = vol(&joined);
            assert!(
                (got - want).abs() < want * 1e-4,
                "width {width}: {got} vs {want}"
            );
            assert_eq!(joined.lumps().count(), 1, "width {width}");
            sound(&format!("width {width}"), &joined);
        }
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/display_plan_tests.rs::an_oblique_clevis_meshes_after_a_step_round_trip` (#18783): the oblique
/// clevis from the report, about 6 m from the origin, built and read back from STEP: both
/// mesh closed.
#[test]
fn an_oblique_clevis_meshes_after_a_step_round_trip() {
    let x = [0.657964, 0.376525, 0.65216];
    let y = [-0.753049, 0.328982, 0.569814];
    let n = [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ];
    let doc = Document::default();
    let block = |origin: V, lo: [f64; 2], hi: [f64; 2], depth: f64| {
        let pts = [
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ]
        .map(|p| Point2::new(p[0], p[1]));
        let segs = (0..4)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
            .collect();
        let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
        let f = frame(origin, n, x);
        run(|cx| extrude(&region, &f, Span::new(mm(0.0), mm(depth)), cx))
            .unwrap()
            .body
    };
    let body = block(
        [120.0, -5973.590675, 323.515737],
        [-22.0, -22.0],
        [82.0, 22.0],
        42.0,
    );
    let slot = block(
        [120.0, -5984.415993, 329.765737],
        [-23.0, -23.0],
        [32.0, 23.0],
        17.0,
    );
    let body = op(&body, &slot, BooleanOp::Subtract);
    let cross_hole = cylinder(
        [120.0, -5972.72465, 323.015737],
        [0.0, -0.866025, 0.5],
        8.5,
        44.0,
    );
    let body = op(&body, &cross_hole, BooleanOp::Subtract);
    let bore = cylinder(
        [174.611031, -5960.525667, 388.144994],
        [-x[0], -x[1], -x[2]],
        8.0,
        22.0,
    );
    let body = op(&body, &bore, BooleanOp::Subtract);
    let imported = step_round_trip(&body);
    for (name, b) in [("constructed clevis", &body), ("STEP clevis", &imported)] {
        meshes_closed(b, 0.05, name);
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/placement_tests.rs::periodic_step_seam_survives_identity_rotation_and_translation`: a cylinder
/// (radius 10, height 20) read back from STEP has a face whose loop uses its seam twice; moved
/// by the identity, a shift and a quarter turn with a shift it keeps `2000 pi`, and so does each
/// moved body read back again. Writing the read body again writes the same text.
#[test]
fn periodic_step_seam_survives_identity_rotation_and_translation() {
    let source = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let body = step_round_trip(&source);
    let seamed = body.faces().any(|f| {
        f.loops().any(|l| {
            let edges: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
            edges
                .iter()
                .any(|e| edges.iter().filter(|w| *w == e).count() > 1)
        })
    });
    assert!(seamed);
    let unchanged = step_text(&body);
    let want = 2000.0 * PI;
    assert!(rel(vol(&body), want) < 1e-9, "{}", vol(&body));
    let quarter = Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(10.0, 10.0, 30.0),
    );
    for map in [
        Affine::default(),
        Affine::translation(Vec3::new(10.0, 10.0, 0.0)),
        quarter,
    ] {
        let m = moved(&body, &map);
        assert_eq!(
            (m.faces().len(), m.edges().len(), m.vertices().len()),
            (
                body.faces().len(),
                body.edges().len(),
                body.vertices().len()
            )
        );
        assert!(rel(vol(&m), want) < 1e-9, "{}", vol(&m));
        let back = step_round_trip(&m);
        assert!(rel(vol(&back), want) < 1e-9, "{}", vol(&back));
    }
    assert_eq!(step_text(&body), unchanged);
}

/// `b` written to STEP with its uncertainty stated as `accuracy` mm in place of the
/// resolution the writer states.
fn coarse_text(b: &Brep, accuracy: f64) -> String {
    let text = step_text(b);
    let key = "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(";
    let at = text.find(key).expect("an uncertainty") + key.len();
    let end = at + text[at..].find(')').unwrap();
    format!("{}{accuracy:E}{}", &text[..at], &text[end..])
}

/// SolidCraft's `crates/kernel-solidcore/src/step_in/records_tests.rs::a_small_cylinder_imported_with_coarse_distance_accuracy_meshes`: a cylinder of
/// radius 0.05 and height 0.1 written with a distance accuracy of 0.01 or 0.005 mm reads as
/// three faces (one on a cylinder), three edges and two vertices, a closed solid of `pi r^2 h`
/// that meshes closed.
#[test]
fn a_small_cylinder_imported_with_coarse_distance_accuracy_meshes() {
    let (r, h) = (0.05, 0.1);
    let source = cylinder([0.0; 3], [0.0, 0.0, 1.0], r, h);
    for accuracy in [0.01, 0.005] {
        let imp = import_text(&coarse_text(&source, accuracy));
        let what = format!("accuracy {accuracy}");
        let b = the_solid(&imp, &what);
        let body = &b.body;
        assert_eq!(
            (
                body.faces().len(),
                body.edges().len(),
                body.vertices().len()
            ),
            (3, 3, 2),
            "{what}"
        );
        assert!(
            body.faces()
                .any(|f| matches!(f.surface(), Surface::Cylinder(_))),
            "{what}"
        );
        assert!(
            rel(vol(body), PI * r * r * h) < 1e-6,
            "{what}: {}",
            vol(body)
        );
        meshes_closed(body, 1e-4, &what);
    }
}

/// SolidCraft's `crates/kernel-solidcore/src/step_in/records_tests.rs::a_spline_face_imported_with_coarse_distance_accuracy_meshes`: the unit cube
/// with its top written on a B-spline surface (quadratic across x, linear across y, in the
/// plane z = 1, reaching a little past the face with a bulge in y), at a distance accuracy of
/// 0.01 or 0.005 mm: six faces (one on the spline), twelve edges and eight vertices, a closed
/// solid of volume 1 that meshes closed.
#[test]
fn a_spline_face_imported_with_coarse_distance_accuracy_meshes() {
    for accuracy in [0.01, 0.005] {
        let mut w = E::default();
        let corner =
            |i: usize| -> V { [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64] };
        let vs: Vec<usize> = (0..8).map(|i| w.vertex(corner(i))).collect();
        let mut edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for i in 0..8 {
            for bit in [1, 2, 4] {
                if i & bit == 0 {
                    let j = i | bit;
                    let e = w.line_edge((vs[i], corner(i)), (vs[j], corner(j)));
                    edges.insert((i, j), e);
                }
            }
        }
        let uses = |q: [usize; 4]| -> Vec<(usize, bool)> {
            (0..4)
                .map(|k| {
                    let (a, b) = (q[k], q[(k + 1) % 4]);
                    edges
                        .get(&(a, b))
                        .map(|e| (*e, true))
                        .or_else(|| edges.get(&(b, a)).map(|e| (*e, false)))
                        .unwrap()
                })
                .collect()
        };
        // each face's corners counter-clockwise about its outward normal, its plane's frame
        let quads: [([usize; 4], V, V, V); 6] = [
            ([0, 2, 3, 1], [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
            (
                [4, 5, 7, 6],
                [0.0, 0.0, 1.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
            ),
            ([0, 1, 5, 4], [0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            (
                [2, 6, 7, 3],
                [0.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ),
            ([0, 4, 6, 2], [0.0; 3], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            (
                [1, 3, 7, 5],
                [1.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
            ),
        ];
        let mut faces = Vec::new();
        for (k, (q, o, z, x)) in quads.into_iter().enumerate() {
            let b = w.bound(&uses(q), true, true);
            let surface = if k == 1 {
                let mut row = |x: f64, bump: f64| {
                    format!(
                        "(#{},#{})",
                        w.pt([x, -0.016 + bump, 1.0]),
                        w.pt([x, 1.0 + bump, 1.0])
                    )
                };
                let rows = [row(0.0, 0.0), row(0.5, 0.008), row(1.0, 0.0)];
                w.add(format!(
                    "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,\
                     (3,3),(2,2),(0.,1.),(-0.016,1.),.UNSPECIFIED.)",
                    rows.join(",")
                ))
            } else {
                let a = w.axis(o, z, x);
                w.add(format!("PLANE('',#{a})"))
            };
            faces.push(w.face(&[b], surface, true));
        }
        let imp = import_text(&w.solid(&faces, accuracy));
        let what = format!("accuracy {accuracy}");
        let b = the_solid(&imp, &what);
        let body = &b.body;
        assert_eq!(
            (
                body.faces().len(),
                body.edges().len(),
                body.vertices().len()
            ),
            (6, 12, 8),
            "{what}"
        );
        // the top is kept on its spline, or built on the plane it lies in (and listed so)
        assert!(
            body.faces()
                .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
                || !b.recognized.is_empty(),
            "{what}"
        );
        assert!(rel(vol(body), 1.0) < 1e-6, "{what}: {}", vol(body));
        meshes_closed(body, 1e-3, &what);
    }
}
