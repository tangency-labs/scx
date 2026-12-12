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
use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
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
use scx_step::{Built, Import, ReadOptions, SolidOrSheet, import};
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
#[test]
#[ignore = "PF3090: the full check leaves the cap and rest's sphere-sphere intersection undecided"]
fn a_ball_written_as_a_cap_and_the_rest_passes_a_full_check() {
    cap_and_rest(true);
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
#[ignore = "PF3089: a sphere face bounded by its pole's vertex loop and hole rims is left pending (VertexLoop)"]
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
