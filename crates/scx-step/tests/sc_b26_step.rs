// Written for solidcorex. Apache-2.0.
//! The STEP halves of SolidCraft's measure and prism tests of PF3018 batch B26
//! (`crates/kernel-solidcore/src/measure.rs` and `prism_measure.rs`), restated over scx's
//! reader, writer and measure:
//!
//! - `a_large_radius_face_s_centre_of_mass_is_inside_the_body` (#17361): a 3 x 10 x 3 block
//!   whose top is a cylinder of radius 1e6 about an axis along x, so the top bows up by 12.5 nm;
//!   its top edges are arcs of full circles, as an exporter writes a large-radius face. Its
//!   volume and centre of mass are the block's to the bow;
//! - `actual_drilled_prism_and_step_reopen_are_certified_without_history`: a drilled plate
//!   written to STEP and read back is the same prism, and a wider hole or a hole moved a tenth
//!   of a micron is a different one; the file is written the same way twice;
//! - `rotated_current_boolean_prism_step_and_wrong_surface_incidence`: a drilled plate moved
//!   and turned (not on any axis) and written and read back is still the same prism.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{Equivalence, prism_equivalent};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mass(b: &Brep) -> scx_mass::Mass {
    scx_mass::mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn full_clean(what: &str, b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// Adds a STEP entity and returns its id.
fn ent(ents: &mut Vec<String>, e: String) -> usize {
    ents.push(e);
    ents.len()
}

fn placement(
    ents: &mut Vec<String>,
    origin: [f64; 3],
    axis: [f64; 3],
    reference: [f64; 3],
) -> usize {
    let o = ent(
        ents,
        format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            origin[0], origin[1], origin[2]
        ),
    );
    let z = ent(
        ents,
        format!("DIRECTION('',({:?},{:?},{:?}))", axis[0], axis[1], axis[2]),
    );
    let x = ent(
        ents,
        format!(
            "DIRECTION('',({:?},{:?},{:?}))",
            reference[0], reference[1], reference[2]
        ),
    );
    ent(ents, format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
}

/// The strip's STEP file (SolidCraft's hand-written one): a block whose top face is the
/// cylinder of radius `r` and whose two top edges are arcs of whole circles of that radius.
fn strip(l: f64, w: f64, h: f64, r: f64) -> (String, f64) {
    let zc = h - r;
    let zt = zc + (r * r - w * w / 4.0).sqrt();
    let mut e = Vec::new();
    let corners = [
        [0.0, 0.0, 0.0],
        [l, 0.0, 0.0],
        [l, w, 0.0],
        [0.0, w, 0.0],
        [0.0, 0.0, zt],
        [l, 0.0, zt],
        [l, w, zt],
        [0.0, w, zt],
    ];
    let mut v = Vec::new();
    for c in corners {
        let p = ent(
            &mut e,
            format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", c[0], c[1], c[2]),
        );
        v.push(ent(&mut e, format!("VERTEX_POINT('',#{p})")));
    }
    // edges by their vertices (1-based corners); the two arcs run from y = 10 to y = 0
    let edge = |e: &mut Vec<String>, a: usize, b: usize, arc_at: Option<f64>| {
        let curve = match arc_at {
            Some(x) => {
                let ax = placement(e, [x, w / 2.0, zc], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
                ent(e, format!("CIRCLE('',#{ax},{r:?})"))
            }
            None => {
                let (pa, pb) = (corners[a - 1], corners[b - 1]);
                let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
                let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let o = ent(
                    e,
                    format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", pa[0], pa[1], pa[2]),
                );
                let dd = ent(
                    e,
                    format!(
                        "DIRECTION('',({:?},{:?},{:?}))",
                        d[0] / n,
                        d[1] / n,
                        d[2] / n
                    ),
                );
                let vec = ent(e, format!("VECTOR('',#{dd},1.0)"));
                ent(e, format!("LINE('',#{o},#{vec})"))
            }
        };
        ent(
            e,
            format!("EDGE_CURVE('',#{},#{},#{curve},.T.)", v[a - 1], v[b - 1]),
        )
    };
    let ends = [
        (1, 2, None),
        (2, 3, None),
        (3, 4, None),
        (4, 1, None),
        (1, 5, None),
        (2, 6, None),
        (3, 7, None),
        (4, 8, None),
        (5, 6, None),
        (7, 8, None),
        (8, 5, Some(0.0)),
        (7, 6, Some(l)),
    ];
    let mut edges = Vec::new();
    for (a, b, arc) in ends {
        edges.push(edge(&mut e, a, b, arc));
    }
    // each face: its loop (edge number, same sense) counter-clockwise about its outward normal
    let face = |e: &mut Vec<String>, lp: &[(usize, bool)], surface: usize| {
        let mut uses = Vec::new();
        for &(i, same) in lp {
            uses.push(format!(
                "#{}",
                ent(
                    e,
                    format!(
                        "ORIENTED_EDGE('',*,*,#{},.{}.)",
                        edges[i - 1],
                        if same { "T" } else { "F" }
                    )
                )
            ));
        }
        let lo = ent(e, format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = ent(e, format!("FACE_OUTER_BOUND('',#{lo},.T.)"));
        ent(e, format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
    };
    let plane = |e: &mut Vec<String>, o: [f64; 3], n: [f64; 3], x: [f64; 3]| {
        let ax = placement(e, o, n, x);
        ent(e, format!("PLANE('',#{ax})"))
    };
    let mut faces = Vec::new();
    let s = plane(&mut e, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut e,
        &[(4, false), (3, false), (2, false), (1, false)],
        s,
    ));
    let s = plane(&mut e, [0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut e,
        &[(1, true), (6, true), (9, false), (5, false)],
        s,
    ));
    let s = plane(&mut e, [0.0, w, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    faces.push(face(
        &mut e,
        &[(3, true), (8, true), (10, false), (7, false)],
        s,
    ));
    let s = plane(&mut e, [0.0; 3], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    faces.push(face(
        &mut e,
        &[(5, true), (11, false), (8, false), (4, true)],
        s,
    ));
    let s = plane(&mut e, [l, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    faces.push(face(
        &mut e,
        &[(2, true), (7, true), (12, true), (6, false)],
        s,
    ));
    let ax = placement(&mut e, [0.0, w / 2.0, zc], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let s = ent(&mut e, format!("CYLINDRICAL_SURFACE('',#{ax},{r:?})"));
    faces.push(face(
        &mut e,
        &[(9, true), (12, false), (10, true), (11, true)],
        s,
    ));
    let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
    let shell = ent(&mut e, format!("CLOSED_SHELL('',({}))", list.join(",")));
    let solid = ent(&mut e, format!("MANIFOLD_SOLID_BREP('Strip',#{shell})"));
    ent(&mut e, format!("SHAPE_REPRESENTATION('',(#{solid}),$)"));
    let mut text = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n",
    );
    for (i, x) in e.iter().enumerate() {
        text.push_str(&format!("#{}={x};\n", i + 1));
    }
    text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    (text, zt)
}

fn read(text: &str) -> scx_step::Import {
    let ex = parse(text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    run(|cx| import(&ex, &opts, cx)).unwrap()
}

/// The centre of mass of the strip with a face on a cylinder of radius 1e6 is the block's: the
/// loose box of an arc of a circle that large holds a quarter span a million millimetres off,
/// which once put the centre at z = 6.75, outside the block.
#[test]
fn a_large_radius_face_s_centre_of_mass_is_inside_the_body() {
    let (l, w, h, r) = (3.0_f64, 10.0_f64, 3.0_f64, 1.0e6_f64);
    let (text, zt) = strip(l, w, h, r);
    let imp = read(&text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let body = &imp.built[0].body;
    full_clean("strip", body);
    let m = mass(body);
    // the block less a sliver under the bow: its centre is (1.5, 5, 1.5) to the bow's height
    let bow = h - zt;
    assert!(
        (m.volume - l * w * h).abs() / (l * w * h) < bow.abs().max(1e-9),
        "volume {}",
        m.volume
    );
    let c = m.centroid().unwrap();
    let off = [c.x - l / 2.0, c.y - w / 2.0, c.z - h / 2.0];
    let len = (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt();
    assert!(
        len < bow.abs().max(1e-9),
        "centre of mass {c:?}, off by {off:?}"
    );
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A 20 x 20 x 10 plate with a hole of `radius` at `(10 + shift, 10)`.
fn drilled(radius: f64, shift: f64) -> Brep {
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)),
        Segment::line(p2(20.0, 0.0), p2(20.0, 20.0)),
        Segment::line(p2(20.0, 20.0), p2(0.0, 20.0)),
        Segment::line(p2(0.0, 20.0), p2(0.0, 0.0)),
    ];
    let hole = vec![Segment::circle(
        p2(10.0 + shift, 10.0),
        radius,
        Sense::Forward,
    )];
    let r = Region::new(outer, vec![hole], Document::default().resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    run(|cx| {
        extrude(
            &r,
            &frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn export(b: &Brep) -> String {
    run(|cx| {
        write_bodies(
            "source",
            &[Body::new("source", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .text
}

fn reopened(text: &str) -> Brep {
    let imp = read(text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built.into_iter().next().unwrap().body
}

fn same(a: &Brep, b: &Brep) -> Equivalence {
    run(|cx| prism_equivalent(a, b, cx)).unwrap()
}

#[test]
fn actual_drilled_prism_and_step_reopen_are_certified_without_history() {
    let source = drilled(6.0, 0.0);
    let before = export(&source);
    let copy = reopened(&before);
    full_clean("copy", &copy);
    let exact = 4000.0 - 360.0 * PI;
    for (what, b) in [("source", &source), ("reopened", &copy)] {
        let v = mass(b).volume;
        assert!((v - exact).abs() <= 1e-9 * exact, "{what}: {v} vs {exact}");
    }
    assert_eq!(same(&source, &copy), Equivalence::Same);
    // a wider hole and a hole moved a tenth of a micron are other prisms, though the moved one
    // has the same volume
    let wider = drilled(6.0001, 0.0);
    assert!(mass(&source).volume - mass(&wider).volume > 1e-5 * mass(&source).volume);
    assert_eq!(same(&source, &wider), Equivalence::Different);
    let shifted = drilled(6.0, 0.0001);
    assert!((mass(&shifted).volume - exact).abs() <= 1e-9 * exact);
    assert_eq!(same(&source, &shifted), Equivalence::Different);
    // the body was not changed by being written
    assert_eq!(export(&source), before);
}

#[test]
fn rotated_current_boolean_prism_step_and_wrong_surface_incidence() {
    let source = drilled(6.0, 0.0);
    // moved by (30, 20, 10) and turned 0.7 about the axis (1, 2, 3) through the origin
    let doc = Document::default();
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let go = Affine::translation(Vec3::new(30.0, 20.0, 10.0));
    let mut d = source.edit();
    d.transform(&turn, &doc).unwrap();
    d.transform(&go, &doc).unwrap();
    let moved = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    full_clean("moved", &moved);
    let back = reopened(&export(&moved));
    full_clean("reopened", &back);
    assert_eq!(same(&moved, &back), Equivalence::Same);
    let exact = 4000.0 - 360.0 * PI;
    assert!((mass(&back).volume - exact).abs() <= 1e-9 * exact);
}
