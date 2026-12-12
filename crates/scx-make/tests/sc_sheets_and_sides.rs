// Written for solidcorex. Apache-2.0.
//! Two SolidCraft adapter tests on what scx-make builds (PF3018 batch B8): an extruded large
//! arc keeps one exact wall (`crates/kernel-solidcore/src/face_source_tests.rs`), and sheets
//! trimmed obliquely in uv lie on their exact surface and sew onto an open box
//! (`crates/kernel-solidcore/src/display_plan_tests.rs`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_make::{Bound, Span, extrude, nurbs_sheet};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::block;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The Full check's class of `b`, nothing found or undecided.
fn clean(b: &Brep, doc: Document) -> Class {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{r:?}");
    r.class
}

/// `constructed_large_arc_split_and_reversal_preserve_one_source_segment`: an arc of radius
/// 10 sweeping 300 degrees closed by its chord, extruded 7, drawn either way round: one
/// cylindrical wall of radius 10 (the large arc is not cut into pieces) and one planar wall;
/// every mesh point of the cylindrical wall at a chord of 0.001 is on the radius to 1e-7.
/// (SolidCraft's face sources are its own record of the drawn segment; the wall's surface is
/// scx's.)
#[test]
fn constructed_large_arc_split_and_reversal_preserve_one_source_segment() {
    let doc = Document::default();
    let o = Point2::new(0.0, 0.0);
    let (s, c) = fmath::sin_cos(PI * 5.0 / 3.0);
    let (a, b) = (Point2::new(10.0, 0.0), Point2::new(10.0 * c, 10.0 * s));
    for outline in [
        vec![Segment::arc(o, a, b, Sense::Forward), Segment::line(b, a)],
        vec![Segment::line(a, b), Segment::arc(o, b, a, Sense::Reversed)],
    ] {
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let made = extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(0.0), mm(7.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let walls: Vec<_> = made.faces.walls[0].clone();
        let round: Vec<_> = walls
            .iter()
            .filter(|&&f| matches!(made.body.face(f).unwrap().surface(), Surface::Cylinder(_)))
            .collect();
        assert_eq!(round.len(), 1, "the large arc sweeps one side face");
        if let Surface::Cylinder(cyl) = made.body.face(*round[0]).unwrap().surface() {
            assert!((cyl.radius().mm() - 10.0).abs() < 1e-12);
        }
        let flat = walls
            .iter()
            .filter(|&&f| matches!(made.body.face(f).unwrap().surface(), Surface::Plane(_)))
            .count();
        assert_eq!(flat, 1);
        let spec = TessSpec::new(mm(0.001), doc.resolution()).unwrap();
        let m = tessellate(&made.body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let wall = scx_tess::face_index(*round[0]);
        for (t, f) in m.triangles.iter().zip(&m.face_of) {
            if *f == wall {
                for &i in t {
                    let p = m.positions[i as usize];
                    assert!((fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-7, "{p:?}");
                }
            }
        }
    }
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

/// The uv region inside the polygon `c`, counter-clockwise.
fn polygon(c: &[[f64; 2]], doc: Document) -> Bound {
    let segs = (0..c.len())
        .map(|i| line(c[i], c[(i + 1) % c.len()]))
        .collect();
    Bound::Region(Region::new(segs, vec![], doc.resolution()).unwrap())
}

/// `oblique_parameter_trims_stay_on_the_exact_surface_and_split_sewing_keeps_rim_history`:
/// the biquadratic net of `z = x^2 + y^2` over the unit square, trimmed to the diamond through
/// its sides' middles: every edge's points are on the paraboloid to 1e-10 and the sheet
/// meshes at 0.005. Then a 2 mm box's top replaced by four quarter sheets of the plane z = 2
/// (each a square in uv), sewn into a skin and the skin onto the open box, the box's rim
/// split at the sheets' corners: a solid of nine faces, Full-clean, volume 8 to 1e-8, the
/// box's five faces kept and the four sheets' on the plane. (SolidCraft refuses an empty list
/// and a NaN tolerance; scx's stitch takes the document's tolerance and sews an empty list to
/// an empty body.)
#[test]
fn oblique_parameter_trims_stay_on_the_exact_surface_and_split_sewing_keeps_rim_history() {
    let doc = Document::default();
    let k = |p: usize, k: Vec<f64>| KnotVector::new(p, k).unwrap();
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let z = f64::from(u8::from(i == 2)) + f64::from(u8::from(j == 2));
            points.push([f64::from(i) / 2.0, f64::from(j) / 2.0, z]);
        }
    }
    let quadratic = || k(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let bowl = NurbsSurface::new(
        quadratic(),
        quadratic(),
        Net::new(3, 3, points).unwrap(),
        None,
    )
    .unwrap();
    let diamond = polygon(&[[0.5, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]], doc);
    let trimmed = nurbs_sheet(bowl, Some(&diamond), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    assert_eq!(clean(&trimmed, doc), Class::Sheet);
    for e in trimmed.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a trim edge has a curve");
        };
        let uses: Vec<_> = e.uses().collect();
        let UseGeom::Pcurve { interval, .. } = uses[0].geom() else {
            panic!("a trim edge has a pcurve");
        };
        for t in [0.0, 0.13, 0.57, 0.91, 1.0] {
            let p = curve.point(interval.min() + t * interval.length());
            assert!((p.z - p.x * p.x - p.y * p.y).abs() < 1e-10, "{p:?}");
        }
    }
    let spec = TessSpec::new(mm(0.005), doc.resolution()).unwrap();
    let mesh = tessellate(&trimmed, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(!mesh.triangles.is_empty());

    let made = block(&Frame::WORLD, [mm(2.0); 3], &doc).unwrap();
    let open = made.body.without_faces(&[made.faces.top], &doc).unwrap();
    let linear = || k(1, vec![0.0, 0.0, 1.0, 1.0]);
    let lid = NurbsSurface::new(
        linear(),
        linear(),
        Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 2.0],
                [0.0, 2.0, 2.0],
                [2.0, 0.0, 2.0],
                [2.0, 2.0, 2.0],
            ],
        )
        .unwrap(),
        None,
    )
    .unwrap();
    let sheets: Vec<Brep> = [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)]
        .into_iter()
        .map(|(u, v)| {
            let square = polygon(
                &[[u, v], [u + 0.5, v], [u + 0.5, v + 0.5], [u, v + 0.5]],
                doc,
            );
            nurbs_sheet(lid.clone(), Some(&square), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        })
        .collect();
    let refs: Vec<&Brep> = sheets.iter().collect();
    let skin = stitch(&refs, Want::Sheets, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    let sewn = stitch(&[&open, &skin], Want::Solid, &mut PlainCx::new().cx(&doc)).unwrap();
    let result = &sewn.done.body;
    assert_eq!(clean(result, doc), Class::Solid);
    assert_eq!(result.faces().count(), 9);
    let v = scx_mass::volume(
        result,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 8.0).abs() < 1e-8, "{v}");
    // The box's faces keep their ids (sheet 0 is the body edited) and surfaces; the rest lie
    // on z = 2.
    for f in open.faces() {
        assert_eq!(result.face(f.id()).unwrap().surface(), f.surface());
    }
    let lids = result
        .faces()
        .filter(|f| open.faces().all(|g| g.id() != f.id()))
        .filter(|f| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
                .all(|p| (p.z - 2.0).abs() < 1e-9)
        })
        .count();
    assert_eq!(lids, 4);
}
