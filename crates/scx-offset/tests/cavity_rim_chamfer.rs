// Written for solidcorex. Apache-2.0.
//! PF2318: an equal chamfer on the cavity rim of a hollowed plate with a fitted spline
//! outline meshes at coarse chords. The chamfer strip is 0.28 wide while the rim edge's chords
//! sag over a millimetre near the outline's tight end, so every triangle on such a side folds
//! until the side is cut ([`scx_tess`] grid faces' side test).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, missing_docs)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_tess::{TessSpec, tessellate};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn plate() -> Brep {
    let p = [
        (500.0, 0.0),
        (379.0, 75.7),
        (0.0, 90.0),
        (-379.0, 75.7),
        (-500.0, 0.0),
        (-329.0, -65.7),
        (0.0, -110.0),
        (329.0, -65.7),
        (500.0, 0.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let segs: Vec<Segment> = fit_beziers(&p, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|b| Segment::cubic(b[0], b[1], b[2], b[3]))
        .collect();
    let joins = vec![(0..segs.len()).map(|i| i > 0).collect::<Vec<bool>>()];
    let doc = Document::default();
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| {
        scx_make::extrude_joined(
            &r,
            &joins,
            &f,
            Span::new(Length::from_mm(0.0), Length::from_mm(1.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn length(body: &Brep, e: EdgeId) -> f64 {
    let Some(edge) = body.edges().find(|x| x.id() == e) else {
        return 0.0;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return 0.0;
    };
    let at = |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / 20000.0);
    (1..=20000).map(|i| (at(i) - at(i - 1)).length()).sum()
}

fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=4000)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 4000.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

#[test]
fn a_cavity_rim_chamfer_meshes_at_coarse_chords() {
    let hollowed =
        with_cx(|cx| scx_offset::shell(&plate(), &[], Length::from_mm(-0.24), Join::Extend, cx))
            .unwrap()
            .body;
    let rim = edge_near(&hollowed, Point3::new(0.0, -110.0, 1.0));
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.2))),
        section: Section::Chord,
    };
    let out = with_cx(|cx| blend(&hollowed, &[ask], cx))
        .unwrap()
        .done
        .body;
    assert_eq!(out.faces().count(), hollowed.faces().count() + 1);
    // An equal 0.2 chamfer on a square rim takes a right triangle of area 0.02 along it; the
    // rim's least radius is tens of millimetres, so the bend changes that by well under 0.1%.
    let removed = vol(&hollowed) - vol(&out);
    let want = 0.02 * length(&hollowed, rim);
    assert!(
        (removed - want).abs() <= 1e-3 * want,
        "removed {removed}, a 0.02 section along the rim is {want}"
    );
    let doc = Document::default();
    for chord in [2.0, 0.5] {
        let spec = TessSpec::new(Length::from_mm(chord), doc.resolution()).unwrap();
        let mesh = tessellate(&out, &spec, &mut Budget::unlimited(), &Stop::new());
        assert!(mesh.is_ok(), "chord {chord}: {:?}", mesh.err());
    }
}
