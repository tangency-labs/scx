// Written for solidcorex. Apache-2.0.
//! Row `PF5771` (user `case_33` H via peer, 12-19): a disc r 12.5 notched by six hexagons,
//! swept 20 up with a 60 degree twist, cut to the sphere r 14 about (0, 0, 10), the six notch
//! bottoms rounded r1, then the top cap's notch outline rounded r1.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn rot(p: (f64, f64), deg: f64) -> Point2 {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    Point2::new(p.0 * c - p.1 * s, p.0 * s + p.1 * c)
}

/// The disc r 12.5 less six hexagons (circumradius 6, centres r 15 at 90 + 60k degrees, a
/// vertex at r 9 towards the axis), swept from z 0 to 20 with `twist` degrees.
fn swept(twist: f64, doc: Document) -> Brep {
    let s3 = 3.0_f64.sqrt();
    // where the hexagon's lower sides cross the circle: x^2 + (9 + x / sqrt 3)^2 = 12.5^2
    let (a, b, c) = (1.0 + 1.0 / 3.0, 18.0 / s3, 81.0 - 156.25);
    let x = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
    let y = 9.0 + x / s3;
    let mut segs = Vec::new();
    for k in 0..6 {
        let d = 60.0 * f64::from(k);
        let (p, q, n) = (rot((x, y), d), rot((-x, y), d), rot((x, y), d + 60.0));
        segs.push(Segment::line(p, rot((0.0, 9.0), d)));
        segs.push(Segment::line(rot((0.0, 9.0), d), q));
        segs.push(Segment::arc(Point2::new(0.0, 0.0), q, n, Sense::Forward));
    }
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 20.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: twist.to_radians(),
        ..Shape::PLAIN
    });
    sweep(
        &region,
        &Frame::WORLD,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// [`swept`] cut to the sphere r 14 about (0, 0, 10).
fn capped(twist: f64) -> Brep {
    let doc = Document::default();
    let body = swept(twist, doc);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, Length::from_mm(14.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    boolean(
        &body,
        &ball,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=400 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 400.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 0.5, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(b: &Brep, picks: &[Point3], r: f64) -> Result<Blended, InsertError> {
    round_edges(b, picks.iter().map(|&q| edge_near(b, q)).collect(), r)
}

/// The edge at `q` and the edges at z 20 sharing a vertex with it.
fn cap_chain(b: &Brep, q: Point3) -> Vec<EdgeId> {
    let e = edge_near(b, q);
    let ends = |e: EdgeId| {
        let edge = b.edge(e).unwrap();
        [edge.start().id(), edge.end().id()]
    };
    let at_top = |e: EdgeId| {
        let edge = b.edge(e).unwrap();
        (edge.start().point().z - 20.0).abs() < 1e-6 && (edge.end().point().z - 20.0).abs() < 1e-6
    };
    let mut out = vec![e];
    for f in b.edges().map(scx_brep::Edge::id) {
        if f != e && at_top(f) && ends(f).iter().any(|v| ends(e).contains(v)) {
            out.push(f);
        }
    }
    out
}

fn round_edges(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let asks = vec![BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

fn sound_volume(b: &Brep) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The six notch bottoms at mid height: r 9 at 120 + 60k degrees (the 60 degree twist turns
/// them 30 degrees by z 10).
fn bottoms() -> Vec<Point3> {
    (0..6)
        .map(|k| {
            let a = (120.0 + 60.0 * f64::from(k)).to_radians();
            let (s, c) = fmath::sin_cos(a);
            Point3::new(9.0 * c, 9.0 * s, 10.0)
        })
        .collect()
}

const CAP_PICK: Point3 = Point3::new(-7.964_033_716_436_996, -4.598_062_345_363_274, 20.0);

/// The pin's vertices where the cap round's face splits, the wall round's rail rolling over the
/// smooth seam onto the bottom round (its run's ends at rho 9.380431).
const V2: Point3 = Point3::new(-8.67259, -3.57472, 18.73638);
const V3: Point3 = Point3::new(-7.98963, -4.91511, 19.26362);

fn has_vertex(b: &Brep, q: Point3, reach: f64) -> bool {
    b.vertices().any(|v| (v.point() - q).length() < reach)
}

/// Row `PF5771`: the cap's notch outline (the round over the notch bottom's round and the two
/// wall edges beside it) rounded r1. The rails on the walls reach the smooth seam onto the
/// bottom round partway and roll over onto it, as the pin's `ProcessRollOver` does: 41 faces,
/// the cap round split at the pin's two vertices. Pin V 7486.767610; scx's is 4.7e-4 less
/// (6e-8 of it), held to 1e-3.
#[test]
fn twisted_notch_cap_rolls_over_onto_the_round() {
    let b = capped(60.0);
    let b = round(&b, &bottoms(), 1.0).unwrap().done.body;
    let g = round_edges(&b, cap_chain(&b, CAP_PICK), 1.0)
        .unwrap()
        .done
        .body;
    assert_eq!(g.faces().count(), 41);
    let v = sound_volume(&g);
    assert!((v - 7_486.767_610).abs() < 1e-3, "V {v}");
    for q in [V2, V3] {
        assert!(has_vertex(&g, q, 1e-4), "no vertex at {q:?}");
    }
}

/// Row `PF5771`: the same chain without the sphere cap (the notch's top a plane): the pin's 29
/// faces and V 7744.664129; scx's is 4.7e-4 less, as on the capped body (the chain's own round,
/// not the cap), held to 1e-3.
#[test]
fn twisted_notch_cap_chain_without_the_sphere() {
    let doc = Document::default();
    let b = swept(60.0, doc);
    let b = round(&b, &bottoms(), 1.0).unwrap().done.body;
    let g = round_edges(&b, cap_chain(&b, CAP_PICK), 1.0)
        .unwrap()
        .done
        .body;
    assert_eq!(g.faces().count(), 29);
    let v = sound_volume(&g);
    assert!((v - 7_744.664_129).abs() < 1e-3, "V {v}");
}
