// Written for solidcorex. Apache-2.0.
//! PF2675: a fusion seam's cap along a half circle of radius 1.55 (SolidCraft's
//! `weld_fusion` test `a_fusion_seam_site_takes_the_arcs_the_weld_builds`). The cap's
//! cross-section is a dome: the chord `2 r = 3` wide and an arc `h = 0.24` high. At each end of
//! the path the half dome turns a whole turn about the weld's normal (a sphere's cap); along the
//! path the whole dome turns a half turn about the path's centre. The arc's circle (radius
//! 4.8075) crosses that axis, so the swept wall is a spindle torus's outer arc (an ellipse
//! revolution, NURBS). The three bodies are joined one after another, as SolidCraft's
//! `fusion_weld` joins them (the spots, then the half turn).
//!
//! Each spot's rim circle (at the face, radius 1.5) is tangent to the wall at the two corners
//! of its extent on the spot's side, the wall's rims there being circles of radius 0.05 and
//! 3.05 about the path's centre, and at its own start. The pin's coincidence check, sampling
//! the circle at its middle and ends, read it as lying on the wall; its stretches are none.
//! scx refused the join "NURBS geometry is not intersected yet (edge on surface)"; it now
//! searches such a curve as any other (`nurbs_hits::searched`).
//!
//! Truth: each spot's half on the path's side lies inside the half turn (a point of it at
//! `rho` from the spot's axis is at most `rho` from the path's circle, and the spot does not
//! reach the path's centre), so the union is the half turn and one spot's volume.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{Turn, revolve_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Contact, CurveSurfaceHit, Surface};

/// The cap's half width and height, and the face it stands on.
const R: f64 = 1.5;
const H: f64 = 0.24;
const FACE: f64 = -1.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The dome's circle: its radius and its centre's height above the face.
fn circle() -> (f64, f64) {
    let rho = (R * R + H * H) / (2.0 * H);
    (rho, FACE - H + rho)
}

/// The dome across `[s - R, s + R]` in a frame's `(x, y)`, `y` the weld's normal.
fn whole(s: f64) -> Vec<Segment> {
    let (_, cy) = circle();
    vec![
        Segment::line(p(s - R, FACE), p(s + R, FACE)),
        Segment::Arc {
            centre: p(s, cy),
            start: p(s + R, FACE),
            end: p(s - R, FACE),
            sense: Sense::Reversed,
        },
    ]
}

/// The dome's half from the axis out.
fn half() -> Vec<Segment> {
    let (rho, cy) = circle();
    vec![
        Segment::line(p(0.0, FACE), p(R, FACE)),
        Segment::Arc {
            centre: p(0.0, cy),
            start: p(R, FACE),
            end: p(0.0, cy - rho),
            sense: Sense::Reversed,
        },
        Segment::line(p(0.0, cy - rho), p(0.0, FACE)),
    ]
}

fn revolved(segs: Vec<Segment>, frame: &Frame, turn: Turn) -> Brep {
    let d = Document::default();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    revolve_joined(&r, &[], frame, turn, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// The frame at `o` whose y is the weld's normal (+z) and whose x is `x`.
fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    let x = Vec3::new(x[0], x[1], x[2]);
    let y = Vec3::new(0.0, 0.0, 1.0);
    Frame::new(Point3::new(o[0], o[1], o[2]), x.cross(y), x).unwrap()
}

/// The spot at a path end `(x, 0, 0)`.
fn spot(x: f64) -> Brep {
    revolved(half(), &frame([x, 0.0, 0.0], [1.0, 0.0, 0.0]), Turn::Full)
}

/// The dome along the half circle of radius `a` about the origin.
fn along(a: f64) -> Brep {
    revolved(
        whole(a),
        &frame([0.0; 3], [-1.0, 0.0, 0.0]),
        Turn::Partial { from: 0.0, to: PI },
    )
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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

fn union(a: &Brep, b: &Brep) -> Result<Brep, String> {
    let d = Document::default();
    let r = boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&d))
        .map_err(|e| format!("{e}"))?
        .body;
    let report = scx_check::check(&r, &mut PlainCx::new().cx(&d), scx_check::Scope::Full).unwrap();
    if !report.list.is_empty() {
        return Err(format!("{:?}", report.list));
    }
    Ok(r)
}

/// The spot's rim against the half turn's wall meets it at the circle's start (on the wall's
/// inner rim) and its middle (on the outer rim), each a touch, and nowhere else.
#[test]
fn a_spots_rim_touches_the_half_turns_wall_at_two_corners() {
    let a = 1.55;
    let (s0, sw) = (spot(-a), along(a));
    // the rim, of radius R at the face (the spot's other circle is its seam, on the dome)
    let rim = s0
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval }
                if matches!(curve, scx_curve::Curve::Circle(c) if c.radius().mm() == R) =>
            {
                Some((curve.clone(), *interval))
            }
            _ => None,
        })
        .unwrap();
    // the wall, procedural, read through its net as the Boolean reads it
    let wall = sw
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap();
    let uv = wall.uv_box().unwrap();
    let zone = Document::default().resolution().zone().mm();
    let (net, gap) = scx_surface::read_as(
        wall.surface(),
        &uv,
        zone,
        scx_num::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(matches!(*net, Surface::Nurbs(_)));
    let (hits, ranged) = scx_surface::intersect_curve_ranged(
        &rim.0,
        &rim.1,
        &net,
        &uv,
        Resolution::new(Length::from_mm(zone + gap)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!ranged, "{hits:?}");
    let at: Vec<f64> = hits
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                point,
                contact: Contact::Tangent,
                ..
            } => point.x,
            _ => panic!("{hits:?}"),
        })
        .collect();
    assert!(
        at.len() == 2
            && at.iter().any(|x| (x + 0.05).abs() < 1e-6)
            && at.iter().any(|x| (x + 3.05).abs() < 1e-6),
        "{hits:?}"
    );
}

/// The cap of a fusion seam along a half circle of 1.55 builds Full-clean, the half turn and
/// one spot in volume.
#[test]
fn a_fusion_caps_spots_join_its_half_turn_along_an_arc_of_1_55() {
    let a = 1.55;
    let (s0, s1, sw) = (spot(-a), spot(a), along(a));
    let ends = union(&s0, &s1).unwrap();
    let all = union(&ends, &sw).unwrap();
    // a sphere's cap 2 R across and H high; the half turn by Pappus, the segment's centroid on
    // the path's circle
    let cap = PI * H * (3.0 * R * R + H * H) / 6.0;
    let (rho, _) = circle();
    let segment = rho * rho * scx_num::fmath::acos((rho - H) / rho)
        - (rho - H) * (2.0 * rho * H - H * H).sqrt();
    let half_turn = segment * PI * a;
    for (b, v) in [(&s0, cap), (&sw, half_turn)] {
        assert!((volume(b) - v).abs() < 1e-9 * v, "{} {v}", volume(b));
    }
    let want = half_turn + cap;
    let got = volume(&all);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
    let one = union(&s0, &sw).unwrap();
    let want = half_turn + 0.5 * cap;
    let got = volume(&one);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
}

/// The zone of the same seam (tapered, half into the second sheet: 1.5 wide at the face, 0.525
/// at its bottom 0.75 past the faying face): cones and planes, joined as the cap is.
#[test]
fn a_fusion_zones_spots_join_its_half_turn_along_an_arc_of_1_55() {
    let a = 1.55;
    let (top, bottom, deep) = (1.5, 0.525, 0.75);
    let trapezoid = |s: f64| {
        let q = [
            p(s - top, FACE),
            p(s + top, FACE),
            p(s + bottom, deep),
            p(s - bottom, deep),
        ];
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let half = vec![
        Segment::line(p(0.0, FACE), p(top, FACE)),
        Segment::line(p(top, FACE), p(bottom, deep)),
        Segment::line(p(bottom, deep), p(0.0, deep)),
        Segment::line(p(0.0, deep), p(0.0, FACE)),
    ];
    let spot = |x: f64| {
        revolved(
            half.clone(),
            &frame([x, 0.0, 0.0], [1.0, 0.0, 0.0]),
            Turn::Full,
        )
    };
    let sw = revolved(
        trapezoid(a),
        &frame([0.0; 3], [-1.0, 0.0, 0.0]),
        Turn::Partial { from: 0.0, to: PI },
    );
    let l = deep - FACE;
    let cone = PI * l * (top * top + top * bottom + bottom * bottom) / 3.0;
    let half_turn = (top + bottom) * l * PI * a;
    let all = union(&union(&spot(-a), &spot(a)).unwrap(), &sw).unwrap();
    let got = volume(&all);
    let want = half_turn + cone;
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
}
