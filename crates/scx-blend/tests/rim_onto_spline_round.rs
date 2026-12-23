// Written for solidcorex. Apache-2.0.
//! Row `PF2730`: a hole's rim rounded where the hole cuts into an earlier round along a spline
//! edge. That round is kept as its definition (a procedural blend surface), and the rim's
//! piece that rolls onto it (the roll-on march) read that face. Its enclosure over a box
//! joins the round's net's pieces evaluated in intervals past the section's ends and across
//! its knot lines, many times the net's own variation, so the march's box test took ever
//! smaller steps and stalled (SolidCraft's sliver rim, T-4812, stalled so at t = 24.66 on its
//! edge 51). The piece now reads the net, whose points are the round's exactly at the same
//! `uv`, as the trace's own rolled supports do, and is the pin's sampled trace as theirs is
//! (`Owed::TraceOnRound`, row `PF80`). Here a block's front edge, a cubic, is rounded 10; a
//! hole of radius 2 cuts the top and that round, and its rim's three edges are rounded 2:
//! the piece rolling onto the r 10 round marches through, and the part checks as a solid
//! with the rim's rounds taking a little material off. Nearer the round's tangent line (the
//! second test) the top's rail crosses onto the round just before the rim's join there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The hole's radius; its axis is at `x = 30` and a given `y`, where it cuts the top beyond
/// the r 10 round (which ends near `y = 10`) and the round itself.
const HOLE_R: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge nearest `at`, by points along each edge.
fn edge_near(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=200)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 200.0;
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

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let doc = Document::default();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(b, &asks, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{e}: {e:?}"))
        .done
        .body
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

/// The block `[0, 60] x [0, 40] x [0, 20]`, its front a cubic waving `wave` either side of
/// `y = 0`, its top front edge rounded 10, less the hole at `y = hole_y`: the part and the
/// hole's rim edges above its floor.
fn holed(hole_y: f64, wave: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let p = Point2::new;
    let outline = vec![
        Segment::cubic(p(0.0, 0.0), p(20.0, -wave), p(40.0, wave), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), p(60.0, 40.0)),
        Segment::line(p(60.0, 40.0), p(0.0, 40.0)),
        Segment::line(p(0.0, 40.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::extrude(
        &region,
        &frame,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let front = edge_near(&block, Point3::new(30.0, 0.0, 20.0));
    let rounded = round(&block, vec![front], 10.0);
    let axis = Frame::new(Point3::new(30.0, hole_y, -1.0), Vec3::Z, Vec3::X).unwrap();
    let tool = scx_make::cylinder(&axis, mm(HOLE_R), mm(22.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let cut = boolean(
        &rounded,
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the rim: the edges on the hole's wall that are not its seam's ruling, above its floor
    let rim = cut
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let at = |s: f64| curve.point(interval.min() + interval.length() * s);
            let on_wall = (0..=20).all(|i| {
                let q = at(f64::from(i) / 20.0);
                let d = fmath::hypot(q.x - 30.0, q.y - hole_y);
                (d - HOLE_R).abs() < 1e-3 && q.z > 1.0
            });
            let (a, b) = (at(0.0), at(1.0));
            let ruling = (a.x - b.x).abs() < 1e-9 && (a.y - b.y).abs() < 1e-9;
            (on_wall && !ruling).then_some(e.id())
        })
        .collect();
    (cut, rim)
}

/// The rim rounded 2 is one solid, the rim's rounds adding two faces, one along the top and one
/// along the r 10 round (the rim's third edge is the top's, parted at the hole's seam: row
/// `PF7072`), and taking
/// off between nothing and twice the section `r² (1 - π/4)` along the hole's circumference.
fn rounds_into_one_solid(hole_y: f64, wave: f64) {
    let (cut, rim) = holed(hole_y, wave);
    assert_eq!(rim.len(), 3, "{rim:?}");
    let rounded = round(&cut, rim, 2.0);
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(&rounded, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&rounded, &mut plain.cx(&doc), Contacts::Refused).unwrap();
    assert_eq!(rounded.faces().count(), cut.faces().count() + 2);
    let taken = vol(&cut) - vol(&rounded);
    let section = 4.0 * (1.0 - core::f64::consts::FRAC_PI_4);
    let most = 2.0 * core::f64::consts::TAU * HOLE_R * section;
    assert!(taken > 0.0 && taken < most, "{taken} of at most {most}");
}

/// The piece rolling onto the r 10 round marches through: on the procedural face it stalled
/// (`RollOn { Stalled }`).
#[test]
fn a_hole_rim_rolls_onto_an_earlier_spline_round() {
    rounds_into_one_solid(11.0, 5.0);
}

/// Row `PF2730`, its second cause: nearer the round's tangent line, the rail on the top
/// crosses that smooth seam onto the round a little before the rim's join there. The
/// crossing's Newton step from a foot already on the round (the seam's double root) ran far
/// along the rail, and was read as no crossing near, so the rail was not rolled on and the
/// join's rib met no rail end (`InsertError::Rib`). Newton's last point is now kept there,
/// so the crossing is read across the seam's fence as at the rim's other end.
#[test]
fn a_hole_rim_crosses_onto_the_round_just_before_its_join() {
    rounds_into_one_solid(10.5, 3.0);
}
