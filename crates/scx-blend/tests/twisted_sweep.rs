// Written for solidcorex. Apache-2.0.
//! A round on a twisted sweep (row PF1739, a SolidCraft user's design): an r 30 circle with
//! 12 V-notches (90 degree V, R2 root), swept 15 mm up Z with a 30 degree twist, then an R2
//! round on all 24 helical rim edges, where a notch flank meets the outer cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::SQRT_2;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `p` turned by `k` notches (30 degrees each) about the origin.
fn turn(p: Point2, k: usize) -> Point2 {
    #[allow(clippy::cast_precision_loss)]
    let (s, c) = fmath::sin_cos((30.0 * k as f64).to_radians());
    Point2::new(c * p.x - s * p.y, s * p.x + c * p.y)
}

/// The notched r 30 circle: notch k on the ray at 90 + 30 k degrees, its flanks the lines
/// `y = 25 +- x` (turned), its root the r 2 arc about `(0, 25 + 2 sqrt 2)` tangent to both.
fn profile() -> Region {
    let doc = Document::default();
    let x_out = 0.5 * (-25.0 + (625.0_f64 + 550.0).sqrt());
    let out_r = Point2::new(x_out, 25.0 + x_out);
    let out_l = Point2::new(-x_out, 25.0 + x_out);
    let in_r = Point2::new(SQRT_2, 25.0 + SQRT_2);
    let in_l = Point2::new(-SQRT_2, 25.0 + SQRT_2);
    let root = Point2::new(0.0, 25.0 + 2.0 * SQRT_2);
    let o = Point2::new(0.0, 0.0);
    let mut segs = Vec::new();
    for k in 0..12 {
        segs.push(Segment::line(turn(out_r, k), turn(in_r, k)));
        segs.push(Segment::arc(
            turn(root, k),
            turn(in_r, k),
            turn(in_l, k),
            Sense::Reversed,
        ));
        segs.push(Segment::line(turn(in_l, k), turn(out_l, k)));
        segs.push(Segment::arc(
            o,
            turn(out_l, k),
            turn(out_r, (k + 1) % 12),
            Sense::Forward,
        ));
    }
    Region::new(segs, Vec::new(), doc.resolution()).unwrap()
}

/// The profile swept 15 mm up Z, turning `twist` degrees on the way.
fn part(twist: f64) -> Brep {
    let doc = Document::default();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::new(0.0, 0.0, 0.0),
            to: Point3::new(0.0, 0.0, 15.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: twist.to_radians(),
        ..Shape::PLAIN
    });
    sweep(
        &profile(),
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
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

fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4096).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                (curve.point(t) - at).length() < 1e-3
            })
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// The rim edges at mid-height: where each flank meets the cylinder, `count` of them.
fn rim(b: &Brep, twist: f64, count: usize) -> Vec<EdgeId> {
    let x_out = 0.5 * (-25.0 + (625.0_f64 + 550.0).sqrt());
    let half = (0.5 * twist).to_radians();
    let (s, c) = fmath::sin_cos(half);
    let mut out = Vec::new();
    for k in 0..12 {
        for x in [x_out, -x_out] {
            let p = turn(Point2::new(x, 25.0 + x_out), k);
            let q = Point3::new(c * p.x - s * p.y, s * p.x + c * p.y, 7.5);
            out.push(edge_at(b, q));
        }
    }
    out.truncate(count);
    out
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        blend_with(b, &asks, &BlendOptions::default(), cx)
            .map(|d| d.done.body)
            .map_err(|e| format!("{e}"))
    })
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// `got` within `rel` of `want`.
fn near(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{got} against {want}"
    );
}

/// The twisted part's volume (the pin's, 303f928276; scx's is within 1e-10 of it).
const WHOLE: f64 = 38_289.859_789_618;

/// What an R2 round takes from one twisted rim edge, the truth: the part, the edge and the
/// round are each carried to themselves by the sweep's screw motion, so the volume taken is
/// 15 mm times one horizontal slice's area, 0.3683077 mm^2 from the ball centres' helix (the
/// same reckoning gives the untwisted round's closed form to 6e-6). The pin takes 5.521097,
/// 6e-4 under it, its walls and round fitted through stations.
const TAKEN_R2: f64 = 5.524_616;

/// One R2 rim edge of the SolidCraft design (row PF1739; scx refused it at its first
/// station): it takes the truth's volume to 1e-4, and the body is the pin's to 1e-7.
#[test]
fn twisted_rim_edge_rounds() {
    let b = part(30.0);
    let done = round(&b, rim(&b, 30.0, 1), 2.0).unwrap();
    assert_eq!(done.faces().count(), 51);
    let v = vol(&done);
    near(WHOLE - v, TAKEN_R2, 1e-4);
    near(v, 38_284.338_693_086, 1e-7);
}

/// Every use on the R2 round of one twisted rim edge records a bound within its edge's reach
/// (SD132): the flank rails, traced within the net's `1.06e-4`, lie on their supports within
/// `1e-7`, and recorded the trace's bound, past the edge's `1e-5`, so the check searched each
/// flank through its net (about 20 s each). It now reads the recorded bound and passes.
#[test]
fn twisted_round_uses_within_their_edges() {
    let b = part(30.0);
    let done = round(&b, rim(&b, 30.0, 1), 2.0).unwrap();
    let zone = Document::default().resolution().zone().mm();
    let reach = |r: Option<&scx_num::cert::Recorded>| {
        r.map_or(zone, |r| r.acc.reveal_length().mm().max(zone))
    };
    for e in done.edges() {
        for u in e.uses() {
            assert!(
                reach(u.bound()) <= reach(e.accuracy()),
                "edge {:?} on face {:?}: use bound {:e} past the edge's {:e}",
                e.id(),
                u.face().id(),
                reach(u.bound()),
                reach(e.accuracy()),
            );
        }
    }
    assert!(solid(&done));
}

/// The left flank's rim edge, R0.5 (through the basis, the NURBS rim's partials let its foot
/// normal's length hold zero over the rail's box). A half turn about the notch's middle line
/// through the axis at mid-height carries the part to itself, the twist's sense kept, and
/// the left flank's edge to the right's, so the round takes what the right edge's does in the
/// pin, to the pin's fit.
#[test]
fn twisted_left_flank_rounds() {
    let b = part(30.0);
    let left = rim(&b, 30.0, 2)[1];
    near(
        vol(&round(&b, vec![left], 0.5).unwrap()),
        38_289.513_453_140,
        1e-8,
    );
}

/// The SolidCraft design whole: the R2 round on all 24 rim edges builds a solid with the
/// pin's face count, each edge taking the truth's volume to 1e-4.
#[test]
fn twisted_rim_rounds() {
    let b = part(30.0);
    let done = round(&b, rim(&b, 30.0, 24), 2.0).unwrap();
    assert_eq!(done.faces().count(), 74);
    let v = vol(&done);
    near((WHOLE - v) / 24.0, TAKEN_R2, 1e-4);
    near(v, 38_157.353_472_845, 3e-6);
    assert!(solid(&done));
}

/// The part untwisted (planar flanks, the rim an exact cylinder): the rounds are the pin's
/// to 1e-11, both exact there.
#[test]
fn untwisted_rim_rounds() {
    let b = part(0.0);
    let all = round(&b, rim(&b, 0.0, 24), 2.0).unwrap();
    assert!(solid(&all));
    near(vol(&all), 38_230.534_693_227, 1e-11);
    near(
        vol(&round(&b, rim(&b, 0.0, 1), 0.5).unwrap()),
        38_289.714_313_529,
        1e-11,
    );
}
