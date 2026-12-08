// Written for solidcorex. Apache-2.0.
//! Blend faces on one surface across an edge are one face (row `PF2302`, the pin's
//! `boolean_post_process` at the fillet's finish). A 20 mm cube whose side `x = 20` is drawn
//! as two faces (a corner at `(20, 10)` on that straight side) has its top edge along
//! `x = 20` in two edges in line. Chamfered together, the two halves' chamfers lie on one
//! plane: the pin leaves them one face, as for the plain cube, and so does scx now. The
//! volumes are the closed forms of the pin's `blend_chamfer_corner.rs` (#28058): each chamfer
//! of distance `d` a prism `d^2 / 2` along its edge, less `d^3 / 3` where two meet at a
//! corner and with `d^3 / 4` back where three do.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The prism 20 high on the polygon `pts`, one side face per side (collinear sides kept).
fn prism(pts: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &doc,
    )
    .unwrap()
    .body
}

/// The cube with its side `x = 20` drawn as two faces.
const SPLIT: [[f64; 2]; 5] = [
    [0.0, 0.0],
    [20.0, 0.0],
    [20.0, 10.0],
    [20.0, 20.0],
    [0.0, 20.0],
];

/// The edge passing nearest `q` (a point on it, not only its middle: an earlier chamfer
/// shortens an edge), read at 65 points along each edge: the points named here lie on their
/// edge and more than a millimetre from any other.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for k in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 64.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 0.5, "no edge at {q:?}");
    best.1.unwrap()
}

/// `body` chamfered at 2 one call per group of edges (each named by a point on it), each
/// result checked a Solid with nothing found at `Scope::Full`.
fn chamfered(body: &Brep, groups: &[&[Point3]]) -> Brep {
    blended(
        body,
        groups,
        &Size::Chamfer(Chamfer::Equal(Length::from_mm(2.0))),
        Section::Chord,
    )
}

/// `body` blended with `size` and `section` one call per group of edges, as [`chamfered`].
fn blended(body: &Brep, groups: &[&[Point3]], size: &Size, section: Section) -> Brep {
    let doc = Document::default();
    let mut b = body.clone();
    for g in groups {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: g.iter().map(|&q| edge_at(&b, q)).collect(),
            size: size.clone(),
            section,
        };
        b = blend(&b, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{groups:?}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{groups:?}: {report:?}");
        assert!(report.is_clean(), "{groups:?}: {report:?}");
    }
    b
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs(), "{a} != {b}");
}

/// What chamfers of distance `d` on the cube's edges take: `length` of edge chamfered,
/// `pairs` corners where two meet, `triples` where three do.
fn chamfers_take(d: f64, length: f64, pairs: f64, triples: f64) -> f64 {
    d * d * length / 2.0 - pairs * d * d * d / 3.0 + triples * d * d * d / 4.0
}

const TOPS: [[f64; 3]; 5] = [
    [10.0, 0.0, 20.0],
    [20.0, 5.0, 20.0],
    [20.0, 15.0, 20.0],
    [10.0, 20.0, 20.0],
    [0.0, 10.0, 20.0],
];

fn tops() -> Vec<Point3> {
    TOPS.iter().map(|q| p(q[0], q[1], q[2])).collect()
}

/// How many of `b`'s faces lie on the right top chamfer's plane, `x + z = 38`.
fn right_chamfers(b: &Brep) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(s) => {
                let n = s.frame().z().as_vec();
                let o = s.frame().origin();
                (n.x.abs() - n.z.abs()).abs() < 1e-9
                    && n.y.abs() < 1e-9
                    && n.x * n.z > 0.0
                    && (o.x + o.z - 38.0).abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

/// The four top edges, the side `x = 20` in two: the two halves' chamfers are one face. The
/// cube's seven faces and four chamfers, eleven, as the pin builds the same top on the plain
/// cube (with its six faces, ten); four prisms of length 20 meeting in pairs at the four top
/// corners. The top rail along `x = 18` is one edge: the vertex between the two halves' rails
/// went with the edge between their chamfers.
#[test]
fn in_line_halves_chamfer_as_one_face() {
    let body = prism(&SPLIT);
    assert_eq!(body.faces().count(), 7);
    let t = tops();
    let b = chamfered(&body, &[&t]);
    close(vol(&b), 8000.0 - chamfers_take(2.0, 80.0, 4.0, 0.0));
    assert_eq!(b.faces().count(), 11);
    assert_eq!(right_chamfers(&b), 1);
    let rails_on_top = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, z) = (curve.point(interval.min()), curve.point(interval.max()));
                (a.x - 18.0).abs() < 1e-9
                    && (z.x - 18.0).abs() < 1e-9
                    && (a.z - 20.0).abs() < 1e-9
                    && (z.z - 20.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .count();
    assert_eq!(rails_on_top, 1);
}

/// The pin's `a_meeting_top_edge_that_runs_straight_on_stays_in_its_chain` (#28058) in the
/// orders that need no crossing passes: the top edges first, then the upright edge at
/// `(20, 0)`, and all six at once. The solid is the repro's, `7814`, with the cube's eleven
/// faces and the side's extra one: twelve (thirteen before, the halves' chamfers apart).
#[test]
fn a_meeting_top_edge_s_halves_keep_one_chamfer_face() {
    let body = prism(&SPLIT);
    let t = tops();
    let up = [p(20.0, 0.0, 10.0)];
    let all: Vec<Point3> = up.iter().chain(&t).copied().collect();
    for groups in [&[&t[..], &up[..]][..], &[&all[..]]] {
        let b = chamfered(&body, groups);
        close(vol(&b), 7814.0);
        assert_eq!(b.faces().count(), 12, "{groups:?}");
        assert_eq!(right_chamfers(&b), 1, "{groups:?}");
    }
}

/// Where the side is not one plane (its corner at `(20.001, 10)`, a kink of 1e-4 rad), the two
/// top edges are not in line and their chamfers lie on two planes: they stay two faces, as the
/// one-surface test reads the records to their own rounding, not within the zone.
#[test]
fn halves_a_kink_apart_keep_two_chamfer_faces() {
    let mut pts = SPLIT;
    pts[2] = [20.001, 10.0];
    let body = prism(&pts);
    let t: Vec<Point3> = [
        [10.0, 0.0, 20.0],
        [20.0005, 5.0, 20.0],
        [20.0005, 15.0, 20.0],
        [10.0, 20.0, 20.0],
        [0.0, 10.0, 20.0],
    ]
    .iter()
    .map(|q| p(q[0], q[1], q[2]))
    .collect();
    let b = chamfered(&body, &[&t]);
    assert_eq!(b.faces().count(), 12);
}

/// The boss of #4174 (row `PF2332`): a block 40 x 30 x 5 (`y >= 0`) with a cylinder of
/// r 10.5, 30 high, standing on its top, the cylinder's axis on the block's front top edge, so
/// half of it overhangs the front face `y = 0`. The concave half circle where the cylinder
/// stands on the block is rounded r 2 and runs out at the front face at each end; the round's
/// end section there lies on the front face's plane. The pin's clean-up takes the pass's caps
/// too, so the front face takes both ends in (the pin's 11 faces in the recorded case, with the
/// foot in two edges: one round face per foot edge). Its volume is the block, the
/// cylinder and, by Pappus over half a turn, the round's corner region `(1 - pi/4) r^2` at
/// `10.5 + c`, `c = r - (r / 6) / (1 - pi/4)` its centroid's distance from the wall.
#[test]
fn a_round_s_end_caps_on_the_face_it_runs_out_at_are_that_face() {
    let doc = Document::default();
    let block = made::block(
        &Frame::new(
            p(-20.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [
            Length::from_mm(40.0),
            Length::from_mm(30.0),
            Length::from_mm(5.0),
        ],
        &doc,
    )
    .unwrap()
    .body;
    let boss = made::cylinder(
        &Frame::new(
            p(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(10.5),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    let body = {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&block, &boss, BooleanOp::Union, &mut cx)
            .unwrap()
            .body
    };
    let foot: Vec<Point3> = [45.0_f64, 90.0, 135.0]
        .iter()
        .map(|a| {
            let t = a.to_radians();
            let (s, c) = scx_num::fmath::sin_cos(t);
            p(10.5 * c, 10.5 * s, 5.0)
        })
        .collect();
    let mut edges: Vec<EdgeId> = foot.iter().map(|&q| edge_at(&body, q)).collect();
    edges.sort();
    edges.dedup();
    let foot: Vec<Point3> = edges
        .iter()
        .map(|&e| match body.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => unreachable!(),
        })
        .collect();
    let b = blended(
        &body,
        &[&foot],
        &Size::Radius(Length::from_mm(2.0)),
        Section::Circle,
    );
    let (r, a) = (2.0, 1.0 - core::f64::consts::FRAC_PI_4);
    let c = r - (r / 6.0) / a;
    let round = core::f64::consts::PI * (10.5 + c) * a * r * r;
    let want = 6000.0 + core::f64::consts::PI * 10.5 * 10.5 * 30.0 + round;
    assert!(
        (vol(&b) - want).abs() <= 1e-9 * want,
        "{} != {want}",
        vol(&b)
    );
    let fronts = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(s) => {
                let n = s.frame().z().as_vec();
                n.y.abs() > 1.0 - 1e-12 && s.frame().origin().y.abs() < 1e-9
            }
            _ => false,
        })
        .count();
    assert_eq!(fronts, 1);
    assert_eq!(b.faces().count(), 9 + edges.len());
}
