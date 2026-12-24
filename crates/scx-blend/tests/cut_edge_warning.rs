// Written for solidcorex. Apache-2.0.
//! The warning that a blend took a stretch out of an edge nobody picked (row `PF6853`, ruling
//! D109), on the smallest solid that shows it: a block `[0, 50] x [0, 50] x [0, 10]` with a
//! through hole r 5 whose axis stands 6 from its side `x = 0`, the hole's top rim blended. The
//! blend's foot on the top is the circle of radius 5 plus its size about the hole's axis, so it
//! passes the top's edge at `x = 0` from a size of 1 up, and stops that edge at
//! `y = 25 -+ sqrt((5 + size)^2 - 36)`, for a chamfer and a round alike.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_step, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, Entity};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t))),
            EdgeShape::Collapsed => false,
        })
        .map(Edge::id)
        .collect()
}

/// `b` less the hole r 5 about `(x, y)`, and the hole's top rim at `z = 10`.
fn holed(b: &Brep, x: f64, y: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let hole = cylinder(
        &up(x, y, -1.0),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let out = boolean(b, &hole, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let rim = edges(&out, |p| {
        (((p.x - x) * (p.x - x) + (p.y - y) * (p.y - y)).sqrt() - 5.0).abs() < 1e-7
            && (p.z - 10.0).abs() < 1e-9
    });
    (out, rim)
}

fn plate() -> Brep {
    let doc = Document::default();
    block(
        &up(0.0, 0.0, 0.0),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn ask(rim: &[EdgeId], chamfer: bool, size: f64) -> BlendAsk {
    BlendAsk {
        edges: rim.to_vec(),
        size: if chamfer {
            Size::Chamfer(Chamfer::Equal(mm(size)))
        } else {
            Size::Radius(mm(size))
        },
        section: if chamfer {
            Section::Chord
        } else {
            Section::Circle
        },
    }
}

/// The blend, Full clean, and its warnings of a cut edge: the edge, the piece named and the
/// places.
#[allow(clippy::type_complexity)]
fn cut_by(
    b: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
) -> (Brep, Vec<(EdgeId, Entity, [[f64; 3]; 2])>) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(b, asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done;
    let told = done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::BlendCutEdge { edge, at } => {
                Some((edge, w.entity, at.map(|p| p.map(Mm::mm))))
            }
            _ => None,
        })
        .collect();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{:?}", report.list);
    (done.body, told)
}

/// A blend inside the top says nothing; one past its edge says where the edge stops, on two
/// vertices of the result, the first on the edge named.
#[test]
fn a_rim_blend_past_the_tops_edge_names_the_stretch_it_took() {
    let (b, rim) = holed(&plate(), 6.0, 25.0);
    let side = edges(&b, |p| p.x.abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9)[0];
    for chamfer in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (_, none) = cut_by(&b, &[ask(&rim, chamfer, 0.9)], proofs);
            assert!(none.is_empty(), "{chamfer} {none:?}");
            let (made, told) = cut_by(&b, &[ask(&rim, chamfer, 2.0)], proofs);
            assert_eq!(told.len(), 1, "{chamfer} {told:?}");
            let (edge, piece, at) = told[0];
            assert_eq!(edge, side);
            let half = 13.0_f64.sqrt();
            let mut y = at.map(|p| p[1]);
            y.sort_by(f64::total_cmp);
            assert!((y[0] - (25.0 - half)).abs() < 1e-5, "{chamfer} {at:?}");
            assert!((y[1] - (25.0 + half)).abs() < 1e-5, "{chamfer} {at:?}");
            assert!(
                at.iter()
                    .all(|p| p[0].abs() < 1e-5 && (p[2] - 10.0).abs() < 1e-5),
                "{chamfer} {at:?}"
            );
            let on = |p: [f64; 3]| {
                made.vertices().find(|v| {
                    let q = v.point();
                    [q.x, q.y, q.z] == p
                })
            };
            let (first, _) = (on(at[0]).unwrap(), on(at[1]).unwrap());
            let Entity::Edge(piece) = piece else {
                panic!("{piece:?}");
            };
            assert!(made.edge(piece).unwrap().ends().contains(&first.id()));
        }
    }
}

/// At a size of 1 the blend's foot touches the top's edge at one point, and a size 1e-9 more passes
/// it by that: whether or not the built edge is parted there, nothing is missing, and nothing
/// is said.
#[test]
fn a_rim_blend_that_touches_the_tops_edge_is_not_named() {
    let (b, rim) = holed(&plate(), 6.0, 25.0);
    for chamfer in [true, false] {
        for size in [1.0, 1.0 + 1e-9] {
            let (made, told) = cut_by(&b, &[ask(&rim, chamfer, size)], Proofs::Sample);
            let n = edges(&made, |p| p.x.abs() < 1e-7 && (p.z - 10.0).abs() < 1e-7).len();
            assert!(told.is_empty(), "{chamfer} {size} in {n} {told:?}");
        }
    }
}

/// The read for cut edges never refuses a blend: at every budget at which the blend without it
/// builds, the blend with it is given, the same body, and says that an edge was cut or that the
/// cuts were not read, never nothing. (A budget that ends in the read: `cut_edges`' own tests.)
#[test]
fn a_budget_the_blend_builds_in_is_enough_with_the_read() {
    let (b, rim) = holed(&plate(), 6.0, 25.0);
    let asks = [ask(&rim, true, 2.0)];
    let (doc, stop, opts) = (Document::default(), Stop::new(), BlendOptions::default());
    let mut built = 0;
    // it needs more than it charges: each limit a quarter over the last, to about a million
    for limit in (0..48).scan(20_u64, |l, _| {
        *l += *l / 4;
        Some(*l)
    }) {
        let settings = Settings::new().with_budget(limit);
        let (mut one, mut two) = (Scratch::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut one, &stop, &NoTrace);
        let Ok(alone) = blend_step(&b, &asks, &opts, &mut cx) else {
            continue;
        };
        built += 1;
        let mut cx = Cx::new(&doc, &settings, &mut two, &stop, &NoTrace);
        let done = blend_with(&b, &asks, &opts, &mut cx)
            .unwrap_or_else(|e| panic!("{limit}: {e:?}"))
            .done;
        assert!(done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::BlendCutEdge { .. } | WarningKind::BlendCutsUnread
        )));
        assert_eq!(done.body.edges().count(), alone.done.body.edges().count());
    }
    assert!(built > 0);
}

/// On a disc r 20 the edge cut is its closed top rim. One hole's blend past it leaves one
/// connected arc, wherever the rim's own vertex stands (at `(20, 0)`), and says nothing. (Two
/// such bites part it: `cut_edges`' own tests. No blend here makes the second: both holes' rims
/// at once are refused, `RollWhy::Interacts`, and one after the other the second is, `TooLarge`,
/// the disc's rim being an open arc by then.)
#[test]
fn a_closed_rim_left_in_one_arc_is_not_named() {
    let doc = Document::default();
    let disc = cylinder(
        &up(0.0, 0.0, 0.0),
        mm(20.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for chamfer in [true, false] {
        for side in [1.0, -1.0] {
            let (b, rim) = holed(&disc, 14.0 * side, 0.0);
            let (made, told) = cut_by(&b, &[ask(&rim, chamfer, 2.0)], Proofs::Sample);
            assert!(told.is_empty(), "{side} {chamfer} {told:?}");
            // the rim is cut: it stops where the circles r 20 and r 7 about (14, 0) meet
            let x = 547.0 / 28.0;
            let y = (400.0_f64 - x * x).sqrt();
            for y in [y, -y] {
                let at = Point3::new(side * x, y, 10.0);
                assert!(
                    made.vertices().any(|v| (v.point() - at).length() < 1e-5),
                    "{side} {chamfer} {y}"
                );
            }
        }
    }
}
