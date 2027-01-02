// Written for solidcorex. Apache-2.0.
//! The work of the full check on rounds that match curvature (issue #1855): a box's top rim, whose
//! four rounds meet in mitres, a cylinder's rim and a boss's foot. The work charged is the same on
//! every machine; a limit stands a tenth over what each took when it was set.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// The edges whose start, middle and end all lie at height `z`, and `near` of whose middle holds.
fn level(body: &Brep, z: f64, near: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let flat = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let ts = [interval.min(), interval.mid(), interval.max()];
        ts.iter().all(|&t| (curve.point(t).z - z).abs() < 1e-9) && near(curve.point(interval.mid()))
    };
    body.edges().filter(flat).map(scx_brep::Edge::id).collect()
}

/// The work of the full check of `body` with `edges` rounded by 2, curvature matched, under `proofs`,
/// and the check's findings and what it left undecided, counted.
fn checked(body: &Brep, edges: Vec<EdgeId>, proofs: Proofs) -> (u64, usize, usize) {
    let doc = Document::default();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    };
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(body, &[ask], &mut cx).unwrap().done.body;
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let told = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
    (scratch.charged(), told.list.len(), told.undecided.len())
}

/// Each shape's limits are in `Sample`, then in `Prove`: the work, and how many questions may stay
/// undecided (the box's are at the four top corners, where a mitre closes to a tangent).
#[test]
fn a_full_check_of_curvature_rounds_keeps_to_its_work() {
    let doc = Document::default();
    let block = made::block(&at(0.0, 0.0, 0.0), [40.0, 30.0, 20.0].map(mm), &doc).unwrap();
    let disc = made::cylinder(&at(0.0, 0.0, 0.0), mm(15.0), mm(20.0), &doc).unwrap();
    let plate = made::block(&at(0.0, 0.0, 0.0), [40.0, 40.0, 10.0].map(mm), &doc).unwrap();
    let post = made::cylinder(&at(20.0, 20.0, 10.0), mm(7.0), mm(11.0), &doc).unwrap();
    let mut plain = PlainCx::new();
    let boss = boolean(
        &plate.body,
        &post.body,
        BooleanOp::Union,
        &mut plain.cx(&doc),
    )
    .unwrap();
    let foot = |p: Point3| (p - Point3::new(20.0, 20.0, 10.0)).length() < 7.5;
    let shapes = [
        (
            "box top",
            &block.body,
            level(&block.body, 20.0, |_| true),
            4,
            [(33_900, 0), (38_900, 4)],
        ),
        (
            "disc rim",
            &disc.body,
            level(&disc.body, 20.0, |_| true),
            1,
            [(17_900, 0), (129_500, 0)],
        ),
        (
            "boss foot",
            &boss.body,
            level(&boss.body, 10.0, foot),
            1,
            [(19_300, 0), (141_500, 0)],
        ),
    ];
    for (name, body, edges, count, limits) in shapes {
        assert_eq!(edges.len(), count, "{name}");
        for (proofs, (most, open)) in [Proofs::Sample, Proofs::Prove].into_iter().zip(limits) {
            let (work, findings, undecided) = checked(body, edges.clone(), proofs);
            assert!(work <= most, "{name} {proofs:?}: {work} of {most}");
            assert_eq!(findings, 0, "{name} {proofs:?}");
            assert!(
                undecided <= open,
                "{name} {proofs:?}: {undecided} undecided"
            );
        }
    }
}

/// A post that meets a lying cylinder: the widest strips of these shapes, two of them, whose wedge
/// turns all the way round. In `Sample` alone: with exact proofs it takes minutes.
#[test]
fn a_full_check_of_a_post_on_a_cylinder_keeps_to_its_work() {
    let doc = Document::default();
    let lying = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
    let bar = made::cylinder(&lying, mm(14.0), mm(60.0), &doc).unwrap();
    let post = made::cylinder(&at(0.0, 0.0, 0.0), mm(5.0), mm(30.0), &doc).unwrap();
    let mut plain = PlainCx::new();
    let body = boolean(&bar.body, &post.body, BooleanOp::Union, &mut plain.cx(&doc)).unwrap();
    // the curve both walls hold: every point of it 14 from the one axis and 5 from the other
    let foot: Vec<EdgeId> = (body.body.edges())
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .into_iter()
                .all(|t| {
                    let p = curve.point(t);
                    (p.y * p.y + p.z * p.z - 196.0).abs() < 1e-5
                        && (p.x * p.x + p.y * p.y - 25.0).abs() < 1e-5
                })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!foot.is_empty());
    let (work, findings, undecided) = checked(&body.body, foot, Proofs::Sample);
    assert!(work <= 111_400, "{work} of 111400");
    assert_eq!((findings, undecided), (0, 0));
}
