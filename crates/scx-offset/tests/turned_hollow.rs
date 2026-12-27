// Written for solidcorex. Apache-2.0.
//! A hollow block with rounded edges is checked for the same work in every pose (row `PF10201`): a
//! block 60000 x 40000 x 25000, every edge rounded at 5000, hollowed to walls of 3000 with no
//! face open. Turned, the centre of a corner ball is a rounding off the axis of the round it runs
//! into, and the two were read as crossing 1e-4 beside the edge they share, scored along its whole
//! length: seven pairs, or eleven, ended open at any budget.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new()
        .with_budget(1 << 30)
        .with_proofs(Proofs::Sample);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn hollow(doc: Document) -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [60_000.0, 40_000.0, 25_000.0].map(mm);
    let block = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: block.edges().map(Edge::id).collect(),
        size: Size::Radius(mm(5000.0)),
        section: Section::Circle,
    };
    let round = with_cx(doc, |cx| blend(&block, &[ask], cx))
        .unwrap()
        .done
        .body;
    with_cx(doc, |cx| shell(&round, &[], mm(-3000.0), Join::Extend, cx))
        .unwrap()
        .body
}

#[test]
fn a_hollow_rounded_block_is_checked_for_the_same_work_in_every_pose() {
    let doc = Document::default();
    let built = hollow(doc);
    let a = 1.7e-9;
    let still = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let hair = [
        Vec3::new(1.0, a, 0.0),
        Vec3::new(-a, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let turned = [
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.224, 0.168, 0.96),
        Vec3::new(0.768, -0.576, 0.28),
    ];
    let far = Point3::new(100_000.0, -200_000.0, 50_000.0);
    for (name, [x, y, z], to) in [
        ("as built", still, Point3::ORIGIN),
        ("turned a hair", hair, Point3::ORIGIN),
        ("turned", turned, Point3::ORIGIN),
        ("turned and moved", turned, far),
    ] {
        let mut draft = built.edit();
        draft
            .transform(&Affine::from_axes(x, y, z, to), &doc)
            .unwrap();
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let faces: Vec<_> = body.faces().map(|f| (f.id(), f.bounding_box())).collect();
        for (i, (p, bp)) in faces.iter().enumerate() {
            for (q, bq) in &faces[i + 1..] {
                if let (Some(bp), Some(bq)) = (bp, bq)
                    && bp.are_disjoint(bq, 0.0)
                {
                    continue;
                }
                let mut budget = Budget::new(3000);
                let (found, open) =
                    scx_check::faces_cross_pairs(&body, &[(*p, *q)], &mut budget, &Stop::new())
                        .unwrap();
                assert!(
                    found.is_empty() && open.is_empty(),
                    "{name}: {p:?} {q:?} {found:?} {open:?}"
                );
            }
        }
        let full = with_cx(doc, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        assert!(
            full.is_clean() && full.undecided.is_empty(),
            "{name}: {:?} {:?}",
            full.list,
            full.undecided
        );
    }
}
