// Written for solidcorex. Apache-2.0.
//! Row `PF5306`: SolidCraft's plain-value repro of hell.sc's Chamfer4, built as SolidCraft builds
//! it. A cylinder of radius `R`, height 44, joined to a tongue `-62.8 <= x <= -14`,
//! `|y| <= W`; the two concave vertical edges where they meet rounded 21; an elliptic slot
//! through along y (centre `(x, z) = (-16, 18.8)`, semi-axes 12.8 and `EB`); the slot's `-y`
//! rim (three edges: on the round, and two on the cylinder split by the slot wall's seam)
//! chamfered 5. Built at scx 1eaff5c795 (the pin's setbacks law, 107491.267); refused at
//! eb2b757d9a after ruling D59 (`NoSection` at t 19.61, the roll-on piece marched past its exit);
//! built again since PF5212 (chamfer-seam-1). `chamfer_g1_seam.rs` holds the same rim on a body
//! drawn as one outline (smoothness, the along volume); this test is the user's route: join,
//! round, cut, chamfer.
//!
//! Truth (ruling D59, each foot 5 along its face's section in the rim's normal plane):
//! `coord/notes/pf5145-truth/hell_truth.py 5 along 48 96`, 955.912465 removed from the holed
//! body's 108467.933355 (the pin's and scx's), 107512.020890; the script's own spread between
//! 24/64 and 48/96 samples is 1e-3, so the bound is 2e-3 as in `chamfer_g1_seam.rs`. The pin
//! (0c0da31e54's solidcore) builds the same counts with its setbacks law, 107491.267609, 20.75
//! less than D59's: the ruled difference of the two laws on this rim.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const R: f64 = 24.207_436_873_820_41;
const W: f64 = 9.690_418_405_122;
const X_END: f64 = -62.825_262_008_612_23;
const EA: f64 = 12.8;
const EB: f64 = 5.216_713_687_266_656;

/// The holed body's volume (the pin's, `hell_chamfer.rs` `PIN_HOLED`).
const HOLED: f64 = 108_467.933_354_975_82;
/// Ruling D59's volume after the chamfer (module docs).
const TRUTH_CHAMFERED: f64 = 107_512.020_890;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
}

fn prism(segs: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(44.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edges whose sampled points all pass `on`.
fn edges_on(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8)
                .all(|i| on(curve.point(interval.min() + interval.length() * f64::from(i) / 8.0)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The repro's `Post`, `TongueX`, `Waist` and `SlotCut`.
fn slotted() -> Brep {
    let post = prism(vec![Segment::circle(at(0.0, 0.0), R, Sense::Forward)]);
    let tongue = prism(vec![
        Segment::line(at(X_END, -W), at(-14.0, -W)),
        Segment::line(at(-14.0, -W), at(-14.0, W)),
        Segment::line(at(-14.0, W), at(X_END, W)),
        Segment::line(at(X_END, W), at(X_END, -W)),
    ]);
    let joined = with_cx(|cx| boolean(&post, &tongue, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // the two concave vertical edges, at x = -sqrt(R^2 - W^2)
    let xw = -(R * R - W * W).sqrt();
    let waist = edges_on(&joined, |p| {
        (p.x - xw).abs() < 1e-6 && (p.y.abs() - W).abs() < 1e-6
    });
    assert_eq!(waist.len(), 2);
    let ask = BlendAsk {
        edges: waist,
        size: Size::Radius(mm(21.0)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend_with(&joined, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body;
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, -32.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // local (u, v) is world (x, -z)
    let c = at(-16.0, -18.8);
    let (p, q) = (at(-16.0 + EA, -18.8), at(-16.0 - EA, -18.8));
    let segs = vec![
        Segment::ellipse(c, Vec2::new(EA, 0.0), EB / EA, [p, q], Sense::Forward),
        Segment::ellipse(c, Vec2::new(EA, 0.0), EB / EA, [q, p], Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let slot = extrude_joined(
        &region,
        &[vec![true, true]],
        &frame,
        Span::new(mm(0.0), mm(64.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&rounded, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `SlotChamfer`: the slot's `-y` rim chamfered 5 (row `PF5306`). It builds, Full clean, with
/// the pin's counts and a rib at each of the arc link's joints, and ruling D59's volume (module
/// docs).
#[test]
fn a_slot_through_a_rounded_waist_chamfers_its_rim_with_the_along_volume() {
    let body = slotted();
    let v0 = vol(&body);
    assert!((v0 - HOLED).abs() <= 1e-9 * HOLED, "{v0} vs {HOLED}");
    let rim = edges_on(&body, |p| {
        let (u, w) = ((p.x + 16.0) / EA, (p.z - 18.8) / EB);
        p.y < -1.0 && (u * u + w * w - 1.0).abs() < 1e-6
    });
    assert_eq!(rim.len(), 3);
    // the rim's third vertex is the slot wall's own seam's: an edge with the wall on both sides
    let wall_seam = body.edges().any(|e| {
        let on: Vec<_> = e.fins().map(|f| f.face).collect();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let at_tip = |t: f64| {
            let p = curve.point(t);
            p.y < -1.0 && (p.x + 16.0 - EA).abs() < 1e-6 && (p.z - 18.8).abs() < 1e-6
        };
        matches!(on[..], [a, b] if a == b) && (at_tip(interval.min()) || at_tip(interval.max()))
    });
    assert!(wall_seam, "the slot wall's seam ends on the rim");
    let ask = BlendAsk {
        edges: rim,
        size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend_with(&body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e}"));
    let b = &done.done.body;
    full_clean(b);
    let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    // five chamfer faces, the round's piece split where the wall link's outer rail rolls off
    // it onto the tongue's side and back (row PF4306): the holed body's 9/27/18 to 15/40/25,
    // the pin's counts; hell.sc's Chamfer4 adds the same 6/13/7 (42 to 48 faces at g1027).
    // The arc's link, run on past its joints B (the rim over the disc/arc seams, where the
    // law's surface turns up to 0.394 deg across its section, `chamfer_g1_seam`), is split at
    // each by the joint's section (row PF6113, t2 1221zzNF): a face, three edges and two
    // vertices more at each, 17/46/29. The two links parted at the slot wall's seam are one face
    // since row PF6007: a face, two edges and a vertex fewer, 16/44/28
    assert_eq!(counts(&body), (9, 27, 18));
    assert_eq!(counts(b), (16, 44, 28));
    let got = vol(b);
    assert!(
        (got - TRUTH_CHAMFERED).abs() <= 2e-3,
        "{got} vs {TRUTH_CHAMFERED}"
    );
}
