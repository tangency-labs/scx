// Written for solidcorex. Apache-2.0.
//! Row `PF911`: a corner of three or more curvature-continuous rounds between planes, every
//! round's section on one side of its faces, is the pin's order-2 least-energy fill
//! (`fill_hole_with`), its degree picked by the convexity certificate (`certified_convex`,
//! #13775): the first degree from 5 that certifies, else the first that built, owed
//! [`Owed::ConvexFill`].
//!
//! The volumes are the pin's run of the same calls (`blend_ordered`, `Blend::Curvature`,
//! `Corners::Filled`, 2026-12-04) with one change, PF2073: the pin moves each round's section
//! into the fill at its spoke's speed, past the point where the round's rails meet the other
//! rails on their faces, and the fill's boundary on a face hooks back across a rail
//! (`bug:g2-setback-fill-hooks`). scx caps that speed at the rails' room, which on these
//! corners is below the spoke (the block's: `s - r` = 0.5 r at the default setback 1.5 r), so
//! every fill here leaves the pin's. Each volume below is scx's, printed to nine places, with the
//! pin's beside it; the walls of each are checked hook-free (`g2_hook`). At the
//! default setbacks no degree certifies, in the pin as here (the pin's own
//! `box_corner_g2_rounds_refused_at_the_default_setbacks`), so each fill is the least degree
//! that built and is owed its certificate; a certified pick is the unit tests'
//! (`planar_fill::tests`, `planar_fill::certify::tests`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};

use crate::g2_hook::{hook_free, walls};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;
use scx_testkit::bodies::{Kind, generate};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The block `[0, 10]^3`.
fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [Length::from_mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The block `[0, 3]^3` with the void `[1, 2]^3`: the void's corners are concave.
fn cavity() -> Brep {
    let doc = Document::default();
    generate(Kind::Cavity, 0, 1)
        .unwrap()
        .draft
        .finish(&doc)
        .unwrap()
        .0
}

fn moved(body: &Brep, a: &Affine) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut d = body.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// Rounds of `r` on the edges through `mids`, in that order.
fn run(body: &Brep, mids: [Point3; 3], r: [f64; 3]) -> Result<Blended, InsertError> {
    run_with(body, mids, r, [G2; 3])
}

/// [`run`] with each round's section named.
fn run_with(
    body: &Brep,
    mids: [Point3; 3],
    r: [f64; 3],
    sections: [Section; 3],
) -> Result<Blended, InsertError> {
    let asks: Vec<BlendAsk> = mids
        .iter()
        .zip(r)
        .zip(sections)
        .map(|((q, r), section)| BlendAsk {
            edges: vec![edge_at(body, *q)],
            size: Size::Radius(Length::from_mm(r)),
            section,
        })
        .collect();
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A sound solid of one fill, hook-free on its faces, at `want` to its nine places, whose
/// every Sampled record is the fill's owed certificate.
fn the_pins(got: &Blended, want: f64) {
    let b = &got.done.body;
    let d = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.fills.len(), 1);
    hook_free(&walls(got), "the corner");
    let v = vol(b);
    assert!((v - want).abs() <= 1e-9 * want, "{v:.9} against {want:.9}");
    let kinds: Vec<_> = sampled_warnings(b).into_iter().map(|w| w.kind).collect();
    assert!(!kinds.is_empty());
    for k in kinds {
        assert_eq!(
            k,
            WarningKind::Sampled {
                owed: Owed::ConvexFill
            }
        );
    }
}

/// The block's corners `(10, 10, 10)` and its mirror image `(0, 0, 0)`.
fn block_corners() -> [[Point3; 3]; 2] {
    [
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)],
        [p(5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(0.0, 0.0, 5.0)],
    ]
}

/// The volumes of the block's corner: equal radii 1 and 2, and 1, 2, 3 either way round (the
/// same body turned). The pin's, hooked: 993.918373949, 977.099211982 and 973.120296956
/// twice, each above scx's.
const BLOCK: [([f64; 3], f64); 4] = [
    ([1.0; 3], 993.625_968_138),
    ([2.0; 3], 974.759_965_498),
    ([1.0, 2.0, 3.0], 970.131_021_686),
    ([3.0, 2.0, 1.0], 970.131_021_686),
];

#[test]
fn a_convex_g2_corner_is_the_pins_order_2_fill_at_either_corner() {
    let body = block();
    for (r, pin) in BLOCK {
        for mids in block_corners() {
            the_pins(&run(&body, mids, r).unwrap(), pin);
        }
    }
}

/// Turned anyhow and mirrored, the corner keeps the pin's volume.
#[test]
fn a_convex_g2_corner_placed_and_mirrored_keeps_the_pins_volume() {
    let body = block();
    let maps = [
        Affine::rotation(p(3.0, -2.0, 1.5), Vec3::new(1.0, 2.0, -0.7), 0.83).unwrap(),
        Affine::reflection(p(1.0, 2.0, 3.0), Vec3::new(1.0, -1.0, 0.5)).unwrap(),
    ];
    for a in maps {
        let placed = moved(&body, &a);
        for (r, pin) in [BLOCK[0], BLOCK[2]] {
            let mids = block_corners()[0].map(|q| a.apply(q));
            the_pins(&run(&placed, mids, r).unwrap(), pin);
        }
    }
}

/// The void's corners `(1, 1, 1)` and `(2, 2, 2)`: three concave rounds, the fill's axis out
/// of the material.
#[test]
fn a_concave_g2_corner_is_the_pins_order_2_fill() {
    let body = cavity();
    let corners = [
        [p(1.5, 1.0, 1.0), p(1.0, 1.5, 1.0), p(1.0, 1.0, 1.5)],
        [p(1.5, 2.0, 2.0), p(2.0, 1.5, 2.0), p(2.0, 2.0, 1.5)],
    ];
    let pins = [
        // the pin's, hooked: 26.022900788, 26.006081626 and 26.026879703, each below scx's
        ([0.2; 3], 26.025_240_035),
        ([0.1; 3], 26.006_374_032),
        ([0.1, 0.2, 0.3], 26.029_868_978),
    ];
    for (r, pin) in pins {
        for mids in corners {
            the_pins(&run(&body, mids, r).unwrap(), pin);
        }
    }
}

/// Radii 0.5, 0.5 and 2: the pin refuses it, as no degree's net stays clear of turning back
/// ("the setback corner's hole cannot be filled"). The pin runs two of the rounds 1.71 into
/// the fill where their rails have room for 0.125 before the other rails' lines; at the room
/// the least degree's net stays clear and the fill is a sound solid, hook-free (the full check,
/// nine minutes a corner, found nothing when run 12-08; `bug:g2-setback-fill-hooks`).
#[test]
fn a_corner_whose_every_net_the_pin_turns_back_is_filled_at_the_rails_room() {
    let body = block();
    for mids in block_corners() {
        let got = run(&body, mids, [0.5, 0.5, 2.0]).unwrap();
        the_pins(&got, 990.324_082_942);
    }
}

/// The block's corner `(10, 10, 10)` with a circular round among G2 ones, the sections in the
/// order of the edges' middles (x, y, z). The pin (ba1011fe0d, probed 12-08 on the kernel's
/// fillet session, which is the only way to mix sections: no op takes two kinds) sets no
/// Setback at a corner of unlike sections unless one is asked (`classify_setback`), so the
/// corner is the N x N corner's n-sided patch, G1: 10 faces, 22 edges, 14 vertices, valid. Radii
/// 1, 2, 3 (the volume reads the sections' order in its sixth place; the radii 1, 1, 1 in
/// its seventh).
const MIXED: [([Section; 3], [f64; 3], f64); 3] = [
    ([G2, Section::Circle, G2], [1.0, 2.0, 3.0], 970.888_228_803),
    ([Section::Circle, G2, G2], [1.0, 2.0, 3.0], 970.836_350_784),
    ([G2, G2, Section::Circle], [1.0, 2.0, 3.0], 970.857_921_399),
];

/// Row `TG94`, gap `PF2327`: the pin's answers above.
#[test]
#[ignore = "PF2327: scx refuses a circle among G2 rounds at a block corner (ViaSetback) where the pin builds the G1 n-sided patch"]
fn a_circle_among_g2_rounds_is_the_pins_g1_patch() {
    let body = block();
    for (sections, r, pin) in MIXED {
        let got = run_with(&body, block_corners()[0], r, sections).unwrap();
        let b = &got.done.body;
        let d = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid);
        assert_eq!(
            [b.faces().count(), b.edges().count(), b.vertices().count()],
            [10, 22, 14]
        );
        let v = vol(b);
        assert!((v - pin).abs() <= 1e-4, "{v} against {pin}");
    }
}

/// Row `TG94`, `PF2327`: what scx answers today, a refusal before any work, which the pin
/// does not give (the corner's route is a Setback by unequal radii; the pin sets none for
/// unlike sections). Remove this test with the `ignore` above when the row lands.
#[test]
fn a_circle_among_g2_rounds_is_refused_via_setback_until_pf2327() {
    let body = block();
    for (sections, r, _) in MIXED {
        let err = run_with(&body, block_corners()[0], r, sections).unwrap_err();
        assert!(matches!(err, InsertError::ViaSetback { .. }), "{err:?}");
    }
}
