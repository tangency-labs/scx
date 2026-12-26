// Written for solidcorex. Apache-2.0.
//! A pin beside a wall whose foot is rounded or chamfered stands through the fill, whatever the
//! blend's section (row `PF7468`).
//!
//! A block 20 x 30 x 12 with a wall 9 tall along its back; the concave edge at the wall's foot
//! (y = -10, z = 12) is blended 2.5 wide, with a pin of radius 0.5 standing 6 over the block's top
//! at 0.8 or 1.0 from the wall, wholly inside the strip the blend fills. A concave blend only adds
//! material, so the pin stays and the blend adds its fill less the part of it the pin stands in:
//! `fill - int_disc h`, with `h` the fill's height over the top.
//!
//! Solidcore's kernel drops the pin (docs/12 `concave-band-boss-lost`), so its rounds there are
//! refused: constant ones since #33637, chord and curvature ones since #36692.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeLaw, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, LawRound, Measure, Rho, Section, SmoothOrder};
use scx_testkit::bodies::made;

/// The conic's fullness.
const RHO: f64 = 0.4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&at(o), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(&at(o), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The block 20 x 30 x 12 with the wall 9 tall along its back.
fn walled() -> Brep {
    op(
        &block([0.0, -30.0, 0.0], [20.0, 30.0, 12.0]),
        &block([0.0, -10.0, 12.0], [20.0, 10.0, 9.0]),
        BooleanOp::Union,
    )
}

fn foot(b: &Brep) -> EdgeId {
    let q = Point3::new(10.0, -10.0, 12.0);
    b.edges()
        .find(|e| matches!(e.shape(), EdgeShape::Curve { curve, interval } if (curve.point(interval.mid()) - q).length() < 0.1))
        .unwrap()
        .id()
}

fn asks(b: &Brep) -> Vec<(&'static str, BlendAsk)> {
    let e = foot(b);
    let from = b.edge(e).unwrap().ends()[0];
    let law = |measure, a: f64, z: f64| {
        Size::law(EdgeLaw::new(measure, LawRound::CrossSection, &[mm(a), mm(z)], from).unwrap())
    };
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let root = 2f64.sqrt();
    [
        ("radius", Size::Radius(mm(2.5)), Section::Circle),
        (
            "chord width",
            Size::ChordWidth(mm(2.5 * root)),
            Section::Circle,
        ),
        ("curvature", Size::Radius(mm(2.5)), g2),
        (
            "conic",
            Size::Radius(mm(2.5)),
            Section::Conic(Rho::new(RHO).unwrap()),
        ),
        (
            "chamfer",
            Size::Chamfer(Chamfer::Equal(mm(2.5))),
            Section::Chord,
        ),
        (
            "law radius",
            law(Measure::Radius, 2.3, 2.7),
            Section::Circle,
        ),
        (
            "law chord",
            law(Measure::ChordWidth, 2.3 * root, 2.7 * root),
            Section::Circle,
        ),
        ("law curvature", law(Measure::Radius, 2.3, 2.7), g2),
    ]
    .into_iter()
    .map(|(name, size, section)| {
        (
            name,
            BlendAsk {
                edges: vec![e],
                size,
                section,
            },
        )
    })
    .collect()
}

/// Simpson's rule over `n` (even) spans.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * h))
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// The height of a circular round's fill of radius `r` at `t` from the wall, none past `r`.
fn circle_height(r: f64, t: f64) -> f64 {
    let u = (r - t).max(0.0);
    r - (r * r - u * u).sqrt()
}

/// The conic's point at `u` between its feet, `(from the wall, over the top)`: the rational
/// quadratic from `(2.5, 0)` to `(0, 2.5)` about the corner, its middle weight
/// `rho / (1 - rho)`.
fn conic_at(u: f64) -> [f64; 2] {
    let w = RHO / (1.0 - RHO);
    let v = 1.0 - u;
    let d = v * v + 2.0 * w * u * v + u * u;
    [2.5 * v * v / d, 2.5 * u * u / d]
}

/// The height of the conic fill at `t` from the wall: `t` falls as `u` grows, so bisection
/// finds the point.
fn conic_height(t: f64) -> f64 {
    if t >= 2.5 {
        return 0.0;
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let u = 0.5 * (lo + hi);
        if conic_at(u)[0] > t { lo = u } else { hi = u }
    }
    conic_at(0.5 * (lo + hi))[1]
}

/// The conic section's area, what the curve and the two faces bound: swept from the corner, on
/// which both faces lie, `1/2 int (x z' - z x') du`, and `x z' - z x' = 2.5^2 (2 u v) / d^2` for
/// `x = 2.5 v^2 / d`, `z = 2.5 u^2 / d`.
fn conic_area() -> f64 {
    let w = RHO / (1.0 - RHO);
    simpson(
        |u| {
            let v = 1.0 - u;
            let d = v * v + 2.0 * w * u * v + u * u;
            6.25 * u * v / (d * d)
        },
        0.0,
        1.0,
        2000,
    )
}

/// `h(from the wall, along the edge)` over the pin's disc, `off` from the wall at the edge's
/// middle, in the disc's polar coordinates (the angle's rule is the periodic one, exact to
/// rounding for a smooth height).
fn over_disc(off: f64, h: impl Fn(f64, f64) -> f64) -> f64 {
    let turns = 128_u32;
    simpson(
        |s| {
            let around: f64 = (0..turns)
                .map(|j| {
                    let a = 2.0 * PI * (f64::from(j) + 0.5) / f64::from(turns);
                    h(off - s * fmath::sin(a), 10.0 + s * fmath::cos(a))
                })
                .sum();
            s * around * 2.0 * PI / f64::from(turns)
        },
        0.0,
        0.5,
        128,
    )
}

/// What the blend `kind` adds beside a pin `off` from the wall (`None`: no pin); `None` for a
/// curvature-continuous section, whose height over the top has no closed form here.
fn added(kind: &str, off: Option<f64>) -> Option<f64> {
    let less = |h: &dyn Fn(f64, f64) -> f64| off.map_or(0.0, |off| over_disc(off, h));
    let spandrel = 1.0 - PI / 4.0;
    Some(match kind {
        "radius" | "chord width" => 20.0 * spandrel * 6.25 - less(&|t, _| circle_height(2.5, t)),
        "chamfer" => 20.0 * 3.125 - less(&|t, _| (2.5 - t).max(0.0)),
        "conic" => 20.0 * conic_area() - less(&|t, _| conic_height(t)),
        // the mean of the radius's square from 2.3 to 2.7 is 2.5^2 + 0.4^2 / 12
        "law radius" | "law chord" => {
            20.0 * spandrel * (6.25 + 0.04 / 3.0) - less(&|t, x| circle_height(2.3 + 0.02 * x, t))
        }
        _ => return None,
    })
}

/// What `ask` adds to `body`, and the result's faces: one solid that checks clean.
fn blended(kind: &str, body: &Brep, ask: BlendAsk) -> (f64, usize) {
    blended_by(kind, body, ask, &BlendOptions::default())
}

/// [`blended`] with the options `opts`.
fn blended_by(kind: &str, body: &Brep, ask: BlendAsk, opts: &BlendOptions) -> (f64, usize) {
    let doc = Document::default();
    let out = blend_with(body, &[ask], opts, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{kind}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{kind}: {report:?}");
    let solids = out.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1, "{kind}");
    (volume_of(&out) - volume_of(body), out.faces().count())
}

/// How far an added volume may lie from its closed form: the pin's 1e-9 of the part's volume.
const NEAR: f64 = 1e-9 * 9000.0;

/// The pin stands through every kind of blend: two faces more than the blend alone (its side and
/// its top), and the added volume its closed form. The two curvature-continuous kinds have none:
/// there the pin stands in as much of the fill as a hole through the block, of the same circle,
/// opens in it (another route: a cut taken from the fill, not a boss put back).
#[test]
fn a_pin_in_the_fill_stands_through_every_kind_of_blend() {
    let bare = walled();
    let alone: Vec<_> = asks(&bare)
        .into_iter()
        .map(|(kind, ask)| (kind, blended(kind, &bare, ask)))
        .collect();
    for (kind, (v, faces)) in &alone {
        if let Some(want) = added(kind, None) {
            assert!((v - want).abs() < NEAR, "{kind}: adds {v}, not {want}");
        }
        assert_eq!(*faces, 9, "{kind}");
    }
    for off in [0.8, 1.0] {
        let pinned = op(
            &bare,
            &cylinder([10.0, -10.0 - off, 10.0], 0.5, 8.0),
            BooleanOp::Union,
        );
        let drilled = op(
            &bare,
            &cylinder([10.0, -10.0 - off, -1.0], 0.5, 14.0),
            BooleanOp::Subtract,
        );
        let holes = asks(&drilled);
        for ((kind, ask), (_, hole)) in asks(&pinned).into_iter().zip(holes) {
            let (v, faces) = blended(kind, &pinned, ask);
            let want = added(kind, Some(off)).unwrap_or_else(|| blended(kind, &drilled, hole).0);
            assert!(
                (v - want).abs() < NEAR,
                "{kind}, {off} from the wall: adds {v}, not {want}"
            );
            assert_eq!(faces, 11, "{kind}, {off} from the wall");
        }
    }
}

/// A hole in the fill's strip stays open up through the fill of every kind of blend (row
/// `PF7469`), 4 deep or through the block: the blend adds its fill less the part over the
/// hole's circle, the same for either hole. The two curvature-continuous kinds, with no closed
/// form, are held to each other alone.
#[test]
fn a_hole_under_the_fill_stays_open_through_every_kind_of_blend() {
    let bare = walled();
    for off in [0.8, 1.0, 2.0, 2.3] {
        let drilled = |z: f64, h: f64| {
            op(
                &bare,
                &cylinder([10.0, -10.0 - off, z], 0.5, h),
                BooleanOp::Subtract,
            )
        };
        let (blind, through) = (drilled(8.0, 5.0), drilled(-1.0, 14.0));
        for ((kind, ask), (_, other)) in asks(&blind).into_iter().zip(asks(&through)) {
            let (a, blind_faces) = blended(kind, &blind, ask);
            let (b, through_faces) = blended(kind, &through, other);
            let want = added(kind, Some(off)).unwrap_or(b);
            for v in [a, b] {
                assert!(
                    (v - want).abs() < NEAR,
                    "{kind}, {off}: adds {v}, not {want}"
                );
            }
            assert_eq!([blind_faces, through_faces], [11, 10], "{kind}, {off}");
        }
    }
}

/// The block of [`walled`] with its foot's line run the other way: built about a frame turned
/// half round.
fn walled_turned() -> Brep {
    let turned = |o: [f64; 3], size: [f64; 3]| {
        let frame = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        made::block(&frame, size.map(mm), &Document::default())
            .unwrap()
            .body
    };
    op(
        &turned([20.0, 0.0, 0.0], [20.0, 30.0, 12.0]),
        &turned([20.0, 0.0, 12.0], [20.0, 10.0, 9.0]),
        BooleanOp::Union,
    )
}

/// A slot along the foot, across the line the fill ends on, that leaves a strip of the edge
/// clear at one end only, where one station of 32 is (0.625, or 19.375): open up through the
/// fill, at its closed form, at either end and with the edge run either way (row `PF7469`: the
/// round's contact is read clear of the slot, at the last station looked at).
#[test]
fn a_slot_that_leaves_one_end_of_the_foot_clear_stays_open() {
    let along = |b: &Brep| {
        let EdgeShape::Curve { curve, interval } = b.edge(foot(b)).unwrap().shape() else {
            panic!("a foot without a curve")
        };
        curve.point(interval.max()).x - curve.point(interval.min()).x
    };
    let bodies = [walled(), walled_turned()];
    assert!(
        along(&bodies[0]) * along(&bodies[1]) < 0.0,
        "both feet run one way"
    );
    // 1.6 to 2.6 from the wall, 19.1 long
    let over = 19.1 * simpson(|t| circle_height(2.5, t), 1.6, 2.5, 2000);
    let want = 20.0 * (1.0 - PI / 4.0) * 6.25 - over;
    for (i, bare) in bodies.iter().enumerate() {
        for from in [0.7, 0.2] {
            let slot = block([from, -12.6, 8.0], [19.1, 1.0, 5.0]);
            let b = op(bare, &slot, BooleanOp::Subtract);
            let (_, ask) = asks(&b).swap_remove(0);
            let (v, _) = blended("radius", &b, ask);
            assert!(
                (v - want).abs() < NEAR,
                "{i}, from {from}: adds {v}, not {want}"
            );
        }
    }
}

/// A square hole 11 deep whose sides lean 5e-6, square to the face within the resolution over
/// its mouth but 5.5e-5 off at its floor, keeps its own void: the blend adds the fill less its
/// part over the mouth, and nothing in the hole (row `PF7469`: a prism straight down from the
/// mouth would fill 3e-4 of it).
#[test]
fn a_hole_that_leans_within_the_resolution_at_its_mouth_keeps_its_void() {
    let lean = 5e-6;
    let bare = walled();
    // the fill over the mouth, 0.5 to 1.5 from the wall and 1 long
    let over = simpson(|t| circle_height(2.5, t), 0.5, 1.5, 2000);
    let want = 20.0 * (1.0 - PI / 4.0) * 6.25 - over;
    for lean in [lean, -lean] {
        let frame = Frame::new(
            Point3::new(9.5 - 11.0 * lean, -11.5, 1.0),
            Vec3::new(lean, 0.0, 1.0),
            Vec3::new(1.0, 0.0, -lean),
        )
        .unwrap();
        let tool = made::block(&frame, [1.0, 1.0, 12.0].map(mm), &Document::default())
            .unwrap()
            .body;
        let b = op(&bare, &tool, BooleanOp::Subtract);
        let (_, ask) = asks(&b).swap_remove(0);
        let (v, _) = blended("radius", &b, ask);
        assert!((v - want).abs() < NEAR, "{lean}: adds {v}, not {want}");
    }
}

/// A hole or a pin past the fill, or touching the line it ends on from outside (3.0), leaves the
/// blend as it is without it.
#[test]
fn a_hole_or_a_pin_past_the_fill_leaves_the_blend_alone() {
    let bare = walled();
    let alone: Vec<_> = asks(&bare)
        .into_iter()
        .map(|(kind, ask)| blended(kind, &bare, ask).0)
        .collect();
    for off in [3.0, 3.2] {
        let tool = |z: f64, h: f64| cylinder([10.0, -10.0 - off, z], 0.5, h);
        for (what, body) in [
            ("pin", op(&bare, &tool(10.0, 8.0), BooleanOp::Union)),
            ("hole", op(&bare, &tool(8.0, 5.0), BooleanOp::Subtract)),
        ] {
            for ((kind, ask), want) in asks(&body).into_iter().zip(&alone) {
                // the laws' fill, 2.5 wide beside the middle, is a little wider past it
                if off < 3.1 && kind.starts_with("law") {
                    continue;
                }
                let (v, _) = blended(kind, &body, ask);
                assert!(
                    (v - want).abs() < NEAR,
                    "{what}, {kind}, {off}: adds {v}, not {want}"
                );
            }
        }
    }
}

/// A round that takes the whole wall a peg hangs on carries the peg's sides on to the round
/// (row `PF7482`): one solid, nothing loose. A step 0.2 high on a block 20 x 10 x 20, a peg
/// 2 x 0.4 x 0.1 on its side at x = 10, 0.05 clear of the floor, and the step's edge rounded 1:
/// the round reaches the floor at x = 9.6. Beside the round without the peg the part gains the
/// peg's 0.08 and what lies between its foot and the round, about (9, 19.2):
/// `0.4 int (1 - sqrt(1 - (z - 19.2)^2)) dz` over z from 20.05 to 20.15. That is the round rolled
/// past the floor's edge (`EdgeOverflow::RollPast`); by default it ends on that edge (row
/// `PF7858`), its axis at x = 9.4 for 9, and the 1 of the integral is 0.6. Solidcore leaves the
/// peg loose, two solids, by its own test of #36291 (not run here).
#[test]
fn a_peg_on_a_wall_a_round_takes_is_carried_on_to_the_round() {
    let step = op(
        &block([0.0; 3], [20.0, 10.0, 20.0]),
        &block([0.0, 0.0, 20.0], [10.0, 10.0, 0.2]),
        BooleanOp::Union,
    );
    let pegged = op(
        &step,
        &block([10.0, 5.0, 20.05], [2.0, 0.4, 0.1]),
        BooleanOp::Union,
    );
    let rounded = |body: &Brep, edge_overflow: EdgeOverflow| {
        let edge = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let p = curve.point(interval.mid());
                (p.x - 10.0).abs() < 1e-9 && (p.z - 20.2).abs() < 1e-9
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        let (added, faces) = blended_by("round 1", body, ask, &opts);
        (volume_of(body) + added, faces)
    };
    for (overflow, back) in [
        (EdgeOverflow::RollPast, 1.0),
        (EdgeOverflow::KeepEdges, 0.6),
    ] {
        let gap = simpson(
            |z| 0.4 * (back - (1.0 - (z - 19.2) * (z - 19.2)).sqrt()),
            20.05,
            20.15,
            200,
        );
        let (with, faces) = rounded(&pegged, overflow);
        let (without, bare) = rounded(&step, overflow);
        let got = with - without;
        assert!(
            (got - 0.08 - gap).abs() < 1e-8,
            "{overflow:?}: {got}, not {}",
            0.08 + gap
        );
        assert_eq!([faces, bare], [13, 8], "{overflow:?}");
    }
}
