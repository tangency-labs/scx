// Written for solidcorex. Apache-2.0.
//! SolidCraft test of PF3018 batch B33 restated over scx-sheetmetal, with no app session:
//!
//! - `a_sketch_on_a_flange_face_attaches_to_its_panel`
//!   (`crates/engine/src/cmd/sheet_tests.rs`). The app attaches a sketch on a flange face to
//!   its panel, so that sketch coordinates are the flat pattern's. The kernel half is where
//!   the flat pattern puts the flange panel and a hole drawn 7 mm up it, and what the hole
//!   takes out of the folded solid. Held to closed forms: the flange panel starts one neutral
//!   arc `BA = pi/2 (R + K T)` past the base's tangent line, so the hole is at
//!   `y = y0 - BA - 7` in the flat; its cylinder is `pi r^2 T`; folded, its middle is `T + R + 7`
//!   along the flange, `R + T/2` in from the base's edge across it (SolidCraft's (30, 1.25, 12)).
//!
//! The app's attachment names (`exact_face`, `fixed`) and the face anchor are SolidCraft's own
//! and stay there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Segment;
use scx_sheetmetal::{
    Aim, Anchor, Bend, BendRule, BendSide, Circle, Datum, Development, HoleBend, Joint, JointId,
    JointKind, Outline, Panel, PanelId, Relief, Rigid2, Rigid3, RollNeutral, Sheet, SheetParts,
    Surface, Tail, ZoneEnds, develop, fold, hole_masses,
};

/// The sheet of the test: thickness 2.5, inside radius 2.5, K-factor 0.44.
const T: f64 = 2.5;
const R: f64 = 2.5;
const K: f64 = 0.44;
/// Where the base's edge, and the flange's bend, lie in the flat; the hole's radius and how far
/// up the flange it is drawn.
const EDGE_Y: f64 = 5.0;
const HOLE_R: f64 = 1.8;
const UP: f64 = 7.0;
const HOLE_X: f64 = 30.0;

fn len(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64, holes: Vec<Vec<Segment>>) -> Outline {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    Outline::of_segments(segs, holes).unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// The neutral arc of the quarter bend: `pi/2 (R + K T)`.
fn ba() -> f64 {
    FRAC_PI_2 * (R + K * T)
}

/// The flange drawn in a chart of its own, turned and shifted off the base's.
fn flange_chart() -> Rigid2 {
    let (s, c) = scx_num::fmath::sin_cos(1.1);
    Rigid2::onto(
        p(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        p(7.0, -3.0),
        Vec2::new(c, s),
    )
    .unwrap()
}

/// A 100 x 60 base from its edge at `EDGE_Y` and a 20 mm flange, joined by a quarter bend
/// anchored on the base's tangent line. The flange's hole, when `hole`, is drawn in the
/// flange's own frame `UP` mm from where its panel starts.
fn plate_with_flange(hole: bool) -> Sheet {
    let chart = flange_chart();
    let holes = if hole {
        vec![vec![Segment::circle(
            p(HOLE_X, -UP),
            HOLE_R,
            Sense::Reversed,
        )]]
    } else {
        Vec::new()
    };
    let bend = Bend {
        angle: FRAC_PI_2,
        radius: len(R),
        side: BendSide::TowardMaterial,
        datum: Datum::Tangent,
        ends: ZoneEnds {
            length: len(100.0),
            near: (0.0, 100.0),
            far: (0.0, 100.0),
        },
        tails: (Tail::Keep, Tail::Trim),
        relief: (Relief::None, Relief::None),
    };
    let panel = |name: &str, region| Panel {
        name: name.into(),
        surface: Surface::Plane,
        region: Some(region),
    };
    Sheet::new(
        len(T),
        BendRule::new(K).unwrap(),
        RollNeutral::default(),
        SheetParts {
            panels: vec![
                panel("base", rect(0.0, EDGE_Y, 100.0, EDGE_Y + 60.0, Vec::new())),
                panel("flange", rect(0.0, -20.0, 100.0, 0.0, holes).moved(&chart)),
            ],
            joints: vec![Joint {
                a: Anchor {
                    panel: PanelId::new(0),
                    origin: p(0.0, EDGE_Y),
                    dir: Vec2::new(1.0, 0.0),
                },
                b: Anchor {
                    panel: PanelId::new(1),
                    origin: chart.point(p(0.0, 0.0)),
                    dir: chart.vector(Vec2::new(1.0, 0.0)),
                },
                kind: JointKind::Bend(bend),
            }],
            ..SheetParts::default()
        },
    )
    .unwrap()
}

fn laid(sheet: &Sheet) -> Development {
    develop(
        sheet,
        &[(PanelId::new(0), Rigid2::IDENTITY)],
        Aim::default(),
    )
    .unwrap()
}

fn bounds(loop_: &[Segment]) -> Extent2d {
    loop_
        .iter()
        .map(|s| s.bounds().unwrap())
        .reduce(Extent2d::union)
        .unwrap()
}

/// `a_sketch_on_a_flange_face_attaches_to_its_panel`: the flat pattern's frame. The flange
/// panel starts `BA` past the base's edge and runs on toward -y, so a hole drawn `UP` mm up
/// its face lies at `y = EDGE_Y - BA - UP`, `x = HOLE_X`, a circle of the drawn radius; the
/// panel keeps its area less the hole's disc.
#[test]
fn a_hole_on_a_flange_face_lies_in_the_flat_patterns_frame() {
    let ba = ba();
    let dev = laid(&plate_with_flange(true));
    let flange = &dev.panel(PanelId::new(1)).unwrap().outline;
    let outer = bounds(flange.outer());
    assert!(close(outer.y_max(), EDGE_Y - ba), "{outer:?}");
    assert!(close(outer.y_min(), EDGE_Y - ba - 20.0), "{outer:?}");
    let [hole] = flange.holes() else {
        panic!("one hole: {:?}", flange.holes())
    };
    let h = bounds(hole);
    let (cx, cy) = (0.5 * (h.x_min() + h.x_max()), 0.5 * (h.y_min() + h.y_max()));
    assert!(close(cx, HOLE_X), "{h:?}");
    assert!(close(cy, EDGE_Y - ba - UP), "{h:?}");
    assert!(close(h.x_max() - h.x_min(), 2.0 * HOLE_R), "{h:?}");
    assert!(close(h.y_max() - h.y_min(), 2.0 * HOLE_R), "{h:?}");
    assert!(close(
        flange.area().value,
        100.0 * 20.0 - PI * HOLE_R * HOLE_R
    ));
}

/// `a_sketch_on_a_flange_face_attaches_to_its_panel`: the cut. The hole through the flange
/// takes `pi r^2 T` out of the folded solid (the test's `hole`, to 0.1 mm^3 there), with its
/// middle where the bend's closed form puts it, and the walls of a cylinder.
#[test]
fn a_hole_on_a_flange_face_cuts_a_cylinder_where_the_flat_puts_it() {
    let sheet = plate_with_flange(false);
    let dev = laid(&sheet);
    let fold = fold(&sheet, &dev, &[(PanelId::new(0), Rigid3::IDENTITY)]).unwrap();
    let material = sheet
        .panel_ids()
        .filter_map(|i| dev.panel(i).map(|f| (i, f.outline.clone())))
        .collect::<Vec<_>>();
    let [zone] = dev.zones() else {
        panic!("one zone")
    };
    let bends = vec![HoleBend {
        zone: zone.clone(),
        bent: *fold.bend(JointId::new(0)).unwrap(),
        tabs: Vec::new(),
    }];
    let at = p(HOLE_X, EDGE_Y - ba() - UP);
    // In the flange's own chart the hole is where it was drawn: UP below its start.
    let masses = hole_masses(
        &fold,
        &material,
        &bends,
        &[Circle {
            centre: at,
            radius: HOLE_R,
        }],
        T,
    )
    .unwrap();
    let [m] = masses.as_slice() else {
        panic!("one hole")
    };
    let v = PI * HOLE_R * HOLE_R * T;
    assert!((m.volume - v).abs() <= 1e-9 * v, "{} against {v}", m.volume);
    assert!(
        close(m.area, 2.0 * PI * HOLE_R * T - 2.0 * PI * HOLE_R * HOLE_R),
        "{}",
        m.area
    );
    // The base lies in z = 0..T from its edge at y = EDGE_Y on. The bend turns up about an
    // axis along x at y = EDGE_Y, z = T + R (R above the base's top face); the flange then runs
    // on in z. Its thickness fills y = EDGE_Y - R - T to EDGE_Y - R, and its tangent line is
    // at z = T + R, so the hole's middle, UP along the flange, is at
    // (HOLE_X, EDGE_Y - R - T/2, T + R + UP): SolidCraft's (30, 1.25, 12).
    let c = m.centroid;
    assert!(close(c.x, HOLE_X), "{c:?}");
    assert!(close(c.y, EDGE_Y - R - T / 2.0), "{c:?}");
    assert!(close(c.z, T + R + UP), "{c:?}");
}
