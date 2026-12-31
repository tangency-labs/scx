// Written for solidcorex. Apache-2.0.
//! PF12521: a box's front crosses a plate's slanted wall beside a corner, where the strip between the crossing and
//! the corner's upright edge is thinner than the resolution (`corner_strip`), and more is there than the strip:
//! a bore from the plate or from the box inside it, one beside it, and a second strip that shares its edges.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude};

/// The front stands this far before the plate's back.
const FRONT: f64 = -5.0e-6;
/// A bore's radius.
const BORE: f64 = 1.0e-3;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(&at, size, &Document::default()).unwrap().body
}

/// A plate 40 wide and 20 deep over the heights `z`, its back corners cut by 10 along the back and `down` at the
/// sides: the back wall slants by a tenth of `down` from `x = 10` on.
fn plate(z: [f64; 2], down: f64) -> Brep {
    let doc = Document::default();
    let ring = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0 - down],
        [30.0, 20.0],
        [10.0, 20.0],
        [0.0, 20.0 - down],
    ]
    .map(|p: [f64; 2]| Point2::new(p[0], p[1]));
    let sides = (0..6)
        .map(|i| Segment::line(ring[i], ring[(i + 1) % 6]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let at = Frame::new(Point3::new(0.0, 0.0, z[0]), Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(mm(0.0), mm(z[1] - z[0]));
    extrude(&region, &at, span, &doc).unwrap().body
}

/// A rod along y at `x`, half a millimetre under the plate's top, from `y = 17` to 23.
fn rod(x: f64) -> Brep {
    let at = Frame::new(Point3::new(x, 17.0, 9.5), Vec3::Y, Vec3::Z).unwrap();
    cylinder(&at, mm(BORE), mm(6.0), &Document::default())
        .unwrap()
        .body
}

fn done(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, cx).map(|m| m.body)
}

fn volume(b: &Brep) -> f64 {
    let within = scx_mass::RelAccuracy::new(1.0e-13).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, within, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn rounds(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count()
}

/// `body` less `tool`: its volume, its faces and how many of them are round; what is wrong with it goes to `out`.
fn cut(
    (what, body, tool): (&str, &Brep, &Brep),
    proofs: Proofs,
    out: &mut Vec<String>,
) -> Option<(f64, usize, usize)> {
    let made = match done(body, tool, BooleanOp::Subtract, proofs) {
        Ok(made) => made,
        Err(e) => {
            out.push(format!("{what}, {proofs:?}: {e}"));
            return None;
        }
    };
    let found = check(
        &made,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    if !found.is_clean() {
        out.push(format!("{what}, {proofs:?}: {found:?}"));
    }
    Some((volume(&made), made.faces().count(), rounds(&made)))
}

/// The slant is a thousandth, so the front 5e-6 before the back crosses the slanted wall 0.005 from the corner.
/// A bore of radius 0.001 inside that strip, from the plate or from the box, one 0.02 from the corner past the strip, and
/// one through the back on the corner's other side, all along y. The plate's bore stays with its round wall
/// and its volume. The box's leaves nothing standing: behind the front the plate is thinner there than the resolution.
#[test]
fn a_bore_inside_the_strip_stays() {
    let mut out = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let post = cuboid([5.0, 0.0, 10.0], [35.0, 20.0, 30.0]);
        let body = done(&plate([0.0, 10.0], 0.01), &post, BooleanOp::Union, proofs).unwrap();
        let tool = cuboid([8.0, 20.0 + FRONT, 9.0], [24.0, 28.0, 35.0]);
        let plain = cut(("no bore", &body, &tool), proofs, &mut out);
        for (x, name) in [
            (10.0 - 2.5e-3, "inside"),
            (10.0 - 2.0e-2, "past the strip"),
            (15.0, "beside the corner"),
        ] {
            let rod = rod(x);
            let bored = done(&body, &rod, BooleanOp::Subtract, proofs).unwrap();
            let holed = done(&tool, &rod, BooleanOp::Subtract, proofs).unwrap();
            let one = cut(
                (&format!("plate's bore {name}"), &bored, &tool),
                proofs,
                &mut out,
            );
            let other = cut(
                (&format!("box's bore {name}"), &body, &holed),
                proofs,
                &mut out,
            );
            let (Some(plain), Some(one), Some(other)) = (plain, one, other) else {
                continue;
            };
            let bore = PI * BORE * BORE * 3.0;
            if (plain.0 - one.0 - bore).abs() > 0.01 * bore || one.2 != 1 {
                out.push(format!(
                    "plate's bore {name}, {proofs:?}: {one:?} from {plain:?}"
                ));
            }
            if (plain.0 - other.0).abs() > 0.01 * bore || other.2 != 0 || other.1 != plain.1 {
                out.push(format!(
                    "box's bore {name}, {proofs:?}: {other:?} from {plain:?}"
                ));
            }
        }
    }
    assert!(out.is_empty(), "{}", out.join("\n"));
}

/// Two plates on each other, their slants meeting on one upright line at the corner: the front crosses both
/// slanted walls and the step between them inside the resolution. The three strips share the corner and the edges
/// of the step, so what one leaves out another could count on. The body is that of the front on the back.
/// Not at -1e-6 with the slants 1 and 0.5, which stays refused: there the crossings lie one resolution from the
/// corner and from each other, and all are one point.
#[test]
fn strips_that_share_their_edges_go_together() {
    let mut out = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for downs in [[1.0, 0.5], [0.5, 1.0], [1.0, 0.1]] {
            let [low, high] = downs;
            let body = done(
                &plate([0.0, 10.0], low),
                &plate([10.0, 20.0], high),
                BooleanOp::Union,
                proofs,
            )
            .unwrap();
            let at = |d: f64| cuboid([8.0, 20.0 + d, 9.0], [24.0, 28.0, 35.0]);
            let on = volume(&body);
            for d in [-1.5e-6, -2.0e-6, FRONT] {
                let what = format!("slants {downs:?}, {d}");
                if let Some(made) = cut((&what, &body, &at(d)), proofs, &mut out)
                    && ((made.0 - on).abs() > -d * 16.0 * 11.0 + 1.0e-7
                        || made.1 != body.faces().count())
                {
                    out.push(format!("{what}, {proofs:?}: {made:?} from {on}"));
                }
            }
        }
    }
    assert!(out.is_empty(), "{}", out.join("\n"));
}
