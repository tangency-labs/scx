// Written for solidcorex. Apache-2.0.
//! Row `PF9678`: a square tube standing on a leg under one corner, its rim rounded, then the
//! leg's foot and the tube's underside, the second blend on the first one's body as NURBS nets.
//!
//! At each inner corner of the rim the ball swings round the tube's sharp upright: a quarter of a
//! horn torus, whose net has its middle row on the axis. The Full check read that row as a pinch, on
//! the net of any such body, blended again or not.
//!
//! The volume in closed form: each edge takes `k r^2` a mm, `k = 1 - pi / 4`, and with
//! `c = 5 / 3 - pi / 2` two rounds take `c r^3` less where they mitre at an outward corner and
//! `pi / 4 c r^3` more at an inward one. The rim has four corners of each kind, the foot five and one, the
//! underside three and one.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The tube, 20 x 20 x 20 with a wall of 4 about the axis, its lower half cut away but for the
/// leg under the corner `(-x, -y)`, standing at `at` along `up`.
fn tube(at: &Frame, cx: &mut Cx<'_>) -> Brep {
    let cuboid = |lo: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
        let lo = at.to_world(Point3::from_array(lo));
        let at = Frame::new(lo, at.z().as_vec(), at.x().as_vec()).unwrap();
        block(&at, size.map(Length::from_mm), cx).unwrap().body
    };
    let mut body = cuboid([-10.0, -10.0, 0.0], [20.0; 3], cx);
    for (lo, size) in [
        ([-6.0, -6.0, -5.0], [12.0, 12.0, 30.0]),
        ([6.0, -15.0, -5.0], [20.0, 30.0, 15.0]),
        ([-15.0, 6.0, -5.0], [30.0, 20.0, 15.0]),
    ] {
        let tool = cuboid(lo, size, cx);
        body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    body
}

/// The rim's eight edges, by a point on each.
const RIM: [[f64; 3]; 8] = [
    [-10.0, 0.0, 20.0],
    [10.0, 0.0, 20.0],
    [0.0, -10.0, 20.0],
    [0.0, 10.0, 20.0],
    [-6.0, 0.0, 20.0],
    [6.0, 0.0, 20.0],
    [0.0, -6.0, 20.0],
    [0.0, 6.0, 20.0],
];

/// The foot's six and the underside's six.
const LOW: [[f64; 3]; 12] = [
    [-10.0, -2.0, 0.0],
    [-2.0, -10.0, 0.0],
    [-6.0, 0.0, 0.0],
    [0.0, -6.0, 0.0],
    [-8.0, 6.0, 0.0],
    [6.0, -8.0, 0.0],
    [0.0, 10.0, 10.0],
    [10.0, 0.0, 10.0],
    [-10.0, 8.0, 10.0],
    [8.0, -10.0, 10.0],
    [6.0, 0.0, 10.0],
    [0.0, 6.0, 10.0],
];

fn edges_at(body: &Brep, at: &Frame, points: &[[f64; 3]]) -> Vec<EdgeId> {
    points
        .iter()
        .map(|&p| {
            let p = at.to_world(Point3::from_array(p));
            let on = |e: &scx_brep::Edge<'_>| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=256_u32).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 256.0;
                    curve.point(t).distance(p) < 0.05
                })
            };
            let found: Vec<EdgeId> = body.edges().filter(on).map(scx_brep::Edge::id).collect();
            assert_eq!(found.len(), 1, "{p:?}: {found:?}");
            found[0]
        })
        .collect()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64, cx: &mut Cx<'_>) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let done = blend_with(body, &[ask], &BlendOptions::default(), cx);
    done.map(|b| b.done.body).map_err(|e| e.to_string())
}

/// What is wrong with `body`, whose volume is `truth` within `within`.
fn wrong(body: &Brep, [truth, within]: [f64; 2], cx: &mut Cx<'_>) -> Option<String> {
    let v = volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let check = scx_check::check(body, cx, Scope::Full).unwrap();
    let clean = check.list.is_empty() && check.undecided.is_empty();
    (!clean || (v - truth).abs() > within).then(|| {
        let kinds: Vec<String> = check.list.iter().map(|f| format!("{f:?}")).collect();
        format!(
            "volume {v:.9} for {truth:.9}, {kinds:?}, {} open",
            check.undecided.len()
        )
    })
}

/// Both rounds in either order, the second on the first one's body as it is and as nets with
/// promotion off; and that body's nets before it. A round made on nets is itself a net fitted within
/// `5e-6`, so its volume is held to that times its area, a quarter circle along its edges.
#[test]
fn a_tube_rounded_above_and_below_is_clean_on_nets_as_on_planes() {
    let doc = Document::default();
    let stop = Stop::new();
    let on = Settings::new().with_proofs(Proofs::Sample);
    let off = on.with_geometry_promotion_disabled(true);
    let (k, c) = (1.0 - FRAC_PI_4, 5.0 / 3.0 - FRAC_PI_2);
    let rim = |r: f64| k * r * r * 128.0 - 4.0 * k * c * r * r * r;
    let low = |r: f64| k * r * r * 136.0 - (8.0 - FRAC_PI_2) * c * r * r * r;
    let mut faults = Vec::new();
    let (top, foot) = (2.0, 1.0);
    let at = Point3::new(150.0, -70.0, 30.0);
    let at = Frame::new(at, Vec3::new(0.2, -0.3, 0.9), Vec3::X).unwrap();
    let (mut plain, mut nets) = (Scratch::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &on, &mut plain, &stop, &NoTrace);
    let cn = &mut Cx::new(&doc, &off, &mut nets, &stop, &NoTrace);
    let body = tube(&at, cx);
    // 256 mm2 of tube 10 high on a leg of 112 mm2, 10 high
    let bare = 2560.0 + 1120.0;
    let above = (top, &RIM[..], rim(top), 128.0);
    let below = (foot, &LOW[..], low(foot), 136.0);
    for ((r1, e1, t1, _), (r2, e2, t2, long)) in [(above, below), (below, above)] {
        let first = round(&body, edges_at(&body, &at, e1), r1, cx).unwrap();
        let twin = scx_bodyq::nurbs_twin(&first, &[]).unwrap().body;
        let next = edges_at(&first, &at, e2);
        let (one, both) = ([bare - t1, 1e-6], [bare - t1 - t2, 1e-6]);
        let fitted = [bare - t1 - t2, 5e-6 * FRAC_PI_2 * r2 * long];
        for (of, b, truth) in [
            ("first", Ok(first.clone()), one),
            ("its nets", Ok(twin.clone()), one),
            ("second", round(&first, next.clone(), r2, cx), both),
            ("second on nets", round(&twin, next, r2, cn), fitted),
        ] {
            let fault = match b {
                Ok(b) => wrong(&b, truth, cn),
                Err(e) => Some(e),
            };
            if let Some(f) = fault {
                faults.push(format!("{r1} then {r2}, {of}: {f}"));
            }
        }
    }
    assert!(faults.is_empty(), "{} {faults:#?}", faults.len());
}
