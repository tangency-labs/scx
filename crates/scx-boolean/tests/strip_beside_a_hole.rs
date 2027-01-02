// Written for solidcorex. Apache-2.0.
//! A strip of a plate exactly the resolution wide, between a boss and a square hole (#3964). What is
//! thinner than the resolution goes, what is exactly that wide stays: the boss's wall is not pulled
//! onto the hole's, in either order of the bodies, turned, 4 m out, and with every face a net.
//! Volumes and counts by hand.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

const ZONE: f64 = 1e-5;
/// The faces, edges and vertices of a plate with a square hole and a boss on it, apart; and of a
/// plate with two holes, or a block.
const APART: [usize; 3] = [15, 36, 24];
const HOLES: [usize; 3] = [14, 36, 24];
const BLOCK: [usize; 3] = [6, 12, 8];

/// Where the part stands, and whether its faces are nets.
struct Place {
    at: Frame,
    nets: bool,
    /// How far a volume may be off by the rounding of the places.
    slack: f64,
}

impl Place {
    /// Along the axes and turned, at the origin and 4 m out.
    fn all() -> Vec<Self> {
        let mut out = Vec::new();
        for (o, slack) in [([0.0; 3], 1e-9), ([2300.0, -2300.0, 2300.0], 1e-7)] {
            for (z, x) in [
                ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                ([2.0, -1.0, 2.0], [1.0, 2.0, 0.0]),
            ] {
                let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
                let at = Frame::new(Point3::ORIGIN + v(o), v(z), v(x)).unwrap();
                out.extend([false, true].map(|nets| Self { at, nets, slack }));
            }
        }
        out
    }

    /// The frame at `p` of this one, its axes the same.
    fn frame(&self, p: [f64; 3]) -> Frame {
        let f = &self.at;
        let axes = [f.x(), f.y(), f.z()].map(UnitVec3::as_vec);
        let at = (axes.iter().zip(p)).fold(f.origin(), |q, (a, t)| q + *a * t);
        Frame::new(at, f.z().as_vec(), f.x().as_vec()).unwrap()
    }

    fn cuboid(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let ([ax, ay, az], [bx, by, bz]) = (lo, hi);
        let size = [bx - ax, by - ay, bz - az].map(Length::from_mm);
        let body = block(&self.frame(lo), size, &Document::default());
        body.unwrap().body
    }

    fn rod(&self, foot: [f64; 3], r: f64, h: f64) -> Brep {
        let [r, h] = [r, h].map(Length::from_mm);
        let body = cylinder(&self.frame(foot), r, h, &Document::default());
        body.unwrap().body
    }

    /// `body`, its flat faces nets where the place asks for them.
    fn faced(&self, body: &Brep) -> Brep {
        if !self.nets {
            return body.clone();
        }
        let mut d = body.edit();
        for f in body.faces() {
            if matches!(f.surface(), Surface::Plane(_)) {
                let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
                d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
            }
        }
        d.finish(&Document::default()).unwrap().0
    }

    /// A plate 60 x 60 x 4 with a hole from `x` to 30, over `y`.
    fn plate(&self, x: f64, y: [f64; 2]) -> Brep {
        let plate = self.cuboid([-20.0, -20.0, 0.0], [40.0, 40.0, 4.0]);
        let tool = self.cuboid([x, y[0], -1.0], [30.0, y[1], 5.0]);
        made(&plate, &tool, BooleanOp::Subtract, Proofs::Prove).unwrap()
    }

    /// `a` and `b` give a body with `counts` and `volume` that the Full check finds nothing in; the
    /// same in the other order, but for a cut.
    fn gives(
        &self,
        [a, b]: [&Brep; 2],
        op: BooleanOp,
        (counts, by_hand): ([usize; 3], f64),
        what: &str,
    ) {
        let (a, b) = (&self.faced(a), &self.faced(b));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (order, [a, b]) in [[a, b], [b, a]].into_iter().enumerate() {
                if op == BooleanOp::Subtract && order == 1 {
                    continue;
                }
                let what = format!("{what}, {op:?} {order}, nets {}, {:?}", self.nets, self.at);
                let body = made(a, b, op, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(numbers(&body), counts, "{what}");
                let got = size(&body);
                assert!(
                    (got - by_hand).abs() < self.slack,
                    "{what}: volume {got}, by hand {by_hand}"
                );
                let mut cx = PlainCx::new();
                let found = check(&body, &mut cx.cx(&Document::default()), Scope::Full).unwrap();
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{what}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
            }
        }
    }
}

fn made(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn numbers(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn size(b: &Brep) -> f64 {
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let accuracy = RelAccuracy::new(1e-13).unwrap();
    let got = volume(b, accuracy, &mut Scratch::default(), budget, &stop);
    got.unwrap().value
}

/// The hole reaches past the boss on both sides, is as wide, narrower, or passes one corner of it.
const HOLE_SPANS: [[f64; 2]; 4] = [[-5.0, 15.0], [0.0, 10.0], [3.0, 7.0], [5.0, 15.0]];

/// The plate's volume, its hole from `x` to 30 over `y`.
fn plate_volume(x: f64, y: [f64; 2]) -> f64 {
    60.0 * 60.0 * 4.0 - (30.0 - x) * (y[1] - y[0]) * 4.0
}

/// A 10 mm boss on the plate, or let 2 into it, beside a hole the resolution off its wall.
#[test]
fn a_boss_beside_a_hole_keeps_the_strip_between_them() {
    for place in Place::all() {
        for y in HOLE_SPANS {
            for wide in [1.0, 1.0001] {
                let x = 10.0 + wide * ZONE;
                let (plate, solid) = (place.plate(x, y), plate_volume(x, y));
                for foot in [4.0, 2.0] {
                    let what = format!("hole over {y:?}, {wide} of the resolution, foot {foot}");
                    let boss = place.cuboid([0.0, 0.0, foot], [10.0, 10.0, 14.0]);
                    let shared = 100.0 * (4.0 - foot);
                    let joined = solid + 100.0 * (14.0 - foot) - shared;
                    let two = [&plate, &boss];
                    place.gives(two, BooleanOp::Union, (APART, joined), &what);
                    if foot < 4.0 {
                        place.gives(two, BooleanOp::Intersect, (BLOCK, shared), &what);
                        place.gives(two, BooleanOp::Subtract, (APART, solid - shared), &what);
                        let rest = [&boss, &plate];
                        place.gives(rest, BooleanOp::Subtract, (BLOCK, 1000.0), &what);
                    }
                }
                let what = format!("hole over {y:?}, {wide} of the resolution, a second hole");
                let tool = place.cuboid([0.0, 0.0, -1.0], [10.0, 10.0, 5.0]);
                let two = [&plate, &tool];
                place.gives(two, BooleanOp::Subtract, (HOLES, solid - 400.0), &what);
            }
        }
    }
}

/// A strip along two sides of the boss that meet at its corner, and one either side of it.
#[test]
fn strips_on_two_sides_of_a_boss_stay() {
    for place in Place::all() {
        let near = 10.0 + ZONE;
        let cut = |body: &Brep, lo, hi| {
            let tool = place.cuboid(lo, hi);
            made(body, &tool, BooleanOp::Subtract, Proofs::Prove).unwrap()
        };
        let plate = place.plate(near, [-5.0, 30.0]);
        let solid = plate_volume(near, [-5.0, 30.0]);
        // round the corner: the second cut is open to the first
        let corner = cut(&plate, [-5.0, near, -1.0], [20.0, 30.0, 5.0]);
        let less = (near + 5.0) * (30.0 - near) * 4.0;
        // the other side
        let both = cut(&plate, [-15.0, 2.0, -1.0], [-ZONE, 8.0, 5.0]);
        let slot = (15.0 - ZONE) * 6.0 * 4.0;
        for (body, volume, counts, what) in [
            (&corner, solid - less, [17, 42, 28], "round the corner"),
            (&both, solid - slot, [19, 48, 32], "on both sides"),
        ] {
            for foot in [4.0, 2.0] {
                let boss = place.cuboid([0.0, 0.0, foot], [10.0, 10.0, 14.0]);
                let hand = (counts, volume + 1000.0);
                place.gives([body, &boss], BooleanOp::Union, hand, what);
            }
        }
    }
}

/// A pocket leaves a wall or a floor the resolution thick.
#[test]
fn a_wall_and_a_floor_the_resolution_thick_stay() {
    for place in Place::all() {
        let body = place.cuboid([0.0; 3], [10.0; 3]);
        let wall = place.cuboid([2.0, 2.0, 2.0], [10.0 - ZONE, 8.0, 12.0]);
        let cut = (8.0 - ZONE) * 6.0 * 8.0;
        let hand = ([11, 24, 16], 1000.0 - cut);
        place.gives([&body, &wall], BooleanOp::Subtract, hand, "a wall");
        let floor = place.cuboid([2.0, 2.0, ZONE], [7.0, 8.0, 12.0]);
        let hand = ([11, 24, 16], 1000.0 - 30.0 * (10.0 - ZONE));
        place.gives([&body, &floor], BooleanOp::Subtract, hand, "a floor");
        let round = place.rod([5.0, 5.0, ZONE], 3.0, 12.0);
        let hole = core::f64::consts::PI * 9.0 * (10.0 - ZONE);
        let hand = ([8, 15, 10], 1000.0 - hole);
        place.gives([&body, &round], BooleanOp::Subtract, hand, "a round floor");
    }
}

/// Thinner than the resolution, the strip goes as before: the boss's wall is the hole's.
#[test]
fn a_thinner_strip_goes() {
    for place in Place::all().into_iter().filter(|p| !p.nets) {
        for wide in [0.5, 0.9999] {
            let plate = place.plate(10.0 + wide * ZONE, [-5.0, 15.0]);
            let boss = place.cuboid([0.0, 0.0, 4.0], [10.0, 10.0, 14.0]);
            let body = made(&plate, &boss, BooleanOp::Union, Proofs::Prove).unwrap();
            assert_eq!(numbers(&body), [14, 36, 24], "{wide}, {:?}", place.at);
        }
    }
}

/// The look for the strip is paid for: the work reported is what the join needs, and a stop is heard.
#[test]
fn a_join_beside_a_strip_needs_the_work_it_reports() {
    for place in Place::all() {
        let plate = place.faced(&place.plate(10.0 + ZONE, [-5.0, 15.0]));
        let boss = place.faced(&place.cuboid([0.0, 0.0, 4.0], [10.0, 10.0, 14.0]));
        let run = |mut cx: PlainCx| {
            let doc = Document::default();
            boolean(&plate, &boss, BooleanOp::Union, &mut cx.cx(&doc)).map(|d| d.report.work)
        };
        let work = run(PlainCx::new()).unwrap();
        assert_eq!(run(PlainCx::with_budget(work)).unwrap(), work);
        let short = run(PlainCx::with_budget(work - 1));
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
    }
}
