// Written for solidcorex. Apache-2.0.
//! Holes a cut nearly reaches (#2478): where the record of a hole must not stand, or only just may
//! (`kept_holes`). A hole beside one that is there, crossing it by 1e-4, touching it, within the
//! resolution of it and clear of it, in a plate, a cylinder, a cone cut off and to its point, a
//! ball whole and drilled through its poles, and a ring; the same far from the origin, and in a wall
//! turned or mirrored after its holes were read; two holes drawn a whole turn apart; and a hole
//! whose rim ends at a cone's tip or a ball's pole. Each result is a Full clean solid that has lost
//! what the same tool takes from the wall without the holes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Loop};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The radius of every hole.
const R: f64 = 1.2;

/// The wall left between two holes; less than nothing where they cross.
const GAPS: [f64; 5] = [-1e-4, 0.0, 3e-6, 1e-5, 2.5e-5];

fn mm(size: f64) -> Length {
    Length::from_mm(size)
}

/// The way a rod's seam runs from its axis, off the planes the holes of a wall stand in.
fn seam(along: Vec3) -> Vec3 {
    let side = along.cross(Vec3::new(0.3, -0.5, 0.8));
    side / side.length()
}

fn rod(foot: Point3, along: Vec3) -> Brep {
    let f = Frame::new(foot, along, seam(along)).unwrap();
    let rod = made::cylinder(&f, mm(R), mm(30.0), &Document::default());
    rod.unwrap().body
}

/// `run` in a context of its own, sampled: with `Proofs::Prove` the check leaves a pointed cone's
/// crossings undecided.
fn sampled<T>(run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop, doc) = (Scratch::new(), Stop::new(), Document::default());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `a` less `b`, or why not.
fn less(a: &Brep, b: &Brep) -> Result<Brep, String> {
    let done = sampled(|cx| boolean(a, b, BooleanOp::Subtract, cx));
    done.map(|d| d.body).map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let mut scratch = Scratch::new();
    let budget = &mut Budget::unlimited();
    let v = scx_mass::volume(body, accuracy, &mut scratch, budget, &Stop::new());
    v.unwrap().value
}

/// What `tool` takes from `bare`.
fn taken(bare: &Brep, tool: &Brep) -> f64 {
    volume(bare) - volume(&less(bare, tool).unwrap())
}

/// `body` less `tool`: a Full clean solid that has lost `lost`, to 1e-8 of the body. What two holes
/// 1e-4 into each other share is less. Refused only where `may_refuse`: a wall thinner than
/// the resolution, or none, between two holes in a curved wall is not always built.
fn cut(name: &str, body: &Brep, tool: &Brep, lost: f64, may_refuse: bool) -> Option<Brep> {
    let out = match less(body, tool) {
        Ok(out) => out,
        Err(e) => {
            assert!(may_refuse, "{name}: {e}");
            return None;
        }
    };
    let (was, now) = (volume(body), volume(&out));
    assert!(
        (was - lost - now).abs() <= 1e-8 * was,
        "{name}: {now} for {}",
        was - lost
    );
    let r = sampled(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert_eq!(r.class, Class::Solid, "{name}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{name}: {r:?}");
    Some(out)
}

/// A wall, and the origin it is made about.
struct Wall(&'static str, Point3);

impl Wall {
    fn body(&self) -> Brep {
        let doc = &Document::default();
        let at =
            |x: f64, z: f64| Frame::new(self.1 + Vec3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
        let cone = |top| {
            let made = made::cone(&at(0.0, 0.0), [mm(24.0), mm(top)], mm(40.0), doc);
            made.unwrap().body
        };
        let rod = |z, r, h| {
            let made = made::cylinder(&at(0.0, z), mm(r), mm(h), doc);
            made.unwrap().body
        };
        let ball = || made::sphere(&at(0.0, 0.0), mm(20.0), doc).unwrap().body;
        match self.0 {
            "plate" => {
                let made = made::block(&at(-30.0, 0.0), [60.0, 60.0, 10.0].map(mm), doc);
                made.unwrap().body
            }
            "cylinder" => rod(0.0, 20.0, 40.0),
            "cone" => cone(12.0),
            "pointed cone" => cone(0.0),
            "ball" => ball(),
            "drilled ball" => less(&ball(), &rod(-30.0, 3.0, 60.0)).unwrap(),
            _ => {
                let made = made::torus(&at(0.0, 0.0), mm(24.0), mm(8.0), doc);
                made.unwrap().body
            }
        }
    }

    /// Where a hole `degrees` round starts, which way it runs out, and the way along the wall to
    /// its side.
    fn hole(&self, degrees: f64) -> (Point3, Vec3, Vec3) {
        let a = degrees.to_radians();
        let round = Vec3::new(cos(a), sin(a), 0.0);
        let side = Vec3::new(-sin(a), cos(a), 0.0);
        match self.0 {
            "plate" => (self.1 + round * 10.0 + Vec3::Z * 5.0, Vec3::Z, side),
            "ball" | "drilled ball" => {
                let out = round * cos(0.5) - Vec3::Z * sin(0.5);
                (self.1 + out * 15.0, out, side)
            }
            "ring" => {
                let out = round * cos(0.7) - Vec3::Z * sin(0.7);
                (self.1 + round * 24.0 + out * 4.0, out, side)
            }
            _ => (self.1 + Vec3::Z * 10.0 + round * 8.0, round, Vec3::Z),
        }
    }
}

/// A hole beside the first of two, at each of `gaps`, all of it as `place` puts it.
fn beside(wall: &Wall, gaps: &[f64], place: impl Fn(Brep) -> Brep) {
    let name = wall.0;
    let mut holed = wall.body();
    for degrees in [30.0, 102.0] {
        let (foot, out, _) = wall.hole(degrees);
        holed = less(&holed, &rod(foot, out)).unwrap();
    }
    let (bare, holed) = (place(wall.body()), place(holed));
    let (foot, out, side) = wall.hole(30.0);
    // to its side, and on from the vertex its rim starts at: a touch there is at an end of its edges
    for (at, side) in [("side", side), ("seam", seam(out))] {
        for &gap in gaps {
            let tool = place(rod(foot + side * (2.0 * R + gap), out));
            let thin = name != "plate" && at == "side" && (0.0..2e-5).contains(&gap);
            let lost = taken(&bare, &tool);
            cut(
                &format!("{name}, gap {gap} at its {at}"),
                &holed,
                &tool,
                lost,
                thin,
            );
        }
    }
}

/// Where it is made, far from the origin, and turned and mirrored once its faces have been read.
fn everywhere(name: &'static str) {
    beside(&Wall(name, Point3::ORIGIN), &GAPS, |b| b);
    let few = [3e-6];
    let far = Point3::new(16384.0, -16384.0, 16384.0);
    beside(&Wall(name, far), &few, |b| b);
    let (about, axis) = (Point3::new(7.3, -4.1, 2.9), Vec3::new(0.36, 0.48, 0.8));
    for to in [
        Affine::rotation(about, axis, 0.7).unwrap(),
        Affine::reflection(about, axis).unwrap(),
    ] {
        beside(&Wall(name, Point3::ORIGIN), &few, |b| {
            for f in b.faces() {
                assert!(f.uv_box().is_some() && f.bounding_box().is_some());
            }
            let mut d = b.edit();
            d.transform(&to, &Document::default()).unwrap();
            d.finish(&Document::default()).unwrap().0
        });
    }
}

#[test]
fn a_hole_beside_a_hole_of_a_plate_takes_what_it_should() {
    everywhere("plate");
}

#[test]
fn a_hole_beside_a_hole_of_a_cylinder_takes_what_it_should() {
    everywhere("cylinder");
}

#[test]
fn a_hole_beside_a_hole_of_a_cone_takes_what_it_should() {
    everywhere("cone");
}

#[test]
fn a_hole_beside_a_hole_of_a_pointed_cone_takes_what_it_should() {
    everywhere("pointed cone");
}

#[test]
fn a_hole_beside_a_hole_of_a_ball_takes_what_it_should() {
    everywhere("ball");
}

#[test]
fn a_hole_beside_a_hole_of_a_drilled_ball_takes_what_it_should() {
    everywhere("drilled ball");
}

#[test]
fn a_hole_beside_a_hole_of_a_ring_takes_what_it_should() {
    everywhere("ring");
}

/// Two holes side by side in a cylinder, half a turn from the middle of its outline, which a slot
/// through the rim has moved off the seam: they are drawn a whole turn apart, and the second takes
/// what it should, whether it crosses the first, touches it or is clear of it.
#[test]
fn a_hole_drawn_a_turn_from_the_one_beside_it_takes_what_it_should() {
    let wall = Wall("cylinder", Point3::ORIGIN);
    let slot_at = 280.0_f64.to_radians();
    let way = Vec3::new(cos(slot_at), sin(slot_at), 0.0);
    let corner = Point3::new(0.0, 0.0, 27.0) + way * 15.0 - Vec3::Z.cross(way) * 2.0;
    let slot = made::block(
        &Frame::new(corner, Vec3::Z, way).unwrap(),
        [40.0, 4.0, 80.0].map(mm),
        &Document::default(),
    );
    let bare = less(&wall.body(), &slot.unwrap().body).unwrap();
    let (foot, out, _) = wall.hole(48.7);
    let body = less(&bare, &rod(foot, out)).unwrap();
    for gap in GAPS {
        let beside = foot + Vec3::Z.cross(out) * (2.0 * R + gap);
        let tool = rod(beside, out);
        let thin = (0.0..2e-5).contains(&gap);
        let lost = taken(&bare, &tool);
        let made = cut(&format!("gap {gap}"), &body, &tool, lost, thin);
        // two holes yet, and the angle each starts at
        if let Some(made) = made.filter(|_| gap > 2e-5) {
            let start = |foot: Point3| {
                let on_rim = |p: Point3| {
                    let d = p - foot;
                    ((d - out * d.dot(out)).length() - R).abs() < 1e-6
                };
                let of_hole = |l: &Loop<'_>| l.uses().all(|u| on_rim(u.start().point()));
                let wall = made.faces().find(|f| f.loops().len() == 3).unwrap();
                let l = wall.loops().skip(1).find(of_hole).unwrap();
                l.uses().next().unwrap().start_uv().x
            };
            let period = made.faces().find(|f| f.loops().len() == 3).unwrap();
            let period = period.surface().domain().u.period().unwrap();
            assert!((start(foot) - start(beside)).abs() > 0.5 * period);
        }
    }
}

/// A hole along the axis whose rim passes `gap` beside a cone's tip or a ball's pole, over it where
/// less than nothing, and then holes that leave it as it is or touch it.
fn at_a_pole(name: &'static str, from: f64, gaps: &[f64]) {
    let wall = Wall(name, Point3::ORIGIN);
    let bare = wall.body();
    let way = Vec3::new(cos(0.7), sin(0.7), 0.0);
    let (side, out, _) = wall.hole(30.0);
    let round = rod(side, out);
    let round = (taken(&bare, &round), round);
    for gap in gaps {
        let foot = Point3::new(0.0, 0.0, from) + way * (R + gap);
        let body = less(&bare, &rod(foot, Vec3::Z)).unwrap();
        cut(&format!("{name}, {gap}"), &body, &round.1, round.0, false);
        for apart in [0.0, 1e-3] {
            let tool = rod(foot + way * (2.0 * R + apart), Vec3::Z);
            let name = format!("{name}, {gap}, {apart} from the next");
            cut(&name, &body, &tool, taken(&bare, &tool), false);
        }
    }
}

#[test]
fn a_hole_whose_rim_ends_at_a_ball_s_pole_stays_beside_the_next() {
    at_a_pole("ball", 12.0, &[-1e-3, -1e-5, 0.0, 1e-5, 2.5e-5, 1e-3]);
}

/// Nearer the tip than this the first hole itself is refused, with none before it to keep.
#[test]
fn a_hole_whose_rim_ends_beside_a_cone_s_tip_stays_beside_the_next() {
    at_a_pole("pointed cone", 20.0, &[1e-4, 1e-3]);
}
