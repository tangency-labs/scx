// Written for solidcorex. Apache-2.0.
//! Two holes side by side that touch, through a cylinder, a cone, a ball and a ring, with the holes'
//! seams turned all the way round (`fitted_touch`). The first hole's rim is a fitted curve, and the
//! place on it nearest to the second hole's wall says little of where along it the two touch: the
//! corner was put up to 3e-5 mm along the wall from the touch. At some seams the cut was then
//! refused, and at others the body was built with that corner. The corner is where the line the two
//! holes touch along crosses the wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The radius of every hole.
const R: f64 = 1.2;

fn mm(size: f64) -> Length {
    Length::from_mm(size)
}

fn under<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop, doc) = (Scratch::new(), Stop::new(), Document::default());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn less(a: &Brep, b: &Brep, proofs: Proofs) -> Result<Brep, String> {
    let done = under(proofs, |cx| boolean(a, b, BooleanOp::Subtract, cx));
    done.map(|d| d.body).map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let budget = &mut Budget::unlimited();
    let v = scx_mass::volume(body, accuracy, &mut Scratch::new(), budget, &Stop::new());
    v.unwrap().value
}

/// Where the wall stands: its axis is `z`.
fn upright() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// Far out, and square to no axis.
fn far() -> Frame {
    let z = Vec3::new(2.0, -3.0, 6.0) / 7.0;
    let x = Vec3::new(3.0, 6.0, 2.0) / 7.0;
    Frame::new(Point3::new(700.0, -400.0, 300.0), z, x).unwrap()
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Wall {
    Cylinder,
    Cone,
    Ball,
    Ring,
}

impl Wall {
    fn body(self, f: &Frame) -> Brep {
        let doc = &Document::default();
        match self {
            Self::Cylinder => made::cylinder(f, mm(20.0), mm(40.0), doc).unwrap().body,
            Self::Cone => {
                let made = made::cone(f, [mm(24.0), mm(12.0)], mm(40.0), doc);
                made.unwrap().body
            }
            Self::Ball => made::sphere(f, mm(20.0), doc).unwrap().body,
            Self::Ring => made::torus(f, mm(24.0), mm(8.0), doc).unwrap().body,
        }
    }

    /// The height the first hole is at, and how far out from the axis both start.
    const fn start(self) -> (f64, f64) {
        match self {
            Self::Cylinder | Self::Cone => (10.0, 8.0),
            Self::Ball => (3.0, 8.0),
            Self::Ring => (1.0, 24.0),
        }
    }

    /// How far the place `rho` from the axis and `z` along it is from the wall.
    fn off(self, rho: f64, z: f64) -> f64 {
        let ball = |r: f64, big: f64| (r * r + z * z).sqrt() - big;
        match self {
            Self::Cylinder => rho - 20.0,
            Self::Cone => (rho - 24.0 + 0.3 * z) / 1.09_f64.sqrt(),
            Self::Ball => ball(rho, 20.0),
            Self::Ring => ball(rho - 24.0, 8.0),
        }
    }
}

/// Two holes through one wall, one over the other or `beside` it, their seams `seam` degrees round.
struct Pair {
    wall: Wall,
    at: Frame,
    beside: bool,
    seam: f64,
}

impl Pair {
    /// The way out, the way from the first hole to the second, and the first's foot.
    fn place(&self) -> (Vec3, Vec3, Point3) {
        let f = &self.at;
        let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let a = 30.0_f64.to_radians();
        let out = x * cos(a) + y * sin(a);
        let (up, from) = self.wall.start();
        let way = if self.beside { z.cross(out) } else { z };
        (out, way, f.origin() + z * up + out * from)
    }

    /// A rod where the first hole is, `by` along the way to the second.
    fn rod(&self, by: f64) -> Brep {
        let (out, way, foot) = self.place();
        let (s, z) = (self.seam.to_radians(), self.at.z().as_vec());
        let x = z * cos(s) + z.cross(out) * sin(s);
        let f = Frame::new(foot + way * by, out, x).unwrap();
        let rod = made::cylinder(&f, mm(R), mm(30.0), &Document::default());
        rod.unwrap().body
    }

    /// How far the corner of `body` nearest to the touch is from it: from the line the first hole
    /// has on the side of the second, and from the wall.
    fn corner(&self, body: &Brep) -> f64 {
        let (out, way, foot) = self.place();
        let on = foot + way * R;
        let off = |p: Point3| {
            let w = p - on;
            let line = (w - out * w.dot(out)).length();
            let v = p - self.at.origin();
            let z = v.dot(self.at.z().as_vec());
            let rho = (v - self.at.z().as_vec() * z).length();
            line.max(self.wall.off(rho, z).abs())
        };
        let all = body.vertices().map(|v| off(v.point()));
        all.fold(f64::INFINITY, f64::min)
    }
}

/// The seams, in degrees: on every wall some were refused, and some built with the corner off.
const SEAMS: [f64; 5] = [25.1, 40.1, 130.1, 235.1, 325.1];

/// `body` is a solid the Full check finds nothing in.
fn full_clean(body: &Brep, name: &str) {
    let r = under(Proofs::Sample, |cx| scx_check::check(body, cx, Scope::Full));
    let r = r.unwrap();
    assert_eq!(r.class, Class::Solid, "{name}: {r:?}");
    assert!(r.list.is_empty(), "{name}: {r:?}");
}

/// Every pair of holes in `wall`, the second as far past touching the first as each of `gaps`: a solid
/// that has lost what each hole takes alone, its corner at the touch; the first of them Full clean.
fn holes(wall: Wall, at: &Frame, seams: &[f64], gaps: &[f64]) {
    let whole = wall.body(at);
    let was = volume(&whole);
    for beside in [false, true] {
        for &seam in seams {
            let pair = Pair {
                wall,
                at: *at,
                beside,
                seam,
            };
            let first = less(&whole, &pair.rod(0.0), Proofs::Sample).unwrap();
            for &gap in gaps {
                let name = format!("{wall:?}, beside {beside}, seam {seam}, gap {gap}");
                let second = pair.rod(2.0 * R + gap);
                let out = less(&first, &second, Proofs::Sample);
                let out = out.unwrap_or_else(|e| panic!("{name}: {e}"));
                let corner = pair.corner(&out);
                assert!(corner <= gap.abs() + 1e-9, "{name}: {corner:e} off");
                let alone = less(&whole, &second, Proofs::Sample).unwrap();
                let want = volume(&first) + volume(&alone) - was;
                let now = volume(&out);
                assert!(
                    (now - want).abs() <= 1e-8 * was,
                    "{name}: {now}, not {want}"
                );
                // the body is one shape at every seam, and this is most of the test's time
                if seams.first() != Some(&seam) || gaps.first() != Some(&gap) {
                    continue;
                }
                full_clean(&out, &name);
            }
        }
    }
}

#[test]
fn two_holes_touch_in_a_cylinder() {
    holes(Wall::Cylinder, &upright(), &SEAMS, &[0.0, -1e-6, 3e-6]);
}

#[test]
fn two_holes_touch_in_a_cone() {
    holes(Wall::Cone, &upright(), &SEAMS, &[0.0, 3e-6]);
}

#[test]
fn two_holes_touch_in_a_ball() {
    holes(Wall::Ball, &upright(), &SEAMS, &[0.0, 3e-6]);
}

#[test]
fn two_holes_touch_in_a_ring() {
    holes(Wall::Ring, &upright(), &[130.1, 235.1], &[0.0]);
}

#[test]
fn two_holes_touch_far_out_and_leaning() {
    holes(Wall::Cylinder, &far(), &SEAMS, &[0.0]);
}

/// The fitted rim on the second operand: the post with one hole, in a block with the other.
#[test]
fn a_hole_in_a_block_touches_a_hole_in_the_post_it_holds() {
    let (at, doc) = (upright(), &Document::default());
    let whole = Wall::Cylinder.body(&at);
    let corner = Frame::new(Point3::new(-50.0, -50.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&corner, [100.0, 100.0, 60.0].map(mm), doc);
    let block = block.unwrap().body;
    for seam in SEAMS {
        let pair = Pair {
            wall: Wall::Cylinder,
            at,
            beside: false,
            seam,
        };
        let second = pair.rod(2.0 * R);
        let first = less(&whole, &pair.rod(0.0), Proofs::Sample).unwrap();
        let holed = less(&block, &second, Proofs::Sample).unwrap();
        let out = under(Proofs::Sample, |cx| {
            boolean(&holed, &first, BooleanOp::Intersect, cx)
        });
        let out = out.unwrap_or_else(|e| panic!("seam {seam}: {e:?}")).body;
        let off = pair.corner(&out);
        assert!(off <= 1e-9, "seam {seam}: {off:e} off");
        let alone = less(&whole, &second, Proofs::Sample).unwrap();
        let want = volume(&first) + volume(&alone) - volume(&whole);
        let now = volume(&out);
        assert!((now - want).abs() <= 1e-8 * want, "seam {seam}: {now}");
    }
}

/// The second hole's own seam at the touch, or beside it by less than the resolution: the corner is
/// then on that seam.
#[test]
fn two_holes_touch_beside_the_second_ones_seam() {
    let whole = Wall::Cylinder.body(&upright());
    let was = volume(&whole);
    for (seam, by) in SEAMS
        .into_iter()
        .flat_map(|s| [0.0, 1e-4, 4e-4].map(|by| (s, by)))
    {
        let hole = |seam| Pair {
            wall: Wall::Cylinder,
            at: upright(),
            beside: false,
            seam,
        };
        let name = format!("seam {seam}, by {by}");
        let (one, two) = (hole(seam), hole(180.0 + by));
        let second = two.rod(2.0 * R);
        let first = less(&whole, &one.rod(0.0), Proofs::Sample).unwrap();
        let out = less(&first, &second, Proofs::Sample);
        let out = out.unwrap_or_else(|e| panic!("{name}: {e}"));
        let corner = one.corner(&out);
        assert!(corner <= 1e-5, "{name}: {corner:e} off");
        let alone = less(&whole, &second, Proofs::Sample).unwrap();
        let (now, want) = (volume(&out), volume(&first) + volume(&alone) - was);
        assert!(
            (now - want).abs() <= 1e-8 * was,
            "{name}: {now}, not {want}"
        );
    }
}

/// The second hole of a pair on every part of its budget: what the whole cut takes is enough, and any
/// grant short of it ends the cut as out of budget, never as a body with its corner elsewhere.
#[test]
fn a_cut_short_of_budget_is_no_body() {
    let hole = Pair {
        wall: Wall::Cylinder,
        at: upright(),
        beside: false,
        seam: 130.1,
    };
    let whole = Wall::Cylinder.body(&upright());
    let first = less(&whole, &hole.rod(0.0), Proofs::Sample).unwrap();
    let second = hole.rod(2.0 * R);
    let doc = Document::default();
    let cut = |limit: u64| {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&first, &second, BooleanOp::Subtract, cx)
    };
    let work = cut(u64::MAX).unwrap().report.work;
    let exact = cut(work).unwrap();
    assert!(hole.corner(&exact.body) <= 1e-9);
    let step = usize::try_from(work / 60 + 1).unwrap();
    for limit in (0..work).step_by(step).chain([work - 1]) {
        let e = cut(limit).unwrap_err();
        assert!(
            matches!(e, scx_boolean::BooleanError::Exhausted { .. }),
            "{limit} of {work}: {e:?}"
        );
    }
}

/// The place of the touch on the fitted rim is owed as a proof by the rim's pieces that end there, with
/// what they owed before, whichever way the second hole is cut.
#[test]
fn the_rim_owes_the_proof_of_the_touch() {
    let pair = Pair {
        wall: Wall::Cylinder,
        at: upright(),
        beside: true,
        seam: 40.1,
    };
    let whole = Wall::Cylinder.body(&upright());
    let first = less(&whole, &pair.rod(0.0), Proofs::Sample).unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let out = less(&first, &pair.rod(2.0 * R), proofs).unwrap();
        let (out_of, way, foot) = pair.place();
        let on = |p: Point3| {
            let w = p - (foot + way * R);
            (w - out_of * w.dot(out_of)).length() < 1e-6
        };
        let owing = out.edges().filter(|e| {
            let owes = |r: &scx_num::cert::Recorded| {
                let mut debts = r.basis.debts().sampled();
                debts.any(|d| d == Owed::NurbsEdgeFoot)
            };
            [e.start(), e.end()].iter().any(|v| on(v.point())) && e.accuracy().is_some_and(owes)
        });
        assert_eq!(owing.count(), 2, "{proofs:?}");
    }
}

/// Holes a gap apart that is under the resolution: the fitted rim passes the second hole's wall farther off
/// than the resolution, and the two walls touch all the same.
#[test]
fn two_holes_nearly_the_resolution_apart_touch() {
    for wall in [Wall::Cylinder, Wall::Cone, Wall::Ball] {
        holes(wall, &upright(), &SEAMS[1..4], &[9e-6, 9.9999e-6]);
    }
    holes(Wall::Ring, &upright(), &SEAMS[2..3], &[9e-6]);
    holes(Wall::Cylinder, &far(), &SEAMS[1..2], &[9e-6]);
}

/// The same with the first hole's rim proved, on every wall.
#[test]
fn two_holes_nearly_the_resolution_apart_touch_at_a_proved_rim() {
    for wall in [Wall::Cylinder, Wall::Cone, Wall::Ball, Wall::Ring] {
        let whole = wall.body(&upright());
        for (seam, beside) in [(40.1, false), (130.1, true)] {
            let pair = Pair {
                wall,
                at: upright(),
                beside,
                seam,
            };
            let name = format!("{wall:?}, beside {beside}, seam {seam}");
            let first = less(&whole, &pair.rod(0.0), Proofs::Prove).unwrap();
            let second = pair.rod(2.0 * R + 9e-6);
            let out = less(&first, &second, Proofs::Sample);
            let out = out.unwrap_or_else(|e| panic!("{name}: {e}"));
            let corner = pair.corner(&out);
            assert!(corner <= 9e-6 + 1e-9, "{name}: {corner:e} off");
            let alone = less(&whole, &second, Proofs::Sample).unwrap();
            let (now, was) = (volume(&out), volume(&whole));
            let want = volume(&first) + volume(&alone) - was;
            assert!(
                (now - want).abs() <= 1e-8 * was,
                "{name}: {now}, not {want}"
            );
            full_clean(&out, &name);
        }
    }
}

/// Past the resolution there is a wall between them: no corner is made at the place.
#[test]
fn two_holes_past_the_resolution_apart_do_not_touch() {
    let whole = Wall::Cylinder.body(&upright());
    let was = volume(&whole);
    for (seam, gap) in SEAMS
        .into_iter()
        .flat_map(|s| [1.0001e-5, 1.1e-5, 1.6e-5].map(|g| (s, g)))
    {
        let pair = Pair {
            wall: Wall::Cylinder,
            at: upright(),
            beside: false,
            seam,
        };
        let name = format!("seam {seam}, gap {gap}");
        let second = pair.rod(2.0 * R + gap);
        let first = less(&whole, &pair.rod(0.0), Proofs::Sample).unwrap();
        let out = less(&first, &second, Proofs::Sample);
        let out = out.unwrap_or_else(|e| panic!("{name}: {e}"));
        let corner = pair.corner(&out);
        assert!(corner > 1e-3, "{name}: a corner {corner:e} off");
        let alone = less(&whole, &second, Proofs::Sample).unwrap();
        let (now, want) = (volume(&out), volume(&first) + volume(&alone) - was);
        assert!(
            (now - want).abs() <= 1e-8 * was,
            "{name}: {now}, not {want}"
        );
    }
}
