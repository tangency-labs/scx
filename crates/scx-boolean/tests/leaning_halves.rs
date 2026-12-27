// Written for solidcorex. Apache-2.0.
//! Two leaning cylinders that end on one plane, one under it and one over it, and lap over each other
//! there by the resolution or half of it (PF10253). Their walls lie on either side of the plane but for
//! that lap, in which they cross along a line from the one's rim to the other's. The line is traced: its
//! two ends, which the rims alone show, are not one point.
//!
//! Two rods of radius 5 whose rims cross at a small angle lap by 3e-6 there, and cross along a line of
//! 3e-5: longer than the resolution, though both rims are within 3e-6 of each other beside it.
//!
//! **Expected.** A cylinder of radius `r` along `(x, y, 10)` between two planes 10 apart across `z` holds
//! `pi r^2 sqrt(x^2 + y^2 + 100)`. The union holds the two and less than the lap over the smaller rim.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_bodyq::{RimsKnown, meet_at_rims_on_a_plane, rims_show};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Face};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

/// A cylinder: its radius, how far it leans along x and y over 10, and where its axis meets the plane.
#[derive(Debug, Clone, Copy)]
struct Rod {
    r: f64,
    lean: [f64; 2],
    at: [f64; 2],
}

impl Rod {
    /// The part of it over the 10 from `z` up.
    fn from(self, z: f64) -> Brep {
        let doc = Document::default();
        let mm = Length::from_mm;
        let ([x, y], [u, v]) = (self.at, self.lean);
        let up = Vec3::new(u, v, 10.0);
        let long = 40.0;
        let foot = Point3::new(x, y, 0.0) - up * (0.5 * long / up.length());
        let frame = Frame::new(foot, up, Vec3::X).unwrap();
        let rod = cylinder(&frame, mm(self.r), mm(long), &doc).unwrap().body;
        let slab = Frame::new(Point3::new(-40.0, -40.0, z), Vec3::Z, Vec3::X).unwrap();
        let slab = block(&slab, [mm(80.0), mm(80.0), mm(10.0)], &doc);
        run(&rod, &slab.unwrap().body, BooleanOp::Intersect)
    }

    /// Its volume over 10 across the plane.
    fn volume(self) -> f64 {
        let [u, v] = self.lean;
        PI * self.r * self.r * (u * u + v * v + 100.0).sqrt()
    }
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let made = boolean(a, b, op, &mut PlainCx::new().cx(&doc));
    made.unwrap_or_else(|e| panic!("{op:?}: {e}")).body
}

/// The union of `under` and `over`, both ways round: a solid with no finding, whose volume is what the two
/// hold less what they share, no more than `most`.
fn united(under: &Brep, over: &Brep, (whole, most): (f64, f64), name: &str) {
    let doc = Document::default();
    for (one, other) in [(under, over), (over, under)] {
        let body = run(one, other, BooleanOp::Union);
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{name}");
        assert!(found.list.is_empty(), "{name}: {:?}", found.list);
        let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap());
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let volume = mass(&body, &spec, &mut scratch, &mut budget, &Stop::new());
        let short = whole - volume.unwrap().volume;
        assert!(-1e-8 < short && short < most + 1e-8, "{name}: {short}");
    }
}

fn wall(body: &Brep) -> Face<'_> {
    let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    body.faces().find(round).unwrap()
}

/// That each common point of the two walls is told to be beside a rim, and that the rims are not told to
/// show them all, though every edge were found along the other wall.
fn not_shown(under: &Brep, over: &Brep) {
    for (one, other) in [(under, over), (over, under)] {
        let ask = [wall(one), wall(other)];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let near = meet_at_rims_on_a_plane(ask[0], ask[1], 1e-5, &mut budget, &stop).unwrap();
        assert!(near.is_some_and(|d| d <= 1e-5), "{near:?}");
        let known = RimsKnown {
            cuts: &[],
            lies: &|_, _, _, _| Ok(Some(0.0)),
        };
        let shown = rims_show(ask[0], ask[1], 1e-5, known, &mut budget, &stop).unwrap();
        assert_eq!(shown, None);
    }
}

#[test]
fn rods_whose_rims_cross_at_a_small_angle_are_traced_and_united() {
    let s = 1.0064_f64.sqrt();
    let a = Rod {
        r: 5.0,
        lean: [0.0; 2],
        at: [0.0; 2],
    };
    let b = Rod {
        r: 5.0,
        lean: [1.0, 0.0],
        at: [4.0 + 4.04 / s - 0.0001, 3.0 + 3.0 / s],
    };
    let lap = 3e-6;
    let (under, over) = (a.from(-10.0), b.from(-lap));
    not_shown(&under, &over);
    let most = lap * a.volume().min(b.volume()) / 10.0;
    united(&under, &over, (a.volume() + b.volume(), most), "rods of 5");
}

/// Two rods far up, whose lap is less than what the coordinates tell there: `g = 2^-26` at a height of
/// 65536, both cuts exact. The rims do not meet at all. The lower rim is clear of the upper wall at its
/// height, and the upper rim, `g` lower, crosses the lower wall twice, 1.2e-4 apart: the walls cross from
/// the one place to the other. No reading of the rims' heights may leave that out.
#[test]
fn rods_far_up_that_lap_by_less_than_their_rounding_are_not_told_apart_by_height() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let (h, g) = (65536.0, 1.0 / f64::from(1 << 26));
    let c = 5.0 + 5.0 * 1.01_f64.sqrt() + 0.05 * g;
    let part = |x: f64, lean: f64, z: f64| {
        let up = Vec3::new(lean, 0.0, 1.0);
        let foot = Point3::new(x, 0.0, h) - up * 20.0;
        let frame = Frame::new(foot, up, Vec3::Y).unwrap();
        let rod = cylinder(&frame, mm(5.0), mm(40.0), &doc).unwrap().body;
        let slab = Frame::new(Point3::new(-40.0, -40.0, z), Vec3::Z, Vec3::X).unwrap();
        let slab = block(&slab, [mm(80.0), mm(80.0), mm(10.0)], &doc);
        run(&rod, &slab.unwrap().body, BooleanOp::Intersect)
    };
    let (under, over) = (part(0.0, 0.0, h - 10.0), part(c, 0.1, h - g));
    not_shown(&under, &over);
    // the two hang together by the lap alone, 1.2e-4 long and 1.5e-8 high: what a union makes of that is
    // not asked here
}

#[test]
fn two_leaning_cylinders_that_lap_by_the_resolution_are_united() {
    let rod = |r: f64, lean: [f64; 2], at: [f64; 2]| Rod { r, lean, at };
    let pairs = [
        (
            rod(1.5, [0.0, -1.0], [1.5, -1.0]),
            rod(2.0, [-2.0, -3.0], [0.0, 1.5]),
        ),
        (
            rod(1.5, [0.0, 3.0], [-1.5, -2.0]),
            rod(3.0, [-2.0, -1.0], [0.5, 0.5]),
        ),
        (
            rod(1.5, [-1.0, -2.0], [1.0, 0.5]),
            rod(2.0, [-2.0, 0.0], [0.0, -1.0]),
        ),
        (
            rod(1.5, [-1.0, -5.0], [-1.0, 0.5]),
            rod(2.5, [-6.0, -1.0], [-1.5, -1.0]),
        ),
    ];
    for (a, b) in pairs {
        for lap in [5e-6, 1e-5] {
            let (under, over) = (a.from(-10.0), b.from(-lap));
            let most = lap * a.volume().min(b.volume()) / 10.0;
            let whole = a.volume() + b.volume();
            united(&under, &over, (whole, most), &format!("{a:?} {b:?} {lap}"));
        }
    }
}
