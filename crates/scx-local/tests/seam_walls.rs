// Written for solidcorex. Apache-2.0.
//! Pieces of one turned body joined again where a wall that closes on itself has its seam inside a
//! piece or on its side (row `PF11101`, issue #1769). The seam is where the wall's turn starts, no
//! place of the solid: wherever it lies, the union has the volume of both, nothing is common and
//! the difference is the first piece.
//!
//! **Truth.** Pappus: a section turned by `w` has `w` times the integral of `r^2 / 2` over its
//! height. A dome 5 high on a rod of radius 10 adds `(2/3) pi 10^2 5`, a spherical one
//! `pi 5 / 6 (3 10^2 + 5^2)`.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_local::{DomeShape, Profile, dome};
use scx_make::{Turn, block, cylinder, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The direction at `degrees` from x in the plane z = 0.
fn toward(degrees: f64) -> Vec3 {
    let a = degrees.to_radians();
    Vec3::new(a.cos(), a.sin(), 0.0)
}

fn lines(points: &[Point2]) -> Vec<Segment> {
    points
        .windows(2)
        .map(|w| Segment::line(w[0], w[1]))
        .collect()
}

/// The section `(r, z)` turned about z, from `seam` degrees.
fn turned(section: Vec<Segment>, turn: Turn, seam: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(section, vec![], doc.resolution()).unwrap();
    let x = toward(seam);
    let frame = Frame::new(Point3::ORIGIN, x.cross(Vec3::Z), x).unwrap();
    with(Proofs::Prove, |cx| revolve(&region, &frame, turn, cx))
        .unwrap()
        .body
}

/// A tool turned a whole turn from x, what it takes of the blank by the radian, and the blank: a
/// disc of the radius between the two heights.
struct Cut {
    tool: Brep,
    takes: f64,
    disc: (f64, [f64; 2]),
}

/// The integral of `r^2 / 2` over the height along the arc of radius 4 about a point `c` from the
/// axis, up to the angle `t` from outward: of `(c + 4 cos t)^2 / 2` times `4 cos t`.
fn along_arc(c: f64, t: f64) -> f64 {
    let (s, k) = t.sin_cos();
    2.0 * (c * c * s + 4.0 * c * (t + s * k) + 16.0 * (s - s * s * s / 3.0))
}

/// A groove of radius 4 about `(r, 0)`, `0 < r < 4`, in the top of a disc of radius 20: the circle
/// crosses the axis, and the wall it turns is the outer part of a spindle torus.
fn groove(r: f64) -> Cut {
    let foot = p(0.0, -(16.0 - r * r).sqrt());
    let mut v = vec![Segment::arc(
        p(r, 0.0),
        foot,
        p(r + 4.0, 0.0),
        Sense::Forward,
    )];
    v.extend(lines(&[
        p(r + 4.0, 0.0),
        p(r + 4.0, 5.0),
        p(0.0, 5.0),
        foot,
    ]));
    Cut {
        tool: turned(v, Turn::Full, 0.0),
        takes: along_arc(r, 0.0) - along_arc(r, foot.y.atan2(-r)),
        disc: (20.0, [-10.0, 0.0]),
    }
}

/// A ball-end mill of radius 4 that leans at `latitude` degrees over a ball of 40 about the origin,
/// turned about z, in a disc of radius 50 and height 45.
fn mill(latitude: f64) -> Cut {
    let (s, c) = latitude.to_radians().sin_cos();
    let at = p(44.0 * c, 44.0 * s);
    let foot = p(0.0, at.y - (16.0 - at.x * at.x).sqrt());
    let end = p(at.x + 4.0 * s, at.y - 4.0 * c);
    let top = p(end.x + 10.0 * c, end.y + 10.0 * s);
    let mut v = vec![Segment::arc(at, foot, end, Sense::Forward)];
    v.extend(lines(&[end, top, p(0.0, top.y), foot]));
    // the shank's side, a cone, up to the disc's top
    let (rise, wide) = (45.0 - end.y, end.x + (45.0 - end.y) * c / s);
    let side = rise * (end.x * end.x + end.x * wide + wide * wide) / 6.0;
    let angle = |q: Point2| (q.y - at.y).atan2(q.x - at.x);
    Cut {
        tool: turned(v, Turn::Full, 0.0),
        takes: along_arc(at.x, angle(end)) - along_arc(at.x, angle(foot)) + side,
        disc: (50.0, [0.0, 45.0]),
    }
}

/// The sector of the disc from `from` degrees, `wide` degrees wide, less the tool, and its volume.
fn sector(cut: &Cut, from: f64, wide: f64) -> (Brep, f64) {
    let (r, [low, high]) = cut.disc;
    let turn = Turn::Partial {
        from: from.to_radians(),
        to: (from + wide).to_radians(),
    };
    let section = lines(&[
        p(0.0, low),
        p(r, low),
        p(r, high),
        p(0.0, high),
        p(0.0, low),
    ]);
    let blank = turned(section, turn, 0.0);
    let body = with(Proofs::Prove, |cx| {
        boolean(&blank, &cut.tool, BooleanOp::Subtract, cx)
    });
    let volume = wide.to_radians() * (r * r / 2.0 * (high - low) - cut.takes);
    (body.unwrap().body, volume)
}

fn volume(b: &Brep) -> f64 {
    if b.faces().next().is_none() {
        return 0.0;
    }
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    mass(b, &spec, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .volume
}

/// The two pieces, which share a side, under each of `ops` in both orders and both modes.
fn beside(what: &str, a: &(Brep, f64), b: &(Brep, f64), ops: &[BooleanOp]) {
    over(what, a, b, 0.0, ops);
}

/// As [`beside`], of two bodies with `common` of their volume in both.
fn over(what: &str, a: &(Brep, f64), b: &(Brep, f64), common: f64, ops: &[BooleanOp]) {
    for proofs in BOTH {
        for (order, (x, vx), (y, vy)) in [("a, b", a, b), ("b, a", b, a)] {
            for &op in ops {
                let want = match op {
                    BooleanOp::Union => vx + vy - common,
                    BooleanOp::Subtract => vx - common,
                    BooleanOp::Intersect => common,
                };
                let told = format!("{what}, {order}, {op:?}, {proofs:?}");
                let got = with(proofs, |cx| boolean(x, y, op, cx));
                let got = got.unwrap_or_else(|e| panic!("{told}: {e}")).body;
                let found = with(proofs, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
                assert!(found.list.is_empty(), "{told}: {:?}", found.list);
                let v = volume(&got);
                assert!(
                    (v - want).abs() <= 1e-8 * (vx + vy),
                    "{told}: {v}, not {want}"
                );
            }
        }
    }
}

const ALL: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract];

/// The seam inside the first sector, on its side, inside the second one, and clear of both.
#[test]
fn sectors_with_a_spindle_groove_join_wherever_its_seam_lies() {
    for (r, from) in [
        (3.99, -15.0),
        (3.99, -31.0),
        (1.0, -5.0),
        (1.0, -30.0),
        (1.0, -60.0),
        (1.0, 40.0),
    ] {
        let cut = groove(r);
        let (a, b) = (sector(&cut, from, 30.0), sector(&cut, from + 30.0, 30.0));
        beside(&format!("r {r} from {from}"), &a, &b, &ALL);
    }
}

/// Two sectors 20 degrees apart that overlap by 10. With the seam on the first one's side, its face's
/// box ends a rounding past the seam, and the part behind it told the end of an edge's run along the
/// wall as a touch beside it (row `PF11683`).
#[test]
fn sectors_that_overlap_at_a_groove_s_seam_join() {
    let cut = groove(3.0);
    for from in [-30.0, -20.0, -5.0] {
        let (a, b) = (sector(&cut, from, 30.0), sector(&cut, from + 20.0, 30.0));
        let common = sector(&cut, from + 20.0, 10.0).1;
        over(&format!("30 from {from}"), &a, &b, common, &ALL);
    }
}

/// A sector of 350 degrees over the seam and the 10 degrees left, the seam in the first, on the
/// side between them, and in the second.
///
/// An edge of the second along the wall touches the face of the first at both its ends and runs beside
/// it between them, on the wall all the way (row `PF11683`).
#[test]
fn a_groove_s_nearly_whole_turn_takes_the_rest() {
    let cut = groove(3.0);
    for from in [0.0, 5.0, -180.0, -345.0] {
        let (a, b) = (sector(&cut, from, 350.0), sector(&cut, from + 350.0, 10.0));
        beside(&format!("350 from {from}"), &a, &b, &[BooleanOp::Union]);
    }
}

/// The finishing cuts of a dome near its pole, where the mill's circle crosses the axis.
#[test]
fn sectors_cut_by_a_leaning_ball_mill_join_over_its_seam() {
    for (latitude, wide) in [(84.8, 30.0), (86.0, 2.0), (89.0, 90.0)] {
        let cut = mill(latitude);
        let from = -0.5 * wide;
        let (a, b) = (sector(&cut, from, wide), sector(&cut, from + wide, wide));
        let what = format!("latitude {latitude}, {wide} wide");
        beside(&what, &a, &b, &[BooleanOp::Union]);
    }
}

/// A rod of radius 10, 20 long, with a top 5 high, its walls' seam at `seam` degrees, and its volume.
#[derive(Clone, Copy, Debug)]
enum Top {
    Dome(Profile),
    /// The elliptical one, turned with the rod from one section.
    Turned,
}

fn rod(top: Top, seam: f64) -> (Brep, f64) {
    let mm = Length::from_mm;
    let ellipse = 2000.0 * PI + 2.0 / 3.0 * PI * 100.0 * 5.0;
    let profile = match top {
        Top::Dome(profile) => profile,
        Top::Turned => {
            let arc = Segment::Ellipse {
                centre: p(0.0, 20.0),
                major: Vec2::new(10.0, 0.0),
                ratio: 0.5,
                start: p(10.0, 20.0),
                end: p(0.0, 25.0),
                sense: Sense::Forward,
            };
            let mut v = lines(&[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 20.0)]);
            v.push(arc);
            v.extend(lines(&[p(0.0, 25.0), p(0.0, 0.0)]));
            return (turned(v, Turn::Full, seam), ellipse);
        }
    };
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, toward(seam)).unwrap();
    let made = with(Proofs::Prove, |cx| cylinder(&frame, mm(10.0), mm(20.0), cx)).unwrap();
    let shape = DomeShape::Outward(profile);
    let domed = with(Proofs::Prove, |cx| {
        dome(&made.body, made.faces.top, mm(5.0), shape, cx)
    });
    let volume = match profile {
        Profile::Spherical => 2000.0 * PI + PI * 5.0 / 6.0 * 325.0,
        Profile::Elliptical => ellipse,
    };
    (domed.unwrap().body, volume)
}

/// A domed rod parted by the plane x = 0 through its axis joins again, its seam on the plane, square
/// to it, a degree beside it and between.
#[test]
fn a_domed_rod_s_halves_join_wherever_its_seam_lies() {
    let doc = Document::default();
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
    let plane = Surface::Plane(plane);
    for (top, seam) in [
        (Top::Dome(Profile::Elliptical), 1.0),
        (Top::Dome(Profile::Elliptical), 45.0),
        (Top::Dome(Profile::Elliptical), 90.0),
        (Top::Dome(Profile::Spherical), 35.128),
        (Top::Turned, 0.0),
        (Top::Turned, 91.0),
        (Top::Turned, 35.128),
    ] {
        let (whole, volume) = rod(top, seam);
        let cut = with(Proofs::Prove, |cx| {
            split(&whole, &Tool::Surface(&plane), cx)
        });
        let cut = cut.unwrap().done.body;
        let halves: Vec<_> = cut
            .lumps()
            .map(|l| (cut.part(&[l], &doc).unwrap().0, 0.5 * volume))
            .collect();
        let [a, b] = &halves[..] else {
            panic!("{top:?} at {seam}: {} pieces", halves.len());
        };
        beside(&format!("{top:?}, seam at {seam}"), a, b, &ALL);
    }
}

/// A block's worth taken out of a turned rod's shoulder over its seam goes back. The seam is an edge of
/// the rest, which lies along the seam of the piece's own wall, on the piece's face for 0.15 mm: the parts on both sides of the seam each told one end of that (row `PF11683`).
#[test]
fn a_piece_cut_out_over_a_rod_s_seam_goes_back() {
    let (whole, volume_of) = rod(Top::Turned, 10.0);
    let frame = Frame::new(Point3::new(8.0, 0.0, 18.0), Vec3::Z, Vec3::X).unwrap();
    let size = [6.0, 6.0, 20.0].map(Length::from_mm);
    let tool = with(Proofs::Prove, |cx| block(&frame, size, cx))
        .unwrap()
        .body;
    let part = |op| {
        with(Proofs::Sample, |cx| boolean(&whole, &tool, op, cx))
            .unwrap()
            .body
    };
    let (rest, piece) = (part(BooleanOp::Subtract), part(BooleanOp::Intersect));
    assert!((volume(&rest) + volume(&piece) - volume_of).abs() < 1e-8 * volume_of);
    let made = with(Proofs::Sample, |cx| {
        boolean(&rest, &piece, BooleanOp::Union, cx)
    });
    let made = made.unwrap().body;
    let found = with(Proofs::Sample, |cx| {
        scx_check::check(&made, cx, Scope::Full)
    })
    .unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!((volume(&made) - volume_of).abs() < 1e-8 * volume_of);
}
