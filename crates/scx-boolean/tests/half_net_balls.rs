// Written for solidcorex. Apache-2.0.
//! A ball given as a net, cut by a plane at its own poles (row `PF7719`). At these radii the net's
//! poles are one point by rounding only, so a Boolean keeps the net where the face runs to a
//! pole (row `PF6664`). The Full check then met a net along its own `u` line, or in a corner at
//! the pole, and left the pair undecided.
//!
//! **Truth.** The ball of radius `r` about a point `h` under the block's top takes the cap
//! `pi (r + h)^2 (2 r - h) / 3` from it, half the ball where `h` is 0.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

const SIDE: f64 = 5.0;

/// The block `[0, 5]` high under `z = 0` less the net ball of radius `r` about `(0, 0, -h)`, whose
/// axis runs to a pole on the block's top and whose seam is turned `turn` about it: its volume
/// and its Full check are right, and the ball's face is still the net.
fn cut(r: f64, h: f64, turn: f64) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let low = Frame::new(Point3::new(-2.5, -2.5, -SIDE), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&low, [mm(SIDE); 3], &doc).unwrap().body;
    // The pole `r` along the axis from the centre is `h` up: on the top.
    let up = h / r;
    let axis = Vec3::new((1.0 - up * up).sqrt(), 0.0, up);
    let across = axis.cross(Vec3::Y);
    let seam = Vec3::Y * fmath::cos(turn) + across * fmath::sin(turn);
    let frame = Frame::new(Point3::new(0.0, 0.0, -h), axis, seam).unwrap();
    let ball = sphere(&frame, mm(r), &doc).unwrap().body;
    let ball = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;

    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let case = format!("r {r} h {h} turn {turn}");
    let body = boolean(&slab, &ball, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{case}: {e}"))
        .body;
    let nets = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    assert!(body.faces().any(nets), "{case}: the ball was read");
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.undecided.is_empty(),
        "{case}: {:?} {:?}",
        report.list,
        report.undecided
    );
    let volume = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = SIDE * SIDE * SIDE - PI * (r + h) * (r + h) * (2.0 * r - h) / 3.0;
    assert!((volume - want).abs() < 1e-8, "{case}: {volume} for {want}");
}

/// Through both poles: the cut is two of the net's own `u` lines, wherever its seam is.
#[test]
fn a_net_ball_is_halved_through_its_poles() {
    for turn in [0.0, 0.365, FRAC_PI_2, 2.0, PI] {
        cut(0.975, 0.0, turn);
    }
}

/// Through one pole, off the centre: the cut passes the pole across the net's lines.
/// These checked clean before the row too, by a trace: a guard on the closed form's answer.
#[test]
fn a_net_ball_is_cut_through_one_pole() {
    for (h, turn) in [(0.3, 0.365), (-0.3, 0.365), (0.3, 2.0)] {
        cut(0.975, h, turn);
    }
}

/// Row `PF7719`: an eighth of a ball as a net, `x, y, z >= 5` about `(5, 5, 5)`, and a plate
/// `7 <= z <= 8` the whole sphere runs through, up to `x = to`. The plate is laid beside the
/// eighth as it is, so where it reaches past `x = 5` the two overlap. What the crossing test finds
/// between the net and each of the plate's six faces, by that face's plane: its axis, its place.
fn plate_and_eighth(to: f64, y: [f64; 2]) -> Vec<([i64; 3], f64)> {
    let doc = Document::default();
    let mm = Length::from_mm;
    let cuboid = |lo: [f64; 3], size: [f64; 3]| {
        let low = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
        block(&low, size.map(mm), &doc).unwrap().body
    };
    let about = Frame::new(Point3::new(5.0, 5.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&about, mm(15.0), &doc).unwrap().body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let corner = cuboid([5.0; 3], [20.0; 3]);
    let eighth = boolean(&corner, &ball, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    let eighth = scx_bodyq::nurbs_twin(&eighth, &[]).unwrap().body;
    let plate = cuboid([-12.0, y[0], 7.0], [to + 12.0, y[1] - y[0], 1.0]);
    let (body, _) = scx_brep::compound(&[&eighth, &plate], &doc).unwrap();
    // The eighth's own flat sides are nets too: the ball's is the one with no straight edge.
    let straight = |f: &scx_brep::Face<'_>| {
        f.uses().any(|u| {
            matches!(
                u.edge().shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(_),
                    ..
                }
            )
        })
    };
    let nets: Vec<_> = body.faces().filter(|f| !straight(f)).collect();
    let [net] = nets[..] else {
        panic!("{} faces with no straight edge", nets.len());
    };
    assert!(matches!(net.surface(), Surface::Nurbs(_)));
    let flats: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(flats.len(), 6);
    let pairs: Vec<_> = flats
        .iter()
        .map(|&f| (net.id().min(f), net.id().max(f)))
        .collect();
    let (found, undecided) =
        scx_check::faces_cross_pairs(&body, &pairs, &mut Budget::unlimited(), &stop).unwrap();
    assert!(undecided.is_empty(), "{to} {y:?}: {undecided:?}");
    let mut on: Vec<_> = found
        .iter()
        .map(|f| {
            let scx_check::Finding::FacesCross { a, b, .. } = f else {
                panic!("{to} {y:?}: {f:?}");
            };
            let flat = if *a == net.id() { *b } else { *a };
            let Surface::Plane(p) = body.face(flat).unwrap().surface() else {
                panic!("{to} {y:?}: {f:?}");
            };
            let (n, o) = (p.frame().z().as_vec(), p.frame().origin());
            #[allow(clippy::cast_possible_truncation)]
            let axis = [n.x, n.y, n.z].map(|c| c.abs().round() as i64);
            let place = n.x.abs() * o.x + n.y.abs() * o.y + n.z.abs() * o.z;
            (axis, (place * 1e6).round() / 1e6)
        })
        .collect();
    on.sort_by(|x, y| x.partial_cmp(y).unwrap());
    on
}

/// The sphere runs on through the plate past the eighth's rim: 7 short of the rim's planes,
/// and 0.01 short of `x = 5`. The plate is clear of the net, and proved so.
#[test]
fn a_plate_short_of_a_net_balls_rim_is_clear_of_it() {
    for (to, y) in [(-2.0, [-12.0, -2.0]), (4.99, [-12.0, 28.0])] {
        assert_eq!(plate_and_eighth(to, y), [], "{to} {y:?}");
    }
}

/// The plate runs 0.01 in past the rim: its top, its bottom and its end each cross the net, in a
/// strip 0.01 wide.
#[test]
fn a_plate_just_past_a_net_balls_rim_crosses_it() {
    assert_eq!(
        plate_and_eighth(5.01, [-12.0, 28.0]),
        [([0, 0, 1], 7.0), ([0, 0, 1], 8.0), ([1, 0, 0], 5.01)]
    );
}

/// Row `PF7719`: the ball's centre on the top, its axis a hair off it: the cut passes each pole
/// `1e-5` away, turns half round it on the net, and its trim follows it there without swinging.
/// The trim is fitted in pieces, cut at the net's quadrant lines and at the joints of the traced
/// section: the pieces meet there without a corner, beside the pole and far from it (`PF8192`).
/// Not every such cut is built yet: turned `1e-5` with its seam a part turn off, the ball of radius
/// 0.975 is refused by name (`PF8194`).
#[test]
fn a_cut_a_hair_past_a_net_balls_poles_turns_once_round_them() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let low = Frame::new(Point3::new(-2.5, -2.5, -SIDE), Vec3::Z, Vec3::X).unwrap();
    let mut failed = Vec::new();
    let both = &[BooleanOp::Subtract, BooleanOp::Union][..];
    for (r, tilt, turn, ops) in [
        (0.975, 1e-5, 0.0, both),
        (0.975, 2e-5, 2.0, both),
        (0.975, 3e-5, FRAC_PI_2, both),
        (0.975, 3e-5, 1.1, both),
        (0.975, 4e-5, FRAC_PI_2, both),
        (1.0, 3e-6, 1.1, both),
        (2.0, 1e-4, 0.4, both),
    ] {
        for &op in ops {
            let slab = block(&low, [mm(SIDE); 3], &doc).unwrap().body;
            let axis = Vec3::new(fmath::cos(tilt), 0.0, fmath::sin(tilt));
            let across = axis.cross(Vec3::Y);
            let seam = Vec3::Y * fmath::cos(turn) + across * fmath::sin(turn);
            let frame = Frame::new(Point3::ORIGIN, axis, seam).unwrap();
            let ball = sphere(&frame, mm(r), &doc).unwrap().body;
            let ball = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let case = format!("r {r} tilt {tilt:e} turn {turn} {op:?}");
            let body = match boolean(&slab, &ball, op, &mut cx) {
                Ok(done) => done.body,
                Err(e) => {
                    failed.push(format!("{case}: {e}"));
                    continue;
                }
            };
            let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
            if !report.is_clean() || !report.undecided.is_empty() {
                failed.push(format!("{case}: {:?} {:?}", report.list, report.undecided));
            }
            let volume = scx_mass::volume(
                &body,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let half = 2.0 * PI * r * r * r / 3.0;
            let want = match op {
                BooleanOp::Subtract => SIDE * SIDE * SIDE - half,
                _ => SIDE * SIDE * SIDE + half,
            };
            if (volume - want).abs() > 1e-4 {
                failed.push(format!("{case}: {volume} for {want}"));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
