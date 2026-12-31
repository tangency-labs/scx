// Written for solidcorex. Apache-2.0.
//! PF4788: a cylinder of radius 50 less a ball centred on its wall, the ball a NURBS net. Its
//! poles then lie on the wall. Turned so that its seam is tangent to the wall, the cut leaves
//! each pole along the seam, and the net's squares beside the seam report the poles as contacts
//! of their own: the two were read as one contact a diameter wide, no curve was found, and the
//! uncut cylinder came back as the answer.

#![allow(missing_docs, clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

/// The cylinder's radius and height.
const WALL: f64 = 50.0;
const HIGH: f64 = 40.0;

/// The volume common to a ball of radius `r` and the cylinder it is centred `off` outside the
/// wall of ([`WALL`]).
fn common(r: f64, off: f64) -> f64 {
    common_to(WALL, r, off)
}

/// The volume common to a ball of radius `r` and a cylinder of radius `wall` it is centred `off`
/// outside the wall of: each level `z = r sin t` is the lens of circles of radii `q = r cos t` and
/// `wall` whose centres are `wall + off` apart, of closed area; the levels are summed by the trapezoid
/// rule, whose integrand is smooth and periodic in `t` with `off` 0. Beside the poles, where `q` is
/// under `off`, the lens is empty.
fn common_to(wall: f64, r: f64, off: f64) -> f64 {
    let steps = 4000;
    let far = wall + off;
    let sum: f64 = (1..steps)
        .map(|i| {
            let q = r * fmath::sin(PI * f64::from(i) / f64::from(steps));
            // `far^2 - wall^2`, without the squares' rounding.
            let apart = off * (far + wall);
            let a = fmath::acos(((q * q + apart) / (2.0 * far * q)).clamp(-1.0, 1.0));
            let b = fmath::acos((1.0 - (q * q - off * off) / (2.0 * far * wall)).min(1.0));
            let part = |rad: f64, half: f64| rad * rad * (half - fmath::sin(2.0 * half) / 2.0);
            q * (part(q, a) + part(wall, b))
        })
        .sum();
    sum * PI / f64::from(steps)
}

/// The cylinder less the ball of radius `r` centred on its wall `at` round it, the ball's seam
/// `turn` from the outward direction: `Ok` with the result, or the refusal's text.
fn cut(r: f64, at: f64, turn: f64, net: bool, proofs: Proofs) -> Result<Brep, String> {
    let kind = if net { [false, true] } else { [false; 2] };
    cut_off(r, 0.0, [at, turn], kind, proofs)
}

/// [`cut`] with the ball's centre `off` outside the wall, and `nets` whether the cylinder and the
/// ball are nets.
fn cut_off(
    r: f64,
    off: f64,
    [at, turn]: [f64; 2],
    nets: [bool; 2],
    proofs: Proofs,
) -> Result<Brep, String> {
    let doc = Document::default();
    let mut post = cylinder(
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(WALL),
        Length::from_mm(HIGH),
        &doc,
    )
    .unwrap()
    .body;
    let (out, side) = (
        Vec3::new(fmath::cos(at), fmath::sin(at), 0.0),
        Vec3::new(-fmath::sin(at), fmath::cos(at), 0.0),
    );
    let seam = out * fmath::cos(turn) + side * fmath::sin(turn);
    let centre = Point3::new((WALL + off) * out.x, (WALL + off) * out.y, HIGH / 2.0);
    let mut ball = sphere(
        &Frame::new(centre, Vec3::Z, seam).unwrap(),
        Length::from_mm(r),
        &doc,
    )
    .unwrap()
    .body;
    for (body, net) in [&mut post, &mut ball].into_iter().zip(nets) {
        if net {
            *body = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
        }
    }
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&post, &ball, BooleanOp::Subtract, &mut cx)
        .map(|done| done.body)
        .map_err(|e| e.to_string())
}

/// What is wrong with `body` as the cylinder less the ball of radius `r`, if anything.
fn fault(body: &Brep, r: f64) -> Option<String> {
    fault_off(body, r, 0.0)
}

/// [`fault`] with the ball's centre `off` outside the wall.
fn fault_off(body: &Brep, r: f64, off: f64) -> Option<String> {
    let want = PI * WALL * WALL * HIGH - common(r, off);
    let volume = scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // Off the wall the cut's ends are had to `off` alone, a sliver that long beside each pole.
    if (volume - want).abs() > 1e-8 + off.abs() * r {
        return Some(format!("volume {volume}, want {want}"));
    }
    let (doc, settings, mut scratch, stop) = (
        Document::default(),
        Settings::new(),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    (!report.is_clean() || !report.undecided.is_empty())
        .then(|| format!("{report:?}").chars().take(600).collect())
}

/// Each cut `(r, at, turn, net, proofs)` ([`cut`]) has its closed volume and a clean Full check that
/// decides every pair.
fn all_right(cuts: &[(f64, f64, f64, bool, Proofs)]) {
    let mut failed = Vec::new();
    for &(r, at, turn, net, proofs) in cuts {
        let wrong = match cut(r, at, turn, net, proofs) {
            Ok(body) => fault(&body, r),
            Err(e) => Some(e),
        };
        if let Some(wrong) = wrong {
            failed.push(format!(
                "r {r} at {at} turn {turn} net {net} {proofs:?}: {wrong}"
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_net_ball_centred_on_a_wall_is_cut_with_its_seam_tangent_to_it() {
    all_right(&[
        (6.0, 0.0, FRAC_PI_2, true, Proofs::Prove),
        (6.0, 0.0, FRAC_PI_2, true, Proofs::Sample),
        // The seam tangent the other way round.
        (6.0, 0.0, 3.0 * FRAC_PI_2, true, Proofs::Prove),
    ]);
}

#[test]
fn a_smaller_net_ball_is_cut_with_its_seam_tangent_and_near_tangent() {
    all_right(&[
        (0.5, 0.0, FRAC_PI_2 - 1e-3, true, Proofs::Prove),
        (2.0, 0.0, FRAC_PI_2, true, Proofs::Prove),
    ]);
}

#[test]
fn a_net_ball_is_cut_off_the_cylinder_s_own_seam() {
    all_right(&[(6.0, 0.7, FRAC_PI_2, true, Proofs::Prove)]);
}

/// The seam well across the wall: the cut leaves each pole inside the net, at a corner of the uv
/// box of the face it bounds, and the Full check asks the net all round its pole.
#[test]
fn a_net_ball_is_cut_with_its_seam_across_the_wall() {
    all_right(&[
        (6.0, 0.0, 0.3, true, Proofs::Prove),
        (6.0, 0.0, 0.3, true, Proofs::Sample),
    ]);
}

#[test]
fn the_exact_ball_is_cut_with_its_seam_tangent_to_the_wall() {
    all_right(&[(6.0, 0.0, FRAC_PI_2, false, Proofs::Prove)]);
}

/// A ball a tenth across with its seam `1e-8` off tangent, where no curve is found: refused,
/// never the uncut cylinder.
#[test]
fn a_ball_whose_cut_is_not_found_is_never_left_out() {
    let r = 0.1;
    if let Ok(body) = cut(r, 0.7, FRAC_PI_2 - 1e-8, true, Proofs::Prove) {
        assert_eq!(fault(&body, r), None);
    }
}

/// Row `PF7719`: the ball's centre `1e-6` outside the wall, within the tolerance the cut is traced
/// to, so its poles are `1e-6` off the wall and the cut's edges end at them. The Full check met the
/// ball's net in a corner at the pole, and left the pair undecided. The seam in the plane of the
/// two axes, near it, across it and tangent to the wall; a net wall too.
#[test]
fn a_net_ball_centred_just_off_a_wall_is_checked_at_its_poles() {
    let mut failed = Vec::new();
    for (off, at, turn, wall, proofs) in [
        (1e-6, 0.0, 0.0, false, Proofs::Prove),
        (1e-6, 0.0, 0.0, false, Proofs::Sample),
        (1e-6, 0.7, 0.01, false, Proofs::Prove),
        (1e-6, 0.0, FRAC_PI_2, false, Proofs::Prove),
        (1e-6, 0.7, 0.03, true, Proofs::Prove),
        (1e-7, 0.0, 1.0, false, Proofs::Prove),
        (-1e-6, 0.0, 0.01, false, Proofs::Prove),
    ] {
        let wrong = match cut_off(6.0, off, [at, turn], [wall, true], proofs) {
            Ok(body) => fault_off(&body, 6.0, off),
            Err(e) => Some(e),
        };
        if let Some(wrong) = wrong {
            failed.push(format!(
                "off {off:e} at {at} turn {turn} net wall {wall} {proofs:?}: {wrong}"
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF7719`: a ball and a post of its own radius on its axis, joined: the two touch all along
/// the circle they share, nowhere cross, and the Full check says so of their nets too.
#[test]
fn a_net_ball_on_a_net_post_of_its_radius_is_clean_along_their_touch() {
    let (doc, r, high) = (Document::default(), 6.0, 10.0);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let post = cylinder(&frame, mm(r), mm(high), &doc).unwrap().body;
    let ball = sphere(&frame, mm(r), &doc).unwrap().body;
    let [post, ball] = [post, ball].map(|b| scx_bodyq::nurbs_twin(&b, &[]).unwrap().body);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&post, &ball, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.undecided.is_empty(),
        "{report:?}"
    );
    let volume = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = PI * r * r * (high + 2.0 * r / 3.0);
    assert!((volume - want).abs() < 1e-7, "{volume} for {want}");
}

/// The tube of radius `r`, three times as high, with its seam at `seam`, joined to the ball of radius
/// `b` centred 20 up and `off` outside its wall `at` round it: what is wrong with the result, if anything.
fn joined_wrong(
    [r, b]: [f64; 2],
    [seam, at]: [f64; 2],
    off: f64,
    proofs: Proofs,
) -> Option<String> {
    let doc = Document::default();
    let round = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    let mm = Length::from_mm;
    let place = Frame::new(Point3::ORIGIN, Vec3::Z, round(seam)).unwrap();
    let tube = cylinder(&place, mm(r), mm(3.0 * r), &doc).unwrap().body;
    // The ball's own seam looks along the wall.
    let place = Frame::new(
        Point3::ORIGIN + round(at) * (r + off) + Vec3::Z * 20.0,
        Vec3::Z,
        round(at + FRAC_PI_2),
    )
    .unwrap();
    let ball = sphere(&place, mm(b), &doc).unwrap().body;
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = match boolean(&tube, &ball, BooleanOp::Union, &mut cx) {
        Ok(done) => done.body,
        Err(e) => return Some(e.to_string()),
    };
    if body.faces().len() != 4 {
        return Some(format!("{} faces", body.faces().len()));
    }
    let tube = PI * r * r * 3.0 * r;
    let want = tube + 4.0 / 3.0 * PI * b * b * b - common_to(r, b, off);
    let volume = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    if (volume - want).abs() > 1e-13 * tube + off.abs() * b {
        return Some(format!("volume {volume}, want {want}"));
    }
    // Within two tolerances of the wall the curve is the closed form's: traced, it had up to
    // thirty thousand points.
    let most = if off.abs() < 2e-5 { 1500 } else { usize::MAX };
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = e.shape()
            && n.points().len() > most
        {
            return Some(format!("an edge of {} points", n.points().len()));
        }
    }
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    (!report.is_clean() || !report.undecided.is_empty())
        .then(|| format!("{report:?}").chars().take(600).collect())
}

/// Each `([r, b], [seam, at])` ([`joined_wrong`]) is right with the centre each of `offs` outside
/// the wall, with sampled proofs and with all of them.
fn all_joined(rows: &[([f64; 2], [f64; 2])], offs: &[f64]) {
    let mut failed = Vec::new();
    for &(sizes, turns) in rows {
        for &off in offs {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                if let Some(wrong) = joined_wrong(sizes, turns, off, proofs) {
                    failed.push(format!(
                        "{sizes:?} {turns:?} off {off:e} {proofs:?}: {wrong}"
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Issue #3734: whether a ball centred on a tube's wall could be joined to it hung on where the
/// tube's seam lay. The first seven were refused.
#[test]
fn a_ball_centred_on_a_wall_joins_it_at_every_seam() {
    let rows = [
        ([40.0, 5.0], [0.6131, 0.0]),
        ([40.0, 5.0], [0.6131, 0.3]),
        ([40.0, 5.5], [0.6131, 0.0]),
        ([80.0, 10.0], [0.6131, 0.3]),
        ([8.0, 1.0], [0.6131, 0.3]),
        ([40.0, 3.0], [0.0, 0.3]),
        ([80.0, 10.0], [0.0, 0.3]),
        ([40.0, 5.0], [0.0, 0.0]),
        ([10.0, 3.0], [0.6131, 0.0]),
        ([20.0, 2.5], [0.0, 0.3]),
        ([40.0, 10.0], [0.6131, 0.3]),
    ];
    all_joined(&rows, &[0.0]);
}

/// The same a hair to either side of the wall, across the distance (two tolerances) at which the
/// section is no longer taken from its closed form.
#[test]
fn a_ball_centred_beside_a_wall_joins_it_as_on_it() {
    let rows = [([40.0, 5.0], [0.6131, 0.0]), ([8.0, 1.0], [0.6131, 0.3])];
    let offs = [
        1e-7, 1e-5, 1.99e-5, 2.01e-5, 5e-5, 1e-3, -1e-7, -1e-5, -1.99e-5, -2.01e-5, -5e-5, -1e-3,
    ];
    all_joined(&rows, &offs);
}
