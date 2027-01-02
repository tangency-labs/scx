// Written for solidcorex. Apache-2.0.
//! Issue #3968: a side of a plate with rounded corners moves on an exact spline copy as it does on the part. An
//! offset by the direct move left the rounds behind in silence on the copy, where the part is refused by name;
//! a straight move of a side stored as a net met its round on the wrong side; the drag was refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_brep::op::{Cx, Event, NoTrace, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{AtPlate, LocalError, LocalRefusal, Motion, MoveRefusal, MovedChamfers};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_offset::{Join, OffsetError, offset_faces_with};
use scx_surface::Surface;

use crate::in_plane as direct;
use crate::sc_b12::{block, chamfer, cylinder, face_at, fillet, mm, sound, union, vol};

const HIGH: f64 = 6.0;
const HALF: [f64; 2] = [30.0, 25.0];
/// The corners, counter-clockwise from +x +y.
const SIGNS: [[f64; 2]; 4] = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];

/// The blend at a corner of the plate.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Corner {
    Round(f64),
    Chamfer(f64),
}
use Corner::{Chamfer, Round};

/// A 60 x 50 x 6 plate about the z axis.
fn plate(corners: [Corner; 4]) -> Brep {
    let [a, b] = HALF;
    let whole = block([-a, -b, 0.0], [2.0 * a, 2.0 * b, HIGH]);
    SIGNS.iter().zip(corners).fold(whole, |body, (s, c)| {
        let at = [[s[0] * a, s[1] * b, 0.5 * HIGH]];
        match c {
            Round(r) => fillet(&body, &at, r),
            Chamfer(d) => chamfer(&body, &at, d),
        }
    })
}

/// The plate's volume with the sides at +x, +y, -x and -y out by `d`: a round goes along, and a chamfer's
/// flat stays where it is or keeps its size.
fn volume(corners: [Corner; 4], d: [f64; 4], chamfers: MovedChamfers) -> f64 {
    let whole = (2.0 * HALF[0] + d[0] + d[2]) * (2.0 * HALF[1] + d[1] + d[3]);
    let beside = [d[0] + d[1], d[2] + d[1], d[2] + d[3], d[0] + d[3]];
    let lost = corners.iter().zip(beside).map(|(c, d)| match c {
        Round(r) => (1.0 - std::f64::consts::FRAC_PI_4) * r * r,
        Chamfer(c) if chamfers == MovedChamfers::KeepSize => 0.5 * c * c,
        Chamfer(c) => 0.5 * (c + d) * (c + d),
    });
    HIGH * (whole - lost.sum::<f64>())
}

/// What a round of radius `r` at a corner loses of the plate's area where the side beside it alone moves in by `d` and
/// the round stays: what the arc leaves free past the new side.
fn left_of_round(r: f64, d: f64) -> f64 {
    // the integral of r - sqrt(r^2 - (r - x)^2) for x from d to r
    let u = r - d;
    r * u - 0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r))
}

/// The middle of the side `i` between its corners, and the ones of its two corners' blends.
fn on_side(corners: [Corner; 4], i: usize) -> [f64; 3] {
    let size = |i: usize| match corners[i % 4] {
        Round(x) | Chamfer(x) => x,
    };
    let z = 0.5 * HIGH;
    match i {
        0 => [HALF[0], 0.5 * (size(3) - size(0)), z],
        1 => [0.5 * (size(1) - size(0)), HALF[1], z],
        2 => [-HALF[0], 0.5 * (size(2) - size(1)), z],
        _ => [0.5 * (size(2) - size(3)), -HALF[1], z],
    }
}

fn blend_at(b: &Brep, corners: [Corner; 4], i: usize) -> FaceId {
    let off = match corners[i] {
        Round(r) => r * (1.0 - std::f64::consts::FRAC_1_SQRT_2),
        Chamfer(d) => 0.5 * d,
    };
    let [sx, sy] = SIGNS[i];
    face_at(b, [sx * (HALF[0] - off), sy * (HALF[1] - off), 0.5 * HIGH])
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// How a face's net is written.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Net {
    /// Its two directions exchanged and one of them turned round.
    Turned,
    /// A degree more each way than the surface needs.
    Raised,
}

/// `b` with `faces` on nets written so.
fn on_nets(b: &Brep, faces: &[FaceId], how: Net) -> Brep {
    faces.iter().fold(b.clone(), |b, &f| {
        let doc = Document::default();
        let mut draft = b.edit();
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(f).unwrap().surface = match how {
            Net::Turned => {
                Surface::Nurbs(Arc::new(net.swapped()))
                    .reversed(ParamAxis::U)
                    .0
            }
            Net::Raised => {
                let net = net.elevate(ParamAxis::U, 1).unwrap();
                Surface::Nurbs(Arc::new(net.elevate(ParamAxis::V, 1).unwrap()))
            }
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
        draft.finish(&doc).unwrap().0
    })
}

/// The part and its copies: all of it, the sides moved alone, the corners' blends alone, all but the sides, and
/// the sides and blends on turned and on raised nets.
fn forms(plain: &Brep, sides: &[FaceId], blends: &[FaceId]) -> Vec<(&'static str, Brep)> {
    let ring: Vec<FaceId> = sides.iter().chain(blends).copied().collect();
    let some = |faces: &[FaceId]| scx_bodyq::nurbs_twin_of(plain, faces).unwrap().body;
    vec![
        ("part", plain.clone()),
        ("copy", scx_bodyq::nurbs_twin(plain, &[]).unwrap().body),
        ("sides", some(sides)),
        ("blends", some(blends)),
        ("others", scx_bodyq::nurbs_twin(plain, sides).unwrap().body),
        ("turned", on_nets(plain, &ring, Net::Turned)),
        ("raised", on_nets(plain, &ring, Net::Raised)),
        ("raised sides", on_nets(plain, sides, Net::Raised)),
    ]
}

/// The faces a move was refused for as rounds it would tear.
fn torn(e: &LocalError) -> Option<&[FaceId]> {
    match e {
        LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend { faces })) => Some(faces),
        _ => None,
    }
}

const ROUNDS: [Corner; 4] = [Round(10.0); 4];
const LESS: [Corner; 4] = [Round(10.0), Round(6.0), Round(4.0), Round(3.0)];
const UNLIKE: [Corner; 4] = [Round(10.0), Round(6.0), Chamfer(4.0), Round(3.0)];

/// The rounds beside the sides `sides`, which lie at +x, +y, -x and -y.
fn rounds_beside(corners: [Corner; 4], sides: &[usize], blends: &[FaceId]) -> Vec<FaceId> {
    let mut beside: Vec<FaceId> = (0..4)
        .filter(|&i| matches!(corners[i], Round(_)))
        .filter(|&i| {
            let [sx, sy] = SIGNS[i];
            let at = [if sx > 0.0 { 0 } else { 2 }, if sy > 0.0 { 1 } else { 3 }];
            at.iter().any(|s| sides.contains(s))
        })
        .map(|i| blends[i])
        .collect();
    beside.sort_unstable();
    beside
}

/// One or two sides in and out, by the face offset and by the drag: the rounds go with them and the chamfers
/// stay in their planes or keep their size. Transform Face's offset names the rounds beside the sides, or where there are none builds the same.
/// Alike on the part and every copy of it, sampled and with exact proofs.
fn moved_alike(corners: [Corner; 4], chamfers: MovedChamfers) {
    let mut wrong = Vec::new();
    let plain = plate(corners);
    let blends: Vec<_> = (0..4).map(|i| blend_at(&plain, corners, i)).collect();
    let mut turn = 0;
    for sides in [&[0][..], &[2], &[0, 1], &[0, 2]] {
        let picks: Vec<_> = sides
            .iter()
            .map(|&i| face_at(&plain, on_side(corners, i)))
            .collect();
        let beside = rounds_beside(corners, sides, &blends);
        for (form, b) in forms(&plain, &picks, &blends) {
            for d in [-2.0, 0.4] {
                // (each form is asked both ways over the sides and distances)
                turn += 1;
                let proofs = [Proofs::Prove, Proofs::Sample][(turn + turn / 16) % 2];
                let mut out = [0.0; 4];
                for &i in sides {
                    out[i] = d;
                }
                let want = volume(corners, out, chamfers);
                let asks: Vec<_> = picks.iter().map(|&f| (f, mm(d))).collect();
                let by = Motion::Offset(mm(d));
                let offset = under(proofs, |cx| {
                    offset_faces_with(&b, &asks, Join::Extend, chamfers, cx)
                });
                let drag = under(proofs, |cx| {
                    direct::move_faces_with(&b, &picks, by, chamfers, cx)
                });
                let local = under(proofs, |cx| {
                    scx_local::move_faces_with(&b, &picks, by, chamfers, cx)
                });
                let case = format!("{corners:?} {sides:?} {form} by {d} {proofs:?} {chamfers:?}");
                let mut made = vec![
                    ("offset", offset.map(|m| m.body)),
                    ("drag", drag.map(|m| m.body)),
                ];
                match local {
                    Err(e) if !beside.is_empty() && torn(&e) == Some(&beside) => {}
                    local if beside.is_empty() => {
                        made.push((
                            "transform",
                            local.map(|m| m.body).map_err(OffsetError::Local),
                        ));
                    }
                    other => wrong.push(format!("{case}: {:?}", other.map(|m| vol(&m.body)))),
                }
                for (how, made) in made {
                    match made {
                        Ok(b) if (vol(&b) - want).abs() < 1e-6 => {
                            sound(&format!("{case} {how}"), &b);
                            assert_eq!(b.faces().len(), 10, "{case} {how}");
                        }
                        other => wrong.push(format!(
                            "{case} {how}: {:?}, want {want}",
                            other.map(|b| vol(&b))
                        )),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

#[test]
fn a_side_between_equal_rounds_moves_on_a_copy_as_on_the_part() {
    moved_alike(ROUNDS, MovedChamfers::KeepPlane);
}

#[test]
fn a_side_between_unlike_corners_moves_on_a_copy_as_on_the_part() {
    for chamfers in MovedChamfers::OFFERED {
        moved_alike(UNLIKE, chamfers);
    }
}

#[test]
fn a_side_between_chamfers_moves_on_a_copy_as_on_the_part() {
    for chamfers in MovedChamfers::OFFERED {
        moved_alike([Chamfer(10.0); 4], chamfers);
    }
}

/// A side moved in as a straight move cuts its rounds, which stay (row `PF1430`), on the part and on copies: the net of
/// the side is run on to where it meets them. One raised a degree is not run on and reaches
/// the circle's other end alone: it is refused.
#[test]
fn a_side_moved_straight_in_cuts_its_rounds_on_their_own_side() {
    for corners in [ROUNDS, UNLIKE] {
        let plain = plate(corners);
        let side = face_at(&plain, on_side(corners, 0));
        let blends: Vec<_> = (0..4).map(|i| blend_at(&plain, corners, i)).collect();
        for d in [0.01, 0.4, 2.0] {
            let gone = |c: Corner| match c {
                Round(r) => left_of_round(r, d),
                Chamfer(_) => panic!("a round is asked"),
            };
            let kept =
                volume(corners, [0.0; 4], MovedChamfers::KeepPlane) / HIGH + corners_lost(corners);
            let want = HIGH * (kept - d * 2.0 * HALF[1] - gone(corners[0]) - gone(corners[3]));
            for (form, b) in forms(&plain, &[side], &blends) {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{corners:?} {form} by {d} {proofs:?}");
                    let by = Motion::Translate(Vec3::new(-d, 0.0, 0.0));
                    let made = under(proofs, |cx| direct::local::move_faces(&b, &[side], by, cx));
                    match made {
                        Ok(m) => {
                            let v = vol(&m.body);
                            assert!((v - want).abs() < 1e-6, "{case}: {v}, want {want}");
                            sound(&case, &m.body);
                        }
                        Err(e) => {
                            assert!(form.starts_with("raised"), "{case}: {e:?}");
                            assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e:?}");
                        }
                    }
                }
            }
        }
    }
}

/// What the rounds beside the side at +x take of the plate's area before it moves.
fn corners_lost(corners: [Corner; 4]) -> f64 {
    [corners[0], corners[3]]
        .map(|c| match c {
            Round(r) => (1.0 - std::f64::consts::FRAC_PI_4) * r * r,
            Chamfer(d) => 0.5 * d * d,
        })
        .iter()
        .sum()
}

/// The corners of `b` on the side `i` (+x or -x) moved in by `d`, each with how far `|y|` is from where the side
/// cuts the round there, on the part of the round's circle that the plate has.
fn off_the_round(b: &Brep, corners: [Corner; 4], i: usize, d: f64) -> Vec<f64> {
    let out = if i == 0 { 1.0 } else { -1.0 };
    b.vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| (p.x * out - (HALF[0] - d)).abs() < 1e-8)
        .map(|p| {
            let at = SIGNS.iter().position(|s| s[0] == out && s[1] * p.y > 0.0);
            let Round(r) = corners[at.unwrap()] else {
                panic!("a round is asked");
            };
            p.y.abs() - (HALF[1] - r + (d * (2.0 * r - d)).sqrt())
        })
        .collect()
}

/// A side moved in by a little cuts its rounds a little past where they ended, on the part of the circle the
/// plate has: its corners stand there, `|y| = 25 - r + sqrt(d (2 r - d))`, at every size of the move. The volume
/// hardly tells that place from the other one the side's plane cuts the circle at. A side on a net raised a
/// degree is not run on and reaches that other one alone, and is refused. Both sides across the plate, nets
/// turned round, and both sides raised where one moves.
fn meets_the_part_they_keep(corners: [Corner; 4]) {
    let mut wrong = Vec::new();
    let plain = plate(corners);
    let blends: Vec<_> = (0..4).map(|i| blend_at(&plain, corners, i)).collect();
    for i in [0, 2] {
        let [side, other] = [i, 2 - i].map(|i| face_at(&plain, on_side(corners, i)));
        let mut all = forms(&plain, &[side], &blends);
        let both = on_nets(&plain, &[side, other], Net::Raised);
        let raised = on_nets(&plain, &[side], Net::Raised);
        all.push(("raised, both", both));
        all.push(("raised, turned", on_nets(&raised, &[side], Net::Turned)));
        for (form, b) in all {
            // (on either side of 4e-5, twice the zone two sections meet in, where the choice went by the depth)
            for d in [1.01e-5, 3e-5, 4e-5, 4.1e-5, 1e-3] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{:?} side {i} {form} by {d} {proofs:?}", corners[1]);
                    let x = if i == 0 { -d } else { d };
                    let by = Motion::Translate(Vec3::new(x, 0.0, 0.0));
                    let made = under(proofs, |cx| direct::local::move_faces(&b, &[side], by, cx));
                    match made {
                        Ok(m) => {
                            let off = off_the_round(&m.body, corners, i, d);
                            if off.len() != 4 || off.iter().any(|x| x.abs() > 1e-6) {
                                wrong.push(format!("{case}: {off:?}"));
                            }
                        }
                        Err(e) if form.starts_with("raised") && e.kind() == ErrorKind::Refused => {}
                        Err(e) => wrong.push(format!("{case}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

#[test]
fn a_side_moved_in_a_little_meets_equal_rounds_on_the_part_they_keep() {
    meets_the_part_they_keep(ROUNDS);
}

#[test]
fn a_side_moved_in_a_little_meets_unlike_rounds_on_the_part_they_keep() {
    meets_the_part_they_keep(LESS);
}

/// The issue's part: a boss of radius 5, 8 high, its foot rounded or chamfered 2.
fn with_boss(round: bool) -> Brep {
    let boss = cylinder([22.0, 17.0, 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    let (b, foot) = (union(&plate(ROUNDS), &boss), [[17.0, 17.0, HIGH]]);
    if round {
        fillet(&b, &foot, 2.0)
    } else {
        chamfer(&b, &foot, 2.0)
    }
}

/// The issue's three rows: the direct move names the two rounds, on the part and on every copy.
#[test]
fn the_plate_with_a_boss_is_refused_by_the_rounds_beside_the_side() {
    for (round, d) in [(false, -0.2), (false, -0.4), (true, -0.4)] {
        let plain = with_boss(round);
        let side = face_at(&plain, on_side(ROUNDS, 0));
        let blends: Vec<_> = (0..4).map(|i| blend_at(&plain, ROUNDS, i)).collect();
        let mut named = [blends[0], blends[3]];
        named.sort_unstable();
        for (form, b) in forms(&plain, &[side], &blends) {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let by = Motion::Offset(mm(d));
                let e = under(proofs, |cx| {
                    scx_local::move_faces_with(&b, &[side], by, AtPlate::AsBefore, cx)
                });
                let e = e.map(|m| vol(&m.body)).unwrap_err();
                assert_eq!(
                    torn(&e),
                    Some(&named[..]),
                    "round {round} {form} by {d} {proofs:?}"
                );
            }
        }
    }
}

/// Sets the stop at the event `at`, and counts them.
struct StopAt<'a> {
    stop: &'a Stop,
    at: usize,
    seen: AtomicUsize,
}

impl Trace for StopAt<'_> {
    fn event(&self, _: Event) {
        if self.seen.fetch_add(1, Ordering::Relaxed) == self.at {
            self.stop.set();
        }
    }
}

/// On a short grant and at a stop the copy's drag is the budget's refusal or the stop's, never another; and so
/// is Transform Face's refusal of an offset, which rests on the same reading of the nets.
#[test]
fn a_short_grant_and_a_stop_on_the_copy_come_out_as_themselves() {
    let plain = plate(ROUNDS);
    let side = face_at(&plain, on_side(ROUNDS, 0));
    let blends: Vec<_> = (0..4).map(|i| blend_at(&plain, ROUNDS, i)).collect();
    let mut named = [blends[0], blends[3]];
    named.sort_unstable();
    let by = Motion::Offset(mm(-0.4));
    let want = volume(ROUNDS, [-0.4, 0.0, 0.0, 0.0], MovedChamfers::KeepPlane);
    let copy = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
    let raised = on_nets(&plain, &[side], Net::Raised);
    // the volume of a drag, `None` for the refusal by name
    let run = |b: &Brep, drag: bool, grant: u64, stop: &Stop, trace: &dyn Trace| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
        if drag {
            let done = direct::move_faces(b, &[side], by, &mut cx)?;
            return Ok(Some(vol(&done.body)));
        }
        match direct::local::move_faces(b, &[side], by, &mut cx) {
            Err(e) if torn(&e) == Some(&named) => Ok(None),
            Err(e) => Err(OffsetError::Local(e)),
            Ok(done) => panic!("the rounds are left behind: {}", vol(&done.body)),
        }
    };
    for (b, drag) in [(&copy, true), (&copy, false), (&raised, false)] {
        run(b, drag, 1 << 40, &Stop::new(), &NoTrace).unwrap();
        // the least grant that does
        let (mut short, mut enough) = (0, 1 << 40);
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            if run(b, drag, mid, &Stop::new(), &NoTrace).is_ok() {
                enough = mid;
            } else {
                short = mid;
            }
        }
        let some = (0..40).chain((1..40).map(|i| enough * i / 40));
        for grant in some.chain([enough - 1, enough]) {
            match run(b, drag, grant, &Stop::new(), &NoTrace) {
                Ok(done) => {
                    assert_eq!(grant, enough, "{drag}: {grant} of {enough}");
                    assert!(done.is_none_or(|v| (v - want).abs() < 1e-6));
                }
                Err(e) => {
                    assert!(grant < enough, "{drag}: {grant} of {enough}: {e:?}");
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{drag} {grant}: {e:?}");
                }
            }
        }
        let stop = Stop::new();
        stop.set();
        let early = run(b, drag, 1 << 40, &stop, &NoTrace).unwrap_err();
        assert_eq!(early.kind(), ErrorKind::Cancelled, "{drag}: {early:?}");
        for at in 0.. {
            let stop = Stop::new();
            let seen = AtomicUsize::new(0);
            let trace = StopAt {
                stop: &stop,
                at,
                seen,
            };
            let made = run(b, drag, 1 << 40, &stop, &trace);
            if !stop.is_set() {
                break;
            }
            if let Err(e) = made {
                assert_eq!(e.kind(), ErrorKind::Cancelled, "{drag} event {at}: {e:?}");
            }
        }
    }
}
