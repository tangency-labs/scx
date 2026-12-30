// Written for solidcorex. Apache-2.0.
//! Row `PF10346` (solidcore's #41009): a plate's side moved in beside a boss whose foot blend runs
//! over that side's rounded corner. The foot comes off first, the corner after it, and both go back
//! where the side now stands. The corner must not be left where it was for the moved side to cut, as
//! a lug's tip is, nor the foot be left hanging over the corner's new place (row `PF10364`): every
//! volume here is the plate's by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::{Curve, Ellipse};
use scx_local::{DeleteRefusal, DeleteUnsupported, LocalCause, LocalError, LocalRefusal, Motion};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::error::ErrorKind;
use scx_num::units::{Accuracy, Length};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, direct, offset_faces};
use scx_surface::Surface;

use crate::sc_b12::{
    block, chamfer, cylinder, edge_at, extrude_xy, face_at, fillet, frame, mm, offset_at, polygon,
    rel, sound, union, vol, with_cx,
};

/// A 40 x 50 x 8 plate about the origin, its corners rounded 9, with a boss `R` = 7 wide and 6 high
/// at `at`, its foot rounded `foot`.
fn plate(at: [f64; 2], foot: f64) -> Brep {
    fillet(&bare(at), &[[at[0] - 7.0, at[1], 8.0]], foot)
}

/// [`plate`] with the boss's foot sharp.
fn bare(at: [f64; 2]) -> Brep {
    turned(at, 0.0)
}

/// [`bare`] with the seam of the boss's wall `seam` degrees round from x.
fn turned(at: [f64; 2], seam: f64) -> Brep {
    let mut b = block([-20.0, -25.0, 0.0], [40.0, 50.0, 8.0]);
    for [x, y] in [[20.0, 25.0], [20.0, -25.0], [-20.0, 25.0], [-20.0, -25.0]] {
        b = fillet(&b, &[[x, y, 4.0]], 9.0);
    }
    let (sin, cos) = (
        scx_num::fmath::sin(seam.to_radians()),
        scx_num::fmath::cos(seam.to_radians()),
    );
    let on = frame([at[0], at[1], 7.0], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    let boss = with_cx(|cx| scx_make::cylinder(&on, mm(7.0), mm(7.0), cx));
    union(&b, &boss.unwrap().body)
}

/// The volume of a foot blend `foot` wide about a boss `b` in radius at `at`, summed over the angle
/// about the boss, along each ray up to where the plate, the points `on` it, ends.
fn foot_volume(at: [f64; 2], b: f64, foot: f64, round: bool, on: impl Fn([f64; 2]) -> bool) -> f64 {
    let end = b + foot;
    // the integral of (height * radius) from the boss out to `r`
    let sum = |r: f64| {
        if !round {
            return end * (r * r - b * b) / 2.0 - (r * r * r - b * b * b) / 3.0;
        }
        // from the foot's own edge in to `q` short of it
        let short = |q: f64| {
            let s = (foot * foot - q * q).max(0.0).sqrt();
            let i0 = (q * s + foot * foot * scx_num::fmath::asin(q / foot)) / 2.0;
            end * (foot * q - i0) - (foot * q * q / 2.0 + s * s * s / 3.0)
        };
        short(foot) - short(end - r)
    };
    let n = 20_000;
    let step = 2.0 * PI / f64::from(n);
    let mut v = 0.0;
    for i in 0..n {
        let a = (f64::from(i) + 0.5) * step;
        let ray = [scx_num::fmath::cos(a), scx_num::fmath::sin(a)];
        let (mut lo, mut hi) = (b, end);
        for _ in 0..45 {
            let mid = f64::midpoint(lo, hi);
            if on([at[0] + mid * ray[0], at[1] + mid * ray[1]]) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        v += sum(lo) * step;
    }
    v
}

/// The volume of [`plate`] with its +x side at `x`, its foot rounded or chamfered.
fn volume_of(at: [f64; 2], foot: f64, round: bool, x: f64) -> f64 {
    let on = |p: [f64; 2]| {
        let (dx, dy) = (p[0] - (x - 9.0), p[1] - 16.0);
        p[0] < x && p[1] < 25.0 && !(dx > 0.0 && dy > 0.0 && dx * dx + dy * dy > 81.0)
    };
    ((x + 20.0) * 50.0 - (4.0 - PI) * 81.0) * 8.0
        + PI * 49.0 * 6.0
        + foot_volume(at, 7.0, foot, round, on)
}

fn volume(at: [f64; 2], foot: f64, x: f64) -> f64 {
    volume_of(at, foot, true, x)
}

/// `made` is a sound part of volume `want`.
fn right(what: &str, made: &Brep, want: f64) {
    sound(what, made);
    let got = vol(made);
    assert!(rel(got, want) < 1e-8, "{what}: {got}, not {want}");
}

/// How a foot's rails on the plate are held: the same curve to the part, whatever its kind.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Held {
    /// As built, a circle.
    Circle,
    /// An ellipse of equal radii.
    Ellipse,
    /// That ellipse in five pieces.
    Pieces,
    /// A net's arc.
    Net,
    /// An ellipse a little wide of the circle, within the record it carries.
    Record,
}

impl Held {
    /// Whether the operation takes the part apart as it does the one with circles. A net's arc and
    /// a wide record can stop it sooner, by name.
    fn drawn(self) -> bool {
        !matches!(self, Self::Net | Self::Record)
    }

    /// Whether the foot is read as the blend it is, and comes off and goes back: its rails are
    /// circles. The move beside another is refused where it would leave that foot or the corner.
    fn read(self) -> bool {
        self == Self::Circle
    }
}

const HELD: [Held; 5] = [
    Held::Circle,
    Held::Ellipse,
    Held::Pieces,
    Held::Net,
    Held::Record,
];

/// `part` with the circles of its foot's round at the plate's top, z 8, held as `held` says.
fn railed(part: &Brep, held: Held) -> Brep {
    const WIDE: f64 = 1e-4;
    let doc = Document::with_resolution(part.resolution());
    let foot = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_) | Surface::Cone(_)))
        .unwrap()
        .id();
    let mut draft = part.edit();
    let (mut beside, mut rails) = (BTreeSet::new(), 0);
    for e in part.edges() {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        else {
            continue;
        };
        if (c.frame().origin().z - 8.0).abs() > 1e-9 || !e.fins().any(|n| n.face == foot) {
            continue;
        }
        rails += 1;
        beside.extend(e.fins().map(|n| n.face));
        let r = c.radius().mm();
        let ellipse =
            |b: f64| Curve::Ellipse(Ellipse::new(*c.frame(), mm(r), mm(b), c.sense()).unwrap());
        let curve = match held {
            Held::Circle => continue,
            Held::Ellipse | Held::Pieces => ellipse(r),
            Held::Net => Curve::Nurbs(Arc::new(Curve::Circle(*c).nurbs_over(*interval).unwrap())),
            Held::Record => ellipse(r + WIDE),
        };
        let interval = *interval;
        let geom = draft.edge_mut(e.id()).unwrap();
        geom.shape = EdgeShape::Curve { curve, interval };
        if held == Held::Record {
            geom.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(WIDE)).unwrap(),
                basis: Basis::Stated,
            }));
        }
        if held == Held::Pieces {
            for i in (1..5).rev() {
                let t = interval.min() + interval.length() * f64::from(i) / 5.0;
                draft.split_edge(e.id(), t).unwrap();
            }
        }
    }
    assert!(rails > 0);
    if matches!(held, Held::Net | Held::Record) {
        for f in beside {
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            draft
                .write_pcurves_fitting(f, &doc, Proofs::Sample, budget, stop)
                .unwrap();
        }
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The corner, left behind, made the part 12.6 too large at -0.2 with nothing said. The foot runs
/// over the plate's other side too.
#[test]
fn a_corner_under_a_foot_that_runs_over_the_next_side_too_follows_its_side() {
    let at = [12.1, 17.5];
    let part = plate(at, 0.6);
    assert!(rel(vol(&part), volume(at, 0.6, 20.0)) < 1e-10);
    for d in [-0.05, -0.2] {
        let made = offset_at(&part, &[([20.0, 0.0, 4.0], d)]).unwrap();
        right("moved", &made, volume(at, 0.6, 20.0 + d));
    }
}

/// The round on the upright edge between the plate's +x side and the side beyond it.
fn corner_of(part: &Brep, y: f64) -> (FaceId, FaceId) {
    let side = face_at(part, [20.0, 0.0, 4.0]);
    let edge = edge_at(part, [20.0, y, 4.0]);
    let mut round = part.edge(edge).unwrap().fins().map(|n| n.face);
    (side, round.find(|f| *f != side).unwrap())
}

/// A plate whose +x side meets a side leaning 20 degrees in a corner of 70, rounded 8: narrower than
/// a right angle as a lug's tip is, but with the foot of a boss over it. It was left behind (31
/// too large). On a short budget the move is an error, and never another part.
#[test]
fn a_narrow_corner_under_a_foot_follows_its_side_on_any_budget() {
    let lean = 20_f64.to_radians();
    let (sin, cos) = (scx_num::fmath::sin(lean), scx_num::fmath::cos(lean));
    let far = 25.0 - 40.0 * sin / cos;
    let outline = [[20.0, -25.0], [20.0, 25.0], [-20.0, far], [-20.0, -25.0]];
    let mut plate = extrude_xy(polygon(&outline), 0.0, 8.0);
    for ([x, y], r) in outline.into_iter().zip([4.0, 8.0, 4.0, 4.0]) {
        plate = fillet(&plate, &[[x, y, 4.0]], r);
    }
    // the corner round's centre, and the boss 2.8 from it, 100 degrees round from the side
    let y = 25.0 - 8.0 * (1.0 + sin) / cos;
    let turn = 100_f64.to_radians();
    let at = [
        12.0 + 2.8 * scx_num::fmath::cos(turn),
        y + 2.8 * scx_num::fmath::sin(turn),
    ];
    let boss = cylinder([at[0], at[1], 7.0], [0.0, 0.0, 1.0], 5.0, 6.0);
    let part = fillet(&union(&plate, &boss), &[[at[0] - 5.0, at[1], 8.0]], 0.3);
    // the plate with its side at 20 + d by hand: the outline less what each corner's round takes,
    // `r^2 (cot(t / 2) - (PI - t) / 2)` at an angle of `t`
    let want = |d: f64| {
        let (x, top) = (20.0 + d, 25.0 + d * sin / cos);
        let taken = |r: f64, t: f64| {
            let half = t / 2.0;
            let cot = scx_num::fmath::cos(half) / scx_num::fmath::sin(half);
            r * r * (cot - (PI - t) / 2.0)
        };
        let square = PI / 2.0;
        let area = (x + 20.0) * (f64::midpoint(top, far) + 25.0)
            - 2.0 * taken(4.0, square)
            - taken(4.0, square + lean)
            - taken(8.0, square - lean);
        let round = [x - 8.0, top - 8.0 * (1.0 + sin) / cos];
        let on = |p: [f64; 2]| {
            let (dx, dy) = (p[0] - round[0], p[1] - round[1]);
            // past both ends of the corner's round, straight out from its middle to either side
            let past = dy > 0.0 && dx * cos + dy * sin > 0.0;
            p[0] < x && (p[1] - top) * cos < (p[0] - x) * sin && !(past && dx * dx + dy * dy > 64.0)
        };
        area * 8.0 + PI * 25.0 * 5.0 + foot_volume(at, 5.0, 0.3, true, on)
    };
    assert!(rel(vol(&part), want(0.0)) < 1e-8, "{}", want(0.0));
    // the foot's rail held as anything but a circle was no blend's, and the corner was left behind
    for held in HELD {
        let part = railed(&part, held);
        let (side, corner) = corner_of(&part, y);
        let made = with_cx(|cx| offset_faces(&part, &[(side, mm(-0.4))], Join::Extend, cx));
        match made {
            Ok(made) => right(&format!("{held:?}"), &made.body, want(-0.4)),
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::GapDoesNotClose { faces, .. },
            )))) if !held.read() => assert_eq!(faces, vec![corner], "{held:?}"),
            Err(e) => panic!("{held:?}: {e:?}"),
        }
    }
    let (side, _) = corner_of(&part, y);
    let (doc, stop) = (Document::default(), Stop::new());
    // the kind of the error on a budget, `None` for the part
    let error = |limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match offset_faces(&part, &[(side, mm(-0.4))], Join::Extend, &mut cx) {
            Err(e) => Some(e.kind()),
            Ok(done) => {
                right(&format!("{limit}"), &done.body, want(-0.4));
                None
            }
        }
    };
    let (mut limit, mut spent) = (1, 0);
    while let Some(kind) = error(limit) {
        spent += u32::from(kind == ErrorKind::Exhausted);
        limit += limit / 4 + 1;
    }
    assert!(spent > 0);
}

/// Where the corner does come off under the foot, it follows the side as before.
#[test]
fn a_corner_that_comes_off_under_a_foot_follows_its_side() {
    let at = [12.0, 15.2];
    let part = plate(at, 2.0);
    for d in [-0.9, -0.2, 0.5] {
        let made = offset_at(&part, &[([20.0, 0.0, 4.0], d)]).unwrap();
        sound("moved", &made);
        let want = volume(at, 2.0, 20.0 + d);
        assert!(
            rel(vol(&made), want) < 1e-10,
            "{d}: {} against {want}",
            vol(&made)
        );
    }
}

/// Row `PF10364`: here the corner comes off and goes back, and its new round took the plate away from
/// under the foot, which stayed whole and hung over it, 0.033 too much. The face offset cuts the foot
/// along it. The direct move does not take the foot off yet: refused, naming the foot. Out by 2 the
/// corner has left the foot, which runs over the plate's other side alone, and both build.
#[test]
fn a_foot_is_not_left_hanging_over_the_corner_that_follows_a_side() {
    let at = [11.5, 16.9];
    let part = plate(at, 1.2);
    assert!(rel(vol(&part), volume(at, 1.2, 20.0)) < 1e-10);
    let side = [20.0, 0.0, 4.0];
    let foot = face_at(
        &part,
        [
            at[0] - 7.0 - 1.2 * (1.0 - FRAC_1_SQRT_2),
            at[1],
            8.0 + 1.2 * (1.0 - FRAC_1_SQRT_2),
        ],
    );
    let direct = |part: &Brep, d: f64| {
        let by = Motion::Offset(Length::from_mm(d));
        with_cx(|cx| direct::move_faces(part, &[face_at(part, side)], by, cx)).map(|m| m.body)
    };
    for held in HELD {
        let part = railed(&part, held);
        for d in [-0.05, -0.2, 2.0] {
            let faces = [
                (held.read(), offset_at(&part, &[(side, d)])),
                (false, direct(&part, d)),
            ];
            for (recut, made) in faces {
                let what = format!("{held:?} {d} recut {recut}");
                match made {
                    Ok(made) if recut || d > 0.0 => {
                        right(&what, &made, volume(at, 1.2, 20.0 + d));
                    }
                    Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                        face,
                        why: BlendWhy::Hanging,
                    })) if !recut && d < 0.0 => assert_eq!(face, foot, "{what}"),
                    Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
                        DeleteRefusal::GapDoesNotClose { .. },
                    )))) if !held.drawn() => {}
                    other => panic!("{what}: {:?}", other.map(|b| vol(&b))),
                }
            }
        }
    }
}

/// The same under a foot chamfered instead of rounded, whose rail on the plate is a circle of its cone.
#[test]
fn a_chamfered_foot_is_not_left_hanging_either() {
    let at = [11.5, 16.9];
    let part = chamfer(&bare(at), &[[at[0] - 7.0, at[1], 8.0]], 1.2);
    let side = [20.0, 0.0, 4.0];
    assert!(rel(vol(&part), volume_of(at, 1.2, false, 20.0)) < 1e-8);
    let foot = face_at(&part, [at[0] - 7.6, at[1], 8.6]);
    for held in HELD {
        match offset_at(&railed(&part, held), &[(side, -0.2)]) {
            Ok(made) if held.read() => {
                right("chamfered", &made, volume_of(at, 1.2, false, 19.8));
            }
            Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                face,
                why: BlendWhy::Hanging,
            })) if !held.read() => assert_eq!(face, foot, "{held:?}"),
            Err(OffsetError::Local(LocalError::Unsupported(LocalCause::Delete(
                DeleteUnsupported::MixedLoops { .. },
            )))) if !held.drawn() => {}
            other => panic!("{held:?}: {:?}", other.map(|b| vol(&b))),
        }
    }
}

/// The side moved in, and out until the corner stands clear of the foot, which is then whole again. Wherever the
/// boss's seam is: at 45 and 90 degrees it runs into the foot where the corner cuts it.
#[test]
fn a_side_moves_out_until_its_corner_is_clear_of_the_foot_wherever_the_seam_is() {
    let at = [11.5, 16.9];
    for seam in [0.0, 45.0, 90.0, 180.0, 270.0] {
        for round in [true, false] {
            let blend = if round { fillet } else { chamfer };
            let foot = [[at[0] - 4.2, at[1] - 5.6, 8.0]];
            let part = blend(&turned(at, seam), &foot, 1.2);
            right("the part", &part, volume_of(at, 1.2, round, 20.0));
            let side = face_at(&part, [20.0, 0.0, 4.0]);
            for by in [-0.2, 0.5, 2.0, 3.0] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("seam {seam}, round {round}, by {by}, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (doc, mut scratch) = (Document::default(), Scratch::new());
                    let stop = Stop::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = offset_faces(&part, &[(side, mm(by))], Join::Extend, &mut cx);
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
                    right(&what, &made, volume_of(at, 1.2, round, 20.0 + by));
                }
            }
        }
    }
}
