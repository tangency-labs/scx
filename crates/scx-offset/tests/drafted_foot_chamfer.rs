// Written for solidcorex. Apache-2.0.
//! Inward shells of a tapered box, its uprights rounded and a chamfer round its foot, open at the
//! top or at the foot (row `PF12044`, #2656). Each volume is held to one found without a kernel:
//! an integral of the walls, the rounds and the ruled chamfer, each moved in along its normals.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Findings, Scope, Undecided};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_offset::{Join, OffsetError, shell};
use scx_planar::{Corner, Region};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_taper::{Span, Taper, extrude};

use crate::sc_b11::{at, chamfer, face_at, fillet, mm, polygon, vol, with_cx};

/// A box as [`shelled`] takes it: half its sides at the foot, its height, the radius of its
/// uprights and its chamfer.
struct Tapered {
    half: [f64; 2],
    height: f64,
    round: f64,
    chamfer: f64,
}

/// A box 44 by 30 at its foot, 14 high, its uprights rounded by 4 and its foot chamfered by 1.5.
const SMALL: Tapered = Tapered {
    half: [22.0, 15.0],
    height: 14.0,
    round: 4.0,
    chamfer: 1.5,
};

/// A box 60 by 40 at its foot, 20 high, its uprights rounded by 5 and its foot chamfered by 2.
const LARGE: Tapered = Tapered {
    half: [30.0, 20.0],
    height: 20.0,
    round: 5.0,
    chamfer: 2.0,
};

fn holds(degrees: f64, wall: f64, top_open: bool, want: f64) {
    shelled(&SMALL, degrees, wall, top_open, want);
}

/// The box `of`, its walls leaning out by `degrees`, its uprights rounded and its foot chamfered
/// along each side; shelled `wall`, its top open or its foot. The shell's volume is `want`, in
/// Prove and in Sample, and the body is a clean solid, but that under Prove an open foot may
/// leave [`run_on_pairs`] open.
fn shelled(of: &Tapered, degrees: f64, wall: f64, top_open: bool, want: f64) {
    shelled_from(
        &made(of, degrees),
        of.height,
        (degrees, wall, top_open),
        &[Proofs::Prove, Proofs::Sample],
        want,
    );
}

/// The box `of`, its walls leaning out by `degrees`, its uprights rounded and its foot chamfered.
fn made(of: &Tapered, degrees: f64) -> Brep {
    let ([x, y], h) = (of.half, of.height);
    let lean = fmath::tan(degrees * (PI / 180.0));
    let boxed = with_cx(|cx| {
        let outline = polygon(&[[-x, -y], [x, -y], [x, y], [-x, y]]);
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let taper = Taper::new(-degrees * (PI / 180.0), Corner::Extend);
        let span = Span::new(mm(0.0), mm(h));
        extrude(&region, &at([0.0; 3]), span, taper, cx)
            .unwrap()
            .body
    });
    let middle = 0.5 * h;
    let (a, b) = (x + lean * middle, y + lean * middle);
    let uprights = [[-a, -b], [a, -b], [a, b], [-a, b]].map(|[p, q]| [p, q, middle]);
    let rounded = fillet(&boxed, &uprights, of.round);
    chamfer(&rounded, &[[0.0, -y, 0.0]], of.chamfer)
}

/// [`shelled`] of a box of the height `h` as it was made, or as a copy of it, in `modes`.
fn shelled_from(
    body: &Brep,
    h: f64,
    (degrees, wall, top_open): (f64, f64, bool),
    modes: &[Proofs],
    want: f64,
) {
    let may_leave: Option<MayLeave> = if top_open { None } else { Some(run_on_pairs) };
    judged(body, h, (degrees, wall, top_open), modes, want, may_leave);
}

/// Judges what a check under Prove leaves open: the case, the body before and after its shell, and
/// the findings.
type MayLeave = fn(&str, (&Brep, &Brep), &Findings);

/// [`shelled_from`], but that under Prove `may_leave`, where there is one, judges what stays open.
fn judged(
    body: &Brep,
    h: f64,
    (degrees, wall, top_open): (f64, f64, bool),
    modes: &[Proofs],
    want: f64,
    may_leave: Option<MayLeave>,
) {
    let open = face_at(body, [0.0, 0.0, if top_open { h } else { 0.0 }]);
    for &proofs in modes {
        let case = format!("{degrees} degrees, wall {wall}, top {top_open}, {proofs:?}");
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(body, &[open], mm(-wall), Join::Extend, &mut cx);
        let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}")).body;
        let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "{case}: {report:?}"
        );
        match may_leave {
            Some(judge) if proofs == Proofs::Prove => judge(&case, (body, &made), &report),
            _ => assert!(report.is_clean(), "{case}: {report:?}"),
        }
        let got = vol(&made);
        assert!((got - want).abs() < 1e-4, "{case}: {got} for {want}");
    }
}

/// All that `report` leaves open is whether two moved pieces of the chamfer meet anywhere but at
/// the edge they share, asked within the resolution of that edge: they are tangent along it as far
/// as the chamfer went, and turn apart from there on.
fn run_on_pairs(case: &str, bodies: (&Brep, &Brep), report: &Findings) {
    pairs_within(1e-3, case, bodies, report);
}

/// [`run_on_pairs`] on the plate under a wall of 1.2: asked 4.03e-3 beside the edge, at the same eight
/// places as on the plate without the round.
fn run_on_pairs_of_the_plate(case: &str, bodies: (&Brep, &Brep), report: &Findings) {
    pairs_within(5e-3, case, bodies, report);
}

/// What [`run_on_pairs`] says, each spot no farther than `near` from the shared edge.
fn pairs_within(near: f64, case: &str, (body, made): (&Brep, &Brep), report: &Findings) {
    let piece = |f: FaceId| {
        body.face(f).is_none() && matches!(made.face(f).unwrap().surface(), Surface::Nurbs(_))
    };
    for open in &report.undecided {
        let Undecided::SsiRefused {
            a,
            b,
            cause: SsiError::Unresolved { at, size },
        } = open
        else {
            panic!("{case}: {open:?}");
        };
        assert!(
            piece(*a) && piece(*b) && size.mm() < 1e-5,
            "{case}: {open:?}"
        );
        let beside = share_edge_at(made, [*a, *b], (*at, near));
        assert!(beside, "{case}: {open:?}");
    }
}

/// Whether the faces `pair` of `made` share an edge that passes `at` nearer than `near`.
fn share_edge_at(made: &Brep, mut pair: [FaceId; 2], (at, near): (Point3, f64)) -> bool {
    pair.sort_unstable();
    made.edges().any(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let mut faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        faces.sort_unstable();
        faces == pair
            && (0..=4096).any(|k| {
                let t = interval.min() + interval.length() * f64::from(k) / 4096.0;
                (curve.point(t) - at).length() < near
            })
    })
}

/// All that `report` leaves open is whether a moved piece of the chamfer and the moved round on it
/// meet anywhere but at the edge they share, asked within the resolution of that edge: they are
/// tangent along it. The two are told by how high they reach, in a box of [`SMALL`] with a wall of 0.3
/// and a round of 0.5: the moved round from 0.3 to 0.36, the chamfer's pieces to more than 1.
fn round_on_piece(case: &str, (body, made): (&Brep, &Brep), report: &Findings) {
    let reach = |f: FaceId| {
        let face = made.face(f).unwrap();
        let tops = face.uses().map(|u| u.start().point().z);
        (body.face(f).is_none() && matches!(face.surface(), Surface::Nurbs(_)))
            .then(|| tops.fold(0.0, f64::max))
    };
    let round = |f: FaceId| reach(f).is_some_and(|z| z > 0.31 && z < 0.5);
    let piece = |f: FaceId| reach(f).is_some_and(|z| z > 1.0);
    for open in &report.undecided {
        let Undecided::SsiRefused { a, b, cause } = open else {
            panic!("{case}: {open:?}");
        };
        let at = match cause {
            SsiError::Unresolved { at, size } if size.mm() < 1e-5 => at,
            SsiError::Untraced { at, .. } => at,
            _ => panic!("{case}: {open:?}"),
        };
        let pair = (round(*a) && piece(*b)) || (piece(*a) && round(*b));
        let beside = share_edge_at(made, [*a, *b], (*at, 1e-3));
        assert!(pair && beside, "{case}: {open:?}");
    }
}

/// Where a wall and an upright's round, tangent to each other, run into the chamfer, a thin wall
/// parts the corner in two that both of them still hold within the resolution.
#[test]
fn a_thin_wall_is_shelled_over_a_foot_chamfer() {
    holds(-2.0, 0.3, true, 923.050_09);
    holds(2.0, 0.3, true, 942.744_19);
}

/// Open at the foot, the chamfer's pieces run on past it, where they turn apart: the edge between
/// them goes on where their offsets cross.
#[test]
fn a_chamfered_foot_is_shelled_open() {
    holds(-2.0, 0.3, false, 961.647_68);
    holds(-2.0, 1.1, false, 3_377.247_73);
}

/// The normals of two pieces of the chamfer differ by a hair at their edge's end, which a thick wall
/// makes more than the resolution: they are tangent there all the same.
#[test]
fn a_thick_wall_is_shelled_over_a_foot_chamfer() {
    holds(-10.0, 1.6, true, 4_436.943_99);
}

/// Leaning out by a fraction of a degree, the chamfer under each wall ends in a piece of the
/// uprights' cones a hundredth of a millimetre wide, at whose edge the chamfer's rulings begin to
/// turn (row `PF12647`). The offset's net has a knot for that turn, however narrow the piece, or
/// it is refined toward the edge without end. With a wall of 2 at 0.3 degrees the chamfer's net
/// would go on past the apex of those cones: it stops short of there.
#[test]
fn a_box_that_leans_out_a_little_is_shelled_over_a_foot_chamfer() {
    for (degrees, wall, want) in [
        (0.3, 0.2, 1_188.829_18),
        (0.3, 2.0, 11_128.055_47),
        (1.0, 3.0, 16_148.489_84),
        (2.0, 2.0, 11_244.857_50),
    ] {
        shelled(&LARGE, degrees, wall, true, want);
    }
}

/// Over uprights rounded by twice the wall the cones' offsets have their apex a third of a chamfer
/// past the foot (row `PF12647`): the nets are run on almost to it, where a fit has no direction left
/// to hold, and are cut back to their faces.
#[test]
fn a_foot_chamfer_near_its_offsets_apex_leaves_no_crease() {
    let of = Tapered {
        round: 2.0,
        chamfer: 1.0,
        ..LARGE
    };
    shelled(&of, 1.0, 1.0, true, 6_021.815_20);
}

/// A wall as thick as the chamfer, over small rounds (row `PF12647`). Under Sample it is refused
/// when the nets are run on past each side by no more than that side's own margin. With the foot
/// open the chamfer's nets folded past their faces (#3351).
#[test]
fn a_wall_as_thick_as_the_foot_chamfer_is_shelled() {
    let of = Tapered {
        half: [17.0, 11.0],
        height: 12.0,
        round: 3.0,
        chamfer: 0.8,
    };
    shelled(&of, 3.0, 0.8, true, 1_527.449_64);
    shelled(&of, 3.0, 0.8, false, 1_638.717_66);
}

/// Boxes whose chamfer's nets go on past the apex of their offsets and not past their own (row `PF12647`,
/// review 1419E): such an offset is made as it is. Cut a thousandth of the way short of that apex, the
/// narrow pieces beside the uprights were less than the resolution wide at the net's end: a corner
/// of the first was not found under Prove, and whether two pieces of the second meet twice was left
/// open. The third, open at its foot, needs its nets as far as that apex. The first is a copy
/// on exact nets, which is to give what the box itself gives.
#[test]
fn a_foot_chamfer_past_its_offsets_apex_alone_is_not_cut() {
    let both = [Proofs::Prove, Proofs::Sample];
    let leaning_out = made(&LARGE, 2.0);
    let copy = scx_bodyq::nurbs_twin(&leaning_out, &[]).unwrap().body;
    shelled_from(&copy, LARGE.height, (2.0, 1.0, true), &both, 5_831.799_14);
    shelled(&LARGE, -1.0, 3.0, true, 15_950.455_12);
    // under Prove whether two pieces that run on past the foot meet again there is not decided
    let leaning_in = made(&LARGE, -1.0);
    let ask = (-1.0, 2.0, false);
    shelled_from(&leaning_in, LARGE.height, ask, &both[1..], 11_550.826_20);
}

/// Between the two refused below, at 1.3 degrees: refused under Prove as well until a margin was read
/// from its own edge (#2713). No net folds here.
#[test]
fn leaning_in_by_1_3_at_a_wall_of_3_2() {
    shelled(&LARGE, -1.3, 3.2, true, 16_853.944_84);
}

/// Leaning in by 1 and 1.4 degrees, at a wall of 3.2, a net cut back where it had no normal folds all the
/// same past the hollow's chamfer. The shell is refused by name under Prove, as with no cut, and no
/// folded body is given out.
#[test]
fn a_net_that_folds_though_it_was_cut_back_is_refused() {
    for degrees in [-1.0, -1.4] {
        let body = made(&LARGE, degrees);
        let top = face_at(&body, [0.0, 0.0, LARGE.height]);
        let (doc, settings) = (
            Document::default(),
            Settings::new().with_proofs(Proofs::Prove),
        );
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let said = shell(&body, &[top], mm(-3.2), Join::Extend, cx).map(|_| ());
        assert!(
            matches!(said, Err(OffsetError::ContinuationUndefined { .. })),
            "{degrees}: {said:?}"
        );
    }
}

/// A round of 0.5 on the chamfer's lower edge as well. It was rolled on the chamfer's net, and the
/// shell reads the chamfer on that net: the round is found on it and moved with it, to a radius of
/// 0.2. The volumes are the integral of the module docs, with the ball's sweep added.
#[test]
fn a_round_under_a_foot_chamfer_is_moved_with_it() {
    let (both, leave) = (
        [Proofs::Prove, Proofs::Sample],
        Some(round_on_piece as MayLeave),
    );
    let body = fillet(&made(&SMALL, 2.0), &[[0.0, 1.5 - 15.0, 0.0]], 0.5);
    judged(&body, 14.0, (2.0, 0.3, true), &both, 942.190_50, leave);
    judged(&body, 14.0, (2.0, 0.3, false), &both, 1_020.300_50, leave);
}

/// The same round of 0.5 under a chamfer of 1 on a plate, a wall as thick as the round or thicker:
/// the round comes off first. With the walls leaning in, the box of a leaning upright reaches down
/// past its foot, and the closed gap's box reached up to it, as the chamfer's corner edges were
/// taken to gain a rounding at their upper ends, which stay (#4787).
/// Open at the foot the chamfer's pieces run on past it, as without the round.
#[test]
fn a_round_comes_off_beside_uprights_that_lean_in() {
    let of = Tapered {
        half: [25.0, 18.0],
        height: 10.0,
        round: 4.0,
        chamfer: 1.0,
    };
    let both = [Proofs::Prove, Proofs::Sample];
    let plate = |degrees: f64| fillet(&made(&of, degrees), &[[0.0, 1.0 - 18.0, 0.0]], 0.5);
    let inward = plate(-2.0);
    for (wall, top, foot) in [
        (0.5, 1_619.129_22, 1_666.513_85),
        (1.2, 3_751.023_67, 3_852.088_00),
    ] {
        judged(&inward, 10.0, (-2.0, wall, true), &both, top, None);
        let leave = Some(run_on_pairs_of_the_plate as MayLeave);
        judged(&inward, 10.0, (-2.0, wall, false), &both, foot, leave);
    }
    let outward = plate(2.0);
    judged(&outward, 10.0, (2.0, 0.5, true), &both, 1_637.586_15, None);
    let leave = Some(run_on_pairs as MayLeave);
    judged(
        &outward,
        10.0,
        (2.0, 0.5, false),
        &both,
        1_742.744_45,
        leave,
    );
}

/// The step by which a wall and an upright's round part at the chamfer (row `PF12044`): one so long that
/// its beginning lies on one of them alone, and one whose end is crossed by two pieces of the
/// chamfer a little more than the resolution apart.
#[test]
fn a_longer_step_beside_a_tangent_edge_starts_on_both_faces() {
    shelled(&LARGE, -1.0, 1.5, true, 8_438.862_54);
    let narrow = Tapered {
        chamfer: 1.0,
        ..LARGE
    };
    shelled(&narrow, 10.0, 0.2, true, 1_285.705_46);
}
