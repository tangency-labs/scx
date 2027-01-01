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
use scx_offset::{Join, shell};
use scx_planar::{Corner, Region};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_taper::{Span, Taper, extrude};

use crate::sc_b11::{at, chamfer, face_at, fillet, mm, polygon, vol, with_cx};

/// A box 44 by 30 at its foot, 14 high, its walls leaning out by `degrees`, its uprights rounded
/// by 4 and its foot chamfered by 1.5 along each side; shelled `wall`, its top open or its foot.
/// The shell's volume is `want`, in Prove and in Sample, and the body is a clean solid, but that
/// under Prove an open foot may leave [`run_on_pairs`] open.
fn holds(degrees: f64, wall: f64, top_open: bool, want: f64) {
    let may_leave: Option<MayLeave> = if top_open { None } else { Some(run_on_pairs) };
    shelled(
        &chamfered(degrees),
        (degrees, wall, top_open),
        want,
        may_leave,
    );
}

/// The box of [`holds`] before its shell.
fn chamfered(degrees: f64) -> Brep {
    tapered([22.0, 15.0, 14.0], degrees, 1.5)
}

/// A box `2x` by `2y` at its foot and `h` high, its walls leaning out by `degrees`, its uprights
/// rounded by 4 and its foot chamfered by `bevel` along each side.
fn tapered([x, y, h]: [f64; 3], degrees: f64, bevel: f64) -> Brep {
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
    let rounded = fillet(&boxed, &uprights, 4.0);
    chamfer(&rounded, &[[0.0, -y, 0.0]], bevel)
}

/// Judges what a check under Prove leaves open: the case, the body before and after its shell, and
/// the findings.
type MayLeave = fn(&str, (&Brep, &Brep), &Findings);

/// `body`, a box of [`tapered`], shelled and held to `want` as [`holds`] says, but that
/// under Prove `may_leave`, where there is one, judges what stays open.
fn shelled(
    body: &Brep,
    (degrees, wall, top_open): (f64, f64, bool),
    want: f64,
    may_leave: Option<MayLeave>,
) {
    let top = body.vertices().map(|v| v.point().z).fold(0.0, f64::max);
    let open = face_at(body, [0.0, 0.0, if top_open { top } else { 0.0 }]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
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
/// meet anywhere but at the edge they share, asked at that edge: they are tangent along it.
fn round_on_piece(case: &str, (body, made): (&Brep, &Brep), report: &Findings) {
    for open in &report.undecided {
        let Undecided::SsiRefused {
            a,
            b,
            cause: SsiError::Unresolved { at, .. } | SsiError::Untraced { at, .. },
        } = open
        else {
            panic!("{case}: {open:?}");
        };
        let moved = body.face(*a).is_none() && body.face(*b).is_none();
        let beside = share_edge_at(made, [*a, *b], (*at, 1e-3));
        assert!(moved && beside, "{case}: {open:?}");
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

/// A round of 0.5 on the chamfer's lower edge as well. It was rolled on the chamfer's net, and the
/// shell reads the chamfer on that net: the round is found on it and moved with it, to a radius of
/// 0.2. The volumes are the integral of the module docs, with the ball's sweep added.
#[test]
fn a_round_under_a_foot_chamfer_is_moved_with_it() {
    let body = fillet(&chamfered(2.0), &[[0.0, 1.5 - 15.0, 0.0]], 0.5);
    shelled(&body, (2.0, 0.3, true), 942.190_50, Some(round_on_piece));
    shelled(&body, (2.0, 0.3, false), 1_020.300_50, Some(round_on_piece));
}

/// The same round of 0.5 under a chamfer of 1 on a plate, a wall as thick as the round or thicker:
/// the round comes off first. With the walls leaning in, the box of a leaning upright reaches down
/// past its foot, and the closed gap's box reached up to it, as the chamfer's corner edges were
/// taken to gain a rounding at their upper ends, which stay (#4787).
/// Open at the foot the chamfer's pieces run on past it, as without the round.
#[test]
fn a_round_comes_off_beside_uprights_that_lean_in() {
    let plate = |degrees: f64| {
        let bevelled = tapered([25.0, 18.0, 10.0], degrees, 1.0);
        fillet(&bevelled, &[[0.0, 1.0 - 18.0, 0.0]], 0.5)
    };
    let inward = plate(-2.0);
    for (wall, top, foot) in [
        (0.5, 1_619.129_22, 1_666.513_85),
        (1.2, 3_751.023_67, 3_852.088_00),
    ] {
        shelled(&inward, (-2.0, wall, true), top, None);
        shelled(
            &inward,
            (-2.0, wall, false),
            foot,
            Some(run_on_pairs_of_the_plate),
        );
    }
    let outward = plate(2.0);
    shelled(&outward, (2.0, 0.5, true), 1_637.586_15, None);
    shelled(
        &outward,
        (2.0, 0.5, false),
        1_742.744_45,
        Some(run_on_pairs),
    );
}
