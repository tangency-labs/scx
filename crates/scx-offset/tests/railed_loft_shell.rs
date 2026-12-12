// Written for solidcorex. Apache-2.0.
//! SolidCraft's shell of a railed loft between rounded rectangles (rows PF2625, PF2933;
//! SolidCraft's `shell_regressions::a_shell_of_a_railed_loft_between_rounded_rectangles_builds`):
//! a loft from a 100 x 50 rounded rectangle (radius 5) at `z = 0` to a 120 x 70 one at
//! `z = 100`, along two fit-point rails, shelled 2 mm inward with its top (face 9) open, as
//! SolidCraft hands the loft over. Each corner face is a degree-4 quarter round whose margin
//! reaches 0.96 of its domain past its end: continued as its end pieces' own polynomial it
//! lost its normal there, and the fit of its offset ran 334 s to a refusal. Continued Ruled, as
//! the pin continues it (every face, since one face's own continuation is not proved to keep
//! its normal), it builds: the loft's nine faces less the top, each offset inward, and the rim
//! between them, 19 faces, a solid (Full-clean when checked by hand). The pin builds the same
//! 19 faces.
// The pin's own loft, shelled the same way, builds too (row PF2950).
// perf: about 33 s in a test build (the shell; 615G instructions in release against the pin's
// 204G, SD345). The body is checked to `Scope::Import`: its Full check is clean but adds
// 340 s here (9.2T instructions in release, the Full-only finds; SD row asked), so it is run
// by hand, not in the suite.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_mass::{Estimate, RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_offset::{Join, shell};
use scx_tess::MeshTolerance;

fn loft(doc: Document) -> Brep {
    scx_record::read_text(
        include_str!("data/railed_loft.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// The same loft as SolidCraft makes it on the pin (rows PF2947, PF2950), opened from the
/// pin's own body and written as an scx record: its top is face 0, its walls cubic by quartic
/// nets whose wall seams are G1 and whose knots along the rails are C2.
fn pin_loft(doc: Document) -> Brep {
    scx_record::read_text(
        include_str!("data/pin_railed_loft.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// Every face of `b` meshes under its proved bounds: at a hundredth of its size (1 mm here,
/// SolidCraft's check that every face meshes), chord alone and under a smallest angle of
/// 0.35 rad, and at a hundredth of a millimetre under that angle (row PF3190).
fn meshes_whole(b: &Brep) {
    let size = scx_tess::extent(b);
    for (chord, least) in [(1.0, None), (1.0, Some(0.35)), (0.01, Some(0.35))] {
        let mut spec = MeshTolerance::chord(chord)
            .spec(size, b.resolution())
            .unwrap();
        if let Some(a) = least {
            spec = spec.with_min_angle(a).unwrap();
        }
        let (plan, _) = scx_tess::display_plan(
            b,
            &spec,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            plan.is_whole(),
            "chord {chord}, angle {least:?}: {:?}",
            plan.unmeshed
        );
    }
}

fn vol(b: &Brep) -> Estimate {
    volume(
        b,
        RelAccuracy::new(1e-4).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The shell's volume found independently of scx (row PF2947): the loft's volume less the
/// cavity's, each by the divergence theorem with the field `(x, y, 0) / 2`, which is zero on
/// the flat bottom, top and cavity floor. So only the walls count: the loft's eight wall
/// patches and their exact 2 mm inward offsets `S - 2 n` (normals from the patches' own first
/// and second derivatives), each offset trimmed to `2 <= z <= 100`. No offset needs its patch
/// continued past its domain. Integrated by Gauss-Legendre on every knot span, the same to
/// 1e-9 at 10 and 20 points: loft 444254.7417671, cavity 380542.5979541.
const TRUTH: f64 = 444_254.741_767_1 - 380_542.597_954_1;

/// The shell builds as SolidCraft asks: 19 faces, clean to `Scope::Import` (Full by hand, see
/// the file's perf note), its volume the independent [`TRUTH`] to the integration's error
/// plus the resolution's zone over the shell's area (each offset face may stand off its exact
/// offset by the zone). Every face meshes ([`meshes_whole`]): the four corners' offsets were
/// left out (PF3190), their edges with the walls beside them fitted within the zone of a
/// crease of their nets and wandering across it.
#[test]
fn a_railed_loft_shells_two_millimetres_with_its_top_open() {
    let doc = Document::default();
    let body = loft(doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = shell(
        &body,
        &[FaceId::from_raw(9)],
        Length::from_mm(-2.0),
        Join::Extend,
        &mut cx,
    )
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    assert_eq!(made.faces().count(), 19);
    let found = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    assert!(found.is_clean(), "{found:?}");
    meshes_whole(&made);
    let shell_area = area(
        &made,
        RelAccuracy::new(1e-4).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let got = vol(&made);
    let allowed = got.error + doc.resolution().zone().mm() * shell_area;
    assert!(
        (got.value - TRUTH).abs() <= allowed,
        "shell volume {} against {TRUTH}: off by more than {allowed}",
        got.value
    );
}

/// The pin's loft's shell volume found independently (row PF2947), as for [`TRUTH`]: loft
/// 444253.13782, shell 63697.61925. The pin's own shell measures 63697.61250 (SMLib, 1e-8).
const PIN_LOFT_TRUTH: f64 = 63_697.619_25;

/// The shell of the pin's own loft builds (row PF2950). Its wall seams run on past the
/// loft's bottom (PF2722), and the moved run-on meets the moved seam with a slope jump; along
/// the seam the walls are only C2 at their knots, so the moved seam's curvature jumps there.
/// One cubic through uniform stations stalled at 1.3e-4 against 5e-6 and the join of edge 9
/// was refused as a `Crease` after 10 s; fitted in pieces cut at those parameters and joined
/// C0, it builds. 19 faces as the pin's, clean to `Scope::Import` (Full by hand), its volume
/// the independent truth to the integration's error plus the zone over the shell's area.
// perf: about 8 s in a test build (the shell).
#[test]
fn the_pins_railed_loft_shells_two_millimetres_with_its_top_open() {
    let doc = Document::default();
    let body = pin_loft(doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = shell(
        &body,
        &[FaceId::from_raw(0)],
        Length::from_mm(-2.0),
        Join::Extend,
        &mut cx,
    )
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    assert_eq!(made.faces().count(), 19);
    let found = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    assert!(found.is_clean(), "{found:?}");
    meshes_whole(&made);
    let shell_area = area(
        &made,
        RelAccuracy::new(1e-4).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let got = vol(&made);
    let allowed = got.error + doc.resolution().zone().mm() * shell_area;
    assert!(
        (got.value - PIN_LOFT_TRUTH).abs() <= allowed,
        "shell volume {} against {PIN_LOFT_TRUTH}: off by more than {allowed}",
        got.value
    );
}
