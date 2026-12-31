// Written for solidcorex. Apache-2.0.
//! Walls a hair thick between two voids, after SolidCraft's sheet-metal cases (PF2682, PF2684).
//! Everything is judged against closed forms; nothing is read from the pin.
//!
//! - **A hole at a wall's end** (PF2682, PF2786): a 2 thick wall less a radius 4 hole whose
//!   rim comes `d` past the wall's end. Within the zone either way, the wall between the hole
//!   and the outside (or beside the line where the rim meets the end) is thinner than the
//!   resolution, and is opened: a mouth whose edges stand where the surfaces part by the
//!   zone, named and recorded (Brett's sub-resolution ruling (a), (b), (d)). Before PF2786 a
//!   rim short of the end was refused `ThinnerThanResolution` (PF506) and one on it or past
//!   it touched the end in an edge of four fins (`BO31b`). Past the zone either way, the
//!   exact manifold body. Every opened mouth is held to the Full check under Prove, clean
//!   (PF3159: the corners where the mouth's lines meet a boundary edge are decided from the
//!   records that edge and the lines carry, bounds proved at construction).
//! - **A ball at a block's face** (PF2787): the same for a ball within the zone of a block's
//!   face, short of it or through it: an open pocket, where a closed cavity was built.
//! - **A counterbore over a pilot hole** (PF2684): a 2.5 thick plate with a radius 1.5 hole,
//!   less a ring (radius 3 out, 1.5 in, 1 deep from the top) whose inner wall is the hole's
//!   wall `δ` off axis. Within the zone the two walls are a coincident pair, and the crescent
//!   film between them, of the plate's material, stands between the hole and the counterbore:
//!   no wall. It is built as the walls exactly on one another build, to `2 δ` times the film's
//!   area. Past the zone the film is a real wall and is built as one. Before this it was
//!   refused `ThinnerThanResolution` from 4.6e-10 to 5e-6.
//! - **Connectivity** (PF2784; Brett's 12-12 ruling, PF3173, "sub-resolution geometry is
//!   gone"): a wall the build drops between a coincident pair must not leave two solids of
//!   the result beside it across its outline (a body split, still refused). A film that is a
//!   lump of its own (no solid beside it) and a gap that is a void shell of its own are gone:
//!   the rest is built, Full-check clean, at its closed form, and the result names the
//!   removal and records a bound covering the film's or gap's closed-form volume. Cylinders
//!   and planes, both orders, faces split or not.
//! - **Bodies overlapping by the resolution** (issue 1052): one limit for all of them. An overlap of
//!   exactly the resolution is a real one and stays, read at its deepest; a thinner one is gone and
//!   said so. A rounding either side of the resolution is the resolution. Blocks, two cylinders side
//!   by side and a pin in a plate, wherever they stand and their seams lie.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Interference, NoItems, Rule, Tool, boolean,
    boolean_given, boolean_proved, combine, interference, split_faces,
};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Aim, Plane, Surface};
use scx_testkit::bodies::made::{self, Span, block, cylinder, sphere};

const ZONE: f64 = 1e-5;

fn at(c: [f64; 3]) -> Frame {
    turned(c, 0.0)
}

/// A frame at `c` along z, its x axis (a cylinder's seam) turned `psi` degrees about z.
fn turned(c: [f64; 3], psi: f64) -> Frame {
    let (sin, cos) = psi.to_radians().sin_cos();
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap()
}

fn cyl(c: [f64; 3], r: f64, h: f64) -> Brep {
    cyl_turned(c, r, h, 0.0)
}

fn cyl_turned(c: [f64; 3], r: f64, h: f64, psi: f64) -> Brep {
    cylinder(
        &turned(c, psi),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn boxed(c: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(c), size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The operation, its result held to the contract under `contacts`, with the largest
/// accuracy its report says it raised an entity to (0 for none).
fn run_raised(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    contacts: Contacts,
) -> Result<(Brep, f64), BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    // An empty result has no body to hold to the contract ([`crate::x::gone`] checks it).
    if done.body.faces().next().is_some() {
        scx_check::contract(&done.body, &mut cx, contacts)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    }
    let raised = done
        .report
        .raised
        .iter()
        .map(|r| r.after.length().mm())
        .fold(0.0, f64::max);
    Ok((done.body, raised))
}

/// The operation, its result held to the contract under `contacts`.
fn run_with(a: &Brep, b: &Brep, op: BooleanOp, contacts: Contacts) -> Result<Brep, BooleanError> {
    run_raised(a, b, op, contacts).map(|(body, _)| body)
}

/// The operation, its result a manifold.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    run_with(a, b, op, Contacts::Refused)
}

fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

/// The area of a radius `r` disc less the segment beyond a chord `h` from its centre.
fn disc_short_of(r: f64, h: f64) -> f64 {
    if h >= r {
        return PI * r * r;
    }
    PI * r * r - (r * r * (h / r).acos() - h * (r * r - h * h).sqrt())
}

/// `a op b`, held to the contract as a manifold and Full-check clean under Prove (PF3159).
fn done(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    full_clean(&done.body, &mut cx, &format!("{op:?}"));
    done
}

/// `body` Full-check clean under `cx`'s proofs (Prove for [`Settings::new`]): nothing found
/// and nothing left undecided (PF3159: an opened mouth's corners left `EdgeOffFace`
/// `AtAllowance` undecided until their records were proved).
fn full_clean(body: &Brep, cx: &mut Cx<'_>, tag: &str) {
    let found = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag}: Full {:?} {:?}",
        found.list,
        found.undecided
    );
}

/// `a op b` with its report, an empty result unchecked by the contract.
fn done_or_empty(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
}

/// `a op b` built without a piece thinner than the resolution (PF3173): Full-check clean,
/// held to the contract as a manifold, `solid` solid regions of volume `want` (the closed
/// form of the rest, to 1e-9), the removal named and recorded with a bound no less than
/// `lost`, the removed piece's closed form.
fn rebuilt(a: &Brep, b: &Brep, op: BooleanOp, solid: usize, want: f64, lost: f64, tag: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag}: {:?} {:?}",
        found.list,
        found.undecided
    );
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    assert_eq!(solids(&done.body), solid, "{tag}: solids");
    let v = volume(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{tag}: {v} against {want}");
    crate::x::removal_recorded(&done, lost, tag);
}

/// The area inside a radius `inner` circle `delta` off a radius `r` circle's centre and
/// outside that circle, for `inner` at least `r` (`e = inner - r` wider): an annulus where
/// `delta` is 0, else, for `e` 0, the crescent `2 r delta` (exact to `delta³ / r`, which
/// over-reads it, so a bound held to it is held to more than the truth).
fn crescent(r: f64, e: f64, delta: f64) -> f64 {
    if delta == 0.0 {
        PI * ((r + e) * (r + e) - r * r)
    } else {
        assert!(e == 0.0, "crescent of a wider, offset circle");
        2.0 * r * delta
    }
}

/// Whether `done` opened one wall within the zone (PF2786): one `Opened` record, its bound
/// covering how far the lost volume `lost` stands from the exact `want`, and a face named
/// left out; else nothing recorded and the volume exact.
fn opened_within(done: &Done<NoItems>, lost: f64, want: f64, tag: &str) -> bool {
    opened_beside(done, lost, want, 0.0, tag)
}

/// [`opened_within`], the bound over at most `beside` mm² more than the area: what a wall that
/// runs along the film, and is within the zone too, may add to it (PF7541).
fn opened_beside(done: &Done<NoItems>, lost: f64, want: f64, beside: f64, tag: &str) -> bool {
    let named = done.report.warnings.iter().any(|w| {
        matches!(
            w.kind,
            WarningKind::FeatureRemoved {
                how: Removal::Opened
            }
        )
    });
    match done.body.removed() {
        [] => {
            assert!(
                (lost - want).abs() < 1e-9 * want,
                "{tag}: lost {lost} against {want}"
            );
            false
        }
        [r] => {
            assert_eq!(r.how, Removal::Opened, "{tag}");
            // At least the zone thick, and no more than the reach the pair was read at (PF7541).
            let least = r.area * ZONE;
            assert!(
                r.bound >= least && r.bound <= (least + beside * ZONE) * (1.0 + 1e-4),
                "{tag}: bound {} against {least}",
                r.bound
            );
            assert!(
                (lost - want).abs() <= r.bound,
                "{tag}: lost {lost} against {want}, bound {}",
                r.bound
            );
            assert!(named, "{tag}: no face named");
            true
        }
        more => panic!("{tag}: removed {more:?}"),
    }
}

#[test]
fn a_hole_at_a_walls_end_within_the_zone_opens_its_mouth() {
    // The wall: x 0 to 20, its end at x = 20, 2 thick. Within the zone either way the wall
    // between the hole and the outside, or beside the line where the rim meets the end, is
    // thinner than the resolution, and is opened: a mouth whose edges stand where the hole's
    // wall is the zone inside the end (PF2786, reversing the four fins of `BO31b` and the
    // refusal of PF506). -3e-10 is SolidCraft's sheet-metal capture (PF2682). Both seams: on
    // the tangent ruling, and turned off it.
    let wall = boxed([0.0, 0.0, -1.0], [20.0, 40.0, 2.0]);
    let whole = volume(&wall);
    for psi in [0.0, 90.0] {
        for d in [
            1e-3, 2e-5, 9e-6, 5e-6, 1e-6, 1e-9, 3e-10, 0.0, -3e-10, -1e-9, -1e-6, -5e-6, -9e-6,
            -2e-5, -1e-3,
        ] {
            let tag = format!("psi {psi} d {d}");
            let hole = cyl_turned([16.0 + d, 20.0, -3.0], 4.0, 6.0, psi);
            let got = done(&wall, &hole, BooleanOp::Subtract);
            let lost = whole - volume(&got.body);
            let want = 2.0 * disc_short_of(4.0, 4.0 - d);
            let opened = opened_within(&got, lost, want, &tag);
            assert_eq!(opened, -ZONE < d && d < ZONE, "{tag}");
        }
    }
}

/// The opened mouths of [`a_hole_at_a_walls_end_within_the_zone_opens_its_mouth`] held to the
/// Full check under `Proofs::Sample` (row `PF3509`) and under Prove (row `PF3159`): clean in
/// both. Nothing is left at its allowance for the pin's sampled edge/face gap to decide, so
/// the sampled check lists no edge owing `EdgeFaceGap`.
#[test]
fn an_opened_mouth_passes_the_sampled_full_check() {
    use scx_num::cert::{Owed, Proofs};
    let wall = boxed([0.0, 0.0, -1.0], [20.0, 40.0, 2.0]);
    let doc = Document::default();
    let stop = Stop::new();
    for psi in [0.0, 90.0] {
        for d in [5e-6, 1e-9, 0.0, -1e-9, -5e-6] {
            let tag = format!("psi {psi} d {d}");
            let hole = cyl_turned([16.0 + d, 20.0, -3.0], 4.0, 6.0, psi);
            let got = done(&wall, &hole, BooleanOp::Subtract);
            let settings = Settings::new().with_proofs(Proofs::Sample);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(&got.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{tag}: {:?} {:?}",
                found.list,
                found.undecided
            );
            assert!(
                !found.unchecked.iter().any(|(_, o)| *o == Owed::EdgeFaceGap),
                "{tag}: {:?}",
                found.unchecked
            );
        }
    }
}

#[test]
fn a_ball_within_the_zone_of_a_blocks_face_opens_a_pocket() {
    // A block x -6 to 5 + g less a radius 5 ball at the origin: the ball comes within `g` of
    // the block's face at x = 5 + g. Within the zone, short of the face or through it, the
    // film over the ball is opened: an open pocket, one shell, where the exact body poking
    // through by a hair is open too and was built as a closed cavity touching the face at a
    // point (PF2787).
    let r = 5.0;
    for g in [
        1e-3, 2e-5, 9e-6, 1e-6, 0.0, -1e-6, -5e-6, -9e-6, -2e-5, -1e-3,
    ] {
        let tag = format!("g {g}");
        let x = 2.0 * r + 1.0 + g;
        let block = boxed([-6.0, -6.0, -6.0], [x, 12.0, 12.0]);
        let ball = sphere(&at([0.0; 3]), Length::from_mm(r), &Document::default())
            .unwrap()
            .body;
        let got = done(&block, &ball, BooleanOp::Subtract);
        let cap = |h: f64| PI * h * h * (3.0 * r - h) / 3.0;
        let want = 4.0 / 3.0 * PI * r * r * r - cap((-g).max(0.0));
        let lost = 144.0 * x - volume(&got.body);
        let opened = opened_within(&got, lost, want, &tag);
        assert_eq!(opened, -ZONE < g && g < ZONE, "{tag}");
        let shells = got.body.shells().count();
        let open = g < ZONE;
        assert_eq!(shells, if open { 2 } else { 4 }, "{tag}");
    }
}

/// A plate with a radius 1.5 pilot hole, less a counterbore ring (radius 3 outer) whose inner
/// wall is the pilot's turned `psi` degrees about its axis (the seam moved), `delta` off axis
/// and `e` wider: the film between the two walls is at most `delta + e` thick. The plate's
/// volume, the result's and the largest accuracy the report raised.
fn counterbore(delta: f64, e: f64, psi: f64) -> (f64, Result<(Brep, f64), BooleanError>) {
    let plate = run(
        &boxed([-10.0, -10.0, 0.0], [20.0, 20.0, 2.5]),
        &cyl([0.0, 0.0, -1.0], 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    let ring = run(
        &cyl_turned([0.0, 0.0, 1.5], 3.0, 2.0, psi),
        &cyl_turned([delta, 0.0, 1.0], 1.5 + e, 3.0, psi),
        BooleanOp::Subtract,
    )
    .unwrap();
    let got = run_raised(&plate, &ring, BooleanOp::Subtract, Contacts::Refused);
    (volume(&plate), got)
}

#[test]
fn a_counterbore_over_its_pilot_hole_a_hair_off_axis_is_built_as_on_axis() {
    // The ring's material within the plate: 1 deep, radius 3 less 1.5.
    let ring_in_plate = PI * (9.0 - 2.25);
    let film_area = 2.0 * PI * 1.5;
    let faces_on_axis = 9;
    for delta in [0.0, 4.6e-10, 1e-7, 1e-6, 5e-6, 2e-5] {
        let (whole, got) = counterbore(delta, 0.0, 0.0);
        let (got, raised) = got.unwrap_or_else(|e| panic!("{delta}: {e:?}"));
        let lost = whole - volume(&got);
        let band = 2.0 * delta * film_area + 1e-9 * ring_in_plate;
        assert!(
            (lost - ring_in_plate).abs() <= band,
            "{delta}: lost {lost} against {ring_in_plate}"
        );
        if delta < ZONE {
            assert_eq!(got.faces().count(), faces_on_axis, "{delta}");
            // the film dropped is recorded: the pair's edges off the exact result by up to
            // its thickness
            if delta > 0.0 {
                assert!(
                    raised >= delta && raised <= ZONE,
                    "{delta}: raised {raised}"
                );
            }
        } else {
            // the crescent wall, kept where it is wider than the zone
            assert!(got.faces().count() > faces_on_axis, "{delta}");
        }
    }
}

/// The film is bounded over the whole pair, not where the seam lies: a film within the
/// zone builds and one past it is refused, wherever the seam is turned (review of PF2684).
#[test]
fn a_counterbores_film_is_read_over_the_whole_pair_wherever_its_seam_lies() {
    for psi in [0.0, 45.0, 80.0, 88.0, 89.5, 95.0, 135.0, 180.0] {
        for (delta, e) in [
            (7e-6, 0.0),
            (9e-6, 0.0),
            (0.0, 5e-6),
            (0.0, 9e-6),
            (4e-6, 4e-6),
        ] {
            let (_, got) = counterbore(delta, e, psi);
            let (_, raised) = got.unwrap_or_else(|err| panic!("{delta} {e} {psi}: {err:?}"));
            assert!(raised >= delta + e, "{delta} {e} {psi}: raised {raised}");
        }
        for (delta, e) in [(1e-5, 0.0), (0.0, 1.05e-5)] {
            let (_, got) = counterbore(delta, e, psi);
            match got {
                Ok((body, _)) => assert!(
                    body.faces().count() > 9,
                    "{delta} {e} {psi}: the film past the zone dropped"
                ),
                Err(err) => assert!(
                    matches!(
                        err,
                        BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
                    ),
                    "{delta} {e} {psi}: {err:?}"
                ),
            }
        }
    }
}

/// A film that is the whole of its component is gone (PF3173, Brett 12-12; refused from the
/// review of PF2684 until then): a rod less a taller rod a hair narrower leaves a tube
/// thinner than the resolution. Alone the result is empty; with a box elsewhere in the rod's
/// body it is the box. Either way the tube is named and recorded.
#[test]
fn a_film_that_is_its_whole_component_is_gone_whatever_else_is_kept() {
    let rod = cyl([0.0, 0.0, 0.0], 1.5, 2.0);
    let with_box = run(
        &rod,
        &boxed([6.5, -1.0, 0.0], [2.0, 2.0, 2.0]),
        BooleanOp::Union,
    )
    .unwrap();
    for (e, delta) in [(1e-6, 0.0), (5e-6, 0.0), (0.0, 5e-6), (2e-6, 1e-6)] {
        let core = cyl([delta, 0.0, -1.0], 1.5 - e, 4.0);
        // The tube: the rod's disc less the core's (inside it where `delta` is under `e`),
        // else the crescent, 2 high.
        let tube = 2.0
            * if delta < e {
                PI * (1.5 * 1.5 - (1.5 - e) * (1.5 - e))
            } else {
                crescent(1.5 - e, e, delta)
            };
        let tag = format!("alone {e} {delta}");
        let got = done_or_empty(&rod, &core, BooleanOp::Subtract)
            .unwrap_or_else(|err| panic!("{tag}: {err:?}"));
        crate::x::gone(&got, tube, &tag);
        let tag = format!("with a box {e} {delta}");
        rebuilt(&with_box, &core, BooleanOp::Subtract, 1, 8.0, tube, &tag);
    }
}

/// What the counterbore's excuse does not reach: a film of both operands' material between
/// the same coincident walls (the ring in common with a rod filling its bore, `δ` off axis:
/// their common part is the crescent alone) is a thin lens, gone (PF3173): empty, named,
/// recorded over the crescent's closed form, 2 high.
#[test]
fn a_film_of_both_operands_between_coincident_walls_is_gone() {
    let ring = run(
        &cyl([0.0, 0.0, 1.5], 3.0, 2.0),
        &cyl([0.0, 0.0, 1.0], 1.5, 3.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    for delta in [4.6e-10, 1e-7, 1e-6, 5e-6] {
        let rod = cyl([delta, 0.0, 0.0], 1.5, 5.0);
        let tag = format!("{delta}");
        let got = done_or_empty(&ring, &rod, BooleanOp::Intersect)
            .unwrap_or_else(|err| panic!("{tag}: {err:?}"));
        crate::x::gone(&got, 2.0 * crescent(1.5, 0.0, delta), &tag);
    }
}

/// A film the result's connectivity hangs on is not dropped (review of PF2684): read on the
/// result, a dropped film must not split a solid of the exact result.
///
/// - A plate with a pilot hole, less a ring through the whole plate whose inner wall is the
///   hole's `e` wider or `delta` off axis: the exact result is the plate and, apart from it,
///   a tube of film. The tube is gone (PF3173, Brett 12-12; refused until then): the plate
///   with a radius 3 hole, Full clean, named and recorded.
/// - A tube less a ring over z 1 to 2 whose inner wall is the bore's `e` wider or `delta` off
///   axis: the film is all that joins the tube's two ends. It is gone all the same (PF3319,
///   Brett 12-12 ruling (b); refused until then): the tube's two ends, two solids apart,
///   Full clean, the film recorded.
#[test]
fn a_film_the_results_connectivity_hangs_on_is_gone_and_one_of_its_own_too() {
    let plate = run(
        &boxed([-10.0, -10.0, 0.0], [20.0, 20.0, 2.5]),
        &cyl([0.0, 0.0, -1.0], 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    for (delta, e) in [
        (0.0, 1e-6),
        (0.0, 5e-6),
        (0.0, 9e-6),
        (5e-6, 0.0),
        (4.6e-10, 0.0),
    ] {
        let ring = run(
            &cyl([0.0, 0.0, -1.0], 3.0, 4.5),
            &cyl([delta, 0.0, -2.0], 1.5 + e, 6.5),
            BooleanOp::Subtract,
        )
        .unwrap();
        let tag = format!("through ring {delta} {e}");
        let want = 20.0 * 20.0 * 2.5 - PI * 9.0 * 2.5;
        let film = 2.5 * crescent(1.5, e, delta);
        rebuilt(&plate, &ring, BooleanOp::Subtract, 1, want, film, &tag);
    }
    let tube = run(
        &cyl([0.0, 0.0, 0.0], 3.0, 3.0),
        &cyl([0.0, 0.0, -1.0], 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    for (delta, e) in [(0.0, 1e-6), (0.0, 5e-6), (5e-6, 0.0), (4.6e-10, 0.0)] {
        let ring = run(
            &cyl([0.0, 0.0, 1.0], 4.0, 1.0),
            &cyl([delta, 0.0, 0.5], 1.5 + e, 2.0),
            BooleanOp::Subtract,
        )
        .unwrap();
        let tag = format!("bridge {delta} {e}");
        let want = 2.0 * PI * (9.0 - 2.25);
        let film = crescent(1.5, e, delta);
        rebuilt(&tube, &ring, BooleanOp::Subtract, 2, want, film, &tag);
    }
}

/// The notch the notched end loses: the box x 0 to 5, y -0.2 to 0.2 over the tube's wall
/// (radius 1.5 to 3) from z 2.2 to its top at 3, `0.8 int (sqrt(9 - y^2) - sqrt(2.25 - y^2))`
/// over y, with `int sqrt(r^2 - y^2) dy = h sqrt(r^2 - h^2) + r^2 asin(h / r)` over `[-h, h]`.
fn notch_volume() -> f64 {
    let half = |r: f64| 0.2 * (r * r - 0.04).sqrt() + r * r * (0.2 / r).asin();
    0.8 * (half(3.0) - half(1.5))
}

/// The four film offsets the connectivity tests below read: `e` wider, or `δ` off axis.
const FILMS: [(f64, f64); 4] = [(0.0, 1e-6), (0.0, 5e-6), (5e-6, 0.0), (4.6e-10, 0.0)];

/// The number of solid regions of `body`.
fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The plate with a radius 1.5 pilot hole through it.
fn pilot_plate() -> Brep {
    run(
        &boxed([-10.0, -10.0, 0.0], [20.0, 20.0, 2.5]),
        &cyl([0.0, 0.0, -1.0], 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap()
}

/// A dropped film's neighbours are the result's solid regions across its outline (PF2784).
/// A film with two solids beside it is a bridge, gone, the solids either side built apart
/// (PF3319, Brett 12-12 ruling (b)); one with none is a piece of its own, gone (PF3173,
/// Brett 12-12); both refused under the 12-10 ruling's (c) until then.
///
/// - A plate whose hole steps from radius 1.5 below z 1.5 to radius 1 above, less everything
///   above z 0.5 outside the lower hole's wall (`e` wider, `δ` off axis): the ring above the
///   step is held to the slab only by the film (exact 1 solid): the slab and the ring, 2.
/// - The pilot plate less a cup (floor z 0.4 to 0.5) whose inner wall is the hole's: the film
///   above the floor is a tube of its own (exact 2 solids), gone: the slab under the floor
///   with its pilot hole, Full clean, the tube (z 0.5 to 2.5) named and recorded.
/// - A tube whose bore is split in two faces at z 1.5, less a ring over z 1 to 2 a hair wider
///   than the bore: the film is all that joins its two ends (exact 1 solid): its two ends.
/// - The same tube with a notch cut through its upper end: still one bridge, the notched end
///   apart.
#[test]
fn a_film_that_bridges_or_stands_alone_is_gone_however_its_faces_lie() {
    let stepped = run(
        &boxed([-10.0, -10.0, 0.0], [20.0, 20.0, 2.5]),
        &cyl([0.0, 0.0, -1.0], 1.5, 2.5),
        BooleanOp::Subtract,
    )
    .unwrap();
    let stepped = run(
        &stepped,
        &cyl([0.0, 0.0, -1.0], 1.0, 4.5),
        BooleanOp::Subtract,
    )
    .unwrap();
    let pilot = pilot_plate();
    let tube = run(
        &cyl([0.0, 0.0, 0.0], 3.0, 3.0),
        &cyl([0.0, 0.0, -1.0], 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bore: Vec<_> = tube
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 1.5))
        .map(scx_brep::Face::id)
        .collect();
    let cut = Surface::Plane(Plane::new(at([0.0, 0.0, 1.5])));
    let split = split_faces(&tube, &bore, &[Tool::Surface(&cut)], &mut cx)
        .unwrap()
        .body;
    let notch = boxed([0.0, -0.2, 2.2], [5.0, 0.4, 2.0]);
    for (delta, e) in FILMS {
        let above = run(
            &cyl([0.0, 0.0, 0.5], 20.0, 3.0),
            &cyl([delta, 0.0, 0.0], 1.5 + e, 4.0),
            BooleanOp::Subtract,
        )
        .unwrap();
        let cup = run(
            &cyl([0.0, 0.0, 0.4], 20.0, 3.1),
            &cyl([delta, 0.0, 0.5], 1.5 + e, 4.0),
            BooleanOp::Subtract,
        )
        .unwrap();
        let ring = run(
            &cyl([0.0, 0.0, 1.0], 4.0, 1.0),
            &cyl([delta, 0.0, 0.5], 1.5 + e, 2.0),
            BooleanOp::Subtract,
        )
        .unwrap();
        let notched = run(&ring, &notch, BooleanOp::Union).unwrap();
        let tag = format!("tube of film {delta} {e}");
        let want = 20.0 * 20.0 * 0.4 - PI * 2.25 * 0.4;
        let film = 2.0 * crescent(1.5, e, delta);
        rebuilt(&pilot, &cup, BooleanOp::Subtract, 1, want, film, &tag);
        // The slab under z 0.5 with its radius 1.5 hole, and the ring above the step
        // (radius 1 to the cutter's wall, a disc of radius 1.5 + e however far off axis).
        let slab = (400.0 - PI * 2.25) * 0.5;
        let ring_above = PI * ((1.5 + e) * (1.5 + e) - 1.0);
        let ends = 2.0 * PI * (9.0 - 2.25);
        let film = crescent(1.5, e, delta);
        for (name, a, b, want) in [
            ("cantilever", &stepped, &above, slab + ring_above),
            ("split bore", &split, &ring, ends),
            ("notched end", &tube, &notched, ends - notch_volume()),
        ] {
            let tag = format!("{name} {delta} {e}");
            rebuilt(a, b, BooleanOp::Subtract, 2, want, film, &tag);
        }
    }
}

/// The same between planes, which main built wrong with nothing recorded (PF2748's F3): a
/// plate with a square through hole less a frame whose inner walls are the hole's `t` out
/// (the film a square tube of its own, exact 2 solids: gone, PF3173, leaving the plate's
/// rim, Full clean, the tube named and recorded), and a plate less a block across it whose
/// top is `t` under the plate's (the film all that joins the two halves, exact 1: gone, the
/// halves apart, PF3319).
/// A pocket whose top is `t` under, inside the plate's rim, leaves the film a skin of the
/// one solid: built.
#[test]
fn a_planar_film_left_alone_is_gone_and_bridging_two_halves_gone_too() {
    let plate = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 5.0]);
    let holed = run(
        &plate,
        &boxed([3.0, 3.0, -1.0], [4.0, 4.0, 7.0]),
        BooleanOp::Subtract,
    )
    .unwrap();
    for t in [1e-6, 5e-6] {
        let frame = run(
            &boxed([1.0, 1.0, -1.0], [8.0, 8.0, 7.0]),
            &boxed(
                [3.0 - t, 3.0 - t, -2.0],
                [4.0 + 2.0 * t, 4.0 + 2.0 * t, 9.0],
            ),
            BooleanOp::Subtract,
        )
        .unwrap();
        let tag = format!("frame {t}");
        let film = ((4.0 + 2.0 * t) * (4.0 + 2.0 * t) - 16.0) * 5.0;
        rebuilt(
            &holed,
            &frame,
            BooleanOp::Subtract,
            1,
            500.0 - 320.0,
            film,
            &tag,
        );
        let across = boxed([3.0, -1.0, -1.0], [4.0, 12.0, 6.0 - t]);
        // The film over the slot is all that joins the two halves: gone, the halves apart
        // (PF3319, Brett 12-12 ruling (b)).
        let tag = format!("across {t}");
        rebuilt(
            &plate,
            &across,
            BooleanOp::Subtract,
            2,
            300.0,
            40.0 * t,
            &tag,
        );
        let pocket = boxed([3.0, 3.0, -1.0], [4.0, 4.0, 6.0 - t]);
        let got = run(&plate, &pocket, BooleanOp::Subtract).unwrap();
        assert_eq!(solids(&got), 1, "pocket {t}");
        let want = 500.0 - 16.0 * 5.0;
        let v = volume(&got);
        assert!(
            (v - want).abs() <= 2.0 * t * 16.0 + 1e-9 * want,
            "pocket {t}: {v} against {want}"
        );
    }
}

/// Films whose dropping changes no connectivity build (PF2784): two counterbores in one cut;
/// a counterbore whose cut also slices the plate in two through the hole's axis (two films,
/// each a skin of its own half: 2 solids, as exactly); the ring less the plate, a skirt of
/// the ring's material held by the ring above.
#[test]
fn films_that_change_no_connectivity_are_dropped() {
    let pilot = pilot_plate();
    let two = run(
        &boxed([-10.0, -10.0, 0.0], [20.0, 20.0, 2.5]),
        &cyl([-4.0, 0.0, -1.0], 1.5, 5.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    let two = run(&two, &cyl([4.0, 0.0, -1.0], 1.5, 5.0), BooleanOp::Subtract).unwrap();
    let ring = run(
        &cyl([0.0, 0.0, 1.5], 3.0, 2.0),
        &cyl([0.0, 0.0, 1.0], 1.5, 3.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    for (delta, e) in FILMS {
        let bore = |x: f64, dx: f64| {
            run(
                &cyl([x, 0.0, 1.5], 3.0, 2.0),
                &cyl([x + dx, 0.0, 1.0], 1.5 + e, 3.0),
                BooleanOp::Subtract,
            )
            .unwrap()
        };
        let rings = run(&bore(-4.0, delta), &bore(4.0, -delta), BooleanOp::Union).unwrap();
        let got = run(&two, &rings, BooleanOp::Subtract)
            .unwrap_or_else(|err| panic!("two {delta} {e}: {err:?}"));
        assert_eq!(solids(&got), 1, "two {delta} {e}");
        let sliced = run(
            &bore(0.0, delta),
            &boxed([-0.2, -11.0, -1.0], [0.4, 22.0, 5.0]),
            BooleanOp::Union,
        )
        .unwrap();
        let got = run(&pilot, &sliced, BooleanOp::Subtract)
            .unwrap_or_else(|err| panic!("sliced {delta} {e}: {err:?}"));
        assert_eq!(solids(&got), 2, "sliced {delta} {e}");
        let plate = run(
            &boxed([-10.0, -10.0, 0.0], [20.0, 20.0, 2.5]),
            &cyl([delta, 0.0, -1.0], 1.5 + e, 5.0),
            BooleanOp::Subtract,
        )
        .unwrap();
        let got = run(&ring, &plate, BooleanOp::Subtract)
            .unwrap_or_else(|err| panic!("skirt {delta} {e}: {err:?}"));
        assert_eq!(solids(&got), 1, "skirt {delta} {e}");
    }
}

/// A gap thinner than the resolution between two solids is closed (Brett's sub-resolution
/// ruling (a): two blocks a hair apart unite as one), and so is one that is a void shell of
/// its own (PF3173, Brett 12-12; refused under the 12-10 ruling's (c) until then): a box with
/// a cubic cavity, united with a block filling the cavity but for a slab `g` under its top,
/// is the full cube, Full clean, the slab named and recorded. Past the zone it is kept.
#[test]
fn a_gap_closed_is_gone_where_it_was_a_void_shell_of_its_own() {
    let box_ = boxed([0.0, 0.0, 0.0], [10.0, 5.0, 5.0]);
    for g in [1e-6, 5e-6] {
        let next = boxed([0.0, 5.0 + g, 0.0], [10.0, 5.0, 5.0]);
        let got = run(&box_, &next, BooleanOp::Union).unwrap_or_else(|e| panic!("{g}: {e:?}"));
        assert_eq!(solids(&got), 1, "blocks {g}");
    }
    let hollow = run(
        &boxed([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]),
        &boxed([2.0, 2.0, 2.0], [6.0, 6.0, 6.0]),
        BooleanOp::Subtract,
    )
    .unwrap();
    for g in [1e-6, 5e-6] {
        let lid = boxed([2.0, 2.0, 2.0], [6.0, 6.0, 6.0 - g]);
        let tag = format!("void shell {g}");
        rebuilt(&hollow, &lid, BooleanOp::Union, 1, 1000.0, 36.0 * g, &tag);
    }
    let lid = boxed([2.0, 2.0, 2.0], [6.0, 6.0, 6.0 - 2e-5]);
    let got = run(&hollow, &lid, BooleanOp::Union).unwrap();
    assert_eq!(got.regions().filter(|r| !r.is_solid()).count(), 2);
}

#[test]
fn a_hole_tangent_to_a_trench_wall_above_its_floor_opens_its_mouth() {
    // The pin's `chamfers_on_a_land_with_tilted_trench_plane_or_hole_are_refused_with_fit`
    // stock (pt-63eaab8c34c4ccd9): a slab less a slot and a trench, then less an r 0.5 rod
    // filling the 1 wide land between them, tangent to the trench's wall x = 54. The tangent
    // line runs from the trench's floor to the top; the floor stands on the trench's side of
    // the wall, so the rod's rim at the floor runs the zone past the floor's edge. Since
    // PF2887 the mouth closes at the rod's edges as at a face's: opened, one wall recorded,
    // the volume within its bound. Before, not opened (an edge of four fins along the line,
    // as the pin builds it). The rod also touches the slot's corner edge at (55, 2), an
    // edge's touch, not a pinched pair: that edge of four fins stays, as the pin's does.
    // Exact: the slab, less the slot (trapezoid 1525.5 by 13), the trench (230 by 6.75) and
    // the rod (pi 0.25 by 13).
    let doc = Document::default();
    let prism = |p: &[[f64; 2]], z0: f64, z1: f64| {
        let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
        let sides = (0..p.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    };
    let slab = boxed([0.0; 3], [230.0, 96.0, 18.0]);
    let slot = [[55.0, 2.0], [225.0, 2.0], [225.0, 11.0], [56.0, 11.0]];
    let trench = [[34.0, 0.75], [54.0, 0.75], [54.0, 12.25], [34.0, 12.25]];
    let b = done(&slab, &prism(&slot, 5.0, 19.0), BooleanOp::Subtract).body;
    let b = done(&b, &prism(&trench, 11.25, 19.0), BooleanOp::Subtract).body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(
        &b,
        &cyl([54.5, 2.0, 5.0], 0.5, 14.0),
        BooleanOp::Subtract,
        &mut cx,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    scx_check::contract(&got.body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    full_clean(&got.body, &mut cx, "trench");
    let fours: Vec<_> = got.body.edges().filter(|e| e.fins().len() == 4).collect();
    assert_eq!(fours.len(), 1, "the slot corner's touch alone");
    for e in fours {
        for v in e.ends() {
            let p = got.body.vertex(v).unwrap().point();
            assert!(
                (p.x - 55.0).abs() < 1e-6 && (p.y - 2.0).abs() < 1e-6,
                "{p:?}"
            );
        }
    }
    let want = 230.0 * 96.0 * 18.0 - 1525.5 * 13.0 - 230.0 * 6.75 - PI * 0.25 * 13.0;
    let [r] = got.body.removed() else {
        panic!("{:?}", got.body.removed());
    };
    assert_eq!(r.how, Removal::Opened);
    let v = volume(&got.body);
    assert!(
        (v - want).abs() <= r.bound,
        "{v} against {want}, bound {}",
        r.bound
    );
}

#[test]
fn a_rod_lying_in_a_block_within_the_zone_of_its_top_opens_its_mouth() {
    // A block 20 x 20 x 10 less a rod r 2 along x from 5 to 15, its top ruling `d` past the
    // block's top z = 10. The rod's lines end on its cap rims, inside the top face: within the
    // zone either way the wall between the rod and the outside is thinner than the resolution
    // beside the ruling, and is opened (PF2887): the mouth closes where each line meets the
    // rod's cap rim, whose arc between the lines lies within the zone of the top, and the
    // caps are kept whole. Before PF2887 an edge of four fins in the slit top (`BO31b`, as the
    // pin builds it). Seams on the tangent ruling, a quarter turn off it, and off by 37
    // degrees. Past the zone the rod cuts the top or stays a void, exact.
    let blk = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    let whole = volume(&blk);
    for psi in [0.0_f64, 90.0, 37.0] {
        let (s, c) = psi.to_radians().sin_cos();
        for d in [1e-3, 2e-5, 9e-6, 1e-6, 0.0, -1e-6, -9e-6, -2e-5, -1e-3] {
            let tag = format!("psi {psi} d {d}");
            let rod = cylinder(
                &Frame::new(
                    Point3::new(5.0, 10.0, 8.0 + d),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, -s, c),
                )
                .unwrap(),
                Length::from_mm(2.0),
                Length::from_mm(10.0),
                &Document::default(),
            )
            .unwrap()
            .body;
            let got = done(&blk, &rod, BooleanOp::Subtract);
            let lost = whole - volume(&got.body);
            let want = 10.0 * disc_short_of(2.0, 2.0 - d);
            let opened = opened_within(&got, lost, want, &tag);
            assert_eq!(opened, -ZONE < d && d < ZONE, "{tag}");
            if opened {
                corner_records_are_the_zone(&got.body, &tag);
            }
        }
    }
}

/// Each `CurveOnSurfaces` record of `body` (a mouth's corner record, PF3159) is the zone to
/// the gap search's own resolution: past it by at most [`Aim::finest`]'s width at the
/// body's largest coordinate (20, so 8.4e-11), never by a share of the zone. With the
/// search asked as the check asks it (`Aim::near`), seams 37 degrees off the ruling
/// recorded up to 9.8e-4 of the zone past it. There is at least one, at the rim's corners.
fn corner_records_are_the_zone(body: &Brep, tag: &str) {
    use scx_num::cert::{Basis, Claim};
    let Aim::Width(w) = Aim::finest(20.0) else {
        panic!("finest is a width");
    };
    let records: Vec<f64> = body
        .edges()
        .filter_map(|e| match e.accuracy()?.basis {
            Basis::Certified(c) if c.claim == Claim::CurveOnSurfaces => Some(c.bound.mm()),
            _ => None,
        })
        .collect();
    assert!(!records.is_empty(), "{tag}: no corner record");
    for r in records {
        assert!(
            r <= ZONE + w,
            "{tag}: record {r} past the zone by {}",
            r - ZONE
        );
    }
}

/// A block 20 x 20 x 10 less a rod r 2 from x = 5, 10 long, its top ruling `d0` past the
/// block's top z = 10 at the near cap and rising `rise` over its length.
fn tilted_rod(d0: f64, rise: f64) -> Brep {
    let t = rise / 10.0;
    cylinder(
        &Frame::new(
            Point3::new(5.0, 10.0, 8.0 + d0),
            Vec3::new(1.0, 0.0, t),
            Vec3::new(-t, 0.0, 1.0),
        )
        .unwrap(),
        Length::from_mm(2.0),
        Length::from_mm(10.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// How far below `z` the lowest vertex within 1e-3 of it stands (0 for none below).
fn sunk_below(b: &Brep, z: f64) -> f64 {
    b.vertices()
        .map(|v| z - v.point().z)
        .filter(|&s| s.abs() < 1e-3)
        .fold(0.0, f64::max)
}

/// thin-review-5: a rod whose top ruling touches the block's top exactly at its near cap and
/// rises from there (raised by the dip [`tilted_rod`]'s normalised frame gives it) is an exact
/// touch: nothing stands between the two past what the inputs can tell apart (the feet's
/// rounding and the faces' proved distance from their surfaces), so nothing is removed, named
/// or recorded (12-12 point-touch ruling), and no edge of four fins is built.
#[test]
fn a_rod_touching_a_blocks_top_exactly_at_its_near_cap_and_rising_is_built_silent() {
    let blk = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    for rise in [1e-4, 1e-3] {
        let t: f64 = rise / 10.0;
        let dip = 2.0 * (1.0 - 1.0 / scx_num::fmath::hypot(1.0, t));
        let tag = format!("rise {rise}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = boolean(&blk, &tilted_rod(dip, rise), BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        scx_check::contract(&got.body, &mut cx, Contacts::Radial)
            .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
        assert!(
            got.report.warnings.is_empty(),
            "{tag}: {:?}",
            got.report.warnings
        );
        assert!(got.body.removed().is_empty(), "{tag}");
        assert_eq!(
            got.body.edges().filter(|e| e.fins().len() == 4).count(),
            0,
            "{tag}"
        );
    }
}

#[test]
fn a_rod_tilted_a_hair_under_a_blocks_top_opens_only_where_its_mouth_stays_within_the_zone() {
    // pinch-review-3's probes (PF2887 F1, F2; PF2937). The mouth's lines run along the rod's
    // axis, so a tilt changes their stand-off from the top by the lean over the rod's length.
    // Placed from the far end, the zone off the top there, they open no wall the zone thick or
    // more (clause (e)), and they do while the lean over the half length is under half the
    // zone. Past that, no mouth: the depth rule's answer stands, as before PF2786.
    let blk = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    let whole = volume(&blk);
    let rod = 40.0 * PI;
    // Opened, every mouth vertex within the zone of the top.
    for (d0, rise) in [(0.0, -4e-6), (0.0, -8e-6), (-2e-6, -6e-6), (0.0, 0.0)] {
        let tag = format!("d0 {d0} rise {rise}");
        let got = done(&blk, &tilted_rod(d0, rise), BooleanOp::Subtract);
        let lost = whole - volume(&got.body);
        assert!(opened_within(&got, lost, rod, &tag), "{tag}");
        let sunk = sunk_below(&got.body, 10.0);
        assert!(
            sunk <= ZONE * (1.0 + 1e-9),
            "{tag}: a vertex {sunk:e} under the top"
        );
    }
    // Touching the top at one cap and past the zone at the other: the cavity, exact (a
    // `LooseSection` defect on PF2887's first tip).
    for (d0, rise) in [
        (0.0, -1.2e-5),
        (0.0, -1.6e-5),
        (-2e-6, -1.2e-5),
        (0.0, -3e-5),
    ] {
        let tag = format!("d0 {d0} rise {rise}");
        let got = done(&blk, &tilted_rod(d0, rise), BooleanOp::Subtract);
        let lost = whole - volume(&got.body);
        assert!(!opened_within(&got, lost, rod, &tag), "{tag}");
    }
    // Within the zone along its middle but the lean past half the zone: no mouth (PF2786;
    // PF2887's first tip opened it, its mouth 1.75e-5 under the top at x = 5). The wall over
    // the rod's top ruling is under the zone all along it (its depth at the middle and the
    // ruling's lean to the top over the half length), so it is gone, pinched to an edge of
    // four fins along the ruling, named and recorded (PF3319, Brett 12-12 ruling (b); refused
    // `ThinnerThanResolution` until then). From (-5e-6, 1.5e-5) the ruling stands over the
    // top at its middle (2.5e-6) and the wall lies under it only toward the near cap (5e-6
    // deep there): read at the ruling's ends too, the same pinch, named and recorded (PF3385;
    // built with no warning or record until then). (-9e-6, 1e-3): the wall only over the
    // first 0.09 mm, the middle 4.9e-4 over the top, bounded through the middle's signed
    // height (thin-review-4 R1). (0, 1e-4) and (0, 1e-3): the frame's normalised up axis puts
    // the ruling `2 (1 - 1 / sqrt(1 + t^2))` under the top at the near cap (1e-10, 1e-8), a
    // real wall under the resolution, so the same (thin-review-5; the exact touch is below).
    for (d0, rise) in [
        (-9e-6, 1.5e-5),
        (-9.5e-6, 1.5e-5),
        (-9e-6, 1.8e-5),
        (-5e-6, 1.5e-5),
        (-9e-6, 1e-3),
        (0.0, 1e-4),
        (0.0, 1e-3),
    ] {
        let tag = format!("d0 {d0} rise {rise}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = boolean(&blk, &tilted_rod(d0, rise), BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        scx_check::contract(&got.body, &mut cx, Contacts::Radial)
            .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
        // Full check (PF3420): nothing found, and clean but where the check cannot yet decide.
        // At (-5e-6, 1.5e-5) the seam's far end stands exactly the zone over the top: the top
        // and the slot's wall there cross by the zone itself (the knife-edge PF3733 reads),
        // `FacesCross` undecided. At (0, 1e-4) and (0, 1e-3) the four-fin edge starts where
        // the seam touches the top, its fins' order there `RadialOrder` undecided (Tangent).
        let found = scx_check::check(&got.body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{tag}: Full {:?}", found.list);
        let undecided = [(-5e-6, 1.5e-5), (0.0, 1e-4), (0.0, 1e-3)].contains(&(d0, rise));
        assert!(
            undecided || found.undecided.is_empty(),
            "{tag}: Full undecided {:?}",
            found.undecided
        );
        assert_eq!(
            got.body.edges().filter(|e| e.fins().len() == 4).count(),
            1,
            "{tag}: the pinch"
        );
        let lost = whole - volume(&got.body);
        crate::x::removal_recorded(&got, 0.0, &tag);
        let bound = crate::x::removed_bound(&got);
        assert!(
            (lost - rod).abs() <= bound,
            "{tag}: lost {lost}, bound {bound}"
        );
    }
}

#[test]
fn a_hole_tilted_a_hair_at_a_walls_end_opens_only_where_its_mouth_stays_within_the_zone() {
    // PF2937: PF2786's hole at a wall's end (x = 20), tilted `t` about y so its tangent ruling
    // leans off the end by `3 t` over the hole's half height. Opened while that is under half
    // the zone, the mouth within the zone of the end everywhere.
    let wall = boxed([0.0, 0.0, -1.0], [20.0, 40.0, 2.0]);
    let whole = volume(&wall);
    let hole = |t: f64| {
        cylinder(
            &Frame::new(
                Point3::new(16.0, 20.0, -3.0),
                Vec3::new(t, 0.0, 1.0),
                Vec3::new(1.0, 0.0, -t),
            )
            .unwrap(),
            Length::from_mm(4.0),
            Length::from_mm(6.0),
            &Document::default(),
        )
        .unwrap()
        .body
    };
    // The disc's area through the wall 2 thick (the tilt's change to it is under 1e-11).
    let want = 2.0 * disc_short_of(4.0, 4.0);
    for t in [0.0, 6e-7, -6e-7, 1.5e-6] {
        let tag = format!("t {t}");
        let got = done(&wall, &hole(t), BooleanOp::Subtract);
        let lost = whole - volume(&got.body);
        assert!(opened_within(&got, lost, want, &tag), "{tag}");
        let sunk = got
            .body
            .vertices()
            .map(|v| 20.0 - v.point().x)
            .filter(|s| s.abs() < 1e-3)
            .fold(0.0, f64::max);
        assert!(
            sunk <= ZONE * (1.0 + 1e-9),
            "{tag}: a vertex {sunk:e} inside the end"
        );
    }
    // Leaning more, either way: `a_hole_tilted_through_a_walls_end_opens_or_builds_exactly`.
}

/// A radius 4, 6 tall hole at (16, 20, -3) tilted `t` about y, as in PF2937's test.
fn tilted_hole(t: f64) -> Brep {
    cylinder(
        &Frame::new(
            Point3::new(16.0, 20.0, -3.0),
            Vec3::new(t, 0.0, 1.0),
            Vec3::new(1.0, 0.0, -t),
        )
        .unwrap(),
        Length::from_mm(4.0),
        Length::from_mm(6.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The volume the tilted hole takes from the wall x 0 to 20, z -1 to 1: its section at height
/// `z` is the ellipse of semi-axes `a = 4 sqrt(1 + t^2)` along x and 4 along y, centred at
/// `x = 16 + t (z + 3)`, less the segment past the wall's end, `4 / a` times the circle's of
/// radius `a`. Simpson's rule over z: the integrand is smooth where the hole passes the end
/// over the whole wall (the segment is none, or deeper than none at every height).
fn tilted_lost(t: f64) -> f64 {
    let r = 4.0_f64;
    let a = r * t.mul_add(t, 1.0).sqrt();
    let area = |z: f64| {
        let depth = 16.0 + t * (z + 3.0) + a - 20.0;
        let seg = if depth > 0.0 {
            let d = a - depth;
            a * a * (d / a).acos() - d * ((a - d) * (a + d)).sqrt()
        } else {
            0.0
        };
        PI * a * r - r / a * seg
    };
    let n = 2000;
    let h = 2.0 / f64::from(n);
    let mut sum = area(-1.0) + area(1.0);
    for i in 1..n {
        let k = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += k * area(f64::from(i).mul_add(h, -1.0));
    }
    sum * h / 3.0
}

#[test]
fn a_hole_tilted_through_a_walls_end_opens_or_builds_exactly() {
    // PF2938: the hole of PF2937's test tilted by more. Through the wall (z -1 to 1) its
    // tangent ruling stands `2 t` to `4 t` past the wall's end: within the zone at both faces
    // for `|t|` under a quarter of the zone, and the wall between it and the end (or beside
    // where it breaks the end) is then thinner than the resolution everywhere and is opened,
    // the mouth's lines within the zone of the end; past that the exact body, the hole a
    // hair short of the end or breaking it in a slit. Every lean builds: before PF2938 the
    // lean was read over the hole's whole height (z -3 to 3), not the wall's, so from
    // `t = 1.7e-6` the pair took the exact crossing with its depth within the zone, which
    // failed (`Defect(Classify)`, and `Defect(Loops)` at 2.5e-6, the wall's top edge kept
    // as lying on the hole between its two crossings), and from -1.7e-6 to -2.5e-6 was
    // refused `ThinnerThanResolution`. The pin fails from 6e-7 to 4e-6 (status 1001 and a
    // loop left open) and builds the rest without opening.
    let wall = boxed([0.0, 0.0, -1.0], [20.0, 40.0, 2.0]);
    let whole = volume(&wall);
    for t in [
        -1e-5, -5e-6, -3e-6, -2.6e-6, -2.5e-6, -2.4e-6, -2e-6, -1.7e-6, -1e-6, 1e-6, 1.7e-6, 2e-6,
        2.4e-6, 2.49e-6, 2.5e-6, 2.51e-6, 3e-6, 4e-6, 5e-6, 1e-5,
    ] {
        let tag = format!("t {t}");
        let got = done(&wall, &tilted_hole(t), BooleanOp::Subtract);
        let lost = whole - volume(&got.body);
        let opened = opened_within(&got, lost, tilted_lost(t), &tag);
        assert_eq!(opened, t.abs() < 2.5e-6, "{tag}");
        if opened {
            let sunk = got
                .body
                .vertices()
                .map(|v| 20.0 - v.point().x)
                .filter(|s| s.abs() < 1e-3)
                .fold(0.0, f64::max);
            assert!(
                sunk <= ZONE * (1.0 + 1e-9),
                "{tag}: a vertex {sunk:e} inside the end"
            );
        }
    }
}

/// A rod r 2 along y, 20 long, from `c`, its seam on top.
fn rod_along_y(c: [f64; 3]) -> Brep {
    cylinder(
        &Frame::new(
            Point3::new(c[0], c[1], c[2]),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
        Length::from_mm(2.0),
        Length::from_mm(20.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

#[test]
fn two_closed_voids_meeting_along_a_full_width_line_open_the_wall_between_them() {
    // linemeet-review-1 F1 (PF3057). A closed rod void and a box cavity inside one block meet
    // exactly along a line that runs the whole width of the cavity's face, so the line ends
    // on both faces' rims and is an edge both voids share. The material round them is one
    // solid, joined all round the line: the line is no sole link, so the wall between the
    // two voids, thinner than the resolution beside the line, is opened (PF2786, ruling B of
    // 12-12), as a rod longer than the face opens it. Before the fix the voids' shells read as
    // two parts and the line was kept as an edge of four fins.
    // p22: the rod r 2 along y at x = 22, z = 10, touching the cavity's side x = 20.
    // p23: the rod lying on the top z = 10 of a cavity 5 high, along x = 15.
    let rod = 20.0 * 4.0 * PI;
    for (tag, void, at) in [
        (
            "p22 side",
            [10.0, 10.0, 5.0, 10.0, 20.0, 10.0],
            [22.0, 10.0, 10.0],
        ),
        (
            "p23 top",
            [10.0, 10.0, 5.0, 10.0, 20.0, 5.0],
            [15.0, 10.0, 12.0],
        ),
    ] {
        let blk = boxed([0.0, 0.0, 0.0], [40.0, 40.0, 20.0]);
        let cavity = boxed([void[0], void[1], void[2]], [void[3], void[4], void[5]]);
        let cav = done(&blk, &cavity, BooleanOp::Subtract).body;
        let got = done(&cav, &rod_along_y(at), BooleanOp::Subtract);
        let lost = volume(&cav) - volume(&got.body);
        assert!(opened_within(&got, lost, rod, tag), "{tag}: not opened");
        assert_eq!(solids(&got.body), 1, "{tag}: one solid");
        assert_eq!(
            got.body.edges().filter(|e| e.fins().len() == 4).count(),
            0,
            "{tag}: no edge of four fins"
        );
    }
}

/// Row PF3475: a sampled decision's mark (`Basis::Decided`) on the rod's edges is never
/// replaced by an opened mouth's corner certificate (`record_mouth_corners`, PF3159): in
/// [`a_rod_lying_in_a_block_within_the_zone_of_its_top_opens_its_mouth`] the cap rims' pieces
/// lying in the top take that certificate on an unmarked rod; on a marked one every piece of a
/// cap rim in the result is still Decided.
#[test]
fn an_opened_mouth_keeps_a_decided_mark_on_the_rim() {
    use scx_brep::EdgeShape;
    use scx_brep::op::owing;
    use scx_num::cert::{Basis, Claim, Owed};
    let mark = Basis::Decided {
        owed: Owed::MarchCert,
    };
    let blk = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    for psi in [0.0_f64, 90.0] {
        let (s, c) = psi.to_radians().sin_cos();
        for d in [1e-6, 0.0, -1e-6] {
            let tag = format!("psi {psi} d {d}");
            let rod = cylinder(
                &Frame::new(
                    Point3::new(5.0, 10.0, 8.0 + d),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, -s, c),
                )
                .unwrap(),
                Length::from_mm(2.0),
                Length::from_mm(10.0),
                &Document::default(),
            )
            .unwrap()
            .body;
            // a point on a cap rim: on a cap's plane, 2 from the axis
            let on_rim = |p: Point3| {
                ((p.x - 5.0).abs() < 1e-9 || (p.x - 15.0).abs() < 1e-9)
                    && (scx_num::fmath::hypot(p.y - 10.0, p.z - 8.0 - d) - 2.0).abs() < 1e-6
            };
            let rims = |b: &Brep| {
                b.edges()
                    .filter(|e| {
                        let EdgeShape::Curve { curve, interval } = e.shape() else {
                            return false;
                        };
                        on_rim(curve.point(0.5 * (interval.min() + interval.max())))
                    })
                    .map(|e| e.accuracy().map(|r| r.basis))
                    .collect::<Vec<_>>()
            };
            let plain = rims(&run(&blk, &rod, BooleanOp::Subtract).unwrap());
            assert!(
                plain.iter().any(|b| matches!(
                    b,
                    Some(Basis::Certified(c)) if c.claim == Claim::CurveOnSurfaces
                )),
                "{tag}: no corner record {plain:?}"
            );
            let mut dr = rod.edit();
            let ids: Vec<_> = rod.edges().map(scx_brep::Edge::id).collect();
            for e in ids {
                let g = dr.edge_mut(e).unwrap();
                g.accuracy = Some(owing(mark, g.accuracy.as_deref()));
            }
            let marked = dr.finish(&Document::default()).unwrap().0;
            let got = rims(&run(&blk, &marked, BooleanOp::Subtract).unwrap());
            assert_eq!(got.len(), plain.len(), "{tag}");
            assert!(got.iter().all(|b| *b == Some(mark)), "{tag}: {got:?}");
        }
    }
}

/// A capsule: a rod r 2 along x from 5 to 15, its top ruling at `8 + d + 2`, and a ball r 2
/// at each end, the balls' poles up (at the ends of the top ruling) or turned onto the rod's
/// axis.
fn capsule(d: f64, poles_up: bool) -> Brep {
    let zc = 8.0 + d;
    let doc = Document::default();
    let rod = cylinder(
        &Frame::new(
            Point3::new(5.0, 10.0, zc),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
        Length::from_mm(2.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let ball = |x: f64| {
        let (axis, seam) = if poles_up {
            (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0))
        } else {
            (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0))
        };
        let frame = Frame::new(Point3::new(x, 10.0, zc), axis, seam).unwrap();
        sphere(&frame, Length::from_mm(2.0), &doc).unwrap().body
    };
    let rod_ball = run_with(&rod, &ball(5.0), BooleanOp::Union, Contacts::Refused).unwrap();
    run_with(&rod_ball, &ball(15.0), BooleanOp::Union, Contacts::Refused).unwrap()
}

#[test]
fn a_capsule_whose_ball_poles_sit_at_its_touch_opens_as_one_turned_does() {
    // PF2936 (pinch-review-3 on PF2887): a block 20 x 20 x 10 less a capsule whose top ruling
    // stands `d` past the block's top, the balls' poles at the ends of the ruling. A ball's
    // rim (the rod's cap circle) then runs from the pole along the top within the zone, and
    // was refused `PoleEdgeAlong` (BO32d's guard) where the same capsule with its poles turned
    // onto the axis opened its mouth (PF2887). That edge is the opened mouth's closing arc:
    // the two capsules are one point set and now build alike, the mouth opened within the
    // zone either way, Full-check clean, the lost volume the capsule's closed form below the
    // top to the record's bound; past the zone exact. The pin builds every one of these
    // (edges of four fins within the zone, 4000 - 159.174 = 3840.826).
    let blk = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    let whole = volume(&blk);
    let cap = |h: f64| PI * h * h * (6.0 - h) / 3.0;
    for d in [2e-5, 9e-6, 5e-6, 1e-6, 0.0, -5e-6, -9e-6, -2e-5] {
        let want = 10.0 * disc_short_of(2.0, 2.0 - d) + 32.0 / 3.0 * PI - cap(d.max(0.0));
        let mut lost = [0.0; 2];
        for (k, up) in [true, false].into_iter().enumerate() {
            let tag = format!("d {d} poles up {up}");
            let got = done(&blk, &capsule(d, up), BooleanOp::Subtract);
            lost[k] = whole - volume(&got.body);
            // The balls run on from the rod under the block's top: their tips are in the film. A
            // cap of a ball of 2 twice the film deep is under 0.026 across, all round a film 10
            // long and under 0.02 wide.
            let opened = opened_beside(&got, lost[k], want, 20.1 * 0.026, &tag);
            assert_eq!(opened, -ZONE < d && d < ZONE, "{tag}");
        }
        assert!((lost[0] - lost[1]).abs() <= 1e-9 * want, "d {d}: {lost:?}");
    }
}

/// PF10175: two blind holes of one radius from both faces of a block, on one axis or `d` off it,
/// their floors `g` apart. The floor between them is opened within the zone and kept past it.
/// Their walls end `g` apart too: at the zone to a rounding (`12.5 -+ 5e-6`), and with the axes
/// apart from well under it to past it, that pair was left to the general intersector, which
/// took seconds to minutes to find nothing, and marked the body as sampled for it. No search and
/// no debt now. Either hole first, both modes.
#[test]
fn two_blind_holes_whose_floors_end_the_zone_apart_need_no_search() {
    let doc = Document::default();
    let blk = boxed([0.0, 0.0, 0.0], [60.0, 40.0, 25.0]);
    let through = 60.0 * 40.0 * 25.0 - PI * 64.0 * 25.0;
    for (g, d) in [
        (0.9e-5, 0.0),
        (1e-5, 0.0),
        (1.1e-5, 0.0),
        (0.8e-5, 3e-6),
        (1.2e-5, 3e-6),
    ] {
        let low = cyl([30.0, 20.0, 0.0], 8.0, 12.5 - g / 2.0);
        let high = 12.5 + g / 2.0;
        let up = cyl([30.0 + d, 20.0, high], 8.0, 25.0 - high);
        for (first, second) in [(&low, &up), (&up, &low)] {
            let one = done(&blk, first, BooleanOp::Subtract).body;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("g {g} d {d} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let two = boolean(&one, second, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                full_clean(&two.body, &mut cx, &tag);
                assert!(
                    !two.report
                        .warnings
                        .iter()
                        .any(|w| matches!(w.kind, WarningKind::Decided { .. })),
                    "{tag}: {:?}",
                    two.report.warnings
                );
                // The floor that is kept is `g` thick; the one opened, `g` of the hole's area.
                let kept = PI * 64.0 * g;
                let v = volume(&two.body);
                if g > ZONE * 1.01 {
                    assert!((v - through - kept).abs() < 1e-7, "{tag}: {v}");
                    assert!(two.body.removed().is_empty(), "{tag}");
                } else {
                    assert!((v - through).abs() < kept, "{tag}: {v}");
                    let [r] = two.body.removed() else {
                        panic!("{tag}: {:?}", two.body.removed());
                    };
                    assert_eq!(r.how, Removal::Opened, "{tag}");
                    assert!(r.bound >= kept * 0.999, "{tag}: {}", r.bound);
                }
            }
        }
    }
}

/// Shares of the resolution two bodies overlap by, and whether what they share stays.
const OVERLAPS: [(f64, bool); 5] = [
    (0.5, false),
    (0.99, false),
    (1.0, true),
    (1.01, true),
    (2.0, true),
];

/// Where the bodies stand along x.
const PLACES: [f64; 2] = [0.0, 810.0];

/// `a op b` under `proofs`, the full check finding nothing, and with `decided` nothing left open.
fn overlapped(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    decided: bool,
    tag: &str,
) -> Done<NoItems> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    if done.body.faces().next().is_some() {
        let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{tag}: {:?}", found.list);
        assert!(
            !decided || found.undecided.is_empty(),
            "{tag}: {:?}",
            found.undecided
        );
    }
    done
}

/// A block 10 wide that ends at `x`, and a plate from `t` before it; and how far they overlap as
/// drawn, `t` rounded where they stand.
fn block_and_plate(x: f64, t: f64) -> (Brep, Brep, f64) {
    let from = x - t;
    let a = boxed([x - 10.0, 0.0, 0.0], [10.0; 3]);
    let b = boxed([from, -5.0, -5.0], [x + 5.0 - from, 20.0, 20.0]);
    (a, b, x - from)
}

/// What the block and the plate share: a slab of the block's end, or nothing under the resolution.
fn block_and_plate_share(k: f64, stays: bool) {
    for x in PLACES {
        let (a, b, t) = block_and_plate(x, k * ZONE);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (pair, order) in [([&a, &b], "ab"), ([&b, &a], "ba")] {
                let tag = format!("{k} of the resolution at {x}, {order} {proofs:?}");
                let both = overlapped(pair, BooleanOp::Intersect, proofs, true, &tag);
                if stays {
                    let v = volume(&both.body);
                    assert!((v - 100.0 * t).abs() < 1e-11, "{tag}: {v}");
                    assert_eq!(both.body.faces().count(), 6, "{tag}");
                    assert!(both.body.removed().is_empty(), "{tag}");
                } else {
                    crate::x::gone(&both, 100.0 * t, &tag);
                }
            }
        }
    }
}

#[test]
fn a_block_and_a_plate_share_a_slab_from_the_resolution_on() {
    for (k, stays) in OVERLAPS {
        if k != 1.0 {
            block_and_plate_share(k, stays);
        }
    }
}

/// 10 by 10 by the resolution, 0.001 mm³. `scx-boolean` builds it; its edges are as long as the
/// resolution, and `scx-brep` refuses an edge of that length (`EdgeTooShort`), as `scx-check` calls it
/// degenerate.
#[test]
#[ignore = "issue 1052: scx-brep and scx-check refuse an edge of exactly the resolution"]
fn a_block_and_a_plate_overlapping_by_the_resolution_share_a_slab() {
    block_and_plate_share(1.0, true);
}

/// Until then the slab is refused by name, not said to be gone.
#[test]
fn a_slab_of_the_resolution_is_never_said_to_be_gone() {
    for x in PLACES {
        let (a, b, _) = block_and_plate(x, ZONE);
        for (p, q) in [(&a, &b), (&b, &a)] {
            match done_or_empty(p, q, BooleanOp::Intersect) {
                Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })) => {}
                Err(e) => panic!("at {x}: {e:?}"),
                Ok(done) => assert!(done.body.removed().is_empty(), "at {x}"),
            }
        }
    }
}

/// A pin that stands in a plate, both turned to planes that lean to all three axes, 40 and 900 from the
/// origin: as drawn the overlap is the resolution to a rounding only, over it for some and under it for
/// others. They overlap all the same, and the disc they share is said to be gone by no way it is asked:
/// it is built, or at the resolution refused where the edge across it measures no more than that
/// (`scx-brep`, `EdgeTooShort`).
#[test]
fn a_leaning_overlap_of_the_resolution_is_read_as_one_either_side_of_it() {
    let doc = Document::default();
    let v = |c: [f64; 3]| Vec3::new(c[0], c[1], c[2]);
    let mm = Length::from_mm;
    let mut read = [false; 2];
    let mut built = [0; 4];
    for (n, d) in [
        ([1.0, 2.0, 3.0], [2.0, -1.0, 0.0]),
        ([-3.0, 1.0, 0.7], [0.3, 0.2, 1.0]),
        ([0.1, -0.9, 0.4], [1.0, 0.0, 0.0]),
        ([0.577, 0.578, -0.576], [0.0, 1.0, 1.0]),
    ] {
        for far in [40.0, 900.0] {
            for (k, stays) in OVERLAPS {
                let place = |o: Point3| Frame::new(o, v(n), v(d)).unwrap();
                let o = Point3::new(0.0, 0.0, 0.0) + v([0.6, -0.48, 0.64]) * far;
                let f = place(o);
                let up = f.z().as_vec();
                let foot = o + up * (5.0 - k * ZONE) + (f.x().as_vec() + f.y().as_vec()) * 15.0;
                let plate = block(&f, [40.0, 40.0, 5.0].map(mm), &doc).unwrap().body;
                let pin = cylinder(&place(foot), mm(5.0), mm(20.0), &doc)
                    .unwrap()
                    .body;
                let deep = 5.0 - (foot - o).dot(up);
                if k == 1.0 {
                    read[usize::from(deep > ZONE)] = true;
                }
                let tag = format!("{k} of the resolution, {n:?} at {far}");
                let want = 25.0 * PI * deep;
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let op = BooleanOp::Intersect;
                let none = scx_boolean::Incidences::NONE;
                let asked = [
                    boolean(&plate, &pin, op, &mut cx),
                    boolean_proved(&plate, &pin, op, &mut cx).map(|(done, _)| done),
                    boolean_given(&plate, &pin, op, &none, &mut cx),
                    combine(&plate, &pin, &Rule::of(op), &mut cx),
                ];
                for (how, both) in asked.into_iter().enumerate() {
                    let both = match both {
                        Ok(both) => both,
                        Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
                            ..
                        })) if k == 1.0 => continue,
                        Err(e) => panic!("{tag}, {how}: {e:?}"),
                    };
                    if stays {
                        built[how] += usize::from(k == 1.0);
                        let got = volume(&both.body);
                        // the volume of a disc so thin is known to the rounding of its place
                        assert!((got - want).abs() < 1e-9, "{tag}, {how}: {got}, {want}");
                        assert_eq!(both.body.resolution(), doc.resolution(), "{tag}, {how}");
                    } else {
                        crate::x::gone(&both, want * (1.0 - 1e-6), &tag);
                    }
                }
                let met = interference(&plate, &pin, &mut cx);
                let overlap = matches!(met, Ok(Interference::Overlap { .. }));
                assert_eq!(overlap, stays, "{tag}: {met:?}");
            }
        }
    }
    assert_eq!(read, [true; 2], "read under and over the resolution");
    assert!(built[0] > 0 && built == [built[0]; 4], "{built:?}");
}

/// The area two circles share whose rims overlap by `t` on the line of their centres: a segment of
/// each beyond their common chord.
fn lens(r: f64, q: f64, t: f64) -> f64 {
    let d = r + q - t;
    // the half chord, `t` a factor of its own so that nothing cancels
    let half = (t * (r + q + d) * (d + r - q) * (d - r + q)).sqrt() / (2.0 * d);
    let segment = |r: f64| {
        let turn = (half / r).asin();
        r * r * (turn - 0.5 * (2.0 * turn).sin())
    };
    segment(r) + segment(q)
}

/// The seams of two cylinders, turned about their axes.
const SEAMS: [(f64, f64); 3] = [(0.0, 0.0), (0.0, 180.0), (37.0, 113.0)];

/// A cylinder of radius 12.5 and one of radius 5 beside it, 6 high; and how far they overlap as
/// drawn.
fn side_by_side(x: f64, t: f64, (p, q): (f64, f64)) -> (Brep, Brep, f64) {
    let at = x + 17.5 - t;
    let a = cyl_turned([x, 0.0, 0.0], 12.5, 10.0, p);
    let b = cyl_turned([at, 0.0, 2.0], 5.0, 6.0, q);
    (a, b, 17.5 - (at - x))
}

/// Two cylinders side by side share a lens where they overlap by the resolution at its deepest. At
/// 17.49999 the overlap reads 0.00000999999999962, the resolution to a rounding.
#[test]
fn cylinders_side_by_side_share_a_lens_from_the_resolution_on() {
    for (k, stays) in OVERLAPS {
        for x in PLACES {
            for seams in SEAMS {
                let (a, b, t) = side_by_side(x, k * ZONE, seams);
                let want = 6.0 * lens(12.5, 5.0, t);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (pair, order) in [([&a, &b], "ab"), ([&b, &a], "ba")] {
                        let tag = format!("{k} at {x}, seams {seams:?}, {order} {proofs:?}");
                        // the full check leaves the edges of a lens of the resolution undecided
                        let both = overlapped(pair, BooleanOp::Intersect, proofs, k != 1.0, &tag);
                        if stays {
                            let v = volume(&both.body);
                            assert!((v - want).abs() < 1e-6 * want, "{tag}: {v}, {want}");
                            assert_eq!(both.body.faces().count(), 4, "{tag}");
                            assert!(both.body.removed().is_empty(), "{tag}");
                        } else {
                            crate::x::gone(&both, want, &tag);
                        }
                    }
                }
            }
        }
    }
}

/// The wide cylinder less the other has that lens as a groove, from the resolution on.
#[test]
fn a_cylinder_less_one_beside_it_has_a_groove_from_the_resolution_on() {
    for (k, stays) in OVERLAPS {
        for x in PLACES {
            for seams in SEAMS {
                let (a, b, t) = side_by_side(x, k * ZONE, seams);
                let whole = 1562.5 * PI;
                let groove = 6.0 * lens(12.5, 5.0, t);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let tag = format!("{k} at {x}, seams {seams:?} {proofs:?}");
                    let less = overlapped([&a, &b], BooleanOp::Subtract, proofs, k != 1.0, &tag);
                    let want = if stays { whole - groove } else { whole };
                    let v = volume(&less.body);
                    assert!((v - want).abs() < 1e-9 * want, "{tag}: {v}, {want}");
                    // the wall in two beside the groove, or whole; the groove's wall and two ends
                    let faces = if stays { 6 } else { 3 };
                    assert_eq!(less.body.faces().count(), faces, "{tag}");
                }
            }
        }
    }
}

/// A pin that stands the resolution into a plate's top overlaps it, by that much; less deep, it
/// touches it.
#[test]
fn a_pin_the_resolution_into_a_plate_overlaps_it() {
    let doc = Document::default();
    for (k, overlaps) in OVERLAPS {
        let t = k * ZONE;
        for x in PLACES {
            let plate = boxed([x - 20.0, -20.0, -5.0], [40.0, 40.0, 5.0]);
            for psi in [0.0, 37.0, 180.0] {
                let pin = cyl_turned([x, 0.0, -t], 5.0, 20.0, psi);
                for (p, q, order) in [(&plate, &pin, "ab"), (&pin, &plate, "ba")] {
                    let tag = format!("{k} of the resolution at {x}, seam {psi}, {order}");
                    let (settings, mut scratch, stop) =
                        (Settings::new(), Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    match interference(p, q, &mut cx) {
                        Ok(Interference::Touch { at }) if !overlaps => {
                            assert_eq!(at.len(), 1, "{tag}: {at:?}");
                        }
                        Ok(Interference::Overlap { depth }) if overlaps => {
                            assert!(depth.lower() <= t && t <= depth.upper(), "{tag}: {depth:?}");
                            assert!(depth.upper() < t * (1.0 + 1e-6), "{tag}: {depth:?}");
                        }
                        other => panic!("{tag}: {other:?}"),
                    }
                }
            }
        }
    }
}
