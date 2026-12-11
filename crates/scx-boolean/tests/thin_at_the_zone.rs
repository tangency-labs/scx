// Written for solidcorex. Apache-2.0.
//! Walls a hair thick between two voids, after SolidCraft's sheet-metal cases (PF2682, PF2684).
//! Everything is judged against closed forms; nothing is read from the pin.
//!
//! - **A hole at a wall's end** (PF2682): a 2 thick wall less a radius 4 hole whose rim comes
//!   `d` past the wall's end. A rim short of the end by less than the zone leaves a wall
//!   thinner than the resolution between the hole and the outside: refused
//!   `ThinnerThanResolution` (PF506, docs/12 `sub-resolution-wall-pinched-to-four-fins`). A
//!   rim on the end, or past it by less than the zone, touches it along a line: the body
//!   touching itself there, an edge of four fins in radial order (`BO31b`). Past the zone
//!   either way, the manifold body. The table as it stands, pinned.
//! - **A counterbore over a pilot hole** (PF2684): a 2.5 thick plate with a radius 1.5 hole,
//!   less a ring (radius 3 out, 1.5 in, 1 deep from the top) whose inner wall is the hole's
//!   wall `δ` off axis. Within the zone the two walls are a coincident pair, and the crescent
//!   film between them, of the plate's material, stands between the hole and the counterbore:
//!   no wall. It is built as the walls exactly on one another build, to `2 δ` times the film's
//!   area. Past the zone the film is a real wall and is built as one. Before this it was
//!   refused `ThinnerThanResolution` from 4.6e-10 to 5e-6.
//! - **Connectivity** (PF2784, Brett's sub-resolution ruling (c)): a wall the build drops
//!   between a coincident pair must have exactly one solid of the result beside it across its
//!   outline (none: a lump removed; two: a body split), and a gap it closes at least one void
//!   (none: a void shell removed). Cylinders and planes, both orders, faces split or not.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder};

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
    scx_check::contract(&done.body, &mut cx, contacts)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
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

fn thinner(got: &Result<Brep, BooleanError>) -> bool {
    matches!(
        got,
        Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { .. }
        ))
    )
}

/// The area of a radius `r` disc less the segment beyond a chord `h` from its centre.
fn disc_short_of(r: f64, h: f64) -> f64 {
    if h >= r {
        return PI * r * r;
    }
    PI * r * r - (r * r * (h / r).acos() - h * (r * r - h * h).sqrt())
}

#[test]
fn a_hole_at_a_walls_end_within_the_zone_touches_it_or_is_refused() {
    // The wall: x 0 to 20, its end at x = 20, 2 thick.
    let wall = boxed([0.0, 0.0, -1.0], [20.0, 40.0, 2.0]);
    let whole = volume(&wall);
    for d in [1e-3, 1e-6, 0.0, -3e-10, -1e-9, -1e-6, -9e-6, -2e-5, -1e-3] {
        let hole = cyl([16.0 + d, 20.0, -3.0], 4.0, 6.0);
        let touching = (0.0..ZONE).contains(&d);
        let contacts = if touching {
            Contacts::Radial
        } else {
            Contacts::Refused
        };
        let got = run_with(&wall, &hole, BooleanOp::Subtract, contacts);
        if -ZONE < d && d < 0.0 {
            assert!(thinner(&got), "{d}: {:?}", got.map(|b| b.faces().count()));
            continue;
        }
        let lost = whole - volume(&got.unwrap_or_else(|e| panic!("{d}: {e:?}")));
        // within the zone, the whole disc: the rim on the end
        let h = if touching { 4.0 } else { 4.0 - d };
        let want = 2.0 * disc_short_of(4.0, h);
        assert!(
            (lost - want).abs() < 1e-9 * want,
            "{d}: lost {lost} against {want}"
        );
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

/// A film that is the whole of its component is not dropped: a rod less a taller rod a hair
/// narrower leaves a tube thinner than the resolution, refused whether or not the rod's body
/// holds another solid elsewhere (review of PF2684).
#[test]
fn a_film_that_is_its_whole_component_is_refused_whatever_else_is_kept() {
    let rod = cyl([0.0, 0.0, 0.0], 1.5, 2.0);
    let with_box = run(
        &rod,
        &boxed([6.5, -1.0, 0.0], [2.0, 2.0, 2.0]),
        BooleanOp::Union,
    )
    .unwrap();
    for (e, delta) in [(1e-6, 0.0), (5e-6, 0.0), (0.0, 5e-6), (2e-6, 1e-6)] {
        let core = cyl([delta, 0.0, -1.0], 1.5 - e, 4.0);
        for (name, a) in [("alone", &rod), ("with a box", &with_box)] {
            let got = run(a, &core, BooleanOp::Subtract);
            assert!(
                thinner(&got),
                "{name} {e} {delta}: {:?}",
                got.map(|b| b.faces().count())
            );
        }
    }
}

/// What the counterbore's excuse does not reach: a film of both operands' material between
/// the same coincident walls (the ring less a rod filling its bore, `δ` off axis: their common
/// part is the crescent alone) is a thin lens, refused (docs/12 `thin-lens-intersection-empty`);
/// so is a wall thinner than the zone along a line that is no coincident pair (PF506, above).
#[test]
fn a_film_of_both_operands_between_coincident_walls_is_still_refused() {
    let ring = run(
        &cyl([0.0, 0.0, 1.5], 3.0, 2.0),
        &cyl([0.0, 0.0, 1.0], 1.5, 3.0),
        BooleanOp::Subtract,
    )
    .unwrap();
    for delta in [4.6e-10, 1e-7, 1e-6, 5e-6] {
        let rod = cyl([delta, 0.0, 0.0], 1.5, 5.0);
        let got = run(&ring, &rod, BooleanOp::Intersect);
        assert!(
            thinner(&got),
            "{delta}: {:?}",
            got.map(|b| b.faces().count())
        );
    }
}

/// A film the result's connectivity hangs on is not dropped (review of PF2684): read on the
/// result, a dropped film must leave its material's pieces as connected as the exact result
/// has them.
///
/// - A plate with a pilot hole, less a ring through the whole plate whose inner wall is the
///   hole's `e` wider or `delta` off axis: the exact result is the plate and, apart from it,
///   a tube of film. Dropping it would lose a solid: refused.
/// - A tube less a ring over z 1 to 2 whose inner wall is the bore's `e` wider or `delta` off
///   axis: the film is all that joins the tube's two ends. Dropping it would split one solid
///   in two: refused.
#[test]
fn a_film_the_results_connectivity_hangs_on_is_refused() {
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
        let got = run(&plate, &ring, BooleanOp::Subtract);
        assert!(
            thinner(&got),
            "through ring {delta} {e}: {:?}",
            got.map(|b| b.faces().count())
        );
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
        let got = run(&tube, &ring, BooleanOp::Subtract);
        assert!(
            thinner(&got),
            "bridge {delta} {e}: {:?}",
            got.map(|b| b.faces().count())
        );
    }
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

/// A dropped film's neighbours are the result's solid regions across its outline (PF2784,
/// Brett's sub-resolution ruling (c)). Each of these has a film whose neighbours are not one
/// solid, so dropping it would change the exact result's connectivity: refused.
///
/// - A plate whose hole steps from radius 1.5 below z 1.5 to radius 1 above, less everything
///   above z 0.5 outside the lower hole's wall (`e` wider, `δ` off axis): the ring above the
///   step is held to the slab only by the film (exact 1 solid).
/// - The pilot plate less a cup (floor z 0.4 to 0.5) whose inner wall is the hole's: the film
///   above the floor is a tube of its own (exact 2 solids).
/// - A tube whose bore is split in two faces at z 1.5, less a ring over z 1 to 2 a hair wider
///   than the bore: the film is all that joins its two ends (exact 1 solid).
/// - The same tube with a notch cut through its upper end: still one bridge.
#[test]
fn a_film_that_holds_bridges_or_is_its_own_piece_is_refused_however_its_faces_lie() {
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
        for (name, a, b) in [
            ("cantilever", &stepped, &above),
            ("tube of film", &pilot, &cup),
            ("split bore", &split, &ring),
            ("notched end", &tube, &notched),
        ] {
            let got = run(a, b, BooleanOp::Subtract);
            assert!(
                thinner(&got),
                "{name} {delta} {e}: {:?}",
                got.map(|b| solids(&b))
            );
        }
    }
}

/// The same between planes, which main built wrong with nothing recorded (PF2748's F3): a
/// plate with a square through hole less a frame whose inner walls are the hole's `t` out
/// (the film a square tube of its own, exact 2 solids), and a plate less a block across it
/// whose top is `t` under the plate's (the film all that joins the two halves, exact 1).
/// A pocket whose top is `t` under, inside the plate's rim, leaves the film a skin of the
/// one solid: built.
#[test]
fn a_planar_film_left_alone_or_bridging_two_halves_is_refused() {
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
        let got = run(&holed, &frame, BooleanOp::Subtract);
        assert!(thinner(&got), "frame {t}: {:?}", got.map(|b| solids(&b)));
        let across = boxed([3.0, -1.0, -1.0], [4.0, 12.0, 6.0 - t]);
        let got = run(&plate, &across, BooleanOp::Subtract);
        assert!(thinner(&got), "across {t}: {:?}", got.map(|b| solids(&b)));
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
/// ruling (a): two blocks a hair apart unite as one), but not where it is a void shell of its
/// own (ruling (c)): a box with a cubic cavity, united with a block filling the cavity but
/// for a slab `g` under its top, would lose the cavity. Refused. Past the zone it is kept.
#[test]
fn a_gap_closed_is_refused_where_it_was_a_void_shell_of_its_own() {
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
        let got = run(&hollow, &lid, BooleanOp::Union);
        assert!(thinner(&got), "{g}: {:?}", got.map(|b| b.regions().count()));
    }
    let lid = boxed([2.0, 2.0, 2.0], [6.0, 6.0, 6.0 - 2e-5]);
    let got = run(&hollow, &lid, BooleanOp::Union).unwrap();
    assert_eq!(got.regions().filter(|r| !r.is_solid()).count(), 2);
}
