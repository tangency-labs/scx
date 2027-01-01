// Written for solidcorex. Apache-2.0.
//! The pin's #2972 (`issue_2972_volume_sign_enclosure`) and the outcomes of its enclosure
//! module's tests, on this crate's bodies: certified volume enclosures that hold their
//! closed forms, the sign of every shell, the inside-out body refused by name, thin shells
//! far wider than thick, the gap a moved face leaves closed by strips, and the budget, the
//! stop flag and the width floor.
//!
//! The pin's reversed-loop case is ported to `scx-check`'s contract tests, where finish or
//! the contract refuses each variant. Not ported, each by intent: the fillet case (no
//! fillet here), the face-area enclosures (this crate encloses volumes only), the
//! relative stop (the width asked is absolute), and the gap as large as the volume (this
//! crate's pcurves are exact on the generated thin shell, so its sign decides).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, Draft, FaceSide, ShellId};
use scx_mass::{
    MassError, MassRefusal, MassSpec, MassUnsupported, RelAccuracy, Settle, Sign, enclose_shell,
    enclose_volume, mass, outer_shell, outward, solid_sign, volume, volume_sign,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate, quarter_shell};

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn finish(d: Draft) -> Brep {
    d.finish_unoriented(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The seed-0 `kind` draft at `size` mapped by the columns `x`, `y`, `z` and `origin`.
fn mapped_draft(kind: Kind, size: usize, cols: [[f64; 3]; 3], origin: [f64; 3]) -> Draft {
    let mut d = generate(kind, 0, size).unwrap().draft;
    let map = Affine::from_axes(
        v3(cols[0]),
        v3(cols[1]),
        v3(cols[2]),
        Point3::new(origin[0], origin[1], origin[2]),
    );
    d.transform(&map, &Document::default()).unwrap();
    d
}

const EYE: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

fn scaled(s: f64) -> [[f64; 3]; 3] {
    [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]
}

/// The pin's box: 4 x 5 x 6 with its corner at (1, 2, 3), volume 120.
fn box_draft() -> Draft {
    let cols = [[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 6.0]];
    mapped_draft(Kind::Block, 1, cols, [1.0, 2.0, 3.0])
}

/// The draft with every face's sides swapped: the same geometry, set inside out.
fn inside_out(mut d: Draft) -> Draft {
    let ids: Vec<_> = d.faces().map(|f| f.id()).collect();
    for id in ids {
        let rec = d.face_mut(id).unwrap();
        rec.sides.swap(0, 1);
    }
    d
}

fn run() -> (Budget, Stop) {
    (Budget::unlimited(), Stop::new())
}

fn enclose(b: &Brep, width: f64) -> scx_mass::VolumeEnclosure {
    let (mut budget, stop) = run();
    enclose_volume(b, width, &mut budget, &stop).unwrap()
}

/// Every shell's certified sign is the one its region gives it: each region but the
/// outside has one positive (outer) shell, every other shell is negative (the outside's
/// round each solid, a solid's round each void inside it).
fn assert_outward(b: &Brep, what: &str) {
    let (mut budget, stop) = run();
    for r in b.regions() {
        let mut positive: Vec<ShellId> = Vec::new();
        for s in r.shells() {
            let sign = volume_sign(b, s.id(), &mut Scratch::new(), &mut budget, &stop).unwrap();
            // A solid at least its zone thick is never refused as enclosing no volume.
            let zone = b.resolution().zone().mm();
            let solid = solid_sign(b, s.id(), zone, &mut Scratch::new(), &mut budget, &stop);
            assert_eq!(solid, Ok(sign), "{what}: {}", s.id());
            match sign {
                Sign::Positive => positive.push(s.id()),
                Sign::Negative => {}
                Sign::Zero => panic!("{what}: {} is zero", s.id()),
            }
        }
        let want = usize::from(!r.is_outside());
        assert_eq!(positive.len(), want, "{what}: {positive:?}");
    }
    outward(b, &mut Scratch::new(), &mut budget, &stop).unwrap();
}

/// The pin's `box_and_its_inside_out_twin` (positive part) and `the_box_*`: the box's
/// enclosure holds 120 to the width asked, and its shells are outward.
#[test]
fn a_box_encloses_its_volume_to_the_width_asked() {
    let b = finish(box_draft());
    for width in [1e-3, 1e-9] {
        let e = enclose(&b, width);
        assert!(e.holds(120.0), "{e:?}");
        assert!(e.width() <= width && e.settle == Settle::Reached, "{e:?}");
    }
    assert_outward(&b, "box");
}

/// The pin's inside-out twin: every face's sides swapped. Its solid's shell is negative,
/// the certificate refuses it by name, and the volume and the mass, which read the
/// regions, refuse it through the guard rather than return -120.
#[test]
fn the_inside_out_box_is_refused_by_name() {
    let b = finish(inside_out(box_draft()));
    let solid = b
        .regions()
        .find(|r| r.is_solid())
        .unwrap()
        .shells()
        .next()
        .unwrap()
        .id();
    let (mut budget, stop) = run();
    assert_eq!(
        volume_sign(&b, solid, &mut Scratch::new(), &mut budget, &stop),
        Ok(Sign::Negative)
    );
    let refused = |e: &MassError| matches!(e, MassError::Refused(MassRefusal::NotOutward { .. }));
    let e = outward(&b, &mut Scratch::new(), &mut budget, &stop).unwrap_err();
    assert!(refused(&e), "{e:?}");
    let acc = RelAccuracy::new(1e-9).unwrap();
    let e = volume(&b, acc, &mut Scratch::new(), &mut budget, &stop).unwrap_err();
    assert!(refused(&e), "{e:?}");
    let spec = MassSpec::new(acc);
    let e = mass(&b, &spec, &mut Scratch::new(), &mut budget, &stop).unwrap_err();
    assert!(refused(&e), "{e:?}");
}

/// The pin's sphere seam and poles, and the curved kinds: each enclosure holds its closed
/// form at a relative width of 1e-6, and every shell is outward (the torus's patch crosses
/// both seams, the cone and the sphere have poles; the cavity's void shell faces in; the
/// touching blocks meet along an edge, volume 2).
#[test]
fn the_curved_kinds_hold_their_closed_forms() {
    let cases = [
        (Kind::Cylinder, PI * 2.0),
        (Kind::Cone, PI / 3.0),
        (Kind::Sphere, 4.0 * PI / 3.0),
        (Kind::Torus, 2.0 * PI * PI * 2.0),
        (Kind::Cavity, 26.0),
        (Kind::Touching, 2.0),
    ];
    for (kind, want) in cases {
        let size = if kind == Kind::Touching { 1 } else { 2 };
        let b = finish(mapped_draft(kind, size, EYE, [0.0; 3]));
        let width = 1e-6 * want;
        let e = enclose(&b, width);
        assert!(e.holds(want) && e.width() <= width, "{kind:?}: {e:?}");
        assert_outward(&b, &format!("{kind:?}"));
    }
}

/// The pin's thin shells: a quarter cylindrical shell far wider than thick is positive
/// and its enclosure holds `pi / 4 ((r + t)^2 - r^2) L`. The pin's (10, 1e-6) case,
/// undecided there (its gap as large as the volume), decides here: its pcurves are exact.
/// A thickness below the default resolution needs a finer one.
#[test]
fn thin_shells_are_positive() {
    let fine = Document::with_resolution(scx_testkit::bodies::build_resolution());
    for (r, t) in [(1e4, 1e-3), (10.0, 1e-4), (10.0, 1e-6)] {
        let d = quarter_shell(r, t, 1.0).unwrap();
        let b = d.finish(&fine).map_err(|u| u.cause).unwrap().0;
        let want = PI / 4.0 * (2.0 * r * t + t * t);
        assert_outward(&b, &format!("r {r} t {t}"));
        let e = enclose(&b, 1e-3 * want);
        assert!(e.holds(want), "r {r} t {t}: {e:?}");
    }
}

/// The estimate reads the thin shells too: each cap's region is proved (its arcs' areas in
/// closed form, 72 §14.22), so every face has a box and `volume` holds the closed form
/// within its stated error (it was `NoBox` on the caps before).
#[test]
fn a_thin_shells_estimate_holds_its_closed_form() {
    let fine = Document::with_resolution(scx_testkit::bodies::build_resolution());
    for (r, t) in [(1e4, 1e-3), (10.0, 1e-4), (10.0, 1e-6)] {
        let b = quarter_shell(r, t, 1.0)
            .unwrap()
            .finish(&fine)
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let want = PI / 4.0 * (2.0 * r * t + t * t);
        let acc = RelAccuracy::new(1e-9).unwrap();
        let e = volume(
            &b,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let miss = (e.value - want).abs();
        // Within the stated error: the faces' fluxes cancel from 1e8 on the widest shell,
        // and their rounding is in the error (72 §14.31; it was 0 against a miss of 9e-9).
        assert!(miss <= e.error, "r {r} t {t}: {e:?}, miss {miss:e}");
    }
}

/// The pin's far thin shell: the same shell carried 1e4 away stays outward.
#[test]
fn a_far_thin_shell_is_outward() {
    let mut d = quarter_shell(10.0, 1e-4, 1.0).unwrap();
    let map = Affine::from_axes(
        v3(EYE[0]),
        v3(EYE[1]),
        v3(EYE[2]),
        Point3::new(1e4, -1e4, 1e4),
    );
    d.transform(&map, &Document::default()).unwrap();
    let b = finish(d);
    assert_outward(&b, "far shell");
    let want = PI / 4.0 * (2.0 * 10.0 * 1e-4 + 1e-8);
    let e = enclose(&b, 1e-2 * want);
    assert!(e.holds(want), "{e:?}");
}

/// The box `draft` gives with its face at its largest `x` moved `by` along `x`, its edges
/// left.
fn moved_face(draft: impl Fn() -> Draft, by: f64) -> Brep {
    let found = finish(draft());
    let x = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().x_min();
    let id = found
        .faces()
        .max_by(|a, b| x(a).total_cmp(&x(b)))
        .unwrap()
        .id();
    let mut d = draft();
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(p) = rec.surface.clone() else {
        panic!("a box face is a plane");
    };
    let shift = Affine::from_axes(
        v3(EYE[0]),
        v3(EYE[1]),
        v3(EYE[2]),
        Point3::new(by, 0.0, 0.0),
    );
    rec.surface = Surface::Plane(p.transformed(&shift).unwrap().0);
    finish(d)
}

/// The pin's `gap_closed_by_strips`: the box's face at x = 5 moved 5e-5 outward (inside
/// the gap a finished body allows its uses), its edges left. The strips between its trims
/// and the edges close the gap, so the enclosure holds `120 + 30 * 5e-5` (the slab the
/// face moved over) and the sign is positive. Each strip here is a flat rectangle, the
/// ruled strip the enclosure integrates (row PF2032), so asked for 1e-6 it is reached: only
/// the corners' caps are bounded, not integrated. (The pin bounds every strip by its area
/// times its largest `|z - z0|`, so its width stops near 7e-3.) Moved inward instead, the
/// enclosure holds `120 - 30 * 5e-5`: a strip's sign follows its face.
#[test]
fn a_gap_is_closed_by_strips() {
    const D: f64 = 5e-5;
    for (by, want) in [(D, 120.0 + 30.0 * D), (-D, 120.0 - 30.0 * D)] {
        let b = moved_face(box_draft, by);
        let e = enclose(&b, 1e-6);
        assert!(
            e.holds(want) && e.settle == Settle::Reached && e.width() <= 1e-6,
            "{by}: {e:?}"
        );
        assert_outward(&b, "gapped box");
    }
}

/// Row PF2032's shape: the box scaled to 1.6e-5 by 2e-5 by 2.4e-5, its face at the far
/// `x` moved 8e-6 outward (under the 1e-5 a finished body allows a use), half the box's own
/// length, its edges left: the body is the box and the slab, `120 s^3 + 30 s^2 D` with
/// `s = 4e-6`. Bounding each strip by its area times its largest `|z - z0|` (the pin's
/// form) gives an enclosure about four times the volume, holding zero, so its sign was
/// refused; the strips integrated, it holds the volume clear of zero, its width the
/// corners' caps.
#[test]
fn a_tiny_body_with_a_wide_gap_has_its_sign() {
    const S: f64 = 4e-6;
    const D: f64 = 8e-6;
    let draft = || {
        let cols = [
            [4.0 * S, 0.0, 0.0],
            [0.0, 5.0 * S, 0.0],
            [0.0, 0.0, 6.0 * S],
        ];
        mapped_draft(Kind::Block, 1, cols, [0.0; 3])
    };
    let b = moved_face(draft, D);
    let want = 120.0 * S * S * S + 30.0 * S * S * D;
    let e = enclose(&b, 2.0 * want);
    assert!(e.holds(want) && e.lo > 0.0, "{e:?}");
    assert_outward(&b, "tiny gapped box");
}

/// A box whose far corner's vertex stands `off` from its faces and edges, its accuracy saying so
/// (as an import of a file with that one number wrong gives it). Each of its three faces has a
/// cap there bounded by `off^2` times the reach, 3, whatever is refined: `9 off^2` against the
/// volume, 120. At 3.6 the volume is past the caps and the sign is decided; at 3.7 it is within
/// them, no refinement can decide, and the sign is undecided as soon as the cells show it, not at
/// the cell cap (a STEP file with one vertex moved took 25 s and 21.7 million units).
#[test]
fn a_gap_that_may_hold_the_volume_is_undecided_without_the_cell_cap() {
    let gapped = |off: f64| {
        let mut d = box_draft();
        let id = d
            .vertices()
            .max_by(|a, b| {
                let sum = |p: Point3| p.x + p.y + p.z;
                sum(a.point()).total_cmp(&sum(b.point()))
            })
            .unwrap()
            .id();
        let v = d.vertex_mut(id).unwrap();
        v.point.x += off;
        v.accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(off)).unwrap(),
            basis: Basis::Stated,
        }));
        finish(d)
    };
    assert_outward(&gapped(3.6), "a gap short of the volume");

    let b = gapped(3.7);
    let zone = b.resolution().zone().mm();
    let stop = Stop::new();
    for shell in b.shells().map(|s| s.id()) {
        let undecided = Err(MassError::Unsupported(MassUnsupported::SignUndecided {
            shell,
        }));
        let mut budget = Budget::unlimited();
        let sign = volume_sign(&b, shell, &mut Scratch::new(), &mut budget, &stop);
        assert_eq!(sign, undecided);
        assert!(budget.used() < 20_000, "{}", budget.used());
        let mut budget = Budget::unlimited();
        let sign = solid_sign(&b, shell, zone, &mut Scratch::new(), &mut budget, &stop);
        assert_eq!(sign, undecided);
        assert!(budget.used() < 20_000, "{}", budget.used());
    }
}

/// The pin's flux axis (#22577, `Work::over_within`): a box 40 long, its face at `x = 1`
/// (or `y = 1`) moved 5e-5 outward as in [`a_gap_is_closed_by_strips`], laid along `z` and
/// along `x`. The pin bounds a strip by its largest `|x_k - c|`: along `z` with the field
/// along `z` that is 20, and those bounds alone (about `82 * 5e-5 * 20` a side) pass the
/// width asked; the field along the box's short side (the pin's choice for a set long along
/// `z`) reads 0.5. Here the strips are integrated (row PF2032) and only the corners' caps
/// read the reach: both lays reach 2e-2 and hold `40 + 40 * 5e-5`.
#[test]
fn a_long_gapped_box_is_read_across_its_length() {
    const D: f64 = 5e-5;
    let long = |cols: [[f64; 3]; 3], moved: usize| {
        let draft = || mapped_draft(Kind::Block, 1, cols, [0.0; 3]);
        let found = finish(draft());
        let id = found
            .faces()
            .find(|f| {
                f.bounding_box()
                    .is_some_and(|b| [b.x_min(), b.y_min()][moved] > 0.5)
            })
            .unwrap()
            .id();
        let mut d = draft();
        let rec = d.face_mut(id).unwrap();
        let Surface::Plane(p) = rec.surface.clone() else {
            panic!("a box face is a plane");
        };
        let mut by = [0.0; 3];
        by[moved] = D;
        let shift = Affine::from_axes(
            v3(EYE[0]),
            v3(EYE[1]),
            v3(EYE[2]),
            Point3::new(by[0], by[1], by[2]),
        );
        rec.surface = Surface::Plane(p.transformed(&shift).unwrap().0);
        finish(d)
    };
    let along_z = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 40.0]];
    let along_x = [[40.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for (what, b) in [("along z", long(along_z, 0)), ("along x", long(along_x, 1))] {
        let e = enclose(&b, 2e-2);
        assert!(
            e.holds(40.0 + 40.0 * D) && e.settle == Settle::Reached && e.width() <= 2e-2,
            "{what}: {e:?}"
        );
        assert_outward(&b, what);
    }
}

/// A sheet's shell has no face counted once: its sign is exactly zero.
#[test]
fn a_sheet_shell_is_zero() {
    let b = finish(mapped_draft(Kind::QuadSheet, 1, EYE, [0.0; 3]));
    let (mut budget, stop) = run();
    for s in b.shells() {
        assert_eq!(
            volume_sign(&b, s.id(), &mut Scratch::new(), &mut budget, &stop),
            Ok(Sign::Zero)
        );
    }
}

/// A block with a void: the outer shell is told from the lining in either order. A single shell
/// is the outer one unread, a lining too. Shells the signs do not tell apart have none: no
/// shell, linings alone, a second positive one, or a sheet's, whose sign is zero.
#[test]
fn the_outer_shell_is_the_only_positive_one() {
    let b = finish(mapped_draft(Kind::Cavity, 1, EYE, [0.0; 3]));
    let solid = b.regions().find(|r| r.is_solid()).unwrap();
    let shells: Vec<_> = solid.shells().collect();
    assert_eq!(shells.len(), 2);
    let stop = Stop::new();
    let sign = |s: ShellId| {
        let mut budget = Budget::unlimited();
        let sign = volume_sign(&b, s, &mut Scratch::new(), &mut budget, &stop).unwrap();
        (sign, budget.used())
    };
    let is = |want: Sign| shells.iter().copied().find(|s| sign(s.id()).0 == want);
    let (o, l) = (is(Sign::Positive).unwrap(), is(Sign::Negative).unwrap());
    let (whole, hollow) = (sign(o.id()).1, sign(l.id()).1);
    assert!(whole > 0 && hollow > 0);
    let flat = finish(mapped_draft(Kind::QuadSheet, 1, EYE, [0.0; 3]));
    let s = flat.shells().next().unwrap();
    // What is given, the outer shell and the voids found, and what reading the signs costs: none
    // is read after the one that shows there is no answer.
    for (body, given, want, cost) in [
        (&b, vec![o, l], Some((o, vec![l])), whole + hollow),
        (&b, vec![l, o], Some((o, vec![l])), whole + hollow),
        (&b, vec![l, o, l], Some((o, vec![l, l])), whole + 2 * hollow),
        (&b, vec![o], Some((o, vec![])), 0),
        (&b, vec![l], Some((l, vec![])), 0),
        (&b, vec![], None, 0),
        (&b, vec![l, l], None, 2 * hollow),
        (&b, vec![o, o, l], None, 2 * whole),
        (&flat, vec![s], Some((s, vec![])), 0),
        (&flat, vec![s, s], None, 0),
    ] {
        let mut budget = Budget::unlimited();
        let got = outer_shell(body, &given, &mut budget, &stop).unwrap();
        let ids = |s: &[scx_brep::Shell<'_>]| s.iter().map(|s| s.id()).collect::<Vec<_>>();
        let what = ids(&given);
        assert_eq!(
            got.map(|(outer, voids)| (outer.id(), ids(&voids))),
            want.map(|(outer, voids)| (outer.id(), ids(&voids))),
            "{what:?}"
        );
        assert_eq!(budget.used(), cost, "{what:?}");
    }
    // A sign that is not decided is an error, not a missing answer.
    let set = Stop::new();
    set.set();
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        outer_shell(&b, &shells, &mut budget, stop).unwrap_err()
    };
    assert_eq!(ask(0, &stop), MassError::Exhausted { limit: 0 });
    assert_eq!(ask(whole + hollow, &set), MassError::Cancelled);
}

/// The pin's `a_budget_of_zero_refines_nothing` and `a_spent_budget_leaves_the_sign_undecided`:
/// a budget that cannot pay is exhausted, never a sign; a set stop flag cancels. (On a
/// torus: a sphere's faces are now taken whole by the closed form, research 87 QK2, and
/// need no cells to pay for.)
#[test]
fn the_budget_and_the_stop_flag_end_it() {
    let b = finish(mapped_draft(Kind::Torus, 2, EYE, [0.0; 3]));
    let shell = b
        .regions()
        .find(|r| r.is_solid())
        .unwrap()
        .shells()
        .next()
        .unwrap()
        .id();
    for limit in [0, 10] {
        let mut budget = Budget::new(limit);
        let e = volume_sign(&b, shell, &mut Scratch::new(), &mut budget, &Stop::new());
        assert_eq!(e, Err(MassError::Exhausted { limit }), "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    let e = enclose_volume(&b, 1e-6, &mut Budget::unlimited(), &stop);
    assert_eq!(e, Err(MassError::Cancelled));
}

/// The pin's `spending_never_widens`: asking past the floor costs cells but never widens
/// the enclosure, and both hold 120.
#[test]
fn spending_never_widens() {
    let b = finish(box_draft());
    let coarse = enclose(&b, 1e-9);
    let fine = enclose(&b, f64::MIN_POSITIVE);
    assert!(
        coarse.holds(120.0) && fine.holds(120.0),
        "{coarse:?} {fine:?}"
    );
    assert!(fine.width() <= coarse.width(), "{coarse:?} {fine:?}");
    assert!(fine.cells >= coarse.cells);
    assert_ne!(fine.settle, Settle::Reached, "{fine:?}");
}

/// The pin's `width_below_the_floor`: a sphere of radius 2 asked ever narrower: the widths
/// fall, each is reached exactly when it is at most the width asked, and the last is
/// within 1e-9.
///
/// One test per width, so the runner checks them in parallel (the narrowest alone takes
/// about a minute, a call that runs to the cell cap, the others a few seconds). Each
/// asks the next wider width again for the one it must not exceed, as the loop's
/// `last` carried it; it returns the width it reached.
fn width_falls(width: f64, wider: Option<f64>) -> f64 {
    let b = finish(mapped_draft(Kind::Sphere, 2, scaled(2.0), [0.0; 3]));
    let want = 32.0 * PI / 3.0;
    // The wider width's own call runs beside this one, so it adds no time to the narrowest.
    let (last, e) = std::thread::scope(|s| {
        let last = s.spawn(|| wider.map_or(f64::INFINITY, |w| enclose(&b, w).width()));
        let e = enclose(&b, width);
        (last.join().unwrap(), e)
    });
    assert!(e.holds(want), "{width}: {e:?}");
    assert!(e.width() <= last, "{width}: {e:?}");
    assert_eq!(
        e.settle == Settle::Reached,
        e.width() <= width,
        "{width}: {e:?}"
    );
    e.width()
}

#[test]
fn width_falls_to_1e_6() {
    width_falls(1e-6, None);
}

#[test]
fn width_falls_to_1e_8() {
    width_falls(1e-8, Some(1e-6));
}

#[test]
fn widths_fall_to_the_floor() {
    let last = width_falls(1e-11, Some(1e-8));
    assert!(last <= 1e-9, "{last}");
}

/// A width that is not finite and at least zero, and a shell the body does not have, are
/// refused by name.
#[test]
fn bad_requests_are_refused() {
    let b = finish(box_draft());
    let (mut budget, stop) = run();
    for w in [-1.0, f64::NAN, f64::INFINITY] {
        match enclose_volume(&b, w, &mut budget, &stop) {
            Err(MassError::Refused(MassRefusal::BadWidth { .. })) => {}
            other => panic!("{w}: {other:?}"),
        }
    }
    let cavity = finish(mapped_draft(Kind::Cavity, 1, EYE, [0.0; 3]));
    let foreign = cavity.shells().map(|s| s.id()).max().unwrap();
    assert!(b.shells().all(|s| s.id() != foreign));
    let e = enclose_shell(&b, foreign, 1.0, &mut budget, &stop);
    assert_eq!(
        e,
        Err(MassError::Refused(MassRefusal::NoShell { shell: foreign }))
    );
}

/// The sign is read from each shell's side: the box's outer shell is positive from the
/// solid and the outside's shell round it negative, by the same magnitude.
#[test]
fn a_shell_is_counted_from_its_own_side() {
    let b = finish(box_draft());
    let (mut budget, stop) = run();
    let f = b.faces().next().unwrap();
    let (back, front) = (f.shell(FaceSide::Back), f.shell(FaceSide::Front));
    let inner = enclose_shell(&b, back.id(), 1e-9, &mut budget, &stop).unwrap();
    let outer = enclose_shell(&b, front.id(), 1e-9, &mut budget, &stop).unwrap();
    assert!(
        inner.holds(120.0) && outer.holds(-120.0),
        "{inner:?} {outer:?}"
    );
}

/// Research 87 QK2: a sphere face trimmed by one circle about another axis than its poles'
/// is re-charted about the circle's axis and taken whole by the closed form. Its enclosure
/// holds the cap's closed form `pi h^2 (3 r - h) / 3` to the width asked, the cut beside
/// both poles (offset near zero, the slow case) and a thin cap alike. (On a frame turned
/// or tilted, the walk's strip boxes refuse this body, `NoBox`, before the re-chart is
/// reached, with or without it.)
#[test]
fn a_cap_cut_beside_the_poles_holds_its_closed_form() {
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::sphere_cap;
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let r = 4.0;
    for offset in [2e-5 * r, 1.5, r - 2e-3] {
        let d = Document::default();
        let cap = sphere_cap(&frame, Length::from_mm(r), Length::from_mm(offset), &d).unwrap();
        let h = r - offset;
        let want = PI * h * h * (3.0 * r - h) / 3.0;
        let width = 1e-9 * r * r * r;
        let e = enclose(&cap.body, width);
        assert!(e.holds(want), "{offset}: {e:?} want {want}");
        assert!(
            e.width() <= width && e.settle == Settle::Reached,
            "{offset}: {e:?}"
        );
        assert_outward(&cap.body, "cap");
    }
}

/// A whole sphere, its one loop a slit out and back along the seam meridian: re-charted
/// about the meridian's axis, the slit bounds nothing and the face is taken whole.
#[test]
fn a_sphere_slit_along_its_seam_holds_its_closed_form() {
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::sphere;
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for r in [1.0, 4.0] {
        let d = Document::default();
        let ball = sphere(&frame, Length::from_mm(r), &d).unwrap();
        let want = 4.0 * PI * r * r * r / 3.0;
        let width = 1e-9 * r * r * r;
        let e = enclose(&ball.body, width);
        assert!(e.holds(want), "{r}: {e:?} want {want}");
        assert!(
            e.width() <= width && e.settle == Settle::Reached,
            "{r}: {e:?}"
        );
        assert_outward(&ball.body, "ball");
    }
}

/// Removing the seam of a trimmed sphere leaves a point loop at
/// each pole. The cut is still a hole in the whole sphere chart.
#[test]
fn isolated_poles_keep_the_area_and_flux_of_a_cut_sphere() {
    use scx_brep::{LoopRecord, UseGeom};
    use scx_num::{frame::Frame, units::Length, vector2d::Point2};
    use scx_testkit::bodies::made::cut_sphere;
    let doc = Document::default();
    let made = cut_sphere(
        &Frame::WORLD,
        Length::from_mm(5.),
        Length::from_mm(2.25),
        &doc,
    )
    .unwrap();
    let mut draft = made.body.into_draft();
    let face = draft.face_mut(made.faces.sphere).unwrap();
    let outer = face.loops.remove(0);
    let seam = outer.uses[0].edge;
    for (i, v) in [(1, 0.), (3, 1.)] {
        let mut pole = outer.uses[i].clone();
        pole.geom = UseGeom::Point(Point2::new(0., v));
        face.loops.insert(0, LoopRecord::new(vec![pole]));
    }
    draft.remove_edge(seam).unwrap();
    let h = 2.75;
    let want = PI * (4. * 125. - h * h * (15. - h)) / 3.;
    let want_area = PI * (100. - 10. * h + 25. - 2.25 * 2.25);
    let acc = RelAccuracy::new(1e-10).unwrap();
    let b = finish(draft);
    let mut mirrored = b.clone().into_draft();
    mirrored
        .transform(
            &Affine::from_axes(-Vec3::X, Vec3::Y, Vec3::Z, Point3::ORIGIN),
            &doc,
        )
        .unwrap();
    for b in [b, finish(mirrored)] {
        let (mut budget, stop) = run();
        let mut scratch = Scratch::new();
        let v = volume(&b, acc, &mut scratch, &mut budget, &stop).unwrap();
        let a = scx_mass::area(&b, acc, &mut scratch, &mut budget, &stop).unwrap();
        assert!((v.value - want).abs() < 1e-7, "{v:?}");
        assert!((a.value - want_area).abs() < 1e-7, "{a:?}");
        let bound = enclose(&b, 1e-3);
        assert!(bound.holds(want) && bound.width() <= 1e-3, "{bound:?}");
    }
}
