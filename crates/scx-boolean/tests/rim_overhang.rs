// Written for solidcorex. Apache-2.0.
//! A boss whose top circle overhangs a flat face's circular rim by up to the contact
//! tolerance (PF2233; the pin's #18274 test
//! `a_boss_overhanging_a_half_torus_flat_face_by_a_tolerance_at_its_seam_joins`; the frustum
//! case, stress corpus S2170, is in `ops_cases`). The boss's top lies in
//! the face's plane; the face's uv box cuts the top circle where it crosses the rim, a
//! milli-metre either side of the point the circles touch at, and the piece past the cut
//! lies within the coincidence of the rim all the way to that point (`circle_on_arc`). The
//! join is one solid of the two volumes added: the boss touches the rim at one point and no
//! face lies under the overhang. Past the tolerance the circles cross in two points, as
//! before.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, torus};

/// A frame at `o` with `z` up and `x` turned `turn` rad from +X about it.
fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap()
}

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e}"))
        .body
}

/// A boss of radius `r` and height `h` standing up from `base`, its seam where SolidCraft puts
/// a cylinder's (0.6131 rad from +X), as the pin's `rod`.
fn rod(base: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    cylinder(
        &turned(base, 0.6131),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// One solid that keeps the contract and checks clean in full, of `want` within `rel`.
fn one_clean_solid(body: &Brep, want: f64, rel: f64, what: &str) {
    let doc = Document::default();
    scx_check::contract(
        body,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Refused,
    )
    .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full)
        .unwrap_or_else(|e| panic!("{what}: check {e:?}"));
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    let v = volume(body);
    assert!((v - want).abs() <= rel * want, "{what}: {v} vs {want}");
}

/// The torus of radii 1.8 and 0.6 about z, its seam meridian turned `seam` rad from +X, less
/// everything below z = 0: the half torus whose flat face's outer rim is the circle of
/// radius 2.4.
fn half_torus(seam: f64, doc: Document) -> Brep {
    let ring = torus(
        &turned([0.0; 3], seam),
        Length::from_mm(1.8),
        Length::from_mm(0.6),
        &doc,
    )
    .unwrap()
    .body;
    let below = block(
        &turned([-3.4, -3.4, -1.6], 0.0),
        [6.8, 6.8, 1.6].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    op(&ring, &below, BooleanOp::Subtract, doc)
}

/// The pin's #18274: a boss of radius 0.07 and height 0.14 joined under the half torus's flat
/// face, its axis at x = 2.33 + `d`, so its top circle passes the rim (radius 2.4) by `d`.
/// Up to the contact tolerance (1e-5, at it too) the circles touch at one point; past it
/// (1.5e-5, 2e-5) they cross. Either way the join is one solid of the two volumes added,
/// pi^2 1.8 0.6^2 + pi 0.07^2 0.14 (within 1e-8, the pin's bound). Up to the tolerance: the
/// torus, its flat face and the boss's side and bottom, four faces (the pin's count). Past it
/// the boss's top past the rim is a face of its own, the exact sliver (as `boss_over_edge`,
/// PF612), where the pin keeps four.
#[test]
fn a_boss_overhanging_a_half_torus_flat_face_by_a_tolerance_joins() {
    let doc = Document::default();
    let half = half_torus(0.0, doc);
    let want = PI * PI * 1.8 * 0.36 + PI * 0.07 * 0.07 * 0.14;
    for d in [1e-7, 1e-6, 3e-6, 5e-6, 7e-6, 9e-6, 1e-5, 1.5e-5, 2e-5] {
        let boss = rod([2.33 + d, 0.0, -0.14], 0.07, 0.14, doc);
        let joined = op(&half, &boss, BooleanOp::Union, doc);
        // At 1.5e-5 the rim's seam vertex (+X) lies inside the overhang and splits the rim
        // arc the sliver's boss arc runs along, 1.5e-5 from it: above the resolution, so two
        // edges and a face of the result (Brett's 12-10 sub-resolution ruling, clause (e)),
        // which the full check reads at the wider reach, 1e-5 (PF2816; at the reaches
        // summed, 2e-5, it found the arc along the chain, PF2767).
        one_clean_solid(&joined, want, 1e-8, &format!("d {d:e}"));
        let faces = if d <= 1e-5 { 4 } else { 5 };
        assert_eq!(joined.faces().count(), faces, "d {d:e}");
    }
}

/// PF2816 (2): the sliver past the rim is kept wherever the torus's seam lies. With the seam
/// turned off +X (pi, 0.5 rad) the boss's arc no longer runs along a rim split at a seam
/// vertex, and before PF2788 the Boolean collapsed the sliver there (four faces at d 1.2e-5
/// to 1.8e-5, its lens proved within the reaches summed, 2e-5), while at seam 0 it kept it:
/// the body hung on where the torus's parameterisation starts. Above the resolution (1e-5)
/// the sliver is a face of the exact geometry (clause (e)), at every seam.
#[test]
fn a_boss_overhanging_a_half_torus_flat_face_keeps_its_sliver_at_every_seam() {
    let doc = Document::default();
    let want = PI * PI * 1.8 * 0.36 + PI * 0.07 * 0.07 * 0.14;
    for seam in [0.0, 0.5, PI] {
        let half = half_torus(seam, doc);
        for d in [1.2e-5, 1.5e-5, 1.8e-5] {
            let boss = rod([2.33 + d, 0.0, -0.14], 0.07, 0.14, doc);
            let joined = op(&half, &boss, BooleanOp::Union, doc);
            let what = format!("seam {seam} d {d:e}");
            one_clean_solid(&joined, want, 1e-8, &what);
            assert_eq!(joined.faces().count(), 5, "{what}");
        }
    }
}
