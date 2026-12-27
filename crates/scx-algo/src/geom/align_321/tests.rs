// Written for solidcorex. Apache-2.0.
//! Ported from the pin's `scan_frame` and `scan_align` tests (#14353), on the same inputs.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn to_world(f: &Frame, l: Point3) -> Point3 {
    f.to_affine().apply(l)
}

fn near(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() < tol
}

/// `synthetic_rotated_translated_scan_aligns_to_world_and_target_frames`: a scan in a turned
/// and moved frame comes back onto the world frame, its samples onto z = 0 with their
/// distances kept, the off-plane origin projected by its 4.25.
#[test]
fn a_turned_and_moved_scan_aligns_onto_the_world() {
    let z = Vec3::new(1.0, 2.0, 3.0);
    let truth = Frame::new(pt(125.5, -42.25, 88.0), z, Vec3::new(0.0, 1.0, -0.5)).unwrap();
    let samples = [
        to_world(&truth, pt(10.0, 5.0, 0.0)),
        to_world(&truth, pt(30.0, 5.0, 0.0)),
        to_world(&truth, pt(30.0, 20.0, 0.0)),
        to_world(&truth, pt(10.0, 20.0, 0.0)),
    ];
    let from = to_world(&truth, pt(2.0, -4.0, 3.5));
    let to = to_world(&truth, pt(17.0, -4.0, -1.2));
    let origin = to_world(&truth, pt(0.0, 0.0, 4.25));
    let fit = fit_primary(&samples, 1e-6).unwrap();
    assert!(fit.planar && fit.rms < 1e-12 && fit.max < 1e-12);
    let flip = fit.normal.as_vec().dot(truth.z().as_vec()) < 0.0;
    let a = align_321(
        Primary::Points(&samples),
        Secondary::Points { from, to },
        origin,
        [flip, false],
        &Frame::WORLD,
        1e-6,
    )
    .unwrap();
    assert!((a.off_plane - 4.25).abs() < 1e-12);
    assert!(a.origin.distance(truth.origin()) < 1e-11);
    let m = a.motion;
    assert!(m.apply(a.origin).distance(pt(0.0, 0.0, 0.0)) < 1e-11);
    assert!(near(
        m.apply_vec(a.source.z().as_vec()),
        Vec3::new(0.0, 0.0, 1.0),
        1e-12
    ));
    assert!(near(
        m.apply_vec(a.source.x().as_vec()),
        Vec3::new(1.0, 0.0, 0.0),
        1e-12
    ));
    assert!(m.is_rigid(1e-12));
    let moved: Vec<Point3> = samples.iter().map(|&p| m.apply(p)).collect();
    for p in &moved {
        assert!(p.z.abs() < 1e-11, "{p:?}");
    }
    for i in 0..4 {
        for j in i + 1..4 {
            let (d0, d1) = (samples[i].distance(samples[j]), moved[i].distance(moved[j]));
            assert!((d0 - d1).abs() < 1e-11);
        }
    }
    // onto another target too
    let target = Frame::new(
        pt(1.0, 2.0, 3.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = align_321(
        Primary::Points(&samples),
        Secondary::Points { from, to },
        origin,
        [flip, false],
        &target,
        1e-6,
    )
    .unwrap();
    assert!(b.motion.apply(b.origin).distance(target.origin()) < 1e-11);
    assert!(near(
        b.motion.apply_vec(b.source.z().as_vec()),
        target.z().as_vec(),
        1e-12
    ));
}

/// `noisy_samples_report_exact_rms_and_max_abs_residuals_and_not_planar`.
#[test]
fn noisy_samples_report_their_residuals_and_are_not_planar() {
    let samples = [
        pt(-10.0, -10.0, 0.1),
        pt(10.0, -10.0, -0.1),
        pt(10.0, 10.0, 0.1),
        pt(-10.0, 10.0, -0.1),
        pt(0.0, 0.0, -0.5),
        pt(0.0, 0.0, 0.2),
        pt(5.0, -5.0, 0.15),
        pt(-5.0, 5.0, 0.15),
    ];
    let fit = fit_primary(&samples, 1e-3).unwrap();
    assert!(!fit.planar);
    let (mut max, mut sum) = (0.0_f64, 0.0_f64);
    for &p in &samples {
        let d = fit.normal.as_vec().dot(p - fit.origin).abs();
        max = max.max(d);
        sum += d * d;
    }
    assert!((fit.max - max).abs() < 1e-12);
    assert!((fit.rms - (sum / 8.0).sqrt()).abs() < 1e-12);
    assert!(fit.max > 0.4);
}

/// `all_axis_reversals_remain_right_handed_det_plus_one`.
#[test]
fn every_reversal_is_a_right_handed_frame_and_a_rigid_motion() {
    for flip in [[false, false], [false, true], [true, false], [true, true]] {
        let a = align_321(
            Primary::Given {
                origin: pt(1.0, 2.0, 3.0),
                normal: Vec3::new(0.0, 0.0, 1.0),
            },
            Secondary::Direction(Vec3::new(1.0, 0.0, 0.0)),
            pt(1.0, 2.0, 3.0),
            flip,
            &Frame::WORLD,
            1e-6,
        )
        .unwrap();
        let (x, y, z) = (a.source.x(), a.source.y(), a.source.z());
        assert!((x.as_vec().cross(y.as_vec()).dot(z.as_vec()) - 1.0).abs() < 1e-12);
        assert_eq!(z.as_vec().z, if flip[0] { -1.0 } else { 1.0 });
        assert_eq!(x.as_vec().x, if flip[1] { -1.0 } else { 1.0 });
        assert!(a.motion.is_rigid(1e-12));
    }
}

/// Points as far apart as the squares of doubles allow have the plane of the same points made
/// smaller. Farther apart, the fit is refused: it gave an `Ok` with a wrong plane.
#[test]
fn a_plane_fit_is_right_or_refused_at_any_size() {
    let shape = [
        [0.9, -0.3, 0.2],
        [-0.8, 0.7, -0.4],
        [0.1, 0.9, 0.8],
        [-0.6, -0.9, 0.5],
        [0.4, 0.2, -0.9],
    ];
    let at = |size: f64| shape.map(|[x, y, z]| pt(x * size, y * size, z * size));
    let want = fit_primary(&at(1.0), 1e-6).unwrap();
    let (mut refused, mut size) = (0, 1e152);
    for _ in 0..400 {
        size *= 1.02;
        match fit_primary(&at(size), 1e-6) {
            Ok(fit) => {
                assert!((fit.rms / size - want.rms).abs() < 1e-9, "{size}: {fit:?}");
                assert!((fit.max / size - want.max).abs() < 1e-9, "{size}: {fit:?}");
            }
            Err(e) => {
                assert_eq!(e, Align321Error::NotFinite, "{size}");
                refused += 1;
            }
        }
    }
    assert!((1..400).contains(&refused), "{refused}");
}

/// `degenerate_and_hostile_inputs_are_rejected` and
/// `solve_alignment_rejects_degenerate_inputs_with_refused_reason`.
#[test]
fn degenerate_inputs_are_refused_by_name() {
    let o = pt(0.0, 0.0, 0.0);
    assert_eq!(
        fit_primary(&[o, pt(1.0, 0.0, 0.0)], 1e-6),
        Err(Align321Error::TooFewPoints)
    );
    assert_eq!(
        fit_primary(&[pt(1.0, 1.0, 1.0); 4], 1e-6),
        Err(Align321Error::CollinearPoints)
    );
    assert_eq!(
        fit_primary(&[o, pt(5.0, 0.0, 0.0), pt(10.0, 0.0, 0.0)], 1e-6),
        Err(Align321Error::CollinearPoints)
    );
    assert_eq!(
        fit_primary(&[o, pt(1.0, 0.0, 0.0), pt(0.0, f64::NAN, 0.0)], 1e-6),
        Err(Align321Error::NotFinite)
    );
    let flat = Primary::Given {
        origin: o,
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let run = |s: Secondary, tol: f64| align_321(flat, s, o, [false; 2], &Frame::WORLD, tol);
    let p = pt(1.0, 2.0, 3.0);
    assert_eq!(
        run(Secondary::Points { from: p, to: p }, 1e-6).unwrap_err(),
        Align321Error::CoincidentPoints
    );
    assert_eq!(
        run(Secondary::Direction(Vec3::new(0.0, 0.0, 5.0)), 1e-6).unwrap_err(),
        Align321Error::AlongNormal
    );
    assert_eq!(
        run(Secondary::Direction(Vec3::new(0.0, 0.0, 0.0)), 1e-6).unwrap_err(),
        Align321Error::NoDirection
    );
    for tol in [0.0, -1.0, f64::NAN] {
        assert_eq!(
            run(Secondary::Direction(Vec3::new(1.0, 0.0, 0.0)), tol).unwrap_err(),
            Align321Error::Tolerance
        );
    }
}

/// `large_distance_tolerance_does_not_reject_normalized_direction`: a direction is an axis,
/// not a length, so a tolerance of 2 takes `(50, 0, 0)`.
#[test]
fn a_large_tolerance_takes_a_direction() {
    let a = align_321(
        Primary::Given {
            origin: pt(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
        },
        Secondary::Direction(Vec3::new(50.0, 0.0, 0.0)),
        pt(0.0, 0.0, 0.0),
        [false; 2],
        &Frame::WORLD,
        2.0,
    )
    .unwrap();
    assert!(a.motion.is_rigid(1e-12));
}

/// `solve_alignment_fits_plane_projects_origin_and_keeps_det_plus_one`.
#[test]
fn a_fitted_plane_projects_the_origin() {
    let pts = [
        pt(10.0, 20.0, 5.0),
        pt(30.0, 20.0, 5.0),
        pt(30.0, 40.0, 5.0),
        pt(10.0, 40.0, 5.0),
    ];
    let a = align_321(
        Primary::Points(&pts),
        Secondary::Points {
            from: pt(10.0, 20.0, 8.0),
            to: pt(10.0, 35.0, 3.0),
        },
        pt(10.0, 20.0, 9.0),
        [false; 2],
        &Frame::WORLD,
        DEFAULT_TOL,
    )
    .unwrap();
    assert!(a.plane.planar && a.plane.rms < 1e-12 && a.plane.max < 1e-12);
    assert!((a.off_plane - 4.0).abs() < 1e-12);
    assert!(a.motion.is_rigid(1e-12));
}

/// `composes_existing_cloud_placement_correctly`: the motion after a cloud's own placement
/// is their product.
#[test]
fn the_motion_composes_with_a_placement() {
    let existing = Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        pt(10.0, 20.0, 30.0),
    );
    let local = pt(5.0, 0.0, 0.0);
    let world = existing.apply(local);
    let a = align_321(
        Primary::Given {
            origin: world,
            normal: Vec3::new(0.0, 0.0, 1.0),
        },
        Secondary::Direction(Vec3::new(0.0, 1.0, 0.0)),
        world,
        [false; 2],
        &Frame::WORLD,
        1e-6,
    )
    .unwrap();
    let composed = a.motion * existing;
    assert!(composed.apply(local).distance(pt(0.0, 0.0, 0.0)) < 1e-12);
}
