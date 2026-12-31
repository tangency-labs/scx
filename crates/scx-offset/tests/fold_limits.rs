// Written for solidcorex. Apache-2.0.
//! Walls at the least radius of curvature of a face (issue #704). A face whose radius is 8 at one place is
//! moved by a little less than 8, by 8 and by a little more, alone and as the floor of a shell. A shell of a
//! loft through five circles is asked for on both sides of the wall at which its side folds. What folds is
//! refused as a fold, with the wall it folds at; work that runs out is told as that and not as a fold.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::loft::{Loft, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{
    Join, OffsetError, OffsetFacesError, OffsetSurfaceError, Part, Thicken, WallLimit,
    offset_surface, shell, thicken,
};
use scx_planar::Segment;
use scx_surface::Surface;

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run<R>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn by(proofs: Proofs) -> Settings {
    Settings::new().with_proofs(proofs)
}

/// `b` passes the full check and has the volume `want` to within `off`.
fn is(b: &Brep, want: f64, off: f64, name: &str) {
    let checked = run(&Settings::new(), |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    });
    let checked = checked.unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - want).abs() < off, "{name}: {v} not {want}");
}

/// `y = x^2 / 16 - x^4 / 8192` for `x` from `-half` to `half`, along z over `z`: its normal is to +y and its
/// curvature is the largest at x = 0, 1 / 8 towards +y.
fn quartic(half: f64, z: [f64; 2]) -> NurbsSurface<3> {
    // the control points are the values of the polynomial's blossom at the ends
    let at = |n: usize| {
        let ends: Vec<f64> = (0..4).map(|i| if i < n { half } else { -half }).collect();
        let sum = ends.iter().sum::<f64>();
        // the sum of the six products of two of them
        let two = (sum * sum - ends.iter().map(|e| e * e).sum::<f64>()) / 2.;
        let four: f64 = ends.iter().product();
        [sum / 4., two / 6. / 16. - four / 8192.]
    };
    let points = z.iter().flat_map(|&z| {
        (0..5).map(move |n| {
            let [x, y] = at(n);
            [x, y, z]
        })
    });
    let knots = |n: usize| KnotVector::new(n, [vec![0.; n + 1], vec![1.; n + 1]].concat()).unwrap();
    let net = Net::new(2, 5, points.collect()).unwrap();
    NurbsSurface::new(knots(1), knots(4), net, None).unwrap()
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    run(&Settings::new(), |cx| scx_make::nurbs_sheet(s, None, cx))
        .unwrap()
        .body
}

/// The face alone. The offset's x runs along the curve by `1 - d k`, k the curvature: 1 / 64 at x = 0 for
/// d = 7.875, 0 for 8 and -1 / 64 for 8.125.
#[test]
fn a_quartic_face_is_offset_up_to_its_radius_of_curvature() {
    let net = quartic(12., [0., 10.]);
    let over = net.domain();
    let face = Surface::Nurbs(Arc::new(net));
    let offset = |d: f64| {
        let budget = &mut Budget::unlimited();
        offset_surface(&face, mm(d), Some(over), 1e-7, budget, &Stop::new())
    };
    let made = offset(7.875).unwrap();
    for i in 0..=48 {
        let uv = Point2::new(0.3, f64::from(i) / 48.);
        let x = 24. * uv.y - 12.;
        let slope = x / 8. - x * x * x / 2048.;
        let long = (1. + slope * slope).sqrt();
        let want = Point3::new(
            x - 7.875 * slope / long,
            x * x / 16. - x * x * x * x / 8192. + 7.875 / long,
            3.,
        );
        let off = made.surface.point(uv).distance(want);
        assert!(off < 1e-6, "{x}: {off}");
    }
    for d in [8., 8.125] {
        let Err(OffsetSurfaceError::Collapses { part, .. }) = offset(d) else {
            panic!("{d}: not refused as a collapse");
        };
        let Part::Fold { at } = part else {
            panic!("{d}: {part:?}");
        };
        assert!((at.y - 0.5).abs() < 1e-6, "{d}: {at:?}");
    }
}

/// The face thickened towards +y. The curve is 27.747934359450355 long and turns by 1.1615127071353408, both
/// integrated beforehand: `10 (d L - d^2 T / 2)`.
#[test]
fn a_quartic_face_thickens_up_to_its_radius_of_curvature() {
    let (long, turn) = (27.747_934_359_450_355, 1.161_512_707_135_340_8);
    let face = sheet(quartic(12., [0., 10.]));
    for proofs in BOTH {
        for d in [2., 7.875] {
            let made = run(&by(proofs), |cx| {
                thicken(&face, Thicken::Out(mm(d)), Join::Extend, cx)
            });
            let want = 10. * (d * long - d * d * turn / 2.);
            is(&made.unwrap().body, want, 1e-3, &format!("{d} {proofs:?}"));
        }
        for d in [8., 8.125] {
            let made = run(&by(proofs), |cx| {
                thicken(&face, Thicken::Out(mm(d)), Join::Extend, cx)
            });
            let e = made.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Refused, "{d} {proofs:?}: {e:?}");
            let folds = matches!(
                &e,
                OffsetError::Faces(OffsetFacesError::Face {
                    cause: OffsetSurfaceError::Collapses {
                        part: Part::Fold { .. },
                        ..
                    },
                    ..
                })
            );
            assert!(folds, "{d} {proofs:?}: {e:?}");
        }
    }
}

/// A block 24 by 40 whose floor is the quartic face and whose top, open, is at y = 30.
fn trough() -> (Brep, FaceId) {
    let settings = Settings::new();
    let below = run(&settings, |cx| {
        let face = sheet(quartic(14., [-1., 41.]));
        thicken(&face, Thicken::In(mm(6.)), Join::Extend, cx)
    });
    let at = Frame::new(Point3::new(-12., -0.5, 0.), Vec3::Z, Vec3::X).unwrap();
    let block = run(&settings, |cx| {
        scx_make::block(&at, [mm(24.), mm(30.5), mm(40.)], cx)
    });
    let made = run(&settings, |cx| {
        let (block, below) = (block.unwrap().body, below.unwrap().body);
        boolean(&block, &below, BooleanOp::Subtract, cx)
    });
    let b = made.unwrap().body;
    let on_top = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(o, n)| (o.y - 30.).abs() < 1e-9 && n.y > 0.5)
    };
    let top = b.faces().find(on_top).unwrap().id();
    (b, top)
}

/// The volumes of the trough's shells, integrated beforehand: the block's 26406 less the room over the offset
/// floor, from wall to wall, `(40 - 2 d) ∫ (30 - Y) dX`.
#[test]
fn a_shell_over_a_quartic_floor_builds_up_to_its_radius_of_curvature() {
    let (b, top) = trough();
    is(&b, 26406., 1e-6, "the block");
    for proofs in BOTH {
        for (d, want) in [(2., 7_788.482_036_319), (7.875, 22_204.306_720_978)] {
            let made = run(&by(proofs), |cx| {
                shell(&b, &[top], mm(-d), Join::Extend, cx)
            });
            is(&made.unwrap().body, want, 1e-3, &format!("{d} {proofs:?}"));
        }
    }
}

/// From the radius on, the wall is refused as a fold of the floor, at the wall 8. With little to spend the
/// wall that builds is refused for that, and is not called a fold.
#[test]
fn a_wall_past_the_radius_is_a_fold_and_a_spent_budget_is_not() {
    let (b, top) = trough();
    for proofs in BOTH {
        for d in [8., 8.125] {
            let made = run(&by(proofs), |cx| {
                shell(&b, &[top], mm(-d), Join::Extend, cx)
            });
            let e = made.unwrap_err();
            folds_at(&e, 8., &format!("{d} {proofs:?}"));
        }
        for limit in [0, 100, 1000] {
            let settings = by(proofs).with_budget(limit);
            let made = run(&settings, |cx| {
                shell(&b, &[top], mm(-7.875), Join::Extend, cx)
            });
            let e = made.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} {proofs:?}: {e:?}");
        }
    }
}

/// `e` says that a face folds at the wall `room`.
fn folds_at(e: &OffsetError, room: f64, name: &str) {
    let OffsetError::WallTooThin {
        face: Some(_),
        room: at,
        limit: WallLimit::Fold,
        ..
    } = e
    else {
        panic!("{name}: {e:?}");
    };
    assert!((at.mm() - room).abs() < 1e-9, "{name}: {}", at.mm());
}

/// The shell inwards of a loft through circles of 10, 20, 10, 20 and 10 at z = -10, 0, 10, 20 and 30, open at
/// the top. Its outline is the cubic spline `r = 10 + 160 v - 640 v^2 + 640 v^3 - 1280 max(v - 1/2, 0)^3`,
/// `z = 40 v - 10`, whose least radius of curvature towards the axis is 2.4464278057, at z = -3.6185 and its
/// mirror. Up to there the refusal is of the side's continuation past the open end, from there on of the fold.
#[test]
fn a_loft_through_five_circles_folds_at_its_least_radius() {
    let sections: Vec<Section> = [(-10., 10.), (0., 20.), (10., 10.), (20., 20.), (30., 10.)]
        .iter()
        .map(|&(z, r)| {
            let at = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
            let round = Segment::circle(Point2::new(0., 0.), r, Sense::Forward);
            Section::new(at, vec![round])
        })
        .collect();
    let made = run(&Settings::new(), |cx| loft(&sections, &Loft::new(), cx));
    let b = made.unwrap().body;
    // `40 pi ∫ r^2 dv`
    is(&b, 36_981.033_522_257, 1e-6, "the loft");
    let on_top = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(o, n)| (o.z - 30.).abs() < 1e-9 && n.z > 0.5)
    };
    let top = b.faces().find(on_top).unwrap().id();
    for proofs in BOTH {
        let shelled = |d: f64| {
            let made = run(&by(proofs), |cx| {
                shell(&b, &[top], mm(-d), Join::Extend, cx)
            });
            made.map(|_| ()).unwrap_err()
        };
        let e = shelled(2.4);
        assert!(
            matches!(&e, OffsetError::ContinuationUndefined { wall, .. } if *wall == mm(2.4)),
            "{proofs:?}: {e:?}"
        );
        for d in [2.4465, 2.5] {
            folds_at(&shelled(d), 2.446_427_805_65, &format!("{d} {proofs:?}"));
        }
    }
}
