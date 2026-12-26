// Written for solidcorex. Apache-2.0.
//! Two NURBS patches that are one surface over a region their own sides bound (row PF694), the
//! near misses that must not be read so, and what they have in common elsewhere. Each case is
//! asked in both orders, in place and turned.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::march::Rule;
use super::super::region::Region;
use super::super::rims::{Cut, is_within, on_stretch, parallel_limit, rims};
use super::super::same_place::{self, Proof, Within};
use super::super::{
    Branch, SharedRegion, SideReach, Traced, intersect_crossing_under, intersect_sampled,
};
use super::{acc, frame, mm};
use crate::SsiError;

const TOL: f64 = 1e-6;

type Patch = (Surface, Extent2d);

/// What is asked in both orders, in place and turned.
fn each(
    make: impl Fn(&Frame) -> [Patch; 2],
    check: impl Fn([&Patch; 2], &dyn Fn(Point3) -> [f64; 3], Result<(Traced, Option<Owed>), SsiError>),
) {
    for f in [
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        frame([7.0, -3.0, 11.0], [1.0, 2.0, 3.0], [2.0, -1.0, 0.3]),
    ] {
        let [a, b] = make(&f);
        let local = |p: Point3| {
            let d: Vec3 = p - f.origin();
            [f.x(), f.y(), f.z()].map(|x| d.dot(x.as_vec()))
        };
        for pair in [[&a, &b], [&b, &a]] {
            let [p, q] = pair;
            let got = intersect_sampled(
                &p.0,
                &p.1,
                &q.0,
                &q.1,
                acc(),
                Resolution::new(mm(TOL)).unwrap(),
                mm(1e-3),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            check(pair, &local, got);
        }
    }
}

/// The patch `(section(u), y)` of the section's B-spline of degree `d` over `0..` (simple inner
/// knots a unit apart, control points in the frame's `x` and `z`), and its own bend along `y`;
/// `x` grows by `lean` times `y`.
fn askew(
    f: &Frame,
    d: usize,
    section: &[[f64; 2]],
    y: [f64; 2],
    rise: [f64; 4],
    lean: f64,
) -> Patch {
    let spans = section.len() - d;
    let mut ku = vec![0.0; d];
    ku.extend((0..=spans).map(|i| i as f64));
    ku.extend(vec![spans as f64; d]);
    let mut points = Vec::new();
    for [x, z] in section {
        for (j, r) in rise.iter().enumerate() {
            let at = y[0] + (y[1] - y[0]) * j as f64 / 3.0;
            let p = f.origin() + *f.x() * (x + lean * at) + *f.y() * at + *f.z() * (z + r);
            points.push([p.x, p.y, p.z]);
        }
    }
    let kv = KnotVector::new(3, [[y[0]; 4], [y[1]; 4]].concat()).unwrap();
    let n = NurbsSurface::new(
        KnotVector::new(d, ku).unwrap(),
        kv,
        Net::new(section.len(), 4, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, y[0], spans as f64, y[1]).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

fn extruded(f: &Frame, d: usize, section: &[[f64; 2]], y: [f64; 2], rise: [f64; 4]) -> Patch {
    askew(f, d, section, y, rise, 0.0)
}

/// The arch `z = x^2 / 8` over `x` and `y`, risen by the cubic in `y` of the given values.
fn arch(f: &Frame, [a, b]: [f64; 2], y: [f64; 2], rise: [f64; 4]) -> Patch {
    let section = [
        [a, a * a / 8.0],
        [0.5 * (a + b), a * b / 8.0],
        [b, b * b / 8.0],
    ];
    extruded(f, 2, &section, y, rise)
}

/// The points given with a region.
fn beside(t: &Traced) -> &[[Point2; 2]] {
    match &t.coincident[..] {
        [SharedRegion::InBothFaces(at)] => at,
        c => panic!("{c:?}"),
    }
}

/// Overlapping corners, one inside the other, and one that reaches across: one region, no
/// curve, and a point of both patches on each side that bounds it.
#[test]
fn patches_of_one_surface_share_a_region() {
    for (x, y, sides) in [
        ([-2.0, 6.0], [-1.0, 7.0], 4),
        ([-2.0, 2.0], [-1.0, 3.0], 4),
        ([-2.0, 2.0], [-6.0, 7.0], 4),
    ] {
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 5.0], [0.0; 4]),
                    arch(f, x, y, [0.0; 4]),
                ]
            },
            |[a, b], local, got| {
                let (t, owed) = got.unwrap();
                assert_eq!(owed, Some(Owed::CoincidentPatches));
                assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
                let at = beside(&t);
                assert_eq!(at.len(), sides);
                for [p, q] in at {
                    let (p, q) = (a.0.point(*p), b.0.point(*q));
                    assert!((p - q).length() < TOL);
                    let p = local(p);
                    assert!((p[2] - p[0] * p[0] / 8.0).abs() < 1e-9);
                }
            },
        );
    }
}

/// Patches that share a region and cross elsewhere: a floor, and a sheet that lies on it, turns
/// up and over, and comes down through it again beside the region. Its lines are askew to the
/// floor's: a side along one of the other patch's parameter lines is not always decided.
#[test]
fn a_crossing_away_from_a_shared_region_is_found() {
    let hook = [
        [2.0, 0.0],
        [3.0, 0.0],
        [4.0, 0.0],
        [5.0, 0.0],
        [6.0, 0.0],
        [8.0, 1.0],
        [8.0, 4.0],
        [4.0, 6.0],
        [1.0, 3.0],
        [1.0, -2.0],
    ];
    each(
        |f| {
            [
                extruded(f, 1, &[[0.0, 0.0], [4.0, 0.0]], [0.0, 4.0], [0.0; 4]),
                askew(f, 3, &hook, [1.0, 6.0], [0.0; 4], 0.2),
            ]
        },
        |_, local, got| {
            let (t, owed) = got.unwrap();
            assert_eq!(owed, Some(Owed::CoincidentPatches));
            assert!(!beside(&t).is_empty());
            let [b] = &t.branches[..] else {
                panic!("{:?}", t.branches);
            };
            let (lo, hi) = b.curve.knot_vector().ends();
            let mut y = [lo, 0.5 * (lo + hi), hi].map(|s| {
                let p = b.curve.point(s, scx_nurbs::Approach::Below).unwrap();
                let p = local(Point3::new(p[0], p[1], p[2]));
                assert!(p[2].abs() < TOL && p[0] > 0.5 && p[0] < 2.5, "{p:?}");
                p[1]
            });
            y.sort_by(f64::total_cmp);
            assert!(
                (y[0] - 1.0).abs() < TOL && (y[2] - 4.0).abs() < TOL,
                "{y:?}"
            );
        },
    );
}

/// Patches that touch along a stretch with equal normals, and part from it by a curvature the
/// stretch's kind does not tell (under 1e-4) or tells.
#[test]
fn patches_of_other_curvature_share_nothing() {
    for bend in [5e-5, 1e-2] {
        // `bend y^2 / 2` over `[0, 4]`.
        let top = 8.0 * bend;
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 5.0], [0.0; 4]),
                    arch(f, [-2.0, 2.0], [0.0, 4.0], [0.0, 0.0, top / 3.0, top]),
                ]
            },
            |_, _, got| {
                if let Ok((t, _)) = got {
                    assert!(t.coincident.is_empty(), "{bend} {t:?}");
                    assert!(!t.branches.is_empty(), "{bend}");
                }
            },
        );
    }
}

/// Patches alike to the second order where they are asked, whose distance grows past the
/// tolerance away from there.
#[test]
fn patches_that_part_away_from_the_stretch_share_nothing() {
    for off in [1.1 * TOL, 1e-4] {
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 5.0], [0.0; 4]),
                    arch(f, [-2.0, 2.0], [0.0, 4.0], [0.0, 0.0, 0.0, off]),
                ]
            },
            |_, _, got| {
                if let Ok((t, _)) = got {
                    assert!(t.coincident.is_empty(), "{off:e} {t:?}");
                }
            },
        );
    }
}

/// Patches of one surface that only continue each other, across a whole side and part of one: a
/// curve or a refusal.
#[test]
fn patches_that_continue_each_other_share_nothing() {
    for x in [[-4.0, 4.0], [-2.0, 6.0], [-2.0, 2.0]] {
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 0.0], [0.0; 4]),
                    arch(f, x, [0.0, 4.0], [0.0; 4]),
                ]
            },
            |_, _, got| {
                if let Ok((t, _)) = got {
                    assert!(t.coincident.is_empty(), "{t:?}");
                    assert_eq!(t.branches.len(), 1, "{x:?}");
                }
            },
        );
    }
}

/// The wall `(a cos t, b sin t, z)` over `z` in `0..height`: the rational quadratic of the
/// ellipse in four quarter spans from `(a, 0)`, counter-clockwise or the other way round, risen
/// along the frame's `z`, as an extrusion of a sketched ellipse records it.
fn elliptic_wall(f: &Frame, [a, b]: [f64; 2], height: f64, counter: bool) -> Patch {
    let s = if counter { 1.0 } else { -1.0 };
    let section = [
        [a, 0.0],
        [a, s * b],
        [0.0, s * b],
        [-a, s * b],
        [-a, 0.0],
        [-a, -s * b],
        [0.0, -s * b],
        [a, -s * b],
        [a, 0.0],
    ];
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (i, [x, y]) in section.iter().enumerate() {
        for z in [0.0, height] {
            let p = f.origin() + *f.x() * *x + *f.y() * *y + *f.z() * z;
            points.push([p.x, p.y, p.z]);
            weights.push(if i % 2 == 1 { w } else { 1.0 });
        }
    }
    let ku = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let n = NurbsSurface::new(
        KnotVector::new(2, ku).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, height, height]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 4.0, height).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// A plate's elliptic wall and the inner wall of a ring round it, twice as tall, on the same
/// ellipse traced the other way (SolidCraft #6848, PF1471): one region, which the bottom and
/// top rims bound. Each patch closes on itself, so a side's pcurve on the other may run a whole
/// turn off its extent, and the lattice walk's steps go a quarter span round the bend, where
/// Newton's matrix for the foot is not positive definite.
#[test]
fn walls_of_one_ellipse_traced_both_ways_share_a_region() {
    each(
        |f| {
            [
                elliptic_wall(f, [28.4, 15.2], 1.6, true),
                elliptic_wall(f, [28.4, 15.2], 3.2, false),
            ]
        },
        |[a, b], _, got| {
            let (t, owed) = got.unwrap();
            assert_eq!(owed, Some(Owed::CoincidentPatches));
            let at = beside(&t);
            assert!(!at.is_empty());
            for [p, q] in at {
                assert!((a.0.point(*p) - b.0.point(*q)).length() < TOL);
            }
        },
    );
}

/// A patch cut from a degree-7 sheet near its end, its net rounded by the cut (row PF4718,
/// a notch a hair from a folded sheet's seam): one region, not the fitted form's empty answer,
/// in both orders.
#[test]
fn a_patch_cut_from_a_sheet_shares_a_region_with_it() {
    let section: [[f64; 2]; 8] = [
        [0.0, 0.0],
        [1.5, 0.8],
        [3.0, -0.6],
        [4.5, 1.1],
        [6.0, -0.4],
        [7.5, 0.9],
        [9.0, -0.2],
        [10.0, 0.5],
    ];
    let mut points = Vec::new();
    for [x, z] in section {
        for j in 0..4 {
            points.push([x, 5.0 * f64::from(j) / 3.0, z]);
        }
    }
    let sheet = NurbsSurface::new(
        KnotVector::new(7, [[0.0; 8], [1.0; 8]].concat()).unwrap(),
        KnotVector::new(3, [[0.0; 4], [5.0; 4]].concat()).unwrap(),
        Net::new(8, 4, points).unwrap(),
        None,
    )
    .unwrap();
    let ae = Extent2d::from_bounds(0.0, 0.0, 1.0, 5.0).unwrap();
    let be = Extent2d::from_bounds(0.99, 0.5, 0.999_999_76, 4.5).unwrap();
    let cut = sheet.restrict(&be).unwrap();
    let (a, b) = (
        Surface::Nurbs(Arc::new(sheet)),
        Surface::Nurbs(Arc::new(cut)),
    );
    for [(p, pe), (q, qe)] in [[(&a, &ae), (&b, &be)], [(&b, &be), (&a, &ae)]] {
        let (t, owed) = intersect_sampled(
            p,
            pe,
            q,
            qe,
            [Accuracy::new(mm(TOL)).unwrap(); 2],
            Resolution::new(mm(TOL)).unwrap(),
            mm(1e-3),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(owed, Some(Owed::CoincidentPatches));
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        assert_eq!(t.coincident.len(), 1, "{t:?}");
    }
}

/// The degree-7 sheet of [`a_patch_cut_from_a_sheet_shares_a_region_with_it`] over `0..1` by
/// `0..5`, and its piece over `0.99..0.999_999_76` by `0.5..4.5` refitted ([`refitted`]).
fn sheet_and_refit(nudge: impl Fn(usize, usize) -> f64) -> [Patch; 2] {
    let ae = Extent2d::from_bounds(0.0, 0.0, 1.0, 5.0).unwrap();
    let be = Extent2d::from_bounds(0.99, 0.5, 0.999_999_76, 4.5).unwrap();
    refitted(ae, be, nudge)
}

/// That sheet over `ae`, and its piece over `be` refitted: the piece's own net with each inner
/// control point's height moved by `nudge(i, j)` (row PF4990, the notch's wall fitted apart
/// from the folded flap's).
fn refitted(ae: Extent2d, be: Extent2d, nudge: impl Fn(usize, usize) -> f64) -> [Patch; 2] {
    refitted_whole(ae, be, |[i, j], [rows, cols]| {
        let inner = i > 0 && i + 1 < rows && j > 0 && j + 1 < cols;
        if inner { nudge(i, j) } else { 0.0 }
    })
}

/// [`refitted`] with every control point moved, by `nudge([i, j], [rows, cols])`.
fn refitted_whole(
    ae: Extent2d,
    be: Extent2d,
    nudge: impl Fn([usize; 2], [usize; 2]) -> f64,
) -> [Patch; 2] {
    let section: [[f64; 2]; 8] = [
        [0.0, 0.0],
        [1.5, 0.8],
        [3.0, -0.6],
        [4.5, 1.1],
        [6.0, -0.4],
        [7.5, 0.9],
        [9.0, -0.2],
        [10.0, 0.5],
    ];
    let mut points = Vec::new();
    for [x, z] in section {
        for j in 0..4 {
            points.push([x, 5.0 * f64::from(j) / 3.0, z]);
        }
    }
    let sheet = NurbsSurface::new(
        KnotVector::new(7, [[0.0; 8], [1.0; 8]].concat()).unwrap(),
        KnotVector::new(3, [[0.0; 4], [5.0; 4]].concat()).unwrap(),
        Net::new(8, 4, points).unwrap(),
        None,
    )
    .unwrap();
    let cut = sheet.restrict(&be).unwrap();
    let (rows, cols) = (cut.points().nrows(), cut.points().ncols());
    let moved: Vec<[f64; 3]> = cut
        .points()
        .points()
        .iter()
        .enumerate()
        .map(|(k, p)| {
            let dz = nudge([k / cols, k % cols], [rows, cols]);
            [p[0], p[1], p[2] + dz]
        })
        .collect();
    let refit = NurbsSurface::new(
        cut.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        cut.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        Net::new(rows, cols, moved).unwrap(),
        None,
    )
    .unwrap();
    [
        (Surface::Nurbs(Arc::new(sheet)), ae),
        (Surface::Nurbs(Arc::new(refit)), be),
    ]
}

/// The pair asked in both orders.
fn both_orders(pair: &[Patch; 2]) -> [Result<(Traced, Option<Owed>), SsiError>; 2] {
    let [a, b] = pair;
    [[a, b], [b, a]].map(|[p, q]| {
        intersect_sampled(
            &p.0,
            &p.1,
            &q.0,
            &q.1,
            [Accuracy::new(mm(TOL)).unwrap(); 2],
            Resolution::new(mm(TOL)).unwrap(),
            mm(1e-3),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    })
}

/// A refit of a piece of a sheet whose control heights stand `1e-8` off the sheet's, up and
/// down by turns (row PF4990): its normals part from the sheet's by more than the pin's shape
/// test allows at this size, but the certified proof beside the stretch has them one place.
/// One region, in both orders.
#[test]
fn a_refit_a_hair_from_its_sheet_shares_a_region_with_it() {
    let pair = sheet_and_refit(|i, j| if (i + j) % 2 == 0 { 1e-8 } else { -1e-8 });
    for got in both_orders(&pair) {
        let (t, owed) = got.unwrap();
        assert_eq!(owed, Some(Owed::CoincidentPatches));
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        assert_eq!(t.coincident.len(), 1, "{t:?}");
    }
}

/// The record's layout (row PF4990: the notch starts a thousandth outside the sheet): the
/// refit runs `1e-3` past the sheet's side `v = 1`, so three of its sides lie on the sheet and
/// the sheet's side closes the region. Each of the four is proved on its own, one by one: a
/// point on every side, at one place on both patches, in both orders.
#[test]
fn a_refit_past_the_sheets_side_shares_a_region_beside_each_of_its_three_stretches() {
    let ae = Extent2d::from_bounds(0.0, 1.0, 1.0, 5.0).unwrap();
    let be = Extent2d::from_bounds(0.9, 0.999, 0.95, 4.5).unwrap();
    let pair = refitted(ae, be, |i, j| if (i + j) % 2 == 0 { 1e-8 } else { -1e-8 });
    let [sheet, refit] = &pair;
    for (k, got) in both_orders(&pair).into_iter().enumerate() {
        let (t, owed) = got.unwrap();
        assert_eq!(owed, Some(Owed::CoincidentPatches));
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        let mut on = [0; 4];
        for &pair in beside(&t) {
            let [s, r] = if k == 0 { pair } else { [pair[1], pair[0]] };
            assert!((sheet.0.point(s) - refit.0.point(r)).length() < TOL);
            let sides = [
                r.x - be.x_min(),
                r.x - be.x_max(),
                r.y - be.y_max(),
                s.y - ae.y_min(),
            ];
            for (n, d) in on.iter_mut().zip(sides) {
                *n += usize::from(d.abs() < 1e-12);
            }
        }
        assert_eq!(on, [1; 4], "order {k}: {t:?}");
    }
}

/// PF4990: the refit tips `1e-8` over the sheet from one side to the other, all along, so the
/// sheet's own side `v = 1`, which closes the region, passes through it at one point: the
/// film's sign there, not a curve. One region, no curve and no refusal, in both orders and
/// modes, for a piece wide or narrow beside the sheet. (Under `Sample` the sides are met from
/// seeds, which give that point alone and not the side's run along the refit.)
#[test]
fn a_refit_tipped_over_the_sheets_side_shares_a_region_and_no_curve() {
    let ae = Extent2d::from_bounds(0.0, 1.0, 1.0, 5.0).unwrap();
    for width in [0.05, 1e-3] {
        let be = Extent2d::from_bounds(0.9, 0.999, 0.9 + width, 4.5).unwrap();
        #[allow(clippy::cast_precision_loss)]
        let [a, b] = &refitted_whole(ae, be, |[i, _], [rows, _]| {
            1e-8 * (1.0 - 2.1 * i as f64 / (rows - 1) as f64)
        });
        for (k, [p, q]) in [[a, b], [b, a]].into_iter().enumerate() {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = intersect_crossing_under(
                    &p.0,
                    &p.1,
                    &q.0,
                    &q.1,
                    [Accuracy::new(mm(TOL)).unwrap(); 2],
                    [mm(0.0); 2],
                    &[],
                    Resolution::new(mm(TOL)).unwrap(),
                    mm(1e-3),
                    true,
                    proofs,
                    SideReach::Half,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let (t, owed) = got
                    .unwrap_or_else(|e| panic!("{width} {k} {proofs:?}: {e:?}"))
                    .settle_with(|_| {});
                assert_eq!(owed, Some(Owed::CoincidentPatches));
                assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
                assert_eq!(t.coincident.len(), 1, "{t:?}");
            }
        }
    }
}

/// The pair asked in both orders and both modes, with the mode.
fn both_modes(pair: &[Patch; 2]) -> Vec<(Proofs, Result<Traced, SsiError>)> {
    let [a, b] = pair;
    let mut out = Vec::new();
    for [p, q] in [[a, b], [b, a]] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = intersect_crossing_under(
                &p.0,
                &p.1,
                &q.0,
                &q.1,
                [Accuracy::new(mm(TOL)).unwrap(); 2],
                [mm(0.0); 2],
                &[],
                Resolution::new(mm(TOL)).unwrap(),
                mm(1e-3),
                true,
                proofs,
                SideReach::Half,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            out.push((
                proofs,
                got.map(|t| t.settle_with(|_| {}).0).map_err(|e| e.error),
            ));
        }
    }
    out
}

/// PF4990: a flat square, and a net whose first sheet runs `0.75` of the resolution over it,
/// turns back past its side `x = 1` and comes back underneath through its side `x = 0`. Of the
/// two pairs of parameters at that side, the first sheet's is of the shared region and the
/// returning one's, at the same place of the square, is not, in either order.
#[test]
fn a_start_on_a_sheet_that_comes_back_is_not_the_regions() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let h = 0.75 * TOL;
    let a = extruded(&f, 1, &[[0.0, 0.0], [1.0, 0.0]], [0.0, 1.0], [0.0; 4]);
    // The first sheet's control points are even in the parameter: `x = u / 2 - 3 / 4`.
    let section = [
        [-0.75, h],
        [-0.5, h],
        [0.0, h],
        [0.5, h],
        [1.0, h],
        [1.5, h],
        [2.5, -0.3],
        [1.5, -0.75],
        [1.0, -0.5],
        [0.5, -0.25],
        [-0.5 * TOL, 0.25 * TOL],
    ];
    let b = extruded(&f, 2, &section, [-0.5, 1.5], [0.0; 4]);
    // The parameter in the span `lo..lo + 1` where the net is over `x = 0`.
    let over_side = |lo: f64| {
        let x = |u: f64| b.0.point(Point2::new(u, 0.5)).x;
        let (mut lo, mut hi) = (lo, lo + 1.0);
        let rising = x(lo) < x(hi);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if (x(mid) < 0.0) == rising {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let (first, back) = (over_side(1.0), over_side(8.0));
    for u in [first, back] {
        let gap = (b.0.point(Point2::new(u, 0.5)) - Point3::new(0.0, 0.5, 0.0)).length();
        assert!(gap <= TOL, "{u}: {gap}");
    }
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    let budget = &mut Budget::unlimited();
    for swap in [false, true] {
        let turned = |p: [Point2; 2]| if swap { [p[1], p[0]] } else { p };
        let (s, e) = if swap {
            ([&b.0, &a.0], [&b.1, &a.1])
        } else {
            ([&a.0, &b.0], [&a.1, &b.1])
        };
        let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
        let found = found.unwrap().unwrap();
        let region = Region::of(s, e, &found, res, true, budget, &stop);
        let region = region.ok().flatten().unwrap();
        for y in [0.25, 0.5, 0.75] {
            for (u, of_it) in [(first, true), (back, false)] {
                let start = turned([Point2::new(0.0, y), Point2::new(u, y)]);
                let got = region.reaches(start, budget, &stop).ok();
                assert_eq!(got, Some(of_it), "swap {swap}, y {y}, u {u}");
            }
        }
    }
}

/// PF4990: a flat square, a net whose first sheet runs `0.75` of the resolution over it, and
/// whose returning sheet touches the square from below at one point, a quarter of the resolution
/// in from the side `x = 0`. A film along that side is one place with the first sheet: a touch of
/// the first sheet there is the film's, and the returning sheet's, at the same place of the
/// square, is a touch of its own, in either order. The whole answer holds it or is a refusal.
#[test]
fn a_touch_of_a_sheet_that_comes_back_is_not_the_films() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = extruded(&f, 1, &[[0.0, 0.0], [1.0, 0.0]], [0.0, 1.0], [0.0; 4]);
    let (h, x0) = (0.75 * TOL, 0.25 * TOL);
    // The last span, `t` in `[0, 1]`: `z = -(t - 1 + s)^2 / 4`, and `x = x0` at its top.
    let s = 0.75 * TOL;
    let end = (x0 - 0.75 * s * s - s * (1.0 - s)) / ((1.0 - s) * (1.0 - s));
    let z = [
        -0.25 * (1.0 - s) * (1.0 - s),
        0.25 * s * (1.0 - s),
        -0.25 * s * s,
    ];
    let section = [
        [-0.75, h],
        [-0.5, h],
        [0.0, h],
        [0.5, h],
        [1.0, h],
        [1.5, h],
        [2.5, -0.3],
        [1.5, -0.75],
        [1.0, 2.0 * z[0] - z[1]],
        [0.5, z[1]],
        [end, z[2]],
    ];
    let mut films = 0;
    for y0 in [0.5, 0.3] {
        let mut points = Vec::new();
        for (i, [x, z]) in section.into_iter().enumerate() {
            // `(y - y0)^2` over `[-0.5, 1.5]`, taken off the last span.
            let d = y0 - 0.5;
            for (t, square) in [
                (-1.0, 1.0),
                (-1.0 / 3.0, -1.0 / 3.0),
                (1.0 / 3.0, -1.0 / 3.0),
                (1.0, 1.0),
            ] {
                let off = if i >= 8 {
                    square - 2.0 * d * t + d * d
                } else {
                    0.0
                };
                points.push([x, 0.5 + t, z - off]);
            }
        }
        let ku = [vec![0.0; 2], (0..=9).map(f64::from).collect(), vec![9.0; 2]];
        let n = NurbsSurface::new(
            KnotVector::new(2, ku.concat()).unwrap(),
            KnotVector::new(3, [[-0.5; 4], [1.5; 4]].concat()).unwrap(),
            Net::new(section.len(), 4, points).unwrap(),
            None,
        )
        .unwrap();
        let e = Extent2d::from_bounds(0.0, -0.5, 9.0, 1.5).unwrap();
        let b = (Surface::Nurbs(Arc::new(n)), e);
        // The first sheet's `x = u / 2 - 3 / 4` past its first span.
        let (first, back) = (2.0 * x0 + 1.5, 9.0 - s);
        let touch = Point3::new(x0, y0, 0.0);
        for (u, off) in [(first, h), (back, 0.0)] {
            let gap = (b.0.point(Point2::new(u, y0)) - touch).length();
            assert!((gap - off).abs() <= 1e-3 * TOL, "{u}: {gap}");
        }
        let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
        let budget = &mut Budget::unlimited();
        for swap in [false, true] {
            let turned = |p: [Point2; 2]| if swap { [p[1], p[0]] } else { p };
            let (s, e) = if swap {
                ([&b.0, &a.0], [&b.1, &a.1])
            } else {
                ([&a.0, &b.0], [&a.1, &b.1])
            };
            let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
            let found = found.unwrap().unwrap();
            let region = Region::of(s, e, &found, res, true, budget, &stop);
            let Some(region) = region.ok().flatten() else {
                continue;
            };
            let near = on_stretch(touch, region.films(), TOL, budget, &stop).unwrap_or(false);
            films += usize::from(near);
            for (u, of_it) in [(first, near), (back, false)] {
                let at = turned([Point2::new(x0, y0), Point2::new(u, y0)]);
                let got = region.is_on_film(touch, at, TOL, budget, &stop).ok();
                assert_eq!(got, Some(of_it), "swap {swap}, y {y0}, u {u}");
            }
        }
        for (proofs, got) in both_modes(&[a.clone(), b]) {
            match got {
                Ok(t) => assert!(
                    t.touches.iter().any(|x| (x.point - touch).length() <= TOL),
                    "{proofs:?}, y {y0}: {t:?}"
                ),
                Err(SsiError::Unresolved { .. }) => {}
                Err(e) => panic!("{proofs:?}: {e:?}"),
            }
        }
    }
    assert!(films >= 2, "{films}");
}

/// A net over a flat strip, `heights[0]` resolutions over it up to `x = 0`, going to `heights[1]`
/// across `wide` and flat beyond, to `9 wide`. Halfway across, the slope is `15 / 8` of the
/// mean's.
#[allow(clippy::cast_precision_loss)]
fn ramp(wide: f64, [high, low]: [f64; 2]) -> Patch {
    // Three spans of degree 5, `x` even in each: flat, across, flat.
    let mut points = Vec::new();
    for (from, to, z) in [
        (-wide, 0.0, [high; 6]),
        (0.0, wide, [high, high, high, low, low, low]),
        (wide, 9.0 * wide, [low; 6]),
    ] {
        for (i, z) in z
            .into_iter()
            .enumerate()
            .skip(usize::from(!points.is_empty()))
        {
            for y in [-0.5, 1.5] {
                points.push([from + (to - from) * i as f64 / 5.0, y, z * TOL]);
            }
        }
    }
    let ku = [
        vec![-wide; 6],
        vec![0.0; 5],
        vec![wide; 5],
        vec![9.0 * wide; 6],
    ];
    let n = NurbsSurface::new(
        KnotVector::new(5, ku.concat()).unwrap(),
        KnotVector::new(1, vec![-0.5, -0.5, 1.5, 1.5]).unwrap(),
        Net::new(16, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(-wide, -0.5, 9.0 * wide, 1.5).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// PF4990: a flat strip, and a net over its side `x = 0` that goes from `0.75` of the resolution
/// over it to as much under it across `160` resolutions, level with it at both ends and flat
/// beyond. All of it is within the resolution, one place by distance and by the normals' common
/// sense; at the crossing they part by `atan(2.8125 / 160)`, over the limit of parallel normals,
/// though the mean slope is under it. The side is a film of no region, and the answer is the
/// crossing or a refusal. A net that stays at `0.75` is one.
#[test]
fn a_crossing_inside_the_resolution_is_no_film_of_a_region() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let wide = 160.0 * TOL;
    // A step of the lattice is the crossing's own width.
    let a = extruded(
        &f,
        1,
        &[[0.0, 0.0], [8.0 * wide, 0.0]],
        [0.0, 1.0],
        [0.0; 4],
    );
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    let budget = &mut Budget::unlimited();
    let (level, crossing) = (ramp(wide, [0.75, 0.75]), ramp(wide, [0.75, -0.75]));
    // The strip itself: one place, and its angle told from the true one a hundredth either side.
    // (`a`'s parameter along `x` runs from 0 to 1.)
    let strip = Extent2d::from_bounds(0.0, 0.0, 0.125, 1.0).unwrap();
    let steepest = fmath::atan2(2.8125, 160.0);
    assert!(1.5 / 160.0 < parallel_limit() && parallel_limit() < steepest);
    for (turn, held) in [
        (None, true),
        (Some(1.01 * steepest), true),
        (Some(0.99 * steepest), false),
        (Some(parallel_limit()), false),
    ] {
        let got = same_place::paired(
            [&a.0, &crossing.0],
            &strip,
            &crossing.1,
            Point2::new(0.0, 0.0),
            Within { gap: TOL, turn },
            &|p, _| Some(Point2::new(8.0 * wide * p.x, p.y)),
            budget,
            &stop,
        );
        assert_eq!(
            got.ok().map(|m| matches!(m, Proof::Held(_))),
            Some(held),
            "{turn:?}"
        );
    }
    for (b, is_film) in [(&level, true), (&crossing, false)] {
        for [p, q] in [[&a, b], [b, &a]] {
            let (s, e) = ([&p.0, &q.0], [&p.1, &q.1]);
            let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
            let found = found.unwrap().unwrap();
            let region = Region::of(s, e, &found, res, true, budget, &stop);
            let side = Point3::new(0.0, 0.5, 0.0);
            let near = match region {
                Ok(Some(r)) => on_stretch(side, r.films(), TOL, budget, &stop).unwrap_or(true),
                Ok(None) | Err(Cut::Undecided) => false,
                Err(Cut::End(e)) => panic!("{e:?}"),
            };
            assert_eq!(near, is_film);
        }
    }
    for (proofs, got) in both_modes(&[a, crossing]) {
        match got {
            Ok(t) => assert!(!t.branches.is_empty(), "{proofs:?}: {t:?}"),
            Err(SsiError::Unresolved { .. }) => {}
            Err(e) => panic!("{proofs:?}: {e:?}"),
        }
    }
}

/// The flat strip the ramps ([`ramp`]) are over, `8 wide` long: a step of the lattice is `wide`.
fn strip(wide: f64) -> Patch {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ends = [[0.0, 0.0], [8.0 * wide, 0.0]];
    extruded(&f, 1, &ends, [0.0, 1.0], [0.0; 4])
}

/// PF4990: the ramp from `0.75` to `-0.75` crosses the strip at `x = wide / 2`, and the far side
/// `x = 8 wide` bounds a region. The crossing's own point on the side `y = 0` is one place with
/// that region by distance and by sense, but the normals part over the limit on the way, so it is
/// no start of the region's; a point on the flat part is. Both orders.
#[test]
fn a_start_on_a_crossing_inside_the_resolution_is_not_the_regions() {
    let wide = 160.0 * TOL;
    let (a, b) = (strip(wide), ramp(wide, [0.75, -0.75]));
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    let budget = &mut Budget::unlimited();
    for swap in [false, true] {
        let turned = |p: [Point2; 2]| if swap { [p[1], p[0]] } else { p };
        let (s, e) = if swap {
            ([&b.0, &a.0], [&b.1, &a.1])
        } else {
            ([&a.0, &b.0], [&a.1, &b.1])
        };
        let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
        let found = found.unwrap().unwrap();
        let region = Region::of(s, e, &found, res, true, budget, &stop);
        let region = region.ok().flatten().unwrap();
        for (at, of_it) in [(0.5, false), (4.0, true)] {
            let start = turned([Point2::new(at / 8.0, 0.0), Point2::new(at * wide, 0.0)]);
            let got = region.reaches(start, budget, &stop).ok();
            assert_eq!(got, Some(of_it), "swap {swap}, x {at}");
        }
    }
}

/// PF4990: the same crossing with the ramp from `0.3` to `-0.3` across `64` resolutions, as steep,
/// so that all four sides of the strip are ordinary stretches. The side `x = 0` seeds no region
/// and the other three do; the crossing `x = wide / 2` is in the answer from side to side, or the
/// pair is refused beside it. The side `x = 0` alone is no answer. Asked of that side alone, the
/// region's reading refuses.
#[test]
fn a_crossing_beside_an_ordinary_stretch_is_found_or_refused() {
    let wide = 64.0 * TOL;
    let (a, b) = (strip(wide), ramp(wide, [0.3, -0.3]));
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    let budget = &mut Budget::unlimited();
    for [p, q] in [[&a, &b], [&b, &a]] {
        let (s, e) = ([&p.0, &q.0], [&p.1, &q.1]);
        let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
        let mut found = found.unwrap().unwrap();
        assert_eq!((found.stretches.len(), found.films.len()), (4, 0));
        let region = Region::of(s, e, &found, res, true, budget, &stop);
        assert_eq!(region.ok().flatten().unwrap().at.len(), 3);
        let first = Point3::new(0.0, 0.5, 0.0);
        found
            .stretches
            .retain(|x| (x.curve.point(x.over.mid()) - first).length() < TOL);
        assert_eq!(found.stretches.len(), 1);
        match Region::of(s, e, &found, res, true, budget, &stop) {
            Err(Cut::End(SsiError::Unresolved { at, .. })) => {
                assert!((at - first).length() < TOL, "{at:?}");
            }
            _ => panic!("the side alone is not refused"),
        }
    }
    for (proofs, got) in both_modes(&[a, b]) {
        match got {
            Ok(t) => {
                let crosses = |b: &Branch| {
                    let (lo, hi) = b.curve.knot_vector().ends();
                    let curve = Curve::Nurbs(Arc::clone(&b.curve));
                    let points =
                        (0..=64).map(|i| curve.point(lo + (hi - lo) * f64::from(i) / 64.0));
                    let points: Vec<_> = points.collect();
                    let y = |f: fn(f64, f64) -> f64, from| points.iter().map(|p| p.y).fold(from, f);
                    points
                        .iter()
                        .all(|p| (p.x - 0.5 * wide).abs() < 0.05 * wide)
                        && y(f64::min, f64::INFINITY) < 1e-3
                        && y(f64::max, f64::NEG_INFINITY) > 1.0 - 1e-3
                };
                assert!(t.branches.iter().any(crosses), "{proofs:?}: {t:?}");
            }
            Err(SsiError::Unresolved { at, .. }) => {
                assert!((-TOL..=wide).contains(&at.x), "{proofs:?}: {at:?}");
            }
            Err(e) => panic!("{proofs:?}: {e:?}"),
        }
    }
}

/// The net of [`ramp`] with `count` transitions one after another, each `wide` across, between
/// `height` resolutions over the strip and as much under it, flat before `x = 0` and after the last
/// one, to `last`. Its lines `u` lean by `lean` in `x` for each unit of `y`: the `n`-th crossing
/// is `x = (n + 1 / 2) wide + lean (y - 1 / 2)`.
fn stairs(wide: f64, height: f64, count: u32, last: f64, lean: f64) -> Patch {
    let mut points = Vec::new();
    let mut ku = vec![-wide; 6];
    let mut high = height;
    let mut from = -wide;
    for i in 0..=count + 1 {
        let is_flat = i == 0 || i == count + 1;
        let to = if i == count + 1 {
            last
        } else {
            f64::from(i) * wide
        };
        let low = if is_flat { high } else { -high };
        for j in u32::from(i > 0)..=5 {
            for y in [-0.5, 1.5] {
                points.push([
                    from + (to - from) * f64::from(j) / 5.0 + lean * (y - 0.5),
                    y,
                    if j < 3 { high } else { low } * TOL,
                ]);
            }
        }
        ku.extend(vec![to; if i == count + 1 { 6 } else { 5 }]);
        (high, from) = (low, to);
    }
    let n = NurbsSurface::new(
        KnotVector::new(5, ku).unwrap(),
        KnotVector::new(1, vec![-0.5, -0.5, 1.5, 1.5]).unwrap(),
        Net::new(points.len() / 2, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(-wide, -0.5, last, 1.5).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// PF6815: two and three of those crossings one after another, all in the first step of the
/// strip's lattice beside its side `x = 0`, each `0.0176` steep, over the limit of parallel
/// normals. A curve through that piece is no answer to the others: every one is in the answer from
/// side to side, or the pair is refused among them. Both orders, both modes.
#[test]
fn each_of_several_crossings_beside_a_stretch_is_found_or_refused() {
    let wide = 64.0 * TOL;
    let mut bad = Vec::new();
    for count in [2, 3] {
        let far = f64::from(count) * wide;
        let pair = [strip(far), stairs(wide, 0.3, count, 8.0 * far + wide, 0.0)];
        for (k, (proofs, got)) in both_modes(&pair).into_iter().enumerate() {
            let case = format!("{count} crossings, order {}, {proofs:?}", k / 2);
            match got {
                Ok(t) => {
                    let found = |at: f64| {
                        t.branches.iter().any(|b| {
                            let (lo, hi) = b.curve.knot_vector().ends();
                            let curve = Curve::Nurbs(Arc::clone(&b.curve));
                            let on = |i: u32| curve.point(lo + (hi - lo) * f64::from(i) / 64.0);
                            let (p, q) = (on(0), on(64));
                            p.y.min(q.y) < 1e-3
                                && p.y.max(q.y) > 1.0 - 1e-3
                                && (0..=64).all(|i| (on(i).x - at).abs() < 0.05 * wide)
                        })
                    };
                    let lost = (0..count).map(|n| f64::from(n) + 0.5);
                    let lost: Vec<_> = lost.filter(|n| !found(n * wide)).collect();
                    if !lost.is_empty() {
                        bad.push(format!(
                            "{case}: answered without the crossings at {lost:?}"
                        ));
                    }
                }
                Err(SsiError::Unresolved { at, .. }) => {
                    if !(-TOL..=far).contains(&at.x) {
                        bad.push(format!("{case}: refused at x = {}", at.x / wide));
                    }
                }
                Err(e) => bad.push(format!("{case}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// [`owed_on`] of the piece `y` from `3 / 8` to `5 / 8`.
fn owed(wide: f64, count: u32, lean: f64, curves: &[[[f64; 2]; 2]]) -> Option<Point2> {
    owed_on([0.375, 0.625], wide, count, lean, curves)
}

/// The strip's piece beside its side `x = 0`, over `y` and the crossings of [`stairs`], and what no
/// one of `curves` is there: each a line of points `[x, y]` given by its ends.
fn owed_on(
    y: [f64; 2],
    wide: f64,
    count: u32,
    lean: f64,
    curves: &[[[f64; 2]; 2]],
) -> Option<Point2> {
    let far = f64::from(count) * wide;
    let (a, ae) = strip(far);
    let (b, be) = stairs(wide, 0.3, count, 8.0 * far + wide, lean);
    let long = 8.0 * far;
    let line = |ends: [Point2; 2]| Curve2::Line(Line2::through(ends[0], ends[1]).unwrap());
    let lines: Vec<[Curve2; 2]> = curves
        .iter()
        .map(|ends| {
            [
                line(ends.map(|[x, y]| Point2::new(x / long, y))),
                line(ends.map(|[x, y]| Point2::new(x - lean * (y - 0.5), y))),
            ]
        })
        .collect();
    let given: Vec<_> = lines
        .iter()
        .map(|c| (c.each_ref(), Extent1d::new(0.0, 1.0).unwrap()))
        .collect();
    let piece = Extent2d::from_bounds(ae.x_min(), y[0], far / long, y[1]).unwrap();
    let foot = |p: Point2| Point2::new(p.x * long - lean * (p.y - 0.5), p.y);
    let within = Within {
        gap: TOL,
        turn: Some(parallel_limit()),
    };
    let feet = |p: Point2, _: Point2| Some(foot(p));
    let at = same_place::uncovered(
        [&a, &b],
        &piece,
        &be,
        foot(piece.mid()),
        within,
        &feet,
        &given,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    at.unwrap_or_else(|_| panic!("unlimited"))
        .map(|d| Point2::new(d.at.x * long, d.at.y))
}

/// PF6815: each crossing on a piece is a debt of its own, paid by curves that run the whole of it.
/// One curve through the piece leaves the others owed, half a curve its other half, and a curve
/// beside a crossing all of it; what is owed is named within the crossing's own steep part.
#[test]
fn a_curve_pays_for_its_own_crossing_alone() {
    let wide = 64.0 * TOL;
    let across = |n: f64, y: [f64; 2]| y.map(|y| [n * wide, y]);
    let whole = |n: f64| across(n, [0.0, 1.0]);
    for count in [1, 2, 3] {
        let all: Vec<_> = (0..count).map(|n| whole(f64::from(n) + 0.5)).collect();
        assert_eq!(owed(wide, count, 0.0, &all), None, "{count}");
        for n in 0..count {
            let mut some = all.clone();
            some.remove(n as usize);
            let at = owed(wide, count, 0.0, &some).unwrap();
            let middle = (f64::from(n) + 0.5) * wide;
            assert!((at.x - middle).abs() < 0.25 * wide, "{count} {n}: {at:?}");
        }
    }
    let at = owed(wide, 1, 0.0, &[across(0.5, [0.0, 0.5])]).unwrap();
    assert!(at.y > 0.5 - 1e-3, "{at:?}");
    // The two halves of it, met end to end.
    let halves = [across(0.5, [0.0, 0.47]), across(0.5, [0.47, 1.0])];
    assert_eq!(owed(wide, 1, 0.0, &halves), None);
    assert!(owed(wide, 1, 0.0, &[whole(0.9)]).is_some());
}

/// PF6815: a piece narrower than the resolution (one drawn in beside a stretch's end) may be
/// crossed too: its arc is shorter than the resolution and still owed.
#[test]
fn a_crossing_of_a_piece_under_the_resolution_is_owed() {
    let wide = 64.0 * TOL;
    let y = [0.5, 0.5 + 0.5 * TOL];
    assert!(owed_on(y, wide, 1, 0.0, &[]).is_some());
    let along = |n: f64| [[n * wide, 0.0], [n * wide, 1.0]];
    assert!(owed_on(y, wide, 1, 0.0, &[along(0.9)]).is_some());
    assert_eq!(owed_on(y, wide, 1, 0.0, &[along(0.5)]), None);
}

/// PF6815: a crossing that slants over the piece and leaves it by its sides is one arc in it. The
/// curve along it pays, whichever way it slants, and its half does not.
#[test]
fn a_crossing_that_leaves_the_piece_by_its_sides_is_one_debt() {
    let wide = 64.0 * TOL;
    for lean in [6.0 * wide, -6.0 * wide, 1.3 * wide] {
        let leaning = |y: [f64; 2]| y.map(|y| [0.5 * wide + lean * (y - 0.5), y]);
        assert_eq!(
            owed(wide, 1, lean, &[leaning([0.0, 1.0])]),
            None,
            "{lean:e}"
        );
        let at = owed(wide, 1, lean, &[leaning([0.0, 0.5])]).unwrap();
        assert!(at.y > 0.5 - 1e-3, "{lean:e}: {at:?}");
        assert!(owed(wide, 1, lean, &[]).is_some(), "{lean:e}");
    }
}

/// A net of degree 1 of heights `z` over the grid of `x` and `y`, its parameters `x` and `y`.
fn heights(x: &[f64], y: [f64; 2], z: impl Fn(f64, f64) -> f64) -> Patch {
    let knots = |at: &[f64]| {
        let ends = [&at[..1], at, &at[at.len() - 1..]].concat();
        KnotVector::new(1, ends).unwrap()
    };
    let points = x.iter().flat_map(|&x| y.map(|y| [x, y, z(x, y)])).collect();
    let net = Net::new(x.len(), 2, points).unwrap();
    let n = NurbsSurface::new(knots(x), knots(&y), net, None).unwrap();
    let e = Extent2d::from_bounds(x[0], y[0], x[x.len() - 1], y[1]).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The straight curve from `p` to `q`.
fn straight([p, q]: [Point2; 2]) -> (Curve2, Extent1d) {
    let line = Curve2::Line(Line2::through(p, q).unwrap());
    (line, Extent1d::new(0.0, 1.0).unwrap())
}

/// Whether a crossing of two [`heights`] in `piece` is owed, the curves given in the parameters
/// the two share.
fn owes(
    [a, (b, be)]: &[Patch; 2],
    piece: Extent2d,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    curves: &[(Curve2, Extent1d)],
) -> bool {
    let given: Vec<_> = curves.iter().map(|(c, over)| ([c, c], *over)).collect();
    let within = Within {
        gap: TOL,
        turn: Some(parallel_limit()),
    };
    let debt = same_place::uncovered(
        [&a.0, b],
        &piece,
        be,
        piece.mid(),
        within,
        feet,
        &given,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    debt.unwrap_or_else(|_| panic!("unlimited")).is_some()
}

/// PF6815: `z = 0` and a plane that crosses it along `x = 10 y`. A stretch no curve runs along is as
/// long as the crossing is there, not as its shadow on one parameter: one of `0.8` of the
/// resolution of `y`, `8` long, is owed at the crossing's end and in its middle; one of `0.04`,
/// `0.4` long, is not.
#[test]
fn a_gap_along_a_slanting_crossing_is_measured_along_it() {
    let (z, m) = (TOL, 0.002);
    let at = [-100.0 * z, 100.0 * z];
    let pair = [
        heights(&at, at, |_, _| 0.0),
        heights(&at, at, |x, y| m * (x - 10.0 * y)),
    ];
    let piece = Extent2d::from_bounds(-32.0 * z, -2.0 * z, 32.0 * z, 2.0 * z).unwrap();
    let feet = |p: Point2, _: Point2| {
        let h = m * m * (p.x - 10.0 * p.y) / (1.0 + m * m * 101.0);
        Some(Point2::new(p.x - h, p.y + 10.0 * h))
    };
    for (parts, want) in [
        (&[][..], true),
        (&[[-2.0, 2.0]], false),
        (&[[2.0, -2.0]], false),
        (&[[-2.0, 0.3], [0.3, 2.0]], false),
        (&[[-2.0, 1.2]], true),
        (&[[-2.0, -0.4], [0.4, 2.0]], true),
        (&[[-2.0, -0.02], [0.02, 2.0]], false),
    ] {
        let curves: Vec<_> = parts
            .iter()
            .map(|y| straight(y.map(|y| Point2::new(10.0 * y * z, y * z))))
            .collect();
        assert_eq!(owes(&pair, piece, &feet, &curves), want, "{parts:?}");
    }
}

/// PF6815: a roof over `z = 0` crosses it at `x = 0`, in the piece, and at `4.8` of the resolution,
/// `0.8` past it. The second crossing, on the same sheet and in reach of the piece, does not pay
/// for the first. Nor does a line in the piece that is on no crossing.
#[test]
fn a_crossing_beside_the_piece_does_not_pay_for_the_one_in_it() {
    let (z, m) = (TOL, 0.02);
    let (x, y) = ([-10.0 * z, 4.4 * z, 10.0 * z], [-50.0 * z, 50.0 * z]);
    let (top, root) = (x[1], 4.8 * z);
    let roof = |x: f64, _: f64| {
        if x <= top {
            m * x
        } else {
            m * top * (root - x) / (root - top)
        }
    };
    let pair = [heights(&[x[0], x[2]], y, |_, _| 0.0), heights(&x, y, roof)];
    let piece = Extent2d::from_bounds(-4.0 * z, -20.0 * z, 4.0 * z, 20.0 * z).unwrap();
    let feet = |p: Point2, _: Point2| Some(Point2::new(p.x / (1.0 + m * m), p.y));
    let across = |x: f64| [-20.0, 20.0].map(|y| Point2::new(x, y * z));
    for (curves, want) in [
        (&[][..], true),
        (&[0.0], false),
        (&[root], true),
        (&[2.0 * z], true),
        (&[-3.0 * z, root], true),
        (&[root, 0.0], false),
    ] {
        let curves: Vec<_> = curves.iter().map(|&x| straight(across(x))).collect();
        assert_eq!(owes(&pair, piece, &feet, &curves), want, "{curves:?}");
    }
}

/// PF6815: a crossing along the arc `x = 10 y^2`, a thousand resolutions either way of its top and
/// ten high. The arc itself pays for it, and so does one half the resolution beside it; one twice
/// that far off does not, nor the chord between the arc's ends, nor the arc's one half.
#[test]
fn a_curve_pays_for_a_bent_crossing_by_following_it() {
    let (m, bend, y) = (0.02, 10.0, 1e-3);
    let ends = |x: f64| [[x; 3], [-x; 3]].concat().into_iter().map(|x| -x).collect();
    // `y^2` over `-y..y` has the Bernstein coefficients `y^2, -y^2, y^2`.
    let square = [y * y, -y * y, y * y];
    let points = [-1e-4, 1e-4]
        .into_iter()
        .flat_map(|x| {
            let at = [-y, 0.0, y].into_iter().zip(square);
            at.map(move |(y, sq)| [x, y, m * (x - bend * sq)])
        })
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![-1e-4, -1e-4, 1e-4, 1e-4]).unwrap(),
        KnotVector::new(2, ends(y)).unwrap(),
        Net::new(2, 3, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(-1e-4, -y, 1e-4, y).unwrap();
    let pair = [
        heights(&[-1e-4, 1e-4], [-y, y], |_, _| 0.0),
        (Surface::Nurbs(Arc::new(n)), e),
    ];
    let piece = Extent2d::from_bounds(-3e-5, -y, 3e-5, y).unwrap();
    let feet = |p: Point2, _: Point2| {
        let slope = [m, -2.0 * m * bend * p.y];
        let over = 1.0 + slope[0] * slope[0] + slope[1] * slope[1];
        let h = m * (p.x - bend * p.y * p.y) / over;
        Some(e.clamp_point(Point2::new(p.x - h * slope[0], p.y - h * slope[1])))
    };
    let arc = |off: f64, over: [f64; 2]| {
        let at = [-y, 0.0, y].into_iter().zip(square);
        let points = at.map(|(y, sq)| [bend * sq + off, y]).collect();
        let c = NurbsCurve::new(KnotVector::new(2, ends(1.0)).unwrap(), points, None).unwrap();
        let over = Extent1d::new(over[0], over[1]).unwrap();
        (Curve2::Nurbs(Arc::new(c)), over)
    };
    let whole = [-1.0, 1.0];
    let chord = straight([-y, y].map(|v| Point2::new(bend * y * y, v)));
    for (name, curve, want) in [
        ("the arc", arc(0.0, whole), false),
        ("beside it", arc(0.5 * TOL, whole), false),
        ("off it", arc(2.0 * TOL, whole), true),
        ("its chord", chord, true),
        ("half of it", arc(0.0, [-1.0, 0.0]), true),
    ] {
        assert_eq!(owes(&pair, piece, &feet, &[curve]), want, "{name}");
    }
}

/// PF6815: `B` is flat a tenth of the resolution over `z = 0`, but for a tilt no film may have, and
/// bends down through it past `s = bend` of `(x, y) = (u + v, s - t w(u))`, `s = v / 1000`. The map
/// takes the piece's side `y = 0` to `s = 0` where `w` is `0`, at the four feet it is drawn
/// through, and so all along: it lies up to `t` behind the side, and is flat all over. `B` is
/// steep `5e-3` of the resolution past it, five resolutions of `v` along either of its partials
/// and yet that near, and crosses `z = 0` inside the piece: it is owed. With the bend three
/// resolutions off nothing is.
#[test]
fn a_bend_a_long_way_off_in_the_parameters_and_near_in_length_is_seen() {
    let (z, pace) = (TOL, 1e-3);
    let (top, tilt, fall, t) = (0.1 * z, 0.02, 2.0, 0.2 * z);
    // `w` is 0 at the feet of the piece `x` from 0 to 1, and 1 at most between.
    let (roots, most) = ([0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], 1.0 / 81.0);
    let w = |u: f64| -roots.iter().map(|r| u - r).product::<f64>() / most;
    let ([a0, a1], v) = ([-0.05, 1.05], [-6e3 * z, 9e3 * z]);
    let mut waves = vec![-1.0 / most];
    for r in roots {
        let n = waves.len();
        let at = |k: usize| waves.get(k).copied().unwrap_or(0.0);
        let next = (0..=n).map(|k| {
            let up = if k == 0 { 0.0 } else { k as f64 * at(k - 1) };
            ((n - k) as f64 * at(k) * (a0 - r) + up * (a1 - r)) / n as f64
        });
        waves = next.collect();
    }
    let piece = Extent2d::from_bounds(0.0, -4.0 * z, 1.0, 0.0).unwrap();
    for (bend, want) in [(5e-3 * z, true), (3.0 * z, false)] {
        let height = |s: f64| {
            if s <= bend {
                top - tilt * s
            } else {
                top - tilt * bend - fall * (s - bend)
            }
        };
        let over = [v[0], bend / pace, v[1]];
        let points = waves.iter().enumerate().flat_map(|(k, w)| {
            let u = a0 + (a1 - a0) * k as f64 / 4.0;
            over.map(|v| [u + v, pace * v - t * w, height(pace * v)])
        });
        let b = NurbsSurface::new(
            KnotVector::new(4, [[a0; 5], [a1; 5]].concat()).unwrap(),
            KnotVector::new(1, vec![v[0], v[0], over[1], v[1], v[1]]).unwrap(),
            Net::new(5, 3, points.collect()).unwrap(),
            None,
        )
        .unwrap();
        let be = Extent2d::from_bounds(a0, v[0], a1, v[1]).unwrap();
        let pair = [
            heights(&[-1.0, 2.0], [-1.0, 1.0], |_, _| 0.0),
            (Surface::Nurbs(Arc::new(b)), be),
        ];
        // Where `B` comes to `z = 0`, by the middle of `w`'s first wave.
        let root = bend + (top - tilt * bend) / fall;
        let at = pair[1].0.point(Point2::new(0.127, root / pace));
        assert!(at.z.abs() < 1e-3 * z);
        assert_eq!(piece.contains_point(Point2::new(at.x, at.y), 0.0), want);
        let feet = |p: Point2, _: Point2| {
            let mut q = Point2::new(p.x, 0.0);
            for _ in 0..8 {
                let s = p.y + t * w(q.x);
                let h = height(s);
                let s = if s <= bend {
                    (s + tilt * h / (1.0 + tilt * tilt)).min(bend)
                } else {
                    (s + fall * h / (1.0 + fall * fall)).max(bend)
                };
                q = Point2::new(p.x - s / pace, s / pace);
            }
            Some(q)
        };
        assert_eq!(owes(&pair, piece, &feet, &[]), want, "{bend:e}");
    }
}

/// PF4990: a flat square, `0.3` of the resolution off a larger one, has a knot a hair
/// (`1.6e-10` of its length) inside the lattice step beside the middle of two of its sides. The
/// sliver past the knot is too narrow for its normals to be proved against the rounding of
/// coordinates of `100`, and is no part of the piece asked: all four sides seed the region.
#[test]
fn a_knot_a_hair_inside_a_lattice_step_does_not_hide_a_region() {
    let far = 100.0;
    let flat = |knots: Vec<f64>, x: &[f64], y: [f64; 2], z: f64| {
        let points = x
            .iter()
            .flat_map(|&x| y.map(|y| [far + 8.0 * x, far + y, far + z]))
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![y[0], y[0], y[1], y[1]]).unwrap(),
            Net::new(x.len(), 2, points).unwrap(),
            None,
        )
        .unwrap();
        let e = Extent2d::from_bounds(x[0], y[0], x[x.len() - 1], y[1]).unwrap();
        (Surface::Nurbs(Arc::new(n)), e)
    };
    let k = 0.625 - 1.6e-10;
    let a = flat(vec![0.0, 0.0, k, 1.0, 1.0], &[0.0, k, 1.0], [0.0, 1.0], 0.0);
    let b = flat(
        vec![-1.0, -1.0, 2.0, 2.0],
        &[-1.0, 2.0],
        [-1.0, 2.0],
        0.3 * TOL,
    );
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    let budget = &mut Budget::unlimited();
    for [p, q] in [[&a, &b], [&b, &a]] {
        let (s, e) = ([&p.0, &q.0], [&p.1, &q.1]);
        let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
        let found = found.unwrap().unwrap();
        assert_eq!(found.stretches.len(), 4);
        let region = Region::of(s, e, &found, res, true, budget, &stop);
        assert_eq!(region.ok().flatten().unwrap().at.len(), 4);
    }
    for (proofs, got) in both_modes(&[a, b]) {
        let t = got.unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        assert!(t.branches.is_empty() && t.coincident.len() == 1, "{t:?}");
    }
}

/// PF4990: a touch is a film's only where its distance is proved within the tolerance. At the
/// tolerance itself the bracket holds both answers: `on_stretch`, which only vetoes a branch,
/// takes it for the film's, and the touch stays one of its own.
#[test]
fn a_touch_whose_distance_from_a_film_is_undecided_stays() {
    let wide = 160.0 * TOL;
    let (a, b) = (strip(wide), ramp(wide, [0.75, 0.75]));
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    let budget = &mut Budget::unlimited();
    let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
    let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
    let found = found.unwrap().unwrap();
    let region = Region::of(s, e, &found, res, true, budget, &stop);
    let region = region.ok().flatten().unwrap();
    let uv = [Point2::new(0.0, 0.5); 2];
    for (off, of_it) in [(0.9 * TOL, true), (TOL, false)] {
        let p = Point3::new(0.0, 0.5, off);
        let films = region.films();
        assert_eq!(on_stretch(p, films, TOL, budget, &stop).ok(), Some(true));
        assert_eq!(is_within(p, films, TOL, budget, &stop).ok(), Some(of_it));
        let got = region.is_on_film(p, uv, TOL, budget, &stop).ok();
        assert_eq!(got, Some(of_it), "{off}");
    }
}

/// PF4990: two flat nets that go on from one projected side to either side of it, one `0.75` of
/// the resolution over the other. Normals and bends agree along the side, and they share no
/// region and no curve.
#[test]
fn flat_nets_that_go_on_over_a_step_share_nothing() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let h = 0.75 * TOL;
    let a = extruded(&f, 1, &[[-1.0, 0.0], [0.0, 0.0]], [0.0, 1.0], [0.0; 4]);
    let b = extruded(&f, 1, &[[0.0, h], [1.0, h]], [0.0, 1.0], [0.0; 4]);
    for (proofs, got) in both_modes(&[a, b]) {
        match got {
            Ok(t) => assert!(
                t.coincident.is_empty() && t.branches.is_empty(),
                "{proofs:?}: {t:?}"
            ),
            Err(SsiError::Unresolved { .. }) => {}
            Err(e) => panic!("{proofs:?}: {e:?}"),
        }
    }
}

/// PF4990: a flat square and a net over its side `x = 0`, `0.75` of the resolution off all along
/// it, that turns about the side as `c x y^3`: at the side's middle the two are alike to the
/// second order, and away from it they part. The side is proposed as a film and bounds no
/// region, and is no stretch of its own. At `0.05` the whole answer is the crossing or a refusal.
#[test]
fn a_side_the_other_net_turns_about_is_no_film_of_a_region() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = extruded(&f, 1, &[[0.0, 0.0], [1.0, 0.0]], [-1.0, 1.0], [0.0; 4]);
    let (h, y) = (0.75 * TOL, 1.5_f64);
    let (res, stop) = (Resolution::new(mm(TOL)).unwrap(), Stop::new());
    for c in [0.05, 1e-2, 1e-3] {
        let mut points = Vec::new();
        for x in [-1.0, 1.0] {
            // The Bernstein coefficients of `y^3` over `[-1.5, 1.5]`.
            for (at, k) in [
                (-1.0, -1.0),
                (-1.0 / 3.0, 1.0),
                (1.0 / 3.0, -1.0),
                (1.0, 1.0),
            ] {
                points.push([x, y * at, h + c * x * k * y * y * y]);
            }
        }
        let n = NurbsSurface::new(
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(3, [[-y; 4], [y; 4]].concat()).unwrap(),
            Net::new(2, 4, points).unwrap(),
            None,
        )
        .unwrap();
        let e = Extent2d::from_bounds(-1.0, -y, 1.0, y).unwrap();
        let b = (Surface::Nurbs(Arc::new(n)), e);
        let budget = &mut Budget::unlimited();
        for [p, q] in [[&a, &b], [&b, &a]] {
            let (s, e) = ([&p.0, &q.0], [&p.1, &q.1]);
            let found = rims(s, e, res, mm(TOL), Rule::CERTIFIED, budget, &stop);
            let found = found.unwrap().unwrap();
            assert_eq!((found.stretches.len(), found.films.len()), (0, 1), "{c}");
            let region = Region::of(s, e, &found, res, true, budget, &stop);
            assert!(matches!(region, Ok(None)), "{c}");
        }
        if c < 0.05 {
            continue;
        }
        for (proofs, got) in both_modes(&[a.clone(), b]) {
            match got {
                Ok(t) => assert!(
                    t.coincident.is_empty() && !t.branches.is_empty(),
                    "{proofs:?}: {t:?}"
                ),
                Err(SsiError::Unresolved { .. }) => {}
                Err(e) => panic!("{proofs:?}: {e:?}"),
            }
        }
    }
}

/// The control: the refit's inner heights moved `1e-4` (a hundred times the resolution), or
/// one inner control point alone by `1e-5` (a bulge in the piece the proof reads): no shared
/// region, in either order.
#[test]
fn a_refit_that_stands_off_its_sheet_shares_nothing() {
    for pair in [
        sheet_and_refit(|_, _| 1e-4),
        sheet_and_refit(|i, j| if (i, j) == (3, 1) { 1e-5 } else { 0.0 }),
    ] {
        for got in both_orders(&pair) {
            match got {
                Ok((t, _)) => assert!(t.coincident.is_empty(), "{t:?}"),
                // The refit's sides run a hair off the sheet: where the search cannot tell a
                // touch from a crossing there it says so, at the place. Nothing else may
                // end it.
                Err(SsiError::Unresolved { .. }) => {}
                Err(e) => panic!("{e:?}"),
            }
        }
    }
}

/// One plane, no normal distance anywhere: the unit square of `z = 0`, and a piece over it
/// whose side `v = 0` bows past the square's own between its corners, which lie on it (row
/// PF4990, the review's example). The bow is a tangential gap only, and its strip is covered
/// by the square only where it is within the limit: at `1e-7` the piece is one place with the
/// square, at `1e-4` it is not, and neither is the piece moved `1e-4` along the plane.
#[test]
fn a_side_bowed_past_the_other_patch_in_one_plane_is_not_covered() {
    let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // Quadratic in u, linear in v; the bow's middle is half its control point's.
    let patch = |bow: f64, dx: f64| {
        let mut net = Vec::new();
        for (x, y) in [(0.0, 0.0), (0.5, -2.0 * bow), (1.0, 0.0)] {
            net.push([x + dx, y, 0.0]);
            net.push([x + dx, 1.0, 0.0]);
        }
        let n = NurbsSurface::new(
            KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap(),
            KnotVector::new(1, [[0.0; 2], [1.0; 2]].concat()).unwrap(),
            Net::new(3, 2, net).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(Arc::new(n))
    };
    let square = patch(0.0, 0.0);
    for (bow, dx, want) in [(1e-7, 0.0, true), (1e-4, 0.0, false), (0.0, 1e-4, false)] {
        let a = patch(bow, dx);
        let feet = |p: Point2, _: Point2| {
            let at = a.point(p);
            Some(unit.clamp_point(Point2::new(at.x, at.y)))
        };
        let got = same_place::one_place(
            [&a, &square],
            &unit,
            &unit,
            Point2::new(0.0, 0.0),
            TOL,
            &feet,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(got.ok(), Some(want), "bow {bow}, moved {dx}");
    }
}

/// The proof is metered from its first foot: a budget of a few units ends it before the grid
/// is built, and a stop set before it does.
#[test]
fn the_proof_of_one_place_is_charged_from_its_first_foot() {
    let [(a, piece), _] = sheet_and_refit(|_, _| 0.0);
    let feet = |p: Point2, _: Point2| Some(p);
    let run = |budget: &mut Budget, stop: &Stop| {
        same_place::one_place(
            [&a, &a],
            &piece,
            &piece,
            Point2::new(0.0, 0.0),
            TOL,
            &feet,
            budget,
            stop,
        )
    };
    assert!(matches!(
        run(&mut Budget::new(3), &Stop::new()),
        Err(Cut::End(SsiError::Budget(_)))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&mut Budget::unlimited(), &stop),
        Err(Cut::End(SsiError::Stopped))
    ));
}

/// The unit square of `z = 0` from `x = x0`, over `[0, 1]` each way, with `n` even spans a side.
fn flat(x0: f64, n: u32) -> Surface {
    let at: Vec<f64> = (0..=n).map(|k| f64::from(k) / f64::from(n)).collect();
    let knots = || {
        let ends = [vec![0.0], at.clone(), vec![1.0]].concat();
        KnotVector::new(1, ends).unwrap()
    };
    let net = at
        .iter()
        .flat_map(|&x| at.iter().map(move |&y| [x0 + x, y, 0.0]))
        .collect();
    let m = at.len();
    let s = NurbsSurface::new(knots(), knots(), Net::new(m, m, net).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(s))
}

/// One cell of the first patch over 400 spans of the second is charged for each of them: the
/// cell's 16 feet and itself are 17 units, and a budget of 100 ends inside the cell.
#[test]
fn a_cell_over_many_spans_is_charged_for_each() {
    let (a, b) = (flat(0.0, 1), flat(0.0, 20));
    let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let run = |budget: &mut Budget| {
        same_place::one_place(
            [&a, &b],
            &unit,
            &unit,
            Point2::new(0.0, 0.0),
            TOL,
            &|p, _| Some(p),
            budget,
            &Stop::new(),
        )
    };
    assert_eq!(run(&mut Budget::new(1000)).ok(), Some(true));
    assert!(matches!(
        run(&mut Budget::new(100)),
        Err(Cut::End(SsiError::Budget(_)))
    ));
}

/// Feet past the second patch's own knots are on no span of it, and are not proved by the
/// polynomial of the last one carried on: the first patch moved half its width off the second
/// is not one place with it, whatever extent it is given.
#[test]
fn feet_past_the_other_patchs_knots_prove_nothing() {
    let (a, b) = (flat(0.5, 1), flat(0.0, 2));
    let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let wide = Extent2d::from_bounds(0.0, 0.0, 2.0, 1.0).unwrap();
    let got = same_place::one_place(
        [&a, &b],
        &unit,
        &wide,
        Point2::new(0.5, 0.0),
        TOL,
        &|p, _| Some(Point2::new(p.x + 0.5, p.y)),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(got.ok(), Some(false));
}
