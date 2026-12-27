// Written for solidcorex. Apache-2.0.
//! Truth tests for pseudo boxes and point sets (research 83, TV3; 02 §8.5): containment of
//! every input point, a rotated cube's tight box is the cube, an orthonormal basis stays
//! orthonormal, distances from closed forms, the size predicates from their definitions,
//! a point set's type, centroid and boxes from the points that built it, and a closed
//! loop's area and containment against the shoelace sum and a crossing count. No number is
//! read from the pin or from an older run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::type_complexity,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_algo::geom::fit::PointSetType;
use scx_algo::point_set::{PointContainment, PointLoop, PointSet};
use scx_algo::pseudo_box::{BoxBasis, PseudoBox};
use scx_base::hash::Rng;
use scx_num::extent1d::{Extent1d, ExtentPointType};
use scx_num::extent3d::{Extent3d, LineHit};
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Axis, Point3, UnitVec3, Vec3};

const CASES: usize = 200;
const EPS: f64 = 1e-11;

fn ri(rng: &mut Rng, lo: i64, hi: i64) -> f64 {
    (lo + (rng.next_u64() % ((hi - lo + 1) as u64)) as i64) as f64
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The 3-4-5 rotation about z: an orthonormal basis whose entries are exact decimals.
fn turned() -> BoxBasis {
    BoxBasis::new(
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.8, 0.6, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap()
}

/// A basis that is not square: unit-length-ish vectors with a clear angle between.
fn skew() -> BoxBasis {
    BoxBasis::new(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(1.0, 1.0, 0.0),
        Vec3::new(1.0, 1.0, 1.0),
    )
    .unwrap()
}

fn bases() -> [BoxBasis; 3] {
    [BoxBasis::AXES, turned(), skew()]
}

fn box_of(basis: BoxBasis, a: [f64; 3], b: [f64; 3]) -> PseudoBox {
    PseudoBox::new(
        basis,
        [0, 1, 2].map(|i| Extent1d::spanning(a[i], b[i]).unwrap()),
    )
}

fn random_box(rng: &mut Rng, basis: BoxBasis) -> PseudoBox {
    let a = [0; 3].map(|_| ri(rng, -6, 6));
    let b = [0; 3].map(|_| ri(rng, -6, 6));
    box_of(basis, a, b)
}

fn close(a: Point3, b: Point3) -> bool {
    (a - b).length() <= EPS * (1.0 + a.to_vec().length())
}

// ----- basis -------------------------------------------------------------------------------

#[test]
fn a_basis_is_unit_independent_and_its_coordinates_rebuild_the_point() {
    for b in bases() {
        let v = b.vectors();
        for u in v {
            assert!((u.length() - 1.0).abs() <= EPS);
        }
        let mut rng = Rng::new(0xb1);
        for _ in 0..CASES {
            let p = pt(
                ri(&mut rng, -9, 9),
                ri(&mut rng, -9, 9),
                ri(&mut rng, -9, 9),
            );
            let [a, bb, c] = b.coordinates(p);
            let back = (v[0] * a + v[1] * bb + v[2] * c).to_point();
            assert!(close(back, p), "{p:?} -> {back:?}");
        }
    }
    // the orthonormal ones are called orthogonal, the skew one is not
    assert!(BoxBasis::AXES.is_orthogonal() && turned().is_orthogonal());
    assert!(!skew().is_orthogonal());
    // vectors that are not unit are made unit; dependent vectors make no basis
    let scaled = BoxBasis::new(
        Vec3::new(5.0, 0.0, 0.0),
        Vec3::new(0.0, 0.25, 0.0),
        Vec3::new(0.0, 0.0, 9.0),
    )
    .unwrap();
    assert!(
        scaled
            .vectors()
            .iter()
            .all(|u| (u.length() - 1.0).abs() <= EPS)
    );
    assert!(
        BoxBasis::new(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 2.0, 0.0),
        )
        .is_none()
    );
    assert!(BoxBasis::new(Vec3::ZERO, Vec3::Y, Vec3::Z).is_none());
}

// ----- bounding and tightness -------------------------------------------------------------

#[test]
fn the_bounding_box_holds_every_point_and_each_end_is_reached() {
    let mut rng = Rng::new(0xb2);
    for basis in bases() {
        for _ in 0..CASES {
            let n = 1 + (rng.next_u64() % 9) as usize;
            let pts: Vec<Point3> = (0..n)
                .map(|_| {
                    pt(
                        ri(&mut rng, -9, 9),
                        ri(&mut rng, -9, 9),
                        ri(&mut rng, -9, 9),
                    )
                })
                .collect();
            let b = PseudoBox::bounding(basis, pts.iter().copied()).unwrap();
            assert!(pts.iter().all(|&p| b.contains_point(p, 1e-9)));
            // each interval's ends are coordinates of some point: nothing smaller holds them
            for axis in 0..3 {
                let coords: Vec<f64> = pts.iter().map(|&p| basis.coordinates(p)[axis]).collect();
                let lo = coords.iter().cloned().fold(f64::INFINITY, f64::min);
                let hi = coords.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                let iv = b.intervals()[axis];
                assert!((iv.min() - lo).abs() <= EPS && (iv.max() - hi).abs() <= EPS);
            }
            // a box in the axes is the extent's hull
            if basis == BoxBasis::AXES {
                let e = Extent3d::hull(pts.iter().copied()).unwrap();
                assert_eq!(b.circumscribing_extent(), Some(e));
                assert_eq!(PseudoBox::from_extent3d(&e).intervals(), b.intervals());
            }
        }
    }
    assert!(PseudoBox::bounding(BoxBasis::AXES, core::iter::empty()).is_none());
}

#[test]
fn a_rotated_cube_has_the_cube_as_its_tight_box() {
    let mut rng = Rng::new(0xb3);
    for _ in 0..CASES {
        // the cube in the turned frame, its corners given in world coordinates
        let a = [0; 3].map(|_| ri(&mut rng, -5, 0));
        let s = ri(&mut rng, 1, 6);
        let b = [a[0] + s, a[1] + s, a[2] + s];
        let cube = box_of(turned(), a, b);
        let corners = cube.corners();
        let tight = PseudoBox::bounding(turned(), corners).unwrap();
        for axis in 0..3 {
            let iv = tight.intervals()[axis];
            assert!((iv.min() - a[axis]).abs() <= EPS && (iv.max() - b[axis]).abs() <= EPS);
        }
        assert!((tight.volume() - s * s * s).abs() <= 1e-9);
        // the axis-aligned box of the same corners is larger (the cube is turned 53 degrees)
        let aabb = Extent3d::hull(corners).unwrap();
        let aabb_volume = aabb.x_length() * aabb.y_length() * aabb.z_length();
        assert!(aabb_volume > tight.volume() + 1e-9);
        // and circumscribing the turned box gives that box, holding every corner
        let circ = cube.circumscribing_extent().unwrap();
        assert!(corners.iter().all(|&c| circ.contains_point(c, 1e-9)));
        assert!((circ.x_length() - aabb.x_length()).abs() <= EPS);
    }
}

// ----- measures and predicates ------------------------------------------------------------

#[test]
fn volume_area_and_size_predicates_follow_their_definitions() {
    let mut rng = Rng::new(0xb4);
    for basis in [BoxBasis::AXES, turned()] {
        for _ in 0..CASES {
            let b = random_box(&mut rng, basis);
            let l = b.intervals().map(|i| i.length());
            assert!((b.volume() - l[0] * l[1] * l[2]).abs() <= 1e-9);
            assert!((b.xy_area() - l[0] * l[1]).abs() <= 1e-9);
            let m = l[0].max(l[1]).max(l[2]);
            assert_eq!(b.max_dimension(), m);
            assert_eq!(b.relative_zero(), EFF_ZERO * (1.0 + m));
            // point sized: every half length below the tolerance, centre at the middle
            let half = m / 2.0;
            let ps = b.point_sized(half + 0.25);
            assert!(ps.is_some());
            assert!(b.point_sized(half).is_none());
            if let Some(ps) = ps {
                assert_eq!(ps.deviation, half);
                assert!(close(ps.center, b.evaluate(0.5, 0.5, 0.5)));
            }
            // linear: the last two half lengths below the tolerance, along basis vector 0
            let lin = b.linear(l[1].max(l[2]) / 2.0 + 0.25).unwrap();
            assert_eq!(lin.deviation, l[1].max(l[2]) / 2.0);
            assert!(b.linear(l[1].max(l[2]) / 2.0).is_none());
            assert!((lin.tangent - basis.vectors()[0]).length() <= EPS);
            // planar: some half length below the tolerance; the deviation is the smallest
            let flat = l[0].min(l[1]).min(l[2]) / 2.0;
            assert!(b.planar(flat).is_none());
            let pl = b.planar(flat + 0.25).unwrap();
            assert_eq!(pl.deviation, flat);
            // the normal is square to the two basis directions that are not the flat one
            let n = pl.normal;
            let v = basis.vectors();
            let across = (0..3).filter(|&i| n.dot(v[i]).abs() > 1e-9).count();
            assert_eq!(across, 1, "{b:?}");
        }
    }
    // a box with a flat interval has no volume; the skew basis keeps a handedness sign
    let flat = box_of(turned(), [0.0, 0.0, 1.0], [3.0, 2.0, 1.0]);
    assert_eq!(flat.volume(), 0.0);
    assert!(flat.planar(EPS).is_some());
}

// ----- points against a box ---------------------------------------------------------------

#[test]
fn distance_to_a_box_is_the_length_of_the_gap_in_each_coordinate() {
    let mut rng = Rng::new(0xb5);
    // orthonormal bases: the distance is the root of the squared per-axis gaps
    for basis in [BoxBasis::AXES, turned()] {
        for _ in 0..CASES {
            let b = random_box(&mut rng, basis);
            let p = pt(
                ri(&mut rng, -14, 14) / 2.0,
                ri(&mut rng, -14, 14) / 2.0,
                ri(&mut rng, -14, 14) / 2.0,
            );
            let c = basis.coordinates(p);
            let gap2: f64 = (0..3)
                .map(|i| b.intervals()[i].distance_from(c[i]).powi(2))
                .sum();
            let d = b.distance_to_point(p);
            assert!(
                (d - gap2.sqrt()).abs() <= 1e-9,
                "{b:?} {p:?}: {d} vs {}",
                gap2.sqrt()
            );
            assert_eq!(b.contains_point(p, 1e-9), gap2 == 0.0 || gap2 < 1e-18);
            // classification per axis agrees with the interval's own
            let cls = b.classify_point(p, 1e-9);
            for i in 0..3 {
                assert_eq!(cls[i], b.intervals()[i].classify_point(c[i], 1e-9));
            }
            if d > 1e-9 {
                assert!(cls.contains(&ExtentPointType::Outside));
            }
        }
    }
}

#[test]
fn distance_to_a_skew_box_is_no_more_than_the_distance_to_its_nearest_corner() {
    let mut rng = Rng::new(0xb6);
    for _ in 0..CASES {
        let b = random_box(&mut rng, skew());
        let p = pt(
            ri(&mut rng, -14, 14),
            ri(&mut rng, -14, 14),
            ri(&mut rng, -14, 14),
        );
        let d = b.distance_to_point(p);
        assert!(!b.contains_point(p, 1e-9) || d <= 1e-6, "{b:?} {p:?} {d}");
        // the nearest corner is no nearer than the box
        let near = b
            .corners()
            .iter()
            .map(|&c| (c - p).length())
            .fold(f64::INFINITY, f64::min);
        assert!(d <= near + 1e-9, "{b:?} {p:?} {d} {near}");
    }
}

/// A distance whose square overflows is still the distance: a point `1e300` below a unit
/// box is `1e300` from it, square basis or skew.
#[test]
fn a_distance_past_the_square_root_of_the_largest_float_does_not_overflow() {
    for basis in bases() {
        let b = box_of(basis, [0.0; 3], [1.0; 3]);
        let p = pt(1e-6, 0.0, -1e300);
        let d = b.distance_to_point(p);
        let lo = b
            .corners()
            .iter()
            .map(|c| (c.z - p.z).abs())
            .fold(f64::INFINITY, f64::min);
        assert!(
            d.is_finite() && d >= 0.99 * lo && d <= 1.01 * lo,
            "{d} vs {lo}"
        );
    }
}

/// The distance to a skew box is sandwiched by samples of its surface: no sample is nearer
/// than the distance, and the nearest sample is within half a grid cell's diagonal of it.
#[test]
fn distance_to_a_skew_box_is_the_nearest_of_its_surface_to_the_grid_spacing() {
    const N: usize = 24;
    let mut rng = Rng::new(0xb8);
    for _ in 0..CASES / 4 {
        let b = random_box(&mut rng, skew());
        let p = pt(
            ri(&mut rng, -14, 14),
            ri(&mut rng, -14, 14),
            ri(&mut rng, -14, 14),
        );
        let d = b.distance_to_point(p);
        // the nearest sample of each face (one coordinate held at 0 or 1, two on a grid)
        let mut near = f64::INFINITY;
        for held in 0..3 {
            for end in [0.0, 1.0] {
                for i in 0..=N {
                    for j in 0..=N {
                        let (s, t) = (i as f64 / N as f64, j as f64 / N as f64);
                        let n = match held {
                            0 => (end, s, t),
                            1 => (s, end, t),
                            _ => (s, t, end),
                        };
                        let q = b.evaluate(n.0, n.1, n.2);
                        near = near.min((q - p).length());
                    }
                }
            }
        }
        // the widest grid cell's half diagonal bounds how far the nearest sample can be
        // from the nearest point
        let [b0, b1, b2] = b.basis().vectors();
        let l = b.intervals().map(|i| i.length() / N as f64);
        let cell = [
            (b0 * l[0] + b1 * l[1]).length(),
            (b0 * l[0] - b1 * l[1]).length(),
        ]
        .into_iter()
        .chain([
            (b1 * l[1] + b2 * l[2]).length(),
            (b1 * l[1] - b2 * l[2]).length(),
        ])
        .chain([
            (b0 * l[0] + b2 * l[2]).length(),
            (b0 * l[0] - b2 * l[2]).length(),
        ])
        .fold(0.0_f64, f64::max);
        if b.contains_point(p, 0.0) {
            assert_eq!(d, 0.0, "{b:?} {p:?}");
        } else {
            assert!(d <= near + 1e-9, "{b:?} {p:?} {d} {near}");
            assert!(near <= d + cell / 2.0 + 1e-9, "{b:?} {p:?} {d} {near}");
        }
    }
}

#[test]
fn corners_evaluate_and_planes_agree_with_the_box() {
    let mut rng = Rng::new(0xb7);
    for basis in bases() {
        for _ in 0..CASES {
            let b = random_box(&mut rng, basis);
            let c = b.corners();
            // the corner order is 000 100 110 010 then the same at the top
            let order = [
                (0.0, 0.0, 0.0),
                (1.0, 0.0, 0.0),
                (1.0, 1.0, 0.0),
                (0.0, 1.0, 0.0),
                (0.0, 0.0, 1.0),
                (1.0, 0.0, 1.0),
                (1.0, 1.0, 1.0),
                (0.0, 1.0, 1.0),
            ];
            for (corner, (x, y, z)) in c.iter().zip(order) {
                assert!(close(*corner, b.evaluate(x, y, z)));
                assert!(b.contains_point(*corner, 1e-9));
            }
            // every edge joins two corners
            for (p, q) in b.edges() {
                assert!(c.iter().any(|&k| close(k, p)) && c.iter().any(|&k| close(k, q)));
            }
            // every face plane holds four corners and the other four lie on its inner side
            if b.intervals().iter().all(|i| i.length() > 0.0) {
                for plane in b.planes() {
                    let n = *plane.normal;
                    let on = c
                        .iter()
                        .filter(|&&k| n.dot(k - plane.point).abs() <= 1e-9)
                        .count();
                    assert_eq!(on, 4, "{b:?}");
                    assert!(c.iter().all(|&k| n.dot(k - plane.point) <= 1e-9));
                }
            }
        }
    }
}

// ----- boxes against boxes and lines ------------------------------------------------------

#[test]
fn union_expand_and_containment_are_monotone() {
    let mut rng = Rng::new(0xb8);
    for basis in [BoxBasis::AXES, turned()] {
        for _ in 0..CASES {
            let (a, b) = (random_box(&mut rng, basis), random_box(&mut rng, basis));
            let u = a.union(&b, basis).unwrap();
            assert!(a.is_contained_by(&u, 1e-9) && b.is_contained_by(&u, 1e-9));
            // containment is reflexive, and a bigger box holds what the smaller does
            assert!(a.is_contained_by(&a, 1e-9));
            let d = ri(&mut rng, 1, 4);
            let big = a.expanded(d).unwrap();
            assert!(a.is_contained_by(&big, 1e-9));
            for i in 0..3 {
                assert_eq!(
                    big.intervals()[i].length(),
                    a.intervals()[i].length() + 2.0 * d
                );
            }
            // union with a contained box changes nothing
            let again = u.union(&a, basis).unwrap();
            for i in 0..3 {
                assert!((again.intervals()[i].min() - u.intervals()[i].min()).abs() <= 1e-9);
                assert!((again.intervals()[i].max() - u.intervals()[i].max()).abs() <= 1e-9);
            }
        }
    }
}

#[test]
fn separated_axis_aligned_boxes_are_disjoint_and_touching_ones_are_not() {
    let mut rng = Rng::new(0xb9);
    for _ in 0..CASES {
        let a = random_box(&mut rng, BoxBasis::AXES);
        let axis = (rng.next_u64() % 3) as usize;
        let gap = ri(&mut rng, 0, 3);
        // b is a copy of a pushed along one axis clear of it by `gap`
        let shift = a.intervals()[axis].length() + gap;
        let mut ivs = *a.intervals();
        ivs[axis] = ivs[axis].translated(shift).unwrap();
        let b = PseudoBox::new(BoxBasis::AXES, ivs);
        assert_eq!(a.are_disjoint(&b), gap > 0.0, "{a:?} gap {gap}");
        assert_eq!(a.are_disjoint(&b), b.are_disjoint(&a));
        // overlapping boxes are never disjoint
        assert!(!a.are_disjoint(&a));
    }
}

#[test]
fn a_line_through_an_axis_aligned_box_is_in_it_where_a_scan_of_its_points_is() {
    let mut rng = Rng::new(0xba);
    let dirs = [-2.0, -1.0, 0.0, 0.5, 1.0, 2.0];
    for _ in 0..CASES {
        let b = random_box(&mut rng, BoxBasis::AXES);
        let p = pt(
            ri(&mut rng, -9, 9),
            ri(&mut rng, -9, 9),
            ri(&mut rng, -9, 9),
        );
        let d = Vec3::new(
            dirs[(rng.next_u64() % 6) as usize],
            dirs[(rng.next_u64() % 6) as usize],
            dirs[(rng.next_u64() % 6) as usize],
        );
        if d.length_squared() == 0.0 {
            assert!(b.intersect_line(p, d).is_err());
            continue;
        }
        let inside: Vec<f64> = (-320..=320)
            .map(|k| k as f64 / 16.0)
            .filter(|&t| b.contains_point(p + t * d, 0.0))
            .collect();
        match b.intersect_line(p, d).unwrap() {
            LineHit::Miss => assert!(inside.is_empty(), "{b:?} {p:?} {d:?}"),
            LineHit::Touch { t } => {
                assert!(b.contains_point(p + t * d, 1e-9));
                assert!(inside.len() <= 1);
            }
            LineHit::Through { enter, exit } => {
                let want: Vec<f64> = (-320..=320)
                    .map(|k| k as f64 / 16.0)
                    .filter(|&t| t >= enter - 1e-12 && t <= exit + 1e-12)
                    .collect();
                assert_eq!(inside, want, "{b:?} {p:?} {d:?} [{enter}, {exit}]");
            }
        }
    }
}

#[test]
fn a_line_through_a_turned_box_enters_and_leaves_on_its_surface() {
    let mut rng = Rng::new(0xbb);
    for _ in 0..CASES {
        let b = random_box(&mut rng, turned());
        if b.intervals().iter().any(|i| i.length() == 0.0) {
            continue;
        }
        // aim from outside at the centre: the line must pass through
        let centre = b.evaluate(0.5, 0.5, 0.5);
        let d = Vec3::new(ri(&mut rng, 1, 3), ri(&mut rng, -3, 3), ri(&mut rng, -3, 3));
        let p = centre - 20.0 * d;
        let LineHit::Through { enter, exit } = b.intersect_line(p, d).unwrap() else {
            panic!("a line through the centre misses {b:?}");
        };
        assert!(enter < exit);
        for t in [enter, exit] {
            let q = p + t * d;
            assert!(b.distance_to_point(q) <= 1e-9);
            // on the surface: some coordinate is at an end
            let c = turned().coordinates(q);
            assert!((0..3).any(|i| {
                let iv = b.intervals()[i];
                (c[i] - iv.min()).abs() <= 1e-9 || (c[i] - iv.max()).abs() <= 1e-9
            }));
        }
        let mid = p + ((enter + exit) / 2.0) * d;
        assert!(b.contains_point(mid, 1e-9));
    }
}

#[test]
fn axis_alignment_names_each_basis_vector_by_the_axis_it_runs_along() {
    let ex = BoxBasis::new(Vec3::Y, -Vec3::X, Vec3::Z).unwrap();
    let swapped = box_of(ex, [0.0; 3], [1.0, 2.0, 3.0]);
    let map = swapped.axis_map().unwrap();
    assert_eq!((map[0].axis, map[0].reversed), (Axis::Y, false));
    assert_eq!((map[1].axis, map[1].reversed), (Axis::X, true));
    assert_eq!((map[2].axis, map[2].reversed), (Axis::Z, false));
    // basis 0 (along y) spans [0, 1], basis 1 (against x) spans [0, 2] so x spans [-2, 0]:
    // the box circumscribed in the axes is the same set
    let c = swapped.circumscribing_extent().unwrap();
    assert_eq!(
        (
            c.x_min(),
            c.x_max(),
            c.y_min(),
            c.y_max(),
            c.z_min(),
            c.z_max()
        ),
        (-2.0, 0.0, 0.0, 1.0, 0.0, 3.0)
    );
    // a turned or skew basis is not axis aligned
    assert!(box_of(turned(), [0.0; 3], [1.0; 3]).axis_map().is_none());
    assert!(box_of(skew(), [0.0; 3], [1.0; 3]).axis_map().is_none());
    // a box aligned with itself maps each vector to itself
    let same = swapped.alignment_with(&swapped).unwrap();
    assert!(same.iter().all(|s| !s.reversed));
}

// ----- point sets -------------------------------------------------------------------------

fn set(pts: &[[f64; 3]]) -> PointSet {
    PointSet::new(pts.iter().map(|p| pt(p[0], p[1], p[2])).collect(), 1e-6).unwrap()
}

#[test]
fn a_point_set_classifies_and_measures_the_points_it_was_built_from() {
    // exact small cases, chosen so the answer is known without the code
    assert_eq!(
        PointSet::new(Vec::new(), 1e-6).unwrap().set_type(),
        PointSetType::Void
    );
    assert_eq!(set(&[[1.0, 2.0, 3.0]]).set_type(), PointSetType::PointSized);
    let line = set(&[
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [2.0, 2.0, 2.0],
        [4.0, 4.0, 4.0],
    ]);
    assert_eq!(line.set_type(), PointSetType::Linear);
    let plane = set(&[
        [0.0, 0.0, 2.0],
        [4.0, 0.0, 2.0],
        [4.0, 2.0, 2.0],
        [0.0, 2.0, 2.0],
    ]);
    assert_eq!(plane.set_type(), PointSetType::Planar);
    // the normal of the plane z = 2 is along z, either way round
    assert!((plane.normal().dot(Vec3::Z).abs() - 1.0).abs() <= EPS);
    let cloud = set(&[
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [0.0, 4.0, 0.0],
        [0.0, 0.0, 4.0],
        [1.0, 1.0, 1.0],
    ]);
    assert_eq!(cloud.set_type(), PointSetType::Scattered);
    // the centroid is the mean, and the axis-aligned box the min and max of each coordinate
    assert!(close(plane.centroid(), pt(2.0, 1.0, 2.0)));
    let bb = plane.bbox().unwrap();
    assert_eq!(
        (
            bb.x_min(),
            bb.x_max(),
            bb.y_min(),
            bb.y_max(),
            bb.z_min(),
            bb.z_max()
        ),
        (0.0, 4.0, 0.0, 2.0, 2.0, 2.0)
    );
    assert!(close(line.centroid(), pt(7.0 / 4.0, 7.0 / 4.0, 7.0 / 4.0)));
    // the frame is orthonormal
    for s in [&line, &plane, &cloud] {
        let [x, y, z] = s.frame();
        for (a, b) in [(x, y), (y, z), (z, x)] {
            assert!(a.dot(*b).abs() <= EPS);
        }
        for u in [x, y, z] {
            assert!((u.length() - 1.0).abs() <= EPS);
        }
    }
    // the line's x axis runs along the line
    let along = line.frame()[0].dot(Vec3::new(1.0, 1.0, 1.0).normalized().unwrap().as_vec());
    assert!((along.abs() - 1.0).abs() <= EPS);
}

#[test]
fn the_boxes_of_a_point_set_hold_every_point_and_the_tight_one_is_no_looser() {
    let mut rng = Rng::new(0xc1);
    for _ in 0..CASES {
        let n = 3 + (rng.next_u64() % 8) as usize;
        let pts: Vec<Point3> = (0..n)
            .map(|_| {
                pt(
                    ri(&mut rng, -9, 9),
                    ri(&mut rng, -9, 9),
                    ri(&mut rng, -9, 9),
                )
            })
            .collect();
        let s = PointSet::new(pts.clone(), 1e-6).unwrap();
        let bb = s.bbox().unwrap();
        assert_eq!(bb, Extent3d::hull(pts.iter().copied()).unwrap());
        let pb = s.pbox().unwrap();
        let tight = s.tight_pbox().unwrap();
        for p in &pts {
            assert!(pb.contains_point(*p, 1e-9));
            assert!(tight.contains_point(*p, 1e-9), "{tight:?} {p:?}");
        }
        // the centroid is the mean of the points
        let mean = pts.iter().fold(Vec3::ZERO, |a, p| a + p.to_vec()) / n as f64;
        assert!((s.centroid().to_vec() - mean).length() <= 1e-10);
        // tightening only rotates about the normal, so the thickness along it is unchanged and
        // the base area cannot grow
        assert!((tight.intervals()[2].length() - pb.intervals()[2].length()).abs() <= 1e-9);
        assert!(tight.xy_area() <= pb.xy_area() + 1e-9, "{tight:?} {pb:?}");
    }
}

/// The least base area over turns about `z`: the least-area rectangle has a side along a
/// hull edge, and every hull edge is the direction of some pair of points.
fn least_base_area(pts: &[Point3], z: Vec3) -> f64 {
    let [_, u, v] = z.make_unit_ortho_vectors(None).unwrap();
    let flat: Vec<(f64, f64)> = pts
        .iter()
        .map(|p| (p.to_vec().dot(*u), p.to_vec().dot(*v)))
        .collect();
    let mut best = f64::INFINITY;
    for a in &flat {
        for b in &flat {
            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
            let len = dx.hypot(dy);
            if len == 0.0 {
                continue;
            }
            let (ex, ey) = (dx / len, dy / len);
            let along = flat.iter().map(|q| q.0 * ex + q.1 * ey);
            let across = flat.iter().map(|q| q.1 * ex - q.0 * ey);
            let span = |it: &mut dyn Iterator<Item = f64>| {
                let (lo, hi) = it.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                });
                hi - lo
            };
            best = best.min(span(&mut along.clone()) * span(&mut across.clone()));
        }
    }
    best
}

#[test]
fn a_tight_box_has_the_least_base_area_of_any_turn_about_its_normal() {
    let mut rng = Rng::new(0xc2);
    for case in 0..CASES {
        let n = 3 + (rng.next_u64() % 10) as usize;
        // half the sets planar in a tilted plane, half scattered
        let planar = case % 2 == 0;
        let pts: Vec<Point3> = (0..n)
            .map(|_| {
                let (a, b) = (ri(&mut rng, -9, 9), ri(&mut rng, -9, 9));
                let c = if planar { 0.0 } else { ri(&mut rng, -9, 9) };
                pt(a + 0.5 * b, b - 0.25 * c, 2.0 * a + c)
            })
            .collect();
        let s = PointSet::new(pts.clone(), 1e-6).unwrap();
        let tight = s.tight_pbox().unwrap();
        assert!(pts.iter().all(|&p| tight.contains_point(p, 1e-9)));
        let want = least_base_area(&pts, tight.basis().vectors()[2]);
        let got = tight.xy_area();
        assert!(
            (got - want).abs() <= 1e-9 * (1.0 + want),
            "{:?}: tight {got}, least {want}",
            s.set_type()
        );
    }
}

#[test]
fn a_planar_rectangle_turned_in_its_plane_has_the_rectangle_as_its_tight_box() {
    turned_rectangle();
}

fn turned_rectangle() {
    // a w by h rectangle laid in the plane z = 3, its sides along (0.6, 0.8) and (-0.8, 0.6)
    let (w, h) = (5.0, 2.0);
    let (u, v) = ((0.6, 0.8), (-0.8, 0.6));
    let corner = |a: f64, b: f64| pt(1.0 + a * u.0 + b * v.0, -2.0 + a * u.1 + b * v.1, 3.0);
    let pts = vec![
        corner(0.0, 0.0),
        corner(w, 0.0),
        corner(w, h),
        corner(0.0, h),
    ];
    let s = PointSet::new(pts.clone(), 1e-6).unwrap();
    assert_eq!(s.set_type(), PointSetType::Planar);
    let tight = s.tight_pbox().unwrap();
    assert!(pts.iter().all(|&p| tight.contains_point(p, 1e-9)));
    let area = tight.xy_area();
    // never smaller than the rectangle it holds, never larger than the axis-aligned box
    let bb = s.bbox().unwrap();
    assert!(area >= w * h - 1e-9);
    assert!(area <= bb.x_length() * bb.y_length() + 1e-9);
    assert!(
        (area - w * h).abs() <= 1e-9,
        "tight base area {area}, rectangle {}",
        w * h
    );
    // a box about a given normal holds the points and is as thick as the set is along it
    let about = s.tight_pbox_about(UnitVec3::Z).unwrap();
    assert!(pts.iter().all(|&p| about.contains_point(p, 1e-9)));
    assert!(about.intervals()[2].length() <= 1e-9);
}

// ----- closed loops -----------------------------------------------------------------------

/// The shoelace sum of an integer polygon in the plane z = 0.
fn shoelace(poly: &[(i64, i64)]) -> f64 {
    let n = poly.len();
    let twice: i64 = (0..n)
        .map(|i| {
            let (a, b) = (poly[i], poly[(i + 1) % n]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum();
    twice as f64 / 2.0
}

/// Whether `(x, y)` is on the segment `a b`, for integer data and rational `x`, `y`.
fn on_segment(a: (i64, i64), b: (i64, i64), x: f64, y: f64) -> bool {
    let cross = (b.0 - a.0) as f64 * (y - a.1 as f64) - (b.1 - a.1) as f64 * (x - a.0 as f64);
    cross == 0.0
        && x >= (a.0.min(b.0)) as f64
        && x <= (a.0.max(b.0)) as f64
        && y >= (a.1.min(b.1)) as f64
        && y <= (a.1.max(b.1)) as f64
}

/// Even-odd crossing count of a ray to +x from `(x, y)`, with `y` never at a vertex height.
fn crossings(poly: &[(i64, i64)], x: f64, y: f64) -> bool {
    let n = poly.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + 1) % n]);
        if (a.1 as f64 > y) != (b.1 as f64 > y) {
            let at = a.0 as f64 + (y - a.1 as f64) * (b.0 - a.0) as f64 / (b.1 - a.1) as f64;
            if at > x {
                inside = !inside;
            }
        }
    }
    inside
}

fn loop_of(poly: &[(i64, i64)]) -> PointLoop {
    let pts = poly
        .iter()
        .map(|&(x, y)| pt(x as f64, y as f64, 0.0))
        .collect();
    PointLoop::new(PointSet::with_normal(pts, 1e-9, UnitVec3::Z))
}

#[test]
fn a_loops_area_is_the_shoelace_sum_and_flips_sign_with_its_direction() {
    // the 2 by 2 square: area 4, counter-clockwise positive
    let square = [(0, 0), (2, 0), (2, 2), (0, 2)];
    assert!((loop_of(&square).area() - 4.0).abs() <= 1e-12);
    let mut rng = Rng::new(0xd1);
    for _ in 0..CASES {
        // a star-shaped polygon: vertices at increasing angle, random integer radii, so it
        // never crosses itself
        let n = 3 + (rng.next_u64() % 6) as usize;
        let poly: Vec<(i64, i64)> = (0..n)
            .map(|i| {
                let r = ri(&mut rng, 2, 9) as i64;
                // axis and diagonal directions only: exact integers
                let dirs = [
                    (1, 0),
                    (1, 1),
                    (0, 1),
                    (-1, 1),
                    (-1, 0),
                    (-1, -1),
                    (0, -1),
                    (1, -1),
                ];
                let d = dirs[i * 8 / n];
                (d.0 * r, d.1 * r)
            })
            .collect();
        let want = shoelace(&poly);
        let got = loop_of(&poly).area();
        assert!((got - want).abs() <= 1e-9, "{poly:?}: {got} vs {want}");
        let rev: Vec<_> = poly.iter().rev().copied().collect();
        assert!((loop_of(&rev).area() + want).abs() <= 1e-9);
        // a translation does not change it
        let moved: Vec<_> = poly.iter().map(|&(x, y)| (x + 7, y - 3)).collect();
        assert!((loop_of(&moved).area() - want).abs() <= 1e-9);
    }
    // no points, no area
    assert_eq!(
        PointLoop::new(PointSet::with_normal(Vec::new(), 1e-9, UnitVec3::Z)).area(),
        0.0
    );
}

#[test]
fn a_loops_containment_matches_a_crossing_count_and_a_scan_of_its_edges() {
    // a non-convex polygon (an L) and a bow-free pentagon with integer corners
    let polys: [&[(i64, i64)]; 3] = [
        &[(0, 0), (4, 0), (4, 2), (2, 2), (2, 4), (0, 4)],
        &[(0, 0), (6, 0), (6, 3), (3, 6), (0, 3)],
        &[(1, 1), (7, 2), (5, 5), (2, 7)],
    ];
    for poly in polys {
        let l = loop_of(poly);
        let n = poly.len();
        // quarter-integer grid; heights nudged off the vertices' so the crossing count is clean
        for ix in -4..=36 {
            for iy in -4..=36 {
                let (x, y) = (ix as f64 / 4.0, iy as f64 / 4.0);
                let on = (0..n).any(|i| on_segment(poly[i], poly[(i + 1) % n], x, y));
                let got = l.containment(pt(x, y, 0.0));
                if on {
                    assert_eq!(got, PointContainment::OnBoundary, "{poly:?} ({x}, {y})");
                } else {
                    let want = crossings(poly, x, y + 1.0 / 1024.0);
                    // the nudge may cross an edge only where the point is within 1/1024 of one;
                    // quarter grid points are never that close unless they are on it
                    let want = if want {
                        PointContainment::Inside
                    } else {
                        PointContainment::Outside
                    };
                    assert_eq!(got, want, "{poly:?} ({x}, {y})");
                }
            }
        }
    }
}
