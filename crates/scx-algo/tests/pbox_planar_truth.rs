// Written for solidcorex. Apache-2.0.
//! The plane of a flat pseudo box, a box projected flat, and boxes of different bases that are
//! apart or not (research 81 §40, TP-geom-a). A box with some interval a hair
//! thick lies in a plane; the normal that `planar` gives must be square to every basis
//! direction the box extends along, and must run along a flat one. The closed form is the
//! geometry of the box itself: no number is read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use scx_algo::pseudo_box::{BoxBasis, Projection, PseudoBox};
use scx_base::hash::Rng;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// An orthonormal basis that is on no world axis: the columns of a rotation.
fn turned() -> BoxBasis {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    BoxBasis::new(
        Vec3::new(s, 0.0, -s),
        Vec3::new(0.5, s, 0.5),
        Vec3::new(0.5, -s, 0.5),
    )
    .unwrap()
}

/// Every set of flat intervals, the flat ones a hair thick (below the box's scaled zero) and the
/// others a unit or more across: the box is planar exactly when some interval is flat, and its
/// normal is square to each basis vector the box extends along, so it lies in the span of the
/// flat ones.
#[test]
fn the_normal_of_a_flat_box_is_square_to_every_direction_it_extends_along() {
    let basis = turned();
    let b = basis.vectors();
    let flat = Extent1d::spanning(0.5, 0.5 + 1e-15).unwrap();
    let wide = Extent1d::spanning(-1.0, 2.0).unwrap();
    for mask in 0..8_u32 {
        let flats: Vec<usize> = (0..3).filter(|i| mask >> i & 1 == 1).collect();
        let ivl = [0, 1, 2].map(|i| if flats.contains(&i) { flat } else { wide });
        let planar = PseudoBox::new(basis, ivl).planar(EFF_ZERO);
        assert_eq!(planar.is_some(), !flats.is_empty(), "flat {flats:?}");
        let Some(planar) = planar else { continue };
        let n = planar.normal.normalized().unwrap();
        for (i, v) in b.iter().enumerate() {
            if !flats.contains(&i) {
                assert!(n.dot(*v).abs() <= 1e-12, "flat {flats:?}: along basis {i}");
            }
        }
        // It runs along one flat direction: the others have nothing of it.
        let along: Vec<usize> = (0..3)
            .filter(|&i| (n.dot(b[i]).abs() - 1.0).abs() <= 1e-12)
            .collect();
        assert_eq!(along.len(), 1, "flat {flats:?}");
        assert!(flats.contains(&along[0]), "flat {flats:?}: along {along:?}");
        // The centre plane holds the box's centre.
        assert!(
            (planar.point - PseudoBox::new(basis, ivl).evaluate(0.5, 0.5, 0.5)).length() <= 1e-12
        );
    }
}

fn box_of(basis: BoxBasis, lo: [f64; 3], hi: [f64; 3]) -> PseudoBox {
    PseudoBox::new(
        basis,
        [0, 1, 2].map(|i| Extent1d::spanning(lo[i], hi[i]).unwrap()),
    )
}

/// A parallel projection onto a plane through `point` takes each corner to its foot on the
/// plane, `c - ((c - point) . n) n`; the projected box lies in the plane and holds every foot.
/// Along z onto the z = 0 plane the feet of `[0,2] x [0,3] x [0,4]` are the rectangle
/// `[0,2] x [0,3]`.
#[test]
fn a_box_projected_in_parallel_is_flat_in_the_plane_and_holds_the_feet_of_its_corners() {
    let flat = box_of(BoxBasis::AXES, [0.0; 3], [2.0, 3.0, 4.0])
        .project_to_plane(&Projection::Parallel {
            point: Point3::ORIGIN,
            normal: Vec3::Z.normalized().unwrap(),
        })
        .unwrap();
    assert!(flat.planar(EPS).is_some());
    for c in flat.corners() {
        assert!(c.z.abs() <= 1e-12 && (-1e-12..=2.0 + 1e-12).contains(&c.x));
        assert!((-1e-12..=3.0 + 1e-12).contains(&c.y));
    }
    assert!(flat.volume().abs() <= 1e-12);
    for basis in [BoxBasis::AXES, turned()] {
        let b = box_of(basis, [-1.0, 0.5, -2.0], [2.0, 3.0, 1.5]);
        for (n, p0) in [
            (Vec3::new(1.0, 2.0, 2.0), Point3::new(0.0, 0.0, 0.0)),
            (Vec3::new(0.0, -1.0, 1.0), Point3::new(1.0, 2.0, 3.0)),
        ] {
            let n = n.normalized().unwrap();
            let proj = b
                .project_to_plane(&Projection::Parallel {
                    point: p0,
                    normal: n,
                })
                .unwrap();
            for c in b.corners() {
                let foot = c - n.as_vec() * (c - p0).dot(*n);
                assert!(proj.contains_point(foot, 1e-9), "{foot:?}");
            }
            for c in proj.corners() {
                assert!((c - p0).dot(*n).abs() <= 1e-9, "{c:?} off the plane");
            }
        }
    }
}

const EPS: f64 = 1e-11;

/// Boxes of different bases: one pushed clear of the other along a face normal of the first is
/// disjoint, from either side; one holding the other's centre is not. (A box of another basis
/// that is in the way of no face plane is not shown disjoint: `are_disjoint` is only a
/// sufficient test, so the second half is for boxes that really share points.)
#[test]
fn boxes_of_different_bases_apart_along_a_face_normal_are_disjoint() {
    let a = box_of(turned(), [0.0; 3], [1.0; 3]);
    let [b0, b1, b2] = turned().vectors();
    for dir in [b0, b1, b2, -b0, -b1, -b2] {
        let centre = (Vec3::ZERO + dir * 5.0).to_point();
        let lo = [centre.x - 0.5, centre.y - 0.5, centre.z - 0.5];
        let hi = [centre.x + 0.5, centre.y + 0.5, centre.z + 0.5];
        let b = box_of(BoxBasis::AXES, lo, hi);
        assert!(a.are_disjoint(&b), "{dir:?}");
        assert!(b.are_disjoint(&a), "{dir:?}");
    }
    // Sharing the first box's centre, or a corner, they meet.
    let mid = a.evaluate(0.5, 0.5, 0.5);
    for p in [mid, a.corners()[0]] {
        let b = box_of(
            BoxBasis::AXES,
            [p.x - 0.5, p.y - 0.5, p.z - 0.5],
            [p.x + 0.5, p.y + 0.5, p.z + 0.5],
        );
        assert!(!a.are_disjoint(&b) && !b.are_disjoint(&a), "{p:?}");
    }
}

fn random_vec(rng: &mut Rng, size: f64) -> Vec3 {
    Vec3::new(
        rng.next_signed_unit() * size,
        rng.next_signed_unit() * size,
        rng.next_signed_unit() * size,
    )
}

fn random_frame(rng: &mut Rng) -> [UnitVec3; 3] {
    let (x, y) = (random_vec(rng, 1.0), random_vec(rng, 1.0));
    x.make_unit_ortho_vectors(Some(y)).unwrap()
}

/// The box of `basis` about `c` with the half sizes `half`.
fn box_about(basis: BoxBasis, c: Point3, half: [f64; 3]) -> PseudoBox {
    let at = basis.coordinates(c);
    box_of(
        basis,
        [0, 1, 2].map(|i| at[i] - half[i]),
        [0, 1, 2].map(|i| at[i] + half[i]),
    )
}

/// Two flat boxes in one plane with the same centre cross at each distance from the origin.
/// The second box is disjoint after a move of 5 in the plane (the half diagonals have a sum
/// of 4.48) if a face normal shows the gap: a move of 5 along the first box's short side
/// clears its half size 1 and the other's half diagonal 2.24.
#[test]
fn flat_boxes_that_cross_far_from_the_origin_are_not_disjoint() {
    let mut rng = Rng::new(0xfa2);
    for size in [1.0, 1e2, 1e4, 1e5, 1e7] {
        for case in 0..2000 {
            let c = random_vec(&mut rng, size).to_point();
            let [e, f, _] = random_frame(&mut rng);
            let mut flat = || {
                let (p, q) = (random_vec(&mut rng, 1.0), random_vec(&mut rng, 1.0));
                let [x, y, z] = (*e * p.x + *f * p.y)
                    .make_unit_ortho_vectors(Some(*e * q.x + *f * q.y))
                    .unwrap();
                BoxBasis::new(*x, *y, *z).unwrap()
            };
            let (p, q) = (flat(), flat());
            let half = [1.0, 2.0, 0.0];
            let (a, b) = (box_about(p, c, half), box_about(q, c, half));
            assert!(
                !a.are_disjoint(&b) && !b.are_disjoint(&a),
                "size {size}, case {case}: {a:?} {b:?}"
            );
            let away = box_about(q, c + p.vectors()[0] * 5.0, half);
            assert!(
                a.are_disjoint(&away) && away.are_disjoint(&a),
                "size {size}, case {case}: {a:?} {away:?}"
            );
        }
    }
}

/// The limit near the origin is `EFF_ZERO`. Boxes whose ends overflow in the sums are not
/// known to be disjoint.
#[test]
fn a_small_gap_near_the_origin_is_told_and_an_overflow_is_not() {
    let a = box_of(BoxBasis::AXES, [-1.0; 3], [0.0, 1.0, 1.0]);
    let at = |gap: f64| box_of(BoxBasis::AXES, [gap, -1.0, -1.0], [1.0; 3]);
    assert!(a.are_disjoint(&at(1.5 * EFF_ZERO)) && at(1.5 * EFF_ZERO).are_disjoint(&a));
    assert!(!a.are_disjoint(&at(0.5 * EFF_ZERO)) && !a.are_disjoint(&at(0.0)));
    for basis in [BoxBasis::AXES, turned()] {
        let low = box_of(basis, [-1.7e308; 3], [-1.6e308; 3]);
        let high = box_of(basis, [1.6e308; 3], [1.7e308; 3]);
        assert!(!low.are_disjoint(&high) && !high.are_disjoint(&low));
    }
}

/// A box whose basis is a cycle of the axes puts each interval on its own basis vector's axis:
/// basis `[y, z, x]` with `x` along the third interval. Closed form: x spans the third interval,
/// y the first, z the second. Controls: the identity and a sign flip (`x` and `z` reversed, so
/// their intervals negate).
#[test]
fn a_cycled_basis_puts_each_interval_on_its_own_axis() {
    use scx_num::vector3d::Axis;
    let ivl = |a: f64, b: f64| Extent1d::spanning(a, b).unwrap();
    let ivs = [ivl(1.0, 2.0), ivl(3.0, 5.0), ivl(-7.0, -6.0)];
    let cases = [
        (
            [Vec3::Y, Vec3::Z, Vec3::X],
            [Axis::Y, Axis::Z, Axis::X],
            [false; 3],
            [(-7.0, -6.0), (1.0, 2.0), (3.0, 5.0)],
        ),
        (
            [Vec3::X, Vec3::Y, Vec3::Z],
            [Axis::X, Axis::Y, Axis::Z],
            [false; 3],
            [(1.0, 2.0), (3.0, 5.0), (-7.0, -6.0)],
        ),
        (
            [-Vec3::X, Vec3::Y, -Vec3::Z],
            [Axis::X, Axis::Y, Axis::Z],
            [true, false, true],
            [(-2.0, -1.0), (3.0, 5.0), (6.0, 7.0)],
        ),
    ];
    for (basis, axes, reversed, want) in cases {
        let b = PseudoBox::new(BoxBasis::new(basis[0], basis[1], basis[2]).unwrap(), ivs);
        let map = b.axis_map().unwrap();
        for i in 0..3 {
            assert_eq!(
                (map[i].axis, map[i].reversed),
                (axes[i], reversed[i]),
                "{basis:?} {i}"
            );
        }
        let e = b.circumscribing_extent().unwrap();
        assert_eq!(
            [
                (e.x_min(), e.x_max()),
                (e.y_min(), e.y_max()),
                (e.z_min(), e.z_max())
            ],
            want,
            "{basis:?}"
        );
    }
}
