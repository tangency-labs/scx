// Written for solidcorex. Apache-2.0.
//! A straight side of a profile turned about an axis (row `PF7446`): when it is laid on a plane
//! instead of the cone it turns, and what that does to the volume.
//!
//! **The rule, one for the sweep and the revolve.** A side whose ends' heights along the axis
//! agree within the resolution turns the plane square to the axis at its middle height
//! ([`lies_flat`]). That plane is nowhere farther from the true wall than half the rise, so what
//! it leaves out or fills is thinner than the resolution at every point; it is recorded on the
//! body with the volume it can hold ([`flattened`]), as every feature that thin is.
//!
//! **Nothing is recorded only where the side is proved square to the axis.** The revolve reads the
//! profile's own numbers: heights that are one number. The sweep decides it exactly from the drawn
//! segment and the axes it is placed by ([`square_to`]), where the path's turns before the bend
//! keep the axis in place ([`level`]). A side not proved square records what its rise can be, that
//! rise and its rounding: how far its places round is no proof that it does not rise.
//!
//! **Why not the cone at every rise.** A cone carries its half-angle, and beside a right angle one
//! rounding of it moves a rim by about `width^2 eps / rise`: past the resolution for a rise of
//! 1e-6 over 400. From the resolution up the cone is carried, and is the wall.

use scx_brep::op::{Removal, Removed};
use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::frames::Piece;

/// Whether a side whose ends stand at `ha` and `hb` along the axis turns the plane at its middle
/// height: they agree within `zone`.
pub(crate) fn lies_flat(ha: f64, hb: f64, zone: f64) -> bool {
    (ha - hb).abs() <= zone
}

/// Whether the straight side drawn from `a` to `b` in a plane's axes `x` and `y` is square to
/// `axis`, proved: its exact component along it is 0. The three are taken as given; `x` and `y`
/// are square to each other by construction, so `axis` along one of them has no part along the
/// other, whatever their rounded components say.
pub(crate) fn square_to([a, b]: [Point2; 2], [x, y]: [Vec3; 2], axis: Vec3) -> bool {
    let same = |v: Vec3| v == axis || v == axis * -1.0;
    let (dx, dy) = (
        Expansion::difference(b.x, a.x),
        Expansion::difference(b.y, a.y),
    );
    if same(x) {
        return dx.sign() == 0;
    }
    if same(y) {
        return dy.sign() == 0;
    }
    (dx.mul(&dot(x, axis))).add(&dy.mul(&dot(y, axis))).sign() == 0
}

/// `a . b`, exactly.
pub(crate) fn dot(a: Vec3, b: Vec3) -> Expansion {
    let of = |p: f64, q: f64| Expansion::of(p).mul(&Expansion::of(q));
    of(a.x, b.x).add(&of(a.y, b.y)).add(&of(a.z, b.z))
}

/// Whether the turns of a path along `before` leave `axis` where it is, proved: each piece is a
/// line square to it or an arc about it, so every turn, a corner's too, is one about `axis`. What
/// is drawn at the path's start then stands along `axis` after them as it did there.
pub(crate) fn level<'a>(before: impl IntoIterator<Item = &'a Piece>, axis: Vec3) -> bool {
    before.into_iter().all(|p| match *p {
        Piece::Line { from, to } => {
            let along = |q: Point3| dot(q - Point3::ORIGIN, axis);
            along(to).sub(&along(from)).sign() == 0
        }
        Piece::Arc { axis: a, .. } => a.as_vec() == axis || a.as_vec() == axis * -1.0,
        Piece::Helix { .. } => false,
    })
}

/// The distances of `points` from the origin added up: the size [`flattened`] rounds by.
pub(crate) fn sizes(points: &[Point3]) -> f64 {
    points.iter().map(|&p| (p - Point3::ORIGIN).length()).sum()
}

/// What laying the side from `a` to `b` on the plane at its middle height leaves out or fills,
/// turned through `theta` about the line through `foot` along the unit `axis`. The caller asks it
/// of a side not proved square to the axis. `size` is what its places are made of added up: each is
/// within `gamma_8` of it.
///
/// Of rise `h`, `R` from the axis at its farther end and `l` across it, the side stands
/// `h |t - 1/2|` off the plane at the fraction `t` along it. What lies between them holds at most
/// `theta R l h` times the integral of `|t - 1/2|`, a quarter. That is of what lies above the plane
/// and below it added, not one less the other, so it still bounds the change to a body that later
/// loses a part of the wall. The body's own change is the difference, `theta h l^2 / 12`. Every
/// length is taken wider by the rounding of the places it is read from, and the plane's own height
/// is rounded too, which moves it by that much over the whole area.
pub(crate) fn flattened(
    [a, b]: [Point3; 2],
    (foot, axis): (Point3, Vec3),
    theta: f64,
    size: f64,
) -> Removed {
    let (va, vb) = (a - foot, b - foot);
    let (ha, hb) = (va.dot(axis), vb.dot(axis));
    let rounding = gamma(8) * size;
    let rise = (ha - hb).abs();
    let (wa, wb) = (va - axis * ha, vb - axis * hb);
    let far = wa.length().max(wb.length()) + rounding;
    let area = theta.abs() * far * ((wa - wb).length() + rounding) * (1.0 + gamma(8));
    Removed {
        how: Removal::Collapsed,
        area,
        bound: area * (0.25 * (rise + rounding) + rounding) * (1.0 + gamma(8)),
    }
}

/// What putting an end of a side `e` from the axis on it leaves out or fills, turned through
/// `theta`: the side's farther end is `far` from the axis, and its ends `high` apart along it.
/// `None` where the end stood on the axis (`e` 0), or the side is square to it (`high` 0): each 0
/// is the caller's proof, not a rounding.
///
/// The side moves towards the axis by at most `e`, at most `far` from the axis, over the height
/// between its ends: `theta e far high`.
pub(crate) fn onto_axis(e: f64, far: f64, high: f64, theta: f64) -> Option<Removed> {
    if e == 0.0 || high == 0.0 {
        return None;
    }
    let area = theta.abs() * far * high.abs() * (1.0 + gamma(8));
    Some(Removed {
        how: Removal::Collapsed,
        area,
        bound: area * e * (1.0 + gamma(8)),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::Frame;

    const AXIS: (Point3, Vec3) = (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));

    /// The record holds what a part of the wall loses, not only the whole: the outer half's
    /// change, `theta h` times the integral of `(r - m) r / l` from the middle `m` out, is more
    /// than the whole wall's.
    #[test]
    fn a_flattened_sides_record_holds_each_halfs_change() {
        for (near, far, rise) in [(1.0, 42.0, 9e-6), (1.0, 402.0, 1e-6), (400.0, 442.0, 9e-6)] {
            let r = flattened(
                [Point3::new(near, 0.0, 0.0), Point3::new(far, 0.0, rise)],
                AXIS,
                2.0,
                near + far,
            );
            let (l, m) = (far - near, 0.5 * (near + far));
            let whole = 2.0 * rise * l * l / 12.0;
            let half = 2.0 * rise / l * (l * l * l / 24.0 + m * l * l / 8.0);
            assert!(whole <= r.bound && half <= r.bound, "{whole} {half} {r:?}");
            assert!(r.bound <= 4.0 * half, "{half} {r:?}");
        }
    }

    /// Square to the axis is an exact answer: one unit in the last place of one end is a rise,
    /// however far the other numbers stand; and an axis that is one of the section's own is square
    /// to the other, though their rounded components' product is not 0.
    #[test]
    fn a_side_is_square_to_the_axis_only_exactly() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let a = Point2::new(1.0, 0.1);
        assert!(square_to([a, Point2::new(42.0, 0.1)], [x, y], y));
        let b = Point2::new(42.0, 0.1_f64.next_up());
        assert!(!square_to([a, b], [x, y], y));
        let far = [
            Point2::new(65536.0, 0.0),
            Point2::new(1.0, 1.0 / 34_359_738_368.0),
        ];
        assert!(!square_to(far, [x, y], y * -1.0));
        assert!(square_to([a, Point2::new(1.0, 7.0)], [x, y], x));
        // a skew plane's axes, as its frame rounds them
        let skew = Frame::new(
            Point3::ORIGIN,
            Vec3::new(-0.3, 0.7, 0.2),
            Vec3::new(1.0, 1.0, 0.3),
        )
        .unwrap();
        let (x, y) = (skew.x().as_vec(), skew.y().as_vec());
        assert!(dot(x, y).sign() != 0);
        assert!(square_to([a, Point2::new(42.0, 0.1)], [x, y], y));
        assert!(!square_to([a, b], [x, y], y));
        assert!(lies_flat(0.0, 1e-5, 1e-5) && !lies_flat(0.0, 1.1e-5, 1e-5));
    }

    /// The turns before a bend keep its axis where they are about it, and only there.
    #[test]
    fn a_path_about_one_axis_keeps_it() {
        let at = |x, y, z| Point3::new(x, y, z);
        let line = |to| Piece::Line {
            from: Point3::ORIGIN,
            to,
        };
        let arc = |n: Vec3| Piece::Arc {
            centre: Point3::ORIGIN,
            axis: n.normalized().unwrap(),
            start: at(1.0, 0.0, 0.0),
            angle: 1.0,
        };
        let z = Vec3::new(0.0, 0.0, 1.0);
        assert!(level(&[line(at(3.0, 0.1, 0.0)), arc(z), arc(z * -1.0)], z));
        assert!(!level(&[line(at(3.0, 0.1, 1e-300))], z));
        assert!(!level(&[arc(Vec3::new(0.0, 1.0, 0.0))], z));
    }

    /// A tip `e` from the axis put on it: the ring between the two sides, exactly.
    #[test]
    fn a_tip_put_on_the_axis_records_what_it_gains() {
        for (e, far) in [(3e-6, 1.0), (1.0 / 134_217_728.0, 402.0)] {
            let r = onto_axis(e, far, 3.0, 1.0).unwrap();
            // the frustum's sector less the cone's: h / 6 (e^2 + e R)
            let gained = 3.0 / 6.0 * (e * e + e * far);
            assert!(
                gained <= r.bound && r.bound <= 7.0 * gained,
                "{gained} {r:?}"
            );
        }
        assert!(onto_axis(0.0, 1.0, 3.0, 1.0).is_none());
        assert!(onto_axis(3e-6, 1.0, 0.0, 1.0).is_none());
    }
}
