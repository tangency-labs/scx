// Written for solidcorex. Apache-2.0.
//! Whether a blend's section lies behind a plane (row `PF7319`): the curve the net is made of,
//! whatever its kind, bounded by its own homogeneous control points.
//!
//! The plane may stand at any lean to the spine. A station's centre lies in the spine's normal
//! plane, but the feet need not, so a section's own plane is the one of its radii: the control
//! points hold it without its being named, in either order of the feet.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{Hom, Layout, OFF_LINES, exact_controls, section_controls, station_solved_on};
use crate::blend::section::SectionMemo;
use crate::blend::{Blend, Station};

/// The most times a section's piece is halved to show it behind the plane. A piece's control
/// points close on it fourfold with each halving: after ten they stand off an arc of radius
/// `r` by less than `1e-6 r`.
const HALVINGS: usize = 10;

/// The Taylor coefficients of the station taken: a touch circle's centre is read by the
/// centre's first derivative along the spine.
const ORDER: usize = 2;

impl Blend {
    /// Whether the whole section at `s` lies behind the plane through `plane.0` with the
    /// outward normal `plane.1`, of any length, by more than `clear`: its control points in `f64`, which
    /// proves nothing of a stretch of the run. At a knot of the spine it is the section above it: one
    /// round's two sides differ there by no more than the tolerance (row `PF6966`).
    #[must_use]
    pub fn section_behind(&self, s: &Station, plane: (Point3, Vec3<Ivl>), clear: f64) -> bool {
        let layout = self.halved_layout();
        let near = s.near();
        let mut memo = SectionMemo::new();
        let Ok(q) = section_controls(self, layout, &near, Approach::Above, &mut memo) else {
            return false;
        };
        let q: Vec<_> = q.iter().map(|h| h.map(Ivl::from)).collect();
        behind(&q, layout, Vec3::new(0.0, 0.0, 0.0), plane, clear)
    }

    /// [`Blend::section_behind`] shown of the section at every `t` of `over` on the one branch
    /// of stations through `mid` and `ends` ([`Blend::centre_over`]). `false` where that
    /// branch, or the section's control points over it, are not enclosed: a Gⁿ section on a
    /// NURBS support, or radii that may be opposite.
    #[must_use]
    pub fn section_behind_over(
        &self,
        over: [f64; 2],
        mid: &Station,
        ends: [&Station; 2],
        plane: (Point3, Vec3<Ivl>),
        clear: f64,
    ) -> bool {
        let Some((ts, x, ov)) = self.stretch(over, mid, ends) else {
            return false;
        };
        let layout = self.halved_layout();
        let order = match layout {
            Layout::Smooth(_) => super::KNOT_ORDER,
            _ => ORDER,
        };
        let o = mid.centre() - Point3::ORIGIN;
        station_solved_on(self, ts, Approach::Above, x, OFF_LINES, &ov, order)
            .and_then(|sol| exact_controls(self, layout, &sol, o, &mut SectionMemo::new()).ok())
            .is_some_and(|q| {
                let q: Vec<_> = q.iter().map(|h| h.map(|c| c.at(0))).collect();
                behind(&q, layout, o, plane, clear)
            })
    }

    /// The net's form, a circle in its two halves: they hold at any angle short of a half turn.
    fn halved_layout(&self) -> Layout {
        match self.layout() {
            Layout::Arc => Layout::TwoArcs,
            other => other,
        }
    }
}

/// Whether the section of the homogeneous control points `q` about `o`, for every value they
/// hold, lies behind the plane by more than `clear`: its height over the plane moved back by
/// `clear` is below zero, and its weight above it. Heights are taken times the normal's length.
fn behind(
    q: &[Hom<Ivl>],
    layout: Layout,
    o: Vec3,
    (origin, out): (Point3, Vec3<Ivl>),
    clear: f64,
) -> bool {
    let base = (o.map(Ivl::from) - (origin - Point3::ORIGIN).map(Ivl::from)).dot(out)
        + Ivl::from(clear) * out.norm();
    let zero = Ivl::from(0.0);
    let height: Vec<Ivl> = q
        .iter()
        .map(|&[x, y, z, w]| Vec3::new(x, y, z).dot(out) + w * base)
        .collect();
    let weight: Vec<Ivl> = q.iter().map(|h| zero - h[3]).collect();
    // the first and last control points of each piece down the section
    let pieces: &[[usize; 2]] = if layout == Layout::TwoArcs {
        &[[0, 2], [2, 4]]
    } else {
        &[[0, layout.controls() - 1]]
    };
    [&height, &weight].into_iter().all(|c| {
        pieces
            .iter()
            .all(|&[a, b]| c.get(a..=b).is_some_and(|c| below_zero(c, HALVINGS)))
    })
}

/// Whether the Bézier polynomial of coefficients `c` is shown below zero on `[0, 1]` in at
/// most `halvings` halvings.
fn below_zero(c: &[Ivl], halvings: usize) -> bool {
    if c.iter().all(|x| x.hi < 0.0) {
        return true;
    }
    // an end's coefficient is the polynomial's own value there
    let ends = [c.first(), c.last()];
    if halvings == 0 || !ends.into_iter().flatten().all(|x| x.hi < 0.0) {
        return false;
    }
    let (mut left, mut right, mut row) = (Vec::new(), Vec::new(), c.to_vec());
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        left.push(a);
        right.push(b);
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(&a, &b)| (a + b) * Ivl::from(0.5))
            .collect();
    }
    right.reverse();
    below_zero(&left, halvings - 1) && below_zero(&right, halvings - 1)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::super::{Circle, Feet, controls};
    use super::*;
    use crate::{Plane, Surface};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;

    fn unit_ball(feet: [Vec3; 2]) -> Feet<Ivl> {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        Feet {
            f: feet.map(|f| f.map(Ivl::from)),
            c: zero.map(Ivl::from),
            r: Ivl::from(1.0),
            m: feet.map(|f| (-f).map(Ivl::from)),
            vanishes: false,
            circle: Circle::Great,
        }
    }

    /// The unit ball at the origin on feet `(a, 0, a)` and `(0, a, a)`, a spine along `z`: the
    /// arc's middle `(1, 1, 2) / sqrt(6)` stands `2.4 / sqrt(6) = 0.979796` along
    /// `(0.2, 0.2, 1)`, both feet `1.2 a = 0.848528` and the arc's nearest place in the plane
    /// square to `z` much less. A plane between the feet and the middle cuts the arc; one past
    /// the middle clears it by the difference.
    #[test]
    fn an_arc_leaning_to_the_spine_is_bounded_in_its_own_plane() {
        let a = 0.5_f64.sqrt();
        let (f, g) = (Vec3::new(a, 0.0, a), Vec3::new(0.0, a, a));
        let long = 1.08_f64.sqrt();
        let out = Vec3::new(0.2, 0.2, 1.0) * (1.0 / long);
        let at = |h: f64| (Point3::new(0.0, 0.0, h), out.map(Ivl::from));
        let top = 2.4 / 6.0_f64.sqrt();
        for feet in [[f, g], [g, f]] {
            let q = controls(Layout::TwoArcs, &unit_ball(feet), Vec3::new(0.0, 0.0, 0.0)).unwrap();
            let clears =
                |h: f64, by: f64| behind(&q, Layout::TwoArcs, Vec3::new(0.0, 0.0, 0.0), at(h), by);
            assert!(!clears(0.94, 0.0), "both feet behind, the middle past");
            assert!(!clears(top - 1e-5, 0.0));
            assert!(clears(top + 1e-5, 0.0));
            assert!(clears(1.0, 0.0));
            // the room is the plane's distance from the arc's middle
            let room = (1.0 - top) / long;
            assert!(clears(1.0, room - 1e-5));
            assert!(!clears(1.0, room + 1e-5));
        }
    }

    /// A face `2^30` from its frame's origin, whose stored X leans `2^-49` to its stored Z: over
    /// the arc its points stand `2^-19 = 1.9e-6` off the plane square to Z, down or up. The
    /// arc is a level quarter circle, its foot along Y at the face's own distance from it.
    #[test]
    fn an_arc_is_held_to_the_plane_of_the_face_s_points() {
        // 2^30, and 2^-19: so far along, a lean of 2^-49 comes to that
        let (far, off) = (1_073_741_824.0, 1.0 / 524_288.0);
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let q = controls(Layout::TwoArcs, &unit_ball([Vec3::X, Vec3::Y]), zero).unwrap();
        for lean in [-1.0, 1.0] {
            for (side, flip) in [(1.0, false), (-1.0, true)] {
                let clears = |h: f64| {
                    // the arc `h` behind the plane square to Z through the frame's origin
                    let x = Vec3::new(1.0, 0.0, side * lean * off / far);
                    let o = Point3::new(-far, 0.0, side * h);
                    let frame = Frame::from_axes(o, x, Vec3::Z).unwrap();
                    let plane = Plane::new(frame);
                    let over = plane.point(Point2::new(far, 1.0));
                    let stands = (over - (Point3::ORIGIN + Vec3::Y)).length();
                    assert!((stands - (h + lean * off)).abs() < 1e-12);
                    behind(&q, Layout::TwoArcs, zero, (o, outward(plane, flip)), 5e-6)
                };
                // the face at 4.1e-6 or 7.9e-6, the plane square to Z at 6e-6
                assert_eq!(clears(6e-6), lean > 0.0, "{lean} {side}");
                // the face at 2.1e-6 or 5.9e-6, that plane at 4e-6
                assert_eq!(clears(4e-6), lean > 0.0, "{lean} {side}");
                // both past the tolerance, and neither
                assert!(clears(8e-6), "{lean} {side}");
                assert!(!clears(2e-6), "{lean} {side}");
            }
        }
    }

    /// The outward normal of a face on `plane`, as the plan passes it.
    fn outward(plane: Plane, flip: bool) -> Vec3<Ivl> {
        let n = Surface::Plane(plane)
            .normal_over(Extent2d::from_point(Point2::ORIGIN).unwrap())
            .unwrap();
        if flip { -n } else { n }
    }

    /// Radii that may be opposite name no arc: nothing is shown.
    #[test]
    fn opposite_radii_show_nothing() {
        let f = Vec3::new(1.0, 0.0, 0.0);
        let q = controls(
            Layout::TwoArcs,
            &unit_ball([f, -f]),
            Vec3::new(0.0, 0.0, 0.0),
        )
        .unwrap();
        let far = (Point3::new(0.0, 0.0, 100.0), Vec3::Z.map(Ivl::from));
        assert!(!behind(
            &q,
            Layout::TwoArcs,
            Vec3::new(0.0, 0.0, 0.0),
            far,
            0.0
        ));
    }

    /// A polynomial whose control points cross zero while it does not.
    #[test]
    fn a_polynomial_below_zero_is_shown_so_past_its_controls() {
        let c = |m: f64| [-1.0, m, -1.0].map(Ivl::from);
        // the middle is `(m - 1) / 2`
        assert!(below_zero(&c(0.99), HALVINGS));
        assert!(!below_zero(&c(1.01), HALVINGS));
    }
}
