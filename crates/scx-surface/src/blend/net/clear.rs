// Written for solidcorex. Apache-2.0.
//! Whether a blend's section lies behind a plane (row `PF7319`) or a cylinder (row `PF11516`): the curve the net is made of,
//! whatever its kind, bounded by its own homogeneous control points.
//!
//! A plane may stand at any lean to the spine. A station's centre lies in the spine's normal
//! plane, but the feet need not, so a section's own plane is the one of its radii: the control
//! points hold it without its being named, in either order of the feet.

use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{
    Hom, Layout, OFF_LINES, Over, Radii, Ser, exact_controls, section_controls, station_solved_on,
};
use crate::blend::section::SectionMemo;
use crate::blend::{Blend, Station};

/// The most times a section's piece is halved to show it behind the plane. A piece's control
/// points close on it fourfold with each halving: after ten they stand off an arc of radius
/// `r` by less than `1e-6 r`.
const HALVINGS: usize = 10;

/// The Taylor coefficients of the station taken: a touch circle's centre is read by the
/// centre's first derivative along the spine, and the heights' own rate is read with it.
const ORDER: usize = 3;

/// The surface of an end face a section is held to ([`Blend::section_behind`]).
#[derive(Debug, Clone, Copy)]
pub enum SectionWall {
    /// The plane through `origin` with the normal `out` of the material, of any length.
    Plane {
        /// A point of the plane.
        origin: Point3,
        /// Its normal, out of the material.
        out: Vec3<Ivl>,
    },
    /// The cylinder of `radius` about the line through `origin` along `axis`, of any length.
    Cylinder {
        /// A point of the axis.
        origin: Point3,
        /// The axis.
        axis: Vec3<Ivl>,
        /// The radius.
        radius: f64,
        /// Whether the material is on the axis' side.
        within: bool,
    },
}

impl Blend {
    /// Whether the whole section at `s` lies on the material's side of `wall` by more than
    /// `clear`: its control points in `f64`, which
    /// proves nothing of a stretch of the run. At a knot of the spine it is the section above it: one
    /// round's two sides differ there by no more than the tolerance (row `PF6966`).
    #[must_use]
    pub fn section_behind(&self, s: &Station, wall: &SectionWall, clear: f64) -> bool {
        let layout = self.halved_layout();
        let near = s.near();
        let mut memo = SectionMemo::new();
        let Ok(q) = section_controls(self, layout, &near, Approach::Above, &mut memo) else {
            return false;
        };
        let q: Vec<_> = q.iter().map(|h| h.map(Ivl::from)).collect();
        behind(&q, layout, Vec3::new(0.0, 0.0, 0.0), wall, clear)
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
        wall: &SectionWall,
        clear: f64,
    ) -> bool {
        let Some(whole) = self.stretch(over, mid, ends) else {
            return false;
        };
        let o = mid.centre() - Point3::ORIGIN;
        let Some(forms) = self.wall_forms(&whole, o, wall, clear) else {
            return false;
        };
        // the same at `mid` alone, on the same branch: its root lies in the box that holds one
        // and only for a `mid` of the stretch: the rate is enclosed over no other
        let m = mid.t();
        let middle = (whole.0.lo <= m && m <= whole.0.hi)
            .then(|| self.stretch([m.next_down(), m.next_up()], mid, [mid, mid]))
            .flatten()
            .filter(|(_, _, ov)| {
                (ov.root.iter().zip(&whole.2.region)).all(|(a, b)| b.lo <= a.lo && a.hi <= b.hi)
            })
            .and_then(|at| self.wall_forms(&at, o, wall, clear));
        let step = whole.0 - Ivl::from(m);
        forms.iter().enumerate().all(|(i, form)| {
            let at = middle.as_ref().and_then(|f| f.get(i));
            let tight: Vec<Ivl> = form
                .iter()
                .enumerate()
                .map(|(k, c)| {
                    // the value at the middle and the rate from there keep what a height's parts
                    // have in common along the spine: the bound closes with the stretch squared
                    at.and_then(|f| f.get(k))
                        .and_then(|v| c.at(0).meet(v.at(0) + c.at(1) * step))
                        .unwrap_or_else(|| c.at(0))
                })
                .collect();
            below_zero(&tight, HALVINGS)
        })
    }

    /// [`forms`] over a stretch of stations ([`Blend::stretch`]), as series in the spine's
    /// parameter about each of its places.
    fn wall_forms(
        &self,
        (ts, x, ov): &(Ivl, [f64; 4], Over),
        o: Vec3,
        wall: &SectionWall,
        clear: f64,
    ) -> Option<Vec<Vec<Ser>>> {
        let layout = self.halved_layout();
        let order = match layout {
            Layout::Smooth { .. } => super::KNOT_ORDER,
            _ => ORDER,
        };
        let sol = station_solved_on(self, *ts, Approach::Above, *x, OFF_LINES, ov, order)?;
        let memo = &mut SectionMemo::new();
        let q = exact_controls(self, layout, &sol, o, Radii::Apart, memo).ok()?;
        forms(&q, layout, o, wall, clear, Ser::constant)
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
/// hold, lies on the material's side of `wall` by more than `clear`: each of its [`forms`] is
/// below zero.
fn behind(q: &[Hom<Ivl>], layout: Layout, o: Vec3, wall: &SectionWall, clear: f64) -> bool {
    forms(q, layout, o, wall, clear, |x| x)
        .is_some_and(|f| f.iter().all(|c| below_zero(c, HALVINGS)))
}

/// The Bernstein coefficients of the polynomials down the section of the homogeneous control
/// points `q` about `o` that are all below zero where it lies on the material's side of `wall` by
/// more than `clear`: for each of its pieces the height over the wall moved back by `clear`, and
/// the weight, turned. `None` for no such wall.
fn forms<T: Ring>(
    q: &[Hom<T>],
    layout: Layout,
    o: Vec3,
    wall: &SectionWall,
    clear: f64,
    lift: impl Fn(Ivl) -> T,
) -> Option<Vec<Vec<T>>> {
    let zero = T::lift(0.0);
    let from = |origin: Point3| o.map(Ivl::from) - (origin - Point3::ORIGIN).map(Ivl::from);
    // the first and last control points of each piece down the section
    let pieces: &[[usize; 2]] = if layout == Layout::TwoArcs {
        &[[0, 2], [2, 4]]
    } else {
        &[[0, layout.controls() - 1]]
    };
    let mut all = Vec::with_capacity(2 * pieces.len());
    for &[a, b] in pieces {
        let q = q.get(a..=b)?;
        all.push(match *wall {
            // the height, times the normal's length
            SectionWall::Plane { origin, out } => {
                let base = lift(from(origin).dot(out) + Ivl::from(clear) * out.norm());
                let out = out.map(&lift);
                q.iter()
                    .map(|&[x, y, z, w]| Vec3::new(x, y, z).dot(out) + w * base)
                    .collect()
            }
            // the square of the distance from the axis against the radius', both times the
            // axis' length and the weight, squared
            SectionWall::Cylinder {
                origin,
                axis,
                radius,
                within,
            } => {
                let held = Ivl::from(radius) + Ivl::from(if within { -clear } else { clear });
                if held.lo <= 0.0 {
                    return None;
                }
                let base = from(origin).map(&lift);
                let square = lift(held.square() * axis.dot(axis));
                let axis = axis.map(&lift);
                let arm: Vec<(Vec3<T>, T)> = q
                    .iter()
                    .map(|&[x, y, z, w]| {
                        let at = Vec3::new(x + base.x * w, y + base.y * w, z + base.z * w);
                        (at.cross(axis), w)
                    })
                    .collect();
                product(&arm, |&(a, w), &(b, v)| {
                    let past = a.dot(b) - w * v * square;
                    if within { past } else { zero - past }
                })
            }
        });
        all.push(q.iter().map(|h| zero - h[3]).collect());
    }
    Some(all)
}

/// The Bernstein coefficients of `sum f(a_i, a_j) B_i B_j`, the `B` those of as many controls as
/// `a` has.
fn product<A, T: Ring>(a: &[A], f: impl Fn(&A, &A) -> T) -> Vec<T> {
    // small whole numbers: exact
    let choose = |n: usize, k: usize| (0..k).fold(1, |c, i| c * (n - i) / (i + 1)) as f64;
    let d = a.len().saturating_sub(1);
    let mut out = vec![T::lift(0.0); 2 * d + 1];
    for (i, x) in a.iter().enumerate() {
        for (y, (j, to)) in a.iter().zip(out.iter_mut().skip(i).enumerate()) {
            *to = *to + T::lift(choose(d, i) * choose(d, j)) * f(x, y);
        }
    }
    out.iter()
        .enumerate()
        .map(|(k, &c)| c / T::lift(choose(2 * d, k)))
        .collect()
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
        let at = |h: f64| SectionWall::Plane {
            origin: Point3::new(0.0, 0.0, h),
            out: out.map(Ivl::from),
        };
        let top = 2.4 / 6.0_f64.sqrt();
        for feet in [[f, g], [g, f]] {
            let q = controls(Layout::TwoArcs, &unit_ball(feet), Vec3::new(0.0, 0.0, 0.0)).unwrap();
            let clears =
                |h: f64, by: f64| behind(&q, Layout::TwoArcs, Vec3::new(0.0, 0.0, 0.0), &at(h), by);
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
                    let wall = SectionWall::Plane {
                        origin: o,
                        out: outward(plane, flip),
                    };
                    behind(&q, Layout::TwoArcs, zero, &wall, 5e-6)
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

    /// The level unit quarter circle from X to Y against an upright cylinder whose axis stands at
    /// `(-3, -3)`: the arc's middle, `3 sqrt 2 + 1 = 5.242641` from it, is farther than either
    /// foot, 5. A cylinder between the two cuts the arc, though both feet are within it. From an
    /// axis at `(3, 3)` the middle is the nearest place, `3 sqrt 2 - 1`, the feet `sqrt 13`: a
    /// hole's wall between the two cuts it as well.
    #[test]
    fn an_arc_is_held_to_a_cylinder_on_either_side() {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let clears = |at: f64, radius: f64, within: bool, long: f64, by: f64| {
            let wall = SectionWall::Cylinder {
                origin: Point3::new(at, at, 7.0),
                axis: (Vec3::Z * long).map(Ivl::from),
                radius,
                within,
            };
            [[Vec3::X, Vec3::Y], [Vec3::Y, Vec3::X]].map(|feet| {
                let q = controls(Layout::TwoArcs, &unit_ball(feet), zero).unwrap();
                behind(&q, Layout::TwoArcs, zero, &wall, by)
            })
        };
        let far = 3.0 * 2.0_f64.sqrt() + 1.0;
        let near = far - 2.0;
        for long in [1.0, 40.0] {
            assert_eq!(
                clears(-3.0, 5.1, true, long, 0.0),
                [false; 2],
                "feet within"
            );
            assert_eq!(clears(-3.0, far - 1e-5, true, long, 0.0), [false; 2]);
            assert_eq!(clears(-3.0, far + 1e-5, true, long, 0.0), [true; 2]);
            assert_eq!(clears(-3.0, far + 1e-2, true, long, 0.99e-2), [true; 2]);
            assert_eq!(clears(-3.0, far + 1e-2, true, long, 1.01e-2), [false; 2]);
            assert_eq!(clears(3.0, 3.5, false, long, 0.0), [false; 2], "feet clear");
            assert_eq!(clears(3.0, near + 1e-5, false, long, 0.0), [false; 2]);
            assert_eq!(clears(3.0, near - 1e-5, false, long, 0.0), [true; 2]);
        }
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
        let far = SectionWall::Plane {
            origin: Point3::new(0.0, 0.0, 100.0),
            out: Vec3::Z.map(Ivl::from),
        };
        assert!(!behind(
            &q,
            Layout::TwoArcs,
            Vec3::new(0.0, 0.0, 0.0),
            &far,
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
