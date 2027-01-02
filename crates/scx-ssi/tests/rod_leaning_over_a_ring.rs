// Written for solidcorex. Apache-2.0.
//! A rod that touches a ring past the ring's top, leaning from the way of the ring (#4792). The closed forms do not take
//! the pair there, so it is traced on the field of the one over the NURBS form of the other.
//!
//! **Truth.** The ring has the radii 50 and 13 about z and the rod the radius 3. The rod stands off the ring by the
//! distance from its axis to the ring's middle circle, less 16: 0 at the touch, and [`stands_off`] makes sure of every
//! other place of the axis, so the two meet in that one point.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::*;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::Answer;
use scx_ssi::analytic::Intersection;

const BIG: f64 = 50.0;
const TUBE: f64 = 13.0;
const ROD: f64 = 3.0;
/// The rod runs so far either way from the touch.
const RUN: f64 = 10.0;

/// The ring and the rod made `size` times as large, the ring's surface starting `turned` rad round from x. The rod is
/// over the place `place` degrees round the tube from the outside over the top, where the ring comes through x = 0, leans
/// by `lean` degrees from the way of the ring and is sunk `into` mm into it there.
struct Pair {
    size: f64,
    turned: f64,
    place: f64,
    lean: f64,
    into: f64,
}

impl Pair {
    /// The rod's middle, its way, and the way out of the ring there.
    fn axis(&self) -> (Point3, Vec3, Vec3) {
        let (s, c) = fmath::sin_cos(self.place.to_radians());
        let (sl, cl) = fmath::sin_cos(self.lean.to_radians());
        let out = (TUBE + ROD) * self.size - self.into;
        let at = p(0.0, BIG * self.size + out * c, out * s);
        (at, v(cl, -sl * s, sl * c), v(0.0, c, s))
    }

    /// Where the two touch.
    fn touch(&self) -> Point3 {
        let (_, _, out) = self.axis();
        p(0.0, BIG * self.size, 0.0) + out * (TUBE * self.size)
    }

    /// Whether the rod is farther from the ring at every other place than at its middle, by more than the resolution.
    fn stands_off(&self) -> bool {
        let (at, along, _) = self.axis();
        let off = |k: i32| {
            let q = at + along * (f64::from(k) * 0.25 * self.size);
            let out = (q.x * q.x + q.y * q.y).sqrt() - BIG * self.size;
            (out * out + q.z * q.z).sqrt()
        };
        let steps = (RUN / 0.25) as i32;
        (1..=steps).all(|k| off(k).min(off(-k)) > off(0) + 1e-4)
    }

    /// The curves and the touches of the two, by `x`; both orders tell the same.
    fn meet(&self) -> Result<(usize, Vec<Point3>), String> {
        let (s, c) = fmath::sin_cos(self.turned);
        let ring = frame(p(0.0, 0.0, 0.0), Vec3::Z, v(c, s, 0.0));
        let ring = torus(
            ring,
            BIG * self.size,
            TUBE * self.size,
            Sense::Forward,
            TURN,
            TURN,
        );
        let (at, along, out) = self.axis();
        let run = [-RUN * self.size, RUN * self.size];
        let rod = cylinder(
            frame(at, along, out),
            ROD * self.size,
            Sense::Forward,
            TURN,
            run,
        );
        let tol = Length::from_mm(1e-5);
        let acc = [Accuracy::new(tol).unwrap(); 2];
        let [one, two] = [(&ring, &rod), (&rod, &ring)].map(|(a, b)| {
            let met = scx_ssi::intersect(
                &a.surface,
                &a.extent,
                &b.surface,
                &b.extent,
                acc,
                Resolution::new(tol).unwrap(),
                Length::from_mm(1e-3),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            match met {
                Ok(Answer::Closed(Intersection::Empty)) => Ok((0, Vec::new())),
                Ok(Answer::Closed(Intersection::Pieces { curves, points })) => {
                    Ok((curves.len(), points.iter().map(|q| q.point).collect()))
                }
                Ok(Answer::Traced(t)) => Ok((
                    t.branches.len(),
                    t.touches.iter().map(|q| q.point).collect(),
                )),
                other => Err(format!("{other:?}")),
            }
        });
        let told =
            |m: &Result<(usize, Vec<Point3>), String>| m.as_ref().map(|m| (m.0, m.1.len())).ok();
        if told(&one) == told(&two) {
            one
        } else {
            Err(format!("one way {one:?}, the other way {two:?}"))
        }
    }

    /// What is wrong where the two are to meet in the one touch, and that `near` mm from where it is by hand.
    fn not_one_touch(&self, near: f64) -> Option<String> {
        let met = self.meet();
        let right =
            matches!(&met, Ok((0, at)) if at.len() == 1 && at[0].distance(self.touch()) <= near);
        let Pair {
            size,
            turned,
            place,
            lean,
            into,
        } = self;
        (!right).then(|| {
            format!("{size} x, turned {turned}, {place}/{lean}, {into:e} into the ring: {met:?}")
        })
    }
}

/// All but the first place were refused: the bound that tells a touch from a crossing was taken over the whole box of a
/// quarter of the ring, and is nothing where the rod's axis goes through that box.
#[test]
fn a_rod_that_touches_a_ring_past_its_top_has_one_touch() {
    let mut bad = Vec::new();
    for turned in [0.0, 0.3] {
        for place in [
            112.5, 115.0, 117.0, 118.0, 119.0, 119.9, 120.0, 120.1, 121.0, 122.0, 123.0,
        ] {
            for lean in [30.0, 35.0, 40.0, 45.0, 50.0] {
                let pair = Pair {
                    size: 1.0,
                    turned,
                    place,
                    lean,
                    into: 0.0,
                };
                assert!(pair.stands_off(), "{place}/{lean}");
                bad.extend(pair.not_one_touch(1e-3));
            }
        }
    }
    assert!(bad.is_empty(), "{}: {bad:#?}", bad.len());
}

/// A rod sunk less than the resolution into the ring is one touch too. The curve that the two surfaces share there is a loop
/// from 1e-5 to 1e-2 mm wide; where the field's rounding over a quarter of the ring hid it, the pair was refused.
#[test]
fn a_rod_sunk_by_a_hair_into_a_ring_has_one_touch() {
    let mut bad = Vec::new();
    for size in [0.1, 1.0, 10.0] {
        for turned in [0.0, 0.3] {
            for (place, lean) in [(105.0, 30.0), (118.0, 40.0), (120.0, 45.0), (122.0, 45.0)] {
                for deep in [2e-10, 5e-10, 1e-9, 2e-9, 5e-9, 1e-8, 3e-8, 1e-7] {
                    let pair = Pair {
                        size,
                        turned,
                        place,
                        lean,
                        into: deep * size,
                    };
                    bad.extend(pair.not_one_touch(1e-2));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}: {bad:#?}", bad.len());
}
