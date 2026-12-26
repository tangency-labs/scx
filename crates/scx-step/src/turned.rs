// Written for solidcorex. Apache-2.0.
//! How far the places a file gives may be off by rounding: its directions, the axes made of them,
//! its origins and the products of one place with the next.
//!
//! An axis is made square to another by a difference. Of two directions that are nearly one it
//! leaves little more than their rounding, so what it takes goes by one over their sine.
//!
//! A turn moves what it turns and keeps its size, however little is known of it. It does so no
//! more where a map further out stretches one way more than another: the turn says then what is
//! stretched. One rule holds for a whole chain of places ([`Turned::distorts`]): once a turn is
//! uncertain, a length or an area is known only if every map further out turns, mirrors or scales
//! all ways alike.

use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_p21::part42::geom::Placement;
use scx_p21::product::{Frame, Operator};

use crate::tessellated::read_error;
use crate::validation::sums::norm;

/// What the digits, the unit length and the products of directions take of an axis, where they are
/// square to each other.
const TURN: f64 = 32.0 * f64::EPSILON;

/// An axis nothing is known of is at most turned round: a point moves by twice its distance.
const UNKNOWN: f64 = 2.0;

/// The sine under which rounding may turn an axis round.
const NOISE: f64 = 4.0 * TURN;

/// The largest turn that is charged to the sides whatever maps are further out; more than this is
/// uncertain, and is not.
const CHARGED: f64 = 1024.0 * TURN;

/// The map of a placement or an operator, and how far it may be off.
pub(crate) struct Made {
    map: Affine,
    /// The turn of its axes, as a part of their length.
    turn: f64,
    /// What of that their lengths and the angles between them are off by, or are taken to be.
    shear: f64,
    /// Whether it scales all ways alike, by the file's own numbers.
    even: bool,
}

const fn vec([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

/// What axes made by dividing by `sine` may be off by.
fn by_sine(sine: f64) -> f64 {
    if sine > NOISE { TURN / sine } else { UNKNOWN }
}

/// The sine of the angle between `z`, made unit, and `hint`, or the X axis where the file gives
/// none: ISO 10303-42 takes Y then for a `z` along X, which one within rounding of it may not be.
fn sine(z: Option<[f64; 3]>, hint: Option<[f64; 3]>) -> Option<f64> {
    let unit = |v: [f64; 3]| vec(v).normalized().map(|u| *u);
    let z = z.map_or(Some(Vec3::Z), unit)?;
    let Some(hint) = hint else {
        let across = z.cross(Vec3::X);
        return Some(if across == Vec3::ZERO {
            1.0
        } else if crate::geom::default_ref(z) == Vec3::X {
            across.length()
        } else {
            0.0
        });
    };
    Some(z.cross(unit(hint)?).length())
}

/// Whether the directions of `o` are in one plane by what is written of them and not by a product
/// that may round to it: all have the same coordinate 0.
fn flat(o: &Operator) -> bool {
    let z = o.axis3.unwrap_or([0.0, 0.0, 1.0]);
    let x = o
        .axis1
        .unwrap_or_else(|| crate::geom::default_ref(vec(z)).to_array());
    let y = o.axis2.unwrap_or([0.0, 1.0, 0.0]);
    let zero = |(x, (y, z)): (f64, (f64, f64))| x == 0.0 && y == 0.0 && z == 0.0;
    x.into_iter().zip(y.into_iter().zip(z)).any(zero)
}

impl Made {
    /// `AXIS2_PLACEMENT_3D` `p`; `None` where it has no map. Its axes are unit and square to each
    /// other however near its directions are.
    pub(crate) fn placement(p: &Placement) -> Option<Self> {
        let turn = by_sine(sine(p.axis, p.ref_direction).unwrap_or(0.0));
        Some(Self {
            map: crate::products::placement(p)?,
            turn,
            shear: turn.min(CHARGED),
            even: true,
        })
    }

    /// `CARTESIAN_TRANSFORMATION_OPERATOR_3D` `o`; `None` where it has no map. Its axes are not
    /// made square again, and its Y goes by what the other two leave of `axis2`.
    fn operator(o: &Operator) -> Option<Self> {
        let (map, [x, _, z], product) = crate::products::operator_axes(o)?;
        let first = sine(o.axis3, o.axis1).unwrap_or(0.0);
        // Of `axis2` to the plane of the others, on the side of their product.
        let second = o.axis2.map_or(Vec3::Y, vec).length_and_unit();
        let second = second.map_or(0.0, |(_, v)| v.dot(z.cross(x)));
        let turn = if !product {
            by_sine(first * second.abs())
        } else if first * second > NOISE || flat(o) {
            by_sine(first)
        } else {
            // Nothing says that Y is not the other way.
            UNKNOWN
        };
        Some(Self {
            map,
            turn,
            // The product is square to the others whichever way it is.
            shear: if product { by_sine(first) } else { turn },
            even: {
                let first = o.scale.unwrap_or(1.0).abs();
                let is = |scale: Option<f64>| scale.is_none_or(|s| s.abs() == first);
                is(o.scale2) && is(o.scale3)
            },
        })
    }

    pub(crate) fn frame(f: &Frame) -> Option<Self> {
        match f {
            Frame::Placement(p) => Self::placement(p),
            Frame::Operator(o) => Self::operator(o),
        }
    }

    pub(crate) const fn map(&self) -> &Affine {
        &self.map
    }

    /// Whether more of its turn is uncertain than is charged to the sides.
    fn uncertain(&self) -> bool {
        self.turn > self.shear
    }
}

/// At most how much longer `map` makes a vector.
pub(crate) fn scale(map: &Affine) -> f64 {
    norm([map.x_axis(), map.y_axis(), map.z_axis()].map(|a| norm(a.to_array())))
}

fn from(map: &Affine) -> f64 {
    norm(map.translation_part().to_array())
}

/// `error`, or all there is where it is no number: the larger of two leaves that out.
fn known(error: f64) -> f64 {
    if error.is_nan() { f64::INFINITY } else { error }
}

/// Places in places, the outermost first, and how far what is in the last may be from where the
/// file puts it, in the frame around the first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Turned {
    map: Affine,
    /// Whatever is moved, mm.
    at: f64,
    /// And by how far it is from the origin of its own frame.
    by: f64,
    /// By how much of its length there a side is off.
    sheared: f64,
    /// Whether all of them scale all ways alike.
    even: bool,
    /// Whether the turn of one is uncertain.
    uncertain: bool,
    /// Whether one further out than that does not scale all ways alike.
    distorts: bool,
}

impl Turned {
    /// No place.
    pub(crate) const NONE: Self = Self {
        map: Affine::IDENTITY,
        at: 0.0,
        by: 0.0,
        sheared: 0.0,
        even: true,
        uncertain: false,
        distorts: false,
    };

    /// These with what is put from `origin`, or from the frame it is in, to `target`. `None` for
    /// an origin with no inverse.
    pub(crate) fn then(&self, target: &Made, origin: Option<&Made>) -> Option<Self> {
        let (back, wide, own, shear) = match origin {
            Some(o) => (o.map.inverse()?, scale(&o.map), o.turn, o.shear),
            None => (Affine::IDENTITY, 0.0, 0.0, 0.0),
        };
        let out = origin.map_or(0.0, |o| from(&o.map));
        let (outer, to, in_it) = (scale(&self.map), scale(&target.map), scale(&back));
        let local = target.map * back;
        // Off in the target's own axes, and in the origin's, whose inverse is.
        let of = |target: f64, origin: f64| to * in_it * (target + in_it * wide * origin);
        let turn = of(target.turn, own);
        let map = self.map * local;
        let origins = read_error(from(&target.map) + to * in_it * out);
        // The inverse of the origin turns first and scales then.
        let even = self.even && target.even && origin.is_none_or(|o| o.even);
        let from_origin = origin.is_some_and(Made::uncertain);
        Some(Self {
            map,
            at: self.at
                + self.by * from(&local)
                + outer * (turn * out + origins)
                + read_error(from(&map)),
            by: self.by * scale(&local) + outer * turn,
            sheared: self.sheared * scale(&local) + outer * of(target.shear, shear),
            even,
            uncertain: self.uncertain || target.uncertain() || from_origin,
            distorts: self.distorts || (target.uncertain() && !self.even) || (from_origin && !even),
        })
    }

    /// How far a point `far` mm from the origin of its own frame may be off, mm.
    pub(crate) fn moved(&self, far: f64) -> f64 {
        known(self.at + self.by * far)
    }

    /// How far a side may be off, as a part of its length in its own frame.
    pub(crate) fn sheared(&self) -> f64 {
        known(self.sheared)
    }

    /// Whether a turn among them is uncertain.
    pub(crate) const fn uncertain(&self) -> bool {
        self.uncertain
    }

    /// Whether the size of what is in the last is unknown, as an uncertain turn says which way it
    /// is stretched; `turned`: what is in it has an uncertain turn of its own.
    pub(crate) const fn distorts(&self, turned: bool) -> bool {
        self.distorts || (turned && !self.even)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::vector3d::Point3;

    use super::*;

    /// (1,1,1) and (1,1+d,1+2d) make the axes (-1,0,1)/√2, (1,-2,1)/√6 and (1,1,1)/√3, whatever `d`
    /// is and however long the two are, each way round the axes: a point 1 mm out on each is off by
    /// no more than is said, and at the worst by more than a thousandth of it.
    #[test]
    fn axes_are_off_by_no_more_than_is_said() {
        let [a, b, c] = [2.0_f64, 6.0, 3.0].map(|n| 1.0 / n.sqrt());
        let (mut worst, mut met, mut d) = (0.0_f64, 0, 1.0);
        for k in 1..=38 {
            d /= 2.0;
            for long in [1.0, 0.3, 7.0, 1e5] {
                for turn in 0..3 {
                    let round = |mut v: [f64; 3]| {
                        v.rotate_left(turn);
                        v
                    };
                    let made = Made::placement(&Placement {
                        origin: [0.0; 3],
                        axis: Some(round([1.0; 3])),
                        ref_direction: Some(round([1.0, 1.0 + d, 1.0 + 2.0 * d])),
                    })
                    .unwrap();
                    let longer = Made::placement(&Placement {
                        origin: [0.0; 3],
                        axis: Some([long; 3]),
                        ref_direction: Some(round([1.0, 1.0 + d, 1.0 + 2.0 * d])),
                    })
                    .unwrap();
                    for made in [made, longer] {
                        let said = Turned::NONE.then(&made, None).unwrap().moved(1.0);
                        for (at, to) in [
                            ([1.0, 0.0, 0.0], [-a, 0.0, a]),
                            ([0.0, 1.0, 0.0], [b, -2.0 * b, b]),
                            ([0.0, 0.0, 1.0], [c, c, c]),
                        ] {
                            let p = made.map().apply(Point3::ORIGIN + vec(at));
                            let off = (p - (Point3::ORIGIN + vec(round(to)))).length();
                            assert!(off <= said, "{k} {long} {turn}: {off:e} {said:e}");
                            worst = worst.max(off / said);
                            met += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(met, 38 * 4 * 3 * 2 * 3);
        assert!(worst > 1e-3, "{worst}");
    }
}
