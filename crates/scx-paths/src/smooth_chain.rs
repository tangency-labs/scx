// Written for solidcorex. Apache-2.0.
//! A chain of cubic Béziers through points, along a given direction at each ([`smooth_chain`]):
//! what a hose laid through places it must pass, or a hand-drawn curve, is made of.
//!
//! | pin | here |
//! |---|---|
//! | `cad_geom::fair_chain::fair_chain` | [`smooth_chain`] |

use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};

/// Two points nearer than this (mm) are one: the piece between them has no length (the pin's
/// figure).
const NO_LENGTH: f64 = 1e-9;

/// How long the arms of the pieces that meet at a point are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Arms {
    /// Each piece has the arms a circular arc between its ends would have. The chain's direction
    /// runs on through each point; its speed may jump.
    OfEachPiece,
    /// One arm at each point, the mean of what the two pieces want and at most twice the
    /// shorter: the chain's first derivative runs on through each point too.
    OfEachPoint,
}

/// The controls of a chain of cubic Béziers through `points`, in order, three to a piece and the
/// last point, that passes each point along its one of `ways` (the length of a way is not read).
///
/// A piece whose ends turn by `a` has arms of its chord over `3 cos^2(a / 4)`, a circular arc's.
/// Where a way has no direction, or points back along a piece beside it, the chain passes along
/// the mean of the two pieces' chords instead, so that it does not loop (along the second where
/// they run straight back on each other). Between two points in
/// one place the piece has no length, all its controls in those points.
///
/// `None` for fewer than two points, for another number of ways, or for a point that is not
/// finite.
#[must_use]
pub fn smooth_chain(points: &[Point3], ways: &[Vec3], arms: Arms) -> Option<Vec<Point3>> {
    if points.len() < 2 || points.len() != ways.len() || !points.iter().all(|p| p.is_finite()) {
        return None;
    }
    // Each piece's length and direction; none for a piece of no length.
    let chords: Vec<Option<(f64, UnitVec3)>> = points
        .windows(2)
        .map(|ends| match ends {
            [a, b] => (*b - *a).length_and_unit().filter(|c| c.0 > NO_LENGTH),
            _ => None,
        })
        .collect();
    let chord = |i: Option<usize>| i.and_then(|i| chords.get(i).copied().flatten());
    let passes: Vec<Option<UnitVec3>> = ways
        .iter()
        .enumerate()
        .map(|(j, way)| {
            let before = chord(j.checked_sub(1)).map(|c| c.1.as_vec());
            let after = chord(Some(j)).map(|c| c.1.as_vec());
            let on = |t: Vec3| [before, after].iter().flatten().all(|d| t.dot(*d) > 0.0);
            way.normalized()
                .filter(|t| on(t.as_vec()))
                .or_else(|| match (before, after) {
                    (Some(a), Some(b)) => (a + b).normalized().or_else(|| b.normalized()),
                    (a, b) => a.or(b).and_then(Vec3::normalized),
                })
        })
        .collect();
    let pass = |j: usize| passes.get(j).copied().flatten().map(UnitVec3::as_vec);
    let wants: Vec<Option<f64>> = chords
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let (length, _) = (*c)?;
            // cos^2(a / 4) from cos(a), by two half-angle steps.
            let turn = pass(i)?.dot(pass(i + 1)?).clamp(-1.0, 1.0);
            let half = sqrt(0.5 * (1.0 + turn));
            Some(length / (1.5 * (1.0 + half)))
        })
        .collect();
    let want = |i: Option<usize>| i.and_then(|i| wants.get(i).copied().flatten());
    let arm = |piece: usize, point: usize| match arms {
        Arms::OfEachPiece => want(Some(piece)),
        Arms::OfEachPoint => match (want(point.checked_sub(1)), want(Some(point))) {
            (Some(a), Some(b)) => Some((0.5 * (a + b)).min(2.0 * a.min(b))),
            (a, b) => a.or(b),
        },
    };
    let mut controls = Vec::with_capacity(3 * chords.len() + 1);
    controls.push(*points.first()?);
    for (i, ends) in points.windows(2).enumerate() {
        let [a, b] = ends else { continue };
        let inner = || {
            chord(Some(i))?;
            Some([
                *a + pass(i)? * arm(i, i)?,
                *b - pass(i + 1)? * arm(i, i + 1)?,
            ])
        };
        controls.extend(inner().unwrap_or([*a, *b]));
        controls.push(*b);
    }
    Some(controls)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath::sin_cos;

    const ARMS: [Arms; 2] = [Arms::OfEachPiece, Arms::OfEachPoint];

    fn on(c: &[Point3], t: f64) -> Point3 {
        let s = 1.0 - t;
        let share = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        let terms: Vec<(Point3, f64)> = c.iter().copied().zip(share).collect();
        Point3::affine_combination(&terms)
    }

    /// Points round a circle of radius 10 with its tangents: eighths of it stray from the circle by
    /// under 5e-5 (a cubic's known 4e-6 of the radius an eighth), with both kinds of arm.
    #[test]
    fn a_circle_s_points_and_tangents_give_the_circle() {
        let turn = |i: u32| sin_cos(f64::from(i) * core::f64::consts::FRAC_PI_4);
        let points: Vec<Point3> = (0..=8)
            .map(turn)
            .map(|(s, c)| Point3::new(10.0 * c, 10.0 * s, 2.0))
            .collect();
        let ways: Vec<Vec3> = (0..=8)
            .map(turn)
            .map(|(s, c)| Vec3::new(-7.0 * s, 7.0 * c, 0.0))
            .collect();
        for arms in ARMS {
            let net = smooth_chain(&points, &ways, arms).unwrap();
            assert_eq!(net.len(), 25);
            for piece in 0..8 {
                for k in 0..=10 {
                    let p = on(&net[3 * piece..3 * piece + 4], f64::from(k) / 10.0);
                    let off = (p.x * p.x + p.y * p.y).sqrt() - 10.0;
                    assert!(
                        off.abs() < 5e-5 && (p.z - 2.0).abs() < 1e-14,
                        "{arms:?} {piece} {k}: {off}"
                    );
                }
            }
        }
    }

    /// Pieces of 1 and 30: the direction runs on through the point between them either way, the
    /// first derivative only with one arm at the point, and that is twice the short piece's.
    #[test]
    fn one_arm_at_a_point_keeps_the_speed() {
        let points = [0.0, 1.0, 31.0].map(|x| Point3::new(x, 0.0, 0.0));
        let ways = [Vec3::new(1.0, 0.0, 0.0); 3];
        let arms_at = |arms| {
            let net = smooth_chain(&points, &ways, arms).unwrap();
            [net[3].x - net[2].x, net[4].x - net[3].x]
        };
        let near = |[a, b]: [f64; 2], [c, d]: [f64; 2]| (a - c).abs().max((b - d).abs()) < 1e-14;
        assert!(near(arms_at(Arms::OfEachPiece), [1.0 / 3.0, 10.0]));
        assert!(near(arms_at(Arms::OfEachPoint), [2.0 / 3.0, 2.0 / 3.0]));
    }

    /// A way that is none, or points back, gives way to the mean of the chords; a doubled point
    /// makes a piece of no length; the chain run backwards is the same chain.
    #[test]
    fn ways_that_point_back_are_replaced() {
        let p = Point3::new;
        let points = [
            p(0.0, 0.0, 0.0),
            p(3.0, 0.0, 0.0),
            p(3.0, 0.0, 0.0),
            p(3.0, 4.0, 1.0),
        ];
        let ways = [
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        for arms in ARMS {
            let net = smooth_chain(&points, &ways, arms).unwrap();
            assert!(net[1].x > 0.0 && net[1].y == 0.0);
            assert_eq!(net[3..7], [points[1]; 4]);
            let back: Vec<Point3> = points.iter().rev().copied().collect();
            let turned: Vec<Vec3> = ways.iter().rev().map(|w| *w * -1.0).collect();
            let again = smooth_chain(&back, &turned, arms).unwrap();
            for (a, b) in net.iter().zip(again.iter().rev()) {
                assert!(a.distance(*b) < 1e-14, "{arms:?} {a:?} {b:?}");
            }
        }
        assert_eq!(
            smooth_chain(&points[..1], &ways[..1], Arms::OfEachPiece),
            None
        );
        assert_eq!(smooth_chain(&points, &ways[..3], Arms::OfEachPiece), None);
        let gone = [p(f64::NAN, 0.0, 0.0), points[3]];
        assert_eq!(smooth_chain(&gone, &ways[..2], Arms::OfEachPiece), None);
    }
}
