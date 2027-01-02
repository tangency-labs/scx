// Written for solidcorex. Apache-2.0.
//! The side a contact line keeps of its support's plane (row `PF13965`, issue #3868).
//!
//! A round that starts where its support leaves a flat face with no curvature (the end of a
//! curvature-continuous round) has a contact line that leaves the flat face's plane by the
//! fourth power of the way, `-c s^4`, and stays on one side of it. Its cubic Hermite row on a
//! span `h` long is `c h s^2 (h - 2 s)`: on the other side over the first half, by up to
//! `c h^4 / 27`. That is within the net's tolerance, and it is a crossing the blend does not
//! have: whatever lies in the plane is cut along a line beside the corner.
//!
//! The dip falls to a sixteenth each time the span is halved, so the span at that end is halved
//! until no dip over the rounding of its points is left ([`dips`]). The other spans are
//! as they were.

use scx_num::budget::{Budget, Exhausted};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::{Blend, Hom, How, Knot, Layout, SectionMemo, coefs, section_controls, station_as};

/// The rounding of a stored point, per unit of its largest coordinate.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// How far past the plane `3 b s^2 (1 - s) + c s^3` goes to the side opposite `c` on `[0, 1]`, and
/// where: the height of a cubic that starts in the plane, along it, with `b` and `c` its last two
/// coefficients. `None` where it stays on `c`'s side.
fn dip(b: f64, c: f64) -> Option<(f64, f64)> {
    let k = -3.0 * b * c.signum();
    let m = k + c.abs();
    (k > 0.0 && c != 0.0).then(|| (4.0 * k * k * k / (27.0 * m * m), 2.0 * k / (3.0 * m)))
}

/// The point a control point stands for.
fn place(&[x, y, z, w]: &Hom<f64>) -> Vec3 {
    Vec3::new(x / w, y / w, z / w)
}

/// The coefficients of the contact line in row `j` of a span, where its weights are one number.
fn line_of(rows: &[Vec<Hom<f64>>; 4], j: usize) -> Option<[Vec3; 4]> {
    let [Some(a), Some(b), Some(c), Some(d)] = rows.each_ref().map(|r| r.get(j)) else {
        return None;
    };
    let [.., w] = *a;
    [a, b, c, d]
        .iter()
        .all(|[.., v]| (v - w).abs() <= ROUNDING * w.abs())
        .then(|| [a, b, c, d].map(place))
}

/// Whether a contact line of the span `a..b` as stored goes past the plane its support has at one of
/// the span's ends, where the blend's own goes to the other side: by more than the rounding of the
/// points. The place asked of the blend is the one where the stored line is farthest past it.
///
/// Only where the support has no curvature at the foot, so that it bends away from the plane over the
/// span by less than the line goes past it: on a cylinder a line that leaves a ruling goes past the
/// tangent plane as little, and there is no flat face there to be cut.
///
/// Sampled, as the fit is: the blend's side is read at that one station. A line the plane is not
/// read for (a support with no normal at the foot, a station not solved, weights that change along
/// the line) has no dip known.
///
/// # Errors
///
/// `budget`'s own where it can't pay for a station, which costs a unit.
// perf: per sampled span four normals and a few products; a station, paid for before it is solved,
// only where the stored line does dip.
pub(super) fn dips(
    blend: &Blend,
    layout: Layout,
    a: &Knot,
    b: &Knot,
    memo: &mut SectionMemo,
    how: How,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let rows = coefs(a, b);
    let last = a.q.len().saturating_sub(1);
    for (i, (support, j)) in blend.supports().iter().zip([0, last]).enumerate() {
        let Some(line) = line_of(&rows, j) else {
            continue;
        };
        let size = (line.iter().flat_map(|p| p.to_array())).fold(0.0_f64, |m, x| m.max(x.abs()));
        for at_end in [false, true] {
            let (k, side) = if at_end {
                (b, Approach::Below)
            } else {
                (a, Approach::Above)
            };
            let [u1, v1, u2, v2] = k.x;
            let uv = if i == 0 {
                Point2::new(u1, v1)
            } else {
                Point2::new(u2, v2)
            };
            let Some(n) = support.surface().normal(uv, [side; 2]) else {
                continue;
            };
            let [p0, p1, p2, p3] = line;
            let [foot, near, next, far] = if at_end {
                [p3, p2, p1, p0]
            } else {
                [p0, p1, p2, p3]
            };
            let height = |p: Vec3| (p - foot).dot(n.as_vec());
            // A line that leaves the plane at an angle has its side from the start.
            if height(near).abs() > ROUNDING * size {
                continue;
            }
            let Some((deep, s)) = dip(height(next), height(far)) else {
                continue;
            };
            // One that ends no farther off the plane than it went past it has no side: it lies in the
            // plane, and its heights are rounding. One that leaves by the fourth power ends 27 times as
            // far off.
            if deep <= ROUNDING * size || height(far).abs() <= deep {
                continue;
            }
            // A support that bends there leaves the plane by more than this itself, and nothing that
            // lies in the plane runs along it: only one flat at the foot is asked about.
            let way = far - foot;
            let bends = support.surface().normal_curvature(uv, [side; 2], way);
            if !bends.is_some_and(|k| 0.5 * k.largest * way.dot(way) < deep) {
                continue;
            }
            let t = if at_end {
                b.t - s * (b.t - a.t)
            } else {
                a.t + s * (b.t - a.t)
            };
            budget.charge(1)?;
            let own = station_as(blend, t, how).ok().and_then(|st| {
                let q = section_controls(blend, layout, &st, side, memo).ok()?;
                q.get(j).map(place)
            });
            if own.is_some_and(|p| height(p) * height(far) >= 0.0) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::dip;

    /// The cubic through the ends and slopes of `-c s^4` on `[0, h]`, `c h^4 = 1`: the coefficients
    /// are 0, 0, 1/3 and -1, and it stands 1/27 over the plane at a third of the span.
    #[test]
    fn a_fourth_power_s_cubic_rises_a_twenty_seventh_at_a_third() {
        let (deep, at) = dip(1.0 / 3.0, -1.0).unwrap();
        assert!((deep - 1.0 / 27.0).abs() < 1e-15, "{deep}");
        assert!((at - 1.0 / 3.0).abs() < 1e-15, "{at}");
        // the other way up the same, and a half-size span a sixteenth of it
        assert_eq!(dip(-1.0 / 3.0, 1.0), Some((deep, at)));
        let (half, _) = dip(1.0 / 48.0, -1.0 / 16.0).unwrap();
        assert!((half - deep / 16.0).abs() < 1e-15, "{half}");
    }

    /// A line that leaves by the square or the cube of the way stays on its side.
    #[test]
    fn a_line_that_bends_away_has_no_dip() {
        assert_eq!(dip(-1.0 / 3.0, -1.0), None);
        assert_eq!(dip(0.0, -1.0), None);
        assert_eq!(dip(0.0, 0.0), None);
    }
}
