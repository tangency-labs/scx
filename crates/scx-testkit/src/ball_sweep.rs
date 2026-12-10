// Written for solidcorex. Apache-2.0.
//! The union of a rolling-ball round's balls, by dense sampling (row `PF2614`): a round
//! with a radius law is the boundary of the union of the balls of centre `c(s)` and radius
//! `r(s)` along its edge. Plain `[f64; 3]` data, no geometry type.
//!
//! - [`depth`]: how far a point lies outside the nearest of a set of balls (negative inside
//!   one). A point is on the union's boundary when it lies on one ball and inside none of the
//!   others.
//! - [`touch_plane`]: the plane of a ball's characteristic circle, where the envelope of
//!   the family touches it: `(x - c) . c' = -r r'` (the derivative of `|x - c|^2 = r^2` in
//!   `s`). Where the law has a corner, each side's derivatives give their own circle on the
//!   corner ball.

/// `a - b`.
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a . b`.
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The least of `|p - c| - r` over `balls` (centre, radius): how far `p` lies outside the
/// nearest ball, negative inside one; `f64::INFINITY` for no balls.
pub fn depth(p: [f64; 3], balls: impl IntoIterator<Item = ([f64; 3], f64)>) -> f64 {
    balls
        .into_iter()
        .map(|(c, r)| dot(sub(p, c), sub(p, c)).sqrt() - r)
        .fold(f64::INFINITY, f64::min)
}

/// The plane of the characteristic circle of the ball of centre `c` and radius `r` in a
/// family moving with derivatives `dc` and `dr`: its unit normal `n` and offset `k`, the
/// circle on `x . n = k`. `None` where `dc` is zero.
pub fn touch_plane(c: [f64; 3], dc: [f64; 3], r: f64, dr: f64) -> Option<([f64; 3], f64)> {
    let len = dot(dc, dc).sqrt();
    if len == 0.0 || !len.is_finite() {
        return None;
    }
    let n = [dc[0] / len, dc[1] / len, dc[2] / len];
    Some((n, dot(c, n) - r * dr / len))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cylinder's balls (constant radius along a line): the circle is square to the line
    /// through the centre, and a point on the cylinder lies on the union's boundary.
    #[test]
    fn a_constant_family_touches_square_to_its_line() {
        let (n, k) = touch_plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0], 1.0, 0.0).unwrap();
        assert_eq!((n, k), ([0.0, 0.0, 1.0], 2.0));
        let balls = (0..=100).map(|i| ([0.0, 0.0, f64::from(i) * 0.04], 1.0));
        assert!(depth([1.0, 0.0, 2.0], balls.clone()).abs() < 1e-15);
        assert!(depth([0.5, 0.0, 2.0], balls).abs() > 0.4);
    }

    /// A cone's balls (radius growing along the line): the circle leans back, towards the
    /// smaller balls, by `r r' / |c'|`, exactly where the cone touches the ball.
    #[test]
    fn a_growing_family_touches_behind_the_centre() {
        // balls on the z axis, r = z / 2: the cone of half-angle asin(1/2) from the origin
        let (n, k) = touch_plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0], 1.0, 0.5).unwrap();
        assert_eq!(n, [0.0, 0.0, 1.0]);
        assert!((k - 1.5).abs() < 1e-15);
        // the cone's generator through the origin at 30 degrees touches the ball at z = 1.5
        let touch = [1.5 * (1.0_f64 / 3.0).sqrt(), 0.0, 1.5];
        let ball = depth(touch, [([0.0, 0.0, 2.0], 1.0)]);
        assert!(ball.abs() < 1e-15, "{ball}");
    }
}
