// Written for solidcorex. Apache-2.0.
//! The part of a net that can come near a small sheet (row PF7345).
//!
//! A sheet a few 1e-6 mm wide is asked against one many millimetres long. The field path traces
//! the zeros of the small sheet's plane over the whole of the long one and then keeps what lies
//! on the small one: thousands of squares, and chords so long that a crossing shorter than the
//! resolution falls between the places they are read at. Which part of the long one can come near
//! the small one's box is read of its net alone, before anything is traced.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

use super::field::grow;
use super::net::Held;
use crate::error::SsiError;

/// What [`near`] says of a net side.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Near {
    /// All of its extent is to be read.
    Whole,
    /// Every point of it within the reach lies over this part of its extent, and every point over
    /// the part's sides that are not its extent's own is at the reach or past it.
    Part(Extent2d),
    /// No point of it lies within the reach.
    Apart,
}

/// The part of `s` over `e` that can come within twice `tol` of `t` over `g`. Twice, so that what
/// lies within the coincidence of `t` stands clear of the sides cut.
///
/// A point `H / W` of the net lies in the box grown by the reach only where, along any direction
/// `d`, `|d . (H - c W)| <= r W`, `c` the box's middle and `r` its half width along `d`. Each of
/// the two sides of that is a Bernstein polynomial, and along one parameter it lies under the hull of its largest coefficient in each
/// row: where the hull is negative no point is near. Read in turn across each parameter, along
/// the box's axes, the net's normal and square to each parameter's lines, and again over what is left, while
/// that halves a side of it.
///
/// Both surfaces are read of their own stored numbers ([`Held`]), over each part anew, with what
/// that reading rounds: a net cut to the part is another net, by what cancelled in the cut, and
/// nothing measured of it bounds that. Where a part cannot be read so, or one side is no net, the
/// last part proved stands, and no miss is said.
///
/// # Errors
///
/// The budget's exhaustion and the stop's.
pub(super) fn near(
    (s, e): (&Surface, &Extent2d),
    (t, g): (&Surface, &Extent2d),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Near, SsiError> {
    let (Surface::Nurbs(s), Surface::Nurbs(t)) = (s, t) else {
        return Ok(Near::Whole);
    };
    let Some(b) = box_of(t, g).and_then(|b| grow(&b, 2.0 * tol)) else {
        return Ok(Near::Whole);
    };
    if !e.is_contained_by(&s.domain(), 0.0) {
        return Ok(Near::Whole);
    }
    let mut uv = *e;
    loop {
        budget.charge(1)?;
        stop.check()?;
        let Some(held) = Held::over(s, &uv) else {
            break;
        };
        let [net] = held.as_slice() else { break };
        let Some([[u0, u1], [v0, v1]]) = spans(net, b.min().to_vec(), b.max().to_vec()) else {
            return Ok(Near::Apart);
        };
        let ([a, b], [c, d]) = (
            within([uv.x_min(), uv.x_max()], [u0, u1]),
            within([uv.y_min(), uv.y_max()], [v0, v1]),
        );
        let Some(next) = Extent2d::from_bounds(a, c, b, d).filter(|_| a < b && c < d) else {
            break;
        };
        let halved =
            2.0 * (b - a) <= uv.x_max() - uv.x_min() || 2.0 * (d - c) <= uv.y_max() - uv.y_min();
        if !halved {
            break;
        }
        uv = next;
    }
    Ok(if uv == *e {
        Near::Whole
    } else {
        Near::Part(uv)
    })
}

/// A box that holds `n` over `uv`: its coefficients' points, each enclosed.
fn box_of(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<Extent3d> {
    let mut to = [Ivl::new(f64::INFINITY, f64::NEG_INFINITY); 3];
    for held in Held::over(n, uv)? {
        for (h, w) in &held.net {
            for (to, h) in to.iter_mut().zip(h) {
                let x = *h / *w;
                *to = Ivl::new(to.lo.min(x.lo), to.hi.max(x.hi));
            }
        }
    }
    let [x, y, z] = to;
    Extent3d::from_bounds(x.lo, y.lo, z.lo, x.hi, y.hi, z.hi)
}

/// The stretch `[a, b]` of the unit interval in the parameter that runs over `[lo, hi]`, rounded
/// outward and kept in it.
fn within([lo, hi]: [f64; 2], [a, b]: [f64; 2]) -> [f64; 2] {
    let at = |t: f64| Ivl::from(lo) + (Ivl::from(hi) - Ivl::from(lo)) * Ivl::from(t);
    [
        if a > 0.0 { at(a).lo.max(lo) } else { lo },
        if b < 1.0 { at(b).hi.min(hi) } else { hi },
    ]
}

/// The stretches of the unit square's two parameters outside which no point of the net lies in
/// the box from `lo` to `hi`; `None` where none does at all.
fn spans(net: &Held, lo: Vec3, hi: Vec3) -> Option<[[f64; 2]; 2]> {
    let (p, q) = net.degrees;
    let at = |i: usize, j: usize| net.net.get(i * (q + 1) + j).copied();
    let point = |i, j| {
        let ([x, y, z], w) = at(i, j)?;
        Some(Vec3::new(x.mid(), y.mid(), z.mid()) * (1.0 / w.mid()))
    };
    // The net's own directions, only to choose where to look along: any direction proves.
    let mut along = vec![
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    if let (Some(o), Some(u), Some(v)) = (point(0, 0), point(p, 0), point(0, q)) {
        let (u, v) = (u - o, v - o);
        let n = u.cross(v);
        for d in [n, v.cross(n), n.cross(u)] {
            along.extend(d.normalized().map(Vec3::from));
        }
    }
    let (c, half) = ((lo + hi) * 0.5, |a: f64, b: f64, m: f64| {
        (Ivl::from(b) - Ivl::from(m))
            .hi
            .max((Ivl::from(m) - Ivl::from(a)).hi)
    });
    let half = [
        half(lo.x, hi.x, c.x),
        half(lo.y, hi.y, c.y),
        half(lo.z, hi.z, c.z),
    ];
    let mut out = [[0.0_f64, 1.0_f64]; 2];
    for d in along {
        let dot =
            |x: [Ivl; 3]| Ivl::from(d.x) * x[0] + Ivl::from(d.y) * x[1] + Ivl::from(d.z) * x[2];
        let [hx, hy, hz] = half;
        let r = Ivl::from(d.x.abs()) * Ivl::from(hx)
            + Ivl::from(d.y.abs()) * Ivl::from(hy)
            + Ivl::from(d.z.abs()) * Ivl::from(hz);
        // The largest coefficient of each row of `r W + f` and `r W - f`, across each parameter.
        let mut most = [
            [
                vec![f64::NEG_INFINITY; p + 1],
                vec![f64::NEG_INFINITY; q + 1],
            ],
            [
                vec![f64::NEG_INFINITY; p + 1],
                vec![f64::NEG_INFINITY; q + 1],
            ],
        ];
        for i in 0..=p {
            for j in 0..=q {
                let ([x, y, z], w) = at(i, j)?;
                let f = dot([
                    x - Ivl::from(c.x) * w,
                    y - Ivl::from(c.y) * w,
                    z - Ivl::from(c.z) * w,
                ]);
                for ([us, vs], g) in most.iter_mut().zip([r * w + f, r * w - f]) {
                    for m in us.get_mut(i).into_iter().chain(vs.get_mut(j)) {
                        *m = m.max(g.hi);
                    }
                }
            }
        }
        for sides in &most {
            for (m, [a, b]) in sides.iter().zip(&mut out) {
                let [x, y] = nonnegative(m)?;
                *a = a.max(x);
                *b = b.min(y);
            }
        }
    }
    out.iter().all(|[a, b]| a <= b).then_some(out)
}

/// The stretch of the unit interval outside which the Bernstein polynomial of coefficients `m` is
/// proved negative, `None` where it is over all of it: its graph lies under the hull of the points
/// `(i / n, m_i)`, whose upper side first reaches 0 on a line from a negative one to one that is
/// not.
#[allow(clippy::cast_precision_loss)]
fn nonnegative(m: &[f64]) -> Option<[f64; 2]> {
    let n = m.len().checked_sub(1).filter(|n| *n > 0)? as f64;
    // NaN proves nothing.
    if m.iter().any(|x| x.is_nan()) {
        return Some([0.0, 1.0]);
    }
    m.iter().any(|x| *x >= 0.0).then_some(())?;
    let place = |i: usize| Ivl::from(i as f64) / Ivl::from(n);
    // Where the line from the point `i`, below 0, to the point `j` meets 0.
    let meets = |i: usize, j: usize| {
        let (x, y) = (Ivl::from(*m.get(i)?), Ivl::from(*m.get(j)?));
        Some(place(i) + (place(j) - place(i)) * (x / (x - y)))
    };
    let (mut lo, mut hi) = (0.0, 1.0);
    if m.first().is_some_and(|x| *x < 0.0) {
        lo = 1.0;
        for (i, _) in m.iter().enumerate().filter(|(_, x)| **x < 0.0) {
            for (j, _) in m.iter().enumerate().filter(|(j, x)| *j > i && **x >= 0.0) {
                lo = meets(i, j)?.lo.min(lo);
            }
        }
    }
    if m.last().is_some_and(|x| *x < 0.0) {
        hi = 0.0;
        for (i, _) in m.iter().enumerate().filter(|(_, x)| **x < 0.0) {
            for (j, _) in m.iter().enumerate().filter(|(j, x)| *j < i && **x >= 0.0) {
                hi = meets(i, j)?.hi.max(hi);
            }
        }
    }
    Some([f64::max(lo, 0.0), f64::min(hi, 1.0)])
}

#[cfg(test)]
mod tests {
    use scx_num::fmath;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net as Points, NurbsSurface};

    use super::*;

    const TOL: f64 = 1e-5;

    fn made(rows: usize, cols: usize, points: Vec<[f64; 3]>, weights: Option<Vec<f64>>) -> Surface {
        let kv = |n: usize| KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap();
        let weights = weights.map(|w| Points::new(rows, cols, w).unwrap());
        let points = Points::new(rows, cols, points).unwrap();
        Surface::from(NurbsSurface::new(kv(rows), kv(cols), points, weights).unwrap())
    }

    fn whole() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    /// A square 4e-6 mm wide about `p`, across x.
    fn sheet(p: Point3) -> Surface {
        let h = 2e-6;
        let at = |y: f64, z: f64| [p.x, p.y + y, p.z + z];
        made(2, 2, vec![at(-h, -h), at(-h, h), at(h, -h), at(h, h)], None)
    }

    fn asked(wall: &Surface, p: Point3) -> Near {
        let mut budget = Budget::new(100);
        let sheet = sheet(p);
        near(
            (wall, &whole()),
            (&sheet, &whole()),
            TOL,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    /// A leaning wall of 7 mm by 15 mm with a twist, a wall bent in both directions, and the same
    /// with uneven weights.
    fn walls() -> Vec<Surface> {
        let bent = |w: Option<Vec<f64>>| {
            let mut points = Vec::new();
            for i in 0..3 {
                for j in 0..4 {
                    let (x, y) = (3.5 * f64::from(i), 5.0 * f64::from(j));
                    let z = 0.4 * f64::from(i * (2 - i)) + 0.7 * f64::from(j * (3 - j));
                    points.push([100.0 + x, y + 0.3 * x, z]);
                }
            }
            made(3, 4, points, w)
        };
        let weights = (0..12).map(|k| 1.0 + 0.1 * f64::from(k % 5)).collect();
        vec![
            made(
                2,
                2,
                vec![
                    [100.0, 0.0, 0.0],
                    [101.0, 15.0, 3.0],
                    [107.0, 1.0, 1.0],
                    [108.0, 16.0, 4.001],
                ],
                None,
            ),
            bent(None),
            bent(Some(weights)),
        ]
    }

    /// A wall whose far side is 2^40 mm off, asked over its last 2^-35: the clip of its net rounds
    /// 6e-5 mm off it there, six times the resolution, and a sheet the wall passes through stands
    /// clear of all the clipped points. It is near all the same (t2's control, batch 1248).
    #[test]
    fn a_place_the_clip_of_the_net_rounds_away_is_near() {
        let far = fmath::powi(2.0, 40);
        let ku = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // x = 2^40 (1 - u) / 2, y = v, z = v x
        let points = vec![
            [far, 0.0, 0.0],
            [far, 1.0, far],
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let points = Points::new(2, 2, points).unwrap();
        let wall = Surface::from(NurbsSurface::new(ku, kv, points, None).unwrap());
        let u = 1.0 - fmath::powi(2.0, -35) - fmath::powi(2.0, -53);
        let e = Extent2d::from_bounds(u, 0.0, 1.0, 1.0).unwrap();
        let x = 16.0 + fmath::powi(2.0, -15);
        // the wall is at x halfway between the extent's low side and the next number up from it
        let p = Point3::new(x, 0.5, 0.5 * x);
        let clip = wall.to_nurbs(&e).unwrap();
        let most = clip
            .points()
            .points()
            .iter()
            .fold(0.0, |m, p| f64::max(m, p[0]));
        assert!(most + 3.0 * TOL < x, "the clip reaches {most}");
        let asked = |p: Point3| {
            let mut budget = Budget::new(100);
            let sides = ((&wall, &e), (&sheet(p), &whole()));
            near(sides.0, sides.1, TOL, &mut budget, &Stop::new()).unwrap()
        };
        match asked(p) {
            Near::Part(uv) => {
                assert!(uv.x_min() <= u && u.next_up() <= uv.x_max(), "{uv:?}");
                assert!(uv.y_min() <= 0.5 && 0.5 <= uv.y_max(), "{uv:?}");
            }
            got => assert_eq!(got, Near::Whole),
        }
        // and a sheet past the wall's own end is not
        assert_eq!(asked(Point3::new(17.0, 0.5, 8.5)), Near::Apart);
    }

    /// The part kept holds every place of the wall that lies within the reach of the sheet, read
    /// at 401 by 401 places about the one the sheet stands on, and is a few reaches wide. A sheet
    /// three times the reach off the wall has none.
    #[test]
    fn the_part_kept_holds_what_lies_near_the_sheet_and_little_else() {
        for (k, wall) in walls().iter().enumerate() {
            for foot in [
                Point2::new(0.31, 0.62),
                Point2::new(0.0, 0.5),
                Point2::new(1.0, 1.0),
            ] {
                let p = wall.point(foot);
                let Near::Part(uv) = asked(wall, p) else {
                    panic!("wall {k} at {foot:?}: not cut");
                };
                assert!(uv.contains_point(foot, 0.0), "wall {k} at {foot:?}");
                assert!(
                    wall.box_over(uv).unwrap().max_length() <= 40.0 * TOL,
                    "wall {k} at {foot:?}: {uv:?}"
                );
                for i in -200..=200 {
                    for j in -200..=200 {
                        let q =
                            Point2::new(foot.x + 1e-7 * f64::from(i), foot.y + 1e-7 * f64::from(j));
                        if whole().contains_point(q, 0.0)
                            && (wall.point(q) - p).length() <= 1.9 * TOL
                        {
                            assert!(uv.contains_point(q, 0.0), "wall {k}: {q:?} is near");
                        }
                    }
                }
                let n = wall.normal(foot, [Approach::Above; 2]).unwrap();
                let off = p + n * (6.0 * TOL);
                assert_eq!(asked(wall, off), Near::Apart, "wall {k} at {foot:?}");
            }
        }
    }
}
