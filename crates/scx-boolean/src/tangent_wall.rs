// Written for solidcorex. Apache-2.0.
//! A round against the cylinder or cone its contact line lies on, held by the other body's face
//! (row PF8516): a boss with its foot rounded, and the same boss drawn longer. The two are
//! tangent along the round's rim and meet nowhere else, so stage 2's edge-face tests answer the
//! pair and nothing is left to trace. [`crate::tangent_along`] is the same proof against a plane,
//! which reads the net's own rows; a curved wall has no control row on it.
//!
//! # The proof
//!
//! In the wall's frame write `rho` for a point's distance from the axis and `R` for the wall's
//! radius at the point's height (`r + s z`, `s` the slope, 0 for a cylinder). A point of the net is
//! `X / w`, so `N = w² (rho² - R²)` is a polynomial of twice the net's degrees over each Bézier
//! patch, whose Bernstein coefficients are sums of products of the net's own ([`heights`]).
//!
//! - On the patches away from the rim every coefficient `c` has one sign, `s`, and `s c` is above the
//!   most `|N|` of a point within `g` of the wall (`g` and that bound: below), so no point of the face
//!   that a point of such a patch stands for is on the wall. A sign alone would not do: the face may
//!   cross the wall where its net comes within `g` of it. The patches at the rim are read in pieces along it, each by itself. On a piece let
//!   the rows from the `k`th on have `s c >= m > 0` and the rows before it `s c >= -e`.
//! - With `x` the parameter across from the rim, 0 to 1 over the piece, and `d` the degree across,
//!   the shares of the rows from `k` on add to `P(X >= k)`, `X ~ Bin(d, x)`, so `s N >= -e + m P`.
//!   `P` rises with `x` and is at least `C(d, k) x^k (1 - x)^(d - k)`.
//! - A point the two faces share is within `g` of a point of the net (what [`NetRead::strayed`]
//!   gives, and how far the wall's own points stand off it), where the wall is at most `g` away:
//!   `|rho - R| cos a <= g`, `a` the half-angle, so `|N| <= n = w² (rho + R) g / cos a`. So `m P <= e + n`
//!   there, which puts it at `x <= x0`, any `x0` with `m C(d, k) x0^k (1 - x0)^(d - k) > e + n`.
//! - From the rim to `x0` the net lies along the wall: `s N` is at least `-e` and at most the sum over
//!   the rows of their greatest coefficient, where above 0, times `C(d, j) x0^j`, and the distance
//!   from the wall is `|N| cos a / (w² (rho + R))`, `w` at least `(1 - x0)^p` of the least weight
//!   on the rim, `p` the net's degree across. Where that and `g` are within the pair's coincidence,
//!   the two are one place from the rim to wherever they may meet, by the pair's own reading, as
//!   [`crate::tangent_ball`] has it: the rim is the one place they meet.
//!
//! - The net leaves the wall: the face runs on to the net's side across from the rim, and all of that
//!   side stands off the wall by more than the coincidence and `g`. There `|N| >= m'`, the least
//!   coefficient of the last row, so the distance is at least `m' cos a / (w² (rho + R))`. A film,
//!   which lies along the wall all over, is one place with it and no contact along a rim.
//!
//! The coefficients are enclosed (the extraction's error bounds carried, the products in `Ivl`).
//! A net whose distance from its definition is an estimate is not read here
//! ([`NetRead::of`]), so nothing is owed.
//!
//! # A wall held as a net
//!
//! The wall may be a net itself (row PF8611). The proof then stands on the cylinder or cone that the
//! net is proved to keep within `off` of, a bound taken from the net's own points
//! ([`crate::reading::Readings::wall`]): a point the two faces share is within `off` of that surface,
//! so `off` is added to `g` and nothing else changes. The bound is over the whole face: over all of a
//! period where the face runs on past the net's cut, with what the face's loops run past an end that
//! has no period. The surface serves the proof alone. The faces keep their nets, and a pair not proved
//! goes to the intersector as nets.

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::bezier::{Patch, patches};
use scx_surface::Surface;

use crate::tangent_along::NetRead;
use crate::tangent_ball::leaning;

/// The most times a patch at the rim is halved along it.
const HALVINGS: usize = 6;

/// The wall as the proof reads it: its frame, its radius at the frame's origin and its slope.
struct Wall {
    /// How far at most a point of the wall's face is from the surface: 0 for its own.
    off: f64,
    o: Point3,
    axes: [Vec3; 3],
    r: Ivl,
    slope: Ivl,
    /// The cosine of the half-angle.
    cos: Ivl,
    /// How far a point of the face may stand off the wall as [`Wall::local`] reads it, for each unit
    /// of its distance from the origin of the frame. The point is `o + rho (X cos u + Y sin u) + v Z`,
    /// `rho` and `|v|` under twice that distance, and `local` takes its products with `X`, `Y` and `Z`:
    /// they are off by at most `rho (||X|² - 1| + ||Y|² - 1| + 2 |X.Y| + |X.Z| + |Y.Z|)` and
    /// `|v| (|X.Z| + |Y.Z| + ||Z|² - 1|)`, no more than twice [`leaning`].
    lean: Ivl,
}

impl Wall {
    fn of(s: &Surface, off: f64) -> Option<Self> {
        let (frame, r, slope) = match s {
            Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
            Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope()),
            _ => return None,
        };
        let one = Ivl::from(1.0);
        Some(Self {
            off,
            o: frame.origin(),
            axes: [*frame.x(), *frame.y(), *frame.z()],
            r: Ivl::from(r),
            slope: Ivl::from(slope),
            cos: one / (one + Ivl::from(slope).square()).sqrt(),
            lean: Ivl::from(2.0) * leaning(frame),
        })
    }

    /// `(x, y, R, w)` of a homogeneous point in the wall's frame, each times the weight.
    fn local(&self, [x, y, z, w]: [Ivl; 4]) -> [Ivl; 4] {
        let d = [
            x - w * Ivl::from(self.o.x),
            y - w * Ivl::from(self.o.y),
            z - w * Ivl::from(self.o.z),
        ];
        let [x, y, z] = self
            .axes
            .map(|a| d[0] * Ivl::from(a.x) + d[1] * Ivl::from(a.y) + d[2] * Ivl::from(a.z));
        [x, y, w * self.r + z * self.slope, w]
    }

    /// At least the distance of the point `(x, y, z, w)`, `w` positive, from the frame's origin, along
    /// the world's axes: the frame's own are square only within a tolerance.
    fn off_origin(&self, [x, y, z, w]: [Ivl; 4]) -> Ivl {
        [(x, self.o.x), (y, self.o.y), (z, self.o.z)]
            .into_iter()
            .fold(Ivl::from(0.0), |s, (c, o)| {
                s + Ivl::from((c / w - Ivl::from(o)).mag())
            })
    }

    /// Whether `p` is within `reach` of the wall, as computed: which rims are worth the proof.
    fn near(&self, p: Point3, reach: f64) -> bool {
        let [x, y, r, _] = self.local([p.x, p.y, p.z, 1.0].map(Ivl::from));
        let off = ((x.square() + y.square()).sqrt() - r) * self.cos;
        off.mig() <= reach
    }
}

/// `C(n, k)`, enclosed: past degree 27 across the products are rounded.
fn choose(n: usize, k: usize) -> Ivl {
    (0..k).fold(Ivl::from(1.0), |c, i| {
        #[allow(clippy::cast_precision_loss)] // degrees
        let (a, b) = ((n - i) as f64, (i + 1) as f64);
        c * Ivl::from(a) / Ivl::from(b)
    })
}

/// `x` to the power `k`.
fn power(x: Ivl, k: usize) -> Ivl {
    (0..k).fold(Ivl::from(1.0), |p, _| p * x)
}

/// A patch as the proof reads it: the coefficients of `N`, `rows[j]` the `j`th row from the side the
/// patch is read from, each along that side, and what the net's own points give over it.
struct Heights {
    rows: Vec<Vec<Ivl>>,
    /// The weights.
    w: Ivl,
    /// The least of the weights along the side.
    rim: f64,
    /// The wall's radius at the points' heights.
    r: Ivl,
    /// The most `rho + R` of a point of it.
    sum: f64,
    /// The most distance of a point of it from the frame's origin.
    far: f64,
}

/// [`Heights`] of `patch` read from its side at the least or greatest (`high`) `u` (`along_v`: the
/// side runs along `v`) or `v`. `None` where a weight or the wall's radius is not proved positive.
fn heights(patch: &Patch, wall: &Wall, along_v: bool, high: bool) -> Option<Heights> {
    let (p, q) = patch.degrees;
    // the degrees across from the side and along it
    let (da, db) = if along_v { (p, q) } else { (q, p) };
    let (mut w, mut r) = (None::<Ivl>, None::<Ivl>);
    let (mut sum, mut far) = (0.0_f64, 0.0_f64);
    let mut rim = f64::INFINITY;
    let mut net = Vec::with_capacity(da + 1);
    for from_side in 0..=da {
        let i = if high { da - from_side } else { from_side };
        let mut row = Vec::with_capacity(db + 1);
        for j in 0..=db {
            let (h, e) = patch.net.get(if along_v {
                i * (q + 1) + j
            } else {
                j * (q + 1) + i
            })?;
            let [h0, h1, h2, h3] = *h;
            let [e0, e1, e2, e3] = *e;
            let own = [(h0, e0), (h1, e1), (h2, e2), (h3, e3)]
                .map(|(h, e)| Ivl::from(h) + Ivl::new(-e, e));
            let c = wall.local(own);
            let [x, y, rad, weight] = c;
            if !weight.is_positive() || !rad.is_positive() {
                return None;
            }
            if from_side == 0 {
                rim = rim.min(weight.lo);
            }
            let at = rad / weight;
            w = Some(w.map_or(weight, |o| o.hull(weight)));
            r = Some(r.map_or(at, |o| o.hull(at)));
            let size = |v: Ivl| Ivl::from(v.mag());
            // convex in the point, so its most is at a point of the net (the weights positive)
            sum = sum.max((size(x / weight) + size(y / weight) + size(at)).hi);
            far = far.max(wall.off_origin(own).hi);
            row.push(c);
        }
        net.push(row);
    }
    let mut rows = vec![vec![Ivl::from(0.0); 2 * db + 1]; 2 * da + 1];
    for (i, a_row) in net.iter().enumerate() {
        for (k, b_row) in net.iter().enumerate() {
            let across = choose(da, i) * choose(da, k) / choose(2 * da, i + k);
            let out = rows.get_mut(i + k)?;
            for (j, [ax, ay, ar, _]) in a_row.iter().enumerate() {
                for (l, [bx, by, br, _]) in b_row.iter().enumerate() {
                    let along = choose(db, j) * choose(db, l) / choose(2 * db, j + l);
                    let slot = out.get_mut(j + l)?;
                    *slot = *slot + across * along * (*ax * *bx + *ay * *by - *ar * *br);
                }
            }
        }
    }
    Some(Heights {
        rows,
        w: w?,
        rim,
        r: r?,
        sum,
        far,
    })
}

/// The two halves of a row along the rim (de Casteljau at the middle).
fn halved(row: &[Ivl]) -> [Vec<Ivl>; 2] {
    let half = Ivl::from(0.5);
    let mut c = row.to_vec();
    let (mut low, mut high) = (Vec::new(), Vec::new());
    while let (Some(a), Some(b)) = (c.first(), c.last()) {
        low.push(*a);
        high.push(*b);
        c = c
            .windows(2)
            .map(|w| w.iter().fold(Ivl::from(0.0), |s, x| s + *x) * half)
            .collect();
    }
    high.reverse();
    [low, high]
}

/// Whether a piece at the rim lies along the wall from the rim to wherever `|N| <= n` may hold on it
/// (module docs), its `rows` times the sign the net leaves the wall to: `|N|` is there at most what
/// `room` allows up to that `x0`. `false` where no count of rows proves it.
fn along_the_wall(rows: &[Vec<Ivl>], n: f64, room: &dyn Fn(Ivl) -> f64) -> bool {
    let d = rows.len().saturating_sub(1);
    let ends: Vec<(f64, f64)> = rows
        .iter()
        .map(|r| {
            r.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                    (lo.min(c.lo), hi.max(c.hi))
                })
        })
        .collect();
    (1..=d).any(|k| {
        let (rim, rest) = ends.split_at(k);
        let m = rest.iter().fold(f64::INFINITY, |m, e| m.min(e.0));
        if !(m > 0.0 && m.is_finite()) {
            return false;
        }
        let e = rim.iter().fold(0.0_f64, |e, r| e.max(-r.0));
        let need = Ivl::from(e) + Ivl::from(n);
        let share = |x: f64| {
            let x = Ivl::from(x);
            choose(d, k) * power(x, k) * power(Ivl::from(1.0) - x, d - k)
        };
        // the least `x0` tried is where the first term alone would do; the last is a half
        #[allow(clippy::cast_precision_loss)] // a degree
        let first = scx_num::fmath::powf((need / (Ivl::from(m) * choose(d, k))).hi, 1.0 / k as f64)
            .max(1e-9);
        let Some(x0) = (0..64)
            .scan(first, |x, _| {
                *x *= 1.05;
                Some(*x)
            })
            .take_while(|x| *x <= 0.5)
            .find(|x| (Ivl::from(m) * share(*x)).lo > need.hi)
        else {
            return false;
        };
        let most = ends.iter().enumerate().fold(Ivl::from(0.0), |s, (j, r)| {
            s + Ivl::from(r.1.max(0.0)) * choose(d, j) * power(Ivl::from(x0), j)
        });
        most.hi.max(e) <= room(Ivl::from(x0))
    })
}

/// Whether the round read as `read` is proved to meet a face within `off` of the cylinder or cone
/// `wall` only along one of its rims, an edge of its face, to within `reach` (module docs).
pub(crate) fn stands_clear(read: &NetRead<'_>, (wall, off): (&Surface, f64), reach: f64) -> bool {
    let (Some(wall), Surface::Nurbs(net)) = (Wall::of(wall, off), read.net()) else {
        return false;
    };
    let Some(gap) = read.strayed() else {
        return false;
    };
    let (d, uv) = (net.domain(), read.uv());
    let mid = d.min().lerp(d.max(), 0.5);
    let sides = [
        (
            true,
            false,
            uv.x_min() <= d.x_min(),
            Point2::new(d.x_min(), mid.y),
        ),
        (
            true,
            true,
            uv.x_max() >= d.x_max(),
            Point2::new(d.x_max(), mid.y),
        ),
        (
            false,
            false,
            uv.y_min() <= d.y_min(),
            Point2::new(mid.x, d.y_min()),
        ),
        (
            false,
            true,
            uv.y_max() >= d.y_max(),
            Point2::new(mid.x, d.y_max()),
        ),
    ];
    // perf: a point of each rim the face ends at, for a round beside a cylinder or a cone; then, for a
    // rim that starts on the wall, the net's Bézier patches, which the general intersector
    // would otherwise build to trace the pair
    let mut pieces = None;
    let across =
        |along_v: bool, high: bool| sides.iter().any(|s| s.0 == along_v && s.1 != high && s.2);
    sides.into_iter().any(|(along_v, high, reaches, at)| {
        reaches
            && across(along_v, high)
            && wall.near(read.net().point(at), reach)
            && clear_from(
                net,
                pieces.get_or_insert_with(|| patches(net)),
                &wall,
                (along_v, high),
                gap,
                reach,
            )
    })
}

/// [`stands_clear`] from the one rim: the one at the least or greatest (`high`) `u` (`along_v`) or `v`.
fn clear_from(
    net: &NurbsSurface<3>,
    pieces: &[Patch],
    wall: &Wall,
    (along_v, high): (bool, bool),
    gap: f64,
    reach: f64,
) -> bool {
    let d = net.domain();
    let mut sign = None::<f64>;
    pieces.iter().all(|p| {
        let at_rim = match (along_v, high) {
            (true, false) => p.lo.x <= d.x_min(),
            (true, true) => p.hi.x >= d.x_max(),
            (false, false) => p.lo.y <= d.y_min(),
            (false, true) => p.hi.y >= d.y_max(),
        };
        let at_far = match (along_v, high) {
            (true, false) => p.hi.x >= d.x_max(),
            (true, true) => p.lo.x <= d.x_min(),
            (false, false) => p.hi.y >= d.y_max(),
            (false, true) => p.lo.y <= d.y_min(),
        };
        let Some(h) = heights(p, wall, along_v, high) else {
            return false;
        };
        // the side the net leaves the wall to, read where it is farthest from the rim
        let Some(c) = h.rows.last().and_then(|r| r.first()) else {
            return false;
        };
        let s = *sign.get_or_insert(if c.lo > 0.0 { 1.0 } else { -1.0 });
        let rows: Vec<Vec<Ivl>> = h
            .rows
            .iter()
            .map(|r| r.iter().map(|c| *c * Ivl::from(s)).collect())
            .collect();
        let g = Ivl::from(gap) + Ivl::from(wall.off) + wall.lean * Ivl::from(h.far);
        // The most of `|N|` at a point of the patch within `by` of the wall.
        let within = |by: Ivl| (by * h.w.square() * Ivl::from(h.sum) / wall.cos).hi;
        if at_far {
            let off = within(Ivl::from(reach) + g);
            if !rows.last().is_some_and(|r| r.iter().all(|c| c.lo > off)) {
                return false;
            }
        }
        if !at_rim {
            let off = within(g);
            return rows.iter().flatten().all(|c| c.lo > off);
        }
        // `rho + R` at a point within the coincidence of the wall
        let about = Ivl::from(2.0) * h.r + Ivl::new(-1.0, 1.0) * Ivl::from(reach) / wall.cos;
        let scale = h.w.square() * about / wall.cos;
        let n = (scale * g).hi;
        if !(scale.is_positive() && n.is_finite()) {
            return false;
        }
        // The most of `|N|` that is within the coincidence, less the gap, up to `x0`: the weight there
        // is at least the rim row's share of it (a round's weights fall steeply to its middle).
        let da = rows.len() / 2;
        let room = |x0: Ivl| {
            let w = Ivl::from(h.rim) * power(Ivl::from(1.0) - x0, da);
            ((Ivl::from(reach) - g) * Ivl::from((w.square() * about / wall.cos).lo)).lo
        };
        let mut open = vec![(rows, 0)];
        while let Some((rows, depth)) = open.pop() {
            if along_the_wall(&rows, n, &room) {
                continue;
            }
            if depth == HALVINGS {
                return false;
            }
            let (low, up) = rows
                .iter()
                .map(|r| {
                    let [a, b] = halved(r);
                    (a, b)
                })
                .unzip();
            open.push((low, depth + 1));
            open.push((up, depth + 1));
        }
        true
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Cylinder;

    const REACH: f64 = 1e-5;

    /// The cylinder about z of this radius.
    fn cylinder(r: f64) -> Surface {
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// A net whose rim (`v` 0) is the ruling through (10, 0), 5 long, and whose sections are the
    /// Bézier curves of these points in the plane across the axis.
    fn sheet(section: &[[f64; 2]]) -> Surface {
        let p = section.len() - 1;
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap();
        let points = [0.0, 5.0]
            .iter()
            .flat_map(|z| section.iter().map(move |[x, y]| [*x, *y, *z]))
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, p + 1, points).unwrap(), None).unwrap(),
        ))
    }

    fn clear(section: &[[f64; 2]], r: f64) -> bool {
        let s = sheet(section);
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        stands_clear(&read, (&cylinder(r), 0.0), REACH)
    }

    /// A wall that is a net, its points within `off` of the cylinder (row PF8611): `off` counts as the
    /// gap does. At a hundredth of the coincidence the contact is proved. At a whole one it is not,
    /// nor where the sheet comes back to within `off` of the cylinder away from its rim.
    #[test]
    fn how_far_a_net_wall_may_be_off_the_cylinder_is_counted() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let s = sheet(&[[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]]);
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        assert!(stands_clear(&read, (&cylinder(10.0), 0.01 * REACH), REACH));
        assert!(!stands_clear(&read, (&cylinder(10.0), REACH), REACH));
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 3.0).unwrap();
        let s = dipping([10.000_000_1, 10.000_000_1]);
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        assert!(stands_clear(&read, (&cylinder(10.0), 0.0), REACH));
        // the third row, (10 + 1e-7, 0.002), is 3e-7 off the cylinder
        assert!(stands_clear(&read, (&cylinder(10.0), 2e-7), REACH));
        assert!(!stands_clear(&read, (&cylinder(10.0), 4e-7), REACH));
    }

    /// `x² + y² - 100` along the section (10, 0), (10, 5), (12, 10) is
    /// `140 x² + 4 x⁴ > 0` past the rim; with a third point at (8, 10) too, `60 x² + 4 x⁴`; and
    /// inside the wall, straight in from the rim, below 0.
    #[test]
    fn a_sheet_leaving_the_wall_to_one_side_meets_it_only_along_its_rim() {
        assert!(clear(&[[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]], 10.0));
        assert!(clear(&[[10.0, 0.0], [10.0, 5.0], [8.0, 10.0]], 10.0));
        assert!(clear(&[[10.0, 0.0], [7.0, 0.0]], 10.0));
    }

    /// Third point (6, 6): the sheet starts outside and ends inside, `-28` at its end; third point
    /// (2, 9.8): it ends 0.002 outside after a stretch inside (`-15.4` at the parameter 0.71).
    #[test]
    fn a_sheet_that_meets_the_wall_again_is_not_clear() {
        assert!(!clear(&[[10.0, 0.0], [10.0, 5.0], [6.0, 6.0]], 10.0));
        assert!(!clear(&[[10.0, 0.0], [10.0, 5.0], [2.0, 9.8]], 10.0));
    }

    /// A wall a hundredth inside the rim is met nowhere, and one a hundredth outside is crossed
    /// 0.038 of the way over: neither is this contact.
    #[test]
    fn a_rim_off_the_wall_is_not_this_contact() {
        let s = [[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]];
        assert!(!clear(&s, 9.99));
        assert!(!clear(&s, 10.01));
    }

    /// `x² + y² - 100` along the section (10, 0), (10, 0.1), (9.998, 0.2) is `y⁴ / 400`, 4e-6 at most:
    /// to one side of the wall, but within 2e-7 of it all over. The two are one place.
    #[test]
    fn a_film_along_the_wall_does_not_leave_it() {
        assert!(!clear(&[[10.0, 0.0], [10.0, 0.1], [9.998, 0.2]], 10.0));
    }

    /// Straight in both directions, `v` in three spans: the rim (10, 0), then out to (11, 0.001), back
    /// to `dip` (1 at one end, 0 at the other, in the first coordinate) and out again.
    fn dipping(dip: [f64; 2]) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let points = [0.0, 1.0]
            .into_iter()
            .zip(dip)
            .flat_map(|(z, x)| {
                [
                    [10.0, 0.0, z],
                    [11.0, 0.001, z],
                    [x, 0.002, z],
                    [11.0, 0.003, z],
                ]
            })
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, 4, points).unwrap(), None).unwrap(),
        ))
    }

    /// The net keeps one side of the wall over its domain, and the face, whose box runs a millionth
    /// past it, crosses the wall again on that run, far from the rim (review 1277D). With the third
    /// row well away from the wall the same box is clear.
    #[test]
    fn a_net_that_comes_within_the_gap_of_the_wall_away_from_its_rim_is_not_clear() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0 + 1e-6, 3.0).unwrap();
        let tried = |dip: [f64; 2]| {
            let s = dipping(dip);
            let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
            // the run past the domain, the third row's 1e-7 well under it
            assert!(read.strayed().unwrap() > 0.9e-6);
            stands_clear(&read, (&cylinder(10.0), 0.0), REACH)
        };
        assert!(!tried([11.000_000_1, 10.000_000_1]));
        assert!(!tried([10.000_000_1, 10.000_000_1]));
        assert!(tried([11.1, 10.1]));
    }

    /// An axis that leans by `2^-50`: `2^35` along it the wall read about the stored axes is `3e-5` off
    /// the face's own points (review 1277D). Near the origin the same sheet, on the wall, is clear.
    #[test]
    fn a_leaning_axis_is_counted_along_the_wall() {
        let x = Vec3::new(1.0, 0.0, 8.881_784_197_001_252e-16);
        let frame = Frame::from_axes(Point3::ORIGIN, x, Vec3::Z).unwrap();
        let wall =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
        let tried = |x: f64, z: f64| {
            let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [x, 0.0, z],
                [11.0, 0.0, z],
                [x, 0.0, z + 1.0],
                [11.0, 0.0, z + 1.0],
            ];
            let net = Net::new(2, 2, points).unwrap();
            let s = Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(along.clone(), along, net, None).unwrap(),
            ));
            let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
            stands_clear(&read, (&wall, 0.0), REACH)
        };
        assert!(tried(10.0, 0.0));
        assert!(!tried(10.0 - 3.051_757_812_5e-5, 34_359_738_368.0));
    }

    /// `C(56, 24)`, of a net of degree 28, by the products of doubles comes out one too many.
    #[test]
    fn a_binomial_of_a_high_degree_is_enclosed() {
        let (c, exact) = (choose(56, 24), 4_355_031_703_297_275.0);
        assert!(c.lo <= exact && exact <= c.hi, "{c:?}");
        assert!(c.hi - c.lo < 1e3, "{c:?}");
    }

    /// A rim within the coincidence of the wall is on it, by the pair's own reading; past it is not.
    #[test]
    fn a_rim_within_the_coincidence_is_on_the_wall() {
        let s = [[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]];
        assert!(clear(&s, 10.0 + 0.2 * REACH));
        assert!(!clear(&s, 10.0 + 3.0 * REACH));
    }
}
