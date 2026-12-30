// Written for solidcorex. Apache-2.0.
//! A straight wall of a loft that turns round between the sections (PF7471, solidcore's
//! `refuse_crossing_walls`, #30969): its two rails pass through each other, and so do the walls
//! beside it where both leave it to one side.
//!
//! Let the wall lie along one direction `d` in every slice across the skin, so that its rails `a`
//! and `b` differ by a multiple of `d` only, its signed width `(b - a) . d`. Seen along `d` the
//! two rails are one curve, and walls that leave it to one side are the one beyond the other where
//! the width is positive and before it where it is negative: they cross beside the rails, near
//! where the width is 0. Where the two leave to opposite sides, as at a step whose corner moves
//! past the wall below it, they never meet there and nothing is wrong.
//!
//! That only says where to look, for no stored wall is straight but for rounding, and what rounding
//! hides may keep the walls apart. The loft is refused for one place where the two walls beside
//! the straight one are proved to go through each other ([`super::pierce`]).
//!
//! Unlike the pin, which reads a wall along a coordinate axis at 32 places and proves nothing,
//! this reads any direction, and the width where it is least too.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::{dot, less, line, parts};
use super::pierce::Pair;
use super::touches::{Meets, turns};

/// How many parts of each span across the sections a wall's width is read in, besides the places
/// where it is least or most.
const PARTS: u32 = 16;
/// How often the stretch in which a width changes sign is halved, at most.
const HALVED: u32 = 40;
/// The rounding of a control point's reading, over the net's reach, with room to spare. Only which
/// walls are looked at depends on it.
const ROUNDING: f64 = 1.0e-12;
/// How far, over its greatest width, a wall may lie off one direction between the sections and
/// still be looked at: corners turned in a sketch and typed to a few decimals leave a wall's
/// direction a little different from section to section (solidcore #38139). Only which walls are
/// looked at depends on it: the crossing is proved on the walls as they are.
const LEAN: f64 = 1.0 / 64.0;

/// The place on `skin` at which the neighbours of a straight wall that turns round are proved to
/// cross, and how far that wall is turned round for ([`Reversal::by`]). `us` are the rails, the
/// first and the last being one, and `on` the control line on each. Walls in one line with each
/// other are read as one.
pub(super) fn reversed(
    skin: &NurbsSurface<3>,
    us: &[f64],
    on: &[Option<usize>],
    zone: f64,
) -> Option<([f64; 2], f64)> {
    let net = Net::new(skin)?;
    let walls: Vec<Option<[usize; 2]>> = on
        .windows(2)
        .map(|w| match *w {
            [Some(a), Some(b)] if a < b => Some([a, b]),
            _ => None,
        })
        .collect();
    let faces = walls.len();
    // The way of each wall, and how far off it the wall may lie.
    let ways: Vec<Option<(Vec3, f64)>> = walls.iter().map(|w| net.leaning((*w)?)).collect();
    // The way `d` of a wall that goes on in the line of the one before it.
    let goes_on = |j: usize, (d, within): (Vec3, f64)| {
        let wall = walls.get(j).copied().flatten()?;
        ways.get(j).copied().flatten()?;
        Some((wall[0]..=wall[1]).all(|c| net.off(wall[0], c, d) <= within))
    };
    for (j, d) in ways.iter().enumerate() {
        let Some(way) = *d else { continue };
        let d = way.0;
        let before = (j + faces - 1) % faces;
        if goes_on(before, way) == Some(true) {
            continue;
        }
        let last = (0..faces)
            .map(|k| (j + k) % faces)
            .take_while(|&k| goes_on(k, way) == Some(true))
            .last();
        let Some(last) = last.filter(|&k| (k + 1) % faces != j) else {
            continue;
        };
        let after = (last + 1) % faces;
        let (Some(Some([a, _])), Some(Some([_, b]))) = (walls.get(j), walls.get(last)) else {
            continue;
        };
        let wall = Width {
            rails: [net.lines.get(*a)?, net.lines.get(*b)?],
            d,
        };
        // perf: only a wall some of whose control widths are negative and some positive is searched:
        // the width is a mean of them, of positive weights. Searching every
        // straight wall made a loft through 64 sections cost three times as much.
        if !wall.may_turn() {
            continue;
        }
        let beside = Pair {
            walls: [
                [us.get(before + 1).copied()?, us.get(before).copied()?],
                [us.get(after).copied()?, us.get(after + 1).copied()?],
            ],
            d,
        };
        let crossed = wall
            .reversals(zone)
            .into_iter()
            .find_map(|turn| Some((beside.crossed(skin, &turn, zone)?, turn.by())));
        if crossed.is_some() {
            return crossed;
        }
    }
    None
}

/// Where the straight wall of `skin` from the rail `u` on turns round, whatever is beside it: its
/// width along itself is proved past `zone` one way and then the other, and the place is near where
/// it is 0 between them. With [`Reversal::by`].
pub(super) fn narrowed(
    skin: &NurbsSurface<3>,
    us: &[f64],
    on: &[Option<usize>],
    u: f64,
    zone: f64,
) -> Option<([f64; 2], f64)> {
    let net = Net::new(skin)?;
    let j = us.iter().position(|x| x.total_cmp(&u).is_eq())?;
    let (a, b) = ((*on.get(j)?)?, (*on.get(j + 1)?)?);
    let d = net.straight([a, b])?;
    let rails = [net.lines.get(a)?, net.lines.get(b)?];
    let wall = Width { rails, d };
    let turn = wall.reversals(zone).into_iter().next()?;
    Some(([u, turn.v], turn.by()))
}

/// A skin's control lines across the sections.
struct Net {
    lines: Vec<NurbsCurve<3>>,
    /// How far off a line a control point may be by rounding.
    noise: f64,
}

impl Net {
    /// `None` for a skin with a weight that is not positive.
    fn new(skin: &NurbsSurface<3>) -> Option<Self> {
        let positive = skin
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        let across = skin.knot_vector(ParamAxis::V);
        let count = positive.then(|| skin.points().nrows())?;
        let lines: Option<Vec<_>> = (0..count).map(|c| line(skin, across, c)).collect();
        let reach = skin
            .points()
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        Some(Self {
            lines: lines?,
            noise: reach * ROUNDING,
        })
    }

    /// The most that control line `c` differs from line `a` square to `d`, their stored weighted
    /// points over `a`'s weights; infinite where the weights do not go alike, so that equal
    /// control points are not equal lines.
    fn off(&self, a: usize, c: usize, d: Vec3) -> f64 {
        let (Some(p), Some(q)) = (self.lines.get(a), self.lines.get(c)) else {
            return f64::INFINITY;
        };
        let at = |w: Option<&[f64]>, i: usize| w.and_then(|w| w.get(i).copied()).unwrap_or(1.0);
        let ratio = |i: usize| at(q.weights(), i) / at(p.weights(), i);
        let first = ratio(0);
        let points = p.points().iter().zip(q.points()).enumerate();
        points
            .map(|(i, (&p, &q))| {
                let r = ratio(i) / first;
                if (r - 1.0).abs() > ROUNDING {
                    return f64::INFINITY;
                }
                (Vec3::from_array(q) * r - Vec3::from_array(p))
                    .cross(d)
                    .length()
            })
            .fold(0.0, f64::max)
    }

    /// The one direction the wall of control lines `a..=b` lies along in every slice.
    fn straight(&self, wall: [usize; 2]) -> Option<Vec3> {
        let (d, _) = self.widest(wall)?;
        self.within(wall, d, self.noise).then_some(d)
    }

    /// The direction the wall of control lines `a..=b` lies along in every slice, and how far off
    /// it the wall may be: rounding, or [`LEAN`] of its greatest width where it leans by more.
    fn leaning(&self, wall: [usize; 2]) -> Option<(Vec3, f64)> {
        let (d, width) = self.widest(wall)?;
        [self.noise, LEAN * width]
            .into_iter()
            .find(|&off| self.within(wall, d, off))
            .map(|off| (d, off))
    }

    /// Whether the control lines `a..=b` lie within `off` of `a` square to `d`.
    fn within(&self, [a, b]: [usize; 2], d: Vec3, off: f64) -> bool {
        (a..=b).all(|c| self.off(a, c, d) <= off)
    }

    /// The direction from control line `a` to `b` where they are farthest apart, and how far.
    fn widest(&self, [a, b]: [usize; 2]) -> Option<(Vec3, f64)> {
        let (p, q) = (self.lines.get(a)?, self.lines.get(b)?);
        let most = p
            .points()
            .iter()
            .zip(q.points())
            .map(|(&p, &q)| Point3::from_array(q) - Point3::from_array(p))
            .max_by(|x, y| x.length_squared().total_cmp(&y.length_squared()))?;
        Some((most.normalized()?.into(), most.length()))
    }
}

/// A straight wall's rails across the sections, and the one direction from the one to the other.
struct Width<'a> {
    rails: [&'a NurbsCurve<3>; 2],
    d: Vec3,
}

impl Width<'_> {
    /// The wall's signed width at `v`.
    fn at(&self, v: f64) -> Ivl {
        let [a, b] = self
            .rails
            .map(|c| c.point_over(Ivl::from(v), Approach::Above));
        dot(less(b, a), self.d.to_array().map(Ivl::from))
    }

    /// Where the width may be least or most: the stationary places of its numerator, exactly the
    /// width's own where the rails' weights are one all along.
    fn least(&self) -> Vec<f64> {
        let [a, b] = self.rails;
        let apart = |(&p, &q): (&[f64; 3], &[f64; 3])| {
            (Point3::from_array(q) - Point3::from_array(p)).to_array()
        };
        let points = a.points().iter().zip(b.points()).map(apart).collect();
        let weights = a.weights().map(<[f64]>::to_vec);
        let Ok(apart) = NurbsCurve::new(a.knot_vector().clone(), points, weights) else {
            return Vec::new();
        };
        turns(&Meets::new(&apart), (Point3::ORIGIN, self.d))
    }

    /// Whether the control widths have both signs: where not, neither has the width.
    fn may_turn(&self) -> bool {
        let [a, b] = self.rails.map(NurbsCurve::points);
        let wide = |(&p, &q)| (Point3::from_array(q) - Point3::from_array(p)).dot(self.d);
        let widths = || a.iter().zip(b).map(wide);
        widths().any(|w| w > 0.0) && widths().any(|w| w < 0.0)
    }

    /// The sign of the width at `v`, where it is proved more than `zone`.
    fn clear(&self, v: f64, zone: f64) -> Option<bool> {
        let w = self.at(v);
        (w.lo > zone)
            .then_some(true)
            .or_else(|| (w.hi < -zone).then_some(false))
    }

    fn knots(&self) -> Vec<f64> {
        let [a, _] = self.rails;
        a.knot_vector().breakpoints().map(|(t, _)| t).collect()
    }

    /// Where to read the width, in order. However short the stretch the wall is turned round for,
    /// its width is least inside it.
    fn places(&self) -> Vec<f64> {
        let knots = self.knots();
        let mut places: Vec<f64> = knots.windows(2).flat_map(|w| parts(w, PARTS)).collect();
        places.extend(self.least());
        places.extend(knots.last());
        places.sort_by(f64::total_cmp);
        places
    }

    /// The width at `v` as a number.
    fn about(&self, v: f64) -> f64 {
        let [a, b] = self
            .rails
            .map(|c| Point3::from_array(c.point_over(v, Approach::Above)));
        (b - a).dot(self.d)
    }

    /// About where the width goes through 0, between two places it is proved past `zone` at, one way
    /// and the other, and the widths there.
    fn reversals(&self, zone: f64) -> Vec<Reversal> {
        // perf: read as a number everywhere, and proved only where it is widest between two zeros.
        let mut widest: Vec<(f64, f64)> = Vec::new();
        for v in self.places() {
            let w = self.about(v);
            if w.abs() <= zone {
                continue;
            }
            match widest.last_mut() {
                Some(last) if (last.1 > 0.0) == (w > 0.0) => {
                    if w.abs() > last.1.abs() {
                        *last = (v, w);
                    }
                }
                _ => widest.push((v, w)),
            }
        }
        let zero = |[(mut from, was), (mut to, _)]: [(f64, f64); 2]| {
            for _ in 0..HALVED {
                let mid = f64::midpoint(from, to);
                let w = self.about(mid);
                if w == 0.0 {
                    return mid;
                }
                if (w > 0.0) == (was > 0.0) {
                    from = mid;
                } else {
                    to = mid;
                }
            }
            f64::midpoint(from, to)
        };
        let turned = widest.windows(2).filter_map(|w| match *w {
            [p, q] if self.clear(p.0, zone)? != self.clear(q.0, zone)? => Some(Reversal {
                v: zero([p, q]),
                widths: [p.1.min(q.1), p.1.max(q.1)],
            }),
            _ => None,
        });
        turned.collect()
    }
}

/// A straight wall's turn: about where its width is 0, and its widest either way beside that.
pub(super) struct Reversal {
    pub(super) v: f64,
    pub(super) widths: [f64; 2],
}

impl Reversal {
    /// How wide the wall is where it is turned round, or where it is not where that is less.
    fn by(&self) -> f64 {
        let [back, on] = self.widths;
        back.abs().min(on.abs())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net as Grid;

    use super::*;

    const ZONE: f64 = 1.0e-5;
    /// A Bezier of degree 2 across the sections, and two that meet at a half in a corner.
    const ONE: &[f64] = &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    const TWO: &[f64] = &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];

    /// The place found on a skin straight along its sections between the corners of a ring, each
    /// given by its control points `(x, y)` across them, 5 apart along z from `z`. Every row is a
    /// rail but those of `inner`; `weights` holds the rows' weights where they are not 1.
    fn placed(
        across: &[f64],
        z: f64,
        ring: &[Vec<[f64; 2]>],
        inner: &[usize],
        weights: Option<&[Vec<f64>]>,
    ) -> Option<[f64; 2]> {
        let rows = ring.len() + 1;
        let end = f64::from(u32::try_from(rows - 1).unwrap());
        let mut along = vec![0.0];
        along.extend((0_u32..).take(rows).map(f64::from));
        along.push(end);
        let closed = || ring.iter().chain(ring.first());
        let points: Vec<[f64; 3]> = closed()
            .flat_map(|row| {
                (0_u32..)
                    .zip(row)
                    .map(|(k, &[x, y])| [x, y, z + 5.0 * f64::from(k)])
            })
            .collect();
        let cols = ring[0].len();
        let weights = weights.map(|w| {
            let all = w.iter().chain(w.first()).flatten().copied().collect();
            Grid::new(rows, cols, all).unwrap()
        });
        let skin = NurbsSurface::new(
            KnotVector::new(1, along).unwrap(),
            KnotVector::new(2, across.to_vec()).unwrap(),
            Grid::new(rows, cols, points).unwrap(),
            weights,
        )
        .unwrap();
        let on: Vec<Option<usize>> = (0..rows).filter(|c| !inner.contains(c)).map(Some).collect();
        let us: Vec<f64> = on
            .iter()
            .map(|c| f64::from(u32::try_from(c.unwrap()).unwrap()))
            .collect();
        reversed(&skin, &us, &on, ZONE).map(|(at, _)| at)
    }

    /// `left`, `a`, `b`, `right` and a top at y = 3: `a` stays on the z axis, `b` goes over `w` and
    /// `h`, and the walls beside the bottom leave it by `(-2, 1)` and `(2, side)`.
    fn funnel(w: [f64; 3], h: [f64; 3], side: f64) -> Vec<Vec<[f64; 2]>> {
        let row = |f: &dyn Fn(f64, f64) -> [f64; 2]| {
            w.iter().zip(h).map(|(&w, h)| f(w, h)).collect::<Vec<_>>()
        };
        vec![
            row(&|_, _| [-2.0, 1.0]),
            row(&|_, _| [0.0, 0.0]),
            row(&|w, h| [w, h]),
            row(&|w, h| [w + 2.0, h + side]),
            row(&|w, _| [w + 2.0, 3.0]),
            row(&|_, _| [-2.0, 3.0]),
        ]
    }

    /// `(3 - 4 v)^2 - less`, as control widths.
    fn dips(less: f64) -> [f64; 3] {
        [9.0 - less, -3.0 - less, 1.0 - less]
    }

    /// Climbing by 0.0006 along the loft, `b` is above `a`: at every height `y` the right wall is
    /// right of the left one by `w + 4 y - 2 h >= w + 2 h`, never less than 0.0006999, though `w`
    /// itself goes to -0.0002. Far out along z the climb is less than a control point's rounding is
    /// taken for, and the bottom reads as straight.
    #[test]
    fn walls_kept_apart_by_less_than_the_rounding_do_not_cross() {
        let climbs = [0.0, 0.0003, 0.0006];
        for z in [0.0, 1.0e9] {
            assert_eq!(
                placed(ONE, z, &funnel(dips(2e-4), climbs, 1.0), &[], None),
                None
            );
        }
    }

    /// With no climb the same walls cross, up to a height of 0.00005. So they do with the climb
    /// where the bottom is a whole unit turned round: at `y = h` the right wall is `w + 2 h` from
    /// the left one, which is below 0.
    #[test]
    fn walls_that_cross_are_found_far_out_too() {
        for z in [0.0, 1.0e9] {
            let at = placed(ONE, z, &funnel(dips(2e-4), [0.0; 3], 1.0), &[], None);
            let [u, v] = at.unwrap();
            // They cross at the height `y = -w / 4`, and the wall is 1 high over 1 in u.
            let slope = 3.0 - 4.0 * v;
            let w = slope * slope - 2e-4;
            assert!((u - 2.0 + 0.25 * w).abs() < 1e-7, "{z}: {u} {v}");
        }
        let climbs = [0.0, 0.0003, 0.0006];
        assert!(placed(ONE, 1.0e9, &funnel(dips(1.0), climbs, 1.0), &[], None).is_some());
    }

    /// The right wall leaves downward: the two never meet beside the bottom.
    #[test]
    fn walls_to_opposite_sides_do_not_cross() {
        for (z, less) in [(0.0, 2e-4), (0.0, 1.0), (1.0e9, 2e-4), (1.0e9, 1.0)] {
            let ring = funnel(dips(less), [0.0; 3], -1.0);
            assert_eq!(placed(ONE, z, &ring, &[], None), None, "{z} {less}");
        }
    }

    /// The left wall leaves by a control line 0.1 out and 0.0005 below the bottom, which reads as
    /// on it far out, and only then goes up: above the bottom it is left of -0.1 everywhere.
    #[test]
    fn a_control_line_passed_over_still_leads_the_wall() {
        let mut ring = funnel(dips(2e-4), [0.0; 3], 1.0);
        ring.insert(1, vec![[-0.1, -5.0e-4]; 3]);
        assert_eq!(placed(ONE, 1.0e9, &ring, &[1], None), None);
        // Turned round by more than the 0.1, the right wall does go through it.
        let mut ring = funnel(dips(1.0), [0.0; 3], 1.0);
        ring.insert(1, vec![[-0.1, -5.0e-4]; 3]);
        assert!(placed(ONE, 1.0e9, &ring, &[1], None).is_some());
    }

    /// A slot of upright walls that turns round at a corner of its rails: at every height the walls
    /// cross there and nowhere else. Where the right wall turns from up to down there, or from down
    /// to up, the two are to one side of the bottom on one side of the corner only, and meet in the
    /// one point of it.
    #[test]
    fn a_turn_at_a_repeated_knot_crosses_only_with_both_walls_to_one_side() {
        let w = [4.0, 2.0, 0.0, -0.5, -1.0];
        let slot = |up: [f64; 5]| {
            let right = w.iter().zip(up).map(|(&w, y)| [w, y]).collect();
            vec![
                vec![[0.0, 1.0]; 5],
                vec![[0.0, 0.0]; 5],
                w.map(|w| [w, 0.0]).to_vec(),
                right,
                w.map(|w| [w + 9.0, 3.0]).to_vec(),
                vec![[-9.0, 3.0]; 5],
            ]
        };
        let [_, v] = placed(TWO, 0.0, &slot([1.0; 5]), &[], None).unwrap();
        assert!((v - 0.5).abs() < 1e-9, "{v}");
        for up in [[1.0, 0.5, 0.0, -0.5, -1.0], [-1.0, -0.5, 0.0, 0.5, 1.0]] {
            assert_eq!(placed(TWO, 0.0, &slot(up), &[], None), None, "{up:?}");
        }
    }

    /// Rails of the same heights 0, 1, 0 as control points but of other weights are different
    /// curves: `b` is 0.27 above `a` where the bottom turns round, and the walls stay apart. With
    /// weights in one ratio they are one curve seen along the bottom, and the walls cross.
    #[test]
    fn equal_control_points_of_other_weights_are_not_one_line() {
        // Over the weights 1, 3, 1 the width is `((3 - 4 v)^2 - 0.0002) / w(v)`.
        let [p, q, r] = dips(2e-4);
        let mut ring = funnel([p, q / 3.0, r], [0.0; 3], 1.0);
        for row in &mut ring {
            row[1][1] += 1.0;
        }
        let (even, bent) = (vec![1.0; 3], vec![1.0, 3.0, 1.0]);
        let twice = vec![2.0, 6.0, 2.0];
        let of = |a: &Vec<f64>, b: &Vec<f64>| -> Vec<Vec<f64>> {
            [a, a, b, b, b, a].map(Clone::clone).to_vec()
        };
        let at = |w: Vec<Vec<f64>>| placed(ONE, 0.0, &ring, &[], Some(&w));
        assert_eq!(at(of(&even, &bent)), None);
        assert!(at(of(&bent, &twice)).is_some());
    }
}
