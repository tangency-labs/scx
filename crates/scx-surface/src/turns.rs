// Written for solidcorex. Apache-2.0.
//! A face's box read on the surface's own period (PF9299).
//!
//! A procedural surface or a net that closes repeats, but what the searches read of it (its
//! generator's range, its knots) is one period from the domain's base, home. A face's box may lie
//! a turn on, or run across the seam (a twisted tube's wall whose trims run from 0.85 of a period
//! before the seam to 0.12 past it). Searched as it stands such a box lost what lies outside
//! home, in silence. So the box is read at home, the whole period where it runs across the
//! seam by however little, and each hit is moved back to the box's turn.

use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;

use crate::Surface;
use crate::error::SurfaceError;
use crate::intersect::{Contact, CurveSurfaceHit};

/// The most periods a box may span. A face covers its surface once, so its box spans one and
/// its rounding, or a few on a strip that winds; a box of more is no face's.
const MOST: f64 = 64.0;

/// One direction of the box.
#[derive(Debug, Clone, Copy)]
struct Axis {
    /// What is read, at home.
    home: Extent1d,
    /// The box asked and the period, where `home` is not the box itself.
    turned: Option<(Extent1d, f64)>,
}

/// A uv box of a surface, and where it is read ([the module](self)).
#[derive(Debug, Clone, Copy)]
pub struct Turns<'a> {
    surface: &'a Surface,
    window: Extent2d,
    u: Axis,
    v: Axis,
}

/// A hit of a search over [`Turns::window`], as one of the box asked.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TurnedHit {
    /// An isolated point.
    Point {
        /// The curve's parameter.
        t: f64,
        /// The surface's parameters in the box asked: what the face's trims are read at.
        uv: Point2,
        /// The place the search found, in the window: where the surface and its net are
        /// evaluated. It is not told again from `uv`, which is rounded: about the seam that can be
        /// the wall's other side, with another normal (review 1317A).
        home: Point2,
        /// The curve's point at `t`.
        point: Point3,
        /// Crossing or tangent.
        contact: Contact,
    },
    /// The curve lies on the surface over this extent.
    Overlap {
        /// The curve parameters.
        t: Extent1d,
    },
}

/// A double of the box asked, and the place at home it stands for.
#[derive(Debug, Clone, Copy)]
struct Double {
    at: f64,
    home: f64,
}

/// One turn's copy of a place read at home ([`Axis::places`]).
#[derive(Debug, Clone, Copy)]
struct Place {
    /// Whether the box holds the copy, told exactly; else it is past an end by less than
    /// [`slack`].
    held: bool,
    /// The doubles of the box that may stand for it, the nearest first: those about a copy the
    /// box holds, the end for one past it.
    doubles: [Option<Double>; 3],
}

impl Place {
    fn doubles(&self) -> impl Iterator<Item = Double> {
        self.doubles.into_iter().flatten()
    }

    /// `at`, the place read, or the end where the copy is past it.
    fn told(&self, at: f64) -> f64 {
        let end = self.doubles().next().filter(|_| !self.held);
        end.map_or(at, |d| d.home)
    }
}

impl<'a> Turns<'a> {
    /// How the box `uv` of `surface` is read. The box itself where it lies in the surface's own
    /// period, and for every kind that takes its periods in the search.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] for a box that cannot be covered: one of more than 64
    /// periods, or so far from home that its place in the period is lost to rounding.
    pub fn of(surface: &'a Surface, uv: &Extent2d) -> Result<Self, SurfaceError> {
        let whole = |x: Extent1d| Axis {
            home: x,
            turned: None,
        };
        if !matches!(surface, Surface::Procedural(_) | Surface::Nurbs(_)) {
            return Ok(Self {
                surface,
                window: *uv,
                u: whole(uv.x_interval()),
                v: whole(uv.y_interval()),
            });
        }
        let d = surface.domain();
        let lost = SurfaceError::Undecided { t: 0.0 };
        let end = |along| match surface {
            Surface::Nurbs(net) => net.period_end(along),
            _ => None,
        };
        let u = axis(d.u, end(ParamAxis::U), uv.x_interval()).ok_or(lost)?;
        let v = axis(d.v, end(ParamAxis::V), uv.y_interval()).ok_or(lost)?;
        let window = Extent2d::from_bounds(u.home.min(), v.home.min(), u.home.max(), v.home.max())
            .ok_or(lost)?;
        Ok(Self {
            surface,
            window,
            u,
            v,
        })
    }

    /// The box to read and search, in the surface's own period.
    #[must_use]
    pub const fn window(&self) -> &Extent2d {
        &self.window
    }

    /// The hits of a search over [`Turns::window`] as hits of the box asked, those outside it
    /// left out. A point the box holds at two turns or more (the ends of a box of about a
    /// period, a longer box) is one meeting still, given at the place `rank` puts highest, the
    /// first of equals: a caller that trims the box ranks a place on the face above one off it.
    /// An overlap has no uv and is kept as it is, though the box may hold less of it.
    ///
    /// Whether the box holds a copy is told exactly, and a hit is given only at a double whose own
    /// place is within `res` of the hit's on the surface, `res` being the resolution of the
    /// search and so how well it knows the place. A copy past an end by no more than the rounding
    /// is on that end where the end is that near, else outside: the hit is left out where it has
    /// no other copy.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] for a hit the box holds where no double is that near: so far
    /// from home the doubles stand farther apart on the surface than `res`.
    pub fn hits(
        &self,
        found: Vec<CurveSurfaceHit>,
        res: Resolution,
        rank: impl Fn(Point2) -> u8,
    ) -> Result<Vec<TurnedHit>, SurfaceError> {
        let mut out = Vec::with_capacity(found.len());
        for hit in found {
            let (t, uv, point, contact) = match hit {
                CurveSurfaceHit::Point {
                    t,
                    uv,
                    point,
                    contact,
                } => (t, uv, point, contact),
                CurveSurfaceHit::Overlap { t } => {
                    out.push(TurnedHit::Overlap { t });
                    continue;
                }
            };
            if self.u.turned.is_none() && self.v.turned.is_none() {
                out.push(TurnedHit::Point {
                    t,
                    uv,
                    home: uv,
                    point,
                    contact,
                });
                continue;
            }
            let near = |u: f64, v: f64| {
                (u == uv.x && v == uv.y)
                    || (self.surface.point(Point2::new(u, v)) - self.surface.point(uv)).length()
                        <= res.zone().mm()
            };
            let mut best = None;
            for u in self.u.places(uv.x) {
                for v in self.v.places(uv.y) {
                    let stands = u
                        .doubles()
                        .flat_map(|a| v.doubles().map(move |b| (a, b)))
                        .find(|(a, b)| near(a.home, b.home));
                    let Some((a, b)) = stands else {
                        if near(u.told(uv.x), v.told(uv.y)) {
                            return Err(SurfaceError::Undecided { t });
                        }
                        continue;
                    };
                    let to = Point2::new(a.at, b.at);
                    let key = (core::cmp::Reverse(rank(to)), !(u.held && v.held));
                    if best.is_none_or(|(k, _)| key < k) {
                        best = Some((key, to));
                    }
                }
            }
            out.extend(best.map(|(_, to)| TurnedHit::Point {
                t,
                uv: to,
                home: uv,
                point,
                contact,
            }));
        }
        Ok(out)
    }
}

/// How the range `x` is read on a direction `d`; `None` where it cannot be covered. `end` is where a
/// net's own period ends ([`NurbsSurface::period_end`]); any other's ends at its base and the period.
///
/// [`NurbsSurface::period_end`]: scx_nurbs_surface::NurbsSurface::period_end
///
/// A box that runs past the seam by anything at all is read over the whole period: the stretch
/// past it, however short in the parameter, is at the period's other end, and how long it is in
/// space is not known here. Rounding only ever widens what is read.
// perf: a face that ends on the seam, its box rounded an ulp past it, is read over the whole
// period where a part would do.
fn axis(d: ParamDomain, end: Option<f64>, x: Extent1d) -> Option<Axis> {
    let ParamDomain::Periodic { period, base, .. } = d else {
        return Some(Axis {
            home: x,
            turned: None,
        });
    };
    let end = end.unwrap_or(base + period);
    if x.min() >= base && x.max() <= end {
        return Some(Axis {
            home: x,
            turned: None,
        });
    }
    let far = x.min().abs().max(x.max().abs()).max(base.abs());
    if x.length() > MOST * period || far * f64::EPSILON * 1e6 > period {
        return None;
    }
    // In one turn, clear of the seam by more than moving it rounds, the same stretch at home will
    // do, read that much wider; else the whole period.
    let slack = slack(x, period);
    let turn = ((x.min() - base) / period).floor() * period;
    let (lo, hi) = (x.min() - turn - slack, x.max() - turn + slack);
    let home = if lo >= base && hi <= end {
        Extent1d::new(lo, hi)?
    } else {
        Extent1d::new(base, end)?
    };
    Some(Axis {
        home,
        turned: Some((x, period)),
    })
}

/// What moving a place of `x` whole periods may round by, and more.
fn slack(x: Extent1d, period: f64) -> f64 {
    16.0 * f64::EPSILON * (period + x.min().abs() + x.max().abs())
}

/// The double nearest `x`, or one beside it.
fn nearest(x: &Expansion) -> f64 {
    x.exact_double().unwrap_or_else(|| x.enclosure().mid())
}

impl Axis {
    /// The copies of the place `at` read at home that the box asked holds, and those past an end
    /// of it by no more than [`slack`], each told by the exact value of `at` and its periods.
    fn places(&self, at: f64) -> impl Iterator<Item = Place> {
        let (first, last, turned) = match self.turned {
            None => (0.0, 0.0, None),
            Some((x, period)) => {
                let s = slack(x, period);
                (
                    ((x.min() - s - at) / period).ceil(),
                    ((x.max() + s - at) / period).floor(),
                    Some((x, period)),
                )
            }
        };
        core::iter::successors(Some(first), |k| Some(k + 1.0))
            .take_while(move |k| *k <= last)
            .map(move |k| {
                let Some((x, period)) = turned else {
                    return Place {
                        held: true,
                        doubles: [Some(Double { at, home: at }), None, None],
                    };
                };
                let turns = Expansion::of(k).mul(&Expansion::of(period));
                let copy = turns.add(&Expansion::of(at));
                let double = |to: f64| Double {
                    at: to,
                    home: nearest(&Expansion::of(to).sub(&turns)),
                };
                let past = |end: f64| Place {
                    held: false,
                    doubles: [Some(double(end)), None, None],
                };
                if copy.sub(&Expansion::of(x.min())).sign() < 0 {
                    return past(x.min());
                }
                if copy.sub(&Expansion::of(x.max())).sign() > 0 {
                    return past(x.max());
                }
                let to = nearest(&copy);
                let mut doubles = [to, to.next_down(), to.next_up()]
                    .map(|to| (x.min()..=x.max()).contains(&to).then(|| double(to)));
                let off = |d: &Option<Double>| d.map_or(f64::INFINITY, |d| (d.home - at).abs());
                doubles.sort_by(|a, b| off(a).total_cmp(&off(b)));
                Place {
                    held: true,
                    doubles,
                }
            })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;
    use crate::intersect::intersect_curve;

    fn at(lo: f64, hi: f64) -> Option<Axis> {
        axis(
            ParamDomain::periodic(1.0, 0.0).unwrap(),
            None,
            Extent1d::new(lo, hi).unwrap(),
        )
    }

    /// Where the copies of `home` the box holds are given.
    fn held(a: Axis, home: f64) -> Vec<f64> {
        a.places(home)
            .filter(|p| p.held)
            .filter_map(|p| p.doubles().next())
            .map(|d| d.at)
            .collect()
    }

    /// The wall of a square of `side`, 1 high, its outline of period `p` from the corner at the
    /// origin, a quarter a side; `back` runs the outline the other way round, `across` takes it for v.
    fn square(side: f64, p: f64, [back, across]: [bool; 2]) -> Surface {
        let round = KnotVector::new(1, vec![0.0, 0.0, 0.25 * p, 0.5 * p, 0.75 * p, p, p]).unwrap();
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut ring = [
            [0.0, 0.0],
            [side, 0.0],
            [side, side],
            [0.0, side],
            [0.0, 0.0],
        ];
        if back {
            ring.reverse();
        }
        let n = if across {
            let points = [0.0, 1.0]
                .iter()
                .flat_map(|&z| ring.map(|[x, y]| [x, y, z]))
                .collect();
            NurbsSurface::new(up, round, Net::new(2, 5, points).unwrap(), None)
        } else {
            let points = ring
                .iter()
                .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
                .collect();
            NurbsSurface::new(round, up, Net::new(5, 2, points).unwrap(), None)
        };
        let axis = if across { ParamAxis::V } else { ParamAxis::U };
        Surface::Nurbs(Arc::new(n.unwrap().with_period(axis).unwrap()))
    }

    /// Review 1312Y: 2^31 turns out, where a place rounds by 5e-7 of a turn, a box starts `d` =
    /// 2^-17 of a turn, 7.6e-5 mm of wall, before the seam, or ends as far past it. A line along x
    /// meets the wall's last side `y` from the seam. Within the box the hit is given with its own
    /// place, on the end exactly too; past the end it is none, though by less than the slack:
    /// it was given on the end, 7.6e-5 mm from its point. Past it by under the resolution, it is on
    /// the end. Both ends, and the period along u and v.
    ///
    /// Review 1314N: a side of 256 mm, where half the step between doubles is 1.2e-4 mm of wall. A
    /// hit strictly within the box and between two doubles has no place to be given at: it is
    /// undecided, not given 1.2e-4 mm off and not left out. One on a double is given there.
    #[test]
    fn a_hit_is_given_at_its_own_place_or_not_at_all() {
        let (high, d) = (2_147_483_648.0, 7.629_394_531_25e-6);
        let cases = [
            (2.5, 5.0, Some(1)),
            (2.5, 10.0, Some(1)),
            (2.5, 10.5, Some(1)),
            (2.5, 12.0, Some(0)),
            (2.5, 20.0, Some(0)),
            (256.0, 960.0, Some(1)),
            (256.0, 1008.0, None),
        ];
        for turned in [[false, false], [false, true], [true, false], [true, true]] {
            let [back, across] = turned;
            let (lo, hi) = if back {
                (high - 0.5, high + d)
            } else {
                (high - d, high + 0.5)
            };
            let asked = if across {
                Extent2d::from_bounds(0.0, lo, 1.0, hi)
            } else {
                Extent2d::from_bounds(lo, 0.0, hi, 1.0)
            }
            .unwrap();
            for (side, y, held) in cases {
                let what = format!("back {back}, across {across}, side {side}, {y} d");
                let s = square(side, 1.0, turned);
                let turns = Turns::of(&s, &asked).unwrap();
                let from = Point3::new(0.0, y * d, 0.5);
                let found = intersect_curve(
                    &Curve::Line(Line::new(from, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
                    &Extent1d::new(-1.0, 1.0).unwrap(),
                    &s,
                    turns.window(),
                    Resolution::DEFAULT,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(found.len(), 1, "{what}: {found:?}");
                let hits = turns.hits(found, Resolution::DEFAULT, |_| 0);
                let Some(held) = held else {
                    assert!(
                        matches!(hits, Err(SurfaceError::Undecided { .. })),
                        "{what}: {hits:?}"
                    );
                    continue;
                };
                let hits = hits.unwrap();
                assert_eq!(hits.len(), held, "{what}: {hits:?}");
                for h in hits {
                    let TurnedHit::Point { uv, point, .. } = h else {
                        panic!("{what}: {h:?}");
                    };
                    let off = (s.point(uv) - point).length();
                    assert!(off <= 1e-5, "{what}: {off:e} from its point");
                }
            }
        }
    }

    /// Review 1317A: a side of 256 mm, a period of 2 pi, a box about the seam 1e9 turns out, where
    /// the seam lies between two doubles. A hit on the last side by the seam, and one on the first,
    /// comes back at a place of the box within the resolution of it, and with the place it was
    /// found at, on its own side and with that side's normal: told from the rounded place, the
    /// last side's was the first's. Along u and v, the outline either way round.
    #[test]
    fn a_hit_by_the_seam_keeps_its_side() {
        let (p, turns_out) = (core::f64::consts::TAU, 1_000_000_001.0);
        let seam: f64 = turns_out * p;
        let exact = Expansion::of(turns_out).mul(&Expansion::of(p));
        let mut sides = [0, 0];
        for turned in [[false, false], [false, true], [true, false], [true, true]] {
            let [back, across] = turned;
            let s = square(256.0, p, turned);
            let pair = |u: f64, v: f64| {
                if across {
                    Point2::new(v, u)
                } else {
                    Point2::new(u, v)
                }
            };
            let (lo, hi) = (pair(seam - 0.1, 0.0), pair(seam + 0.1, 1.0));
            let asked = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
            let turns = Turns::of(&s, &asked).unwrap();
            for at in [seam.next_down(), seam, seam.next_up()] {
                let past = Expansion::of(at).sub(&exact);
                let last = past.sign() < 0;
                let home = if last {
                    nearest(&past.add(&Expansion::of(p)))
                } else {
                    nearest(&past)
                };
                let what = format!("back {back}, across {across}, {at} at {home}");
                assert!(
                    if last {
                        home > 6.0 && home < p
                    } else {
                        home < 0.1
                    },
                    "{what}"
                );
                sides[usize::from(last)] += 1;
                let found = pair(home, 0.5);
                let hit = CurveSurfaceHit::Point {
                    t: 0.0,
                    uv: found,
                    point: s.point(found),
                    contact: Contact::Crossing,
                };
                let hits = turns.hits(vec![hit], Resolution::DEFAULT, |_| 0).unwrap();
                let [
                    TurnedHit::Point {
                        uv, home, point, ..
                    },
                ] = hits.as_slice()
                else {
                    panic!("{what}: {hits:?}");
                };
                assert_eq!(*uv, pair(at, 0.5), "{what}");
                assert!((s.point(*uv) - *point).length() <= 1e-5, "{what}");
                assert_eq!(*home, found, "{what}");
                // The last side runs along y and the first along x, the other way round in turn.
                let n = s.normal(*home, [Approach::Above; 2]).unwrap().as_vec();
                let along = if last == back { n.y } else { n.x };
                assert!(along.abs() > 0.99, "{what}: {n:?}");
            }
        }
        assert!(sides[0] > 0 && sides[1] > 0, "{sides:?}");
    }

    /// A period that is no short binary number, some 1e9 turns out: the sum of a place and its
    /// turns, rounded twice, is not always the nearest double, and the nearest is what is given.
    #[test]
    fn the_nearest_double_stands_for_a_copy() {
        let (turn, turns) = (core::f64::consts::TAU, 1_000_000_007.0);
        let lo = turns * turn - 1.0;
        let a = axis(
            ParamDomain::periodic(turn, 0.0).unwrap(),
            None,
            Extent1d::new(lo, lo + 3.0).unwrap(),
        )
        .unwrap();
        let mut beside = 0;
        for k in 1..100 {
            let home = f64::from(k) * 0.019;
            let place = a.places(home).find(|p| p.held).unwrap();
            let first = place.doubles().next().unwrap();
            // half a step of the doubles about 6e9, and what telling it rounds by
            assert!((first.home - home).abs() <= 0.501 * (first.at.next_up() - first.at));
            beside += usize::from(first.at != home + turns * turn);
        }
        assert!(beside > 0);
    }

    /// Every place of a box that runs across the seam is read, by however little it does: its
    /// place at home is in the window, and is moved back to it.
    #[test]
    fn a_box_across_the_seam_is_read_whole() {
        // 2^-48, 2^31 and 2^-17
        let (tiny, high, step) = (
            3.552_713_678_800_501e-15,
            2_147_483_648.0,
            7.629_394_531_25e-6,
        );
        for (lo, hi) in [
            (-0.88, 1e-10),
            (-1e-10, 0.88),
            (-1e-13, 0.5),
            (0.5, 1.0 + 1e-13),
            (-tiny, 0.5),
            (0.5, 1.0 + tiny),
            (-tiny, 1.0),
            (0.0, 1.0 + tiny),
            (-1e-16, 0.5),
            (high - step, high + 0.5),
            (high - 0.5, high + step),
            (0.5, 1.5),
            (-0.25, 2.5),
        ] {
            let a = at(lo, hi).unwrap();
            assert_eq!((a.home.min(), a.home.max()), (0.0, 1.0), "{lo} {hi}");
            let s = slack(Extent1d::new(lo, hi).unwrap(), 1.0);
            let ends = [lo * 0.5, lo + step * 0.5, hi - step * 0.5, hi - tiny * 0.5];
            let across = (0..=100).map(|k| lo + (hi - lo) * f64::from(k) / 100.0);
            for x in across.chain(ends).filter(|x| (lo..=hi).contains(x)) {
                let home = x.rem_euclid(1.0);
                assert!((0.0..=1.0).contains(&home), "{lo} {hi}: {x} at {home}");
                // The same place of the surface, not the window's nearer end.
                let off = (x - home).rem_euclid(1.0);
                assert!(off.min(1.0 - off) <= s, "{lo} {hi}: {x} at {home}");
                assert!(
                    a.places(home)
                        .any(|p| p.doubles().any(|d| (d.at - x).abs() <= s)),
                    "{lo} {hi}: {x}"
                );
            }
        }
    }

    /// A stretch past the seam shorter than the rounding is at the period's other end, not at
    /// the end of the box; and a hit held at both ends of a box is one hit, at the place the
    /// caller ranks highest.
    #[test]
    fn a_hit_at_both_ends_of_a_box_is_given_where_it_is_wanted() {
        let half = 1.776_356_839_400_250_5e-15; // 2^-49
        let a = at(-2.0 * half, 0.5).unwrap();
        assert_eq!(held(a, 1.0 - half), [-half]);
        let u = at(-2.0 * half, 1.0).unwrap();
        assert_eq!(held(u, 1.0 - half), [-half, 1.0 - half]);
        let v = at(0.0, 1.0).unwrap();
        let s = square(2.5, 1.0, [false; 2]);
        let turns = Turns {
            surface: &s,
            window: Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
            u,
            v,
        };
        let hit = CurveSurfaceHit::Point {
            t: 0.0,
            uv: Point2::new(1.0 - half, 0.5),
            point: Point3::ORIGIN,
            contact: Contact::Crossing,
        };
        for low in [true, false] {
            let hits = turns
                .hits(vec![hit], Resolution::DEFAULT, |uv| {
                    u8::from((uv.x < 0.0) == low)
                })
                .unwrap();
            let [TurnedHit::Point { uv, .. }] = hits.as_slice() else {
                panic!("{hits:?}");
            };
            assert_eq!(uv.x < 0.0, low);
        }
    }

    /// A box in the surface's own period is read as it is, one in another turn as the same
    /// stretch, and a place outside the box is given nowhere.
    #[test]
    fn a_box_in_one_turn_is_read_as_its_stretch() {
        let a = at(0.25, 1.0).unwrap();
        assert!(a.turned.is_none());
        let a = at(-2.75, -2.5).unwrap();
        assert!((a.home.min() - 0.25).abs() < 1e-12 && (a.home.max() - 0.5).abs() < 1e-12);
        assert_eq!(held(a, 0.375), [-2.625]);
        assert_eq!(at(-0.88, 0.1).unwrap().places(0.11).count(), 0);
        assert_eq!(at(-0.25, 2.5).unwrap().places(0.25).count(), 3);
    }

    /// A box whose places in the period are lost, or of too many periods, is refused: neither
    /// is walked turn by turn.
    #[test]
    fn a_box_that_cannot_be_covered_is_refused() {
        // 2^53
        let far = 9_007_199_254_740_992.0_f64;
        assert!(at(far, far + 2.0).is_none());
        assert!(at(0.5, 1e6).is_none());
    }
}
