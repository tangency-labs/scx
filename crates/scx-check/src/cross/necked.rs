// Written for solidcorex. Apache-2.0.
//! A cap's crossing inside the lens its own wall shares with the wall across (row `PF6397`).
//!
//! Two walls that part by no more than the allowance `a` between two crossings are one tangent
//! piece (module doc, "The intersection"): two rods of radius 5 sunk 8e-6 meet along a line, and
//! nothing between their crossings, 1.26e-2 apart, is a crossing of the two. A flat end `P` of
//! the first wall `W` meets the second wall `G` in that lens too, along a curve that stands off
//! the rim of `P` by the lens's depth over the cosine of the end's slant: 1.13e-5 at 45 degrees,
//! past `a`, though the solids overlap by 8e-6 there. Scored by its distance from the rim in the
//! plane of `P`, a contact thinner than the allowance read as a crossing.
//!
//! **The rule.** `P` is a plane and `W` a plane, a cylinder or a ball (the derivation below reads
//! no other). A stretch of an item of `P` and `G` is the rim's, and not scored, where
//! 1. it starts at a vertex `v` the two faces share, an end of an edge of `P` and `W` (the rim) and
//!    of an edge of `W` and `G` (the line the two walls meet along): the item's nearest point to
//!    `v` is within `D` of it (below), so another piece of the crossing, far off, is never this lens's;
//! 2. it runs beside one connected run of rim edges that leaves `v`, and stays `CLEAR * D` short
//!    of that run's far end ([`Rim`], [`Beside::holds`]): a rim that breaks off and comes back is
//!    the rim no farther than the break;
//! 3. the closed form reads `W` and `G`, over their boxes at the pair's reach, as tangent and
//!    nothing else, `W`'s box grown to hold the stretch: every point of it is within `far` of `v`,
//!    so its foot on `W` is within `2 far + a` of the box along `W` (an arc is at most `pi / 2`
//!    chords). A `W` in the plane of `P` crosses `G` there, and gives the rim nothing;
//! 4. every point of it is proved within `a` of the surface of `W` (a certified gap).
//!
//! **How far the rim is.** In `P` the distance from `W` climbs at the sine of the angle between
//! `P` and `W` at the foot. At `v` that is `s`, and it falls by at most the turn of `W`'s normal:
//! `k` times the arc, at most `pi k far` within `2 far` of `v`, for `W` of curvature `k`. With
//! `m = s - pi k far > 0`, a point of the stretch goes down that slope to `P` and `W`'s curve in
//! `D = (a + r) / m` at most, `r` the reach of `v`: the depth over the cosine of the slant. The
//! place it lands moves with it without a jump.
//!
//! **Why it stays beside one run of rim (2).** The stretch turns by less than a right angle, so its
//! distance from its start grows all along it, and it never goes back behind its start. Landing on
//! the run's far end `e` puts a point of it within `D` of `e`; none is, where its far end is nearer its start
//! than `e` by more than `D`, or `e` is behind the start by more. Landing on `v` again puts it
//! within `2 D` of its start, so its far end, farther off, is not past such a place. The far end
//! lands within `pi D` along the curve of its own nearest point there, which is in the run. So past
//! `2 D` of its start all of it lands between `v` and `e`. `CLEAR` rounds `2 + pi` up.
//!
//! By 3 the walls do not cross, so the part of `G` within `a` of `W` about their line is `W`, to
//! the allowance; by 4 the stretch lies on that part, and on `P`, so it is where `P` meets `W`.
//! How far it stands from `v` in the plane of `P` says nothing: that is the depth over the
//! cosine of the slant, 2.4e-5 for rods sunk 7e-6 at 73 degrees.
//! What is left of the item is scored as before: where `G` goes on into the body behind `P` its
//! crossing leaves the surface of `W` by more than `a`, and is found there.
//!
//! perf: asked only once a pair is found to cross, so a clean pair pays nothing.

use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, Vertex};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::math::PI;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::{Aim, Closed, GapError, Short, Surface, curve_surface_gap, grown_to_hold};

use super::{Corner, Halt, Item, Target};

/// The doublings and halvings a stretch's end is looked for by, each way from the vertex.
const STEPS: u32 = 24;

/// How many `D` a stretch keeps from the far end of its rim, and its own end from its start
/// (module doc): `2 + pi`, rounded up.
const CLEAR: f64 = 6.0;

/// Rim edges of a cap and one wall, each from the vertex the last one ends at, the first from the
/// shared vertex.
struct Rim<'a> {
    edges: Vec<(&'a Curve, &'a Extent1d)>,
    /// Where the run ends; none where it comes back to the shared vertex.
    end: Option<Point3>,
}

/// The runs of rim edges between `cap` and `wall` that leave `v`.
fn rims(v: Vertex<'_>, cap: FaceId, wall: FaceId) -> Vec<Rim<'_>> {
    let of = |e: &Edge<'_>| {
        let uses = |f: FaceId| e.fins().any(|fin| fin.face == f);
        uses(cap) && uses(wall)
    };
    let mut out = Vec::new();
    for first in v.edges().filter(of) {
        let mut rim = Rim {
            edges: Vec::new(),
            end: None,
        };
        let mut walked = Vec::new();
        let (mut e, mut from) = (first, v.id());
        while let EdgeShape::Curve { curve, interval } = e.shape() {
            rim.edges.push((curve, interval));
            walked.push(e.id());
            let to = if e.ends()[0] == from {
                e.end()
            } else {
                e.start()
            };
            if to.id() == v.id() {
                rim.end = None;
                break;
            }
            // Where the run ends unless one edge, and only one, goes on.
            rim.end = Some(to.point());
            let mut on = to.edges().filter(of).filter(|x| !walked.contains(&x.id()));
            let (Some(next), None) = (on.next(), on.next()) else {
                break;
            };
            (e, from) = (next, to.id());
        }
        if !rim.edges.is_empty() {
            out.push(rim);
        }
    }
    out
}

/// For a wall the rule reads, a curvature none of its normal curvatures is past, and its normal
/// at the foot of `p`.
fn bend(wall: &Surface, p: Point3) -> Option<(f64, Vec3)> {
    Some(match wall {
        Surface::Plane(w) => (0.0, w.frame().z().as_vec()),
        Surface::Cylinder(w) => {
            let uv = w.invert(p, None).foot().at;
            (1.0 / w.radius().mm(), w.normal(uv).as_vec())
        }
        Surface::Sphere(w) => {
            let uv = w.invert(p, None).foot().at;
            (1.0 / w.radius().mm(), w.normal(uv).as_vec())
        }
        _ => return None,
    })
}

/// A shared vertex, and the cap, its wall and the rims between them there.
struct Beside<'a> {
    v: Point3,
    reach: f64,
    /// The sine of the angle between the cap and the wall at the vertex, rounded down.
    sine: f64,
    bend: f64,
    wall: &'a Surface,
    rims: &'a [Rim<'a>],
}

impl<'a> Beside<'a> {
    /// `None` where the cap is not flat, the wall is not one the rule reads, or the two are
    /// tangent at the vertex.
    fn new(
        (v, reach): (Point3, f64),
        (cap, wall): (&Surface, &'a Surface),
        rims: &'a [Rim<'a>],
    ) -> Option<Self> {
        let Surface::Plane(cap) = cap else {
            return None;
        };
        let (bend, n) = bend(wall, v)?;
        let sine = n.cross(cap.frame().z().as_vec()).length() - gamma(16);
        (sine > 0.0 && !rims.is_empty()).then_some(Self {
            v,
            reach,
            sine,
            bend,
            wall,
            rims,
        })
    }

    /// `D` for a stretch no point of which is farther than `far` from the vertex (module doc).
    fn off(&self, far: f64, allowed: f64) -> Option<f64> {
        let least = self.sine - PI * self.bend * far;
        let off = (allowed + self.reach) / least * (1.0 + gamma(16));
        // The way down the slope stays within `2 far` of the vertex, where the sine was read.
        (least > 0.0 && off <= far).then_some(off)
    }

    /// Whether the stretch of `curve` from `at`, its nearest point to the vertex, to `x` starts at
    /// the vertex and runs beside one of the rims (the rule's 1 and 2), given its 4.
    fn holds(&self, curve: &Curve, at: f64, x: f64, allowed: f64) -> bool {
        let Some(over) = Extent1d::new(at.min(x), at.max(x)) else {
            return false;
        };
        let Some(off) = self.off(farthest(curve, over, self.v), allowed) else {
            return false;
        };
        let (start, end) = (curve.point(at), curve.point(x));
        let way = |t: f64| -> Option<Vec3> {
            let d = curve.jet::<1>(t, Approach::Above).d[0];
            Some(d.normalized()?.as_vec() * (x - at).signum())
        };
        let turns_little = match curve {
            Curve::Line(_) => true,
            Curve::Circle(_) | Curve::Ellipse(_) => (x - at).abs() < PI,
            _ => false,
        };
        let (Some(from), Some(to)) = (way(at), way(x)) else {
            return false;
        };
        let clear = CLEAR * off;
        let run = start.distance(end);
        if start.distance(self.v) > off
            || !turns_little
            || from.dot(to) <= gamma(16)
            || run <= clear
        {
            return false;
        }
        self.rims.iter().any(|rim| {
            rim.end
                .is_none_or(|e| run < start.distance(e) - clear || (start - e).dot(from) > clear)
                && (rim.edges.iter()).any(|(edge, over)| {
                    edge.invert(end, Some(over))
                        .is_ok_and(|f| f.is_inside() && f.foot().distance <= off)
                })
        })
    }
}

/// `items` less the stretches the rule above gives to a rim, or `None` where it gives none.
pub(super) fn less_the_lens<'a>(
    body: &Brep,
    faces: [Face<'_>; 2],
    items: &[Item<'a>],
    corners: &[Corner],
    (allowed, res): (f64, Resolution),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Item<'a>>>, Halt> {
    let mut left = items.to_vec();
    let mut found = false;
    let [a, b] = faces;
    for c in corners {
        let Some(v) = body.vertex(c.vertex) else {
            continue;
        };
        for (cap, across) in [(a, b), (b, a)] {
            let has = |fins: &[FaceId], f: Face<'_>| fins.contains(&f.id());
            let ends: Vec<Vec<_>> = v
                .edges()
                .map(|e| e.fins().map(|fin| fin.face).collect())
                .collect();
            let mut walls: Vec<_> = (ends.iter().filter(|e| has(e, cap)).flatten().copied())
                .filter(|&w| w != cap.id() && w != across.id())
                .filter(|w| ends.iter().any(|e| e.contains(w) && has(e, across)))
                .collect();
            walls.sort_unstable();
            walls.dedup();
            for wall in walls.into_iter().filter_map(|w| body.face(w)) {
                let rims = rims(v, cap.id(), wall.id());
                let Some(by) = Beside::new((c.at, c.reach), (cap.surface(), wall.surface()), &rims)
                else {
                    continue;
                };
                let mut next = Vec::with_capacity(left.len() + 1);
                for it in left {
                    let cut = match it.target {
                        Target::Both if it.claim == 0.0 => within(&it, &by, allowed, budget, stop)?,
                        _ => Vec::new(),
                    };
                    let far = (cut.iter())
                        .map(|x| farthest(it.curve, *x, c.at))
                        .fold(0.0, f64::max);
                    let cut = if cut.is_empty()
                        || !touching((wall, far), across, (allowed, res), budget)?
                    {
                        Vec::new()
                    } else {
                        cut
                    };
                    found |= !cut.is_empty();
                    let mut from = it.s0;
                    for x in cut {
                        if from < x.min() {
                            next.push(Item {
                                s0: from,
                                s1: x.min(),
                                ..it
                            });
                        }
                        from = x.max();
                    }
                    if from < it.s1 {
                        next.push(Item { s0: from, ..it });
                    }
                }
                left = next;
            }
        }
    }
    Ok(found.then_some(left))
}

/// An upper bound on how far any point of `curve` over `t` is from `p`: the start's distance and
/// the length; infinite where the length has none.
fn farthest(curve: &Curve, t: Extent1d, p: Point3) -> f64 {
    let start = curve.point(t.min()).distance(p);
    curve
        .length_bracket(t, start)
        .map_or(f64::INFINITY, |b| (start + b.upper) * (1.0 + gamma(8)))
}

/// Whether the closed form reads the two walls as tangent and nothing else, `w` as far as
/// `far` of the vertex (the rule's 3).
fn touching(
    (w, far): (Face<'_>, f64),
    g: Face<'_>,
    (allowed, res): (f64, Resolution),
    budget: &mut Budget,
) -> Result<bool, Halt> {
    let (Some(we), Some(ge)) = (w.uv_box(), g.uv_box()) else {
        return Ok(false);
    };
    if !far.is_finite() {
        return Ok(false);
    }
    let Some(we) = grown_to_hold(w.surface(), we, 2.0 * far + allowed) else {
        return Ok(false);
    };
    let Some(reach) = Accuracy::new(Length::from_mm(allowed)) else {
        return Ok(false);
    };
    budget.charge(1).map_err(|_| Halt::Exhausted)?;
    let met = analytic::intersect(w.surface(), &we, g.surface(), &ge, [reach; 2], res);
    Ok(match met {
        Closed::Solved(Intersection::Pieces { curves, .. }) => {
            !curves.is_empty() && curves.iter().all(|c| c.contact == Contact::Tangent)
        }
        _ => false,
    })
}

/// The stretches of `it` from the point nearest the vertex proved within `allowed` of the wall,
/// beside one of its rims (the rule's 1, 2 and 4), in order: one, or two at the ends of a closed
/// curve that starts at the vertex.
fn within(
    it: &Item<'_>,
    by: &Beside<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, Halt> {
    let Ok(read) = it.curve.invert(by.v, None) else {
        return Ok(Vec::new());
    };
    let foot = read.foot();
    let turns: &[f64] = match it.curve {
        Curve::Circle(_) | Curve::Ellipse(_) => &[-1.0, 0.0, 1.0],
        _ => &[0.0],
    };
    let mut holds = |lo: f64, hi: f64| -> Result<bool, Halt> {
        let Some(over) = Extent1d::new(lo, hi) else {
            return Ok(false);
        };
        match curve_surface_gap(
            it.curve,
            &over,
            by.wall,
            Aim::Against(allowed),
            budget,
            stop,
        ) {
            Ok(gap) => Ok(gap.exceeds(allowed) == Some(false)),
            Err(GapError::Undecided { why, .. }) => match why {
                Short::Stopped => Err(Halt::Cancelled),
                Short::Exhausted(_) => Err(Halt::Exhausted),
                _ => Ok(false),
            },
            Err(_) => Ok(false),
        }
    };
    let mut out: Vec<Extent1d> = Vec::new();
    for turn in turns {
        let at = foot.at + turn * core::f64::consts::TAU;
        if at < it.s0 || at > it.s1 {
            continue;
        }
        let mut far = [at; 2];
        for (end, (to, sign)) in far.iter_mut().zip([(it.s0, -1.0), (it.s1, 1.0)]) {
            let whole = (to - at).abs();
            // The longest stretch that holds, by halving from the whole of the item, then
            // between the last that failed and the first that held.
            let mut good = 0.0;
            let mut bad = whole;
            for _ in 0..STEPS {
                let try_ = if good == 0.0 {
                    bad * 0.5
                } else {
                    0.5 * (good + bad)
                };
                let x = at + sign * try_;
                if by.holds(it.curve, at, x, allowed) && holds(at.min(x), at.max(x))? {
                    good = try_;
                } else {
                    bad = try_;
                }
            }
            *end = at + sign * good;
        }
        let [lo, hi] = far;
        if lo < hi {
            out.extend(Extent1d::new(lo, hi));
        }
    }
    out.sort_by(|x, y| x.min().total_cmp(&y.min()));
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2, TAU};

    use scx_curve::{Circle, Ellipse};
    use scx_num::fmath::asin;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Cylinder, Plane};

    use super::*;

    const R: f64 = 5.0;
    /// How deep the rods are sunk.
    const D: f64 = 8e-6;
    const ALLOWED: f64 = 1e-5;
    /// Where the cap meets the line the rods touch along.
    const V: Point3 = Point3::new(R, 0.0, 20.0);

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn rod(x: f64) -> Surface {
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        Surface::Cylinder(Cylinder::new(f, mm(R), Sense::Forward).unwrap())
    }

    /// The plane through `V` that falls at 45 degrees along `x`.
    fn cap() -> Surface {
        let along = Vec3::new(FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2);
        Surface::Plane(Plane::new(Frame::new(V, up(), along).unwrap()))
    }

    fn up() -> Vec3 {
        Vec3::new(FRAC_1_SQRT_2, 0.0, FRAC_1_SQRT_2)
    }

    /// Where the 45 degree cap cuts the rod about `x`: `y` is `R sin t`, `t = 0` its far side.
    fn section(x: f64) -> Curve {
        let along = Vec3::new(FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2);
        let f = Frame::new(Point3::new(x, 0.0, 20.0 + R - x), up(), along).unwrap();
        Curve::Ellipse(Ellipse::new(f, mm(R * SQRT_2), mm(R), Sense::Forward).unwrap())
    }

    /// What the rule takes from the whole of `item`, each as its two ends' points.
    fn taken(item: &Curve, cap: &Surface, rims: &[Rim<'_>]) -> Vec<[Point3; 2]> {
        let wall = rod(0.0);
        let Some(by) = Beside::new((V, ALLOWED), (cap, &wall), rims) else {
            return Vec::new();
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let it = Item::on(item, 0.0, TAU);
        let cut = within(&it, &by, ALLOWED, &mut budget, &stop).unwrap();
        (cut.iter())
            .map(|x| [item.point(x.min()), item.point(x.max())])
            .collect()
    }

    /// The half chord of the rods' lens.
    fn half() -> f64 {
        (R * D - 0.25 * D * D).sqrt()
    }

    /// Beside a whole rim the stretch is the lens's, past both of the walls' crossings.
    #[test]
    fn the_lens_beside_a_whole_rim_is_the_rim_s() {
        let (item, rim) = (section(2.0 * R - D), section(0.0));
        let whole = Extent1d::new(0.0, TAU).unwrap();
        let rims = [Rim {
            edges: vec![(&rim, &whole)],
            end: None,
        }];
        let cut = taken(&item, &cap(), &rims);
        let [[p, q]] = cut.as_slice() else {
            panic!("{cut:?}")
        };
        assert!(p.y.min(q.y) < -half() && p.y.max(q.y) > half(), "{cut:?}");
    }

    /// A rim that breaks off and comes back is the rim no farther than the break: across it the
    /// cap goes on past its wall, and the other rod stands in it. The stretch comes back beside
    /// the rim after the break, still within the allowance of the wall carried on.
    #[test]
    fn a_stretch_stops_where_its_rim_breaks_off() {
        let (item, rim) = (section(2.0 * R - D), section(0.0));
        for [off, back] in [[2e-3, 4e-3], [2e-4, 3e-3], [3e-3, 3.5e-3]] {
            let (off_t, back_t) = (asin(off / R), asin(back / R));
            let near = Extent1d::new(0.0, off_t).unwrap();
            let round = Extent1d::new(back_t, TAU).unwrap();
            let rims = [
                Rim {
                    edges: vec![(&rim, &near)],
                    end: Some(rim.point(off_t)),
                },
                Rim {
                    edges: vec![(&rim, &round)],
                    end: Some(rim.point(back_t)),
                },
            ];
            let cut = taken(&item, &cap(), &rims);
            let [[p, q]] = cut.as_slice() else {
                panic!("{off}, {back}: {cut:?}")
            };
            assert!(p.y.max(q.y) <= off, "{off}, {back}: {cut:?}");
            assert!(p.y.min(q.y) < -half(), "{off}, {back}: {cut:?}");
        }
    }

    /// Another rod sunk into the far side of the wall crosses the cap within the allowance of the
    /// wall too, and its nearest point to the vertex is there. It is no part of the lens at the
    /// vertex, ten millimetres off.
    #[test]
    fn a_near_wall_arc_away_from_the_vertex_is_not_the_lens_s() {
        let flat = |x: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 20.0), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, mm(R), Sense::Forward).unwrap())
        };
        let cap = Surface::Plane(Plane::new(Frame::new(V, Vec3::Z, Vec3::X).unwrap()));
        let rim = flat(0.0);
        let whole = Extent1d::new(0.0, TAU).unwrap();
        let rims = [Rim {
            edges: vec![(&rim, &whole)],
            end: None,
        }];
        assert_eq!(
            taken(&flat(D - 2.0 * R), &cap, &rims),
            Vec::<[Point3; 2]>::new()
        );
        // The rod at the vertex itself is.
        assert_eq!(taken(&flat(2.0 * R - D), &cap, &rims).len(), 1);
    }

    /// The rule is derived for a flat cap, and says nothing of another.
    #[test]
    fn a_round_cap_is_not_read() {
        let (item, rim) = (section(2.0 * R - D), section(0.0));
        let whole = Extent1d::new(0.0, TAU).unwrap();
        let rims = [Rim {
            edges: vec![(&rim, &whole)],
            end: None,
        }];
        let f = Frame::new(V - up() * 30.0, Vec3::Y, up()).unwrap();
        let round = Surface::Cylinder(Cylinder::new(f, mm(30.0), Sense::Forward).unwrap());
        assert!(taken(&item, &round, &rims).is_empty());
    }
}
