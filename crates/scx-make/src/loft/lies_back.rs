// Written for solidcorex. Apache-2.0.
//! A solid loft whose skin comes back onto itself or onto a cap, read from its sections before
//! any body is made (row PF3287). The skin passes through every section, so a point of a
//! section is a point of the wall, and two facts about the sections are facts about the body:
//!
//! - **Back on a cap.** A point of another section in an end section's plane, inside that
//!   section, is a point of the wall on the cap: the wall touches the cap there or goes through
//!   it.
//! - **One cap through the other.** A point in both end sections' planes and inside both is a
//!   point of both caps. The outlines show it only where the one ends inside the other: two
//!   sections of one width cross from edge to edge, and every point the outlines have in the
//!   other's plane is on the other's outline (issue #639). So the line the planes share is read
//!   between those points too ([`caps_cross`]).
//! - **Back on itself.** Where two of three or more sections share a point that the others do
//!   not pass through, the skin's line across the sections there leaves the point and returns
//!   to it, so the wall meets itself. Where all of them share it the line is the point
//!   (PF3059, PF3286), and where the skin is the point from the one section to the next, one
//!   band of the wall has collapsed, which the walls' grid decides.
//!
//! The pin builds both, and its own check fails the bodies
//! (`bug:loft-folds-back-on-its-cap`).
//!
//! All are refused only where they are proved of the sections as stored, at a parameter that is
//! a double: a section may be held by control points far larger than itself, whose rounding no
//! size of the point read from them bounds, so what decides is an enclosure of that point from
//! its own control points and weights. A place it leaves open is passed over.
//!
//! Not decided here: a skin that meets a cap between two sections (`super::crossing`), and a skin
//! that leaves a point two sections share between the places it is read at ([`leaves`]). A sweep
//! that marks its folds names the sections whose
//! walls fold there ([`Loft::with_folds`](super::Loft::with_folds)); every other pair is read.

use core::ops::Range;

use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::build::Plan;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::slab::{HALVINGS, around_for};
use super::touches::{Meets, meets};

/// Refuses the solid loft `plan` where its sections show its wall back on a cap
/// ([`LoftRefusal::BackOnCap`]) or on itself ([`LoftRefusal::SectionsMeet`]); the
/// [module](self) has the rules. `folds` lists for each section the later ones it is not read
/// against ([`Loft::folds`](super::Loft::folds)). Each pair of sections charges one unit, one
/// more for each span read, and one for each control point a winding reads.
// perf: each section's curve split in Bezier spans once, and each two sections' boxes compared
// once, grown by the zone before: sections squared. Where the boxes meet, the one's control points' heights over the other's
// plane are read, and roots sought on a span that reaches it; at each place found the height is
// read again, enclosed only where that reading is within the zone, and the winding is taken only
// at one proved on the plane (PF3287).
pub(super) fn lies_back(
    plan: &Plan,
    folds: &[Range<usize>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let count = plan.placed.len();
    let wires = (0..count)
        .map(|k| plan.curves.curve(k).ok_or_else(lost))
        .collect::<Result<Vec<_>, _>>()?;
    let rows = wires.iter().map(Meets::new).collect::<Vec<_>>();
    // Each section in its control points' hull, so in their box: two whose boxes are more than
    // the zone apart share no point, and none of the one is inside the other.
    let boxes: Vec<Option<Extent3d>> = wires
        .iter()
        .map(|c| Extent3d::hull(c.points().iter().map(|&p| Point3::from_array(p))))
        .collect();
    let planes: Vec<Option<CapPlane>> = wires
        .iter()
        .zip(&plan.placed)
        .map(|(c, on)| CapPlane::new(c, on.n))
        .collect();
    // `None` where a section has no box, or none that much larger: near every other.
    let grown: Vec<Option<Extent3d>> = boxes
        .iter()
        .map(|b| b.and_then(|b| b.expanded(zone)))
        .collect();
    let near = |a: Option<&Extent3d>, l: usize| match (a, boxes.get(l)) {
        (Some(a), Some(Some(b))) => !a.are_disjoint(b, 0.0),
        _ => true,
    };
    // Where the end sections' outlines pass through each other's planes.
    let mut passes: Vec<Point3> = Vec::new();
    let folded = |k: usize, l: usize| folds.get(k.min(l)).is_some_and(|r| r.contains(&k.max(l)));
    for (k, row) in rows.iter().enumerate() {
        stop.check().map_err(LoftError::Stopped)?;
        budget.charge(count as u64).map_err(LoftError::Exhausted)?;
        let around = grown.get(k).and_then(Option::as_ref);
        // the first section, then every later one, the last among them
        let first = usize::from(k > 0);
        for l in (0..first).chain(k + 1..count) {
            let end = l == 0 || l + 1 == count;
            if !near(around, l) || folded(k, l) {
                continue;
            }
            let (Some(on), Some(other)) = (planes.get(l), wires.get(l)) else {
                continue;
            };
            budget
                .charge(row.spans() as u64)
                .map_err(LoftError::Exhausted)?;
            let on = on.as_ref().ok_or_else(lost)?;
            for t in meets(row, (on.at, on.n), zone + on.slack) {
                let (Some(p), Some(q)) = (wires.get(k).and_then(|c| at(c, t)), at(other, t)) else {
                    continue;
                };
                let Some(c) = wires.get(k) else { continue };
                if k.abs_diff(l) + 1 == count && on.near(p, zone) {
                    passes.push(p);
                }
                // The readings lie in the enclosures: one past the zone is not proved within it.
                if p.distance(q) <= zone {
                    if count > 2
                        && l > k
                        && apart(over(c, t), over(other, t)).hi <= zone
                        && leaves(plan, t, [k, l], over(c, t), zone)
                    {
                        let v = plan.v.get(k).copied().unwrap_or(0.0);
                        let at = [t, v];
                        return Err(LoftError::Refused(LoftRefusal::SectionsMeet { at }));
                    }
                } else if end
                    && on.near(p, zone)
                    && let Some((p, off)) = on.holds(over(c, t), zone)
                    && inside(other, (p, on.n), zone + off, budget, stop)?
                {
                    return Err(LoftError::Refused(LoftRefusal::BackOnCap {
                        section: k,
                        end: l,
                    }));
                }
            }
        }
    }
    if let ([Some(a), .., Some(b)], [c, .., d]) = (&planes[..], &wires[..])
        && caps_cross([(a, c), (b, d)], passes, zone, budget, stop)?
    {
        return Err(LoftError::Refused(LoftRefusal::BackOnCap {
            section: count - 1,
            end: 0,
        }));
    }
    Ok(())
}

/// Whether a point is proved to be in the planes of both `caps` and inside the outlines of both,
/// farther than `zone` from them. `passes` are the points of the outlines in the other's plane: on
/// the line the planes share, each cap begins and ends at some of them, so between two
/// neighbours it is inside all the way or nowhere, and the middle is read. A side both have on
/// that line is on both outlines, not inside.
///
/// Charges one unit for each place, and each winding for what it reads ([`inside`]).
// perf: nothing for ends that do not reach each other's planes; else two windings for each
// stretch between two places the outlines pass at (issue #639): places times control points.
fn caps_cross(
    [(a, c), (b, d)]: [(&CapPlane, &NurbsCurve<3>); 2],
    mut passes: Vec<Point3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    budget
        .charge(passes.len() as u64)
        .map_err(LoftError::Exhausted)?;
    let along = a.n.cross(b.n);
    passes.sort_by(|p, q| {
        let [p, q] = [p, q].map(|&p| (p - a.at).dot(along));
        p.total_cmp(&q)
    });
    let mut within = |on: &CapPlane, outline: &NurbsCurve<3>, p: Point3| {
        let held = on.holds(p.to_array().map(Ivl::from), zone);
        held.map_or(Ok(false), |(p, off)| {
            inside(outline, (p, on.n), zone + off, budget, stop)
        })
    };
    for w in passes.windows(2) {
        stop.check().map_err(LoftError::Stopped)?;
        let &[p, q] = w else { continue };
        // A place between two nearer than this is within the zone of one of them.
        if p.distance(q) <= 2.0 * zone {
            continue;
        }
        let mid = p + (q - p) * 0.5;
        if within(a, c, mid)? && within(b, d, mid)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `p`, a point of the plane of unit normal `n` that holds the closed curve `outline`, is
/// proved inside it and farther than `zone` from it ([`slab::inside`](super::slab::inside)). Each
/// piece of the outline the winding reads polls `stop` and charges its control points first.
fn inside(
    outline: &NurbsCurve<3>,
    (p, n): (Point3, Vec3),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let mut spend = |points: usize| {
        stop.check().map_err(LoftError::Stopped)?;
        budget.charge(points as u64).map_err(LoftError::Exhausted)
    };
    Ok(around_for(outline, p, n, zone, &mut spend)? == Some(true))
}

/// A section's plane as its own curve holds it: through a point of the curve, not through its
/// frame's origin, which may be so far off along the plane that a height over it rounds by a
/// good part of the zone.
pub(super) struct CapPlane {
    pub(super) at: Point3,
    pub(super) n: Vec3,
    /// How far the curve's control points stand off the plane, stored as they are, at most.
    slack: f64,
    /// How far a winding about a point of the plane may misplace the curve, at most: it halves
    /// the curve, and each halving rounds by the curve's own reach.
    halved: f64,
}

impl CapPlane {
    /// The plane of `c`, of unit normal `n`; `None` for a curve without points.
    pub(super) fn new(c: &NurbsCurve<3>, n: Vec3) -> Option<Self> {
        let at = Point3::from_array(*c.points().first()?);
        let high = |p: &[f64; 3]| height(p.map(Ivl::from), at, n).mag();
        let reach = c.points().iter().flatten().fold(0.0, |r, x| x.abs().max(r));
        // A halving is `degree` blends of positive factors, three operations each on the points
        // and on the weights, and the quotient; on three axes.
        let rounding = 3.0 * (6.0 * c.degree() as f64 + 2.0) * f64::EPSILON;
        Some(Self {
            at,
            n,
            slack: c.points().iter().map(high).fold(0.0, f64::max),
            halved: HALVINGS as f64 * rounding * reach,
        })
    }

    /// Whether `p`, as read, is within `zone` of the plane, whichever of the curve's points it
    /// is taken through.
    fn near(&self, p: Point3, zone: f64) -> bool {
        (p - self.at).dot(self.n).abs() + self.slack <= zone
    }

    /// Where the point `p` encloses is proved to be [`near`](Self::near): the middle of `p`, and
    /// how far from it a winding about it is to keep the curve on account of rounding. `None` is
    /// no answer.
    pub(super) fn holds(&self, p: [Ivl; 3], zone: f64) -> Option<(Point3, f64)> {
        let high = Ivl::from(height(p, self.at, self.n).mag()) + Ivl::from(self.slack);
        let mid = p.map(Ivl::mid);
        let off = Ivl::from(self.halved) + apart(p, mid.map(Ivl::from));
        (high.hi <= zone).then(|| (Point3::from_array(mid), off.hi))
    }
}

/// The height of `p` over the plane through `o` of unit normal `n`.
pub(super) fn height(p: [Ivl; 3], o: Point3, n: Vec3) -> Ivl {
    let [x, y, z] = p;
    let [a, b, c] = o.to_array().map(Ivl::from);
    let [i, j, k] = n.to_array();
    (x - a).times_point(i) + (y - b).times_point(j) + (z - c).times_point(k)
}

/// The distance of `p` from `q`.
fn apart(p: [Ivl; 3], q: [Ivl; 3]) -> Ivl {
    let ([x, y, z], [a, b, c]) = (p, q);
    ((x - a).square() + (y - b).square() + (z - c).square()).sqrt()
}

/// The point of `c` at `t`, enclosed from the control points and weights it is made of.
fn over(c: &NurbsCurve<3>, t: f64) -> [Ivl; 3] {
    c.point_over(Ivl::from(t), Approach::Above)
}

/// The point of `c` at `t`.
fn at(c: &NurbsCurve<3>, t: f64) -> Option<Point3> {
    c.point(t, Approach::Above).ok().map(Point3::from_array)
}

/// Whether the skin is proved to leave `p`, a point sections `k` and `l` share at `t`, on its way
/// from the one of them to the other: read at the sections between them and midway from each to
/// the next. A skin that leaves the point and is back at each of those is taken to stay, and is
/// not refused.
fn leaves(plan: &Plan, t: f64, [k, l]: [usize; 2], p: [Ivl; 3], zone: f64) -> bool {
    let off = |v: f64| {
        let skin = &plan.plain.surface;
        let side = [Approach::Above; 2];
        skin.point([t, v], side)
            .is_ok_and(|q| apart(p, q.map(Ivl::from)).hi > zone)
            && apart(p, skin.point_over([t, v].map(Ivl::from), side)).lo > zone
    };
    let between = plan.v.get(k..=l).unwrap_or_default();
    between
        .windows(2)
        .any(|w| matches!(*w, [a, b] if off(f64::midpoint(a, b)) || off(b)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::*;
    use scx_num::fmath;
    use scx_nurbs::KnotVector;

    const ZONE: f64 = 1e-5;

    /// The quadratic over `[0, 1]` from x = -1 to 1 at y = 0, of the heights `z`.
    fn arch(z: [f64; 3]) -> NurbsCurve<3> {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let [a, b, c] = z;
        NurbsCurve::new(
            knots,
            vec![[-1.0, 0.0, a], [0.0, 0.0, b], [1.0, 0.0, c]],
            None,
        )
        .unwrap()
    }

    /// A square of half side 2 in z = 0.
    fn cap() -> NurbsCurve<3> {
        let knots = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
        let round = [
            [-2.0, -2.0],
            [2.0, -2.0],
            [2.0, 2.0],
            [-2.0, 2.0],
            [-2.0, -2.0],
        ];
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            round.map(|[x, y]| [x, y, 0.0]).to_vec(),
            None,
        )
        .unwrap()
    }

    /// Whether the point of `c` at `t` is proved in the cap's plane and inside the cap.
    fn on_cap(c: &NurbsCurve<3>, t: f64) -> bool {
        let (cap, up) = (cap(), Vec3::new(0.0, 0.0, 1.0));
        CapPlane::new(&cap, up)
            .unwrap()
            .holds(over(c, t), ZONE)
            .is_some_and(|(p, off)| {
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                inside(&cap, (p, up), ZONE + off, budget, stop).unwrap()
            })
    }

    /// Heights of 1e10 to 1e11 that cancel to a least one of 1.03e-5, past the zone:
    /// `(A C - B^2) / (A - 2 B + C)`. Read at 7/32, where the least is, they give
    /// `10 * 2^-20`, within it.
    const CANCEL: [f64; 3] = [9659482112.000011, -34498150399.99999, 123207680000.00002];
    const LEAST: f64 = 7.0 / 32.0;

    /// A point outside the zone of a cap's plane that reads as within it, because its section's
    /// control points are large and cancel, is not taken to be on the cap; one of plain heights
    /// is where it is within the zone, and is not where it is past it.
    #[test]
    fn a_point_that_only_reads_as_in_the_cap_s_plane_is_no_answer() {
        let c = arch(CANCEL);
        let read = at(&c, LEAST).unwrap();
        assert_eq!(read.to_array(), [-0.5625, 0.0, 9.5367431640625e-6]);
        let plane = CapPlane::new(&cap(), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        assert!(plane.near(read, ZONE), "the reading alone would pass");
        assert!(!on_cap(&c, LEAST));
        assert!(on_cap(&arch([9.5e-6; 3]), LEAST), "near");
        assert!(!on_cap(&arch([1.05e-5; 3]), LEAST), "separated");
    }

    /// The same for the distance of two sections' points.
    #[test]
    fn two_points_that_only_read_as_one_are_no_answer() {
        let flat = arch([0.0; 3]);
        let apart_at = |c: &NurbsCurve<3>| apart(over(c, LEAST), over(&flat, LEAST));
        let c = arch(CANCEL);
        let read = at(&c, LEAST).unwrap().distance(at(&flat, LEAST).unwrap());
        assert!(read <= ZONE, "the reading alone would pass");
        assert!(apart_at(&c).hi > ZONE);
        assert!(apart_at(&arch([9.5e-6; 3])).hi <= ZONE, "near");
        assert!(apart_at(&arch([1.05e-5; 3])).lo > ZONE, "separated");
    }

    /// The ends of a loft that are one comb twice, the second turned 40 degrees about the line
    /// `y = hinge`: a bar with `teeth` pointed teeth, whose tips are on `y = 0` at x = 0, 1, and so
    /// on, and whose gaps are 1 deep. With them the places the outlines pass each other's planes
    /// at, as [`lies_back`] finds them.
    fn combs(teeth: u32, hinge: f64) -> ([(CapPlane, NurbsCurve<3>); 2], Vec<Point3>) {
        let mut at = vec![[0.0, -3.0], [f64::from(teeth), -3.0]];
        for i in (1..=teeth).rev() {
            at.extend([[f64::from(i), 0.0], [f64::from(i) - 0.5, -1.0]]);
        }
        at.extend([[0.0, 0.0], [0.0, -3.0]]);
        let ends = [0.0_f64, 40.0].map(|turned| {
            let (sin, cos) = fmath::sin_cos(turned.to_radians());
            let on = |&[x, y]: &[f64; 2]| [x, hinge + (y - hinge) * cos, (y - hinge) * sin];
            let last = at.len() - 1;
            let mut knots = vec![0.0];
            knots.extend((0..=last).map(|i| i as f64 / last as f64));
            knots.push(1.0);
            let knots = KnotVector::new(1, knots).unwrap();
            let c = NurbsCurve::new(knots, at.iter().map(on).collect(), None).unwrap();
            let plane = CapPlane::new(&c, Vec3::new(0.0, -sin, cos)).unwrap();
            (plane, c)
        });
        let [(a, c), (b, d)] = &ends;
        let mut passes = Vec::new();
        for (row, on) in [(c, b), (d, a)] {
            let places = meets(&Meets::new(row), (on.at, on.n), ZONE + on.slack);
            let points = places.into_iter().filter_map(|t| super::at(row, t));
            passes.extend(points.filter(|&p| on.near(p, ZONE)));
        }
        (ends, passes)
    }

    /// The combs' search with `limit` units, and what it charged.
    fn searched(
        (ends, passes): &([(CapPlane, NurbsCurve<3>); 2], Vec<Point3>),
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, LoftError>, u64) {
        let budget = &mut Budget::new(limit);
        let ends = ends.each_ref().map(|(on, c)| (on, c));
        let found = caps_cross(ends, passes.clone(), ZONE, budget, stop);
        (found, budget.used())
    }

    /// Two combs that touch at the tips of their teeth and cross nowhere take a winding for each
    /// gap, over the whole outline: teeth squared. All of it is charged, and the search ends where
    /// the work runs out or the stop is set, with that as its answer. Hinged through the teeth
    /// they cross, and the first tooth shows it.
    #[test]
    fn combs_that_touch_at_their_tips_are_searched_within_the_work_given() {
        let go = Stop::new();
        for teeth in [8, 64] {
            let tips = combs(teeth, 0.0);
            let outline = tips.0[0].1.points().len() as u64;
            let (found, all) = searched(&tips, u64::MAX, &go);
            assert!(!found.unwrap());
            assert!(all >= u64::from(teeth) * outline, "{teeth}: {all}");
            assert!(!searched(&tips, all, &go).0.unwrap());
            for limit in [0, 1, all / 2, all - 1] {
                let (found, used) = searched(&tips, limit, &go);
                let Err(LoftError::Exhausted(e)) = found else {
                    panic!("{teeth} teeth, {limit} of {all}: {found:?}");
                };
                assert_eq!(e.limit, limit);
                // over by one reading of an outline or of the places at most
                assert!(used <= limit + outline.max(tips.1.len() as u64));
            }
            let stopped = Stop::new();
            stopped.set();
            let (found, used) = searched(&tips, u64::MAX, &stopped);
            assert!(matches!(found, Err(LoftError::Stopped(_))), "{found:?}");
            assert_eq!(used, tips.1.len() as u64, "no outline is read");

            let (found, first) = searched(&combs(teeth, -0.5), u64::MAX, &go);
            assert!(found.unwrap());
            assert!(first < all, "{first} of {all}");
        }
    }

    /// A stop set while an outline is being read ends that reading at its next piece.
    #[test]
    fn a_stop_during_a_winding_ends_it() {
        let ([(on, c), _], _) = combs(64, 0.0);
        let stop = Stop::new();
        let mut pieces = 0;
        let mut spend = |_| {
            pieces += 1;
            if pieces == 3 {
                stop.set();
            }
            stop.check()
        };
        let p = Point3::new(31.5, -2.0, 0.0);
        assert!(around_for(&c, p, on.n, ZONE, &mut spend).is_err());
        assert_eq!(pieces, 3);
        let mut whole = 0;
        let mut count = |_| {
            whole += 1;
            Ok::<(), LoftError>(())
        };
        assert_eq!(
            around_for(&c, p, on.n, ZONE, &mut count).unwrap(),
            Some(true)
        );
        assert!(whole > 3, "{whole}");
    }
}
