// Written for solidcorex. Apache-2.0.
//! The uses on a grown side that run on past their own images (row `PF6495`), each fitted again
//! on the side as it is now, as the gap's face fits it where the gap is one
//! ([`Insert::gap_patch`](super::Insert::gap_patch)). The images of a rim run on over a round
//! past the corner it ended at are fitted again by the same rule
//! ([`Insert::images_on_rounds`](super::Insert::images_on_rounds), issue 2599).
//!
//! A small round's side rail runs on over the gap along its curve continued, its image traced
//! only to the sharp edge ([`crate::turn::net_side_turn`]). Read on past that end, the image is
//! its last span's cubic: 0.012 past a span of 2.4e-5 its points are uncertain by 1.2e-5 in `u`,
//! no search settles its gap, and the bound recorded with it was proved to the sharp edge alone.
//!
//! - Which uses: each whose interval leaves its image's knots, the stored numbers compared. No
//!   part of the parameter's size is allowed: a last span may be shorter than its rounding.
//! - The aim, chosen once from the rail itself ([`aim_of`]): how far the edge's curve is proved
//!   to stand off the side over its whole run (a twisted wall's rail lies up to 7.9e-6 off it),
//!   and half the placement tolerance for the fit; never less than the tolerance. The bound the
//!   use had is not read: it was proved over another run. What the fit proves over the whole run
//!   is what the use then records.
//! - The chart: a side closed on itself has several images of one point. The new image is the
//!   one the use had, moved there by whole periods where the fit took another; where that is
//!   not one clear move the use is refused. A move rounds the image's poles, and a surface fast
//!   in its parameter makes a length of that, so a moved image is proved again as it is written
//!   ([`on_its_chart`]), within the same aim, and records that proof, not the fit's.

use std::sync::Arc;

use scx_brep::{EdgeId, EdgeUse, LoopRecord, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Aim, GapError, Short, Surface, curve_surface_gap, pcurve_edge_gap};

use super::{InsertError, on_net, use_bound};

/// A use's new image and bound, and where it is: its loop and its place there.
pub(super) type Again = ([usize; 2], UseGeom, Option<Arc<Recorded>>);

/// How many uses are paid at once and walked before the stop is asked again.
const WALK: usize = 64;

/// An image with the bound proved for it.
type Proved = (Curve2, Option<Arc<Recorded>>);

/// The uses of `loops`, on `surface`, that run on past their images, each with the image it
/// takes; `curve_of` gives an edge's curve and interval. The other uses are not named, a
/// second use of the same edge among them. `refused` where a use has no fit within its aim, or
/// none on its own chart. Every use looked at is a unit of `budget`, and the stop is asked every
/// [`WALK`] of them, whether or not any runs on: a long face is walked for its misses too.
// perf: a unit a use of the face; one certified gap search and one fit per side rail run on over
// a bevel gap, and one more search where the fit is moved across a seam
pub(super) fn images_again(
    surface: &Surface,
    loops: &[LoopRecord],
    curve_of: impl Fn(EdgeId) -> Option<(Curve, Extent1d)>,
    res: Resolution,
    refused: &InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Again>, InsertError> {
    let mut out = Vec::new();
    for (i, lp) in loops.iter().enumerate() {
        for (k, u) in lp.uses.iter().enumerate() {
            if k % WALK == 0 {
                stop.check()?;
                budget.charge((lp.uses.len() - k).min(WALK) as u64)?;
            }
            let Some((image, had)) = runs_past(u) else {
                continue;
            };
            let Some((curve, over)) = curve_of(u.edge) else {
                continue;
            };
            let aim = aim_of(&curve, over, surface, res, refused, budget, stop)?;
            let (geom, bound) = on_net(surface, &curve, over, res, aim, budget, stop)
                .ok_or_else(|| refused.clone())??;
            let UseGeom::Pcurve {
                curve: fit,
                interval,
            } = geom
            else {
                return Err(refused.clone());
            };
            // the part of the old image the fit covers too
            let had = had
                .and_then(|had| had.intersect(over))
                .filter(|x| x.length() > 0.0)
                .ok_or_else(|| refused.clone())?;
            let (fit, bound) = on_its_chart(
                (image, had),
                (fit, bound),
                (&curve, over),
                surface,
                aim,
                refused,
                budget,
                stop,
            )?;
            let geom = UseGeom::Pcurve {
                curve: fit,
                interval,
            };
            out.push(([i, k], geom, bound));
        }
    }
    Ok(out)
}

/// What the image of `curve` over `over` on `surface` is fitted within (module docs): no image is
/// nearer the curve than the surface is, so the curve's own distance is a part of it. `refused`
/// where that distance is not bracketed.
fn aim_of(
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    res: Resolution,
    refused: &InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, InsertError> {
    let tol = res.approx().mm();
    let width = Aim::Width(0.05 * tol);
    match curve_surface_gap(curve, &over, surface, width, budget, stop) {
        Ok(off) => Ok(tol.max(off.upper() + 0.5 * tol)),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(InsertError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(InsertError::Stopped),
        Err(_) => Err(refused.clone()),
    }
}

/// The image of a use whose interval leaves the image's own knots, and the part of the
/// interval on them, if any; `None` for every other use.
fn runs_past(u: &EdgeUse) -> Option<(&Curve2, Option<Extent1d>)> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let Curve2::Nurbs(c) = curve else {
        return None;
    };
    let on = c.domain();
    (!interval.is_contained_by(&on, 0.0))
        .then(|| (curve, interval.intersect(on).filter(|x| x.length() > 0.0)))
}

/// `fit` with its `bound`, on the chart of the `image` the use had over `had`. A fit that is there
/// already keeps both. One moved there by whole periods is another curve, its poles rounded: the
/// bound it gets is its own, proved against the edge's `curve` over the whole run `over`.
/// `refused` where there is no such move ([`turns_to`]) or the moved image is not proved within
/// `aim`.
#[allow(clippy::too_many_arguments)]
fn on_its_chart(
    (image, had): (&Curve2, Extent1d),
    (fit, bound): Proved,
    (curve, over): (&Curve, Extent1d),
    surface: &Surface,
    aim: f64,
    refused: &InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proved, InsertError> {
    let turns = turns_to(image, had, &fit, surface).ok_or_else(|| refused.clone())?;
    if turns == [0.0, 0.0] {
        return Ok((fit, bound));
    }
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let moved = scx_brep::pcurve::shifted(&fit, turns, periods).ok_or_else(|| refused.clone())?;
    let gap = moved_gap(surface, &moved, (curve, over), aim, budget, stop)?;
    let gap = gap.ok_or_else(|| refused.clone())?;
    let bound = use_bound(Some(gap)).map_err(|_| refused.clone())?;
    Ok((moved, bound))
}

/// How far the image `moved` of `curve` over `over` is proved to stand off it at most, all of
/// `over` read; `None` where it is not proved within `aim`.
fn moved_gap(
    surface: &Surface,
    moved: &Curve2,
    (curve, over): (&Curve, Extent1d),
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let width = Aim::Width(0.05 * aim);
    match pcurve_edge_gap(surface, moved, curve, &over, width, budget, stop) {
        Ok(gap) => Ok(Some(gap.upper()).filter(|gap| *gap <= aim)),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(InsertError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// `fit`, an image of `curve` over `over` with its bound, on the side of `surface`'s cut that
/// `known` is on: a parameter and the `uv` the edge is known to have there. A closed net has its
/// cut twice, at either end of its domain, and a fit begun at a point of the cut may run along the
/// other end: a seam's two uses then run along one side (row PF10223).
///
/// The net's end rows are one, so the cut's copies are one line in space. A little past the cut
/// they need not be: a net that is only closed is there its end span's polynomial carried on, not
/// its other end. An image moved by the whole length is therefore another image. It is proved
/// against the edge all over `over` as it is written, and records that; where it is not proved
/// within `aim` it is no copy of the fit, and the fit stays where it is, with its own bound.
// perf: one certified gap search for each image moved; none where the fit is on `known`'s side
pub(super) fn beside_known(
    surface: &Surface,
    (geom, bound): super::Placed,
    known: (f64, Point2),
    (curve, over): (&Curve, Extent1d),
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<super::Placed, InsertError> {
    let (t, at) = known;
    stop.check()?;
    let homing = crate::unroll::Homing::of(surface, budget)?;
    if let UseGeom::Pcurve { curve: fit, .. } = &geom
        && let Some((m, lengths)) = crate::unroll::to_copy_of(&homing, fit.point(t), at)
        && let Some(moved) = scx_brep::pcurve::shifted(fit, m, lengths)
        && let Some(gap) = moved_gap(surface, &moved, (curve, over), aim, budget, stop)?
        && let Ok(bound) = use_bound(Some(gap))
    {
        let geom = UseGeom::Pcurve {
            curve: moved,
            interval: over,
        };
        return Ok((geom, bound));
    }
    Ok((geom, bound))
}

/// How many whole periods `fit` stands off `image`, which the use had over `had`, along `u` and
/// `v`. `None` where the ends and the middle of `had` do not agree on them to within a quarter
/// of the way round, or the side closes there without a period (a creased net: no move is a
/// copy of the image).
fn turns_to(image: &Curve2, had: Extent1d, fit: &Curve2, surface: &Surface) -> Option<[f64; 2]> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let round = |axis: ParamAxis, d: &ParamDomain| match (d, surface) {
        (ParamDomain::Periodic { period, .. }, _) => Some(*period),
        (ParamDomain::Bounded(e), Surface::Nurbs(n)) if n.closes(axis) => Some(e.length()),
        _ => None,
    };
    let rounds = [
        round(ParamAxis::U, &domain.u),
        round(ParamAxis::V, &domain.v),
    ];
    let off = |t: f64| {
        let d = image.point(t) - fit.point(t);
        [d.x, d.y]
    };
    let mid = off(had.mid());
    let mut m = [0.0; 2];
    for (d, way) in rounds.iter().enumerate() {
        let Some(way) = *way else { continue };
        let turns = (mid.get(d)? / way).round();
        for t in [had.min(), had.mid(), had.max()] {
            // not finite is no agreement either
            if !((off(t).get(d)? - turns * way).abs() <= 0.25 * way) {
                return None;
            }
        }
        if turns != 0.0 && periods.get(d)?.is_none() {
            return None;
        }
        *m.get_mut(d)? = turns;
    }
    Some(m)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::NurbsSurface;
    use scx_surface::{Cylinder, Plane};

    /// The image's sideways bow: `BOW s^2 (1 - s)`, at most 1.49e-6 on the span `0..1`, and
    /// 4e-5 at `s = 2`.
    const BOW: f64 = 1e-5;

    fn curve2(knots: Vec<f64>, degree: usize, points: Vec<[f64; 2]>) -> Curve2 {
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// The edge `(s, 0, 0)`, `s = (t - k + h) / h` over `k - h ..= k + h`, and its cubic image
    /// `(s, BOW s^2 (1 - s))` on the XY plane, with knots on `k - h ..= k` alone; both with
    /// their parameter turned round where `back`.
    fn short_span(k: f64, h: f64, back: bool) -> (Curve, Extent1d, Curve2) {
        let third = 1.0 / 3.0;
        let mut image = vec![
            [0.0, 0.0],
            [third, 0.0],
            [2.0 * third, BOW * third],
            [1.0, 0.0],
        ];
        let mut line = vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let (mut on, mut over) = ([k - h, k], [k - h, k + h]);
        if back {
            image.reverse();
            line.reverse();
            on = [-k, h - k];
            over = [-k - h, h - k];
        }
        let ends = |[a, b]: [f64; 2], n: usize| [vec![a; n], vec![b; n]].concat();
        let edge = NurbsCurve::new(KnotVector::new(1, ends(over, 2)).unwrap(), line, None);
        (
            Curve::Nurbs(Arc::new(edge.unwrap())),
            Extent1d::new(over[0], over[1]).unwrap(),
            curve2(ends(on, 4), 3, image),
        )
    }

    fn flat() -> Surface {
        let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
        let over = Extent2d::from_bounds(-4.0, -4.0, 4.0, 4.0).unwrap();
        Surface::Nurbs(Arc::new(plane.to_nurbs(&over).unwrap()))
    }

    fn a_use(sense: Sense, curve: Curve2, interval: Extent1d) -> EdgeUse {
        EdgeUse::new(
            EdgeId::from_raw(0),
            sense,
            UseGeom::Pcurve { curve, interval },
        )
    }

    fn again(
        surface: &Surface,
        uses: Vec<EdgeUse>,
        (curve, over): (&Curve, Extent1d),
    ) -> Result<Vec<Again>, InsertError> {
        let refused = InsertError::Loop {
            face: scx_brep::FaceId::from_raw(0),
        };
        images_again(
            surface,
            &[LoopRecord::new(uses)],
            |_| Some((curve.clone(), over)),
            Resolution::default(),
            &refused,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// The last control point of a use's NURBS image.
    fn geom_end(geom: &UseGeom) -> Point2 {
        match geom {
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } => {
                let &[x, y] = n.points().last().unwrap();
                Point2::new(x, y)
            }
            other => panic!("{other:?}"),
        }
    }

    /// How far `geom` lies off `curve` at most, at 65 points over its interval.
    fn apart(surface: &Surface, geom: &UseGeom, curve: &Curve) -> f64 {
        let UseGeom::Pcurve {
            curve: on,
            interval,
        } = geom
        else {
            panic!("{geom:?}")
        };
        (0..=64)
            .map(|k| {
                let t = interval.min() + f64::from(k) / 64.0 * interval.length();
                surface.point(on.point(t)).distance(curve.point(t))
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_short_last_span_far_along_its_parameter_is_not_read_past_its_end() {
        let side = flat();
        // `2^30` and `2^-20`: the span is of the size of its own parameter's rounding
        for (k, h) in [
            (0.0, 9.5367431640625e-7),
            (1_073_741_824.0, 9.5367431640625e-7),
        ] {
            for back in [false, true] {
                let (edge, over, image) = short_span(k, h, back);
                let u = a_use(Sense::Forward, image, over);
                assert!(runs_past(&u).is_some(), "k {k}, back {back}");
                let was = apart(&side, &u.geom, &edge);
                assert!(was > 3.9e-5, "k {k}, back {back}: {was:e}");
                match again(&side, vec![u], (&edge, over)) {
                    Ok(new) => {
                        let [(at, geom, bound)] = new.as_slice() else {
                            panic!("k {k}, back {back}: {new:?}")
                        };
                        assert_eq!(*at, [0, 0]);
                        let says = bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
                        let gap = apart(&side, geom, &edge);
                        assert!(gap <= says + 1e-12, "k {k}, back {back}: {gap:e}, {says:e}");
                    }
                    // eight numbers lie in the far interval: a refusal there is right too
                    Err(e) => assert!(k > 0.0, "back {back}: {e}"),
                }
            }
        }
    }

    /// A face of `n` uses, none run on past its image: a unit each and nothing else. With the last
    /// one run on, the units are paid before its fit is, a grant short of them ends the walk before
    /// it, and so does a stop on the way.
    #[test]
    fn a_long_faces_uses_are_paid_whether_or_not_one_runs_on() {
        let side = flat();
        let (edge, over, short) = short_span(0.0, 1.0, false);
        let whole = curve2(
            vec![over.min(), over.min(), over.max(), over.max()],
            1,
            vec![[0.0, 0.0], [2.0, 0.0]],
        );
        let refused = InsertError::Loop {
            face: scx_brep::FaceId::from_raw(0),
        };
        // edge 1 is another edge that runs on past its image, and is not asked for
        let other = |stop: &Stop, stops: bool, id: EdgeId| {
            if id == EdgeId::from_raw(0) {
                return Some((edge.clone(), over));
            }
            if stops {
                stop.set();
            }
            None
        };
        let walk = |uses: &[EdgeUse], stops: bool, budget: &mut Budget| {
            let stop = Stop::new();
            images_again(
                &side,
                &[LoopRecord::new(uses.to_vec())],
                |id| other(&stop, stops, id),
                Resolution::default(),
                &refused,
                budget,
                &stop,
            )
        };
        let fit = {
            let mut budget = Budget::unlimited();
            let one = [a_use(Sense::Forward, short.clone(), over)];
            assert_eq!(walk(&one, false, &mut budget).unwrap().len(), 1);
            budget.used() - 1
        };
        for n in [1_usize, 63, 64, 65, 5000] {
            let mut uses = vec![a_use(Sense::Forward, whole.clone(), over); n];
            let mut budget = Budget::new(n as u64);
            assert!(walk(&uses, false, &mut budget).unwrap().is_empty(), "{n}");
            assert_eq!(budget.used(), n as u64);
            let mut budget = Budget::new(n as u64 - 1);
            let got = walk(&uses, false, &mut budget);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{n}: {got:?}"
            );

            uses[n - 1] = a_use(Sense::Forward, short.clone(), over);
            let mut budget = Budget::new(n as u64 + fit);
            let got = walk(&uses, false, &mut budget).unwrap();
            assert_eq!(got.iter().map(|x| x.0).collect::<Vec<_>>(), [[0, n - 1]]);
            assert_eq!(budget.used(), n as u64 + fit, "{n}");
            let mut budget = Budget::new(n as u64 - 1);
            let got = walk(&uses, false, &mut budget);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{n}: {got:?}"
            );
            assert_eq!(budget.used(), n as u64, "{n}: no fit was begun");
        }
        // the first use sets the stop; the hit is past the uses walked before it is asked again
        let mut uses = vec![a_use(Sense::Forward, whole, over); 5000];
        uses[0] = EdgeUse::new(
            EdgeId::from_raw(1),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: short.clone(),
                interval: over,
            },
        );
        uses[4999] = a_use(Sense::Forward, short, over);
        let mut budget = Budget::unlimited();
        let got = walk(&uses, true, &mut budget);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        assert_eq!(budget.used(), WALK as u64);
        assert_eq!(walk(&uses, false, &mut budget).unwrap().len(), 1);
    }

    #[test]
    fn a_partner_within_its_image_is_left_as_it_is() {
        let side = flat();
        let (edge, over, short) = short_span(0.0, 1.0, false);
        let whole = curve2(
            vec![over.min(), over.min(), over.max(), over.max()],
            1,
            vec![[0.0, 0.0], [2.0, 0.0]],
        );
        let uses = vec![
            a_use(Sense::Forward, whole, over),
            a_use(Sense::Reversed, short, over),
        ];
        let new = again(&side, uses, (&edge, over)).unwrap();
        assert_eq!(new.iter().map(|x| x.0).collect::<Vec<_>>(), [[0, 1]]);
    }

    /// The fit's bound follows the rail, not the record: a rail on the side is fitted within the
    /// tolerance whatever its use recorded, and one 7e-6 off it, past the tolerance, is fitted
    /// though its use recorded nothing.
    #[test]
    fn the_aim_is_the_rails_own_distance() {
        let side = flat();
        let tol = Resolution::default().approx().mm();
        for (up, record) in [(0.0, Some(5e-5)), (7e-6, None)] {
            let (_, over, image) = short_span(0.0, 1.0, false);
            let knots = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
            let line = vec![[0.0, 0.0, up], [2.0, 0.0, up]];
            let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, line, None).unwrap()));
            let mut u = a_use(Sense::Forward, image, over);
            u.bound = use_bound(record).ok().flatten();
            let new = again(&side, vec![u], (&edge, over)).unwrap();
            let [(_, geom, bound)] = new.as_slice() else {
                panic!("{new:?}")
            };
            let says = bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
            assert!(says <= tol.max(up + 0.6 * tol), "{up:e}: {says:e}");
            assert!(
                apart(&side, geom, &edge) <= says + 1e-12,
                "{up:e}: {says:e}"
            );
        }
    }

    /// A tube's seam: both its images stop at `v = 1` and are run on to `v = 2`, one at the
    /// net's first side and one at its last. On a net with its period each stays on its own side.
    /// On one that closes with none proved, the move is no copy of the image, and the one the
    /// fit does not find is refused.
    #[test]
    fn a_seams_two_images_stay_apart() {
        let axis = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let tube = Cylinder::new(axis, Length::from_mm(3.0), Sense::Forward).unwrap();
        // `u` is the arc's length
        let round = tube.domain().u.period().unwrap();
        let over = Extent2d::from_bounds(0.0, -1.0, round, 4.0).unwrap();
        let open = tube.to_nurbs(&over).unwrap();
        let sides = [
            open.domain().x_interval().min(),
            open.domain().x_interval().max(),
        ];
        let run = Extent1d::new(0.0, 2.0).unwrap();
        let foot = tube.point(Point2::new(0.0, 0.0));
        let line = [foot, foot + Vec3::Z * 2.0].map(|p| [p.x, p.y, p.z]);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
        let line = NurbsCurve::new(knots, line.to_vec(), None).unwrap();
        let edge = Curve::Nurbs(Arc::new(line));
        let uses: Vec<EdgeUse> = sides
            .iter()
            .zip([Sense::Forward, Sense::Reversed])
            .map(|(&u, sense)| {
                let image = curve2(vec![0.0, 0.0, 1.0, 1.0], 1, vec![[u, 0.0], [u, 1.0]]);
                a_use(sense, image, run)
            })
            .collect();

        let side = Surface::Nurbs(Arc::new(open.clone().with_periods()));
        assert!(side.domain().u.period().is_some());
        let new = again(&side, uses.clone(), (&edge, run)).unwrap();
        assert_eq!(new.len(), 2);
        for ((_, geom, bound), u) in new.iter().zip(sides) {
            let UseGeom::Pcurve { curve: on, .. } = geom else {
                panic!("{geom:?}")
            };
            for t in [0.0, 0.7, 1.3, 2.0] {
                let p = on.point(t);
                assert!((p.x - u).abs() < 1e-5, "{p:?} at {t}, not on {u}");
            }
            let says = bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
            let gap = apart(&side, geom, &edge);
            assert!(gap <= says + 1e-12, "{u}: {gap:e}, {says:e}");
        }

        assert!(open.closes(ParamAxis::U) && open.period(ParamAxis::U).is_none());
        let side = Surface::Nurbs(Arc::new(open));
        let new = again(&side, uses, (&edge, run));
        assert!(matches!(new, Err(InsertError::Loop { .. })), "{new:?}");
    }

    /// A closed wall 2 high over the rectangle 1024 by 1000, `u` in `0..1` with its period: the
    /// first side, along X from the origin, takes `h` of `u`, and the last, down Y to it, a
    /// quarter. `u` runs `1024 / h` mm to its unit past the seam, and 4000 before it.
    fn unequal(h: f64) -> Surface {
        let round = [
            [0.0, 0.0],
            [1024.0, 0.0],
            [1024.0, 1000.0],
            [0.0, 1000.0],
            [0.0, 0.0],
        ];
        let points = round
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 2.0]])
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, h, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
        let points = scx_nurbs_surface::Net::new(5, 2, points).unwrap();
        let net = NurbsSurface::new(u, v, points, None).unwrap();
        let net = net.with_periods();
        assert_eq!(net.period(ParamAxis::U), Some(1.0));
        Surface::Nurbs(Arc::new(net))
    }

    /// On [`unequal`]: the edge up the seam to `z = 1` and on to `(x, y, 2)`, its exact image
    /// from `u = from` to `u = to`, and the image the use had, up the seam at `u = at`; what
    /// [`on_its_chart`] makes of them, the fit recorded as exact.
    fn moved(
        side: &Surface,
        [x, y]: [f64; 2],
        [from, to]: [f64; 2],
        at: f64,
    ) -> (Curve, Extent1d, Result<Proved, InsertError>) {
        let run = Extent1d::new(0.0, 2.0).unwrap();
        let knots = vec![0.0, 0.0, 1.0, 2.0, 2.0];
        let line = vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [x, y, 2.0]];
        let line = NurbsCurve::new(KnotVector::new(1, knots.clone()).unwrap(), line, None);
        let edge = Curve::Nurbs(Arc::new(line.unwrap()));
        let fit = curve2(knots, 1, vec![[from, 0.0], [from, 1.0], [to, 2.0]]);
        let had = curve2(vec![0.0, 0.0, 1.0, 1.0], 1, vec![[at, 0.0], [at, 1.0]]);
        let refused = InsertError::Loop {
            face: scx_brep::FaceId::from_raw(0),
        };
        let got = on_its_chart(
            (&had, Extent1d::new(0.0, 1.0).unwrap()),
            (fit, None),
            (&edge, run),
            side,
            Resolution::default().approx().mm(),
            &refused,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        (edge, run, got)
    }

    /// The record is the written image's, whichever way it was moved: up a period onto the fast
    /// side of the seam, where the rounding of `1 + u` is a length, and down one onto the slow.
    #[test]
    fn a_moved_image_records_its_own_distance() {
        let h = fmath::powi(2.0, -10);
        let side = unequal(h);
        // 0.3 of the first side past the seam, and 0.3 of the last before it
        let up = ([0.3 * 1024.0, 0.0], [0.0, 0.3 * h], 1.0);
        let down = ([0.0, 300.0], [1.0, 1.0 - 0.3 * 0.25], 0.0);
        for (to, fit, at) in [up, down] {
            let (edge, run, got) = moved(&side, to, fit, at);
            let (image, bound) = got.unwrap();
            let start = image.point(0.0).x;
            assert!((start - at).abs() < 1e-15, "{start}, not {at}");
            let says = bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
            let geom = UseGeom::Pcurve {
                curve: image,
                interval: run,
            };
            // the record is the written image's own distance; reading a point of it rounds `u`
            // twice, half a step at 1 each, and the first side runs `1024 / h` to the unit
            let read = f64::EPSILON * 1024.0 / h;
            let gap = apart(&side, &geom, &edge);
            assert!(gap <= says + read, "at {at}: {gap:e} over {says:e}");
            // its end's distance, exactly: the reduced `u` and the side's length are no rounding
            if at == 1.0 {
                let end = geom_end(&geom).x - 1.0;
                let off = (end * (1024.0 / h) - to[0]).abs();
                assert!(off > 0.0 && off <= says, "{off:e} over {says:e}");
            }
            assert!(says < 1e-6, "at {at}: {says:e}");
        }
    }

    /// t2's control: the image leaves the seam by `2^-54` of `u`, `2^-14` mm where the first side
    /// takes `2^-30`, and `1 + 2^-54` is `1`. Moved, the exact fit misses the edge by six zones:
    /// refused. Where the use had that chart, the fit and its record stay as they are.
    #[test]
    fn a_move_that_rounds_the_run_on_away_is_refused() {
        let side = unequal(fmath::powi(2.0, -30));
        let to = [fmath::powi(2.0, -14), 0.0];
        let fit = [0.0, fmath::powi(2.0, -54)];
        let (_, _, got) = moved(&side, to, fit, 1.0);
        assert!(matches!(got, Err(InsertError::Loop { .. })), "{got:?}");
        let (_, _, got) = moved(&side, to, fit, 0.0);
        let (image, bound) = got.unwrap();
        assert_eq!(image.point(2.0).x, fit[1]);
        assert!(bound.is_none());
    }

    /// Row `PF10223` (the reviewer's net): closed, its end rows one to the bit, but no more: past
    /// `u = 1` it does not go on as from `u = 0`. The line runs from a little past the cut to a
    /// point `2^-k` inside the net's other end, its image known at the crossing to be at `u = 0`.
    /// The image fitted runs at `u = 1`; moved a length down it stands off the line by 1.9e-6 for
    /// `k = 21`, some 6000 times the fit's bound, and by 1.5e-5 for `k = 18`, past the aim.
    #[test]
    fn an_image_moved_across_a_cut_records_its_own_distance_or_stays() {
        let row = [[0.0, 0.0], [1.0, 0.0], [-1.0, 1.0], [0.0, 0.0]];
        let points = row.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
        let points = scx_nurbs_surface::Net::new(4, 2, points.collect()).unwrap();
        let knots = |k: Vec<f64>| KnotVector::new(1, k).unwrap();
        let net = NurbsSurface::new(
            knots(vec![0.0, 0.0, 0.25, 0.75, 1.0, 1.0]),
            knots(vec![0.0, 0.0, 1.0, 1.0]),
            points,
            None,
        );
        let net = Surface::Nurbs(Arc::new(net.unwrap()));
        let (approx, over) = (5e-6, Extent1d::new(0.0, 1.0).unwrap());
        let h = 1.0 / 8192.0;
        for (k, least) in [(21, Some(1.90711e-6)), (18, None)] {
            let u = 1.0 - fmath::powi(0.5, k);
            let q = net.point(Point2::new(u, 0.0)).to_vec();
            let from = Point3::ORIGIN - q * h;
            let to = from + Vec3::Z + q;
            let line = [from, to].map(|p| [p.x, p.y, p.z]).to_vec();
            let line = NurbsCurve::new(knots(vec![0.0, 0.0, 1.0, 1.0]), line, None);
            let line = Curve::Nurbs(Arc::new(line.unwrap()));
            let known = (h, Point2::new(0.0, h));
            let fit = super::super::on_net_as(
                &net,
                &line,
                over,
                scx_surface::PcurveAim::within(approx).from_known(known.0, known.1),
                Resolution::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            let (geom, bound) = beside_known(
                &net,
                fit.clone(),
                known,
                (&line, over),
                approx,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let seen = apart(&net, &geom, &line);
            let said = bound.as_deref().map_or(0.0, |r| r.acc.length().mm());
            if let Some(least) = least {
                assert_ne!(geom, fit.0, "k {k}: the image is moved");
                assert!(seen >= 0.9 * least && said >= least, "k {k}: {said} {seen}");
            } else {
                assert_eq!((&geom, &bound), (&fit.0, &fit.1), "k {k}: the fit stays");
            }
            assert!(
                seen <= said + 1e-15 && said <= approx,
                "k {k}: {seen} {said}"
            );
        }
    }
}
