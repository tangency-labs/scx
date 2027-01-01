// Written for solidcorex. Apache-2.0.
//! Where a chamfer whose rail stands just past an edge of its face breaks through the wall
//! beyond that edge (row PF11295).
//!
//! The grazing rule (row `PF2434`) holds a foot on its face while it is within the tolerance
//! of the face's boundary, so a rail that dips that little across an edge runs on as if it
//! stayed. That is right while the blend's sheet then meets the wall across the edge within
//! the tolerance of the edge too: the strip left out is thinner than the resolution. A round
//! always does, as its section leaves the foot along the face and is below the wall's edge
//! within the foot's own overhang. A chamfer's chord does not: at an angle `a` to the wall it
//! meets it `d / tan(a)` below the edge for an overhang `d`. The chamfer of a deep ball
//! pocket's rim runs 9 degrees off the wall beside it, and a rail `1e-5` past the wall leaves a
//! notch `6.3e-5` deep and `0.012` long: held, the chamfer crossed the wall there.

use scx_brep::{Brep, UvSide};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{Blend, Section};
use scx_surface::{Contact, CurveSurfaceHit, Definition, Surface, intersect_curve};

use crate::TraceError;
use crate::leave::Candidate;

/// The share of the resolution a chord is cut with a curved wall at, so that what the cut leaves
/// open is small against the resolution the answer turns on.
const FINER: f64 = 1.0 / 65536.0;

/// The share of the resolution the rounding of a place may come to where exactly the resolution is
/// to count as it (D190). Rounding alone: nothing measured is let off by it.
const EXACT: f64 = 1.0 / 1024.0;

/// What the chamfer's chord does at a wall ([`breaks_wall`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Wall {
    /// It goes through the wall the resolution or more from the edge.
    Broken,
    /// It was met nowhere that far from it. No proof on a wall that is no plane: a chord that misses
    /// it by less than its feet are known to may still meet it.
    Clear,
    /// It may, by what was met.
    NotTold,
}

/// Whether the chord of `blend` from the foot `p` to the other foot `q` goes through the face
/// across `c`'s edge the resolution or more from that edge, where `p` stands within the
/// grazing rule's reach of it. Exactly the resolution is through (D190). The point met must lie on
/// the wall's own face: past a concave edge the chord rises off the wall and breaks nothing.
///
/// What is measured is kept apart from that limit and from rounding: the feet to `bound` each, the
/// edge to its accuracy past the resolution, and the cut's own tolerance. Where they reach across
/// the limit the answer is [`Wall::NotTold`], as it is where a wall cannot be cut. Only a place
/// known but for the rounding of its numbers may be exactly at the limit, and is then through.
/// - The chord ends at its feet. A place met so near one of them, or past it, that the foot's own
///   uncertainty may take it off the chord is not told to be met; nor is it told that a foot that
///   may stand on the wall meets it nowhere.
/// - What the chord meets moves with the feet by their bound over the sine of its angle to the wall.
///   On a wall that bends, that sine is the least over every place it may come to so ([`moved`]), not
///   the one where it is met: a chord nearly along the wall may meet it well to one side and, its feet
///   a little off, not at all.
/// - The side of the wall's own face is told for all the places the one met may be at.
///
/// A foot is held on [`Wall::Clear`] as on [`Wall::NotTold`]: the wall is kept and the finished body
/// is asked, so nothing rests on a miss.
///
/// A plane is cut in closed form. Any other wall is cut as it is, not by its tangent plane: at a
/// small radius the two part by more than the answer turns on.
///
/// [`Wall::Clear`] for any other section (module docs).
///
/// perf: one cut and an inversion a place met, for a held foot of a chamfer; none elsewhere. A wall
/// that is no plane inverts both feet as well. Reading the wall's region is paid the same filled or not ([`scx_brep::Face::read_region_within`]).
///
/// # Errors
///
/// The budget's, the stop's, or an inversion's failure.
#[allow(clippy::too_many_arguments)]
pub(crate) fn breaks_wall(
    body: &Brep,
    blend: &Blend,
    c: &Candidate<'_>,
    feet: [Point3; 2],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Wall, TraceError> {
    if blend.section() != Section::Chord {
        return Ok(Wall::Clear);
    }
    chord_at(body, c, feet, bound, budget, stop)
}

/// [`breaks_wall`] of the chord from `p` to `q`.
fn chord_at(
    body: &Brep,
    c: &Candidate<'_>,
    [p, q]: [Point3; 2],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Wall, TraceError> {
    stop.check().map_err(|_| TraceError::Stopped)?;
    budget.charge(1)?;
    let limit = body.resolution().zone().mm();
    let (Some(wall), Some(over)) = (
        body.face(c.onto),
        Extent1d::new(c.interval[0], c.interval[1]),
    ) else {
        return Ok(Wall::NotTold);
    };
    let size = [p, q]
        .iter()
        .flat_map(|x| [x.x, x.y, x.z])
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let slop = 64.0 * f64::EPSILON * size;
    let long = (q - p).length();
    // the places met, and those a foot may stand on the wall at, with how far each is off the wall
    let mut met: Vec<(Point3, Point2, f64)> = Vec::new();
    let (mut told, mut read) = (Wall::Clear, false);
    let cut = match wall.surface() {
        Surface::Plane(plane) => {
            let n = plane.normal(Point2::ORIGIN).as_vec();
            let (past, fall) = ((p - plane.frame().origin()).dot(n), (p - q).dot(n));
            // a chord on one side of the plane by more than its feet are known to meets it nowhere
            let off = bound + slop;
            if (past > off && past - fall > off) || (past < -off && past - fall < -off) {
                return Ok(Wall::Clear);
            }
            let point = p + (q - p) * (past / fall);
            if !point.is_finite() {
                return Ok(Wall::NotTold);
            }
            met.push((point, plane.invert(point, None).foot().at, 0.0));
            0.0
        }
        s => {
            region(wall, budget, stop)?;
            read = true;
            let cut = FINER * limit;
            let (Ok(chord), Some(se), Some(fine), Some(along)) = (
                Line::through(p, q),
                wall.uv_box().and_then(|b| crate::geom::padded(&b)),
                Resolution::new(Length::from_mm(cut)),
                Extent1d::new(-(bound + cut) / long, 1.0),
            ) else {
                return Ok(Wall::NotTold);
            };
            match intersect_curve(&Curve::Line(chord), &along, s, &se, fine, budget, stop) {
                Ok(hits) => {
                    for h in hits {
                        match h {
                            CurveSurfaceHit::Point {
                                point,
                                uv,
                                contact: Contact::Crossing,
                                ..
                            } => met.push((point, uv, 0.0)),
                            // a touch, or a chord that lies in the wall: through nowhere told
                            _ => told = Wall::NotTold,
                        }
                    }
                }
                Err(e) => return crate::closed::surface_err(e).map_or(Ok(Wall::NotTold), Err),
            }
            for x in [p, q] {
                let near = crate::foot::on_surface(s.invert(x, None, None, budget, stop))?;
                match near.map(|n| *n.foot()) {
                    Some(f) if f.distance > bound + cut + slop => {}
                    Some(f) => met.push((x, f.at, f.distance)),
                    None => told = Wall::NotTold,
                }
            }
            cut
        }
    };
    for (point, uv, off) in met {
        stop.check().map_err(|_| TraceError::Stopped)?;
        budget.charge(1)?;
        let near = crate::foot::on_curve(c.curve.invert_within(point, Some(&over), budget, stop))?;
        let d = near.foot().distance;
        let off = [bound + cut + off, slop];
        let Some((known, round, cell)) = moved(wall.surface(), uv, q - p, off, budget, stop)?
        else {
            told = Wall::NotTold;
            continue;
        };
        let measured = known + (c.accuracy - limit).max(0.0);
        if d + measured + round < limit {
            continue;
        }
        if !read {
            region(wall, budget, stop)?;
            read = true;
        }
        let side = crate::trace::cell_on(wall, cell);
        if side == UvSide::Outside {
            continue;
        }
        let on = (point - p).dot(q - p) / long;
        let ends = known + round;
        let far = d - measured - round >= limit
            || (measured == 0.0 && round <= limit * EXACT && d + round >= limit);
        if side == UvSide::Inside && far && on > ends && long - on > ends {
            return Ok(Wall::Broken);
        }
        told = Wall::NotTold;
    }
    Ok(told)
}

/// Pays for reading `wall`'s region, and fills it.
pub(crate) fn region(
    wall: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TraceError> {
    Ok(crate::foot::on_curve(
        wall.read_region_within(budget, stop),
    )?)
}

/// How far the place at `uv` where a chord along `way` meets `s` may be from where it does once each
/// place of the chord is moved by up to `off`: by what is measured, by rounding, and a uv cell that
/// holds it all the while. `None` where that is not told.
///
/// While the chord moves, the place met moves by at most `off` over the sine of the chord's angle to
/// the wall there. The least of that sine over the cell, and the most a way on the wall covers in uv
/// there, are proved from the surface's partials over it. Where such a way is too short to leave the
/// cell, the place stays inside, so the chord goes on meeting the wall there. That is so of a wall
/// with no step in the cell alone, which no partial tells ([`unbroken`]).
///
/// perf: one reading of the partials over a small cell, paid by what it reads.
fn moved(
    s: &Surface,
    uv: Point2,
    way: Vec3,
    [measured, slop]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64, Extent2d)>, TraceError> {
    let (long, off) = (way.length(), measured + slop);
    let sine = |n: UnitVec3| (way.dot(n.as_vec()) / long).abs();
    let Some(cell) =
        (s.normal(uv, [Approach::Above; 2])).and_then(|n| about(s, uv, off / sine(n) + slop))
    else {
        return Ok(None);
    };
    budget.charge(1)?;
    if !unbroken(s, cell) {
        return Ok(None);
    }
    stop.check().map_err(|_| TraceError::Stopped)?;
    budget.charge(s.box_work(cell) as u64)?;
    let Some((su, sv)) = s.partials_over(cell) else {
        return Ok(None);
    };
    let n = su.cross(sv);
    // both a few roundings to the safe side
    let up = |v: Vec3<Ivl>| Vec3::new(v.x.mag(), v.y.mag(), v.z.mag()).length() * (1.0 + 1e-12);
    let area = Vec3::new(n.x.mig(), n.y.mig(), n.z.mig()).length() * (1.0 - 1e-12);
    let along = n.dot(Vec3::new(way.x.into(), way.y.into(), way.z.into()));
    // the feet turn the chord too
    let least = along.mig() / (up(n) * long) * (1.0 - 1e-12) - 2.0 * off / long;
    let (known, round) = (measured / least, slop / least + slop);
    let far = known + round;
    let room = |at: f64, lo: f64, hi: f64| (at - lo).min(hi - at);
    let within = far * up(sv) / area <= room(uv.x, cell.min().x, cell.max().x)
        && far * up(su) / area <= room(uv.y, cell.min().y, cell.max().y);
    Ok((least > 0.0 && within).then_some((known, round, cell)))
}

/// Whether `s` is known to have no step over `cell`, by its kind alone and with no gap read: an
/// analytic kind has none anywhere. A net has none but at the cut of a direction it repeats in, where
/// its ends may stand apart ([`Surface::step_over`]); its knots inside are continuous. A blend is the net
/// it is placed from, whatever its own domain says. A revolution or an extrusion steps only where its
/// generator does, at the cut too. Of any other kind nothing is known.
///
/// In a direction that repeats only a cell inside the surface's own copy, clear of both its ends, is
/// told. On another copy a parameter is taken home by a remainder that rounds: over a long period two
/// places of one cell, neither of them near the cut by their own numbers, may be read on its two sides
/// (review 1378S). Inside its own copy a net reads a parameter as it is.
fn unbroken(s: &Surface, cell: Extent2d) -> bool {
    let (lo, hi) = (cell.min(), cell.max());
    let inside = |d: ParamDomain, ends: Option<(f64, f64)>, lo: f64, hi: f64| {
        let ParamDomain::Periodic { period, base, .. } = d else {
            return true;
        };
        // a net's last knot may stand a rounding off the base and the period
        let last = base + period;
        let (a, b) = ends.unwrap_or((base, last));
        let off = 4.0 * f64::EPSILON * (a.abs() + b.abs());
        a.max(base) + off < lo && hi < b.min(last) - off
    };
    match (s, s.exact_net()) {
        (_, Some(n)) => {
            let own = |axis, lo, hi| {
                let ends = n.knot_vector(axis).ends();
                inside(n.param_domain(axis), Some(ends), lo, hi)
            };
            own(ParamAxis::U, lo.x, hi.x) && own(ParamAxis::V, lo.y, hi.y)
        }
        (Surface::Procedural(p), None) => match p.definition() {
            Definition::Revolution(_) | Definition::Extrusion(_) => {
                let d = p.domain();
                inside(d.u, None, lo.x, hi.x) && inside(d.v, None, lo.y, hi.y)
            }
            _ => false,
        },
        (_, None) => true,
    }
}

/// The uv cell about `uv` that holds the feet of every place on `s` within `off` of the one there:
/// twice what the tangent plane gives there, which [`moved`] proves enough or refuses. `None` where
/// that is no size (a pole, an `off` that is not known).
fn about(s: &Surface, uv: Point2, off: f64) -> Option<Extent2d> {
    let jet = s.jet::<1>(uv, [Approach::Above; 2]);
    let (u, v) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let by = 2.0 * off / u.cross(v).length();
    let by = Vec2::new(by * v.length(), by * u.length());
    if !(by.x.is_finite() && by.y.is_finite()) {
        return None;
    }
    Extent2d::from_point(uv)?.expanded_vec(by)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_curve::Ellipse;
    use scx_num::frame::{Frame, Sense};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cylinder, Extrusion, Procedural};
    use std::sync::Arc;

    use super::*;

    /// A coarse resolution, so that a wall of radius 1 is one of a hundred resolutions.
    const T: f64 = 1e-2;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// A body whose flat top (`z = 0`) ends at the edge `x = 0`, the wall below it a plane, or a
    /// cylinder of radius 1 about y that falls away under the edge (`bend` 1) or swells out
    /// from it (`bend` -1).
    fn walled(bend: i32, cx: &mut Cx<'_>) -> Brep {
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, -2.0, z), Vec3::Z, Vec3::X).unwrap();
        let round = |x: f64, cx: &mut Cx<'_>| {
            let axis = Frame::new(Point3::new(x, -2.0, 0.0), Vec3::Y, Vec3::X).unwrap();
            scx_make::cylinder(&axis, mm(1.0), mm(4.0), cx)
                .unwrap()
                .body
        };
        let (keep, tool) = match bend {
            0 => {
                return scx_make::block(&at(-3.0, -0.5), [3.0, 4.0, 0.5].map(mm), cx)
                    .unwrap()
                    .body;
            }
            1 => (
                round(-1.0, cx),
                scx_make::block(&at(-3.0, 0.0), [4.0, 4.0, 2.0].map(mm), cx)
                    .unwrap()
                    .body,
            ),
            _ => (
                scx_make::block(&at(-3.0, -0.5), [3.5, 4.0, 0.5].map(mm), cx)
                    .unwrap()
                    .body,
                round(1.0, cx),
            ),
        };
        boolean(&keep, &tool, BooleanOp::Subtract, cx).unwrap().body
    }

    /// The straight chord that meets the wall's tangent plane `down` resolutions below the edge.
    fn asked(
        bend: i32,
        down: f64,
        bound: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Wall, TraceError> {
        let at = |h: f64| Point3::new(0.2 * (down - h) * T, 0.0, -h * T);
        of_chord(bend, [at(0.0), at(5.0)], bound, budget, stop)
    }

    /// The straight chord between two places.
    fn of_chord(
        bend: i32,
        feet: [Point3; 2],
        bound: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Wall, TraceError> {
        let doc = Document::with_resolution(Resolution::new(mm(T)).unwrap());
        let (settings, mut scratch, own) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &own, &NoTrace);
        let body = walled(bend, &mut cx);
        let on_edge = |c: &Candidate<'_>| {
            let e = c
                .curve
                .invert_within(Point3::ORIGIN, None, &mut Budget::unlimited(), &own);
            e.unwrap().foot().distance < 1e-9
        };
        let (top, k) = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .find_map(|f| {
                let flat = f.bounding_box()?;
                let all = crate::leave::candidates_of(&body, None, f.id()).ok()?;
                let k = all.iter().position(on_edge)?;
                (flat.max().z - flat.min().z < 0.1 && flat.min().z > -0.1).then_some((f.id(), k))
            })
            .expect("the top and its edge");
        let c = &crate::leave::candidates_of(&body, None, top).unwrap()[k];
        chord_at(&body, c, feet, bound, budget, stop)
    }

    fn told(bend: i32, down: f64, bound: f64) -> Wall {
        asked(bend, down, bound, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// Exactly the resolution is a break (D190), and what is under it by a two-thousandth is none.
    #[test]
    fn a_flat_wall_is_broken_from_the_resolution_on() {
        for (down, want) in [
            (0.5, Wall::Clear),
            (0.9995, Wall::Clear),
            (1.0, Wall::Broken),
            (1.0005, Wall::Broken),
            (3.0, Wall::Broken),
            (-0.5, Wall::Clear),
        ] {
            assert_eq!(told(0, down, 0.0), want, "{down}");
        }
    }

    /// At 100 resolutions' radius a wall falling away is met 1.0242 below the edge where its
    /// tangent plane is met 0.998 below, and one swelling out 0.985 where the plane is met 1.01.
    #[test]
    fn a_bent_wall_is_cut_as_it_is_and_not_by_its_tangent_plane() {
        assert_eq!(told(1, 0.998, 0.0), Wall::Broken);
        assert_eq!(told(1, 0.95, 0.0), Wall::Clear);
        assert_eq!(told(-1, 1.01, 0.0), Wall::Clear);
        assert_eq!(told(-1, 1.05, 0.0), Wall::Broken);
        assert_eq!(told(0, 0.998, 0.0), Wall::Clear);
        assert_eq!(told(0, 1.01, 0.0), Wall::Broken);
    }

    /// Feet not known well enough neither grant a hold nor hide a break.
    #[test]
    fn what_the_feet_leave_open_is_not_told() {
        let bound = 0.02 * T;
        for bend in [-1, 0, 1] {
            assert_eq!(told(bend, 1.0, bound), Wall::NotTold, "{bend}");
            assert_eq!(told(bend, 0.5, bound), Wall::Clear, "{bend}");
            assert_eq!(told(bend, 1.5, bound), Wall::Broken, "{bend}");
        }
    }

    /// A chord nearly along a wall that falls away meets it twice, 2 and 6 resolutions down, and
    /// with both feet moved out by their bound not at all (review 1376N): the sine where it is met
    /// says the second place moves by 1.2 resolutions, and it vanishes. Known exactly, the chord goes
    /// through.
    #[test]
    fn a_chord_that_may_miss_a_bent_wall_altogether_is_not_told() {
        let bound = 0.024 * T;
        let feet = |out: f64| {
            [
                Point3::new(0.06 * T + out, 0.0, 0.0),
                Point3::new(-0.26 * T + out, 0.0, -8.0 * T),
            ]
        };
        let told = |out: f64, bound: f64| {
            of_chord(1, feet(out), bound, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        assert_eq!(told(0.0, 0.0), Wall::Broken);
        assert_eq!(told(bound, 0.0), Wall::Clear);
        assert_eq!(told(0.0, bound), Wall::NotTold);
        // twenty times nearer known, the second place is told again
        assert_eq!(told(0.0, 0.05 * bound), Wall::Broken);
    }

    /// A wall of degree one round a rectangle whose ends stand `2 d` apart at the cut of its period
    /// (review 1377J), over `period`: each side a length of 1 but the third.
    fn stepped(d: f64, period: f64) -> Surface {
        let knots = [0.0, 1.0, 2.0, period - 2.0, period - 1.0, period];
        let u = KnotVector::new(1, [&[0.0], &knots[..], &[period]].concat()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = [
            [0.0, d],
            [0.0, 1.0],
            [3.0, 1.0],
            [3.0, -1.0],
            [0.0, -1.0],
            [0.0, -d],
        ];
        let points = (rows.iter())
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let net = NurbsSurface::new(u, v, Net::new(6, 2, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(net.with_stated_period(ParamAxis::U).unwrap()))
    }

    /// Where the chord through `(0, y, 0.5)` along x meets `s`, and [`moved`] of it with its feet known
    /// to `bound`.
    fn across(s: &Surface, y: f64, bound: f64) -> (usize, Option<Extent2d>) {
        let ends = [-0.1, 0.1].map(|x| Point3::new(x, y, 0.5));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let chord = Curve::Line(Line::through(ends[0], ends[1]).unwrap());
        let (over, fine) = (
            Extent1d::new(0.0, 1.0).unwrap(),
            Resolution::new(mm(1e-10)).unwrap(),
        );
        let se = Extent2d::from_bounds(0.0, 0.0, 5.0, 1.0).unwrap();
        let hits = intersect_curve(&chord, &over, s, &se, fine, &mut budget, &stop).unwrap();
        let cell = hits.first().and_then(|h| {
            let CurveSurfaceHit::Point { uv, .. } = *h else {
                panic!("{h:?}")
            };
            let off = [bound, 1e-14];
            let told = moved(s, uv, ends[1] - ends[0], off, &mut budget, &stop).unwrap();
            told.map(|t| t.2)
        });
        (hits.len(), cell)
    }

    /// The chord meets the wall square on beside the cut, and with its feet moved by their bound it
    /// passes through the step there. The partials are one on both sides and tell nothing of it.
    #[test]
    fn a_place_met_beside_a_step_of_the_wall_is_not_told() {
        let d = 1e-8;
        let s = stepped(d, 5.0);
        assert_eq!(across(&s, 2.0 * d, 2.0 * d), (1, None));
        assert_eq!(across(&s, 0.0, 0.0).0, 0, "through the step");
        // known well enough, or well clear of the cut, the place is told
        assert!(across(&s, 2.0 * d, 0.1 * d).1.is_some());
        for y in [0.5, -0.5] {
            assert!(across(&s, y, 2.0 * d).1.is_some(), "{y}");
        }
    }

    /// Over a period of 2^30 two places before the cut, neither near a whole period by its own
    /// number, are read on its two sides: the remainder of the nearer one rounds to the period. A
    /// chord through it is not told; one on the net's own copy, clear of the cut, is.
    #[test]
    fn a_place_read_past_the_cut_by_rounding_is_not_told() {
        let s = stepped(1e-8, f64::from(1_u32 << 30));
        let y = |u: f64| s.point(Point2::new(u, 0.5)).y;
        assert!(
            y(-6e-8) < -1e-7 && y(-5e-8) == 1e-8,
            "{} {}",
            y(-6e-8),
            y(-5e-8)
        );
        let told = |u: f64| {
            let (mut budget, off) = (Budget::unlimited(), [1.1e-8, 64.0 * f64::EPSILON]);
            let (at, way) = (Point2::new(u, 0.5), Vec3::new(0.2, 0.0, 0.0));
            let got = moved(&s, at, way, off, &mut budget, &Stop::new());
            got.unwrap().map(|t| t.2)
        };
        for u in [-5e-8, -6e-8, 0.0, -1e-4] {
            assert_eq!(told(u), None, "{u}");
        }
        let cell = told(0.5).expect("clear of the cut");
        assert!(cell.min().x > 0.4 && cell.max().x < 0.6, "{cell:?}");
    }

    /// The cut is where the kind has it, and no other copy of the period is told. An extrusion's own
    /// domain says it; a cylinder's turn has none.
    #[test]
    fn a_cell_that_may_reach_a_cut_is_not_unbroken() {
        let cell = |u: f64| Extent2d::from_bounds(u - 0.01, 0.4, u + 0.01, 0.6).unwrap();
        let s = stepped(1e-8, 5.0);
        for u in [0.0, 5.0, -5.0, 10.0, 0.01, 4.99, 7.0, -0.5] {
            assert!(!unbroken(&s, cell(u)), "{u}");
        }
        for u in [0.02, 1.0, 4.98] {
            assert!(unbroken(&s, cell(u)), "{u}");
        }
        let oval = Ellipse::new(Frame::WORLD, mm(3.0), mm(2.0), Sense::Forward).unwrap();
        let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let up = Extent1d::new(0.0, 1.0).unwrap();
        let wall = Extrusion::new(&Curve::Ellipse(oval), turn, Vec3::Z, up).unwrap();
        let wall = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
        for (u, want) in [(0.0, false), (1.0, false), (0.5, true), (1.5, false)] {
            assert_eq!(unbroken(&wall, cell(u)), want, "{u}");
        }
        let round = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        assert!(unbroken(&Surface::Cylinder(round), cell(0.0)));
    }

    /// A stop set before the partials are read ends there.
    #[test]
    fn a_place_met_is_not_priced_past_a_stop() {
        let (s, stop) = (stepped(1e-8, 5.0), Stop::new());
        stop.set();
        let got = moved(
            &s,
            Point2::new(0.5, 0.5),
            Vec3::new(0.2, 0.0, 0.0),
            [1e-8, 1e-14],
            &mut Budget::unlimited(),
            &stop,
        );
        assert!(matches!(got, Err(TraceError::Stopped)));
    }

    /// What counts as exactly the resolution is a place known but for rounding: feet known to
    /// 0.00012 of it leave one 0.9995 down open, by however little.
    #[test]
    fn a_small_uncertainty_of_the_feet_is_no_rounding() {
        assert_eq!(told(0, 0.9995, 0.0), Wall::Clear);
        assert_eq!(told(0, 0.9995, 0.00012 * T), Wall::NotTold);
        assert_eq!(told(0, 1.0, 1e-6 * T), Wall::NotTold);
        assert_eq!(told(0, 1.0005, 1e-6 * T), Wall::Broken);
    }

    /// A chord whose far foot stands on this side of the wall by less than it is known to: it may
    /// go through or may not. So does one that ends as little beyond it. A foot well beyond breaks
    /// it, and one well before it does not.
    #[test]
    fn a_wall_met_at_a_foot_that_is_not_known_well_enough_is_not_told() {
        let bound = 0.00012 * T;
        for bend in [-1, 0, 1] {
            // where the wall is, 1.5 resolutions down
            let x = f64::from(bend) * ((1.0 - 2.25 * T * T).sqrt() - 1.0);
            for (past, want) in [
                (0.0001, Wall::NotTold),
                (-0.0001, Wall::NotTold),
                (0.01, Wall::Clear),
                (-0.01, Wall::Broken),
            ] {
                let q = Point3::new(x + past * T, 0.0, -1.5 * T);
                let feet = [Point3::new(0.3 * T, 0.0, 0.0), q];
                let got = of_chord(bend, feet, bound, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(got.unwrap(), want, "{bend} {past}");
            }
        }
    }

    #[test]
    fn the_wall_test_is_paid_and_polled() {
        for bend in [0, 1] {
            let mut all = Budget::unlimited();
            asked(bend, 1.5, 0.0, &mut all, &Stop::new()).unwrap();
            // the wall's four uses are among it
            assert!(all.used() > 4, "{bend} {}", all.used());
            for grant in 0..all.used() {
                let none = asked(bend, 1.5, 0.0, &mut Budget::new(grant), &Stop::new());
                assert!(matches!(none, Err(TraceError::Exhausted(_))), "{none:?}");
            }
            let stop = Stop::new();
            stop.set();
            let none = asked(bend, 1.5, 0.0, &mut Budget::unlimited(), &stop);
            assert!(matches!(none, Err(TraceError::Stopped)), "{none:?}");
        }
    }
}
