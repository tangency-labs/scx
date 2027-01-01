// Written for solidcorex. Apache-2.0.
//! A straight edge on a wall that ends in a round (#3696). Where the edge leans towards
//! that round, a section can have its foot on the wall still below the top and the other
//! one already above it. Find the crossing on the wall itself: the plane of the top must
//! cut *both* pieces of the sheet, even when the sharp edge stops short of the crossing.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Surface};

use super::{Creased, EndBy, Share, step};
use crate::crease_trim::{Cut, end_face_plane};
use crate::{Bend, BlendAsk, Chamfer, InsertError, Plan, Size, TraceError};

/// A rail that leaves the wall for a cylinder, and the two intervals in spine parameter.
/// Each runs past its end plane so the plane cuts it, as for the marched sheet.
struct Change {
    ends: [(FaceId, Cut); 2],
    first: bool,
    onto: FaceId,
    flat: [f64; 2],
    round: [f64; 2],
}

/// Take only a single convex line between square planes and a cylinder standing
/// square to the end face. Nothing changes for a ball that cannot roll in that
/// cylinder (the two rounds trim each other), or when the whole joining section
/// lies inside the body (the usual roll-on).
fn change(
    body: &Brep,
    run: &crate::Run,
    r: f64,
    ball: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Change>, InsertError> {
    let own = run.blend();
    let [s0, s1] = own.supports();
    let (Surface::Plane(p0), Surface::Plane(p1)) = (s0.surface(), s1.surface()) else {
        return Ok(None);
    };
    let n0 = Vec3::from(p0.frame().z()) * s0.side().sign();
    let n1 = Vec3::from(p1.frame().z()) * s1.side().sign();
    let tol = cx.doc.resolution().approx().mm();
    let Some(edge) = body.edge(run.lead()) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let (a, b) = (interval.min(), interval.max());
    let mid = own.spine().point(a.midpoint(b));
    let rate = (own.spine().point(b) - own.spine().point(a)) / (b - a);
    let [start, end] = edge.ends();
    let [f0, f1] = run.faces();
    let square = |dot: f64| dot.abs() * r <= tol;
    if !square(n0.dot(n1))
        || run.past() != [false; 2]
        || run
            .faces()
            .iter()
            .any(|f| !edge.fins().any(|fin| fin.face == *f))
    {
        return Ok(None);
    }
    // A square cap at either end cannot split a section there. One side edge
    // at each vertex can rule out both ends without walking either star: the
    // cap must be the only face there besides the supports.
    if [edge.start(), edge.end()].into_iter().all(|v| {
        v.edges().take(2).flat_map(|e| e.fins().take(2)).any(|fin| {
            let Some(Surface::Plane(p)) = body.face(fin.face).map(scx_brep::Face::surface) else {
                return false;
            };
            let z = Vec3::from(p.frame().z());
            ![f0, f1].contains(&fin.face) && square(n0.dot(z)) && square(n1.dot(z))
        })
    }) {
        return Ok(None);
    }
    // The middle of a piece on the cylinder can already lie beyond the top.
    // The edge midpoint lies between the two parallel end planes in either order.
    step(budget, cx.stop)?;
    let Some(low) = end_face_plane(body, start, &run.faces(), mid) else {
        return Ok(None);
    };
    step(budget, cx.stop)?;
    let Some(high) = end_face_plane(body, end, &run.faces(), mid) else {
        return Ok(None);
    };
    if (low.1.normal + high.1.normal).length() * r > tol {
        return Ok(None);
    }
    for (last, (top, cut), t) in [(true, high, b), (false, low, a)] {
        let at = own.spine().point(t);
        let up = -cut.normal;
        let rise = rate.dot(up);
        for (first, face, n, v) in [(true, f0, n0, n1), (false, f1, n1, n0)] {
            // n points into the wall, v into the inclined plane. The foot on the wall
            // trails its partner by -r (v . up) in height.
            if !square(n.dot(up)) || -v.dot(up) * r <= tol {
                continue;
            }
            let across = v - up * v.dot(up);
            let Some(wall) = body.face(face) else {
                continue;
            };
            for x in wall
                .loops()
                .flat_map(|lp| lp.uses().map(|u| u.record().edge))
            {
                step(budget, cx.stop)?;
                let Some(e) = body.edge(x) else { continue };
                if !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ) {
                    continue;
                }
                let Some(onto) = e.fins().map(|f| f.face).find(|g| *g != face) else {
                    continue;
                };
                let Some(Surface::Cylinder(cy)) = body.face(onto).map(scx_brep::Face::surface)
                else {
                    continue;
                };
                let ends = [e.start().point(), e.end().point()];
                if ![e.start(), e.end()]
                    .iter()
                    .any(|v| v.edges().any(|e| e.fins().any(|fin| fin.face == top)))
                {
                    continue;
                }

                let radius = cy.radius().mm();
                if !crate::crease::tangent_along(cy, ends, n, tol) || (ball && radius <= r + tol) {
                    continue;
                }
                let [z0, z1] = ends.map(|p| (at - p).dot(up));
                if z0.min(z1).abs() > tol || (ends[0] - ends[1]).cross(up).length() > tol {
                    continue;
                }
                // On the flat the contact line is just the edge displaced by r v.
                // Its crossing with the seam lies h below the top. No test against
                // the edge interval here: t + dt may be past the vertex.
                let foot = at + v * r;
                let drift = rate.dot(across);
                if drift == 0.0 || rise == 0.0 {
                    continue;
                }
                let dt = (ends[0] - foot).dot(across) / drift;
                let h = -(v * r + rate * dt).dot(up);
                // Treat the partner as on the plane within the section tolerance.
                // Past it the ordinary uncut section fits and keeps its own route.
                let on = cx.doc.resolution().xsect().mm();
                if !(h > tol && h < z0.max(z1) - tol && dt * rise >= -on) {
                    continue;
                }
                let cross = t + dt;
                // The centre progresses at the rate of the line in the inclined plane.
                // A ball on the cylinder cannot move more than R-r across the wall.
                let sideways = (rate - up * rise).length();
                let zone = cx.doc.resolution().zone().mm();
                let extra = if ball {
                    let room = (radius - r) * rise.abs() / sideways - h;
                    // A ball that gets stuck before the cut has its own route.
                    if room <= tol {
                        continue;
                    }
                    let (wall_at, slope_at) = if first {
                        (p0.frame().origin(), p1.frame().origin())
                    } else {
                        (p1.frame().origin(), p0.frame().origin())
                    };
                    let wall = Cut {
                        at: wall_at,
                        normal: n,
                    };
                    let slope = Cut {
                        at: slope_at,
                        normal: v,
                    };
                    if keep_flat(centre_gap(cy, r, wall, slope, cut, ends), zone) {
                        continue;
                    }
                    // Continue by the height of the roll to put the cut halfway
                    // along the tool, or halfway to the limit of the centres.
                    h.min(room / 2.0)
                } else {
                    // Run the tool clear of the cut by the tangent length for a zone of sag.
                    (2.0 * r * zone).sqrt().min(r / 2.0)
                };
                let past = cross + (h + extra) / rise;
                let (flat, round) = if last {
                    ([a - r / rise, cross], [cross, past])
                } else {
                    ([cross, b - r / rise], [past, cross])
                };
                return Ok(Some(Change {
                    ends: [low, high],
                    first,
                    onto,
                    flat,
                    round,
                }));
            }
        }
    }
    Ok(None)
}

/// Trim both pieces together where the top cuts through their common section. Once
/// the crossing is known, keeping just the flat piece would leave a different solid.
// perf: #3696: the ends of a straight right angle, and one unit per edge of the
// wall at an oblique end. Only a crossing within the cut needs a sheet.
pub(crate) fn at_top(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    let Some(ask) = asks.get(planned.ask()) else {
        return Ok(None);
    };
    let (r, ball) = match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => (r.mm(), true),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => (d.mm(), false),
        _ => return Ok(None),
    };
    let [link] = planned.chain().links() else {
        return Ok(None);
    };
    if planned.bend() != Bend::Convex || link.one().is_err() {
        return Ok(None);
    }
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    let [run] = trace.runs() else { return Ok(None) };
    let Some(c) = change(body, run, r, ball, budget, cx)? else {
        return Ok(None);
    };
    let [f0, f1] = run.faces();
    let face = if c.first { f0 } else { f1 };
    let refused = || InsertError::Unrolled {
        overflow: Box::new(crate::Overflow::Off {
            chain: 0,
            edge: run.lead(),
            face,
        }),
        why: crate::RollWhy::RunsOff {
            face,
            at: None,
            onto: Some(c.onto),
        },
    };
    let tol = cx.doc.resolution().approx().mm();
    let pieces = match crate::trace::at_cut(
        body,
        run,
        (c.first, c.onto),
        (c.flat, c.round),
        tol,
        budget,
        cx.stop,
    ) {
        Ok(Some(p)) => p,
        Err(TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Ok(None) | Err(_) => return Err(refused()),
    };
    let mut placed = Vec::with_capacity(2);
    for p in pieces {
        let one = super::place(&p, run, link.is_forward(), tol, budget, cx)?.ok_or_else(refused)?;
        placed.push(one.forward(None, tol));
    }
    if !link.is_forward() {
        placed.reverse();
    }
    let mut sheet =
        super::written(placed, Bend::Convex, false, tol, budget, cx)?.ok_or_else(refused)?;
    for (g, cut) in c.ends {
        sheet.ends.push((EndBy::InFace(g), cut));
    }
    super::trimmed_in(body, &sheet, (Share::One, budget), cx)?
        .map(Some)
        .ok_or_else(refused)
}

/// A circular section can be one rational quadratic on the first piece and two on the
/// next, where the arc widens. Subdividing the single arc at its middle gives weights
/// [1, w², w²] on the first half, where w is the middle weight of a half arc. To use
/// [1, w, 1] there requires the parameter w t / (1 - t + w t). Mirror it on the other
/// half. In reverse use 1/w. As with the affine map, prove the gap on the whole section.
pub(super) fn arc_map(
    a: &Curve,
    b: &Curve,
    over: Extent1d,
    u: f64,
    from: f64,
    dir: f64,
) -> Option<Curve2> {
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (a, b) else {
        return None;
    };
    let w = match (a.weights()?, b.weights()?) {
        ([_, _, _], [_, w, _, _, _]) => *w,
        ([_, w, _, _, _], [_, _, _]) => 1.0 / *w,
        _ => return None,
    };
    let (lo, hi) = (over.min(), over.max());
    let mid = lo.midpoint(hi);
    let knots = scx_nurbs::KnotVector::new(1, vec![lo, lo, mid, hi, hi]).ok()?;
    let points = [lo, mid, hi].map(|t| [u, from + t * dir]);
    let map = scx_nurbs::NurbsCurve::new(knots, points.to_vec(), Some(vec![1.0, w, 1.0])).ok()?;
    Some(Curve2::Nurbs(Arc::new(map)))
}

/// The zone is closed. Without a certificate the ball rolls on.
fn keep_flat(gap: Option<f64>, zone: f64) -> bool {
    gap.is_some_and(|bound| bound <= zone)
}

/// Bound the distance between the two ball centres from the seam through the
/// end plane (PF1377). At each height parallel to the cut both centres lie
/// on the same line g in the offset slope. In the cylinder's cross-section
/// call the direction along that line y, the one across it x. The straight
/// centre lies on the offset wall, the round one on the circle of radius
/// R-r. Their separation along g is the difference of the two y's divided
/// by the length of the projection of a unit step along g.
///
/// Eliminate the axial coordinate from two plane equations to get a line
/// in (x,y). The slope with the cut gives the last x. The first is on the
/// seam shifted by r into the wall. Between them x is affine in height, so
/// one interval covers the entire roll including its ends. Work outwards
/// from the planes themselves, not the rounded station of the crossing.
fn centre_gap(
    cy: &Cylinder,
    r: f64,
    wall: Cut,
    slope: Cut,
    cut: Cut,
    ends: [Point3; 2],
) -> Option<f64> {
    let len = |d: Vec3<Ivl>| d.dot(d).sqrt();
    let unit = |d: Vec3| {
        let d = d.map(Ivl::from);
        d / len(d)
    };
    let from_axis =
        |p: Point3| p.to_vec().map(Ivl::from) - cy.frame().origin().to_vec().map(Ivl::from);
    let z = unit(cy.frame().z().into());
    let [n, v, a] = [wall, slope, cut].map(|p| unit(p.normal));
    let g = v.cross(a);
    let across = z.cross(g);
    let u = across / len(across);
    let w = z.cross(u);
    let r = Ivl::from(r);
    let d = Ivl::from(cy.radius().mm()) - r;
    let offset = v.dot(from_axis(slope.at)) + r;
    let axial = v.dot(z);
    let end =
        (offset * a.dot(z) - a.dot(from_axis(cut.at)) * axial) / (v * a.dot(z) - a * axial).dot(u);
    let [x0, x1] = ends.map(|p| (from_axis(p) + n * r).dot(u));
    let x = end.hull(x0).hull(x1).hull(Ivl::from(0.0));
    let line = n * axial - v * n.dot(z);
    let y = ((n.dot(from_axis(wall.at)) + r) * axial - offset * n.dot(z) - x * line.dot(u))
        / line.dot(w);
    let square = d.square() - x.square();
    // Require the near side throughout. A missing bound never selects the flat trim.
    if !(d.lo > 0.0 && square.lo > 0.0 && (y * n.dot(w)).hi < 0.0) {
        return None;
    }
    let depth = Ivl::new(y.mig(), y.mag());
    let gap = (depth - square.sqrt()) * len(g) / len(across);
    gap.is_finite().then(|| gap.mag())
}

#[test]
fn the_centre_bound_includes_the_cut_and_the_limit_itself() {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    // Axis z. The straight centre goes from (2, 0) to (2, 1/4) in the
    // transverse plane. The gap is largest right at the end plane.
    let Ok(cy) = Cylinder::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward) else {
        unreachable!()
    };
    let ends = [Point3::new(3.0, 0.0, -1.0), Point3::new(3.0, 0.0, 0.0)];
    let wall = Cut {
        at: ends[0],
        normal: -Vec3::X,
    };
    let slope = Cut {
        at: Point3::new(0.0, -1.0, 0.0),
        normal: Vec3::new(0.0, 4.0, -3.0),
    };
    let cut = Cut {
        at: Point3::ORIGIN,
        normal: -Vec3::Z,
    };
    let gap = centre_gap(&cy, 1.0, wall, slope, cut, ends);
    let bound = gap.unwrap_or(f64::INFINITY);
    let sag = 2.0 - (4.0_f64 - 0.25 * 0.25).sqrt();
    assert!(sag <= bound && bound < sag + 1e-12);
    assert!(keep_flat(gap, bound));
    assert!(!keep_flat(gap, bound.next_down()));
    // A cut parallel to the slope gives no last station.
    assert!(!keep_flat(
        centre_gap(&cy, 1.0, wall, slope, slope, ends),
        bound
    ));
}
