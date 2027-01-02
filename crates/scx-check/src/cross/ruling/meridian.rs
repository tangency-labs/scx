// Written for solidcorex. Apache-2.0.
//! A torus face and a spline that part at a meridian of the torus: every point they share lies
//! within the allowance of an edge of the torus face on that meridian, so none crosses.
//!
//! Let `e(u)` be the torus chart's radial direction, `s` the meridian's station in `u`, `o` the
//! torus's centre, and `n` a direction (about) square to the meridian's plane, towards the torus
//! face. `n` is only a proposal: how far it leans is paid for in 2. For a shared point `X`, at
//! `(u, v)` on the torus, at distance `R` from its axis:
//!
//! 1. **The spline ends at the plane** ([`front`]): `n.(X - o) <= high`, the most any control
//!    whose basis is not zero on the face's box reaches, as the weights are positive.
//! 2. **The torus leaves the plane** ([`rates`]): from the meridian to `X` along its parallel,
//!    `n.e'` keeps one sign and `|e'| <= ratio |n.e'|`. `R` is one positive number on the whole
//!    way, so the way is no longer than `ratio` times the climb `n.(X - o) - R n.e(s) - ...`. The
//!    terms left out are the lean of `n` (`error`), and the rational chart's jumps from arc to arc
//!    (`jump`), added to the climb and again to the length. The part of the face's box behind the
//!    meridian is no longer than its width in `u` times the speed there. The larger is `du`.
//! 3. **The meridian's edges** ([`rail`]): the point reached, `(s, v)`, is at most the widest gap
//!    in `v` that the edges on the meridian leave open from one of them, along the meridian, and
//!    each edge's curve is within what is left of the allowance of its pcurve's image. A seam is no
//!    edge.
//!
//! Added up, `X` is within the allowance of an edge. Any edge of the torus face serves, one the
//! spline doesn't have too: a crossing's depth is the least distance to either face's boundary.
//! A spline that comes back over the plane has `high` past the allowance and is not cleared.
//! What isn't proved is left to the rest of the pair's questions; nothing here is a finding.
use scx_brep::{EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve2, arcs::Arcs};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs::Approach::{Above, Below};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;

type X = Vec3<I>;
fn iv(x: f64) -> I {
    I::from(x)
}
const TURN: Arcs = Arcs::turn(1.0);

/// Bounds on p cos(t) + q sin(t) in SCX's rational chart. If projected
/// onto d, bound speed / signed projected speed as well. A jump counts
/// once in both length and projected displacement.
#[derive(Default)]
struct Rates {
    speed: f64,
    ratio: f64,
    jump: f64,
}
fn rates([p, q]: [X; 2], lo: f64, hi: f64, axis: Option<X>) -> Option<Rates> {
    if !(lo >= -2. && hi <= 2. && lo < hi && hi - lo < 0.5) {
        return None;
    }
    let mut r = Rates::default();
    for i in -8..=8 {
        let t = f64::from(i) * 0.25;
        if t >= lo && t <= hi {
            let (ca, sa) = TURN.cos_sin(iv(t), TURN.piece(t, Above));
            let (cb, sb) = TURN.cos_sin(iv(t), TURN.piece(t, Below));
            r.jump = (iv(r.jump) + (p * (ca - cb) + q * (sa - sb)).norm()).hi;
        }
        if t + 0.25 <= lo || t >= hi {
            continue;
        }
        for j in 0..16 {
            let x = lo.max(t + f64::from(j) / 64.);
            let y = hi.min(t + f64::from(j + 1) / 64.);
            if x >= y {
                continue;
            }
            let (c, s) = TURN.cos_sin_taylor::<2>(I::new(x, y), TURN.piece(t + 0.125, Above))[1];
            let speed = (p * c + q * s).norm();
            if !speed.is_finite() {
                return None;
            }
            r.speed = r.speed.max(speed.hi);
            if let Some(d) = axis {
                let slope = p.dot(d) * c + q.dot(d) * s;
                if !slope.is_finite() || slope.lo <= 0. {
                    return None;
                }
                r.ratio = r.ratio.max((speed / slope).hi);
            }
        }
    }
    (r.speed > 0. && r.ratio.is_finite() && r.jump.is_finite()).then_some(r)
}

/// The hull on the face, including both the supplied and stored
/// homogeneous controls. A continuous basis zero on the interior of
/// the trim box vanishes at its ends too.
///
/// `poll` is asked before each row of controls, with its number.
fn front(
    face: Face<'_>,
    o: X,
    d: X,
    budget: &mut Budget,
    stop: &Stop,
    poll: &mut impl FnMut(usize) -> Option<()>,
) -> Option<f64> {
    let Surface::Nurbs(n) = face.surface() else {
        return None;
    };
    let m = n.as_ref();
    let b = face.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || m.domain().intersect(b)? != b
        || b.x_min() >= b.x_max()
        || b.y_min() >= b.y_max()
    {
        return None;
    }
    let count = m.points().points().len();
    if count > 4096 {
        return None;
    }
    super::paid(budget, stop)(count as u64)?;
    for a in [U, V] {
        if m.period(a).is_some() || !m.knot_vector(a).is_clamped() {
            return None;
        }
        m.knot_vector(a).check_continuous().ok()?;
    }
    let mut high = f64::NEG_INFINITY;
    for i in 0..m.points().nrows() {
        poll(i)?;
        if *m.knots(U).get(i)? >= b.x_max() || *m.knots(U).get(i + m.degree(U) + 1)? <= b.x_min() {
            continue;
        }
        for j in 0..m.points().ncols() {
            let v = |p| Vec3::from_array(p).map(iv);
            let mut h = (v(*m.points().get(i, j)?) - o).dot(d);
            if let Some(w) = m.weights() {
                let a = iv(*w.get(i, j)?);
                if a.lo <= 0. || !a.is_finite() {
                    return None;
                }
                h = h.hull((v(*m.weighted_points()?.get(i, j)?) - o * a).dot(d) / a);
            }
            if !h.is_finite() {
                return None;
            }
            high = high.max(h.hi);
        }
    }
    high.is_finite().then_some(high.max(0.))
}

/// A continuous pcurve on a fixed meridian covers the interval between
/// its endpoint latitudes. Free boundaries count, seams do not.
fn rail(u: Use<'_>) -> Option<(f64, f64, f64)> {
    let EdgeShape::Curve { interval: rail, .. } = u.edge().shape() else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(p),
        interval,
    } = u.geom()
    else {
        return None;
    };
    if rail != interval
        || p.domain() != *interval
        || p.weights().is_some()
        || !p.knot_vector().is_clamped()
        || u.edge().fins().len() > 2
        || super::super::seam(u.edge(), u.face())
    {
        return None;
    }
    p.knot_vector().check_continuous().ok()?;
    let [x, a] = *p.points().first()?;
    let b = p.points().last()?[1];
    p.points()
        .iter()
        .all(|q| q[0] == x)
        .then_some((x, a.min(b), a.max(b)))
}

pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let mut poll = |_| stop.check().ok();
    limited(budget, |share| {
        bound([a, b], allowed, zone, share, stop, &mut poll)
    })
}

// A speculative miss must still leave work for the general search.
// A refused charge can run past a share by a whole batch. That batch
// is not run, and the share cannot spend more than was granted.
const WORK: u64 = 1 << 14;
fn limited(budget: &mut Budget, proof: impl FnOnce(&mut Budget) -> Option<()>) -> Option<()> {
    if budget.remaining() < 2 * WORK {
        return None;
    }
    // The caller may be able to pay for less than the grant says (`Budget::part`): a proof that ends
    // there is none, and the next charge says that the work ran out.
    let mut share = budget.part(WORK);
    let ok = proof(&mut share);
    budget.record(share.charged().min(WORK));
    ok.filter(|()| share.charge(0).is_ok())
}

fn bound(
    [a, b]: [Face<'_>; 2],
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
    poll: &mut impl FnMut(usize) -> Option<()>,
) -> Option<()> {
    let (wall, patch, t) = match (a.surface(), b.surface()) {
        (Surface::Torus(t), Surface::Nurbs(_)) => (a, b, t),
        (Surface::Nurbs(_), Surface::Torus(t)) => (b, a, t),
        _ => return None,
    };
    for face in [wall, patch] {
        super::trims_read(face.uses().map(Use::geom), &mut super::paid(budget, stop))?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }
    let uv = wall.uv_whole()?;
    // The first shared edge may follow a parallel. Pick the first shared
    // rail in torus order, paying for the trims and the proof only once.
    let (u, _, _) = wall.uses().find_map(|r| {
        let edge = r.edge();
        if edge.fins().len() != 2 || !edge.fins().any(|fin| fin.face == patch.id()) {
            return None;
        }
        rail(r)
    })?;
    let [x, y, z] = [t.frame().x(), t.frame().y(), t.frame().z()].map(|v| v.as_vec().map(iv));

    if !(-2.0..=2.0).contains(&u) {
        return None;
    }
    let (c, s) = TURN.cos_sin(iv(u), TURN.piece(u, Above));
    let (l, h) = TURN.cos_sin(iv(u), TURN.piece(u, Below));
    let d = x * c.hull(l) + y * s.hull(h);
    // The direction is only a proposal. Charge its departure from the
    // normal to the meridian and verify the slope on every arc.
    let axis = z.cross(d).map(I::mid).normalized()?.as_vec().map(iv);
    let forward = u <= uv.mid().x;
    let sign = if forward { iv(1.) } else { iv(-1.) };
    let normal = axis * sign;
    let high = front(
        patch,
        t.frame().origin().to_vec().map(iv),
        normal,
        budget,
        stop,
        poll,
    )?;
    if high > allowed * normal.norm().hi {
        return None;
    }
    let major = iv(t.major().mm());
    let minor = iv(t.minor().mm());
    // Each rational sine and cosine is a component of a unit
    // vector rotated by a stored quadrant midpoint of norm < 2.
    let tube = minor * iv(2.);
    if (major - tube).lo <= 0. {
        return None;
    }
    let reach = major + tube;
    let error = reach * iv(d.dot(normal).mag()) + tube * iv(z.dot(normal).mag());
    super::paid(budget, stop)(128)?;
    let rates_u = rates(
        [x, y],
        u.min(uv.x_min()),
        u.max(uv.x_max()),
        Some(normal * sign),
    )?;
    // Fix v at the putative crossing and follow the parallel from the
    // station. Its radius is positive, so speed and projected speed
    // scale together. The projection starts no lower than -error and
    // ends at most at high. Add back any losses at arc breaks before
    // multiplying by the worst speed ratio, then pay the jumps in length.
    let jump = reach * iv(rates_u.jump);
    let travel = iv(rates_u.ratio) * (iv(high) + error + jump * normal.norm()) + jump;
    // The box can also extend behind the station. Bound that entire
    // part by its parameter length times the largest speed.
    let leak = if forward {
        iv(u) - iv(uv.x_min())
    } else {
        iv(uv.x_max()) - iv(u)
    };
    let du = travel.hull(iv(leak.hi.max(0.)) * iv(rates_u.speed) * reach + jump);
    if !du.is_finite() || du.hi >= allowed {
        return None;
    }
    // The projected point on the meridian need not lie on an edge.
    // Charge enough travel to reach a covered latitude even beyond the
    // first or last rail. This avoids treating a UV join as a boundary.
    let mut rails = Vec::new();
    for r in wall.uses() {
        if let Some((station, lo, hi)) = rail(r)
            && station == u
        {
            rails.push((lo, hi, r));
        }
    }
    rails.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut next = rails.first()?.0;
    let low = next.min(uv.y_min());
    let mut gap = (iv(next) - iv(low)).hi;
    for &(lo, hi, _) in &rails {
        gap = gap.max((iv(lo) - iv(next)).hi);
        next = next.max(hi);
    }
    gap = gap.max((iv(uv.y_max()) - iv(next)).hi);
    let v = rates(
        [d * minor, z * minor * iv(t.sense().sign())],
        low,
        next.max(uv.y_max()),
        None,
    )?;
    let room = iv(allowed) - du - iv(gap) * iv(v.speed) - iv(v.jump);
    if !room.is_finite() || room.lo <= 0. {
        return None;
    }
    for (_, _, r) in rails {
        super::paid(budget, stop)(1)?;
        if !crate::gaps::trim_within(r, room.lo, zone, budget, stop).ok()? {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::FRAC_1_SQRT_2 as W;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeId, EdgeUse, FaceRecord, LoopRecord, RegionId,
        ShellRecord, VertexId, VertexRecord,
    };
    use scx_curve::Curve;
    use scx_num::{
        extent1d::Extent1d,
        frame::{Frame, Sense},
        units::Length,
        vector3d::Point3,
    };
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Torus;

    fn knots(degree: usize) -> KnotVector {
        KnotVector::new(
            degree,
            [0., 1.]
                .into_iter()
                .flat_map(|x| core::iter::repeat_n(x, degree + 1))
                .collect(),
        )
        .unwrap()
    }
    // A 45-degree meridian at U=0. One side sweeps it over 45 degrees
    // and the other translates it by (-.3, +/-2, 0). On the positive
    // side a point of radius A returns to the torus at 0.6A/4.09.
    fn sheets(sign: f64) -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p: [f64; 3]| {
            d.add_vertex(VertexRecord::new(Point3::from_array(p)))
                .unwrap()
        };
        let range = Extent1d::new(0., 1.).unwrap();
        let edge = |d: &mut Draft, points: Vec<[f64; 3]>, weights, ends: [VertexId; 2]| {
            let curve = Curve::Nurbs(
                NurbsCurve::new(knots(points.len() - 1), points, weights)
                    .unwrap()
                    .into(),
            );
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: range,
                },
                ends,
            ))
            .unwrap()
        };
        let row = [[5., 0., 0.], [5., 0., W / (1. + W)], [4. + W, 0., W]];
        let weights = || vec![1., (1. + W) * 0.5, (1. + W) * 0.5];
        let ends = [row[0], row[2]].map(|p| vertex(&mut d, p));
        let shared = edge(&mut d, row.to_vec(), Some(weights()), ends);
        for sweep in [true, false] {
            let mut first = row;
            let mut ends = ends;
            let mut wt = weights();
            if !sweep {
                first.reverse();
                ends.reverse();
                wt.reverse();
            }
            let last = first.map(|[x, _, z]| {
                if sweep {
                    [W * x, W * x, z]
                } else {
                    [x - 0.3, 2. * sign, z]
                }
            });
            let (surface, u, v) = if sweep {
                let mm = Length::from_mm;
                (
                    Surface::Torus(
                        Torus::new(Frame::WORLD, mm(4.), mm(1.), Sense::Forward).unwrap(),
                    ),
                    0.125,
                    0.125,
                )
            } else {
                let net = Net::new(2, 3, first.into_iter().chain(last).collect()).unwrap();
                let grid = Net::new(2, 3, wt.repeat(2)).unwrap();
                (
                    Surface::Nurbs(
                        NurbsSurface::new(knots(1), knots(2), net, Some(grid))
                            .unwrap()
                            .into(),
                    ),
                    1.,
                    1.,
                )
            };
            let [r, s] = [last[0], last[2]].map(|p| vertex(&mut d, p));
            let side = |d: &mut Draft, i: usize, vertices| {
                let p = first[i];
                let q = last[i];
                if sweep {
                    let mid = [p[0], p[0] * W / (1. + W), p[2]];
                    edge(
                        d,
                        vec![p, mid, q],
                        Some(vec![1., (1. + W) * 0.5, (1. + W) * 0.5]),
                        vertices,
                    )
                } else {
                    edge(d, vec![p, q], None, vertices)
                }
            };
            let bottom = side(&mut d, 0, [ends[0], r]);
            let top = side(&mut d, 2, [ends[1], s]);
            let end = edge(&mut d, last.to_vec(), Some(wt), [r, s]);
            let mut uses = Vec::new();
            for (id, reverse, start, finish) in [
                (bottom, false, [0., 0.], [u, 0.]),
                (end, false, [u, 0.], [u, v]),
                (top, true, [0., v], [u, v]),
                (shared, true, [0., 0.], [0., v]),
            ] {
                let flip = id == shared && !sweep;
                let sense = if reverse == flip {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let line = NurbsCurve::new(
                    knots(1),
                    if flip {
                        vec![finish, start]
                    } else {
                        vec![start, finish]
                    },
                    None,
                )
                .unwrap();
                uses.push(EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: Curve2::Nurbs(line.into()),
                        interval: range,
                    },
                ));
            }
            d.add_face(FaceRecord::new(
                surface,
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        }
        (d.finish(&doc).map_err(|e| e.cause).unwrap().0, shared)
    }

    fn split(sign: f64, cuts: &[f64]) -> (Draft, scx_brep::FaceId, Vec<EdgeId>) {
        let (body, edge) = sheets(sign);
        let wall = body.faces().next().unwrap().id();
        let pieces = cuts
            .windows(2)
            .map(|p| {
                (
                    Extent1d::new(p[0], p[1]).unwrap(),
                    scx_curve::ParamShift::NONE,
                )
            })
            .collect::<Vec<_>>();
        let mut d = body.into_draft();
        let edges = d.split_edge_into(edge, &pieces).unwrap();
        (d, wall, edges)
    }

    fn check_both(d: Draft, allowed: f64, expected: bool, sign: f64) {
        let body = d
            .finish_checking_all(&Document::default())
            .map_err(|e| e.cause)
            .unwrap()
            .0;
        let mut faces = body.faces();
        let a = faces.next().unwrap();
        let b = faces.next().unwrap();
        for (w, p) in [(a, b), (b, a)] {
            let mut work = Budget::new(2 * WORK);
            assert_eq!(
                prove(w, p, allowed, 1e-5, &mut work, &Stop::new()).is_some(),
                expected
            );
            assert!(work.used() <= WORK);
        }
        check_public(&body, sign);
    }

    #[test]
    fn two_rails_meeting_on_the_meridian() {
        let (d, _, _) = split(-1., &[0., 0.5, 1.]);
        check_both(d, 1e-5, true, -1.);
    }

    #[test]
    fn the_first_shared_use_need_not_be_a_rail() {
        use scx_num::vector2d::{Point2, Vec2};
        // The torus walks the split in reverse. Write the first tiny piece
        // as a line, which rail declines. Charge its uncovered latitude.
        let (mut d, id, parts) = split(-1., &[0., 1. - 2e-5, 1.]);
        d.edit_face(id, |face| {
            let r = face.loops[0]
                .uses
                .iter_mut()
                .find(|r| parts.contains(&r.edge))
                .unwrap();
            assert_eq!(r.edge, parts[1]);
            let UseGeom::Pcurve { curve, .. } = &mut r.geom else {
                panic!()
            };
            *curve = Curve2::Line(
                scx_curve::Line2::new(Point2::new(0., 0.), Vec2::new(0., 0.125)).unwrap(),
            );
        })
        .unwrap();
        // About 1.66e-5 mm long, above the 1e-5 model resolution.
        check_both(d, 1e-4, true, -1.);
    }

    fn notch(sign: f64) -> Draft {
        use scx_num::vector2d::Point2;
        let (mut d, id, parts) = split(sign, &[0., 0.25, 0.75, 1.]);
        let [a, b] = d.edge(parts[1]).unwrap().ends();
        let surface = d.face(id).unwrap().surface().clone();
        let (lo, hi, u) = (0.25 / 8., 0.75 / 8., 1. / 32.);
        let [p, q] = [lo, hi].map(|v| {
            d.add_vertex(VertexRecord::new(surface.point(Point2::new(u, v))))
                .unwrap()
        });
        // Remove the middle piece from the torus only. Follow three
        // isocurves around a rectangular cutout instead.
        let net = surface
            .to_nurbs(&scx_num::extent2d::Extent2d::from_bounds(0., 0., 0.125, 0.125).unwrap())
            .unwrap();
        let mut side = |axis, at, x, y, ends, sense| {
            let interval = Extent1d::new(x, y).unwrap();
            let curve = Curve::Nurbs(
                net.iso(axis, at)
                    .unwrap()
                    .trimmed_direct(interval)
                    .unwrap()
                    .into(),
            );
            let edge = d
                .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap();
            let knots = KnotVector::new(1, vec![x, x, y, y]).unwrap();
            let pts = if axis == U {
                vec![[at, x], [at, y]]
            } else {
                vec![[x, at], [y, at]]
            };
            let line = NurbsCurve::new(knots, pts, None).unwrap();
            EdgeUse::new(
                edge,
                sense,
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(line.into()),
                    interval,
                },
            )
        };
        let notch = [
            side(V, hi, 0., u, [b, q], Sense::Forward),
            side(U, u, lo, hi, [p, q], Sense::Reversed),
            side(V, lo, 0., u, [a, p], Sense::Reversed),
        ];
        d.edit_face(id, |face| {
            let uses = &mut face.loops[0].uses;
            let i = uses.iter().position(|r| r.edge == parts[1]).unwrap();
            uses.splice(i..=i, notch);
        })
        .unwrap();
        d
    }

    #[test]
    fn two_rails_with_a_notch_across_the_middle_latitude() {
        // With the spline going away the gap alone blocks this proof.
        // On the returning sheet the public check must still find a
        // crossing at mid-latitude, beyond the back of the notch.
        for sign in [-1., 1.] {
            check_both(notch(sign), 1e-5, false, sign);
        }
    }

    #[test]
    fn a_refused_batch_does_not_spend_the_other_share() {
        let mut budget = Budget::new(2 * WORK);
        assert!(
            limited(&mut budget, |share| {
                share.charge(WORK - 1).ok()?;
                share.charge(4096).ok()
            })
            .is_none()
        );
        assert_eq!(budget.remaining(), WORK);
        assert!(limited(&mut budget, |_| Some(())).is_none());
        assert_eq!(budget.remaining(), WORK);
        budget.charge(WORK).unwrap();
    }

    /// A stop set while the controls are read comes out of the scan as a stop, with the work done.
    #[test]
    fn a_stop_in_the_middle_of_the_scan_is_a_stop() {
        let (body, _) = sheets(-1.);
        let mut faces = body.faces();
        let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
        for (a, b) in [(a, b), (b, a)] {
            let (stop, mut budget) = (Stop::new(), Budget::new(2 * WORK));
            // as `prove`, but the stop is set when the second row of controls is reached
            let mut poll = |row| {
                if row == 1 {
                    stop.set();
                }
                stop.check().ok()
            };
            let got = super::super::scan(&mut budget, &stop, |share| {
                limited(share, |share| {
                    bound([a, b], 1e-5, 1e-5, share, &stop, &mut poll)
                })
            });
            assert!(matches!(got, Err(crate::cross::Halt::Cancelled)));
            assert!((1..242).contains(&budget.charged()), "{}", budget.charged());
        }
    }

    /// The last 35 of the 242 units are the trim search's. With 207 it is reached with none left, and
    /// is not begun then; with 208 to 241 it ends with the payer.
    #[test]
    fn the_trim_search_ends_where_the_payer_does() {
        let (body, _) = sheets(-1.);
        let mut faces = body.faces();
        let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
        for left in [206, 207, 208, 240, 241, 242] {
            let mut budget = Budget::within(2 * WORK, left);
            let got = prove(a, b, 1e-5, 1e-5, &mut budget, &Stop::new()).is_some();
            assert_eq!(got, left == 242, "{left}");
            assert_eq!(budget.pays(0), got, "{left}");
            // the one unit that was refused is the only one over
            assert_eq!(budget.charged(), if got { left } else { left + 1 });
        }
        // the share as the trim search finds it, its payer with 207 and with 208
        for (left, begun) in [(207, false), (208, true)] {
            let mut budget = Budget::within(2 * WORK, left);
            let mut searched = false;
            let got = limited(&mut budget, |share| {
                share.charge(207).ok()?;
                crate::gaps::on_part(share, |own| {
                    searched = true;
                    own.charge(1).ok()
                })
            });
            assert_eq!((searched, got.is_some()), (begun, begun), "{left}");
        }
    }

    /// A grant whose payer has less than it says ends where the payer does, and says so.
    #[test]
    fn a_payer_with_less_than_the_grant_is_asked() {
        let (body, _) = sheets(-1.);
        let mut faces = body.faces();
        let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
        let ask = |budget: &mut Budget| prove(a, b, 1e-5, 1e-5, budget, &Stop::new()).is_some();
        let mut whole = Budget::new(2 * WORK);
        assert!(ask(&mut whole));
        let need = whole.charged();
        let mut exact = Budget::within(2 * WORK, need);
        assert!(ask(&mut exact) && exact.charge(0).is_ok());
        for left in [0, 1, need / 2, need - 1] {
            let mut short = Budget::within(2 * WORK, left);
            assert!(!ask(&mut short), "{left} of {need}");
            assert!(short.charge(0).is_err(), "{left} of {need}");
        }
    }

    #[test]
    fn a_meridian_may_be_followed_by_a_real_crossing() {
        for sign in [-1., 1.] {
            let (body, _) = sheets(sign);
            let mut faces = body.faces();
            let a = faces.next().unwrap();
            let b = faces.next().unwrap();
            let stop = Stop::new();
            for (a, b) in [(a, b), (b, a)] {
                let test = |budget: &mut Budget, stop: &Stop| prove(a, b, 1e-5, 1e-5, budget, stop);
                let mut used = Budget::unlimited();
                assert_eq!(test(&mut used, &stop).is_some(), sign < 0.);
                if sign < 0. {
                    let mut short = Budget::new(used.used() - 1);
                    assert!(test(&mut short, &stop).is_none());
                }
                assert!(test(&mut Budget::new(0), &stop).is_none());
                let cancel = Stop::new();
                cancel.set();
                assert!(test(&mut Budget::unlimited(), &cancel).is_none());
            }
            check_public(&body, sign);
        }
    }

    fn check_public(body: &Brep, sign: f64) {
        let stop = Stop::new();
        let doc = Document::with_resolution(body.resolution());
        let found = crate::faces_cross(
            body,
            &mut Cx::new(
                &doc,
                &Settings::new(),
                &mut Scratch::default(),
                &stop,
                &NoTrace,
            ),
        )
        .unwrap();
        if sign > 0. {
            assert!(
                found
                    .list
                    .iter()
                    .any(|e| matches!(e, crate::Finding::FacesCross { .. })),
                "{found:?}"
            );
        } else {
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{found:?}"
            );
        }
    }
}

// A 45 degree toroidal sector and a tangent straight extension.
// The extension carries the meridian along fifty degree-seven spans.
#[test]
fn tangent_sector_on_a_closed_solid() {
    let doc = scx_brep::Document::default();
    let body = scx_record::decode(
        include_bytes!("../../../tests/data/tangent_sector.scxr"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!(body.faces().len(), 7);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
    let mut plain = scx_brep::op::PlainCx::new();
    let result = crate::check(&body, &mut plain.cx(&doc), crate::Scope::Full).unwrap();
    assert!(result.is_proved(), "{result:?}");
}
