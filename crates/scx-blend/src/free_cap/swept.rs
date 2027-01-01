// Written for solidcorex. Apache-2.0.
//! The end of a blend whose supports run on, tangent, over *curved* side edges into faces that bend
//! away from the ball ([`FallsAway`], row `PF13441`): a pyramid's ridge below a disc round it, the joints
//! between the two rounded before. The rounds there touch the walls along arcs of ellipses.
//!
//! **The surface.** Each rail ends where its support does, on the side edge, as at straight ones. Lines
//! from one side edge to the other, all along the chord between the two rails' ends, sweep the end. Where the
//! side edges are lines that is the plane they span; where they are curves alike either side of the ridge it is
//! the surface one of them sweeps along the chord, which holds the other. No plane does: the one on the
//! edges' tangents leaves a sliver of each wall, and the one through the rails' ends cuts the faces beyond.
//!
//! **Alike** is proved, not sampled: both side edges are read by chords they are proved to keep to
//! ([`Bow`]), and looked at along the swept lines the two chord paths are compared at every corner of
//! either. Side edges that differ by more than the accuracy get no cap, and the end is refused as before.
//!
//! **Clear of the body.** The end lies between the two walls, so a face is clear of it that lies on the far
//! side of one of them, or off the box about it ([`Footprint`], with the end's rise off the tangents' plane).
//! The faces the walls run on into touch them along the side edges, each to within its own accuracy: past a
//! wall such a face is read as it stands, without that accuracy counted against it once more.

use super::{
    ALONG, Bow, FallsAway, Footprint, Halt, Meter, into_support, leaving, outward_at, side_edges,
};
use crate::corner::{self, Cap, Spoke, SpokeKind};
use crate::{Bend, Plan};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

/// Halvings of a side edge's interval to the point a rail meets it at: past the last bit of its parameter.
const HALVINGS: usize = 64;

/// A side edge up to the rail's end on it.
struct Side {
    spoke: Spoke,
    /// The unit direction into its wall, square to the blend's edge.
    into: Vec3,
    /// Its points from the vertex to the rail's end.
    bow: Bow,
    /// The whole edge's curve and interval.
    curve: Curve,
    over: Extent1d,
}

/// The cap at `v` on the surface swept between the two side edges. `None` where a rail does not end on its
/// side edge, the two edges are not alike along the swept lines, or a face of the body is not proved clear.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(super) fn cap(
    body: &Brep,
    plan: &Plan,
    (v, e, bend): (VertexId, EdgeId, Bend),
    supports: [FaceId; 2],
    at: &FallsAway,
    meter: &mut Meter<'_>,
) -> Result<Option<Cap>, Halt> {
    let tol = body.resolution().approx().mm();
    // what is read of the star and the supports here [`FallsAway::at`] has paid for
    let Some((run, _)) = corner::planned_of(plan, e).and_then(|p| p.run_ending(e, v)) else {
        return Ok(None);
    };
    let faces = run.faces();
    let (Some(edge), Some(point), Some(out), Some(nexts)) = (
        body.edge(e),
        body.vertex(v).map(scx_brep::Vertex::point),
        leaving(body, e, v).map(|d| -d),
        side_edges(body, v, e, faces),
    ) else {
        return Ok(None);
    };
    if !faces.iter().all(|f| supports.contains(f)) {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let Some(rate) = corner::straight_rate(curve, *interval, tol) else {
        return Ok(None);
    };
    let t0 = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    let mut sides = Vec::with_capacity(2);
    for ((support, face), (next, _)) in run.blend().supports().iter().zip(faces).zip(nexts) {
        let rail = |t: f64| support.surface().point(support.rail().point(t));
        let Some(into) = into_support(body, face, e, v) else {
            return Ok(None);
        };
        let wide = (rail(t0) - point).dot(into);
        let (Some(g), Some(at)) = (body.edge(next), body.vertex(v)) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return Ok(None);
        };
        let Some(to) = reached(g, at, into, wide, tol, meter)? else {
            return Ok(None);
        };
        let met = to.point;
        let Some(t) = corner::station_on(rail, (met, out), t0, rate, tol) else {
            return Ok(None);
        };
        let foot = rail(t);
        if (foot - met).length() > tol {
            return Ok(None);
        }
        let Some(mut bow) = Bow::along(curve, to.piece, 0.125 * tol, meter)? else {
            return Ok(None);
        };
        meter.scan(bow.points.len())?;
        if let (Some(a), Some(b)) = (bow.points.first(), bow.points.last())
            && (*b - point).length() < (*a - point).length()
        {
            bow.points.reverse();
        }
        sides.push(Side {
            spoke: Spoke {
                face,
                foot,
                t,
                next,
                kind: if to.whole {
                    SpokeKind::Whole
                } else {
                    SpokeKind::Split
                },
            },
            into,
            bow,
            curve: curve.clone(),
            over: *interval,
        });
    }
    let Ok([a, b]) = <[Side; 2]>::try_from(sides) else {
        return Ok(None);
    };
    let chord = b.spoke.foot - a.spoke.foot;
    let Some(along) = chord.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return Ok(None);
    };
    if !alike(point, along, [&a, &b], tol, meter)? {
        return Ok(None);
    }
    if !clear(body, (v, bend), [&a, &b], (at.normal, along), meter)? {
        return Ok(None);
    }
    // the sweep copies the side edge's points and knots twice over
    if let Curve::Nurbs(n) = &a.curve {
        meter.scan(4 * n.points().len())?;
    }
    let Some(plane) = swept(&a, chord) else {
        return Ok(None);
    };
    // the surface's own side at the vertex: the solid lies beyond the end where the blend cuts away
    let n = match bend {
        Bend::Concave => at.normal,
        Bend::Convex => -at.normal,
    };
    let Surface::Nurbs(net) = &plane else {
        return Ok(None);
    };
    let d = net.domain();
    let own = plane
        .normal(d.mid(), [scx_nurbs::Approach::Above; 2])
        .map(|m| m.as_vec().dot(n));
    let Some(own) = own.filter(|x| x.abs() > ALONG) else {
        return Ok(None);
    };
    let Some(f0) = body.face(a.spoke.face) else {
        return Ok(None);
    };
    let [front, back] = f0.record().sides;
    let solid = f0.shell(FaceSide::Front).region().is_solid();
    Ok(Some(Cap {
        vertex: v,
        edge: e,
        point,
        spokes: [a.spoke, b.spoke],
        plane,
        on: None,
        tilted: true,
        beside: None,
        wall: None,
        sides: if solid == (own > 0.0) {
            [back, front]
        } else {
            [front, back]
        },
        retried: Vec::new(),
    }))
}

/// A place on a side edge out from the blend's end.
pub(super) struct Reached {
    pub(super) point: Point3,
    /// The unit direction the edge leaves that place in, away from the blend's end.
    pub(super) tangent: Vec3,
    /// The edge's parameters from the blend's end to there.
    piece: Extent1d,
    /// Whether that is the whole edge.
    whole: bool,
}

/// Where the side edge `g` from `at` stands `wide` off the blend's edge along `into`. `None` where it
/// ends short of that. That the edge comes to that width there first is for [`alike`], which declines
/// one that turns back.
pub(super) fn reached(
    g: scx_brep::Edge<'_>,
    at: scx_brep::Vertex<'_>,
    into: Vec3,
    wide: f64,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Reached>, Halt> {
    let EdgeShape::Curve { curve, interval } = g.shape() else {
        return Ok(None);
    };
    if g.start().id() == g.end().id() {
        return Ok(None);
    }
    let (from, far) = if g.start().id() == at.id() {
        (interval.min(), interval.max())
    } else {
        (interval.max(), interval.min())
    };
    let off = |t: f64| (curve.point(t) - at.point()).dot(into) - wide;
    meter.unit()?;
    let end = off(far);
    let whole = end.abs() <= tol;
    if !(whole || end > 0.0) {
        return Ok(None);
    }
    let to = if whole {
        far
    } else {
        let (mut near, mut past) = (from, far);
        for _ in 0..HALVINGS {
            meter.unit()?;
            let m = near.midpoint(past);
            if off(m) > 0.0 {
                past = m;
            } else {
                near = m;
            }
        }
        near.midpoint(past)
    };
    meter.unit()?;
    // at the curve's upper end the piece before it is the only one
    let side = if to >= interval.max() {
        scx_nurbs::Approach::Below
    } else {
        scx_nurbs::Approach::Above
    };
    let (Some(piece), Some(tangent)) = (
        Extent1d::new(from.min(to), from.max(to)).filter(|x| x.length() > 0.0),
        curve
            .tangent_dir(to, side)
            .map(scx_num::math::UnitVec3::as_vec),
    ) else {
        return Ok(None);
    };
    Ok(Some(Reached {
        point: curve.point(to),
        tangent: if far > from { tangent } else { -tangent },
        piece,
        whole,
    }))
}

/// Whether the two side edges from `o`, looked at along the swept lines `along`, are one curve to
/// within `tol`: each a path that runs away from `o` without turning back, and the two apart by no more
/// than that at any corner of either, with what each may stray from its chords.
fn alike(
    o: Point3,
    along: Vec3,
    [a, b]: [&Side; 2],
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let across = |w: Vec3| w - along * w.dot(along);
    // square to the blend's edge, so that how far a path is out along it is how far it is into its wall
    let Some(away) = across(a.into + b.into)
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(false);
    };
    let up = along.cross(away);
    let mut paths = Vec::with_capacity(2);
    for s in [a, b] {
        meter.scan(s.bow.points.len())?;
        let path: Vec<[f64; 2]> = s
            .bow
            .points
            .iter()
            .map(|&p| [(p - o).dot(away), (p - o).dot(up)])
            .collect();
        // the chords' shared ends are read once for each, apart by rounding
        let on = |(w, next): (&[f64; 2], &[f64; 2])| w[0] <= next[0] + 1e-3 * tol;
        if !path.iter().zip(path.iter().skip(1)).all(on) {
            return Ok(false);
        }
        paths.push(path);
    }
    let [Some(p), Some(q)] = [paths.first(), paths.get(1)] else {
        return Ok(false);
    };
    let room = tol - a.bow.sag - b.bow.sag;
    Ok(near(p, q, room, meter)? && near(q, p, room, meter)?)
}

/// Whether each corner of the path `p` stands within `room` of the path `q` at the same distance out, both
/// in order of that distance; past `q`'s ends, of its end.
fn near(p: &[[f64; 2]], q: &[[f64; 2]], room: f64, meter: &mut Meter<'_>) -> Result<bool, Halt> {
    meter.scan(p.len() + q.len())?;
    let mut k = 0;
    for &[x, y] in p {
        while q.get(k + 1).is_some_and(|w| w[0] < x) {
            k += 1;
        }
        let Some(&lo) = q.get(k) else {
            return Ok(false);
        };
        let hi = q.get(k + 1).copied().unwrap_or(lo);
        let share = if hi[0] > lo[0] {
            ((x - lo[0]) / (hi[0] - lo[0])).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (at, up) = (
            lo[0] + share * (hi[0] - lo[0]),
            lo[1] + share * (hi[1] - lo[1]),
        );
        // the first corner past the end is read against the end itself
        if scx_num::fmath::hypot(x - at, y - up) > room {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The surface the side edge `a` sweeps along `chord`, a tenth past both its ends.
fn swept(a: &Side, chord: Vec3) -> Option<Surface> {
    let section = a.curve.nurbs_over(a.over).ok()?;
    let line = Curve::Line(Line::new(Point3::ORIGIN, chord).ok()?);
    let along = line.nurbs_over(Extent1d::new(-0.1, 1.1)?).ok()?;
    let net = NurbsSurface::translational(&section, &along).ok()?;
    Some(Surface::Nurbs(net.into()))
}

/// Whether every face near the end is proved clear of it: past one of the two walls, or off the region
/// between them the end lies in.
fn clear(
    body: &Brep,
    (v, bend): (VertexId, Bend),
    sides: [&Side; 2],
    (normal, along): (Vec3, Vec3),
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let tol = body.resolution().approx().mm();
    let Some(o) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    let sag = sides.iter().map(|s| s.bow.sag).fold(0.0, f64::max);
    meter.scan(sides.iter().map(|s| s.bow.points.len()).sum())?;
    let points: Vec<Point3> = [o]
        .into_iter()
        .chain(sides.iter().flat_map(|s| s.bow.points.iter().copied()))
        .chain(sides.iter().map(|s| s.spoke.foot))
        .collect();
    let along_of = |m: Vec3| {
        points
            .iter()
            .map(|&q| super::reach_along(m, q, o))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(x.lo), hi.max(x.hi)]
            })
    };
    // into the region: off each wall, and back from the chord between the rails' ends
    let mut into = Vec::with_capacity(3);
    for s in sides {
        let Some(n) = outward_at(body, s.spoke.face, v) else {
            return Ok(false);
        };
        into.push(match bend {
            Bend::Convex => -n,
            Bend::Concave => n,
        });
    }
    let Some(back) = along.cross(normal).normalized() else {
        return Ok(false);
    };
    let back = back.as_vec();
    let Some(edge) = sides.first().map(|s| s.spoke.foot - o) else {
        return Ok(false);
    };
    into.push(if back.dot(edge) > 0.0 { -back } else { back });
    let mut walls = Vec::with_capacity(3);
    for m in into {
        meter.scan(points.len())?;
        let [least, _] = along_of(m);
        walls.push((m, (Ivl::from(least) + Ivl::from(tol) - Ivl::from(sag)).lo));
    }
    meter.scan(points.len())?;
    let [lo, hi] = along_of(normal);
    meter.scan(points.len())?;
    let reach = points.iter().map(|&q| (q - o).length()).fold(0.0, f64::max) + sag;
    let Some(bx) = Extent3d::hull(points).and_then(|b| b.expanded(tol + sag)) else {
        return Ok(false);
    };
    let region = Footprint {
        o,
        n: normal,
        sides: walls,
        bx,
        reach,
        tol,
        rise: [lo - sag, hi + sag],
        walls: sides.map(|s| s.spoke.face).to_vec(),
        chords: sides.iter().map(|s| s.bow.points.len()).sum(),
    };
    region.clear(body, meter)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::{Halt, Meter, near};
    use crate::{BlendAsk, Size};
    use core::f64::consts::{PI, TAU};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath::{atan, cos, sin};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Corner, Region, Segment};
    use scx_surface::blend::Section;
    use scx_taper::{Span, Taper};

    fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }
    }

    /// A five-sided pyramid, its corners on a circle of 24 and its tip at 36, with a disc of 17 round it from 10
    /// to 14, the two short curved joints at the ridge over x rounded by 0.5: the body, that ridge below the
    /// disc, its upper vertex and its faces.
    fn below_a_disc() -> (Brep, EdgeId, VertexId, [FaceId; 2]) {
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let p = |i: u32| {
            let a = TAU / 5.0 * f64::from(i % 5);
            Point2::new(24.0 * cos(a), 24.0 * sin(a))
        };
        let sides = (0..5).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let taper = Taper::new(atan(24.0 * cos(PI / 5.0) / 36.0), Corner::Extend);
        let span = Span::new(mm(0.0), mm(35.0));
        let post = scx_taper::extrude(&region, &at(0.0), span, taper, &mut cx);
        let post = post.unwrap().body;
        let disc = scx_make::cylinder(&at(10.0), mm(17.0), mm(4.0), &mut cx);
        let join = scx_boolean::BooleanOp::Union;
        let b = scx_boolean::boolean(&post, &disc.unwrap().body, join, &mut cx);
        let b = b.unwrap().body;
        let mid = |e: scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => e.start().point(),
        };
        let short = |p: Point3| p.x > 0.0 && p.y.abs() < 2.0 && p.z > 10.0 + 1e-6 && p.z < 10.49;
        let joints: Vec<EdgeId> = b
            .edges()
            .filter(|&e| short(mid(e)))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(joints.len(), 2);
        let b = crate::blend(&b, &[round(joints, 0.5)], &mut cx)
            .unwrap()
            .done
            .body;
        let ridge = |p: Point3| p.x > 0.0 && p.y.abs() < 1e-9 && p.z > 1.0 && p.z < 9.0;
        let e = b.edges().find(|&e| ridge(mid(e))).unwrap();
        let ends = [e.start(), e.end()];
        let v = ends.into_iter().find(|v| v.point().z > 5.0).unwrap().id();
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let e = e.id();
        (b, e, v, faces.try_into().unwrap())
    }

    /// The end below the disc is found on the body and its spline copy, with the faces either way round. Every
    /// short grant runs out, and a stop stops it at the start and on the way.
    #[test]
    fn the_swept_end_is_paid_for_and_stops() {
        let (b, e, v, faces) = below_a_disc();
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (b, net) in [(&b, false), (&twin, true)] {
            let tol = b.resolution().approx();
            let (mut free, stop) = (Budget::unlimited(), Stop::new());
            let plan = crate::plan::plan(b, &[round(vec![e], 0.3)], tol, &mut free, &stop);
            let plan = plan.unwrap();
            for faces in [faces, [faces[1], faces[0]]] {
                let read = |budget: &mut Budget, stop: &Stop| {
                    let mut meter = Meter { budget, stop };
                    super::super::falling_away(b, &plan, (v, e), faces, &mut meter)
                };
                let mut whole = Budget::unlimited();
                let cap = read(&mut whole, &stop).unwrap().unwrap();
                assert!(matches!(cap.plane, scx_surface::Surface::Nurbs(_)));
                let whole = whole.used();
                assert!(read(&mut Budget::new(whole), &stop).unwrap().is_some());
                let set = Stop::new();
                set.set();
                for grant in (0..64).map(|k| whole * k / 64).chain([whole - 1]) {
                    let short = read(&mut Budget::new(grant), &stop);
                    let spent = matches!(short, Err(Halt::Exhausted(_)));
                    assert!(spent, "{net}, {grant} of {whole}");
                    let stopped = read(&mut Budget::new(grant), &set);
                    assert!(matches!(stopped, Err(Halt::Stopped)), "{net}, {grant}");
                }
                for units in (1..8).map(|k| whole * k / 8) {
                    let mut budget = Budget::unlimited();
                    let got = crate::trace::stops_after(units, |stop| read(&mut budget, stop));
                    assert!(
                        matches!(got, Err(Halt::Stopped)),
                        "{net}, {units} of {whole}"
                    );
                }
            }
        }
    }

    fn asked(p: &[[f64; 2]], q: &[[f64; 2]], room: f64, grant: u64) -> Result<bool, Halt> {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut meter = Meter {
            budget: &mut budget,
            stop: &stop,
        };
        near(p, q, room, &mut meter)
    }

    /// Paths cut at other places are one path where they run together, and not where one leaves the other
    /// between its own corners, runs on past its end by more than the room, or starts beside it.
    #[test]
    fn paths_are_alike_whatever_corners_they_are_cut_at() {
        let bend = |x: f64| [x, 0.1 * x];
        let p = [0.0, 0.3, 1.0].map(bend);
        let q = [0.0, 0.5, 0.7, 1.0].map(bend);
        let both = |p: &[[f64; 2]], q: &[[f64; 2]], room: f64| {
            asked(p, q, room, 100).unwrap() && asked(q, p, room, 100).unwrap()
        };
        assert!(both(&p, &q, 1e-9));
        let mut off = q;
        off[1][1] += 1e-3;
        assert!(!both(&p, &off, 0.9e-3));
        assert!(both(&p, &off, 1.1e-3));
        let long = [0.0, 0.3, 1.01].map(bend);
        assert!(!both(&p, &long, 1e-3));
        let beside = [0.0, 1.0].map(|x| [x, 0.1 * x + 1e-3]);
        assert!(!both(&p, &beside, 0.9e-3));
    }

    /// The walk is paid before it is made: the blocks its corners fill, no less.
    #[test]
    fn a_long_walk_is_paid_by_its_corners() {
        let path: Vec<[f64; 2]> = (0..2048).map(|i| [f64::from(i), 0.0]).collect();
        assert_eq!(asked(&path, &path, 1e-9, 16), Ok(true));
        assert!(matches!(
            asked(&path, &path, 1e-9, 15),
            Err(Halt::Exhausted(_))
        ));
    }
}
