// Written for solidcorex. Apache-2.0.
//! The edge that two sides of a round bar share, read on the body an edit made.
//! A net has no one plane to say beforehand where that edge goes: it can part
//! from the other side at the caps and meet it between them, or the other way
//! about, by less than any measure of how flat the net is. So the edge itself
//! is held against the wall, over all its length and at its two ends.

use super::super::{BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, scan};
use super::{Flats, Round, Run, bounds, comes_back, rounds, run, wall};
use crate::direct::{Request, topology};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeId, EdgeShape, Face, Use, Vertex};
use scx_curve::Curve;
use scx_local::Motion;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Cylinder;

/// An edge of a bar that an edit may take out of the wall.
pub(in crate::direct) struct Shared<'a> {
    pair: [FaceId; 2],
    round: Round,
    run: Run<'a>,
    /// The other edges the two sides share.
    others: BTreeSet<EdgeId>,
}

/// The edges between two sides of a bar, planes or nets, that an edit of `faces`
/// can move, as long as they stand in the wall.
pub(in crate::direct) fn of<'a>(
    b: &'a Brep,
    faces: &[FaceId],
    searches: Option<&super::Searches>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Shared<'a>>, OffsetError> {
    let round = |f: Face<'_>| matches!(f.surface(), Surface::Cylinder(_) | Surface::Nurbs(_));
    if !b.faces().any(round) {
        return Ok(Vec::new());
    }
    let empty = searches.map(|s| &s.no_shared);
    Ok(super::search(cx, budget, empty, |tick| {
        let shared = find(b, faces, tick)?;
        Some((!shared.is_empty()).then_some(shared))
    })?
    .unwrap_or_default())
}

fn find<'a>(
    b: &'a Brep,
    faces: &[FaceId],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Shared<'a>>> {
    let zone = b.resolution().zone().mm();
    let mut near = BTreeSet::new();
    for f in faces.iter().filter_map(|&id| b.face(id)) {
        for u in f.uses() {
            tick()?;
            for v in [u.edge().start(), u.edge().end()] {
                near.extend(v.edges().map(Edge::id));
            }
        }
    }
    let side = |id: FaceId| {
        b.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
    };
    let between = |e: Edge<'_>| -> Option<[FaceId; 2]> {
        let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let &[i, j] = on.as_slice() else { return None };
        (i != j).then_some([i.min(j), i.max(j)])
    };
    let mut flats = None;
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for id in near {
        tick()?;
        let edge = b.edge(id)?;
        let Some(pair) = between(edge).filter(|pair| pair.iter().all(|&f| side(f))) else {
            continue;
        };
        let whole = run(b, edge, tick)?;
        if !seen.insert(whole.id) {
            continue;
        }
        if flats.is_none() {
            flats = Some(Flats::of(b, tick)?);
        }
        for round in rounds(b, pair, flats.as_ref()?, tick)? {
            let (o, z) = (round.at.origin(), round.at.z().as_vec());
            // A side of the bar, not an end. A net may lean as it likes.
            let end = |id: &FaceId| {
                b.face(*id)
                    .and_then(outward_plane)
                    .is_some_and(|(_, n)| !super::beside(n, z))
            };
            if pair.iter().any(|f| round.patches.contains(f) || end(f)) {
                continue;
            }
            let of_the_bar = whole.ends.iter().all(|v| {
                let on = v.edges().flat_map(|e| e.fins().map(|f| f.face));
                let on = on.filter(|f| !pair.contains(f)).collect();
                z.cross(v.point() - o).length() - round.r <= zone && bounds(b, &round, &on)
            });
            if !of_the_bar {
                continue;
            }
            let mut others = BTreeSet::new();
            for e in b.face(pair[0])?.uses().map(Use::edge) {
                if between(e) == Some(pair) && run(b, e, tick)?.id != whole.id {
                    others.insert(e.id());
                }
            }
            let (id, ends) = (whole.id, whole.ends);
            out.push(Shared {
                pair,
                round,
                run: Run { id, ends },
                others,
            });
        }
    }
    Some(out)
}

/// Refuse the body `made` of `b` by the edit `request` of `faces` where an edge of `shared`
/// is not held to stand in the wall, and the wall may come back there. Half the
/// resolution further out it stands on the wall.
pub(in crate::direct) fn stays(
    shared: &[Shared<'_>],
    b: &Brep,
    (faces, request): (&[FaceId], Request<'_>),
    made: &Done<Moved>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    for it in shared {
        let clear = scan(cx, budget, |tick| {
            holds(it, b, (faces, request), made, tick)
        })?;
        if clear != Some(true) {
            return Err(topology(&it.pair));
        }
    }
    Ok(())
}

/// The cylinders that the patches of `round` in `b` lie on after the edit, each from
/// its own before it: those of one wall may differ by the resolution. One that is
/// sent to another analytic surface is a wall no more. The edit says it, not the
/// first patch that can be read: a patch that stays keeps its cylinder, and one
/// that is moved takes it along. None where a patch is sent to a net that is not
/// read as a round wall, so that nothing is known of it.
fn walls(
    b: &Brep,
    round: &Round,
    (faces, request): (&[FaceId], Request<'_>),
    made: &Done<Moved>,
) -> Option<Vec<(Frame, f64)>> {
    let zone = b.resolution().zone().mm();
    let rigid = |old: (Frame, f64), by: &Affine| {
        let c = Cylinder::new(old.0, Length::from_mm(old.1), Sense::Forward).ok()?;
        match Surface::Cylinder(c).transformed(by).ok()?.0 {
            Surface::Cylinder(c) => Some((*c.frame(), c.radius().mm())),
            _ => None,
        }
    };
    let mut out = Vec::new();
    for &id in &round.patches {
        // As `rounds` read it.
        let old = wall(b, b.face(id)?, false, zone)?;
        let to = match request {
            _ if !faces.contains(&id) => old,
            // An outer wall faces away from its axis.
            Request::Motion(Motion::Offset(d)) => (old.0, old.1 + d.mm()),
            Request::Motion(by) => rigid(old, &by.rigid()?)?,
            Request::Supports(with) => match &with.iter().find(|w| w.0 == id)?.1 {
                Surface::Cylinder(c) => (*c.frame(), c.radius().mm()),
                Surface::Nurbs(_) => {
                    let now = made.changes.faces.kept(id);
                    if now.is_empty() {
                        return None;
                    }
                    for f in now {
                        out.push(wall(&made.body, made.body.face(f)?, false, zone)?);
                    }
                    continue;
                }
                _ => continue,
            },
        };
        out.push(to);
    }
    Some(out)
}

fn holds(
    it: &Shared<'_>,
    b: &Brep,
    edit: (&[FaceId], Request<'_>),
    made: &Done<Moved>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let (body, kept) = (&made.body, &made.changes.faces);
    let zone = b.resolution().zone().mm();
    let walls = walls(b, &it.round, edit, made);
    let [mine, next] = it.pair.map(|f| kept.kept(f));
    let others: BTreeSet<EdgeId> = (it.others.iter())
        .flat_map(|&e| made.changes.edges.kept(e))
        .collect();
    let mine = mine.iter().filter_map(|&f| body.face(f));
    for e in mine.flat_map(|f| f.uses().map(Use::edge)) {
        tick()?;
        if others.contains(&e.id()) || !e.fins().any(|f| next.contains(&f.face)) {
            continue;
        }
        // Where the patches come to lie on different cylinders, which of them runs on
        // to the edge is not known: it has to stand in all.
        let mut stands = walls.is_some();
        for &at in walls.iter().flatten() {
            stands = stands && within(e, at, 0.5 * zone, tick)?;
        }
        if !stands {
            let flats = Flats::of(b, tick)?;
            let back = comes_back(b, &it.round, it.pair, &it.run, &flats, tick);
            return Some(back == Some(false));
        }
    }
    Some(true)
}

/// Whether all of `e`, and what it and its ends may be off by, is enclosed in the
/// cylinder about `at` of radius `r` and `spare` more.
fn within(
    e: Edge<'_>,
    (at, r): (Frame, f64),
    spare: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    // The square of the furthest that something off by `off` may stand out.
    let limit = |off: f64| {
        let l = Ivl::from(r) + Ivl::from(spare) - Ivl::from(off);
        (l.lo > 0.).then(|| (l * l).lo)
    };
    let corner = |v: Vertex<'_>| {
        let off = v.accuracy().map_or(0., |a| a.acc.length().mm());
        let (p, o) = (v.point(), at.origin());
        let from = Vec3::new(
            Ivl::from(p.x) - Ivl::from(o.x),
            Ivl::from(p.y) - Ivl::from(o.y),
            Ivl::from(p.z) - Ivl::from(o.z),
        );
        limit(off).is_some_and(|most| across(&at, from).hi <= most)
    };
    if ![e.start(), e.end()].into_iter().all(corner) {
        return Some(false);
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Some(true);
    };
    let Some(most) = limit(e.accuracy().map_or(0., |a| a.acc.length().mm())) else {
        return Some(false);
    };
    runs_within(curve, *interval, &at, most, tick)
}

/// The square of the distance from the axis of `at` of a point that is `from` its
/// origin. It is read off the stored axis alone: a frame's X and Y may lean towards it
/// by a rounding, which far along the axis is more than the distances told apart here.
fn across(at: &Frame, from: Vec3<Ivl>) -> Ivl {
    let [x, y, z] = at.z().as_vec().to_array().map(Ivl::from);
    let square = |[a, b, c]: [Ivl; 3]| a.square() + b.square() + c.square();
    let off = [
        from.y * z - from.z * y,
        from.z * x - from.x * z,
        from.x * y - from.y * x,
    ];
    square(off) / square([x, y, z])
}

/// Whether the square of the distance from the axis of `at` is proved no more than
/// `most` all along the stored `curve` over `interval`. No other curve is made of
/// it: far from the origin a net cut to the interval, or a point rounded, stands
/// off the stored one by more than the distances told apart here.
fn runs_within(
    curve: &Curve,
    interval: Extent1d,
    at: &Frame,
    most: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    // An edge that needs more pieces than this runs along the limit itself.
    const PIECES: usize = 4096;
    let o = at.origin();
    // A line stands furthest out at an end of it.
    if let Curve::Line(_) = curve {
        let mut ends = [interval.min(), interval.max()].into_iter();
        return Some(ends.all(|t| across(at, curve.point_about(Ivl::from(t), o)).hi <= most));
    }
    let range = |a: f64, c: f64| match curve {
        Curve::Nurbs(net) => net.axis_sq_range(a, c, o, at.z().as_vec()),
        _ => Some(across(at, curve.point_about(Ivl::new(a, c), o))),
    };
    let mut left = vec![(interval.min(), interval.max())];
    let mut pieces = 0;
    while let Some((a, c)) = left.pop() {
        tick()?;
        pieces += 1;
        let Some(range) = range(a, c) else {
            return Some(false);
        };
        if range.hi <= most {
            continue;
        }
        let mid = a + 0.5 * (c - a);
        // Not a number is no distance either.
        if range.lo > most || !range.is_finite() || pieces > PIECES || !(a < mid && mid < c) {
            return Some(false);
        }
        left.extend([(mid, c), (a, mid)]);
    }
    Some(true)
}

/// Far from the origin the coordinates step by more than the resolution. A curve cut to its
/// edge's interval, or a point of it, is rounded there; the stored curve isn't (review 1321B).
#[test]
#[allow(clippy::unwrap_used)]
fn an_edge_far_from_the_origin_is_read_as_it_is_stored() {
    use scx_curve::Line;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    for h in [0., 137_438_953_472., 274_877_906_944.] {
        // 2^-14: the step of the coordinates at 2^38, the last of these.
        let u = 1. / 16_384.;
        let at = Frame::new(Point3::new(h, 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let most = (11. + 1e-5) * (11. + 1e-5);
        let reads = |curve: &Curve, a: f64, c: f64| {
            let over = Extent1d::new(a, c).unwrap();
            runs_within(curve, over, &at, most, &mut || Some(())).unwrap()
        };
        let net = |offs: &[f64]| {
            let points = offs.iter().zip([-8.5, 8.5, 25.5]);
            let points = points.map(|(k, z)| [h + 11. + u * k, 0., z]).collect();
            let p = offs.len() - 1;
            let knots = [vec![0.; p + 1], vec![1.; p + 1]].concat();
            let net = NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(std::sync::Arc::new(net))
        };
        // 11 + u / 4 at a quarter; both ends are 2 u inside.
        assert!(!reads(&net(&[-2., 7., -20.]), 0., 0.5), "{h}");
        assert!(reads(&net(&[-2., 1., -20.]), 0., 0.5), "{h}");
        assert!(!reads(&net(&[0., 1.]), 0., 0.3), "{h}");
        assert!(reads(&net(&[0., -1.]), 0., 0.3), "{h}");
        let line = |k: f64| {
            let from = Point3::new(h + 11., 0., -8.5);
            Curve::Line(Line::new(from, Vec3::new(k * u, 0., 17.)).unwrap())
        };
        assert!(!reads(&line(0.375), 0., 1.), "{h}");
        assert!(reads(&line(-0.375), 0., 1.), "{h}");
    }
}

/// A frame's X may lean towards its axis by a rounding: seen from an origin 2^34 below, by
/// 3e-5 (review 1322J). The distance is the axis's own, whichever way X leans.
#[test]
#[allow(clippy::unwrap_used)]
fn an_edge_is_read_from_the_axis_and_not_from_the_frame_across_it() {
    use scx_curve::Line;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let most = (11. + 5e-6) * (11. + 5e-6);
    for lean in [0., 1., -1.] {
        let x = Vec3::new(1., 0., lean / 562_949_953_421_312.);
        let at = Frame::from_axes(Point3::new(0., 0., -17_179_869_184.), x, Vec3::Z).unwrap();
        // What the two ends of an edge 17 long stand past 11, and whether it is held.
        for (from, to, held) in [
            (2e-5, 2e-5, false),
            (0., 2e-5, false),
            (2e-5, 0., false),
            (0., 0., true),
            (0., -2e-5, true),
            (-2e-5, -2e-5, true),
        ] {
            let ends = [(from, 0.), (to, 17.)].map(|(d, z)| [11. + d, 0., z]);
            let [a, b] = ends.map(|[x, y, z]| Point3::new(x, y, z));
            let knots = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
            let net = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
            let line = Curve::Line(Line::new(a, b - a).unwrap());
            for curve in [line, Curve::Nurbs(std::sync::Arc::new(net))] {
                let over = Extent1d::new(0., 1.).unwrap();
                let read = runs_within(&curve, over, &at, most, &mut || Some(()));
                assert_eq!(read, Some(held), "{lean} {from} {to} {curve:?}");
            }
        }
    }
}
