// Written for solidcorex. Apache-2.0.
//! Flats of a round bar that meet in an edge, where an edit takes that edge
//! out of the wall. The local edit keeps the faces it is given: it runs the
//! two flats on to their common line outside the bar, and nothing in the
//! body says that the wall should be there again. One of the two is taken
//! off instead, which gives the wall and the other flat their own ground
//! back, the rest of the edit is made, and the flat is cut again.
//!
//! The wall comes back only where it goes more than half way about its axis
//! on the contour of the two flats, at the height of that edge. That is a convention: nothing in a body says
//! whether it was cut from a bar or is a plate with a bulged end. A plate's
//! bulge goes half way round at most, and its corners stay square, so up to
//! half a turn they do here. Where the contour cannot be read, and the wall may
//! go further, the edit is refused: the local edit would leave the corner
//! outside the bar and say nothing.

use super::flat::support::Wall;
use super::{BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError, Surface};
use super::{capped, edge_top, flat, heights, scan, section, without};
use crate::breakthrough::Read;
use crate::direct::{Request, construct, stage, topology};
use crate::thin::outward_plane;
use scx_brep::op::Report;
use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceSide, RegionId, Use, UvSide, Vertex};
use scx_curve::Curve;
use scx_local::{Motion, TANGENT_ANGLE};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Cylinder, Plane};

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

pub(in crate::direct) mod shared;

type Side = (Point3, Vec3);

/// A picked face, the surface it goes to, and the plane it is on there.
type Target = (FaceId, Surface, Side);

/// An outer round wall: the cylinder, and its patches all over its lump.
struct Round {
    at: Frame,
    r: f64,
    patches: Vec<FaceId>,
    /// Those of them written as nets, whose rims are arcs of that cylinder. The
    /// rims are the body's own circles: nothing is said of the net between them.
    nets: Vec<FaceId>,
}

/// What to do about an edge that leaves the wall.
struct Plan {
    /// The flats that can be taken off and cut again, those picked first: a flat
    /// that goes altogether is then not moved past the wall on its own. None where
    /// it is not known whether the wall comes back.
    lift: Vec<FaceId>,
    /// The two that meet.
    pair: [FaceId; 2],
    at: Frame,
    r: f64,
    /// The patches of the wall written as nets.
    nets: Vec<FaceId>,
    /// The faces of the bar on flat nets, with the planes they are to be
    /// written as, and whether the edit cannot be made without that one.
    flats: Vec<(FaceId, Plane, bool)>,
    /// Whether a picked face of the bar is sent to a net.
    onto_net: bool,
}

/// A face written as a flat net.
struct Flat {
    plane: Plane,
    side: Side,
}

/// The faces of a body written as nets whose control points all lie on a plane.
/// What is built on it is left to `flat::net`, which has to prove the net to be
/// it. Whether two sides part where one is any other net is asked of the edge
/// they share once the edit is made (`shared`).
struct Flats(BTreeMap<FaceId, Flat>);

impl Flats {
    fn of(b: &Brep, tick: &mut dyn FnMut() -> Option<()>) -> Option<Self> {
        let zone = b.resolution().zone().mm();
        let mut out = BTreeMap::new();
        for f in b.faces() {
            tick()?;
            if let Some(plane) = flat_net(f.surface(), zone)
                && let Some(side) = outward(f, &plane)
            {
                out.insert(f.id(), Flat { plane, side });
            }
        }
        Some(Self(out))
    }

    /// The plane of `f` with its outward side, on a plane or a flat net.
    fn side(&self, f: Face<'_>) -> Option<Side> {
        outward_plane(f).or_else(|| self.0.get(&f.id()).map(|flat| flat.side))
    }
}

/// The plane of a net whose control points all lie on one within `zone`, its
/// normal the net's. None for any other surface.
fn flat_net(s: &Surface, zone: f64) -> Option<Plane> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let mid = net.domain().mid();
    let o = s.point(mid);
    let n = s.normal(mid, [Approach::Above; 2])?.as_vec();
    let mut far = Vec3::new(0., 0., 0.);
    for [x, y, z, w] in scx_nurbs_surface::parameter_line::homogeneous_net(net) {
        if w <= 0. {
            return None;
        }
        let v = Point3::new(x / w, y / w, z / w) - o;
        // Not a number is no height either.
        if !v.dot(n).abs().le(&zone) {
            return None;
        }
        if v.length() > far.length() {
            far = v;
        }
    }
    Some(Plane::new(Frame::new(o, n, far)?))
}

/// The plane `flat` of the face `f` with the side away from the material; None
/// where both sides are solid, or neither.
fn outward(f: Face<'_>, flat: &Plane) -> Option<Side> {
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid());
    let z = flat.frame().z().as_vec();
    (front != back).then_some((flat.frame().origin(), if front { -z } else { z }))
}

/// The solid on one side of `f`; None where both sides are solid, or neither.
fn lump(f: Face<'_>) -> Option<RegionId> {
    let [a, b] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region());
    (a.is_solid() != b.is_solid()).then(|| if a.is_solid() { a.id() } else { b.id() })
}

/// The edges of the faces of `lumps`, an edge once for each of its uses.
fn edges<'a>(b: &'a Brep, lumps: &'a BTreeSet<RegionId>) -> impl Iterator<Item = Edge<'a>> {
    b.faces()
        .filter(|f| {
            [FaceSide::Front, FaceSide::Back]
                .iter()
                .any(|&s| lumps.contains(&f.shell(s).region().id()))
        })
        .flat_map(|f| f.uses().map(Use::edge))
}

/// Whether `curve` is straight, also one written as a net.
fn straight(curve: &Curve) -> bool {
    curve.as_line().is_some()
}

/// The cylinder that every circle on the rim of the net `f` is of, or where it
/// has none every ellipse, or where its rims are written as nets too the net by
/// its points, where the net is an outer wall about it. None for any other net,
/// one that tapers too.
fn rims(b: &Brep, f: Face<'_>, zone: f64) -> Option<(Frame, f64)> {
    let mut round: Vec<(Frame, f64)> = Vec::new();
    let mut oblique = Vec::new();
    let mut along = None;
    for u in f.uses() {
        match u.edge().shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(k),
                ..
            } => round.push((*k.frame(), k.radius().mm())),
            EdgeShape::Curve {
                curve: Curve::Ellipse(k),
                ..
            } => oblique.push(k),
            EdgeShape::Curve { curve, .. } => {
                along = curve.as_line().map(|l| l.direction()).or(along);
            }
            EdgeShape::Collapsed => {}
        }
    }
    if round.is_empty() && (oblique.is_empty() || along.is_none()) {
        round.push(by_points(f, zone)?);
    }
    if round.is_empty() {
        // An ellipse lies on two cylinders, leaning each way from it along its
        // longer axis. The straight sides of the net say which.
        let along = along?;
        for k in oblique {
            let axes = [(k.frame().x(), k.semi_x()), (k.frame().y(), k.semi_y())];
            let [(long, a), (short, r)] = if axes[0].1.mm() >= axes[1].1.mm() {
                axes
            } else {
                [axes[1], axes[0]]
            };
            let up = r.mm() / a.mm();
            let lean = scx_num::vector3d::sqrt((1. - up * up).max(0.));
            let [one, other] =
                [lean, -lean].map(|l| k.frame().z().as_vec() * up + long.as_vec() * l);
            let z = if one.dot(along).abs() >= other.dot(along).abs() {
                one
            } else {
                other
            };
            let at = Frame::new(k.frame().origin(), z, short.as_vec())?;
            round.push((at, r.mm()));
        }
    }
    let &(at, r) = round.first()?;
    if !round.iter().all(|&o| same((at, r), o, zone)) {
        return None;
    }
    let uv = f.uv_box()?.mid();
    let n = scx_bodyq::outward_normal(b, f.id(), uv).ok()??;
    let z = at.z().as_vec();
    let out = f.surface().point(uv) - at.origin();
    let out = out - z * out.dot(z);
    // A flat cut slantwise holds the axis its elliptic edge gives: it faces square to
    // the way out from there, a wall along it.
    (beside(n, z) && n.dot(out) > 0.5 * out.length()).then_some((at, r))
}

/// The cylinder that a few points and normals of the net `f` are of. It proves
/// nothing of the net between them: a wall read so is refused or left as it is,
/// unless `flat::net` proves it to be that cylinder.
fn by_points(f: Face<'_>, zone: f64) -> Option<(Frame, f64)> {
    const AT: [f64; 4] = [0.03, 0.31, 0.64, 0.97];
    let uv = f.uv_box()?;
    let (low, size) = (uv.min(), uv.max() - uv.min());
    let mut seen = Vec::new();
    for i in AT {
        for j in AT {
            let at = Point2::new(low.x + i * size.x, low.y + j * size.y);
            let n = f.surface().normal(at, [Approach::Above; 2])?.as_vec();
            seen.push((f.surface().point(at), n));
        }
    }
    // The two that turn the most from each other tell the axis best.
    let mut most = (0., None);
    for (i, a) in seen.iter().enumerate() {
        for c in seen.iter().take(i) {
            let turned = a.1.cross(c.1).length();
            if turned > most.0 {
                most = (turned, Some((*a, *c)));
            }
        }
    }
    let ((p, n), (q, m)) = most.1?;
    if most.0 <= TANGENT_ANGLE {
        return None;
    }
    // Both normals pass the axis at one distance, the same way.
    let (z, apart) = (n.cross(m), n - m);
    let r = (p - q).dot(apart) / apart.dot(apart);
    let at = Frame::new(p - n * r, z, n)?;
    let (o, z, r) = (at.origin(), at.z().as_vec(), r.abs());
    seen.iter()
        .all(|(p, _)| (z.cross(*p - o).length() - r).abs() <= zone)
        .then_some((at, r))
}

/// How far a rim goes about the axis of a wall.
struct Rim {
    /// Where the arc that holds all of it starts, and how long that arc is.
    arc: (f64, f64),
    /// How far apart its two ends are, the way it goes.
    turn: f64,
}

/// The rim `curve` of a patch of `round` over `interval`; None where it is no
/// rim of it, or how it goes about the axis cannot be told.
fn rim(curve: &Curve, interval: Extent1d, round: &Round, zone: f64) -> Option<Rim> {
    let (o, z) = (round.at.origin(), round.at.z().as_vec());
    let [x, y] = [round.at.x(), round.at.y()].map(scx_num::math::UnitVec3::as_vec);
    let (n, sense) = match curve {
        Curve::Nurbs(n) => return net_rim(n, interval, round),
        _ if !on_rim(curve, round, zone) => return None,
        Curve::Circle(k) => (k.frame().z(), k.sense()),
        Curve::Ellipse(k) => (k.frame().z(), k.sense()),
        _ => return None,
    };
    let ahead = n.as_vec().dot(z) * sense.sign() > 0.;
    let from = curve.point(if ahead {
        interval.min()
    } else {
        interval.max()
    }) - o;
    let from = scx_num::fmath::atan2(from.dot(y), from.dot(x));
    let turn = interval.length();
    Some(Rim {
        arc: (from, turn),
        turn,
    })
}

/// `rim` of a NURBS curve, from its control points. Each Bezier span lies among
/// its own: where those stand on one side of the axis it cannot go round it, so
/// the angles of the spans follow each other. How far the rim is from the
/// axis is not asked.
fn net_rim(n: &NurbsCurve<3>, interval: Extent1d, round: &Round) -> Option<Rim> {
    let o = round.at.origin();
    let [x, y] = [round.at.x(), round.at.y()].map(scx_num::math::UnitVec3::as_vec);
    let mut ends: Option<(f64, f64)> = None;
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for span in scx_nurbs::bezier::bezier_spans(&n.trimmed(interval).ok()?)? {
        let mut points = Vec::new();
        for (p, w) in span {
            if w <= 0. {
                return None;
            }
            let v = Point3::new(p[0] / w, p[1] / w, p[2] / w) - o;
            points.push(scx_num::fmath::atan2(v.dot(y), v.dot(x)));
        }
        let (&first, &last) = (points.first()?, points.last()?);
        // Angles from the middle of the two ends, the short way.
        let short = |t: f64| (t + PI).rem_euclid(TAU) - PI;
        let mid = first + 0.5 * short(last - first);
        let from = ends.map_or(first, |e| e.1);
        let base = from - short(first - mid);
        for t in points {
            let t = short(t - mid);
            if t.abs() >= 0.5 * PI {
                return None;
            }
            (low, high) = (low.min(base + t), high.max(base + t));
        }
        ends = Some((ends.map_or(from, |e| e.0), base + short(last - mid)));
    }
    let (from, to) = ends?;
    Some(Rim {
        arc: (low, high - low),
        turn: (to - from).abs(),
    })
}

/// Whether the arc `curve` is a rim of `round`: a circle or an ellipse of its
/// cylinder. About the axis its parameter is the angle.
fn on_rim(curve: &Curve, round: &Round, zone: f64) -> bool {
    let z = round.at.z().as_vec();
    matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
        && [0., 0.25, 0.5, 1., 1.5].iter().all(|t| {
            let out = z.cross(curve.point(t * PI) - round.at.origin()).length();
            (out - round.r).abs() <= 2. * zone
        })
}

/// Whether two cylinders are one.
fn same((at, r): (Frame, f64), (to, s): (Frame, f64), zone: f64) -> bool {
    let z = at.z().as_vec();
    (r - s).abs() <= zone
        && to.z().as_vec().cross(z).length() <= TANGENT_ANGLE
        && z.cross(to.origin() - at.origin()).length() <= zone
}

/// The plane each picked face goes to, with its outward side.
fn targets(b: &Brep, faces: &[FaceId], request: Request<'_>) -> Option<Vec<Target>> {
    let zone = b.resolution().zone().mm();
    let plane = |s: &Surface| match s {
        Surface::Plane(t) => Some(*t),
        net => flat_net(net, zone),
    };
    let mut out = Vec::new();
    for &id in faces {
        let face = b.face(id)?;
        let was = plane(face.surface())?;
        let (_, n) = outward(face, &was)?;
        let target = match request {
            Request::Supports(with) => with.iter().find(|w| w.0 == id)?.1.clone(),
            Request::Motion(by) => {
                let by = match by {
                    Motion::Offset(d) => Affine::translation(n * d.mm()),
                    by => by.rigid()?,
                };
                Surface::Plane(was).transformed(&by).ok()?.0
            }
        };
        let t = plane(&target)?;
        let z = t.frame().z().as_vec();
        let side = (t.frame().origin(), if z.dot(n) > 0. { z } else { -z });
        out.push((id, target, side));
    }
    Some(out)
}

/// The cylinder of the face `f` of `b` where it is an outer round wall. One
/// written as a net counts by the circles on its rim, unless it is `flat`.
fn wall(b: &Brep, f: Face<'_>, flat: bool, zone: f64) -> Option<(Frame, f64)> {
    match f.surface() {
        Surface::Cylinder(c) => (f.shell(FaceSide::Front).region().is_solid()
            != (c.sense().sign() > 0.))
            .then(|| (*c.frame(), c.radius().mm())),
        Surface::Nurbs(_) if !flat => rims(b, f, zone),
        _ => None,
    }
}

/// The outer cylinders the flats of `pair` bound, on their lump. A wall written
/// as a net counts by the circles on its rim.
fn rounds(
    b: &Brep,
    pair: [FaceId; 2],
    flats: &Flats,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Round>> {
    let zone = b.resolution().zone().mm();
    let own = lump(b.face(pair[0])?);
    let outer = |id: FaceId| {
        let w = b.face(id)?;
        (own.is_some() && lump(w) == own)
            .then(|| wall(b, w, flats.0.contains_key(&id), zone))
            .flatten()
    };
    let mut out: Vec<Round> = Vec::new();
    for id in pair {
        for u in b.face(id)?.uses() {
            tick()?;
            for fin in u.edge().fins().filter(|f| f.face != id) {
                if let Some((at, r)) = outer(fin.face)
                    && !out.iter().any(|o| same((o.at, o.r), (at, r), zone))
                {
                    let (patches, nets) = (Vec::new(), Vec::new());
                    out.push(Round {
                        at,
                        r,
                        patches,
                        nets,
                    });
                }
            }
        }
    }
    if !out.is_empty() {
        for f in b.faces() {
            tick()?;
            if let Some(wall) = outer(f.id()) {
                for o in &mut out {
                    if same((o.at, o.r), wall, zone) {
                        o.patches.push(f.id());
                        if matches!(f.surface(), Surface::Nurbs(_)) {
                            o.nets.push(f.id());
                        }
                    }
                }
            }
        }
    }
    Some(out)
}

/// A straight edge, whole where vertices only part it: the least id of its
/// pieces, and its two ends.
struct Run<'a> {
    id: EdgeId,
    ends: [Vertex<'a>; 2],
}

/// The run of `e`. It goes on through a vertex that has two edges and no more,
/// both on the one line, one each side of the vertex, between the same faces.
/// An edge that is not straight stands alone.
fn run<'a>(b: &Brep, e: Edge<'a>, tick: &mut dyn FnMut() -> Option<()>) -> Option<Run<'a>> {
    let mut out = Run {
        id: e.id(),
        ends: [e.start(), e.end()],
    };
    let line = match e.shape() {
        EdgeShape::Curve { curve, .. } => curve.as_line(),
        EdgeShape::Collapsed => None,
    };
    let Some(line) = line else {
        return Some(out);
    };
    let zone = b.resolution().zone().mm();
    let (o, along) = (line.origin(), line.direction());
    let between = |e: Edge<'_>| {
        let mut on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        on.sort_unstable();
        on
    };
    let faces = between(e);
    let [start, end] = out.ends;
    for (at, mut from) in out.ends.iter_mut().zip([end, start]) {
        let mut last = e.id();
        loop {
            tick()?;
            let edges: Vec<Edge<'a>> = at.edges().collect();
            let next = match edges[..] {
                [a, c] if a.id() == last && c.id() != last => c,
                [c, a] if a.id() == last && c.id() != last => c,
                _ => break,
            };
            let far = if next.start().id() == at.id() {
                next.end()
            } else {
                next.start()
            };
            let on_line = matches!(
                next.shape(),
                EdgeShape::Curve { curve, .. } if straight(curve)
            ) && along.cross(far.point() - o).length() <= zone * along.length()
                && (far.point() - at.point()).dot(at.point() - from.point()) > 0.;
            if !on_line || between(next) != faces {
                break;
            }
            out.id = out.id.min(next.id());
            (last, from, *at) = (next.id(), *at, far);
        }
    }
    Some(out)
}

/// Whether the wall comes back where `edge` leaves it; None where that is not
/// known.
fn comes_back(
    b: &Brep,
    round: &Round,
    pair: [FaceId; 2],
    edge: &Run<'_>,
    flats: &Flats,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    if !round.nets.is_empty() {
        return by_rims(b, round, pair, edge, flats, tick);
    }
    let [p, q] = edge.ends.map(Vertex::point);
    let s = p + (q - p) * 0.5;
    match turn(b, round, edge.id, s, tick) {
        Some(t) => Some(t > PI),
        // However its contours run, a wall that goes no further than half way
        // at that height in all stays as it is.
        None => (most(b, round, s, tick)? <= PI).then_some(false),
    }
}

/// `comes_back` where some of the wall is written as nets, from the arcs on
/// their rims alone. The contour is the loop of the bar's end that holds the
/// two flats: more than half a turn at each end that can be read is a bar, no
/// more at each is a plate. Where no end can be read, or the two differ, it is
/// a plate only if all rims of the wall together go no further than half way.
fn by_rims(
    b: &Brep,
    round: &Round,
    pair: [FaceId; 2],
    edge: &Run<'_>,
    flats: &Flats,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let [p, q] = edge.ends;
    let mut read = Vec::new();
    for (v, w) in [(p, q), (q, p)] {
        tick()?;
        read.extend(on_the_end(b, round, pair, flats, v, w.point() - v.point()));
    }
    match read[..] {
        [a] => return Some(a > PI),
        [a, c] if (a > PI) == (c > PI) => return Some(a > PI),
        _ => {}
    }
    let zone = b.resolution().zone().mm();
    let mut arcs = Vec::new();
    for &id in &round.patches {
        for u in b.face(id)?.uses() {
            tick()?;
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                return None;
            };
            if straight(curve) {
                continue;
            }
            let Rim { arc, .. } = rim(curve, *interval, round, zone)?;
            let pad = about(4. * zone, round.r);
            arcs.push((arc.0 - pad, arc.1 + 2. * pad));
        }
    }
    (union(arcs) <= PI).then_some(false)
}

/// How far the wall `round` goes about its axis, at least, on the loop of the
/// bar's end at `v` that holds both flats of `pair`. The bar lies along `into`
/// from there. None where that end is no plane, faces into the bar (the foot
/// it stands on), or has anything on the loop but the wall and flats.
fn on_the_end(
    b: &Brep,
    round: &Round,
    pair: [FaceId; 2],
    flats: &Flats,
    v: Vertex<'_>,
    into: Vec3,
) -> Option<f64> {
    let zone = b.resolution().zone().mm();
    let mut end = None;
    for f in v.edges().flat_map(|e| e.fins().map(|f| f.face)) {
        if !pair.contains(&f) && end.replace(f).is_some_and(|old| old != f) {
            return None;
        }
    }
    let end = b.face(end?)?;
    if flats.side(end)?.1.dot(into) >= 0. {
        return None;
    }
    let ring = end.loops().find(|l| {
        pair.iter()
            .all(|f| l.uses().any(|u| u.edge().fins().any(|fin| fin.face == *f)))
    })?;
    let mut sum = -about(4. * zone, round.r);
    for u in ring.uses() {
        let e = u.edge();
        let other = e.fins().find(|f| f.face != end.id())?.face;
        if round.patches.contains(&other) {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            sum += rim(curve, *interval, round, zone)?.turn;
        } else {
            let (_, n) = flats.side(b.face(other)?)?;
            if !beside(n, round.at.z().as_vec()) {
                return None;
            }
        }
    }
    Some(sum)
}

/// An upper bound of how far about the axis the patches of `round` go at the
/// height of `s`, on whatever contours: the boxes of their charts, laid over
/// each other. None where a patch has no box. A patch is left out only where
/// all of its box stands on one side of the section.
///
/// A box is as wide as its patch at any height. Where the boxes come to more
/// than half a turn, each patch whose own edges tell (`held`) counts for what
/// it holds at the section instead: a plate and the round foot under it can be
/// one face.
fn most(b: &Brep, round: &Round, s: Point3, tick: &mut dyn FnMut() -> Option<()>) -> Option<f64> {
    let zone = b.resolution().zone().mm();
    let (o, r) = (round.at.origin(), round.r);
    let [x, y, z] = [round.at.x(), round.at.y(), round.at.z()].map(scx_num::math::UnitVec3::as_vec);
    let mut boxes = Vec::new();
    for &id in &round.patches {
        tick()?;
        let f = b.face(id)?;
        let Surface::Cylinder(c) = f.surface() else {
            return None;
        };
        let uv = f.uv_box()?;
        let [low, high] = [uv.min(), uv.max()].map(|at| c.point(at));
        let (foot, axis) = (c.frame().origin(), c.frame().z().as_vec());
        let [own, end] = [low, high].map(|p| foot + axis * (p - foot).dot(axis));
        // The heights over the box: along its axis between the two ends, and
        // round it by the radius times the lean, which corners need not show.
        let (h, k) = ((own - s).dot(z), (end - s).dot(z));
        let [i, j] = [c.frame().x(), c.frame().y()].map(|d| d.as_vec().dot(z));
        let far = [foot, low, high, s].map(|p| p.to_vec().length());
        let spare = c.radius().mm() * scx_num::vector3d::sqrt(i * i + j * j)
            + 2. * zone
            + 64. * f64::EPSILON * (c.radius().mm() + far.iter().sum::<f64>());
        if h.min(k) > spare || h.max(k) < -spare {
            continue;
        }
        // The chart's u is a length along quarter arcs, not the angle.
        let long = c.arcs().angle(uv.x_max()) - c.arcs().angle(uv.x_min());
        // How far the patch's own axis is off at that end, both ways, its lean
        // over the whole patch, and what its edges may be off by.
        let off =
            2. * z.cross(own - o).length() + 2. * TANGENT_ANGLE * (high - low).length() + 2. * zone;
        let pad = about(off, r);
        // The chart may go about the axis the other way.
        let first = if axis.dot(z) > 0. { low } else { high } - o;
        let from = scx_num::fmath::atan2(first.dot(y), first.dot(x));
        boxes.push((f, c, (from - pad, long + 2. * pad)));
    }
    let sum = union(boxes.iter().map(|patch| patch.2));
    if sum <= PI {
        return Some(sum);
    }
    let mut arcs = Vec::new();
    for (f, c, whole) in boxes {
        match held(f, c, round, s, zone, tick) {
            Some(some) => arcs.extend(some),
            None => arcs.push(whole),
        }
    }
    Some(union(arcs))
}

/// How far arcs about an axis, each a start and a length, go together.
fn union(arcs: impl IntoIterator<Item = (f64, f64)>) -> f64 {
    let mut cut: Vec<(f64, f64)> = Vec::new();
    for (from, long) in arcs {
        if long >= TAU {
            return TAU;
        }
        let from = from.rem_euclid(TAU);
        let to = from + long;
        cut.push((from, to.min(TAU)));
        if to > TAU {
            cut.push((0., to - TAU));
        }
    }
    cut.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut sum, mut reach) = (0., 0_f64);
    for (from, to) in cut {
        sum += (to - from.max(reach)).max(0.);
        reach = reach.max(to);
    }
    sum
}

/// Arcs about the axis that hold all of the wall patch `f` at the section
/// through `s`; None where that is not certain.
///
/// They are read in a slab about the section wider than any edge, and its image
/// on the patch, may be off by. Each edge in the slab, the seam too, takes the whole arc it goes over.
/// No edge passes the slab between two such arcs, so there the patch has all
/// of it or nothing, and one point says which. An edge level with the section
/// is in the slab of the patches on both sides of it. Not certain: an edge
/// that comes near and is neither a line nor a circle of the wall, or whose
/// accuracy or bound on the patch is past the resolution, a point that cannot be placed, and
/// a patch with no edge near.
fn held(
    f: Face<'_>,
    c: &Cylinder,
    round: &Round,
    s: Point3,
    zone: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<(f64, f64)>> {
    let (o, r) = (round.at.origin(), round.r);
    let [x, y, z] = [round.at.x(), round.at.y(), round.at.z()].map(scx_num::math::UnitVec3::as_vec);
    let angle = |p: Point3| scx_num::fmath::atan2((p - o).dot(y), (p - o).dot(x));
    let mut arcs: Vec<(f64, f64)> = Vec::new();
    for u in f.uses() {
        tick()?;
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        // The patch is what its pcurves bound (`within`). Each may be off its
        // edge by the bound of the use, also where the edge has no record.
        let [acc, bound] = loose(u);
        if !near(e, acc + bound, r, (s, z), zone)? {
            continue;
        }
        if acc.max(bound) > zone {
            return None;
        }
        // Whatever the edge's record owes, it is read here to lie on the wall.
        let on_wall = |d: f64| (d - r).abs() <= 4. * zone;
        let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let (from, long, off) = match curve {
            _ if straight(curve) && [p, q].iter().all(|&p| on_wall(z.cross(p - o).length())) => {
                let on = (angle(q) - angle(p) + PI).rem_euclid(TAU) - PI;
                (if on < 0. { q } else { p }, on.abs(), 0.)
            }
            Curve::Circle(k)
                if k.frame().z().as_vec().cross(z).length() <= TANGENT_ANGLE
                    && on_wall(k.radius().mm()) =>
            {
                let ahead = k.frame().z().as_vec().dot(z) * k.sense().sign() > 0.;
                let off = z.cross(k.frame().origin() - o).length();
                (if ahead { p } else { q }, interval.length(), off)
            }
            _ => return None,
        };
        let pad = about(2. * (off + zone) + acc + bound, r);
        arcs.push(((angle(from) - pad).rem_euclid(TAU), long + 2. * pad));
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Round from the arc that ends last.
    let mut reach = arcs.iter().map(|a| a.0 + a.1).reduce(f64::max)? - TAU;
    let mut full = Vec::new();
    for &(from, long) in &arcs {
        let gap = from - reach;
        if gap > 0. && (gap <= about(4. * zone, r) || within(f, c, round, s, (reach, gap))?) {
            full.push((reach, gap));
        }
        reach = reach.max(from + long);
    }
    arcs.extend(full);
    Some(arcs)
}

/// The recorded accuracy of the edge of `u`, and how far its image on the face
/// may be from it. A record of length zero, which only carries a debt, says no
/// more than none does.
fn loose(u: Use<'_>) -> [f64; 2] {
    [u.edge().accuracy(), u.bound()].map(|a| a.map_or(0., |a| a.acc.length().mm()))
}

/// Whether `e`, or what may be off it by `reach`, comes into the slab about the
/// section through `s` square to `z`; None where its heights are not known.
fn near(e: Edge<'_>, reach: f64, r: f64, (s, z): (Point3, Vec3), zone: f64) -> Option<bool> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let far = [e.start().point(), s].map(|p| p.to_vec().length());
    let slab = 4. * zone + reach + 64. * f64::EPSILON * (r + far.iter().sum::<f64>());
    let range = scx_curve::circle_gap::distance_range(curve, *interval, s, z);
    let (lo, hi) = if let Some(range) = range {
        range
    } else {
        let [lo, hi] = heights(e, s, z)?;
        (lo, hi)
    };
    Some(lo <= slab && hi >= -slab)
}

/// Whether the wall patch `f` holds the part of the section through `s` that
/// starts at the angle `from` and goes `long`, where no edge of it passes. One
/// point says it; a point can stand on the face's own seam, where it does not.
fn within(
    f: Face<'_>,
    c: &Cylinder,
    round: &Round,
    s: Point3,
    (from, long): (f64, f64),
) -> Option<bool> {
    let [x, y, z] = [round.at.x(), round.at.y(), round.at.z()].map(scx_num::math::UnitVec3::as_vec);
    let o = round.at.origin();
    let centre = o + z * (s - o).dot(z);
    [0.5, 0.29, 0.73].into_iter().find_map(|k| {
        let t = from + k * long;
        let q = centre + (x * scx_num::fmath::cos(t) + y * scx_num::fmath::sin(t)) * round.r;
        match f.contains_uv(c.invert(q, None).foot().at)? {
            UvSide::Inside => Some(true),
            UvSide::Outside => Some(false),
            UvSide::Near => None,
        }
    })
}

/// Where an edge passes the section: the run it is of and which of its passes this is,
/// the place, and how far from there the true one can be.
#[derive(Clone, Copy)]
struct Pass {
    of: (EdgeId, usize),
    p: Point3,
    off: f64,
}

/// A lower bound of how far `round` goes about its axis on the contour that
/// holds the two flats of the run `edge`, in the section square to the axis
/// through `s`, its middle; None where the contour cannot be followed. A patch
/// of the wall on another contour there, or at another height, counts for
/// nothing.
///
/// Each end of the wall may be off by what its pass is, the images of the edge
/// on its faces included. Where such an image is further off than the resolution
/// and can come to the section, the contour is not followed. Where two patches
/// share the pass nothing is lost between them.
fn turn(
    b: &Brep,
    round: &Round,
    edge: EdgeId,
    s: Point3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<f64> {
    if !round.nets.is_empty() {
        return None;
    }
    let first = b.edge(edge)?.fins().next()?.face;
    let start = (edge, 0);
    let (mut face, mut at, mut sum) = (first, start, 0.);
    loop {
        // Each pass is an end of one stretch of a face, so the walk comes back
        // to where it began.
        let on = round.patches.contains(&face);
        let all = stretches(b, face, round, s, tick)?;
        let (long, next) = all.iter().find_map(|&(long, [p, q])| {
            let far = if p.of == at { q } else { p };
            (p.of == at || q.of == at).then_some((long, far))
        })?;
        let fins: Vec<FaceId> = b.edge(next.of.0)?.fins().map(|f| f.face).collect();
        let across = match fins[..] {
            [i, j] if i == face => j,
            [i, j] if j == face => i,
            _ => return None,
        };
        if on {
            sum += long;
        }
        if on != round.patches.contains(&across) {
            sum -= about(next.off, round.r);
        }
        (face, at) = (across, next.of);
        if (face, at) == (first, start) {
            return Some(sum);
        }
    }
}

/// How far about an axis at the distance `r` a point can go that moves by
/// `off`: a chord is at least 2/pi of its arc.
fn about(off: f64, r: f64) -> f64 {
    0.5 * PI * off / r
}

/// The stretches of the section through `s` square to the axis that lie in
/// the face `id`, each with its two ends, and how far about the axis it goes where that is
/// of the wall. None where the ends cannot be told apart or put in order.
fn stretches(
    b: &Brep,
    id: FaceId,
    round: &Round,
    s: Point3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<(f64, [Pass; 2])>> {
    let f = b.face(id)?;
    let zone = b.resolution().zone().mm();
    let (o, r) = (round.at.origin(), round.r);
    let [x, y, z] = [round.at.x(), round.at.y(), round.at.z()].map(scx_num::math::UnitVec3::as_vec);
    // The edges that pass, one for each run, with what it and its images may be
    // off by. Both faces of a run read the same figure.
    let mut runs: Vec<(Run<'_>, Edge<'_>, f64)> = Vec::new();
    for u in f.uses() {
        tick()?;
        let e = u.edge();
        let mut off = 0_f64;
        for u in e.uses() {
            tick()?;
            let [acc, bound] = loose(u);
            // The face is what its images bound. One that is further off than
            // the resolution may pass here where its edge does not, and in what
            // order is not known.
            if acc.max(bound) > zone && near(e, acc + bound, r, (s, z), zone)? {
                return None;
            }
            // Of one that stands clear nothing comes here.
            if acc.max(bound) <= zone {
                off = off.max(acc + bound);
            }
        }
        // A seam bounds the chart, not the face.
        if e.fins().all(|fin| fin.face == id) {
            continue;
        }
        // The pieces of one run pass where it does, once.
        let run = run(b, e, tick)?;
        if let Some(old) = runs.iter_mut().find(|old| old.0.id == run.id) {
            old.2 = old.2.max(off);
        } else {
            runs.push((run, e, off));
        }
    }
    let mut passes: Vec<(f64, Pass)> = Vec::new();
    for (run, e, off) in runs {
        tick()?;
        // A straight one is read between the vertices, wherever they are.
        let far = match e.shape() {
            EdgeShape::Curve { curve, .. } if straight(curve) => run
                .ends
                .map(|v| v.accuracy().map_or(0., |a| a.acc.length().mm())),
            _ => [0.; 2],
        };
        let off = zone + off + far[0].max(far[1]);
        let ends = run.ends.map(Vertex::point);
        for (k, (p, off)) in passes_of(e, ends, s, z, off)?.into_iter().enumerate() {
            let of = (run.id, k);
            passes.push((0., Pass { of, p, off }));
        }
    }
    let wall = match f.surface() {
        Surface::Cylinder(c) if round.patches.contains(&id) => Some(c),
        _ => None,
    };
    // How far along the section each pass is.
    match f.surface() {
        _ if wall.is_some() => {
            for (at, pass) in &mut passes {
                let v = pass.p - o;
                *at = scx_num::fmath::atan2(v.dot(y), v.dot(x)).rem_euclid(TAU);
            }
        }
        Surface::Plane(t) => {
            let along = t.frame().z().as_vec().cross(z);
            if along.length() <= TANGENT_ANGLE {
                return None;
            }
            let along = along * (1. / along.length());
            for (at, pass) in &mut passes {
                *at = (pass.p - s).dot(along);
            }
        }
        // Two passes are the ends of one stretch on any face.
        _ => {
            let [a, b] = &mut passes[..] else {
                return None;
            };
            b.0 = (b.1.p - a.1.p).length();
        }
    }
    passes.sort_by(|a, b| a.0.total_cmp(&b.0));
    let apart = |a: &(f64, Pass), b: &(f64, Pass), long: f64| {
        let off = a.1.off + b.1.off;
        long > if wall.is_some() { about(off, r) } else { off }
    };
    for two in passes.windows(2) {
        let [a, b] = two else { return None };
        if !apart(a, b, b.0 - a.0) {
            return None;
        }
    }
    // The section goes in and out of the face by turns. A line comes in from
    // outside. About the axis a point between two passes says which it is.
    if let (Some(c), [a, b, ..], Some(last)) = (wall, &passes[..], passes.last()) {
        if !apart(last, a, a.0 + TAU - last.0) {
            return None;
        }
        let inside = within(f, c, round, s, (a.0, b.0 - a.0))?;
        if !inside {
            passes.rotate_left(1);
        }
    }
    let (pairs, []) = passes.as_chunks::<2>() else {
        return None;
    };
    let mut out = Vec::new();
    for [(from, p), (to, q)] in pairs {
        let long = if wall.is_some() {
            (to - from).rem_euclid(TAU)
        } else {
            0.
        };
        out.push((long, [*p, *q]));
    }
    Some(out)
}

/// Where the edge `e`, a straight one with the ends of its run, passes the plane
/// through `s` square to `z`, and how far off each place can be where both are off by up to `zone`. None where it runs
/// along that plane, or is neither straight nor a conic and comes near it.
fn passes_of(
    e: Edge<'_>,
    [a, b]: [Point3; 2],
    s: Point3,
    z: Vec3,
    zone: f64,
) -> Option<Vec<(Point3, f64)>> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let up = |p: Point3| (p - s).dot(z);
    match curve {
        _ if straight(curve) => {
            let (h, k) = (up(a), up(b));
            if h.min(k) > zone || h.max(k) < -zone {
                return Some(Vec::new());
            }
            let rise = (k - h).abs();
            if rise <= 2. * zone {
                return None;
            }
            let t = (-h / (k - h)).clamp(0., 1.);
            Some(vec![(
                a + (b - a) * t,
                zone + zone * (b - a).length() / rise,
            )])
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            // Both are a centre and two axes under the cosine and the sine.
            let [p, q, w] = [0., 0.5 * PI, PI].map(|t| curve.point(t));
            let o = p + (w - p) * 0.5;
            let (a, b, h) = ((p - o).dot(z), (q - o).dot(z), up(o));
            let high = scx_num::vector3d::sqrt(a * a + b * b);
            if h.abs() > high + zone {
                return Some(Vec::new());
            }
            if h.abs() >= high - zone {
                // It touches the plane or lies in it: read whether this part does.
                let (lo, hi) = scx_curve::circle_gap::distance_range(curve, *interval, s, z)?;
                return (lo > zone || hi < -zone).then(Vec::new);
            }
            // The passes stand `half` each side of the top, and go one way as
            // the height does: they are furthest off at its two ends.
            let half = |h: f64| scx_num::fmath::acos((-h / high).clamp(-1., 1.));
            let (mid, at) = (scx_num::fmath::atan2(b, a), half(h));
            let slip = (half(h + zone) - at).max(at - half(h - zone));
            let off = zone + slip * (p - o).length().max((q - o).length());
            let mut out = Vec::new();
            for t in [mid - at, mid + at] {
                let past = (t - interval.min()).rem_euclid(TAU);
                if past <= interval.length() + slip || past >= TAU - slip {
                    out.push((curve.point(t), off));
                }
            }
            Some(out)
        }
        _ => {
            let [lo, hi] = heights(e, s, z)?;
            (lo > zone || hi < -zone).then(Vec::new)
        }
    }
}

/// Whether a plane of normal `n` is a side of a bar along `z`, not an end.
fn beside(n: Vec3, z: Vec3) -> bool {
    n.dot(z).abs() < n.cross(z).length()
}

/// Whether one of the faces `on` at an end of an edge bounds the wall. Both ends
/// of an edge of the bar are ends of its wall. A square column in a round collar
/// has edges inside the collar's circle that are none.
fn bounds(b: &Brep, round: &Round, on: &BTreeSet<FaceId>) -> bool {
    on.iter().filter_map(|&f| b.face(f)).any(|f| {
        f.uses()
            .any(|u| u.edge().fins().any(|f| round.patches.contains(&f.face)))
    })
}

/// Two facts about the original body and pick alone. A populated cell says
/// there are no candidate walls, and records the work that proved it. Neither
/// the result of a motion nor a partial scan can establish such a fact.
#[derive(Debug, Default)]
pub(in crate::direct) struct Searches {
    no_rounds: OnceLock<u64>,
    no_shared: OnceLock<u64>,
}

/// Only a completed search with no candidates returns `Some(None)`.
#[allow(clippy::option_option)] // Completed with no candidates, or inconclusive.
fn search<T>(
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
    empty: Option<&OnceLock<u64>>,
    look: impl FnOnce(&mut dyn FnMut() -> Option<()>) -> Option<Option<T>>,
) -> Result<Option<T>, OffsetError> {
    if let Some(&work) = empty.and_then(OnceLock::get) {
        // The original scan charges one unit at a time. Even with less
        // headroom this stops at the same first failing charge.
        if work != 0 {
            cx.stop.check().map_err(|_| OffsetError::Stopped)?;
            let units = work.min(budget.remaining().saturating_add(1));
            cx.scratch.note_charged(units);
            budget.charge(units).map_err(|_| OffsetError::Exhausted)?;
        }
        return Ok(None);
    }
    let before = budget.used();
    let result = scan(cx, budget, look)?;
    if let Some(cell) = empty
        && matches!(result, Some(None))
    {
        let _already_filled = cell.set(budget.used() - before);
    }
    Ok(result.flatten())
}

#[allow(clippy::option_option)] // Only Some(None) can be kept for a later motion.
fn plan(b: &Brep, to: &[Target], tick: &mut dyn FnMut() -> Option<()>) -> Option<Option<Plan>> {
    if !b
        .faces()
        .any(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Nurbs(_)))
    {
        return None;
    }
    let zone = b.resolution().zone().mm();
    let flats = Flats::of(b, tick)?;
    let mut empty = Some(None);
    let target = |id: FaceId| to.iter().find(|t| t.0 == id).map(|t| t.2);
    for edge in b.edges() {
        tick()?;
        let pair: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[i, j] = pair.as_slice() else {
            continue;
        };
        let pair = [i, j];
        let [Some(old), Some(next)] = pair.map(|id| b.face(id).and_then(|f| flats.side(f))) else {
            continue;
        };
        if old.1.cross(next.1).length() <= TANGENT_ANGLE {
            continue;
        }
        // An edge in pieces is read once, as the whole.
        let run = run(b, edge, tick)?;
        if run.id != edge.id() {
            continue;
        }
        // The faces it ends on, and whether the edit moves any of the four.
        let mut ends = Vec::new();
        let mut asked = pair.iter().any(|&f| target(f).is_some());
        for v in run.ends {
            let mut on = BTreeSet::new();
            for e in v.edges() {
                on.extend(e.fins().map(|f| f.face).filter(|f| !pair.contains(f)));
            }
            asked |= on.iter().any(|&f| target(f).is_some());
            ends.push((v.point(), on));
        }
        if !asked {
            continue;
        }
        for round in rounds(b, pair, &flats, tick)? {
            // Up to here only membership in the pick mattered. From here on
            // the planes themselves matter, even if this motion stays inside.
            empty = None;
            let (o, z) = (round.at.origin(), round.at.z().as_vec());
            // Of two sides, an edge of the bar. An end that passes a flat's
            // chord is read by `flat::event`.
            let [(p, n), (q, m)] = [target(i).unwrap_or(old), target(j).unwrap_or(next)];
            if !beside(n, z) || !beside(m, z) {
                continue;
            }
            if !ends.iter().all(|(_, on)| bounds(b, &round, on)) {
                continue;
            }
            let off = |p: Point3| z.cross(p - o).length() - round.r;
            let mut leaves = false;
            for (at, on) in &ends {
                // An end on the wall itself slides along it.
                if on.iter().any(|f| round.patches.contains(f)) {
                    continue;
                }
                // On a plane end the corner goes along with it, on any other it
                // is read at the station where it stands.
                let mut cap = (*at, z);
                if let [f] = on.iter().copied().collect::<Vec<_>>()[..]
                    && let Some(plane) = target(f).or_else(|| b.face(f).and_then(|f| flats.side(f)))
                {
                    cap = plane;
                }
                let (s, w) = cap;
                let (nm, mw, wn) = (n.cross(m), m.cross(w), w.cross(n));
                let det = n.dot(mw);
                if det.abs() <= TANGENT_ANGLE {
                    continue;
                }
                let [a, c, d] = [(p, n), (q, m), (s, w)].map(|(p, n)| flat::travel(p, *at, n));
                let to = *at + (mw * a + wn * c + nm * d) * (1. / det);
                if !to.to_vec().is_finite() {
                    return None;
                }
                // Half the resolution: nearer the wall the corner stands on it.
                leaves |= off(*at) <= zone && off(to) > 0.5 * zone;
            }
            let back = if leaves {
                comes_back(b, &round, pair, &run, &flats, tick)
            } else {
                Some(false)
            };
            if back != Some(false) {
                let own = lump(b.face(i)?);
                let of_it = |id: FaceId| b.face(id).is_some_and(|f| lump(f) == own);
                let onto_net = to
                    .iter()
                    .any(|t| of_it(t.0) && !matches!(t.1, Surface::Plane(_)));
                let nets: Vec<(FaceId, Plane, bool)> = flats
                    .0
                    .iter()
                    .filter(|(id, _)| of_it(**id))
                    .map(|(&id, flat)| (id, flat, pair.contains(&id) || target(id).is_some()))
                    .map(|(id, flat, must)| (id, flat.plane, must))
                    .collect();
                let unread = onto_net || nets.iter().any(|flat| flat.2);
                let mut lift = Vec::new();
                for id in pair {
                    // Not known: neither is taken off, and the edit is refused.
                    if back.is_some()
                        && round.nets.is_empty()
                        && !unread
                        && ready(b, id, target(id), &round.patches, tick)?
                    {
                        lift.push(id);
                    }
                }
                lift.sort_by_key(|&id| (target(id).is_none(), id));
                return Some(Some(Plan {
                    lift,
                    pair,
                    at: round.at,
                    r: round.r,
                    nets: round.nets,
                    flats: nets,
                    onto_net,
                }));
            }
        }
    }
    empty
}

/// Whether `id` can be taken off, so that the wall closes over it, and cut
/// again at its plane without reaching anything else of its lump.
fn ready(
    b: &Brep,
    id: FaceId,
    to: Option<Side>,
    patches: &[FaceId],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let face = b.face(id)?;
    let (p, n) = outward_plane(face)?;
    let zone = b.resolution().zone().mm();
    let mut wall = false;
    for u in face.uses() {
        tick()?;
        wall |= u.edge().fins().any(|f| {
            patches.contains(&f.face)
                && b.face(f.face)
                    .is_some_and(|w| matches!(w.surface(), Surface::Cylinder(_)))
        });
    }
    if !wall || face.loops().len() != 1 {
        return Some(false);
    }
    let own = BTreeSet::from([lump(face)?]);
    for e in edges(b, &own) {
        tick()?;
        // Nothing stands in front of the flat, nor of where it goes.
        for (p, n) in [Some((p, n)), to].into_iter().flatten() {
            if edge_top(e, p, n).is_none_or(|h| h > zone) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Make the edit where it takes the common edge of two flats out of the wall
/// of the bar they are cut from; None for any other. Where neither of the two
/// can be taken off, or the wall there cannot be read, the edit is refused and names them.
pub(in crate::direct) fn leaves(
    b: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    searches: Option<&Searches>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(to) = targets(b, faces, request) else {
        return Ok(None);
    };
    let empty = searches.map(|s| &s.no_rounds);
    let Some(plan) = search(cx, &mut budget, empty, |tick| plan(b, &to, tick))? else {
        return Ok(None);
    };
    let refused = || topology(&plan.pair);
    if !plan.nets.is_empty() || plan.onto_net || plan.flats.iter().any(|flat| flat.2) {
        // Nothing says how a net goes on past its rim. Proved to be the
        // cylinder of its rims, or the plane of its points, it is written as
        // that, and read again.
        let at = (plan.at, plan.r);
        let read = flat::net::read(b, &plan.nets, at, &plan.flats, cx, &mut budget)?;
        let Some((stock, changes)) = read else {
            return Err(refused());
        };
        // So is a net that a face of the bar is sent to.
        let mut onto = Vec::new();
        if let Request::Supports(with) = request
            && plan.onto_net
        {
            let own = b.face(plan.pair[0]).map(lump);
            let zone = b.resolution().zone().mm();
            for (id, target) in with {
                let mut target = target.clone();
                if b.face(*id).map(lump) == own && !matches!(target, Surface::Plane(_)) {
                    let flat = flat_net(&target, zone).ok_or_else(refused)?;
                    if !flat::net::on_plane(&target, flat, zone, cx, &mut budget)? {
                        return Err(refused());
                    }
                    target = Surface::Plane(flat);
                }
                onto.push((*id, target));
            }
        }
        let request = if onto.is_empty() {
            request
        } else {
            Request::Supports(&onto)
        };
        let made = cx.metered(&mut budget, |cx| leaves(&stock, faces, request, None, cx))?;
        return Ok(made.map(|made| {
            let mut made = Done::<Moved>::new(stock, changes, Report::empty(0)).then(made);
            made.report = Report {
                work: budget.used(),
                ..made.report
            };
            made
        }));
    }
    let &lift = plan.lift.first().ok_or_else(refused)?;
    let mut made = stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::delete_picks_alone(b, &[lift], cx)
                .map(Done::kind)
                .map_err(|e| match e {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    other => OffsetError::Local(other),
                })
        },
        |v| Some(&v.report),
    )?;
    // Another lump may stand where the wall is back.
    let many = b.lumps().take(2).count() > 1;
    if many {
        cx.metered(&mut budget, |cx| alone(b, lift, &made, cx))?
            .ok_or_else(refused)?;
    }
    // The rest of the edit, on the stock without that flat.
    let mut rest = Vec::new();
    let mut with = Vec::new();
    for (id, target, _) in to.iter().filter(|t| t.0 != lift) {
        let kept = made.changes.faces.kept(*id);
        let [now] = kept.as_slice() else {
            return Err(refused());
        };
        rest.push(*now);
        with.push((*now, target.clone()));
    }
    if !rest.is_empty() {
        let ask = match request {
            Request::Supports(_) => Request::Supports(&with),
            motion @ Request::Motion(_) => motion,
        };
        let moved = cx.metered(&mut budget, |cx| {
            construct(&made.body, &rest, ask, None, cx)
        })?;
        made = made.then(moved);
        if many {
            cx.metered(&mut budget, |cx| alone(b, lift, &made, cx))?
                .ok_or_else(refused)?;
        }
    }
    let own = owned(b, lift, &made).ok_or_else(refused)?;
    let face = b.face(lift).ok_or_else(refused)?;
    let asked = to.iter().find(|t| t.0 == lift);
    let target = asked.map_or_else(|| face.surface(), |t| &t.1);
    let side = asked
        .map(|t| t.2)
        .or_else(|| outward_plane(face))
        .ok_or_else(refused)?;
    let Surface::Plane(plane) = target else {
        return Err(refused());
    };
    // How far the stock reaches past that plane.
    let high = scan(cx, &mut budget, |tick| {
        let mut high = f64::NEG_INFINITY;
        for e in edges(&made.body, &own) {
            tick()?;
            high = high.max(edge_top(e, side.0, side.1)?);
        }
        Some(high)
    })?
    .ok_or_else(refused)?;
    if high <= b.resolution().zone().mm() {
        if high > 0. {
            let left = segment(&made.body, &own, &plan, high, side.1).ok_or_else(refused)?;
            made = without(made, lift, left, cx)?;
        }
        cx.metered(&mut budget, |cx| {
            crate::join::gate_moved(&mut made.body, cx)
        })?;
        made.report = Report {
            work: budget.used(),
            ..made.report
        };
        return Ok(Some(made));
    }
    let chart = [(lift, target.clone())];
    let behind = plane.frame().z().as_vec().dot(side.1) > 0.;
    let ask = Request::Supports(&chart);
    if many {
        // A plane has no end, and would part the other lumps too: what stands
        // past it of this one is taken off.
        let part = |b: &Brep, of: &[RegionId]| b.part(of, cx.doc).map(|p| p.0);
        let all: Vec<RegionId> = own.into_iter().collect();
        let stock = part(&made.body, &all).map_err(|_| refused())?;
        let cut = stage(
            cx,
            &mut budget,
            |cx| {
                scx_boolean::split(&stock, &scx_boolean::Tool::Surface(target), cx)
                    .map_err(OffsetError::Boolean)
            },
            |s| Some(&s.done.report),
        )?;
        cut.all_on_a_side().map_err(OffsetError::Boolean)?;
        let past = if behind { &cut.front } else { &cut.back };
        let waste = cut.done.body.part(past, cx.doc).map_err(|_| refused())?.0;
        let clipped = stage(
            cx,
            &mut budget,
            |cx| {
                scx_boolean::boolean(&made.body, &waste, scx_boolean::BooleanOp::Subtract, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        return capped(
            made.then(clipped.kind()),
            lift,
            target,
            Some(ask),
            cx,
            budget,
        );
    }
    section(made, lift, target, behind, Some((ask, None)), cx, budget)
}

/// The lump the flat `lift` of `b` was on, in `made`, which has no such face.
fn owned(b: &Brep, lift: FaceId, made: &Done<Moved>) -> Option<BTreeSet<RegionId>> {
    let was = lump(b.face(lift)?)?;
    let mut out = BTreeSet::new();
    for f in b.faces().filter(|f| lump(*f) == Some(was)) {
        for now in made.changes.faces.kept(f.id()) {
            out.extend(lump(made.body.face(now)?));
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Whether the lump the flat `lift` was on is proved clear of every other in
/// `made`: no two of their faces meet, and no other stands inside it.
fn alone(
    b: &Brep,
    lift: FaceId,
    made: &Done<Moved>,
    cx: &mut Cx<'_>,
) -> Result<Option<()>, OffsetError> {
    let Some(own) = owned(b, lift, made) else {
        return Ok(None);
    };
    let body = &made.body;
    let of = |id: FaceId| body.face(id).and_then(lump);
    let mut asked: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    for (f, g) in scx_check::pairs_since(body, b) {
        let (Some(a), Some(c)) = (of(f), of(g)) else {
            return Ok(None);
        };
        if own.contains(&a) != own.contains(&c) {
            asked.insert((f, g));
        }
    }
    let mut budget = cx.budget();
    let read = cx.metered(&mut budget, |cx| {
        crate::join::pairs_cross(b, body, asked.clone(), cx)
    })?;
    let Read::Clear(clear) = read else {
        return Ok(None);
    };
    if !asked.is_subset(&clear) {
        return Ok(None);
    }
    let all: Vec<RegionId> = own.iter().copied().collect();
    let Ok((stock, _)) = body.part(&all, cx.doc) else {
        return Ok(None);
    };
    // Clear of its boundary, a lump is inside it or outside it as one.
    for other in body.lumps().filter(|r| !own.contains(r)) {
        let one = BTreeSet::from([other]);
        let Some(e) = edges(body, &one).next() else {
            return Ok(None);
        };
        let before = budget.used();
        let at = e.start().point();
        let class =
            scx_bodyq::classify_point_under(&stock, at, cx.settings.proofs, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used() - before);
        match class {
            Ok(scx_bodyq::PointClass::In(r))
                if !stock.region(r).is_some_and(scx_brep::Region::is_solid) => {}
            Ok(_) => return Ok(None),
            Err(e) => {
                return match e.kind() {
                    ErrorKind::Exhausted => Err(OffsetError::Exhausted),
                    ErrorKind::Cancelled => Err(OffsetError::Stopped),
                    _ => Ok(None),
                };
            }
        }
    }
    Ok(Some(()))
}

/// The record of a segment of the wall no higher than `high`, on the lump `own`.
fn segment(
    b: &Brep,
    own: &BTreeSet<RegionId>,
    plan: &Plan,
    high: f64,
    n: Vec3,
) -> Option<scx_brep::op::Removed> {
    let z = plan.at.z().as_vec();
    // The outermost end each way holds the whole wall behind it.
    let mut caps: [Option<Side>; 2] = [None; 2];
    for f in b.faces() {
        if !lump(f).is_some_and(|r| own.contains(&r)) {
            continue;
        }
        let Some((q, m)) = outward_plane(f) else {
            continue;
        };
        if m.cross(z).length() > TANGENT_ANGLE {
            continue;
        }
        let cap = caps.get_mut(usize::from(m.dot(z) > 0.))?;
        if cap.is_none_or(|(p, _)| (q - p).dot(m) > 0.) {
            *cap = Some((q, m));
        }
    }
    let [low, top] = caps;
    let left = scx_num::interval::Ivl::new(0., high);
    let wall = Wall::new(&plan.at, plan.r);
    flat::ring::removed(left, wall.segment(left, n, [low?, top?]))?
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::units::Length;

    #[test]
    fn prepared_wall_searches_follow_the_pick_not_the_motion() {
        use scx_num::budget::{Budget, Stop};
        use scx_testkit::bodies::made::{Hole, plate};

        let doc = Document::default();
        let made = plate(
            &Frame::WORLD,
            [30.; 2],
            Length::from_mm(6.),
            &[Hole {
                centre: [15., 15.],
                radius: 3.,
            }],
            &doc,
        )
        .unwrap();
        let b = &made.body;
        let pick = [made.faces.end];
        let prepare = || crate::direct::prepare(b, &pick, &mut PlainCx::new().cx(&doc)).unwrap();
        let drag = prepare();
        let rotate = |angle| Motion::Rotate {
            point: Point3::new(15., 15., 6.),
            axis: Vec3::X.normalized().unwrap(),
            angle,
        };
        for by in [
            rotate(0.01),
            rotate(-0.02),
            Motion::Offset(Length::from_mm(0.2)),
        ] {
            let mut warm = PlainCx::new();
            let mut cold = PlainCx::new();
            let kept = drag.apply(by, &mut warm.cx(&doc)).unwrap();
            let fresh = prepare().apply(by, &mut cold.cx(&doc)).unwrap();
            assert!(kept.body.same_content(&fresh.body));
            assert_eq!(kept.report, fresh.report);
            assert_eq!(warm.charged(), cold.charged());
        }
        let searches = &drag.searches;
        assert!(searches.no_rounds.get().is_some_and(|&n| n > 0));
        let work = *searches.no_shared.get().unwrap();
        assert!(work > 1);
        for saved in [None, Some(searches)] {
            let mut pc = PlainCx::new();
            let mut tight = Budget::new(work - 1);
            assert!(matches!(
                shared::of(b, &pick, saved, &mut pc.cx(&doc), &mut tight),
                Err(OffsetError::Exhausted)
            ));
            assert_eq!(tight.used(), work);
            assert_eq!(pc.charged(), work);

            let stop = Stop::new();
            stop.set();
            let mut budget = Budget::unlimited();
            assert!(matches!(
                shared::of(
                    b,
                    &pick,
                    saved,
                    &mut pc.cx_stopping(&doc, &stop),
                    &mut budget
                ),
                Err(OffsetError::Stopped)
            ));
            assert_eq!(budget.used(), 0);
        }
    }

    #[test]
    fn a_corner_inside_the_wall_can_leave_it_on_the_next_motion() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut b = post(-8.5, 17., cx);
        for a in [0., 60.] {
            b = flat(&b, a, 7., -20., cx);
        }
        let sides: Vec<_> = b
            .faces()
            .filter(|f| outward_plane(*f).is_some_and(|(_, n)| n.z.abs() < 0.5))
            .map(Face::id)
            .collect();
        assert_eq!(sides.len(), 2);
        let searches = Searches::default();
        let ask = |d| Request::Motion(Motion::Offset(Length::from_mm(d)));
        assert!(
            leaves(&b, &sides, ask(0.1), Some(&searches), cx)
                .unwrap()
                .is_none()
        );
        assert!(searches.no_rounds.get().is_none());
        let next = leaves(&b, &sides, ask(3.), Some(&searches), cx)
            .unwrap()
            .unwrap();
        let fresh = leaves(&b, &sides, ask(3.), None, cx).unwrap().unwrap();
        assert!(next.body.same_content(&fresh.body));
        assert_eq!(next.report, fresh.report);
    }

    fn post(z: f64, long: f64, cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
        let [r, long] = [11., long].map(Length::from_mm);
        scx_make::cylinder(&at, r, long, cx).unwrap().body
    }

    /// `b` less what lies past `h` at `degrees` from X, over `z`.
    fn flat(b: &Brep, degrees: f64, h: f64, z: f64, cx: &mut Cx<'_>) -> Brep {
        let a = degrees.to_radians();
        let n = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
        let y = Vec3::Z.cross(n);
        let at = Frame::new(Point3::new(0., 0., z) + n * h - y * 40., Vec3::Z, n).unwrap();
        let tool = scx_make::block(&at, [80.; 3].map(Length::from_mm), cx)
            .unwrap()
            .body;
        boolean(b, &tool, BooleanOp::Subtract, cx).unwrap().body
    }

    /// The turn read at the edge between the two flats.
    fn read(b: &Brep) -> Option<f64> {
        let mut found = None;
        for e in b.edges() {
            let fins: Vec<_> = e.fins().map(|f| f.face).collect();
            let &[i, j] = fins.as_slice() else { continue };
            let side =
                |id| outward_plane(b.face(id).unwrap()).is_some_and(|(_, n)| n.z.abs() < 0.5);
            if !side(i) || !side(j) {
                continue;
            }
            let tick = &mut || Some(());
            let rounds = rounds(b, [i, j], &Flats(BTreeMap::new()), tick).unwrap();
            let [round] = rounds.as_slice() else {
                continue;
            };
            assert!(found.is_none());
            let run = run(b, e, tick).unwrap();
            let [p, q] = run.ends.map(Vertex::point);
            found = turn(b, round, run.id, p + (q - p) * 0.5, tick);
        }
        found
    }

    /// Two flats at half the radius, 60 degrees apart, leave exactly half a turn. The bound
    /// stands under it and within its own allowance of it wherever the flats face.
    #[test]
    fn exactly_half_a_turn_is_never_read_as_more() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        for k in [0., 17., 90., 180., 249., 300., 333.] {
            for (h, over) in [(5.5, None), (5.6, Some(true)), (5.4, Some(false))] {
                let mut b = post(-8.5, 17., cx);
                for a in [k, k + 60.] {
                    b = flat(&b, a, h, -20., cx);
                }
                let got = read(&b).unwrap();
                let true_turn = TAU - PI / 3. - 2. * scx_num::fmath::acos(h / 11.);
                assert!(got < true_turn && got > true_turn - 1e-5, "{k} {h}: {got}");
                assert_eq!(got > PI, over == Some(true), "{k} {h}: {got}");
            }
        }
    }

    /// A wall in two patches reads as the whole one: the line between them costs nothing.
    #[test]
    fn a_line_across_the_wall_does_not_change_the_turn() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        for h in [5.4, 5.5, 5.6] {
            let mut b = post(-8.5, 17., cx);
            for a in [0., 60.] {
                b = flat(&b, a, h, -20., cx);
            }
            let whole = read(&b).unwrap();
            let foot = Point3::new(
                11. * scx_num::fmath::cos(4.),
                11. * scx_num::fmath::sin(4.),
                0.,
            );
            let wall = b
                .faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Cylinder(c)
                        if f.contains_uv(c.invert(foot, None).foot().at) == Some(UvSide::Inside))
                })
                .unwrap()
                .id();
            let line = scx_curve::Line::new(foot, Vec3::Z).unwrap();
            let ivl = Extent1d::new(-9., 9.).unwrap();
            let cut = scx_boolean::Cut::over(Curve::Line(line), ivl);
            let split = scx_boolean::imprint_curves(&b, wall, &[cut], cx).unwrap();
            let split = split.done.body;
            assert!(split.faces().count() > b.faces().count());
            assert!((read(&split).unwrap() - whole).abs() < 1e-12, "{h}");
        }
    }

    /// A full foot of the same radius under the flats is one face with the wall over it. Only
    /// the wall at the height of the flats' edge counts.
    #[test]
    fn a_full_foot_below_the_flats_lends_no_turn() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        for (h, bar) in [(5., false), (6., true)] {
            let mut b = post(-28.5, 37., cx);
            for a in [0., 60.] {
                b = flat(&b, a, h, -8.5, cx);
            }
            assert_eq!(read(&b).unwrap() > PI, bar, "{h}");
        }
    }

    /// A cap of the same radius on the same foot is a contour of its own beside the flats. It
    /// adds nothing, and the move builds with it as without it.
    #[test]
    fn a_cap_beside_the_flats_lends_no_turn() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut bar = post(-8.5, 17., cx);
        for a in [0., 60.] {
            bar = flat(&bar, a, 5.4, -20., cx);
        }
        let at = Frame::new(Point3::new(-20., -20., -15.), Vec3::Z, Vec3::X).unwrap();
        let foot = scx_make::block(&at, [40., 40., 6.5].map(Length::from_mm), cx).unwrap();
        let stood = boolean(&foot.body, &bar, BooleanOp::Union, cx).unwrap();
        let whole = post(-8.5, 17., cx);
        let cap = flat(&whole, 180., -10.9, -20., cx);
        let both = boolean(&stood.body, &cap, BooleanOp::Union, cx).unwrap();
        let alone = read(&bar).unwrap();
        for (b, faces) in [(&stood.body, 10), (&both.body, 13)] {
            assert_eq!(b.lumps().count(), 1);
            assert!((read(b).unwrap() - alone).abs() < 1e-12);
            assert!(alone < PI);
            let sides: Vec<FaceId> = b
                .faces()
                .filter(|f| {
                    outward_plane(*f).is_some_and(|(p, n)| {
                        n.z.abs() < 0.5 && (n.dot(p.to_vec()) - 5.4).abs() < 1e-9
                    })
                })
                .map(Face::id)
                .collect();
            assert_eq!(sides.len(), 2);
            let by = Motion::Offset(Length::from_mm(5.));
            let moved = crate::direct::move_faces(b, &sides, by, cx).unwrap();
            assert_eq!(moved.body.faces().count(), faces);
        }
    }

    /// A third flat across the bar stands on the contour of the other two: the wall on both
    /// sides of it counts.
    #[test]
    fn a_third_flat_is_on_the_same_contour() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut b = post(-8.5, 17., cx);
        for (a, h) in [(0., 9.), (40., 9.), (200., 9.)] {
            b = flat(&b, a, h, -20., cx);
        }
        let true_turn = TAU - 40_f64.to_radians() - 4. * scx_num::fmath::acos(9. / 11.);
        let got = read(&b).unwrap();
        assert!(got < true_turn && got > true_turn - 1e-4, "{got}");
    }

    /// Near the top of an ellipse a small error in height goes far along it. What a pass may
    /// be off by holds the passes at both ends of that error.
    #[test]
    fn a_pass_near_the_top_of_an_ellipse_allows_for_the_slope_there() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let whole = post(-8.5, 37., cx);
        let n = Vec3::new(0.6, 0., 0.8);
        let at = Frame::new(Point3::new(0., 0., 0.) - Vec3::Y * 40., n, Vec3::X).unwrap();
        let at = Frame::new(at.origin() - at.x().as_vec() * 40., n, Vec3::X).unwrap();
        let tool = scx_make::block(&at, [80.; 3].map(Length::from_mm), cx).unwrap();
        let cut = boolean(&whole, &tool.body, BooleanOp::Subtract, cx).unwrap();
        let e = cut
            .body
            .edges()
            .find(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Ellipse(_),
                        ..
                    }
                )
            })
            .unwrap();
        let high = 11. * 0.75;
        let zone = 0.009 * high;
        let pass = |h: f64, zone: f64| {
            passes_of(
                e,
                [Point3::ORIGIN; 2],
                Point3::new(0., 0., h * high),
                Vec3::Z,
                zone,
            )
            .unwrap()
        };
        for side in [0.99, -0.99] {
            let near = pass(side, zone);
            assert_eq!(near.len(), 2);
            for h in [side - 0.009, side + 0.009] {
                for (&(p, off), (q, _)) in near.iter().zip(pass(h, 1e-9)) {
                    assert!((p - q).length() <= off, "{side} {h}");
                    assert!(about(off, 11.) > 0.0968);
                }
            }
        }
    }

    /// The upper bound is an angle at every size, and holds the wall wherever the chart starts
    /// and whichever way it goes about the axis.
    #[test]
    fn the_most_a_wall_can_go_is_an_angle_at_every_size() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let half = |h: f64| scx_num::fmath::acos(h / 11.);
        let forty = f64::to_radians(40.);
        // A bar with two flats, one with the seam on a flat, and a bulge about X.
        let walls = [
            (&[(0., 10.), (40., 10.)][..], TAU - forty - 2. * half(10.)),
            (&[(180., 10.), (220., 10.)], TAU - forty - 2. * half(10.)),
            (&[(180., -9.)], 2. * half(9.)),
        ];
        for size in [0.05, 1., 1.9] {
            for (flats, turn) in walls {
                for seam in [0., 20., 50., 130., 180., 300.] {
                    for up in [Vec3::Z, -Vec3::Z] {
                        let a = f64::to_radians(seam);
                        let x = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
                        let at = Frame::new(Point3::ORIGIN - up * (8.5 * size), up, x).unwrap();
                        let [r, long] = [11. * size, 17. * size].map(Length::from_mm);
                        let mut b = scx_make::cylinder(&at, r, long, cx).unwrap().body;
                        for &(degrees, h) in flats {
                            b = flat(&b, degrees, h * size, -20., cx);
                        }
                        let walls = b
                            .faces()
                            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
                        let round = Round {
                            at: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                            r: 11. * size,
                            nets: Vec::new(),
                            patches: walls.map(Face::id).collect(),
                        };
                        let got = most(&b, &round, Point3::ORIGIN, &mut || Some(())).unwrap();
                        assert!(got >= turn, "{size} {flats:?} {seam} {up:?}: {got} {turn}");
                    }
                }
            }
        }
    }

    /// A wall and the round foot right under it are one face, whose chart goes all the way
    /// round. At the height of the wall it counts for the wall alone, whole and cut in two
    /// level with the section, wherever the seam is and at every size: a plate with a bulged end
    /// for under half a turn, a bar for more. In the foot, where the seam at most is near, and
    /// level with its top it counts for a full turn.
    #[test]
    fn a_foot_in_one_face_with_the_wall_counts_at_its_own_height() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let plate = 2. * scx_num::fmath::atan2(8., 57_f64.sqrt());
        let bar = TAU - f64::to_radians(40.) - 2. * scx_num::fmath::acos(10. / 11.);
        for size in [0.05, 1., 1.9] {
            for (flats, turn) in [
                (&[(180., 4.), (90., 8.), (270., 8.)][..], plate),
                (&[(0., 10.), (40., 10.)], bar),
            ] {
                for seam in [0., 20., 130., 180., 300.] {
                    for up in [Vec3::Z, -Vec3::Z] {
                        let a = f64::to_radians(seam);
                        let x = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
                        let low = if up.z > 0. { -12.5 } else { 8.5 };
                        let at = Frame::new(Point3::new(0., 0., low * size), up, x).unwrap();
                        let [r, long] = [11. * size, 21. * size].map(Length::from_mm);
                        let mut b = scx_make::cylinder(&at, r, long, cx).unwrap().body;
                        for &(degrees, h) in flats {
                            b = flat(&b, degrees, h * size, -8.5 * size, cx);
                        }
                        let of = |b: &Brep| Round {
                            at: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                            r: 11. * size,
                            nets: Vec::new(),
                            patches: b
                                .faces()
                                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                                .map(Face::id)
                                .collect(),
                        };
                        let whole = of(&b);
                        assert_eq!(whole.patches.len(), 1);
                        let ring =
                            scx_curve::Circle::new(whole.at, r, scx_num::frame::Sense::Forward)
                                .unwrap();
                        let ring = scx_boolean::Cut::whole(Curve::Circle(ring));
                        let cut = scx_boolean::imprint_curves(&b, whole.patches[0], &[ring], cx)
                            .unwrap()
                            .done
                            .body;
                        assert!(of(&cut).patches.len() > 1);
                        for b in [&b, &cut] {
                            let read = |z: f64| {
                                let s = Point3::new(0., 0., z * size);
                                most(b, &of(b), s, &mut || Some(())).unwrap()
                            };
                            let got = read(0.);
                            assert!(
                                got >= turn && got < turn + 1e-3,
                                "{size} {flats:?} {seam} {up:?}: {got} {turn}"
                            );
                            for z in [-10., -8.5] {
                                assert!(read(z) > TAU - 1e-9, "{size} {flats:?} {seam} {z}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// The wall of a bar with two flats, which it has in one face, and its round.
    fn one_wall(b: &Brep) -> Round {
        let round = Round {
            at: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            r: 11.,
            nets: Vec::new(),
            patches: b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(Face::id)
                .collect(),
        };
        assert_eq!(round.patches.len(), 1);
        round
    }

    fn measured(mm: f64) -> std::sync::Arc<scx_num::cert::Recorded> {
        std::sync::Arc::new(scx_num::cert::Recorded {
            acc: scx_num::units::Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        })
    }

    /// `b`, whose rim above 8.49999 has an image on the wall that dips by `dip` in its middle. The
    /// edge is as it was, and the use says that its image may be 0.01 off. A finished, clean body.
    fn dipped(b: &Brep, dip: f64, doc: Document, cx: &mut Cx<'_>) -> Brep {
        let wall = one_wall(b).patches[0];
        let rim: Vec<EdgeId> = b
            .face(wall)
            .unwrap()
            .uses()
            .map(Use::edge)
            .filter(|e| [e.start(), e.end()].iter().all(|v| v.point().z > 8.49999))
            .map(Edge::id)
            .collect();
        let &[rim] = rim.as_slice() else {
            panic!("{rim:?}");
        };
        let mut draft = b.edit();
        let loops = draft.face_mut(wall).unwrap().loops.iter_mut();
        let rim = loops
            .flat_map(|l| &mut l.uses)
            .find(|u| u.edge == rim)
            .unwrap();
        let scx_brep::UseGeom::Pcurve { curve, interval } = &rim.geom else {
            panic!("a rim has an image");
        };
        let (curve, interval) = (curve.clone(), *interval);
        let at = |k: u32| {
            if k == 512 {
                interval.max()
            } else {
                interval.min() + interval.length() * f64::from(k) / 512.
            }
        };
        let middle = 0.5 * (curve.point(at(0)).x + curve.point(at(512)).x);
        let points: Vec<[f64; 2]> = (0..=512)
            .map(|k| {
                let p = curve.point(at(k));
                let low = if (p.x - middle).abs() < 1. { dip } else { 0. };
                [p.x, p.y - low]
            })
            .collect();
        let mut knots = vec![at(0)];
        knots.extend((0..=512).map(at));
        knots.push(at(512));
        let line = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let image = NurbsCurve::new(line, points, None).unwrap();
        rim.geom = scx_brep::UseGeom::Pcurve {
            curve: scx_curve::Curve2::Nurbs(std::sync::Arc::new(image)),
            interval,
        };
        rim.bound = Some(measured(0.01));
        let out = draft.finish(&doc).unwrap().0;
        let checked = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
        assert!(checked.is_clean());
        out
    }

    /// The image of an edge on the wall may dip where the edge does not, by as much as its use
    /// says. Under the rim's own height, but within that, the wall is not read from the edges: the
    /// one point between the uprights stands in the dip, outside, with 240 degrees of wall round it.
    #[test]
    fn a_rim_whose_image_dips_to_the_section_keeps_the_box() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut b = post(-12.5, 21., cx);
        for a in [0., 40.] {
            b = flat(&b, a, 10., -8.5, cx);
        }
        let round = one_wall(&b);
        let low = dipped(&b, 0.001, doc, cx);
        let read =
            |b: &Brep, z: f64| most(b, &round, Point3::new(0., 0., z), &mut || Some(())).unwrap();
        let turn = TAU - f64::to_radians(40.) - 2. * scx_num::fmath::acos(10. / 11.);
        for (b, z) in [(&b, 0.), (&b, 8.4997), (&low, 0.)] {
            let got = read(b, z);
            assert!(got >= turn && got < turn + 1e-3, "{z}: {got} {turn}");
        }
        let got = read(&low, 8.4997);
        assert!(got > TAU - 1e-9, "{got}");
    }

    /// Flats 60 degrees apart at 5.4 leave a little under half a turn, 3.120660. With the dip at
    /// the height of their edge the point between the uprights stands outside, and the turn was
    /// read the other way about, 3.162519: the wall would have come back. It is not known there.
    #[test]
    fn a_dip_in_the_rim_s_image_does_not_turn_the_wall_about() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut b = post(-12.5, 21., cx);
        for a in [0., 60.] {
            b = flat(&b, a, 5.4, 8.4994, cx);
        }
        let turn = TAU - PI / 3. - 2. * scx_num::fmath::acos(5.4 / 11.);
        let got = read(&b).unwrap();
        assert!(got < turn && got > turn - 2e-2, "{got} {turn}");
        for dip in [0.0004, 0.001] {
            assert_eq!(read(&dipped(&b, dip, doc, cx)), None, "{dip}");
        }
    }

    /// An upright of the wall in two pieces is one run. What the image of either piece may be off
    /// by counts where that piece is near the section, whichever comes first, and not elsewhere.
    #[test]
    fn a_loose_piece_of_a_split_edge_counts_at_its_own_height() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut b = post(-8.5, 17., cx);
        for a in [0., 40.] {
            b = flat(&b, a, 10., -20., cx);
        }
        let wall = one_wall(&b).patches[0];
        let upright = |b: &Brep| -> Vec<EdgeId> {
            b.face(wall)
                .unwrap()
                .uses()
                .map(Use::edge)
                .filter(|e| e.fins().any(|f| f.face != wall))
                .filter(|e| (e.start().point().z - e.end().point().z).abs() > 1.)
                .map(Edge::id)
                .collect()
        };
        let whole = read(&b).unwrap();
        // Parted over the section, and under it.
        for past in [2., -2.] {
            let edge = b.edge(upright(&b)[0]).unwrap();
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                panic!("a straight edge");
            };
            let split = scx_local::split_edge(&b, edge.id(), interval.mid() + past, cx).unwrap();
            let split = split.done.body;
            assert!((read(&split).unwrap() - whole).abs() < 1e-9);
            let pieces = upright(&split);
            assert_eq!(pieces.len(), 3);
            for id in pieces {
                let ends = split.edge(id).unwrap();
                let [p, q] = [ends.start(), ends.end()].map(|v| v.point().z);
                let mut draft = split.edit();
                let loops = draft.face_mut(wall).unwrap().loops.iter_mut();
                let mut uses = loops.flat_map(|l| &mut l.uses);
                uses.find(|u| u.edge == id).unwrap().bound = Some(measured(0.01));
                let loose = draft.finish(&doc).unwrap().0;
                let got = read(&loose);
                if p * q < 0. {
                    assert_eq!(got, None, "{past} {p} {q}");
                } else {
                    assert!((got.unwrap() - whole).abs() < 1e-9, "{past} {p} {q}");
                }
            }
        }
    }

    /// An edge that is no line and no level circle, near the section: the box stands.
    #[test]
    fn a_patch_with_an_oblique_rim_near_the_section_keeps_its_box() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let b = post(-12.5, 21., cx);
        let n = Vec3::new(0.3, 0., 1.).normalized().unwrap().as_vec();
        let at = Frame::new(Point3::ORIGIN - Vec3::new(40., 40., 0.), n, Vec3::Y).unwrap();
        let tool = scx_make::block(&at, [160.; 3].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let round = Round {
            at: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            r: 11.,
            nets: Vec::new(),
            patches: b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(Face::id)
                .collect(),
        };
        // The rim comes down to the section where the wall is lowest.
        let got = most(&b, &round, Point3::ORIGIN, &mut || Some(())).unwrap();
        assert!(got >= TAU, "{got}");
    }

    /// A wide wall whose axis leans within what is one axis: its rim crosses the section though
    /// both corners of its chart stand on one side of it. Over the section and under it, the
    /// wall is counted.
    #[test]
    fn a_wall_whose_leaning_rim_crosses_the_section_is_counted() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        for side in [1., -1.] {
            let foot = Point3::new(0., 0., -0.0002 * side);
            let at = Frame::new(foot, Vec3::new(-8e-9, 0., side), Vec3::X).unwrap();
            let [r, long] = [100_000., 1.].map(Length::from_mm);
            let b = scx_make::cylinder(&at, r, long, cx).unwrap().body;
            let walls = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
            let round = Round {
                at: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                r: r.mm(),
                nets: Vec::new(),
                patches: walls.map(Face::id).collect(),
            };
            // The rim stands 0.0002 past the section less 0.0008 cos: under it to cos 0.25.
            let turn = TAU - 2. * scx_num::fmath::acos(0.25);
            let got = most(&b, &round, Point3::ORIGIN, &mut || Some(())).unwrap();
            assert!(got >= turn, "{side}: {got} {turn}");
        }
    }

    /// The rims of a wall written as nets are the circles they were. What lies between them is
    /// not followed: `by_rims` reads such a wall.
    #[test]
    fn the_contour_is_not_followed_over_nets() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut b = post(-8.5, 17., cx);
        for a in [0., 40.] {
            b = flat(&b, a, 10., -20., cx);
        }
        assert!(read(&b).unwrap() > PI);
        let mut draft = b.edit();
        for f in b.faces() {
            if matches!(f.surface(), Surface::Cylinder(_)) {
                let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
                let net = std::sync::Arc::new(net).with_smooth_periods();
                draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(net);
                draft
                    .write_pcurves_fitting(
                        f.id(),
                        &doc,
                        scx_brep::op::Proofs::Prove,
                        &mut scx_num::budget::Budget::unlimited(),
                        &scx_num::budget::Stop::new(),
                    )
                    .unwrap();
            }
        }
        assert_eq!(read(&draft.finish(&doc).unwrap().0), None);
    }
}
