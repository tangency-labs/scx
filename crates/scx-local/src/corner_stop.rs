// Written for solidcorex. Apache-2.0.
//! A plane face moved away from the corner it stands at, where the face behind that corner
//! should show beside it (row PF9536).
//!
//! A notch, a bevel or a round that ends part way along an edge has a small plane face for its
//! end. Where that end stands at the corner of another wall, three faces share one straight line:
//! the wall runs along it, first beside the end, then beside the face the notch was cut from (the
//! post). Moved along the notch, the end leaves the line. The wall has no business there, it
//! stops at the line as it does all the way up: what the end now meets is the post, uncovered
//! down to the notch's floor. The replacement and the swept space keep the faces round the end as
//! they are, so both would run the wall on past the post to meet the end, a lip outside the part
//! (or a slit into it, where the notch is a fill).
//!
//! Where the end's new plane passes the notch's edge on the post altogether (the two are parallel, say)
//! the end does not end on the post, and the wall runs on beside a step, as ever. That edge is
//! followed over the vertices that cut it, and over a seam of either face: how it is divided
//! changes nothing. All is read from the stored curves and nets, so it holds with geometry
//! promotion off, and where a spline's reach is not told the edge counts as reaching.

use std::collections::BTreeSet;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Vertex};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

/// How many places of a spline edge are read between its ends for how far it comes at least.
const READ: u32 = 8;

/// The faces across `e` from `g`, where there is just one.
fn across(e: Edge<'_>, g: FaceId) -> Option<FaceId> {
    let mut others = e.fins().map(|x| x.face).filter(|&x| x != g);
    others.next().filter(|_| others.next().is_none())
}

fn on(e: Edge<'_>, g: FaceId) -> bool {
    e.fins().any(|x| x.face == g)
}

fn other_end<'a>(e: Edge<'a>, v: Vertex<'a>) -> Vertex<'a> {
    if e.start().id() == v.id() {
        e.end()
    } else {
        e.start()
    }
}

/// Whether the edge is one straight line, as stored.
fn straight(e: Edge<'_>, zone: f64) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, zone).is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The corners of `e`, a straight edge of `wall`, where `wall` goes on in line with it beside
/// another face, with that face.
fn posts(e: Edge<'_>, wall: FaceId, zone: f64) -> Vec<(Vertex<'_>, FaceId)> {
    let mut found = Vec::new();
    for (v, foot) in [(e.start(), e.end()), (e.end(), e.start())] {
        let Some(along) = (v.point() - foot.point()).normalized() else {
            continue;
        };
        for g in v.edges() {
            if g.id() == e.id() || !on(g, wall) || !straight(g, zone) {
                continue;
            }
            let on_from_v = other_end(g, v).point() - v.point();
            let goes_on = on_from_v.dot(along.as_vec()) > zone
                && on_from_v.cross(along.as_vec()).length() <= zone;
            if let Some(post) = across(g, wall).filter(|&p| goes_on && !on(e, p)) {
                found.push((v, post));
            }
        }
    }
    found
}

/// Whether `f` is such an end at a corner of `wall` (module docs).
pub(crate) fn ends_at(body: &Brep, f: FaceId, wall: FaceId, zone: f64) -> bool {
    body.face(f).into_iter().flat_map(Face::uses).any(|u| {
        let e = u.edge();
        across(e, f) == Some(wall) && straight(e, zone) && !posts(e, wall, zone).is_empty()
    })
}

/// The plane an end goes to, seen from where the end stands.
struct Past {
    origin: Point3,
    way: Vec3,
    zone: f64,
}

impl Past {
    /// How far past the plane a point stands, along the way.
    fn of(&self, p: Point3) -> f64 {
        self.way.dot(p - self.origin)
    }

    fn ends(&self, e: Edge<'_>) -> f64 {
        self.of(e.start().point()).max(self.of(e.end().point()))
    }

    /// How far past the plane the edge comes, a bulge between its ends included: at least, and at
    /// most.
    fn most(&self, e: Edge<'_>) -> (f64, f64) {
        let ends = self.ends(e);
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return (ends, ends);
        };
        if straight(e, self.zone) {
            return (ends, ends);
        }
        if let Some((lo, hi)) =
            scx_curve::circle_gap::distance_range(curve, *interval, self.origin, self.way)
        {
            return (hi.max(lo), hi.max(lo));
        }
        let (a, b) = (interval.min(), interval.max());
        let step = (b - a) / f64::from(READ);
        let least = (1..READ).fold(ends, |m, i| {
            m.max(self.of(curve.point(a + step * f64::from(i))))
        });
        let most = curve
            .hull_points(a, b)
            .map_or(f64::INFINITY, |(hull, off)| {
                let far = hull.iter().fold(ends, |m, &p| m.max(self.of(p)));
                far + off * 3.0_f64.sqrt()
            });
        (least, most)
    }

    /// Whether the edge `first` between `post` and the notch, going on from `from` over as many
    /// pieces as it is cut into, has a point past the plane. Each edge is read once.
    fn reaches<'a>(&self, body: &'a Brep, post: FaceId, from: Vertex<'a>, first: Edge<'a>) -> bool {
        let of = |f: FaceId| body.face(f).map(Face::surface);
        let (Some(host), Some(notch)) = (of(post), across(first, post).and_then(of)) else {
            return true;
        };
        let Some(over) = body.bounding_box() else {
            return true;
        };
        let same = |f: FaceId, s: &Surface| {
            of(f).is_some_and(|g| same_surface(g, s, &over, body.resolution()))
        };
        let (mut at, mut e) = (from, first);
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        loop {
            if self.most(e).1 > self.zone {
                return true;
            }
            seen.insert(e.id());
            at = other_end(e, at);
            let next = at.edges().find(|g| {
                let mut fins = g.fins().map(|x| x.face);
                let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
                    return false;
                };
                !seen.contains(&g.id())
                    && ((same(p, host) && same(q, notch)) || (same(q, host) && same(p, notch)))
            });
            let Some(next) = next else {
                return false;
            };
            e = next;
        }
    }
}

/// Whether `f`, moved onto `to`, leaves a corner past which it would end on another face than the
/// wall it stands beside (module docs). A wall that `moves` with it takes its own corner along.
/// `false` where `to` is neither a plane nor a flat net.
pub(crate) fn uncovers_the_next(
    body: &Brep,
    f: Face<'_>,
    to: &Surface,
    moves: impl Fn(FaceId) -> bool,
    zone: f64,
) -> bool {
    let net;
    let frame = if let Surface::Plane(p) = to {
        p.frame()
    } else {
        net = crate::loops::flat_net(to, zone);
        let Some(frame) = &net else {
            return false;
        };
        frame
    };
    let (origin, z) = (frame.origin(), frame.z().as_vec());
    let Some(here) = f.uses().next().map(|u| u.start().point()) else {
        return false;
    };
    let way = if z.dot(here - origin) > 0.0 { -z } else { z };
    let past = Past { origin, way, zone };
    f.uses().any(|u| {
        let e = u.edge();
        let Some(wall) = across(e, f.id()).filter(|&w| straight(e, zone) && !moves(w)) else {
            return false;
        };
        let at = past.ends(e);
        // A round wall that bulges on past its corner, with both its ends behind it, still
        // bounds the end there.
        let behind = body
            .face(wall)
            .is_some_and(|w| w.uses().all(|x| past.most(x.edge()).0 <= at + zone));
        behind
            && posts(e, wall, zone).into_iter().any(|(v, post)| {
                v.edges().any(|r| {
                    on(r, post) && !on(r, wall) && !on(r, f.id()) && past.reaches(body, post, v, r)
                })
            })
    })
}
