// Written for solidcorex. Apache-2.0.
//! A keyway of a round wall, an opening that runs out through one end of the wall or through both (PF9114).
//!
//! Its rim is no closed run: it is a stretch of the wall's end. Square to the wall its two sides would part over
//! raised text as those of a slot do (31/30 of its width over 1 mm on a radius of 30), so it is closed past
//! the wall's ends and goes on straight as one.
//!
//! One flat face alone is no channel, whatever ends it: the wall is cut off there as at a chamfer, and the
//! slab stands square to it (PF6779).

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::rims::middle;
use super::slab::{Across, Hole, passes, radii};
use super::straight::{self, Chain, Section};

fn ends((e, _, ahead): &(Edge<'_>, FaceId, bool)) -> [VertexId; 2] {
    let (a, b) = (e.start().id(), e.end().id());
    if *ahead { [a, b] } else { [b, a] }
}

fn turned(chain: &mut Chain<'_>) {
    chain.reverse();
    for (_, _, ahead) in chain {
        *ahead = !*ahead;
    }
}

/// The channels of the round wall `wall` with the boundary `rims`, those of `holes` left out.
pub(super) fn channels(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    rims: &[Edge<'_>],
    holes: &[Hole],
    depth: f64,
    cx: &Cx<'_>,
) -> Vec<Hole> {
    let zone = cx.doc.resolution().zone().mm();
    let on = wall
        .first()
        .and_then(|&f| body.face(f))
        .map(|f| (f.id(), f.surface()));
    let Some((face, Surface::Cylinder(c))) = on else {
        return Vec::new();
    };
    let (o, a, r) = (
        c.frame().origin(),
        Vec3::from(c.frame().z()),
        c.radius().mm(),
    );
    let height = |p: Point3| (p - o).dot(a);
    // the wall's circles about its axis, the least and the greatest height of them its ends
    let round = |e: &Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(k),
            ..
        } if Vec3::from(k.frame().z()).cross(a).length() * r <= zone => {
            Some(height(k.frame().origin()))
        }
        _ => None,
    };
    let rims: Vec<&Edge<'_>> = rims
        .iter()
        .filter(|e| !holes.iter().any(|h| h.rim.contains(&e.id())))
        .collect();
    let levels = || rims.iter().filter_map(|e| round(e));
    let (lo, hi) = (
        levels().fold(f64::INFINITY, f64::min),
        levels().fold(f64::NEG_INFINITY, f64::max),
    );
    let at_end = |h: f64| (h - lo).abs() <= zone || (h - hi).abs() <= zone;
    let (caps, mut left): (Vec<&Edge<'_>>, Vec<&Edge<'_>>) = rims
        .iter()
        .copied()
        .partition(|e| round(e).is_some_and(at_end));
    // what is between the ends, in chains from one end to the other or back to the same
    let mut chains: Vec<Chain<'_>> = Vec::new();
    let tips: BTreeSet<VertexId> = caps
        .iter()
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    while let Some(k) = left
        .iter()
        .position(|e| tips.contains(&e.start().id()) || tips.contains(&e.end().id()))
    {
        let first = left.swap_remove(k);
        let mut chain: Chain<'_> = Vec::new();
        let mut next = Some((first, tips.contains(&first.start().id())));
        while let Some((e, ahead)) = next.take() {
            let Some(by) = e.fins().map(|f| f.face).find(|f| !wall.contains(f)) else {
                return Vec::new();
            };
            let Some(e) = body.edge(e.id()) else {
                return Vec::new();
            };
            let to = if ahead { e.end().id() } else { e.start().id() };
            chain.push((e, by, ahead));
            if !tips.contains(&to)
                && let Some(k) = left
                    .iter()
                    .position(|e| e.start().id() == to || e.end().id() == to)
            {
                let e = left.swap_remove(k);
                next = Some((e, e.start().id() == to));
            }
        }
        chains.push(chain);
    }
    let point = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
    let tip = |c: &Chain<'_>| {
        let from = point(*ends(c.first()?).first()?)?;
        let to = point(*ends(c.last()?).last()?)?;
        Some([from, to])
    };
    let mut out = Vec::new();
    let mut through: Vec<(f64, Chain<'_>)> = Vec::new();
    let x = Vec3::from(c.frame().x());
    let y = a.cross(x);
    let angle = |p: Point3| fmath::atan2((p - o).dot(y), (p - o).dot(x)).rem_euclid(TAU);
    // past an end: clear of it by more than the slab
    let past = |p: Point3| {
        let out = if (height(p) - lo).abs() < (height(p) - hi).abs() {
            -1.0
        } else {
            1.0
        };
        a * (out * (depth.abs() + 1.0))
    };
    let mut take = |chains: Vec<Chain<'_>>| {
        let with: Option<Vec<_>> = chains
            .into_iter()
            .map(|c| tip(&c).map(|[_, to]| (c, past(to))))
            .collect();
        let slab = radii(body, face, c.radius().mm(), depth);
        out.extend(with.and_then(|with| channel(body, &with, c.frame(), slab, zone)));
    };
    for mut chain in chains {
        let Some([from, to]) = tip(&chain) else {
            continue;
        };
        if !at_end(height(from)) || !at_end(height(to)) {
            continue;
        }
        if (height(from) - height(to)).abs() <= zone {
            take(vec![chain]);
        } else {
            let down = height(from) > height(to);
            if down {
                turned(&mut chain);
            }
            through.push((angle(if down { to } else { from }), chain));
        }
    }
    // Two that run from end to end have the wall between them or an opening: an arc of the wall's end lies
    // over the one, and none over the other.
    through.sort_by(|p, q| p.0.total_cmp(&q.0));
    let arcs: Vec<f64> = caps.iter().filter_map(|e| middle(**e)).map(angle).collect();
    for k in 0..through.len() {
        let next = (k + 1) % through.len();
        let (Some((from, up)), Some((to, down))) = (through.get(k), through.get(next)) else {
            continue;
        };
        let turn = (to - from).rem_euclid(TAU);
        if next != k && !arcs.iter().any(|m| (m - from).rem_euclid(TAU) < turn) {
            let mut down = down.clone();
            turned(&mut down);
            take(vec![up.clone(), down]);
        }
    }
    out
}

/// The opening between `chains`, each with the step past the end it comes to, where all its sides are proved to
/// run one way square to the wall's axis and out through the slab on one side of it.
fn channel(
    body: &Brep,
    chains: &[(Chain<'_>, Vec3)],
    on: &scx_num::frame::Frame,
    slab: [Ivl; 2],
    zone: f64,
) -> Option<Hole> {
    let a = Vec3::from(on.z());
    let sides: BTreeSet<FaceId> = chains
        .iter()
        .flat_map(|(c, _)| c.iter().map(|(_, by, _)| *by))
        .collect();
    let by: Vec<FaceId> = sides.iter().copied().collect();
    let mut ways = straight::ways(body, &by);
    // planes along the axis all: the way in them square to it
    if let Some(Surface::Plane(p)) = body.face(*by.first()?).map(scx_brep::Face::surface) {
        ways.extend(a.cross(p.frame().z().into()).normalized().map(Vec3::from));
    }
    ways.into_iter().find_map(|way| {
        let x = way.cross(a).normalized()?;
        let section = Section::open(body, chains, (way, x.into()), zone)?;
        let ends = passes(&section.frame, section.extent(), on, slab)?;
        let way = Vec3::from(section.frame.z());
        let length = (Ivl::from(ends[1]) - Ivl::from(ends[0])).hi;
        let runs = sides.iter().all(|&f| {
            body.face(f)
                .and_then(|f| straight::drift(f.surface(), way, length))
                .is_some_and(|d| d <= zone)
        });
        // all of the rim on the side the way goes out at: a flat's two edges are on two
        // the end inside the wall is the far one from the rim
        let out = if ends[0].abs() > ends[1].abs() {
            1.0
        } else {
            -1.0
        };
        let one_side = chains.iter().flat_map(|(c, _)| c).all(|(e, _, _)| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| (*p - on.origin()).dot(way) * out > 0.0)
        });
        let square = way.dot(a).abs() * length <= zone;
        (runs && one_side && square).then(|| Hole {
            rim: chains
                .iter()
                .flat_map(|(c, _)| c.iter().map(|(e, _, _)| e.id()))
                .collect::<BTreeSet<EdgeId>>(),
            along: way,
            across: Across::Section(section, ends),
        })
    })
}
