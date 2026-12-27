// Written for solidcorex. Apache-2.0.
//! Which old piece of the wall, and which old edge of its two rims, each new one is part of.
//! Healing makes one piece of the two beside the flat and the cut parts it again, so the log
//! says that each came from both. A saved pick on one side of the flat would then take both.
//! Here a piece is part of each old one that it shares an arc about the axis with. One that
//! shares none lies where a flat was. It goes with the piece between the same flats, read from
//! the flats beside it and not from the distance, and with none where they do not say which.
//!
//! The flat is cut anew, with new edges. Its chord at an end is the old chord there, a side is
//! the old side on that hand of the flat's middle, and a corner is the old one of that chord
//! and that side. Where the chord shrinks to a point both of its corners go there.
use super::{Brep, Done, FaceId, Moved, OffsetError, Surface, VertexId, topology};
use crate::thin::outward_plane;
use scx_brep::op::Report;
use scx_brep::{Changes, Document, EdgeId, EntityChanges, Origin, Origins, Tracked, Vertex};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Cylinder;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

/// Where an arc starts about the axis, and how far it goes on from there.
#[derive(Clone, Copy)]
struct Arc {
    from: f64,
    angle: f64,
}

/// An edge between a piece of the wall and an end of the bar.
#[derive(Clone, Copy)]
struct Part {
    edge: EdgeId,
    wall: FaceId,
    arc: Arc,
}

/// The wall's rim at an end of the bar from one flat to the next: in several edges where the
/// wall's seam ends on it.
struct Rim {
    end: usize,
    /// The flats it starts and stops at, by their old names; none for a whole circle.
    flats: [Option<FaceId>; 2],
    arc: Arc,
    parts: Vec<Part>,
}

/// The old entities each new one is part of.
type Links<I> = BTreeMap<I, BTreeSet<I>>;

/// The rims of `b`. `called` gives the old name of a flat that has another now.
fn rims(
    b: &Brep,
    ends: [FaceId; 2],
    [origin, x, y]: [Vec3; 3],
    called: &BTreeMap<FaceId, FaceId>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Rim>> {
    let at = |p: Point3| {
        let r = p - Point3::ORIGIN - origin;
        scx_num::fmath::atan2(r.dot(y), r.dot(x))
    };
    let flat = |v: Vertex<'_>| {
        let on = v.edges().flat_map(|e| e.fins().map(|fin| fin.face));
        on.filter(|f| !ends.contains(f))
            .find(|&f| {
                matches!(
                    b.face(f).map(scx_brep::Face::surface),
                    Some(Surface::Plane(_))
                )
            })
            .map(|f| called.get(&f).copied().unwrap_or(f))
    };
    // By the end and the vertex that each starts at: where it stops, and the flats there.
    let mut parts = BTreeMap::new();
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Cylinder(_)) {
            continue;
        }
        for u in f.uses() {
            tick()?;
            let e = u.edge();
            let Some(end) = ends
                .iter()
                .position(|&end| e.fins().any(|fin| fin.face == end))
            else {
                continue;
            };
            let [a, z] = [e.start().point(), e.end().point()].map(at);
            let middle = (at(e.middle()?) - a).rem_euclid(TAU);
            let on = (z - a).rem_euclid(TAU);
            let (from, angle, [start, stop]) = if e.start().id() == e.end().id() {
                (a, TAU, [e.start(), e.end()])
            } else if middle < on {
                (a, on, [e.start(), e.end()])
            } else {
                (z, TAU - on, [e.end(), e.start()])
            };
            let part = Part {
                edge: e.id(),
                wall: f.id(),
                arc: Arc { from, angle },
            };
            parts.insert(
                (end, start.id()),
                (part, stop.id(), [flat(start), flat(stop)]),
            );
        }
    }
    let mut out = Vec::new();
    // Those that start at a flat first. What is left then is a whole circle.
    let (first, rest): (Vec<_>, Vec<_>) = parts
        .iter()
        .map(|(&at, (_, _, flats))| (at, flats[0]))
        .partition(|(_, flat)| flat.is_some());
    for ((end, start), flat) in first.into_iter().chain(rest) {
        let Some((part, mut stop, [_, mut last])) = parts.remove(&(end, start)) else {
            continue;
        };
        let mut rim = Rim {
            end,
            flats: [flat, None],
            arc: part.arc,
            parts: vec![part],
        };
        while last.is_none() {
            tick()?;
            let Some((part, next, [_, flat])) = parts.remove(&(end, stop)) else {
                break;
            };
            rim.arc.angle += part.arc.angle;
            rim.parts.push(part);
            (stop, last) = (next, flat);
        }
        rim.flats[1] = last;
        out.push(rim);
    }
    Some(out)
}

/// Where an edge of the flat is: at an end of the bar, or on either hand of the flat's middle.
#[derive(Clone, Copy)]
enum Place {
    Chord(usize),
    Side([bool; 2]),
}

impl Place {
    fn meets(self, other: Self) -> bool {
        match (self, other) {
            (Self::Chord(a), Self::Chord(b)) => a == b,
            (Self::Side([a, b]), Self::Side([c, d])) => a && c || b && d,
            _ => false,
        }
    }
}

/// A vertex of the flat at an end of the bar.
#[derive(Clone, Copy)]
enum Corner {
    /// Of the chord at that end, on the upper hand or on the other.
    Chord(usize, bool),
    /// The point where a flat without a chord there touches it.
    Point(usize),
}

impl Corner {
    /// Whether an old one goes on as `new`. The two of a chord that shrinks to a point meet in it.
    /// A point that opens into a chord is neither corner: it would become two.
    fn goes_to(self, new: Self) -> bool {
        match (self, new) {
            (Self::Chord(a, up), Self::Chord(b, on)) => a == b && up == on,
            (Self::Chord(a, _) | Self::Point(a), Self::Point(b)) => a == b,
            (Self::Point(_), Self::Chord(..)) => false,
        }
    }
}

/// The edges of a flat and its vertices at the ends of the bar, and where they are.
type Border = (Vec<(EdgeId, Place)>, Vec<(VertexId, Corner)>);

/// The border of a flat of the bar about `wall`. A side is on both hands where it goes over the
/// flat's middle by more than `middle`.
fn border(
    b: &Brep,
    flat: FaceId,
    ends: [FaceId; 2],
    wall: &Cylinder,
    axis: Vec3,
    middle: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Border> {
    let f = b.face(flat)?;
    let across = axis.cross(outward_plane(f)?.1).normalized()?.as_vec();
    let off = |p: Point3| (p - wall.frame().origin()).dot(across);
    let (mut out, mut corners) = (Vec::new(), Vec::new());
    for u in f.uses() {
        tick()?;
        let e = u.edge();
        let end = ends
            .iter()
            .position(|&end| e.fins().any(|fin| fin.face == end));
        let place = if let Some(end) = end {
            let (a, z) = (e.start(), e.end());
            let up = off(z.point()) > off(a.point());
            corners.extend([
                (a.id(), Corner::Chord(end, !up)),
                (z.id(), Corner::Chord(end, up)),
            ]);
            Place::Chord(end)
        } else {
            let off = [e.start().point(), e.middle()?, e.end().point()].map(off);
            let most = off
                .into_iter()
                .fold(0., |a: f64, b| if b.abs() > a.abs() { b } else { a });
            Place::Side([
                most < 0. || off.into_iter().any(|x| x < -middle),
                most > 0. || off.into_iter().any(|x| x > middle),
            ])
        };
        out.push((e.id(), place));
    }
    for v in f.uses().map(scx_brep::Use::start) {
        tick()?;
        let on = |end: &FaceId| v.edges().any(|e| e.fins().any(|fin| fin.face == *end));
        if let Some(end) = ends.iter().position(on)
            && !out.iter().any(|(_, at)| at.meets(Place::Chord(end)))
        {
            corners.push((v.id(), Corner::Point(end)));
        }
    }
    Some((out, corners))
}

/// The angle two arcs share, or less than 0 by the gap between them.
fn shared(a: Arc, b: Arc) -> f64 {
    let s = (b.from - a.from).rem_euclid(TAU);
    [s - TAU, s, s + TAU]
        .into_iter()
        .map(|s| a.angle.min(s + b.angle) - s.max(0.))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Pairs of an old entity and a new one.
type Pairs<I> = BTreeSet<(I, I)>;

/// The new ones that each old one can go to, and the old ones that each new one can come from.
type Choices<I> = [BTreeMap<I, BTreeSet<I>>; 2];

fn choices<I: Copy + Ord>(pairs: &Pairs<I>) -> Choices<I> {
    let mut out = Choices::default();
    let [olds, news] = &mut out;
    for &(a, b) in pairs {
        olds.entry(a).or_default().insert(b);
        news.entry(b).or_default().insert(a);
    }
    out
}

/// Whether two become a pair that share no arc themselves, by the `choices` of `old` and `new`.
/// `gaps` says which of the two shares an arc with nothing. Each that does must have the other as
/// its one choice: what the other side would allow does not help it.
fn settled<I: Ord>([olds, news]: &Choices<I>, [old, new]: [&I; 2], gaps: [bool; 2]) -> bool {
    let one = |of: Option<&BTreeSet<I>>, to| of.is_some_and(|c| c.len() == 1 && c.contains(to));
    gaps != [false; 2]
        && (!gaps[0] || one(olds.get(old), new))
        && (!gaps[1] || one(news.get(new), old))
}

/// The old and the new edges, and the old and the new pieces of the wall, that are one.
///
/// Those that share more than `slack` about the axis are. One that shares no more with any goes by
/// its rim: to the rim that its own overlaps, and only where there is none to the one that starts
/// or stops at the same flat. Where that leaves a choice between rims it goes nowhere, and never to
/// two. The edges of one rim, parted by the wall's seam alone, are no choice: it goes to them all.
/// A piece of the wall must come out the same at both ends.
fn follow(
    was: &[Rim],
    now: &[Rim],
    slack: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(Pairs<EdgeId>, Pairs<FaceId>)> {
    let (mut over, mut beside) = (Pairs::new(), Pairs::new());
    let (mut edges, mut walls) = (Pairs::new(), Pairs::new());
    for (i, old) in was.iter().enumerate() {
        for (j, new) in now.iter().enumerate().filter(|(_, n)| n.end == old.end) {
            tick()?;
            if shared(old.arc, new.arc) > slack {
                over.insert((i, j));
            }
            let mut flats = old.flats.iter().zip(&new.flats);
            if flats.any(|(a, b)| a.is_some() && a == b) {
                beside.insert((i, j));
            }
            for a in &old.parts {
                for b in &new.parts {
                    tick()?;
                    if shared(a.arc, b.arc) > slack {
                        edges.insert((a.edge, b.edge));
                        walls.insert((a.wall, b.wall));
                    }
                }
            }
        }
    }
    let mut rims = choices(&over);
    for (rims, beside) in rims.iter_mut().zip(choices(&beside)) {
        for (rim, to) in beside {
            // A rim that overlaps one does not look at its flats.
            rims.entry(rim).or_insert(to);
        }
    }
    let [olds, news] = choices(&edges);
    let [old_walls, new_walls] = choices(&walls);
    let mut pieces = Choices::default();
    for &(i, j) in over.union(&beside) {
        let (old, new) = (was.get(i)?, now.get(j)?);
        let near = [
            rims[0].get(&i).is_some_and(|to| to.contains(&j)),
            rims[1].get(&j).is_some_and(|to| to.contains(&i)),
        ];
        for a in &old.parts {
            for b in &new.parts {
                tick()?;
                let gaps = [!olds.contains_key(&a.edge), !news.contains_key(&b.edge)];
                if settled(&rims, [&i, &j], gaps) {
                    edges.insert((a.edge, b.edge));
                }
                if near[0] {
                    pieces[0].entry(a.wall).or_default().insert(b.wall);
                }
                if near[1] {
                    pieces[1].entry(b.wall).or_default().insert(a.wall);
                }
            }
        }
    }
    let to = pieces[0]
        .iter()
        .flat_map(|(&a, to)| to.iter().map(move |&b| (a, b)));
    let from = pieces[1]
        .iter()
        .flat_map(|(&b, from)| from.iter().map(move |&a| (a, b)));
    for (a, b) in to.chain(from) {
        tick()?;
        let gaps = [!old_walls.contains_key(&a), !new_walls.contains_key(&b)];
        if settled(&pieces, [&a, &b], gaps) {
            walls.insert((a, b));
        }
    }
    Some((edges, walls))
}

/// `pairs` by the new one.
fn links<I: Tracked>(pairs: Pairs<I>) -> Links<I> {
    let mut out = Links::new();
    for (old, new) in pairs {
        out.entry(new).or_default().insert(old);
    }
    out
}

/// Adds to `links`, with no old one, every entity that the log says is part of one of `olds` and
/// that is not. Whether the log says just what `links` do.
fn told<I: Tracked>(log: &EntityChanges<I>, olds: &BTreeSet<I>, links: &mut Links<I>) -> bool {
    let mut same = true;
    for old in olds {
        let kept: BTreeSet<I> = log.kept(*old).into_iter().collect();
        let own = links.iter().filter(|(_, from)| from.contains(old));
        same &= own.map(|(new, _)| new).eq(kept.iter());
        for new in kept {
            links.entry(new).or_default();
        }
    }
    same
}

/// The new entities that have an old one's id and are not that one alone. An entity that keeps
/// its id is the old one, whatever else the log says, so these need an id of their own.
fn misnamed<I: Tracked>(log: &EntityChanges<I>, links: &Links<I>) -> Vec<I> {
    links
        .iter()
        .filter(|(new, from)| {
            log.origins(**new).is_none()
                && (from.len() != 1
                    || !from.contains(new)
                    || log.merged.iter().any(|m| m.survivor == **new))
        })
        .map(|(&new, _)| new)
        .collect()
}

/// `links` with the new ids of `renamed`, written into the log for `olds`. Its splits follow
/// from that where the edit's changes are composed (`direct::own`).
fn tell<I: Tracked>(
    log: &mut EntityChanges<I>,
    olds: &BTreeSet<I>,
    links: Links<I>,
    renamed: &BTreeMap<I, I>,
) {
    let own: BTreeSet<Origin> = olds.iter().map(|o| o.origin()).collect();
    let links: Links<I> = links
        .into_iter()
        .map(|(new, from)| (renamed.get(&new).copied().unwrap_or(new), from))
        .collect();
    for (new, origins) in &mut log.created {
        if let Some(from) = links.get(new) {
            let other = origins.iter().filter(|o| !own.contains(o)).copied();
            *origins = Origins::new(other.chain(from.iter().map(|o| o.origin())).collect());
        }
    }
}

/// `made`, a resize of `b` with `flat` cut anew, with each piece of the wall and of its rims
/// named after the old pieces it lies on, and the edges and corners of the flat after the old
/// ones.
// perf: where the log said more, the body is finished once more to give those pieces their ids.
pub(super) fn own_pieces(
    b: &Brep,
    flat: FaceId,
    ends: [FaceId; 2],
    walls: [&Cylinder; 2],
    made: Done<Moved>,
    doc: Document,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Result<Done<Moved>, OffsetError>> {
    let invalid = || topology(&ends);
    let [old, new] = walls;
    let x = old.frame().x().as_vec();
    let y = old.frame().z().as_vec().cross(x);
    let about = |c: &Cylinder| [c.frame().origin() - Point3::ORIGIN, x, y];
    let kept = ends.map(|end| made.changes.faces.kept(end));
    let ([a], [z]) = (kept[0].as_slice(), kept[1].as_slice()) else {
        return Some(Err(invalid()));
    };
    let cut = made.changes.faces.kept(flat);
    let mut called = BTreeMap::new();
    for f in b.faces() {
        tick()?;
        let new = made.changes.faces.kept(f.id()).into_iter();
        called.extend(new.map(|new| (new, f.id())));
    }
    let was = rims(b, ends, about(old), &BTreeMap::new(), tick)?;
    let now = rims(&made.body, [*a, *z], about(new), &called, tick)?;
    // By convention, an arc is a name's own past 2 sqrt(2 zone / radius). A flat that only
    // touches a rim within the resolution can leave the wall over a chord as deep as the zone,
    // whose angle is 2 acos(1 - zone / radius): that number to its first order.
    let radius = old.radius().mm().min(new.radius().mm());
    let slack = 2. * scx_num::vector3d::sqrt(2. * b.resolution().zone().mm() / radius);
    let (edges, faces) = follow(&was, &now, slack, tick)?;
    let (mut edges, mut faces) = (links(edges), links(faces));
    let mut vertices = Links::new();
    let axis = old.frame().z().as_vec();
    let middle = slack * radius;
    let (sides, corners) = border(b, flat, ends, old, axis, middle, tick)?;
    for f in cut {
        let (new_sides, new_corners) = border(&made.body, f, [*a, *z], new, axis, middle, tick)?;
        for (new, at) in new_sides {
            let from = sides.iter().filter(|(_, was)| was.meets(at));
            edges.entry(new).or_default().extend(from.map(|(e, _)| *e));
        }
        for (new, at) in new_corners {
            let from = corners.iter().filter(|(_, was)| was.goes_to(at));
            vertices
                .entry(new)
                .or_default()
                .extend(from.map(|(v, _)| *v));
        }
    }
    let parts = || was.iter().flat_map(|r| &r.parts);
    let walls: BTreeSet<_> = parts().map(|p| p.wall).collect();
    let lines = parts().map(|p| p.edge);
    let lines: BTreeSet<_> = lines.chain(sides.iter().map(|(e, _)| *e)).collect();
    let corners: BTreeSet<_> = corners.into_iter().map(|(v, _)| v).collect();
    let same = [
        told(&made.changes.faces, &walls, &mut faces),
        told(&made.changes.edges, &lines, &mut edges),
        told(&made.changes.vertices, &corners, &mut vertices),
    ];
    if same == [true; 3] {
        return Some(Ok(made));
    }
    let made = named(
        made,
        (&walls, faces),
        (&lines, edges),
        (&corners, vertices),
        doc,
    );
    Some(made.ok_or_else(invalid))
}

fn named(
    mut made: Done<Moved>,
    (walls, faces): (&BTreeSet<FaceId>, Links<FaceId>),
    (lines, edges): (&BTreeSet<EdgeId>, Links<EdgeId>),
    (corners, vertices): (&BTreeSet<VertexId>, Links<VertexId>),
    doc: Document,
) -> Option<Done<Moved>> {
    let mut draft = made.body.edit();
    let mut new_vertices = BTreeMap::new();
    for v in misnamed(&made.changes.vertices, &vertices) {
        let around: BTreeSet<_> = made
            .body
            .vertex(v)?
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        let record = draft.remove_vertex(v)?;
        let new = draft.add_vertex(record).ok()?;
        draft.derive(new, Origin::Vertex(v)).ok()?;
        for e in around {
            let ends = &mut draft.edge_mut(e)?.ends;
            *ends = ends.map(|end| if end == v { new } else { end });
        }
        new_vertices.insert(v, new);
    }
    let mut new_edges = BTreeMap::new();
    for e in misnamed(&made.changes.edges, &edges) {
        let (record, sides) = draft.remove_edge(e)?;
        let new = draft.add_edge(record).ok()?;
        draft.derive(new, Origin::Edge(e)).ok()?;
        for f in sides
            .fins
            .iter()
            .map(|fin| fin.face)
            .collect::<BTreeSet<_>>()
        {
            draft.edit_face(f, |face| {
                let uses = face.loops.iter_mut().flat_map(|l| &mut l.uses);
                for u in uses.filter(|u| u.edge == e) {
                    u.edge = new;
                }
            })?;
        }
        new_edges.insert(e, new);
    }
    let mut new_faces = BTreeMap::new();
    for f in misnamed(&made.changes.faces, &faces) {
        let record = draft.remove_face(f)?;
        let new = draft.add_face(record).ok()?;
        draft.derive(new, Origin::Face(f)).ok()?;
        new_faces.insert(f, new);
    }
    if new_faces.len() + new_edges.len() + new_vertices.len() > 0 {
        let (body, changes): (Brep, Changes) = draft.finish(&doc).ok()?;
        made = made.then(Done::new(body, changes, Report::empty(0)));
    }
    tell(&mut made.changes.faces, walls, faces, &new_faces);
    tell(&mut made.changes.edges, lines, edges, &new_edges);
    tell(&mut made.changes.vertices, corners, vertices, &new_vertices);
    Some(made)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// A rim of one edge between two flats, from and to degrees about a chart that starts at
    /// `seam`. The edge and the piece of the wall have the number `id`.
    fn rim(id: u32, flats: [u32; 2], [from, to]: [f64; 2], seam: f64) -> Rim {
        // As `rims` reads them: from the points, by the arc tangent.
        let at = |deg: f64| {
            let t = (deg - seam).to_radians();
            scx_num::fmath::atan2(scx_num::fmath::sin(t), scx_num::fmath::cos(t))
        };
        let (a, z) = (at(from), at(to));
        let arc = Arc {
            from: a,
            angle: (z - a).rem_euclid(TAU),
        };
        Rim {
            end: 0,
            flats: flats.map(|f| Some(FaceId::from_raw(f))),
            arc,
            parts: vec![Part {
                edge: EdgeId::from_raw(id),
                wall: FaceId::from_raw(id),
                arc,
            }],
        }
    }

    /// The pairs of `follow`, the edges and the pieces of the wall alike.
    fn pairs(was: &[Rim], now: &[Rim]) -> Vec<(u32, u32)> {
        let (edges, walls) = follow(was, now, 1e-3, &mut || Some(())).unwrap();
        let edges: Vec<_> = edges.iter().map(|(a, b)| (a.raw(), b.raw())).collect();
        let walls: Vec<_> = walls.iter().map(|(a, b)| (a.raw(), b.raw())).collect();
        assert_eq!(edges, walls);
        edges
    }

    /// Flats 1 and 2 go from -30 and 30 degrees to 0 and 110. The old rim at -5 to 5 lies under
    /// the first one's new place, 5 degrees from both new rims: the nearest hung on the last bit
    /// and so on the chart. It is the one from flat 1 to flat 2, and so is its successor.
    #[test]
    fn a_rim_as_far_from_two_goes_to_the_one_between_its_flats() {
        for seam in 0..360 {
            let seam = f64::from(seam);
            let one = |from: u32| {
                [
                    rim(from, [1, 2], [-5., 5.], seam),
                    rim(from + 1, [2, 1], [55., 305.], seam),
                ]
            };
            let other = |from: u32| {
                [
                    rim(from, [1, 2], [10., 100.], seam),
                    rim(from + 1, [2, 1], [120., 350.], seam),
                ]
            };
            assert_eq!(pairs(&one(10), &other(20)), [(10, 20), (11, 20), (11, 21)]);
            assert_eq!(pairs(&other(10), &one(20)), [(10, 20), (10, 21), (11, 21)]);
        }
    }

    /// Flat 3 comes to stand between flats 1 and 2, over the rim they had between them. Either rim
    /// beside it could be that one, so neither is, and the same the other way about.
    #[test]
    fn a_rim_with_two_flats_that_disagree_goes_nowhere() {
        let two = |from: u32| {
            [
                rim(from, [1, 2], [-5., 5.], 0.),
                rim(from + 1, [2, 1], [60., 300.], 0.),
            ]
        };
        let three = |from: u32| {
            [
                rim(from, [1, 3], [-15., -10.], 0.),
                rim(from + 1, [3, 2], [10., 15.], 0.),
                rim(from + 2, [2, 1], [45., 315.], 0.),
            ]
        };
        assert_eq!(pairs(&two(10), &three(20)), [(11, 22)]);
        assert_eq!(pairs(&three(10), &two(20)), [(12, 21)]);
    }

    /// A rim in two edges, parted by the wall's seam at `seam`, on one piece of the wall.
    fn parted(ids: [u32; 2], flats: [u32; 2], [from, to]: [f64; 2], seam: f64) -> Rim {
        let [first, last] = [
            rim(ids[0], flats, [from, seam], 0.),
            rim(ids[1], flats, [seam, to], 0.),
        ];
        let wall = FaceId::from_raw(ids[0]);
        let parts = first.parts.into_iter().chain(last.parts);
        Rim {
            parts: parts.map(|p| Part { wall, ..p }).collect(),
            ..rim(ids[0], flats, [from, to], 0.)
        }
    }

    /// Flat 3 comes to stand at 0 to 10 degrees between flats 1 and 2. What is left on its low side
    /// lies on the old rim, what is left on its high side does not. The old rim's first edge ends at
    /// the seam and is too short to share an arc with any: it stays on the low side, where its rim
    /// lies, and does not lead across flat 3 as well.
    #[test]
    fn an_edge_too_short_to_share_an_arc_stays_with_its_rim() {
        // Flats 25 degrees wide on radius 10, now on 9.4, and the slack there.
        let x = 14.613_343;
        let slack = 0.167_149_f64.to_radians();
        let two = |seam| {
            [
                parted([10, 11], [1, 2], [-5., 5.], seam),
                rim(12, [2, 1], [55., 305.], 0.),
            ]
        };
        let three = |seam| {
            [
                parted([20, 21], [1, 3], [-x, 0.], seam),
                rim(22, [3, 2], [10., x], 0.),
                rim(23, [2, 1], [60. - x, 300. + x], 0.),
            ]
        };
        let pairs = |was: &[Rim], now: &[Rim]| {
            let (edges, walls) = follow(was, now, slack, &mut || Some(())).unwrap();
            let edges: Vec<_> = edges.iter().map(|(a, b)| (a.raw(), b.raw())).collect();
            let walls: Vec<_> = walls.iter().map(|(a, b)| (a.raw(), b.raw())).collect();
            (edges, walls)
        };
        let back = |pairs: &[(u32, u32)]| {
            let mut back: Vec<_> = pairs.iter().map(|&(a, b)| (b, a)).collect();
            back.sort_unstable();
            back
        };
        let walls = [(10, 20), (10, 22), (12, 23)];
        // The rim on the high side comes from the edge that has an arc of its own.
        let short = [(10, 20), (10, 21), (11, 20), (11, 21), (11, 22), (12, 23)];
        // Above the slack each has its own.
        let long = [(10, 20), (10, 22), (11, 21), (11, 22), (12, 23)];
        for (seam, edges) in [(-4.95, &short[..]), (-4.7, &long[..])] {
            let there = pairs(&two(seam), &three(seam));
            assert_eq!(there, (edges.to_vec(), walls.to_vec()), "{seam}");
            let again = pairs(&three(seam), &two(seam));
            assert_eq!(again, (back(edges), back(&walls)), "{seam}");
        }
    }

    /// A strip whose two ends point to different pieces of the wall goes to neither.
    #[test]
    fn a_piece_whose_ends_disagree_goes_nowhere() {
        let high = |rim: Rim| Rim { end: 1, ..rim };
        let was = [
            rim(10, [1, 2], [-5., 5.], 0.),
            high(rim(10, [1, 2], [-5., 5.], 0.)),
        ];
        let now = [
            rim(20, [1, 3], [10., 50.], 0.),
            high(rim(21, [4, 2], [310., 350.], 0.)),
        ];
        let (_, walls) = follow(&was, &now, 1e-3, &mut || Some(())).unwrap();
        assert!(walls.is_empty(), "{walls:?}");
    }
}
