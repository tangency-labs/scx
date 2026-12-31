// Written for solidcorex. Apache-2.0.
//! What of a blend belongs to which picked piece of an edge that openings part
//! (tangency-labs/scx#2998).
//!
//! With the openings filled the pieces are one edge, so every new edge on its blend names each of
//! them, however far off. Here each piece keeps what lies beside it. At an opening a piece ends at the
//! plane that halves the gap, and what lies wholly past that plane is not the piece's:
//!
//! - where the next piece is not picked, the plane of the blend's flat end
//!   ([`super::lone_piece`]);
//! - where it is, the plane through the middle between the two ends whose normal is the difference of
//!   the walls' normals there. For a bore it holds the axis, however the bore leans.
//!
//! A piece in two parts, which meet at a vertex that no opening made, ends there too.
//!
//! So where the blend stops on both sides of an opening each piece has its own side, and **what runs
//! across the opening belongs to both pieces**. The new edges on the walls that meet end to end are
//! read as one, so an edge across a bore belongs to both also where the bore's seam parts it.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Origin, Origins, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};

use super::lone_piece::{Notch, allowance};
use super::{Meter, edge_middle, end_onward, faces_at, faces_of};
use crate::cliff::outward_at;
use crate::insert::InsertError;

/// A plane a piece ends at: a point, the unit normal on past the piece, and how near is near.
type Until = (Point3, Vec3, f64);

/// An end of a picked piece.
struct End {
    at: Point3,
    onward: Vec3,
    /// The normal of the wall it ends on, out of the part; `None` where that is not one wall that
    /// tells it.
    wall: Option<Vec3>,
}

/// A picked piece.
struct Piece {
    pick: EdgeId,
    straight: bool,
    ends: Vec<End>,
    /// The planes of the blend's flat ends.
    flats: Vec<Until>,
}

/// The picked pieces, to tell which of them a part of the blend belongs to ([module docs](self)).
/// None where a single edge is picked: all is that one's.
pub(super) struct Pieces(Vec<Piece>);

/// Pieces of one edge, each with the planes it ends at beside the others of them.
pub(super) struct Group<'a>(Vec<(&'a Piece, Vec<(Point3, Until)>)>);

impl Pieces {
    /// The `picked` edges of `body`, the blend ended flat at the `notches`.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop: each pick pays for the notches and for the edges about its ends.
    pub(super) fn of(
        body: &Brep,
        picked: &[EdgeId],
        notches: &[Notch],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Self, InsertError> {
        if picked.len() < 2 {
            return Ok(Self(Vec::new()));
        }
        for &pick in picked {
            m.pay(1 + notches.len() as u64, cx)?;
            for v in body.edge(pick).into_iter().flat_map(Edge::ends) {
                for e in body.vertex(v).into_iter().flat_map(Vertex::edges) {
                    m.pay(1 + e.fins().count() as u64, cx)?;
                }
            }
        }
        let piece = |&pick: &EdgeId| {
            let edge = body.edge(pick)?;
            let sides = faces_of(body, pick);
            let end = |v: VertexId| {
                let (at, onward, _) = end_onward(body, pick, v)?;
                let mut walls = faces_at(body, v);
                walls.retain(|f| !sides.contains(f));
                let wall = match walls[..] {
                    [wall] => outward_at(body, wall, at),
                    _ => None,
                };
                Some(End { at, onward, wall })
            };
            let flats = notches.iter().filter(|n| n.edge == pick);
            Some(Piece {
                pick,
                straight: matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ),
                ends: edge.ends().into_iter().filter_map(end).collect(),
                flats: flats.filter_map(Notch::until).collect(),
            })
        };
        Ok(Self(picked.iter().filter_map(piece).collect()))
    }

    /// The picks `among`, pieces of one edge, as they part it between them.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop: every pick against each other.
    pub(super) fn group(
        &self,
        among: &BTreeSet<EdgeId>,
        body: &Brep,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Group<'_>, InsertError> {
        m.pay(self.0.len() as u64, cx)?;
        let named: Vec<&Piece> = self.0.iter().filter(|p| among.contains(&p.pick)).collect();
        let mut group = Vec::with_capacity(named.len());
        for p in &named {
            m.pay(named.len() as u64, cx)?;
            group.push((*p, p.until(&named, body, cx)));
        }
        Ok(Group(group))
    }

    /// Takes the pieces it does not lie beside out of the origins of each new edge on the faces
    /// `made`.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop: each entry of the changes is paid for, and each edge that names more
    /// than one pick against those picks.
    pub(super) fn give_back(
        &self,
        changes: &mut Changes,
        out: &Brep,
        body: &Brep,
        made: &BTreeSet<FaceId>,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<(), InsertError> {
        if self.0.len() < 2 {
            return Ok(());
        }
        let shared = self.shared((changes, out), (body, made), m, cx)?;
        if shared.is_empty() {
            return Ok(());
        }
        // the edges at each vertex that do not run along the picks: those that meet are one run
        let mut at_vertex: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (i, s) in shared.iter().enumerate().filter(|(_, s)| !s.along) {
            for v in s.ends {
                at_vertex.entry(v).or_default().push(i);
            }
        }
        let mut groups: BTreeMap<&BTreeSet<EdgeId>, Group<'_>> = BTreeMap::new();
        let mut taken: BTreeSet<usize> = BTreeSet::new();
        // the picks each edge is not of
        let mut off: BTreeMap<EdgeId, BTreeSet<EdgeId>> = BTreeMap::new();
        for (first, one) in shared.iter().enumerate() {
            if !taken.insert(first) {
                continue;
            }
            let mut run = vec![one];
            let mut i = 0;
            while let Some(of) = run.get(i).copied().filter(|of| !of.along) {
                i += 1;
                for v in of.ends {
                    // each vertex once: its edges are the run's then
                    for next in at_vertex.remove(&v).into_iter().flatten() {
                        if taken.insert(next) {
                            run.extend(shared.get(next));
                        }
                    }
                }
            }
            m.pay(run.len() as u64, cx)?;
            let at = run.iter().flat_map(|s| {
                let ends = s.ends.into_iter().filter_map(|v| out.vertex(v));
                ends.map(Vertex::point).chain(edge_middle(out, s.edge))
            });
            let at: Vec<Point3> = at.collect();
            let mut own: BTreeMap<&BTreeSet<EdgeId>, Vec<EdgeId>> = BTreeMap::new();
            for s in &run {
                let own = match own.entry(&s.picks) {
                    Entry::Occupied(o) => o.into_mut(),
                    Entry::Vacant(o) => {
                        let group = match groups.entry(&s.picks) {
                            Entry::Occupied(g) => g.into_mut(),
                            Entry::Vacant(g) => g.insert(self.group(&s.picks, body, m, cx)?),
                        };
                        o.insert(group.beside(&at, m, cx)?)
                    }
                };
                m.pay(s.picks.len() as u64, cx)?;
                let own: BTreeSet<EdgeId> = own.iter().copied().collect();
                let others: BTreeSet<EdgeId> = s.picks.difference(&own).copied().collect();
                if !others.is_empty() {
                    off.insert(s.edge, others);
                }
            }
        }
        disown(changes, &off, m, cx)
    }

    /// The new edges on the faces `made` that name more than one pick.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn shared(
        &self,
        (changes, out): (&Changes, &Brep),
        (body, made): (&Brep, &BTreeSet<FaceId>),
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Vec<Shared>, InsertError> {
        let picked: BTreeSet<EdgeId> = self.0.iter().map(|p| p.pick).collect();
        // what became of the picks' own faces
        let faces = changes.faces.kept_index(|n| m.pay(n as u64, cx))?;
        let mut sides: BTreeMap<EdgeId, BTreeSet<FaceId>> = BTreeMap::new();
        for &pick in &picked {
            for f in faces_of(body, pick) {
                for g in faces.of(f) {
                    m.pay(1, cx)?;
                    sides.entry(pick).or_default().insert(g);
                }
            }
        }
        let created = changes.edges.created.iter();
        let created = created.map(|(e, os)| (*e, os.as_slice()));
        let merged = changes.edges.merged.iter();
        let merged = merged.map(|m| (m.survivor, m.taken.as_slice()));
        let mut all = Vec::new();
        for (edge, os) in created.chain(merged) {
            m.pay(1 + os.len() as u64, cx)?;
            let picks = os.iter().filter_map(|o| match o {
                Origin::Edge(e) if picked.contains(e) => Some(*e),
                _ => None,
            });
            let picks: BTreeSet<EdgeId> = picks.collect();
            let Some(e) = out.edge(edge).filter(|_| picks.len() > 1) else {
                continue;
            };
            let (blend, beside): (Vec<FaceId>, Vec<FaceId>) =
                e.fins().map(|f| f.face).partition(|f| made.contains(f));
            if blend.is_empty() {
                continue;
            }
            m.pay(picks.len() as u64, cx)?;
            let side = |p: &EdgeId| {
                let on = sides.get(p);
                on.is_some_and(|on| beside.iter().any(|g| on.contains(g)))
            };
            all.push(Shared {
                edge,
                ends: e.ends(),
                along: picks.iter().any(side),
                picks,
            });
        }
        Ok(all)
    }
}

impl Group<'_> {
    /// Those of the pieces that what goes through the points `at` belongs to; all of them where it
    /// would be none.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop: each piece with every point.
    pub(super) fn beside(
        &self,
        at: &[Point3],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Vec<EdgeId>, InsertError> {
        let mut own = Vec::new();
        for (p, until) in &self.0 {
            m.pay(at.len() as u64, cx)?;
            if !at.iter().all(|x| p.past(until, *x)) {
                own.push(p.pick);
            }
        }
        if own.is_empty() {
            own.extend(self.0.iter().map(|(p, _)| p.pick));
        }
        Ok(own)
    }
}

/// A new edge of the blend that names more than one pick.
struct Shared {
    edge: EdgeId,
    ends: [VertexId; 2],
    /// Whether it runs along the picks, on one of their own faces: such a one joins the edges at one
    /// opening to those at the next.
    along: bool,
    picks: BTreeSet<EdgeId>,
}

impl Piece {
    /// The planes it ends at, each with its end there, the next pieces those of `named`.
    fn until(&self, named: &[&Self], body: &Brep, cx: &Cx<'_>) -> Vec<(Point3, Until)> {
        let mut until = Vec::new();
        for a in &self.ends {
            let others = named.iter().filter(|p| p.pick != self.pick);
            // the piece across the opening, or the one it goes on in at a bare vertex
            let facing = others.flat_map(|p| &p.ends).filter(|b| {
                let gap = b.at - a.at;
                b.onward.dot(a.onward) < 0.0
                    && (a.at == b.at || gap.dot(a.onward) > 0.0 && gap.dot(b.onward) < 0.0)
            });
            let next = facing.min_by(|b, c| b.at.distance(a.at).total_cmp(&c.at.distance(a.at)));
            if let Some(b) = next {
                let gap = b.at - a.at;
                let walls = a.wall.zip(b.wall).map(|(m, n)| m - n);
                let normal = walls.filter(|n| n.dot(gap) > 0.0).unwrap_or(gap);
                if let Some(normal) = normal.normalized().or_else(|| a.onward.normalized()) {
                    let near = allowance(body, a.at, gap.length(), cx);
                    until.push((a.at, (a.at + gap * 0.5, normal.into(), near)));
                }
            }
        }
        until.extend(self.flats.iter().map(|f| (f.0, *f)));
        until
    }

    /// Whether `x` is past the piece. Past a straight one is past any of its planes. On an arc a plane
    /// tells only what is nearer to its end than to the other: farther round it turns back.
    fn past(&self, until: &[(Point3, Until)], x: Point3) -> bool {
        until.iter().any(|&(end, (on, normal, near))| {
            let nearest = || {
                let mut ends = self.ends.iter();
                ends.all(|e| x.distance(end) <= x.distance(e.at))
            };
            (x - on).dot(normal) > near && (self.straight || nearest())
        })
    }
}

/// Takes out of the origins of each new edge of `off` the picks it is not of, in one pass.
///
/// # Errors
///
/// A spent budget and a stop: each entry of the edges' changes, and what it names.
fn disown(
    changes: &mut Changes,
    off: &BTreeMap<EdgeId, BTreeSet<EdgeId>>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<(), InsertError> {
    let none = BTreeSet::new();
    let of = |e: &EdgeId| off.get(e).unwrap_or(&none);
    let keep =
        |o: &Origin, not: &BTreeSet<EdgeId>| !matches!(o, Origin::Edge(e) if not.contains(e));
    for (id, os) in &mut changes.edges.created {
        m.pay(1, cx)?;
        let not = of(id);
        if !not.is_empty() {
            m.pay(os.as_slice().len() as u64, cx)?;
            *os = Origins::new(os.iter().copied().filter(|o| keep(o, not)).collect());
        }
    }
    let from: BTreeSet<EdgeId> = off.values().flatten().copied().collect();
    for split in &mut changes.edges.split {
        m.pay(1 + split.pieces.len() as u64, cx)?;
        let whole = split.from;
        split.pieces.retain(|p| !of(p).contains(&whole));
    }
    // one piece left is that edge with a new name, which its origin says
    let split = &mut changes.edges.split;
    split.retain(|s| !from.contains(&s.from) || s.pieces.len() > 1);
    for merge in &mut changes.edges.merged {
        m.pay(1, cx)?;
        let not = of(&merge.survivor);
        if !not.is_empty() {
            m.pay(merge.taken.len() as u64, cx)?;
            merge.taken.retain(|o| keep(o, not));
        }
    }
    Ok(())
}

/// The corners of the face `f`.
///
/// # Errors
///
/// A spent budget and a stop: one for each of its edges.
pub(super) fn corners(
    body: &Brep,
    f: FaceId,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Vec<Point3>, InsertError> {
    let mut at = Vec::new();
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        m.pay(1, cx)?;
        let ends = u.edge().ends().into_iter().filter_map(|v| body.vertex(v));
        at.extend(ends.map(Vertex::point));
    }
    Ok(at)
}
