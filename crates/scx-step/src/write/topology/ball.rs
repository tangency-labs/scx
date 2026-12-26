// Written for solidcorex. Apache-2.0.
//! The seam of a sphere's face, left out of the file.
//!
//! The kernel closes every loop in `uv`, so a sphere's face that holds both poles has an edge
//! from the one to the other, its seam. Where holes lie across it the seam runs in pieces from
//! rim to rim, and one loop goes up it, round one side of each hole, and down it again round the
//! other sides. The seam is where the longitude starts, no edge of the solid, and ISO 10303-42
//! asks for none: the face is bounded by a point at a pole and by each rim on its own. The point
//! is on the face, so it says on which side of the rims the ball is.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Edge, EdgeId, EdgeShape, Face, Loop, Use, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::{Sphere, Surface};

use super::super::geometry;
use super::{Item, point};
use crate::assemble::{edge_as_read, seam_has_room};
use crate::build::MAX_BOUNDS;

mod steady;

/// The share of the file's uncertainty left for the rounding of its coordinates, and of a
/// reader's own sums on them, wherever the body lies: the reader's `ROUNDING_SHARE` for a point
/// that something touches a face at. What a reader takes to the last digit is not left to it.
const ROUNDING_SHARE: f64 = 1e-3;

/// Up to how many times the file's uncertainty the seam must have room, at every tolerance from the
/// uncertainty on, to be left out. A reader widens the rims by its own document's resolution where
/// that is the coarser: a rim 1e-4 mm beside a pole leaves it no seam at 1e-4 mm, though the file
/// states 1e-5. A file with the seam needs no room.
const COARSER_READER: f64 = 100.0;

/// What bounds a sphere's face once its seam is left out.
pub(super) struct Unseamed<'b> {
    /// The pole on the face its `VERTEX_LOOP` is at.
    pub pole: VertexId,
    /// The pole's own point, where the vertex is too far off it for the file.
    pub moved: Option<Point3>,
    /// Its rims, each in its order about the natural normal; none on a whole sphere.
    pub rims: Vec<Vec<Use<'b>>>,
}

/// A part of a loop that closes on its own once the edges the loop runs out and back along are
/// taken out of it.
struct Ring<'b> {
    /// The use those edges leave to it by; `None` for the part the loop starts on.
    by: Option<Use<'b>>,
    /// A vertex of it: where the loop turns back, if it has no uses.
    at: Vertex<'b>,
    /// How many of those edges end on it.
    ends: usize,
    uses: Vec<Use<'b>>,
}

/// `lp` taken apart at the edges it runs out and back along: those edges and the parts between
/// them, whichever use the loop starts with. `None` for a loop with no edges, or one that uses an
/// edge twice in any other way.
fn apart(lp: Loop<'_>) -> Option<(Vec<Edge<'_>>, Vec<Ring<'_>>)> {
    let drawn = || lp.uses().filter(|u| !point(*u));
    let mut times: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in drawn() {
        *times.entry(u.edge().id()).or_default() += 1;
    }
    let mut open = vec![Ring {
        by: None,
        at: drawn().next()?.start(),
        ends: 0,
        uses: Vec::new(),
    }];
    let (mut seam, mut rings) = (Vec::new(), Vec::new());
    for u in drawn() {
        let edge = u.edge();
        let on = open.last_mut()?;
        if times.get(&edge.id()) == Some(&1) {
            on.uses.push(u);
        } else if on
            .by
            .is_some_and(|by| by.edge().id() == edge.id() && by.sense() != u.sense())
        {
            seam.push(edge);
            rings.extend(open.pop());
        } else {
            on.ends += 1;
            open.push(Ring {
                by: Some(u),
                at: u.end(),
                ends: 1,
                uses: Vec::new(),
            });
        }
    }
    let last = open.pop()?;
    rings.push(last);
    open.is_empty().then_some((seam, rings))
}

/// `ball`'s pole on the `side` of its axis (1 or -1).
fn pole_of(ball: &Sphere, side: f64) -> Point3 {
    ball.frame().origin() + *ball.frame().z() * (side * ball.radius().mm())
}

impl Item<'_> {
    /// `face` without its seam, where the face is on a sphere and the seam runs from pole to pole
    /// on it: a whole sphere, whose one loop is the seam alone (one edge out and back), or a
    /// sphere with holes across the seam, whose seam's loop runs round them too. `None` leaves
    /// the face as the body has it.
    ///
    /// A reader that finds no face inside a boundary enclosing nothing takes the file of a whole
    /// ball for empty (#36258), and one that loses its way on a boundary that runs through a hole
    /// takes the piece cut away for the ball. ISO 10303-42 has the `VERTEX_LOOP` for it: a face
    /// may cover a whole sphere (5.5.21), and one vertex and one loop keep its Euler equation as
    /// the seam's two vertices and edge do (5.5.14). The pole is the one along the placement's
    /// axis, where other systems write it.
    ///
    /// The point is the pole's vertex as the body has it. That may be off the pole by its own
    /// accuracy, which the file does not state, and a reader takes a point for the pole by the
    /// file's uncertainty: a vertex not nearer than that, less [`ROUNDING_SHARE`], has the pole
    /// itself written, which is on the sphere and within the vertex's accuracy of it.
    ///
    /// The seam is written, as the body has it,
    /// - where it is a loop of its own beside others: it runs through no hole;
    /// - where it does not run from the one pole to the other, each piece of it an arc of a
    ///   meridian, with nothing on it but the rims it crosses: a dome's runs from a pole to its
    ///   rim, and a vertex between two pieces is there for a reason the sphere does not give;
    /// - where another face uses it, something else meets a pole, or the file refers to one of its
    ///   pieces or to a pole ([`Self::named`]);
    /// - where two rims share a vertex: a face's bounds share none;
    /// - where the point and the rims are more bounds than the reader takes ([`MAX_BOUNDS`]);
    /// - where a reader, its document up to [`COARSER_READER`] times as coarse as the file, has
    ///   no room to put a seam back ([`seam_has_room`]): the holes leave no meridian clear, or a
    ///   rim passes so near a pole that readers of different tolerances cut it into different
    ///   pieces or may take it for one that runs round it;
    /// - where such a reader may join a rim's vertices or edges to others before it looks for that
    ///   room, or ask another face about the rims ([`Self::rims_stand`]);
    /// - and where a rim is not plainly one run of the curve in the file ([`edge_as_read`]).
    pub(super) fn unseamed<'b>(&mut self, face: Face<'b>) -> Option<Unseamed<'b>> {
        let Surface::Sphere(ball) = face.surface() else {
            return None;
        };
        let (mut seam, mut poles, mut rims) = (Vec::new(), Vec::new(), Vec::new());
        // The rims that are loops of their own.
        let mut alone = 0;
        for lp in face.loops() {
            let (cut, rings) = apart(lp)?;
            if cut.is_empty() {
                alone += 1;
            } else if !seam.is_empty() {
                return None;
            }
            for ring in rings {
                match (ring.uses.is_empty(), ring.ends) {
                    (true, 1) => poles.push(ring.at),
                    (false, ends) if ends == if cut.is_empty() { 0 } else { 2 } => {
                        rims.push(ring.uses);
                    }
                    _ => return None,
                }
            }
            seam.extend(cut);
        }
        let &[a, z] = poles.as_slice() else {
            return None;
        };
        if alone > 0 && rims.len() == alone {
            return None;
        }
        if !seam
            .iter()
            .all(|&e| self.along_meridian(ball, e, seam.len() > 1))
        {
            return None;
        }
        // At each pole only the seam and this face's own collapsed edge.
        let own = |e: Edge<'_>| {
            seam.iter().any(|s| s.id() == e.id())
                || (matches!(e.geometry().shape, EdgeShape::Collapsed)
                    && e.fins().all(|f| f.face == face.id()))
        };
        if poles
            .iter()
            .any(|v| self.named.vertices.contains(&v.id()) || !v.edges().all(own))
        {
            return None;
        }
        let pole = if self.at_pole(ball, a, 1.0) && self.at_pole(ball, z, -1.0) {
            a
        } else if self.at_pole(ball, z, 1.0) && self.at_pole(ball, a, -1.0) {
            z
        } else {
            return None;
        };
        let exact = pole_of(ball, 1.0);
        let near = self.uncertainty * (1.0 - ROUNDING_SHARE);
        let moved = ((pole.point() - exact).length() > near).then_some(exact);
        if rims.len() >= MAX_BOUNDS {
            return None;
        }
        // The pieces are taken a rounding below the uncertainty: one halved there is halved by
        // every reader.
        let times = COARSER_READER * (1.0 + ROUNDING_SHARE) / (1.0 - ROUNDING_SHARE);
        let mut met = BTreeSet::new();
        if !rims.iter().flatten().all(|u| met.insert(u.start().id())) {
            return None;
        }
        if !self.rims_stand(face, ball, &rims, &seam, near * times) {
            return None;
        }
        let edges = rims
            .iter()
            .flatten()
            .map(|u| match &u.edge().geometry().shape {
                EdgeShape::Curve { curve, .. } => {
                    let ends = [u.edge().start(), u.edge().end()];
                    edge_as_read(
                        &geometry::curve(curve).ok()?,
                        ends.map(Vertex::point),
                        ends[0].id() == ends[1].id(),
                        near,
                        self.search.0,
                        self.search.1,
                    )
                }
                EdgeShape::Collapsed => None,
            })
            .collect::<Option<Vec<(Curve, Extent1d)>>>()?;
        seam_has_room(face.surface(), &edges, near, times).then_some(Unseamed {
            pole: pole.id(),
            moved,
            rims,
        })
    }

    /// Whether `edge` is a piece of `ball`'s seam and nothing else: used by one face alone, twice,
    /// not referred to, and an arc of a circle with the sphere's centre and radius. Such an arc
    /// from pole to pole is a meridian, and nothing between them is looked at; a piece of one
    /// (`piece`) has the poles in its plane.
    fn along_meridian(&self, ball: &Sphere, edge: Edge<'_>, piece: bool) -> bool {
        let EdgeShape::Curve {
            curve: Curve::Circle(arc),
            ..
        } = &edge.geometry().shape
        else {
            return false;
        };
        let (frame, radius) = (ball.frame(), ball.radius().mm());
        let on = self.within(edge.accuracy());
        edge.fins().len() == 2
            && !self.named.edges.contains(&edge.id())
            && (arc.frame().origin() - frame.origin()).length() <= on
            && (arc.radius().mm() - radius).abs() <= on
            && (!piece || (arc.frame().z().dot(*frame.z()) * radius).abs() <= on)
    }

    /// Whether `v` is at `ball`'s pole on the `side` of its axis (1 or -1), as accurate as the
    /// body has it.
    fn at_pole(&self, ball: &Sphere, v: Vertex<'_>, side: f64) -> bool {
        (v.point() - pole_of(ball, side)).length() <= self.within(v.accuracy())
    }

    /// The recorded accuracy, never below the body's resolution, in mm.
    fn within(&self, accuracy: Option<&Recorded>) -> f64 {
        let zone = self.b.resolution().zone().mm();
        accuracy.map_or(zone, |a| a.acc.length().mm().max(zone))
    }
}
