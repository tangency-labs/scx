// Written for solidcorex. Apache-2.0.
//! Whether a coarser reader has the rims of a ball as the file has them when it looks for a seam.
//!
//! Before it places a seam a reader makes one vertex of the ends of an edge that is none at its
//! document's resolution, one edge of the two sides of a face as narrow as its allowance, and a
//! vertex where an edge passes a pole within it. Each moves a rim's vertex, or gives the rim
//! another edge, and the room there was between the rims as written is not the room there is then:
//! an edge of 1 um left out can move the end of the next by ten times that. So the seam stays
//! wherever one of these steps is found near a rim, whether or not it would touch it.
//!
//! This is a cautious rule of the writer, held by round trips, and no proof for every reader. A foot
//! on a spline, and so a distance to one, is within an allowance that grows with the coordinates;
//! an edge is asked over the interval the body has, where a reader takes the feet of the written
//! vertices; and of a neighbour on another ball it is the face as the body has it that is asked.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, Use, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::invert::Inversion;
use scx_num::vector3d::Point3;
use scx_surface::{Sphere, Surface};

use super::super::Item;
use crate::assemble::{one_ball, pole_points};

/// Where along an edge it is asked whether another runs beside it, as shares of its interval.
const PLACES: [f64; 3] = [0.25, 0.5, 0.75];

/// An edge's curve and interval; `None` for a collapsed one.
fn drawn(e: Edge<'_>) -> Option<(&Curve, Extent1d)> {
    match &e.geometry().shape {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

/// Whether two of `points` are within `wide` of each other: a sweep along x.
fn any_close(mut points: Vec<Point3>, wide: f64) -> bool {
    points.sort_by(|a, b| a.x.total_cmp(&b.x));
    points.iter().enumerate().any(|(i, p)| {
        points
            .iter()
            .skip(i + 1)
            .take_while(|q| q.x - p.x <= wide)
            .any(|q| (*q - *p).length() <= wide)
    })
}

impl Item<'_> {
    /// Whether a reader whose allowance and resolution are at most `wide` mm is expected to have the
    /// `rims` of `face`, on `ball`, with the vertices and edges the file gives them, and to ask no
    /// other face about them (module docs). `seam` holds the edges the file is not to have.
    ///
    /// - No vertex of a rim is joined to another: no two of them are within `wide`, nor the two of
    ///   any other edge that ends at one.
    /// - No edge of a rim is made one with another. The two have the same two vertices, in a face of
    ///   one loop, and lie within twice the allowance of each other all along. An edge that closes
    ///   on its vertex is left out where it stays within the allowance of it.
    /// - No edge of a rim passes a pole of a surface it bounds. A reader looks for a pass near an
    ///   end as far out as twice its allowance.
    /// - No face across a rim is on the same ball.
    pub(super) fn rims_stand(
        &mut self,
        face: Face<'_>,
        ball: &Sphere,
        rims: &[Vec<Use<'_>>],
        seam: &[Edge<'_>],
        wide: f64,
    ) -> bool {
        let corners: Vec<Vertex<'_>> = rims.iter().flatten().map(|u| u.start()).collect();
        if any_close(corners.iter().map(|v| v.point()).collect(), wide) {
            return false;
        }
        let on_rims: BTreeSet<EdgeId> = rims.iter().flatten().map(|u| u.edge().id()).collect();
        let aside = |e: &Edge<'_>| {
            let id = e.id();
            !on_rims.contains(&id) && seam.iter().all(|s| s.id() != id) && drawn(*e).is_some()
        };
        let short = |e: Edge<'_>| {
            e.start().id() != e.end().id() && (e.start().point() - e.end().point()).length() <= wide
        };
        if corners.iter().any(|v| v.edges().filter(aside).any(short)) {
            return false;
        }
        rims.iter()
            .flatten()
            .all(|u| self.edge_stands(face, ball, u.edge(), wide))
    }

    /// The part of [`Self::rims_stand`] that is asked of each edge of a rim.
    fn edge_stands(&mut self, face: Face<'_>, ball: &Sphere, edge: Edge<'_>, wide: f64) -> bool {
        let Some((curve, over)) = drawn(edge) else {
            return false;
        };
        let ends = |e: Edge<'_>| -> BTreeSet<VertexId> { [e.start().id(), e.end().id()].into() };
        let own = ends(edge);
        if own.len() == 1 && (curve.point(over.mid()) - edge.start().point()).length() <= wide {
            return false;
        }
        let body = self.b;
        let mut poles = ball.poles().map(|q| q.point).to_vec();
        for g in edge.fins().map(|f| f.face).filter(|&g| g != face.id()) {
            let Some(g) = body.face(g) else {
                return false;
            };
            match g.surface() {
                Surface::Sphere(s) if one_ball(ball, s, wide) => return false,
                of => poles.extend(pole_points(of)),
            }
            let mut loops = g.loops();
            let (Some(only), None) = (loops.next(), loops.next()) else {
                continue;
            };
            for other in only.uses().map(Use::edge) {
                if own.len() == 2
                    && other.id() != edge.id()
                    && ends(other) == own
                    && drawn(other).is_none_or(|o| !self.apart((curve, over), o, 2.0 * wide))
                {
                    return false;
                }
            }
        }
        poles
            .iter()
            .all(|&q| self.far(q, (curve, over), 2.0 * wide))
    }

    /// Whether one of two edges is somewhere found farther than `by` from the other.
    fn apart(&mut self, a: (&Curve, Extent1d), b: (&Curve, Extent1d), by: f64) -> bool {
        PLACES.iter().any(|&k| {
            [(a, b), (b, a)].into_iter().any(|((c, over), other)| {
                self.far(c.point(over.min() + over.length() * k), other, by)
            })
        })
    }

    /// Whether every point of an edge is farther than `by` from `p`; not where that is not found.
    fn far(&mut self, p: Point3, (curve, over): (&Curve, Extent1d), by: f64) -> bool {
        let (budget, stop) = &mut self.search;
        let Ok(found) = curve.invert_within(p, Some(&over), budget, stop) else {
            return false;
        };
        // The nearest point of the whole curve, or of the interval: none of the edge is nearer.
        if found.foot().distance > by {
            return true;
        }
        // The distance to a point of a circle grows all the way round from the nearest.
        matches!((curve, found), (Curve::Circle(_), Inversion::Outside(_)))
            && [over.min(), over.max()]
                .iter()
                .all(|&t| (curve.point(t) - p).length() > by)
    }
}
