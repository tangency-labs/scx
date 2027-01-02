// Written for solidcorex. Apache-2.0.
//! A step wall across an edge between two faces of one plane that the change moves apart
//! along their normal (the pin's WR-530 addendum: `offset_geometry_creation::is_step_across_edge`
//! and `create_step_wall`, the wall's ends closed as `step_gaps::close_loop_gap` closes them).
//!
//! A block whose top is split in two, one piece moved up: the two pieces' planes stay parallel
//! and no longer meet, so their edge has no section. The pin puts a ruled wall between the two
//! offset edges (the old edge moved along each face's normal). Between planes and for a
//! straight edge that wall is the plane through the old edge and the faces' normal, and every
//! corner is where three planes meet, closed form:
//!
//! - The edge stays on the first face (`faces[0]`), now between it and the wall, along the
//!   first face's new plane; a new edge runs between the wall and the second face along the
//!   second face's.
//! - Each end joins exactly three edges: the step edge and one edge on each face, both on one
//!   third face (`sides`), a plane that is not parallel to the wall. The end vertex stays with
//!   the first face's edge, where the first face, the side and the wall meet; a new vertex
//!   takes the second face's edge, where the second face, the side and the wall meet; a new
//!   edge between the two runs between the side and the wall. The side may also be a
//!   cylinder whose axis lies along the wall (a hole or boss through a round's tangent edge on
//!   a shell's open face, the pin's #17892): the new edge is then the cylinder's ruling in the
//!   wall on the old vertex's side of the axis, met with each face's new plane, closed form.
//!   Or the side is curved and the wall cuts it across, in a circle or an ellipse (a ring
//!   rounded along its open end, between its bore and its outside, the pin's #35927): the new
//!   edge is the arc of that section between the two new planes on the old vertex's side, as
//!   the pin closes the side's gap along the side's section by the step wall's plane
//!   (`step_gaps::plane_section_bridge`); closed form ([`arc_between`]).
//!
//! - Or an end joins four: the side is two faces of one plane, one on each face, and the
//!   fourth edge runs between them along the side's line with the wall (an imprint's edge
//!   across the side, the pin's split block). The pin splits that edge where the wall's
//!   corners land on it (`step_gaps::split_edges_at_step_corners`); here it is decided up
//!   front. The fourth edge now ends at whichever corner is nearer its far end, and the new
//!   edge up the end runs from there to the other corner, against the side piece that
//!   reaches it. A fourth edge whose far end lies between the corners is not this case.
//!   One side piece may lie in the wall's plane instead (a split block whose sides are
//!   stepped out one after the other: the ledge the first step left meets the next side's
//!   split edge at its corner, row PF5333); the corners are then on the other piece's line
//!   with the wall, the fourth edge's, and the edge up the end runs between two pieces of one
//!   plane, the ledge and the wall, as the pin closes the ledge's loop gap with a segment
//!   there (`step_gaps::close_loop_gap`). Or one side piece may be a round (a cylinder)
//!   tangent to the other, a plane, along the fourth edge, both moved and still tangent
//!   along the wall's line with the plane (a shell open at a face whose round runs into a
//!   rounded corner: the top front round of a plate meets the front right round there,
//!   PF3062); the fourth edge, the round's tangent ruling, is that line after as before.
//!
//! - Or an end is a mitre: two steps from one face meet there (a plane under rounds moved in,
//!   the rounds mitred at the corner, a shell open at its bottom beside the rounds). The end
//!   joins three edges: the step edge, the first face's edge to the other step's second face
//!   (the other step's edge), and the mitre between the two second faces, which is not a
//!   plane. Both steps keep the edge with the face they share, and their walls meet along the
//!   line of the two wall planes: the vertex stays where that line meets the shared face's
//!   new plane; one new vertex, where it meets the second faces' new planes, takes the mitre;
//!   one new edge between the two runs between the two walls. The pin's step walls are
//!   closed so (`step_gaps::close_loop_gap` over both walls at the corner). Each step's
//!   corners must be its partner's, else neither is a step.
//!   A mitre runs on where the two second faces are pieces of one plane and the two walls one
//!   plane (a fillet moved alone, its contact line on a step split across it, the pin's
//!   #25638 moved-as-a-face blend, row `PF3527`): the walls, each ruled along the normal, meet
//!   along the normal line through the old vertex, and the edge up the end runs there between
//!   the two coplanar walls, the pin's two wall faces with their edge at the split.
//!
//! - Or an end is a corner: the end vertex joins only the step edge and one other straight
//!   step edge between the same two faces (a notch corner of a piece imprinted on a plane, or
//!   of a piece cut off a side by an imprint across it, PF2013). The two walls meet along
//!   their planes' line, as a mitre's do: the vertex stays where that line meets the first
//!   face's new plane, one new vertex, where it meets the second face's, takes both second
//!   face edges, and one new edge between the two runs between the two walls. Both steps keep
//!   their edges with the same face (the one of smaller id), and each step's corners must be
//!   its partner's, else neither is a step. The pin's step walls are closed so: the gap
//!   between the two walls' ends at the corner is closed by `step_gaps::close_loop_gap`, and
//!   the edges across are split at the walls' corners (`split_edges_at_step_corners`).
//!
//! - Or the edge is closed, one vertex round a circle (curved rails, the pin's ruled wall
//!   between two trimmed circles): two faces of one plane split by a circle in it (a torus
//!   round tangent to a plane along its crest or trough circle counts as that plane there,
//!   PF1284), or two faces of one cylinder split by a circle square to its axis, one moved
//!   along its normal.
//!   The rails are the circle carried onto each face's new surface (moved along the plane's
//!   normal, or to the moved cylinder's radius), and the wall between them, ruled along the
//!   normal, is closed form: a cylinder between the circles of two planes (its seam a new
//!   edge between the vertex and the new one), or the plane annulus between the coaxial
//!   circles of two cylinders (two loops, no seam). The vertex stays with the first face's
//!   circle; the second face's own edges there (its seam) go to the new vertex on its rail.
//!   Any other edge at the vertex leaves the edge refused.
//!   A closed ellipse between two faces of one plane, planes after too (an imprinted leaning
//!   cylinder), steps the same way: the rails are the ellipse carried along the normal onto
//!   each new plane, and the wall between them, ruled along the normal as the pin rules it,
//!   is the elliptic cylinder over them, the procedural extrusion of one rail onto the other
//!   (exact, its rims' and seam's pcurves closed form), its seam a new edge as a band's.
//!   Two faces of one sphere or one cone split by a circle about its axis (PF2020) step the
//!   same way: the rails are the circle moved along the old surface's normal onto each new
//!   surface (scaled about the sphere's centre, carried along the cone's normal lines), and
//!   the wall between the two coaxial rails is the cone through them (a plane annulus for
//!   rails in one plane, a sphere's great circle), exactly the pin's ruled wall, its seam a
//!   new edge as a band's.
//!
//! - Or the edge is a ruling between two pieces of one cylinder or one cone (its side split
//!   along its rulings, PF2018), each read by its tangent plane along the ruling; the new
//!   surfaces are coaxial cylinders or parallel cones, so those planes stay parallel and the
//!   wall between the two rulings is the plane strip through the axis. A disk piece's split
//!   line whose ends lie on side pieces of one cylinder or cone ends in the ruling where its
//!   plane wall meets that surface.
//!
//! - Or the edge is an open arc of a circle about the axis between two pieces of one cylinder
//!   or one cone (a notch cut off its side, PF2019), the new surfaces coaxial cylinders or
//!   parallel cones, or an open arc of any circle between two pieces of one sphere (a
//!   meridian, or a notch's arc), the new spheres concentric: the rails are the arc carried
//!   along the normal onto each new surface and the wall the plane annulus sector (cylinder,
//!   sphere's great circle) or the cone of normal lines (cone, sphere's small circle) between
//!   them (the pin's ruled wall between the two offset arcs, exact). Where such steps mitre at
//!   a sphere's pole, its collapsed edge goes with the first face and a new one stays at the
//!   old pole for the others ([`part_poles`]). Each end is a corner (the
//!   ruling step up the notch's side, between the same faces) or a mitre (a ruling step from
//!   one of its faces, or another such arc, and the edge between their other faces, with at
//!   most one face's own edge, a seam, which goes to the new vertex unless it is the shared
//!   face's); its corners are the old end carried along the normal onto each new surface, the
//!   arc's normal line there, which lies in every wall through the end. A corner's two steps
//!   keep their edges with the face that moves where only one does, else with the face of
//!   smaller id. A corner on a sphere's pole (half a ball, cut along a meridian and the one
//!   opposite, #4692) parts the pole's collapsed edges between the two faces as a mitre there
//!   does.
//!   On a ball an end may also lie between two runs of pieces round the vertex, each run on one
//!   new sphere: four pieces of a ball cut along two planes, or a piece with its own seam
//!   ([`Work::ball_fan`]). One run keeps the vertex, and what lies inside the other goes to the
//!   new one.
//!
//!   A NURBS edge between two pieces of one cylinder whose new surfaces are coaxial
//!   cylinders (a pocket split into a bore by a sketched outline, the bore around it moved,
//!   PF3028) steps as such an arc does: its rails are the edge's piece carried along the
//!   normal, radially, onto each new cylinder (an affine map, so each rail is the edge's
//!   control points mapped, exact), the wall the pin's ruled net between them, and its ends
//!   corners or mitres on the normal lines through the old ends.
//!
//! - Or the edge is an open arc of a circle in the two faces' plane, both faces planes before
//!   and after (an imprinted circle crossing a block's edge, PF1944). The pin rules its wall
//!   between the two offset arcs; here it is closed form: the rails are the circle carried
//!   along its axis onto each face's new plane, and the wall between them the cylinder of the
//!   circle's radius, its seam opposite the arc's middle. Each end closes as a straight
//!   step's does, its line up the end the wall's ruling in the side plane on the old vertex's
//!   side of the axis (a side along the axis only), and both ends may lie on one side face
//!   (one side plane crossed twice). A mitre end, or a round read by its tangent plane, leaves
//!   the arc refused.
//!
//! - Or the edge is a NURBS curve in the two faces' plane (its control polygon there, so its
//!   hull holds it), both faces planes before and after: closed (one vertex, an imprinted
//!   spline profile inside a face) or open (crossing a block's edge). The rails are the curve,
//!   over the edge's interval, carried along the normal onto each new plane, and the wall is
//!   the pin's own: the ruled NURBS net between the two rails (`create_step_wall`'s
//!   `create_ruled_surface`, here [`scx_make::ruled_net`]), exactly the cylinder over the
//!   curve, its side rows the rails to the bit. A closed wall is closed across its seam (a new
//!   edge, as a band's) with the period proved from the rails' closure; an open one's ends
//!   close as an ellipse arc's do, up the wall's rulings in the side.
//!
//! - Or the edge is where a wall runs tangent into a shell's open cylinder round, and the walls
//!   on the round's two sides meet each other before either reaches it (`super::across`,
//!   row `PF7356`): the plane moved in and the round's tangent plane at the edge are parallel and
//!   apart, and the wall between them ends the shell square where the round begins.
//!
//! - Or the edge is the arc where a shell's open ball at a corner of rounds runs into one of
//!   them, the round moved about its axis (row `PF7517`): the rails are the arc and the moved
//!   round's circle in its plane, the wall the plane annulus sector between them. Each end is a
//!   mitre with the arc of the next round there: the ball keeps the vertex, and the two rounds'
//!   edges with the flat between them go to the new one ([`Work::ball_corner`]).
//!
//! - Or the edge is one where a wall of any kind, moved in, runs smoothly into a shell's flat opening (a
//!   foot rounded all round, whose round turns the corners of rounded uprights: a torus, a stored
//!   blend or a net there; row `PF13061`). The opening keeps the edge, the wall's own is the edge slid
//!   along the opening's normal by the wall's thickness, and the wall between the two is ruled
//!   along that normal: a plane, a cylinder, or the slid conic or ruled net. Each end is a mitre
//!   with the next such edge of the opening, on the normal line through the old vertex, where the two
//!   walls meet square or run on into each other ([`Work::opening_rail`]).
//!   Where the foot's round is wider than an upright's, the corner between two rounds is a patch
//!   that meets the opening in one point (row `PF13178`): that vertex joins the opening's two edges and
//!   the patch's two edges with the rounds. The opening keeps the vertex, the patch's edges and its
//!   pole go to the new one a wall above it, and the two walls meet along the line between them
//!   ([`Work::point_corner`], for a straight edge or an arc).
//!
//! Anything else (another curve or surface, an end of another shape) leaves the edge
//! refused as before.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, Fin, LoopRecord, Origin,
    UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, CurveError, Ellipse, Line};
use scx_num::budget::Exhausted;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::sweep_along::SMOOTH_ANGLE;
use scx_surface::{Closed, Cone, Cylinder, Extrusion, Plane, Procedural, Sphere, Surface};

use super::flip::{meet, place, plane, rewire};
use super::{Work, absent};
use crate::error::{LocalDefect, LocalError};

/// A step across one edge, planned (module docs).
pub(super) struct Step {
    /// The edge; it stays with `faces[0]` and the wall.
    pub(super) edge: EdgeId,
    /// The two faces of the old surface; the second's use of the edge goes to the new edge.
    pub(super) faces: [FaceId; 2],
    /// The edge's two ends, or its one vertex round a closed edge.
    pub(super) kind: Kind,
}

/// An open step's two ends, or a closed one's ring.
pub(super) enum Kind {
    /// The edge's two ends, first to last, and its rails where it is an arc (a straight
    /// edge's wall is the plane through its corners).
    Open([End; 2], Option<Rails>),
    /// A closed edge (module docs).
    Ring(Ring),
}

/// A closed step: the edge's one vertex, its rails and the wall between them.
pub(super) struct Ring {
    /// The vertex; it stays with the first face's rail.
    v: VertexId,
    /// The rails, on the first face's new surface and on the second's, both run as the
    /// edge ran and over its interval: circles, ellipses (a [`RingWall::Slid`] wall), or
    /// NURBS curves (a [`RingWall::Ruled`] wall).
    rails: [Curve; 2],
    interval: Extent1d,
    /// The second face's own edges at the vertex (its seam), which go to the new vertex.
    seconds: Vec<EdgeId>,
    /// The poles there that both faces use ([`part_poles`]).
    poles: Vec<EdgeId>,
    /// The wall between the rails, before its sense is set from the loops.
    wall: RingWall,
}

/// An open arc step's rails: the old circle or ellipse carried along its axis onto the first
/// face's new plane and onto the second's, both run as the edge ran, the first rail's
/// interval (the edge's) and the second's between the new vertices. The wall between them is
/// the cylinder of the circle's radius, or the ellipse's elliptic cylinder.
#[derive(Clone)]
pub(super) struct Rails {
    curves: [Curve; 2],
    high: Extent1d,
    low: Extent1d,
}

/// The wall a step's ends are read against: the plane through a straight edge along the
/// first face's normal (a point and its normal), the cylinder over a circle's arc (its axis
/// and radius), or the elliptic cylinder over an ellipse's arc (its axis direction: its
/// rulings run along it).
#[derive(Clone, Copy)]
enum Wall {
    Plane((Point3, Vec3)),
    Band((Point3, Vec3), f64),
    Slid(Vec3),
}

/// The closed-form wall of a ring.
#[derive(Clone, Copy)]
enum RingWall {
    /// The plane annulus between two coaxial circles of one plane (cylinder faces); the
    /// circles' frame.
    Annulus(Frame),
    /// The cylinder between two circles of one radius on parallel planes (plane faces):
    /// the first rail's frame and the radius.
    Band(Frame, Length),
    /// The elliptic cylinder between two ellipses of one shape on parallel planes (plane
    /// faces): the first rail slid along the planes' normal onto the second, the procedural
    /// extrusion of the conic itself (the pin's ruled wall between the two trimmed rails,
    /// which for an ellipse moved along its plane's normal is that cylinder).
    Slid,
    /// The ruled NURBS wall between two closed NURBS rails of one knot vector on parallel
    /// planes (plane faces), the second the first carried along the planes' normal: the
    /// pin's own wall (`create_step_wall`, `create_ruled_surface` between the two rails),
    /// exactly the cylinder over the curve, closed across its seam with the rails' period.
    Ruled,
    /// The cone between two coaxial circles of different radii on parallel planes (sphere or
    /// cone faces, each circle the old one moved along the surface's normal): the first
    /// rail's frame, its radius and the half-angle along the frame's z. The pin's ruled wall
    /// between the two rails is exactly this cone (both rails on the normal lines through the
    /// old circle, which meet the axis at one point).
    Cone(Frame, Length, f64),
}

impl Ring {
    /// The vertex's place, on the first rail, and the new vertex's, on the second.
    fn high(&self) -> Point3 {
        self.rails[0].point(self.interval.min())
    }

    fn low(&self) -> Point3 {
        self.rails[1].point(self.interval.min())
    }
}

/// One end of a step.
#[derive(Clone)]
pub(super) struct End {
    /// The end vertex; it stays with the first face's edge there.
    pub(super) v: VertexId,
    /// The third face (the one the edge up the end goes against), and the second face's
    /// edge at the end.
    pub(super) side: FaceId,
    pub(super) second: EdgeId,
    /// The two edges, consecutive in `side`'s loop, the edge up the end goes between:
    /// `[first, second]`, or at a four-edge end the fourth edge and the side piece's own.
    pub(super) between: [EdgeId; 2],
    /// A four-edge end's fourth edge, where it now ends at the new vertex; on a ball, every
    /// other edge that goes there ([`Work::ball_fan`]).
    pub(super) lowered: Vec<EdgeId>,
    /// At a mitre or a corner on a sphere's pole, its collapsed edges ([`part_poles`]), and the
    /// faces whose uses of them stay at the vertex.
    pub(super) poles: Vec<EdgeId>,
    pub(super) kept: Vec<FaceId>,
    /// A mitre or corner end's other step (its edge, the first face's edge here): the new
    /// vertex and the edge up the end are both steps' (module docs). At a corner end it is
    /// also `second`: the other step's own edge, which keeps the vertex.
    pub(super) mitre: Option<EdgeId>,
    /// The corner on the first face's new plane (the vertex's place) and on the second's
    /// (the new vertex's).
    pub(super) high: Point3,
    pub(super) low: Point3,
    /// The arc the edge up the end runs along where the wall cuts a curved side across; the
    /// segment between the corners else.
    up: Option<Box<UpArc>>,
}

/// An arc of a circle or an ellipse up a step's end, from its first corner to its second.
#[derive(Debug, Clone, Copy)]
struct UpArc {
    conic: Conic,
    interval: Extent1d,
}

/// The conics a side is cut in by a step's wall.
#[derive(Debug, Clone, Copy)]
enum Conic {
    Circle(Circle),
    Ellipse(Ellipse),
}

impl Conic {
    fn of(c: &Curve) -> Option<Self> {
        match c {
            Curve::Circle(k) => Some(Self::Circle(*k)),
            Curve::Ellipse(k) => Some(Self::Ellipse(*k)),
            _ => None,
        }
    }

    fn reversed(self) -> Self {
        match self {
            Self::Circle(k) => Self::Circle(k.reversed()),
            Self::Ellipse(k) => Self::Ellipse(k.reversed()),
        }
    }

    fn curve(self) -> Curve {
        match self {
            Self::Circle(k) => Curve::Circle(k),
            Self::Ellipse(k) => Curve::Ellipse(k),
        }
    }

    /// Its frame, and its reach along the frame's x and y, the second against y where it runs in
    /// the reversed sense: at `t` it stands `x cos t` and `y sin t` along them.
    fn axes(self) -> (Frame, [f64; 2]) {
        match self {
            Self::Circle(k) => {
                let r = k.radius().mm();
                (*k.frame(), [r, r * k.sense().sign()])
            }
            Self::Ellipse(k) => (
                *k.frame(),
                [k.semi_x().mm(), k.semi_y().mm() * k.sense().sign()],
            ),
        }
    }
}

impl End {
    /// Whether the end is a corner (module docs): the other step's edge is the second face's
    /// edge here.
    fn corner(&self) -> bool {
        self.mitre == Some(self.second)
    }
}

impl Step {
    /// The vertex places the step sets: each end at its first corner.
    pub(super) fn places(&self) -> Vec<(VertexId, Point3)> {
        match &self.kind {
            Kind::Open(ends, _) => ends.iter().map(|x| (x.v, x.high)).collect(),
            Kind::Ring(r) => vec![(r.v, r.high())],
        }
    }

    /// Each end vertex, and whether the end is a mitre.
    fn ends_mitred(&self) -> Vec<(VertexId, bool)> {
        match &self.kind {
            Kind::Open(ends, _) => ends.iter().map(|x| (x.v, x.mitre.is_some())).collect(),
            Kind::Ring(r) => vec![(r.v, false)],
        }
    }

    /// Whether each mitre end has its partner among `all`: the other step, with a mitre end
    /// at the same vertex onto this step's edge, the same mitre edge and the same corners; a
    /// corner end's partner has a corner end there onto this step's edge, with the same second
    /// face (the first is another where three pieces of a ball stay together,
    /// [`Work::ball_fan`]).
    fn mitres_paired(&self, all: &[Self], tol: f64) -> bool {
        let Kind::Open(ends, _) = &self.kind else {
            return true;
        };
        ends.iter().all(|x| {
            let Some(m) = x.mitre else {
                return true;
            };
            all.iter().any(|t| {
                t.edge == m
                    && matches!(&t.kind, Kind::Open(theirs, _) if theirs.iter().any(|y| {
                        y.v == x.v
                            && y.mitre == Some(self.edge)
                            && if x.corner() {
                                y.corner() && t.faces[1] == self.faces[1]
                            } else {
                                y.second == x.second
                            }
                            && y.high.distance(x.high) <= tol
                            && y.low.distance(x.low) <= tol
                    }))
            })
        })
    }

    /// The end vertices.
    pub(super) fn vertices(&self) -> Vec<VertexId> {
        match &self.kind {
            Kind::Open(ends, _) => ends.iter().map(|x| x.v).collect(),
            Kind::Ring(r) => vec![r.v],
        }
    }

    /// Where edge `e` now ends, an end vertex for the second face's edge there, moved to
    /// the new vertex's place.
    pub(super) fn lowered(&self, e: EdgeId) -> Vec<(VertexId, Point3)> {
        match &self.kind {
            Kind::Open(ends, _) => ends
                .iter()
                .filter(|x| x.second == e && !x.corner() || x.lowered.contains(&e))
                .map(|x| (x.v, x.low))
                .collect(),
            Kind::Ring(r) if r.seconds.contains(&e) => vec![(r.v, r.low())],
            Kind::Ring(_) => Vec::new(),
        }
    }

    /// The edge's new curve: the line from its first end to its second, or an arc's or a
    /// ring's first rail.
    pub(super) fn curve(&self) -> Result<Curve, LocalError> {
        match &self.kind {
            Kind::Open(_, Some(arc)) => Ok(arc.curves[0].clone()),
            Kind::Open([a, b], None) => Ok(Curve::Line(
                Line::new(a.high, b.high - a.high).map_err(LocalDefect::Curve)?,
            )),
            Kind::Ring(r) => Ok(r.rails[0].clone()),
        }
    }
}

/// A straight edge, or an open arc, a step may cross: its two faces as its fins run, its old
/// ends, each face's support plane after the change, and an arc's circle or ellipse and
/// interval.
#[derive(Clone)]
struct Straight {
    faces: [FaceId; 2],
    at: [Point3; 2],
    planes: [(Point3, Vec3); 2],
    arc: Option<(Curve, Extent1d)>,
}

impl Straight {
    /// The faces, and their planes, the other way round.
    fn swapped(self) -> Self {
        Self {
            faces: [self.faces[1], self.faces[0]],
            at: self.at,
            planes: [self.planes[1], self.planes[0]],
            arc: self.arc,
        }
    }

    /// The wall: the plane through the old edge along the first face's normal, or an arc's
    /// cylinder (its circle's axis and radius, or an ellipse's axis).
    fn wall(&self) -> Option<Wall> {
        match &self.arc {
            Some((Curve::Circle(c), _)) => {
                return Some(Wall::Band(
                    (c.frame().origin(), *c.frame().z()),
                    c.radius().mm(),
                ));
            }
            Some((Curve::Ellipse(c), _)) => return Some(Wall::Slid(*c.frame().z())),
            // A NURBS curve in the faces' old plane: its wall is slid along the normal.
            Some((Curve::Nurbs(_), _)) => return Some(Wall::Slid(self.planes[0].1)),
            Some(_) => return None,
            None => {}
        }
        let run = self.at[1] - self.at[0];
        let normal = self.planes[0].1.cross(run).normalized()?;
        Some(Wall::Plane((self.at[0], *normal)))
    }
}

/// The step across an edge another step's end meets ([`Work::across`]): a straight step's
/// faces and wall plane (a point and its normal), or an arc between revolved pieces.
enum Across {
    Plane([FaceId; 2], (Point3, Vec3)),
    Arc(Box<RevArc>),
}

impl Across {
    fn faces(&self) -> [FaceId; 2] {
        match self {
            Self::Plane(f, _) => *f,
            Self::Arc(a) => a.faces,
        }
    }
}

/// An arc step's end ([`Work::rev_arc_step`]): a corner onto the step across `x`, or a
/// mitre onto the step across `x` (sharing face `g`, its other face `h`) with the mitre `y`
/// and another edge `own` that goes to the new vertex: a face's own, or at an open ball's
/// corner the second of the two there ([`Work::ball_corner`]).
enum ArcEnd {
    Corner(EdgeId),
    Fan(Fan),
    Mitre {
        x: EdgeId,
        y: EdgeId,
        g: FaceId,
        h: FaceId,
        own: Option<EdgeId>,
    },
}

/// An arc step's end between pieces of one ball ([`Work::ball_fan`]).
struct Fan {
    /// The other step's edge.
    x: EdgeId,
    /// The faces that stay with the vertex.
    kept: Vec<FaceId>,
    /// The edges that go to the new vertex.
    lowered: Vec<EdgeId>,
}

/// An open arc between two pieces of one cylinder or cone ([`Work::rev_arc`]): its faces,
/// its interval, and its rails on each face's new surface (in the faces' order), circles
/// about the axis run as the arc ran, or a NURBS edge's rails on coaxial cylinders. Or a rail of
/// a shell's flat opening ([`Work::opening_rail`]): the edge itself and the edge slid.
#[derive(Clone)]
pub(super) struct RevArc {
    faces: [FaceId; 2],
    interval: Extent1d,
    rails: [Lift; 2],
}

/// One rail of a [`RevArc`], with the way an old point is carried onto it along the old
/// surface's normal.
#[derive(Clone)]
enum Lift {
    /// A circle about the axis: a point goes to the circle's point at its angle.
    Circle(Circle),
    /// A NURBS edge between two pieces of one cylinder carried radially onto a coaxial
    /// cylinder (PF3028): the map scaling distances from the axis by the radii's ratio, and
    /// the rail, the edge's piece over its interval mapped by it (exact: an affine image of a
    /// NURBS curve is its control points' image). Or any edge slid along a direction, the map a
    /// translation.
    Radial(scx_num::math::Affine, Curve),
}

impl Lift {
    fn curve(&self) -> Curve {
        match self {
            Self::Circle(c) => Curve::Circle(*c),
            Self::Radial(_, c) => c.clone(),
        }
    }
}

impl RevArc {
    /// The rails' points at the angle of `p` about their axis: the old point at that angle
    /// moved along the normal onto each new surface. `None` for `p` on the axis.
    fn corners(&self, p: Point3) -> Option<[Point3; 2]> {
        let at = |l: &Lift| match l {
            Lift::Circle(c) => {
                let (o, z) = (c.frame().origin(), *c.frame().z());
                let off = p - o;
                let radial = (off - z * off.dot(z)).normalized()?;
                Some(o + *radial * c.radius().mm())
            }
            Lift::Radial(map, _) => Some(map.apply(p)),
        };
        Some([at(&self.rails[0])?, at(&self.rails[1])?])
    }
}

/// The map carrying a point on the cylinder of radius `from` about the axis through `o`
/// along the unit `z` radially onto the coaxial cylinder of radius `to`: distances from the
/// axis scaled by `to / from`, `p' = o + Z (p - o) + k (I - Z) (p - o)` with `Z = z z^T`.
fn radial_map(o: Point3, z: Vec3, from: f64, to: f64) -> scx_num::math::Affine {
    let k = to / from;
    let col = |e: Vec3| e * k + z * ((1.0 - k) * z.dot(e));
    let [x, y, w] = [col(Vec3::X), col(Vec3::Y), col(Vec3::Z)];
    let ov = o - Point3::ORIGIN;
    let image = x * ov.x + y * ov.y + w * ov.z;
    scx_num::math::Affine::from_axes(x, y, w, Point3::ORIGIN + (ov - image))
}

/// An arc's rails: its circle or ellipse `c` (over `interval`) carried along the axis onto
/// each face's new plane `planes` (module docs), and the second rail's interval between the
/// corners `low`; `None` where a rail cannot be made.
fn rails(
    (c, interval): (&Curve, Extent1d),
    planes: [(Point3, Vec3); 2],
    low: [Point3; 2],
) -> Option<Rails> {
    if let Curve::Nurbs(n) = c {
        return nurbs_rails(n, interval, planes);
    }
    let (Some(r0), Some(r1)) = (carried(c, planes[0].0), carried(c, planes[1].0)) else {
        return None;
    };
    // The corners' angles on the second rail, the first nearest the old start and the
    // second past it as the edge ran (the rails share the old circle's axes).
    let turn = core::f64::consts::TAU;
    let t0 = angle(&r1, low[0]);
    let t0 = t0 + turn * ((interval.min() - t0) / turn).round();
    let t1 = t0 + (angle(&r1, low[1]) - t0).rem_euclid(turn);
    Extent1d::new(t0, t1).map(|low| Rails {
        curves: [r0, r1],
        high: interval,
        low,
    })
}

/// An open NURBS arc's rails: the curve over `interval` (the pin's trimmed NURBS curve,
/// `edge_create_trimmed_nurbs_curve`) carried along the planes' normal onto each new plane
/// `planes`, both over the piece's own domain, `interval`. The step's ends lie on the wall's
/// rulings through the old ends ([`Work::slid_ruling`], the only end line of a slid wall), so
/// the corners on the second rail are its ends: the second rail's interval is the first's.
/// `None` where the piece cannot be cut or carried.
fn nurbs_rails(
    n: &scx_nurbs::NurbsCurve<3>,
    interval: Extent1d,
    planes: [(Point3, Vec3); 2],
) -> Option<Rails> {
    let piece = Curve::Nurbs(std::sync::Arc::new(n.trimmed(interval).ok()?));
    let at = piece.point(interval.min());
    let z = *planes[0].1.normalized()?;
    let moved = |q: Point3| {
        let by = scx_num::math::Affine::translation(z * (q - at).dot(z));
        piece.transformed(&by).ok().map(|(c, _)| c)
    };
    Some(Rails {
        curves: [moved(planes[0].0)?, moved(planes[1].0)?],
        high: interval,
        low: interval,
    })
}

/// A shell's flat opening: its plane by a point and the normal away from the material, and how far the
/// face's own normals turn from that one ([`Work::tilt`]).
#[derive(Clone, Copy)]
struct Flat {
    at: Point3,
    normal: Vec3,
    tilt: f64,
}

/// Whether the NURBS curve `c` lies on the plane `p` (a point and its normal) within `tol`
/// (every control point does, so its hull, which holds the curve, does too), and the normal
/// `moved` of the planes it is carried onto is the plane's over the hull's reach, so the
/// curve carried along it lies on them. `false` for another curve.
fn hull_on(c: &Curve, p: (Point3, Vec3), moved: Vec3, tol: f64) -> bool {
    let (Curve::Nurbs(n), Some(z), Some(m)) = (c, p.1.normalized(), moved.normalized()) else {
        return false;
    };
    let hull = n.points().iter().map(|q| Point3::new(q[0], q[1], q[2]));
    let mut reach = 0.0_f64;
    for q in hull {
        if (q - p.0).dot(*z).abs() > tol {
            return false;
        }
        reach = reach.max(q.distance(p.0));
    }
    z.cross(*m).length() * reach <= tol
}

/// The ruled NURBS wall between two NURBS rails of one knot vector, the second the first
/// carried along a direction (the pin's `create_step_wall`: `create_ruled_surface` between
/// the two trimmed rails): the net from `rails[0]` at `v = 0` to `rails[1]` at `v = 1`, or the
/// other way round where `flip`, so it faces `S_u x S_v` or against it. Its side rows are the
/// rails to the bit ([`scx_make::ruled_net`]), and a closed pair's period across the seam
/// is proved from their closure ([`NurbsSurface::with_smooth_periods`]).
// perf: an open wall's result check (the offset gate's faces_cross, interval enclosures of
// the net against its plane neighbours) is about half of the op, which runs 0.95-2.87x the
// pin's on the open blob cases (refused before); slow-down row SD193.
fn ruled_wall(rails: [&Curve; 2], flip: bool, edge: EdgeId) -> Result<Surface, LocalError> {
    let (Curve::Nurbs(r0), Curve::Nurbs(r1)) = (rails[0], rails[1]) else {
        return Err(absent(edge.into()));
    };
    let rows = if flip { [&**r1, &**r0] } else { [&**r0, &**r1] };
    let net = scx_make::ruled_net(rows, [0.0, 1.0]).map_err(LocalDefect::Make)?;
    Ok(Surface::Nurbs(
        std::sync::Arc::new(net).with_smooth_periods(),
    ))
}

/// The frame of a circle or an ellipse, and its reach from its centre (its larger semi-axis);
/// `None` for another curve.
fn conic_frame(c: &Curve) -> Option<(Frame, f64)> {
    match c {
        Curve::Circle(k) => Some((*k.frame(), k.radius().mm())),
        Curve::Ellipse(k) => Some((*k.frame(), k.semi_x().mm().max(k.semi_y().mm()))),
        _ => None,
    }
}

/// The circle or ellipse `c` carried along its axis onto the plane through `q` square to it,
/// its axes and sense kept; `None` for another curve.
fn carried(c: &Curve, q: Point3) -> Option<Curve> {
    let (frame, _) = conic_frame(c)?;
    let (o, z) = (frame.origin(), *frame.z());
    let moved = Frame::new(o + z * (q - o).dot(z), z, *frame.x())?;
    match c {
        Curve::Circle(k) => Circle::new(moved, k.radius(), k.sense())
            .ok()
            .map(Curve::Circle),
        Curve::Ellipse(k) => Ellipse::new(moved, k.semi_x(), k.semi_y(), k.sense())
            .ok()
            .map(Curve::Ellipse),
        _ => None,
    }
}

/// The arc of `c` from the first of the parallel planes `planes` (each a point and its normal)
/// to the second, and its ends there. Along a plane's normal the conic runs as
/// `m + r cos(t - top)`, so it crosses the plane at `top ± acos(h / r)`: both ends are
/// taken on the side of `top` the old vertex `old` is on, and the arc between them passes neither
/// the highest nor the lowest point. Each end is read along its own plane's normal, the two
/// being parallel only within the tolerance. `None` where a plane misses the conic or stands within
/// `tol` of its highest or lowest point, by height or by half the chord it cuts off, or where
/// `old` lies over one of those points.
fn arc_between(
    c: Conic,
    planes: [(Point3, Vec3); 2],
    old: Point3,
    tol: f64,
) -> Option<(UpArc, [Point3; 2])> {
    let curve = c.curve();
    let (frame, [a, b]) = c.axes();
    let least = a.min(b.abs());
    let o = frame.origin();
    let first = *planes[0].1.normalized()?;
    let seen = angle(&curve, old);
    // One plane's crossing beside `old`, and which side of the highest point that is.
    let end = |(q, m): (Point3, Vec3)| -> Option<(f64, f64)> {
        let m = *m.normalized()?;
        let n = if m.dot(first) < 0.0 { -m } else { m };
        // From the stored axes, not from points of the conic: far from the world's origin a point's
        // rounding would change the reach `r`.
        let (x, y) = (frame.x().dot(n) * a, frame.y().dot(n) * b);
        let r = sqrt(x * x + y * y);
        let top = scx_num::fmath::atan2(y, x);
        let way = scx_num::fmath::sin(seen - top);
        let h = (q - o).dot(n);
        // `o` and `q` are held to a rounding of their size, and `h` is worked out in a few more.
        let size = (o - Point3::ORIGIN).length() + (q - Point3::ORIGIN).length() + r;
        let room = tol + 8.0 * f64::EPSILON * size;
        let turn = scx_num::fmath::acos(h / r);
        let clear = way.abs() * least > tol
            && r - h.abs() > room
            && scx_num::fmath::sin(turn) * least > tol;
        clear.then(|| (top + turn * way.signum(), way.signum()))
    };
    let ((from, side), (to, other)) = (end(planes[0])?, end(planes[1])?);
    if side != other {
        return None;
    }
    // The two highest points may be read a whole turn apart.
    let whole = core::f64::consts::TAU;
    let ends = [from, to + whole * ((from - to) / whole).round()];
    let corners = ends.map(|t| curve.point(t));
    let on = |p: Point3, (q, m): (Point3, Vec3)| {
        m.normalized().is_some_and(|n| (p - q).dot(*n).abs() <= tol)
    };
    if !on(corners[0], planes[0]) || !on(corners[1], planes[1]) {
        return None;
    }
    let (conic, [from, to]) = if ends[0] <= ends[1] {
        (c, ends)
    } else {
        (c.reversed(), ends.map(|t| -t))
    };
    let interval = Extent1d::new(from, to)?;
    Some((UpArc { conic, interval }, corners))
}

/// The angle of `p` about the circle's or ellipse's `c` axis, as `c` runs (an ellipse's own
/// parameter: the angle of `p` scaled onto the unit circle along its axes).
fn angle(c: &Curve, p: Point3) -> f64 {
    let (frame, (a, b), sense) = match c {
        Curve::Circle(k) => (*k.frame(), (1.0, 1.0), k.sense()),
        Curve::Ellipse(k) => (*k.frame(), (k.semi_x().mm(), k.semi_y().mm()), k.sense()),
        _ => return f64::NAN,
    };
    let d = p - frame.origin();
    let y = frame.y().as_vec() * sense.sign();
    scx_num::fmath::atan2(d.dot(y) / b, d.dot(frame.x().as_vec()) / a)
}

/// The wall slid from the rail `rail` over `range` by `down` (onto the other rail), as the
/// procedural extrusion of the rail itself, facing `S_u x S_v` where `flip` is false (`v` in
/// `[0, 1]`) and against it where `flip` is true (slid back by `-down` over `v` in `[-1, 0]`):
/// the pin's ruled wall between two rails one carried along a direction onto the other.
fn slid_wall(
    rail: &Curve,
    range: Extent1d,
    down: Vec3,
    flip: bool,
    edge: EdgeId,
) -> Result<Surface, LocalError> {
    let (along, v) = if flip {
        (-down, Extent1d::new(-1.0, 0.0))
    } else {
        (down, Extent1d::new(0.0, 1.0))
    };
    let v = v.ok_or_else(|| absent(edge.into()))?;
    let wall = Extrusion::new(rail, range, along, v)
        .and_then(Procedural::new)
        .map_err(|e| LocalDefect::Surface(scx_surface::SurfaceError::Procedural(e)))?;
    Ok(Surface::Procedural(std::sync::Arc::new(wall)))
}

/// The plane a ring step reads for surface `x` (the face's old surface `old`, or its new one)
/// along the circle `circle` through `at`: a plane's own, or a torus's tangent plane along the
/// circle where it is a crest or trough of the torus (a round tangent to a plane, PF1284): the
/// circle about the torus's axis at its major radius, at the minor radius off its centre plane.
/// A torus offset keeps its centre circle, so its new crest or trough on that side is the
/// circle of the same radius carried along the axis to the new minor radius, and its tangent
/// plane there is square to the axis: the wall between it and the plane's circle is the
/// cylinder of the circle's radius, exact. `None` for another surface, or a torus whose axis
/// is not the circle's or that the circle does not run along its crest or trough.
fn ring_support(
    old: &Surface,
    x: &Surface,
    circle: &Circle,
    at: Point3,
    tol: f64,
) -> Option<(Point3, Vec3)> {
    let (Surface::Torus(was), Surface::Torus(t)) = (old, x) else {
        return plane(x);
    };
    let (o, z) = (was.frame().origin(), *was.frame().z());
    let off = circle.frame().origin() - o;
    let reach = circle.radius().mm() + was.major().mm() + was.minor().mm() + off.length();
    if circle.frame().z().cross(z).length() * reach > tol
        || off.cross(z).length() > tol
        || (circle.radius().mm() - was.major().mm()).abs() > tol
    {
        return None;
    }
    let h = (at - o).dot(z);
    if (h.abs() - was.minor().mm()).abs() > tol {
        return None;
    }
    // The new torus's centre on the old axis: offset moves no centre circle.
    if (t.frame().origin() - o).cross(z).length() > tol
        || t.frame().z().cross(z).length() * reach > tol
    {
        return None;
    }
    Some((t.frame().origin() + z * (t.minor().mm() * h.signum()), z))
}

/// The edges at a vertex ([`star`]).
#[derive(Debug, Default)]
struct Star {
    /// Those between two faces: at most [`Self::MOST`], or [`Self::MOST_ON_BALL`].
    rest: Vec<EdgeId>,
    /// Each face's own (all its fins on one face, a cylinder's seam): at most two, or
    /// [`Self::MOST_ON_BALL`] of a ball's.
    own: Vec<EdgeId>,
    /// The poles (collapsed edges).
    poles: BTreeSet<EdgeId>,
    /// Whether the read ended before the last edge: what is listed is then a part of what is there,
    /// by the order of the edges, and no end of a step is made of it.
    cut: bool,
}

impl Star {
    /// One more edge between two faces than an end of a step has beside the step's own.
    const MOST: usize = 4;
    /// The same at a ball's corner, where many of its pieces may meet ([`Work::ball_fan`]).
    const MOST_ON_BALL: usize = 16;
}

/// The edges of `body` at `v` other than `but`, read until there are too many for the end of a
/// step: four between two faces, or two of the faces' own. With `balls`, a ball's own edges do not end
/// the read however many there are (an open ball's corner, [`Work::ball_corner`]), and sixteen between
/// two faces do. `pay` is told 1
/// before each edge is looked at, a pole too, and 1 before each of its fins.
///
/// # Errors
///
/// The one `pay` gives, which ends the read; [`LocalDefect`] where `v` is not in the body.
fn star(
    body: &Brep,
    but: EdgeId,
    v: VertexId,
    balls: bool,
    mut pay: impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<Star, LocalError> {
    let most = if balls {
        Star::MOST_ON_BALL
    } else {
        Star::MOST
    };
    let mut at = Star::default();
    for x in body.vertex(v).ok_or_else(|| absent(v.into()))?.edges() {
        pay(1)?;
        let id = x.id();
        if id == but || at.rest.contains(&id) || at.own.contains(&id) {
            continue;
        }
        if matches!(x.geometry().shape, EdgeShape::Collapsed) {
            at.poles.insert(id);
            continue;
        }
        let mut first = None;
        let mut alone = false;
        for fin in x.fins() {
            pay(1)?;
            alone = *first.get_or_insert(fin.face) == fin.face;
            if !alone {
                break;
            }
        }
        if alone {
            let ball = balls && first.and_then(|f| body.face(f)).is_some_and(is_ball);
            if at.own.len() < if ball { Star::MOST_ON_BALL } else { 2 } {
                at.own.push(id);
            }
            at.cut = !ball && at.own.len() == 2;
        } else {
            at.rest.push(id);
            at.cut = at.rest.len() == most;
        }
        if at.cut {
            break;
        }
    }
    Ok(at)
}

/// Whether a ball's corner with the other edges `rest` and `own` is neither a plain corner nor a
/// mitre of three pieces.
fn is_fan(rest: &[EdgeId], own: &[EdgeId]) -> bool {
    !matches!((rest, own), ([_], []) | ([_, _], [] | [_]))
}

/// Whether `face` lies on a sphere.
fn is_ball(face: scx_brep::Face<'_>) -> bool {
    matches!(face.surface(), Surface::Sphere(_))
}

/// The corner of a shell's flat opening that a patch meets in one point ([`Work::point_corner`]).
struct PointCorner {
    /// The mitre there.
    end: ArcEnd,
    /// The faces of the step, the opening first.
    faces: [FaceId; 2],
    /// The patch's pole at the point, if it has one.
    pole: Option<EdgeId>,
}

impl Work<'_, '_> {
    /// The steps among the changed edges (module docs).
    pub(super) fn steps(&mut self, changed: &BTreeSet<EdgeId>) -> Result<Vec<Step>, LocalError> {
        let body = self.body;
        let mut out: Vec<Step> = Vec::new();
        self.opening_rails(changed)?;
        let runs = self.ball_fans(changed)?;
        for &e in changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let ends = edge.geometry().ends;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            if ends[0] == ends[1] {
                if matches!(
                    curve,
                    Curve::Circle(_) | Curve::Ellipse(_) | Curve::Nurbs(_)
                ) && let Some(step) = self.ring_step(e, curve, *interval)?
                {
                    out.push(step);
                }
                continue;
            }
            let Some(mut st) = self.straight(e)? else {
                // An arc between pieces of one cylinder (PF2019).
                if let Some(step) = self.rev_arc_step(e, runs)? {
                    out.push(step);
                }
                continue;
            };
            // A mitre end keeps the edge with the face the two steps share; a corner end
            // with the face of smaller id, as its partner does (module docs).
            let mut shared = false;
            for &v in &ends {
                if let Some(g) = self.mitre_shared(e, v, st.faces)? {
                    shared = true;
                    if g == st.faces[1] {
                        st = st.swapped();
                    }
                    break;
                }
            }
            // Beside a shell's flat opening the opening keeps the edge. What is found at an end is
            // the end's below.
            let mut asked: BTreeMap<VertexId, Option<PointCorner>> = BTreeMap::new();
            for &v in &ends {
                if shared {
                    break;
                }
                let corner = self.point_corner(e, v, st.faces)?;
                if let Some(c) = &corner {
                    shared = true;
                    if c.faces[0] == st.faces[1] {
                        st = st.swapped();
                    }
                }
                asked.insert(v, corner);
            }
            if !shared
                && self.at_corner(e, ends, st.faces)?
                && self.corner_order(st.faces) != st.faces
            {
                st = st.swapped();
            }
            let Some(wall) = st.wall() else {
                continue;
            };
            let mut found = Vec::with_capacity(2);
            for &v in &ends {
                let corner = match asked.remove(&v) {
                    Some(known) => known,
                    None => self.point_corner(e, v, st.faces)?,
                };
                let end = match corner {
                    Some(c) if c.faces[0] != st.faces[0] => None,
                    Some(c) => self.point_end(v, &c, st.planes, wall, st.at)?,
                    None => self.step_end(e, v, st.faces, st.planes, wall, st.at)?,
                };
                match end {
                    Some(end) => found.push(end),
                    None => break,
                }
            }
            // A straight edge's ends lie on two sides (on one plane, the edge would run in
            // it); an arc's may lie on one (its ends on one side plane, the pin's arced
            // block), and so may a straight edge's on one curved side (a half cylinder
            // beside both ends of a disk's split line, PF2018); a corner end has no side.
            let curved = match found.first() {
                Some(a) if !a.corner() => plane(self.surface_of(a.side)?).is_none(),
                _ => false,
            };
            if let Ok([a, b]) = <[End; 2]>::try_from(found)
                && (a.side != b.side || st.arc.is_some() || a.corner() || b.corner() || curved)
            {
                let rails = if let Some((c, interval)) = &st.arc {
                    let Some(r) = rails((c, *interval), st.planes, [a.low, b.low]) else {
                        continue;
                    };
                    Some(r)
                } else {
                    None
                };
                out.push(Step {
                    edge: e,
                    faces: st.faces,
                    kind: Kind::Open([a, b], rails),
                });
            }
        }
        // An end shared by two steps has more than one change: those stay as they are, but
        // for a mitre's two steps, each its partner's (module docs).
        loop {
            let before = out.len();
            let unpaired: BTreeSet<EdgeId> = out
                .iter()
                .filter(|s| !s.mitres_paired(&out, self.tol))
                .map(|s| s.edge)
                .collect();
            out.retain(|s| !unpaired.contains(&s.edge));
            let mut ends: BTreeMap<VertexId, (usize, bool)> = BTreeMap::new();
            for s in &out {
                for (v, mitre) in s.ends_mitred() {
                    let at = ends.entry(v).or_insert((0, true));
                    at.0 += 1;
                    at.1 &= mitre;
                }
            }
            out.retain(|s| {
                s.vertices().iter().all(|v| {
                    ends.get(v)
                        .is_none_or(|&(n, mitre)| n == 1 || n == 2 && mitre)
                })
            });
            if out.len() == before {
                return Ok(out);
            }
        }
    }

    /// The straight edge, or open arc, `e` a step may cross (module docs): two faces of one
    /// plane before, their new planes parallel and apart; an arc's circle in that plane and
    /// both faces planes before and after. `None` for any other edge.
    fn straight(&self, e: EdgeId) -> Result<Option<Straight>, LocalError> {
        // An edge with rails of its own is read by them ([`Self::opening_rails`]).
        if self.moves.slid.contains_key(&e) {
            return Ok(None);
        }
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let ends = edge.geometry().ends;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let arc = match curve {
            Curve::Line(_) => None,
            Curve::Circle(_) | Curve::Ellipse(_) | Curve::Nurbs(_) => {
                Some((curve.clone(), *interval))
            }
            _ => return Ok(None),
        };
        if ends[0] == ends[1] {
            return Ok(None);
        }
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [f0, f1] = fins[..] else {
            return Ok(None);
        };
        if f0 == f1 {
            return Ok(None);
        }
        let at = [curve.point(interval.min()), curve.point(interval.max())];
        // A wall the caller opens: each face read by the plane square to the wall through its rail, so
        // that the wall runs between two parallel planes, as a step's does.
        if let Some(wall) = self.walls.get(&e) {
            let (Some(p0), Some(p1), None) = (wall.rail(f0), wall.rail(f1), &arc) else {
                return Ok(None);
            };
            let Some(n) = wall.up.cross(at[1] - at[0]).normalized() else {
                return Ok(None);
            };
            return Ok(Some(Straight {
                faces: [f0, f1],
                at: at.map(|p| p + *n * (p0 - p).dot(*n)),
                planes: [(p0, wall.up), (p1, wall.up)],
                arc,
            }));
        }
        if !self.reads_round(f0, f1, Some(at)) {
            return Ok(None);
        }
        // An open net proved a cylinder is read as it, before and after: it stays.
        let seen = |f: FaceId, s: &Surface| match self.rounds.get(&f) {
            Some(r) => match &r.oval {
                Some(oval) => oval.tangent(&r.cylinder, at[0]),
                None => self.support(&Surface::Cylinder(r.cylinder), at),
            },
            None => self.support(s, at),
        };
        let old = |f: FaceId| body.face(f).and_then(|x| seen(f, x.surface()));
        let (Some(mut o0), Some(mut o1)) = (old(f0), old(f1)) else {
            return Ok(None);
        };
        let (Some(mut n0), Some(mut n1)) = (
            seen(f0, self.surface_of(f0)?),
            seen(f1, self.surface_of(f1)?),
        ) else {
            return Ok(None);
        };
        // A wall passed on an open round is proved tangent to it there: the round is read by the
        // wall's own plane through the edge, not by a tangent plane a hair turned from it, whose
        // agreement over the distance to the wall's frame would hang on where that frame is.
        if arc.is_none() {
            let beside = |own: (Point3, Vec3), wall: (Point3, Vec3)| {
                let way = if own.1.dot(wall.1) < 0.0 { -1.0 } else { 1.0 };
                (at[0], wall.1 * way)
            };
            if self.passes_over(f0, f1, at) {
                (o1, n1) = (beside(o1, o0), beside(n1, n0));
            } else if self.passes_over(f1, f0, at) {
                (o0, n0) = (beside(o0, o1), beside(n0, n1));
            }
        }
        // One plane before, two parallel planes apart after.
        if !self.one_plane(o0, o1, at) || !self.apart(n0, n1, at) {
            return Ok(None);
        }
        // An arc: both faces planes before and after (no round read by its tangent plane),
        // the circle or ellipse in the old plane, or a NURBS curve's control polygon there
        // (its hull holds it).
        if let Some((c, _)) = &arc {
            let flat = |s: Option<&Surface>| matches!(s, Some(Surface::Plane(_)));
            let in_plane = match conic_frame(c) {
                Some((frame, r)) => {
                    o0.1.normalized()
                        .is_some_and(|n| frame.z().cross(*n).length() * r <= self.tol)
                        && (frame.origin() - o0.0).dot(o0.1).abs() <= self.tol
                }
                None => hull_on(c, o0, n0.1, self.tol),
            };
            if !flat(body.face(f0).map(scx_brep::Face::surface))
                || !flat(body.face(f1).map(scx_brep::Face::surface))
                || !flat(Some(self.surface_of(f0)?))
                || !flat(Some(self.surface_of(f1)?))
                || !in_plane
            {
                return Ok(None);
            }
        }
        Ok(Some(Straight {
            faces: [f0, f1],
            at,
            planes: [n0, n1],
            arc,
        }))
    }

    /// The face a mitre end at `v` of the step across `e` (faces `faces`) shares with the
    /// other step there (module docs): `v` joins `e` and two edges, one a straight step edge
    /// from one of `faces` to a face that is not a plane, the other between that face and
    /// the other of `faces`. `None` where `v` is no mitre.
    fn mitre_shared(
        &mut self,
        e: EdgeId,
        v: VertexId,
        faces: [FaceId; 2],
    ) -> Result<Option<FaceId>, LocalError> {
        let Star { rest, own, .. } = self.at_vertex(e, v)?;
        self.mitre_among(e, faces, &rest, &own)
    }

    /// [`Self::mitre_shared`] at a vertex whose other edges are `others`, and the faces' own `own`.
    fn mitre_among(
        &self,
        e: EdgeId,
        faces: [FaceId; 2],
        others: &[EdgeId],
        own: &[EdgeId],
    ) -> Result<Option<FaceId>, LocalError> {
        let body = self.body;
        if own.len() > 1 {
            return Ok(None);
        }
        let &[x, y] = others else {
            return Ok(None);
        };
        let faces_of = |x: EdgeId| -> Option<[FaceId; 2]> {
            let fs: Vec<FaceId> = body.edge(x)?.fins().map(|f| f.face).collect();
            match fs[..] {
                [a, b] if a != b => Some([a, b]),
                _ => None,
            }
        };
        for (x, y) in [(x, y), (y, x)] {
            let (Some([a, b]), Some(fy)) = (faces_of(x), faces_of(y)) else {
                continue;
            };
            let (g, h) = match (faces.contains(&a), faces.contains(&b)) {
                (true, false) => (a, b),
                (false, true) => (b, a),
                _ => continue,
            };
            let k = if faces[0] == g { faces[1] } else { faces[0] };
            if !(fy.contains(&h) && fy.contains(&k))
                || plane(self.surface_of(h)?).is_some() && !self.runs_on(e, x, [h, k])?
            {
                continue;
            }
            if self.straight(x)?.is_some_and(|s| s.faces.contains(&g))
                || self.rev_arc(x)?.is_some_and(|c| c.faces.contains(&g))
            {
                return Ok(Some(g));
            }
        }
        Ok(None)
    }

    /// Whether the steps across `e` and `x` run on into each other at their shared end
    /// (module docs, a run-on mitre): their walls are one plane and their second faces
    /// `seconds` pieces of one plane (a fillet's contact line on a step split across it, the
    /// pin's #25638 `a_picked_blend_that_cannot_be_put_back_moves_as_a_face`, row `PF3527`).
    fn runs_on(&self, e: EdgeId, x: EdgeId, seconds: [FaceId; 2]) -> Result<bool, LocalError> {
        // (the second faces read first, before the two steps: parallel planes, the one's
        // origin on the other)
        let old = |f: FaceId| self.body.face(f).and_then(|x| plane(x.surface()));
        let (Some(h), Some(k)) = (old(seconds[0]), old(seconds[1])) else {
            return Ok(false);
        };
        if !self.one_plane(h, k, [h.0, h.0]) {
            return Ok(false);
        }
        let Some(a) = self.straight(e)? else {
            return Ok(false);
        };
        let Some(b) = self.straight(x)? else {
            return Ok(false);
        };
        let (Some(Wall::Plane(wa)), Some(Wall::Plane(wb))) = (a.wall(), b.wall()) else {
            return Ok(false);
        };
        Ok(a.arc.is_none() && b.arc.is_none() && self.one_plane(wa, wb, a.at))
    }

    /// The step across the closed circle `circle` over `interval` of edge `e` (module
    /// docs); `None` where the edge is not one.
    fn ring_step(
        &mut self,
        e: EdgeId,
        curve: &Curve,
        interval: Extent1d,
    ) -> Result<Option<Step>, LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let v = edge.geometry().ends[0];
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [f0, f1] = fins[..] else {
            return Ok(None);
        };
        if f0 == f1 {
            return Ok(None);
        }
        let old = |f: FaceId| body.face(f).map(|x| x.surface().clone());
        let (Some(o0), Some(o1)) = (old(f0), old(f1)) else {
            return Ok(None);
        };
        // A wall the caller opens, about the circle's axis through each face's point.
        if let (Some(wall), Curve::Circle(c)) = (self.walls.get(&e), curve) {
            let rail = |f| {
                wall.rail(f)
                    .and_then(|p| crate::s_joint::circle_through(c, p))
            };
            let (Some(a), Some(b)) = (rail(f0), rail(f1)) else {
                return Ok(None);
            };
            // (one resolution high is a wall: no reach is allowed for here)
            let made = if (a.radius().mm() - b.radius().mm()).abs() <= self.tol / 1e3 {
                let wall = RingWall::Band(*a.frame(), a.radius());
                Some(([Curve::Circle(a), Curve::Circle(b)], wall))
            } else {
                self.between([a, b])
            };
            return self.ring_of(e, [f0, f1], v, interval, made);
        }
        let (n0, n1) = (self.surface_of(f0)?, self.surface_of(f1)?);
        // An ellipse: two faces of one plane, planes after too (no round is read by its
        // tangent plane along an ellipse).
        let circle = match curve {
            Curve::Circle(c) => c,
            Curve::Ellipse(_) => {
                let made = match (plane(&o0), plane(&o1), plane(n0), plane(n1)) {
                    (Some(a), Some(b), Some(c), Some(d)) => {
                        self.ring_on_planes(curve, interval, [a, b], [c, d])
                    }
                    _ => None,
                };
                return self.ring_of(e, [f0, f1], v, interval, made);
            }
            // A NURBS curve: two faces of one plane, planes after too, as an ellipse.
            Curve::Nurbs(_) => {
                let made = match (plane(&o0), plane(&o1), plane(n0), plane(n1)) {
                    (Some(a), Some(b), Some(c), Some(d)) => {
                        self.ring_on_planes_ruled(curve, interval, [a, b], [c, d])
                    }
                    _ => None,
                };
                return self.ring_of(e, [f0, f1], v, interval, made);
            }
            _ => return Ok(None),
        };
        let mut beside = false;
        let made = match (&o0, &o1, n0, n1) {
            (
                Surface::Plane(_) | Surface::Torus(_),
                Surface::Plane(_) | Surface::Torus(_),
                Surface::Plane(_) | Surface::Torus(_),
                Surface::Plane(_) | Surface::Torus(_),
            ) if self.reads_round(f0, f1, None) => {
                let at = circle.point(interval.min());
                let pl = |old: &Surface, x: &Surface| ring_support(old, x, circle, at, self.tol);
                match (pl(&o0, &o0), pl(&o1, &o1), pl(&o0, n0), pl(&o1, n1)) {
                    (Some(a), Some(b), Some(c), Some(d)) => {
                        self.ring_on_planes(curve, interval, [a, b], [c, d])
                    }
                    _ => None,
                }
            }
            (
                Surface::Cylinder(a),
                Surface::Cylinder(b),
                Surface::Cylinder(c),
                Surface::Cylinder(d),
            ) => self.ring_on_cylinders(circle, [a, b], [c, d]),
            (Surface::Sphere(_), Surface::Sphere(_), Surface::Sphere(_), Surface::Sphere(_))
            | (Surface::Cone(_), Surface::Cone(_), Surface::Cone(_), Surface::Cone(_)) => {
                self.ring_on_revolved(circle, [&o0, &o1], [n0, n1])
            }
            _ => {
                beside = true;
                self.ring_beside_open(circle, [f0, f1], [(&o0, n0), (&o1, n1)])
            }
        };
        if beside && made.is_some() && !self.smooth_across(e)? {
            return Ok(None);
        }
        self.ring_of(e, [f0, f1], v, interval, made)
    }

    /// The ring step across the closed edge `e` (faces `faces`, its vertex `v`) with the
    /// rails and wall `made`, where the edge's other edges at the vertex allow it (module
    /// docs); `None` where `made` is `None` or they do not.
    fn ring_of(
        &mut self,
        e: EdgeId,
        [f0, f1]: [FaceId; 2],
        v: VertexId,
        interval: Extent1d,
        made: Option<([Curve; 2], RingWall)>,
    ) -> Result<Option<Step>, LocalError> {
        let body = self.body;
        let Some((rails, wall)) = made else {
            return Ok(None);
        };
        // The other edges at the vertex lie on one step face only: the second's go to the
        // new vertex. A pole the circle runs through may be both faces': it is parted.
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let (mut seconds, mut poles) = (Vec::new(), Vec::new());
        let mut met = BTreeSet::from([e]);
        for x in vx.edges() {
            self.pay(1)?;
            let id = x.id();
            if !met.insert(id) {
                continue;
            }
            self.pay(x.fins().len())?;
            let fs: BTreeSet<FaceId> = x.fins().map(|f| f.face).collect();
            if fs == BTreeSet::from([f1]) {
                seconds.push(id);
            } else if matches!(x.geometry().shape, EdgeShape::Collapsed)
                && fs == BTreeSet::from([f0, f1])
            {
                poles.push(id);
            } else if fs != BTreeSet::from([f0]) {
                return Ok(None);
            }
        }
        Ok(Some(Step {
            edge: e,
            faces: [f0, f1],
            kind: Kind::Ring(Ring {
                v,
                rails,
                interval,
                seconds,
                poles,
                wall,
            }),
        }))
    }

    /// A ring between faces of one plane (old planes `old`, new `new`) moved apart along
    /// it: the circle or ellipse `conic` carried along the normal onto each new plane, and
    /// the cylinder between them (a circle's, or the ellipse's procedural extrusion).
    fn ring_on_planes(
        &self,
        conic: &Curve,
        interval: Extent1d,
        old: [(Point3, Vec3); 2],
        new: [(Point3, Vec3); 2],
    ) -> Option<([Curve; 2], RingWall)> {
        // The conic's frame, and its reach from its centre (the larger semi-axis).
        let (frame, reach) = conic_frame(conic)?;
        let at = [
            conic.point(interval.min()),
            conic.point(interval.min() + core::f64::consts::PI),
        ];
        let square = |n: Vec3| {
            n.normalized()
                .is_some_and(|n| frame.z().cross(*n).length() * reach <= self.tol)
        };
        if !self.one_plane(old[0], old[1], at)
            || !self.apart(new[0], new[1], at)
            || !square(old[0].1)
            || !square(new[0].1)
        {
            return None;
        }
        let rails = [carried(conic, new[0].0)?, carried(conic, new[1].0)?];
        let wall = match (conic, &rails[0]) {
            (Curve::Circle(k), Curve::Circle(r0)) => RingWall::Band(*r0.frame(), k.radius()),
            _ => RingWall::Slid,
        };
        Some((rails, wall))
    }

    /// A ring of a closed NURBS curve `rail` between faces of one plane (old planes `old`, new
    /// `new`) moved apart along it: the curve carried along the plane's normal onto each new
    /// plane, and the wall between them the pin's ruled wall between the two rails
    /// (`create_step_wall`; [`RingWall::Ruled`]), exact. The curve lies on the old plane
    /// where its control polygon does, within the tolerance (its hull holds it); `None`
    /// otherwise, where the edge runs over less than the curve's whole domain, or where the
    /// planes are not as a ring's.
    fn ring_on_planes_ruled(
        &self,
        rail: &Curve,
        interval: Extent1d,
        old: [(Point3, Vec3); 2],
        new: [(Point3, Vec3); 2],
    ) -> Option<([Curve; 2], RingWall)> {
        let Curve::Nurbs(nurbs) = rail else {
            return None;
        };
        if nurbs.domain() != interval {
            return None;
        }
        let at = [rail.point(interval.min()), rail.point(interval.mid())];
        if !self.one_plane(old[0], old[1], at) || !self.apart(new[0], new[1], at) {
            return None;
        }
        if !hull_on(rail, old[0], new[0].1, self.tol) {
            return None;
        }
        let n = *old[0].1.normalized()?;
        let carried = |q: Point3| {
            let by = scx_num::math::Affine::translation(n * (q - at[0]).dot(n));
            rail.transformed(&by).ok().map(|(c, _)| c)
        };
        Some(([carried(new[0].0)?, carried(new[1].0)?], RingWall::Ruled))
    }

    /// A ring between faces of one cylinder (old cylinders `old`, new `new`) on a circle
    /// square to its axis, the new cylinders coaxial and apart: the circle at each new
    /// radius, and the plane annulus between them.
    fn ring_on_cylinders(
        &self,
        circle: &Circle,
        old: [&Cylinder; 2],
        new: [&Cylinder; 2],
    ) -> Option<([Curve; 2], RingWall)> {
        let frame = *circle.frame();
        let r = circle.radius().mm();
        // The circle's axis is each cylinder's: parallel, and its centre on it.
        let on_axis = |cyl: &Cylinder| {
            let (o, z) = (cyl.frame().origin(), *cyl.frame().z());
            let off = frame.origin() - o;
            let reach = r + cyl.radius().mm() + off.length();
            frame.z().cross(z).length() * reach <= self.tol && off.cross(z).length() <= self.tol
        };
        let near = |a: Length, b: Length| (a.mm() - b.mm()).abs() <= self.tol;
        if !old.iter().chain(&new).all(|c| on_axis(c))
            || !near(old[0].radius(), circle.radius())
            || !near(old[1].radius(), circle.radius())
            || near(new[0].radius(), new[1].radius())
        {
            return None;
        }
        let rail = |c: &Cylinder| {
            Circle::new(frame, c.radius(), circle.sense())
                .ok()
                .map(Curve::Circle)
        };
        Some(([rail(new[0])?, rail(new[1])?], RingWall::Annulus(frame)))
    }

    /// A ring between faces of one sphere or one cone (old surfaces `old`, new `new`, each new
    /// one concentric or coaxial and parallel to the old) on a circle about its axis (PF2020):
    /// the circle moved along the old surface's normal onto each new one, and the wall
    /// between the two coaxial rails: the cone through them, the plane annulus where they lie
    /// in one plane (a sphere's great circle), or the cylinder where they are of one radius.
    /// `None` where the old faces are not one surface, the circle is not about its axis, or
    /// the rails are one circle.
    fn ring_on_revolved(
        &self,
        circle: &Circle,
        old: [&Surface; 2],
        new: [&Surface; 2],
    ) -> Option<([Curve; 2], RingWall)> {
        let one = match (old[0], old[1]) {
            (Surface::Sphere(a), Surface::Sphere(b)) => self.one_sphere(a, b),
            (Surface::Cone(a), Surface::Cone(b)) => self.one_cone(a, b),
            _ => false,
        };
        if !one {
            return None;
        }
        let rails = [
            self.normal_rail(circle, old[0], new[0])?,
            self.normal_rail(circle, old[1], new[1])?,
        ];
        self.between(rails)
    }

    /// The wall of revolution between two circles about one axis; `None` where they are one.
    fn between(&self, rails: [Circle; 2]) -> Option<([Curve; 2], RingWall)> {
        let (fa, fb) = (*rails[0].frame(), *rails[1].frame());
        let dh = (fb.origin() - fa.origin()).dot(*fa.z());
        let dr = rails[1].radius().mm() - rails[0].radius().mm();
        let wall = if dh.abs() <= self.tol {
            if dr.abs() <= self.tol {
                return None;
            }
            RingWall::Annulus(fa)
        } else if dr.abs() <= self.tol {
            RingWall::Band(fa, rails[0].radius())
        } else {
            RingWall::Cone(fa, rails[0].radius(), scx_num::fmath::atan(dr / dh))
        };
        Some((rails.map(Curve::Circle), wall))
    }

    /// Whether the two faces of `e` run on into each other across it: the angle between their
    /// normals, each signed by its face's side of the edge, is proved at most half a degree
    /// ([`SMOOTH_ANGLE`], the pin's shell tangency) all along. Two faces that leave the edge on
    /// one side (a cusp) stand at pi there, tangent as their surfaces are: the pin's
    /// `is_tangent_sector` turns them down by their inward binormals.
    fn smooth_across(&mut self, e: EdgeId) -> Result<bool, LocalError> {
        self.within_angle(e, SMOOTH_ANGLE)
    }

    /// [`Self::smooth_across`], the angle proved at most `angle` all along.
    fn within_angle(&mut self, e: EdgeId, angle: f64) -> Result<bool, LocalError> {
        match tangent_all_along(self.body, e, angle, self.budget, self.stop) {
            Ok(t) => Ok(matches!(t, Tangency::Tangent { .. })),
            Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                Err(CurveError::Exhausted(Exhausted { limit }).into())
            }
            Err(other) => Err(LocalDefect::Tangency(other).into()),
        }
    }

    /// A ring between a shell's curved open face and a round or ball wall, on a circle about
    /// the wall's axis (row PF6248), for two faces that run on into each other there
    /// ([`Work::smooth_across`], the caller's to ask): the open face keeps the circle, the wall's
    /// moves along its normal onto its offset, and the wall between them is square to both.
    /// `sides` are each face's old and new surface. The pin bridges such an edge
    /// (`edgeuse_offset`'s `shell_tangent_gap`): a round is not continued past its own tangent
    /// line, and `reach::opening_crossing` decides only a plane's, cone's or cylinder's offset
    /// run straight on across the edge, so every torus and sphere is bridged. A cone or
    /// cylinder wall is left to the section of the new surfaces.
    fn ring_beside_open(
        &self,
        circle: &Circle,
        faces: [FaceId; 2],
        sides: [(&Surface, &Surface); 2],
    ) -> Option<([Curve; 2], RingWall)> {
        let [(oa, na), (ob, nb)] = sides;
        let [fa, fb] = faces;
        let opens = |(open, s): (FaceId, &Surface), (wall, round): (FaceId, &Surface)| {
            self.open.contains(&open)
                && !self.new.contains_key(&open)
                && !self.open.contains(&wall)
                && self.new.contains_key(&wall)
                && matches!(
                    s,
                    Surface::Sphere(_)
                        | Surface::Torus(_)
                        | Surface::Cylinder(_)
                        | Surface::Cone(_)
                )
                && matches!(round, Surface::Torus(_) | Surface::Sphere(_))
        };
        let rails = if opens((fa, oa), (fb, ob)) {
            [*circle, self.normal_rail(circle, ob, nb)?]
        } else if opens((fb, ob), (fa, oa)) {
            [self.normal_rail(circle, oa, na)?, *circle]
        } else {
            return None;
        };
        self.between(rails)
    }

    /// Whether the spheres `a` and `b` are one sphere: one centre, radius and sense.
    fn one_sphere(&self, a: &Sphere, b: &Sphere) -> bool {
        a.frame().origin().distance(b.frame().origin()) <= self.tol
            && (a.radius().mm() - b.radius().mm()).abs() <= self.tol
            && a.sense() == b.sense()
    }

    /// Whether the cone `b` is parallel to the cone `a` (an offset of it): one axis and one
    /// slope along it, its normals' side the same.
    fn parallel_cone(&self, a: &Cone, b: &Cone) -> bool {
        let za = *a.frame().z() * a.sense().sign();
        let zb = *b.frame().z() * b.sense().sign();
        let off = b.frame().origin() - a.frame().origin();
        let reach = a.radius().mm() + b.radius().mm() + off.length();
        za.cross(zb).length() * reach <= self.tol
            && off.cross(za).length() <= self.tol
            && (a.slope() * za.dot(zb) - b.slope()).abs() * reach <= self.tol
            && a.sense() == b.sense()
    }

    /// Whether the cones `a` and `b` are one cone: one axis and apex, and one slope and
    /// side of normal along it.
    fn one_cone(&self, a: &Cone, b: &Cone) -> bool {
        // Each cone's own axis `Z` (its frame's z in its sense, D14), along which its radius
        // grows by its slope; the same cone run the other way has the slope negated.
        let za = *a.frame().z() * a.sense().sign();
        let zb = *b.frame().z() * b.sense().sign();
        let reach =
            a.radius().mm() + b.radius().mm() + a.frame().origin().distance(b.frame().origin());
        za.cross(zb).length() * reach <= self.tol
            && a.pole().point.distance(b.pole().point) <= self.tol
            && (a.slope() * za.dot(zb) - b.slope()).abs() * reach <= self.tol
            && a.sense() == b.sense()
    }

    /// The circle `circle` on the sphere, cone or torus `old` moved along its normal onto `new`, the
    /// same surface kind about the same axis (an offset): the sphere's circle scaled about the
    /// centre, the cone's carried along the normal lines through it (they lie in the circle's
    /// meridian planes), closed form. `None` where the circle is not about the surface's
    /// axis, or the new circle would have no radius.
    fn normal_rail(&self, circle: &Circle, old: &Surface, new: &Surface) -> Option<Circle> {
        let frame = *circle.frame();
        let r = circle.radius().mm();
        let (centre, radius) = match (old, new) {
            (Surface::Sphere(a), Surface::Sphere(b)) => {
                let o = a.frame().origin();
                let off = frame.origin() - o;
                if off.cross(*frame.z()).length() > self.tol
                    || b.frame().origin().distance(o) > self.tol
                {
                    return None;
                }
                let s = b.radius().mm() / a.radius().mm();
                (o + off * s, r * s)
            }
            (Surface::Cone(a), Surface::Cone(b)) => {
                let o = a.frame().origin();
                // The cone's own axis `Z` (its frame's z in its sense, D14).
                let za = *a.frame().z() * a.sense().sign();
                let off = frame.origin() - o;
                let reach = r + off.length();
                if frame.z().cross(za).length() * reach > self.tol
                    || off.cross(za).length() > self.tol
                {
                    return None;
                }
                // The old unit normal in the circle's meridian plane, along the radial
                // direction and `Z`: `s (D - k Z) sign(rho)` up to length (`Cone::normal`'s
                // `s D - k z`, in the cone's own axes).
                let rho = a.radius().mm() + a.slope() * off.dot(za);
                let side = a.sense().sign() * rho.signum() / scx_num::fmath::hypot(1.0, a.slope());
                let (nd, nz) = (side, -a.slope() * side);
                // Moved by `d` along it onto the new cone, radius `r_b + k_b v` at height
                // `v` along the new cone's own axis.
                let zb = *b.frame().z() * b.sense().sign();
                let vb = (frame.origin() - b.frame().origin()).dot(zb);
                let den = nd - b.slope() * nz * za.dot(zb);
                if den.abs() <= f64::EPSILON {
                    return None;
                }
                let d = (b.radius().mm() + b.slope() * vb - r) / den;
                (frame.origin() + za * (nz * d), r + nd * d)
            }
            // The circle about the torus's axis: each point moves along the line from its
            // tube's centre, which an offset keeps.
            (Surface::Torus(a), Surface::Torus(b)) => {
                let (o, z) = (a.frame().origin(), *a.frame().z());
                let off = frame.origin() - o;
                let reach = r + a.major().mm() + off.length();
                if frame.z().cross(z).length() * reach > self.tol
                    || off.cross(z).length() > self.tol
                    || b.frame().z().cross(z).length() * reach > self.tol
                    || b.frame().origin().distance(o) > self.tol
                    || (b.major().mm() - a.major().mm()).abs() > self.tol
                {
                    return None;
                }
                let s = b.minor().mm() / a.minor().mm();
                (o + off * s, a.major().mm() + (r - a.major().mm()) * s)
            }
            _ => return None,
        };
        if radius <= self.tol {
            return None;
        }
        let at = Frame::new(centre, *frame.z(), *frame.x())?;
        Circle::new(at, Length::from_mm(radius), circle.sense()).ok()
    }

    /// The plane a straight step reads for surface `s` along the old edge `at`: a plane's
    /// own, or a cylinder's tangent plane along its ruling at the edge's angle about the axis
    /// (a round tangent to a plane, PF70), its normal outward as the cylinder's. A cylinder
    /// offset keeps its rulings' normals, so its new tangent plane there is the old one moved
    /// along the normal, and the wall's corners on it are where the corners' lines (in the
    /// wall's plane, along the normal) meet the moved ruling: exact. `None` for another
    /// surface, or a cylinder whose axis does not run along the edge.
    fn support(&self, s: &Surface, at: [Point3; 2]) -> Option<(Point3, Vec3)> {
        match s {
            Surface::Cylinder(c) => {
                let (o, z) = (c.frame().origin(), *c.frame().z());
                if z.cross(at[1] - at[0]).length() > self.tol {
                    return None;
                }
                let foot = o + z * (at[0] - o).dot(z);
                let radial = *(at[0] - foot).normalized()?;
                Some((foot + radial * c.radius().mm(), radial * c.sense().sign()))
            }
            // A cone's tangent plane along its ruling at the edge's angle about the axis: its
            // normal is the same all along the ruling, and an offset cone's ruling there has
            // it too, so the moved plane is parallel (PF2018's cone, as a cylinder's).
            Surface::Cone(c) => {
                let (o, z) = (c.frame().origin(), *c.frame().z());
                let zc = z * c.sense().sign();
                let out = |p: Point3| p - (o + zc * (p - o).dot(zc));
                // The apex has no angle about the axis: a ruling that starts there is read at its
                // other end.
                let first = out(at[0]);
                let off = if first.length() > self.tol {
                    first
                } else {
                    out(at[1])
                };
                let radial = *off.normalized()?;
                let ruling = *(radial * c.slope() + zc).normalized()?;
                if ruling.cross(at[1] - at[0]).length() > self.tol {
                    return None;
                }
                let n = *(radial * c.sense().sign() - z * c.slope()).normalized()?;
                Some((o + radial * c.radius().mm(), n))
            }
            _ => plane(s),
        }
    }

    /// Whether a step between `a` and `b` may read a cylinder (or a torus, along a ring) by its
    /// tangent plane ([`Self::support`], [`ring_support`]): only for a round whose radius the
    /// change makes smaller beside a plane that stays (a round under a shell's open face, as
    /// the pin bridges it), or any moved round beside a shell's flat open face (PF1285). The
    /// smaller circle about the same axis stays clear of the plane it touched; a larger one
    /// crosses it, and so does a plane moved in beside a cylinder that stays (a slot open at
    /// its round end), so their edge is a section, not a step. Two planes always may.
    fn reads_round(&self, a: FaceId, b: FaceId, at: Option<[Point3; 2]>) -> bool {
        let round = |f: FaceId| match self.body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => Some(c.radius().mm()),
            Some(Surface::Torus(c)) => Some(c.minor().mm()),
            // a shell's open net proved a cylinder (row PF7518) or an elliptic one (row PF7671)
            _ => self.rounds.get(&f).map(|r| r.cylinder.radius().mm()),
        };
        let shrinks = |f: FaceId, r: f64| match self.new.get(&f) {
            Some(Surface::Cylinder(c)) => c.radius().mm() < r - self.tol,
            Some(Surface::Torus(c)) => c.minor().mm() < r - self.tol,
            _ => false,
        };
        // A shell's flat open face: the pin bridges every wall tangent to it, a round that
        // grows as well (`edgeuse_offset`'s `shell_tangent_gap`; `reach::opening_crossing`
        // finds no wall's offset run straight on across a flat open face, PF1285).
        let opening = |f: FaceId| {
            self.open.contains(&f)
                && self
                    .body
                    .face(f)
                    .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        };
        let moved = |f: FaceId| self.new.contains_key(&f);
        // A plane moved clear of a cylinder round that stays, parallel to where it was: the
        // pin's local operation steps it (`transform_face`, PF1430; `motion::beside_round`).
        let clear = |plane: FaceId, cyl: FaceId| {
            let round = self.rounds.get(&cyl);
            if round.is_some_and(|r| r.oval.is_some()) {
                return false;
            }
            let read = round.map(|r| Surface::Cylinder(r.cylinder));
            let (Some(at), Some(old), Some(new), Some(round)) = (
                at,
                self.body.face(plane).map(scx_brep::Face::surface),
                self.new.get(&plane),
                read.as_ref()
                    .or_else(|| self.body.face(cyl).map(scx_brep::Face::surface)),
            ) else {
                return false;
            };
            crate::motion::beside_round(old, new, round, at, self.tol)
                == Some(crate::motion::Beside::Step)
        };
        // Two pieces of one cone split along a ruling, read by their tangent planes there as
        // a cylinder's are: the new surfaces cones parallel to the old about its axis. A cone
        // beside a plane is no step.
        let cone = |f: FaceId| match self.body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Cone(c)) => Some(c),
            _ => None,
        };
        if cone(a).is_some() || cone(b).is_some() {
            let new = |f: FaceId| match self.new.get(&f) {
                Some(Surface::Cone(c)) => Some(c),
                Some(_) => None,
                None => cone(f),
            };
            return match (cone(a), cone(b), new(a), new(b)) {
                (Some(oa), Some(ob), Some(na), Some(nb)) => {
                    self.one_cone(oa, ob)
                        && self.parallel_cone(oa, na)
                        && self.parallel_cone(oa, nb)
                }
                _ => false,
            };
        }
        match (round(a), round(b)) {
            (None, None) => true,
            (Some(r), None) => {
                (shrinks(a, r) || moved(a) && opening(b)) && !moved(b)
                    || !moved(a) && (clear(b, a) || at.is_some_and(|at| self.passes_over(b, a, at)))
            }
            (None, Some(r)) => {
                (shrinks(b, r) || moved(b) && opening(a)) && !moved(a)
                    || !moved(b) && (clear(a, b) || at.is_some_and(|at| self.passes_over(a, b, at)))
            }
            // Two pieces of one cylinder split along a ruling, read by their tangent planes
            // there: each new surface a cylinder about the old axis (an offset keeps it), so
            // the planes stay parallel along the ruling and the wall between the two rulings
            // is the radial plane strip, exact (the pin's ruled wall between them, PF2018).
            (Some(_), Some(_)) => {
                let old = |f: FaceId| match self.body.face(f).map(scx_brep::Face::surface) {
                    Some(Surface::Cylinder(c)) => Some(c),
                    _ => None,
                };
                let new = |f: FaceId| match self.new.get(&f) {
                    Some(Surface::Cylinder(c)) => Some(c),
                    Some(_) => None,
                    None => old(f),
                };
                match (old(a), old(b), new(a), new(b)) {
                    (Some(oa), Some(ob), Some(na), Some(nb)) => {
                        self.one_cylinder(oa, ob) && self.coaxial(oa, na) && self.coaxial(oa, nb)
                    }
                    _ => false,
                }
            }
        }
    }

    /// The shell's open rounds that go all the way across at one of `steps`: a wall beside the
    /// round ends square where it begins, passed there by the wall across
    /// ([`Work::passes_over`]).
    pub(super) fn opened_across(&self, steps: &[Step]) -> BTreeSet<FaceId> {
        steps
            .iter()
            .filter(|s| matches!(s.kind, Kind::Open(..)))
            .filter_map(|s| {
                let edge = self.body.edge(s.edge)?;
                let EdgeShape::Curve {
                    curve: curve @ Curve::Line(_),
                    interval,
                } = edge.shape()
                else {
                    return None;
                };
                let at = [curve.point(interval.min()), curve.point(interval.max())];
                let [a, b] = s.faces;
                [(a, b), (b, a)]
                    .into_iter()
                    .find(|&(wall, open)| self.passes_over(wall, open, at))
                    .map(|(_, open)| self.round_pieces(open))
            })
            .flatten()
            .collect()
    }

    /// Whether the cylinders `a` and `b` share their axis (parallel over their reach, and
    /// `b`'s origin on `a`'s axis).
    pub(super) fn coaxial(&self, a: &Cylinder, b: &Cylinder) -> bool {
        let (o, z) = (a.frame().origin(), *a.frame().z());
        let off = b.frame().origin() - o;
        let reach = a.radius().mm() + b.radius().mm() + off.length();
        z.cross(*b.frame().z()).length() * reach <= self.tol && off.cross(z).length() <= self.tol
    }

    /// Whether the cylinders `a` and `b` are one cylinder: coaxial, of one radius and sense.
    pub(super) fn one_cylinder(&self, a: &Cylinder, b: &Cylinder) -> bool {
        self.coaxial(a, b)
            && (a.radius().mm() - b.radius().mm()).abs() <= self.tol
            && a.sense() == b.sense()
    }

    /// Whether the planes `a` and `b` are one plane over the edge `at`.
    pub(super) fn one_plane(&self, a: (Point3, Vec3), b: (Point3, Vec3), at: [Point3; 2]) -> bool {
        self.planes_line(a, b, at).is_none()
            && at.iter().all(|p| {
                (*p - a.0).dot(a.1).abs() <= self.tol && (*p - b.0).dot(b.1).abs() <= self.tol
            })
    }

    /// Whether the planes `a` and `b` are parallel over the edge `at` and more than the
    /// tolerance apart.
    fn apart(&self, a: (Point3, Vec3), b: (Point3, Vec3), at: [Point3; 2]) -> bool {
        self.planes_line(a, b, at).is_none() && (b.0 - a.0).dot(a.1).abs() > self.tol
    }

    /// The end `v` of step edge `e` (faces `faces`, new planes `planes`, the wall plane
    /// `wall`); `None` where the end is not one this step closes.
    fn step_end(
        &mut self,
        e: EdgeId,
        v: VertexId,
        faces: [FaceId; 2],
        planes: [(Point3, Vec3); 2],
        wall: Wall,
        at: [Point3; 2],
    ) -> Result<Option<End>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        // A face's own edge here (a cylinder's seam) is passed over at a mitre only: it
        // stays with the vertex on the shared face, else it goes to the new vertex.
        let Star {
            rest: others,
            own: seams,
            poles,
            ..
        } = self.at_vertex(e, v)?;
        let own = match seams[..] {
            [] => None,
            [o] if self.mitre_among(e, faces, &others, &seams)? == Some(faces[0]) => Some(o),
            _ => return Ok(None),
        };
        if own.is_none()
            && let [x, y, z] = others[..]
        {
            return self.four_edge_end(v, [x, y, z], faces, planes, wall, at);
        }
        if let [x] = others[..] {
            return self.corner_end(v, x, poles, faces, planes, wall, at);
        }
        let [x, y] = others[..] else {
            return Ok(None);
        };
        let faces_of = |x: EdgeId| -> Vec<FaceId> {
            body.edge(x)
                .map_or_else(Vec::new, |ed| ed.fins().map(|f| f.face).collect())
        };
        let (fx, fy) = (faces_of(x), faces_of(y));
        let [g0, g1] = faces;
        let [p0, p1] = planes;
        let (first, second, fa, fb) = if fx.contains(&g0) && fy.contains(&g1) {
            (x, y, fx, fy)
        } else if fy.contains(&g0) && fx.contains(&g1) {
            (y, x, fy, fx)
        } else {
            return Ok(None);
        };
        let side_of = |fs: &[FaceId], own: FaceId| -> Option<FaceId> {
            match fs {
                [a, b] if *a == own && *b != own => Some(*b),
                [a, b] if *b == own && *a != own => Some(*a),
                _ => None,
            }
        };
        let (Some(s), Some(s2)) = (side_of(&fa, g0), side_of(&fb, g1)) else {
            return Ok(None);
        };
        if s != s2 || faces.contains(&s) {
            return Ok(None);
        }
        // A mitre: the side is the other step's wall, whose edge is the first face's here.
        // Two plane walls only.
        if self.mitre_among(e, faces, &others, &seams)? == Some(g0) {
            let Wall::Plane(wall) = wall else {
                return Ok(None);
            };
            let Some(across) = self.across(first)? else {
                return Ok(None);
            };
            // The own edge goes to the new vertex unless it is the shared face's.
            let lowered = match own {
                Some(o) => {
                    let fs: BTreeSet<FaceId> = body
                        .edge(o)
                        .into_iter()
                        .flat_map(|x| x.fins().map(|f| f.face))
                        .collect();
                    match fs.first() {
                        Some(&f) if f == g0 => None,
                        Some(&f) if f == g1 || f == s => Some(o),
                        _ => return Ok(None),
                    }
                }
                None => None,
            };
            // Walls in one plane (a run-on mitre, [`Self::runs_on`]) meet along the normal
            // line through the old vertex: each wall is ruled along the normal there.
            let axis = self.at_apex(v, faces)?;
            let poles = match axis {
                Some(_) => poles.into_iter().collect(),
                None => Vec::new(),
            };
            let line = match &across {
                _ if axis.is_some() => axis,
                Across::Plane(_, w) if self.one_plane(*w, wall, at) => {
                    p0.1.normalized().map(|n| (vx.point(), *n))
                }
                _ => self.up_line(&across, Wall::Plane(wall), at, vx.point()),
            };
            let Some(line) = line else {
                return Ok(None);
            };
            let (Some(high), Some(low)) = (meet(line, p0, self.tol), meet(line, p1, self.tol))
            else {
                return Ok(None);
            };
            return Ok(Some(End {
                v,
                side: s,
                second,
                between: [first, second],
                lowered: lowered.into_iter().collect(),
                poles,
                kept: vec![g0],
                mitre: Some(first),
                high,
                low,
                up: None,
            }));
        }
        if own.is_some() {
            return Ok(None);
        }
        // The side's line with the wall, met with each face's new plane.
        let (high, low, up) =
            match self.side_line(self.surface_of(s)?, wall, planes, at, vx.point()) {
                Some(line) => {
                    let (Some(high), Some(low)) =
                        (meet(line, p0, self.tol), meet(line, p1, self.tol))
                    else {
                        return Ok(None);
                    };
                    (high, low, None)
                }
                None => match self.side_arc(s, wall, planes, at, vx.point())? {
                    Some((up, [high, low])) => (high, low, Some(Box::new(up))),
                    None => return Ok(None),
                },
            };
        Ok(Some(End {
            v,
            side: s,
            second,
            between: [first, second],
            lowered: Vec::new(),
            poles: Vec::new(),
            kept: Vec::new(),
            mitre: None,
            high,
            low,
            up,
        }))
    }

    /// Whether an end of the edge `e` (ends `ends`, faces `faces`) is a corner (module docs):
    /// its vertex joins `e` and only one other edge, between the same two faces.
    fn at_corner(
        &mut self,
        e: EdgeId,
        ends: [VertexId; 2],
        faces: [FaceId; 2],
    ) -> Result<bool, LocalError> {
        let body = self.body;
        for v in ends {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let (mut other, mut more) = (None, false);
            for x in vx.edges() {
                self.pay(1)?;
                // (an apex's collapsed edges are no step's)
                if x.id() != e && !matches!(x.geometry().shape, EdgeShape::Collapsed) {
                    more = other.replace(x).is_some();
                    if more {
                        break;
                    }
                }
            }
            if let Some(edge) = other
                && !more
            {
                let fs: BTreeSet<FaceId> = edge.fins().map(|f| f.face).collect();
                if fs == BTreeSet::from(faces) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The edges at `v` other than `e` ([`star`]), paid as they are read. Four between two faces, or
    /// two of the faces' own, are no end of a step.
    fn at_vertex(&mut self, e: EdgeId, v: VertexId) -> Result<Star, LocalError> {
        star(self.body, e, v, false, |n| self.pay(n))
    }

    /// The line up a step's end at the apex `v` of the cone whose pieces `faces` are: the cone's
    /// axis, which every wall through a ruling runs along and the new apexes stand on. `None` where
    /// `v` is no apex of theirs.
    fn at_apex(
        &self,
        v: VertexId,
        faces: [FaceId; 2],
    ) -> Result<Option<(Point3, Vec3)>, LocalError> {
        let at = (self.body.vertex(v)).ok_or_else(|| absent(v.into()))?;
        let apex = |f: FaceId| match self.body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Cone(c)) if c.pole().point.distance(at.point()) <= self.tol => {
                Some((c.pole().point, *c.frame().z()))
            }
            _ => None,
        };
        Ok(apex(faces[0]).filter(|_| apex(faces[1]).is_some()))
    }

    /// The step across `x` another step's end may meet (module docs): a straight step with a
    /// plane wall, or an arc between pieces of one cylinder or cone. `None` for any other
    /// edge.
    fn across(&self, x: EdgeId) -> Result<Option<Across>, LocalError> {
        if let Some(st) = self.straight(x)? {
            return Ok(match st.wall() {
                Some(Wall::Plane(w)) if st.arc.is_none() => Some(Across::Plane(st.faces, w)),
                _ => None,
            });
        }
        Ok(self.rev_arc(x)?.map(|a| Across::Arc(Box::new(a))))
    }

    /// The line up a step's end at the old vertex `old` where it meets the step `across`: a
    /// plane wall's line with this step's plane wall `wall`, or an arc's normal line there
    /// (its rails' points at the vertex's angle; it lies in every wall through the end).
    fn up_line(
        &self,
        across: &Across,
        wall: Wall,
        at: [Point3; 2],
        old: Point3,
    ) -> Option<(Point3, Vec3)> {
        match (across, wall) {
            (Across::Plane(_, wx), Wall::Plane(w)) => self.planes_line(*wx, w, at),
            (Across::Arc(a), _) => {
                let [p, q] = a.corners(old)?;
                Some((p, q - p))
            }
            _ => None,
        }
    }

    /// The order a corner's two steps keep their faces in (module docs): the face that moves
    /// first where only one of them does, else the face of smaller id.
    fn corner_order(&self, [a, b]: [FaceId; 2]) -> [FaceId; 2] {
        match (self.new.contains_key(&a), self.new.contains_key(&b)) {
            (true, false) => [a, b],
            (false, true) => [b, a],
            _ if b < a => [b, a],
            _ => [a, b],
        }
    }

    /// The open arc `e` about the axis between two pieces of one cylinder or one cone
    /// (PF2019, module docs), whose faces' new surfaces are parallel to the old about the same
    /// axis and apart there: its rails, the arc moved along the normal onto each new surface.
    /// A NURBS edge between two pieces of one cylinder whose new surfaces are coaxial
    /// cylinders steps the same way (PF3028, [`Self::radial_nurbs`]).
    /// `None` for any other edge.
    fn rev_arc(&self, e: EdgeId) -> Result<Option<RevArc>, LocalError> {
        if let Some(rail) = self.moves.slid.get(&e) {
            return Ok(Some(rail.clone()));
        }
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let ends = edge.geometry().ends;
        let (circle, interval) = match &edge.geometry().shape {
            EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            } => (circle, interval),
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            } if ends[0] != ends[1] => return Ok(self.radial_nurbs(e, n, *interval)),
            _ => return Ok(None),
        };
        if ends[0] == ends[1] {
            return Ok(None);
        }
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [f0, f1] = fins[..] else {
            return Ok(None);
        };
        if f0 == f1 {
            return Ok(None);
        }
        let old = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let (Some(o0), Some(o1)) = (old(f0), old(f1)) else {
            return Ok(None);
        };
        let (n0, n1) = (self.surface_of(f0)?, self.surface_of(f1)?);
        let frame = *circle.frame();
        let rails = match (o0, o1, n0, n1) {
            (
                Surface::Cylinder(a),
                Surface::Cylinder(b),
                Surface::Cylinder(c),
                Surface::Cylinder(d),
            ) => {
                let (o, z) = (a.frame().origin(), *a.frame().z());
                let off = frame.origin() - o;
                let reach = circle.radius().mm() + off.length();
                if !self.one_cylinder(a, b)
                    || !self.coaxial(a, c)
                    || !self.coaxial(a, d)
                    || frame.z().cross(z).length() * reach > self.tol
                    || off.cross(z).length() > self.tol
                    || (circle.radius().mm() - a.radius().mm()).abs() > self.tol
                {
                    return Ok(None);
                }
                let rail = |r: Length| Circle::new(frame, r, circle.sense()).ok();
                [rail(c.radius()), rail(d.radius())]
            }
            (Surface::Sphere(a), Surface::Sphere(b), Surface::Sphere(_), Surface::Sphere(_))
                if self.one_sphere(a, b) =>
            {
                [
                    self.normal_rail(circle, o0, n0),
                    self.normal_rail(circle, o1, n1),
                ]
            }
            (Surface::Cone(a), Surface::Cone(b), Surface::Cone(c), Surface::Cone(d)) => {
                if !self.one_cone(a, b) || !self.parallel_cone(a, c) || !self.parallel_cone(a, d) {
                    return Ok(None);
                }
                [
                    self.normal_rail(circle, o0, n0),
                    self.normal_rail(circle, o1, n1),
                ]
            }
            // A shell's open ball at a corner of rounds, and a round beside it moved: the arc
            // stays on the ball and goes to the round's new radius about its axis.
            (
                Surface::Sphere(a),
                Surface::Cylinder(b),
                Surface::Sphere(_),
                Surface::Cylinder(d),
            ) if self.open_ball_beside([f0, f1], a, [b, d], circle) => [
                Some(*circle),
                Circle::new(frame, d.radius(), circle.sense()).ok(),
            ],
            (
                Surface::Cylinder(b),
                Surface::Sphere(a),
                Surface::Cylinder(d),
                Surface::Sphere(_),
            ) if self.open_ball_beside([f1, f0], a, [b, d], circle) => [
                Circle::new(frame, d.radius(), circle.sense()).ok(),
                Some(*circle),
            ],
            _ => return Ok(None),
        };
        let [Some(r0), Some(r1)] = rails else {
            return Ok(None);
        };
        let apart = r0.frame().origin().distance(r1.frame().origin())
            + (r0.radius().mm() - r1.radius().mm()).abs();
        if apart <= self.tol {
            return Ok(None);
        }
        Ok(Some(RevArc {
            faces: [f0, f1],
            interval: *interval,
            rails: [Lift::Circle(r0), Lift::Circle(r1)],
        }))
    }

    /// The rails ([`Self::opening_rail`]) of the edges among `changed` that have them, into
    /// [`Moves::slid`](super::moved_corner::Moves), each opening read for its plane once. An edge the
    /// straight step reads is left to it, unless every edge of its loop has rails: the opening then
    /// goes whole, its loop as it was to the bit, and a shell can be written without cutting it.
    fn opening_rails(&mut self, changed: &BTreeSet<EdgeId>) -> Result<(), LocalError> {
        // A shell alone has open faces, and its asks say how far each wall moves.
        if self.open.is_empty() || self.moves.along.is_empty() {
            return Ok(());
        }
        let body = self.body;
        let mut flats: BTreeMap<FaceId, Option<Flat>> = BTreeMap::new();
        let mut straight: BTreeSet<EdgeId> = BTreeSet::new();
        let mut found: BTreeMap<EdgeId, RevArc> = BTreeMap::new();
        for &e in changed {
            self.pay(1)?;
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let ends = edge.geometry().ends;
            let opens = |f: FaceId| self.open.contains(&f) && !self.new.contains_key(&f);
            let mut fins = edge.fins().map(|f| f.face);
            let faces = match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) if opens(a) != opens(b) => [a, b],
                _ => continue,
            };
            if ends[0] == ends[1] {
                continue;
            }
            if self.straight(e)?.is_some() {
                straight.insert(e);
            }
            let [a, b] = faces;
            let (open, wall) = if opens(a) { (a, b) } else { (b, a) };
            let flat = if let Some(&read) = flats.get(&open) {
                read
            } else {
                let face = body.face(open).ok_or_else(|| absent(open.into()))?;
                let read = match self.flat_opening(open)? {
                    Some((at, normal)) => {
                        (self.tilt(face, normal)?).map(|tilt| Flat { at, normal, tilt })
                    }
                    None => None,
                };
                flats.insert(open, read);
                read
            };
            if let Some(flat) = flat
                && let Some(rail) = self.opening_rail(e, wall, flat)?
            {
                let [kept, moved] = rail;
                let rails = if open == a {
                    [kept, moved]
                } else {
                    [moved, kept]
                };
                let interval = match &edge.geometry().shape {
                    EdgeShape::Curve { interval, .. } => *interval,
                    EdgeShape::Collapsed => continue,
                };
                let rail = RevArc {
                    faces,
                    interval,
                    rails,
                };
                found.insert(e, rail);
            }
        }
        // The straight edges of the loops that have rails all round.
        let mut whole: BTreeSet<EdgeId> = BTreeSet::new();
        for &open in flats.keys() {
            let face = body.face(open).ok_or_else(|| absent(open.into()))?;
            for l in face.loops() {
                self.pay(l.uses().len())?;
                if l.uses().all(|u| found.contains_key(&u.edge().id())) {
                    whole.extend(l.uses().map(|u| u.edge().id()));
                }
            }
        }
        found.retain(|e, _| whole.contains(e) || !straight.contains(e));
        self.moves.slid = found;
        Ok(())
    }

    /// How far the normals of the flat `face` turn from its plane's `normal`, proved over its trim's
    /// box: nothing for a plane. `None` where that is not told.
    fn tilt(&mut self, face: scx_brep::Face<'_>, normal: Vec3) -> Result<Option<f64>, LocalError> {
        if matches!(face.surface(), Surface::Plane(_)) {
            return Ok(Some(0.0));
        }
        let paid = |n: u64| self.pay(usize::try_from(n).unwrap_or(usize::MAX));
        let Some(uv) = face.uv_box_by(paid)? else {
            return Ok(None);
        };
        let range =
            face.surface()
                .normal_angle_over(uv, normal, &mut |_| false, self.budget, self.stop)?;
        Ok(range.map(|[lo, hi]| hi.min(core::f64::consts::PI - lo)))
    }

    /// The rails of the open edge `e` between an opening of a shell, which lies on the plane `flat`
    /// (its normal away from the material) and stays, and the face `wall` beside it, which runs
    /// smoothly into it all along and moves in (module docs): the edge itself on the opening, and
    /// the edge slid along the plane's normal by the face's move. Every point of the edge moves
    /// along that one normal, so the slid edge lies on the moved face whatever surface that is; the
    /// write proves it there. `None` where it is no such edge.
    fn opening_rail(
        &mut self,
        e: EdgeId,
        wall: FaceId,
        flat: Flat,
    ) -> Result<Option<[Lift; 2]>, LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let (Some(&by), Some(on)) = (
            self.moves.along.get(&wall),
            edge.uses().find(|u| u.face().id() == wall),
        ) else {
            return Ok(None);
        };
        let (
            Some(z),
            UseGeom::Pcurve {
                curve: pc,
                interval: over,
            },
        ) = (flat.normal.normalized(), on.geom())
        else {
            return Ok(None);
        };
        let uv = pc.point(over.min());
        let Some(out) = on.face().surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let off = |q: Point3| (q - flat.at).dot(*z).abs();
        let in_plane = match curve {
            Curve::Line(_) => {
                off(curve.point(interval.min())).max(off(curve.point(interval.max()))) <= self.tol
            }
            Curve::Nurbs(n) => {
                self.pay(n.points().len())?;
                hull_on(curve, (flat.at, flat.normal), flat.normal, self.tol)
            }
            _ => conic_frame(curve).is_some_and(|(frame, r)| {
                // the centre's error and the tilt's reach add at one end of the conic
                off(frame.origin()) + frame.z().cross(*z).length() * r <= self.tol
            }),
        };
        // A wall that turns away from the opening is not smooth there: seen at one point, for nothing.
        if out.cross(*z).length() > SMOOTH_ANGLE {
            return Ok(None);
        }
        // `z` points away from the material: a wall that grows past the opening leaves no gap to it,
        // and ends on the opening's own plane (D195).
        let along = by * out.dot(*z).signum();
        if along >= -self.tol || !in_plane || !self.smooth_across(e)? {
            return Ok(None);
        }
        let slide = scx_num::math::Affine::translation(*z * along);
        let Ok((slid, _)) = curve.transformed(&slide) else {
            return Ok(None);
        };
        // Half a degree off smooth (a foot cut just above where it ends) the slid rail leaves the moved
        // wall. That stands `by` along its own normal from each point of the edge, the rail `along` the
        // plane's: at most `by` times the angle between the normals apart. Where that alone does not
        // hold it to what a pcurve may stand off, the rail's own distance is asked. Else there is no
        // step, and the edge is left to its section, or its refusal.
        let within = body.resolution().approx().mm() / by.abs() - flat.tilt;
        if !(within > 0.0 && within < SMOOTH_ANGLE && self.within_angle(e, within)?) {
            let Some(wall) = self.new.get(&wall) else {
                return Ok(None);
            };
            let rail = (&slid, *interval);
            let res = body.resolution();
            if super::line_off(rail, &[wall], res, self.budget, self.stop)?.is_none() {
                return Ok(None);
            }
        }
        let kept = Lift::Radial(scx_num::math::Affine::IDENTITY, curve.clone());
        let moved = Lift::Radial(slide, slid);
        Ok(Some([kept, moved]))
    }

    /// The edge `e` as it is, where a step leaves it so to an opening ([`Self::opening_rail`]).
    pub(super) fn stays_whole(&self, e: EdgeId, steps: &[Step]) -> Option<(Curve, Extent1d)> {
        let rail = self.moves.slid.get(&e)?;
        let step = steps.iter().find(|s| s.edge == e)?;
        let kept = rail.faces.iter().position(|&f| f == step.faces[0])?;
        match rail.rails.get(kept)? {
            Lift::Radial(by, curve) if *by == scx_num::math::Affine::IDENTITY => {
                Some((curve.clone(), rail.interval))
            }
            _ => None,
        }
    }

    /// Whether `circle` is where a shell's open ball `a` (the face `ball`, which stays) runs
    /// smoothly into the round `b` (the face `round`, moved to `d`): a great circle of the ball
    /// square to the round's axis, the two of one radius, and `d` about the same axis. The wall
    /// between the ball's arc and the moved round's is then the plane annulus sector between
    /// them, square to both surfaces (row `PF7517`; the pin's ruled wall between the two arcs).
    fn open_ball_beside(
        &self,
        [ball, round]: [FaceId; 2],
        a: &Sphere,
        [b, d]: [&Cylinder; 2],
        circle: &Circle,
    ) -> bool {
        let (o, z) = (b.frame().origin(), *b.frame().z());
        let r = circle.radius().mm();
        let centre = circle.frame().origin();
        let reach = r + (centre - o).length();
        self.open.contains(&ball)
            && !self.new.contains_key(&ball)
            && !self.open.contains(&round)
            && self.new.contains_key(&round)
            && self.coaxial(b, d)
            && a.frame().origin().distance(centre) <= self.tol
            && (centre - o).cross(z).length() <= self.tol
            && circle.frame().z().cross(z).length() * reach <= self.tol
            && (a.radius().mm() - r).abs() <= self.tol
            && (b.radius().mm() - r).abs() <= self.tol
    }

    /// The NURBS edge `e` (`n` over `interval`, open) between two pieces of one cylinder
    /// whose new surfaces are cylinders about its axis, apart (a pocket split into a bore by a
    /// sketched outline, the bore around it moved, PF3028): its rails are the edge's piece
    /// carried along the old normal, radially, onto each new cylinder ([`radial_map`]). The
    /// pin's wall between the two offset edges (`create_step_wall`, `create_ruled_surface`
    /// between the trimmed rails) is ruled along those normals ([`arc_wall`]'s ruled net), and
    /// its ends lie on the normal lines through the old ends, as an arc's. `None` for any
    /// other edge.
    fn radial_nurbs(
        &self,
        e: EdgeId,
        n: &scx_nurbs::NurbsCurve<3>,
        interval: Extent1d,
    ) -> Option<RevArc> {
        let body = self.body;
        let fins: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        let [f0, f1] = fins[..] else {
            return None;
        };
        if f0 == f1 {
            return None;
        }
        let cyl = |s: &Surface| match s {
            Surface::Cylinder(c) => Some(*c),
            _ => None,
        };
        let (a, b) = (
            cyl(body.face(f0)?.surface())?,
            cyl(body.face(f1)?.surface())?,
        );
        let (c, d) = (
            cyl(self.surface_of(f0).ok()?)?,
            cyl(self.surface_of(f1).ok()?)?,
        );
        if !self.one_cylinder(&a, &b) || !self.coaxial(&a, &c) || !self.coaxial(&a, &d) {
            return None;
        }
        if (c.radius().mm() - d.radius().mm()).abs() <= self.tol {
            return None;
        }
        let piece = Curve::Nurbs(std::sync::Arc::new(n.trimmed(interval).ok()?));
        let (o, z) = (a.frame().origin(), *a.frame().z());
        let lift = |to: &Cylinder| {
            let map = radial_map(o, z, a.radius().mm(), to.radius().mm());
            let (rail, _) = piece.transformed(&map).ok()?;
            Some(Lift::Radial(map, rail))
        };
        Some(RevArc {
            faces: [f0, f1],
            interval,
            rails: [lift(&c)?, lift(&d)?],
        })
    }

    /// The step across the arc `e` between revolved pieces ([`Self::rev_arc`]), its wall the
    /// plane annulus sector or cone between its rails ([`arc_wall`], the pin's ruled wall
    /// between the two offset arcs, exact). Each end is a corner (one other edge, a step with a plane
    /// wall between the same faces) or a mitre (a step with a plane wall from one of the
    /// faces, and the edge between its other face and the arc's other face, with at most one
    /// face's own edge besides); its corners are the old end carried along the normal onto each
    /// new surface ([`RevArc::corners`]).
    /// `None` for any other end, or ends wanting the faces in different orders.
    fn rev_arc_step(&mut self, e: EdgeId, runs: bool) -> Result<Option<Step>, LocalError> {
        let body = self.body;
        let Some(ca) = self.rev_arc(e)? else {
            return Ok(None);
        };
        let ends = body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .geometry()
            .ends;
        let faces_of = |x: EdgeId| -> BTreeSet<FaceId> {
            body.edge(x)
                .map_or_else(BTreeSet::new, |ed| ed.fins().map(|f| f.face).collect())
        };
        let pair = BTreeSet::from(ca.faces);
        let mut shapes = Vec::with_capacity(2);
        let mut order: Option<[FaceId; 2]> = None;
        for &v in &ends {
            let slid = self.moves.slid.contains_key(&e);
            // An open ball's corner may have any number of balls' seams; it is read whole, and paid.
            let balls = !slid && ca.faces.iter().any(|&f| body.face(f).is_some_and(is_ball));
            let Star {
                rest,
                own,
                poles,
                cut,
            } = star(body, e, v, balls, |n| {
                if slid || balls { self.pay(n) } else { Ok(()) }
            })?;
            if cut {
                return Ok(None);
            }
            let fan = if balls && (runs || is_fan(&rest, &own)) {
                self.ball_fan(ca.faces, &rest, &own)?
            } else {
                None
            };
            let (shape, want) = match (fan, &rest[..], &own[..]) {
                (Some((fan, want)), ..) => (ArcEnd::Fan(fan), want),
                (None, [x], []) => {
                    if faces_of(*x) != pair || self.across(*x)?.is_none() {
                        return Ok(None);
                    }
                    (ArcEnd::Corner(*x), self.corner_order(ca.faces))
                }
                (None, [p, q], own) if own.len() <= 1 => {
                    let mut found = None;
                    for (x, y) in [(*p, *q), (*q, *p)] {
                        let Some(fx) = self.across(x)?.map(|a| a.faces()) else {
                            continue;
                        };
                        let shared: Vec<FaceId> =
                            fx.iter().copied().filter(|f| pair.contains(f)).collect();
                        let [g] = shared[..] else {
                            continue;
                        };
                        let h = if fx[0] == g { fx[1] } else { fx[0] };
                        let k = if ca.faces[0] == g {
                            ca.faces[1]
                        } else {
                            ca.faces[0]
                        };
                        if faces_of(y) == BTreeSet::from([h, k]) {
                            found = Some((x, y, g, h, k));
                            break;
                        }
                    }
                    let Some((x, y, g, h, k)) = found else {
                        return Ok(None);
                    };
                    let own = match own {
                        [o] => {
                            let fs = faces_of(*o);
                            if fs == BTreeSet::from([g]) {
                                None
                            } else if fs == BTreeSet::from([h]) || fs == BTreeSet::from([k]) {
                                Some(*o)
                            } else {
                                return Ok(None);
                            }
                        }
                        _ => None,
                    };
                    (ArcEnd::Mitre { x, y, g, h, own }, [g, k])
                }
                // A corner of a shell's open ball: the arc of the next round beside it, and the
                // two edges those rounds share with the one face between them (a flat on a
                // block; that it is flat is not asked). The ball and the two walls keep the vertex (a seam of the ball's with it), both edges go to
                // the new one. A patch's corner at a flat opening has no face's own edge, as for a
                // straight edge ([`Self::point_corner`]).
                (None, rest @ [_, _, _], own)
                    if (balls || own.is_empty())
                        && own.iter().all(|o| {
                            faces_of(*o)
                                .iter()
                                .all(|f| body.face(*f).is_some_and(is_ball))
                        }) =>
                {
                    let Some(found) = self.ball_corner(rest, ca.faces, slid)? else {
                        return Ok(None);
                    };
                    if slid && !self.patch_pole(&poles, &found.0) {
                        return Ok(None);
                    }
                    found
                }
                _ => return Ok(None),
            };
            if order.is_some_and(|o| o != want) {
                return Ok(None);
            }
            order = Some(want);
            // The read was whole, so these are the vertex's own poles, a patch's looked at above.
            shapes.push((v, shape, poles.into_iter().collect::<Vec<_>>()));
        }
        let Some(faces) = order else {
            return Ok(None);
        };
        // The rails in the faces' order.
        let [r0, r1] = ca.rails;
        let rails = if faces == ca.faces {
            [r0, r1]
        } else {
            [r1, r0]
        };
        let arc = RevArc {
            faces,
            interval: ca.interval,
            rails,
        };
        let mut out = Vec::with_capacity(2);
        for (v, shape, poles) in shapes {
            let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            let Some([high, low]) = arc.corners(p) else {
                return Ok(None);
            };
            out.push(match shape {
                ArcEnd::Corner(x) => End {
                    v,
                    side: faces[1],
                    second: x,
                    between: [x, x],
                    lowered: Vec::new(),
                    poles,
                    kept: vec![faces[0]],
                    mitre: Some(x),
                    high,
                    low,
                    up: None,
                },
                ArcEnd::Fan(Fan { x, kept, lowered }) => {
                    // The first of them is the second face's edge here as a mitre's is, the same
                    // for both steps; with none, the second face's is the other step's, as at a
                    // corner.
                    let second = lowered.first().copied().unwrap_or(x);
                    End {
                        v,
                        side: faces[1],
                        second,
                        between: [x, second],
                        lowered,
                        poles,
                        kept,
                        mitre: Some(x),
                        high,
                        low,
                        up: None,
                    }
                }
                ArcEnd::Mitre { x, y, g, h, own } => {
                    debug_assert_eq!(g, faces[0]);
                    End {
                        v,
                        side: h,
                        second: y,
                        between: [x, y],
                        lowered: own.into_iter().collect(),
                        poles,
                        kept: vec![g],
                        mitre: Some(x),
                        high,
                        low,
                        up: None,
                    }
                }
            });
        }
        let Ok(ends) = <[End; 2]>::try_from(out) else {
            return Ok(None);
        };
        let curves = [arc.rails[0].curve(), arc.rails[1].curve()];
        // A straight edge's wall is the plane through its corners.
        let rails = (!matches!(curves[0], Curve::Line(_))).then_some(Rails {
            curves,
            high: arc.interval,
            low: arc.interval,
        });
        Ok(Some(Step {
            edge: e,
            faces,
            kind: Kind::Open(ends, rails),
        }))
    }

    /// The mitre end of the step between a shell's open ball, or an opening of any other kind that
    /// stays, and a round beside it (`faces`) at a vertex whose other edges are `rest`: the edge
    /// between the opening and another round, a step too, and two edges from the two rounds to one
    /// face between them (rows `PF7517`, `PF13178`). `flat` says that an opening that is no ball is
    /// flat and that the round moves in off it. With it, the step's faces, the opening first;
    /// `None` where the vertex is no such corner.
    fn ball_corner(
        &self,
        rest: &[EdgeId],
        faces: [FaceId; 2],
        flat: bool,
    ) -> Result<Option<(ArcEnd, [FaceId; 2])>, LocalError> {
        let [Some(a), Some(b)] = faces.map(|f| self.body.face(f)) else {
            return Ok(None);
        };
        let opens = |f: FaceId| self.open.contains(&f) && !self.new.contains_key(&f);
        let (g, k) = match (a.surface(), b.surface()) {
            (Surface::Sphere(_), Surface::Cylinder(_)) => (faces[0], faces[1]),
            (Surface::Cylinder(_), Surface::Sphere(_)) => (faces[1], faces[0]),
            _ if flat && opens(faces[0]) && !opens(faces[1]) => (faces[0], faces[1]),
            _ if flat && opens(faces[1]) && !opens(faces[0]) => (faces[1], faces[0]),
            _ => return Ok(None),
        };
        let mut arc = None;
        let mut sides: Vec<EdgeId> = Vec::with_capacity(2);
        for &x in rest {
            let on: Vec<FaceId> = self
                .body
                .edge(x)
                .map_or_else(Vec::new, |e| e.fins().map(|fin| fin.face).collect());
            if on.contains(&g) {
                let Some(across) = self.across(x)?.map(|across| across.faces()) else {
                    return Ok(None);
                };
                let h = if across[0] == g { across[1] } else { across[0] };
                if arc.replace((x, h)).is_some() {
                    return Ok(None);
                }
            } else {
                sides.push(x);
            }
        }
        // The same order at both steps, which share the end.
        sides.sort();
        let (Some((x, h)), &[y, other]) = (arc, &sides[..]) else {
            return Ok(None);
        };
        let beside = |e: EdgeId, f: FaceId| {
            let mut fins = self.body.edge(e)?.fins().map(|fin| fin.face);
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) if a == f => Some(b),
                (Some(a), Some(b), None) if b == f => Some(a),
                _ => None,
            }
        };
        let between =
            |p: EdgeId, q: EdgeId| beside(p, k).is_some_and(|m| m != h && beside(q, h) == Some(m));
        if h == k || !(between(y, other) || between(other, y)) {
            return Ok(None);
        }
        let own = Some(other);
        Ok(Some((ArcEnd::Mitre { x, y, g, h, own }, [g, k])))
    }

    /// Whether a step among `changed` between two pieces of a ball ends at a vertex [`is_fan`]
    /// names. All ends on balls are then read by [`Self::ball_fan`]: each edge keeps one of its
    /// faces at both ends, and a mitre's rule and a fan's may keep different ones.
    fn ball_fans(&mut self, changed: &BTreeSet<EdgeId>) -> Result<bool, LocalError> {
        let body = self.body;
        for &e in changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let mut on = edge.fins().filter_map(|f| body.face(f.face));
            if !(on.next().is_some_and(is_ball) && on.next().is_some_and(is_ball)) {
                continue;
            }
            self.pay(1)?;
            if self.rev_arc(e)?.is_none() {
                continue;
            }
            for v in edge.geometry().ends {
                let at = star(body, e, v, true, |n| self.pay(n))?;
                if !at.cut && is_fan(&at.rest, &at.own) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The end of the step between the pieces `faces` of one ball at a vertex where two or more
    /// pieces of it meet in one round of sectors, its other edges `rest` and `own`, for the ends
    /// that are neither a plain corner nor a mitre of three pieces: two pieces with a seam, or
    /// four pieces and more (a ball cut along two planes, a vertex on a pole or off it).
    ///
    /// Just one of `rest` is between the two new spheres, the other step. The two steps part the
    /// round in two runs of pieces, each run on one new sphere. One run keeps the vertex: the one
    /// that moves where only one does, else the one with the smallest face. What lies inside the
    /// other run goes to the new vertex, its faces' own edges and their poles with it. With the
    /// end, the step's faces, the one that keeps the vertex first; `None` for any other vertex.
    fn ball_fan(
        &self,
        faces: [FaceId; 2],
        rest: &[EdgeId],
        own: &[EdgeId],
    ) -> Result<Option<(Fan, [FaceId; 2])>, LocalError> {
        let sphere = |s: &Surface| match s {
            Surface::Sphere(s) => Some(*s),
            _ => None,
        };
        let old = |f: FaceId| self.body.face(f).and_then(|x| sphere(x.surface()));
        let [Some(ball), Some(other)] = faces.map(old) else {
            return Ok(None);
        };
        let new = [
            sphere(self.surface_of(faces[0])?),
            sphere(self.surface_of(faces[1])?),
        ];
        let [Some(a), Some(b)] = new else {
            return Ok(None);
        };
        // (past that many, `star` may have left some out)
        if own.len() >= Star::MOST_ON_BALL
            || !self.one_sphere(&ball, &other)
            || self.one_sphere(&a, &b)
        {
            return Ok(None);
        }
        // The pieces round the vertex from each face away from the step's edge: on through an edge
        // between two pieces on one new sphere, up to the one edge where it changes.
        let mut left: Vec<(EdgeId, [FaceId; 2])> = Vec::with_capacity(rest.len());
        for &x in rest {
            let on = self.body.edge(x).map(|x| x.fins().map(|f| f.face));
            let on: Vec<FaceId> = on.into_iter().flatten().collect();
            let [f, g] = on[..] else {
                return Ok(None);
            };
            left.push((x, [f, g]));
        }
        let mut runs = faces.map(|f| (vec![f], Vec::<EdgeId>::new()));
        for ((run, inside), is) in runs.iter_mut().zip([&a, &b]) {
            while let Some(&end) = run.last() {
                let mut on = left.iter().enumerate().filter_map(|(i, (_, fs))| match fs {
                    [f, g] if *f == end => Some((i, *g)),
                    [f, g] if *g == end => Some((i, *f)),
                    _ => None,
                });
                let (Some((i, next)), None) = (on.next(), on.next()) else {
                    break;
                };
                let one = old(next).is_some_and(|s| self.one_sphere(&s, &ball));
                let Some(s) = sphere(self.surface_of(next)?).filter(|_| one) else {
                    return Ok(None);
                };
                if !self.one_sphere(&s, is) {
                    break;
                }
                inside.push(left.swap_remove(i).0);
                run.push(next);
            }
        }
        let [(run_a, in_a), (run_b, in_b)] = runs;
        let &[(x, [f, g])] = &left[..] else {
            return Ok(None);
        };
        let ends = [run_a.last().copied(), run_b.last().copied()];
        let whole = [Some(f), Some(g)] == ends || [Some(g), Some(f)] == ends;
        let met: BTreeSet<FaceId> = run_a.iter().chain(&run_b).copied().collect();
        if !whole || met.len() != run_a.len() + run_b.len() || self.across(x)?.is_none() {
            return Ok(None);
        }
        let least = |run: &[FaceId]| run.iter().min().copied();
        let moves = |run: &[FaceId]| run.iter().any(|f| self.new.contains_key(f));
        let first = match (moves(&run_a), moves(&run_b)) {
            (true, false) => true,
            (false, true) => false,
            _ => least(&run_a) < least(&run_b),
        };
        let (kept, goes, mut lowered, want) = if first {
            (run_a, run_b, in_b, faces)
        } else {
            (run_b, run_a, in_a, [faces[1], faces[0]])
        };
        for &o in own {
            let mut on = self.body.edge(o).into_iter().flat_map(scx_brep::Edge::fins);
            let Some(f) = on.next().map(|f| f.face) else {
                return Ok(None);
            };
            if goes.contains(&f) {
                lowered.push(o);
            } else if !kept.contains(&f) {
                return Ok(None);
            }
        }
        // The same first at both steps: an edge inside the run, or the seam alone.
        lowered.sort();
        Ok(Some((Fan { x, kept, lowered }, want)))
    }

    /// The corner of a shell's flat opening that a patch between two rounds meets in the one
    /// point `v` (module docs, row `PF13178`): the opening's next edge there, a step too, and the
    /// patch's two edges with the rounds. With it, the faces of the step across `e`, the opening
    /// first. `None` where the end is no such corner, or the wall does not move in.
    fn point_corner(
        &mut self,
        e: EdgeId,
        v: VertexId,
        faces: [FaceId; 2],
    ) -> Result<Option<PointCorner>, LocalError> {
        if !faces.iter().any(|f| self.open.contains(f)) {
            return Ok(None);
        }
        let Star {
            rest,
            own,
            poles,
            cut,
        } = star(self.body, e, v, false, |n| self.pay(n))?;
        if cut || rest.len() != 3 || !own.is_empty() || !self.moves_in(e, faces)? {
            return Ok(None);
        }
        let Some((end, faces)) = self.ball_corner(&rest, faces, true)? else {
            return Ok(None);
        };
        Ok(self.patch_pole(&poles, &end).then(|| PointCorner {
            end,
            faces,
            pole: poles.first().copied(),
        }))
    }

    /// Whether the poles at the mitre `end`'s vertex are none, or one that only the patch between
    /// its two edges to the new vertex has: that one goes there with them.
    fn patch_pole(&self, poles: &BTreeSet<EdgeId>, end: &ArcEnd) -> bool {
        let &ArcEnd::Mitre { y, own, .. } = end else {
            return false;
        };
        let on = |x: EdgeId, f: FaceId| {
            (self.body.edge(x)).is_some_and(|x| x.fins().any(|fin| fin.face == f))
        };
        poles.len() <= 1
            && poles.iter().all(|pole| {
                self.body.edge(*pole).is_some_and(|p| {
                    p.fins()
                        .all(|fin| on(y, fin.face) && own.is_some_and(|x| on(x, fin.face)))
                })
            })
    }

    /// Whether `e` lies between a shell's flat opening, which stays, and a wall that moves into the
    /// material off it. A wall that grows past the opening ends on the opening's own plane (D195).
    fn moves_in(&mut self, e: EdgeId, faces: [FaceId; 2]) -> Result<bool, LocalError> {
        let body = self.body;
        let [open, wall] = if self.open.contains(&faces[0]) {
            faces
        } else {
            [faces[1], faces[0]]
        };
        let Some(&by) = self.moves.along.get(&wall) else {
            return Ok(false);
        };
        let Some((_, z)) = self.flat_opening(open)? else {
            return Ok(false);
        };
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        self.pay_look(wall)?;
        // Only the wall's own use is looked for: the opening may have many more.
        let mut fins = edge.fins().map(|fin| fin.face);
        let on = match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) if a == wall && b == open => edge.uses().next(),
            (Some(a), Some(b), None) if a == open && b == wall => edge.uses().next_back(),
            _ => None,
        };
        let Some(on) = on else {
            return Ok(false);
        };
        let UseGeom::Pcurve { curve, interval } = on.geom() else {
            return Ok(false);
        };
        let uv = curve.point(interval.min());
        let out = on.face().surface().normal(uv, [Approach::Above; 2]);
        Ok(out.is_some_and(|out| by * out.dot(z) < 0.0))
    }

    /// The plane of the shell's opening `open`, its normal out of the material; `None` where it is
    /// not flat. Read once.
    fn flat_opening(&mut self, open: FaceId) -> Result<Option<(Point3, Vec3)>, LocalError> {
        self.pay(1)?;
        if let Some(&read) = self.moves.flats.get(&open) {
            return Ok(read);
        }
        let face = self.body.face(open).ok_or_else(|| absent(open.into()))?;
        let tol = self.tol;
        let paid = |n: u64| self.pay(usize::try_from(n).unwrap_or(usize::MAX));
        let read = crate::loops::flat_face_by(face, tol, paid)?;
        self.moves.flats.insert(open, read);
        Ok(read)
    }

    /// Pays for finding the use of one edge in `face`: all its uses the first time, as a large
    /// face's are then set out by edge, and no more than are walked one by one after that.
    fn pay_look(&mut self, face: FaceId) -> Result<(), LocalError> {
        const WALKED: usize = 65;
        if let Some(&uses) = self.moves.looked.get(&face) {
            return self.pay(uses.min(WALKED));
        }
        let body = self.body;
        let mut uses = 0;
        for lp in body.face(face).ok_or_else(|| absent(face.into()))?.loops() {
            let n = lp.uses().len();
            self.pay(1 + n)?;
            uses += n;
        }
        self.moves.looked.insert(face, uses);
        Ok(())
    }

    /// The end `v` of a straight step at such a corner: both walls stand on the opening and meet
    /// along the line of their planes, or on the next edge's normal line where that edge is an arc.
    fn point_end(
        &self,
        v: VertexId,
        corner: &PointCorner,
        [p0, p1]: [(Point3, Vec3); 2],
        wall: Wall,
        at: [Point3; 2],
    ) -> Result<Option<End>, LocalError> {
        let ArcEnd::Mitre { x, y, h, own, .. } = corner.end else {
            return Ok(None);
        };
        let old = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let line = match self.across(x)? {
            Some(across) => self.up_line(&across, wall, at, old),
            None => None,
        };
        let Some(line) = line else {
            return Ok(None);
        };
        let (Some(high), Some(low)) = (meet(line, p0, self.tol), meet(line, p1, self.tol)) else {
            return Ok(None);
        };
        Ok(Some(End {
            v,
            side: h,
            second: y,
            between: [x, y],
            lowered: own.into_iter().collect(),
            poles: corner.pole.into_iter().collect(),
            kept: vec![corner.faces[0]],
            mitre: Some(x),
            high,
            low,
            up: None,
        }))
    }

    /// The corner end `v` (module docs) of the straight step across `e` (faces `faces`, new
    /// planes `planes`, wall `wall`): its one other edge `x` a straight step between the same
    /// faces, whose wall plane meets this one's along a line; the corners are where that line
    /// meets each face's new plane, closed form. `None` where the end is not one.
    fn corner_end(
        &self,
        v: VertexId,
        x: EdgeId,
        poles: BTreeSet<EdgeId>,
        faces: [FaceId; 2],
        planes: [(Point3, Vec3); 2],
        wall: Wall,
        at: [Point3; 2],
    ) -> Result<Option<End>, LocalError> {
        let Wall::Plane(w) = wall else {
            return Ok(None);
        };
        let Some(across) = self.across(x)? else {
            return Ok(None);
        };
        if BTreeSet::from(across.faces()) != BTreeSet::from(faces) {
            return Ok(None);
        }
        let old = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let (line, poles) = match self.at_apex(v, faces)? {
            Some(axis) => (Some(axis), poles.into_iter().collect()),
            None => (self.up_line(&across, Wall::Plane(w), at, old), Vec::new()),
        };
        let Some(line) = line else {
            return Ok(None);
        };
        let [p0, p1] = planes;
        let (Some(high), Some(low)) = (meet(line, p0, self.tol), meet(line, p1, self.tol)) else {
            return Ok(None);
        };
        Ok(Some(End {
            v,
            side: faces[1],
            second: x,
            between: [x, x],
            lowered: Vec::new(),
            poles,
            kept: vec![faces[0]],
            mitre: Some(x),
            high,
            low,
            up: None,
        }))
    }

    /// The line the edge up a step's end runs along, on the side's new surface `side` and on
    /// the wall `wall`: a plane side's line with a plane wall; for a cylinder side whose axis
    /// lies along a plane wall over the step's height (a hole or boss crossing a round's
    /// tangent edge on a shell's open face, the pin's #17892), the cylinder's ruling in the
    /// wall; for a plane side along an arc's cylinder wall (the pin's arced block, PF1944),
    /// the wall's ruling in the side ([`Self::wall_ruling`]). `None` for another surface.
    fn side_line(
        &self,
        side: &Surface,
        wall: Wall,
        planes: [(Point3, Vec3); 2],
        at: [Point3; 2],
        old: Point3,
    ) -> Option<(Point3, Vec3)> {
        match (side, wall) {
            (Surface::Cylinder(c), Wall::Plane(w)) => self.wall_ruling(
                (c.frame().origin(), *c.frame().z()),
                c.radius().mm(),
                w,
                planes,
                old,
            ),
            (_, Wall::Plane(w)) => self.planes_line(plane(side)?, w, at),
            (_, Wall::Band(axis, r)) => self.wall_ruling(axis, r, plane(side)?, planes, old),
            (_, Wall::Slid(axis)) => self.slid_ruling(axis, plane(side)?, planes, old),
        }
    }

    /// The arc up a step's end where the plane wall `wall` cuts the side `f`'s new surface
    /// across (module docs), and its two corners, on each of the new planes `planes`; of two
    /// sections the one whose corner stands nearer the old vertex `old`. `None` where no
    /// circle or ellipse of the section crosses both planes.
    fn side_arc(
        &mut self,
        f: FaceId,
        wall: Wall,
        planes: [(Point3, Vec3); 2],
        at: [Point3; 2],
        old: Point3,
    ) -> Result<Option<(UpArc, [Point3; 2])>, LocalError> {
        let Wall::Plane((o, n)) = wall else {
            return Ok(None);
        };
        let side = self.surface_of(f)?.clone();
        if plane(&side).is_some() || !side.is_analytic() {
            return Ok(None);
        }
        let Some(frame) = Frame::new(o, n, at[1] - at[0]) else {
            return Ok(None);
        };
        let cut = Surface::Plane(Plane::new(frame));
        // The box of the edge and the new planes' feet of its ends: the arc lies in the
        // extents taken over it, each grown by the box's size.
        let mut lo = at[0];
        let mut hi = at[0];
        for p in at {
            for q in [
                Some(p),
                meet((p, planes[0].1), planes[0], self.tol),
                meet((p, planes[1].1), planes[1], self.tol),
            ]
            .into_iter()
            .flatten()
            {
                lo = Point3::new(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
                hi = Point3::new(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
            }
        }
        let corners: [Point3; 8] = core::array::from_fn(|i| {
            Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            )
        });
        let (es, ec) = (self.extent(&side, &corners)?, self.extent(&cut, &corners)?);
        let Closed::Solved(Intersection::Pieces { curves, .. }) =
            analytic::intersect(&side, &es, &cut, &ec, [Accuracy::ZERO; 2], self.res)
        else {
            return Ok(None);
        };
        Ok(curves
            .iter()
            .filter(|c| c.near == Length::ZERO)
            .filter_map(|c| arc_between(Conic::of(&c.curve)?, planes, old, self.tol))
            .min_by(|(_, a), (_, b)| a[0].distance(old).total_cmp(&b[0].distance(old))))
    }

    /// The ruling through the old vertex `old` of a wall slid along `axis` (an ellipse's
    /// elliptic cylinder, whose rails are the old curve carried along its axis), where it lies
    /// in the plane `cut` over the step's height (between the new planes `planes`): the line
    /// through `old` along `axis`. Exact: the wall's ruling through a point of its curve is
    /// that line. `None` where `cut` does not hold it.
    fn slid_ruling(
        &self,
        axis: Vec3,
        cut: (Point3, Vec3),
        planes: [(Point3, Vec3); 2],
        old: Point3,
    ) -> Option<(Point3, Vec3)> {
        let n = cut.1.normalized()?;
        let z = axis.normalized()?;
        let height = (planes[1].0 - planes[0].0).dot(*z).abs()
            + (planes[0].0 - old).dot(*z).abs()
            + (planes[1].0 - old).dot(*z).abs();
        let along = n.dot(*z).abs() * height <= self.tol;
        let on = (old - cut.0).dot(*n).abs() <= self.tol;
        (along && on).then_some((old, *z))
    }

    /// The ruling of the cylinder of radius `r` about `axis` (a point and its direction) in
    /// the plane `cut` along it over the step's height (between the new planes `planes`), on
    /// the side of the axis the old vertex `old` is on. Exact: a cylinder meets a plane
    /// parallel to its axis in two rulings, `sqrt(r^2 - d^2)` either side of the axis's foot
    /// (`d` the axis's distance from the plane). `None` for a plane not along the axis, one
    /// the cylinder misses or touches (one ruling), or an old vertex over the axis.
    fn wall_ruling(
        &self,
        axis: (Point3, Vec3),
        r: f64,
        cut: (Point3, Vec3),
        planes: [(Point3, Vec3); 2],
        old: Point3,
    ) -> Option<(Point3, Vec3)> {
        let n = *cut.1.normalized()?;
        let (o, z) = (axis.0, *axis.1.normalized()?);
        // The step's height, between the faces' new planes.
        let [(q0, n0), (q1, _)] = planes;
        let height = (q1 - q0).dot(*n0.normalized()?).abs();
        if z.dot(n).abs() * height > self.tol {
            return None;
        }
        let d = (o - cut.0).dot(n);
        let half = sqrt(r * r - d * d);
        if half.is_nan() || half <= self.tol {
            return None;
        }
        let across = *z.cross(n).normalized()?;
        let foot = o - n * d;
        let at_old = (old - foot).dot(across);
        if at_old.abs() <= self.tol {
            return None;
        }
        Some((foot + across * (half * at_old.signum()), z))
    }

    /// The end `v` of a step where four edges meet (module docs): `others` the three besides
    /// the step edge; `None` where the end is not one this step closes.
    /// The ruling of the cone `c` in the plane `cut` through its axis, on the side of the
    /// axis the old vertex `old` is on: from the cone's circle at `v = 0` along `k D + Z`.
    /// Exact. `None` for a plane not through the axis, or an old vertex over the axis.
    fn cone_ruling(&self, c: &Cone, cut: (Point3, Vec3), old: Point3) -> Option<(Point3, Vec3)> {
        let n = *cut.1.normalized()?;
        let (o, zc) = (c.frame().origin(), *c.frame().z() * c.sense().sign());
        let reach = c.radius().mm() + (old - o).length();
        if zc.dot(n).abs() * reach > self.tol || (o - cut.0).dot(n).abs() > self.tol {
            return None;
        }
        let foot = o + zc * (old - o).dot(zc);
        let off = old - foot;
        if off.length() <= self.tol {
            return None;
        }
        let radial = *off.normalized()?;
        Some((o + radial * c.radius().mm(), radial * c.slope() + zc))
    }

    /// How edge `x` leaves its end `v`: its first and second derivatives there as a curve
    /// run out of `v`; `None` for a closed edge, one not at `v` or with no curve.
    pub(super) fn leaving(&self, x: EdgeId, v: VertexId) -> Option<[Vec3; 2]> {
        let edge = self.body.edge(x)?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return None;
        };
        match edge.geometry().ends {
            [a, b] if a == b => None,
            [a, _] if a == v => Some(curve.jet::<2>(interval.min(), Approach::Above).d),
            [_, b] if b == v => {
                let [d1, d2] = curve.jet::<2>(interval.max(), Approach::Below).d;
                Some([-d1, d2])
            }
            _ => None,
        }
    }

    /// A four-edge end whose fourth edge `mid` (between the side pieces `s0` and `s1`) leaves
    /// the end vertex `v` (at `old`) off the wall's line (an imprint's edge slanting down the
    /// side: a leaning cylinder's ruling, or its section by the side, imprinted across a
    /// block's edge). `leaves` are the first face's edge's, the second's and the fourth's
    /// first and second derivatives out of `v`. One face stays (its corner, `high` or `low`, is `old`); the end
    /// runs from there to the moved face's corner, and the side piece of the face that moves
    /// grows or shrinks over the strip between the old plane and the moved one, beside the
    /// moved face. The fourth edge must leave the end out of that strip: away from it across
    /// the old plane, or towards the face that stays; where it leaves along the end's line
    /// (its tangent's departure from the line over the strip's height within the tolerance,
    /// a section of a leaning cylinder tangent to its ruling there), it must turn towards the
    /// face that stays. It then stays where it ends, with the
    /// face that stays, and the edge up the end runs against the moved face's side piece (the
    /// pin builds these steps; a fourth edge leaving into the strip would cross the end, and
    /// the pin refuses those loops crossing). `None` where neither face stays or the fourth
    /// edge leaves into the strip.
    fn leaving_end(
        &self,
        v: VertexId,
        old: Point3,
        [first, second, mid]: [EdgeId; 3],
        [s0, s1]: [FaceId; 2],
        [high, low]: [Point3; 2],
        [[t0, _], [t1, _], [tm, bend]]: [[Vec3; 2]; 3],
    ) -> Option<End> {
        let stays_high = high.distance(old) <= self.tol;
        let stays_low = low.distance(old) <= self.tol;
        if stays_high == stays_low {
            return None;
        }
        // The run up the end, and the moved face's own edge's direction along the old plane.
        let (run, beside) = if stays_high {
            (low - old, t1)
        } else {
            (high - old, t0)
        };
        let height = run.length();
        let (Some(run), Some(beside), Some(leaves)) =
            (run.normalized(), beside.normalized(), tm.normalized())
        else {
            return None;
        };
        let lateral = leaves.dot(*beside);
        let away = if lateral.abs() * height <= self.tol {
            bend.dot(*beside) < 0.0
        } else {
            lateral < 0.0
        };
        if leaves.dot(*run) >= 0.0 && !away {
            return None;
        }
        Some(if stays_high {
            End {
                v,
                side: s1,
                second,
                between: [second, mid],
                lowered: Vec::new(),
                poles: Vec::new(),
                kept: Vec::new(),
                mitre: None,
                high,
                low,
                up: None,
            }
        } else {
            End {
                v,
                side: s0,
                second,
                between: [first, mid],
                lowered: vec![mid],
                poles: Vec::new(),
                kept: Vec::new(),
                mitre: None,
                high,
                low,
                up: None,
            }
        })
    }

    /// Whether the round `round` (a cylinder) touches the plane face `flat` along the straight
    /// edge `run` (its ends) before the change, and along the line through `on` (two points of
    /// it, a step's corners) after: each read by its tangent plane at the edge
    /// ([`Self::support`]), one plane with the face's over the edge, and the corners on the
    /// new cylinder. Exact to the tolerance: a cylinder whose tangent plane along a ruling is
    /// the face's plane touches it along that ruling only.
    fn tangent_side(
        &self,
        flat: FaceId,
        round: FaceId,
        run: [Point3; 2],
        on: [Point3; 2],
    ) -> Result<bool, LocalError> {
        let old = |f: FaceId| self.body.face(f).map(scx_brep::Face::surface);
        let (Some(old_flat), Some(old_round)) = (old(flat).and_then(plane), old(round)) else {
            return Ok(false);
        };
        let (new_flat, new_round) = (self.surface_of(flat)?, self.surface_of(round)?);
        let (Some(new_flat), Surface::Cylinder(c)) = (plane(new_flat), new_round) else {
            return Ok(false);
        };
        let touches = |p: (Point3, Vec3), s: &Surface, at: [Point3; 2]| {
            self.support(s, at)
                .is_some_and(|t| self.one_plane(p, t, at))
        };
        let (o, z) = (c.frame().origin(), *c.frame().z());
        let on_round = |p: Point3| {
            let off = p - o;
            ((off - z * off.dot(z)).length() - c.radius().mm()).abs() <= self.tol
        };
        Ok(touches(old_flat, old_round, run)
            && touches(new_flat, new_round, on)
            && on.iter().all(|&p| on_round(p)))
    }

    fn four_edge_end(
        &self,
        v: VertexId,
        others: [EdgeId; 3],
        faces: [FaceId; 2],
        planes: [(Point3, Vec3); 2],
        wall: Wall,
        at: [Point3; 2],
    ) -> Result<Option<End>, LocalError> {
        let body = self.body;
        let [g0, g1] = faces;
        let [p0, p1] = planes;
        let faces_of = |x: EdgeId| -> Option<[FaceId; 2]> {
            let fs: Vec<FaceId> = body.edge(x)?.fins().map(|f| f.face).collect();
            match fs[..] {
                [a, b] if a != b => Some([a, b]),
                _ => None,
            }
        };
        let other = |pair: [FaceId; 2], own: FaceId| -> Option<FaceId> {
            match pair {
                [a, b] if a == own => Some(b),
                [a, b] if b == own => Some(a),
                _ => None,
            }
        };
        // Each face's own edge at the end, and its side piece.
        let mut first = None;
        let mut second = None;
        for &x in &others {
            let Some(fs) = faces_of(x) else {
                return Ok(None);
            };
            if let Some(s) = other(fs, g0) {
                first = first.xor(Some((x, s)));
            } else if let Some(s) = other(fs, g1) {
                second = second.xor(Some((x, s)));
            }
        }
        let (Some((first, s0)), Some((second, s1))) = (first, second) else {
            return Ok(None);
        };
        let Some(&mid) = others.iter().find(|&&x| x != first && x != second) else {
            return Ok(None);
        };
        // The fourth edge runs between the two side pieces, neither of them a step face.
        let Some(fm) = faces_of(mid) else {
            return Ok(None);
        };
        if s0 == s1 || faces.contains(&s0) || faces.contains(&s1) || other(fm, s0) != Some(s1) {
            return Ok(None);
        }
        let mid_edge = body.edge(mid).ok_or_else(|| absent(mid.into()))?;
        let EdgeShape::Curve { curve, interval } = &mid_edge.geometry().shape else {
            return Ok(None);
        };
        let ends = mid_edge.geometry().ends;
        let far = if ends[0] == v { ends[1] } else { ends[0] };
        if far == v {
            return Ok(None);
        }
        let run = [curve.point(interval.min()), curve.point(interval.max())];
        let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let (sa, sb) = (self.surface_of(s0)?, self.surface_of(s1)?);
        // A side piece that is a round tangent to the other along the fourth edge, both
        // moved ([`Self::tangent_side`]).
        let mut tangent: Option<(FaceId, FaceId)> = None;
        let line = match (plane(sa), plane(sb), sa, sb) {
            // The side pieces are one plane over the fourth edge, and the wall meets it along
            // that edge's line.
            (Some(a), Some(b), _, _) if self.one_plane(a, b, run) => match wall {
                Wall::Plane(w) => self.planes_line(a, w, at),
                Wall::Band(axis, r) => self.wall_ruling(axis, r, a, planes, old),
                Wall::Slid(axis) => self.slid_ruling(axis, a, planes, old),
            },
            // Or one side piece lies in a plane wall's plane over the fourth edge (the ledge
            // an earlier step left beside the split, row PF5333): the wall meets the other
            // piece along the fourth edge's line, which the corners are taken on.
            (Some(a), Some(b), _, _) => {
                let Wall::Plane(w) = wall else {
                    return Ok(None);
                };
                match (self.one_plane(a, w, run), self.one_plane(b, w, run)) {
                    (true, false) => self.planes_line(b, w, at),
                    (false, true) => self.planes_line(a, w, at),
                    _ => return Ok(None),
                }
            }
            // Or a plane and a cylinder tangent to it along the fourth edge (a round between
            // the side plane and the next face, read by its tangent plane there, as a step
            // reads a round): the wall meets the plane's new surface along the line the
            // round's new surface touches it in (a shell open at a face tangent to a round that
            // runs into a rounded corner, PF3062).
            (Some(a), None, _, Surface::Cylinder(_)) | (None, Some(a), Surface::Cylinder(_), _) => {
                let Wall::Plane(w) = wall else {
                    return Ok(None);
                };
                tangent = Some(if plane(sa).is_some() {
                    (s0, s1)
                } else {
                    (s1, s0)
                });
                self.planes_line(a, w, at)
            }
            // Or one cylinder split along a ruling (the fourth edge), its axis along a plane
            // wall: the wall meets it in that ruling, on the old vertex's side of the axis
            // (a disk piece moved on a cylinder whose side is split along rulings, PF2018).
            (_, _, Surface::Cylinder(c), Surface::Cylinder(d)) if self.one_cylinder(c, d) => {
                let Wall::Plane(w) = wall else {
                    return Ok(None);
                };
                let axis = (c.frame().origin(), *c.frame().z());
                self.wall_ruling(axis, c.radius().mm(), w, planes, old)
            }
            // Or one cone split along a ruling, a plane wall through its axis: the wall meets
            // it in the ruling on the old vertex's side of the axis.
            (_, _, Surface::Cone(c), Surface::Cone(d)) if self.one_cone(c, d) => {
                let Wall::Plane(w) = wall else {
                    return Ok(None);
                };
                self.cone_ruling(c, w, old)
            }
            _ => return Ok(None),
        };
        let Some(line) = line else {
            return Ok(None);
        };
        let (Some(high), Some(low)) = (meet(line, p0, self.tol), meet(line, p1, self.tol)) else {
            return Ok(None);
        };
        let on_line = |p: Point3| (p - line.0).cross(line.1).length() <= self.tol * line.1.length();
        if let Some((flat, round)) = tangent {
            // The fourth edge, the round's tangent ruling on the plane before, is that ruling
            // after: on the line up the end.
            if !matches!(curve, Curve::Line(_))
                || !self.tangent_side(flat, round, run, [high, low])?
            {
                return Ok(None);
            }
        } else if !matches!(curve, Curve::Line(_)) || !run.iter().all(|&p| on_line(p)) {
            // The fourth edge leaves the end off the wall's line.
            let leaves = [first, second, mid].map(|x| self.leaving(x, v));
            let [Some(t0), Some(t1), Some(tm)] = leaves else {
                return Ok(None);
            };
            return Ok(self.leaving_end(
                v,
                old,
                [first, second, mid],
                [s0, s1],
                [high, low],
                [t0, t1, tm],
            ));
        }
        let q = body.vertex(far).ok_or_else(|| absent(far.into()))?.point();
        // The far end lies beyond both corners, not between them nor on one.
        let (th, tl) = ((high - q).dot(line.1), (low - q).dot(line.1));
        let len = line.1.length();
        if th * tl <= 0.0 || th.abs().min(tl.abs()) <= self.tol * len {
            return Ok(None);
        }
        // The fourth edge stays at the nearer corner; the edge up the end runs against the
        // side piece that reaches the farther.
        Ok(Some(if th.abs() < tl.abs() {
            End {
                v,
                side: s1,
                second,
                between: [second, mid],
                lowered: Vec::new(),
                poles: Vec::new(),
                kept: Vec::new(),
                mitre: None,
                high,
                low,
                up: None,
            }
        } else {
            End {
                v,
                side: s0,
                second,
                between: [first, mid],
                lowered: vec![mid],
                poles: Vec::new(),
                kept: Vec::new(),
                mitre: None,
                high,
                low,
                up: None,
            }
        }))
    }
}

/// Writes the steps into `draft` (module docs), the edges' and end vertices' new places
/// already written; the walls made. `pay` is told what parting the poles reads and writes, before
/// it does.
pub(super) fn build(
    draft: &mut Draft,
    steps: &[Step],
    mut pay: impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<Vec<FaceId>, LocalError> {
    // Each mitre's or corner's new vertex, with the mitre, and the edge up the end: both
    // walls' there.
    let mut mitres: Mitres = BTreeMap::new();
    let mut parted = Parted::new();
    for s in steps {
        let Kind::Open(ends, _) = &s.kind else {
            continue;
        };
        for x in ends {
            if x.mitre.is_none() || mitres.contains_key(&x.v) {
                continue;
            }
            let lineage = |_| absent(s.edge.into());
            let w = draft.add_vertex(VertexRecord::new(x.low))?;
            draft.derive(w, Origin::Vertex(x.v)).map_err(lineage)?;
            // At a corner the second face's edge there is the other step's, which keeps
            // the vertex: its low edge is made with the new vertex.
            if !x.corner() {
                rewire(draft, x.v, w, Some(x.second))?;
            }
            for &m in &x.lowered {
                rewire(draft, x.v, w, Some(m))?;
            }
            let ends = [x.v, w];
            part_poles(
                draft,
                &x.poles,
                ends,
                &x.kept,
                s.edge,
                &mut parted,
                &mut pay,
            )?;
            let up = draft.add_edge(EdgeGeom::new(segment(x.high, x.low, s.edge)?, [x.v, w]))?;
            draft.derive(up, Origin::Vertex(x.v)).map_err(lineage)?;
            mitres.insert(x.v, (w, up));
        }
    }
    hand_over_poles(draft, &parted, &mut pay)?;
    let mut walls = Vec::new();
    for s in steps {
        walls.push(build_one(draft, s, &mitres, &mut pay)?);
    }
    Ok(walls)
}

/// The collapsed edges some faces' uses leave, each with the new one they go to, by face
/// ([`part_poles`]).
type Parted = BTreeMap<FaceId, BTreeMap<EdgeId, EdgeId>>;

/// At a mitre's or a corner's vertex `v` that is a pole (a sphere's meridians meeting there, PF2018
/// for spheres), its collapsed edges `poles`: each stays at the vertex (moved with the first face)
/// for the faces `keep`, and the other faces' fins go to a new collapsed edge at the new vertex `w`,
/// their pole staying put. Those faces' uses are noted in `parted`, for [`hand_over_poles`]. Where
/// none of `keep` has a use of it (a patch's own pole on a flat opening) the edge itself goes to `w`.
/// `pay` is told 1 before each edge, and its fins before they are read.
fn part_poles(
    draft: &mut Draft,
    poles: &[EdgeId],
    [v, w]: [VertexId; 2],
    keep: &[FaceId],
    edge: EdgeId,
    parted: &mut Parted,
    pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<(), LocalError> {
    let keep: BTreeSet<FaceId> = keep.iter().copied().collect();
    for &old in poles {
        pay(1)?;
        let fins = draft.edge(old).ok_or_else(|| absent(old.into()))?.fins();
        pay(fins.len())?;
        let (stay, go): (Vec<Fin>, Vec<Fin>) = fins.partition(|f| keep.contains(&f.face));
        if go.is_empty() {
            continue;
        }
        if stay.is_empty() {
            rewire(draft, v, w, Some(old))?;
            continue;
        }
        let pole = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [w, w]))?;
        draft
            .derive(pole, Origin::Edge(old))
            .map_err(|_| absent(edge.into()))?;
        for f in &go {
            parted.entry(f.face).or_default().insert(old, pole);
        }
        for (e, fins) in [(old, stay), (pole, go)] {
            draft.adjacency_mut(e).ok_or_else(|| absent(e.into()))?.fins = fins;
        }
    }
    Ok(())
}

/// Writes the uses `parted` names, each face's loops once however many of its collapsed edges part.
/// `pay` is told a face's loops and uses before its record is copied, and the uses again as they
/// are looked at, a few at a time.
fn hand_over_poles(
    draft: &mut Draft,
    parted: &Parted,
    pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<(), LocalError> {
    const AT_ONCE: usize = 64;
    for (&f, to) in parted {
        let loops = &(draft.face(f).ok_or_else(|| absent(f.into()))?.record()).loops;
        pay(loops.len())?;
        let uses = loops.iter().map(|l| l.uses.len()).sum();
        pay(uses)?;
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for some in (rec.loops.iter_mut()).flat_map(|l| l.uses.chunks_mut(AT_ONCE)) {
            pay(some.len())?;
            for u in some {
                if let Some(&pole) = to.get(&u.edge) {
                    u.edge = pole;
                }
            }
        }
    }
    Ok(())
}

/// Each mitre end's vertex, with the new vertex and the edge up the end there.
type Mitres = BTreeMap<VertexId, (VertexId, EdgeId)>;

fn build_one(
    draft: &mut Draft,
    s: &Step,
    mitres: &Mitres,
    pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<FaceId, LocalError> {
    match &s.kind {
        Kind::Open(ends, rails) => build_open(draft, s, ends, rails.as_ref(), mitres),
        Kind::Ring(r) => build_ring(draft, s, r, pay),
    }
}

/// The straight edge from `p` to `q` over the unit interval (`edge` names a failure).
fn segment(p: Point3, q: Point3, edge: EdgeId) -> Result<EdgeShape, LocalError> {
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(edge.into()))?;
    Ok(EdgeShape::Curve {
        curve: Curve::Line(Line::new(p, q - p).map_err(LocalDefect::Curve)?),
        interval: unit,
    })
}

/// Moves the second face's use of the step edge to `low`; the first face's and the
/// second's senses of the step edge.
fn hand_over(draft: &mut Draft, s: &Step, low: EdgeId) -> Result<(Sense, Sense), LocalError> {
    let [f0, f1] = s.faces;
    let mut first_sense = None;
    let mut second_sense = None;
    for (f, slot) in [(f0, &mut first_sense), (f1, &mut second_sense)] {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            if u.edge == s.edge {
                *slot = Some(u.sense);
                if f == f1 {
                    u.edge = low;
                }
            }
        }
    }
    match (first_sense, second_sense) {
        (Some(a), Some(b)) => Ok((a, b)),
        _ => Err(absent(s.edge.into())),
    }
}

/// Moves the step edge's fin on the second face to `low`, sense `s1`, once the wall is
/// made (its own fins came with it).
fn hand_over_fin(draft: &mut Draft, s: &Step, low: EdgeId, s1: Sense) -> Result<(), LocalError> {
    let f1 = s.faces[1];
    draft
        .adjacency_mut(s.edge)
        .ok_or_else(|| absent(s.edge.into()))?
        .fins
        .retain(|f| f.face != f1);
    draft
        .adjacency_mut(low)
        .ok_or_else(|| absent(low.into()))?
        .fins
        .insert(0, Fin::new(f1, s1));
    Ok(())
}

/// Writes a ring (module docs): the new vertex with the second face's own edges there,
/// the second rail in place of the second face's use of the edge, and the wall.
fn build_ring(
    draft: &mut Draft,
    s: &Step,
    r: &Ring,
    pay: &mut impl FnMut(usize) -> Result<(), LocalError>,
) -> Result<FaceId, LocalError> {
    let lineage = |_| absent(s.edge.into());
    let (high, low) = (r.high(), r.low());
    let w = draft.add_vertex(VertexRecord::new(low))?;
    draft.derive(w, Origin::Vertex(r.v)).map_err(lineage)?;
    for &x in &r.seconds {
        rewire(draft, r.v, w, Some(x))?;
    }
    let mut parted = Parted::new();
    let keep = &s.faces[..1];
    part_poles(draft, &r.poles, [r.v, w], keep, s.edge, &mut parted, pay)?;
    hand_over_poles(draft, &parted, pay)?;
    let rail = draft.add_edge(EdgeGeom::new(
        EdgeShape::Curve {
            curve: r.rails[1].clone(),
            interval: r.interval,
        },
        [w, w],
    ))?;
    draft.derive(rail, Origin::Edge(s.edge)).map_err(lineage)?;
    let (s0, s1) = hand_over(draft, s, rail)?;
    // The wall runs its two rails, which share one parametrisation, against each other: the
    // step edge against the first face's use (`s0` reversed) and the rail with `s0`. That is
    // against the second face's use too where the faces leave the edge on opposite sides
    // (`s1 = -s0`: a crease, or a round tangent to its plane), and still a band where they
    // leave it on one side, a cusp (`s1 = s0`: a ring groove whose tube touches the plane
    // along its crest, #32501's cove, row PF4581).
    // The wall's normal at the vertex: along the step edge as the wall runs it (against
    // the first face), its inside towards the new vertex on its left.
    let t = r.rails[0].jet::<1>(r.interval.min(), Approach::Above).d[0];
    let t = if s0 == Sense::Forward { -t } else { t };
    let normal = t.cross(low - high);
    let sides_of = draft
        .face(s.faces[0])
        .ok_or_else(|| absent(s.faces[0].into()))?
        .record()
        .sides;
    let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
    let use_of = |e: EdgeId, sense: Sense| EdgeUse::new(e, sense, placeholder.clone());
    let face = match r.wall {
        RingWall::Annulus(frame) => {
            let z = *frame.z();
            let z = if normal.dot(z) >= 0.0 { z } else { -z };
            let at =
                Frame::new(frame.origin(), z, *frame.x()).ok_or_else(|| absent(s.edge.into()))?;
            // The outer loop first: the larger rail.
            let step_loop = LoopRecord::new(vec![use_of(s.edge, s0.reversed())]);
            let rail_loop = LoopRecord::new(vec![use_of(rail, s0)]);
            let reach = |c: &Curve| c.point(r.interval.min()).distance(frame.origin());
            let loops = if reach(&r.rails[0]) > reach(&r.rails[1]) {
                vec![step_loop, rail_loop]
            } else {
                vec![rail_loop, step_loop]
            };
            draft.add_face(FaceRecord::new(
                Surface::Plane(Plane::new(at)),
                sides_of,
                loops,
            ))?
        }
        RingWall::Band(frame, radius) => {
            // The seam: a ruling from the vertex to the new one, at the period's start.
            let seam = draft.add_edge(EdgeGeom::new(segment(high, low, s.edge)?, [r.v, w]))?;
            draft.derive(seam, Origin::Vertex(r.v)).map_err(lineage)?;
            let out = high - frame.origin();
            let at =
                Frame::new(frame.origin(), *frame.z(), out).ok_or_else(|| absent(s.edge.into()))?;
            let sense = if out.dot(normal) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let band = Cylinder::new(at, radius, sense).map_err(LocalDefect::Surface)?;
            // The step edge round from the vertex, up the seam, the new rail round, and
            // down the seam.
            let uses = vec![
                use_of(s.edge, s0.reversed()),
                use_of(seam, Sense::Forward),
                use_of(rail, s0),
                use_of(seam, Sense::Reversed),
            ];
            draft.add_face(FaceRecord::new(
                Surface::Cylinder(band),
                sides_of,
                vec![LoopRecord::new(uses)],
            ))?
        }
        RingWall::Slid => {
            // The seam: a ruling from the vertex to the new one, at the period's start, as a
            // band's. The wall is the first rail slid onto the second ([`slid_wall`]), facing
            // the loop's normal.
            let seam = draft.add_edge(EdgeGeom::new(segment(high, low, s.edge)?, [r.v, w]))?;
            draft.derive(seam, Origin::Vertex(r.v)).map_err(lineage)?;
            let g0 = r.rails[0].jet::<1>(r.interval.min(), Approach::Above).d[0];
            let flip = g0.cross(low - high).dot(normal) < 0.0;
            let wall = slid_wall(&r.rails[0], r.interval, low - high, flip, s.edge)?;
            let uses = vec![
                use_of(s.edge, s0.reversed()),
                use_of(seam, Sense::Forward),
                use_of(rail, s0),
                use_of(seam, Sense::Reversed),
            ];
            draft.add_face(FaceRecord::new(wall, sides_of, vec![LoopRecord::new(uses)]))?
        }
        RingWall::Cone(frame, radius, half_angle) => {
            // The seam: a ruling from the vertex to the new one, at the period's start, as a
            // band's. The cone faces the loop's normal: its sense flips the normal, with the
            // half-angle negated to keep the same cone.
            let seam = draft.add_edge(EdgeGeom::new(segment(high, low, s.edge)?, [r.v, w]))?;
            draft.derive(seam, Origin::Vertex(r.v)).map_err(lineage)?;
            let out = high - frame.origin();
            let at =
                Frame::new(frame.origin(), *frame.z(), out).ok_or_else(|| absent(s.edge.into()))?;
            let cone =
                Cone::new(at, radius, half_angle, Sense::Forward).map_err(LocalDefect::Surface)?;
            let facing = cone
                .normal(Point2::new(0.0, 0.0))
                .is_some_and(|n| n.dot(normal) > 0.0);
            let cone = if facing {
                cone
            } else {
                Cone::new(at, radius, -half_angle, Sense::Reversed).map_err(LocalDefect::Surface)?
            };
            let uses = vec![
                use_of(s.edge, s0.reversed()),
                use_of(seam, Sense::Forward),
                use_of(rail, s0),
                use_of(seam, Sense::Reversed),
            ];
            draft.add_face(FaceRecord::new(
                Surface::Cone(cone),
                sides_of,
                vec![LoopRecord::new(uses)],
            ))?
        }
        RingWall::Ruled => {
            // The seam as a slid wall's; the wall the ruled net between the rails
            // ([`ruled_wall`]), facing the loop's normal.
            let seam = draft.add_edge(EdgeGeom::new(segment(high, low, s.edge)?, [r.v, w]))?;
            draft.derive(seam, Origin::Vertex(r.v)).map_err(lineage)?;
            let g0 = r.rails[0].jet::<1>(r.interval.min(), Approach::Above).d[0];
            let flip = g0.cross(low - high).dot(normal) < 0.0;
            let wall = ruled_wall([&r.rails[0], &r.rails[1]], flip, s.edge)?;
            let uses = vec![
                use_of(s.edge, s0.reversed()),
                use_of(seam, Sense::Forward),
                use_of(rail, s0),
                use_of(seam, Sense::Reversed),
            ];
            draft.add_face(FaceRecord::new(wall, sides_of, vec![LoopRecord::new(uses)]))?
        }
    };
    draft.derive(face, Origin::Edge(s.edge)).map_err(lineage)?;
    hand_over_fin(draft, s, rail, s1)?;
    Ok(face)
}

fn build_open(
    draft: &mut Draft,
    s: &Step,
    ends: &[End; 2],
    arc: Option<&Rails>,
    mitres: &Mitres,
) -> Result<FaceId, LocalError> {
    let lineage = |_| absent(s.edge.into());
    let line = |p: Point3, q: Point3| segment(p, q, s.edge);
    let [a, b] = ends;
    // The new vertices, with the second face's edges.
    let mut lows = [a.v; 2];
    for (w, x) in lows.iter_mut().zip(ends) {
        if let Some(&(made, _)) = x.mitre.and_then(|_| mitres.get(&x.v)) {
            *w = made;
            continue;
        }
        *w = draft.add_vertex(VertexRecord::new(x.low))?;
        draft.derive(*w, Origin::Vertex(x.v)).map_err(lineage)?;
        rewire(draft, x.v, *w, Some(x.second))?;
        for &m in &x.lowered {
            rewire(draft, x.v, *w, Some(m))?;
        }
    }
    // The second face's new edge, in place of its use of the step edge: the segment, or an
    // arc's second rail.
    let shape = if let Some(r) = arc {
        EdgeShape::Curve {
            curve: r.curves[1].clone(),
            interval: r.low,
        }
    } else {
        line(a.low, b.low)?
    };
    let low = draft.add_edge(EdgeGeom::new(shape, lows))?;
    draft.derive(low, Origin::Edge(s.edge)).map_err(lineage)?;
    let f0 = s.faces[0];
    let (s0, s1) = hand_over(draft, s, low)?;
    // The edges up each end's side.
    let mut ups = [s.edge; 2];
    for ((up, x), &w) in ups.iter_mut().zip(ends).zip(&lows) {
        if let Some(&(_, made)) = x.mitre.and_then(|_| mitres.get(&x.v)) {
            *up = made;
            continue;
        }
        let shape = match &x.up {
            Some(a) => EdgeShape::Curve {
                curve: a.conic.curve(),
                interval: a.interval,
            },
            None => line(x.high, x.low)?,
        };
        *up = draft.add_edge(EdgeGeom::new(shape, [x.v, w]))?;
        draft.derive(*up, Origin::Vertex(x.v)).map_err(lineage)?;
        let sense = place(draft, x.side, x.between, *up, x.v)?;
        draft
            .adjacency_mut(*up)
            .ok_or_else(|| absent((*up).into()))?
            .fins
            .push(Fin::new(x.side, sense));
    }
    let [up0, up1] = ups;
    // The wall's loop runs against the first face along the step edge, against the second
    // along the new edge, and against each side up its edge.
    let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
    let (uses, corners) = if s0 == Sense::Forward {
        // the step edge v1 -> v0, up v0 -> w0, the new edge w0 -> w1, down w1 -> v1
        (
            [
                (s.edge, Sense::Reversed),
                (up0, Sense::Forward),
                (low, Sense::Forward),
                (up1, Sense::Reversed),
            ],
            [b.high, a.high, a.low, b.low],
        )
    } else {
        // the step edge v0 -> v1, up v1 -> w1, the new edge w1 -> w0, down w0 -> v0
        (
            [
                (s.edge, Sense::Forward),
                (up1, Sense::Forward),
                (low, Sense::Reversed),
                (up0, Sense::Reversed),
            ],
            [a.high, b.high, b.low, a.low],
        )
    };
    let sides_of = draft
        .face(f0)
        .ok_or_else(|| absent(f0.into()))?
        .record()
        .sides;
    let surface = if let Some(r) = arc {
        arc_wall(r, a, s0, s.edge)?
    } else {
        // The wall's normal, from its loop (the corners in loop order, about the front).
        let [c0, c1, c2, _] = corners;
        let normal = (c1 - c0).cross(c2 - c1);
        let frame = Frame::new(c0, normal, c1 - c0).ok_or_else(|| absent(s.edge.into()))?;
        Surface::Plane(Plane::new(frame))
    };
    let face = draft.add_face(FaceRecord::new(
        surface,
        sides_of,
        vec![LoopRecord::new(
            uses.iter()
                .map(|&(e, sense)| EdgeUse::new(e, sense, placeholder.clone()))
                .collect(),
        )],
    ))?;
    draft.derive(face, Origin::Edge(s.edge)).map_err(lineage)?;
    // The fins (the wall's own came with it): the step edge leaves the second face, and the
    // new edge has the second face's.
    hand_over_fin(draft, s, low, s1)?;
    Ok(face)
}

/// An arc step's wall (module docs): the cylinder of the rails' radius about their axis, its
/// seam opposite the arc's middle, facing out of the wall's loop. At the first end `a` the
/// loop runs along the step edge (against it where the first face runs it forward, sense
/// `s0`) and then up the end, so its normal there is that direction crossed with the way up,
/// as a ring's ([`build_ring`]).
fn arc_wall(r: &Rails, a: &End, s0: Sense, edge: EdgeId) -> Result<Surface, LocalError> {
    let [rail, _] = &r.curves;
    // A NURBS arc's rails run over the edge's interval, `a` at its start ([`nurbs_rails`]);
    // its wall is the ruled net between them, facing the loop's normal ([`ruled_wall`]).
    if let Curve::Nurbs(_) = rail {
        let g = rail.jet::<1>(r.high.min(), Approach::Above).d[0];
        let t = if s0 == Sense::Forward { -g } else { g };
        let flip = g.cross(a.low - a.high).dot(t.cross(a.low - a.high)) < 0.0;
        return ruled_wall([&r.curves[0], &r.curves[1]], flip, edge);
    }
    let g = rail.jet::<1>(angle(rail, a.high), Approach::Above).d[0];
    let t = if s0 == Sense::Forward { -g } else { g };
    let normal = t.cross(a.low - a.high);
    // An ellipse's wall: the first rail slid onto the second, over both rails' intervals,
    // facing the loop's normal ([`slid_wall`]).
    // Rails of one plane and different radii (an arc between pieces of one cylinder): the
    // plane annulus sector between them, facing the loop's normal.
    if let [Curve::Circle(h), Curve::Circle(l)] = &r.curves
        && h.radius() != l.radius()
        && (l.frame().origin() - h.frame().origin())
            .dot(*h.frame().z())
            .abs()
            <= f64::EPSILON * (1.0 + h.radius().mm())
    {
        let z = *h.frame().z();
        let z = if normal.dot(z) >= 0.0 { z } else { -z };
        let frame =
            Frame::new(h.frame().origin(), z, *h.frame().x()).ok_or_else(|| absent(edge.into()))?;
        return Ok(Surface::Plane(Plane::new(frame)));
    }
    let Curve::Circle(high) = rail else {
        let flip = g.cross(a.low - a.high).dot(normal) < 0.0;
        return slid_wall(rail, r.high.union(r.low), a.low - a.high, flip, edge);
    };
    let o = high.frame().origin();
    let z = *high.frame().z();
    let foot = |p: Point3| o + z * (p - o).dot(z);
    let out = a.high - foot(a.high);
    // The seam: on the far side of the axis from the arc's middle.
    let mid = high.point(0.5 * (r.low.min() + r.low.max()));
    let seam = foot(mid) - mid;
    let frame = Frame::new(o, z, seam).ok_or_else(|| absent(edge.into()))?;
    // Coaxial rails at two heights and radii (an arc between pieces of one cone): the cone
    // through them, facing the loop's normal at the end, its sense flipping the normal with
    // the half-angle negated to keep the same cone (as a ring's, [`build_ring`]).
    if let [_, Curve::Circle(low)] = &r.curves {
        let dh = (low.frame().origin() - o).dot(z);
        let dr = low.radius().mm() - high.radius().mm();
        if dh.abs() > f64::EPSILON * (1.0 + high.radius().mm()) && dr != 0.0 {
            let half = scx_num::fmath::atan(dr / dh);
            let u = scx_num::fmath::atan2(out.dot(*frame.y()), out.dot(*frame.x()));
            let cone = Cone::new(frame, high.radius(), half, Sense::Forward)
                .map_err(LocalDefect::Surface)?;
            let facing = cone
                .normal(Point2::new(u, 0.0))
                .is_some_and(|n| n.dot(normal) > 0.0);
            let cone = if facing {
                cone
            } else {
                Cone::new(frame, high.radius(), -half, Sense::Reversed)
                    .map_err(LocalDefect::Surface)?
            };
            return Ok(Surface::Cone(cone));
        }
    }
    let sense = if out.dot(normal) > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Cylinder::new(frame, high.radius(), sense)
        .map(Surface::Cylinder)
        .map_err(|e| LocalDefect::Surface(e).into())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;

    use scx_brep::{RegionId, ShellRecord};
    use scx_num::budget::{Budget, Stop};

    const TOL: f64 = 1e-5;

    /// A pyramid on `n` corners, its tip at 10 up, and the tip.
    fn pyramid(n: usize) -> (Brep, VertexId) {
        let mut points = vec![Point3::new(0.0, 0.0, 10.0)];
        let mut rings = vec![(1..=n).rev().collect::<Vec<_>>()];
        for i in 0..n {
            let a = core::f64::consts::TAU * i as f64 / n as f64;
            let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
            points.push(Point3::new(20.0 * c, 20.0 * s, 0.0));
            rings.push(vec![1 + i, 1 + (i + 1) % n, 0]);
        }
        let doc = scx_brep::Document::default();
        let mut cx = scx_brep::op::PlainCx::new();
        let body = scx_make::polyhedron(&points, &rings, &mut cx.cx(&doc))
            .unwrap()
            .body;
        let tip = (body.vertices())
            .find(|v| v.point().z > 9.0)
            .map(scx_brep::Vertex::id)
            .unwrap();
        (body, tip)
    }

    /// What [`Work::rev_arc_step`] makes at the tip of a [`pyramid`] whose face `open` a shell opens,
    /// `e` one of its two edges there, each of its edges given rails up from it: `None` for no step,
    /// else the pole, if any, its end there takes to the new vertex.
    fn pole_taken(body: &Brep, tip: VertexId, e: EdgeId, open: FaceId) -> Option<Vec<EdgeId>> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = crate::replace::reach_extent_tests::beside_open(
            body,
            BTreeMap::new(),
            open,
            &mut budget,
            &stop,
        );
        let up = scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, 0.5));
        for u in body.face(open).unwrap().uses() {
            let edge = u.edge();
            // a pole of the opening's own has no rails
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            let wall = edge.fins().map(|f| f.face).find(|&f| f != open).unwrap();
            let rail = |by| Lift::Radial(by, curve.clone());
            let arc = RevArc {
                faces: [open, wall],
                interval: *interval,
                rails: [rail(scx_num::math::Affine::IDENTITY), rail(up)],
            };
            work.moves.slid.insert(edge.id(), arc);
        }
        let Kind::Open(ends, _) = work.rev_arc_step(e, false).unwrap()?.kind else {
            panic!("an open edge's step")
        };
        let end = ends.iter().find(|x| x.v == tip).unwrap();
        Some(end.poles.clone())
    }

    /// The pole a flat opening's step takes to the new vertex is the one of the patch between the two
    /// walls there. Another face's, or two, decline; so do two balls standing on the tip, whichever
    /// of their edges come first there: their second seam ends the read, maybe before their poles.
    #[test]
    fn a_step_takes_the_patchs_pole_or_none() {
        let (body, tip) = pyramid(4);
        let e = body.vertex(tip).unwrap().edges().next().unwrap();
        let (e, open) = (e.id(), e.fins().next().unwrap().face);
        assert_eq!(pole_taken(&body, tip, e, open), Some(Vec::new()));
        let doc = scx_brep::Document::default();
        // the faces round the tip, and the one across from the opening
        let round: Vec<FaceId> = (body.faces())
            .filter(|f| f.uses().any(|u| u.edge().ends().contains(&tip)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(round.len(), 4);
        let rim: BTreeSet<EdgeId> = (body.face(open).unwrap().uses())
            .map(|u| u.edge().id())
            .collect();
        let patch = round
            .iter()
            .copied()
            .find(|&f| {
                f != open && (body.face(f).unwrap().uses()).all(|u| !rim.contains(&u.edge().id()))
            })
            .unwrap();
        let poled = |on: &[FaceId]| {
            let mut draft = body.edit();
            let mut poles = Vec::new();
            for &f in on {
                let pole = draft
                    .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [tip, tip]))
                    .unwrap();
                let from = (body.face(f).unwrap().uses())
                    .position(|u| u.start().id() == tip)
                    .unwrap();
                let u = body.face(f).unwrap().uses().nth(from).unwrap();
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    panic!("a pcurve")
                };
                let uv = if u.sense() == Sense::Forward {
                    curve.point(interval.min())
                } else {
                    curve.point(interval.max())
                };
                let point = EdgeUse::new(pole, Sense::Forward, UseGeom::Point(uv));
                draft.face_mut(f).unwrap().loops[0].uses.insert(from, point);
                (draft.adjacency_mut(pole).unwrap().fins).push(Fin::new(f, Sense::Forward));
                poles.push(pole);
            }
            (draft.finish(&doc).unwrap().0, poles)
        };
        let (one, poles) = poled(&[patch]);
        assert_eq!(pole_taken(&one, tip, e, open), Some(poles));
        for &f in &round {
            if f != patch {
                assert_eq!(pole_taken(&poled(&[f]).0, tip, e, open), None);
                assert_eq!(pole_taken(&poled(&[f, patch]).0, tip, e, open), None);
                assert_eq!(pole_taken(&poled(&[patch, f]).0, tip, e, open), None);
            }
        }
        for seams_first in [true, false] {
            let body = balls_on(&body, tip, seams_first);
            assert_eq!(pole_taken(&body, tip, e, open), None, "{seams_first}");
        }
        // A ball's corner is read past every ball's seam to all that is there, in either order.
        for seams_first in [true, false] {
            let body = balls_on(&body, tip, seams_first);
            let at = star(&body, e, tip, true, |_| Ok(())).unwrap();
            assert_eq!((at.rest.len(), at.own.len(), at.poles.len()), (3, 2, 2));
            assert!(!at.cut);
        }
    }

    /// `body` with two balls, of 1 and 2, standing on its vertex `tip` as sheets, their seams or their
    /// poles there added first.
    fn balls_on(body: &Brep, tip: VertexId, seams_first: bool) -> Brep {
        let doc = scx_brep::Document::default();
        let at = body.vertex(tip).unwrap().point();
        let mut draft = body.edit();
        let balls = [
            (1.0, Vec3::new(1.0, 0.0, 0.0)),
            (2.0, Vec3::new(0.0, 1.0, 0.0)),
        ]
        .map(|(r, x)| {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let frame = Frame::new(at + up * r, up, x).unwrap();
            let mut cx = scx_brep::op::PlainCx::new();
            scx_make::sphere(&frame, Length::from_mm(r), &mut cx.cx(&doc))
                .unwrap()
                .body
        });
        // each ball's south vertex is the tip
        let ends = balls.each_ref().map(|b| {
            b.vertices()
                .map(|v| {
                    let south = v.point().z < at.z + 0.5;
                    let to = if south {
                        tip
                    } else {
                        draft.add_vertex(v.record().clone()).unwrap()
                    };
                    (v.id(), to)
                })
                .collect::<BTreeMap<_, _>>()
        });
        let mut edges = [BTreeMap::new(), BTreeMap::new()];
        for seams in [seams_first, !seams_first] {
            for (i, b) in balls.iter().enumerate() {
                for x in b.edges() {
                    if matches!(x.geometry().shape, EdgeShape::Curve { .. }) == seams {
                        let to = x.geometry().ends.map(|v| ends[i][&v]);
                        let geom = EdgeGeom::new(x.geometry().shape.clone(), to);
                        edges[i].insert(x.id(), draft.add_edge(geom).unwrap());
                    }
                }
            }
        }
        for (b, edges) in balls.iter().zip(&edges) {
            let shell = draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .unwrap();
            for f in b.faces() {
                let mut loops = f.record().loops.clone();
                for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
                    u.edge = edges[&u.edge];
                }
                let face = FaceRecord::new(f.surface().clone(), [shell; 2], loops);
                draft.add_face(face).unwrap();
            }
        }
        draft.finish(&doc).unwrap().0
    }

    /// A corner is read no further than an end of a step can go, however many edges meet there, and
    /// each edge and fin is paid before it is read: a grant one short, or a stop on the way, ends
    /// the read there and gives no answer.
    #[test]
    fn a_crowded_corner_is_paid_as_it_is_read() {
        let kinds = [(false, Star::MOST), (true, Star::MOST_ON_BALL)];
        let sizes = [3_usize, 4, 64, 256];
        for (n, (balls, most)) in sizes.into_iter().flat_map(|n| kinds.map(|k| (n, k))) {
            let (body, tip) = pyramid(n);
            let e = body.vertex(tip).unwrap().edges().next().unwrap().id();
            let read = |grant: usize, end: LocalError| {
                let mut paid = 0;
                let at = star(&body, e, tip, balls, |k| {
                    paid += k;
                    if paid > grant {
                        Err(end.clone())
                    } else {
                        Ok(())
                    }
                });
                (at.map(|at| (at.rest.len(), at.own.len())), paid)
            };
            let (at, whole) = read(usize::MAX, LocalError::Stopped);
            assert_eq!(at, Ok(((n - 1).min(most), 0)), "{n}");
            // the step's own edge, and at most four more, or sixteen, with two fins each
            assert_eq!(whole, 1 + 3 * (n - 1).min(most), "{n}");
            assert_eq!(read(whole, LocalError::Stopped).1, whole);
            for grant in 0..whole {
                let (at, paid) = read(grant, LocalError::Stopped);
                assert_eq!((at, paid), (Err(LocalError::Stopped), grant + 1), "{n}");
            }
        }
    }

    /// The quarters of a ball cut along two planes through its poles, one moved: both its arcs step,
    /// one run of pieces at each pole. What the ends cost is paid before they are read: a grant one
    /// unit short or any shorter runs out, and a stop is heard.
    #[test]
    fn the_runs_round_a_cut_balls_pole_are_paid() {
        let doc = scx_brep::Document::default();
        let mut cx = scx_brep::op::PlainCx::new();
        let mut body = scx_make::sphere(&Frame::WORLD, Length::from_mm(10.0), &mut cx.cx(&doc))
            .unwrap()
            .body;
        for (n, x) in [(Vec3::X, Vec3::Y), (Vec3::Y, Vec3::X)] {
            let cut = Frame::new(Point3::ORIGIN, n, x).unwrap();
            let cut = Surface::Plane(Plane::new(cut));
            let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            let tools = [scx_boolean::Tool::Surface(&cut)];
            body = scx_boolean::split_faces(&body, &faces, &tools, &mut cx.cx(&doc))
                .unwrap()
                .body;
        }
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let &[moved, .., still] = &faces[..] else {
            panic!("four quarters")
        };
        let arcs: BTreeSet<EdgeId> = (body.face(moved).unwrap().uses())
            .map(|u| u.edge().id())
            .collect();
        let steps = |budget: &mut Budget, stop: &Stop| {
            let grown = Sphere::new(Frame::WORLD, Length::from_mm(10.5), Sense::Forward).unwrap();
            let new = BTreeMap::from([(moved, Surface::Sphere(grown))]);
            crate::replace::reach_extent_tests::beside_open(&body, new, still, budget, stop)
                .steps(&arcs)
                .map(|steps| steps.len())
        };
        let mut budget = Budget::unlimited();
        assert_eq!(steps(&mut budget, &Stop::new()), Ok(2));
        let paid = budget.charged();
        assert!(paid > 0);
        assert_eq!(steps(&mut Budget::new(paid), &Stop::new()), Ok(2));
        for grant in 0..paid {
            let short = steps(&mut Budget::new(grant), &Stop::new()).unwrap_err();
            assert_eq!(
                short.kind(),
                scx_num::error::ErrorKind::Exhausted,
                "{grant}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let stopped = steps(&mut Budget::unlimited(), &stop);
        assert_eq!(stopped, Err(LocalError::Stopped));
    }

    /// `body` cut by the plane through `at` square to `n` and its seams taken out, so its two pieces
    /// meet along the cut alone, with `many` collapsed edges in each piece's loop at `at`, the same
    /// for both, in place of those that were there.
    fn cut_at_its_tip(body: &Brep, at: Point3, n: Vec3, many: usize) -> (Brep, Vec<EdgeId>) {
        let doc = scx_brep::Document::default();
        let mut cx = scx_brep::op::PlainCx::new();
        let beside = Vec3::new(1.0, 2.0, 0.0);
        let cut = Surface::Plane(Plane::new(Frame::new(at, n, beside).unwrap()));
        let curved = |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(_));
        let faces: Vec<FaceId> = (body.faces().filter(curved))
            .map(scx_brep::Face::id)
            .collect();
        let tools = [scx_boolean::Tool::Surface(&cut)];
        let body = scx_boolean::split_faces(body, &faces, &tools, &mut cx.cx(&doc))
            .unwrap()
            .body;
        let cuts: BTreeSet<EdgeId> = (body.edges())
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => [0.3, 0.6].into_iter().all(|s| {
                    let p = curve.point(interval.min() + s * interval.length());
                    (p - at).dot(n).abs() < 1e-9
                }),
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        let mut draft = body.edit();
        draft.heal(&cuts, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;

        let tip = (body.vertices().find(|v| v.point().distance(at) < 1e-9))
            .unwrap()
            .id();
        let old: BTreeSet<EdgeId> = (body.vertex(tip).unwrap().edges())
            .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        let mut draft = body.edit();
        let poles: Vec<EdgeId> = (0..many)
            .map(|_| {
                let shape = EdgeShape::Collapsed;
                draft.add_edge(EdgeGeom::new(shape, [tip; 2])).unwrap()
            })
            .collect();
        let mut turned = false;
        for f in body.faces().filter(curved) {
            let edit = |f: &mut FaceRecord| {
                for l in &mut f.loops {
                    // (a healed seam may leave the tip two uses: the first takes all parts but one)
                    let met = l.uses.iter().filter(|u| old.contains(&u.edge)).count();
                    let (mut uses, mut done) = (Vec::new(), 0);
                    for u in &l.uses {
                        if !old.contains(&u.edge) {
                            uses.push(u.clone());
                            continue;
                        }
                        // the pole's line in equal parts, in the loop's order
                        let UseGeom::Pcurve { curve, interval } = &u.geom else {
                            panic!("a line along the pole")
                        };
                        let parts = if done == 0 { many + 1 - met } else { 1 };
                        let at =
                            |i: usize| interval.min() + interval.length() * i as f64 / parts as f64;
                        for k in 0..parts {
                            let i = if u.sense == Sense::Forward {
                                k
                            } else {
                                parts - 1 - k
                            };
                            let geom = UseGeom::Pcurve {
                                curve: curve.clone(),
                                interval: Extent1d::new(at(i), at(i + 1)).unwrap(),
                            };
                            let pole = poles[if turned { many - 1 - done } else { done }];
                            uses.push(EdgeUse::new(pole, u.sense, geom));
                            done += 1;
                        }
                    }
                    assert!(done == many || done == 0, "{done} of {many}");
                    l.uses = uses;
                }
            };
            draft.edit_face(f.id(), edit).unwrap();
            turned = true;
        }
        for e in old {
            draft.remove_edge(e).unwrap();
        }
        (draft.finish(&doc).unwrap().0, poles)
    }

    /// Half a cone at its apex, and a ball cut by a circle through one pole, each with `n` collapsed
    /// edges both pieces use there: one piece moved, its steps found and written. Each edge is read
    /// once and each loop rewritten once, so four times the edges are four times the work. A grant
    /// one unit short or any shorter runs out, and a stop is heard wherever it comes, between two
    /// runs of one loop's uses too.
    #[test]
    fn a_pole_of_many_edges_parts_in_one_pass() {
        let doc = scx_brep::Document::default();
        let mut cx = scx_brep::op::PlainCx::new();
        let mm = Length::from_mm;
        let cone = scx_make::cone(&Frame::WORLD, [mm(6.0), mm(0.0)], mm(8.0), &mut cx.cx(&doc));
        let ball = scx_make::sphere(&Frame::WORLD, mm(10.0), &mut cx.cx(&doc));
        let ball = ball.unwrap().body;
        let top = Point3::new(0.0, 0.0, 10.0);
        // (across the seam the circle is two arcs, away from it one closed edge: a ring)
        let [arcs, ring] = [1.0, -1.0].map(|x| Vec3::new(x, 0.0, 1.0));
        let parts = [
            (cone.unwrap().body, Point3::new(0.0, 0.0, 8.0), Vec3::Y, 2),
            (ball.clone(), top, arcs, 2),
            (ball, top, ring, 1),
        ];
        for ((whole, at, n, steps), side) in parts.iter().flat_map(|p| [0, 1].map(|i| (p, i))) {
            let found = [64_usize, 256, 1024].map(|many| {
                let (body, poles) = cut_at_its_tip(whole, *at, *n, many);
                let pieces: Vec<_> = (body.faces())
                    .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
                    .collect();
                assert_eq!(pieces.len(), 2);
                let (moved, still) = (pieces[side], pieces[1 - side]);
                let grown = match moved.surface() {
                    Surface::Cone(c) => {
                        let r = mm(c.radius().mm() + 0.625);
                        let c = Cone::new(*c.frame(), r, c.half_angle(), c.sense());
                        Surface::Cone(c.unwrap())
                    }
                    Surface::Sphere(s) => {
                        Surface::Sphere(Sphere::new(*s.frame(), mm(10.5), s.sense()).unwrap())
                    }
                    _ => panic!("a cone or a ball"),
                };
                let cuts: BTreeSet<EdgeId> = (moved.uses().map(|u| u.edge().id()))
                    .filter(|e| still.uses().any(|u| u.edge().id() == *e))
                    .collect();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let new = BTreeMap::from([(moved.id(), grown)]);
                let none = (body.faces().map(scx_brep::Face::id))
                    .find(|f| *f != moved.id() && *f != still.id())
                    .unwrap_or_else(|| still.id());
                let at = crate::replace::reach_extent_tests::beside_open(
                    &body,
                    new,
                    none,
                    &mut budget,
                    &stop,
                )
                .steps(&cuts)
                .unwrap();
                assert_eq!(at.len(), *steps, "{many}");
                let rings = at.iter().filter(|s| matches!(s.kind, Kind::Ring(_)));
                assert_eq!(rings.count(), usize::from(*steps == 1));
                let read = budget.charged();

                let write = |grant: usize, halt: usize, end: LocalError| {
                    let (mut draft, mut paid, mut asked) = (body.edit(), 0, 0);
                    let done = build(&mut draft, &at, |k| {
                        (paid, asked) = (paid + k, asked + 1);
                        if paid > grant || asked > halt {
                            Err(end.clone())
                        } else {
                            Ok(())
                        }
                    });
                    (done.map(|_| draft), paid, asked)
                };
                let all = usize::MAX;
                let (draft, paid, asked) = write(all, all, LocalError::Stopped);
                let draft = draft.unwrap();
                // one piece keeps the poles, the other has as many new ones, each with one fin and both
                // ends at the new vertex
                let on = |f: FaceId| -> BTreeSet<EdgeId> {
                    let uses = (draft.face(f).unwrap().record().loops.iter()).flat_map(|l| &l.uses);
                    uses.map(|u| u.edge)
                        .filter(|e| {
                            let shape = &draft.edge(*e).unwrap().geometry().shape;
                            matches!(shape, EdgeShape::Collapsed)
                                && (body.edge(*e).is_none() || poles.contains(e))
                        })
                        .collect()
                };
                let has = [moved.id(), still.id()].map(|f| (f, on(f)));
                let known: BTreeSet<EdgeId> = poles.iter().copied().collect();
                assert_eq!(has.iter().filter(|(_, on)| *on == known).count(), 1);
                assert!(has[0].1.is_disjoint(&has[1].1));
                let mut ends = BTreeSet::new();
                for (f, on) in &has {
                    assert_eq!(on.len(), many);
                    for e in on {
                        let e = draft.edge(*e).unwrap();
                        let fins: Vec<FaceId> = e.fins().map(|x| x.face).collect();
                        assert_eq!(fins, [*f], "{many} on {:?}", moved.surface());
                        let [v, w] = e.geometry().ends;
                        assert_eq!(v, w);
                        ends.insert(v);
                    }
                }
                assert_eq!(ends.len(), 2);

                // (each ask for the fewest edges; the last is inside the second loop's uses)
                let apart = if many == 64 { 1 } else { 97 };
                for halt in (0..asked).step_by(apart).chain([asked - 1]) {
                    let stopped = write(all, halt, LocalError::Stopped);
                    assert_eq!(stopped.0.map(|_| ()), Err(LocalError::Stopped), "{halt}");
                }
                assert!(write(paid, all, LocalError::Stopped).0.is_ok());
                for grant in (0..paid).step_by(97).chain([paid - 1]) {
                    let mut budget = Budget::new(grant as u64);
                    let pay = |k| crate::merge::pay(&mut budget, &stop, k);
                    let short = build(&mut body.edit(), &at, pay).unwrap_err();
                    assert_eq!(short.kind(), scx_num::error::ErrorKind::Exhausted);
                }
                // (past the last edge: the loop's uses in runs of 64)
                assert!(asked > 2 * many + many / 64, "{asked}");
                [read, paid as u64]
            });
            for i in [0, 1] {
                let [a, b, c] = found.map(|x| x[i]);
                // a straight line in the number of edges: 192 more, then four times as many more
                assert_eq!(c - b, 4 * (b - a), "{found:?}");
                assert!(b - a <= 192 * 30, "{found:?}");
            }
        }
    }

    /// A circle of 12 and two ellipses, each run both ways, about `o` in a frame turned `turn` in
    /// the world's XY plane.
    fn conics(o: Point3, turn: f64) -> Vec<Conic> {
        let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
        let frame = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(c, s, 0.0)).unwrap();
        let mm = Length::from_mm;
        [Sense::Forward, Sense::Reversed]
            .into_iter()
            .flat_map(|sense| {
                [
                    Conic::Circle(Circle::new(frame, mm(12.0), sense).unwrap()),
                    Conic::Ellipse(Ellipse::new(frame, mm(12.0), mm(7.0), sense).unwrap()),
                    Conic::Ellipse(Ellipse::new(frame, mm(3.0), mm(20.0), sense).unwrap()),
                ]
            })
            .collect()
    }

    /// The reach of `c` along the unit `n`, its axes read in the world.
    fn reach(c: Conic, n: Vec3) -> f64 {
        let (f, [a, b]) = c.axes();
        let (x, y) = (f.x().dot(n) * a, f.y().dot(n) * b);
        sqrt(x * x + y * y)
    }

    /// Asks the arc from the plane at the middle to the one `h` up, `old` on the side `way`.
    fn asked(c: Conic, n: Vec3, h: f64, way: f64) -> Option<(UpArc, [Point3; 2])> {
        let (f, _) = c.axes();
        let o = f.origin();
        let old = o + n.cross(Vec3::new(0.0, 0.0, 1.0)) * (way * 2.0);
        arc_between(c, [(o, n), (o + n * h, n)], old, TOL)
    }

    /// Near the highest and the lowest point, by the origin and far from it: a plane past the
    /// point, at it or within the tolerance under it gives no arc. One clear of it gives the arc
    /// between the planes, on the old vertex's side.
    #[test]
    fn a_plane_near_the_crown_cuts_an_arc_only_where_it_is_clear_of_it() {
        let n = Vec3::new(0.6, 0.8, 0.0);
        for far in [
            0.0,
            1e3,
            f64::from(1 << 24),
            f64::from(1 << 25),
            f64::from(1 << 26),
        ] {
            for turn in [0.0, 0.7, 2.2, 4.0] {
                for c in conics(Point3::new(far, far, 0.0), turn) {
                    let r = reach(c, n);
                    for (up, way) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                        for past in [1e-3, 1e-5, 1.5e-9, 0.0, -1.5e-9, -1e-8, -9e-6] {
                            let made = asked(c, n, up * (r + past), way);
                            assert!(made.is_none(), "{c:?} by {past}, side {way}: {made:?}");
                        }
                        for under in [2e-5, 1e-3, 1.0] {
                            let h = up * (r - under);
                            let (arc, ends) = asked(c, n, h, way).unwrap();
                            let o = c.axes().0.origin();
                            let sideways = n.cross(Vec3::new(0.0, 0.0, 1.0)) * way;
                            for (p, want) in ends.into_iter().zip([0.0, h]) {
                                assert!(((p - o).dot(n) - want).abs() < 2e-7, "{c:?} {under}");
                            }
                            let curve = arc.conic.curve();
                            let at = |s: f64| {
                                curve.point(arc.interval.min() + s * arc.interval.length())
                            };
                            assert!(at(0.0).distance(ends[0]) < 1e-7, "{c:?} {under}");
                            assert!(at(1.0).distance(ends[1]) < 1e-7, "{c:?} {under}");
                            // it rises or falls all the way: no crown between the ends
                            let mut last = 0.0;
                            for i in 1..=16 {
                                let now = (at(f64::from(i) / 16.0) - o).dot(n) * up;
                                assert!(now > last, "{c:?} {under}: {now} after {last}");
                                last = now;
                            }
                            // on the side of the crown the old vertex is on
                            assert!((ends[0] - o).dot(sideways) > 1.0, "{c:?} {under}");
                            assert!(arc.interval.length() < core::f64::consts::PI);
                        }
                    }
                }
            }
        }
    }

    /// The review's own miss: 12 + 0.6 u the radius, 12 + 0.8 u the second plane's height, `u` the
    /// last place of a coordinate of 2^24 to 2^26.
    #[test]
    fn a_plane_a_rounding_above_a_far_circle_misses_it() {
        for far in [1 << 24, 1 << 25, 1 << 26].map(f64::from) {
            let u = far * f64::EPSILON;
            let o = Point3::new(far, far, 0.0);
            let r = 12.0 + 0.6 * u;
            let frame = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let c = Conic::Circle(circle);
            let n = Vec3::new(0.6, 0.8, 0.0);
            let planes = [(o, n), (Point3::new(far, far + 15.0 + u, 0.0), n)];
            let old = o + Vec3::new(r, 0.0, 0.0);
            assert!(arc_between(c, planes, old, TOL).is_none(), "{far}");
        }
    }

    /// Two planes parallel only within the tolerance over the step, the second's normal turned
    /// round: each corner is on its own plane.
    #[test]
    fn each_corner_stands_on_its_own_plane() {
        let o = Point3::new(5.0, -3.0, 2.0);
        for c in conics(o, 0.4) {
            let n = Vec3::new(0.6, 0.8, 0.0);
            let tilt = Vec3::new(0.8, -0.6, 0.0) * 1e-6;
            // the point the plane is held by stands far along it, so the tilt counts
            let q = o + n * 2.0 + Vec3::new(0.8, -0.6, 0.0) * 1e3;
            let planes = [(o, n), (q, -(n + tilt))];
            let old = o + Vec3::new(0.8, -0.6, 0.0) * 2.0;
            let (_, ends) = arc_between(c, planes, old, TOL).unwrap();
            for (p, (q, m)) in ends.into_iter().zip(planes) {
                assert!((p - q).dot(*m.normalized().unwrap()).abs() < 1e-9, "{c:?}");
            }
        }
    }
}
