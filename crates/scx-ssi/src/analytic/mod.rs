// Written for solidcorex. Apache-2.0.
//! The closed-form intersections (research 63 §5): the answer types, the pair dispatch and
//! the plane sections (63 SS5).
//!
//! # The answer
//!
//! [`Intersection`] is where two surfaces meet within their extents: [`Intersection::Empty`],
//! [`Intersection::Coincident`] (one surface, over the pieces of the patches' overlap, each a
//! polygon in both surfaces' uv),
//! [`Intersection::Pieces`], the curves and isolated points, or [`Intersection::Mixed`],
//! coincident pieces with curves and points elsewhere (an extrusion partly in a plane). Each [`IntersectionCurve`] is one
//! connected piece: an exact [`Curve`] kind (a line, a circle, an ellipse, a parabola, a
//! hyperbola's branch, or a rational quartic NURBS for a nodal pair's lobe) and the span of its parameter inside both extents. A curve runs along `n_a x n_b`, the first surface's
//! normal across the second's (each with its sense); where the surfaces are tangent along
//! it that product vanishes, and the direction is the construction's (fixed for a given
//! input).
//!
//! # The pairs
//!
//! [`intersect`] puts the pair in order (a plane second when there is one) and answers:
//!
//! - a plane against a plane, cylinder, cone, sphere or torus: [`section_by_plane`];
//! - two spheres, or two of cylinder, cone, sphere and torus on one axis: circles about the
//!   axis (the coaxial sections below);
//! - two cylinders with parallel axes, a cone and a cone or cylinder with parallel axes
//!   touching or apart, two cones with parallel axes whose walls slope alike, and two
//!   cylinders or cones sharing an inscribed
//!   sphere (Miller-Goldman, two cylinders of one radius whose axes meet among them), and two
//!   cones sharing an apex (generators through it): the off-axis pairs below (research 73
//!   §4.2);
//! - two nearly equal cylinders whose axes are not parallel: their section as proved cubics
//!   (`crossing.rs`, row PF7179);
//! - a cone and a cylinder sharing a generator (the cylinder's axis along it, its radius the
//!   generator's distance), where the rest of their quartic, a cubic, misses both extents:
//!   the generator (`generator.rs`, row PF1996);
//! - a sphere and a cylinder or ring torus off its axis, where they touch or stand apart:
//!   the touch point or nothing (the off-axis pairs below, BO22);
//! - a ring torus and a cylinder outside it, touching or apart: the touch points, or nothing
//!   (`ring_rod.rs`, row PF5039);
//! - a ring torus and a cylinder with parallel axes, their extents on opposite sides of the
//!   plane through both axes: the points where the cylinder's rulings meet the torus's
//!   meridians on that plane (`mirrored.rs`, row PF1586);
//! - a sphere and a cylinder through its centre with the sphere's radius more than the
//!   cylinder's and tangent to it (Viviani's curve), and two cylinders of unequal radii at
//!   right angles, internally tangent (the tangent tee): the nodal pairs, two exact rational
//!   quartic lobes through the node by projection from it (research 74 §82);
//! - a sphere and a cylinder a rounding off touching inside it at one point, for a caller that
//!   asks [`near_node`]: the lobes of the pair that touches, outside a ball about the touch
//!   (`nodal.rs`, row PF10173);
//! - a ring torus and a plane touching its inner equator: the third nodal pair, from
//!   [`section_by_plane`];
//! - a screw sweep's wall and a cylinder on its axis: the helices where the profile meets
//!   the radius (`screw.rs`, row `PF19-a4`);
//! - a screw sweep's wall of a line and a cylinder off its axis: the section on the net, a
//!   certified polynomial fit of the strip's one crossing per ruling (`screw_cross.rs`, row
//!   PF2651);
//! - a screw sweep's wall of a line and a plane: the section on the net, rational quartics
//!   and whole rulings in the plane (`screw_plane.rs`, rows PF1572, PF1577); and a cone on
//!   the screw's axis, the same way (row PF2616);
//! - a surface of revolution with any section (a procedural one or a net proved one) and a
//!   cylinder, cone, sphere, torus or such a surface on its axis, or, for a procedural one, a
//!   plane square to it: the circles through the places where the two meridians meet
//!   (`parallels.rs`, row PF12005);
//! - two procedural revolutions on one axis with planar generators that meet only on the
//!   axis, their faces turned through apart angles or one wall inside the other: only the
//!   shared poles, tangent (`axis_touch.rs`, rows PF2641, PF3544);
//! - a spindle torus part and a cylinder carrying one of its end meridians straight on (a
//!   leg on a bend): that meridian, tangent (`spindle.rs`, row PF1551);
//! - two tubes of one radius whose centre lines touch (a ring torus and a cylinder on a
//!   tangent of its centre circle, or two ring tori on parallel axes whose level centre
//!   circles touch), where the extents keep out the crossing curve: the shared meridian,
//!   tangent (`bend.rs`, row PF1571);
//! - two ring tori of one tube radius on parallel axes, centres level, their extents on the outside
//!   of the centre circles, crossing, touching or apart: the branch of a hyperbola lifted onto the
//!   tubes, as proved cubics (`level.rs`, issue #636);
//! - two ring tori linked and touching along two circles (each centre on the other's centre
//!   circle, the axes square to each other and to the line of centres, the tube radii adding
//!   up to the common major radius): the two contact circles, tangent, cut where they cross
//!   (`linked.rs`, row PF5216);
//! - two patches of one NURBS net (the same knots, weights, points and period): coincident
//!   over the rectangles of uv both extents share, the pin's first test in
//!   `base_coincidence_check` (one surface); [`Closed::General`] where none has width (row
//!   PF935);
//! - two procedural patches of one record, or revolutions of collinear lines about one axis
//!   (twin walls, row PF1560), or revolutions of one generator turned about their one axis
//!   (PF7134), or screws of one line up to a phase (PF1684): coincident over
//!   the rectangles they share, or a piece of no width where they touch along a point's
//!   orbit (`twin.rs`);
//! - every other pair: [`Closed::General`] for now (63 SS2).
//!
//! # The plane sections
//!
//! | surface | solved | `General` |
//! |---|---|---|
//! | plane | a line, coincident or empty | never |
//! | cylinder | an ellipse, a circle, two lines or one tangent line, or empty | an ellipse too long for its precision |
//! | cone | an ellipse, a circle, a parabola (the plane parallel to a generator), the branch of a hyperbola on the nappe (steeper), two generators or one tangent generator, the apex, or empty | a conic too long for its precision and not within the tolerance of a parabola |
//! | sphere | a circle or a touch point, or empty | never |
//! | torus | one or two circles across the axis, a touch point on the tube's outside, two meridian circles along it, two Villarceau circles (the plane through the centre tangent to the tube twice, the two branch points), the figure of eight of a plane touching the inner equator, or near enough to it that the curve stands within the tolerance (the nodal pairs, the one branch point), or empty | every other plane (a spiric section), and a Villarceau plane on part of the tube |
//! | procedural extrusion | coincident when certified in the plane over its whole extent (the pin's `plane_patch` certificate, `extruded.rs`, row `PT64c`), or empty | every extrusion not certified in the plane, and one only partly in it |
//!
//! A section within the tolerance of a simpler one is that one: a cylinder or cone cut
//! nearly square to its axis is a circle when every point of the true ellipse lies within
//! the tolerance of it along the surface, a plane nearly along a cylinder's axis gives its
//! lines when they lie within the tolerance of the true ellipse over the extent's height,
//! a cone's near-parabolic ellipse or hyperbola is a parabola when it lies within the
//! tolerance of it over the extent's height.
//! Two crossing cylinders' ellipses are kept as they are (`section::cylinder_exact`, PF7179): what those curves
//! state is their distance from the section, and a simpler curve's own is not in it.
//!
//! One rule decides tangency, here and in the coaxial sections: two crossings whose surfaces
//! part by no more than the tolerance between them (a cap, a lens or a strip no deeper than
//! it) are one tangent piece at the deepest point; a miss within the tolerance is the same
//! touch. A sphere's cap is one only where it is proved thinner than the document's zone, as two
//! spheres' lens is ([`ball_at_plane`]). A sphere's cap, a cylinder's strip between two lines, a torus's tube top, a
//! cone's thin sector between two generators and two meridians' lens are each measured by
//! that depth, not by the width between the crossings.
//!
//! Each curve is clipped to both extents: every side of an extent is a linear function of
//! the point (a plane's side, a revolution's half-plane at an angle, a height, a latitude's
//! height, a tube angle's half-line on a meridian), so its crossings are the roots of
//! `a cos t + b sin t + c` on a conic, of a quadratic on a parabola, of a quadratic in `e^t`
//! on a hyperbola and of a linear function on a line. The spans between crossings are kept
//! where their middles lie in both extents within the tolerance, and neighbours merge
//! (across the turn's start on a conic). A piece no longer than the tolerance is a point.
//!
//! # The coaxial sections
//!
//! Two surfaces of revolution on one axis meet where their meridians (the half-plane
//! sections, as functions of the distance from the axis and the height along it) meet: each
//! meeting point is a circle about the axis, or a touch point on it. Two spheres share the
//! line of their centres; a sphere shares any axis through its centre.
//!
//! | meridians | solved | `General` |
//! |---|---|---|
//! | two lines (cylinder, cone) | one circle, the surfaces coincident over their shared heights, or empty | a gap between the tolerance and the tolerance widened by the axes' offset |
//! | a line and a circle (sphere, torus) | one or two circles, a tangent circle, or empty | as above |
//! | two circles (spheres, tori) | one or two circles, a tangent circle, the surfaces coincident, or empty | as above |
//!
//! A crossing past an apex (a negative distance from the axis) is on the cone's other
//! nappe, outside any extent: the pair is empty when the apex is farther than the widened
//! tolerance from the other meridian, and `General` otherwise.
//!
//! The axes are one when the second's tilt and offset, carried over its reach, are within
//! the tolerance; past it the pair is [`Closed::General`], however far apart. Everything
//! else (the heights' overlap, a meridian's slack) widens the tolerance by that offset, so
//! an `Empty` is only answered where every point is apart by more. The circles are clipped
//! to both extents like the plane sections'.
//! Where the offset is more than the rounding of the stored places, a crossing's circle states
//! it ([`IntersectionCurve::on_surfaces`]): the walls' own crossing rises and falls round the axis.
//!
//! # The off-axis pairs
//!
//! | pair | solved | `General` |
//! |---|---|---|
//! | two cylinders, axes parallel | two lines, one tangent line, or empty | a tilt moving a point more than the tolerance, or a gap between the tolerance and its slack |
//! | a cone and a cone or cylinder, axes parallel | the touch points at the ends of the shared heights, the tangent generator between them, or empty | the overlap across a cut past the tolerance or greatest between the ends, a negative radius, shared heights no longer than the tolerance, a gap between the tolerance and its slack |
//! | two cones, axes parallel, walls sloping alike (either way) | one conic, `a`'s section by the plane their equations differ by, clipped | a tilt or a change of slope moving a point past the tolerance, the axes one, a section grazing `a` |
//! | two cylinders or cones about one inscribed sphere | `a`'s sections by the two planes `L_a = +- L_b` (conics), cut at the branch points where the circles of contact cross, each a `Tangent` point | the axes' distance plus the spheres' radii apart past the tolerance; a section holding a tangent piece or a touch; the circles of contact touching |
//! | two cylinders, axes not parallel, radii and axes at most two tolerances apart together, branches more than the tolerance apart | the section as cubics stating their distance, or empty | a neck, or the walls' overlap, within the tolerance |
//!
//! | a sphere and a cylinder or ring torus | the touch point where the centre stands the radii's sum from the spine (or, the sphere inside, their difference), or empty past it; with a cylinder also the section as cubics stating their distance, where the walls stand within two tolerances of touching inside the sphere or cross openly with a pole of the sphere that near the cylinder (`ball_post.rs`) | every other crossing (a quartic) |
//! | a ring torus and a cylinder, axes parallel, extents on opposite sides of the plane through the axes | the rulings' crossings and touches of the meridians on that plane, or empty | a tilt moving a point past the tolerance, a miss between the tolerance and its slack, extents on one side (a quartic) |
//! | two ring tori of one tube radius, axes parallel, centres level, extents outside the centre circles | the hyperbola's branch lifted onto the tubes, as cubics stating their distance from both | tubes unlike or not level by more than a rounding, an overlap within two tolerances, an extent inside a centre circle |
//! | two ring tori linked, each centre on the other's centre circle, axes square, tube radii adding up to the major radius | the two contact circles, tangent, cut at their crossing (a branch point) | a departure from any of those past the tolerance |
//!
//! A curve that runs through a branch point is cut there: the surfaces are tangent at it,
//! and `n_a x n_b` turns over across it, so each piece runs along its own.
//!
//! Coincident patches give their overlap's pieces, rectangles of both surfaces' uv split at
//! either one's seam. Two spheres one within the tolerance whose axes differ by more are
//! [`Closed::General`]: the overlap of their latitude and longitude patches is no rectangle
//! of either's uv.

mod axis_touch;
mod ball_post;
mod band;
mod bend;
mod clip;
mod coaxial;
mod crossing;
mod extruded;
mod flat;
mod generator;
mod level;
mod linked;
mod meridian_apart;
mod meridian_plane;
mod mirrored;
mod nodal;
mod oblique;
mod overlap;
mod paired;
mod parallels;
mod polygon;
mod quadric;
mod ring_rod;
mod sampled;
mod screw;
mod screw_corner;
mod screw_cross;
mod screw_ends;
mod screw_gap;
mod screw_meridian;
mod screw_plane;
mod screw_touch;
mod section;
pub(crate) use section::{beside_tangents, may_meet, unresolved_touch};
mod spindle;
mod swept;
mod tangent_cones;
mod touch;
mod turned;
mod twin;

pub use ball_post::seam_crossings;
pub use coaxial::{axis_across, axis_off};
pub use nodal::tangent_tee;
use screw::On;
use section::Order;

use core::convert::Infallible;

use scx_curve::Curve;
use scx_num::cert::{Decision, DecisionSite, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis, coincide};
use scx_surface::{
    Closed, Cylinder, Definition, Plane, Procedural, Sphere, Surface, net_revolution_proved,
};

/// The sine of the angle within which a crossing is a tangent: `sin 2deg` (the pin's
/// `deg2rad(2.0)` with `is_perpendicular_to`), for the extrusion routes' crossings.
const TANGENT_SINE: f64 = 0.034_899_496_702_500_97;

/// A stretch of a wall's straight rulings within a tolerance of a plane ([`near_rulings`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NearRuling {
    /// The wall's parameter across its rulings: at the ruling nearest the plane, and at one to
    /// either side of it still within the tolerance.
    pub across: [f64; 3],
    /// The wall's parameters across its rulings between which it is within the tolerance, where
    /// the nearest ruling is nearest the plane.
    pub strip: [f64; 2],
    /// The wall's parameters along the ruling, from the start of the stretch to its end.
    pub along: [f64; 2],
    /// Whether the rulings run along `u`, not `v`.
    pub swapped: bool,
    /// How far across the wall reaches from the ruling within the tolerance, in mm.
    pub width: f64,
}

impl NearRuling {
    /// The wall's uv at `across` its rulings and `along` them.
    #[must_use]
    pub const fn uv(&self, across: f64, along: f64) -> Point2 {
        if self.swapped {
            Point2::new(along, across)
        } else {
            Point2::new(across, along)
        }
    }
}

/// Where `wall` over `se`, a cylinder or an extrusion (a net that is one included), is within
/// `tol` mm of `plane` along its rulings, each stretch longer than the wall is wide there
/// (PF7300). Asked where the two have no section: a wall leaning a hair from the plane is within
/// the tolerance over a part of its length, and its section says nothing of it.
///
/// The turns of an extrusion's generator are searched for only where its control points are not
/// all farther than the tolerance; where the search ends early the answer is none.
#[must_use]
pub fn near_rulings(wall: &Surface, se: &Extent2d, plane: &Plane, tol: f64) -> Vec<NearRuling> {
    extruded::near::near_rulings(wall, se, plane, tol)
}

/// The direction of the rulings of `wall` over `se` where it is a net within `tol` mm of an extrusion along
/// `plane`: the two meet in rulings, or over stretches of them, if at all.
#[must_use]
pub fn ruling_along(wall: &Surface, se: &Extent2d, plane: &Plane, tol: f64) -> Option<Vec3> {
    match wall {
        Surface::Nurbs(n) => extruded::ruling_along(n, se, plane, tol),
        _ => None,
    }
}

/// How the surfaces meet along a piece.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Contact {
    /// They cross.
    Transversal,
    /// They touch: a tangent line or circle, a sphere's touch point, a cone's apex.
    Tangent,
}

/// One connected piece of an intersection: a curve over a span of its parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct IntersectionCurve {
    /// The curve, an exact kind (it holds no interval; the span is here).
    pub curve: Curve,
    /// The span of the curve's parameter inside both extents (a conic's may pass `2 pi`).
    pub span: Extent1d,
    /// How the surfaces meet along it.
    pub contact: Contact,
    /// How far the true section may stand from the curve, where a closed form answers a near
    /// pair with the exact one's curve and proves it: a plane nearly touching a ring torus's
    /// inner equator. Zero everywhere else. An edge made of the curve records it.
    ///
    /// Where [`on_surfaces`](Self::on_surfaces) is this same distance it is NOT that: it then bounds
    /// only how far the curve stands from the two surfaces. It says nothing of where a true branch of
    /// the section runs, nor of a place along a trim: walls that are a rounding of their
    /// coordinates off a touch are answered with the touch's curve, and their branches may pass each
    /// other, or cross a seam, much farther off.
    pub near: Length,
    /// How far the curve as written may stand from either surface over its whole length, proved in
    /// intervals, where the closed form reads that apart from [`near`](Self::near): surfaces at a
    /// small angle meet far from a curve that is on both to a rounding. `None` where it does not:
    /// `near` bounds this too. Where it is `near` itself, this distance is all that is proved: the
    /// section may stand farther off (a line along an extrusion the plane cuts at a slope,
    /// PF8537). It says nothing of a pcurve, which may part from the curve along
    /// the surface.
    pub on_surfaces: Option<Length>,
    /// How far the curve's points stand at most from the true branch they are on, where the closed
    /// form proves that apart from a distance to the surfaces alone: every true common point over the
    /// curve's turn is this near a point of the curve. It grows as the surfaces' angle falls, so it may
    /// be many times [`on_surfaces`](Self::on_surfaces). Given for a plane's section of a screw-swept
    /// line; `None` elsewhere, which says nothing.
    pub to_branch: Option<Length>,
    /// The curve's pcurves where the closed form knows them, in the first and the second
    /// surface's uv (the order the pair was asked in): a plane against a screw-swept line
    /// wall gives both (PF1577). `None` where the closed form gives none: the caller fits one.
    pub pcurves: [Option<GivenPcurve>; 2],
}

/// A pcurve a closed form gives with its curve: on the curve's own parameter over its domain,
/// and how far its image on its surface may stand from the curve.
#[derive(Clone, Debug, PartialEq)]
pub struct GivenPcurve {
    /// The pcurve, in the surface's uv.
    pub curve: NurbsCurve<2>,
    /// `|S(p(t)) - C(t)|` at most, over the curve's domain: on a procedural surface the net's
    /// bound from its definition plus the rounding of the construction.
    pub gap: Length,
}

impl IntersectionCurve {
    /// The curve over `span`, meeting as `contact`, on the exact curve (`near` zero) with no
    /// pcurves given: what most closed forms answer.
    #[must_use]
    pub fn new(curve: Curve, span: Extent1d, contact: Contact) -> Self {
        Self {
            curve,
            span,
            contact,
            near: Length::ZERO,
            on_surfaces: None,
            to_branch: None,
            pcurves: [None, None],
        }
    }

    /// The curve over `span`, crossing, proved within `off` mm of both surfaces and no more: where
    /// the true branch runs is not known ([`near`](Self::near)).
    pub(crate) fn beside(curve: Curve, span: Extent1d, off: f64) -> Self {
        let off = Length::from_mm(off);
        Self {
            near: off,
            on_surfaces: Some(off),
            ..Self::new(curve, span, Contact::Transversal)
        }
    }
}

/// An isolated point of an intersection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectionPoint {
    /// The point.
    pub point: Point3,
    /// How the surfaces meet there: `Tangent` for a touch or a branch point (where curves
    /// cross, the surfaces tangent), `Transversal` for a crossing curve whose piece inside
    /// the extents is no longer than the tolerance.
    pub contact: Contact,
    /// Whether the point stands for a plane's section round a cone's apex that no edge of the
    /// tolerance can carry, though the plane is farther than the tolerance from the apex, so
    /// that the tip past it is real. Either every point of the section lies within the
    /// tolerance of an edge the cone's face has there: it is given by points alone, several
    /// along a longer one. Or it is an ellipse that passes the cone's axis within half the
    /// tolerance, where it has no pcurve on the cone: its curve is given, and this point is its
    /// nearest to the axis. The rest of such an ellipse may lie far from every edge of the face,
    /// and a face that leaves the point out may hold a piece that an edge can carry.
    pub narrow: bool,
}

/// One piece of two coincident patches' overlap: the same region on both, a convex polygon
/// in each surface's uv (research 63 D13), vertex for vertex (`on_a[i]` and `on_b[i]` are
/// one point within the tolerance; the second's turn may run the other way). A plane's
/// piece has up to eight vertices; a surface of revolution's is a rectangle of its uv. A
/// piece of no width is where the patches only touch, within the tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct Overlap {
    /// The polygon in the first surface's uv, inside its extent.
    pub on_a: Vec<Point2>,
    /// The same polygon in the second surface's uv, inside its extent.
    pub on_b: Vec<Point2>,
}

impl Overlap {
    /// Whether the piece has width on `a` (the first surface) beyond `reach`: its centroid's
    /// point is farther than half of `reach` from every side. On a plane a side's image is
    /// its chord, so the distance is read to the chord, exactly (PF3368: read at the side's
    /// middle, a clip of no width with one side a rounding long, `(0, 0) (5, 0) (5, -2e-300)`,
    /// stood off every middle). On a curved surface a side's image is not its chord: the
    /// screwed bar's piece on its swept face, a side two turns long, has its chord pass
    /// within a rounding of the centroid's point, which stands 1 off the side. There the
    /// distance is read at the side's middle, a point of the side. A piece
    /// the clip made within the coincidence of a line (patches that only touch) has none:
    /// the pin's one place or two, the larger tolerance and not their sum (@N3MI's survey).
    /// A piece of no width says the surfaces touch there, not that they are one surface.
    #[must_use]
    pub fn has_width(&self, a: &Surface, reach: f64) -> bool {
        let poly = &self.on_a;
        let Some(c) = centroid(poly) else {
            return false;
        };
        let pc = a.point(c);
        let n = poly.len();
        (0..n).all(|i| {
            let (Some(&p), Some(&q)) = (poly.get(i), poly.get((i + 1) % n)) else {
                return false;
            };
            if !matches!(a, Surface::Plane(_)) {
                let m = Point2::new((p.x + q.x) * 0.5, (p.y + q.y) * 0.5);
                return a.point(m).distance(pc) > 0.5 * reach;
            }
            let (p, q) = (a.point(p), a.point(q));
            let off = scx_num::line::distance_to_segment(pc, p, q);
            // The distance read low by its rounding (the kernel's rounding of copies at the
            // points' size), so a piece of no width is never read wide.
            let size = [p, q, pc]
                .iter()
                .flat_map(|x| [x.x, x.y, x.z])
                .fold(0.0_f64, |m, c| m.max(c.abs()));
            off - scx_num::tol::rounding_of_copies(size).mm() > 0.5 * reach
        })
    }
}

/// A planar face read by its boundary over the other face's plane (PF3261, PF3262): what the
/// band about two planes' shallow crossing ([`band`]'s plane band) reads a face by, where the
/// caller has the face. Its uv box's image over-covers a disc by up to 2^(1/2) off its axes,
/// so a cap turned about its axis read a crossing or a far side the disc does not have
/// (cap-review-4 FIX 3). `heights` are exact for lines and arcs, as the caller reads them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rim {
    /// The lowest and highest heights of the face's boundary over the other face's plane,
    /// along that plane's frame z, each widened by its rounding. A height over a plane is
    /// affine on a planar region, so these bound it over the whole face.
    pub heights: [f64; 2],
    /// Whether the face's operand's material lies along the face's own plane's frame z
    /// (`false`: against it).
    pub solid_along_z: bool,
    /// Whether the face's whole region (with no hole of its own), carried onto the other
    /// face's plane, is proved to lie in the other face's region, holes included: the band
    /// about the planes' crossing is built only where one face is held in the other, so that
    /// it lies in both faces (cap-review-5 FIX 1, 2). `false` where not proved.
    pub within: bool,
}

/// Whether two planes cross under the angle bar of their band ([`band::planes`]): only such
/// a pair may have one, so a caller reads what the band needs of its faces for these alone.
#[must_use]
pub fn plane_band_angle(a: &Plane, b: &Plane) -> bool {
    band::planes::under_bar(a, b)
}

/// How two walls are read whose touch the rounding of their places takes away (rows PF9843, PF9839).
/// A caller says it once, before anything is solved.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Places {
    /// Where the numbers put them: the section is where the curves say, within `near`.
    #[default]
    AsStored,
    /// Where the numbers put them, and a ball and a cylinder whose whole section is proved to stand
    /// within half the document's tolerance of their touch's curves get those, stating it. The faces'
    /// recorded accuracy does not widen that: a clean cut whose section opens by more, at a gap the
    /// stored numbers hold, would be left undecided. For a caller that asks where the walls meet and
    /// cuts nothing: the check.
    Stated,
    /// Touching, where a ball and a cylinder are proved to touch within the tolerance, and where
    /// two cylinders' gap is no more than the rounding of the numbers at the touch: the touch's
    /// curve, which states how far it stands from the two walls and not where the section runs
    /// ([`IntersectionCurve::near`]). For a caller that cuts both walls along one curve and keeps
    /// no point where the touch parts the body: a common part or a join. Not for a cut, which may
    /// be clean at a gap the stored numbers hold, nor for one that asks where the walls meet: a
    /// body cut along the walls' own branches would be told of a crossing beside them.
    Rounded {
        /// How far the caller takes a place on an edge into a vertex it stands beside. A seam that
        /// crosses the other wall within this of a node must do so wherever the branches run, or not at
        /// all: the caller's own limit, which the tolerance the faces are read at does not give.
        capture: Length,
    },
    /// As [`Places::Rounded`], for surfaces that stand for nets (a ring torus and a cylinder read off
    /// them, row PF5039): their numbers are what the reading found and not what a caller stored, so a dip no
    /// deeper than the two may stand off their nets is none the nets are known to have.
    Read {
        /// As [`Places::Rounded`]'s.
        capture: Length,
        /// How far the two surfaces together may stand off the nets they stand for.
        off: Length,
    },
}

/// How a lens no deeper than the tolerance between two cylinders whose axes lean too far
/// apart to be read as parallel is answered (PF4035).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ThinLens {
    /// One tangent line, by the depth rule, as a lens between parallel cylinders is read:
    /// the lens is under the resolution and goes (a subtraction keeps its operand whole, an
    /// intersection is empty, each naming the lens).
    #[default]
    Touch,
    /// Their crossing, as for any other pair: a union's, which keeps the lens as main builds
    /// it (the 12-14 ruling on sub-resolution lenses by operation: removing the lens there
    /// breaks the union into two solids at the line).
    Cross,
    /// A cone and a cone or cylinder on parallel axes that the caller has decided to cross: the
    /// lens of two crossing walls closes on them past a rim, where it is as deep as the walls'.
    /// Read alone they touch there by the depth rule ([`quadric`]'s parallel walls, against the
    /// reach); told so, their section, never a touch. As [`Self::Cross`] for any other pair.
    Closing,
}

/// What a caller that has the two faces knows of them past their surfaces and extents.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Rims {
    /// Each surface's [`Rim`], where it is a planar face its caller read by its boundary.
    pub planes: [Option<Rim>; 2],
    /// Whether the two are cylinders whose material lies on opposite sides, the one's towards its
    /// axis and the other's away from it: a post in a hole. Whatever lies between two such walls that
    /// stand within the tolerance of each other is a gap, a web or a step thinner than it, which an
    /// operation leaves out; so they are one wall over the heights both reach, however far either
    /// runs on alone (PF11682). Between walls that face the same way lies no such thing: where they
    /// cross is an edge of the result, and they are read over all of both. `false` where the caller
    /// does not say.
    pub facing: bool,
}

impl Rims {
    /// The pair seen from the other surface.
    #[must_use]
    pub const fn swapped(self) -> Self {
        let [a, b] = self.planes;
        Self {
            planes: [b, a],
            facing: self.facing,
        }
    }
}

/// The faces one surface of a pair goes on into over the seams of its own face. A piece's extent
/// holds its face and may hold more: only [`Self::held`] says where the face itself is.
pub trait Pieces: core::fmt::Debug {
    /// The record each piece is written on and its extent there.
    fn pieces(&self) -> Vec<(&Surface, Extent2d)>;

    /// The parts of `run`, a run inside the extent of the `i`th piece (`None`: the pair's own face)
    /// of the line through `o` along the unit `d`, that the face holds. What cannot be told is left
    /// out. The line stands off that surface by the pair's tolerance at most; of a NURBS surface it
    /// is a ruling.
    fn held(&self, i: Option<usize>, line: (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]>;

    /// The parts of `run`, as in [`Self::held`] for the pair's own face but not held to its extent, where that face is proved to
    /// hold nothing within `by` of the line: past its rim there is no crossing to lose. What cannot
    /// be told is left out.
    fn clear(&self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> Vec<[f64; 2]> {
        let _ = (line, run, by);
        Vec::new()
    }

    /// The parts of `run`, as in [`Self::clear`], where the strip `by` to either side of the line is
    /// crossed by one rim of the face, straight on from one side of the strip to the other, and by
    /// nothing else of its trim: the face is all of the strip to one side of that rim and none of it
    /// to the other. What cannot be told is left out.
    fn rims(&self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> Vec<[f64; 2]> {
        let _ = (line, run, by);
        Vec::new()
    }

    /// Whether the face is proved to do no more than end along `run`, from its first end to its last
    /// as given: wherever the strip `by` to either side of the line is left there, along the line, it
    /// is not come into again. Every rim in the strip has the face on its near side, or runs along
    /// the line. The line is as in [`Self::clear`].
    fn only_ends(&self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> bool {
        let _ = (line, run, by);
        false
    }

    /// Whether the caller has not said where its faces are or go on ([`Beyond::untold`]).
    fn untold(&self) -> bool {
        false
    }
}

/// No seams: the face is all there is of its surface.
impl Pieces for () {
    fn pieces(&self) -> Vec<(&Surface, Extent2d)> {
        Vec::new()
    }

    fn held(&self, _: Option<usize>, _: (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]> {
        vec![run]
    }
}

/// Faces the caller has not told of ([`Beyond::untold`]).
#[derive(Debug)]
struct Untold;

impl Pieces for Untold {
    fn pieces(&self) -> Vec<(&Surface, Extent2d)> {
        Vec::new()
    }

    /// None: where a crossing is too deep to be a touch, no line stands for it.
    fn held(&self, _: Option<usize>, _: (Point3, Vec3), _: [f64; 2]) -> Vec<[f64; 2]> {
        Vec::new()
    }

    fn untold(&self) -> bool {
        true
    }
}

/// Faces that fill their extents.
impl<const N: usize> Pieces for [(&Surface, Extent2d); N] {
    fn pieces(&self) -> Vec<(&Surface, Extent2d)> {
        self.to_vec()
    }

    fn held(&self, _: Option<usize>, _: (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]> {
        vec![run]
    }
}

/// Where each surface of a pair goes on past its own extent over a seam of its face, onto other
/// faces of the same surface (row PF8112). A line that stands for a crossing no deeper than the
/// tolerance stands on whichever of them it lies: the piece beside it, which holds a side of the
/// crossing and not the line, then meets nothing of its own. Past a corner, or a gap between the
/// pieces, where nothing goes on, that crossing is the answer. What is answered lies in the pair's
/// own extents all the same.
#[derive(Clone, Copy, Debug)]
pub struct Beyond<'a>(pub [&'a dyn Pieces; 2]);

impl Default for Beyond<'_> {
    fn default() -> Self {
        Self([&(), &()])
    }
}

impl<'a> Beyond<'a> {
    /// A pair whose faces may go on over seams the caller does not name. A crossing no deeper than the
    /// tolerance is read as the touch line wherever that line is, on the extents or past them, where
    /// it is clipped away: beside a seam the crossing is the next face's touch, and told apart from
    /// one that is lost by the faces alone. A deeper crossing is given as ever. For a caller that asks whether faces cross by more than
    /// the tolerance, or one that ends two faces on the line they touch along (row PF9432), its
    /// extents a work box or the faces' grown boxes, which say where it searches and not where a
    /// face ends. Not for one that cuts faces it keeps the trims of.
    #[must_use]
    pub const fn untold() -> Self {
        Self([&Untold, &Untold])
    }

    /// Whether either surface's faces are not told of.
    fn is_untold(self) -> bool {
        self.0.iter().any(|on| on.untold())
    }

    /// The pair seen from the other surface.
    #[must_use]
    pub const fn swapped(self) -> Self {
        let [a, b] = self.0;
        Self([b, a])
    }

    /// The parts of `run`, a run of the line through `o` along the unit `d` inside the extents of the
    /// first surface's own face and of the second's `i`th piece, that both faces hold.
    fn held(self, i: Option<usize>, line: (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]> {
        let Self([first, second]) = self;
        let on_first = first.held(None, line, run).into_iter();
        on_first.flat_map(|run| second.held(i, line, run)).collect()
    }

    /// The parts of `run`, a run of the line inside the extents of the pair's own faces, where one of
    /// the two holds nothing within `by` of the line.
    fn clear(self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> Vec<[f64; 2]> {
        let own = self.0.into_iter();
        own.flat_map(|on| on.clear(line, run, by)).collect()
    }

    /// The pieces as regions of space; a NURBS surface's, which has none here, left out: a line
    /// is then not held there, and no crossing is given up for it.
    fn parts(self) -> [clip::Over<'a>; 2] {
        self.0.map(clip::Over::of)
    }
}

/// Whether `p`, a point on both surfaces, lies in a band of two nested parallel cylinders
/// crossing at a small angle (PF670 R2, [`band`]), or of two planes (PF3261, PF3262; read by
/// their `rims` where given, as [`intersect_rims`] reads them): there the walls are one surface to within
/// the band's bound, so a curve of either crossing the other there meets it at no determined
/// place (edge-level R2, the coordinator's 12-06 ruling for boolean48's slice 2). The one
/// decision `intersect` makes its bands by. `false` for every other pair.
#[must_use]
pub fn in_band(
    (a, ae): (&Surface, &Extent2d),
    (b, be): (&Surface, &Extent2d),
    p: Point3,
    tol: Length,
    zone: Length,
    rims: Rims,
) -> bool {
    let tol = tol.mm();
    // Two planes crossing under the bar: their band (PF3261, PF3262; [`band::planes`]).
    if let (Surface::Plane(ka), Surface::Plane(kb)) = (a, b) {
        return band::planes::holds(a, (ka, ae), (kb, be), p, tol, rims);
    }
    let (Some(ra), Some(rb)) = (
        coaxial::Revolution::of(a, ae),
        coaxial::Revolution::of(b, be),
    ) else {
        return false;
    };
    let Some(quadric::Parallel {
        r,
        delta,
        c,
        meet: Some(coaxial::Meet::Points(points)),
        ..
    }) = quadric::Parallel::of(&ra, &rb, tol, zone.mm())
    else {
        return false;
    };
    let [x, y, _] = ra.axes.local(p);
    band::holds(
        (&ra, r[0]),
        (&rb, r[1]),
        c,
        &quadric::crossings_of(&points),
        tol,
        delta,
        Point2::new(x, y),
    )
}

/// The generator a cone and a cylinder share, read as their one touch
/// ([`crescent_generator`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SharedGenerator {
    /// The cone's apex, a point of it.
    pub apex: Point3,
    /// Its unit direction.
    pub d: Vec3,
    /// The most the rest of the pair's quartic stands off it inside both extents (the
    /// crescent's widest chord), where that is past the tolerance less the class's moves,
    /// else zero.
    pub wide: Length,
    /// How far rounding may put `apex` off the exact one along each axis, in mm: a far placement
    /// along one axis rounds nothing along the others.
    pub off: [f64; 3],
    /// How far rounding may put `d` off the exact one, a length per unit of run.
    pub turn: f64,
}

/// How a cone and a cylinder touch over the crescent beside the generator they share
/// ([`shared_crescent`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SharedCrescent {
    /// Along the generator.
    Along(SharedGenerator),
    /// The extents hold no run of the generator between them: a side of one runs between it and
    /// the rest of the pair's section, and `intersect` answers the pieces of the rest, `Tangent`
    /// (row PF6944). Here `wide` is the most those pieces stand off the generator, whatever the
    /// tolerance.
    ///
    /// This classes the two surfaces over their extents and says nothing of trimmed faces, of
    /// their edges, or of what an operation has recorded there. The walls part by no more than
    /// the tolerance over the crescent, read whole or bounded by the turned cylinder that lies
    /// on one side of the cone. Whether an edge already carries that touch is for whoever holds
    /// the faces to show.
    Beside(SharedGenerator),
}

/// The generator of [`shared_crescent`]'s [`SharedCrescent::Along`], `None` for every other pair.
#[must_use]
pub fn crescent_generator(
    a: (&Surface, &Extent2d),
    b: (&Surface, &Extent2d),
    tol: Length,
) -> Option<SharedGenerator> {
    match shared_crescent(a, b, tol)? {
        SharedCrescent::Along(line) => Some(line),
        SharedCrescent::Beside(_) => None,
    }
}

/// The generator a cone and a cylinder share where `intersect` reads them as one touch along
/// it with the rest of their quartic inside both extents beside it, under the band reading
/// (PF3410, [`generator`]). An edge of either wall touching the other over the crescent
/// between them touches it where the edge meets the generator, the place the answer's line
/// ends. `None` for every other pair.
#[must_use]
pub fn shared_crescent(
    (a, ae): (&Surface, &Extent2d),
    (b, be): (&Surface, &Extent2d),
    tol: Length,
) -> Option<SharedCrescent> {
    let (ra, rb) = (
        coaxial::Revolution::of(a, ae)?,
        coaxial::Revolution::of(b, be)?,
    );
    let tol = tol.mm();
    let clip = clip::Clip::new(clip::Part::of(a, ae)?, clip::Part::of(b, be)?, tol);
    generator::crescent_line([&ra, &rb], &clip, tol)
}

/// Whether [`intersect`] reads the whole spheres `a` and `b` as crossing in a circle, at the
/// tolerance `tol` and the document's `zone`, both in mm: `false` where they are one sphere,
/// apart, or one touch, the lens between them proved thinner than the zone (one exactly the zone
/// deep crosses). Read from the difference of the centres, so moving both changes nothing.
#[must_use]
pub fn spheres_cross(a: &Sphere, b: &Sphere, tol: f64, zone: f64) -> bool {
    let d = (b.frame().origin() - a.frame().origin()).length();
    coaxial::balls_cross([a.radius().mm(), b.radius().mm()], d, tol, zone)
}

/// How a whole ball and a whole plane stand to one another ([`ball_at_plane`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BallAtPlane {
    /// They meet nowhere, by more than the tolerance.
    Apart,
    /// One touch: within the tolerance of each other, or the cap between them proved thinner than
    /// the document's zone.
    Touch {
        /// How deep the ball stands past the plane, enclosed; below 0 across a gap.
        depth: Ivl,
    },
    /// They cross in a circle.
    Crosses {
        /// How far the circle's middle, and the plane, stand from the ball's centre along the
        /// plane's normal, enclosed.
        along: Ivl,
        /// The circle's radius, enclosed.
        radius: Ivl,
    },
}

/// How [`intersect`] reads the whole ball `k` and the whole plane `p` at the tolerance `tol` and
/// the document's `zone`, both in mm: the one decision of what is a touch and what a crossing. A
/// cap exactly the zone deep crosses, and one whose enclosed depth straddles the zone.
#[must_use]
pub fn ball_at_plane(k: &Sphere, p: &Plane, tol: f64, zone: f64) -> BallAtPlane {
    section::ball_at_plane(k, p, [tol, zone])
}

/// The centroid of a polygon's vertices.
#[must_use]
pub fn centroid(poly: &[Point2]) -> Option<Point2> {
    let n = poly.len();
    if n == 0 {
        return None;
    }
    let (su, sv) = poly
        .iter()
        .fold((0.0, 0.0), |(su, sv), p| (su + p.x, sv + p.y));
    #[expect(
        clippy::cast_precision_loss,
        reason = "a polygon has at most eight vertices"
    )]
    let n = n as f64;
    Some(Point2::new(su / n, sv / n))
}

/// Where two surfaces meet within their extents.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Intersection {
    /// Along these curves and at these points (at least one of them).
    Pieces {
        /// The curves, in the order of construction.
        curves: Vec<IntersectionCurve>,
        /// The isolated points.
        points: Vec<IntersectionPoint>,
    },
    /// The surfaces are one surface, within the tolerance, over these pieces of their
    /// extents' overlap (at least one; module docs): two planes, two concentric spheres of
    /// one radius, or two surfaces of revolution on one axis with one meridian.
    Coincident(Vec<Overlap>),
    /// The surfaces are one surface over these pieces, and meet along these curves and at
    /// these points elsewhere (at least one piece, and one curve or point): a surface of
    /// extrusion with a stretch of its generator in a plane along the sweep, crossing it
    /// elsewhere (row `PT64c`). Two walls one surface only over a band about their crossing
    /// ([`band`]) are this too, with no curve or point where the band fills the extents'
    /// shared stretch (PF2238): [`Intersection::Coincident`] says the surfaces are one
    /// wherever both extents reach, and a band's walls part beyond it.
    Mixed {
        /// The pieces of the extents' overlap where the surfaces are one, as
        /// [`Intersection::Coincident`]'s.
        overlaps: Vec<Overlap>,
        /// The curves, as [`Intersection::Pieces`]'.
        curves: Vec<IntersectionCurve>,
        /// The isolated points.
        points: Vec<IntersectionPoint>,
    },
    /// Nowhere within the extents. Final: no other algorithm is asked.
    Empty,
}

impl Intersection {
    /// The pieces, or [`Intersection::Empty`] when there are none.
    fn pieces(curves: Vec<IntersectionCurve>, points: Vec<IntersectionPoint>) -> Self {
        if curves.is_empty() && points.is_empty() {
            Self::Empty
        } else {
            Self::Pieces { curves, points }
        }
    }

    /// The same intersection seen from the other surface: the extents swapped. The curves
    /// are built for the order asked, so nothing else changes here.
    fn swapped(self) -> Self {
        let flip = |pieces: Vec<Overlap>| -> Vec<Overlap> {
            pieces
                .into_iter()
                .map(|o| Overlap {
                    on_a: o.on_b,
                    on_b: o.on_a,
                })
                .collect()
        };
        match self {
            Self::Coincident(pieces) => Self::Coincident(flip(pieces)),
            Self::Mixed {
                overlaps,
                curves,
                points,
            } => Self::Mixed {
                overlaps: flip(overlaps),
                curves,
                points,
            },
            other => other,
        }
    }
}

/// Where `a` over `ae` meets `b` over `be`, in closed form (module docs), the extents in
/// each surface's uv (research 63 D13). The tolerance is
/// [`coincident`]`(res, acc[0], acc[1])`: the distance within which two places on the
/// surfaces are one.
///
/// [`Closed::General`] when the pair has no closed form here: the general intersector
/// answers it.
#[must_use]
pub fn intersect(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Closed<Intersection> {
    intersect_rims(a, ae, b, be, acc, res, Rims::default())
}

/// The screw-swept wall `wall` over `we` cut by the cylinder `cylinder` over `ce` on the
/// screw's axis by the net's rows ([`screw`]'s closed form), for a caller that holds the
/// definition a net follows (the face replacement on an offset thread's flank, row `PF4280`):
/// under [`Proofs::Sample`] the decision site `ScrewCylinderSampled`, whose arm finds the
/// profile's crossings of the radius by samples where it is not of straight spans (the pin's
/// `thread_cylinder_section` cuts its offset flank so, certified on its linear profile);
/// otherwise the certified closed form alone. Each curve lies within `within` of both
/// surfaces (the net's bound from the definition included): the caller's trace's bar, as the
/// pin passes its section the offset's intersection tolerance. `None` (in the decision) where
/// the arm that ran has no answer: the caller's general way. Each curve runs along
/// `n_wall x n_cylinder` when `wall_first`, the other way otherwise.
pub fn screw_cylinder_under(
    proofs: Proofs,
    (wall, we): (&Procedural, &Extent2d),
    (cylinder, ce): (&Surface, &Extent2d),
    within: Length,
    wall_first: bool,
) -> Decision<Option<Intersection>> {
    let tol = within.mm();
    let at = (wall, we, cylinder, ce);
    let folded = proofs.fork_decision(
        DecisionSite::ScrewCylinderSampled,
        &mut (),
        at,
        |(), (wall, we, cylinder, ce)| {
            Ok::<_, Infallible>(match cylinder {
                Surface::Cylinder(c) => {
                    screw::screw_cylinder(wall, we, (cylinder, c), ce, (tol, wall_first, On::Net))
                }
                _ => None,
            })
        },
        |(), li, at| sampled::screw_cylinder(li, at, (tol, wall_first)),
    );
    match folded {
        Ok(d) => d,
        Err(e) => match e {},
    }
}

/// [`intersect`], two planar faces read by their boundaries where `rims` gives them
/// ([`Rim`]): the one decision their band is made by, the extents' images standing in for a
/// face with no rim given.
#[must_use]
pub fn intersect_rims(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    rims: Rims,
) -> Closed<Intersection> {
    intersect_lens(
        a,
        ae,
        b,
        be,
        acc,
        res,
        rims,
        ThinLens::Touch,
        Places::AsStored,
        Beyond::default(),
    )
}

/// [`intersect_rims`], a lens under the tolerance between two leaning cylinders read as
/// `lens` says ([`ThinLens`]), the surfaces going on over their faces' seams as `beyond` does.
#[must_use]
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, its extents and how it is read"
)]
pub fn intersect_lens(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    rims: Rims,
    lens: ThinLens,
    places: Places,
    beyond: Beyond<'_>,
) -> Closed<Intersection> {
    lens_by(
        a,
        ae,
        b,
        be,
        coincident(res, acc[0], acc[1]),
        res,
        rims,
        lens,
        places,
        beyond,
        &mut overlap::certified,
    )
}

/// [`intersect_lens`] of two exact surfaces over the places their faces state ([`Places::Stated`]), one place
/// where they come as near as `one`: a check reads that under the resolution, since what stands exactly the
/// resolution apart is two places (row PF10945), and [`coincident`] never is.
#[must_use]
pub fn intersect_within(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    one: Length,
    res: Resolution,
) -> Closed<Intersection> {
    lens_by(
        a,
        ae,
        b,
        be,
        one,
        res,
        Rims::default(),
        ThinLens::Touch,
        Places::Stated,
        Beyond::untold(),
        &mut overlap::certified,
    )
}

/// [`intersect`] for a caller that wants its curves of touch alone, and takes one surface as it takes
/// [`Closed::General`]. Any curve of touch it gives is [`intersect`]'s: the certificate that two NURBS nets are one
/// surface is left out, and asked only where an arm after it found such a curve. Two nets of one surface over
/// windows that share a strip hardly wider than the tolerance are read by those arms as touching along its end.
// perf: the certificate reads dense nets against each other piece by piece, minutes for two of 412,000 and
// 172,000 points (row PF12845), and most pairs beside a rim touch nowhere.
#[must_use]
pub fn intersect_unless_one(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Closed<Intersection> {
    let mut left = false;
    let closed = lens_by(
        a,
        ae,
        b,
        be,
        coincident(res, acc[0], acc[1]),
        res,
        Rims::default(),
        ThinLens::Touch,
        Places::AsStored,
        Beyond::default(),
        &mut |_, _, _, _| {
            left = true;
            None
        },
    );
    let touches = |x: &Intersection| match x {
        Intersection::Pieces { curves, .. } => curves.iter().any(|c| c.contact == Contact::Tangent),
        _ => false,
    };
    match (&closed, a, b) {
        (Closed::Solved(x), Surface::Nurbs(n), Surface::Nurbs(m)) if left && touches(x) => {
            overlap::certified(n, ae, m, be)
                .map_or(closed, |o| Closed::Solved(Intersection::Coincident(o)))
        }
        _ => closed,
    }
}

/// [`intersect_lens`] under `proofs`: two NURBS nets are certified one surface at the
/// decision site `CoincideBudget` (row PF4645): under [`Proofs::Sample`] the pin's budgeted
/// proof is asked first ([`coincide::within_budget`]), and only a pair past the budget is
/// sampled ([`sampled::coincide`]: not certified, marked); otherwise with no budget
/// ([`overlap::certified`]). Certain where no pair reaches past the budget. `beyond` says where
/// each face's surface goes on over a seam of it ([`Beyond`]).
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, its extents, how it is read and the mode"
)]
pub fn intersect_lens_under(
    proofs: Proofs,
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    rims: Rims,
    lens: ThinLens,
    places: Places,
    beyond: Beyond<'_>,
) -> Decision<Closed<Intersection>> {
    let mut decided = None;
    let closed = lens_by(
        a,
        ae,
        b,
        be,
        coincident(res, acc[0], acc[1]),
        res,
        rims,
        lens,
        places,
        beyond,
        &mut |x, xe, y, ye| {
            if !overlap::reads(x, xe, y, ye) {
                return None;
            }
            // Under Sample the pin's budgeted proof is asked first: a pair within it is answered
            // as the Prove arm answers it, unmarked; only a pair past it is sampled.
            let mut within = None;
            let folded = proofs.fork_decision_when(
                DecisionSite::CoincideBudget,
                &mut within,
                (x, xe, y, ye),
                |within, (x, _, y, _)| {
                    *within = coincide::within_budget(x, y, false);
                    Ok::<_, Infallible>(within.is_none())
                },
                |within, (x, xe, y, ye)| {
                    Ok(match within.take() {
                        Some(answer) => answer.and_then(|c| overlap::region(&c, xe, ye)),
                        None => overlap::certified(x, xe, y, ye),
                    })
                },
                |_, li, _| sampled::coincide(li),
            );
            let found = match folded {
                Ok(d) => d,
                Err(e) => match e {},
            };
            let mut overlap = None;
            decided = Some(found.map(|o| overlap = o));
            overlap
        },
    );
    decided
        .unwrap_or_else(|| Decision::certain(()))
        .map(|()| closed)
}

/// Whether what [`intersect_lens`] answers for a ring torus and a cylinder, asked `how`, rests on
/// places asked and not on a proof: a lens between them thinner than the resolution, or one that storing
/// the pair's numbers can have made ([`Places::Rounded`]), was read as one touch, and whether a side of a
/// face cuts it was asked at five places of it (`ring_rod.rs`, row PF5039). What is built on such an answer owes
/// [`Owed::RingRodSide`](scx_num::cert::Owed::RingRodSide). False for any other pair.
///
/// perf: the pair's closed form once more, for a ring torus and a cylinder alone.
#[must_use]
pub fn ring_rod_sides_sampled(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    how: (ThinLens, Places),
) -> bool {
    let tol = coincident(res, acc[0], acc[1]);
    if !matches!(
        (a, b),
        (Surface::Torus(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Torus(_))
    ) || ring_rod_first(a, ae, b, be, tol).is_some()
    {
        return false;
    }
    let mut told = quadric::Told::default();
    let _ = coaxial::coaxial_told(a, ae, b, be, tol, res.zone().mm(), how, false, &mut told);
    told.sides
}

/// The readings of a ring torus and a cylinder, or of two ring tori, asked before the pair is
/// asked by its axes.
fn ring_rod_first(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
) -> Option<Closed<Intersection>> {
    bend::meridian(a, ae, b, be, tol.mm())
        .or_else(|| linked::touching(a, ae, b, be, tol.mm()))
        .or_else(|| level::section(a, ae, b, be, tol.mm()))
}

/// Where two NURBS nets meet that are extrusions along one line: along the rulings through
/// their profiles' crossings and touches (row PF7702), [`intersect`]'s own answer for them.
/// `None` for any other pair, and for profiles that run together.
#[must_use]
pub fn one_sweep(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Option<Intersection> {
    let (Surface::Nurbs(x), Surface::Nurbs(y)) = (a, b) else {
        return None;
    };
    let [acc_a, acc_b] = acc;
    let tol = coincident(res, acc_a, acc_b);
    swept::pair(x, ae, y, be, tol.mm(), res.zone().mm())
}

/// How many pairs of poles [`intersect`] may cross of the profiles of `a` and `b`: where both are nets of
/// extrusions, and where both are revolutions of a generator. Whether the two share their line or axis is not
/// asked. 0 rules out these two crossings and nothing else: it is no bound for the certificate that two nets
/// are one surface, which [`intersect_unless_one`] defers until a tangent curve is found.
// perf: a pass or two over each net, the second's only where the first is of the kind.
#[must_use]
pub fn profile_pairs(a: &Surface, b: &Surface, res: Resolution) -> u64 {
    let swept = |s: &Surface| match s {
        Surface::Nurbs(n) => swept::profile_poles(n, res.zone().mm()),
        _ => None,
    };
    let turned = |s: &Surface| match s {
        Surface::Nurbs(n) => net_revolution_proved(n).map(|r| r.meridian.points().len()),
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some(r.generator_points()),
            _ => None,
        },
        _ => None,
    };
    let both = |of: &dyn Fn(&Surface) -> Option<usize>| -> Option<u64> {
        Some((of(a)? as u64).saturating_mul(of(b)? as u64))
    };
    let [swept, turned] = [both(&swept), both(&turned)].map(Option::unwrap_or_default);
    swept.saturating_add(turned)
}

/// What [`near_node`] answers.
#[derive(Clone, Debug)]
pub struct NearNode {
    /// The two lobes of the pair that touches, outside the ball, each stating how far the section
    /// may stand from it, and the touch.
    pub answer: Intersection,
    /// The touch, the ball's centre.
    pub touch: Point3,
    /// The ball's radius. In it the walls are within the tolerance of each other, and the section
    /// runs there with no curve given.
    pub within: Length,
}

/// Where a sphere and a cylinder nearly touching inside it at one point meet (row PF10173), but
/// for a ball about the touch in which the walls are proved within the tolerance of each other.
/// **The section left out there is real:** a caller takes the answer only where it proves that
/// none of it matters. `None` for any other pair, one that touches exactly among them
/// ([`intersect`]'s own), or one that is not settled so.
#[must_use]
pub fn near_node(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Option<NearNode> {
    if !matches!(
        (a, b),
        (Surface::Sphere(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Sphere(_))
    ) {
        return None;
    }
    let [acc_a, acc_b] = acc;
    let tol = coincident(res, acc_a, acc_b).mm();
    let on = [
        coaxial::Revolution::of(a, ae)?,
        coaxial::Revolution::of(b, be)?,
    ];
    let clip = clip::Clip::new(clip::Part::of(a, ae)?, clip::Part::of(b, be)?, tol);
    nodal::near_sphere_cylinder(on.each_ref(), &clip, tol)
}

/// What [`near_touch`] answers of a sphere and a cylinder stored a little off their touch.
#[derive(Clone, Copy, Debug)]
pub struct NearTouch {
    /// The touch.
    pub touch: Point3,
    /// The most the whole section stands from the curves of the pair that touches: `sqrt(2 R g)`
    /// and more at a gap `g`, at the touch. `None` where that is no small part of the radii.
    pub opening: Option<Length>,
    /// The radius of the ball about the touch past which the section stands within the tolerance of
    /// those curves ([`NearNode::within`]). `None` where no such ball is proved.
    pub within: Option<Length>,
}

/// How a sphere and a cylinder nearly touching inside it at one point stand about the touch, for a
/// caller that has to say up front whether it may take them as touching ([`Places::Rounded`]).
/// `None` for any other pair, and for one that touches exactly.
#[must_use]
pub fn near_touch(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Option<NearTouch> {
    if !matches!(
        (a, b),
        (Surface::Sphere(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Sphere(_))
    ) {
        return None;
    }
    let [acc_a, acc_b] = acc;
    let on = [
        coaxial::Revolution::of(a, ae)?,
        coaxial::Revolution::of(b, be)?,
    ];
    nodal::near_touch(on.each_ref(), coincident(res, acc_a, acc_b).mm())
}

/// Whether the answer to `a` and `b`, asked for as touching ([`Places::Rounded`]), can turn on the
/// caller's capture distance: two cylinders of one radius whose axes stand a rounding apart, and whose
/// section is not proved within the tolerance of the ellipses without it. For a caller to whom that
/// distance is dear.
#[must_use]
pub fn asks_capture(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> bool {
    if !matches!((a, b), (Surface::Cylinder(_), Surface::Cylinder(_))) {
        return false;
    }
    let [acc_a, acc_b] = acc;
    let tol = coincident(res, acc_a, acc_b).mm();
    let on = [
        coaxial::Revolution::of(a, ae),
        coaxial::Revolution::of(b, be),
    ];
    let [Some(ra), Some(rb)] = &on else {
        return false;
    };
    crossing::Pair::of(ra, rb, tol).is_some_and(|p| p.node(tol).is_none() && p.a_rounding_apart())
}

/// Whether two cylinders, one touching the other from inside, touch only as they were placed
/// ([`Places::Rounded`]): told by their axes and radii alone, wherever the extents lie. False for any other pair, and
/// for one whose touch the stored numbers have.
#[must_use]
pub fn touches_as_placed(
    (a, ae): (&Surface, &Extent2d),
    (b, be): (&Surface, &Extent2d),
    [acc_a, acc_b]: [Accuracy; 2],
    res: Resolution,
) -> bool {
    if !matches!((a, b), (Surface::Cylinder(_), Surface::Cylinder(_))) {
        return false;
    }
    let on = [
        coaxial::Revolution::of(a, ae),
        coaxial::Revolution::of(b, be),
    ];
    let [Some(ra), Some(rb)] = &on else {
        return false;
    };
    nodal::touches_as_placed([ra, rb], coincident(res, acc_a, acc_b).mm())
}

/// The touch of two cylinders that touch only as they were placed ([`touches_as_placed`]), where it is a corner of
/// their walls: over the whole of either wall no more than one branch of their section runs from the touch into both.
/// A cut may then ask for them as touching too, as it takes two branches for the walls to pinch it there. The first of either
/// list is the wall asked about. The rest are its body's other faces, of which those that go on along the same
/// cylinder are parts of the wall: a wall divided through the touch has one branch in each pair of its parts.
/// The answer goes by neither list's order: every pair of the parts has to be near enough its touch, and where the
/// faces of a wall are not told alike from each of them there is none. A pair whose touch the stored numbers have is
/// not asked about ([`touches_as_placed`]); as stored it is read as touching already.
///
/// # Errors
///
/// What `pay` answers: it is asked before each look at a face or at a pair of the walls' parts, and before each
/// section that is solved. One look comes before it, at the axes and radii of the two walls asked about
/// ([`touches_as_placed`]): it takes the same few steps whatever the lists hold, and a pair it turns down pays nothing.
pub fn touch_in_a_corner<E>(
    walls: [&[(&Surface, Extent2d)]; 2],
    [acc_a, acc_b]: [Accuracy; 2],
    res: Resolution,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<Option<Point3>, E> {
    let tol = coincident(res, acc_a, acc_b).mm();
    let [Some(a), Some(b)] = walls.map(<[_]>::first) else {
        return Ok(None);
    };
    if !touches_as_placed((a.0, &a.1), (b.0, &b.1), [acc_a, acc_b], res) {
        return Ok(None);
    }
    let mut parts = [Vec::new(), Vec::new()];
    for (wall, parts) in walls.into_iter().zip(&mut parts) {
        for (s, e) in wall {
            pay()?;
            if matches!(s, Surface::Cylinder(_))
                && let Some(part) = coaxial::Revolution::of(s, e).zip(clip::Part::of(s, e))
            {
                parts.push(part);
            }
        }
    }
    let [parts_a, parts_b] = parts;
    let places = Places::Rounded {
        capture: res.capture(),
    };
    let clip = |a, b| clip::Clip::new(a, b, tol).placed(places, res.zone().mm());
    nodal::touch_in_a_corner([&parts_a, &parts_b], clip, tol, pay)
}

/// How the closed form reads two cylinders on axes that cross, or pass each other within the tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Necks {
    /// Walls of one radius on axes that meet, or read as that: the section's two curves cross in two nodes.
    Nodes,
    /// One wall touches the other from inside: the section's two curves cross in a node there, and pass each other
    /// at the other neck.
    One,
    /// The section is where the stored walls cross: two curves that pass each other at both necks.
    Branches,
    /// The axes lean so little over the shorter wall that the two are parallel within the tolerance there: the walls
    /// stand within two tolerances of each other wherever both are, and no place of a neck can be told.
    Along,
}

/// How far the axis of `a` stands from that of `b` along `z_a x z_b`, with its sign: the triple product of the
/// stored places and directions, exact until it is rounded once, over the length of the cross product. It is
/// the axes' distance the section of the two is computed from, so a caller that reads a seam against that
/// section takes it from here: a difference of two heights far out keeps none of it. `None` for parallel axes.
#[must_use]
pub fn axes_apart(a: &Cylinder, b: &Cylinder) -> Option<f64> {
    let axis = |c: &Cylinder| (c.frame().origin(), c.frame().z().as_vec());
    // `(o_a - o_b) . (z_a x z_b)`: the triple is `(o_b - o_a) . (z_a x z_b)`.
    let (axb, t) = nodal::triple([axis(a), axis(b)]);
    let [x, y, z] = [&axb[0], &axb[1], &axb[2]].map(|e| e.enclosure().mid());
    let apart = -t.enclosure().mid() / Vec3::new(x, y, z).length();
    apart.is_finite().then_some(apart)
}

/// How the closed form reads the section of two cylinders that all but meet in two nodes: its own decision,
/// for a caller that reads a seam against the section before it asks for that, with the `places` it will ask it by.
/// A pair that meets in a node at one neck alone is given as that where the tee takes it ([`nodal`]). Else it is
/// given as two nodes where one sphere is inscribed in both walls to the tolerance, though its walls pass each other
/// at the other neck, and is traced where none is. `None` for any other pair.
///
/// [`Necks::Nodes`] puts a node where the walls may pass each other, so it is said only of a pair whose section
/// **is** given so: the closed form is asked for it, over these extents, and a route before the ellipses' or a step
/// of theirs that declines leaves the pair to the walls as stored. Walls parallel over the extent of either are said
/// to be that alone ([`Necks::Along`]), in either order, though the closed form asks it of the second one's only.
///
/// # Errors
///
/// What `pay` answers. It is asked once, before that section is solved, and not where none has to be.
pub fn necks<E>(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    [acc_a, acc_b]: [Accuracy; 2],
    res: Resolution,
    places: Places,
    pay: impl FnOnce() -> Result<(), E>,
) -> Result<Option<Necks>, E> {
    let reach = coincident(res, acc_a, acc_b);
    let (tol, zone) = (reach.mm(), res.zone().mm());
    let (Some(wa), Some(wb)) = (
        coaxial::Revolution::of(a, ae),
        coaxial::Revolution::of(b, be),
    ) else {
        return Ok(None);
    };
    let walls = [&wa, &wb];
    let Some(pair) = crossing::Pair::of(&wa, &wb, tol) else {
        return Ok(None);
    };
    // The walls as stored: a node at the neck they touch at, if they do at one.
    let stored = pair.touches(tol).then_some(Necks::One);
    if [[&wa, &wb], [&wb, &wa]]
        .iter()
        .any(|[x, y]| quadric::Parallel::of(x, y, tol, zone).is_some())
    {
        return Ok(Some(Necks::Along));
    }
    let capture = match places {
        Places::Rounded { capture } | Places::Read { capture, .. } => Some(capture.mm()),
        Places::AsStored | Places::Stated => None,
    };
    // In the order the closed forms are asked in.
    if nodal::is_tee(walls, tol, capture.is_some()) {
        return Ok(Some(Necks::One));
    }
    let ellipses = pair.node(tol).is_some() || capture.is_some_and(|c| pair.stored(walls, tol, c));
    if !ellipses && stored.is_none() {
        return Ok(Some(Necks::Branches));
    }
    if !ellipses && quadric::one_inscribed(walls, tol).is_none() {
        return Ok(stored);
    }
    pay()?;
    let mut told = quadric::Told::default();
    let how = (ThinLens::Touch, places);
    let _ = coaxial::coaxial_told(a, ae, b, be, reach, zone, how, false, &mut told);
    Ok(if told.nodes {
        Some(Necks::Nodes)
    } else {
        stored
    })
}

/// Whether the section of the cylinders `a` and `b`, nearly equal and their axes not parallel,
/// crosses the ruling of `a` through `at` on both sides of the neck there, where the walls pass
/// within the tolerance: a seam of `a` that dips through `b` by less than the tolerance is then cut
/// at both crossings, and not at one touch. False for any other pair, for one whose branches cross
/// there, and for axes a rounding apart, which may be read as meeting ([`asks_capture`]).
#[must_use]
pub fn seam_crossed(
    (a, ae): (&Surface, &Extent2d),
    (b, be): (&Surface, &Extent2d),
    acc: [Accuracy; 2],
    res: Resolution,
    at: Point3,
) -> bool {
    let (Surface::Cylinder(wall), Surface::Cylinder(other)) = (a, b) else {
        return false;
    };
    let [acc_a, acc_b] = acc;
    let tol = coincident(res, acc_a, acc_b).mm();
    let (Some(ra), Some(rb)) = (
        coaxial::Revolution::of(a, ae),
        coaxial::Revolution::of(b, be),
    ) else {
        return false;
    };
    let first = wall.radius().mm() <= other.radius().mm();
    crossing::Pair::of(&ra, &rb, tol).is_some_and(|p| {
        p.node(tol).is_none() && !p.a_rounding_apart() && p.ruling_crossed(at, first, tol)
    })
}

/// How [`lens_by`] certifies two NURBS nets one surface over their extents.
type Certify<'c> = dyn FnMut(&NurbsSurface<3>, &Extent2d, &NurbsSurface<3>, &Extent2d) -> Option<Vec<Overlap>>
    + 'c;

/// [`intersect_lens`], two NURBS nets certified one surface by `certify`.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, its extents, how it is read and the certificate"
)]
fn lens_by(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
    res: Resolution,
    rims: Rims,
    lens: ThinLens,
    places: Places,
    beyond: Beyond<'_>,
    certify: &mut Certify<'_>,
) -> Closed<Intersection> {
    // The apple and the lemon of one spindle torus, each a procedural revolution. perf: two
    // definition matches per pair, a spindle view each only for a circle revolution.
    if let Some(x) = spindle::parts(a, ae, b, be, tol.mm()) {
        return Closed::Solved(x);
    }
    // A sphere centred on a NURBS revolution's axis: the generator against the sphere
    // (PF1551). perf: one definition match per pair with a sphere.
    if let Some(x) = turned::sphere_revolution(a, ae, b, be, tol) {
        return x;
    }
    // Two NURBS patches of one plane, one a rectangle net, as the plane and the other (row
    // PF2277). perf: a degree check per NURBS pair; a plane test of the other net's points where
    // one is such a net.
    match flat::coplanar(a, ae, b, be, tol, res) {
        Some(Closed::Solved(x)) => return Closed::Solved(x),
        // Left undecided there: only an exact certificate may still tell them one surface (row PF9811).
        Some(_) => {
            if let (Surface::Nurbs(x), Surface::Nurbs(y)) = (a, b)
                && let Some(o) = certify(x, ae, y, be)
            {
                return Closed::Solved(Intersection::Coincident(o));
            }
            return Closed::General;
        }
        None => {}
    }
    match (a, b) {
        // One net (the pin's `base_coincidence_check`, whose first test is one surface): the
        // patches are one surface wherever both extents reach. Elsewhere the net meets itself
        // only along sides it closes over with no period recorded, which are sides of both
        // patches there (no width, dropped as any touch of no width is), or where it crosses
        // itself, which is not looked for, as in the pin.
        (Surface::Nurbs(x), Surface::Nurbs(y)) if std::sync::Arc::ptr_eq(x, y) || x == y => {
            let period = [ParamAxis::U, ParamAxis::V].map(|axis| x.period(axis));
            overlap::one_net(ae, be, period).map_or(Closed::General, |o| {
                Closed::Solved(Intersection::Coincident(o))
            })
        }
        // Two nets certified one surface where both are (the pin's `base_coincidence_check`,
        // its exact coincidence certificate over identity and dihedral maps, research 88): the
        // overlap is bounded by the faces' edges as the pin takes them, before the general
        // method (both Prove and Sample). perf: a control-net box test per NURBS pair; exact
        // knot and pole comparisons over at most ten maps where the boxes meet (PF4463:
        // replaces a sampled trace of each coincident letter wall).
        // Only NURBS pairs: the pin's `is_exact_bspline_definition` (PF4496) takes exact
        // definitions (bound 0), which scx holds as NURBS or analytic surfaces; a procedural
        // face is a fit (a blend's bound is above 0) and is left out, as the pin leaves it.
        (Surface::Nurbs(x), Surface::Nurbs(y)) if let Some(o) = certify(x, ae, y, be) => {
            Closed::Solved(Intersection::Coincident(o))
        }
        // Two nets proved one revolution wherever each starts its turn, or one and a record (row
        // PF6060): the pin's nets of a body and its turned copy are one surface too. perf: one
        // pass over each net of degree 2 one way, for a pair [`certify`] left.
        (Surface::Nurbs(_), Surface::Nurbs(_) | Surface::Procedural(_))
        | (Surface::Procedural(_), Surface::Nurbs(_))
            if let Some(o) = twin::one_turned(a, ae, b, be, tol.mm()) =>
        {
            Closed::Solved(o)
        }
        // Two extrusions along one line (row PF7702): their profiles' crossings, a problem of
        // two plane curves, as the pin takes it (`sm_IntersectGenerators`). perf: the first
        // net's rows compared, the second's where the first is an extrusion.
        (Surface::Nurbs(x), Surface::Nurbs(y))
            if let Some(o) = swept::pair(x, ae, y, be, tol.mm(), res.zone().mm()) =>
        {
            Closed::Solved(o)
        }
        // Twin walls (rows PF1560, PF1577, PF1939): two patches of one procedural record, or
        // revolutions or screws (one screw) of one line, or screws of pieces of one level line or circle, are one surface with one `u` ([`twin`]); walls of
        // one screw on a profile face's edges that meet at a corner ([`screw_corner`], BB2).
        (Surface::Procedural(x), Surface::Procedural(y)) => {
            twin::equal((a, x), ae, (b, y), be, tol.mm())
            .or_else(|| twin::one_line(x, ae, y, be, tol.mm()))
            .or_else(|| twin::one_turned(a, ae, b, be, tol.mm()))
            .or_else(|| twin::one_screwed_line(x, ae, y, be, tol.mm()))
            .or_else(|| twin::one_screw_by_phase(x, ae, y, be, tol.mm()))
            .or_else(|| twin::one_screwed_level(x, ae, y, be, tol.mm()))
            .or_else(|| twin::one_extruded(x, ae, y, be, tol.mm()))
            .or_else(|| screw_corner::square_pair(x, ae, y, be, tol.mm()))
            .or_else(|| screw_corner::axial_band(x, ae, y, be, tol.mm()))
            .or_else(|| screw_meridian::meridian_pair(x, ae, y, be, tol.mm()))
            // Revolutions on one axis meeting only at shared poles (rows PF2641, PF3544, a
            // bend's two sides past its axis). perf: a definition match and an axis test per
            // procedural pair; the generators' control points where on one axis.
            .or_else(|| axis_touch::at_poles(a, ae, b, be, tol.mm()))
            .map(Closed::Solved)
            // Two parts of spindle tori on one axis: circles about it (row PF8463).
            .or_else(|| spindle::coaxial_parts(a, ae, b, be, tol.mm(), res.zone().mm()))
            .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()))
        }
        (_, Surface::Plane(p)) => {
            section::section(a, ae, p, be, tol, res, Order::PlaneSecond, rims, beyond)
        }
        (Surface::Plane(p), _) => section::section(
            b,
            be,
            p,
            ae,
            tol,
            res,
            Order::PlaneFirst,
            rims.swapped(),
            beyond.swapped(),
        )
        .map(Intersection::swapped),
        // An extrusion along the cylinder's axis, else a revolution about it (row PF2241):
        // each route proves its own reading of the net before it solves, and a net read as
        // both (a NURBS cylinder on the axis) is an extrusion. Else a screw's sweep about it, a
        // thread's flank moved off (row PF11534).
        (Surface::Nurbs(n), Surface::Cylinder(c)) => {
            swept::cylinder(n, ae, (b, c), (be, beyond), tol.mm(), res.zone().mm(), true)
                .or_else(|| {
                    swept::revolution((a, n), ae, (b, c), be, tol.mm(), res.zone().mm(), true)
                })
                .or_else(|| screw::net_cylinder(n, ae, (b, c), be, (tol.mm(), true)))
                .map_or_else(
                    || coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()),
                    Closed::Solved,
                )
        }
        (Surface::Cylinder(c), Surface::Nurbs(n)) => swept::cylinder(
            n,
            be,
            (a, c),
            (ae, beyond.swapped()),
            tol.mm(),
            res.zone().mm(),
            false,
        )
        .or_else(|| swept::revolution((b, n), be, (a, c), ae, tol.mm(), res.zone().mm(), false))
        .or_else(|| screw::net_cylinder(n, be, (a, c), ae, (tol.mm(), false)))
        .map_or_else(
            || coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()),
            Closed::Solved,
        ),
        // A screw sweep's wall on the cylinder's axis, or off it (PF2651), the route chosen
        // up front by the axes; a spindle part with the cylinder carrying an end meridian on
        // (PF1551). perf: one definition match each.
        (Surface::Procedural(w), Surface::Cylinder(c)) => {
            match screw_cross::wall_cylinder(w, ae, (b, c), be, tol.mm(), Order::PlaneSecond) {
                Some(x) => Closed::Solved(x),
                None => spindle::end_cylinder(a, ae, b, be, tol.mm())
                    .or_else(|| spindle::coaxial_cylinder(a, ae, b, be, tol.mm()))
                    .or_else(|| oblique::own_circle(a, ae, b, be, tol.mm()))
                    .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm())),
            }
        }
        (Surface::Cylinder(c), Surface::Procedural(w)) => {
            match screw_cross::wall_cylinder(w, be, (a, c), ae, tol.mm(), Order::PlaneFirst) {
                Some(x) => Closed::Solved(x),
                None => spindle::end_cylinder(a, ae, b, be, tol.mm())
                    .or_else(|| spindle::coaxial_cylinder(a, ae, b, be, tol.mm()))
                    .or_else(|| oblique::own_circle(a, ae, b, be, tol.mm()))
                    .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm())),
            }
        }
        // Two tubes of one radius whose centre lines touch: a straight leg on a bend, or two
        // bends in a row (PF1571); two ring tori linked and touching along two circles
        // (PF5216, #32155); two posts' rounded top edges where the posts meet (issue #636). perf:
        // a few dot products per pair of these kinds.
        (Surface::Torus(_), Surface::Cylinder(_) | Surface::Torus(_))
        | (Surface::Cylinder(_), Surface::Torus(_)) => ring_rod_first(a, ae, b, be, tol)
            .unwrap_or_else(|| {
                coaxial::coaxial_lens(a, ae, b, be, tol, res.zone().mm(), (lens, places))
            }),
        // A cone and the extrusion of one of its circles (PF2021: a cone's wall slid aslant).
        // perf: a definition match and a few dot products per pair of these kinds.
        // A screw sweep's wall of a line and a cone on its axis: the section on the net, as
        // the plane's (`screw_plane.rs`, row PF2616: a thread's flank against a chamfer).
        // perf: one definition match and a few dot products more per such pair.
        (Surface::Procedural(w), Surface::Cone(c)) => {
            screw_plane::cone_section(w, ae, (b, c), be, tol.mm(), Order::PlaneSecond)
                .map(Closed::Solved)
                .or_else(|| oblique::own_circle(a, ae, b, be, tol.mm()))
                .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()))
        }
        (Surface::Cone(c), Surface::Procedural(w)) => {
            screw_plane::cone_section(w, be, (a, c), ae, tol.mm(), Order::PlaneFirst)
                .map(Closed::Solved)
                .or_else(|| oblique::own_circle(a, ae, b, be, tol.mm()))
                .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()))
        }
        // A spindle part and a ring torus carrying its end meridian on round a parallel axis
        // (PF3147: the arc after a bend tighter than its section). perf: a definition match
        // and a few dot products per pair of these kinds.
        (Surface::Procedural(_), Surface::Torus(_))
        | (Surface::Torus(_), Surface::Procedural(_)) => spindle::end_torus(a, ae, b, be, tol.mm())
            .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm())),
        // A sphere and the extrusion of one of its circles (a sphere's face slid aslant).
        // perf: a definition match and a few dot products per pair of these kinds.
        (Surface::Procedural(_), Surface::Sphere(_))
        | (Surface::Sphere(_), Surface::Procedural(_)) => {
            oblique::own_circle(a, ae, b, be, tol.mm())
                .unwrap_or_else(|| coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()))
        }
        // A revolution's face and a NURBS face across the plane of its end meridian, the
        // generator reaching the axis at a pole on the face (row PF2641). perf: a definition
        // match per NURBS-procedural pair; for a revolution with a pole on the face, its
        // generator's NURBS and the net's points against each end plane.
        (Surface::Procedural(_), Surface::Nurbs(_))
        | (Surface::Nurbs(_), Surface::Procedural(_)) => {
            meridian_apart::apart(a, ae, b, be, tol.mm()).map_or_else(
                || coaxial::coaxial(a, ae, b, be, tol, res.zone().mm()),
                Closed::Solved,
            )
        }
        (Surface::Cylinder(_) | Surface::Cone(_), Surface::Cylinder(_) | Surface::Cone(_)) => {
            coaxial::coaxial_faced(
                a,
                ae,
                b,
                be,
                tol,
                res.zone().mm(),
                (lens, places),
                rims.facing,
            )
        }
        _ => coaxial::coaxial_lens(
            a,
            ae,
            b,
            be,
            tol,
            res.zone().mm(),
            (ThinLens::Touch, places),
        ),
    }
}

/// Where `a` over `ae` and `b` over `be`, a plane and a cylinder along it, a plane and a
/// sphere, a plane square to a torus's axis at its tube's top or bottom (PF5775), or two
/// cylinders on parallel axes (PF2995), part by no more than [`intersect`]'s
/// tolerance at their nearest: the opened mouth
/// in place of the one tangent line or touch point `intersect` answers by the depth rule
/// (PF2786, PF2787; [`section::mouth`]). The exact section where the quadric passes the plane,
/// else the section where the surfaces part by the zone, its curves recording that as their
/// [`IntersectionCurve::near`]. `None` for any other pair, or a quadric farther than the zone
/// from the plane (a wall at or above the resolution).
#[must_use]
pub fn opened(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Option<Closed<Intersection>> {
    let [acc_a, acc_b] = acc;
    let tol = coincident(res, acc_a, acc_b).mm();
    let zone = res.zone().mm();
    match (a, b) {
        (_, Surface::Plane(p)) => {
            section::mouth::opened(a, ae, p, be, tol, zone, Order::PlaneSecond)
        }
        (Surface::Plane(p), _) => {
            section::mouth::opened(b, be, p, ae, tol, zone, Order::PlaneFirst)
                .map(|c| c.map(Intersection::swapped))
        }
        (Surface::Cylinder(_), Surface::Cylinder(_)) => {
            section::mouth::cylinders(a, ae, b, be, tol, zone)
        }
        _ => None,
    }
}

/// Whether the plane section reads `plane` over `pe` as crossing the cylinder `k` over `ke`
/// within `tol`, as [`intersect`] does for the pair: lines, a conic, or a section it does not
/// close (the general intersector's). Not where it reads one tangent line (the depth rule: the
/// plane within `tol` of the cylinder's generator over the whole height where both faces lie)
/// or nothing (apart, or no deeper than `tol` into the cylinder over that height and off it past
/// `tol` at one end, PF3288). A line edge in a plane that does not cross the cylinder and dips
/// into it by less than the tolerance touches it there (the touch strip); elsewhere it crosses
/// it.
#[must_use]
pub fn plane_crosses_cylinder(
    k: &Cylinder,
    ke: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: Length,
) -> bool {
    section::cylinder_crosses(k, ke, plane, pe, tol.mm())
}

/// The section of `s` over `se` by `plane` over `pe` (module docs), within `tol`'s zone:
/// the curves run along `n_s x n_plane`. [`Closed::General`] for a NURBS surface (but a
/// ruled net whose columns along its degree-one sweep are translates along one vector, cut
/// as its extrusion, PF543, PF1514) and the
/// cases in the module docs' table.
///
/// `tol` is a [`Resolution`], finite and above zero by construction, as [`intersect`]'s
/// is: a zero, negative or non-finite tolerance is refused where it is made
/// (`Resolution::new` is `None`), not here (FU1, 63 §4.14).
#[must_use]
pub fn section_by_plane(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: Resolution,
) -> Closed<Intersection> {
    section::section(
        s,
        se,
        plane,
        pe,
        tol.zone(),
        tol,
        Order::PlaneSecond,
        Rims::default(),
        Beyond::default(),
    )
}

#[cfg(test)]
mod coincide_budget_tests;
#[cfg(test)]
mod exact_net_tests;
#[cfg(test)]
mod sampled_tests;
#[cfg(test)]
mod screw_cone_tests;
#[cfg(test)]
mod screw_corner_tests;
#[cfg(test)]
mod screw_cross_tests;
#[cfg(test)]
mod screw_meridian_tests;
#[cfg(test)]
mod screw_plane_tests;
#[cfg(test)]
mod screw_rows_tests;
#[cfg(test)]
mod screw_touch_tests;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod twin_tests;
