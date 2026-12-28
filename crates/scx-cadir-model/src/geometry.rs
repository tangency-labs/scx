// Written for solidcorex. Apache-2.0.
//! The model's geometry: curves and surfaces as carriers by kind, in the source's own form.
//!
//! Each carrier keeps the form the source gives: a placed carrier stays placed (the reader
//! checks the placement is rigid), a cone stays a cone (a recognition to another kind is the
//! reader's to prove, never silent), and a kind scx does not read is `Other` with its name, so
//! the reader refuses it by name. Lengths and points are in the model's unit, angles in radians,
//! directions need not be unit length (the reader normalises and refuses a zero one).
//!
//! A [`Pcurve`] is a curve in a surface carrier's own parameters (STEP's chart of it: a
//! cylinder's angle in radians and height, a sphere's longitude and latitude), over the
//! parameter of the 3-D curve of the edge it images.

use crate::definition::{CurveForm, Defined};
use crate::model::Sense;

/// A right-handed frame: an origin, its z axis and its x axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// The origin.
    pub origin: [f64; 3],
    /// The z axis (a circle's normal, a cylinder's axis).
    pub axis: [f64; 3],
    /// The x axis (where a circle's parameter is zero); the reader refuses one along `axis`.
    pub x: [f64; 3],
}

/// A placement: the 3×4 matrix `[R | t]` taking a point `p` of the placed carrier to
/// `R p + t`, row by row. The reader accepts it only where `R` is a rotation (rigid).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    /// The rows of `[R | t]`.
    pub rows: [[f64; 4]; 3],
}

/// A curve, by id.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    /// The source's id.
    pub id: String,
    /// Its kind and data.
    pub carrier: CurveCarrier,
}

/// A curve's kind and data.
#[derive(Clone, Debug, PartialEq)]
pub enum CurveCarrier {
    /// The line through `origin` along `direction`, parameterised by length along it.
    Line {
        /// A point on it.
        origin: [f64; 3],
        /// Its direction.
        direction: [f64; 3],
    },
    /// The circle about `frame`'s axis, starting on its x axis.
    Circle {
        /// Its centre and plane.
        frame: Frame,
        /// Its radius.
        radius: f64,
    },
    /// The ellipse about `frame`'s axis, its major axis along x.
    Ellipse {
        /// Its centre and plane.
        frame: Frame,
        /// The semi-axis along x.
        major: f64,
        /// The semi-axis along y.
        minor: f64,
    },
    /// The parabola with its vertex at `frame`'s origin, opening along x.
    Parabola {
        /// Its vertex, axis and plane.
        frame: Frame,
        /// The focal distance.
        focal: f64,
    },
    /// The hyperbola centred at `frame`'s origin, the branch along +x.
    Hyperbola {
        /// Its centre and plane.
        frame: Frame,
        /// The semi-axis along x.
        major: f64,
        /// The semi-axis along y.
        minor: f64,
    },
    /// A NURBS curve.
    Nurbs(NurbsCurve),
    /// A NURBS curve whose points are written multiplied by their weights
    /// ([`SurfaceCarrier::NurbsWeighted`]).
    NurbsWeighted(NurbsCurve),
    /// A NURBS curve that is a line or a conic: its parameter is the net's.
    Form(Box<CurveForm>),
    /// Straight segments through `points` in order.
    Polyline {
        /// The points.
        points: Vec<[f64; 3]>,
    },
    /// A curve of no length (as at a pole, or a cone's apex).
    Degenerate {
        /// Where it is.
        point: [f64; 3],
    },
    /// Another curve, placed.
    Placed {
        /// The curve placed, by id.
        basis: String,
        /// The placement.
        placement: Placement,
    },
    /// A kind scx does not read, by the source's name.
    Other {
        /// The source's name for the kind.
        kind: String,
    },
}

/// A NURBS curve: degree, full knot vector, control points and their weights.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsCurve {
    /// The degree.
    pub degree: u32,
    /// The knot vector, each knot repeated by its multiplicity (`points + degree + 1` of them).
    pub knots: Vec<f64>,
    /// The control points.
    pub points: Vec<[f64; 3]>,
    /// One weight per control point, or `None` for a polynomial curve.
    pub weights: Option<Vec<f64>>,
    /// Whether the source states it periodic.
    pub periodic: bool,
}

/// A surface, by id.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    /// The source's id.
    pub id: String,
    /// Its kind and data.
    pub carrier: SurfaceCarrier,
}

/// A surface's kind and data.
#[derive(Clone, Debug, PartialEq)]
pub enum SurfaceCarrier {
    /// The plane through `frame`'s origin, its normal `frame`'s axis.
    Plane {
        /// Its frame.
        frame: Frame,
    },
    /// The cylinder about `frame`'s axis.
    Cylinder {
        /// Its axis.
        frame: Frame,
        /// Its radius.
        radius: f64,
    },
    /// The cone about `frame`'s axis, of `radius` in the plane through the origin, widening
    /// along the axis at `half_angle`.
    Cone {
        /// Its axis.
        frame: Frame,
        /// Its radius at the origin.
        radius: f64,
        /// The angle between the axis and a line of the cone, in radians.
        half_angle: f64,
    },
    /// The sphere about `frame`'s origin.
    Sphere {
        /// Its centre and poles.
        frame: Frame,
        /// Its radius.
        radius: f64,
    },
    /// The torus about `frame`'s axis.
    Torus {
        /// Its axis.
        frame: Frame,
        /// The radius of the circle of tube centres.
        major: f64,
        /// The tube's radius.
        minor: f64,
    },
    /// A NURBS surface.
    Nurbs(NurbsSurface),
    /// A curve swept along a vector (STEP's `SURFACE_OF_LINEAR_EXTRUSION`).
    Extrusion {
        /// The swept curve, by id.
        profile: String,
        /// The sweep: its direction, and its length for one unit of the surface's v.
        vector: [f64; 3],
    },
    /// A curve revolved about an axis (STEP's `SURFACE_OF_REVOLUTION`).
    Revolution {
        /// The revolved curve, by id.
        profile: String,
        /// A point on the axis.
        origin: [f64; 3],
        /// The axis's direction (the revolution is right-handed about it).
        axis: [f64; 3],
    },
    /// A NURBS surface whose points are written multiplied by their weights, as a kernel that
    /// holds them so has them, `(w x, w y, w z)` beside `w`: dividing here and multiplying there
    /// need not give them back. There is a weight for each point, finite and above 0.
    NurbsWeighted(NurbsSurface),
    /// A surface with a definition, a round or an offset, and its net.
    Defined(Box<Defined>),
    /// Another surface, placed.
    Placed {
        /// The surface placed, by id.
        basis: String,
        /// The placement.
        placement: Placement,
    },
    /// A kind scx does not read, by the source's name.
    Other {
        /// The source's name for the kind.
        kind: String,
    },
}

/// A NURBS surface: degrees, full knot vectors, the control net and its weights.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsSurface {
    /// The degree in u.
    pub u_degree: u32,
    /// The degree in v.
    pub v_degree: u32,
    /// The u knot vector, each knot repeated by its multiplicity.
    pub u_knots: Vec<f64>,
    /// The v knot vector, each knot repeated by its multiplicity.
    pub v_knots: Vec<f64>,
    /// The control net: one row per u index, each row's points by v index.
    pub points: Vec<Vec<[f64; 3]>>,
    /// One weight per control point, in the net's shape, or `None` for a polynomial surface.
    pub weights: Option<Vec<Vec<f64>>>,
    /// Whether the source states it periodic in u.
    pub u_periodic: bool,
    /// Whether the source states it periodic in v.
    pub v_periodic: bool,
}

/// A coedge's image in its face's surface carrier's parameters (a pcurve): a curve in the
/// carrier's own chart (STEP's: a plane's `(u, v)` along its frame's x and y, a cylinder's or
/// a cone's angle in radians and height, a sphere's longitude and latitude, a torus's two
/// angles, a NURBS surface's knot parameters), run over the parameter of its edge's 3-D curve:
/// at the edge's parameter `t` the surface at the pcurve's point is the curve's point at `t`.
/// It is the same curve whichever way the coedge runs.
#[derive(Clone, Debug, PartialEq)]
pub enum Pcurve {
    /// The line `origin + t direction`.
    Line {
        /// Its point at `t = 0`.
        origin: [f64; 2],
        /// Its velocity.
        direction: [f64; 2],
    },
    /// The circle `centre + radius (cos t x + s sin t y)`, `y` the x axis turned a quarter
    /// counter-clockwise and `s` the sense's sign (counter-clockwise when forward).
    Circle {
        /// Its centre.
        centre: [f64; 2],
        /// Where its parameter is zero, from the centre; the reader refuses a zero one.
        x: [f64; 2],
        /// Its radius.
        radius: f64,
        /// Counter-clockwise or clockwise.
        sense: Sense,
    },
    /// The ellipse `centre + major cos t x + s minor sin t y`, as [`Pcurve::Circle`].
    Ellipse {
        /// Its centre.
        centre: [f64; 2],
        /// Its major axis's direction; the reader refuses a zero one.
        x: [f64; 2],
        /// The semi-axis along `x`.
        major: f64,
        /// The semi-axis across it.
        minor: f64,
        /// Counter-clockwise or clockwise.
        sense: Sense,
    },
    /// A NURBS curve in the chart.
    Nurbs(NurbsPcurve),
    /// A NURBS curve in the chart whose points are written multiplied by their weights
    /// ([`SurfaceCarrier::NurbsWeighted`]): `(w u, w v)` beside `w`.
    NurbsWeighted(NurbsPcurve),
}

/// A NURBS curve in a surface's chart: degree, full knot vector, `(u, v)` control points and
/// their weights.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsPcurve {
    /// The degree.
    pub degree: u32,
    /// The knot vector, each knot repeated by its multiplicity (`points + degree + 1` of them).
    pub knots: Vec<f64>,
    /// The control points.
    pub points: Vec<[f64; 2]>,
    /// One weight per control point, or `None` for a polynomial curve.
    pub weights: Option<Vec<f64>>,
}
