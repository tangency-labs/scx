// Written for solidcorex. Apache-2.0.
//! Surfaces that are more than their net: a [`Defined`] carrier holds a surface's NURBS net and
//! what the surface is, a round between two supports, an offset, a screw wall (PF10818); and
//! curves held by a net that is a line, a circle or an ellipse ([`CurveForm`]).
//!
//! - **The net alone builds the face.** It stands where the face is, in the model's unit. A
//!   reader that does not rebuild the definition takes the net and says which face and why.
//! - **What is here is what two kernels both hold.** A definition only one of them has is
//!   written as its net, and the writer names the loss.
//! - **The definition is what was asked for**, in neutral terms: supports, spine, size and
//!   section, not either kernel's working record. The surfaces and curves it is made from are
//!   entities of the model, by id, that no face or edge need lie on, so a round on a round
//!   nests. An id may dangle or go round in a circle; that costs the definition, not the face
//!   ([`faults`]).
//! - **Nothing here is a proof.** [`Claim`], [`ExactClass`], a foot and a stand-in are the
//!   writer's word. A reader proves the definition against the net again.
//!
//! **Parameters, sense and normal.** The parameters of a [`Defined`] surface, and its natural
//! normal `dS/du x dS/dv`, are its net's, whatever the kind, [`Form`] and [`BallPatch`]
//! included. So are a face's domain, pcurves, loop senses and own sense on it, and so is
//! what a definition says of such a surface: a foot, a side, the direction an [`Offset`] moves
//! in. The definition's own parameters are reached only through [`Defined::map`]. In the same
//! way a [`CurveForm`]'s parameter is its net's.
//!
//! **What an id means.** One that names a [`Defined`] surface means its definition, placed, and
//! oriented as its net is; one that names a bare net means the net. With the placement `x = A X +
//! t` and the map's linear part `M`, that orientation is `sign(det A det M) A^-T n`, `n` the
//! definition's own normal. What is made from a definition that cannot be used cannot be used
//! either: it never falls back to the other's net.
//!
//! **Units and spaces.** The net, the lengths of the [`Claim`] and the translation of
//! [`Defined::placement`] are in the unit of the list the surface stands in. The definition, with
//! every surface and curve it names, is in the space and the unit of its [`Source`], or of that
//! same list where [`Defined::source`] is `None`. To take it to the list, change the unit, then
//! apply the placement; a definition inside another goes first. Only lengths change with the
//! unit, those of an analytic surface's parameters with them: never knots, weights, angles or a
//! net's parameters.

mod faults;

pub use faults::{Contradiction, Fault, Faulty, MAX_NESTED, MAX_STEPS, faults};

use core::f64::consts::FRAC_PI_8;

use crate::geometry::{Curve, NurbsCurve, NurbsSurface, Pcurve, Placement, Surface};
use crate::model::{LengthUnit, Sense};

/// A surface with a definition (module docs).
#[derive(Clone, Debug, PartialEq)]
pub struct Defined {
    /// The surface's net, where the face is, in the model's unit.
    pub net: NurbsSurface,
    /// Whether the net's points are written multiplied by their weights
    /// ([`SurfaceCarrier::NurbsWeighted`]).
    pub weighted: bool,
    /// What the surface is.
    pub definition: SurfaceDefinition,
    /// The [`Source`] its surfaces and curves are looked up in, by id; `None` for the lists it
    /// stands in itself, a source's where it stands in one.
    pub source: Option<String>,
    /// From the definition's space, in the model's unit, to where the surface is; `None` where
    /// they are one. A similarity ([`similarity`]): unlike a placed carrier's it may mirror and
    /// scale.
    pub placement: Option<Placement>,
    /// From the net's parameters to the definition's; `None` where the writer has no such map (a
    /// round led by its own rational arcs). Nothing is then said of the parameters, not that
    /// they are the same.
    pub map: Option<UvMap>,
    /// How far the writer says the net is from the definition.
    pub claim: Claim,
}

/// A curve held by a net that is a line, a circle or an ellipse. The curve is the net: an edge's interval,
/// its direction and every pcurve on it run in the net's parameter, and the exact curve's own
/// parameter is used nowhere in the model.
#[derive(Clone, Debug, PartialEq)]
pub struct CurveForm {
    /// The line, circle or ellipse it is, or one of those placed, by id.
    pub exact: String,
    /// The net.
    pub net: NurbsCurve,
    /// Whether the net's points are written multiplied by their weights.
    pub weighted: bool,
    /// How near the two are stated to be; `None` where the writer says nothing of it.
    pub within: Option<f64>,
}

/// Surfaces and curves of another document or unit, for the definitions made from them. Their
/// ids are looked up here only, so none is mistaken for one of the model's.
#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    /// Its id in this model.
    pub id: String,
    /// The unit of its lengths, and of those in the definitions that name it.
    pub units: LengthUnit,
    /// The surfaces.
    pub surfaces: Vec<Surface>,
    /// The curves.
    pub curves: Vec<Curve>,
}

/// An affine map of parameters: `(u, v) = offset + scale (p, q)`, `(p, q)` the net's parameters,
/// or its `(v, u)` where `swapped`: exchanged first, then scaled, then moved. Where an odd number
/// of the exchange and the negative scales holds, the two normals are opposite.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UvMap {
    /// The offsets.
    pub offset: [f64; 2],
    /// The scales; negative where the net runs the other way.
    pub scale: [f64; 2],
    /// Whether the net's two parameters are exchanged first.
    pub swapped: bool,
}

/// The writer's statement of its net's distance from the definition. A reader checks it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Claim {
    /// The largest distance stated, in the model's unit; `None` where the writer has none.
    pub bound: Option<f64>,
    /// What the writer has the distance from.
    pub basis: ClaimBasis,
    /// What the distance is to.
    pub against: Against,
    /// The tolerance the net was fitted to, where it was fitted.
    pub aim: Option<f64>,
}

/// What a [`Claim`]'s distance comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ClaimBasis {
    /// The writer proved it.
    Proved,
    /// The writer measured or estimated it.
    Estimated,
}

/// What a [`Claim`]'s distance is measured to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Against {
    /// The definition.
    Definition,
    /// The offset of the base's net, not of the base's own definition: the base's distance and
    /// the turn of its normal come on top. It says nothing of which surface is offset.
    BaseNet,
}

/// What a surface is.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum SurfaceDefinition {
    /// A round or a chamfer between two supports.
    Blend(Box<Blend>),
    /// A surface moved along its normal.
    Offset(Offset),
    /// A profile carried by a screw motion: a thread's flank, a coil.
    ScrewWall(Box<ScrewWall>),
    /// A piece of a sphere whose net has parameters of its own.
    BallPatch(BallPatch),
    /// An analytic surface of which the net is a form with parameters of its own.
    Form(Form),
}

/// A round or a chamfer: the surface a section between two supports runs through as it follows
/// a spine. At the spine's parameter `u` the section's centre lies in the plane square to the
/// spine there; `v` is 0 at the first support's foot and 1 at the second's.
#[derive(Clone, Debug, PartialEq)]
pub struct Blend {
    /// The two surfaces it joins.
    pub supports: [Support; 2],
    /// The curve its stations follow, by id: the edge, or the line of centres. `None` where the
    /// writer has none (a ball, a round of an exact class).
    pub spine: Option<String>,
    /// Its size. A straight section takes offsets, setbacks or a law, a round one a radius or a
    /// law, a smooth one a radius ([`Self::is_a_kind`]). An exact chord's is [`Size::Offsets`],
    /// [`ClassInputs::offsets`] as they stand.
    pub size: Size,
    /// Its section.
    pub section: Section,
    /// A chamfer's size as it was asked for, true at one angle between the supports.
    /// [`Self::size`] is what holds; where the two disagree neither does ([`Contradiction`]).
    pub asked: Option<Asked>,
    /// The closed form the writer says it has, and what it was read with. A hint: a reader may
    /// ignore it and never trusts it.
    pub exact: Option<ExactClass>,
}

/// The closed form a writer says a round has.
#[derive(Clone, Debug, PartialEq)]
pub struct ExactClass {
    /// Its name for it (`"line"`, `"circle"`, `"conic_pair"`).
    pub class: String,
    /// Its name for the net's kind (`"cylinder"`, `"torus"`).
    pub net_kind: Option<String>,
    /// How the net runs along the spine.
    pub along: Option<SpineMap>,
    /// What the class is told by.
    pub inputs: Option<ClassInputs>,
}

/// How a net runs along a spine: at `w`, the net's `u` (its `v` where `along_v`), the spine's
/// parameter is `offset + scale w`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpineMap {
    /// The spine's parameter where `w` is 0.
    pub offset: f64,
    /// The spine's parameter for one of `w`.
    pub scale: f64,
    /// Whether the net runs along the spine in its `v`.
    pub along_v: bool,
}

/// What an exact class is told by, besides the supports.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClassInputs {
    /// Parameters on each support.
    pub uv: [[f64; 2]; 2],
    /// The ball's centre's signed distance from each support, along its natural normal.
    pub offsets: [f64; 2],
    /// A centre of the ball.
    pub centre: [f64; 3],
    /// The distance within which places count as one.
    pub within: f64,
    /// Whether the round is the ball's piece where one offset shrinks to a point or line the
    /// other passes through.
    pub ball_on_collapsed: bool,
    /// Whether the radii can change along the edge.
    pub radii_can_change: bool,
}

/// A chamfer's size as asked, turned to offsets at one angle between the supports.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Asked {
    /// The size asked for.
    pub size: AskedSize,
    /// The angle between the supports it was turned at, in radians.
    pub wedge: f64,
}

/// What a chamfer was asked by.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum AskedSize {
    /// How far each foot lies back from the edge.
    Setbacks([f64; 2]),
    /// How far the first foot lies back from the edge, and the chamfer's angle to the first
    /// support, in radians.
    DistanceAngle {
        /// The distance.
        distance: f64,
        /// The angle.
        angle: f64,
    },
    /// The distance between the feet.
    Chord(f64),
}

/// One of a blend's two supports.
#[derive(Clone, Debug, PartialEq)]
pub struct Support {
    /// The surface, by id.
    pub surface: String,
    /// Whether the ball lies along the surface's natural normal or against it, where stated.
    pub side: Option<Sense>,
    /// Where the section meets it, in the surface's parameters, over the spine's: where a
    /// reader starts to solve, not a statement of the exact foot.
    pub foot: Option<Pcurve>,
    /// The writer's name for its analytic kind, where it states no more (`"sphere"`).
    pub stated_kind: Option<String>,
    /// The analytic surface the writer says it is, where the surface is a net.
    pub stands_for: Option<StandsFor>,
}

/// The analytic surface a support stands for, and where the writer says so.
#[derive(Clone, Debug, PartialEq)]
pub struct StandsFor {
    /// The analytic surface, by id.
    pub surface: String,
    /// The support's parameters it holds over: the lowest `(u, v)`, then the highest; `None`
    /// where the writer says nothing of it.
    pub over: Option<[[f64; 2]; 2]>,
    /// How near the two are stated to be; `None` where the writer says nothing of it.
    pub within: Option<f64>,
    /// From the support's parameters to the analytic surface's, where the writer states it: a
    /// plane's own two scales, signed, are its `scale`.
    pub map: Option<UvMap>,
}

/// A blend's size, the same at every station unless it is a law.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Size {
    /// The ball's radius.
    Constant(f64),
    /// How far one point stands off each support, its feet the section's ends: signed along the
    /// support's natural normal, turned over where [`Support::side`] is reversed.
    Offsets([f64; 2]),
    /// How far each foot lies back, along its support's tangent plane, from where the tangent
    /// planes at the two feet meet, at every station: the offsets follow from the angle there.
    Setbacks([f64; 2]),
    /// A radius that varies along the spine.
    Law(RadiusLaw),
}

/// A radius varying along the spine: a NURBS function of its parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct RadiusLaw {
    /// Which round it is the radius of.
    pub stations: Stations,
    /// The degree.
    pub degree: u32,
    /// The full knot vector.
    pub knots: Vec<f64>,
    /// The control values.
    pub values: Vec<f64>,
    /// One weight per value, or `None`.
    pub weights: Option<Vec<f64>>,
    /// Whether the values are multiplied by their weights.
    pub weighted: bool,
}

/// Which round a varying radius makes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Stations {
    /// Each section lies in the plane of the ball's centre and its feet.
    CrossSection,
    /// The envelope of the balls.
    RollingBall,
}

/// A blend's section between its feet.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Section {
    /// Straight.
    Chord,
    /// The ball's arc.
    Circle,
    /// A curve that meets both supports with more than their tangents.
    Smooth {
        /// How smoothly it meets them.
        order: SmoothOrder,
        /// How full it is.
        fullness: Fullness,
    },
}

/// How smoothly a section meets its supports.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SmoothOrder {
    /// With their curvature.
    G2,
    /// And its first derivative.
    G3,
    /// And its second.
    G4,
}

/// How full a smooth section is: a rule, whose weight follows the angle between the supports,
/// or one weight at every station. Neither can be written as the other.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Fullness {
    /// It bounds the area the circular round would.
    EqualArea,
    /// Its curvature has one peak, flat at the middle.
    Unimodal,
    /// Its radius of curvature at the middle.
    MiddleRadius(f64),
    /// One weight, finite and below 1, often below 0; a kernel's marker for a rule is written as
    /// that rule.
    Weight(f64),
}

/// A surface moved along its normal.
#[derive(Clone, Debug, PartialEq)]
pub struct Offset {
    /// The surface moved, by id: a [`Defined`] one's definition, or a bare net itself.
    pub base: String,
    /// The distance along its natural normal; signed.
    pub distance: f64,
}

/// An analytic surface behind a net that has parameters of its own.
#[derive(Clone, Debug, PartialEq)]
pub struct Form {
    /// The analytic surface, by id.
    pub surface: String,
    /// The analytic surface's parameters where the net's own begin (a torus's tube angle).
    pub start: Option<[f64; 2]>,
}

/// A profile carried by a screw motion: `u` along the turns, `v` the profile's parameter. On the
/// span between two stations, of middle `m` and width `w`, the turn at `u` is
/// `m + 2 atan(tan(w / 4) 2 (u - m) / w)`, as a rational arc's is; at the stations it is `u`.
/// The profile lies where it is drawn at no turn. At a turn `t` it is moved by [`Self::radial`],
/// turned by `t`, right-handed about the axis, and raised by `pitch t / 2 pi`.
#[derive(Clone, Debug, PartialEq)]
pub struct ScrewWall {
    /// The curve carried, by id.
    pub profile: String,
    /// The profile's parameters used, rising, inside its own domain.
    pub range: [f64; 2],
    /// A point of the axis.
    pub origin: [f64; 3],
    /// Its direction.
    pub axis: [f64; 3],
    /// The rise for one whole turn; positive where right-handed about the axis.
    pub pitch: f64,
    /// How the profile moves in or out as it turns (a taper).
    pub radial: Option<RadialLaw>,
    /// The turns the net is cut at, rising, in radians: the first and the last are where the wall
    /// ends. A half angle is at most an eighth of pi, so two are at most a quarter of pi apart, and
    /// the stations' own rounding.
    pub stations: Vec<f64>,
}

/// How far a stored half angle may be from half its span's width, for one of the wall's largest
/// station.
///
/// A run's stations are `from + (to - from) k / n` and its half angle `(to - from) / 2 n`, each
/// step rounded. With `M` the largest station, a station is off by at most `2.5 ε M` (two
/// roundings of a term up to `2 M`, one of the sum), half the difference of two by no more, and
/// the half angle's own rounding and the width's add at most `ε M`: `3.5 ε M` in all.
const STATION: f64 = 4.0 * f64::EPSILON;

/// Whether a wall that keeps a half angle for each span of `stations` is a [`ScrewWall`], whose
/// half angles are half the widths: each span's is, but for the rounding of the stations. The
/// rounding follows the length of the run a station was made in, not the station's own size, so
/// the largest station of the wall stands for it. A half angle is above 0 and at most an eighth of
/// pi, and half of each width is above that rounding, as in [`ScrewWall::is_a_wall`].
///
/// This compares the angles with the widths and tells no more: a single station with no angles
/// passes, and so do stations more than a turn apart. That they are a wall's is for
/// [`ScrewWall::is_a_wall`] to say, so ask both.
///
/// Only the writer has the half angles: it asks before it leaves them out.
#[must_use]
pub fn half_angles_follow(stations: &[f64], half_angles: &[f64]) -> bool {
    let most = stations.iter().fold(0.0_f64, |m, t| m.max(t.abs()));
    stations.len() == half_angles.len() + 1
        && stations
            .iter()
            .zip(stations.iter().skip(1))
            .zip(half_angles)
            .all(|((a, b), h)| {
                let (half, rounding) = (0.5 * (b - a), STATION * most);
                (h - half).abs() <= rounding && half > rounding && *h > 0.0 && *h <= FRAC_PI_8
            })
}

/// A move square to a screw's axis: straight between its points, still past them.
#[derive(Clone, Debug, PartialEq)]
pub struct RadialLaw {
    /// The direction moved along at no turn; it turns with the profile.
    pub direction: [f64; 3],
    /// The turns, rising, in radians.
    pub angles: Vec<f64>,
    /// The distance moved at each.
    pub offsets: Vec<f64>,
}

/// A piece of a sphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BallPatch {
    /// The sphere's centre.
    pub centre: [f64; 3],
    /// Its radius.
    pub radius: f64,
}

/// The entities a definition is made from, one id for each time it is named, in the fields' order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Uses {
    /// Surfaces, by id.
    pub surfaces: Vec<String>,
    /// Curves, by id.
    pub curves: Vec<String>,
}

impl Uses {
    fn support(&mut self, s: &Support) {
        self.surfaces.push(s.surface.clone());
        if let Some(a) = &s.stands_for {
            self.surfaces.push(a.surface.clone());
        }
    }
}

impl SurfaceDefinition {
    /// Its kind's name, as the JSON form writes it.
    #[must_use]
    pub fn kind(&self) -> &'static str {
        match self {
            Self::Blend(_) => "blend",
            Self::Offset(_) => "offset",
            Self::ScrewWall(_) => "screw_wall",
            Self::BallPatch(_) => "ball_patch",
            Self::Form(_) => "form",
        }
    }

    /// The surfaces and curves it names itself (not those they are made from in turn).
    #[must_use]
    pub fn uses(&self) -> Uses {
        let mut out = Uses::default();
        match self {
            Self::Blend(b) => {
                for s in &b.supports {
                    out.support(s);
                }
                if let Some(spine) = &b.spine {
                    out.curves.push(spine.clone());
                }
            }
            Self::Offset(o) => out.surfaces.push(o.base.clone()),
            Self::ScrewWall(w) => out.curves.push(w.profile.clone()),
            Self::Form(f) => out.surfaces.push(f.surface.clone()),
            Self::BallPatch(_) => {}
        }
        out
    }
}

/// 64 ε: how far a placement's columns may be from square to each other and of one length, for
/// one of 1.
const SIMILARITY: f64 = 64.0 * f64::EPSILON;

/// What a placement that keeps shapes does to them. Its scale is the mean of three that may
/// differ by 64 ε, so it carries no proved bound from one side of the placement to the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Similarity {
    /// The length one unit becomes.
    pub scale: f64,
    /// Whether it turns a right hand into a left.
    pub mirrored: bool,
}

/// What `p` does, where it is a similarity; `None` where it shears, flattens or stretches one way
/// more than another, or holds a number that is not finite.
#[must_use]
pub fn similarity(p: &Placement) -> Option<Similarity> {
    let [a, b, c] = p.rows;
    if ![a, b, c].iter().flatten().all(|x| x.is_finite()) {
        return None;
    }
    // Relative to its largest number, so that squares neither vanish nor overflow.
    let [[ax, ay, az, _], [bx, by, bz, _], [cx, cy, cz, _]] = [a, b, c];
    let most = [ax, ay, az, bx, by, bz, cx, cy, cz]
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    if most <= 0.0 {
        return None;
    }
    let n = |x: f64| x / most;
    let columns = [
        [n(ax), n(bx), n(cx)],
        [n(ay), n(by), n(cy)],
        [n(az), n(bz), n(cz)],
    ];
    let dot = |[a, b, c]: [f64; 3], [x, y, z]: [f64; 3]| a * x + b * y + c * z;
    let [x, y, z] = columns;
    let lengths = [dot(x, x).sqrt(), dot(y, y).sqrt(), dot(z, z).sqrt()];
    let [lx, ly, lz] = lengths;
    if lengths.iter().any(|&l| l <= 0.0) {
        return None;
    }
    let mean = (lx + ly + lz) / 3.0;
    let square = [(x, y, lx * ly), (x, z, lx * lz), (y, z, ly * lz)]
        .iter()
        .all(|&(p, q, l)| (dot(p, q) / l).abs() <= SIMILARITY);
    if !square || lengths.iter().any(|&l| (l / mean - 1.0).abs() > SIMILARITY) {
        return None;
    }
    let [[x0, x1, x2], [y0, y1, y2], _] = columns;
    let turned = [x1 * y2 - x2 * y1, x2 * y0 - x0 * y2, x0 * y1 - x1 * y0];
    let scale = mean * most;
    (scale.is_finite() && scale > 0.0).then_some(Similarity {
        scale,
        mirrored: dot(turned, z) < 0.0,
    })
}
