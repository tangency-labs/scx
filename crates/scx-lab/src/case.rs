// Written for solidcorex. Apache-2.0.
//! What a case script declares: its parameters, the recipe of shapes it builds, what it
//! expects of them, and its sweeps and gate points. A script run builds only this
//! description; [`crate::run`] evaluates it, so declaring a case costs no kernel work.

use std::collections::{BTreeMap, BTreeSet};

/// A parameter's value at a point.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// A number.
    Num(f64),
    /// One of a choice's options.
    Text(String),
}

impl Value {
    /// The value as a point's key writes it: a number in its shortest round-trip form.
    #[must_use]
    pub fn text(&self) -> String {
        match self {
            Self::Num(x) => format!("{x:?}"),
            Self::Text(s) => s.clone(),
        }
    }
}

/// A point of a case: a value for some of its parameters (the rest take their defaults).
pub type Point = BTreeMap<String, Value>;

/// What a parameter may take.
#[derive(Debug, Clone, PartialEq)]
pub enum Range {
    /// A number in `[min, max]`, in `unit`.
    Number {
        /// The least value.
        min: f64,
        /// The greatest value.
        max: f64,
        /// The unit, as text ("mm", "deg").
        unit: String,
    },
    /// One of these options.
    Choice(Vec<String>),
}

/// A parameter a script declares with `param` or `choice`.
#[derive(Debug, Clone, PartialEq)]
pub struct Param {
    /// Its name.
    pub name: String,
    /// Its value when a point does not give one.
    pub default: Value,
    /// What it may take.
    pub range: Range,
}

impl Param {
    /// Whether `v` is a value this parameter may take.
    #[must_use]
    pub fn admits(&self, v: &Value) -> bool {
        match (&self.range, v) {
            (Range::Number { min, max, .. }, Value::Num(x)) => (*min..=*max).contains(x),
            (Range::Choice(options), Value::Text(s)) => options.contains(s),
            _ => false,
        }
    }
}

/// A placement: the origin, the z axis and a hint for the x axis (the frame's x is the hint
/// made square to z).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    /// The origin.
    pub origin: [f64; 3],
    /// The z axis.
    pub z: [f64; 3],
    /// The x axis hint.
    pub x: [f64; 3],
}

/// A Boolean.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// What is in either.
    Union,
    /// What is in the first and not the second.
    Subtract,
    /// What is in both.
    Intersect,
    /// The first with the second's sections cut into its faces and edges, nothing added or
    /// removed (PF5990): a face split where the tool's surface crosses it.
    Imprint,
}

/// A blend's section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendKind {
    /// A round of the given radius.
    Round,
    /// An equal-distance chamfer.
    Chamfer,
    /// A chamfer whose edges are those of a round of the given radius (`#{ size: "radius" }`,
    /// PF11637).
    ChamferByRadius,
    /// A circular round sized by the width of its chord (PF7661).
    Chord,
    /// The curvature-continuous round of the area a ball of the given radius takes off (PF7661).
    Curvature,
}

/// A primitive's face, named by its outward normal in the primitive's frame (a box's six,
/// a cylinder's two caps), or a cylinder's round wall.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FaceName {
    /// The face whose outward normal is the frame's `-x`.
    MinusX,
    /// `+x`.
    PlusX,
    /// `-y`.
    MinusY,
    /// `+y`.
    PlusY,
    /// `-z` (a box's or a cylinder's bottom).
    MinusZ,
    /// `+z` (a box's or a cylinder's top).
    PlusZ,
    /// A cylinder's round wall.
    Side,
}

impl FaceName {
    /// Every name, in order.
    pub const ALL: [Self; 7] = [
        Self::MinusX,
        Self::PlusX,
        Self::MinusY,
        Self::PlusY,
        Self::MinusZ,
        Self::PlusZ,
        Self::Side,
    ];

    /// The name a script writes.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::MinusX => "-x",
            Self::PlusX => "+x",
            Self::MinusY => "-y",
            Self::PlusY => "+y",
            Self::MinusZ => "-z",
            Self::PlusZ => "+z",
            Self::Side => "side",
        }
    }

    /// The face a script names.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|f| f.name() == name)
    }

    /// The face of a primitive whose outward normal is `n`, given in the primitive's frame: a
    /// coordinate axis within `1e-9`, else `None`.
    #[must_use]
    pub fn of_normal(n: [f64; 3]) -> Option<Self> {
        const TOL: f64 = 1e-9;
        let axis = |i: usize| {
            n.iter().enumerate().all(|(j, c)| {
                if j == i {
                    (c.abs() - 1.0).abs() <= TOL
                } else {
                    c.abs() <= TOL
                }
            })
        };
        let pick = |i: usize, minus: Self, plus: Self| {
            axis(i).then(|| {
                if n.get(i).is_some_and(|c| *c < 0.0) {
                    minus
                } else {
                    plus
                }
            })
        };
        pick(0, Self::MinusX, Self::PlusX)
            .or_else(|| pick(1, Self::MinusY, Self::PlusY))
            .or_else(|| pick(2, Self::MinusZ, Self::PlusZ))
    }
}

/// Where a face comes from: a primitive (its node) and which of its faces, where the
/// primitive names its faces (a box, a cylinder); a sphere's or a torus's one face has no name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Origin {
    /// The primitive's node.
    pub node: usize,
    /// Which of its faces.
    pub face: Option<FaceName>,
    /// Taken over by a blend's face from one of the two it joins (`run`'s `joined_origins`), not the
    /// face's own.
    pub joined: bool,
}

/// One side of an [`Edges::Between`]: every face descended from a shape's primitives, or the faces
/// descended from one named face of a primitive (`face(shape, "-x")`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Pick {
    /// The faces descended from any primitive of this shape.
    Shape(usize),
    /// The faces descended from this face of the primitive at this node.
    Face(usize, FaceName),
}

impl Pick {
    /// The shape it names.
    #[must_use]
    pub const fn node(self) -> usize {
        match self {
            Self::Shape(n) | Self::Face(n, _) => n,
        }
    }
}

/// What a round larger than a face beside its edge does at that face's far edge
/// (`#{ overflow: "keep_edges" | "roll_past" }`): scx's `scx_blend::EdgeOverflow`, the pin's
/// `solidcore_ops::blend::EdgeOverflow`, the same two laws.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Overflow {
    /// The ball stays tangent to the other face and passes through the far edge, which stays.
    KeepEdges,
    /// The round rolls on past the far edge on the face continued and is trimmed at its
    /// crease with the face beyond, swallowing the edge.
    RollPast,
}

/// What a blend does where a wall stands on its face inside its band (`#{ wall_foot: "stop" |
/// "cut_under" }`): scx's `scx_blend::WallFoot` (PF5612, PF6819). The pin has no such choice (its
/// rounds stop there and its chamfers cut under) and answers as it does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Foot {
    /// The blend stops on the wall carried down.
    Stop,
    /// The blend's section is cut under the wall's foot too.
    CutUnder,
}

impl Foot {
    /// The name a script writes.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Stop => "stop",
            Self::CutUnder => "cut_under",
        }
    }

    /// The choice a script names.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        [Self::Stop, Self::CutUnder]
            .into_iter()
            .find(|f| f.name() == name)
    }
}

impl Overflow {
    /// The name a script writes.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::KeepEdges => "keep_edges",
            Self::RollPast => "roll_past",
        }
    }

    /// The law a script names.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        [Self::KeepEdges, Self::RollPast]
            .into_iter()
            .find(|o| o.name() == name)
    }
}

/// What closes a round's end where the face its edge ends on stops at the wall
/// (`#{ surface: "tangent" | "follow" }`): scx's `scx_blend::SurfaceExtension`. The pin always
/// follows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Extension {
    /// The face's tangent plane at the wall.
    Tangent,
    /// The face's own surface carried on.
    Follow,
}

impl Extension {
    /// The law a script names.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        match name {
            "tangent" => Some(Self::Tangent),
            "follow" => Some(Self::Follow),
            _ => None,
        }
    }
}

/// One shape of the recipe. Operands are earlier nodes, by index.
#[derive(Debug, Clone, PartialEq)]
pub enum Node {
    /// A cylinder of `radius` about the place's z axis from `z = 0` to `z = height`.
    Cylinder {
        /// Its placement.
        at: Place,
        /// Its radius.
        radius: f64,
        /// Its height.
        height: f64,
    },
    /// A sphere of `radius` about the place's origin: its poles on the place's z axis, its
    /// seam the meridian through its x axis.
    Sphere {
        /// Its placement.
        at: Place,
        /// Its radius.
        radius: f64,
    },
    /// A ring torus about the place's z axis: its tube of radius `minor` circles the axis at
    /// `major` in the place's `z = 0` plane.
    Torus {
        /// Its placement.
        at: Place,
        /// The radius of the tube's centre circle.
        major: f64,
        /// The tube's radius.
        minor: f64,
    },
    /// The box `[0, size]` in the place's coordinates.
    Block {
        /// Its placement.
        at: Place,
        /// Its sizes along x, y and z.
        size: [f64; 3],
    },
    /// A Boolean of two earlier shapes.
    Boolean {
        /// Which.
        op: Op,
        /// The body edited.
        a: usize,
        /// The tool.
        b: usize,
    },
    /// One blend of `body`'s edges chosen by origin: those each selection picks ([`Edges`]).
    Blend {
        /// The body blended.
        body: usize,
        /// Which of its edges are blended: one selection or more.
        from: Vec<Edges>,
        /// Round or chamfer.
        kind: BlendKind,
        /// The radius or chamfer distance.
        size: f64,
        /// A round's own radius for each selection of `from`, all in one blend (PF8694); none
        /// where `size` is every selection's. An edge two selections pick takes the first's.
        sizes: Vec<f64>,
        /// The overflow law asked, else each kernel's default (both keep the edges).
        overflow: Option<Overflow>,
        /// What the blend does at a wall's foot inside its band, else scx's default (it stops).
        wall_foot: Option<Foot>,
        /// The surface extension asked, else scx's default (the pin has one law, follow).
        extension: Option<Extension>,
        /// One plane in place of a flat both of whose edges are chamfered wider than it, and of its
        /// two edges, where the default is a ridge (`#{ one_plane: true }`: scx's
        /// `scx_blend::ChamfersMeet`, PF8849). The pin has no such choice and builds the ridge.
        one_plane: bool,
        /// A round's radius law along its edges, `size` its radius at the start
        /// ([`crate::law`], PF6354); none for a constant size.
        law: Option<crate::law::Law>,
        /// How far back along its edges every corner of three or more of them is set
        /// (PF6565), else each kernel's default.
        setback: Option<f64>,
        /// Whether a corner of two of them beside an edge that stays sharp is set back and
        /// filled (row PF8521), else each kernel's default (a mitre).
        turns_set_back: bool,
    },
    /// A tapered extrusion of a profile ([`crate::taper`]).
    Tapered(crate::taper::Tapered),
    /// A profile pulled straight up ([`crate::extruded`], PF7661).
    Extruded(crate::extruded::Extruded),
    /// The outline of a shape's flat face pulled up from it ([`crate::extruded::Raised`]).
    Raised(crate::extruded::Raised),
    /// A loft from one profile to another ([`crate::loft`]).
    Loft(crate::loft::Loft),
    /// A loft through two or more profiles held to guide rails ([`crate::railed`]).
    Railed(crate::railed::Railed),
    /// A profile swept along a path, twisted and scaled ([`crate::swept`], PF6366).
    Swept(crate::swept::Swept),
    /// A profile turned the whole way round an axis ([`crate::revolved`], PF7134).
    Revolved(crate::revolved::Revolved),
    /// Faces of a shape moved along their normals ([`crate::push`], PF7643).
    Pushed(crate::push::Pushed),
    /// A copy of a shape turned about a line ([`crate::revolved::Turned`], PF7134).
    Turned(crate::revolved::Turned),
    /// A copy of a shape mirrored, moved or scaled ([`crate::moved::Moved`], PF9590).
    Moved(crate::moved::Moved),
    /// A profile swept along a screw ([`crate::moved::Threaded`], PF9590).
    Threaded(crate::moved::Threaded),
    /// Several shapes as one result, each a body of its own ([`crate::moved::bodies`], PF9590).
    Bodies(Vec<usize>),
    /// An open sheet, a path pulled straight sideways ([`crate::sheet`], PF6665).
    Sheet(crate::sheet::Sheet),
    /// A sheet cut where a tool sheet crosses it, the regions picked kept
    /// ([`crate::sheet::trim`]).
    Trim {
        /// The sheet trimmed.
        body: usize,
        /// The tool.
        tool: usize,
        /// The points whose nearest regions are kept.
        keep: Vec<[f64; 3]>,
    },
    /// A body cut by a tool sheet, one piece kept ([`crate::sheet::split`]).
    Split {
        /// The sheet or solid split.
        body: usize,
        /// The tool.
        tool: usize,
        /// The point the piece kept is at.
        at: [f64; 3],
    },
    /// Sheets stitched into one along the edges they share ([`crate::sheet::stitched`], PF7243).
    Stitched(Vec<usize>),
    /// A sheet made a solid of one thickness ([`crate::sheet::Thick`], PF7243).
    Thickened(crate::sheet::Thick),
    /// A body hollowed to a wall ([`crate::hollow::Shell`], PF7686).
    Shell(crate::hollow::Shell),
    /// Faces of a body drafted ([`crate::hollow::Draft`], PF7687).
    Draft(crate::hollow::Draft),
}

/// Which edges of its body a blend takes, chosen by the faces they bound.
#[derive(Debug, Clone, PartialEq)]
pub enum Edges {
    /// The edges of the blended body at these points ([`crate::hollow::edges_at`], PF7686).
    At {
        /// A point on each edge.
        points: Vec<[f64; 3]>,
    },
    /// The edges of the outer boundary of the faces at these points
    /// ([`crate::hollow::outline_at`], PF11176).
    Outline {
        /// A point on each face.
        points: Vec<[f64; 3]>,
    },
    /// `between(a, b)`: those between a face side `a` picks and a face side `b` picks
    /// ([`Pick`]: a shape's primitives' faces, or one named face of a primitive).
    Between(Pick, Pick),
    /// `in_plane(of, point, normal)` (PF5895): every edge of a planar face descended from a
    /// primitive of `of` that lies in the plane through `point` square to `normal` (either
    /// side): a box's top face's edges, say. Plane faces are matched, and a NURBS face whose
    /// control points all lie in the plane ([`net_in_plane`]): the NURBS switch's image of a
    /// plane face, so a selection takes the same edges with the switch on (PF6036).
    InPlane {
        /// The shape whose descendants' faces are matched.
        of: usize,
        /// A point of the plane.
        point: [f64; 3],
        /// The plane's normal (any length but zero).
        normal: [f64; 3],
    },
    /// `meeting(of, point_a, normal_a, point_b, normal_b)` (PF5990): the edges between a
    /// planar face of `of`'s descendants in plane `a` and one in plane `b`, each plane as
    /// [`Edges::InPlane`] matches it: a box's one top edge, say, or one side wall's top edge
    /// of a drafted extrusion.
    Meeting {
        /// The shape whose descendants' faces are matched.
        of: usize,
        /// The two planes, each a point of it and its normal.
        planes: [([f64; 3], [f64; 3]); 2],
    },
    /// `convex(of)` / `concave(of)` (lab-rotate-edges-1): every edge of a face descended from a
    /// primitive of `of` whose two faces meet at less (convex) or more (concave) than 180
    /// degrees inside the material, read at the edge's middle ([`bend_of`]). Both kernels'
    /// bodies are read by the one scx reading (the pin's opened into scx), so both pick
    /// alike, with the NURBS switch on or off.
    ///
    /// The contract is the midpoint's bend, not the whole edge's: an edge whose bend changes
    /// along it (convex at one end, concave at the other) is taken by the side at its curve's
    /// parameter midpoint, which a reparameterisation can move, or by neither where the
    /// midpoint is tangent. A case that needs one bend along the whole edge must split such
    /// edges at the change or refuse them; this selection does neither. Exact for edges of
    /// constant bend, such as those between plane faces (and their exact NURBS images).
    Bent {
        /// The shape whose descendants' faces are matched.
        of: usize,
        /// Which side.
        bend: Bend,
    },
    /// `loft_seams(of)` (PF6126): the edges of `of`'s descendants that a loft of its primitives
    /// made between two walls at a corner of its first section ([`crate::loft::Loft::is_seam`]).
    LoftSeams {
        /// The shape whose lofts' seams are matched.
        of: usize,
    },
    /// `sweep_edges(of, part)` (PF6366): the edges of `of`'s descendants of a sweep
    /// ([`crate::swept`]) in its start or end section, or along its path
    /// ([`crate::swept::pick`]); with `near_path(.., lo, hi)` only those of the profile's corners
    /// `lo` to `hi` from the path, and with `at_corner(.., [x, y])` only those of the corner there.
    Swept {
        /// The shape whose sweeps' edges are matched.
        of: usize,
        /// Which part.
        part: crate::swept::Part,
        /// Only edges of these of the profile's corners.
        at: crate::swept::Where,
    },
    /// `on_side(sel, point, normal)` (PF6361): the edges `sel` picks whose nine readings (both
    /// ends and [`SIDE_SAMPLES`] parameters between) all lie on the side of the plane through
    /// `point` that `normal` points to ([`on_side`]): one rim of a groove, say, or one of a
    /// ring's two junction circles. Both kernels' bodies are read by the one
    /// scx reading (the pin's opened into scx), so both pick alike.
    ///
    /// The contract is the readings', not the whole edge's: every one of the nine must pass,
    /// and an edge that crosses the plane and returns between two of them is still picked. So
    /// a case must keep the edges it picks from separated by the plane, each wholly on one
    /// side and clear of it. An edge with a reading on the plane is on neither side.
    Side {
        /// The selection filtered.
        of: Box<Edges>,
        /// A point of the plane.
        point: [f64; 3],
        /// The side's direction, square to the plane (any length but zero).
        normal: [f64; 3],
    },
}

/// The parameters inside an edge's interval at which [`on_side`] reads it, besides its two
/// ends: the interval's eighths. They prove nothing between them: even a circle can dip
/// through the plane and back between any two consecutive readings, anywhere along the edge.
pub const SIDE_SAMPLES: usize = 7;

/// Whether `edge` of `body` reads on the side of the plane through `point` that `normal`
/// points to ([`Edges::Side`]): its ends and its curve at [`SIDE_SAMPLES`] parameters between
/// (a collapsed edge at its point), all nine strictly beyond the plane by more than
/// [`IN_PLANE`] of the larger of 1 mm and the point's distance from the origin. A sampled
/// reading, not a proof for the whole edge: the case must keep its edges separated by the
/// plane. `None` for an edge `body`
/// lacks or a zero normal. Shared by the lab's scx and pin builds, so both pick alike.
#[must_use]
pub fn on_side(
    body: &scx_brep::Brep,
    edge: scx_brep::EdgeId,
    point: [f64; 3],
    normal: [f64; 3],
) -> Option<bool> {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let lm = dot(normal, normal).sqrt();
    if lm.is_nan() || lm <= 0.0 {
        return None;
    }
    let e = body.edge(edge)?;
    let mut at = vec![e.start().point().to_array(), e.end().point().to_array()];
    if let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() {
        let (lo, hi) = (interval.min(), interval.max());
        at.extend((1..=SIDE_SAMPLES).map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = lo + (hi - lo) * k as f64 / (SIDE_SAMPLES + 1) as f64;
            curve.point(t).to_array()
        }));
    }
    let scale = dot(point, point).sqrt().max(1.0);
    Some(at.iter().all(|&q| {
        let gap = [q[0] - point[0], q[1] - point[1], q[2] - point[2]];
        dot(gap, normal) / lm > IN_PLANE * scale
    }))
}

/// Which side an [`Edges::Bent`] selection takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bend {
    /// The faces meet at less than 180 degrees inside the material: an outside corner.
    Convex,
    /// The faces meet at more than 180 degrees inside the material: an inside corner.
    Concave,
}

/// The angle (radians) within which two faces at an edge meet smoothly and the edge has no
/// bend for [`Edges::Bent`]: half a degree, the pin application's smooth-edge angle (scx's
/// `scx_surface::sweep_along::SMOOTH_ANGLE`).
pub const BEND_SMOOTH: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// An edge whose bend [`bend_of`] could not prove.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BendUndecided;

/// The bend of `edge` of `body` at its curve's parameter midpoint only (the
/// [`Edges::Bent`] contract: a mixed edge is read there) ([`scx_bodyq::convex_mid`] past
/// [`BEND_SMOOTH`]): `Ok(Some(bend))`, `Ok(None)` for an edge with no bend (tangent faces, or
/// no two faces bounding material), or `Err` where the side is not proved or not read (the
/// lab refuses the selection: `lab_bend_undecided`). Shared by the lab's scx and pin builds.
///
/// # Errors
///
/// The side undecided, or the reading refused or unsupported.
pub fn bend_of(
    body: &scx_brep::Brep,
    edge: scx_brep::EdgeId,
) -> Result<Option<Bend>, BendUndecided> {
    use scx_bodyq::Convexity;
    match scx_bodyq::convex_mid(body, edge, BEND_SMOOTH) {
        Ok(Convexity::Convex) => Ok(Some(Bend::Convex)),
        Ok(Convexity::Concave) => Ok(Some(Bend::Concave)),
        Ok(Convexity::Tangent | Convexity::NoMaterial { .. } | Convexity::NoEnd(_)) => Ok(None),
        Ok(_) | Err(_) => Err(BendUndecided),
    }
}

impl Edges {
    /// The selection itself, or, for an [`Edges::Side`], the one it filters (to any depth).
    #[must_use]
    pub fn base(&self) -> &Self {
        match self {
            Self::Side { of, .. } => of.base(),
            other => other,
        }
    }

    /// The shapes the selection names.
    #[must_use]
    pub fn shapes(&self) -> Vec<usize> {
        match *self {
            Self::Between(a, b) => vec![a.node(), b.node()],
            Self::Side { ref of, .. } => of.shapes(),
            // chosen on the blended body itself
            Self::At { .. } | Self::Outline { .. } => Vec::new(),
            Self::InPlane { of, .. }
            | Self::Meeting { of, .. }
            | Self::Bent { of, .. }
            | Self::LoftSeams { of }
            | Self::Swept { of, .. } => {
                vec![of]
            }
        }
    }
}

/// The relative distance within which a face's plane is the plane an [`Edges::InPlane`] names:
/// the angle between their normals (radians) and the plane's distance from the point, over
/// the larger of 1 mm and the point's distance from the origin. Both kernels place a box's face
/// from the frame the script gives within a few roundings (1e-15 relative); a face of another
/// plane is a script's own choice of a different plane, so any gap far above the roundings and
/// far below a modelled offset does: 1e-9.
pub const IN_PLANE: f64 = 1e-9;

/// Whether every control point of a NURBS net (`points`, non-empty) lies in the plane through
/// `point` square to `normal`, each within [`IN_PLANE`] of the larger of 1 mm and its distance
/// from the origin: the net's surface then lies in that plane (it is within the net's convex
/// hull), as the NURBS image of a plane face does. Shared by the lab's scx and pin builds.
#[must_use]
pub fn net_in_plane(points: &[[f64; 3]], point: [f64; 3], normal: [f64; 3]) -> bool {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let lm = dot(normal, normal).sqrt();
    if points.is_empty() || lm.is_nan() || lm <= 0.0 {
        return false;
    }
    points.iter().all(|&q| {
        let gap = [q[0] - point[0], q[1] - point[1], q[2] - point[2]];
        let scale = dot(q, q).sqrt().max(dot(point, point).sqrt()).max(1.0);
        (dot(gap, normal) / lm).abs() <= IN_PLANE * scale
    })
}

/// Whether the plane through `origin` with normal `n` is the plane through `point` with normal
/// `normal` ([`IN_PLANE`]), either side. Shared by the lab's scx and pin builds, so both pick
/// alike.
#[must_use]
pub fn same_plane(origin: [f64; 3], n: [f64; 3], point: [f64; 3], normal: [f64; 3]) -> bool {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (ln, lm) = (dot(n, n).sqrt(), dot(normal, normal).sqrt());
    if !(ln > 0.0 && lm > 0.0) {
        return false;
    }
    // the sine of the angle between the normals, from their cross product
    let c = [
        n[1] * normal[2] - n[2] * normal[1],
        n[2] * normal[0] - n[0] * normal[2],
        n[0] * normal[1] - n[1] * normal[0],
    ];
    let sin = dot(c, c).sqrt() / (ln * lm);
    let gap = [
        origin[0] - point[0],
        origin[1] - point[1],
        origin[2] - point[2],
    ];
    let scale = dot(point, point).sqrt().max(1.0);
    sin <= IN_PLANE && (dot(gap, normal) / lm).abs() <= IN_PLANE * scale
}

/// The standard parameter every case has (PF5895): `nurbs` = `on` converts every input body
/// of the case's final operation (the shown shape's) to its exact NURBS form just before it,
/// on both kernels, so the operation runs on the NURBS route. Declared by the lab after the
/// script, last, as a choice of `off` (the default) and `on`.
pub const NURBS: &str = "nurbs";

/// A corner's tangency gate (PF7097), for a corner whose shape is free (the six-sided patch of
/// D104), stated of a round's shape: every edge with any point near the corner joins its two
/// faces smoothly, whatever surfaces those are; each round asked for that comes near is there,
/// of its radius and smooth along both its rails and into the corner; and so is the patch
/// between them. A corner rounded on all its edges has no other edge there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SmoothNear {
    /// The corner.
    pub near: [f64; 3],
    /// How far from it the nearest point of an edge may lie for the edge to be held (mm).
    pub within: f64,
    /// The angle the two faces' normals are to stay within all along the edge (degrees).
    pub angle: f64,
}

/// What a script expects of one shape.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Expect {
    /// The shape.
    pub node: usize,
    /// Whether the full check must find nothing and leave nothing undecided.
    pub clean: bool,
    /// The face count.
    pub faces: Option<usize>,
    /// The edge count.
    pub edges: Option<usize>,
    /// The vertex count.
    pub vertices: Option<usize>,
    /// The count of solids it is: its lumps ([`Brep::lumps`](scx_brep::Brep::lumps)).
    pub solids: Option<usize>,
    /// Its volume and the allowance it is known to, in mm³: a figure derived outside both
    /// kernels, never one of theirs.
    pub volume: Option<(f64, f64)>,
    /// A variable round's rails gate ([`crate::law`], PF6354): the shape is a round with a law.
    pub rails: Option<crate::law::Rails>,
    /// A corner's tangency gate (PF7097).
    pub smooth: Option<SmoothNear>,
    /// How many of its curve edges are proved G2 (PF7701), by [`scx_bodyq::join`] at the
    /// tolerances SolidCraft hides an edge by, with no crease above 1e-9 rad witnessed on them;
    /// every other one has to be proved a crease. An edge proved neither fails it.
    pub seams: Option<usize>,
    /// How it stands to another shape ([`crate::apart`], PF9590).
    pub apart: Option<crate::apart::Apart>,
    /// Why the shape is held to less than its case's full gate (PF6354): shown with the
    /// report, never a failure.
    pub reduced: Option<String>,
}

/// A grid sweep: every combination of each axis' values.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    /// Its name.
    pub name: String,
    /// The values of each parameter swept.
    pub axes: BTreeMap<String, Vec<Value>>,
}

impl Sweep {
    /// The number of points, when it fits a `usize`.
    #[must_use]
    pub fn size(&self) -> Option<usize> {
        self.axes
            .values()
            .try_fold(1_usize, |n, v| n.checked_mul(v.len()))
    }

    /// The points of the grid, one at a time, the last axis (by name) varying fastest.
    /// Nothing is collected: a caller takes as many as it has work for.
    pub fn points(&self) -> impl Iterator<Item = Point> + '_ {
        let axes: Vec<(&String, &Vec<Value>)> = self.axes.iter().collect();
        // the index into each axis; `None` once every point is given (or an axis is empty)
        let mut at: Option<Vec<usize>> = axes
            .iter()
            .all(|(_, v)| !v.is_empty())
            .then(|| vec![0; axes.len()]);
        std::iter::from_fn(move || {
            let idx = at.as_mut()?;
            let point: Point = axes
                .iter()
                .zip(idx.iter())
                .filter_map(|((k, v), &i)| Some(((*k).clone(), v.get(i)?.clone())))
                .collect();
            // the next index: the last axis fastest
            let mut carried = true;
            for (i, (_, v)) in idx.iter_mut().zip(axes.iter()).rev() {
                *i += 1;
                if *i < v.len() {
                    carried = false;
                    break;
                }
                *i = 0;
            }
            if carried {
                at = None;
            }
            Some(point)
        })
    }
}

/// A case as one run of its script declared it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Case {
    /// Its name.
    pub name: String,
    /// What it builds.
    pub about: String,
    /// Its parameters, in the order declared.
    pub params: Vec<Param>,
    /// The values the run used, every parameter's.
    pub point: Point,
    /// The recipe.
    pub nodes: Vec<Node>,
    /// The expectations.
    pub expects: Vec<Expect>,
    /// The shape shown (the last `show`), else the last shape.
    pub show: Option<usize>,
    /// The sweeps.
    pub sweeps: Vec<Sweep>,
    /// The gate points.
    pub gates: Vec<Point>,
}

impl Case {
    /// The shapes its expectations name: each one's own and the other it is measured to.
    pub fn expected(&self) -> impl Iterator<Item = usize> + '_ {
        self.expects
            .iter()
            .flat_map(|e| std::iter::once(e.node).chain(e.apart.map(|a| a.to)))
    }

    /// The checks the case holds a shape to in part only, each as `node: why`
    /// ([`Expect::reduced`]).
    #[must_use]
    pub fn reduced(&self) -> Vec<String> {
        self.expects
            .iter()
            .filter_map(|e| e.reduced.as_ref().map(|why| format!("{}: {why}", e.node)))
            .collect()
    }

    /// The primitives (cylinders, spheres, tori, boxes, extrusions, lofts, sweeps,
    /// turned solids and sheets) in `node`'s tree.
    #[must_use]
    pub fn primitives(&self, node: usize) -> BTreeSet<usize> {
        let mut out = BTreeSet::new();
        // a node shared by several operands is walked once
        let mut seen = BTreeSet::new();
        let mut todo = vec![node];
        while let Some(n) = todo.pop() {
            if !seen.insert(n) {
                continue;
            }
            match self.nodes.get(n) {
                Some(
                    Node::Cylinder { .. }
                    | Node::Sphere { .. }
                    | Node::Torus { .. }
                    | Node::Block { .. }
                    | Node::Tapered(_)
                    | Node::Extruded(_)
                    | Node::Raised(_)
                    | Node::Loft(_)
                    | Node::Railed(_)
                    | Node::Swept(_)
                    | Node::Revolved(_)
                    | Node::Threaded(_)
                    | Node::Sheet(_),
                ) => {
                    out.insert(n);
                }
                Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
                Some(Node::Trim { body, tool, .. } | Node::Split { body, tool, .. }) => {
                    todo.extend([*body, *tool]);
                }
                Some(Node::Blend { body, .. }) => todo.push(*body),
                Some(Node::Turned(t)) => todo.push(t.body),
                Some(Node::Moved(m)) => todo.push(m.body),
                Some(Node::Bodies(all) | Node::Stitched(all)) => todo.extend(all),
                Some(Node::Thickened(t)) => todo.push(t.body),
                Some(Node::Shell(s)) => todo.push(s.body),
                Some(Node::Draft(d)) => todo.push(d.body),
                Some(Node::Pushed(p)) => todo.push(p.body),
                None => {}
            }
        }
        out
    }

    /// The face names the primitive at `node` gives its faces: a box's six, a cylinder's two
    /// caps and wall; none for a sphere, a torus or a shape that is not a primitive.
    #[must_use]
    pub fn face_names(&self, node: usize) -> &'static [FaceName] {
        use FaceName::{MinusX, MinusY, MinusZ, PlusX, PlusY, PlusZ, Side};
        match self.nodes.get(node) {
            Some(Node::Block { .. }) => &[MinusX, PlusX, MinusY, PlusY, MinusZ, PlusZ],
            Some(Node::Cylinder { .. }) => &[MinusZ, PlusZ, Side],
            _ => &[],
        }
    }

    /// What a side of a joint picks: each primitive's node with the face it picks (`None`:
    /// all its faces).
    #[must_use]
    pub fn picked(&self, p: Pick) -> BTreeSet<(usize, Option<FaceName>)> {
        match p {
            Pick::Shape(n) => self.primitives(n).into_iter().map(|m| (m, None)).collect(),
            Pick::Face(n, f) => BTreeSet::from([(n, Some(f))]),
        }
    }

    /// Whether a face of origin `o` is picked by `picked` (from [`Case::picked`]).
    #[must_use]
    pub fn picks(picked: &BTreeSet<(usize, Option<FaceName>)>, o: Origin) -> bool {
        picked.contains(&(o.node, None)) || (o.face.is_some() && picked.contains(&(o.node, o.face)))
    }

    /// Which of the faces with the `origins` the pick `p` moves ([`crate::push`]), by their places; none where
    /// it takes none. A face a blend made descends from both faces it joins, so that a later `between`
    /// reaches its edges. A named face is meant as the face itself: its blends come with it where they
    /// follow it, and are not asked to move. They are where nothing else is left of it (row PF14414).
    #[must_use]
    pub fn moves<'a>(
        &self,
        p: Pick,
        origins: impl IntoIterator<Item = Option<&'a BTreeSet<Origin>>>,
    ) -> Vec<usize> {
        let set = self.picked(p);
        let (mut own, mut all) = (Vec::new(), Vec::new());
        for (i, o) in origins.into_iter().enumerate() {
            let from = || o.into_iter().flatten().filter(|&&o| Self::picks(&set, o));
            if from().next().is_some() {
                all.push(i);
            }
            if from().any(|o| !o.joined) {
                own.push(i);
            }
        }
        if own.is_empty() || matches!(p, Pick::Shape(_)) {
            all
        } else {
            own
        }
    }

    /// Whether the two sides `a` and `b` can pick the same face: then which side a face stands
    /// for is not defined (`lab_between_overlaps`).
    #[must_use]
    pub fn overlaps(&self, a: Pick, b: Pick) -> bool {
        let (a, b) = (self.picked(a), self.picked(b));
        a.iter().any(|&(n, fa)| {
            b.iter()
                .any(|&(m, fb)| n == m && (fa.is_none() || fb.is_none() || fa == fb))
        })
    }

    /// The shape a report describes: the one shown, else the last.
    #[must_use]
    pub fn shown(&self) -> Option<usize> {
        self.show.or_else(|| self.nodes.len().checked_sub(1))
    }

    /// The shapes the shown result holds side by side, each to be checked by itself; `None` where
    /// it is one shape.
    #[must_use]
    pub fn side_by_side(&self) -> Option<&[usize]> {
        self.shown().and_then(|n| self.parts(n))
    }

    /// The shapes of the result at `node`, where it is [`Node::Bodies`].
    #[must_use]
    pub fn parts(&self, node: usize) -> Option<&[usize]> {
        match self.nodes.get(node) {
            Some(Node::Bodies(all)) => Some(all),
            _ => None,
        }
    }

    /// Whether the case runs with the NURBS switch on ([`NURBS`]).
    #[must_use]
    pub fn nurbs(&self) -> bool {
        matches!(self.point.get(NURBS), Some(Value::Text(t)) if t == "on")
    }

    /// The node whose inputs the NURBS switch converts and those inputs, once each in order:
    /// the shown shape and its operands (a Boolean's, a trim's or a split's two, a stitch's all, a blend's, a shell's, a thicken's, a draft's or a push's body). `None` for a
    /// primitive, a placed copy or several bodies shown, or no shape: there is no final operation to run on NURBS inputs.
    #[must_use]
    pub fn final_operation(&self) -> Option<(usize, Vec<usize>)> {
        let n = self.shown()?;
        let inputs = match self.nodes.get(n)? {
            Node::Boolean { a, b, .. } if a == b => vec![*a],
            Node::Boolean { a, b, .. } => vec![*a, *b],
            Node::Trim { body, tool, .. } | Node::Split { body, tool, .. } if body == tool => {
                vec![*body]
            }
            Node::Trim { body, tool, .. } | Node::Split { body, tool, .. } => vec![*body, *tool],
            Node::Blend { body, .. } => vec![*body],
            Node::Shell(s) => vec![s.body],
            Node::Draft(d) => vec![d.body],
            Node::Stitched(all) => all.clone(),
            Node::Thickened(t) => vec![t.body],
            Node::Pushed(p) => vec![p.body],
            Node::Cylinder { .. }
            | Node::Sphere { .. }
            | Node::Torus { .. }
            | Node::Block { .. }
            | Node::Tapered(_)
            | Node::Extruded(_)
            | Node::Raised(_)
            | Node::Loft(_)
            | Node::Railed(_)
            | Node::Swept(_)
            | Node::Revolved(_)
            | Node::Turned(_)
            | Node::Moved(_)
            | Node::Threaded(_)
            | Node::Bodies(_)
            | Node::Sheet(_) => {
                return None;
            }
        };
        Some((n, inputs))
    }
}

#[cfg(test)]
mod tests {
    use super::{Sweep, Value, net_in_plane};

    #[test]
    fn a_net_in_the_plane_is_matched_and_one_off_it_is_not() {
        // the plane through (0, -10, 0) leaning in by 5 deg (a drafted side wall), its net
        // the four corners of a patch of it (PF6036: the NURBS switch's image of the wall)
        let t = scx_num::fmath::tan(5f64.to_radians());
        let n = [0.0, -1.0, t];
        let on = |x: f64, z: f64| [x, -10.0 + z * t, z];
        let net = [on(0.0, 0.0), on(30.0, 0.0), on(0.0, 10.0), on(30.0, 10.0)];
        assert!(net_in_plane(&net, [0.0, -10.0, 0.0], n));
        assert!(net_in_plane(&net, [30.0, -10.0, 0.0], [0.0, 2.0, -2.0 * t]));
        let mut off = net;
        off[3][1] += 1e-6;
        assert!(!net_in_plane(&off, [0.0, -10.0, 0.0], n));
        assert!(!net_in_plane(&[], [0.0, -10.0, 0.0], n));
        assert!(!net_in_plane(&net, [0.0, -10.0, 0.0], [0.0; 3]));
    }
    use std::collections::BTreeMap;

    #[test]
    fn a_grid_is_every_combination() {
        let mut axes = BTreeMap::new();
        axes.insert("a".to_string(), vec![Value::Num(1.0), Value::Num(2.0)]);
        axes.insert(
            "b".to_string(),
            vec![
                Value::Text("x".into()),
                Value::Text("y".into()),
                Value::Text("z".into()),
            ],
        );
        let s = Sweep {
            name: "g".into(),
            axes,
        };
        let p: Vec<_> = s.points().collect();
        assert_eq!(s.size(), Some(6));
        assert_eq!(p.len(), 6);
        assert_eq!(
            p.get(1).and_then(|q| q.get("b")),
            Some(&Value::Text("y".into()))
        );
        assert_eq!(p.get(5).and_then(|q| q.get("a")), Some(&Value::Num(2.0)));
    }

    #[test]
    fn a_grid_too_big_to_count_is_not_expanded() {
        // 2^16 values on each of four axes: 2^64 points, past usize; the first is
        // given at once, nothing is collected.
        let values: Vec<Value> = (0..1 << 16).map(|i| Value::Num(f64::from(i))).collect();
        let axes: BTreeMap<String, Vec<Value>> = ["a", "b", "c", "d"]
            .iter()
            .map(|k| ((*k).to_string(), values.clone()))
            .collect();
        let s = Sweep {
            name: "g".into(),
            axes,
        };
        assert_eq!(s.size(), None);
        assert_eq!(s.points().take(3).count(), 3);
        // an empty axis: no points
        let mut axes = BTreeMap::new();
        axes.insert("a".to_string(), Vec::new());
        let s = Sweep {
            name: "e".into(),
            axes,
        };
        assert_eq!((s.size(), s.points().count()), (Some(0), 0));
    }
}
