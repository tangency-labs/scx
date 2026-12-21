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
        /// The overflow law asked, else each kernel's default (both keep the edges).
        overflow: Option<Overflow>,
    },
    /// A tapered extrusion of a profile ([`crate::taper`]).
    Tapered(crate::taper::Tapered),
    /// A loft from one profile to another ([`crate::loft`]).
    Loft(crate::loft::Loft),
}

/// Which edges of its body a blend takes, chosen by the faces they bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Edges {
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
    /// The shapes the selection names.
    #[must_use]
    pub fn shapes(&self) -> Vec<usize> {
        match *self {
            Self::Between(a, b) => vec![a.node(), b.node()],
            Self::InPlane { of, .. }
            | Self::Meeting { of, .. }
            | Self::Bent { of, .. }
            | Self::LoftSeams { of } => {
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
    /// The primitives (cylinders, spheres, tori and boxes) in `node`'s tree.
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
                    | Node::Loft(_),
                ) => {
                    out.insert(n);
                }
                Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
                Some(Node::Blend { body, .. }) => todo.push(*body),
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

    /// Whether the case runs with the NURBS switch on ([`NURBS`]).
    #[must_use]
    pub fn nurbs(&self) -> bool {
        matches!(self.point.get(NURBS), Some(Value::Text(t)) if t == "on")
    }

    /// The node whose inputs the NURBS switch converts and those inputs, once each in order:
    /// the shown shape and its operands (a Boolean's two, a blend's body). `None` for a
    /// primitive shown, or no shape: there is no final operation to run on NURBS inputs.
    #[must_use]
    pub fn final_operation(&self) -> Option<(usize, Vec<usize>)> {
        let n = self.shown()?;
        let inputs = match self.nodes.get(n)? {
            Node::Boolean { a, b, .. } if a == b => vec![*a],
            Node::Boolean { a, b, .. } => vec![*a, *b],
            Node::Blend { body, .. } => vec![*body],
            Node::Cylinder { .. }
            | Node::Sphere { .. }
            | Node::Torus { .. }
            | Node::Block { .. }
            | Node::Tapered(_)
            | Node::Loft(_) => {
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
