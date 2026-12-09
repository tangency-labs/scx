// Written for solidcorex. Apache-2.0.
//! An editable Forms cage as plain data (PF2556): controls, faces, creases with sharpness,
//! sharp corners, pinned controls, seams and a symmetry, and its Catmull–Clark refinement by
//! level. The step itself is the pin's ([`crate::subdivision::step_points`]); this module
//! builds the step's incidence from the faces and carries every tag onto the refined cage.
//!
//! The data takes any value (docs/07 §11 rule 2): [`Cage::refine`] and [`Cage::limit`]
//! refuse a cage that breaks their contract, with a typed [`CageError`].

use std::collections::{BTreeMap, BTreeSet};

use scx_num::fmath;
use scx_num::vector3d::{Axis, Point3};

use crate::cage::CageGeometry;
use crate::error::{Result, invalid};
use crate::subdivision::{StepEdge, decay_sharpness, step_points};

pub(crate) const OP: &str = "cage::refine";

pub use crate::subdivision::PERMANENT;

/// A sharp or semi-sharp edge: its two controls, either order, and its sharpness, `0` (smooth)
/// to [`PERMANENT`]. A semi-sharp crease loses one per level (the pin's `decay_sharpness`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Crease {
    /// The edge's controls.
    pub edge: [usize; 2],
    /// Its sharpness, `0..=10`.
    pub sharpness: f64,
}

/// A sharp or semi-sharp corner at one control: its limit point is the control itself while
/// its sharpness lasts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corner {
    /// The control.
    pub vertex: usize,
    /// Its sharpness, `0..=10`.
    pub sharpness: f64,
}

/// A symmetry of the cage, about scx's origin and coordinate axes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Symmetry {
    /// A mirror in the plane through the origin normal to `normal` (the pin's mirror axis,
    /// [`crate::subdivision::mirror_tangent`]).
    Plane {
        /// The plane's normal axis.
        normal: Axis,
    },
    /// `count`-fold turns about the coordinate axis `axis` through the origin.
    Axis {
        /// The turning axis.
        axis: Axis,
        /// How many copies make the whole turn, two or more.
        count: u32,
    },
}

impl Symmetry {
    /// The images of `point` under the symmetry other than itself: one mirror image, or the
    /// `count - 1` turned copies in turning order (right-handed about the axis).
    #[must_use]
    pub fn images(self, point: Point3) -> Vec<Point3> {
        match self {
            Self::Plane { normal } => {
                let mut image = point;
                image[normal] = -image[normal];
                vec![image]
            }
            Self::Axis { axis, count } => {
                let (a, b) = match axis {
                    Axis::X => (Axis::Y, Axis::Z),
                    Axis::Y => (Axis::Z, Axis::X),
                    Axis::Z => (Axis::X, Axis::Y),
                };
                (1..count)
                    .map(|k| {
                        let angle = std::f64::consts::TAU * f64::from(k) / f64::from(count);
                        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
                        let mut image = point;
                        image[a] = c * point[a] - s * point[b];
                        image[b] = s * point[a] + c * point[b];
                        image
                    })
                    .collect()
            }
        }
    }
}

/// An editable control cage: the data an application keeps and the kernel refines.
///
/// Faces are cycles of control indices, 3 to 32 controls, wound consistently; an edge has one
/// face (a boundary, always sharp) or two. Creases, corners, pins and seams name controls by
/// index. Refining keeps every control at its index, so a tag on control `i` names the same
/// point at every level.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Cage {
    /// Control coordinates in millimetres.
    pub points: Vec<Point3>,
    /// Oriented faces indexing the controls.
    pub faces: Vec<Vec<usize>>,
    /// Sharp and semi-sharp edges; edges not listed are smooth.
    pub creases: Vec<Crease>,
    /// Sharp and semi-sharp corners; controls not listed have none.
    pub corners: Vec<Corner>,
    /// Controls the editor holds in place (application meaning; refinement carries them).
    pub pins: Vec<usize>,
    /// Edges the application cuts along (texture or unfolding seams; refinement carries them
    /// onto both halves).
    pub seams: Vec<[usize; 2]>,
    /// The symmetry the editor keeps, if any (refinement keeps it: the step commutes with
    /// rigid motions).
    pub symmetry: Option<Symmetry>,
}

impl From<CageGeometry> for Cage {
    fn from(cage: CageGeometry) -> Self {
        Self {
            points: cage.points,
            faces: cage.faces,
            ..Self::default()
        }
    }
}

/// The step's view of a cage's faces: canonical edges in first-met order, their faces in
/// face order, and each control's edges.
pub(crate) struct Incidence {
    pub(crate) edges: Vec<StepEdge>,
    pub(crate) incident: Vec<Vec<usize>>,
    pub(crate) lookup: BTreeMap<[usize; 2], usize>,
}

const fn key(a: usize, b: usize) -> [usize; 2] {
    if a < b { [a, b] } else { [b, a] }
}

fn cycle(face: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
        .take(face.len())
}

impl Cage {
    /// The level-0 cage of a generated primitive.
    #[must_use]
    pub fn new(points: Vec<Point3>, faces: Vec<Vec<usize>>) -> Self {
        Self {
            points,
            faces,
            ..Self::default()
        }
    }

    /// Whether every face is a quad.
    #[must_use]
    pub fn is_quad(&self) -> bool {
        self.faces.iter().all(|face| face.len() == 4)
    }

    /// The step incidence, refusing a face edge met by more than two faces, a crease or seam
    /// that is not an edge, a repeated crease or corner, and a tag naming a missing control.
    pub(crate) fn incidence(&self) -> Result<Incidence> {
        let bad = |why| invalid(OP, why);
        let n = self.points.len();
        let mut lookup = BTreeMap::new();
        let mut edges: Vec<StepEdge> = Vec::new();
        for (face_id, face) in self.faces.iter().enumerate() {
            for (a, b) in cycle(face) {
                if a >= n || b >= n || a == b {
                    return Err(bad("face names a missing or repeated control"));
                }
                let id = *lookup.entry(key(a, b)).or_insert_with(|| {
                    edges.push(StepEdge {
                        vertices: key(a, b),
                        faces: [None, None],
                        sharpness: 0.0,
                    });
                    edges.len() - 1
                });
                let edge = edges.get_mut(id).ok_or_else(|| bad("edge slot"))?;
                match edge.faces {
                    [None, _] => edge.faces[0] = Some(face_id),
                    [Some(_), None] => edge.faces[1] = Some(face_id),
                    _ => return Err(bad("an edge has more than two faces")),
                }
            }
        }
        let mut creased = BTreeSet::new();
        for crease in &self.creases {
            let [a, b] = crease.edge;
            let &id = lookup
                .get(&key(a, b))
                .ok_or_else(|| bad("crease is not a cage edge"))?;
            if !creased.insert(id) {
                return Err(bad("edge creased twice"));
            }
            let edge = edges.get_mut(id).ok_or_else(|| bad("edge slot"))?;
            edge.sharpness = crease.sharpness;
        }
        if self
            .seams
            .iter()
            .any(|&[a, b]| !lookup.contains_key(&key(a, b)))
        {
            return Err(bad("seam is not a cage edge"));
        }
        let mut cornered = BTreeSet::new();
        if self
            .corners
            .iter()
            .any(|c| c.vertex >= n || !cornered.insert(c.vertex))
            || self.pins.iter().any(|&p| p >= n)
        {
            return Err(bad("corner or pin names a missing or repeated control"));
        }
        let mut incident = vec![Vec::new(); n];
        for (id, edge) in edges.iter().enumerate() {
            for v in edge.vertices {
                incident
                    .get_mut(v)
                    .ok_or_else(|| bad("edge slot"))?
                    .push(id);
            }
        }
        Ok(Incidence {
            edges,
            incident,
            lookup,
        })
    }

    /// Each control's corner sharpness (`0` where none is listed).
    pub(crate) fn corner_sharpness(&self) -> Vec<f64> {
        let mut corners = vec![0.0; self.points.len()];
        for c in &self.corners {
            if let Some(slot) = corners.get_mut(c.vertex) {
                *slot = c.sharpness;
            }
        }
        corners
    }

    /// One Catmull–Clark step: old controls keep their indices, then one point per edge in
    /// first-met order, then one per face. Each face of `k` controls becomes `k` quads
    /// `[v, edge after v, face, edge before v]` in its winding, face by face. Creases split
    /// onto both halves with their sharpness decayed (the pin's `decay_sharpness`), corners
    /// decay in place, seams split, pins and the symmetry carry over.
    ///
    /// # Errors
    ///
    /// [`CageError::Invalid`] for a cage the step refuses (see
    /// [`crate::subdivision::step_points`]: faces of 3 to 32 controls, one or two faces an
    /// edge, consistent winding, connected fans, sharpness `0..=10`, finite coordinates) or a
    /// tag that names no edge or control; [`CageError::TooLarge`] past the step's caps.
    pub fn refine(&self) -> Result<Self> {
        let inc = self.incidence()?;
        let points = step_points(
            &self.points,
            &self.faces,
            &inc.edges,
            &inc.incident,
            &self.corner_sharpness(),
        )?;
        let n = self.points.len();
        let e = inc.edges.len();
        let edge_point = |a: usize, b: usize| -> Result<usize> {
            inc.lookup
                .get(&key(a, b))
                .map(|id| n + id)
                .ok_or_else(|| invalid(OP, "edge slot"))
        };
        let mut faces = Vec::with_capacity(self.faces.iter().map(Vec::len).sum());
        for (face_id, face) in self.faces.iter().enumerate() {
            let k = face.len();
            for (i, &v) in face.iter().enumerate() {
                let next = *face.get((i + 1) % k).ok_or_else(|| invalid(OP, "face"))?;
                let prev = *face
                    .get((i + k - 1) % k)
                    .ok_or_else(|| invalid(OP, "face"))?;
                faces.push(vec![
                    v,
                    edge_point(v, next)?,
                    n + e + face_id,
                    edge_point(prev, v)?,
                ]);
            }
        }
        let mut creases = Vec::new();
        for crease in &self.creases {
            let sharpness = decay_sharpness(crease.sharpness);
            if sharpness > 0.0 {
                let [a, b] = crease.edge;
                let m = edge_point(a, b)?;
                creases.push(Crease {
                    edge: [a, m],
                    sharpness,
                });
                creases.push(Crease {
                    edge: [m, b],
                    sharpness,
                });
            }
        }
        let corners = self
            .corners
            .iter()
            .map(|c| Corner {
                vertex: c.vertex,
                sharpness: decay_sharpness(c.sharpness),
            })
            .filter(|c| c.sharpness > 0.0)
            .collect();
        let mut seams = Vec::with_capacity(2 * self.seams.len());
        for &[a, b] in &self.seams {
            let m = edge_point(a, b)?;
            seams.push([a, m]);
            seams.push([m, b]);
        }
        Ok(Self {
            points,
            faces,
            creases,
            corners,
            pins: self.pins.clone(),
            seams,
            symmetry: self.symmetry,
        })
    }

    /// `levels` Catmull–Clark steps ([`Cage::refine`] repeated); zero levels is a copy.
    ///
    /// # Errors
    ///
    /// As [`Cage::refine`], at the first level that refuses.
    pub fn refine_levels(&self, levels: u32) -> Result<Self> {
        let mut cage = self.clone();
        for _ in 0..levels {
            cage = cage.refine()?;
        }
        Ok(cage)
    }

    /// The levels after which no crease or corner is semi-sharp (each is smooth or
    /// [`PERMANENT`]) and every face is a quad: the cage the limit stencils read.
    ///
    /// # Errors
    ///
    /// [`CageError::Invalid`] for a sharpness not finite or outside `0..=10`.
    pub fn levels_to_stencils(&self) -> Result<u32> {
        let mut levels = 0u32;
        for s in self
            .creases
            .iter()
            .map(|c| c.sharpness)
            .chain(self.corners.iter().map(|c| c.sharpness))
        {
            if !s.is_finite() || !(0.0..=PERMANENT).contains(&s) {
                return Err(invalid(OP, "sharpness must be within 0..=10"));
            }
            if s < PERMANENT {
                // ceil(s) of a sharpness below ten: at most ten levels.
                let mut need = 0u32;
                while f64::from(need) < s {
                    need += 1;
                }
                levels = levels.max(need);
            }
        }
        if levels == 0 && !self.is_quad() {
            levels = 1;
        }
        Ok(levels)
    }
}
