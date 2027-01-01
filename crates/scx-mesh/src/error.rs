// Written for solidcorex. Apache-2.0.
//! [`MeshError`]: why a mesh operation did not finish, by [`ErrorKind`].
//!
//! Each variant names the triangle, corner, vertex or edge it failed at.

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::units::Length;

use scx_boolean::BooleanError;
use scx_brep::{EdgeId, FaceId};
use scx_curve::CurveError;
use scx_make::{Defect, MakeError, Unsupported};
use scx_planar::RegionBooleanError;

use crate::mesh::{TriangleId, VertexId};

/// Why a mesh operation did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MeshError {
    /// The input is not one the operation takes.
    Refused(MeshRefusal),
    /// The input is valid but holds a kind the operation does not handle yet.
    Unsupported(MeshCause),
    /// The body a recognition or the faceted build makes was not made (MK14's error, other than the form
    /// not fitting, which is `NotRecognised`, and a stop or a spent budget, which are
    /// [`MeshError::Stopped`] and [`MeshError::Exhausted`]). Boxed: the error is large.
    Make(Box<MakeError>),
    /// The operation's own fault: a result its construction rules out.
    Defect(MeshDefect),
    /// The caller's stop flag was set.
    Stopped,
    /// The caller's budget ran out.
    Exhausted(Exhausted),
    /// A Boolean did not finish: the union of recognised pieces (research 78 ME5), or
    /// [`crate::mesh_boolean`]'s Boolean of a body with the faceted mesh.
    Boolean(BooleanError),
}

/// What an operation does not handle yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshCause {
    /// A face whose surface the distance proof has no closed form for: it takes planes,
    /// cylinders, cones, spheres and tori.
    FaceKind {
        /// The face.
        face: FaceId,
    },
    /// An edge whose curve the distance proof has no closed form for: it takes lines and
    /// circles.
    EdgeKind {
        /// The edge.
        edge: EdgeId,
    },
    /// A face with no bounded box in uv (it reaches infinity, or a pcurve cannot be
    /// enclosed).
    Unbounded {
        /// The face.
        face: FaceId,
    },
    /// A triangle with no area in its own plane: it cannot seed a planar face.
    FlatTriangle {
        /// The triangle.
        triangle: TriangleId,
    },
    /// A planar face whose loops do not enclose its triangles once in its plane: no loop,
    /// or more than one, turns counter-clockwise.
    FoldedFace {
        /// The face's seed triangle.
        triangle: TriangleId,
    },
}

/// What an operation's construction rules out, found anyway.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MeshDefect {
    /// The proof found a body built within the resolution of the mesh farther from it than
    /// the fit.
    FitExceeded {
        /// The certified lower bound.
        at_least: Length,
    },
    /// A cut's section has an edge whose ends do not both lie on the cutting plane, or no
    /// frame for the plane.
    SectionOffPlane,
}

/// One corner of a triangle of a soup: the triangle and which of its three corners.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Corner {
    /// The triangle.
    pub triangle: TriangleId,
    /// Which corner, `0`, `1` or `2`.
    pub corner: u8,
}

/// Why an input was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MeshRefusal {
    /// More triangles than a mesh indexes: its corners must number at most `u32::MAX`.
    TooLarge {
        /// The soup's triangle count.
        triangles: usize,
    },
    /// A corner with a coordinate that is not finite.
    NotFinite {
        /// The corner.
        at: Corner,
    },
    /// A `Weld::Within` distance below the document's resolution, or not finite: a weld
    /// distance is a request, at least the resolution.
    WeldBelowResolution,
    /// A class of corners joined through pairs within the weld distance whose diameter
    /// exceeds twice it: the corners do not form one place.
    ClusterTooWide {
        /// The vertex the class would have been.
        vertex: VertexId,
    },
    /// A triangle two of whose corners are one vertex after the weld.
    Collapsed {
        /// The triangle, in the soup.
        triangle: TriangleId,
    },
    /// An edge more than two triangles use.
    NonManifoldEdge {
        /// The lower vertex.
        a: VertexId,
        /// The higher vertex.
        b: VertexId,
    },
    /// Two triangles that run their shared edge the same way: they face opposite ways, or
    /// one repeats the other.
    Winding {
        /// The later of the two.
        triangle: TriangleId,
    },
    /// A vertex whose triangles do not form one fan: two sheets or cones meet at it.
    NonManifoldVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// An edge one triangle alone uses: the mesh does not close. `a` to `b` is the way
    /// that triangle runs it.
    OpenEdge {
        /// Where the triangle's edge starts.
        a: VertexId,
        /// Where it ends.
        b: VertexId,
    },
    /// A fit deviation below the document's resolution, or not finite: a deviation is a
    /// request, at least the resolution (research 78 R13).
    DeviationBelowResolution,
    /// A mesh with no triangles, or a body with no faces, to measure a distance to.
    Empty,
    /// Corner normals not one triple per triangle.
    NormalsCount {
        /// The mesh's triangles.
        triangles: usize,
        /// The normal triples given.
        normals: usize,
    },
    /// A corner normal with a coordinate that is not finite.
    NormalNotFinite {
        /// The corner.
        at: Corner,
    },
    /// A precision that is not positive and finite: a bound is enclosed to some positive
    /// width.
    PrecisionNotPositive,
    /// A side between two planar faces no longer than its recorded accuracy or the
    /// resolution: the body's edge would be shorter than its own reach.
    ShortEdge {
        /// The lower vertex.
        a: VertexId,
        /// The higher vertex.
        b: VertexId,
    },
    /// A shell (a component of the mesh) whose exact signed volume is zero.
    NoVolume {
        /// The shell's least triangle.
        triangle: TriangleId,
    },
    /// Every triangle left once needles were turned out still has its third corner within the
    /// resolution of its longest side, and the mesh is no thicker than the resolution in the
    /// mean (twice its volume over its area, all shells together): no body. A mesh with one
    /// wider triangle, or thicker in the mean, is never refused as this.
    OnlyNeedles {
        /// The mesh's triangle count.
        triangles: usize,
    },
    /// No point of one shell is clear of another, and its triangles do not all tell the same side
    /// of it.
    ShellsMeet {
        /// The shell's first vertex.
        vertex: VertexId,
    },
    /// A cavity that crosses the outside of a solid and lies whole in no other. From
    /// [`TriMesh::check_bounds_solid`](crate::TriMesh::check_bounds_solid), any two shells that
    /// cross, whichever way they face.
    ShellsCross {
        /// The cavity's least triangle.
        cavity: TriangleId,
        /// The solid's least triangle.
        solid: TriangleId,
        /// How deep they pass through each other: no shorter move takes their triangles apart.
        /// 0 where they cross along whole edges only.
        depth: Length,
    },
    /// A shell that faces the wrong way for its nesting: one facing in that no solid holds
    /// (an inverted mesh), or one facing out inside a solid.
    InsideOut {
        /// The shell's least triangle.
        triangle: TriangleId,
    },
    /// A triangle that repeats an earlier one (the same vertices, the same way round) with
    /// other corner normals: the repeat cannot be taken out without losing one of them.
    RepeatedNormals {
        /// The later triangle.
        triangle: TriangleId,
    },
    /// A facet corner whose index is past the positions given.
    IndexOutOfRange {
        /// The corner.
        at: Corner,
    },
    /// More triangles than reconstruction, the shoulder-parts search and the display levels take
    /// (their bounds).
    TooManyTriangles {
        /// The mesh's triangle count.
        triangles: usize,
    },
    /// A mesh so large that its volume, area or moments pass an `f64`'s range.
    MassOverflow,
    /// A mesh so small, or so thin for its length, that its moments are less than the least number
    /// held in full.
    MassUnderflow,
}

impl MeshError {
    /// A maker's error as the mesh operation's own: a stop and a spent budget met in the maker
    /// are the caller's, and anything else is [`MeshError::Make`]. The budget is taken from the
    /// two causes [`scx_make::prism`] and [`scx_make::revolve`] hold it in, and not by its kind:
    /// a full table is [`ErrorKind::Exhausted`] too, but no budget ran out there.
    pub(crate) fn of_maker(e: MakeError) -> Self {
        if e.kind() == ErrorKind::Cancelled {
            return Self::Stopped;
        }
        match e {
            MakeError::Defect(Defect::Curve(CurveError::Exhausted(spent)))
            | MakeError::Unsupported(Unsupported::RegionUnion(RegionBooleanError::Exhausted(
                spent,
            ))) => Self::Exhausted(spent),
            e => Self::Make(Box::new(e)),
        }
    }

    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Make(e) => e.kind(),
            Self::Defect(_) => ErrorKind::Defect,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Exhausted(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(MeshRefusal::TooLarge { .. }) => "too_large",
            Self::Refused(MeshRefusal::NotFinite { .. }) => "not_finite",
            Self::Refused(MeshRefusal::WeldBelowResolution) => "weld_below_resolution",
            Self::Refused(MeshRefusal::ClusterTooWide { .. }) => "cluster_too_wide",
            Self::Refused(MeshRefusal::Collapsed { .. }) => "collapsed",
            Self::Refused(MeshRefusal::NonManifoldEdge { .. }) => "non_manifold_edge",
            Self::Refused(MeshRefusal::Winding { .. }) => "winding",
            Self::Refused(MeshRefusal::NonManifoldVertex { .. }) => "non_manifold_vertex",
            Self::Refused(MeshRefusal::OpenEdge { .. }) => "open_edge",
            Self::Refused(MeshRefusal::DeviationBelowResolution) => "deviation_below_resolution",
            Self::Refused(MeshRefusal::Empty) => "empty",
            Self::Refused(MeshRefusal::NormalsCount { .. }) => "normals_count",
            Self::Refused(MeshRefusal::NormalNotFinite { .. }) => "normal_not_finite",
            Self::Refused(MeshRefusal::PrecisionNotPositive) => "precision_not_positive",
            Self::Refused(MeshRefusal::ShortEdge { .. }) => "short_edge",
            Self::Refused(MeshRefusal::NoVolume { .. }) => "no_volume",
            Self::Refused(MeshRefusal::OnlyNeedles { .. }) => "only_needles",
            Self::Refused(MeshRefusal::ShellsMeet { .. }) => "shells_meet",
            Self::Refused(MeshRefusal::ShellsCross { .. }) => "shells_cross",
            Self::Refused(MeshRefusal::InsideOut { .. }) => "inside_out",
            Self::Refused(MeshRefusal::TooManyTriangles { .. }) => "too_many_triangles",
            Self::Refused(MeshRefusal::IndexOutOfRange { .. }) => "index_out_of_range",
            Self::Refused(MeshRefusal::RepeatedNormals { .. }) => "repeated_normals",
            Self::Refused(MeshRefusal::MassOverflow) => "mass_overflow",
            Self::Refused(MeshRefusal::MassUnderflow) => "mass_underflow",
            Self::Unsupported(MeshCause::FlatTriangle { .. }) => "flat_triangle",
            Self::Unsupported(MeshCause::FoldedFace { .. }) => "folded_face",
            Self::Defect(MeshDefect::FitExceeded { .. }) => "fit_exceeded",
            Self::Defect(MeshDefect::SectionOffPlane) => "section_off_plane",
            Self::Boolean(e) => e.name(),
            Self::Unsupported(MeshCause::FaceKind { .. }) => "unsupported_face_kind",
            Self::Unsupported(MeshCause::EdgeKind { .. }) => "unsupported_edge_kind",
            Self::Unsupported(MeshCause::Unbounded { .. }) => "unbounded_face",
            Self::Make(_) => "make",
            Self::Stopped => "stopped",
            Self::Exhausted(e) => e.name(),
        }
    }
}

impl fmt::Display for Corner {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} corner {}", self.triangle, self.corner)
    }
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Refused(MeshRefusal::TooLarge { triangles }) => {
                write!(f, "{triangles} triangles: more corners than a mesh indexes")
            }
            Self::Refused(MeshRefusal::NotFinite { at }) => {
                write!(f, "{at}: a coordinate is not finite")
            }
            Self::Refused(MeshRefusal::WeldBelowResolution) => {
                write!(f, "the weld distance is below the resolution")
            }
            Self::Refused(MeshRefusal::ClusterTooWide { vertex }) => {
                write!(
                    f,
                    "{vertex}: its corners span more than twice the weld distance"
                )
            }
            Self::Refused(MeshRefusal::Collapsed { triangle }) => {
                write!(f, "{triangle}: two corners weld to one vertex")
            }
            Self::Refused(MeshRefusal::NonManifoldEdge { a, b }) => {
                write!(f, "edge {a}-{b}: more than two triangles use it")
            }
            Self::Refused(MeshRefusal::Winding { triangle }) => {
                write!(
                    f,
                    "{triangle}: runs a shared edge the way its neighbour does"
                )
            }
            Self::Refused(MeshRefusal::NonManifoldVertex { vertex }) => {
                write!(f, "{vertex}: its triangles are not one fan")
            }
            Self::Refused(MeshRefusal::OpenEdge { a, b }) => {
                write!(f, "edge {a}-{b}: one triangle alone uses it")
            }
            Self::Refused(MeshRefusal::DeviationBelowResolution) => {
                write!(f, "the fit deviation is below the resolution")
            }
            Self::Refused(MeshRefusal::Empty) => {
                write!(f, "nothing to measure a distance to")
            }
            Self::Refused(MeshRefusal::NormalsCount { triangles, normals }) => {
                write!(
                    f,
                    "{normals} corner normal triples for {triangles} triangles"
                )
            }
            Self::Refused(MeshRefusal::NormalNotFinite { at }) => {
                write!(f, "{at}: a normal coordinate is not finite")
            }
            Self::Refused(MeshRefusal::PrecisionNotPositive) => {
                write!(f, "the precision is not positive and finite")
            }
            Self::Refused(MeshRefusal::ShortEdge { a, b }) => {
                write!(f, "edge {a}-{b}: no longer than its accuracy")
            }
            Self::Refused(MeshRefusal::OnlyNeedles { triangles }) => {
                write!(
                    f,
                    "the mesh's {triangles} triangles and the mesh itself are no thicker than the resolution"
                )
            }
            Self::Refused(MeshRefusal::NoVolume { triangle }) => {
                write!(f, "the shell of {triangle}: bounds no volume")
            }
            Self::Refused(MeshRefusal::ShellsMeet { vertex }) => {
                write!(
                    f,
                    "{vertex}: its shell lies on another, on no one side of it"
                )
            }
            Self::Refused(MeshRefusal::ShellsCross {
                cavity,
                solid,
                depth,
            }) => {
                write!(
                    f,
                    "the cavity of {cavity}: crosses the outside of the solid of {solid}"
                )?;
                if depth.mm() > 0.0 {
                    write!(
                        f,
                        ", {} mm deep; a file rounded to 3 decimals can press surfaces that touched up to 0.0017 mm into each other",
                        depth.mm()
                    )?;
                }
                Ok(())
            }
            Self::Refused(MeshRefusal::InsideOut { triangle }) => {
                write!(
                    f,
                    "the shell of {triangle}: faces the wrong way for its nesting"
                )
            }
            Self::Refused(MeshRefusal::RepeatedNormals { triangle }) => {
                write!(
                    f,
                    "{triangle}: repeats an earlier triangle with other corner normals"
                )
            }
            Self::Refused(MeshRefusal::IndexOutOfRange { at }) => {
                write!(f, "{at}: the vertex index is past the positions")
            }
            Self::Refused(MeshRefusal::MassUnderflow) => f.write_str(
                "the mesh is too small or too thin for its mass properties to be numbers",
            ),
            Self::Refused(MeshRefusal::MassOverflow) => {
                f.write_str("the mesh's mass properties pass the range of a number")
            }
            Self::Refused(MeshRefusal::TooManyTriangles { triangles }) => {
                write!(f, "{triangles} triangles: more than reconstruction takes")
            }
            Self::Defect(MeshDefect::SectionOffPlane) => {
                write!(f, "a cut's section leaves its plane")
            }
            Self::Unsupported(MeshCause::FlatTriangle { triangle }) => {
                write!(f, "{triangle}: no area in its own plane")
            }
            Self::Unsupported(MeshCause::FoldedFace { triangle }) => {
                write!(
                    f,
                    "the face seeded by {triangle}: its loops do not enclose it once"
                )
            }
            Self::Defect(MeshDefect::FitExceeded { at_least }) => {
                write!(
                    f,
                    "the faceted body is at least {} mm from the mesh",
                    at_least.mm()
                )
            }
            Self::Unsupported(MeshCause::FaceKind { face }) => {
                write!(f, "{face}: no closed-form distance for its surface")
            }
            Self::Unsupported(MeshCause::EdgeKind { edge }) => {
                write!(f, "{edge}: no closed-form distance for its curve")
            }
            Self::Unsupported(MeshCause::Unbounded { face }) => {
                write!(f, "{face}: no bounded box in uv")
            }
            Self::Make(ref e) => write!(f, "the rebuilt body: {e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Exhausted(e) => e.fmt(f),
            Self::Boolean(e) => write!(f, "the Boolean: {e}"),
        }
    }
}

impl From<Stopped> for MeshError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl From<Exhausted> for MeshError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl std::error::Error for MeshError {}

impl scx_brep::Located for MeshCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::FaceKind { face } | Self::Unbounded { face } => face.loci(),
            Self::EdgeKind { edge } => edge.loci(),
            Self::FlatTriangle { .. } | Self::FoldedFace { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for MeshError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unsupported(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Refused(..) | Self::Defect(..) | Self::Stopped | Self::Exhausted(..) => {
                Vec::new()
            }
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Document, EntityKind, TableFull};
    use scx_make::{Span, Turn, prism, revolve};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    fn ring([x0, x1]: [f64; 2], [y0, y1]: [f64; 2]) -> Vec<Segment> {
        let q = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect()
    }

    fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
        Region::new(outer, holes, Document::default().resolution()).unwrap()
    }

    /// What `make` ends with on a budget of `limit`, as the mesh operation passes it on.
    fn ended<T>(
        limit: u64,
        stopped: bool,
        make: impl FnOnce(&mut Cx<'_>) -> Result<T, MakeError>,
    ) -> Option<MeshError> {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        make(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
            .err()
            .map(MeshError::of_maker)
    }

    fn drawn(regions: &[Region], height: f64, cx: &mut Cx<'_>) -> Result<(), MakeError> {
        let span = Span::new(Length::ZERO, Length::from_mm(height));
        prism(regions, &Frame::WORLD, span, cx).map(|_| ())
    }

    fn turned(region: &Region, cx: &mut Cx<'_>) -> Result<(), MakeError> {
        revolve(region, &Frame::WORLD, Turn::Full, cx).map(|_| ())
    }

    #[test]
    fn a_stop_in_a_maker_is_the_callers_stop() {
        let plate = region(ring([1.0, 3.0], [0.0, 2.0]), Vec::new());
        let one = core::slice::from_ref(&plate);
        for e in [
            ended(u64::MAX, true, |cx| drawn(one, 1.0, cx)),
            ended(u64::MAX, true, |cx| turned(&plate, cx)),
        ] {
            assert_eq!(e, Some(MeshError::Stopped));
        }
    }

    #[test]
    fn a_budget_spent_in_a_maker_is_the_callers_budget() {
        let spent = Some(MeshError::Exhausted(Exhausted { limit: 0 }));
        // Two regions that meet are united on the budget.
        let two = [0.0, 1.0].map(|d| region(ring([d, d + 2.0], [d, d + 2.0]), Vec::new()));
        assert_eq!(ended(0, false, |cx| drawn(&two, 1.0, cx)), spent);
        // A wall told from none by the rounding of its coordinates is looked at on it.
        let k = f64::from(1 << 25);
        let hole = ring([4.0, 6.0], [k + 9.997e-6, k + 3.0]);
        let thin = region(ring([2.0, 17.0], [k, k + 10.0]), vec![hole]);
        assert!(thin.told_by_rounding() > 0);
        let one = core::slice::from_ref(&thin);
        assert_eq!(ended(0, false, |cx| drawn(one, 1.0, cx)), spent);
        assert_eq!(ended(0, false, |cx| turned(&thin, cx)), spent);
    }

    #[test]
    fn any_other_error_of_a_maker_stays_with_it() {
        let plate = region(ring([1.0, 3.0], [0.0, 2.0]), Vec::new());
        let flat = ended(u64::MAX, false, |cx| drawn(&[plate], 0.0, cx));
        assert!(
            matches!(&flat, Some(MeshError::Make(e)) if e.kind() == ErrorKind::Refused),
            "{flat:?}"
        );
        // No budget ran out where a table did.
        let full = MakeError::Full(TableFull {
            kind: EntityKind::Vertex,
        });
        assert_eq!(
            MeshError::of_maker(full.clone()),
            MeshError::Make(Box::new(full))
        );
    }
}
