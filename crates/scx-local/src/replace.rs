// Written for solidcorex. Apache-2.0.
//! Faces given new surfaces with the body closed around them (research 78 LO3, R11, R12):
//! [`replace_faces`] for analytic and NURBS faces among analytic and NURBS neighbours,
//! tangent meets included (`LO3n`).
//!
//! The faces, edges, vertices and loops stay (but for a vertex split or cap, below); only
//! geometry moves. With `G` the replaced
//! faces and `S'(f)` each face's surface after the replacement (the new one on `G`, the old
//! one elsewhere):
//!
//! 1. Each new surface is oriented by the old face: a sphere or torus keeps the old one's
//!    sense (its side is its own, away from its centre or its tube's); any other is reversed
//!    where its normal at the face's first vertex points against the old surface's (the pin's
//!    WR-777 took the old face's middle; a vertex is on both closed forms here).
//! 2. Every edge with a fin on `G` gets its curve from the closed-form intersection of its
//!    two faces' new surfaces over a work box (the body's box grown by its diagonal and by how
//!    far the faces move): closed form ([`scx_ssi::analytic::intersect`]) for two analytic
//!    surfaces where one holds, else traced ([`scx_ssi::general::intersect`]) and held to
//!    the boolean's bar, every branch certified within the resolution's approximation
//!    tolerance. A seam becomes the new surface's iso line at its `u` start (or where the old
//!    seam stood on the old surface, if that had the same axis and zero angle): a cylinder's
//!    or cone's ruling, a sphere's meridian, a ring torus's meridian or, for the seam that
//!    runs along `u`, its parallel. A pole (a collapsed edge) stays collapsed at its vertex.
//! 3. Every vertex of an edge so changed is put where one of its edges' curves meets a
//!    surface of one of its faces that the curve is not on ([`intersect_curve`]): an
//!    unchanged edge first, then a seam, then a new edge; the hit nearest the old point. It
//!    must then lie on every one of its faces' surfaces. A crossing hit beats a tangent one
//!    (a fillet's end meets its side tangentially along the old edge's curve, which crosses
//!    the other face cleanly); a NURBS-on-NURBS or undecided hit is passed over. A vertex whose every edge is a seam
//!    or pole of one replaced face is that face's own point: a sphere's pole on the old
//!    one's side, a cone's apex, the crossing of a ring torus's seams.
//!
//! **Rigid carry (LO3s).** [`move_faces`](crate::move_faces) passes its rigid map with the
//! faces it moves: an edge between two of them is the old edge under the map, and a vertex
//! all of whose faces it moves is the old point under the map, with no intersection. A body
//! moved whole is the moved body to the bit, and a blend moved with its tangent sides keeps
//! its tangent edges without meeting them again.
//!
//! **Given edges (row `PF81`).** [`replace_faces_given`] takes the new curves of some changed
//! edges from its caller, who has put each on both its faces' new surfaces (an offset's smooth
//! edge: the edge moved along the normal its two faces share, as the pin's tangent sectors
//! are extended, not met). Such an edge is not met again, and its curve is a vertex's
//! candidate as a carried one is. Two surfaces tangent along an edge have no transverse
//! section there, and a trace of them never closes.
//! 4. Every edge of a moved vertex gets its interval between its new ends, its curve turned
//!    to run as the old one did (where the turn is square to the old direction, as along a
//!    tangent meet, by the arc nearer the old edge's middle); a closed edge takes a full turn.
//! 5. The touched faces get pcurves: exact ones ([`Draft::write_pcurves`]) among analytic
//!    geometry, fitted ones ([`Draft::write_pcurves_fitting`]) on a NURBS face or along a
//!    traced edge. The edges touched are healed across ([`Draft::heal`], every other edge
//!    protected), and the draft finishes.
//!
//! **Vertex cap (row `PT16c`).** Where step 3 finds no point on every face of a vertex
//! (a cone on a ledge beside a plane tangent to a cylinder, offset), a work that takes
//! Sampled results caps the gap as the pin does: the vertex becomes the corners of a plane
//! face whose sides close each face's loop between its edges' new ends ([`cap`]). It and the
//! split below are the changes here that add faces, edges and vertices; its sides are
//! recorded Sampled.
//!
//! **Vertex split (row `LO15`).** Before the cap: where four plane faces met at the vertex
//! and their new planes do not, the vertex becomes two joined by a new edge on two opposite
//! faces' planes, the one pair whose corners bound the cone the old edges spanned, as the
//! pin's extended offset rebuilds a pyramid's apex ([`split`]). It is exact. A kept face on
//! a net that lies on a plane, with a pole at a vertex of a replaced face, moves as that
//! plane first ([`continued`], the pin's `continued_planes`): the net cannot be continued
//! across its pole to a split's new vertex.
//!
//! Analytic extension is the identity. A bounded NURBS surface on a replaced face or around
//! a touched edge is extended by its width on each side ([`scx_surface::extend`], the same
//! surface on its own domain) so that sections and hits may leave the old patch; a face
//! whose pcurves stay inside its own domain keeps its own surface. Procedural surfaces stay
//! refused ([`ReplaceUnsupported::Procedural`]). Each
//! stage checks its own result and says a [`LocalDefect`] when it fails; the result contract
//! is not run (research 78 R11). The input is read only, so a refusal leaves it as it was.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::seam::seam_frame;
use scx_brep::{
    Absent, Brep, EdgeGeom, EdgeId, EdgeShape, Face, FaceId, FinishCause, GeometryCause,
    PcurveWriteError, VertexId,
};
use scx_curve::{Circle, Curve, CurveError, Line, Part};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_planar::{LoopId, PlanarError, Region};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve};
use scx_ssi::general::{self, End, Ends, NodeKind, OnSurface};
use scx_surface::{Closed, CurveSurfaceHit, Surface, SurfaceError, intersect_curve};

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};

mod cap;
#[cfg(test)]
mod closure_tests;
mod continued;
mod flip;
mod nodes;
mod reach;
mod split;
mod step;
use crate::feet::Feet;
use crate::loops::{BoxVerdict, Lobes, loops_apart, plane_loops, uv_boxes_apart, uv_loops};

/// Nothing is skipped by a replacement: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Replaced {}

/// Why a replacement is refused: the input asks for a body that cannot be closed.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReplaceRefusal {
    /// A face is named twice.
    Repeated {
        /// The face.
        face: FaceId,
    },
    /// A vertex of the face would lie at or past its new cone's apex (the pin's #21188).
    ConePastApex {
        /// The face on the cone.
        face: FaceId,
    },
    /// The face has a seam and its new surface does not close around it.
    SeamOpens {
        /// The face.
        face: FaceId,
    },
    /// A closed edge between these faces would shrink to a point (the pin's #19904).
    ClosesBand {
        /// The edge's faces.
        faces: Vec<FaceId>,
    },
    /// The new surfaces do not meet these faces' neighbours where the edges and vertices
    /// can follow: no curve or point through the new ends, an edge whose ends cross, or a
    /// vertex off one of its surfaces.
    GapDoesNotClose {
        /// The faces around the gap.
        faces: Vec<FaceId>,
    },
    /// Two loops of a face, each met again on its own, cross or touch in the result (in the
    /// plane's coordinates, or a curved face's uv): two holes widened until they overlap,
    /// say (tasks `CO29`, `CO29b`). The faces' walls would need trimming against each
    /// other, which a replacement does not do. Refused by the face move and draft;
    /// [`replace_faces`] leaves such loops for its caller to judge.
    LoopsCross {
        /// The face.
        face: FaceId,
    },
    /// One loop of a face crosses or touches itself in the result: a slot's floor moved
    /// out through the far wall, say, so the cap's loop runs across itself (task `CO32d`).
    /// The body would need cutting in two, which a replacement does not do. Refused where
    /// [`LoopsCross`](Self::LoopsCross) is.
    LoopCrossesItself {
        /// The face.
        face: FaceId,
    },
    /// A plane face whose loops touch at a vertex could not be judged there, or a curved
    /// face's loops could not be told apart in its uv within the check's budget:
    /// the enclosures of its pcurves still meet after
    /// it has cut them into as many pieces as it holds, while no two pieces are yet as
    /// small as the zone (task `CO29d`). Refused where
    /// [`LoopsCross`](Self::LoopsCross) is, since an unchecked face may hide a crossing.
    LoopsUnchecked {
        /// The face.
        face: FaceId,
    },
    /// The end of a seam on a rim of several arcs was passed by the rim's next vertex: a
    /// notch beside the seam grew over it. The rim itself still stands (the two arcs that
    /// meet at the seam's end are together longer than what it lost), so the same
    /// replacement may close with the seam elsewhere on the rim
    /// ([`Region::Features`](scx_brep::seam::Region::Features)).
    SeamPassed {
        /// The seam's end.
        vertex: VertexId,
    },
}

/// What a replacement does not do yet.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum ReplaceUnsupported {
    /// A replaced face's new surface or a neighbour is procedural (a revolution or an
    /// extrusion): no surface intersection reads its net yet (research 75 §13.27).
    Procedural {
        /// The face.
        face: FaceId,
    },
    /// The general surface intersection of a pair with a NURBS side, or of an analytic
    /// pair with no closed form here, could not answer:
    /// its own cause, or `Uncertified` for a branch whose certificate is looser than half
    /// the zone.
    Section {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SsiError,
    },
    /// No curve at the vertex was found to meet a surface there, and a curve-surface
    /// intersection that could have was not decided (a NURBS curve on a NURBS surface, or a
    /// root not certified at the resolution).
    Undecided {
        /// The vertex.
        vertex: VertexId,
    },
    /// A closed edge whose new curve is a traced section with no period that does not close
    /// on the edge's vertex (a seam cut it short).
    ClosedTraced {
        /// The edge.
        edge: EdgeId,
    },
    /// A collapsed edge (a pole) at a vertex that must be met by a curve: one whose faces
    /// are not all the pole's own face, nor all carried by one map.
    Collapsed {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge with other than one or two fins.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A seam or lone vertex on a new surface with no iso-line rule for it: a horn torus,
    /// or a kind other than the old one's.
    Seam {
        /// The face.
        face: FaceId,
    },
    /// The new surface stands square to the old one at the face's vertices, so neither
    /// sense follows the face.
    Orientation {
        /// The face.
        face: FaceId,
    },
}

/// `body` with each `(face, surface)` of `with` on its new surface and the body closed
/// around them (module docs). A pair whose surface is the face's own is no change; with no
/// change the body comes back as it was.
///
/// The work in the report is the surface intersections (closed-form or traced) plus the
/// curve-surface intersections made; fitted pcurves that raised a degree are reported.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s, [`LocalRefusal::NoFace`] for a face the body does not hold, and
/// [`LocalRefusal::Replace`] for an input that cannot be closed ([`ReplaceRefusal`]);
/// [`LocalCause::Replace`](crate::LocalCause::Replace) for surfaces, edges or contacts not
/// built yet ([`ReplaceUnsupported`]); a [`LocalDefect`] when a stage's own postcondition
/// failed; [`LocalError::Stopped`] when the stop flag was set.
pub fn replace_faces(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    replace_judged(
        body,
        with,
        (BTreeMap::new(), BTreeMap::new()),
        BTreeMap::new(),
        Finish::Oriented,
        BTreeSet::new(),
        cx,
    )
}

/// [`replace_faces`] (with `given` edges, [`replace_faces_given`]) for an offset, whose result
/// may be the pin's offset temporary: a plane face whose loops cross leaves the body finished
/// without its orientation checked, and the caller resolves the crossing loops
/// ([`resolve_crossing_loops`](crate::resolve_crossing_loops)) or refuses them by its check
/// of the loops. Any other body is finished oriented, as by [`replace_faces`].
///
/// `images` are new points the offset gives for smooth vertices (row `PF6`, the pin's
/// `smooth_vertex`): each such vertex goes there, checked on every new surface around it,
/// instead of at a crossing of its edges' curves with its faces' surfaces, which meet there
/// at next to no angle.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_crossing(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    images: BTreeMap<VertexId, Point3>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    replace_judged(
        body,
        with,
        (given, images),
        BTreeMap::new(),
        Finish::Crossing,
        BTreeSet::new(),
        cx,
    )
}

/// [`replace_faces_crossing`] for a shell's cavity, whose faces not replaced include `open`,
/// the shell's open faces (the pin's shell faces). A wall tangent to a flat open face and
/// apart from it once moved is stepped to it, whether its round grows or shrinks: the pin
/// bridges such an edge (`edgeuse_offset`'s `shell_tangent_gap`), as no wall's offset run
/// straight on meets a flat open face (`reach::opening_crossing`).
///
/// `records` are the records of given edges whose curves the caller took by a sampled
/// method (an offset's tangent-ended crease met at stations, row `PF1511`): each such edge is
/// written with its record, and its pcurves are fitted within it.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_opened(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, records): (BTreeMap<EdgeId, Curve>, BTreeMap<EdgeId, Arc<Recorded>>),
    images: BTreeMap<VertexId, Point3>,
    open: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    replace_judged(
        body,
        with,
        (given, images),
        records,
        Finish::Crossing,
        open.clone(),
        cx,
    )
}

/// The public replacements: no loop check here, as a caller such as offset meets faces
/// through crossing loops and judges the result itself; the edit stages check
/// ([`replace_carrying`], draft). A lone sheet face is carried where no edge is given.
fn replace_judged(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, images): (BTreeMap<EdgeId, Curve>, BTreeMap<VertexId, Point3>),
    records: BTreeMap<EdgeId, Arc<Recorded>>,
    finish: Finish,
    open: BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let carry = if given.is_empty() {
        lone_sheet_carry(body, with)
    } else {
        None
    };
    let known = Known {
        carry,
        given,
        records,
        images,
        finish,
        open,
    };
    replace_open(body, with, known, cx).map(|(done, _)| done)
}

/// The carry of a lone sheet face given a plane parallel to its own, the same way round:
/// the translation along the normal onto it (the pin's `a_lone_lamina_face` with
/// `moved_surface_on_own_frame` and `net_moved_translation`). Every edge of such a face is
/// its alone, so none is met again from a neighbour's surface; the face moves whole onto the
/// given plane (the pin's keeps its own parameterisation, plane or net, moved along the
/// normal). Parallel means within the resolution over the face's extent ([`lone_lift`]): a
/// plane tilted by rounding carries. `None` for anything else: one pair, a face on a plane
/// or a net, and a face no other face meets at an edge or a vertex.
fn lone_sheet_carry(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Carry> {
    let [(g, Surface::Plane(new))] = with else {
        return None;
    };
    let face = body.face(*g)?;
    for u in face.uses() {
        let edge = u.edge();
        for v in edge.ends() {
            let vx = body.vertex(v)?;
            if !vx.edges().all(|e| e.fins().all(|f| f.face == *g)) {
                return None;
            }
        }
        if !edge.fins().all(|f| f.face == *g) {
            return None;
        }
    }
    let z = new.frame().z().as_vec();
    let t = lone_lift(face, z, new.frame().origin(), body.resolution().zone().mm())?;
    Some(Carry {
        map: Affine::translation(z * t),
        faces: BTreeSet::from([*g]),
    })
}

/// How far along `z` a face on a plane or a net is carried onto the plane through `at`
/// normal to `z`: `t` such that every point of the face, moved by `t z`, is proved within
/// `zone` of that plane. Its points' heights along `z` are enclosed in rounded interval
/// arithmetic: a plane face's as its surface's axes' tilts over the face's uv box (the tilt
/// times the face's size), a net's as its control points' (the surface is a convex blend of
/// them). `None` where the enclosed spread with the carry's rounding is past `zone`, or the
/// face's normal (a plane's axis, a net's at the middle of its domain) is not proved within
/// a right angle of `z`.
fn lone_lift(face: Face<'_>, z: Vec3, at: Point3, zone: f64) -> Option<f64> {
    let iv = Ivl::from;
    let dot = |a: [Ivl; 3]| {
        a[0].mul_ulp(iv(z.x))
            .add_ulp(a[1].mul_ulp(iv(z.y)))
            .add_ulp(a[2].mul_ulp(iv(z.z)))
    };
    let exact = |v: Vec3| [iv(v.x), iv(v.y), iv(v.z)];
    let diff = |p: Point3, q: Point3| {
        [
            iv(p.x).sub_ulp(iv(q.x)),
            iv(p.y).sub_ulp(iv(q.y)),
            iv(p.z).sub_ulp(iv(q.z)),
        ]
    };
    // The heights over `from` of the face's points, along `z`.
    let (from, rise) = match face.surface() {
        Surface::Plane(old) => {
            let f = old.frame();
            if !dot(exact(f.z().as_vec())).is_positive() {
                return None;
            }
            let uv = face.uv_box()?;
            let u = Ivl::new(uv.x_min(), uv.x_max());
            let v = Ivl::new(uv.y_min(), uv.y_max());
            let rise = u
                .mul_ulp(dot(exact(f.x().as_vec())))
                .add_ulp(v.mul_ulp(dot(exact(f.y().as_vec()))));
            (f.origin(), rise)
        }
        s @ Surface::Nurbs(net) => {
            let up = s.normal(net.domain().mid(), [Approach::Above; 2])?;
            if !dot(exact(up.as_vec())).is_positive() {
                return None;
            }
            let mut points = net
                .points()
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z));
            let first = points.next()?;
            let rise = points.fold(iv(0.0), |r, p| r.hull(dot(diff(p, first))));
            (first, rise)
        }
        _ => return None,
    };
    let gap = dot(diff(at, from));
    let zz = dot(exact(z));
    if !zz.is_positive() {
        return None;
    }
    let t = (gap.mid() - rise.mid()) / zz.mid();
    // Each carried point's height over the plane through `at`, along `z`: its distance
    // times |z|.
    let off = rise.add_ulp(iv(t).mul_ulp(zz)).sub_ulp(gap);
    (t.is_finite() && off.mag() <= zone * zz.sqrt().lo).then_some(t)
}

/// [`replace_faces`], with the new curve of each edge of `given` taken as it is instead of
/// met again (module docs, row `PF81`). Each curve must run as its old edge did and lie on
/// both its faces' new surfaces; an edge the replacement does not change ignores its entry.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_given(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let known = Known {
        carry: None,
        given,
        records: BTreeMap::new(),
        images: BTreeMap::new(),
        finish: Finish::Oriented,
        open: BTreeSet::new(),
    };
    replace_open(body, with, known, cx).map(|(done, _)| done)
}

/// What the caller knows of the new geometry: the rigid carry ([`Carry`]) and the given
/// edges ([`replace_faces_given`]).
#[derive(Default)]
pub(crate) struct Known {
    pub(crate) carry: Option<Carry>,
    pub(crate) given: BTreeMap<EdgeId, Curve>,
    /// The records of given edges whose curves the caller took by a sampled method
    /// ([`replace_faces_opened`]): each such edge is written with its record, so its pcurves
    /// are fitted within it.
    pub(crate) records: BTreeMap<EdgeId, Arc<Recorded>>,
    /// Smooth vertices' images ([`replace_faces_crossing`]).
    pub(crate) images: BTreeMap<VertexId, Point3>,
    /// How the result is finished, as the caller decides.
    pub(crate) finish: Finish,
    /// A shell's open faces ([`replace_faces_opened`]).
    pub(crate) open: BTreeSet<FaceId>,
}

/// How a replacement's result is finished.
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Finish {
    /// Its closed shells' orientation checked ([`replace_faces`], the edit stages, draft).
    #[default]
    Oriented,
    /// The offset's ([`replace_faces_crossing`]): where a plane face's loops cross, the
    /// body is the pin's offset temporary, finished without the orientation check.
    Crossing,
}

/// Faces of a body that one rigid map moves together (research 78 LO3s): every edge between
/// two of them, and every vertex all of whose faces are among them, is carried by the map
/// instead of being met again. Built by [`move_faces`](crate::move_faces), which knows the
/// map; each face's new surface must be its old one's image under it (or the old one, where
/// the map leaves it in place).
pub(crate) struct Carry {
    /// The rigid map.
    pub(crate) map: Affine,
    /// The faces it moves.
    pub(crate) faces: BTreeSet<FaceId>,
}

/// [`replace_faces`], with the faces of `carry` moved by its map, and each touched plane
/// face's loops checked ([`loops_hold`]): the face move's own replacement.
pub(crate) fn replace_carrying(
    body: &Brep,
    with: &[(FaceId, Surface)],
    carry: Option<Carry>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let known = Known {
        carry,
        given: BTreeMap::new(),
        records: BTreeMap::new(),
        images: BTreeMap::new(),
        finish: Finish::Oriented,
        open: BTreeSet::new(),
    };
    let (done, touched) = replace_open(body, with, known, cx)?;
    loops_hold(&done.body, &touched)?;
    Ok(done)
}

/// [`replace_carrying`] before the plane faces' loops are checked ([`loops_hold`]), with
/// the faces whose loops were met again: for a caller with its own, more precise check of
/// the same faces to run first. The wrapping neighbours of the replaced faces have their
/// seams turned clear of their loops first and turned back after (research 80 `SE1d`).
pub(crate) fn replace_open(
    body: &Brep,
    with: &[(FaceId, Surface)],
    mut known: Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let replaced: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|g| g.surface() != s))
        .map(|(f, _)| *f)
        .collect();
    if replaced.is_empty() || body.resolution() != cx.doc.resolution() {
        return replace_core(body, with, &mut known, cx);
    }
    match crate::seams::clear(body, &replaced, cx) {
        None => replace_parting(body, with, &mut known, cx),
        Some(cleared) => {
            let (done, touched) = replace_parting(&cleared.body, with, &mut known, cx)?;
            Ok((crate::seams::back(cleared, done, cx), touched))
        }
    }
}

/// [`replace_open`] past its seam step: where the replacement is refused at walls that touch,
/// it runs again with the touch parted ([`crate::part`]).
fn replace_parting(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let refused = match replace_core(body, with, known, cx) {
        Err(
            e @ (LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold {
                ..
            }))
            | LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                ..
            }))),
        ) => e,
        other => return other,
    };
    let new: BTreeMap<FaceId, Surface> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|g| g.surface() != s))
        .cloned()
        .collect();
    let Some(parted) = crate::part::part(body, &new, cx) else {
        return Err(refused);
    };
    // A curve given for a touch is none of its pieces'.
    known
        .given
        .retain(|&e, _| body.edge(e).is_some_and(|e| e.fins().len() <= 2));
    let held = replace_core(&parted.body, with, known, cx).and_then(|(done, touched)| {
        judge_loops(&done.body, &parted.shared, Judge::Proved)?;
        loops_hold(&done.body, &touched)?;
        Ok((done, touched))
    });
    match held {
        Ok((done, touched)) => {
            let changes = parted.changes.then(done.changes, &done.body, |o| o);
            Ok((Done::new(done.body, changes, done.report), touched))
        }
        Err(e @ (LocalError::Refused(_) | LocalError::Stopped)) => Err(e),
        Err(_) => Err(refused),
    }
}

/// One run of [`replace_open`] on the body as it is.
fn replace_core(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget = cx.budget();
    let mut work = Work {
        body,
        new: BTreeMap::new(),
        res,
        tol: res.xsect().mm(),
        budget: &mut budget,
        stop: cx.stop,
        calls: 0,
        carry: known.carry.take(),
        given: std::mem::take(&mut known.given),
        images: std::mem::take(&mut known.images),
        open: std::mem::take(&mut known.open),
        wide: BTreeMap::new(),
        no_wide: false,
        feet: Feet::default(),
        sampled: Some(Sampled::default()),
        noded: Vec::new(),
        held: crate::delete::Held::WORLD,
    };
    for (face, surface) in with {
        let old = body.face(*face).ok_or(LocalRefusal::NoFace(*face))?;
        if work.new.contains_key(face) {
            return Err(ReplaceRefusal::Repeated { face: *face }.into());
        }
        if surface != old.surface() {
            work.new.insert(*face, surface.clone());
        }
    }
    if work.new.is_empty() {
        let (same, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        return Ok((Done::new(same, changes, Report::empty(0)), BTreeSet::new()));
    }
    let planned = match work.plan() {
        // A continued surface far from its patch can be too loose to certify a trace there (a
        // fitted net's polynomial continuation, say): the sections are cut over the surfaces'
        // own domains instead, and a hit past them is the gap refusal.
        Err(LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
            cause: SsiError::Uncertified { .. },
            ..
        }))) if !work.wide.is_empty() => {
            work.wide.clear();
            work.no_wide = true;
            work.sampled = Some(Sampled::default());
            work.plan()
        }
        other => other,
    };
    // Given back for another run.
    known.carry = work.carry.take();
    known.given = std::mem::take(&mut work.given);
    known.images = std::mem::take(&mut work.images);
    let plan = planned?;
    let calls = work.calls;
    let new = std::mem::take(&mut work.new);
    let Sampled {
        edges: sampled,
        caps,
        ..
    } = work.sampled.take().unwrap_or_default();
    let mut dropped_from: Vec<FaceId> = Vec::new();
    for &e in &plan.dropped {
        dropped_from.extend(
            body.edge(e)
                .ok_or_else(|| absent(e.into()))?
                .fins()
                .map(|f| f.face),
        );
    }
    let wide = std::mem::take(&mut work.wide);
    let mut draft = body.edit();
    for (face, surface) in new.iter().chain(&wide) {
        let rec = draft
            .face_mut(*face)
            .ok_or_else(|| absent((*face).into()))?;
        rec.surface = wide.get(face).unwrap_or(surface).clone();
    }
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        // A touch kept whole stands within its accuracy of every wall, as it stood.
        if !plan.kept.contains(v) {
            rec.accuracy = None;
        }
    }
    for &f in &dropped_from {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for lp in &mut rec.loops {
            lp.uses.retain(|u| !plan.dropped.contains(&u.edge));
        }
    }
    for &e in &plan.dropped {
        draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        // a traced branch taken by its sampled test, or a given curve with its caller's record
        geom.accuracy = match sampled.get(e) {
            Some(&dev) => Some(Sampled::record(dev)),
            None => known.records.get(e).cloned(),
        };
    }
    let mut faces = plan.faces;
    let mut capping = Vec::new();
    for c in &caps {
        capping.push(cap::build(&mut draft, c)?);
    }
    for s in &plan.splits {
        split::build(&mut draft, s)?;
    }
    flip::build(&mut draft, &plan.reshape)?;
    capping.extend(step::build(&mut draft, &plan.steps)?);
    // A face on a NURBS surface, or with a traced edge, has pcurves with no closed form:
    // they are fitted (FT6). Every other face's are exact, as before.
    let mut raised = Vec::new();
    for f in &faces {
        if needs_fit(body, *f, &plan.edges, &wide) {
            let fitted = draft
                .write_pcurves_fitting(*f, cx.doc, &mut budget, cx.stop)
                .map_err(|e| match cx.stop.check() {
                    Err(_) => LocalError::Stopped,
                    Ok(()) => unwritten(body, &plan.edges, res, e),
                })?;
            raised.extend(fitted.into_iter().filter_map(|u| u.raise));
        } else {
            draft
                .write_pcurves(*f, cx.doc)
                .map_err(|e| unwritten(body, &plan.edges, res, e))?;
        }
    }
    for &f in &capping {
        draft
            .write_pcurves(f, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    faces.extend(capping);
    // A face whose uses stay on its own surface's domain keeps that surface: the wide one is
    // the same there, bit for bit, so the pcurves hold on it.
    for f in wide.keys() {
        let own = match new.get(f) {
            Some(s) => s.clone(),
            None => body
                .face(*f)
                .ok_or_else(|| absent((*f).into()))?
                .surface()
                .clone(),
        };
        let rec = draft.face_mut(*f).ok_or_else(|| absent((*f).into()))?;
        if uses_within(&rec.loops, &own) {
            rec.surface = own;
        }
    }
    let protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !plan.edges.contains_key(e) && !plan.dropped.contains(e))
        .collect();
    draft
        .heal(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    // For an offset ([`replace_faces_crossing`]), a plane face whose loops cross (an inner
    // loop's wall moved past the outer loop's) makes the body the pin's offset temporary: it
    // passes through itself, so the side its shells enclose is not defined, and the caller
    // resolves its crossing loops (`crate::resolve_crossing_loops`, whose edit is finished
    // whole and oriented) or refuses them by its check of the loops. Its orientation is not
    // checked here (solidcraft#18278: three holes' offsets round an island, covering the
    // face's outer loop, wind the temporary's volume negative).
    let crossing = known.finish == Finish::Crossing
        && faces.iter().any(|&f| {
            draft
                .face(f)
                .is_some_and(|face| crate::crossing::draft_loops_cross(face, res))
        });
    let finished = if crossing {
        draft.finish_unoriented(cx.doc)
    } else {
        draft.finish(cx.doc)
    };
    let (made, changes) = finished.map_err(|u| match u.cause {
        // Both ends of a seam passed: the loop closes a period on, and the face wraps.
        cause @ FinishCause::Geometry(GeometryCause::FaceWraps { .. }) => {
            passed_seam(body, &plan.edges, res)
                .map_or_else(|| LocalDefect::Finish(cause).into(), LocalError::from)
        }
        cause => LocalDefect::Finish(cause).into(),
    })?;
    Ok((
        Done::new(
            made,
            changes,
            Report::new(Vec::new(), Vec::new(), raised, calls),
        ),
        faces,
    ))
}

/// The refusal of a face whose pcurves were not written for `e`: the passed seam's where its
/// loop winds because of one ([`passed_seam`]).
fn unwritten(
    body: &Brep,
    edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    res: Resolution,
    e: PcurveWriteError,
) -> LocalError {
    match e {
        PcurveWriteError::Winds { .. } => passed_seam(body, edges, res),
        _ => None,
    }
    .map_or_else(|| LocalDefect::Pcurves(e).into(), LocalError::from)
}

/// [`ReplaceRefusal::SeamPassed`], where every arc whose ends passed each other in the new
/// `edges` ends at a seam's end and is outweighed by the arc beyond it. An arc whose ends
/// passed elsewhere, or a rim's whole stretch lost with the seam on it, has no place in the
/// result wherever the seam is: `None`.
fn passed_seam(
    body: &Brep,
    edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    res: Resolution,
) -> Option<ReplaceRefusal> {
    // An arc's new length, signed: an arc whose ends passed was given the rest of the turn.
    let signed = |e: EdgeId| {
        let (Curve::Circle(c), now) = edges.get(&e)? else {
            return None;
        };
        let edge = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Circle(_),
            interval: was,
        } = &edge.geometry().shape
        else {
            return None;
        };
        let [a, b] = edge.ends();
        let (was, now) = (was.max() - was.min(), now.max() - now.min());
        let turned = now - was > core::f64::consts::PI;
        let length = if turned {
            now - core::f64::consts::TAU
        } else {
            now
        };
        (a != b).then(|| (length * c.radius().mm(), c))
    };
    let is_seam = |e: scx_brep::Edge<'_>| {
        let mut on = e.fins().map(|f| f.face);
        matches!((on.next(), on.next(), on.next()), (Some(f), Some(g), None) if f == g)
    };
    let mut passed = None;
    for &e in edges.keys() {
        let Some((lost, c)) = signed(e).filter(|(length, _)| *length < 0.0) else {
            continue;
        };
        let vertex = body.edge(e)?.ends().into_iter().find(|&v| {
            let round = || body.edges().filter(move |x| x.ends().contains(&v));
            round().any(is_seam)
                && round().any(|x| {
                    x.id() != e
                        && signed(x.id()).is_some_and(|(length, d)| {
                            (c.frame().origin() - d.frame().origin()).length() <= res.xsect().mm()
                                && length + lost > res.xsect().mm()
                        })
                })
        })?;
        passed = passed.or(Some(ReplaceRefusal::SeamPassed { vertex }));
    }
    passed
}

/// The resolutions by which [`loops_hold`] grows loop boxes before it lets them clear a face.
const LOOP_BOX_PAD: f64 = 8.0;

/// Each face among `faces` still bounds a region in `made`: no segment of its loops crosses
/// or touches another, in its own loop or another, and on a plane face no hole lies outside
/// the outer loop or inside another hole. A plane face is read in its plane's coordinates
/// ([`plane_loops`]), a curved one in its uv ([`uv_loops`], tasks `CO29b`). A curved face
/// [`uv_loops`] does not read (an exact pcurve through a chart, a dense traced one) has its
/// loops told apart by enclosures of their pcurves instead ([`uv_boxes_apart`], task
/// `CO29d`, `CO29e`): loops within the zone are refused as crossing, one loop coming back
/// within the zone of itself as crossing itself, and loops it cannot tell apart within its
/// budget are refused by name. Where no seam edge cuts a periodic direction, or a loop wraps
/// round it, loops are also told apart a whole period on. A plane face with an edge its
/// reader does not take, or one whose region the planar check leaves undecided, is not
/// checked here. Faces whose loops' boxes and joints stand apart
/// ([`loops_apart`]) are cleared without the exact check. A plane face whose loops pass a
/// vertex more than once is judged with those corners cut ([`touches_hold`]).
pub(crate) fn loops_hold(made: &Brep, faces: &BTreeSet<FaceId>) -> Result<(), LocalError> {
    judge_loops(made, faces, Judge::Seen)
}

/// What [`judge_loops`] takes for a region where it cannot tell.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Judge {
    /// A face not seen to fail: the replacement kept its loops' order, so they are apart
    /// unless something says otherwise.
    Seen,
    /// Only a face proved to be one, for loops that stood on each other before
    /// ([`crate::part`]); any other is [`ReplaceRefusal::LoopsUnchecked`].
    Proved,
}

/// [`loops_hold`], with what is taken of a face it cannot read or decide.
pub(crate) fn judge_loops(
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    bar: Judge,
) -> Result<(), LocalError> {
    let unsure = |f: FaceId| match bar {
        Judge::Seen => Ok(()),
        Judge::Proved => Err(LocalError::from(ReplaceRefusal::LoopsUnchecked { face: f })),
    };
    let zone = made.resolution().zone().mm();
    for &f in faces {
        let Some(face) = made.face(f) else {
            continue;
        };
        let plane = matches!(face.surface(), Surface::Plane(_));
        let read = if plane {
            plane_loops(face)
        } else {
            uv_loops(face, zone)
        };
        let Some(mut loops) = read else {
            if plane {
                unsure(f)?;
            } else {
                match uv_boxes_apart(face, zone) {
                    BoxVerdict::Apart => {}
                    BoxVerdict::Near => {
                        return Err(ReplaceRefusal::LoopsCross { face: f }.into());
                    }
                    BoxVerdict::NearItself => {
                        return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into());
                    }
                    BoxVerdict::Unchecked => {
                        return Err(ReplaceRefusal::LoopsUnchecked { face: f }.into());
                    }
                }
            }
            continue;
        };
        if loops.is_empty() || loops_apart(&loops, LOOP_BOX_PAD * zone) {
            continue;
        }
        if plane && let Some(lobes) = Lobes::of(face, &loops) {
            touches_hold(f, &lobes, made.resolution())?;
            continue;
        }
        let outer = loops.remove(0);
        match Region::new(outer, loops, made.resolution()) {
            Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
                if a.in_loop == b.in_loop =>
            {
                return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into());
            }
            Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. }) => {
                return Err(ReplaceRefusal::LoopsCross { face: f }.into());
            }
            // Which uv loop is outer is the record's order, not the surface's: on a curved
            // face only a crossing is judged.
            Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) if plane => {
                return Err(ReplaceRefusal::LoopsCross { face: f }.into());
            }
            Ok(_) | Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) => {}
            Err(_) => unsure(f)?,
        }
    }
    Ok(())
}

/// Whether plane face `f` still bounds a region where its loops pass a vertex more than once,
/// as where walls standing on it touch along an edge: no segment crosses another away from
/// those vertices, and no hole lies outside the outer loop or in another. `None` for a face
/// not on a plane, one with an edge other than a line, an arc or a circle, and one whose
/// loops pass every vertex once, which its region judges as it is.
#[must_use]
pub fn touching_loops_hold(body: &Brep, f: FaceId) -> Option<bool> {
    let face = body.face(f)?;
    let loops = plane_loops(face)?;
    let lobes = Lobes::of(face, &loops)?;
    Some(touches_hold(f, &lobes, body.resolution()).is_ok())
}

/// How far apart, in zones, the cut corners at a touch may come to stand before the touch is
/// taken for a crossing ([`touches_hold`]).
const TOUCH_SPREAD: f64 = 4.0;

/// Plane face `f`, whose loops pass a vertex more than once, still bounds a region: with each
/// corner there cut off by a short chord ([`Lobes::cut`]), no segment crosses or touches
/// another and no hole lies outside the outer loop or in another. The walls at such a vertex
/// meet within the tolerance of it, so their sections run within the zone of each other there
/// (an arc's length of it, for walls tangent along an edge) and may cross inside it. The cut
/// grows until they stand clear; corners still not clear where they are [`TOUCH_SPREAD`]
/// zones apart cross. A crossing the cut would hide, a lens past the zone a few zones deep,
/// is found first on the edges' own curves ([`Lobes::legs_cross`]).
pub(crate) fn touches_hold(f: FaceId, lobes: &Lobes, res: Resolution) -> Result<(), LocalError> {
    let zone = res.zone().mm();
    match lobes.legs_cross(zone, TOUCH_SPREAD * zone) {
        Some(true) => return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into()),
        Some(false) => return Err(ReplaceRefusal::LoopsCross { face: f }.into()),
        None => {}
    }
    let mut s = LOOP_BOX_PAD * zone;
    let mut why = ReplaceRefusal::LoopsUnchecked { face: f };
    while let Some((mut segs, apart)) = lobes.cut(s) {
        let outer = segs.remove(0);
        let one_loop = |a: LoopId, b: LoopId| {
            let from = |l: LoopId| match l {
                LoopId::Outer => lobes.from.first(),
                LoopId::Hole(i) => lobes.from.get(i + 1),
            };
            from(a) == from(b)
        };
        why = match Region::new(outer, segs, res) {
            Ok(_) => return Ok(()),
            Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
                if one_loop(a.in_loop, b.in_loop) =>
            {
                ReplaceRefusal::LoopCrossesItself { face: f }
            }
            Err(
                PlanarError::Crossing { .. }
                | PlanarError::Touching { .. }
                | PlanarError::HoleOutside { .. }
                | PlanarError::HoleInHole { .. },
            ) => ReplaceRefusal::LoopsCross { face: f },
            Err(_) => ReplaceRefusal::LoopsUnchecked { face: f },
        };
        if apart > TOUCH_SPREAD * zone {
            break;
        }
        s *= 2.0;
    }
    Err(why.into())
}

/// Whether face `f`'s pcurves need the fitting writer: its surface is not analytic, or one
/// of its edges' curves (new or kept) is a traced NURBS curve.
fn needs_fit(
    body: &Brep,
    f: FaceId,
    edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    wide: &BTreeMap<FaceId, Surface>,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    if wide.contains_key(&f) || !is_analytic(face.surface()) {
        return true;
    }
    face.uses().any(|u| {
        let e = u.record().edge;
        match edges.get(&e) {
            Some((c, _)) => matches!(c, Curve::Nurbs(_)),
            None => body.edge(e).is_some_and(|edge| {
                matches!(
                    &edge.geometry().shape,
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            }),
        }
    })
}

/// Whether every use of `loops` lies in `s`'s domain: each pcurve's enclosure over eighths of
/// its interval inside the domain grown by a billionth of its width (the rounding of a
/// pcurve that ends on the domain's side).
pub(crate) fn uses_within(loops: &[scx_brep::LoopRecord], s: &Surface) -> bool {
    let d = s.domain();
    let inside = |p: ParamDomain, lo: f64, hi: f64| match p {
        ParamDomain::Bounded(e) => {
            let slack = 1.0e-9 * e.length();
            lo >= e.min() - slack && hi <= e.max() + slack
        }
        _ => true,
    };
    loops.iter().flat_map(|l| &l.uses).all(|u| match &u.geom {
        scx_brep::UseGeom::Pcurve { curve, interval } => (0..8).all(|i| {
            let (a, b) = (
                interval.evaluate(f64::from(i) / 8.0),
                interval.evaluate(f64::from(i + 1) / 8.0),
            );
            let bx = curve.enclose_over(a, b);
            inside(d.u, bx.x.lo, bx.x.hi) && inside(d.v, bx.y.lo, bx.y.hi)
        }),
        scx_brep::UseGeom::Point(p) => inside(d.u, p.x, p.x) && inside(d.v, p.y, p.y),
    })
}

/// What the replacement reads while it plans.
pub(crate) struct Work<'a, 'b> {
    pub(crate) body: &'a Brep,
    /// The replaced faces' new surfaces, oriented once planned.
    pub(crate) new: BTreeMap<FaceId, Surface>,
    pub(crate) res: Resolution,
    /// How far a computed point may stand from each surface it lies on.
    pub(crate) tol: f64,
    pub(crate) budget: &'b mut Budget,
    pub(crate) stop: &'b Stop,
    /// The intersections made.
    pub(crate) calls: u64,
    /// The faces moved by one rigid map, if any.
    pub(crate) carry: Option<Carry>,
    /// The new curves the caller gives ([`replace_faces_given`]).
    pub(crate) given: BTreeMap<EdgeId, Curve>,
    /// The new points of smooth vertices the caller gives ([`replace_faces_crossing`]).
    pub(crate) images: BTreeMap<VertexId, Point3>,
    /// The NURBS surfaces of the faces round the change continued past their domains
    /// (LO1's [`extend`]): the same surface on the old domain, so the new edges and vertices
    /// can lie past it.
    pub(crate) wide: BTreeMap<FaceId, Surface>,
    /// Set on the second plan: no surface is continued.
    pub(crate) no_wide: bool,
    /// The feet found on NURBS curves so far ([`Feet`]).
    pub(crate) feet: Feet,
    /// Where a loose traced branch may be taken by the pin's sampled span test (the face
    /// replacement's own sections, `PT16b`), what was so taken; `None` refuses it
    /// `Uncertified` as before.
    pub(crate) sampled: Option<Sampled>,
    /// The sections joined through a crossing node ([`nodes::through`]).
    pub(crate) noded: Vec<Arc<NurbsCurve<3>>>,
    /// The frame the heal's reach is held in ([`crate::delete::Held`], PF808).
    pub(crate) held: crate::delete::Held,
    /// A shell's open faces, which stay ([`replace_faces_opened`]).
    pub(crate) open: BTreeSet<FaceId>,
}

/// The traced branches a replacement took by the pin's sampled span test
/// ([`general::refit`], `Owed::TracedSpan`), and the edges built on them: each such edge is
/// recorded Sampled with the branch's sampled deviation.
#[derive(Default)]
pub(crate) struct Sampled {
    /// Each refit branch and its sampled deviation: an accuracy by construction (a branch
    /// whose deviation is NaN or infinite is refused, never recorded exact, PF1570).
    curves: Vec<(Arc<NurbsCurve<3>>, Accuracy)>,
    /// The edges whose new curve is one of `curves`, with its deviation.
    edges: BTreeMap<EdgeId, Accuracy>,
    /// The vertices capped ([`cap`], row `PT16c`).
    caps: Vec<cap::Cap>,
    /// Where each edge at a capped vertex now ends there.
    ends: BTreeMap<(EdgeId, VertexId), Point3>,
}

impl Sampled {
    /// The record of an edge on a branch taken with deviation `dev`.
    fn record(dev: Accuracy) -> Arc<Recorded> {
        Arc::new(Recorded {
            acc: dev,
            basis: Basis::Sampled {
                owed: Owed::TracedSpan,
            },
        })
    }
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    /// The touches kept whole ([`Work::kept_pinch`]): each keeps its recorded accuracy.
    kept: BTreeSet<VertexId>,
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// Every face with a fin on a changed edge, and the replaced faces.
    faces: BTreeSet<FaceId>,
    /// The collapsed edges (poles) the new surfaces leave off the body (research 80 `OF16`):
    /// removed with their uses.
    dropped: BTreeSet<EdgeId>,
    /// The vertices split ([`split`], row `LO15`).
    splits: Vec<split::Split>,
    /// The edges squeezed out or flipped ([`flip`]).
    reshape: flip::Reshape,
    /// The step walls ([`step`]).
    steps: Vec<step::Step>,
}

/// How a moved vertex is placed.
enum Placing {
    /// By the carry's map: every face round it moves with it.
    Carried,
    /// At a pole or seam crossing of its one face.
    Lone(FaceId),
    /// Where one of its edges' curves meets a surface of one of its faces.
    Hit,
    /// A pole of its face that the new surfaces leave off the body: on the section of its
    /// two faces nearest the new pole ([`Work::pole_leaves`]).
    Leaves(FaceId),
}

/// A certified traced section ([`Work::trace`]).
pub(crate) enum Trace {
    /// The surfaces are one where they meet, and no branch leaves the overlap.
    Coincident,
    /// The branches, each certified or recorded Sampled ([`Work::sampled`]), and the isolated
    /// points where the surfaces touch.
    Pieces {
        pieces: Vec<IntersectionCurve>,
        touches: Vec<Point3>,
    },
}

/// An edge's curve after the replacement, before its piece is chosen.
pub(crate) enum NewCurve {
    /// The pieces of its faces' new surfaces' intersection, and whether it gave points only.
    Pieces(Vec<IntersectionCurve>, bool),
    /// A seam's new iso line: a cylinder's or cone's ruling, a sphere's meridian, a torus's
    /// meridian or parallel.
    Seam(Curve),
    /// The old curve under the carry's map, and its interval moved onto the image.
    Carried(Curve, Extent1d),
    /// The caller's curve ([`replace_faces_given`]), running as the old one did.
    Given(Curve),
    /// The surfaces are one.
    Coincident,
}

pub(crate) const fn is_analytic(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

const SIDES: [Approach; 2] = [Approach::Above, Approach::Above];

impl Work<'_, '_> {
    /// Whether the carry moves face `f`.
    fn carries_face(&self, f: FaceId) -> bool {
        self.carry.as_ref().is_some_and(|c| c.faces.contains(&f))
    }

    /// Whether the carry moves both faces of edge `e`.
    fn carries_edge(&self, e: EdgeId) -> Result<bool, LocalError> {
        if self.carry.is_none() {
            return Ok(false);
        }
        Ok(self.around(e)?.iter().all(|&f| self.carries_face(f)))
    }

    /// Whether the carry moves every face round vertex `v`.
    fn carries_vertex(&self, v: VertexId) -> Result<bool, LocalError> {
        if self.carry.is_none() {
            return Ok(false);
        }
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        for e in vx.edges() {
            if !self.around(e.id())?.iter().all(|&f| self.carries_face(f)) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The old geometry of edge `e` under the carry's map.
    fn carried(&self, e: EdgeId) -> Result<Option<NewCurve>, LocalError> {
        let Some(carry) = &self.carry else {
            return Ok(None);
        };
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let (image, shift) = curve.transformed(&carry.map)?;
        let ivl = shift
            .extent(*interval)
            .ok_or(LocalDefect::Curve(CurveError::NotFinite(Part::Map)))?;
        Ok(Some(NewCurve::Carried(image, ivl)))
    }

    /// The face's surface after the replacement.
    fn surface(&self, f: FaceId) -> Option<&Surface> {
        self.wide.get(&f).or_else(|| self.own(f))
    }

    /// The face's surface after the replacement, before any extension.
    fn own(&self, f: FaceId) -> Option<&Surface> {
        self.new
            .get(&f)
            .or_else(|| self.body.face(f).map(Face::surface))
    }

    pub(crate) fn surface_of(&self, f: FaceId) -> Result<&Surface, LocalError> {
        self.surface(f).ok_or_else(|| absent(f.into()))
    }

    pub(crate) fn foot(&mut self, s: &Surface, p: Point3) -> Result<(Point2, f64), LocalError> {
        let inv = s.invert(p, None, None, self.budget, self.stop)?;
        let f = inv.foot();
        Ok((f.at, f.distance))
    }

    /// The edge's two faces, the same face twice for a seam.
    pub(crate) fn fins(&self, e: EdgeId) -> Result<[FaceId; 2], LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let mut fins = edge.fins().map(|f| f.face);
        match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) => Ok([a, b]),
            _ => Err(ReplaceUnsupported::NonManifold { edge: e }.into()),
        }
    }

    /// The faces of the edge's fins: one for a collapsed edge (a pole), two, or four and more
    /// where walls touch along the edge.
    fn around(&self, e: EdgeId) -> Result<Vec<FaceId>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if fins.is_empty() {
            return Err(ReplaceUnsupported::NonManifold { edge: e }.into());
        }
        Ok(fins)
    }

    fn plan(&mut self) -> Result<Plan, LocalError> {
        let body = self.body;
        // The replaced faces' edges, the neighbours and the supported kinds.
        let mut changed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
        // A kept net on a plane with a pole at a moved vertex moves as that plane.
        self.continue_planes()?;
        let replaced: Vec<FaceId> = self.new.keys().copied().collect();
        for &g in &replaced {
            let face = body.face(g).ok_or_else(|| absent(g.into()))?;
            if self.new.get(&g).is_some_and(is_procedural) {
                return Err(ReplaceUnsupported::Procedural { face: g }.into());
            }
            for u in face.uses() {
                changed.insert(u.record().edge);
            }
        }
        for &e in &changed {
            // A carried edge is not met again: its faces need not be two (a sheet's open
            // edge, carried with its one face).
            if is_collapsed(body, e)? || self.carries_edge(e)? {
                continue;
            }
            let [a, b] = self.fins(e)?;
            for f in [a, b] {
                if self.surface(f).is_none_or(is_procedural) {
                    return Err(ReplaceUnsupported::Procedural { face: f }.into());
                }
            }
            if a == b && !self.carries_face(a) {
                seams.insert(e);
                if !is_analytic(self.surface_of(a)?) {
                    // Refused here, before any section is made, where the net has none.
                    self.net_seam(a, e)?;
                    continue;
                }
                if self.surface_of(a)?.domain().u.period().is_none() {
                    return Err(ReplaceRefusal::SeamOpens { face: a }.into());
                }
            }
        }
        // A carried face keeps its side: the map is a proper rigid motion.
        for &g in &replaced {
            if !self.carries_face(g) {
                self.orient(g)?;
            }
        }
        // The vertices that move and every edge they end.
        let mut moved: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            moved.extend(edge.ends());
        }
        let mut touched: BTreeSet<EdgeId> = changed.clone();
        for &v in &moved {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            touched.extend(vx.edges().map(scx_brep::Edge::id));
        }
        // The kept NURBS surfaces round the change, continued past their domains. A new
        // surface is taken over the domain it is given: its caller states where it holds (an
        // offset's net is certified only there, research 80 `OF3n`), and a continuation
        // guessed past it only lengthens the traces over geometry no face keeps.
        let mut near: BTreeSet<FaceId> = BTreeSet::new();
        for &e in &touched {
            near.extend(self.around(e)?);
        }
        for f in near {
            if !self.new.contains_key(&f) {
                self.widen(f)?;
            }
        }
        // How each moved vertex is placed: by the map, at a pole or seam crossing of its one
        // face, or by a curve meeting a surface.
        // Edges between faces of one plane moved apart along it: a wall each ([`step`]),
        // whose ends the step places.
        let steps = self.steps(&changed)?;
        let fixed: BTreeSet<VertexId> = steps.iter().flat_map(step::Step::vertices).collect();
        let mut placing: BTreeMap<VertexId, Placing> = BTreeMap::new();
        for &v in &moved {
            if fixed.contains(&v) {
                continue;
            }
            let how = if self.carries_vertex(v)? {
                Placing::Carried
            } else if let Some(g) = self.lone_face(v)? {
                Placing::Lone(g)
            } else if let Some(g) = self.pole_on_faces(v, &touched)? {
                Placing::Lone(g)
            } else {
                Placing::Hit
            };
            placing.insert(v, how);
        }
        let mut collapsed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
        for &e in &touched {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if matches!(edge.geometry().shape, EdgeShape::Collapsed) {
                let at = edge.geometry().ends[0];
                if matches!(placing.get(&at), Some(Placing::Hit) | None) {
                    let Some(g) = self.pole_leaves(at, e)? else {
                        return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
                    };
                    placing.insert(at, Placing::Leaves(g));
                    dropped.insert(e);
                }
                collapsed.insert(e);
            }
        }
        // The new curves: carried by the map, a seam's iso line, or a section.
        let mut curves: BTreeMap<EdgeId, NewCurve> = BTreeMap::new();
        for &e in &touched {
            if collapsed.contains(&e) || !self.carries_edge(e)? {
                continue;
            }
            if let Some(c) = self.carried(e)? {
                curves.insert(e, c);
            }
        }
        for &e in &changed {
            if let Some(c) = self.given.get(&e)
                && !curves.contains_key(&e)
                && !seams.contains(&e)
                && !collapsed.contains(&e)
            {
                curves.insert(e, NewCurve::Given(c.clone()));
            }
        }
        for s in &steps {
            curves.insert(s.edge, NewCurve::Given(s.curve()?));
        }
        let needs_box = changed
            .iter()
            .any(|e| !curves.contains_key(e) && !seams.contains(e) && !collapsed.contains(e))
            || placing.values().any(|p| matches!(p, Placing::Hit));
        let corners = if needs_box {
            Some(self.work_box(&moved)?)
        } else {
            None
        };
        let boxed = |c: &Option<[Point3; 8]>| c.ok_or(LocalError::from(LocalDefect::NoBox));
        // The traced sections, by pair of faces.
        let mut traced: BTreeMap<[FaceId; 2], Vec<IntersectionCurve>> = BTreeMap::new();
        for &e in &changed {
            if curves.contains_key(&e) || collapsed.contains(&e) {
                continue;
            }
            let [a, b] = self.fins(e)?;
            let pair = [a.min(b), a.max(b)];
            let c = if seams.contains(&e) {
                NewCurve::Seam(if is_analytic(self.surface_of(a)?) {
                    self.seam(a, e)?
                } else {
                    self.net_seam(a, e)?
                })
            } else if let Some(c) = traced.get(&pair) {
                // The same two surfaces over the same box: one section, so the pair's edges
                // lie on one curve and may be joined.
                NewCurve::Pieces(c.clone(), false)
            } else {
                match self.section(e, a, b, &boxed(&corners)?)? {
                    NewCurve::Coincident => self.ruling(e, a, b)?,
                    c => c,
                }
            };
            if let NewCurve::Pieces(ps, false) = &c
                && ps.iter().any(|p| matches!(p.curve, Curve::Nurbs(_)))
            {
                traced.entry(pair).or_insert_with(|| ps.clone());
            }
            curves.insert(e, c);
        }
        // The vertices.
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut kept: BTreeSet<VertexId> = BTreeSet::new();
        let mut splits: Vec<split::Split> = Vec::new();
        let mut at_apex: Vec<FaceId> = Vec::new();
        for (&v, how) in &placing {
            let p = match how {
                Placing::Carried => {
                    let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                    self.carry.as_ref().map_or(old, |c| c.map.apply(old))
                }
                Placing::Lone(g) => self.lone_point(v, *g)?,
                Placing::Leaves(g) => self.leaving_point(v, *g, &curves)?,
                Placing::Hit if let Some(p) = self.kept_pinch(v)? => {
                    kept.insert(v);
                    p
                }
                Placing::Hit => match self.net_corner(v, &curves)?.map_or_else(
                    || self.vertex(v, &changed, &curves, &boxed(&corners)?),
                    |p| Ok((p, Vec::new())),
                ) {
                    Ok((p, apex)) => {
                        at_apex.extend(apex);
                        p
                    }
                    // Faces whose new surfaces leave a gap at the vertex: four planes split it
                    // (row `LO15`), else it is capped where the pin caps it (row `PT16c`).
                    Err(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::GapDoesNotClose { faces },
                    ))) => match self.split(v, &curves, &boxed(&corners)?)? {
                        Some(s) => {
                            let p = s.a;
                            splits.push(s);
                            p
                        }
                        None => match self.cap(v, &curves)? {
                            Some(p) => p,
                            None => return Err(gap(faces).into()),
                        },
                    },
                    Err(e) => return Err(e),
                },
            };
            vertices.insert(v, p);
        }
        // Edges between planes whose new ends meet or cross (the pin's #1126, [`flip`]).
        vertices.extend(steps.iter().flat_map(step::Step::places));
        // A vertex a split or a step places is decided there: no edge it ends is squeezed
        // or flipped.
        let mut decided = fixed.clone();
        decided.extend(splits.iter().map(|s| s.v));
        let reshape = self.reshape(&changed, &mut vertices, &decided)?;
        let gone: BTreeSet<EdgeId> = reshape.gone().collect();
        // The edges.
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        let mut faces: BTreeSet<FaceId> = self.new.keys().copied().collect();
        for &e in &touched {
            faces.extend(self.around(e)?);
            if collapsed.contains(&e) || gone.contains(&e) {
                continue;
            }
            let old = body
                .edge(e)
                .ok_or_else(|| absent(e.into()))?
                .geometry()
                .ends;
            let now = reshape.ends(e, old);
            // An edge that now ends at a split's new vertex is met there.
            let moved_end: Vec<&split::Split> =
                splits.iter().filter(|s| s.far.contains(&e)).collect();
            // A step's second face's edge at an end ends at the new vertex there.
            let lowered: Vec<(VertexId, Point3)> =
                steps.iter().flat_map(|s| s.lowered(e)).collect();
            let new = if moved_end.is_empty() && lowered.is_empty() && now == old {
                self.edge(e, curves.get(&e), &vertices)?
            } else {
                // An edge rewired to another vertex is met at that vertex's place.
                let mut at = vertices.clone();
                for s in moved_end {
                    at.insert(s.v, s.b);
                }
                at.extend(lowered);
                for (o, n) in old.iter().zip(now) {
                    if *o != n
                        && let Some(&p) = vertices.get(&n)
                    {
                        at.insert(*o, p);
                    }
                }
                self.edge(e, curves.get(&e), &at)?
            };
            edges.insert(e, new);
        }
        dropped.extend(gone);
        if let Some(&face) = at_apex.first() {
            return Err(ReplaceRefusal::ConePastApex { face }.into());
        }
        Ok(Plan {
            vertices,
            kept,
            edges,
            faces,
            dropped,
            splits,
            reshape,
            steps,
        })
    }

    /// Continues the kept NURBS surface of `f` past its face's box by its local extension
    /// margin (row `PT80c`, [`reach`]), into [`Work::wide`]; a new surface is never widened
    /// (research 80 `OF3n`). An extension refused, a face with no neighbour, or one that
    /// nothing moved beside (no margin, [`reach::LocalReach::margin`]) leaves the surface as
    /// it is: the sections are then cut over its own domain.
    fn widen(&mut self, f: FaceId) -> Result<(), LocalError> {
        if self.no_wide {
            return Ok(());
        }
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let s = face.surface();
        if !matches!(s, Surface::Nurbs(_)) {
            return Ok(());
        }
        let Some(fb) = face.uv_box() else {
            return Ok(());
        };
        let Some(found) = self.local_reach(f)? else {
            return Ok(());
        };
        let Some(margin) = found.margin(self.tol) else {
            return Ok(());
        };
        let (x, to) = scx_surface::extend_by_margin(s, fb, margin);
        if to != fb {
            self.wide.insert(f, x);
        }
        Ok(())
    }

    /// The one face round `v` when every edge there is a seam or a pole of it and it is
    /// replaced: a sphere's or cone's pole, or the crossing of a torus's two seams.
    fn lone_face(&self, v: VertexId) -> Result<Option<FaceId>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut one: Option<FaceId> = None;
        for e in vx.edges() {
            for f in self.around(e.id())? {
                match one {
                    None => one = Some(f),
                    Some(g) if g == f => {}
                    Some(_) => return Ok(None),
                }
            }
        }
        Ok(one.filter(|g| self.new.contains_key(g)))
    }

    /// The face whose pole `v` is, when `v` ends a collapsed edge of a replaced sphere, cone or
    /// NURBS face `g` (a pole on the face's boundary, as where a half ball's flat runs through
    /// both poles), and the new surface's pole lies on every other face's surface round `v`
    /// (within the resolution's approximation): the vertex is then placed there, as a lone
    /// pole is (research 80 `OF11`). Where several faces have their pole at `v` (the halves of a
    /// dome), `g` is the first and the others' new poles are at its own. `None` otherwise, and
    /// the vertex is placed by a hit.
    fn pole_on_faces(
        &mut self,
        v: VertexId,
        touched: &BTreeSet<EdgeId>,
    ) -> Result<Option<FaceId>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let at = vx.point();
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        let mut poles: BTreeSet<FaceId> = BTreeSet::new();
        let mut round: BTreeSet<FaceId> = BTreeSet::new();
        for e in edges {
            let faces = self.around(e)?;
            if touched.contains(&e) && is_collapsed(self.body, e)? {
                poles.extend(&faces);
            }
            round.extend(faces);
        }
        for &f in &poles {
            let old = self.body.face(f).map(Face::surface);
            let has_pole = match (old, self.new.get(&f)) {
                (Some(Surface::Sphere(_)), Some(Surface::Sphere(_)))
                | (Some(Surface::Cone(_)), Some(Surface::Cone(_))) => true,
                (Some(old), Some(new)) => net_pole(old, new, at, self.tol).is_some(),
                _ => false,
            };
            if !has_pole {
                return Ok(None);
            }
        }
        let Some(&g) = poles.first() else {
            return Ok(None);
        };
        let p = self.lone_point(v, g)?;
        let within = self.res.approx().mm();
        for f in round {
            if f == g {
                continue;
            }
            let off = if poles.contains(&f) {
                self.lone_point(v, f)?.distance(p)
            } else {
                let s = self.surface_of(f)?.clone();
                self.foot(&s, p)?.1
            };
            if off > within {
                return Ok(None);
            }
        }
        Ok(Some(g))
    }

    /// The cone face whose pole `v` is (the end of collapsed edge `pole`), when the new
    /// surfaces leave that pole off the body (research 80 `OF16`): `v`'s other two edges both
    /// run between the cone and one plane face, and the new apex lies past that plane, on its
    /// air side, by more than the intersection tolerance. The pole is then no point of the
    /// body: its edge goes, and `v` stays on the section of the two faces, where the old
    /// edges become one curve. A half cone cut through its axis, shelled or with its cut moved
    /// in, is such a body. `None` otherwise (an apex on the plane is the lone pole's case, one
    /// on the material side would make the pole a point inside the face).
    fn pole_leaves(&mut self, v: VertexId, pole: EdgeId) -> Result<Option<FaceId>, LocalError> {
        let body = self.body;
        let [g] = self.around(pole)?[..] else {
            return Ok(None);
        };
        let kinds = (body.face(g).map(Face::surface), self.surface(g));
        if !matches!(kinds, (Some(Surface::Cone(_)), Some(Surface::Cone(_)))) {
            return Ok(None);
        }
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut plane: Option<FaceId> = None;
        let mut count = 0_usize;
        for e in vx.edges() {
            if e.id() == pole {
                continue;
            }
            if matches!(e.geometry().shape, EdgeShape::Collapsed) {
                return Ok(None);
            }
            let h = match self.fins(e.id())? {
                [a, b] if a == g && b != g => b,
                [a, b] if b == g && a != g => a,
                _ => return Ok(None),
            };
            if plane.is_some_and(|p| p != h) {
                return Ok(None);
            }
            plane = Some(h);
            count += 1;
        }
        let (Some(h), 2) = (plane, count) else {
            return Ok(None);
        };
        let Surface::Plane(pl) = self.surface_of(h)?.clone() else {
            return Ok(None);
        };
        let face = body.face(h).ok_or_else(|| absent(h.into()))?;
        let (front, back) = (
            face.shell(scx_brep::FaceSide::Front).region().is_solid(),
            face.shell(scx_brep::FaceSide::Back).region().is_solid(),
        );
        if front == back {
            return Ok(None);
        }
        let n = pl.normal(Point2::new(0.0, 0.0)).as_vec();
        let out = if front { -n } else { n };
        let apex = self.lone_point(v, g)?;
        let off = (apex - pl.frame().origin()).dot(out);
        Ok((off > self.tol).then_some(g))
    }

    /// Where vertex `v`, the pole of cone face `g` that leaves the body, goes: the foot of the
    /// new apex on the section its other edges lie on (one curve through the place, so any
    /// point of it between their far ends would do; the foot is the one fixed by the faces).
    fn leaving_point(
        &mut self,
        v: VertexId,
        g: FaceId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Point3, LocalError> {
        let apex = self.lone_point(v, g)?;
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let edges: Vec<EdgeId> = vx
            .edges()
            .filter(|e| !matches!(e.geometry().shape, EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        let Some(&e) = edges.first() else {
            return Err(LocalDefect::Boundary.into());
        };
        let Some(NewCurve::Pieces(ps, _)) = curves.get(&e) else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let Some(c) = nearest_piece(ps, apex, &mut self.feet, self.budget, self.stop) else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let at = self
            .feet
            .invert(&c, apex, None, self.budget, self.stop)?
            .foot()
            .at;
        Ok(c.point(at))
    }

    /// Where the lone vertex `v` of face `g` goes on its new surface: the sphere's pole on
    /// the old one's side (south at `v = 0`, north at `v = 1`), the cone's apex, or the ring
    /// torus's point where [`Self::seam_start`] puts its seams.
    fn lone_point(&mut self, v: VertexId, g: FaceId) -> Result<Point3, LocalError> {
        let old_p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let old = self
            .body
            .face(g)
            .ok_or_else(|| absent(g.into()))?
            .surface()
            .clone();
        let new = self.surface_of(g)?.clone();
        let p = match (&old, &new) {
            (Surface::Sphere(_), Surface::Sphere(s)) => {
                let (uv, _) = self.foot(&old, old_p)?;
                let [south, north] = s.poles();
                if uv.y < 0.5 { south.point } else { north.point }
            }
            (Surface::Cone(_), Surface::Cone(c)) => c.pole().point,
            (Surface::Nurbs(_), Surface::Nurbs(_)) => {
                net_pole(&old, &new, old_p, self.tol).ok_or(ReplaceUnsupported::Seam { face: g })?
            }
            (Surface::Torus(_), Surface::Torus(t)) if t.pole().is_none() => {
                new.point(self.seam_start(g, old_p)?)
            }
            _ => return Err(ReplaceUnsupported::Seam { face: g }.into()),
        };
        let (_, d) = self.foot(&new, p)?;
        if d > self.tol {
            return Err(gap(vec![g]).into());
        }
        Ok(p)
    }

    /// Turns the new surface of `g` to face the way the old one does at the face's first
    /// vertex where both have a normal.
    fn orient(&mut self, g: FaceId) -> Result<(), LocalError> {
        let face = self.body.face(g).ok_or_else(|| absent(g.into()))?;
        let old = face.surface().clone();
        let Some(new) = self.new.get(&g).cloned() else {
            return Ok(());
        };
        // A sphere's or torus's side is its own: its normal points away from its centre or
        // its tube's for one sense and toward it for the other, wherever the new one stands.
        // Sampling a vertex would not do: one far from a moved ring foots on its inner side.
        let same = match (&old, &new) {
            (Surface::Sphere(a), Surface::Sphere(b)) => Some(a.sense() == b.sense()),
            (Surface::Torus(a), Surface::Torus(b)) => Some(a.sense() == b.sense()),
            _ => None,
        };
        if let Some(same) = same {
            if !same {
                let (r, _) = new.reversed(ParamAxis::U);
                self.new.insert(g, r);
            }
            return Ok(());
        }
        let points: Vec<Point3> = face.uses().map(|u| u.start().point()).collect();
        for p in points {
            let (uo, _) = self.foot(&old, p)?;
            let (un, _) = self.foot(&new, p)?;
            let (Some(no), Some(nn)) = (old.normal(uo, SIDES), new.normal(un, SIDES)) else {
                continue;
            };
            let d = no.as_vec().dot(nn.as_vec());
            if d > SQUARE {
                return Ok(());
            }
            if d < -SQUARE {
                let (r, _) = new.reversed(ParamAxis::U);
                self.new.insert(g, r);
                return Ok(());
            }
            break;
        }
        Err(ReplaceUnsupported::Orientation { face: g }.into())
    }

    /// Eight corners of the work box: the body's box grown by its diagonal and twice the
    /// farthest a moving vertex stands from a new surface of its faces.
    pub(crate) fn work_box(
        &mut self,
        moved: &BTreeSet<VertexId>,
    ) -> Result<[Point3; 8], LocalError> {
        let b = self.body.bounding_box().ok_or(LocalDefect::NoBox)?;
        let (lo, hi) = (b.min(), b.max());
        let mut far = 0.0_f64;
        let news: Vec<(FaceId, Surface)> = self.new.iter().map(|(f, s)| (*f, s.clone())).collect();
        for &v in moved {
            let p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            for (_, s) in &news {
                let (_, d) = self.foot(s, p)?;
                far = far.max(d);
            }
        }
        let m = lo.distance(hi) + 2.0 * far + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    /// The part of `s`'s uv over the work box: a closed direction's whole turn, a bounded
    /// direction's range, and otherwise the corners' feet grown by the box's size, clipped
    /// to the domain (a cone's to its nappe).
    pub(crate) fn extent(
        &mut self,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<Extent2d, LocalError> {
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        let d = s.domain();
        let ends =
            |p: ParamDomain| matches!(p, ParamDomain::Bounded(_) | ParamDomain::Periodic { .. });
        // Both directions ended: the range ignores the feet, so none is taken (a NURBS
        // surface's inversion is a search).
        let feet = if ends(d.u) && ends(d.v) {
            &[][..]
        } else {
            &corners[..]
        };
        for &c in feet {
            let (uv, _) = self.foot(s, c)?;
            lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
            hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
        }
        let m = corners[0].distance(corners[7]);
        let u = range(d.u, lo.x, hi.x, m);
        let v = range(d.v, lo.y, hi.y, m);
        match (u, v) {
            (Some(u), Some(v)) => Ok(Extent2d::from_intervals(u, v)),
            _ => Err(LocalDefect::NoBox.into()),
        }
    }

    /// The new curve of `e` between two faces of one surface that still are after the
    /// replacement (a wall in pieces, as between two others that touch it): a straight edge's
    /// line through the feet of its ends, where the old middle's foot is on it too. Any other
    /// is [`NewCurve::Coincident`], which closes no gap.
    fn ruling(&mut self, e: EdgeId, a: FaceId, b: FaceId) -> Result<NewCurve, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } = &edge.geometry().shape
        else {
            return Ok(NewCurve::Coincident);
        };
        let s = self.surface_of(a)?.clone();
        if s != *self.surface_of(b)? || matches!(s, Surface::Plane(_)) || !is_analytic(&s) {
            return Ok(NewCurve::Coincident);
        }
        let mut feet = [Point3::ORIGIN; 3];
        for (foot, t) in feet
            .iter_mut()
            .zip([interval.min(), interval.mid(), interval.max()])
        {
            *foot = s.point(self.foot(&s, curve.point(t))?.0);
        }
        let [from, mid, to] = feet;
        let Ok(line) = Line::through(from, to) else {
            return Ok(NewCurve::Coincident);
        };
        let line = Curve::from(line);
        let off = self
            .feet
            .invert(&line, mid, None, self.budget, self.stop)?
            .foot()
            .distance;
        Ok(if off <= self.tol {
            NewCurve::Given(line)
        } else {
            NewCurve::Coincident
        })
    }

    /// Where the new surfaces of `a` and `b` meet over the work box.
    pub(crate) fn section(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        self.section_of(e, &sa, &sb, corners)
    }

    /// Where `sa` and `sb` meet over the work box: [`Self::section`] of two surfaces.
    pub(crate) fn section_of(
        &mut self,
        e: EdgeId,
        sa: &Surface,
        sb: &Surface,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (sa.clone(), sb.clone());
        let (ea, eb) = (self.extent(&sa, corners)?, self.extent(&sb, corners)?);
        self.calls += 1;
        if !is_analytic(&sa) || !is_analytic(&sb) {
            return self.traced(e, (&sa, &ea), (&sb, &eb));
        }
        // An analytic pair with no closed form here (a spiric section, say) is traced too
        // (research 80 OF3n), held to the same bar.
        match analytic::intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], self.res) {
            // Partly one surface (an extrusion partly in a plane) is coincident here too.
            Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. }) => {
                Ok(NewCurve::Coincident)
            }
            // A near pair's curve is no section to the zone: its edge would have to record how
            // far it stands off, and the new edges here record only what is traced.
            Closed::Solved(Intersection::Pieces { curves, points })
                if curves.iter().all(|c| c.near == Length::ZERO) =>
            {
                let only_points = curves.is_empty() && !points.is_empty();
                Ok(NewCurve::Pieces(curves, only_points))
            }
            Closed::Solved(Intersection::Empty) => Ok(NewCurve::Pieces(Vec::new(), false)),
            _ => self.traced(e, (&sa, &ea), (&sb, &eb)),
        }
    }

    /// Where a pair with a NURBS side, or an analytic pair with no closed form, meets, by the
    /// general method (research 73 SM6, SM7):
    /// its branches as pieces, each certified within half the zone, as the boolean's are.
    fn traced(
        &mut self,
        e: EdgeId,
        a: (&Surface, &Extent2d),
        b: (&Surface, &Extent2d),
    ) -> Result<NewCurve, LocalError> {
        match self.trace(a, b) {
            Ok(Trace::Coincident) => Ok(NewCurve::Coincident),
            Ok(Trace::Pieces { pieces, touches }) => {
                let only_points = pieces.is_empty() && !touches.is_empty();
                Ok(NewCurve::Pieces(pieces, only_points))
            }
            Err(SsiError::Stopped) => Err(LocalError::Stopped),
            Err(cause) => Err(ReplaceUnsupported::Section { edge: e, cause }.into()),
        }
    }

    /// The general method's section of `sa` and `sb` over their extents, asked for
    /// [`TRACE_ASK`] of the approximation tolerance, every branch held to the whole of it (the
    /// boolean's bar): a looser branch is [`SsiError::Uncertified`], unless this work takes
    /// [`Sampled`] branches and no surface is continued: then it is refit and taken where the
    /// pin's sampled span test passes ([`general::refit`]), and recorded in [`Work::sampled`].
    pub(crate) fn trace(
        &mut self,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
    ) -> Result<Trace, SsiError> {
        let within = self.res.approx();
        let t = general::intersect(
            sa,
            ea,
            sb,
            eb,
            [Accuracy::ZERO; 2],
            self.res,
            within * TRACE_ASK,
            self.budget,
            self.stop,
        )?;
        if t.branches.is_empty() && !t.coincident.is_empty() {
            return Ok(Trace::Coincident);
        }
        let mut pieces = Vec::with_capacity(t.branches.len());
        for b in t.branches {
            let contact = b.contact();
            let c = &b.certificate;
            // Beside a crossing node the surfaces nearly touch, and the bound of the curve is
            // its distance to the node, far more than it is off either surface. What an edge
            // needs is proved by each side's residual.
            let noded = matches!(b.ends, Ends::Open { start, end } if [start, end].iter().any(
                |e| matches!(e, End::Node(n) if t.nodes.get(*n).is_some_and(|n| n.kind == NodeKind::Crossing)),
            ));
            let loose = (c.curve.to_surfaces() > within && !noded)
                || c.on_surface
                    .iter()
                    .any(|o| matches!(o, OnSurface::Within(w) if *w > within));
            let span = b.curve.domain();
            if loose {
                // The replacement's own section, with no surface continued: the pin takes
                // the branch by its sampled span test, as the Boolean does (`BO40`). A branch
                // where the surfaces touch (`Owed::TangentContact`, PT13f) stays refused here:
                // no replacement case meets one.
                if let Some(sampled) = self.sampled.as_mut().filter(|_| self.wide.is_empty())
                    && let Some((fit, _, general::Taken { dev, .. })) = general::refit(
                        &b.curve,
                        &b.pcurves,
                        b.contact(),
                        [sa, sb],
                        within.mm(),
                        self.budget,
                        self.stop,
                    )?
                    .filter(|(_, _, t)| t.owed == Owed::TracedSpan)
                    // A deviation that is no accuracy (NaN, infinite) is a branch the
                    // samples did not pass: refused below, never recorded exact (PF1570).
                    && let Some(dev) = Accuracy::new(Length::from_mm(dev))
                {
                    let fit = Arc::new(fit);
                    sampled.curves.push((Arc::clone(&fit), dev));
                    let piece = IntersectionCurve {
                        span: fit.domain(),
                        curve: Curve::Nurbs(fit),
                        contact,
                        near: Length::ZERO,
                    };
                    pieces.push((piece, b.ends));
                    continue;
                }
                let at = b
                    .curve
                    .point(span.min(), Approach::Above)
                    .map_or(Point3::ORIGIN, |[x, y, z]| Point3::new(x, y, z));
                return Err(SsiError::Uncertified { at });
            }
            let piece = IntersectionCurve {
                curve: Curve::Nurbs(b.curve),
                span,
                contact,
                near: Length::ZERO,
            };
            pieces.push((piece, b.ends));
        }
        let (pieces, joined) = nodes::through(pieces, &t.nodes);
        self.noded.extend(joined);
        let touches = t.touches.iter().map(|x| x.point).collect();
        Ok(Trace::Pieces { pieces, touches })
    }

    /// The parameters of face `f`'s new surface that its seams through the old point `p` take:
    /// the periods' starts, or `p`'s own on the old surface where `p` is not at a start of it
    /// and the new surface has the old one's axis and zero angle. A blend's torus keeps the
    /// frame it was made in, and its seam stands where its rail's does: moved to the start, it
    /// would leave the seam of the face beyond the rim behind.
    fn seam_start(&mut self, f: FaceId, p: Point3) -> Result<Point2, LocalError> {
        let start = |d: ParamDomain| match d {
            ParamDomain::Periodic { base, .. } => base,
            _ => 0.0,
        };
        let new = self.surface_of(f)?.clone();
        let d = new.domain();
        let at = Point2::new(start(d.u), start(d.v));
        let old = self
            .body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let same = std::mem::discriminant(&old) == std::mem::discriminant(&new)
            && match (seam_frame(&old, f), seam_frame(&new, f)) {
                (Ok(a), Ok(b)) => a.x() == b.x() && a.z() == b.z(),
                _ => false,
            };
        if !same {
            return Ok(at);
        }
        let (uv, _) = self.foot(&old, p)?;
        let off = |q: Point2| (old.point(q) - p).length() > self.tol;
        Ok(Point2::new(
            if off(Point2::new(at.x, uv.y)) {
                uv.x
            } else {
                at.x
            },
            if d.v.period().is_some() && off(Point2::new(uv.x, at.y)) {
                uv.y
            } else {
                at.y
            },
        ))
    }

    /// The new iso line of seam `e` of face `f`, where [`Self::seam_start`] puts it: a
    /// cylinder's or cone's ruling, a sphere's meridian, and a torus's meridian or parallel,
    /// as the old seam ran along `v` or `u`.
    fn seam(&mut self, f: FaceId, e: EdgeId) -> Result<Curve, LocalError> {
        let s = self.surface_of(f)?.clone();
        let d = s.domain();
        if d.u.period().is_none() {
            return Err(ReplaceRefusal::SeamOpens { face: f }.into());
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let mid = curve.point(interval.mid());
        let Point2 { x: u0, y: v0 } = self.seam_start(f, mid)?;
        let circle = |origin: Point3, z: Vec3, x: Vec3, r: f64| -> Result<Curve, LocalError> {
            let frame = Frame::new(origin, z, x)
                .ok_or(LocalDefect::Curve(CurveError::NotFinite(Part::Origin)))?;
            Ok(Circle::new(frame, Length::from_mm(r), Sense::Forward)?.into())
        };
        match &s {
            Surface::Cylinder(_) => Ok(Line::through(
                s.point(Point2::new(u0, 0.0)),
                s.point(Point2::new(u0, 1.0)),
            )?
            .into()),
            Surface::Cone(c) => {
                let apex = c.pole();
                let along = match d.v {
                    ParamDomain::AtLeast { from, .. } => from + 1.0,
                    ParamDomain::AtMost { to, .. } => to - 1.0,
                    _ => apex.v + 1.0,
                };
                Ok(Line::through(apex.point, s.point(Point2::new(u0, along)))?.into())
            }
            Surface::Sphere(sp) => {
                let o = sp.frame().origin();
                let z = sp.frame().z().as_vec();
                let x = s.point(Point2::new(u0, 0.5)) - o;
                circle(o, x.cross(z), x, sp.radius().mm())
            }
            Surface::Torus(t) if t.pole().is_none() => {
                let o = t.frame().origin();
                let z = t.frame().z().as_vec();
                let (big, small) = (t.major().mm(), t.minor().mm());
                if self.runs_along_v(e, f)? {
                    // The meridian: the tube's circle about its centre at `u0`.
                    let out = s.point(Point2::new(u0, 0.0)) - o;
                    let radial = out - z * out.dot(z);
                    let c = o + radial * (big / radial.length());
                    circle(c, radial.cross(z), radial, small)
                } else {
                    // The parallel at `v0`, about the axis.
                    let at = s.point(Point2::new(u0, v0)) - o;
                    let h = at.dot(z);
                    let radial = at - z * h;
                    circle(o + z * h, z, radial, radial.length())
                }
            }
            _ => Err(ReplaceUnsupported::Seam { face: f }.into()),
        }
    }

    /// The new seam `e` of a face on a net `f`: the net's line at the start of `u`, where the
    /// net repeats (its end lines proved one curve, `NurbsSurface::with_period`). A net that
    /// does not repeat, one that repeats in `v` too (its face has a second seam), and an old
    /// seam that does not run along `v` have no rule.
    fn net_seam(&mut self, f: FaceId, e: EdgeId) -> Result<Curve, LocalError> {
        let refused = || LocalError::from(ReplaceUnsupported::Seam { face: f });
        let Surface::Nurbs(n) = self.surface_of(f)? else {
            return Err(refused());
        };
        let repeats = |axis| n.param_domain(axis).period().is_some();
        if !repeats(ParamAxis::U) || repeats(ParamAxis::V) {
            return Err(refused());
        }
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let along_v = face.uses().filter(|u| u.record().edge == e).all(|u| {
            let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                return false;
            };
            let [a, m, b] =
                [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
            let slack = 1.0e-6 * (b.y - a.y).abs();
            (a.x - m.x).abs() <= slack && (b.x - m.x).abs() <= slack
        });
        if !along_v {
            return Err(refused());
        }
        let line = n
            .iso(ParamAxis::U, n.domain().min().x)
            .map_err(|_| refused())?;
        Ok(Curve::Nurbs(Arc::new(line)))
    }

    /// Where the new seam of a face on a net ends on a given curve that bounds the same face
    /// ([`Work::given`]): the end of the seam's line, which is a corner of the net. A crossing
    /// of the line with the neighbour's surface can miss it, since the line stops there.
    /// `None` where `v` is no such corner, or the end is off a face round `v`.
    fn net_corner(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<Point3>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let (mut seam, mut given) = (None, Vec::new());
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        for e in vx.edges() {
            let around = self.around(e.id())?;
            match curves.get(&e.id()) {
                Some(NewCurve::Seam(Curve::Nurbs(c))) => {
                    seam = around.first().map(|&f| (Arc::clone(c), f));
                }
                Some(NewCurve::Given(c)) => given.push((c.clone(), around.clone())),
                _ => {}
            }
            faces.extend(around);
        }
        let Some((line, f)) = seam else {
            return Ok(None);
        };
        given.retain(|(_, around)| around.contains(&f));
        if given.is_empty() {
            return Ok(None);
        }
        let line = Curve::Nurbs(line);
        let ParamDomain::Bounded(d) = line.domain() else {
            return Ok(None);
        };
        'ends: for t in [d.min(), d.max()] {
            let p = line.point(t);
            for (c, _) in &given {
                let inv = self.feet.invert(c, p, None, self.budget, self.stop)?;
                if inv.foot().distance > self.tol {
                    continue 'ends;
                }
            }
            for &g in &faces {
                let s = self.surface_of(g)?.clone();
                if self.foot(&s, p)?.1 > self.tol {
                    continue 'ends;
                }
            }
            return Ok(Some(p));
        }
        Ok(None)
    }

    /// Whether old edge `e` runs along `v` on face `f`'s old surface (its `u` the same at its
    /// start and middle, within a millionth of the period): a meridian of a torus.
    fn runs_along_v(&mut self, e: EdgeId, f: FaceId) -> Result<bool, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let (a, m) = (curve.point(interval.min()), curve.point(interval.mid()));
        let old = self
            .body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let Some(period) = old.domain().u.period() else {
            return Ok(false);
        };
        let ((ua, _), (um, _)) = (self.foot(&old, a)?, self.foot(&old, m)?);
        let du = (ua.x - um.x).rem_euclid(period);
        Ok(du.min(period - du) <= 1.0e-6 * period)
    }

    /// The new place of `v`, and the cone faces whose apex it lands on.
    fn vertex(
        &mut self,
        v: VertexId,
        changed: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        // Candidates in order: unchanged edges, carried or given edges, seams, new sections.
        // Each with the run of an unchanged edge of a curved face that stays, whose hits on it
        // come first.
        let mut cands: Vec<(u8, Curve, Vec<FaceId>, Option<Extent1d>)> = Vec::new();
        for e in vx.edges() {
            let id = e.id();
            let fins = self.around(id)?;
            faces.extend(&fins);
            if let Some(NewCurve::Carried(c, _) | NewCurve::Given(c)) = curves.get(&id) {
                cands.push((1, c.clone(), fins, None));
                continue;
            }
            if !changed.contains(&id) {
                if let EdgeShape::Curve { curve, interval } = &e.geometry().shape {
                    // The arc of a curved face that stays: a surface crossing it cuts the face
                    // back along it (PF1430).
                    let kept_curved = fins.iter().any(|f| {
                        !self.new.contains_key(f)
                            && body
                                .face(*f)
                                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
                    });
                    let run = kept_curved.then_some(*interval);
                    // A straight edge stored as a NURBS line is its line (same parameter),
                    // which runs on past its knots to a face moved past its end (#14412's
                    // cone seam, a recorded body's).
                    let curve = curve.as_line().map_or_else(|| curve.clone(), Curve::Line);
                    cands.push((0, curve, fins, run));
                }
                continue;
            }
            match curves.get(&id) {
                Some(NewCurve::Seam(c)) => cands.push((2, c.clone(), fins, None)),
                Some(NewCurve::Pieces(ps, _)) => {
                    if let Some(c) = nearest_piece(ps, old, &mut self.feet, self.budget, self.stop)
                    {
                        let c = self.along(e, v, ps).unwrap_or(c);
                        cands.push((3, c, fins, None));
                    }
                }
                _ => {}
            }
        }
        // A smooth vertex the caller gives the image of (an offset moving every face there by
        // one distance, the pin's `smooth_vertex`): every new surface passes through it, and
        // any crossing found there is a grazing one, only as near as the square root of the
        // zone along the curve.
        if let Some(&p) = self.images.get(&v) {
            let all: Vec<FaceId> = faces.iter().copied().collect();
            return self.placed(p, &all);
        }
        // A vertex inside one section (two edges between the same two faces, such as a seam's
        // end once the seam has left it) has no third face to place it: it goes to its foot on
        // the section (#24728; the pin takes a smooth vertex's image).
        if let [(3, c, around, _), (3, d, other, _)] = cands.as_slice()
            && faces.len() == 2
            && [around, other].map(Vec::len) == [2, 2]
            && faces
                .iter()
                .all(|f| around.contains(f) && other.contains(f))
            && c == d
        {
            let inv = self.feet.invert(c, old, None, self.budget, self.stop)?;
            return Ok((c.point(inv.foot().at), Vec::new()));
        }
        // Of the sections, one through a crossing node first: the surfaces nearly touch there,
        // and any other section of one of them meets the other at next to no angle.
        cands.sort_by_key(|(rank, c, _, _)| (*rank, !self.noded.iter().any(|n| nodes::is(c, n))));
        let mut targets: Vec<FaceId> = faces.iter().copied().collect();
        targets.sort_by_key(|f| !self.new.contains_key(f));
        // Two hits as far from the old point as each other (a line cutting a circle either
        // side of its old tangent point) go to the round's side: the one nearer the vertices
        // of the curved faces around the vertex. Those may lie evenly about the point (a half
        // cylinder's four corners, #25032): then the middles of their edges tell.
        let prefer: Vec<Point3> = [false, true]
            .into_iter()
            .filter_map(|middles| self.centroid(&faces, middles))
            .collect();
        // The first crossing places the vertex; a touch (a curve tangent to the surface, as a
        // tangent meet's are) only when no candidate crosses, since its root is as wide as
        // the square root of the zone along the curve.
        let mut found: Option<Point3> = None;
        let mut touch: Option<Point3> = None;
        let mut undecided = false;
        'cands: for (_, c, fins, run) in &cands {
            for &t in &targets {
                if fins.contains(&t) {
                    continue;
                }
                let s = self.surface_of(t)?.clone();
                match self.hit_contact(c, &s, (old, run.as_ref()), &prefer, corners) {
                    Ok(Some((p, HitContact::Crossing))) => {
                        found = Some(p);
                        break 'cands;
                    }
                    Ok(Some((p, HitContact::Tangent))) => {
                        touch.get_or_insert(p);
                    }
                    Ok(None) => {}
                    Err(LocalError::Defect(LocalDefect::Surface(
                        SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. },
                    ))) => undecided = true,
                    Err(e) => return Err(e),
                }
            }
        }
        let all: Vec<FaceId> = faces.iter().copied().collect();
        let p = match found.or(touch) {
            Some(p) => p,
            None if undecided => return Err(ReplaceUnsupported::Undecided { vertex: v }.into()),
            // A vertex partway along one section, with no curve to cross it: its nearest
            // point there.
            None => match (all.as_slice(), cands.first()) {
                ([_, _], Some((3, c, _, _))) => {
                    let t = self
                        .feet
                        .invert(c, old, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    c.point(t)
                }
                _ => return Err(gap(all).into()),
            },
        };
        self.placed(p, &all)
    }

    /// Where vertex `v` is a touch of a replaced face (its loops pass `v` more than once, as
    /// below two pins whose sides touch) and every other face there passes within the
    /// vertex's accuracy of the point of that face's new surface nearest `v`: that point,
    /// the touch kept whole (the pin's `walls_meet` in `split_moved_face_pinches`, #24992).
    /// `None` otherwise, where the vertex is placed as any other. The walls touch at the
    /// vertex only within its accuracy (its recorded one, else the zone), so the exact meet
    /// of all of them, where a seam of the boolean that made the touch left them a lens apart,
    /// would part the touch into two crossings of its loops; the foot stands where the
    /// touch stood, on the face's new surface. A wall the replacement moves too is read on
    /// its new surface (the pin's #25285 review). Each surface is read whole (an analytic
    /// one, or a NURBS one past its face), as the pin extends each wall to reach the foot.
    fn kept_pinch(&mut self, v: VertexId) -> Result<Option<Point3>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        for e in vx.edges() {
            faces.extend(self.around(e.id())?);
        }
        // A pass of the face's loops through `v`: a use that starts there. A seam's end is
        // passed twice by one loop round its seam, and is no touch.
        let touch = |x: Face<'_>| {
            let at: Vec<EdgeId> = x
                .uses()
                .filter(|u| u.start().id() == v || u.end().id() == v)
                .map(|u| u.record().edge)
                .collect();
            let seam = at
                .iter()
                .enumerate()
                .any(|(i, e)| at.iter().skip(i + 1).any(|g| g == e));
            !seam && x.uses().filter(|u| u.start().id() == v).count() > 1
        };
        let Some(f) = faces
            .iter()
            .copied()
            .find(|f| self.new.contains_key(f) && body.face(*f).is_some_and(touch))
        else {
            return Ok(None);
        };
        let zone = self.res.zone().mm();
        let reach = vx
            .accuracy()
            .map_or(zone, |r| r.acc.length().mm().max(zone));
        let old = vx.point();
        let s = self.surface_of(f)?.clone();
        let (uv, _) = self.foot(&s, old)?;
        let foot = s.point(uv);
        for &g in faces.iter().filter(|&&g| g != f) {
            let wall = self.surface_of(g)?.clone();
            let (_, d) = self.foot(&wall, foot)?;
            if d > reach {
                return Ok(None);
            }
        }
        Ok(Some(foot))
    }

    /// `p` as a vertex's new place among the faces `all`, and the cone faces whose apex it
    /// lands on; refused where it is past a cone's apex or off one of the new surfaces.
    fn placed(&mut self, p: Point3, all: &[FaceId]) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let mut apex = Vec::new();
        // A cone's other nappe first: a point there is off the cone's surface, but the
        // cause is the apex.
        for &f in all {
            let s = self.surface_of(f)?.clone();
            if let Surface::Cone(c) = &s {
                let h = (p - c.frame().origin()).dot(c.frame().z().as_vec());
                let past = match s.domain().v {
                    ParamDomain::AtLeast { from, .. } => from - h,
                    ParamDomain::AtMost { to, .. } => h - to,
                    _ => f64::NEG_INFINITY,
                };
                if past > self.tol {
                    return Err(ReplaceRefusal::ConePastApex { face: f }.into());
                }
                if past > -self.tol {
                    apex.push(f);
                }
            }
        }
        for &f in all {
            let s = self.surface_of(f)?.clone();
            let (_, d) = self.foot(&s, p)?;
            if d > self.tol {
                return Err(gap(all.to_vec()).into());
            }
        }
        Ok((p, apex))
    }

    /// Of two or more sections `ps` joined through a crossing node, which pass about as near the
    /// old vertex `v`, the one that runs along the old edge `e` there.
    fn along(
        &mut self,
        e: scx_brep::Edge<'_>,
        v: VertexId,
        ps: &[IntersectionCurve],
    ) -> Option<Curve> {
        let noded: Vec<&Curve> = ps
            .iter()
            .map(|p| &p.curve)
            .filter(|c| self.noded.iter().any(|n| nodes::is(c, n)))
            .collect();
        if noded.len() < 2 {
            return None;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let t = if e.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        let (p, way) = (curve.point(t), curve.jet::<1>(t, Approach::Above).d[0]);
        noded
            .into_iter()
            .filter_map(|c| {
                let at = self
                    .feet
                    .invert(c, p, None, self.budget, self.stop)
                    .ok()?
                    .foot()
                    .at;
                let d = c.jet::<1>(at, Approach::Above).d[0];
                Some((d.dot(way).abs() / d.length(), c))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, c)| c.clone())
    }

    /// Where a tie between hits is broken toward: the mean of the old corners of the curved
    /// analytic faces among `faces` that keep their surface, else of all the curved ones (a
    /// round's side of a tangent point), else of the replaced ones.
    /// With `middles`, the mean of the middles of those faces' edges instead.
    fn centroid(&self, faces: &BTreeSet<FaceId>, middles: bool) -> Option<Point3> {
        let mean = |keep: &dyn Fn(&FaceId) -> bool| -> Option<Point3> {
            let (mut sum, mut n) = (Vec3::ZERO, 0.0_f64);
            for f in faces.iter().filter(|f| keep(f)) {
                for u in self.body.face(*f)?.uses() {
                    let at = match u.edge().shape() {
                        EdgeShape::Curve { curve, interval } if middles => {
                            curve.point(interval.mid())
                        }
                        _ => u.start().point(),
                    };
                    sum += at.to_vec();
                    n += 1.0;
                }
            }
            (n > 0.0).then(|| (sum / n).to_point())
        };
        let curved = |f: &FaceId| {
            self.body.face(*f).is_some_and(|face| {
                is_analytic(face.surface()) && !matches!(face.surface(), Surface::Plane(_))
            })
        };
        // Curved faces that keep their surface first: the moved ones run on to meet them (a
        // cylinder moved in under a tangent dome left where it is meets the dome above their
        // old edge, not below it).
        mean(&|f| curved(f) && !self.new.contains_key(f))
            .or_else(|| mean(&curved))
            .or_else(|| mean(&|f| self.new.contains_key(f)))
    }

    /// Where `c` crosses `s` nearest `old`, over the work box.
    /// The foot of `p` on `c`: a NURBS curve's by its search (kept for the plan, [`Feet`]),
    /// any other's in closed form.
    pub(crate) fn foot_on(
        &mut self,
        c: &Curve,
        p: Point3,
    ) -> Result<scx_num::invert::Inversion, LocalError> {
        self.foot_within(c, p, None)
    }

    /// [`foot_on`](Self::foot_on), the foot kept within `ivl` when given.
    pub(crate) fn foot_within(
        &mut self,
        c: &Curve,
        p: Point3,
        ivl: Option<&Extent1d>,
    ) -> Result<scx_num::invert::Inversion, LocalError> {
        Ok(self.feet.invert(c, p, ivl, self.budget, self.stop)?)
    }

    pub(crate) fn hit(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        self.hit_toward(c, s, old, None, corners)
    }

    /// [`hit`](Self::hit), with hits as near `old` as the nearest one (within the tolerance)
    /// told apart by their distance to `prefer`, when given.
    pub(crate) fn hit_toward(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        prefer: Option<Point3>,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        Ok(self
            .hit_contact(c, s, (old, None), prefer.as_slice(), corners)?
            .map(|(p, _)| p))
    }

    /// [`hit_toward`](Self::hit_toward), with how the curve meets the surface there. Hits as
    /// near the first of `prefer` as each other too are told apart by the next. With `run`,
    /// the interval of an unchanged edge of a curved face that stays, hits on the run come
    /// first: a surface that crosses the face's arc cuts the face back there (a plane turned
    /// into a round it was tangent to cuts the round's arc, not the circle past it, PF1430).
    fn hit_contact(
        &mut self,
        c: &Curve,
        s: &Surface,
        (old, run): (Point3, Option<&Extent1d>),
        prefer: &[Point3],
        corners: &[Point3; 8],
    ) -> Result<Option<(Point3, HitContact)>, LocalError> {
        let se = self.extent(s, corners)?;
        let ce = match c.domain() {
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            d => {
                let t = self
                    .feet
                    .invert(c, old, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let speed = c.jet::<1>(t, Approach::Above).d[0].length();
                let m = corners[0].distance(corners[7]) / speed.max(f64::MIN_POSITIVE);
                // A traced curve ends: its run, clipped.
                match d {
                    ParamDomain::Bounded(b) => {
                        Extent1d::new((t - m).max(b.min()), (t + m).min(b.max()))
                    }
                    _ => Extent1d::new(t - m, t + m),
                }
            }
        };
        let Some(ce) = ce else {
            return Ok(None);
        };
        self.calls += 1;
        let hits = intersect_curve(c, &ce, s, &se, self.res, self.budget, self.stop)?;
        let mut on_run = Vec::new();
        let points: Vec<(Point3, HitContact)> = hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point {
                    t, point, contact, ..
                } => {
                    on_run.push(run.is_some_and(|r| self.on_run(c, r, *t)));
                    Some((*point, *contact))
                }
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        // The hits on the run, if any; of those the nearest `old`, then of those the nearest
        // to each of `prefer` in turn.
        let mut tied = if on_run.contains(&true) {
            points
                .into_iter()
                .zip(on_run)
                .filter_map(|(p, on)| on.then_some(p))
                .collect()
        } else {
            points
        };
        let nearest = |tied: &[(Point3, HitContact)], q: Point3| {
            tied.iter()
                .min_by(|a, b| a.0.distance(q).total_cmp(&b.0.distance(q)))
                .copied()
        };
        let mut best = nearest(&tied, old);
        let mut by = old;
        for &q in prefer {
            let Some((b, _)) = best else {
                break;
            };
            let near = b.distance(by);
            tied.retain(|(p, _)| p.distance(by) <= near + self.tol);
            best = nearest(&tied, q);
            by = q;
        }
        Ok(best)
    }

    /// Whether `c`'s parameter `t` lies on `run` (a periodic curve's taken round its period),
    /// within the tolerance along the curve.
    fn on_run(&self, c: &Curve, run: &Extent1d, t: f64) -> bool {
        let speed = c.jet::<1>(t, Approach::Above).d[0].length();
        let slack = self.tol / speed.max(f64::MIN_POSITIVE);
        let on = |t: f64| t >= run.min() - slack && t <= run.max() + slack;
        match c.domain() {
            ParamDomain::Periodic { period, .. } if period > 0.0 => {
                let t = run.min() + (t - run.min()).rem_euclid(period);
                on(t) || on(t - period)
            }
            _ => on(t),
        }
    }

    /// Two traced pieces of a closed section joined end to end where the edge's ends `ends`
    /// lie one on each, across the point the trace split the loop at (a cylinder and a cone
    /// with parallel axes, a lens of the cone cut off the cylinder's rim: the section is split
    /// at its lowest point, which the edge runs through). The joint is C0 at the shared point;
    /// the joined curve's deviation is the larger of the two pieces' where they were sampled.
    /// `None` where no such pair holds both ends.
    fn across_joint(
        &mut self,
        pieces: &[IntersectionCurve],
        ends: [Point3; 2],
    ) -> Option<(Curve, Option<Accuracy>)> {
        let tol = self.tol;
        // A clamped NURBS piece whose span is its whole domain, and its two end points.
        let whole = |pc: &IntersectionCurve| -> Option<Arc<NurbsCurve<3>>> {
            let Curve::Nurbs(n) = &pc.curve else {
                return None;
            };
            let d = n.domain();
            ((d.min() - pc.span.min()).abs() <= f64::EPSILON * (1.0 + d.min().abs())
                && (d.max() - pc.span.max()).abs() <= f64::EPSILON * (1.0 + d.max().abs()))
            .then(|| Arc::clone(n))
        };
        let holds = |w: &mut Self, c: &Curve, p: Point3| -> bool {
            w.feet
                .invert(c, p, None, w.budget, w.stop)
                .is_ok_and(|i| i.foot().distance <= tol)
        };
        for (i, a) in pieces.iter().enumerate() {
            for (j, b) in pieces.iter().enumerate() {
                if i == j || !holds(self, &a.curve, ends[0]) || !holds(self, &b.curve, ends[1]) {
                    continue;
                }
                let (Some(na), Some(nb)) = (whole(a), whole(b)) else {
                    continue;
                };
                // The pair in the order that runs a's end into b's start, or b's end into a's.
                let ab = |x: &IntersectionCurve, y: &IntersectionCurve| {
                    x.curve
                        .point(x.span.max())
                        .distance(y.curve.point(y.span.min()))
                        <= tol
                };
                let one = if ab(a, b) {
                    na.joined(&nb, tol)
                } else if ab(b, a) {
                    nb.joined(&na, tol)
                } else {
                    continue;
                };
                let Ok(one) = one else { continue };
                let joint = Curve::Nurbs(Arc::new(one));
                if !(holds(self, &joint, ends[0]) && holds(self, &joint, ends[1])) {
                    continue;
                }
                let dev = self.sampled.as_ref().and_then(|s| {
                    let of = |n: &Arc<NurbsCurve<3>>| {
                        s.curves
                            .iter()
                            .find(|(c, _)| Arc::ptr_eq(c, n))
                            .map(|&(_, d)| d)
                    };
                    match (of(&na), of(&nb)) {
                        (Some(x), Some(y)) => Some(if x >= y { x } else { y }),
                        (x, y) => x.or(y),
                    }
                });
                return Some((joint, dev));
            }
        }
        None
    }

    /// The new curve and interval of edge `e`.
    pub(crate) fn edge(
        &mut self,
        e: EdgeId,
        new: Option<&NewCurve>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve {
            curve: old,
            interval: old_ivl,
        } = &geom.shape
        else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let [v0, v1] = geom.ends;
        let capped = self.sampled.as_ref().map(|s| &s.ends);
        let place = |v: VertexId| -> Result<Point3, LocalError> {
            if let Some(&p) = capped.and_then(|c| c.get(&(e, v))) {
                return Ok(p);
            }
            match vertices.get(&v) {
                Some(p) => Ok(*p),
                None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
            }
        };
        let (p0, p1) = (place(v0)?, place(v1)?);
        let faces = self.around(e)?;
        let closed = v0 == v1;
        let (mut curve, may_turn) = match new {
            // A NURBS line runs on as its line, by the same parameter (a face moved past its
            // end, as in [`Self::vertex`]).
            None => (
                old.as_line().map_or_else(|| old.clone(), Curve::Line),
                false,
            ),
            Some(NewCurve::Seam(c)) => (c.clone(), true),
            // Both ends carried: the image as it is. Otherwise its run is kept (the map's
            // shift is increasing) and its interval met at the new ends.
            Some(NewCurve::Carried(c, ivl)) => {
                let by_map = |w: &Self, v: VertexId| -> Result<bool, LocalError> {
                    Ok(vertices.contains_key(&v) && w.carries_vertex(v)?)
                };
                if by_map(self, v0)? && by_map(self, v1)? {
                    return Ok((c.clone(), *ivl));
                }
                (c.clone(), false)
            }
            Some(NewCurve::Given(c)) => (c.clone(), false),
            Some(NewCurve::Coincident) => return Err(gap(faces).into()),
            Some(NewCurve::Pieces(ps, only_points)) => {
                let through: Vec<&IntersectionCurve> = ps
                    .iter()
                    .filter(|pc| {
                        [p0, p1].iter().all(|&p| {
                            self.feet
                                .invert(&pc.curve, p, None, self.budget, self.stop)
                                .is_ok_and(|i| i.foot().distance <= self.tol)
                        })
                    })
                    .collect();
                let found = if let Some(pc) = through.first() {
                    if let (Some(sampled), Curve::Nurbs(n)) = (self.sampled.as_mut(), &pc.curve)
                        && let Some(&(_, dev)) =
                            sampled.curves.iter().find(|(c, _)| Arc::ptr_eq(c, n))
                    {
                        sampled.edges.insert(e, dev);
                    }
                    Some(pc.curve.clone())
                } else if let Some((joint, dev)) = self.across_joint(ps, [p0, p1]) {
                    if let (Some(sampled), Some(dev)) = (self.sampled.as_mut(), dev) {
                        sampled.edges.insert(e, dev);
                    }
                    Some(joint)
                } else {
                    None
                };
                let Some(curve) = found else {
                    if closed && *only_points {
                        return Err(ReplaceRefusal::ClosesBand { faces }.into());
                    }
                    return Err(gap(faces).into());
                };
                // A tangent meet's piece is its edge's curve as a crossing's is: its vertices
                // were placed by a crossing where one was found (`vertex`).
                (curve, true)
            }
        };
        let old_dir = old.jet::<1>(old_ivl.min(), Approach::Above).d[0];
        let mut t0 = self
            .feet
            .invert(&curve, p0, None, self.budget, self.stop)?
            .foot()
            .at;
        if may_turn {
            let mut dir = curve.jet::<1>(t0, Approach::Above).d[0];
            let mut cos = dir.dot(old_dir) / (dir.length() * old_dir.length());
            // A closed edge may start at another place round its curve than it did (its
            // face's seam put back at the period's start): its runs are compared where the
            // old one started.
            if closed && cos < STARTS_ALIKE {
                let t = self
                    .feet
                    .invert(
                        &curve,
                        old.point(old_ivl.min()),
                        None,
                        self.budget,
                        self.stop,
                    )?
                    .foot()
                    .at;
                dir = curve.jet::<1>(t, Approach::Above).d[0];
                cos = dir.dot(old_dir) / (dir.length() * old_dir.length());
            }
            let turn = if closed || cos.abs() > SQUARE || !cos.is_finite() {
                dir.dot(old_dir) < 0.0
            } else {
                // Square to the old run (a tangent meet's circle leaves its vertex across
                // where the old edge ran): the run that keeps the old edge's side.
                let mid = old.point(old_ivl.mid());
                let reversed = curve.reversed();
                match curve.domain().period() {
                    Some(per) => {
                        let fwd = arc_mid(
                            &curve,
                            (p0, p1),
                            per,
                            &mut self.feet,
                            self.budget,
                            self.stop,
                        )?;
                        let back = arc_mid(
                            &reversed,
                            (p0, p1),
                            per,
                            &mut self.feet,
                            self.budget,
                            self.stop,
                        )?;
                        back.distance(mid) < fwd.distance(mid)
                    }
                    None => {
                        self.feet
                            .invert(&curve, p1, None, self.budget, self.stop)?
                            .foot()
                            .at
                            < t0
                    }
                }
            };
            if turn {
                curve = curve.reversed();
                t0 = self
                    .feet
                    .invert(&curve, p0, None, self.budget, self.stop)?
                    .foot()
                    .at;
            }
        }
        let period = curve.domain().period();
        if closed && period.is_none() {
            // A traced section that closes on the vertex, both its ends there, is one turn
            // as it is: its whole interval. A section the surfaces' seams cut short is not
            // (the shell's seam step turns them clear first, research 80 `SE1b`).
            return match curve.domain() {
                ParamDomain::Bounded(whole)
                    if [whole.min(), whole.max()]
                        .iter()
                        .all(|&t| curve.point(t).distance(p0) <= self.tol) =>
                {
                    Ok((curve, whole))
                }
                _ => Err(ReplaceUnsupported::ClosedTraced { edge: e }.into()),
            };
        }
        let t1 = match period {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let mut t1 = self
                    .feet
                    .invert(&curve, p1, None, self.budget, self.stop)?
                    .foot()
                    .at;
                while t1 <= t0 {
                    t1 += per;
                }
                while t1 > t0 + per {
                    t1 -= per;
                }
                t1
            }
            None => {
                let t1 = self
                    .feet
                    .invert(&curve, p1, None, self.budget, self.stop)?
                    .foot()
                    .at;
                // A curve closed on a point with no period (a spoke run on round a continued
                // neighbour, `delete::run_on`, which set its direction; a traced section, its
                // direction decided above): an end at the closure is read at either end of the
                // domain (PF1236; scx-offset `a_half_torus_keeps_a_periodic_seam...`).
                let (start, end) = across_closure(&curve, t0, t1, self.tol);
                t0 = start;
                end
            }
        };
        // An edge whose ends meet or cross has flipped: the gap does not close.
        if !closed && p0.distance(p1) <= self.tol {
            return Err(gap(faces).into());
        }
        match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => Ok((curve, ivl)),
            _ => Err(gap(faces).into()),
        }
    }
}

/// The domain ends of `c` when they meet within `tol` and the domain is no period: a curve
/// closed on a point (a NURBS circle traced whole), where that point has two parameters.
pub(crate) fn closure(c: &Curve, tol: f64) -> Option<Extent1d> {
    match c.domain() {
        ParamDomain::Bounded(d) if c.point(d.min()).distance(c.point(d.max())) <= tol => Some(d),
        _ => None,
    }
}

/// The run of `c` from `t0` on to `t1`, read across [`closure`]: where `t1` does not come after
/// `t0` and the curve closes on a point, a start at that point is taken at the domain's low end
/// and an end there at its high end, so a foot that landed on the other end does not turn the
/// run into the rest of the curve or into none. Otherwise the parameters as given.
pub(crate) fn across_closure(c: &Curve, t0: f64, t1: f64, tol: f64) -> (f64, f64) {
    let Some(d) = closure(c, tol).filter(|_| t1 <= t0) else {
        return (t0, t1);
    };
    let shut = c.point(d.min());
    let at = |t: f64| c.point(t).distance(shut) <= tol;
    (
        if at(t0) { d.min() } else { t0 },
        if at(t1) { d.max() } else { t1 },
    )
}

/// The run of `c` between `a` and `b`, the feet of a run's two ends, that holds `m`, the foot
/// of a point inside it, read across [`closure`]: where `m` is not between them and the curve
/// closes on a point, the end at that point is taken at the domain's other end; where the
/// curve is periodic (a circle, an ellipse), the run on from the higher to the lower a period
/// on, which holds `m` (a foot that lands at the period's start, 0 for 2 pi, otherwise turns
/// the run into the rest of the turn). Otherwise the run from the lower to the higher.
pub(crate) fn run_holding(c: &Curve, a: f64, b: f64, m: f64, tol: f64) -> (f64, f64) {
    let (lo, hi) = (a.min(b), a.max(b));
    if let Some(per) = c.domain().period()
        && (m < lo || m > hi)
    {
        return if m > hi {
            (hi, lo + per)
        } else {
            (hi - per, lo)
        };
    }
    let Some(d) = closure(c, tol).filter(|_| m < lo || m > hi) else {
        return (lo, hi);
    };
    let shut = c.point(d.min());
    let at = |t: f64| c.point(t).distance(shut) <= tol;
    if m > hi && at(lo) {
        (hi, d.max())
    } else if m < lo && at(hi) {
        (d.min(), lo)
    } else {
        (lo, hi)
    }
}

/// The share of the approximation tolerance a traced section is asked for. The field path
/// places its chords' sag within half of what it is asked, and its bound on the NURBS side
/// is a few times the sag (a Bezier top's came to 2x the ask): asked the whole tolerance it
/// certified 1e-5 against a bar of 5e-6, asked a quarter it is within the bar.
const TRACE_ASK: f64 = 0.25;

/// Below this cosine the old and new normals, or an edge's old and new runs, are taken as
/// square to each other.
const SQUARE: f64 = 1.0e-3;

/// Above this cosine a closed edge's old and new runs at their starts are the same way round.
const STARTS_ALIKE: f64 = 0.9;

/// How a curve meets a surface at a hit.
type HitContact = scx_surface::Contact;

const fn is_procedural(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(_))
}

/// The middle of the run of periodic `c` from `p0` on to `p1`, within one period.
fn arc_mid(
    c: &Curve,
    (p0, p1): (Point3, Point3),
    per: f64,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, LocalError> {
    let t0 = feet.invert(c, p0, None, budget, stop)?.foot().at;
    let mut t1 = feet.invert(c, p1, None, budget, stop)?.foot().at;
    while t1 <= t0 {
        t1 += per;
    }
    while t1 > t0 + per {
        t1 -= per;
    }
    Ok(c.point(0.5 * (t0 + t1)))
}

/// The pole of net `new` on the side that is the pole at `p` (within `tol`) of net `old`:
/// `None` where either side is no point, or where two sides of `old` are at `p`.
fn net_pole(old: &Surface, new: &Surface, p: Point3, tol: f64) -> Option<Point3> {
    let at = |s: &Surface, side: Boundary| {
        let Surface::Nurbs(n) = s else { return None };
        let d = n.domain();
        s.collapsed_side(side).then(|| {
            s.point(match side {
                Boundary::UMin | Boundary::VMin => d.min(),
                Boundary::UMax => Point2::new(d.x_max(), d.y_min()),
                Boundary::VMax => Point2::new(d.x_min(), d.y_max()),
            })
        })
    };
    let mut sides = Boundary::ALL
        .into_iter()
        .filter(|&side| at(old, side).is_some_and(|q| q.distance(p) <= tol));
    let side = sides.next()?;
    sides.next().is_none().then(|| at(new, side))?
}

pub(crate) fn absent(entity: scx_brep::Entity) -> LocalError {
    LocalDefect::Absent(Absent { entity }).into()
}

fn gap(faces: Vec<FaceId>) -> ReplaceRefusal {
    ReplaceRefusal::GapDoesNotClose { faces }
}

/// The piece whose curve passes nearest `p`.
fn nearest_piece(
    ps: &[IntersectionCurve],
    p: Point3,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Curve> {
    ps.iter()
        .filter_map(|pc| {
            let d = feet
                .invert(&pc.curve, p, None, budget, stop)
                .ok()?
                .foot()
                .distance;
            Some((d, &pc.curve))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, c)| c.clone())
}

/// A direction's working range over feet from `lo` to `hi`, grown by `m`.
fn range(d: ParamDomain, lo: f64, hi: f64, m: f64) -> Option<Extent1d> {
    match d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(from, (hi + m).max(from + m)),
        ParamDomain::AtMost { to, .. } => Extent1d::new((lo - m).min(to - m), to),
        ParamDomain::Unbounded => Extent1d::new(lo - m, hi + m),
    }
}

/// Whether edge `e` of `body` is collapsed to a point (a pole).
fn is_collapsed(body: &Brep, e: EdgeId) -> Result<bool, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    Ok(matches!(edge.geometry().shape, EdgeShape::Collapsed))
}
