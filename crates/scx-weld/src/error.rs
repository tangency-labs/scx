// Written for solidcorex. Apache-2.0.
//! Why a bead was not made (research 62 §10's kinds).

use core::fmt;

use scx_bodyq::{BodyqError, BodyqUnsupported};
use scx_brep::{EdgeId, FaceId};
use scx_make::MakeError;
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_planar::PlanarError;

/// Why no bead was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadError {
    /// The input is wrong, or the bead it asks for does not fit.
    Refused(BeadRefusal),
    /// The input is valid but this build does not make it.
    Unsupported(BeadUnsupported),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
    /// The constructor's own fault.
    Defect(BeadDefect),
}

/// What is wrong with the input, or why the bead does not fit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BeadRefusal {
    /// The body is under another resolution than the context's document.
    OtherDocument,
    /// The edge is not in the body.
    NoEdge {
        /// The edge asked.
        edge: EdgeId,
    },
    /// The edge does not bound exactly two distinct faces, each with material on one side
    /// only (a solid's) or on neither (a sheet's).
    NotTwoFaces {
        /// The edge.
        edge: EdgeId,
    },
    /// The face `along` names is not one of the edge's two faces.
    AlongNotOnEdge {
        /// The face named.
        face: FaceId,
    },
    /// Another face of the edge stands in the corner between the bead's two faces (the
    /// pin's `bead_pair`).
    FaceInCorner {
        /// The edge.
        edge: EdgeId,
        /// The face in the corner.
        face: FaceId,
    },
    /// The edge is an outside or a tangent edge: a bead fills an inside corner only.
    NotInsideCorner {
        /// The edge.
        edge: EdgeId,
    },
    /// A size is not finite, or an angle is outside the open range the corner allows (the
    /// leg angle `a` needs `0 < a < π - wedge`).
    Size {
        /// The value asked, mm or radians.
        value: f64,
    },
    /// A leg, or the chord between the toes, is not above the resolution: the toe lies on
    /// the edge, or on the other toe, within it.
    BelowResolution {
        /// The length, mm.
        length: Length,
        /// The resolution's zone.
        floor: Length,
    },
    /// A crown's sagitta is not finite and above the resolution: a smaller one is the flat
    /// crown, asked as [`crate::Crown::Flat`].
    Crown {
        /// The sagitta asked.
        sagitta: Length,
    },
    /// The toe on `face` lies past the face's trim: `room` is the leg at which it reaches
    /// the trim, in closed form, the largest that fits.
    LegPastFace {
        /// The face.
        face: FaceId,
        /// The leg asked on it.
        leg: Length,
        /// The leg at which the toe reaches the face's trim.
        room: Length,
    },
    /// The crown's sagitta reaches past a face: `fit` is the largest that does not, the
    /// float below the open bound (along a curved joint, the least bound read at its check
    /// stations).
    BeadCutsFace {
        /// The sagitta asked.
        asked: Length,
        /// The largest sagitta below the bound.
        fit: Length,
    },
    /// A half of a crown of two halves ([`crate::Crown::Halves`]) reaches past its bound
    /// (the section's docs): `fit` is the largest magnitude below it (the pin's fit on
    /// `SagittaFirstHalf` / `SagittaSecondHalf`).
    HalfCutsFace {
        /// The half, 1 from the first toe, 2 from the second.
        half: u8,
        /// The sagitta's magnitude asked.
        asked: Length,
        /// The largest magnitude below the bound.
        fit: Length,
    },
    /// Along a curved joint, `face`'s surface has no point at the leg `leg` from the joint in
    /// the plane square to it, on the face's side: the surface ends or turns back within the
    /// leg there.
    NoToe {
        /// The face.
        face: FaceId,
        /// The leg asked on it.
        leg: Length,
        /// The joint's point where the toe is missing.
        at: Point3,
        /// A leg on that side at which its feet are found and proved over the whole bead
        /// (the pin's `leg_fit`), and a flat bead's face is proved clear; `None` where none was
        /// found, or the legs were a shaped end's.
        fit: Option<Length>,
    },
    /// The flat face between the toes enters `cuts`, a round face the bead welds, near its
    /// toe `at`: beside a rod, the other leg is too short for this one.
    ChordCutsFace {
        /// The face entered.
        cuts: FaceId,
        /// The toe on it, or by it, where that was found.
        at: Point3,
        /// The face whose leg is to be shorter.
        face: FaceId,
        /// The leg asked on it.
        leg: Length,
        /// A leg on it, no longer than asked, at which the feet and the flat face are proved
        /// clear with the other leg kept: one found to serve, not the longest there is. `None`
        /// where none was found, which does not show that there is none.
        fit: Option<Length>,
    },
    /// Along a curved joint, the toe on `face` lies past the face's trim at `at`.
    ToeOffFace {
        /// The face.
        face: FaceId,
        /// The leg asked on it.
        leg: Length,
        /// The toe off the face.
        at: Point3,
        /// The largest leg on that side whose toes stay on the face at the check stations,
        /// less the face's accuracy; 0 where none above the resolution's zone does.
        room: Length,
    },
    /// Along a curved joint, the toe on `face` runs back against the stations at `at`: the
    /// leg reaches past the joint's radius of curvature towards it, so the crown through the
    /// toes would fold over itself (a section's points move on with the stations only where
    /// `|R′|² − (P − R) · R″` is above 0, row PF1580). Proved over a piece of the joint at
    /// the leg asked.
    ToeFolds {
        /// The face.
        face: FaceId,
        /// The leg asked on it.
        leg: Length,
        /// The toe at the start of the piece it is proved to run back over.
        at: Point3,
    },
    /// A joint between faces names a face that is not in its part.
    NoFace {
        /// The face asked.
        face: FaceId,
    },
    /// A joint between faces names the same face of the same part twice.
    SameFace {
        /// The face.
        face: FaceId,
    },
    /// A joint's face has material on both sides: it has no outer side for a bead to lie on
    /// (a sheet's face, a void on both sides, takes its front).
    NoOuterSide {
        /// The face.
        face: FaceId,
    },
    /// A joint between faces does not lie on `face` (off its surface, or past its trim on
    /// both sides), or the face does not leave it on one side all along.
    JointOffFace {
        /// The face.
        face: FaceId,
    },
    /// The two faces of a joint between faces meet in an outside or a tangent stretch: a
    /// bead fills an inside corner only.
    FacesNotInsideCorner {
        /// The faces, the first leg's first.
        faces: [FaceId; 2],
    },
    /// A joint between faces has an interval that is not finite and inside its curve's
    /// domain, or its curve has no tangent along it.
    JointCurve,
    /// A span from `from` to `to` that is not inside the edge, `0 <= from < to <= 1`
    /// ([`crate::BeadSpan::new`]).
    Span {
        /// Where it starts, a fraction of the edge's length.
        from: f64,
        /// Where it stops.
        to: f64,
    },
    /// No span is given ([`crate::BeadRun::new`]).
    NoSpan,
    /// Span `at` starts before the one before it stops: spans run in order along the edge
    /// and do not overlap ([`crate::BeadRun::new`]).
    SpansOverlap {
        /// The span, by index as given.
        at: usize,
    },
    /// Over a shaped end's zone, the arc of a shrunk section reaches past a face at its
    /// station's root `at` (the section's bound there, read at the zone's stations); no
    /// sagitta is named, the bound changing with the section.
    EndCutsFace {
        /// The joint's point at the station.
        at: Point3,
    },
    /// A span of the edge is shorter than its shaped ends need: a taper takes the bead's
    /// height along the edge, a round its reach, each read at that end's whole section.
    SpanShort {
        /// The span's length along the edge.
        length: Length,
        /// What its two ends take together.
        needs: Length,
    },
}

/// What this build does not make.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BeadUnsupported {
    /// Legs given by an angle or a chord along a curved joint: they name a leg only where
    /// the wedge is one all along the joint, so a curved joint takes
    /// [`crate::Legs::Distances`].
    CurvedJoint {
        /// The edge.
        edge: EdgeId,
    },
    /// Legs given by an angle or a chord along a joint between faces: a joint between faces
    /// takes [`crate::Legs::Distances`], as a curved joint does.
    FacesLegs,
    /// A mitred bead (carried past a corner's vertex, [`crate::OutsideCorner::Mitre`]) that
    /// is built by its toes, not by the planar section: legs leaving a toe obtuse, or a joint
    /// between faces (`edge` none). The toes' build is not carried past its joint yet.
    CarriedAlongToes {
        /// The edge, for an edge joint.
        edge: Option<EdgeId>,
    },
    /// The legs leave a toe angle at or past a right angle (the section's offsets are not
    /// both positive), kept from the pin's refusal (see the crate docs).
    ObtuseToe {
        /// The toe angles at the first and the second toe, radians.
        toe_angles: [f64; 2],
    },
    /// A trim edge of one of the joint's faces is a curve whose room is not in closed form
    /// here (a parabola, a hyperbola or a NURBS curve).
    TrimKind {
        /// The face.
        face: FaceId,
        /// The trim edge.
        edge: EdgeId,
    },
    /// Along a curved joint, an arc crown on `face`, whose surface's section is not proved to
    /// stay clear of the arc by the bound at its toe: a surface other than a plane, or the
    /// outside of a cylinder, a cone or a sphere, or a plane the other toe does not rise off.
    ArcOnSupport {
        /// The face.
        face: FaceId,
    },
    /// Along a curved joint of one part, a convex arc where `face`, another face of the part,
    /// stands over the bead beyond a toe at `at` (an undercut lip, a dovetail, a hem): what
    /// the supports' own surfaces do not answer (the pin's `FaceBeyondToe`).
    FaceBeyondToe {
        /// The face met.
        face: FaceId,
        /// Where a toe's normal meets it.
        at: Point3,
    },
    /// Along a curved joint of one part, whether a face stands over a convex arc beyond a
    /// toe is not read: the ray along a toe's normal met a face the query does not answer.
    FaceBeyondToeUnread {
        /// The query's cause.
        cause: BodyqUnsupported,
    },
    /// Along a curved joint, the toe on `face` was not found: Newton on its two equations
    /// ended at `residual` (mm) after a last step of `step`, above `tolerance`.
    FootNotConverged {
        /// The face.
        face: FaceId,
        /// The last residual, mm.
        residual: f64,
        /// The last step in the surface's parameters.
        step: f64,
        /// The tolerance asked, mm.
        tolerance: f64,
    },
    /// Along a curved joint, the section net (or a rung, its toes along a curved face) still
    /// misses its stations' sections (or the surface) by `reached` (mm, above `asked`) after
    /// its last doubling of the stations.
    NetPastCap {
        /// The fit asked, mm.
        asked: f64,
        /// The worst miss sampled at the last round, mm.
        reached: f64,
        /// The stations (or the rung's toes) of the last round.
        stations: usize,
    },
    /// A crown of two halves ([`crate::Crown::Halves`]) built by the toes (a curved joint, a
    /// joint between faces, spans, shaped ends or a corner): only the planar section takes
    /// halves yet. The pin builds them along its foot blend (`split_halves`).
    HalvesAlongToes,
    /// Along a curved joint, a toe's proof over a piece of the joint, the corner's rise
    /// over it, or whether its toes go on with the stations there
    /// ([`BeadRefusal::ToeFolds`]), is not decided after its halvings.
    NotCertified {
        /// The halvings taken.
        halvings: usize,
        /// The stations the proof started from, with the halved pieces' middles.
        stations: usize,
    },
    /// Whether the flat face between the toes stays clear of `face`, a round face the bead
    /// welds, is not decided near its toe `at`: it touches the face there, or passes too near
    /// it for the proof.
    ChordNotProved {
        /// The face.
        face: FaceId,
        /// The toe where the proof stopped.
        at: Point3,
    },
    /// Along a joint between faces, whether the strip from the root to the toe on `face`
    /// lies on the face over the whole joint is not proved within the proof's pairs (or a
    /// piece halved down to rounding), and no smaller leg on that side is proved to hold
    /// (the pin's `WeldGap::StripNotProved`, #15130): at the point of the face's boundary
    /// where the proof stopped.
    StripNotProved {
        /// The face.
        face: FaceId,
        /// The point of its boundary where the proof stopped.
        at: Point3,
    },
}

/// The constructor's own fault.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadDefect {
    /// The section's region refused the checked corners.
    Section(PlanarError),
    /// The extrusion refused the checked section.
    Build(MakeError),
    /// No frame along the checked edge.
    Frame,
    /// Along a curved joint, a station's root did not place on a support, or a support's
    /// normal is not defined there.
    Station,
    /// Along a curved joint, the interpolation of the section net, a side or a rung refused
    /// its checked stations.
    Net,
    /// Along a curved joint, a station's toe solved from a proved piece is not the one the
    /// proof holds.
    FootOffProof,
}

/// A joint of a [`crate::beads`] call that has no bead, and why.
#[derive(Debug, Clone, PartialEq)]
pub struct JointFailure {
    /// The joint's index in the call.
    pub joint: usize,
    /// Why [`crate::bead`] made none.
    pub error: BeadError,
}

impl BeadRefusal {
    /// The largest leg that builds on the face the refusal names ([`Self::LegPastFace`] and
    /// [`Self::ToeOffFace`]'s room, [`Self::NoToe`]'s and
    /// [`Self::ChordCutsFace`]'s fit, legs found to serve), or `None` for another cause or when
    /// that size is not above `floor` (the resolution's zone): no leg builds on a face
    /// with no room, and a retry at a leg of 0 or NaN would be a different refusal.
    #[must_use]
    pub fn largest_leg(&self, floor: Length) -> Option<Length> {
        let size = match *self {
            Self::LegPastFace { room, .. } | Self::ToeOffFace { room, .. } => room,
            Self::NoToe { fit: Some(fit), .. } | Self::ChordCutsFace { fit: Some(fit), .. } => fit,
            _ => return None,
        };
        (size.mm().is_finite() && size.mm() > floor.mm()).then_some(size)
    }

    /// The largest crown sagitta that builds ([`Self::BeadCutsFace`]), or `None` for another
    /// cause or when it is not above `floor`: no crown fits, only the flat one.
    #[must_use]
    pub fn largest_sagitta(&self, floor: Length) -> Option<Length> {
        match *self {
            Self::BeadCutsFace { fit, .. } if fit.mm().is_finite() && fit.mm() > floor.mm() => {
                Some(fit)
            }
            _ => None,
        }
    }
}

impl BeadError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(r) => match r {
                BeadRefusal::OtherDocument => "other_document",
                BeadRefusal::NoEdge { .. } => "no_edge",
                BeadRefusal::NotTwoFaces { .. } => "not_two_faces",
                BeadRefusal::AlongNotOnEdge { .. } => "along_not_on_edge",
                BeadRefusal::FaceInCorner { .. } => "face_in_corner",
                BeadRefusal::NotInsideCorner { .. } => "not_inside_corner",
                BeadRefusal::Size { .. } => "size",
                BeadRefusal::BelowResolution { .. } => "below_resolution",
                BeadRefusal::Crown { .. } => "crown",
                BeadRefusal::LegPastFace { .. } => "leg_past_face",
                BeadRefusal::BeadCutsFace { .. } => "bead_cuts_face",
                BeadRefusal::HalfCutsFace { .. } => "half_cuts_face",
                BeadRefusal::NoToe { .. } => "no_toe",
                BeadRefusal::ToeOffFace { .. } => "toe_off_face",
                BeadRefusal::ChordCutsFace { .. } => "chord_cuts_face",
                BeadRefusal::ToeFolds { .. } => "toe_folds",
                BeadRefusal::NoFace { .. } => "no_face",
                BeadRefusal::SameFace { .. } => "same_face",
                BeadRefusal::NoOuterSide { .. } => "no_outer_side",
                BeadRefusal::JointOffFace { .. } => "joint_off_face",
                BeadRefusal::FacesNotInsideCorner { .. } => "faces_not_inside_corner",
                BeadRefusal::JointCurve => "joint_curve",
                BeadRefusal::Span { .. } => "span",
                BeadRefusal::NoSpan => "no_span",
                BeadRefusal::SpansOverlap { .. } => "spans_overlap",
                BeadRefusal::SpanShort { .. } => "span_short",
                BeadRefusal::EndCutsFace { .. } => "end_cuts_face",
            },
            Self::Unsupported(u) => match u {
                BeadUnsupported::CurvedJoint { .. } => "curved_joint",
                BeadUnsupported::FacesLegs => "faces_legs",
                BeadUnsupported::CarriedAlongToes { .. } => "carried_along_toes",
                BeadUnsupported::ObtuseToe { .. } => "obtuse_toe",
                BeadUnsupported::TrimKind { .. } => "trim_kind",
                BeadUnsupported::ArcOnSupport { .. } => "arc_on_support",
                BeadUnsupported::FaceBeyondToe { .. } => "face_beyond_toe",
                BeadUnsupported::FaceBeyondToeUnread { .. } => "face_beyond_toe_unread",
                BeadUnsupported::FootNotConverged { .. } => "foot_not_converged",
                BeadUnsupported::NetPastCap { .. } => "net_past_cap",
                BeadUnsupported::HalvesAlongToes => "halves_along_toes",
                BeadUnsupported::NotCertified { .. } => "not_certified",
                BeadUnsupported::ChordNotProved { .. } => "chord_not_proved",
                BeadUnsupported::StripNotProved { .. } => "strip_not_proved",
            },
            Self::Exhausted(_) => "exhausted",
            Self::Stopped => "stopped",
            Self::Defect(d) => match d {
                BeadDefect::Section(_) => "section",
                BeadDefect::Build(_) => "build",
                BeadDefect::Frame => "frame",
                BeadDefect::Station => "station",
                BeadDefect::Net => "net",
                BeadDefect::FootOffProof => "foot_off_proof",
            },
        }
    }
}

impl fmt::Display for BeadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => match *r {
                BeadRefusal::OtherDocument => {
                    write!(f, "the body is under another resolution than the document")
                }
                BeadRefusal::NoEdge { .. } => write!(f, "the edge is not in the body"),
                BeadRefusal::NotTwoFaces { .. } => {
                    write!(f, "the edge does not bound two faces of a solid")
                }
                BeadRefusal::AlongNotOnEdge { .. } => {
                    write!(f, "the along face is not one of the joint's two faces")
                }
                BeadRefusal::FaceInCorner { .. } => write!(
                    f,
                    "another face of the edge stands in the corner between the bead's two faces"
                ),
                BeadRefusal::NotInsideCorner { .. } => write!(
                    f,
                    "the edge is an outside or a tangent edge; a bead fills an inside corner"
                ),
                BeadRefusal::Size { value } => {
                    write!(f, "the size {value} is not finite or out of range")
                }
                BeadRefusal::BelowResolution { length, floor } => write!(
                    f,
                    "the length {} mm is not above the resolution {} mm",
                    length.mm(),
                    floor.mm()
                ),
                BeadRefusal::Crown { sagitta } => write!(
                    f,
                    "the sagitta {} mm is not finite and above the resolution",
                    sagitta.mm()
                ),
                BeadRefusal::LegPastFace { leg, room, .. } => write!(
                    f,
                    "the leg {} mm passes the trim of the face; {} mm fits",
                    leg.mm(),
                    room.mm()
                ),
                BeadRefusal::BeadCutsFace { asked, fit } => write!(
                    f,
                    "the sagitta {} mm cuts a face; {} mm fits",
                    asked.mm(),
                    fit.mm()
                ),
                BeadRefusal::HalfCutsFace { half, asked, fit } => write!(
                    f,
                    "half {half}'s sagitta {} mm cuts a face; {} mm fits",
                    asked.mm(),
                    fit.mm()
                ),
                BeadRefusal::ChordCutsFace { leg, at, fit, .. } => {
                    write!(
                        f,
                        "the flat face between the toes cuts into a round face near ({}, {}, \
                         {}): ",
                        at.x, at.y, at.z
                    )?;
                    match fit {
                        Some(fit) => write!(
                            f,
                            "the leg {} mm is too long for the other; {} mm fits",
                            leg.mm(),
                            fit.mm()
                        ),
                        None => write!(f, "no leg shorter than {} mm was found to fit", leg.mm()),
                    }
                }
                BeadRefusal::NoToe { leg, at, fit, .. } => {
                    write!(
                        f,
                        "the face has no toe at the leg {} mm from the joint at ({}, {}, {})",
                        leg.mm(),
                        at.x,
                        at.y,
                        at.z
                    )?;
                    match fit {
                        Some(fit) => write!(f, "; {} mm fits", fit.mm()),
                        None => Ok(()),
                    }
                }
                BeadRefusal::ToeOffFace { leg, at, room, .. } => write!(
                    f,
                    "the toe at the leg {} mm lies past the trim of the face at ({}, {}, {}); {} mm fits",
                    leg.mm(),
                    at.x,
                    at.y,
                    at.z,
                    room.mm()
                ),
                BeadRefusal::ToeFolds { leg, at, .. } => write!(
                    f,
                    "the toe at the leg {} mm runs back against the joint at ({}, {}, {}): the leg is past the joint's radius of curvature there",
                    leg.mm(),
                    at.x,
                    at.y,
                    at.z
                ),
                BeadRefusal::NoFace { .. } => write!(f, "the face is not in its part"),
                BeadRefusal::SameFace { .. } => {
                    write!(f, "a face is named twice; a joint lies between two faces")
                }
                BeadRefusal::NoOuterSide { .. } => {
                    write!(
                        f,
                        "the face has no outer side (material on both or neither)"
                    )
                }
                BeadRefusal::JointOffFace { .. } => {
                    write!(f, "the joint does not run along the face on one side of it")
                }
                BeadRefusal::FacesNotInsideCorner { .. } => write!(
                    f,
                    "the two faces meet in an outside or a tangent stretch; a bead fills an inside corner"
                ),
                BeadRefusal::JointCurve => write!(
                    f,
                    "the joint's interval is not inside its curve, or the curve has no tangent"
                ),
                BeadRefusal::Span { from, to } => write!(
                    f,
                    "the span {from} to {to} is not inside the edge (0 <= from < to <= 1)"
                ),
                BeadRefusal::NoSpan => write!(f, "a bead runs along at least one span"),
                BeadRefusal::SpansOverlap { at } => write!(
                    f,
                    "span {at} starts before the one before it ends; spans run in order"
                ),
                BeadRefusal::EndCutsFace { at } => write!(
                    f,
                    "a shaped end's arc cuts a face at ({}, {}, {})",
                    at.x, at.y, at.z
                ),
                BeadRefusal::SpanShort { length, needs } => write!(
                    f,
                    "a span {} mm long is shorter than its shaped ends need ({} mm)",
                    length.mm(),
                    needs.mm()
                ),
            },
            Self::Unsupported(u) => match *u {
                BeadUnsupported::CurvedJoint { .. } => write!(
                    f,
                    "the edge is curved or between curved faces; its legs are taken as distances only"
                ),
                BeadUnsupported::ObtuseToe { toe_angles } => write!(
                    f,
                    "a toe angle ({} or {} rad) is not acute",
                    toe_angles[0], toe_angles[1]
                ),
                BeadUnsupported::FacesLegs => {
                    write!(f, "a joint between faces takes its legs as distances only")
                }
                BeadUnsupported::CarriedAlongToes { .. } => write!(
                    f,
                    "a mitred bead built by its toes is not carried past its joint yet"
                ),
                BeadUnsupported::TrimKind { .. } => {
                    write!(f, "a trim edge of the face is of a kind not read yet")
                }
                BeadUnsupported::ArcOnSupport { .. } => write!(
                    f,
                    "an arc crown on the face is not proved clear of its surface"
                ),
                BeadUnsupported::FaceBeyondToe { at, .. } => write!(
                    f,
                    "another face of the part stands over the convex bead beyond a toe at ({}, {}, {})",
                    at.x, at.y, at.z
                ),
                BeadUnsupported::FaceBeyondToeUnread { cause } => write!(
                    f,
                    "whether a face stands over the convex bead beyond a toe is not read: {}",
                    BodyqError::Unsupported(cause)
                ),
                BeadUnsupported::FootNotConverged {
                    residual,
                    step,
                    tolerance,
                    ..
                } => write!(
                    f,
                    "the toe on the face did not converge: residual {residual} mm, step {step}, tolerance {tolerance} mm"
                ),
                BeadUnsupported::NetPastCap {
                    asked,
                    reached,
                    stations,
                } => write!(
                    f,
                    "the section net misses by {reached} mm (asked {asked} mm) at {stations} stations"
                ),
                BeadUnsupported::HalvesAlongToes => write!(
                    f,
                    "a face of two halves is built on a straight joint between planes only, along its whole length"
                ),
                BeadUnsupported::ChordNotProved { at, .. } => write!(
                    f,
                    "whether the flat face between the toes is clear of a round face near \
                     ({}, {}, {}) is not proved",
                    at.x, at.y, at.z
                ),
                BeadUnsupported::NotCertified { halvings, stations } => write!(
                    f,
                    "a toe or the corner's rise is not proved after {halvings} halvings from {stations} stations"
                ),
                BeadUnsupported::StripNotProved { at, .. } => write!(
                    f,
                    "the strip from the root to a toe is not proved on its face, stopped at ({}, {}, {})",
                    at.x, at.y, at.z
                ),
            },
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Defect(d) => match d {
                BeadDefect::Section(e) => write!(f, "the section: {e}"),
                BeadDefect::Build(e) => write!(f, "the extrusion: {e}"),
                BeadDefect::Frame => write!(f, "no frame along the edge"),
                BeadDefect::Station => write!(f, "a station's root has no place on a support"),
                BeadDefect::Net => write!(f, "the section net's interpolation refused"),
                BeadDefect::FootOffProof => {
                    write!(f, "a station's toe is not the one its proof holds")
                }
            },
        }
    }
}

impl core::error::Error for BeadError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Exhausted(e) => Some(e),
            Self::Defect(BeadDefect::Section(e)) => Some(e),
            Self::Defect(BeadDefect::Build(e)) => Some(e),
            _ => None,
        }
    }
}

impl From<Exhausted> for BeadError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<scx_num::budget::Stopped> for BeadError {
    fn from(_: scx_num::budget::Stopped) -> Self {
        Self::Stopped
    }
}

impl scx_brep::Located for BeadDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Build(c0) => c0.loci(),
            Self::Section(..) | Self::Frame | Self::Station | Self::Net | Self::FootOffProof => {
                Vec::new()
            }
        }
    }
}

impl scx_brep::Located for BeadError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Exhausted(..) | Self::Stopped => Vec::new(),
        }
    }
}

impl scx_brep::Located for BeadRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoEdge { edge } | Self::NotTwoFaces { edge } | Self::NotInsideCorner { edge } => {
                edge.loci()
            }
            Self::AlongNotOnEdge { face }
            | Self::LegPastFace { face, .. }
            | Self::NoFace { face }
            | Self::SameFace { face }
            | Self::NoOuterSide { face }
            | Self::JointOffFace { face } => face.loci(),
            Self::FaceInCorner { edge, face } => [edge.loci(), face.loci()].concat(),
            Self::NoToe { face, at, .. }
            | Self::ToeOffFace { face, at, .. }
            | Self::ToeFolds { face, at, .. } => [face.loci(), at.loci()].concat(),
            Self::ChordCutsFace { cuts, at, face, .. } => {
                [cuts.loci(), at.loci(), face.loci()].concat()
            }
            Self::FacesNotInsideCorner { faces } => faces.loci(),
            Self::EndCutsFace { at } => at.loci(),
            Self::OtherDocument
            | Self::Size { .. }
            | Self::BelowResolution { .. }
            | Self::Crown { .. }
            | Self::BeadCutsFace { .. }
            | Self::HalfCutsFace { .. }
            | Self::JointCurve
            | Self::Span { .. }
            | Self::NoSpan
            | Self::SpansOverlap { .. }
            | Self::SpanShort { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for BeadUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::CurvedJoint { edge } => edge.loci(),
            Self::CarriedAlongToes { edge } => edge.loci(),
            Self::TrimKind { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::ArcOnSupport { face } | Self::FootNotConverged { face, .. } => face.loci(),
            Self::FaceBeyondToe { face, at }
            | Self::StripNotProved { face, at }
            | Self::ChordNotProved { face, at } => [face.loci(), at.loci()].concat(),
            Self::FaceBeyondToeUnread { cause } => cause.loci(),
            Self::FacesLegs
            | Self::ObtuseToe { .. }
            | Self::NetPastCap { .. }
            | Self::HalvesAlongToes
            | Self::NotCertified { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for JointFailure {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.error.loci()
    }
}
