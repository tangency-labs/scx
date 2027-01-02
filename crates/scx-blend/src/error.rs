// Written for solidcorex. Apache-2.0.
//! Why a chain is not traced: one typed cause per refusal (research 62 §10).

use core::fmt;

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_surface::ProceduralError;
use scx_surface::blend::{BlendError, RailError, StationError};

use crate::bend_corner::BendLimit;
use crate::size::SizeError;

/// Why [`crate::Chain::new`], [`crate::sides`] or [`crate::trace`] gives no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TraceError {
    /// The chain names no edge.
    EmptyChain,
    /// An edge id is not in the body.
    NoEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge appears twice in the chain.
    Repeated {
        /// The edge.
        edge: EdgeId,
    },
    /// Two consecutive edges of the chain share no vertex.
    Gap {
        /// The edge after the gap.
        edge: EdgeId,
    },
    /// The link runs over two edges a seam parted, and the step that read it knows links of
    /// one edge only (row `PF7118`).
    SeveralEdges {
        /// The first of them.
        edge: EdgeId,
    },
    /// Two consecutive edges turn at their shared vertex: a chain is tangent-continuous.
    NotSmooth {
        /// The vertex.
        vertex: VertexId,
    },
    /// The edge has no curve (it is collapsed to a point).
    Collapsed {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge does not have exactly two fins on two faces (a laminar edge, a seam, or a
    /// non-manifold edge).
    NotTwoFaces {
        /// The edge.
        edge: EdgeId,
    },
    /// The faces meet tangent and continue each other across the edge: there is no wedge
    /// for a ball.
    Smooth {
        /// The edge.
        edge: EdgeId,
    },
    /// The faces fold back onto each other (a cusp) and agree to second order there: the
    /// side of each the ball lies on does not show.
    Osculating {
        /// The edge.
        edge: EdgeId,
    },
    /// A round fades to nothing at `at`, the middle of the edge: the edge's faces touch there
    /// (they continue each other or osculate, [`TraceError::Smooth`] or
    /// [`TraceError::Osculating`]) and meet at an angle, on one side, at the edge's eighths, so
    /// the round narrows to a point at `at` and its ball's system is singular there. The fading
    /// round (a zero-width section, the round split there) is not built (the pin's
    /// `TraceFailure::RoundFades`, `sector_fades`, #22694). Returned by [`crate::plan`] for a
    /// constant round ([`crate::Size::Radius`]) in place of the middle's cause.
    RoundFades {
        /// The edge.
        edge: EdgeId,
        /// The point of the edge, at its middle, where the faces touch.
        at: Point3,
    },
    /// The faces fold back onto each other (a cusp, or a wedge too narrow for its feet to
    /// be placed): the side of each is decided, but no first station can be seeded in it.
    KnifeEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's surface has no normal (or no foot) where the edge or a seed lies on it.
    NoFoot {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// The first station's foot lies outside its face: the face is narrower than the
    /// ball's reach at the edge's middle.
    StartsOutside {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// A face curves tighter than the centre's offset off it at the first station: the
    /// offset surface the centre rides on folds there (`1 - r k < 0`, `k` the face's largest
    /// principal curvature toward the centre, as the pin's `BallIsRegular` reads it), so no
    /// blend of the asked size fits the face. `fits` is the largest offset that does.
    TooTight {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
        /// The centre's offset off the face, millimetres.
        offset: f64,
        /// The largest offset the face takes there, millimetres: the radius that works
        /// (`1 / k`, or the face's radius), less the fit margin where the ball's zone is open
        /// at it (the pin's `refuse_irregular_balls`, rows `PF5595`, `PF5624`); 0 where none
        /// is named: the blend was built at it and refused (`insert::blend_with`, the pin's
        /// #27797, row `PF3315`).
        fits: f64,
        /// The open geometric bound on the ball's radius, millimetres, where the scan judged a
        /// constant ball (the pin's `fit_open_limit`, kept by `refuse_irregular_balls` apart
        /// from the fit, SolidCraft #27832): the radius that works, else the face's least
        /// radius of curvature toward the ball. No radius at or past it fits; one below it may
        /// still fail. Kept where the fit is built and refused, so a refusal naming no size
        /// still names the geometry's limit (row `PF5566`).
        below: Option<f64>,
        /// Where the face's curvature was read in `f64` at stations (the pin's focal test),
        /// what is owed ([`Owed::BallNotEnclosed`]); `None` where the face's radius is its
        /// definition's (a sphere, cylinder or torus).
        sampled: Option<Owed>,
        /// Where the edge is a rim whose bend, tighter than the round, takes a corner of its own up to
        /// `below` ([`Owed::BendRolled`], row `PF11513`): what is in the way of a larger one.
        bend: Option<BendLimit>,
    },
    /// The rolling ball of constant radius `radius` folds over itself along the edge: at a
    /// station of the pin's scan (`ball_is_regular`, row `PF1292`) a point of its section is
    /// not progressive, `|c'|^2 - (p - c) . c'' <= 0`, so its touch circles move back and the
    /// balls' envelope folds on itself. `fits` is a suggested smaller size, sampled along the edge
    /// (`None`: no smaller ball is regular there either, or the blend was built at it and
    /// refused, `insert::blend_with`, the pin's #27797, row `PF3343`). Sampling, a round that
    /// folds inside itself alone is cut along its crease instead ([`Owed::BallsCover`], row
    /// `PF7108`), so a size over `fits` may build; this is the refusal of one that is not. A piece
    /// of the round rolled on past a seam is judged likewise on the faces it rolls on (row
    /// `PF10674`), and there `fits` is a radius regular along that piece.
    BallFolds {
        /// The edge.
        edge: EdgeId,
        /// The ball's radius, millimetres.
        radius: f64,
        /// A suggested smaller size, millimetres; not shown to be the largest that rolls.
        fits: Option<f64>,
    },
    /// A ball as wide as face `face` (a cylinder or torus of the ball's radius, the ball inside
    /// it) stands still along the edge, and at an end of the edge that no other asked edge
    /// runs on from its zone is open: the plane square to the edge there misses the ball's
    /// centre, or the edge ends on a side face that holds the ball's one touch on the other
    /// face, so no round ends there (the pin's `ball_zone_open_at_an_end`, row `PF952`).
    /// Refused before the march; `fits` is the face's radius less the fit margin, below which
    /// the ball rolls; 0 where none is named: the blend was built at it and refused
    /// (`insert::blend_with`, the pin's #27797, row `PF3343`).
    OffsetCollapses {
        /// The edge.
        edge: EdgeId,
        /// The face as wide as the ball.
        face: FaceId,
        /// The largest radius that fits, millimetres.
        fits: f64,
    },
    /// A ball as wide as face `face` by its definition (a cylinder or torus of the ball's
    /// radius, the ball inside it) stands still along the edge: its centre is on the face's
    /// axis or core circle at the edge, so the ball touches the face along a whole circle and
    /// no station of the edge's isolates its foot there. The closed form builds such a round
    /// as a piece of the one ball only where it reads the other face too (`closed::still`);
    /// on any other face it is refused before the march, naming no size (row `PF3263`: the
    /// pin's `ball_zone_state` leaves the pair `Unclassified` and its trace refuses the round
    /// `NoRoom`, naming none).
    StandsStill {
        /// The edge.
        edge: EdgeId,
        /// The face as wide as the ball.
        face: FaceId,
    },
    /// Every ball of the constant round touching the edge's two faces lies past the plane
    /// square to the edge at one of its Ends (one face a plane or a cylinder ending at both
    /// of the edge's ends in a straight edge tangent to the face beyond): the round has no
    /// section between the edge's ends, its rail leaving the face it rolls on before either
    /// end (the pin's `ball_past_an_end`, `NoRoomReason::EndRollsIntoSmoothEnd`, #14846).
    /// Refused before the march; `fits` is the largest radius whose round has a section
    /// there less the fit margin, where that one is not refused too and the blend builds at
    /// it (`insert::blend_with`, row `PF3343`).
    RollsPastEnd {
        /// The edge.
        edge: EdgeId,
        /// The End's point.
        at: Point3,
        /// The largest radius that fits, millimetres; `None` where the refusal refuses that
        /// size too.
        fits: Option<f64>,
    },
    /// A rail of a round or chamfer about an arc's axis would be an arc whose ends are
    /// `chord` apart, within the resolution (two of the part's zones, the check's least
    /// reach at a pole): its two end vertices would be one (the pin's `RailBelowResolution`, #2546,
    /// [`crate::meridian`]). Refused before the run; `fits` is the largest size whose rail
    /// the part resolves (open), 0 where none is named (the blend was built at it and
    /// refused, `insert::blend_with`, row `PF3343`), and at `point_size` the rail closes to a
    /// point on the axis.
    RailBelowResolution {
        /// The edge.
        edge: EdgeId,
        /// The distance between the rail's ends, millimetres.
        chord: f64,
        /// The resolution, millimetres.
        resolution: f64,
        /// The largest size that fits, millimetres.
        fits: f64,
        /// The size at which the rail closes to a point, millimetres.
        point_size: f64,
    },
    /// A rail of a round or chamfer about an arc's axis would lie on the far side of the
    /// axis from the edge, its section through the axis: no blend of the edge (the pin's
    /// `RailPastAxis`, #2546). `fits` is the size at which the rail closes to a point, the
    /// largest that keeps it on the edge's side; 0 where none is named (the blend was built
    /// at it and refused, `insert::blend_with`, row `PF3343`).
    RailPastAxis {
        /// The edge.
        edge: EdgeId,
        /// The largest size that fits, millimetres.
        fits: f64,
    },
    /// The chord of a chamfer held from the edge is not clear of the section of `face` at `t`
    /// short of its foot: as a rule the face falls away from the edge and rises again, and the
    /// chord to a foot past the valley leaves the body and comes back into it (row `PF6641`,
    /// [`scx_surface::blend::Blend::chord_crosses`]). Read at samples of the section: a chord that
    /// only touches it, or runs too near it to be told apart, is refused too.
    ChordCrosses {
        /// The edge.
        edge: EdgeId,
        /// The face not cleared: the one rolled off where the chord meets the section before its
        /// seam. `None` where that face is not known.
        face: Option<FaceId>,
        /// The spine parameter.
        t: f64,
        /// The widest first distance, millimetres, whose chord is clear at every station of
        /// this link read, the second in proportion; `None` where none is found.
        fits: Option<f64>,
    },
    /// A leg of the march reached its most spans (65,536) at `t`: the rails' system turns
    /// ill-conditioned there faster than the march can follow (a step rule that shrinks
    /// toward a point it never reaches), so the trace stops with this instead of spinning.
    Stalled {
        /// The edge.
        edge: EdgeId,
        /// The spine parameter the march had reached.
        t: f64,
        /// The step the rule asked for there.
        step: f64,
    },
    /// The edge's two faces meet tangentially at its end `t` (they continue each other
    /// there, as a bore's intersection with a revolved cut does where the two touch): the
    /// rails' system turns singular there, its contraction rate growing as the inverse
    /// fourth power of the faces' angle off tangency, so a march toward the end never
    /// reaches it ([`Self::Stalled`] after 65,536 spans). Refused before the
    /// march. The pin runs the blend out where the faces turn tangent; that run-out is not built.
    TangentEnd {
        /// The edge.
        edge: EdgeId,
        /// The end's spine parameter.
        t: f64,
    },
    /// Two rounds meet at `vertex`, and whether they close on it or run on into each other is
    /// not decided by the normals of the faces of `edge` there: one is not bounded (a pole of
    /// higher order, a surface with no normal at the point), or the angle the faces open by is
    /// within the normals' error of the least that counts (row PF7170). In both modes.
    ClosingUndecided {
        /// The edge.
        edge: EdgeId,
        /// The vertex the rounds share.
        vertex: VertexId,
    },
    /// The edge is closed and its rail on NURBS face `face` must cross the face's own seam:
    /// the loop holding the edge holds another edge twice, so the edge runs in `uv` from
    /// one side of that cut to the other, and so does any rail beside it, while the surface
    /// has no period to carry the rail across. A rail running on across a NURBS support's
    /// seam is not built (research 80, rows `BL45e`, `BL45f`). Refused before the march.
    AtSeam {
        /// The edge.
        edge: EdgeId,
        /// The face whose seam the rail meets.
        face: FaceId,
    },
    /// The stations' planes fold at `t` (row `BL44`): the planes square to the spine meet
    /// between the spine and the ball's centre, so the centre runs back along its path as the
    /// spine runs on and the face's `u` would reverse. The trace takes a spine through the
    /// centres instead where the run stands alone (a closed edge, or open ends); this names a
    /// fold on that spine too, or one on a run that joins another edge.
    Folds {
        /// The edge.
        edge: EdgeId,
        /// The spine parameter of the first station found past the fold.
        t: f64,
    },
    /// A chamfer of held setbacks ([`Size::Setbacks`](scx_surface::blend::Size::Setbacks))
    /// cannot be proved to stay in the wedge over the span `t` (research 80 row BL54): the
    /// sign of `(n_1 x n_2) . T` (the supports' normals at the feet, the spine's tangent),
    /// which orients the section's wedge, is not certified constant over the span. Where it
    /// turns, the supports' tangent lines in the section meet on the far side of the chord
    /// and the feet have left the wedge; the setbacks are then measured from a point that
    /// is not the corner, and the chord can cut the faces. A chamfer held from the edge
    /// ([`Size::Chords`](scx_surface::blend::Size::Chords)) asks it of the edge's own points,
    /// not of its feet (row PF6216).
    LeavesWedge {
        /// The edge.
        edge: EdgeId,
        /// The span's spine parameters, start and end.
        t: [f64; 2],
        /// Whether the sign is proved to turn over the span (proved one way at one end and
        /// the other way at the other): the edge's wedge turns over, so no chamfer of held
        /// setbacks follows it ([`ErrorKind::Refused`]). `false` where the enclosure is only
        /// too wide to settle the sign ([`ErrorKind::Unsupported`]).
        turns: bool,
    },
    /// Past an end of its edge, the curve a held chamfer's sections are measured from
    /// ([`Size::Chords`](scx_surface::blend::Size::Chords)) stands off one of the two walls at `t`
    /// by more than the tolerance (row `PF1992`): the walls stop meeting there, or the trace runs
    /// on past where their curve was followed. A distance held from it is not the chamfer's.
    SpineOffWall {
        /// The edge.
        edge: EdgeId,
        /// The spine parameter of the station.
        t: f64,
        /// How far the curve stands off the wall, in mm; infinite where the wall has no foot of it.
        off: f64,
    },
    /// Past an end of its edge the trace came to the end of a spline wall, as far as it is carried
    /// on, before the blend passed from that wall to the next (issue 4649).
    WallEnds {
        /// The edge.
        edge: EdgeId,
        /// The spine parameter it came to.
        t: f64,
    },
    /// Past an open end of its edge, the curve a held chamfer's sections are measured from
    /// crosses the smooth seam its foot rolled over too (row `PF11737`), and where it crosses, or the
    /// curve the next walls meet in from there, is not found. Measured on from the wall it has left, the
    /// chamfer would be another one.
    SeamCrossing {
        /// The edge.
        edge: EdgeId,
        /// The spine parameter of the crossing, as near as it is known.
        t: f64,
    },
    /// The curve the faces of an edge a chamfer is held from meet in is not solved, or is
    /// further from the edge than the edge's accuracy (row `PF5548`).
    Rim {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: scx_surface::blend::RimError,
    },
    /// The widest wedge along an edge of a chamfer of unequal sizes cannot be bounded
    /// (research 80 row `BL54b`): an edge without two pcurve uses, or whose faces' normals are
    /// not enclosed clear of zero length in the pieces allowed. Without the bound the
    /// chamfer's fixed offsets cannot be proved not to fold.
    WedgeUnbounded {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's region is not proved, so a rail cannot be told against it.
    RegionUnproved {
        /// The face.
        face: FaceId,
    },
    /// A station along the edge is not certified (the step is not halved: research 80
    /// R11, R12).
    Station {
        /// The edge.
        edge: EdgeId,
        /// The cause.
        cause: StationError,
    },
    /// Which of the balls in the plane at an end of the edge is the round's is not decided: the
    /// edge could not be grown to the size there, or the march along the balls' centres did not
    /// arrive at that ball (row PF7410). It names no size: a search that fails does not show
    /// the size too large.
    EndBall {
        /// The edge.
        edge: EdgeId,
        /// Its parameter at that end.
        t: f64,
    },
    /// A span of the rails along the edge is not certified (the step is not halved).
    Rail {
        /// The edge.
        edge: EdgeId,
        /// The cause.
        cause: RailError,
    },
    /// The blend definition is refused (a size not finite and above zero).
    Blend {
        /// The cause.
        cause: BlendError,
    },
    /// The ask's size gives no definition at the edge (row BL17's sizes).
    Size {
        /// The edge.
        edge: EdgeId,
        /// The cause.
        cause: SizeError,
    },
    /// The face across a rail's boundary is a procedural surface with no implicit form, and
    /// the rail is not proved clear of its edge: no crossing with it is certified (research
    /// 75 §13.27). Returned by [`crate::leaves`]. (A procedural support is traced, row
    /// `PF1739`.)
    Procedural {
        /// The face.
        face: FaceId,
    },
    /// A link ends on another link's Join section across a sharp side edge (row `PF1613`),
    /// but a rail of it is not found to cross that section's plane over its run, or the
    /// other link's edge gives no plane there.
    JoinUncrossed {
        /// The traced edge.
        edge: EdgeId,
        /// The joint's vertex.
        vertex: VertexId,
    },
    /// A rail ends on its face's boundary, but no boundary edge of the face is certified to
    /// cross it there (no sign change of a neighbour's form across the exit, or none whose
    /// crossing lies on its edge). Returned by [`crate::leaves`].
    NoCrossing {
        /// The traced edge.
        edge: EdgeId,
        /// The rail's face.
        face: FaceId,
    },
    /// A rail grazes a boundary edge: the neighbour's form along the rail has a derivative
    /// that is not proved away from zero over the exit, so the root is not certified.
    /// Returned by [`crate::leaves`].
    Grazing {
        /// The traced edge.
        edge: EdgeId,
        /// The boundary edge.
        boundary: EdgeId,
    },
    /// A rail's crossing of a NURBS face across a boundary edge is found near the edge but
    /// not certified: Krawczyk's test on the rail against the surface proves no box about
    /// it (a crossing near tangent, or a box that leaves the surface's knot span), or the
    /// boundary edge's curve gives no foot of the crossing. Never a sampled point in place
    /// of the proof. Returned by [`crate::leaves`].
    Undecided {
        /// The traced edge.
        edge: EdgeId,
        /// The boundary edge.
        boundary: EdgeId,
    },
    /// A rail crosses a smooth (G1) seam onto face `face` (certified across the edge's
    /// fence, row `BL47`) where the blend does not end at the crossing: the ball rolls on
    /// onto that face, and the run past the crossing needs it as its support. Returned by
    /// [`crate::plan`] where that piece is not built (row `BL47b`): the chain has no link at
    /// the join on that face, or the piece's first ball is not the run's at the crossing, or
    /// its march leaves a face or stops short of the join.
    RollOn {
        /// The traced edge.
        edge: EdgeId,
        /// The seam.
        boundary: EdgeId,
        /// The face the ball rolls on onto.
        face: FaceId,
    },
    /// A rail of closed chain `edge` leaves its face partway across `boundary`, a slight
    /// crease onto `face` ([`crate::Leave`]'s `slight`, row `PF2075`, the pin's #17105): the
    /// ball rolls over the crease, its centre swinging by `gap` (the ball's size times the
    /// faces' turn there). Past the zone `zone` that swing is a piece the ball rolls on the
    /// crease edge (row `PF2115`), not built; within it the crossing would be a roll-on whose
    /// pieces go once round the closed chain, also not built. Returned by [`crate::plan`].
    CreaseOnClosed {
        /// The traced edge.
        edge: EdgeId,
        /// The crease.
        boundary: EdgeId,
        /// The face across it.
        face: FaceId,
        /// The ball's swing over the crease (mm).
        gap: f64,
        /// The body's zone (mm).
        zone: f64,
    },
    /// A rail rolls on across smooth seam `boundary` at the chain's end, where the chain's
    /// last edge `edge` runs on smoothly into edge `next`, which no ask names (the pin's
    /// refusal of a chain cut short of its tangent chain, 1207): the ball would have to run
    /// on along `next`. Ask `next` too. Returned by [`crate::plan`] in place of
    /// [`TraceError::RollOn`] there.
    ContinuesTangentially {
        /// The traced edge.
        edge: EdgeId,
        /// The seam.
        boundary: EdgeId,
        /// The unasked edge that runs on from `edge`.
        next: EdgeId,
    },
    /// The pin's support for a closed chamfer on an offset (research 88 `PF960`) is not proved
    /// within the offset's bound: no net of up to its most spans is, or the certificate ran
    /// out ([`scx_surface::Offset::closed_chamfer_support`]).
    Support {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: ProceduralError,
    },
    /// A NURBS support's ruled extension past its domain (row `PF1955`, the pin's G1R) was
    /// refused.
    Extended {
        /// The support's face.
        face: FaceId,
        /// Why.
        cause: scx_nurbs_surface::NurbsSurfaceError,
    },
    /// A sweep support's continuation past its domain by its definition (row `PF5521`) was
    /// refused.
    Continued {
        /// The support's face.
        face: FaceId,
        /// Why.
        cause: scx_surface::SurfaceError,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the trace.
    Stopped,
    /// A foot the step needs was not read: its inversion failed for a cause other than the
    /// budget or a stop, which is not "no foot" (row `PF1555`).
    Foot(crate::Unread),
}

impl TraceError {
    /// The same refusal with the asked edge it names as `to` gives it: the edge of a body made for
    /// the blend as the picked edge it is a piece of.
    #[must_use]
    pub(crate) fn on(self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        let mut refused = match self {
            Self::Size { edge, cause } => {
                return Self::Size {
                    edge: to(edge),
                    cause: cause.on(to),
                };
            }
            refused => refused,
        };
        if let Self::NoEdge { edge, .. }
        | Self::Repeated { edge, .. }
        | Self::Gap { edge, .. }
        | Self::SeveralEdges { edge, .. }
        | Self::Collapsed { edge, .. }
        | Self::NotTwoFaces { edge, .. }
        | Self::Smooth { edge, .. }
        | Self::Osculating { edge, .. }
        | Self::RoundFades { edge, .. }
        | Self::KnifeEdge { edge, .. }
        | Self::NoFoot { edge, .. }
        | Self::StartsOutside { edge, .. }
        | Self::TooTight { edge, .. }
        | Self::BallFolds { edge, .. }
        | Self::OffsetCollapses { edge, .. }
        | Self::StandsStill { edge, .. }
        | Self::RollsPastEnd { edge, .. }
        | Self::RailBelowResolution { edge, .. }
        | Self::RailPastAxis { edge, .. }
        | Self::ChordCrosses { edge, .. }
        | Self::Stalled { edge, .. }
        | Self::TangentEnd { edge, .. }
        | Self::ClosingUndecided { edge, .. }
        | Self::AtSeam { edge, .. }
        | Self::Folds { edge, .. }
        | Self::LeavesWedge { edge, .. }
        | Self::SpineOffWall { edge, .. }
        | Self::WallEnds { edge, .. }
        | Self::SeamCrossing { edge, .. }
        | Self::Rim { edge, .. }
        | Self::WedgeUnbounded { edge, .. }
        | Self::Station { edge, .. }
        | Self::EndBall { edge, .. }
        | Self::Rail { edge, .. }
        | Self::JoinUncrossed { edge, .. }
        | Self::NoCrossing { edge, .. }
        | Self::Grazing { edge, .. }
        | Self::Undecided { edge, .. }
        | Self::RollOn { edge, .. }
        | Self::CreaseOnClosed { edge, .. }
        | Self::ContinuesTangentially { edge, .. }
        | Self::Support { edge, .. } = &mut refused
        {
            *edge = to(*edge);
        }
        if let Self::Grazing { boundary, .. }
        | Self::Undecided { boundary, .. }
        | Self::RollOn { boundary, .. }
        | Self::CreaseOnClosed { boundary, .. }
        | Self::ContinuesTangentially { boundary, .. } = &mut refused
        {
            *boundary = to(*boundary);
        }
        if let Self::ContinuesTangentially { next, .. } = &mut refused {
            *next = to(*next);
        }
        refused
    }

    /// The cause's kind (research 62 §10): [`ErrorKind::Refused`] where the input cannot be
    /// built as asked (the answer stands: the caller changes the input), and
    /// [`ErrorKind::Unsupported`] only where scx lacks the route or the proof (the pin or
    /// another kernel would build it; [`TraceError::row`] names the row that builds it,
    /// where there is one). Row `PF3727` audited every cause against that rule.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::EmptyChain
            | Self::NoEdge { .. }
            | Self::Repeated { .. }
            | Self::Gap { .. }
            | Self::SeveralEdges { .. }
            | Self::NotSmooth { .. }
            | Self::Collapsed { .. }
            | Self::NotTwoFaces { .. }
            | Self::Smooth { .. }
            | Self::StartsOutside { .. }
            | Self::TooTight { .. }
            | Self::BallFolds { .. }
            | Self::OffsetCollapses { .. }
            | Self::StandsStill { .. }
            | Self::RollsPastEnd { .. }
            | Self::RailBelowResolution { .. }
            | Self::RailPastAxis { .. }
            | Self::ChordCrosses { .. }
            | Self::Size { .. }
            | Self::ContinuesTangentially { .. }
            // a cusp whose faces agree to second order has no sector to blend, as a smooth
            // edge has none (the pin's `sector_sides` refuses both, `EdgeFacesTangent`)
            | Self::Osculating { .. }
            // a wedge with no first station, or a size with no definition in a cusp (a law,
            // a chord width, a chamfer other than equal distances; the pin's
            // `other_sizes_stay_refused` refuses them too)
            | Self::KnifeEdge { .. }
            | Self::LeavesWedge { turns: true, .. } => ErrorKind::Refused,
            Self::Blend { cause } => cause.kind(),
            Self::Support { cause, .. } => cause.kind(),
            // a fading round is not built (the pin's `RoundFades` is its `Unsupported` too)
            Self::RoundFades { .. }
            | Self::Extended { .. }
            | Self::Continued { .. }
            | Self::NoFoot { .. }
            | Self::RegionUnproved { .. }
            | Self::Station { .. }
            | Self::EndBall { .. }
            | Self::Rail { .. }
            | Self::Procedural { .. }
            | Self::NoCrossing { .. }
            | Self::Grazing { .. }
            | Self::Stalled { .. }
            | Self::TangentEnd { .. }
            | Self::ClosingUndecided { .. }
            | Self::AtSeam { .. }
            | Self::Folds { .. }
            | Self::LeavesWedge { .. }
            | Self::SpineOffWall { .. }
            | Self::WallEnds { .. }
            | Self::SeamCrossing { .. }
            | Self::Rim { .. }
            | Self::WedgeUnbounded { .. }
            | Self::Undecided { .. }
            | Self::JoinUncrossed { .. }
            | Self::RollOn { .. }
            | Self::CreaseOnClosed { .. } => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Foot(cause) => cause.kind(),
        }
    }

    /// The basis of a refusal read by the pin's sampled method, as the pin reads it, in
    /// `f64` at stations along the edge (the pin's `ball_is_regular`, row `PF1292`):
    /// - [`TraceError::TooTight`], a face's focal margin read at a station, owes
    ///   [`Owed::BallNotEnclosed`] (its `sampled`; a face's radius read from its definition
    ///   is exact);
    /// - [`TraceError::BallFolds`], a constant ball's progress, owes [`Owed::BallsFold`].
    ///
    /// `None` for any other cause.
    #[must_use]
    pub const fn basis(&self) -> Option<Basis> {
        match self {
            Self::TooTight {
                sampled: Some(owed),
                ..
            } => Some(Basis::Sampled { owed: *owed }),
            Self::BallFolds { .. } => Some(Basis::Sampled {
                owed: Owed::BallsFold,
            }),
            _ => None,
        }
    }

    /// The plan row that builds what was refused, where it is one (as
    /// [`crate::InsertError::row`]); `None` for a refusal of the input and for a route no row
    /// names yet.
    #[must_use]
    pub const fn row(&self) -> Option<&'static str> {
        match self {
            Self::AtSeam { .. } => Some("BL45f"),
            Self::RollOn { .. } => Some("BL47b"),
            Self::CreaseOnClosed { gap, zone, .. } if *gap > *zone => Some("PF2115"),
            _ => None,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::EmptyChain => "trace_empty_chain",
            Self::NoEdge { .. } => "trace_no_edge",
            Self::Repeated { .. } => "trace_repeated",
            Self::Gap { .. } => "trace_gap",
            Self::SeveralEdges { .. } => "trace_several_edges",
            Self::NotSmooth { .. } => "trace_not_smooth",
            Self::Collapsed { .. } => "trace_collapsed",
            Self::NotTwoFaces { .. } => "trace_not_two_faces",
            Self::Smooth { .. } => "trace_smooth",
            Self::Osculating { .. } => "trace_osculating",
            Self::RoundFades { .. } => "trace_round_fades",
            Self::KnifeEdge { .. } => "trace_knife_edge",
            Self::NoFoot { .. } => "trace_no_foot",
            Self::StartsOutside { .. } => "trace_starts_outside",
            Self::TooTight { .. } => "trace_too_tight",
            Self::BallFolds { .. } => "trace_ball_folds",
            Self::OffsetCollapses { .. } => "trace_offset_collapses",
            Self::StandsStill { .. } => "trace_stands_still",
            Self::RollsPastEnd { .. } => "trace_rolls_past_end",
            Self::RailBelowResolution { .. } => "trace_rail_below_resolution",
            Self::RailPastAxis { .. } => "trace_rail_past_axis",
            Self::ChordCrosses { .. } => "trace_chord_crosses",
            Self::Stalled { .. } => "trace_stalled",
            Self::TangentEnd { .. } => "trace_tangent_end",
            Self::ClosingUndecided { .. } => "trace_closing_undecided",
            Self::AtSeam { .. } => "trace_at_seam",
            Self::Folds { .. } => "trace_folds",
            Self::LeavesWedge { .. } => "trace_leaves_wedge",
            Self::SpineOffWall { .. } => "trace_spine_off_wall",
            Self::WallEnds { .. } => "trace_wall_ends",
            Self::SeamCrossing { .. } => "trace_seam_crossing",
            Self::Rim { .. } => "trace_rim",
            Self::WedgeUnbounded { .. } => "trace_wedge_unbounded",
            Self::RegionUnproved { .. } => "trace_region_unproved",
            Self::Station { .. } => "trace_station",
            Self::EndBall { .. } => "trace_end_ball",
            Self::Rail { .. } => "trace_rail",
            Self::Blend { .. } => "trace_blend",
            Self::Size { .. } => "trace_size",
            Self::Procedural { .. } => "trace_procedural",
            Self::NoCrossing { .. } => "trace_no_crossing",
            Self::JoinUncrossed { .. } => "trace_join_uncrossed",
            Self::Grazing { .. } => "trace_grazing",
            Self::Undecided { .. } => "trace_undecided",
            Self::RollOn { .. } => "trace_roll_on",
            Self::CreaseOnClosed { .. } => "trace_crease_on_closed",
            Self::ContinuesTangentially { .. } => "trace_continues_tangentially",
            Self::Support { .. } => "trace_support",
            Self::Extended { .. } => "trace_extended",
            Self::Continued { .. } => "trace_continued",
            Self::Exhausted(_) => "trace_exhausted",
            Self::Stopped => "trace_stopped",
            Self::Foot(_) => "trace_foot",
        }
    }
}

impl fmt::Display for TraceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyChain => write!(f, "the chain names no edge"),
            Self::NoEdge { .. } => write!(f, "the edge is not in the body"),
            Self::Repeated { .. } => write!(f, "the edge appears twice in the chain"),
            Self::Gap { .. } => write!(f, "the edge does not meet the edge before it"),
            Self::SeveralEdges { .. } => {
                write!(
                    f,
                    "a seam parts the edge, and the blend needs it in one piece here"
                )
            }
            Self::NotSmooth { .. } => write!(f, "the chain turns at the vertex"),
            Self::Collapsed { .. } => write!(f, "the edge has no curve"),
            Self::NotTwoFaces { .. } => write!(f, "the edge is not between two faces"),
            Self::Smooth { .. } => write!(f, "the faces are smooth across the edge"),
            Self::Osculating { .. } => {
                write!(f, "the faces osculate at the cusp of the edge")
            }
            Self::RoundFades { at, .. } => write!(
                f,
                "the round fades to nothing at ({}, {}, {}), where the edge's faces touch: \
                 a fading round is not built",
                at.x, at.y, at.z
            ),
            Self::KnifeEdge { .. } => {
                write!(
                    f,
                    "the edge is a knife edge: no first station can be seeded"
                )
            }
            Self::NoFoot { .. } => {
                write!(f, "the face has no foot or normal at the edge")
            }
            Self::StartsOutside { .. } => {
                write!(f, "the first foot on the face at the edge is outside it")
            }
            Self::TooTight {
                offset,
                fits,
                below,
                bend: Some(limit),
                ..
            } => {
                let below = below.unwrap_or(*offset);
                match limit {
                    BendLimit::Room => write!(
                        f,
                        "the edge bends tighter than the radius {offset}, and from {below} mm on the \
                         round's corner at the bend runs past the end of the edge, past a jump in its \
                         curvature or into the round across from it, which is not built yet"
                    )?,
                    BendLimit::RoundedCorner => write!(
                        f,
                        "the edge bends tighter than the radius {offset}, and from {below} mm on the \
                         round's corner at the bend runs into the round of the picked edge that \
                         meets this one"
                    )?,
                    BendLimit::BendRadius => write!(
                        f,
                        "the radius {offset} is near a local bend radius of the edge, where the \
                         round's edge would turn too sharply; a little larger may fit"
                    )?,
                    BendLimit::Unsettled => write!(
                        f,
                        "the edge bends tighter than the radius {offset}, and cut for the round's \
                         corner at the bend it does not hold the corner's ends where it was cut"
                    )?,
                }
                if *fits > 0.0 {
                    write!(f, ": a radius of {fits} fits")
                } else {
                    write!(f, "; no size shown to build is named")
                }
            }
            Self::TooTight { offset, fits, .. } if *fits > 0.0 => write!(
                f,
                "the face curves tighter than the offset {offset} off it at the edge: \
                 an offset below {fits} fits"
            ),
            Self::TooTight {
                offset,
                below: Some(below),
                ..
            } => write!(
                f,
                "the face curves tighter than the offset {offset} off it at the edge; no size \
                 shown to build is named: the geometry limits the radius to {below} mm, and a \
                 smaller size may still fail"
            ),
            Self::TooTight { offset, .. } => write!(
                f,
                "the face curves tighter than the offset {offset} off it at the edge; \
                 no size shown to build is named"
            ),
            Self::BallFolds { radius, fits, .. } => {
                write!(
                    f,
                    "the rolling ball of radius {radius} folds over itself along the edge \
                     (its touch circles move back), and scx does not build a round past that"
                )?;
                match fits {
                    Some(fits) => write!(f, ": a radius below {fits} fits"),
                    None => write!(f, "; no size shown to build is named"),
                }
            }
            Self::OffsetCollapses { fits, .. } if *fits > 0.0 => write!(
                f,
                "the ball is as wide as a face it rolls on: its centre does not move along \
                 the edge, and at an end of the edge no round ends: a radius below {fits} fits"
            ),
            Self::OffsetCollapses { .. } => write!(
                f,
                "the ball is as wide as a face it rolls on: its centre does not move along \
                 the edge, and at an end of the edge no round ends; no size shown to build is \
                 named"
            ),
            Self::StandsStill { .. } => write!(
                f,
                "the ball is as wide as a face it rolls on: its centre does not move along \
                 the edge, and its round is not built on the other face"
            ),
            Self::RollsPastEnd { at, fits, .. } => {
                write!(
                    f,
                    "every position of the rolling ball on the edge's faces lies past an end \
                     of the edge (at ({}, {}, {}))",
                    at.x, at.y, at.z
                )?;
                match fits {
                    Some(fits) => {
                        write!(f, ": a radius below {fits} has a section between the ends")
                    }
                    None => Ok(()),
                }
            }
            Self::RailBelowResolution {
                chord,
                resolution,
                fits,
                point_size,
                ..
            } if *fits > 0.0 => write!(
                f,
                "a rail of the blend would be an arc whose ends are {chord} apart, within the \
                 part's resolution {resolution}: they would be one vertex. The part resolves \
                 the rail below {fits}, and at exactly {point_size} it closes to a point"
            ),
            Self::RailBelowResolution {
                chord,
                resolution,
                point_size,
                ..
            } => write!(
                f,
                "a rail of the blend would be an arc whose ends are {chord} apart, within the \
                 part's resolution {resolution}: they would be one vertex. At exactly \
                 {point_size} it closes to a point; no size shown to build is named"
            ),
            Self::RailPastAxis { fits, .. } if *fits > 0.0 => write!(
                f,
                "a rail of the blend would lie on the far side of its arc's axis, its section \
                 through the axis: a size of at most {fits} keeps the rail on the edge's side, \
                 closing it to a point at that size"
            ),
            Self::RailPastAxis { .. } => write!(
                f,
                "a rail of the blend would lie on the far side of its arc's axis, its section \
                 through the axis; no size shown to build is named"
            ),
            Self::ChordCrosses { t, fits, .. } => {
                write!(
                    f,
                    "at t = {t} along the edge the chamfer's flat is not clear of one of its own \
                     faces before it reaches its far side: read at samples, it crosses that face, \
                     touches it, or runs too near it to be told apart"
                )?;
                match fits {
                    Some(fits) => write!(f, "; along this edge {fits} mm fits"),
                    None => Ok(()),
                }
            }
            Self::Stalled { t, step, .. } => write!(
                f,
                "along the edge the march stalls at t = {t}: its step has shrunk to {step} \
                 and the leg takes too many spans"
            ),
            Self::TangentEnd { t, .. } => write!(
                f,
                "the edge's faces meet tangentially at its end t = {t}: the march cannot \
                 reach it"
            ),
            Self::ClosingUndecided { .. } => write!(
                f,
                "whether the rounds that meet at the edge's end close on it or run on into each \
                 other is not decided: its faces' normals there do not tell"
            ),
            Self::AtSeam { .. } => write!(
                f,
                "the closed edge's rail must cross the face's own seam, which a rail \
                 on a NURBS support does not run across"
            ),
            Self::Folds { t, .. } => write!(
                f,
                "along the edge the stations' planes fold at t = {t}: the ball's centre \
                 runs back along its path; a smaller size there may build"
            ),
            Self::LeavesWedge { t, .. } => write!(
                f,
                "along the edge the held setbacks cannot be proved to stay in the wedge \
                 over t = {}..{}",
                t[0], t[1]
            ),
            Self::SeamCrossing { t, .. } => write!(
                f,
                "past the edge's end the curve the chamfer's distances are measured from crosses a \
                 smooth edge near t = {t}, and the walls' curve from there on is not found"
            ),
            Self::SpineOffWall { t, off, .. } => write!(
                f,
                "past the edge's end the curve the chamfer's distances are measured from stands \
                 {off:e} mm off a wall at t = {t}"
            ),
            Self::WallEnds { t, .. } => write!(
                f,
                "past the edge's end the blend runs off the end of a curved wall at t = {t}, before \
                 it reaches the wall next to it"
            ),
            Self::Rim { cause, .. } => match cause {
                scx_surface::blend::RimError::Unsolved { t } => write!(
                    f,
                    "the edge's two faces have no point in common found beside it at t = {t}"
                ),
                scx_surface::blend::RimError::Strays { by } => write!(
                    f,
                    "the curve the edge's two faces meet in runs {by} mm from the edge, further \
                     than the edge's accuracy"
                ),
                scx_surface::blend::RimError::Exhausted(e) => e.fmt(f),
                scx_surface::blend::RimError::Stopped => f.write_str("stopped"),
            },
            Self::WedgeUnbounded { .. } => write!(
                f,
                "the widest wedge along the edge cannot be bounded, so unequal chamfer \
                 sizes cannot be proved not to fold"
            ),
            Self::RegionUnproved { .. } => write!(f, "the face's region is not proved"),
            Self::Station { cause, .. } => write!(f, "along the edge: {cause}"),
            Self::EndBall { t, .. } => write!(
                f,
                "at the edge's end (t = {t}) more than one ball touches both faces, or none was \
                 found: which one the round ends on is not decided"
            ),
            Self::Rail { cause, .. } => write!(f, "along the edge: {cause}"),
            Self::Blend { cause } => write!(f, "{cause}"),
            Self::Size { cause, .. } => write!(f, "at the edge: {cause}"),
            Self::Procedural { .. } => write!(
                f,
                "the face or its boundary is procedural: no enclosure certifies a \
                 crossing with it"
            ),
            Self::JoinUncrossed { .. } => write!(
                f,
                "a rail of the link does not cross the plane of the join's section across the \
                 sharp side edge"
            ),
            Self::NoCrossing { .. } => write!(
                f,
                "the rail along the edge leaves the face, and which of the face's edges it crosses \
                 there is not found"
            ),
            Self::Grazing { .. } => write!(f, "the rail along the edge grazes the boundary edge"),
            Self::Undecided { .. } => write!(
                f,
                "could not determine where the blend rail continues across the boundary or seam"
            ),
            Self::RollOn { .. } => write!(
                f,
                "the rail along the edge crosses the boundary edge and rolls on onto \
                 the face: the roll-on piece is not built"
            ),
            Self::CreaseOnClosed { gap, zone, .. } if gap > zone => write!(
                f,
                "the rail along the closed edge rolls over a slight crease of the boundary \
                 edge: the ball swings by {gap} there, past the zone {zone}, and its piece on \
                 the crease edge is not built"
            ),
            Self::CreaseOnClosed { gap, .. } => write!(
                f,
                "the rail along the closed edge rolls over a slight crease of the boundary \
                 edge (the ball swings by {gap}, within the zone): its roll-on round the \
                 closed edge is not built"
            ),
            Self::ContinuesTangentially { .. } => write!(
                f,
                "the rail along the edge rolls on across the boundary edge where \
                 the edge continues tangentially into the next edge, which is not asked"
            ),
            Self::Support { cause, .. } => write!(
                f,
                "no support for the chamfer along the closed edge is proved within the \
                 offset's bound: {cause}"
            ),
            Self::Extended { cause, .. } => write!(
                f,
                "a traced face's own surface is not continued past its domain: {cause}"
            ),
            Self::Continued { cause, .. } => write!(
                f,
                "a traced face's own sweep is not carried past its domain: {cause}"
            ),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "the trace was stopped"),
            Self::Foot(cause) => write!(f, "{cause} (row PF1555)"),
        }
    }
}

impl std::error::Error for TraceError {}

impl From<Exhausted> for TraceError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for TraceError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// Why [`crate::plan`] gives no plan.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PlanError {
    /// Ask `ask` names no edge.
    NoEdges {
        /// The ask's index.
        ask: usize,
    },
    /// A swept turn ([`crate::TurnChoice::Swept`]) is asked with ask `ask`, which is not a
    /// ball's round (a circular section of a radius or a radius law): the pin's
    /// `Error::Argument` for `Turn::Swept` with a blend other than `Blend::Round` (row
    /// `PF1376`).
    SweptNotRound {
        /// The ask's index.
        ask: usize,
    },
    /// The rounds of the blend end by different choices
    /// ([`BlendOptions::edge_extensions`](crate::BlendOptions::edge_extensions), row `PF9455`), and an
    /// earlier pass made this edge without telling which is its own.
    EndChoice {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge is asked twice.
    Twice {
        /// The edge.
        edge: EdgeId,
    },
    /// A vertex id is not in the body.
    NoVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// An asked edge's ball lies in the material on one of its faces and outside it on the
    /// other: the edge has no convexity (a face bounds material on neither or both sides).
    NoBend {
        /// The edge.
        edge: EdgeId,
    },
    /// Whether the surface of the end face `face`, continued, holds `edge`, the other end face's
    /// side edge, is not decided ([`SurfaceError::Undecided`](scx_surface::SurfaceError::Undecided)),
    /// so neither is which face ends the blend (row `PF9162`).
    HoldUndecided {
        /// The end face.
        face: FaceId,
        /// The side edge.
        edge: EdgeId,
    },
    /// An edge (asked, or at a corner) is not read: its sides or its run into another edge.
    Read {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: TraceError,
    },
    /// Ask `ask`'s chain is not formed, traced, or left.
    Trace {
        /// The ask's index.
        ask: usize,
        /// Why.
        cause: TraceError,
    },
    /// The blend of `edge` run on past its end runs into the part (#24528): its contact
    /// line on a face whose side runs on smoothly past the end reaches the corner `vertex`,
    /// where a concave edge stands over it. `fits` is the largest size of `edge`'s ask
    /// ([`crate::Size::scale`]) whose line stays short of `vertex` by the fit margin, in mm;
    /// 0 where none is named (the blend was built at it and refused, `insert::blend_with`,
    /// row `PF3343`).
    IntoThePart {
        /// The asked edge.
        edge: EdgeId,
        /// The corner the contact line reaches.
        vertex: VertexId,
        /// A size that fits, in mm; not shown to be the largest.
        fits: f64,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the plan.
    Stopped,
    /// A foot the step needs was not read: its inversion failed for a cause other than the
    /// budget or a stop, which is not "no foot" (row `PF1555`).
    Foot(crate::Unread),
}

impl PlanError {
    /// Ask `ask`'s trace error, the budget's and the stop's as the plan's own.
    pub(crate) const fn trace(ask: usize, cause: TraceError) -> Self {
        match cause {
            TraceError::Exhausted(e) => Self::Exhausted(e),
            TraceError::Stopped => Self::Stopped,
            cause => Self::Trace { ask, cause },
        }
    }

    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoEdges { .. }
            | Self::SweptNotRound { .. }
            | Self::Twice { .. }
            | Self::NoVertex { .. }
            | Self::NoBend { .. }
            | Self::HoldUndecided { .. }
            | Self::IntoThePart { .. } => ErrorKind::Refused,
            Self::EndChoice { .. } => ErrorKind::Unsupported,
            Self::Read { cause, .. } | Self::Trace { cause, .. } => cause.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Foot(cause) => cause.kind(),
        }
    }

    /// A stable name: a trace cause's own ([`TraceError::name`]) for [`PlanError::Read`] and
    /// [`PlanError::Trace`], so the refusal names what stopped the trace.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoEdges { .. } => "plan_no_edges",
            Self::SweptNotRound { .. } => "plan_swept_not_round",
            Self::EndChoice { .. } => "plan_end_choice",
            Self::Twice { .. } => "plan_twice",
            Self::NoVertex { .. } => "plan_no_vertex",
            Self::NoBend { .. } => "plan_no_bend",
            Self::HoldUndecided { .. } => "plan_hold_undecided",
            Self::IntoThePart { .. } => "plan_into_the_part",
            Self::Read { cause, .. } | Self::Trace { cause, .. } => cause.name(),
            Self::Exhausted(_) => "plan_exhausted",
            Self::Stopped => "plan_stopped",
            Self::Foot(_) => "plan_foot",
        }
    }

    /// The plan row that builds what was refused, where it is one: a trace cause's own
    /// ([`TraceError::row`]) for [`PlanError::Read`] and [`PlanError::Trace`].
    #[must_use]
    pub const fn row(&self) -> Option<&'static str> {
        match self {
            Self::Read { cause, .. } | Self::Trace { cause, .. } => cause.row(),
            _ => None,
        }
    }
}

impl PlanError {
    /// This refusal with the ask it names read by `given`.
    pub(crate) fn ask_as(&mut self, given: impl FnOnce(usize) -> usize) {
        match self {
            Self::NoEdges { ask } | Self::SweptNotRound { ask } | Self::Trace { ask, .. } => {
                *ask = given(*ask);
            }
            Self::EndChoice { .. }
            | Self::Twice { .. }
            | Self::NoVertex { .. }
            | Self::NoBend { .. }
            | Self::HoldUndecided { .. }
            | Self::Read { .. }
            | Self::IntoThePart { .. }
            | Self::Exhausted(_)
            | Self::Stopped
            | Self::Foot(_) => {}
        }
    }

    /// The same refusal with the asked edge it names as `to` gives it: the edge of a body made for
    /// the blend as the picked edge it is a piece of.
    #[must_use]
    pub(crate) fn on(self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        let mut refused = match self {
            Self::Trace { ask, cause } => {
                return Self::Trace {
                    ask,
                    cause: cause.on(to),
                };
            }
            Self::Read { edge, cause } => {
                return Self::Read {
                    edge: to(edge),
                    cause: cause.on(to),
                };
            }
            refused => refused,
        };
        if let Self::Twice { edge, .. }
        | Self::NoBend { edge, .. }
        | Self::EndChoice { edge, .. }
        | Self::HoldUndecided { edge, .. }
        | Self::IntoThePart { edge, .. } = &mut refused
        {
            *edge = to(*edge);
        }
        refused
    }
}

impl fmt::Display for PlanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoEdges { ask } => write!(f, "ask {ask} names no edge"),
            Self::SweptNotRound { ask } => write!(
                f,
                "a swept turn is asked, but ask {ask} is not a ball's circular round"
            ),
            Self::Twice { .. } => write!(f, "the edge is asked twice"),
            Self::EndChoice { .. } => write!(
                f,
                "its rounds end by different choices, and which one this edge's round takes is not known; blend it on its own"
            ),
            Self::NoVertex { .. } => write!(f, "the vertex is not in the body"),
            Self::HoldUndecided { .. } => write!(
                f,
                "whether an end face's surface holds the other end face's side edge is not \
                 decided (row PF9162)"
            ),
            Self::NoBend { .. } => write!(
                f,
                "the edge is neither convex nor concave: a face bounds no material"
            ),
            Self::IntoThePart { fits, .. } if *fits > 0.0 => write!(
                f,
                "the blend of the edge runs on into the part at the vertex; {fits} mm \
                 fits, and a larger size may too"
            ),
            Self::IntoThePart { .. } => f.write_str(
                "the blend of the edge runs on into the part at the vertex; no size shown to \
                 build is named",
            ),
            Self::Read { cause, .. } => write!(f, "reading the edge: {cause}"),
            Self::Trace { ask, cause } => write!(f, "a chain of ask {ask}: {cause}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "the plan was stopped"),
            Self::Foot(cause) => write!(f, "{cause} (row PF1555)"),
        }
    }
}

impl std::error::Error for PlanError {}

impl scx_brep::Located for PlanError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Twice { edge } | Self::NoBend { edge } | Self::EndChoice { edge } => edge.loci(),
            Self::HoldUndecided { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::NoVertex { vertex } => vertex.loci(),
            Self::Read { edge, cause } => [edge.loci(), cause.loci()].concat(),
            Self::Trace { cause, .. } => cause.loci(),
            Self::IntoThePart { edge, vertex, .. } => [edge.loci(), vertex.loci()].concat(),
            Self::NoEdges { .. }
            | Self::SweptNotRound { .. }
            | Self::Exhausted(..)
            | Self::Stopped
            | Self::Foot(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for TraceError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoEdge { edge }
            | Self::Repeated { edge }
            | Self::Gap { edge }
            | Self::SeveralEdges { edge }
            | Self::Collapsed { edge }
            | Self::NotTwoFaces { edge }
            | Self::Smooth { edge }
            | Self::Osculating { edge }
            | Self::KnifeEdge { edge }
            | Self::BallFolds { edge, .. }
            | Self::RailBelowResolution { edge, .. }
            | Self::RailPastAxis { edge, .. }
            | Self::Stalled { edge, .. }
            | Self::TangentEnd { edge, .. }
            | Self::Folds { edge, .. }
            | Self::LeavesWedge { edge, .. }
            | Self::SpineOffWall { edge, .. }
            | Self::WallEnds { edge, .. }
            | Self::SeamCrossing { edge, .. }
            | Self::Rim { edge, .. }
            | Self::WedgeUnbounded { edge }
            | Self::Station { edge, .. }
            | Self::EndBall { edge, .. }
            | Self::Rail { edge, .. }
            | Self::Support { edge, .. } => edge.loci(),
            Self::NotSmooth { vertex } => vertex.loci(),
            Self::RoundFades { edge, at } | Self::RollsPastEnd { edge, at, .. } => {
                [edge.loci(), at.loci()].concat()
            }
            Self::NoFoot { edge, face }
            | Self::StartsOutside { edge, face }
            | Self::TooTight { edge, face, .. }
            | Self::OffsetCollapses { edge, face, .. }
            | Self::StandsStill { edge, face }
            | Self::AtSeam { edge, face }
            | Self::NoCrossing { edge, face } => [edge.loci(), face.loci()].concat(),
            Self::ChordCrosses { edge, face, .. } => {
                [edge.loci(), face.map_or_else(Vec::new, |f| f.loci())].concat()
            }
            Self::RegionUnproved { face }
            | Self::Procedural { face }
            | Self::Extended { face, .. }
            | Self::Continued { face, .. } => face.loci(),
            Self::Size { edge, cause } => [edge.loci(), cause.loci()].concat(),
            Self::JoinUncrossed { edge, vertex } | Self::ClosingUndecided { edge, vertex } => {
                [edge.loci(), vertex.loci()].concat()
            }
            Self::Grazing { edge, boundary } | Self::Undecided { edge, boundary } => {
                [edge.loci(), boundary.loci()].concat()
            }
            Self::RollOn {
                edge,
                boundary,
                face,
            }
            | Self::CreaseOnClosed {
                edge,
                boundary,
                face,
                ..
            } => [edge.loci(), boundary.loci(), face.loci()].concat(),
            Self::ContinuesTangentially {
                edge,
                boundary,
                next,
            } => [edge.loci(), boundary.loci(), next.loci()].concat(),
            Self::EmptyChain
            | Self::Blend { .. }
            | Self::Exhausted(..)
            | Self::Stopped
            | Self::Foot(..) => Vec::new(),
        }
    }
}
