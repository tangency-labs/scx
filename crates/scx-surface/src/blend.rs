// Written for solidcorex. Apache-2.0.
//! The blend definition (research 80 §2.7, row BL1): two supports, a spine, a [`Size`] and a
//! [`Section`], as plain data; and its station, the ball's two feet and centre at a spine
//! parameter, certified by Krawczyk's test ([`Blend::station_in`]).
//!
//! # The station's system
//!
//! A support is a surface `S_i`, the side of it the ball lies on (`s_i = ±1` along
//! `S_u x S_v`, [`Side`]) and a rail, a uv curve on it that seeds the foot at each spine
//! parameter (the edge's pcurve, or a traced contact curve). With `m_i = s_i N_i` the unit
//! normal towards the ball and `r` the radius, the station at `t` is the root in the feet's
//! parameters `x = (u1, v1, u2, v2)` of
//!
//! ```text
//! F(x) = [ S_1 + r m_1 - S_2 - r m_2 ,  (S_1 + r m_1 - C(t)) . C'(t) ]
//! ```
//!
//! (three equations for the offset surfaces meeting, one for the centre lying in the plane
//! square to the spine `C` at `C(t)`), the pin's `sm_GnSystem` at `tau = 1`. A constant size
//! is `r`; a chord width `w` makes `r = w / |m_1 - m_2|`, the radius whose feet are `w` apart
//! (`F_1 - F_2 = -r (m_1 - m_2)`), so the system keeps four unknowns.
//!
//! Newton's root from the rails' seed is the station's value. Krawczyk's test over a box about
//! it, with `F` and its Jacobian enclosed over the box from each support's
//! [`Patch`](crate::patch::Patch) jet, proves one root in the box and none other there, or
//! the station is [`StationError::Undecided`]: there is no try-chain and no fallback. The
//! station carries the certified upper bound on how far its centre and feet lie from the
//! exact ones (R16).
//!
//! # No cache in the definition (R15)
//!
//! [`Blend`] is immutable data, `Send + Sync`, and its `PartialEq` and `Clone` are over its
//! geometry only. The memo of recent stations is a [`StationCache`] the caller owns, local to
//! one trace or one corner build. A station is a function of the blend and `t` alone (its
//! seed is the rails' point, never a cached neighbour), so a cache hit equals a fresh solve
//! bit for bit.
//!
//! # The section
//!
//! [`Blend::section_at`] gives a station's cross-section as a rational Bézier curve (row
//! BL2, its own module's docs); the equal-area weights one call solves are kept in a
//! [`SectionMemo`] the caller owns.

use core::fmt;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;

use crate::{SpindleView, StandIn, Surface};

pub use arc_length::{ArcLengthMap, LAW_RUN_ON, Unmapped};
pub use close::TangentClose;
pub use exact::{ExactRound, SectionMotion, SpindleRound, Still, linear, sections_exact};
pub use hold_line::{HoldLine, HoldLineError, HoldLineEval, HoldSection};
pub use law::{LAW_VALUES, Law, LawError, LawRound, Measure};
pub use lead::{EndTurn, Lead};
pub(crate) use net::Ser;
pub use net::rim::{Rim, RimError, RimOff, rim};
pub use net::{
    BALLS_FOLD_BASIS, BlendNet, DefinitionJet, ExtrusionRound, Folding, Leader, NetError, NetFit,
    NetParts, PartsCause, SectionWall, SpanBound, SpanClaim, SpanProof, Undecided,
};
pub use offset::{NoIdentityCause, OffsetBlendError};
pub use rail::{
    CapCircle, Contact, ExtensionClip, ExtensionLimit, GreatArc, JointContact, JointEnd,
    JointRefused, KnotCrossing, KnotLine, LuneClip, LuneClipError, LuneSide, Narrowing, NetJoint,
    Past, RailError, RailJoint, RailKnot, RailSpan, RailSweep, SURFACE_EXTENSION, SpanEnd,
    StationSides, ValleyLune, move_lifted, rail_curve, rail_curve_closed, span_lifted,
};
pub(crate) use section::form::Crossing;
pub(crate) use section::{GAUSS_NODES, GAUSS_WEIGHTS};
pub(crate) use section::{crossing_of, order_of};

mod arc_length;
mod breaks;
mod close;
mod corrected;
mod exact;
mod hold_line;
mod law;
mod lead;
mod narrow;
mod net;
mod offset;
mod other_way;
mod rail;
mod section;
pub(crate) use section::tay;
pub mod spine;
mod station;
#[cfg(test)]
mod tests;
mod walk;

#[cfg(test)]
pub(crate) use walk::seen;

pub use section::{SectionCurve, SectionMemo};
pub use spine::{JoinError, Piece, Spine, takes_a_fold};
pub use station::radius::{RadiusBand, RadiusKnots};

/// Which side of a support's surface the ball lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// Along the surface's normal `S_u x S_v`.
    Front,
    /// Against it.
    Back,
}

impl Side {
    /// `+1` for [`Side::Front`], `-1` for [`Side::Back`].
    #[must_use]
    pub const fn sign(self) -> f64 {
        match self {
            Self::Front => 1.0,
            Self::Back => -1.0,
        }
    }
}

/// One of a blend's two supports: a surface, the side of it the ball lies on, and the rail
/// that seeds the foot (module docs); and, where the surface is a NURBS or offset surface
/// proved to be a quadric, that quadric ([`Support::standing_for`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Support {
    /// The surface, and the wall beside it (row PF6407).
    surface: Arc<corrected::Held>,
    side: Side,
    rail: Curve2,
    stand_in: Option<Arc<StandIn>>,
    /// The spindle torus the surface is ([`Support::on_spindle`]). No [`StandIn`]: it is read
    /// from the surface's own definition, so it holds everywhere on it and has no proof to keep;
    /// no record writes it.
    spindle: Option<Arc<SpindleView>>,
    /// The faces rolled off ([`Support::led_by`]): one per end a link's spine runs on past
    /// (row `PF6113`: a rim chamfer over a round's tangent line at both its joints), or the
    /// roll-on piece's one.
    leads: Option<Arc<Vec<RolledOff>>>,
    /// Whether the surface is a blend's own net ([`Support::of_blend_net`]); no record writes it.
    blend_net: bool,
}

/// Row `PF5145` (Brett's ruling D59): where a chamfer held from the edge rolls on past a smooth
/// seam onto another face, the face it rolled off: its foot's distance along the section runs
/// from the spine's point over `surface` to the `seam` and on over the support's own surface.
#[derive(Debug, Clone, PartialEq)]
pub struct RolledOff {
    /// The surface rolled off, the spine's point on it.
    pub surface: Arc<Surface>,
    /// The seam's curve between it and the support's face.
    pub seam: scx_curve::Curve,
    /// The seam's parameter interval.
    pub span: [f64; 2],
    /// The side of the seam the face rolled off lies on (row `PF5695`), from the body's
    /// topology: the sense of that face's fin on the seam's edge, as the trace reads an
    /// edge's faces (`into = n x (T sense)`, `n` the surface's natural normal `S_u x S_v`,
    /// `T` the seam's tangent). A foot is past the seam where it lies away from that side,
    /// never read from where the spine's point lies (at the seam's vertex it is on the seam).
    pub fin: scx_num::frame::Sense,
    /// A `uv` on `surface` near the seam where the piece starts (a Newton seed).
    pub seed: Point2,
    /// The stretch the face is rolled off on: the spine parameters above the first and below
    /// the second, either open where `None`. One is set on a link's spine run on past its end
    /// along the next link's edge (row `PF5145`), whose section starts on the next link's face
    /// and reaches the link's own face across their seam; on the link's own edge its section
    /// starts on its own face. Both are where a link of a joined run is led between two that
    /// are not (row `PF1992`), neither on a roll-on piece, rolled off at every station.
    pub on: [Option<f64>; 2],
    /// Where set, the vertex the seam ends at that a station of the support passes through
    /// (row `PF5629`): a roll-on piece's End plane at an open end on the seam's vertex, whose
    /// section has nothing on the face rolled off. Recorded by the trace from the body's
    /// topology, its positions checked there; `None` elsewhere.
    pub vertex: Option<SeamVertex>,
    /// Where set, the face rolled off before `surface` (row `PF1992`, a roll-on piece that
    /// rolls on again across the next seam, row `BL16u`): the section reaches `surface` over
    /// that lead's faces in turn, from the spine's point, and crosses `seam` after them.
    /// `None` where the spine's point lies on `surface` (the edge's own face).
    pub before: Option<Arc<RolledOff>>,
}

/// The vertex a [`RolledOff`]'s seam ends at, met by the station at spine parameter `t`
/// (row `PF5629`): the trace knows the station's plane passes through the edge's vertex and
/// that the seam ends there, at `span[1]` where `at_end`, else at `span[0]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeamVertex {
    /// The spine parameter of the station through the vertex.
    pub t: f64,
    /// Whether the seam ends at the vertex at its span's end (else its start).
    pub at_end: bool,
}

impl RolledOff {
    /// Whether the face is rolled off at spine parameter `t` ([`RolledOff::on`]).
    #[must_use]
    pub fn holds(&self, t: f64) -> bool {
        let [lo, hi] = self.on;
        lo.is_none_or(|lo| t > lo) && hi.is_none_or(|hi| t < hi)
    }

    /// Whether the face is rolled off at every station ([`RolledOff::on`]).
    #[must_use]
    pub fn throughout(&self) -> bool {
        self.on == [None; 2]
    }
}

/// The knots of `n` along `u` whose spans `over` meets, ends included, in one run or two: by halving,
/// so the spans beside them are not read. A range past the ends of a net without a period is on its end
/// spans; along a period it is on the copies it runs over, and on every span where it runs round or
/// they cannot be told. An end on the cut is on the spans at both sides of it, on every copy.
fn spans_met(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    [lo, hi]: [f64; 2],
) -> [core::ops::Range<usize>; 2] {
    let ks = n.knots(ParamAxis::U);
    let (Some(&first), Some(&last)) = (ks.first(), ks.last()) else {
        return [0..0, 0..0];
    };
    let (a, b) = n.knot_vector(ParamAxis::U).ends();
    let degree = n.degree(ParamAxis::U);
    let inside = degree..ks.len().saturating_sub(degree);
    if n.period(ParamAxis::U).is_some() && !(a < lo && hi < b) {
        use scx_nurbs::Approach;
        let on = |t: f64, side: Approach| n.row_span(ParamAxis::U, t, side);
        return match (on(lo, Approach::Below), on(hi, Approach::Above)) {
            (Some(p), Some(q)) if p.turns == q.turns => [p.span..q.span + 2, 0..0],
            // past one cut, and short of where it began
            (Some(p), Some(q)) if p.turns + 1.0 == q.turns && q.span < p.span => {
                [p.span..inside.end, inside.start..q.span + 2]
            }
            _ => [inside, 0..0],
        };
    }
    // the first and the last knot stand several times over, and hold no span between them
    let (start, end) = (
        ks.partition_point(|&k| k <= first),
        ks.partition_point(|&k| k < last),
    );
    let from = ks.partition_point(|&k| k < lo).clamp(start, end.max(start));
    let to = ks
        .partition_point(|&k| k <= hi)
        .clamp(start, end.max(start));
    [from - 1..to + 1, 0..0]
}

impl Support {
    /// The support on `surface`, the ball on `side` of it, its foot at spine parameter `t`
    /// seeded at `rail`'s point at `t` (in `surface`'s uv).
    #[must_use]
    pub fn new(surface: Arc<Surface>, side: Side, rail: Curve2) -> Self {
        Self {
            surface: corrected::Held::new(surface),
            side,
            rail,
            stand_in: None,
            spindle: None,
            leads: None,
            blend_net: false,
        }
    }

    /// [`Support::new`] on a surface that stands for an analytic one: a NURBS or procedural
    /// surface proved to be it within an accuracy over a uv box ([`StandIn`], proved of this
    /// `surface`; the pin's `BlendQuadric::from_surface`, `fillet_exact/class.rs`).
    /// [`Blend::exact`] classes the blend on the analytic surface; the feet and rails stay on
    /// `surface`.
    #[must_use]
    pub fn standing_for(
        surface: Arc<Surface>,
        side: Side,
        rail: Curve2,
        stand_in: StandIn,
    ) -> Self {
        Self {
            surface: corrected::Held::new(surface),
            side,
            rail,
            stand_in: Some(Arc::new(stand_in)),
            spindle: None,
            leads: None,
            blend_net: false,
        }
    }

    /// The same support read as the spindle torus its surface is, where it is one: an arc
    /// revolved about an axis its circle reaches past ([`Revolution::spindle`]), all of it on one
    /// side of the axis ([`SpindleView::generator_part`]: a band of the apple or of the lemon). A
    /// [`Surface::Torus`] holds neither, so without this [`Blend::exact`] reads no class there
    /// (row `PF7124`; the pin's `SurfOfRevolution` arm of `BlendQuadric::from_surface`,
    /// `fillet_exact/class.rs`). Any other support stays as it is, an arc that crosses the axis
    /// included.
    ///
    /// Reading a circle off a NURBS arc promotes geometry, so an operation asks this only where
    /// it promotes. Only the exact class reads it: the rows of a blend's net do not depend on it, and
    /// neither the net nor a record keeps it.
    ///
    /// [`Revolution::spindle`]: crate::Revolution::spindle
    #[must_use]
    pub fn on_spindle(mut self) -> Self {
        self.spindle = SpindleView::of(self.surface()).map(Arc::new);
        self
    }

    /// The same support, on the net of the round `face`, read as the spindle torus that round is a
    /// band of ([`SpindleView::of`], row `PF11237`): a support on an earlier round is that round's net,
    /// the same points at the same `uv`, which says no more of what it is.
    ///
    /// `face` must be the surface of the very face whose net this support is, its parameters the net's.
    /// That is not checked: with another surface the support would be read as a torus it does not lie
    /// on.
    #[must_use]
    pub fn on_spindle_of(mut self, face: &Surface) -> Self {
        self.spindle = SpindleView::of(face).map(Arc::new);
        self
    }

    /// The spindle torus this support's surface was read as ([`Support::on_spindle`]).
    #[must_use]
    pub fn spindle(&self) -> Option<&SpindleView> {
        self.spindle.as_deref()
    }

    /// The same support with the rail `rail`: the surface, the side and the analytic surface
    /// it stands for are kept.
    #[must_use]
    pub fn with_rail(&self, rail: Curve2) -> Self {
        Self {
            surface: self.surface.clone(),
            side: self.side,
            rail,
            stand_in: self.stand_in.clone(),
            spindle: self.spindle.clone(),
            leads: self.leads.clone(),
            blend_net: self.blend_net,
        }
    }

    /// The same support, its proofs reading the corrected wall beside a NURBS surface, or the
    /// surface as stored (row PF6407).
    fn reading_corrected(mut self, corrected: bool) -> Self {
        if matches!(self.surface(), Surface::Nurbs(_)) {
            let surface = self.shared().clone();
            self.surface = if corrected {
                corrected::Held::new(surface)
            } else {
                corrected::Held::as_stored(surface)
            };
        }
        self
    }

    /// The corrected net beside this support's surface, where it has one and its blend reads it
    /// (row PF6407).
    fn corrected(&self) -> Option<&corrected::Corrected> {
        self.surface.corrected()
    }

    /// This support's patch at `at`, its knot spans taken from `sides`, as every proof reads
    /// it (row PF6407).
    fn wall(&self, at: Point2, sides: [scx_nurbs::Approach; 2]) -> Option<corrected::Wall<'_>> {
        corrected::Wall::at_from(self.surface(), self.corrected(), at, sides)
    }

    /// The same support, its surface a blend's own net standing for the blend's face
    /// (`crate::Procedural::exact_net`): a line of constant `v`, the section's parameter, is
    /// no turn where the net's two sides are proved close enough there for the trace asking
    /// ([`Support::turns_across`], row PF6129).
    ///
    /// The net has one knot down `v`, and only where the section is two arcs: the arcs'
    /// joint. Each station's row is one circle there, so at a station the net does not turn.
    /// Between two stations the rows' cubic Hermites do not keep the circle's identity where
    /// the section's angle and its middle both vary, so the two arcs' tangents part by a
    /// little, which [`scx_nurbs_surface::NurbsSurface::turns_across`], exact, reads as a
    /// turn. How much is measured at the line, not taken from the support being a blend's.
    /// A line of constant `u` is asked as any B-spline's: the net is `C0` at a joint of the
    /// blend's own rail across a fold of its wall.
    #[must_use]
    pub fn of_blend_net(mut self) -> Self {
        self.blend_net = true;
        self
    }

    /// The same support held on `surface`: its own, run on over a larger domain, so its rail and
    /// all it is marked with stand as they are.
    #[must_use]
    pub fn on_surface(self, surface: Arc<Surface>) -> Self {
        Self {
            surface: corrected::Held::new(surface),
            ..self
        }
    }

    /// Whether the surface is marked as a blend's own net ([`Support::of_blend_net`]).
    pub(crate) const fn is_blend_net(&self) -> bool {
        self.blend_net
    }

    /// Whether the support turns across its surface's knot line `knot` of `axis` for a step
    /// whose foot starts at `at` and stays in `over`, values of the other parameter: on the
    /// span of the line holding `at`, [`scx_nurbs_surface::NurbsSurface::turns_across`].
    ///
    /// A line down the section of a blend's net ([`Support::of_blend_net`]) is asked on every
    /// span `over` meets, since a step may cross it in another span than the one it starts in.
    /// It is a turn unless on each of them it does not turn or its sides' normals are proved to differ
    /// by so little that the ball's centre, `reach` along them, moves by at most half of the
    /// tolerance traced to, `tol` (mm), from one side to the other
    /// ([`scx_nurbs_surface::NurbsSurface::line_normals_within`]). `reach` bounds how far the
    /// centre stands off the support anywhere on the step, on either side of the line;
    /// infinite where nothing does, and then nothing is proved. The pin asks no line of a
    /// blend's face (`may_kink`: only a stored B-spline's). Where the bound is not proved the
    /// line is a turn, joined as any other's.
    #[must_use]
    pub fn turns_across(
        &self,
        axis: ParamAxis,
        knot: f64,
        at: f64,
        over: [f64; 2],
        reach: f64,
        tol: f64,
    ) -> bool {
        walk::whole(self.turns_across_walked(axis, knot, at, over, (reach, tol), |_| Ok(())))
    }

    /// [`Support::turns_across`], telling `poll` what it reads of a blend's own net: each span is an
    /// item, and where a span turns, so are the points of the net's four sides, read for its normals.
    /// `poll` is asked at every 64th span, before the points where they make a batch, and at the end;
    /// it is not asked between the points.
    fn turns_across_walked<E>(
        &self,
        axis: ParamAxis,
        knot: f64,
        at: f64,
        over: [f64; 2],
        (reach, tol): (f64, f64),
        poll: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<bool, E> {
        let Surface::Nurbs(n) = self.surface() else {
            return Ok(false);
        };
        if axis == ParamAxis::U || !self.blend_net {
            return Ok(n.turns_across(axis, knot, at));
        }
        let ks = n.knots(ParamAxis::U);
        let mut walk = walk::Walk::new(poll);
        for w in spans_met(n, over).into_iter().filter_map(|on| ks.get(on)) {
            for (a, b) in w.iter().zip(w.iter().skip(1)) {
                walk.step(1)?;
                #[cfg(test)]
                seen::one();
                let mid = 0.5 * (a + b);
                if a < b && n.turns_across(axis, knot, mid) {
                    // the normals read the net's four sides for its poles
                    walk.step(2 * (n.points().nrows() + n.points().ncols()))?;
                    if n.line_normals_within(axis, knot, mid, reach, tol) != Ok(true) {
                        walk.end()?;
                        return Ok(true);
                    }
                }
            }
        }
        walk.end()?;
        Ok(false)
    }

    /// The same support led from the face rolled off by `lead` too (row `PF5145`): a link
    /// run on past both its ends is led past each by its own ([`RolledOff::on`], row
    /// `PF6113`).
    #[must_use]
    pub fn led_by(self, lead: RolledOff) -> Self {
        self.led_by_all(vec![lead])
    }

    /// [`Support::led_by`] each of `leads`, in order; none leaves the support as it is. The
    /// list is taken as it is where the support has none yet, and added to in place where the
    /// support's own is not shared, so no lead is copied.
    #[must_use]
    pub fn led_by_all(mut self, mut leads: Vec<RolledOff>) -> Self {
        if leads.is_empty() {
            return self;
        }
        match &mut self.leads {
            Some(own) => Arc::make_mut(own).append(&mut leads),
            None => self.leads = Some(Arc::new(leads)),
        }
        self
    }

    /// The same support led by `leads` alone, in place of its own. A lead changed and added
    /// behind the one it was made from ([`Support::led_by`]) would never be read: a station
    /// takes the first lead that holds there.
    #[must_use]
    pub fn led_only_by(mut self, leads: Vec<RolledOff>) -> Self {
        self.leads = (!leads.is_empty()).then(|| Arc::new(leads));
        self
    }

    /// The support led over `off` (`lead`, rolled off at every station) and over what `off`
    /// itself was led over at each: a lead for each of `off`'s, holding where that one holds
    /// ([`RolledOff::on`]), then `lead` alone where none of them does. `off`'s first lead
    /// taken for every station would be the wrong end's on a link run on past both its ends.
    #[must_use]
    pub fn led_over(self, off: &Self, lead: RolledOff) -> Self {
        let mut leads: Vec<RolledOff> = (off.leads().iter())
            .map(|earlier| RolledOff {
                on: earlier.on,
                before: Some(Arc::new(earlier.clone())),
                ..lead.clone()
            })
            .collect();
        if off.leads().iter().all(|earlier| !earlier.throughout()) {
            leads.push(lead);
        }
        self.led_by_all(leads)
    }

    /// The face rolled off before this support, where a chamfer held from the edge rolled on
    /// ([`Support::led_by`]): the first, where it is led past both its ends.
    #[must_use]
    pub fn lead(&self) -> Option<&RolledOff> {
        self.leads.as_deref().and_then(|l| l.first())
    }

    /// Every face rolled off ([`Support::led_by`]), in the order they were added: none on a
    /// support not led, one per end a link's spine runs on past (row `PF6113`).
    #[must_use]
    pub fn leads(&self) -> &[RolledOff] {
        self.leads.as_deref().map_or(&[], Vec::as_slice)
    }

    /// The face rolled off at spine parameter `t` ([`RolledOff::holds`]).
    #[must_use]
    pub fn lead_at(&self, t: f64) -> Option<&RolledOff> {
        self.leads
            .as_deref()
            .and_then(|l| l.iter().find(|l| l.holds(t)))
    }

    /// The analytic surface this support's surface stands for, where one was given
    /// ([`Support::standing_for`]).
    #[must_use]
    pub fn analytic(&self) -> Option<&Surface> {
        self.stand_in().map(StandIn::surface)
    }

    /// The analytic surface this support's surface stands for and the scope that was proved
    /// over, where one was given ([`Support::standing_for`]).
    #[must_use]
    pub fn stand_in(&self) -> Option<&StandIn> {
        self.stand_in.as_deref()
    }

    /// The surface.
    #[must_use]
    pub fn surface(&self) -> &Surface {
        self.surface.surface()
    }

    /// The shared surface.
    #[must_use]
    pub fn shared(&self) -> &Arc<Surface> {
        self.surface.surface()
    }

    /// The side the ball lies on.
    #[must_use]
    pub const fn side(&self) -> Side {
        self.side
    }

    /// The rail (in the surface's uv, by spine parameter).
    #[must_use]
    pub const fn rail(&self) -> &Curve2 {
        &self.rail
    }
}

/// A blend's size, separate from its shape (R13): the request is `(Size, Section)`.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Size {
    /// The ball's radius, the same at every station.
    Constant(Length),
    /// The distance between the two feet, the same at every station; the radius follows
    /// from the angle between the supports' normals there.
    ChordWidth(Length),
    /// How far the point whose feet are the rails stands off each support, the same at
    /// every station: a chamfer of unequal setbacks (research 80 row BL17). A
    /// [`Section::Chord`] or a [`Section::Conic`] takes it (the conic tangent to both
    /// supports at the feet, its apex where their tangents meet: the pin's two-distance
    /// fillet, row `PF1391`); no ball touches both supports, so no circle or Gⁿ section.
    Offsets([Length; 2]),
    /// A radius or chord width that varies along the spine ([`Law`], research 80 row
    /// BL17).
    Law(Law),
    /// A chamfer's setbacks, held at every station: how far back from where the supports'
    /// tangent planes at the feet meet each foot lies, along support 1 and support 2
    /// (research 80 row `BL17c`). The offsets follow the wedge between the feet's normals:
    /// with `q = m_1 . m_2` (each unit normal towards the wedge) and `s = sqrt(1 - q^2)`,
    /// `r_1 = (d_2 + d_1 q) / s` and `r_2 = (d_1 + d_2 q) / s`. Between planes they are the
    /// setbacks back from the edge, as [`Size::Offsets`] converted at the planes' wedge.
    /// Only a [`Section::Chord`] takes it.
    Setbacks([Length; 2]),
    /// A chamfer's setbacks measured from the spine (row `PF4992`, row `PF2094`'s definition
    /// on sections that change along the spine): each foot is the straight distance from the
    /// spine's point, in the station's plane, along support 1 and support 2, and the chord
    /// runs between the feet. No point stands off both supports: on a support that bends in
    /// the section the offsets that would hold these feet can fold or change sign, so the
    /// feet are solved alone. A [`Section::Chord`] or a [`Section::Conic`] takes it: the conic
    /// lies in the station's plane, tangent there to each support at its foot.
    Chords([Length; 2]),
    /// A chamfer's distance and angle, held at every station (row `PF9077`): the foot on support
    /// `on` stands `distance` from the spine's point along its face's section, as a foot of
    /// [`Size::Chords`] does, and the chord leaves it at `angle` (radians) to that section's
    /// tangent there, from the side of the edge. The other foot is where the chord meets the
    /// other support. Between planes of wedge `w` it stands `d sin a / sin(w + a)` from the edge.
    /// The supports' sides are the wedge's: the angle opens towards them. A [`Section::Chord`] or
    /// a [`Section::Conic`] between the same feet takes it, as [`Size::Chords`].
    Angled {
        /// The distance along support `on`.
        distance: Length,
        /// The chord's angle to that support's section at its foot, in `(0, pi)`.
        angle: f64,
        /// The support the distance is along and the angle is to: 0 or 1.
        on: usize,
    },
}

impl Size {
    /// The length the size states (the larger offset for [`Size::Offsets`], by its sign, a law's
    /// largest value for [`Size::Law`]). Offsets may be signed ([`Blend::new`]), so this bounds
    /// no distance: [`Size::farthest`] does.
    #[must_use]
    pub fn length(&self) -> Length {
        match *self {
            Self::Constant(l) | Self::ChordWidth(l) | Self::Angled { distance: l, .. } => l,
            Self::Offsets([a, b]) | Self::Setbacks([a, b]) | Self::Chords([a, b]) => {
                if a.mm() >= b.mm() { a } else { b }
            }
            Self::Law(ref law) => Length::from_mm(law.largest()),
        }
    }

    /// The greatest of the magnitudes of the lengths the size states: how far the point whose
    /// feet are the rails stands off either support at most, where the size holds that distance
    /// ([`Size::Constant`], [`Size::Offsets`]).
    #[must_use]
    pub fn farthest(&self) -> Length {
        let [a, b] = self.lengths().map(|l| l.mm().abs());
        Length::from_mm(a.max(b))
    }

    /// The lengths the size states: the length twice, or the two offsets.
    #[must_use]
    pub fn lengths(&self) -> [Length; 2] {
        match *self {
            Self::Constant(l) | Self::ChordWidth(l) | Self::Angled { distance: l, .. } => [l, l],
            Self::Offsets(o) | Self::Setbacks(o) | Self::Chords(o) => o,
            Self::Law(ref law) => [Length::from_mm(law.largest()); 2],
        }
    }

    /// Whether the size is a chamfer's held from the edge at every station: its two distances
    /// ([`Size::Chords`]) or its distance and angle ([`Size::Angled`]).
    #[must_use]
    pub const fn from_edge(&self) -> bool {
        matches!(self, Self::Chords(_) | Self::Angled { .. })
    }
}

/// A Gⁿ section's order of contact with its supports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SmoothOrder {
    /// Curvature-continuous.
    G2,
    /// Third order.
    G3,
    /// Fourth order.
    G4,
}

impl fmt::Display for SmoothOrder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::G2 => "curvature-continuous",
            Self::G3 => "third-order",
            Self::G4 => "fourth-order",
        })
    }
}

/// How full a Gⁿ section is between its feet.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum Fullness {
    /// The area between the section and the corner equals the circular round's (04, 11-27:
    /// the default): exactly between flat faces and along rims, whose sections square to the edge are
    /// straight. The weight is that of such a wedge, so beside a face that bends across the round the
    /// area differs. Where one bends towards the ball and none away, a blend refuses a size that it
    /// estimates more than 5 % off (issue #3382). It estimates at the sections it checks, from points
    /// on the section and the walls, with no bound proved: one near the line, or between two sections
    /// checked, can be further off. Where one bends away the section takes more than
    /// the circle, the more the larger the ball, with no limit: 7 % at a ball of a quarter of a
    /// round wall's radius standing at 120 degrees.
    #[default]
    EqualArea,
    /// The unique weight at which the symmetric planar section has zero curvature second
    /// derivative at its midpoint (`kappa''(1/2) = 0`), producing a unimodal curvature profile
    /// without the double-hump overshoot of [`Fullness::EqualArea`]. It promises no area: beside a
    /// face that bends towards the ball it can take more than the circular round, a third more at a
    /// ball of half a round wall's radius.
    Unimodal,
    /// The section's radius of curvature at its middle (parameter 1/2) is this length.
    MiddleRadius(Length),
    /// The section starts further from the edge than the circular round it stands in for, by the
    /// lead-in, and passes through the middle of that round ([`LeadIn`]).
    LeadIn(LeadIn),
    /// A section as scx up to 0.6.0 defined it, read from a record of that time ([`SavedFullness`]).
    /// Not one to ask a new round for.
    Saved(SavedFullness),
}

/// The fullness of a section defined by the rule of scx up to 0.6.0 (record formats up to 39), which
/// a body saved then keeps: evaluated, certified, moved and saved again as what it was.
///
/// That rule drops the feet's travel along the supports from the section's highest order everywhere.
/// Beside a face that bends towards the ball such a section can pass out through the face (issue
/// #3382), where a new one keeps what holds it in. Between planes, and on the rims
/// of cylinders and cones, the two are one section, and blends that differ in this alone are equal
/// there.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SavedFullness {
    /// [`Fullness::EqualArea`] then.
    EqualArea,
    /// [`Fullness::Unimodal`] then.
    Unimodal,
}

impl Fullness {
    /// The fullness whose weight the section has: its own, and for a saved one what it was then.
    #[must_use]
    pub const fn weighed(self) -> Self {
        match self {
            Self::Saved(SavedFullness::EqualArea) => Self::EqualArea,
            Self::Saved(SavedFullness::Unimodal) => Self::Unimodal,
            own => own,
        }
    }

    /// Whether the section keeps what of the feet's travel along the supports holds it between them
    /// ([`SavedFullness`]). A lead-in does not: it is asked beside straight sections only, where there
    /// is none.
    pub(crate) const fn held_in(self) -> bool {
        !matches!(self, Self::Saved(_) | Self::LeadIn(_))
    }
}

/// The length of a lead-in, `0.2..=3`: how much further from the edge a smooth section starts than
/// the circular round whose middle it touches ([`Fullness::LeadIn`]). At 1, the usual one, it
/// starts 1.91 times as far out, at 0.2 1.182 times and at 3 3.73 times ([`LeadIn::reach`]): a
/// longer one turns more gently, a shorter one needs less room.
///
/// The blend's size stays the ball whose feet are the rails, as for every section. That ball is
/// [`LeadIn::ball`] of the circle touched. Between two planes both hold exactly: where the section
/// starts, and that its middle is the circle's; so they do at a rim whose sections are straight.
/// Beside a support that bends across the round the weight is the one two planes at the feet's
/// normals would have. The section is drawn to where those planes meet, which is not the edge: it
/// misses the middle of the circular round, by more the larger the ball, and can pass outside the
/// supports' own edge. `scx_blend` refuses a lead-in there.
///
/// A second-order section's curvature climbs from each support to one peak, in the middle, between
/// planes that meet at up to a right angle or a little more. On a very open edge it has two faint
/// peaks: at 150 degrees the middle's curvature is 0.97 of the peak's at length 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeadIn(f64);

impl LeadIn {
    /// The shortest and the longest.
    pub const RANGE: [f64; 2] = [0.2, 3.0];

    /// The usual one, of length 1.
    pub const USUAL: Self = Self(1.0);

    /// The lead-in of `length`.
    ///
    /// # Errors
    ///
    /// [`SectionError::LeadInOutOfRange`] for a length outside [`LeadIn::RANGE`].
    pub fn new(length: f64) -> Result<Self, SectionError> {
        let [least, most] = Self::RANGE;
        if (least..=most).contains(&length) {
            Ok(Self(length))
        } else {
            Err(SectionError::LeadInOutOfRange { length })
        }
    }

    /// The length.
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }

    /// How many times as far from the edge the section starts as the circular round it touches:
    /// `1 + 0.91 length`.
    #[must_use]
    pub fn reach(self) -> f64 {
        section::lead_in::reach(self.0)
    }

    /// The radius of the ball whose feet are the rails of the section touching a circle of radius
    /// `touched`: the size of its blend.
    #[must_use]
    pub fn ball(self, touched: Length) -> Length {
        touched * self.reach()
    }

    /// The radius of the circle touched by the section whose rails are the feet of a ball of
    /// radius `ball` ([`LeadIn::ball`]'s inverse).
    #[must_use]
    pub fn touched(self, ball: Length) -> Length {
        Length::from_mm(ball.mm() / self.reach())
    }

    /// The second-order ([`SmoothOrder::G2`]) section between two straight sides in the plane,
    /// for a drawing or a profile: the controls and weights of a rational Bézier curve of degree 6
    /// from side `a` to side `b`, where the sides leave `corner` along `a` and `b` and the
    /// section touches the circular round of radius `touched` in its middle. In exact arithmetic it
    /// is the blend's own section between the planes standing on the sides.
    ///
    /// The controls are rounded, with no bound given on their error. Each is the corner plus its
    /// way from it, so beside a corner far from the origin a small section loses digits, down to
    /// every control in the corner.
    ///
    /// `None` where there is no corner to round: the sides less than 2e-6 radians from folding back
    /// on each other or from running straight on (an angle of just that is taken). `None` too for a
    /// radius that is not positive and finite, a corner that is not finite, and a control past the
    /// largest finite number.
    #[must_use]
    pub fn between(
        self,
        corner: Point2,
        sides: [UnitVec2; 2],
        touched: Length,
    ) -> Option<[(Point2, f64); 7]> {
        section::lead_in::between(self.0, corner, sides, touched.mm())
    }
}

/// A conic section's shape factor, `0 < rho < 1` (`1/2` a parabola, `√2 - 1` the circle
/// at a square edge).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rho(f64);

impl Rho {
    /// The factor `rho`.
    ///
    /// # Errors
    ///
    /// [`SectionError::RhoOutOfRange`] unless `0 < rho < 1`.
    pub fn new(rho: f64) -> Result<Self, SectionError> {
        if rho > 0.0 && rho < 1.0 {
            Ok(Self(rho))
        } else {
            Err(SectionError::RhoOutOfRange { rho })
        }
    }

    /// The factor.
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

/// The blend's cross-section between its feet (04, 11-27): data from the request to the
/// record (R13). Its generator is row BL2.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Section {
    /// The straight chord between the feet.
    Chord,
    /// The ball's circular arc.
    Circle,
    /// A Gⁿ section.
    Smooth {
        /// Its order of contact.
        order: SmoothOrder,
        /// How full it is.
        fullness: Fullness,
    },
    /// A conic tangent to both supports.
    Conic(Rho),
}

impl Section {
    /// The section with its [`Fullness::weighed`].
    const fn weighed(self) -> Self {
        match self {
            Self::Smooth { order, fullness } => Self::Smooth {
                order,
                fullness: fullness.weighed(),
            },
            own => own,
        }
    }
}

impl fmt::Display for Section {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Chord => f.write_str("chord"),
            Self::Circle => f.write_str("circle"),
            Self::Smooth { order, .. } => write!(f, "{order} smooth"),
            Self::Conic(_) => f.write_str("conic"),
        }
    }
}

/// The blend definition (module docs): immutable data with no cache (R15).
#[derive(Debug, Clone)]
pub struct Blend {
    supports: [Support; 2],
    spine: Spine,
    /// The spine's ends with no speed (row `PF1246`), read once from its structure.
    leads: [Option<Lead>; 2],
    size: Size,
    section: Section,
    /// At which ends of its link, the lower then the upper along the spine, the faces turn
    /// tangent ([`Blend::narrowing_to`]).
    narrows: [bool; 2],
    /// Which way each section leaves the edge into its face ([`Blend::opening`]).
    opens: Opens,
    /// Whether its net keeps every crease its spine gives it ([`Blend::keeping_creases`]).
    creases: KeepCreases,
    /// Where a support was cut to one piece at a knot line ([`Blend::piece`]), the supports
    /// before the first cut and each line cut since: a cut end is no end of the surface, so a
    /// march whose step turns back across one goes on on the whole supports
    /// ([`Blend::turned_back`], row PF2589).
    uncut: Option<Arc<Uncut>>,
    /// The edge one side of the round is held on ([`Blend::with_hold_line`]).
    hold_line: Option<Arc<HoldLine>>,
}

/// Equal data, and between planes and on rims also a saved smooth section and the new one of its
/// fullness: one surface there ([`SavedFullness`]).
impl PartialEq for Blend {
    fn eq(&self, other: &Self) -> bool {
        let Self {
            supports,
            spine,
            leads,
            size,
            section,
            narrows,
            opens,
            creases,
            uncut,
            hold_line,
        } = self;
        let sections = *section == other.section
            || section.weighed() == other.section.weighed() && exact::straight_across(self);
        sections
            && *narrows == other.narrows
            && *size == other.size
            && *spine == other.spine
            && *leads == other.leads
            && *supports == other.supports
            && *opens == other.opens
            && *creases == other.creases
            && *uncut == other.uncut
            && *hold_line == other.hold_line
    }
}

/// Per support, whether the section runs into the face along the face's natural normal crossed
/// with the spine's heading (`true`) or against it, and the spine parameters it was read for
/// ([`Blend::opening`]); a side is `None` where it is not known. What the trace hands its
/// stations, not part of the definition: a blend read back has none, and equals the one it was
/// stored from.
#[derive(Clone, Copy, Default)]
struct Opens {
    into: [Option<bool>; 2],
    over: [f64; 2],
}

/// The same text for every one, as every one is equal: no part of the definition.
impl fmt::Debug for Opens {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("Opens")
    }
}

impl PartialEq for Opens {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// Whether a held chamfer's net keeps the creases its spine's knots give it
/// ([`Blend::keeping_creases`]). As [`Opens`], what the caller hands the net's build and not part of the
/// definition: a blend read back has none, and equals the one it was stored from.
#[derive(Clone, Copy, Default)]
struct KeepCreases(bool);

/// The same text for every one, as every one is equal: no part of the definition.
impl fmt::Debug for KeepCreases {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("KeepCreases")
    }
}

impl PartialEq for KeepCreases {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// The whole supports of a blend cut to pieces at knot lines ([`Blend::piece`]), and each
/// line cut with whether the piece kept is the one below it.
#[derive(Debug, Clone, PartialEq)]
struct Uncut {
    supports: [Support; 2],
    cuts: Vec<(KnotLine, bool)>,
}

/// How near a support, of the larger offset, the point of a conic's two offsets counts as on
/// it: a cutoff on conditioning, not a fold. The conic's tangent at a foot is read square to
/// the direction from that point, which is off by about 1e-15 over this ratio; at zero there is
/// no such direction, though the feet and the conic are well defined.
const ON_SUPPORT: f64 = 1e-6;

/// Whether a conic can be built from its two signed `offsets` ([`Size::Offsets`]): both finite,
/// one above zero, and the point they are of clear of both supports, on either side
/// (a conic's tangents are read from it). The one test of [`Blend::new`] and of a size's
/// reading at the wedge.
#[must_use]
pub fn conic_offsets_hold(offsets: [f64; 2]) -> bool {
    let larger = offsets[0].max(offsets[1]);
    larger > 0.0
        && offsets
            .iter()
            .all(|r| r.is_finite() && r.abs() > ON_SUPPORT * larger)
}

impl Blend {
    /// The blend between `supports`, its stations in the planes square to `spine`, of
    /// `size` and `section`.
    ///
    /// # Errors
    ///
    /// [`BlendError::SizeNotPositive`] for a size that is not finite and above zero, and
    /// [`BlendError::OffsetsNeedChord`] for [`Size::Offsets`] with a section other than a
    /// chord or a conic, [`Size::Chords`] and [`Size::Angled`] alike, or [`Size::Setbacks`] with a
    /// section other than a chord.
    pub fn new(
        supports: [Support; 2],
        spine: impl Into<Spine>,
        size: Size,
        section: Section,
    ) -> Result<Self, BlendError> {
        let spine = spine.into();
        // a chord's offsets may be signed (row `PF1864`, the pin's #25564): the point whose
        // feet are the rails stands outside the wedge, or on a support, while its feet stay
        // apart on their supports; its larger offset is positive. A conic's may too (the pin's
        // #31223), its apex where the tangents at the feet meet whichever side the point lies;
        // on a support ([`conic_offsets_hold`]) the point gives that foot no normal. Every other size
        // stands off both supports.
        let conic = matches!(section, Section::Conic(_));
        let signed = matches!(size, Size::Offsets(_)) && (conic || section == Section::Chord);
        if conic && signed && !conic_offsets_hold(size.lengths().map(Length::mm)) {
            let [a, b] = size.lengths();
            let nearer = if a.mm().abs() <= b.mm().abs() { a } else { b };
            return Err(BlendError::SizeNotPositive { size: nearer });
        }
        for l in size.lengths() {
            let ok = l.mm().is_finite() && (signed || l.mm() > 0.0);
            if !ok {
                return Err(BlendError::SizeNotPositive { size: l });
            }
        }
        if let Size::Angled { angle, on, .. } = size
            && !(angle > 0.0 && angle < core::f64::consts::PI && on < 2)
        {
            return Err(BlendError::AngleOutOfRange { angle, on });
        }
        let larger_positive = size.length().mm() > 0.0;
        if signed && !larger_positive {
            return Err(BlendError::SizeNotPositive {
                size: size.length(),
            });
        }
        // a conic between two offsets' feet is the pin's two-distance fillet (row `PF1391`):
        // tangent to each support at its foot, so it needs no ball, nor does one between feet held
        // from the edge; held setbacks keep the chord alone (the pin builds the conic only where
        // the wedge is the same all along)
        let takes = match size {
            Size::Offsets(_) | Size::Chords(_) | Size::Angled { .. } => {
                matches!(section, Section::Chord | Section::Conic(_))
            }
            Size::Setbacks(_) => section == Section::Chord,
            _ => true,
        };
        if !takes {
            return Err(BlendError::OffsetsNeedChord { section });
        }
        // a varying rolling ball's round is its balls' envelope: a circle section is the
        // circle each ball touches it along (row `PF1092`, the pin's touch circle), a chord
        // the same line as the cross-section round's
        if let Size::Law(law) = &size
            && law.round() == LawRound::RollingBall
            && law.varies()
            && spine
                .single()
                .is_none_or(|c| exact::law_cone(&supports, c, law, section).is_none())
            && !matches!(section, Section::Circle | Section::Chord)
        {
            return Err(BlendError::RollingBallLaw);
        }
        let mut blend = Self {
            supports,
            leads: lead::leads(&spine),
            spine,
            size,
            section,
            narrows: [false; 2],
            opens: Opens::default(),
            creases: KeepCreases::default(),
            uncut: None,
            hold_line: None,
        };
        // one wall for every proof of this blend (row PF6407): the corrected one where a varying
        // ball's fold test may cross its lines, else the stored one. Nothing proved of a
        // constant size crosses a line, and widening its supports for it would loosen the net's
        // higher orders on short knot spans
        let varying = blend.touches();
        blend.supports = blend.supports.map(|s| s.reading_corrected(varying));
        Ok(blend)
    }

    /// This blend on `supports`, one of them cut to a piece of its own ([`Blend::piece`]): what
    /// [`Blend::new`] makes of them, its checks and the spine's ends read once for the whole blend,
    /// and a wall corrected once for all its pieces' other support.
    fn with_piece(&self, supports: [Support; 2], uncut: Uncut) -> Self {
        Self {
            supports,
            spine: self.spine.clone(),
            leads: self.leads.clone(),
            size: self.size.clone(),
            section: self.section,
            narrows: [false; 2],
            opens: Opens::default(),
            creases: self.creases,
            uncut: Some(Arc::new(uncut)),
            hold_line: None,
        }
    }

    /// Works out the corrected net ([`corrected::Held`]) of each support that has one to read and has
    /// not got it yet: `pay` is asked for each of the net's points before it is read, and for those
    /// after each line put straight, batch by batch. What it answers ends the work.
    fn corrected_paid<E>(&self, pay: &mut dyn FnMut(usize) -> Result<(), E>) -> Result<(), E> {
        self.supports
            .iter()
            .try_for_each(|s| s.surface.correct(pay))
    }

    /// The blend with every support's leads on the side of their seams the spine's point lies on
    /// over the spine parameters `range` ([`RolledOff::fin`] is set, what it was is not read): the
    /// definition a record of before the side was stored was written under, whose section ran on
    /// across a seam away from the spine's point (rows `PF5695`, `PF6768`). Read where that point
    /// stands farthest from the seam, and where it is on the seam throughout from the recorded
    /// foot, which lies past the seam: every record that was written has an answer. The net of
    /// such a blend is sampled ([`Blend::held_along`]), so its face owes its sections whichever
    /// station read the side.
    #[must_use]
    pub fn with_lead_sides(&self, range: [f64; 2]) -> Self {
        let mut out = self.clone();
        for (k, support) in out.supports.iter_mut().enumerate() {
            let leads = support
                .leads()
                .iter()
                .map(|lead| RolledOff {
                    fin: station::lead_side(self, k, lead, range),
                    ..lead.clone()
                })
                .collect();
            *support = support.clone().led_only_by(leads);
        }
        out
    }

    /// This blend on a link whose faces turn tangent at the ends named, the lower then the
    /// upper along the spine: a chamfer held from the edge ([`Size::Chords`]) narrows into such
    /// an end and closes there (row `PF5703`, ruling D75). On every other link it stands its
    /// whole distances at every station (rulings D59 and D70), and one too large for its wedge
    /// is refused ([`Blend::chord_crosses`]), never narrowed. The caller reads the ends off
    /// the faces before it traces anything, never off a distance that did not fit.
    ///
    /// Only [`Size::Chords`] on a [`Section::Chord`] narrows: the limit is where the chord touches a
    /// face. A distance and angle ([`Size::Angled`]) is held throughout,
    /// and it and every other size name no end here, whatever `ends` says.
    #[must_use]
    pub const fn narrowing_to(mut self, ends: [bool; 2]) -> Self {
        let narrows = matches!(
            (&self.size, self.section),
            (Size::Chords(_), Section::Chord)
        );
        self.narrows = [narrows && ends[0], narrows && ends[1]];
        self
    }

    /// The ends [`Blend::narrowing_to`] named.
    #[must_use]
    pub const fn narrows(&self) -> [bool; 2] {
        self.narrows
    }

    /// This blend with the way its sections leave the edge known (row `PF1992`): over the spine
    /// parameters `over`, the edge's own, `into` are the directions from the edge into its two
    /// faces at the spine's parameter `t`, and `normals` the faces' natural normals there, both
    /// in the supports' order. A chamfer held from the edge has a second root behind both faces,
    /// each foot at its distance on the face's surface run on past the edge; its chord may be
    /// clear of both surfaces there, on the side the body's edge does not open to, so no
    /// clearance tells the two apart. A station whose section leaves the edge away from its face
    /// is refused, whatever the start it was found from. Each face lies on one side of its edge
    /// all along, so one reading holds over the edge. A blend of any other size is as it was.
    #[must_use]
    pub fn opening(mut self, t: f64, into: [Vec3; 2], normals: [Vec3; 2], over: [f64; 2]) -> Self {
        if !self.size.from_edge() {
            return self;
        }
        let d = station::heading_at(&self, t);
        let side = |n: Vec3, i: Vec3| {
            let along = n.cross(d).dot(i);
            (along != 0.0 && along.is_finite()).then_some(along > 0.0)
        };
        let ([n0, n1], [i0, i1]) = (normals, into);
        self.opens = Opens {
            into: [side(n0, i0), side(n1, i1)],
            over: [over[0].min(over[1]), over[0].max(over[1])],
        };
        self
    }

    /// This blend with a net that keeps the crease at every knot of its spine, where a chamfer
    /// held from its edge would bend over a small one (row `PF7141`), in every net built of it
    /// and every edit of one. For the two chamfers of a closing groove on a host, which are parts
    /// to be united: where they cross nearly along one plane, the crossing is certified face by
    /// face, and not over one face of the whole turn (row `PF6109`).
    #[must_use]
    pub const fn keeping_creases(mut self) -> Self {
        self.creases = KeepCreases(true);
        self
    }

    /// Whether [`Blend::keeping_creases`] was asked.
    #[must_use]
    pub const fn keeps_creases(&self) -> bool {
        self.creases.0
    }

    /// This blend narrowing at the ends `other` does ([`Blend::narrowing_to`]), opening as it
    /// does ([`Blend::opening`]) and keeping creases as it does ([`Blend::keeping_creases`]), `other`
    /// the blend of the same edge it was made from. A support now on another face, with no lead over
    /// the edge's own, has its way unknown: that face's normal may be turned the other way.
    #[must_use]
    pub fn narrowing_as(self, other: &Self) -> Self {
        let mut out = self.narrowing_to(other.narrows);
        out.opens = other.opens;
        out.creases = other.creases;
        let pairs = out.supports.iter().zip(&other.supports);
        for (way, (s, o)) in out.opens.into.iter_mut().zip(pairs) {
            if s.leads().is_empty() && !core::ptr::eq(s.surface(), o.surface()) {
                *way = None;
            }
        }
        out
    }

    /// The step into the run from `t`, where an end this blend narrows into
    /// ([`Blend::narrowing_to`]) is nearer to `t` than `step`: signed, away from the nearer such
    /// end, at most `step`, and at most 0.4 of the way to the other end, so that `t` moved by it once
    /// and twice is inside the run, short of that end too. `None` where no such end is near, where `t` is not strictly inside
    /// the run, or where the edge's own range is not known ([`Blend::opening`] gives it; one of no
    /// width is none).
    fn step_off_narrow_end(&self, t: f64, step: f64) -> Option<f64> {
        let [lo, hi] = self.opens.over;
        if !(lo < t && t < hi) {
            return None;
        }
        let near = |e: f64, narrows: bool| narrows && (t - e).abs() < step;
        let up = match (near(lo, self.narrows[0]), near(hi, self.narrows[1])) {
            (true, true) => t - lo <= hi - t,
            (true, false) => true,
            (false, true) => false,
            (false, false) => return None,
        };
        let far = if up { hi } else { lo };
        Some((0.4 * (far - t)).clamp(-step, step))
    }

    /// The way each section runs into its face at the spine's parameter `t`
    /// ([`Blend::opening`]).
    fn opens_at(&self, t: f64) -> [Option<bool>; 2] {
        let [lo, hi] = self.opens.over;
        if lo <= t && t <= hi {
            self.opens.into
        } else {
            [None; 2]
        }
    }

    /// The lengths of a chamfer held from the edge along its two faces' sections at the station
    /// at `t`, its feet at `uv`; `None` for any other size, or where a section does not read.
    #[must_use]
    pub fn held_lengths_at(&self, t: f64, uv: [Point2; 2]) -> Option<[f64; 2]> {
        self.size
            .from_edge()
            .then(|| station::lengths_at(self, t, uv))
            .flatten()
    }

    /// Whether the chamfer held from the edge is narrower at the station at `t`, its feet at
    /// `uv`, than its distances by more than `tol`: limited by its wedge near an end its faces
    /// turn tangent at ([`Blend::narrowing_to`]).
    #[must_use]
    pub fn narrowed(&self, t: f64, uv: [Point2; 2], tol: f64) -> bool {
        self.narrows != [false; 2] && station::short_of_asks(self, t, uv, tol)
    }

    /// This blend on its whole supports where it is a piece cut at a knot line
    /// ([`Blend::piece`]) and the feet `to` lie strictly across a cut line from the piece, on
    /// the side it was cut away from; `None` otherwise.
    ///
    /// The cut piece ends at the line, and past a domain's end a support is its end piece's
    /// polynomial continued (research 80 `BL8n` decision 1), so a rail that turns back across
    /// the line on the cut piece runs on that polynomial, not the surface: no knot line is
    /// met there to stop it. On a six-section loft's wall whose sections' knots were unified,
    /// a foot round's rail dipped into a cluster of knots 1e-5 apart and back out, and ran on
    /// to the closing vertex up to 0.17 mm off its support (row PF2589). On the whole supports
    /// the line is met again as a knot line. A march stays on the piece while its steps keep
    /// to the piece's side: there a step that starts beside the line it has just crossed is
    /// read on the piece's polynomial, which the whole surface's piece test would refuse for a
    /// box that reaches over the line.
    #[must_use]
    pub fn turned_back(&self, to: [Point2; 2]) -> Option<Self> {
        let uncut = self.uncut.as_deref()?;
        let back = uncut.cuts.iter().any(|&(line, below)| {
            let Some(p) = to.get(line.support) else {
                return false;
            };
            let x = match line.axis {
                ParamAxis::U => p.x,
                ParamAxis::V => p.y,
            };
            if below { x > line.knot } else { x < line.knot }
        });
        back.then(|| Self {
            supports: uncut.supports.clone(),
            uncut: None,
            ..self.clone()
        })
    }

    /// The two supports.
    #[must_use]
    pub const fn supports(&self) -> &[Support; 2] {
        &self.supports
    }

    /// The two supports before any cut at a knot line ([`Blend::turned_back`]); the supports
    /// themselves where none is cut.
    #[must_use]
    pub fn whole_supports(&self) -> &[Support; 2] {
        self.uncut
            .as_deref()
            .map_or(&self.supports, |u| &u.supports)
    }

    /// This blend on its whole supports ([`Blend::whole_supports`]).
    #[must_use]
    pub fn whole(&self) -> Self {
        Self {
            supports: self.whole_supports().clone(),
            uncut: None,
            ..self.clone()
        }
    }

    /// The spine: the link's own curve, run on past a joint along the next link's where the
    /// chain's spines are joined ([`Spine`], row `PF2406`).
    #[must_use]
    pub const fn spine(&self) -> &Spine {
        &self.spine
    }

    /// The spine's end with no speed whose span holds `t` ([`Lead`], row `PF1246`).
    #[must_use]
    pub fn lead_at(&self, t: f64) -> Option<&Lead> {
        self.leads.iter().flatten().find(|l| l.holds(t))
    }

    /// The spine's end with no speed whose span holds all of `ts`.
    #[must_use]
    pub fn lead_over(&self, ts: Ivl) -> Option<&Lead> {
        self.leads
            .iter()
            .flatten()
            .find(|l| l.holds(ts.lo) && l.holds(ts.hi))
    }

    /// The size.
    #[must_use]
    pub const fn size(&self) -> &Size {
        &self.size
    }

    /// Whether it is a chamfer held from the edge ([`Size::Chords`], row `PF5145`, ruling
    /// D59) whose section is no one straight line: a support that is no plane, or a foot
    /// rolled off another face across a seam ([`Support::lead`]). Each foot stands its
    /// distance along the section, a length read by quadrature with no enclosure, and the
    /// station's series holds those lengths still along the spine, so a certified net's
    /// rows leave the feet by more than its bound (row `PF5550`: 30 times it on the toilet
    /// rim's round link, 12 times on a leaning wall's top link between two planes whose
    /// foot rolls off the round). Every net of it is the sampled fit
    /// ([`Blend::to_nurbs`]); between two planes, with no seam, each foot's distance is
    /// a straight line's and the series is exact. A conic between such feet is always the fit.
    #[must_use]
    pub fn held_along(&self) -> bool {
        let plane = |s: &Surface| matches!(s, Surface::Plane(_));
        self.size.from_edge()
            && (self.section != Section::Chord
                || self
                    .supports
                    .iter()
                    .any(|s| !plane(s.surface()) || s.lead().is_some()))
    }

    /// The distance of the chamfer held from the edge whose foot on support `k` is `p`, that
    /// support's point at `uv`: the length along the support's section from the edge to `p`, in
    /// the plane square to the edge through `p` (row `PF1992`, ruling D59). `over` is the span
    /// of the spine its station is looked for from, `past` how far before and after that it may be
    /// found. Whatever the blend's own size. `None` where no station there has `p` in its plane or the section has no length to it. A length
    /// read by quadrature, with no enclosure.
    #[must_use]
    pub fn held_to(
        &self,
        k: usize,
        p: Point3,
        uv: Point2,
        over: [f64; 2],
        past: [f64; 2],
    ) -> Option<f64> {
        station::held_to(self, k, p, uv, (over, past))
    }

    /// Whether its size is a law read along its edge's arc length ([`Law::arc_length`], row
    /// `PF5833`): the map from the edge's parameter to its length is the pin's sampled table
    /// ([`ArcLengthMap`]), so every net of it owes [`scx_num::cert::Owed::LawArcLength`].
    #[must_use]
    pub fn law_along(&self) -> bool {
        matches!(&self.size, Size::Law(law) if law.arc_length().is_some())
    }

    /// Whether its size is a law that is zero at an end ([`Law::zero_end`]): the section
    /// there is one point.
    fn vanishes(&self) -> bool {
        matches!(&self.size, Size::Law(law) if law.zero_end())
    }

    /// Whether its section is the circle each ball touches the balls' envelope along, not
    /// the great circle through the feet: a circle section of a varying rolling-ball law
    /// (row `PF1092`; the pin's `evaluate_definition`, n = 1). The circle lies in the plane
    /// square to the centre's tangent `m'` through the feet, about `m + ((f - m) . m' / m' .
    /// m') m'`, which is `m` where the radius does not vary.
    pub(crate) fn touches(&self) -> bool {
        self.section == Section::Circle
            && matches!(&self.size, Size::Law(law)
                if law.round() == LawRound::RollingBall && law.varies())
    }

    /// The section.
    #[must_use]
    pub const fn section(&self) -> Section {
        self.section
    }

    /// The station at spine parameter `t` (module docs), from `cache` where it holds the
    /// station at this `t` of this blend, else solved and kept there.
    ///
    /// # Errors
    ///
    /// [`StationError::ParamNotFinite`] for `t` not finite, [`StationError::NoFoot`] where a
    /// support has no normal at its foot's iterate (a pole, an apex, a support with no
    /// enclosure), and [`StationError::Undecided`] where Newton's iterate is not proved to
    /// be a root by Krawczyk's test.
    pub fn station_in<'b>(
        &'b self,
        t: f64,
        cache: &mut StationCache<'b>,
    ) -> Result<Station, StationError> {
        if let Some(s) = cache.get(self, t) {
            return Ok(s);
        }
        let s = station::solve(self, t)?;
        cache.put(self, s);
        Ok(s)
    }
}

/// The feet and the centre of a ball at a spine parameter as Newton leaves them: a
/// [`Station`]'s values without its proof, for a caller that samples
/// ([`Blend::feet_from`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FeetNear {
    /// The spine parameter.
    pub t: f64,
    /// The feet's parameters on the two supports.
    pub uv: [Point2; 2],
    /// The feet.
    pub feet: [Point3; 2],
    /// The ball's centre.
    pub centre: Point3,
    /// How far the centre stands off each support, as [`Station::offsets`]: the radius twice
    /// for a ball, the two offsets for [`Size::Offsets`].
    pub offsets: [f64; 2],
    /// How far the feet are off a station, in the model's unit whatever the spine's speed: the
    /// largest of how far apart the two offset points are along an axis and how far the first is
    /// off the station's plane (row `PF7364`); for [`Size::Chords`], of each foot's distance off
    /// that plane and off its held distance from the spine. 0 at a station.
    pub residual: f64,
}

/// A certified station: the feet on the two supports and the ball's centre at a spine
/// parameter, with the box proved to hold the exact feet's parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    t: f64,
    uv: [Point2; 2],
    feet: [Point3; 2],
    centre: Point3,
    radius: f64,
    offsets: [f64; 2],
    proved: [Ivl; 4],
    bound: f64,
    residual: f64,
}

impl Station {
    /// The spine parameter.
    #[must_use]
    pub const fn t(&self) -> f64 {
        self.t
    }

    /// The feet's parameters on the two supports.
    #[must_use]
    pub const fn uv(&self) -> [Point2; 2] {
        self.uv
    }

    /// The feet.
    #[must_use]
    pub const fn feet(&self) -> [Point3; 2] {
        self.feet
    }

    /// The ball's centre.
    #[must_use]
    pub const fn centre(&self) -> Point3 {
        self.centre
    }

    /// The ball's radius (the size for [`Size::Constant`]); for [`Size::Offsets`], support
    /// 0's offset.
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// How far [`Station::centre`] stands off each support: the radius twice for a ball,
    /// the two offsets for [`Size::Offsets`].
    #[must_use]
    pub const fn offsets(&self) -> [f64; 2] {
        self.offsets
    }

    /// The box `[u1, v1, u2, v2]` proved to hold the exact feet's parameters, the only root
    /// of the station's system in the box Krawczyk's test ran on.
    #[must_use]
    pub const fn proved(&self) -> [Ivl; 4] {
        self.proved
    }

    /// A certified upper bound on how far [`Station::centre`] and each of
    /// [`Station::feet`] lie from the exact ones (R16).
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// Its values as Newton left them, without the proof ([`Blend::feet_from`] from the same
    /// start gives the same): for a caller that judges a section in `f64` (row `PF2500`).
    #[must_use]
    pub const fn near(&self) -> FeetNear {
        FeetNear {
            t: self.t,
            uv: self.uv,
            feet: self.feet,
            centre: self.centre,
            offsets: self.offsets,
            residual: self.residual,
        }
    }
}

/// How many stations a [`StationCache`] keeps.
const SLOTS: usize = 4;

/// The last few stations of one blend: owned by the caller, local to one trace or one
/// corner build, and dropped with it (R15). It answers only for the blend it was last used
/// with (the same value, not an equal clone); another blend empties it.
#[derive(Debug, Clone, Default)]
pub struct StationCache<'b> {
    owner: Option<&'b Blend>,
    slots: [Option<Station>; SLOTS],
    next: usize,
}

impl<'b> StationCache<'b> {
    /// How many stations it keeps (the pin's memo of four).
    pub const SLOTS: usize = SLOTS;

    /// An empty cache.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    fn get(&mut self, blend: &'b Blend, t: f64) -> Option<Station> {
        if !self.owner.is_some_and(|o| core::ptr::eq(o, blend)) {
            *self = Self {
                owner: Some(blend),
                ..Self::default()
            };
            return None;
        }
        self.slots
            .iter()
            .flatten()
            .find(|s| s.t.to_bits() == t.to_bits())
            .copied()
    }

    fn put(&mut self, blend: &'b Blend, s: Station) {
        self.owner = Some(blend);
        if let Some(slot) = self.slots.get_mut(self.next) {
            *slot = Some(s);
        }
        self.next = (self.next + 1) % SLOTS;
    }
}

/// Why a blend cannot be built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BlendError {
    /// The size is not finite and above zero.
    SizeNotPositive {
        /// The length given.
        size: Length,
    },
    /// A [`Size::Angled`] whose angle is not between 0 and pi, or whose support is not 0 or 1.
    AngleOutOfRange {
        /// The angle given, radians.
        angle: f64,
        /// The support given.
        on: usize,
    },
    /// [`Size::Offsets`], [`Size::Chords`] or [`Size::Angled`] was asked with a section other than
    /// [`Section::Chord`] or [`Section::Conic`], or [`Size::Setbacks`] with one other than
    /// [`Section::Chord`].
    OffsetsNeedChord {
        /// The section asked.
        section: Section,
    },
    /// A [`Size::Law`] that varies and asks for [`LawRound::RollingBall`] with a section
    /// other than a circle or a chord, where the envelope of the balls is not the cone of a
    /// linear radius law between two planes (research 80 rows `BL56b`, `BL56c`, `PF1092`;
    /// [`law`] module docs).
    RollingBallLaw,
    /// A rolling ball of varying radius whose balls fold over one another over the edge
    /// (row `PF1092`, the pin's `BallsFold`, `ball_regular`): a touch circle's arc is not
    /// progressive, so the envelope folds back on itself ([`Blend::balls_fold`]).
    BallsFold {
        /// The ball's radius where they start to fold.
        radius: f64,
    },
    /// Whether a rolling ball of varying radius's balls fold is not decided (row `PF7169`): no
    /// station read folds, but a span is not proved free of a fold ([`Folding::Undecided`]).
    /// It says nothing of the size.
    FoldUndecided {
        /// The ball's radius there.
        radius: f64,
    },
    /// A spine's pieces as read do not make a spine ([`Spine::from_pieces`], row `PF2406`):
    /// joints out of order, or a scale zero or not finite.
    Spine {
        /// Why.
        cause: JoinError,
    },
    /// The edge a round is to be held on does not fit the blend ([`Blend::with_hold_line`]).
    HoldLine(HoldLineError),
}

impl BlendError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::SizeNotPositive { .. }
            | Self::AngleOutOfRange { .. }
            | Self::OffsetsNeedChord { .. }
            | Self::BallsFold { .. }
            | Self::FoldUndecided { .. }
            | Self::Spine { .. } => ErrorKind::Refused,
            Self::HoldLine(e) => e.kind(),
            Self::RollingBallLaw => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::SizeNotPositive { .. } => "blend_size_not_positive",
            Self::AngleOutOfRange { .. } => "blend_angle_out_of_range",
            Self::OffsetsNeedChord { .. } => "blend_offsets_need_chord",
            Self::RollingBallLaw => "blend_rolling_ball_law",
            Self::BallsFold { .. } => "blend_balls_fold",
            Self::FoldUndecided { .. } => "blend_fold_undecided",
            Self::Spine { .. } => "blend_spine",
            Self::HoldLine(e) => e.name(),
        }
    }
}

impl fmt::Display for BlendError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SizeNotPositive { size } => {
                write!(
                    f,
                    "the blend's size {} mm is not finite and above zero",
                    size.mm()
                )
            }
            Self::AngleOutOfRange { angle, on } => {
                write!(
                    f,
                    "a chamfer's angle of {angle} radians to support {on} is not between 0 and pi \
                     on support 0 or 1"
                )
            }
            Self::OffsetsNeedChord { section } => {
                write!(
                    f,
                    "a blend of two offsets takes a chord or conic section, not a {section} section"
                )
            }
            Self::BallsFold { radius } => write!(
                f,
                "the round's balls fold over one another where its radius is {radius}"
            ),
            Self::FoldUndecided { radius } => write!(
                f,
                "it is not decided whether the round's balls fold over one another where its \
                 radius is {radius}"
            ),
            Self::Spine { cause } => write!(f, "the blend's spine pieces do not join: {cause}"),
            Self::HoldLine(e) => write!(f, "the round is not held on that edge: {e}"),
            Self::RollingBallLaw => write!(
                f,
                "a varying law's rolling-ball round (the envelope of the balls) takes a \
                 circle or chord section, but where it is the cone of a linear radius law \
                 between two planes"
            ),
        }
    }
}

impl std::error::Error for BlendError {}

/// Why a section cannot be built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SectionError {
    /// A conic's `rho` is not inside `(0, 1)`.
    RhoOutOfRange {
        /// The value given.
        rho: f64,
    },
    /// A lead-in's length is outside [`LeadIn::RANGE`].
    LeadInOutOfRange {
        /// The length given.
        length: f64,
    },
    /// The radii to the feet coincide or are opposite: no wedge, no apex.
    NoWedge {
        /// The cosine of the angle between the radii.
        cos: f64,
    },
    /// The equal-area weight is not proved (no bracket, an integral past its cells, or the
    /// interval Newton step not contracting).
    WeightUndecided {
        /// The section's order.
        order: SmoothOrder,
        /// Half the angle between the radii.
        half_angle: f64,
    },
    /// No weight gives this middle radius on the side where it falls as the weight rises (it is
    /// not finite and above zero, or outside the range the section's weights reach there).
    MiddleRadiusUnreachable {
        /// The radius asked for.
        radius: Length,
    },
    /// The search for the weight of this middle radius ended before it was told whether there is
    /// one: beside a least radius closer to it than the search tells apart, or at the last span
    /// of weights it looks at.
    MiddleRadiusUndecided {
        /// The radius asked for.
        radius: Length,
    },
    /// A support's jet at its foot is missing or not finite (`Some(support)`), or the
    /// station's Jacobian is singular (`None`).
    NoJet {
        /// Which support, 0 or 1.
        support: Option<usize>,
    },
    /// A control point is not finite.
    NotFinite,
}

impl SectionError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::RhoOutOfRange { .. }
            | Self::LeadInOutOfRange { .. }
            | Self::MiddleRadiusUnreachable { .. } => ErrorKind::Refused,
            Self::NoWedge { .. }
            | Self::WeightUndecided { .. }
            | Self::MiddleRadiusUndecided { .. }
            | Self::NoJet { .. }
            | Self::NotFinite => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::RhoOutOfRange { .. } => "section_rho_out_of_range",
            Self::LeadInOutOfRange { .. } => "section_lead_in_out_of_range",
            Self::NoWedge { .. } => "section_no_wedge",
            Self::WeightUndecided { .. } => "section_weight_undecided",
            Self::MiddleRadiusUnreachable { .. } => "section_middle_radius_unreachable",
            Self::MiddleRadiusUndecided { .. } => "section_middle_radius_undecided",
            Self::NoJet { .. } => "section_no_jet",
            Self::NotFinite => "section_not_finite",
        }
    }
}

impl fmt::Display for SectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RhoOutOfRange { rho } => write!(f, "the conic's rho {rho} is not inside (0, 1)"),
            Self::LeadInOutOfRange { length } => {
                let [least, most] = LeadIn::RANGE;
                write!(f, "the lead-in {length} is not between {least} and {most}")
            }
            Self::NoWedge { cos } => {
                write!(f, "the radii to the feet make no wedge (cosine {cos})")
            }
            Self::WeightUndecided { order, half_angle } => write!(
                f,
                "the {order} equal-area weight at half angle {half_angle} is not proved"
            ),
            Self::MiddleRadiusUnreachable { radius } => {
                write!(f, "no weight gives the middle radius {} mm", radius.mm())
            }
            Self::MiddleRadiusUndecided { radius } => write!(
                f,
                "whether a weight gives the middle radius {} mm is not told",
                radius.mm()
            ),
            Self::NoJet { support: Some(s) } => {
                write!(f, "support {s}'s jet at its foot is missing or not finite")
            }
            Self::NoJet { support: None } => {
                write!(f, "the station's Jacobian is singular")
            }
            Self::NotFinite => write!(f, "a control point of the section is not finite"),
        }
    }
}

impl std::error::Error for SectionError {}

/// Why a station is not given.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum StationError {
    /// The spine parameter is not finite.
    ParamNotFinite {
        /// The parameter given.
        t: f64,
    },
    /// A support has no normal (or no enclosure) at its foot's iterate.
    NoFoot {
        /// The spine parameter.
        t: f64,
        /// Which support, 0 or 1.
        support: usize,
    },
    /// A chamfer held from the edge has no length along support `support`'s section from the
    /// spine to the foot at Newton's iterate (row `PF5145`): the section's solve failed, or a
    /// rolled-off face's seam has no point in the station's plane. Refused, never read as the
    /// chord.
    NoSection {
        /// The spine parameter.
        t: f64,
        /// Which support, 0 or 1.
        support: usize,
    },
    /// The work one station's sections may take ran out while they were read (row `PF1992`, t2
    /// 1245A): nothing is said of the sections, as [`Self::NoSection`] does.
    Exhausted {
        /// The spine parameter.
        t: f64,
        /// The station's units.
        limit: u64,
    },
    /// Newton settled, but a support's point and partials are not enclosed over a box about
    /// its foot, so the root cannot be proved there (a surface kind with no enclosure, or a
    /// value not finite over the box).
    NotEnclosed {
        /// The spine parameter.
        t: f64,
        /// Which support, 0 or 1.
        support: usize,
    },
    /// Newton's iterate is not proved to be a root (no root near the rails' seed, the
    /// supports' normals parallel there, or the root not isolated), or it is a held chamfer's
    /// other root, a foot whose length along its section is not the held one (row `PF7364`).
    Undecided {
        /// The spine parameter.
        t: f64,
        /// How large the station's system is at the iterate, where Newton gave one: to be read,
        /// not compared. From a proof ([`Blend::station_from`]) a certified upper bound on its
        /// largest component, in the components' own units: millimetres, but the plane's times
        /// the length of the spine's derivative, and a held chord's ([`Size::Chords`]) square
        /// millimetres. From a caller that samples, [`FeetNear::residual`]: millimetres, an
        /// estimate that certifies nothing.
        residual: Option<f64>,
    },
    /// A side of the station at `t` whose derivative along `t` is not read
    /// ([`Blend::feet_sides`], row PF5616, t2 1218zzDV): the box about the exact feet is not
    /// proved there (a foot not told from a knot line of support `support` near it), or a
    /// foot stands on a crease of support `support` (a knot line where its second partials
    /// may differ on the two sides, which the round's centre `S + r n` reads) and the piece
    /// that side moves into is not resolved: no piece's rate points into it, or two pieces
    /// that may both hold it disagree. Nor is the other side's taken for it.
    SideOffPiece {
        /// The spine parameter.
        t: f64,
        /// Which support, 0 or 1, whose knot line leaves the side unresolved; `None` where
        /// no foot is on or near a crease.
        support: Option<usize>,
    },
    /// The blend is held on an edge ([`Blend::with_hold_line`]): its ball touches one support, and
    /// its stations are [`Blend::hold_line_station`]'s.
    HeldOnEdge {
        /// The spine parameter.
        t: f64,
    },
}

impl StationError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::ParamNotFinite { .. } | Self::HeldOnEdge { .. } => ErrorKind::Refused,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::NoFoot { .. }
            | Self::NoSection { .. }
            | Self::NotEnclosed { .. }
            | Self::Undecided { .. }
            | Self::SideOffPiece { .. } => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::ParamNotFinite { .. } => "station_param_not_finite",
            Self::NoFoot { .. } => "station_no_foot",
            Self::NoSection { .. } => "station_no_section",
            Self::Exhausted { .. } => "station_exhausted",
            Self::NotEnclosed { .. } => "station_not_enclosed",
            Self::Undecided { .. } => "station_undecided",
            Self::SideOffPiece { .. } => "station_side_off_piece",
            Self::HeldOnEdge { .. } => "station_held_on_edge",
        }
    }
}

impl fmt::Display for StationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ParamNotFinite { t } => write!(f, "the spine parameter {t} is not finite"),
            Self::HeldOnEdge { t } => write!(
                f,
                "the round is held on an edge, so no ball touches both supports at t = {t}"
            ),
            Self::NoFoot { t, support } => {
                write!(f, "support {support} has no normal at its foot at t = {t}")
            }
            Self::NoSection { t, support } => write!(
                f,
                "support {support} has no section length to its foot at t = {t}"
            ),
            Self::Exhausted { t, limit } => write!(
                f,
                "the {limit} units of work of the station at t = {t} ran out"
            ),
            Self::NotEnclosed { t, support } => write!(
                f,
                "the station at t = {t} is not proved: support {support} is not enclosed about its foot"
            ),
            Self::Undecided { t, residual } => match residual {
                Some(r) => write!(f, "the station at t = {t} is not proved (residual {r})"),
                None => write!(f, "the station at t = {t} is not proved (no Newton root)"),
            },
            Self::SideOffPiece {
                t,
                support: Some(support),
            } => write!(
                f,
                "the feet beside t = {t} on one side leave support {support}'s piece, so that side's derivative is not read"
            ),
            Self::SideOffPiece { t, support: None } => write!(
                f,
                "the step beside t = {t} on one side rounds back to t, so that side's derivative is not read"
            ),
        }
    }
}

impl std::error::Error for StationError {}

/// The section a held chamfer's chord is not clear of ([`Blend::chord_crosses`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ChordCrossing {
    /// Which support, 0 or 1.
    pub support: usize,
    /// How many seams before the foot it is: 0 on the support's own face, 1 on the face its foot
    /// rolled off ([`RolledOff`]), 2 on the one rolled off before that.
    pub rolled_off: usize,
}

/// Why [`Blend::chord_crosses`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ChordError {
    /// A section does not read.
    Station(StationError),
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller's stop flag is set.
    Stopped,
}

impl ChordError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Station(cause) => cause.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Station(cause) => cause.name(),
            Self::Exhausted(e) => e.name(),
            Self::Stopped => Stopped.name(),
        }
    }
}

impl fmt::Display for ChordError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Station(cause) => write!(f, "{cause}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "{Stopped}"),
        }
    }
}

impl std::error::Error for ChordError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Station(cause) => Some(cause),
            Self::Exhausted(_) | Self::Stopped => None,
        }
    }
}

impl From<StationError> for ChordError {
    fn from(cause: StationError) -> Self {
        Self::Station(cause)
    }
}

impl From<Exhausted> for ChordError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for ChordError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}
