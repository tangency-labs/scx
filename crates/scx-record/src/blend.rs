// Written for solidcorex. Apache-2.0.
//! The blend definition's record (research 80, BL20): [`Blend`] written as its data and read
//! back through [`Blend::new`], so a stored round is the round that was built, to the bit.
//!
//! The record is the two supports, the spine, the size and the section, in that order. The
//! spine is its own curve: a joined spine's pieces ([`Spine`], row `PF2406`) are written by
//! the face kind that holds it (`blend_spined`, format version 14, [`put_pieces`]), and a
//! joined blend alone has no record.
//! A support is its surface, its side and its rail. Nothing derived is stored: the exact
//! class ([`Blend::exact`]), the offset and the stations are all computed from the
//! definition, so none can disagree with it.
//!
//! The surfaces and rails are the geometry records ([`Surface`], [`Curve2`], [`Curve`]); a
//! support whose surface has no record (a procedural one, until it has) refuses to write with
//! [`WriteCause::NoRecord`], and writes nothing it could not read.
//!
//! A blend's face ([`BlendSurface`]) is its blend with the net that stands for it (row PF729):
//! the net is no function of the definition, so it is stored, as in the pin's record. Which
//! spans are certified is stored too, but no bound: reading proves those spans against the
//! blend again, as the pin does before the face is an operand, and the bound is that proof's.
//! So a face read back has the net, joints and labels of the face written, to the bit, and
//! writes the same record. Beside a rail joint a bound may be larger than the one written,
//! once, on the first read: the joint's box is proved again from its own middle, and the
//! bound covers both boxes. Later reads give the bound the first gave.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::Length;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{
    Blend, BlendError, BlendNet, Fullness, KnotLine, Law, LawRound, Measure, NetError, NetFit,
    NetJoint, NetParts, PartsCause, Piece, Rho, Section, Side, Size, SmoothOrder, SpanClaim, Spine,
    Support, Undecided,
};
use scx_surface::{BlendSurface, Procedural, ProceduralError, Surface, SurfaceError};

use crate::error::{ReadCause, ReadError, WriteError};
use crate::geom::{Record, surface_at};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A [`Side`] on the wire.
    pub(crate) enum SideTag: "blend_side" {
        Front = 0, "front";
        Back = 1, "back";
    }
}

tags! {
    /// A [`Size`]'s kind.
    pub(crate) enum SizeTag: "blend_size" {
        Constant = 0, "constant";
        ChordWidth = 1, "chord_width";
        Offsets = 2, "offsets";
        Law = 3, "law";
        Setbacks = 4, "setbacks";
        BallLaw = 5, "ball_law";
    }
}

tags! {
    /// A [`Measure`] on the wire.
    pub(crate) enum MeasureTag: "law_measure" {
        Radius = 0, "radius";
        ChordWidth = 1, "chord_width";
    }
}

tags! {
    /// A [`Section`]'s kind.
    pub(crate) enum SectionTag: "blend_section" {
        Chord = 0, "chord";
        Circle = 1, "circle";
        Smooth = 2, "smooth";
        Conic = 3, "conic";
    }
}

tags! {
    /// A [`SmoothOrder`] on the wire.
    pub(crate) enum OrderTag: "smooth_order" {
        G2 = 0, "g2";
        G3 = 1, "g3";
        G4 = 2, "g4";
    }
}

tags! {
    /// A [`Fullness`] on the wire.
    pub(crate) enum FullnessTag: "fullness" {
        EqualArea = 0, "equal_area";
        Unimodal = 1, "unimodal";
    }
}

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), crate::error::WriteCause::NoRecord { record })
}

/// The surface, the side's tag, then the rail.
impl Record for Support {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.surface().put(w)?;
        w.tag(match self.side() {
            Side::Front => SideTag::Front,
            Side::Back => SideTag::Back,
        });
        self.rail().put(w)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let surface = Surface::take(r)?;
        let side = match r.tag()? {
            SideTag::Front => Side::Front,
            SideTag::Back => Side::Back,
        };
        let rail = Curve2::take(r)?;
        Ok(Self::new(Arc::new(surface), side, rail))
    }
}

/// The size's tag and its length in millimetres (two for [`Size::Offsets`] and
/// [`Size::Setbacks`]; for a
/// [`Size::Law`] its measure, origin, scale and values).
impl Record for Size {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Constant(l) => {
                w.tag(SizeTag::Constant);
                w.f64(l.mm())
            }
            Self::ChordWidth(l) => {
                w.tag(SizeTag::ChordWidth);
                w.f64(l.mm())
            }
            Self::Offsets([a, b]) => {
                w.tag(SizeTag::Offsets);
                w.f64(a.mm())?;
                w.f64(b.mm())
            }
            Self::Setbacks([a, b]) => {
                w.tag(SizeTag::Setbacks);
                w.f64(a.mm())?;
                w.f64(b.mm())
            }
            Self::Law(law) => {
                w.tag(match law.round() {
                    LawRound::CrossSection => SizeTag::Law,
                    LawRound::RollingBall => SizeTag::BallLaw,
                });
                w.tag(match law.measure() {
                    Measure::Radius => MeasureTag::Radius,
                    Measure::ChordWidth => MeasureTag::ChordWidth,
                });
                w.f64(law.origin())?;
                w.f64(law.scale())?;
                w.count(law.values().len())?;
                for v in law.values() {
                    w.f64(*v)?;
                }
                Ok(())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_size")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: SizeTag = r.tag()?;
        let mm = Length::from_mm;
        Ok(match kind {
            SizeTag::Constant => Self::Constant(mm(r.f64()?)),
            SizeTag::ChordWidth => Self::ChordWidth(mm(r.f64()?)),
            SizeTag::Offsets => {
                let a = mm(r.f64()?);
                Self::Offsets([a, mm(r.f64()?)])
            }
            SizeTag::Setbacks => {
                let a = mm(r.f64()?);
                Self::Setbacks([a, mm(r.f64()?)])
            }
            SizeTag::Law => Self::Law(take_law(r, LawRound::CrossSection)?),
            SizeTag::BallLaw => Self::Law(take_law(r, LawRound::RollingBall)?),
        })
    }
}

/// A law's measure, origin, scale and values, read back through [`Law::new`] for `round`
/// (its size tag).
fn take_law<R: Source>(r: &mut R, round: LawRound) -> Result<Law, ReadError> {
    let measure = match r.tag()? {
        MeasureTag::Radius => Measure::Radius,
        MeasureTag::ChordWidth => Measure::ChordWidth,
    };
    let at = r.at();
    let (origin, scale) = (r.f64()?, r.f64()?);
    let n = r.count()?;
    let mut values = Vec::with_capacity(n);
    for _ in 0..n {
        values.push(r.f64()?);
    }
    Law::new(measure, round, &values, origin, scale)
        .map_err(|e| ReadError::new(at, ReadCause::Law(Box::new(e))))
}

/// The section's tag, then a Gⁿ section's order and fullness or a conic's `rho`.
impl Record for Section {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Chord => {
                w.tag(SectionTag::Chord);
                Ok(())
            }
            Self::Circle => {
                w.tag(SectionTag::Circle);
                Ok(())
            }
            Self::Smooth { order, fullness } => {
                w.tag(SectionTag::Smooth);
                w.tag(match order {
                    SmoothOrder::G2 => OrderTag::G2,
                    SmoothOrder::G3 => OrderTag::G3,
                    SmoothOrder::G4 => OrderTag::G4,
                });
                match fullness {
                    Fullness::EqualArea => w.tag(FullnessTag::EqualArea),
                    Fullness::Unimodal => w.tag(FullnessTag::Unimodal),
                    #[allow(unreachable_patterns)]
                    _ => return Err(no_record(w, "fullness")),
                }
                Ok(())
            }
            Self::Conic(rho) => {
                w.tag(SectionTag::Conic);
                w.f64(rho.get())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_section")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: SectionTag = r.tag()?;
        Ok(match kind {
            SectionTag::Chord => Self::Chord,
            SectionTag::Circle => Self::Circle,
            SectionTag::Smooth => {
                let order = match r.tag()? {
                    OrderTag::G2 => SmoothOrder::G2,
                    OrderTag::G3 => SmoothOrder::G3,
                    OrderTag::G4 => SmoothOrder::G4,
                };
                let fullness = match r.tag()? {
                    FullnessTag::EqualArea => Fullness::EqualArea,
                    FullnessTag::Unimodal => Fullness::Unimodal,
                };
                Self::Smooth { order, fullness }
            }
            SectionTag::Conic => {
                let at = r.at();
                let rho = r.f64()?;
                Rho::new(rho)
                    .map(Self::Conic)
                    .map_err(|e| ReadError::new(at, ReadCause::Section(Box::new(e))))?
            }
        })
    }
}

/// The two supports, the spine, the size and the section; read back through
/// [`Blend::new`], whose refusal is the cause ([`ReadCause::Blend`]).
impl Record for Blend {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        if !self.spine().is_single() {
            return Err(no_record(w, "blend_spine"));
        }
        put_fields(w, self)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let a = Support::take(r)?;
        let b = Support::take(r)?;
        let spine = Curve::take(r)?;
        let at = r.at();
        let size = Size::take(r)?;
        let section = Section::take(r)?;
        Self::new([a, b], spine, size, section)
            .map_err(|e| ReadError::new(at, ReadCause::Blend(Box::new(e))))
    }
}

/// [`Blend`]'s fields, its spine's own curve for the spine.
fn put_fields<S: Sink>(w: &mut S, blend: &Blend) -> Result<(), WriteError> {
    let [a, b] = blend.supports();
    a.put(w)?;
    b.put(w)?;
    blend.spine().own().put(w)?;
    blend.size().put(w)?;
    blend.section().put(w)
}

/// A joined spine's pieces past its own curve, before then after, each nearest first.
pub(crate) type Pieces = (Vec<Piece>, Vec<Piece>);

/// A joined spine's pieces (the `blend_spined` kind, format version 14, row `PF2406`): those
/// before its own curve, then those after, each nearest first, each its curve, its joint,
/// its parameter there, its scale and its gap.
pub(crate) fn put_pieces<S: Sink>(w: &mut S, spine: &Spine) -> Result<(), WriteError> {
    let put = |w: &mut S, p: &Piece| -> Result<(), WriteError> {
        p.curve.put(w)?;
        w.f64(p.joint)?;
        w.f64(p.at)?;
        w.f64(p.scale)?;
        w.f64(p.gap)
    };
    w.list(spine.before(), put)?;
    w.list(spine.after(), put)
}

/// The pieces [`put_pieces`] wrote.
pub(crate) fn take_pieces<R: Source>(r: &mut R) -> Result<Pieces, ReadError> {
    let take = |r: &mut R| -> Result<Piece, ReadError> {
        Ok(Piece {
            curve: Curve::take(r)?,
            joint: r.f64()?,
            at: r.f64()?,
            scale: r.f64()?,
            gap: r.f64()?,
        })
    };
    Ok((r.list(take)?, r.list(take)?))
}

/// `blend` with its spine run on along `pieces` ([`Spine::from_pieces`]); a refusal is the
/// blend's ([`BlendError::Spine`]) at `at`.
fn respined(blend: Blend, pieces: Option<Pieces>, at: usize) -> Result<Blend, ReadError> {
    let Some((before, after)) = pieces else {
        return Ok(blend);
    };
    let refused = |e| ReadError::new(at, ReadCause::Blend(Box::new(e)));
    let spine = Spine::from_pieces(blend.spine().own().clone(), before, after)
        .map_err(|cause| refused(BlendError::Spine { cause }))?;
    Blend::new(
        blend.supports().clone(),
        spine,
        blend.size(),
        blend.section(),
    )
    .map_err(refused)
}

// ---- a blend's face ----------------------------------------------------------------------

tags! {
    /// A [`NetFit`] on the wire.
    pub(crate) enum FitTag: "blend_fit" {
        Exact = 0, "exact";
        Reduce = 1, "reduce";
        Taper = 2, "taper";
    }
}

tags! {
    /// A crossed knot line's parameter.
    pub(crate) enum LineTag: "joint_axis" {
        U = 0, "u";
        V = 1, "v";
    }
}

tags! {
    /// A [`SpanProof`] on the wire.
    pub(crate) enum ProofTag: "span_proof" {
        Certified = 0, "certified";
        NoSeries = 1, "no_series";
        Break = 2, "break";
        Floor = 3, "floor";
        Budget = 4, "budget";
        Sampled = 5, "sampled";
        Closing = 6, "closing";
        Deferred = 7, "deferred";
    }
}

/// A sampled distance: whether one was found, then it. An infinite one is the net's word
/// for none, and a record holds only finite numbers.
fn put_sampled<S: Sink>(w: &mut S, sampled: f64) -> Result<(), WriteError> {
    let found = sampled != f64::INFINITY;
    w.bool(found);
    if found { w.f64(sampled) } else { Ok(()) }
}

fn take_sampled<R: Source>(r: &mut R) -> Result<f64, ReadError> {
    if r.bool()? {
        r.f64()
    } else {
        Ok(f64::INFINITY)
    }
}

fn put_claim<S: Sink>(w: &mut S, claim: SpanClaim) -> Result<(), WriteError> {
    match claim {
        SpanClaim::Certified => {
            w.tag(ProofTag::Certified);
            Ok(())
        }
        SpanClaim::Unproven { sampled, why } => {
            w.tag(match why {
                Undecided::NoSeries => ProofTag::NoSeries,
                Undecided::Break => ProofTag::Break,
                Undecided::Floor => ProofTag::Floor,
                Undecided::Budget => ProofTag::Budget,
                Undecided::Sampled => ProofTag::Sampled,
                Undecided::Deferred => ProofTag::Deferred,
                _ => return Err(no_record(w, ProofTag::RECORD)),
            });
            put_sampled(w, sampled)
        }
        SpanClaim::Closing { gap, sampled } => {
            w.tag(ProofTag::Closing);
            w.f64(gap)?;
            put_sampled(w, sampled)
        }
    }
}

fn take_claim<R: Source>(r: &mut R) -> Result<SpanClaim, ReadError> {
    let why = match r.tag()? {
        ProofTag::Certified => return Ok(SpanClaim::Certified),
        ProofTag::Closing => {
            return Ok(SpanClaim::Closing {
                gap: r.f64()?,
                sampled: take_sampled(r)?,
            });
        }
        ProofTag::NoSeries => Undecided::NoSeries,
        ProofTag::Break => Undecided::Break,
        ProofTag::Floor => Undecided::Floor,
        ProofTag::Budget => Undecided::Budget,
        ProofTag::Sampled => Undecided::Sampled,
        ProofTag::Deferred => Undecided::Deferred,
    };
    let sampled = take_sampled(r)?;
    Ok(SpanClaim::Unproven { sampled, why })
}

/// A rail joint: its parameter, the line crossed (support, axis, knot), the side the
/// stations below it are on, then the box its proof holds over.
fn put_joint<S: Sink>(w: &mut S, j: &NetJoint) -> Result<(), WriteError> {
    let (line, (ts, x)) = (j.line(), j.over());
    w.f64(j.t())?;
    w.bool(line.support != 0);
    w.tag(match line.axis {
        ParamAxis::U => LineTag::U,
        ParamAxis::V => LineTag::V,
    });
    w.f64(line.knot)?;
    w.bool(j.low_below());
    for i in [ts].into_iter().chain(x) {
        w.f64(i.lo)?;
        w.f64(i.hi)?;
    }
    Ok(())
}

fn take_joint<R: Source>(r: &mut R, at: usize) -> Result<NetJoint, ReadError> {
    let t = r.f64()?;
    let line = KnotLine {
        support: usize::from(r.bool()?),
        axis: match r.tag()? {
            LineTag::U => ParamAxis::U,
            LineTag::V => ParamAxis::V,
        },
        knot: r.f64()?,
    };
    let low_below = r.bool()?;
    let mut over = [Ivl::from(0.0); 5];
    for i in &mut over {
        *i = Ivl {
            lo: r.f64()?,
            hi: r.f64()?,
        };
    }
    let [ts, x @ ..] = over;
    NetJoint::new(t, line, low_below, ts, x)
        .ok_or_else(|| net_refused(at)(NetError::Parts(PartsCause::Joint)))
}

fn face_refused(at: usize) -> impl Fn(ProceduralError) -> ReadError {
    move |e| surface_at(at)(SurfaceError::Procedural(e))
}

fn net_refused(at: usize) -> impl Fn(NetError) -> ReadError {
    move |e| face_refused(at)(ProceduralError::BlendNet(e))
}

/// A blend's face ([`BlendSurface`]): the blend, the tolerance and the fit its net was built
/// to, the rail joints it meets, what each span claims, the net, then the placement (its
/// three axes and translation, 12 numbers) and the two flips. The net is the blend's own,
/// before the placement: the face's is that one mapped, the same for a face built and one
/// read. So the face read is the face written, to the bit but for the bounds beside a joint
/// (the module doc), however its net was made: built in one run, closed at a tangent end,
/// widened, or sampled.
pub(crate) fn put_face<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    let base = b.base();
    put_fields(w, base.blend())?;
    w.line();
    w.f64(base.tolerance())?;
    let (tag, bound) = match base.fit() {
        NetFit::Exact => (FitTag::Exact, None),
        NetFit::Reduce { bound } => (FitTag::Reduce, Some(bound)),
        NetFit::Taper { bound } => (FitTag::Taper, Some(bound)),
        _ => return Err(no_record(w, FitTag::RECORD)),
    };
    w.tag(tag);
    if let Some(bound) = bound {
        w.f64(bound)?;
    }
    w.list(base.joints(), put_joint)?;
    w.list(base.spans(), |w, s| put_claim(w, s.proof().into()))?;
    w.line();
    base.hermite().put(w)?;
    w.line();
    put_placing(w, b)
}

/// The face [`put_face`] wrote. The net's form is checked against the blend's
/// and every span claimed certified is proved again ([`BlendNet::from_parts`]), so a
/// certificate is never the writer's word; a net that fails is refused
/// ([`NetError::NotProved`]), not rebuilt. With `across` (the `blend_across` kind, format
/// version 8), the section's `t` range past its feet follows ([`BlendSurface::across`]),
/// and the face is continued past them again from the net read.
pub(crate) fn take_face<R: Source>(
    r: &mut R,
    at: usize,
    across: bool,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    take_parts(r, at, Kind::Face(across), pieces)
}

/// A revolution net's face (the `blend_revolved` kind, format version 12): [`put_face`]'s
/// fields, then the net's run in spine parameters (its `u` knots are the arcs map's, ruled
/// 12-06 "exact rational rounds, amended"), then whether the section's `t` range past its
/// feet follows ([`BlendSurface::across`]) and, if so, that range.
pub(crate) fn put_revolved<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    put_face(w, b)?;
    let run = b.base().along();
    w.f64(run.min())?;
    w.f64(run.max())?;
    w.bool(b.across().is_some());
    if let Some(across) = b.across() {
        w.f64(across.min())?;
        w.f64(across.max())?;
    }
    Ok(())
}

/// The face [`put_revolved`] wrote: the net built again over its run, which must be the
/// net read to the bit ([`BlendNet::from_parts`]).
pub(crate) fn take_revolved<R: Source>(
    r: &mut R,
    at: usize,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    take_parts(r, at, Kind::Revolved, pieces)
}

/// A coarsened net's face (the `blend_coarse` kind, format version 13, row PF2287):
/// [`put_face`]'s fields, the certified net among them, then the reserve the net was
/// coarsened with ([`BlendNet::coarsened`]), then whether the section's `t` range past its
/// feet follows ([`BlendSurface::across`]) and, if so, that range.
pub(crate) fn put_coarse<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    put_face(w, b)?;
    w.f64(b.base().reserve().unwrap_or(f64::NAN))?;
    w.bool(b.across().is_some());
    if let Some(across) = b.across() {
        w.f64(across.min())?;
        w.f64(across.max())?;
    }
    Ok(())
}

/// The face [`put_coarse`] wrote: the certified net proved again, then coarsened again with
/// the reserve read, the same net to the bit ([`BlendNet::from_parts`]).
pub(crate) fn take_coarse<R: Source>(
    r: &mut R,
    at: usize,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    take_parts(r, at, Kind::Coarse, pieces)
}

/// Which blend face [`take_parts`] reads: what follows the fields [`put_face`] writes.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// Nothing, or with `true` the `t` range past the feet.
    Face(bool),
    /// The run and the range's flag ([`put_revolved`]).
    Revolved,
    /// The reserve and the range's flag ([`put_coarse`]).
    Coarse,
}

fn take_parts<R: Source>(
    r: &mut R,
    at: usize,
    kind: Kind,
    pieces: Option<Pieces>,
) -> Result<Surface, ReadError> {
    let at_blend = r.at();
    let blend = respined(Blend::take(r)?, pieces, at_blend)?;
    r.line();
    let tolerance = r.f64()?;
    let fit = match r.tag()? {
        FitTag::Exact => NetFit::Exact,
        FitTag::Reduce => NetFit::Reduce { bound: r.f64()? },
        FitTag::Taper => NetFit::Taper { bound: r.f64()? },
    };
    let joints = r.list(|r| take_joint(r, at))?;
    let claims = r.list(take_claim)?;
    r.line();
    let net = NurbsSurface::take(r)?;
    r.line();
    let mut parts = NetParts {
        blend,
        tolerance,
        fit,
        joints,
        claims,
        net,
        revolved: None,
        // the `blend_coarse` kind's, read below
        reserve: None,
    };
    let (place, flip) = take_placing(r)?;
    let not_finite = || face_refused(at)(ProceduralError::NotFinite);
    let across = match kind {
        Kind::Face(across) => across,
        Kind::Revolved => {
            let (lo, hi) = (r.f64()?, r.f64()?);
            parts.revolved = Some(Extent1d::new(lo, hi).ok_or_else(not_finite)?);
            r.bool()?
        }
        Kind::Coarse => {
            let reserve = r.f64()?;
            if !(reserve.is_finite() && reserve >= 0.0) {
                return Err(not_finite());
            }
            parts.reserve = Some(reserve);
            r.bool()?
        }
    };
    let across = if across {
        let (lo, hi) = (r.f64()?, r.f64()?);
        Some(Extent1d::new(lo, hi).ok_or_else(|| face_refused(at)(ProceduralError::NotFinite))?)
    } else {
        None
    };
    let net = BlendNet::from_parts(parts).map_err(net_refused(at))?;
    let face = BlendSurface::placed_across(net, &place, flip, across).map_err(surface_at(at))?;
    let p = Procedural::new(face).map_err(face_refused(at))?;
    Ok(Surface::Procedural(Arc::new(p)))
}

/// The blend's face of format versions 1 and 2, which stored no net: the blend, the run, the
/// tolerance and the fit, then the placing. Its net is built again (no budget: the record
/// was built once within one). That is the face written where its net was built in one
/// certified run; a net sampled, closed at a tangent end, joined or widened reads back as
/// another one or is refused, which is why version 3 stores it.
pub(crate) fn take_rebuilt<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let blend = Blend::take(r)?;
    r.line();
    let (t0, t1, tolerance) = (r.f64()?, r.f64()?, r.f64()?);
    let at_fit = r.at();
    let (code, bound) = (r.u8()?, r.f64()?);
    r.line();
    let (place, flip) = take_placing(r)?;
    let along =
        Extent1d::new(t0, t1).ok_or_else(|| face_refused(at)(ProceduralError::NotFinite))?;
    let fit = match code {
        0 => NetFit::Exact,
        1 => NetFit::Reduce { bound },
        2 => NetFit::Taper { bound },
        found => {
            return Err(ReadError::new(
                at_fit,
                ReadCause::BadTag {
                    record: "blend fit",
                    found,
                },
            ));
        }
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let net = blend
        .to_nurbs(along, tolerance, fit, &mut budget, &stop)
        .map_err(net_refused(at))?;
    face(net, &place, flip, at)
}

fn face(net: BlendNet, place: &Affine, flip: [bool; 2], at: usize) -> Result<Surface, ReadError> {
    let face = BlendSurface::placed(net, place, flip).map_err(surface_at(at))?;
    let p = Procedural::new(face).map_err(face_refused(at))?;
    Ok(Surface::Procedural(Arc::new(p)))
}

/// A face's placement and flips.
fn put_placing<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    let a = b.place();
    for v in [a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part()] {
        w.f64(v.x)?;
        w.f64(v.y)?;
        w.f64(v.z)?;
    }
    let [fu, fv] = b.flip();
    w.bool(fu);
    w.bool(fv);
    Ok(())
}

fn take_placing<R: Source>(r: &mut R) -> Result<(Affine, [bool; 2]), ReadError> {
    let mut v = [Vec3::new(0.0, 0.0, 0.0); 4];
    for slot in &mut v {
        *slot = Vec3::new(r.f64()?, r.f64()?, r.f64()?);
    }
    let flip = [r.bool()?, r.bool()?];
    let [x, y, z, o] = v;
    Ok((Affine::from_axes(x, y, z, Point3::ORIGIN + o), flip))
}
