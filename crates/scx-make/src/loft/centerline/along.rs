// Written for solidcorex. Apache-2.0.
// After solidcore at c72e97cac7: `solidcore-sweep/src/sweep/stations.rs` (`Piece::Spline`,
// `check_spline`, `spline_length`, `spline_plane_roots`, `spline_at`).
// Changes: a spline is a piece of a loft's centerline ([`Centerline`]) alone, not of every sweep's
// path, so no sweep meets a kind it does not read; a corner at one of its knots is the
// centerline's corner; its crossings are looked for by the curve's zero search, and each is then
// held to its plane as the station it gives; the lengths and the frames at its knots are found
// once; a flat span's frame is turned in its plane outright, where the pin integrates it first and
// turns it only where that fails; each knot span is followed as a curve of its own over a unit range, so that a span however
// short in the parameter has places inside it; a station is found by Newton steps on the length
// there, and refused where they do not reach it; inside a spline, a knot's fraction gives the start
// of what is after it to the bit (a path of lines and arcs alone may land a rounding past a joint);
// the turn, which only counts stations, is taken to one accuracy, not
// to a finer one first and to that where the finer fails. Errors are typed.

//! [`Centerline`]: what a loft along a centerline follows, a [`Path`]'s lines and arcs and NURBS
//! curves end to end.
//!
//! **Along a spline.** With `v = C'` and `a = C''`, the length from its start is the integral of
//! `|v|`, and the rotation-minimising frame turns by `R' = [v x a / |v|^2] R` (Bishop's transport,
//! the differential form of what [`Path`]'s pieces have in closed form). Both are integrated by
//! the adaptive Cash-Karp step ([`scx_algo::ode`]; the frame of a flat span needs none, it turns
//! about the plane's normal with the tangent) over one knot span at a time, so no step
//! crosses a jump of a derivative; each span is a curve of its own over `[0, 1]`, on which its
//! point, its tangent and its frame are all read at the one parameter. The steps' errors are
//! estimated, not bounded: a loft along one is Sampled, owed [`Owed::SpineFrame`](scx_num::cert::Owed::SpineFrame).

use core::cmp::Ordering;
use core::fmt;
use std::sync::Arc;

use scx_algo::error::EvalError;
use scx_algo::ode::{OdeIntegrator, Quadrature};
use scx_curve::{Curve, Property, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, Planarity};

use super::super::error::{LoftDefect, LoftError, LoftRefusal};
use super::super::two_rails::unit;
use super::refused;
use crate::error::MakeError;
use crate::frames::{
    FrameError, G1_TANGENTS, MAX_PIECES, Path, Piece, Rotation, Station, Stop as At, frames,
};

/// The relative accuracy of a spline's length and the absolute one of its frame: a sixteenth of
/// the angle [`G1_TANGENTS`] lets a joint turn, shared out over the most pieces a centerline has
/// (the pin's `SPLINE_ACCURACY`).
#[allow(clippy::cast_precision_loss)] // a small count
const ACCURACY: f64 = G1_TANGENTS / (16.0 * MAX_PIECES as f64);
/// The accuracy of the frame round a bend too sharp for [`ACCURACY`]: a hundredth of what two
/// tangents may differ by and still meet (the pin's `BENT_FRAME_ACCURACY`).
const BENT_ACCURACY: f64 = G1_TANGENTS / 100.0;
/// The accuracy (radians) of a spline's whole turn, which only says how many stations it gets,
/// one a degree: no finer, for the curvature's size has a kink where the curve bends the other
/// way, across which no step reaches [`ACCURACY`] (the pin's `TURN_ACCURACY`).
const TURN_ACCURACY: f64 = 1e-6;
/// The most Newton steps to a station's parameter, each halving its bracket at least where it
/// leaves it: past the floats' own halvings. One not reached by then is refused.
const STATION_STEPS: usize = 64;
/// How far from a plane a spline's crossing may be, as a share of the largest coordinate.
const NEAR: f64 = 1e-12;

/// A piece of a loft's centerline.
#[derive(Debug, Clone, PartialEq)]
pub enum CenterlinePiece {
    /// A line or an arc (a helix is refused where it would have to meet a section's plane).
    Path(Piece),
    /// A NURBS curve over its whole domain, from its start to its end.
    Nurbs(Arc<NurbsCurve<3>>),
}

impl From<Piece> for CenterlinePiece {
    fn from(p: Piece) -> Self {
        Self::Path(p)
    }
}

/// What a loft follows ([`loft_centerline`](super::loft_centerline)): lines, arcs and NURBS curves
/// end to end. Made of its pieces ([`Centerline::new`]) or of a [`Path`].
#[derive(Debug, Clone, PartialEq)]
pub struct Centerline {
    runs: Vec<Run>,
    length: f64,
    /// The fractions of the length at its corners.
    corners: Vec<f64>,
}

/// A stretch of a centerline: the lines and arcs up to the next spline, or one spline.
#[derive(Debug, Clone, PartialEq)]
struct Run {
    of: Of,
    /// The number of its first piece.
    first: usize,
    /// The length before it, and its own.
    start: f64,
    length: f64,
    /// The frame's rotation from the centerline's start to its own.
    before: Rotation,
}

#[derive(Debug, Clone, PartialEq)]
enum Of {
    Path(Path),
    Nurbs(Spline),
}

/// A spline measured.
#[derive(Debug, Clone, PartialEq)]
struct Spline {
    /// Its knot spans, in order.
    spans: Vec<Span>,
    length: f64,
    /// The frame's rotation from its start to its end.
    end: Rotation,
    /// The angle its tangent turns through (radians).
    turn: f64,
    /// The lengths from its start to the knots where its tangent jumps.
    corners: Vec<f64>,
    /// Whether a span's frame at its end owes the pin's retry.
    retried: bool,
}

/// A knot span of a spline, a curve of its own over `[0, 1]`: the length before it from the
/// spline's start, its own, and the frame's rotation from the spline's start to its own.
#[derive(Debug, Clone, PartialEq)]
struct Span {
    curve: NurbsCurve<3>,
    start: f64,
    length: f64,
    turn: Rotation,
    /// The angle the tangent has turned through before it, from the spline's start (radians).
    bent: f64,
    /// The normal of the plane it lies in, where it lies in one and is not straight.
    normal: Option<UnitVec3>,
}

/// A frame's rotation, or a station with it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Carried<T> {
    of: T,
    /// Whether the integration was asked a second time, to [`BENT_ACCURACY`].
    retried: bool,
}

/// A station of a centerline ([`Centerline::turned_at`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Reached {
    pub(super) station: Station,
    /// The angle the tangent has turned through from the start (radians), corners not included.
    pub(super) turned: f64,
    /// Whether its frame owes the pin's retry.
    pub(super) retried: bool,
}

impl From<&Path> for Centerline {
    fn from(path: &Path) -> Self {
        Self {
            corners: path.corners().map(|c| c.fraction).collect(),
            length: path.length(),
            runs: vec![Run {
                first: 0,
                start: 0.0,
                length: path.length(),
                before: Rotation::IDENTITY,
                of: Of::Path(path.clone()),
            }],
        }
    }
}

impl From<Path> for Centerline {
    fn from(path: Path) -> Self {
        Self::from(&path)
    }
}

impl From<&Self> for Centerline {
    fn from(of: &Self) -> Self {
        of.clone()
    }
}

impl Centerline {
    /// The centerline of `pieces`, each starting where the last ends (within the resolution's
    /// zone). One with a corner, at a joint or at a spline's knot, is made, and refused by the
    /// loft ([`LoftRefusal::CenterlineCorner`]).
    ///
    /// # Errors
    ///
    /// [`MakeError::Refused`] with [`Path::new`]'s causes, the pieces numbered as given;
    /// [`LoftRefusal::CenterlineStops`] for a spline with a point where it has no tangent, or none
    /// proved; [`LoftRefusal::CenterlineFrame`] for one whose length or frame the integration does
    /// not reach; [`LoftError::Exhausted`] and [`LoftError::Stopped`] from `budget` and `stop`.
    pub fn new(
        pieces: &[CenterlinePiece],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, MakeError> {
        if pieces.is_empty() || pieces.len() > MAX_PIECES {
            return Err(FrameError::Pieces(pieces.len()).into());
        }
        let mut made = Self {
            runs: Vec::new(),
            length: 0.0,
            corners: Vec::new(),
        };
        let mut last: Option<Station> = None;
        // Each corner's run and its fraction of that run.
        let mut corners: Vec<(usize, f64)> = Vec::new();
        let mut first = 0;
        while let Some(piece) = pieces.get(first) {
            stop.check()?;
            let (of, count) = match piece {
                CenterlinePiece::Nurbs(curve) => {
                    (Of::Nurbs(Spline::of(curve, first, res, budget, stop)?), 1)
                }
                CenterlinePiece::Path(_) => {
                    let run: Vec<Piece> = pieces
                        .iter()
                        .skip(first)
                        .map_while(|p| match p {
                            CenterlinePiece::Path(p) => Some(*p),
                            CenterlinePiece::Nurbs(_) => None,
                        })
                        .collect();
                    let path = Path::new(&run, res).map_err(|e| numbered(e, first))?;
                    (Of::Path(path), run.len())
                }
            };
            let start = made.length;
            let length = of.length();
            let (head, tail) = (of.at(0.0, first)?, of.at(1.0, first)?);
            let mut before = Rotation::IDENTITY;
            if let Some(end) = last {
                let gap = end.at.distance(head.at);
                if gap > res.zone().mm() {
                    return Err(FrameError::Gap { index: first, gap }.into());
                }
                if !joined(end.tangent, head.tangent) {
                    corners.push((made.runs.len(), 0.0));
                }
                before = end.turn;
            }
            match &of {
                Of::Path(p) => {
                    corners.extend(p.corners().map(|c| (made.runs.len(), c.fraction)));
                }
                Of::Nurbs(s) => {
                    corners.extend(s.corners.iter().map(|c| (made.runs.len(), c / s.length)));
                }
            }
            last = Some(Station {
                turn: tail.turn.after(&before),
                ..tail
            });
            made.runs.push(Run {
                of,
                first,
                start,
                length,
                before,
            });
            made.length += length;
            first += count;
        }
        made.corners = corners
            .into_iter()
            .filter_map(|(run, f)| Some(made.fraction(made.runs.get(run)?, f)))
            .collect();
        Ok(made)
    }

    /// Its length (mm).
    #[must_use]
    pub const fn length(&self) -> f64 {
        self.length
    }

    /// The fractions of its length at its corners, in order: the joints and the splines' knots
    /// where the tangent jumps by more than [`G1_TANGENTS`].
    #[must_use]
    pub fn corners(&self) -> &[f64] {
        &self.corners
    }

    /// Whether a piece of it is a spline: its lengths and frames are then sampled.
    pub(super) fn is_sampled(&self) -> bool {
        self.runs.iter().any(|r| matches!(r.of, Of::Nurbs(_)))
    }

    /// Whether a spline's frame at a knot or its end owes the pin's retry.
    pub(super) fn is_retried(&self) -> bool {
        self.runs
            .iter()
            .any(|r| matches!(&r.of, Of::Nurbs(s) if s.retried))
    }

    /// The angle its tangent turns through (radians), corners not included.
    pub(super) fn tangent_turn(&self) -> f64 {
        self.runs.iter().map(|r| r.of.tangent_turn()).sum()
    }

    /// The station at the fraction `u` of its length ([`Centerline::at`]), and the angle its
    /// tangent has turned through from its start to there (radians), corners not included.
    pub(super) fn turned_at(&self, u: f64) -> Result<Reached, MakeError> {
        let (run, f) = self.placed(u)?;
        let before: f64 = self
            .runs
            .iter()
            .take_while(|r| r.first < run.first)
            .map(|r| r.of.tangent_turn())
            .sum();
        Ok(match &run.of {
            Of::Path(p) => Reached {
                station: self.at(u)?,
                turned: before + p.tangent_turn_to(f),
                retried: false,
            },
            Of::Nurbs(s) => {
                let (span, t) = s.placed(f, run.first, |k| self.meets(run, k, u))?;
                let over = span
                    .tangent_turn(t, 1.0)
                    .ok_or_else(|| refused(LoftRefusal::CenterlineFrame { piece: run.first }))?;
                let Carried { of: s, retried } = span.station(t, run.first)?;
                let turn = s.turn.after(&run.before);
                Reached {
                    station: Station { turn, ..s },
                    turned: before + span.bent + over,
                    retried,
                }
            }
        })
    }

    /// The fractions at which its pieces meet.
    pub(super) fn joints(&self) -> Vec<f64> {
        let mut out = Vec::new();
        for (i, run) in self.runs.iter().enumerate() {
            if i > 0 {
                out.push(self.fraction(run, 0.0));
            }
            if let Of::Path(p) = &run.of {
                out.extend(p.joints().skip(1).map(|(_, at, _)| self.fraction(run, at)));
            }
        }
        out
    }

    /// The fraction of the whole at the fraction `f` of `run`: the one rule for a place where two
    /// pieces or two spans meet, both where it is named and where it is looked up.
    fn fraction(&self, run: &Run, f: f64) -> f64 {
        if self.runs.len() == 1 {
            f
        } else {
            (run.start + f * run.length) / self.length
        }
    }

    /// The run at the fraction `u` of its length: at a joint, the one after it.
    fn run_at(&self, u: f64) -> Option<&Run> {
        self.runs.iter().rev().find(|r| self.fraction(r, 0.0) <= u)
    }

    /// How the knot at the fraction `f` of `run` lies to the fraction `u` of the whole.
    fn meets(&self, run: &Run, f: f64, u: f64) -> Ordering {
        self.fraction(run, f)
            .partial_cmp(&u)
            .unwrap_or(Ordering::Greater)
    }

    /// The run at the fraction `u` of its length, and the fraction of that run there.
    fn placed(&self, u: f64) -> Result<(&Run, f64), MakeError> {
        if !(0.0..=1.0).contains(&u) {
            return Err(FrameError::Fraction(u).into());
        }
        let run = self
            .run_at(u)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let f = if self.runs.len() == 1 {
            u
        } else {
            ((u * self.length - run.start) / run.length).clamp(0.0, 1.0)
        };
        Ok((run, f))
    }

    /// The station at the fraction `u` of its length: at a joint, the start of the piece after it.
    pub(super) fn at(&self, u: f64) -> Result<Station, MakeError> {
        let (run, f) = self.placed(u)?;
        let s = match &run.of {
            // A joint named by this centerline is that joint, not what it rounds back to.
            Of::Path(p) => {
                let joint = p.joints().find(|&(_, at, _)| self.fraction(run, at) == u);
                run.of.at(joint.map_or(f, |(_, at, _)| at), run.first)?
            }
            Of::Nurbs(s) => s.at(f, run.first, |knot| self.meets(run, knot, u))?,
        };
        Ok(Station {
            turn: s.turn.after(&run.before),
            ..s
        })
    }

    /// The fractions of its length at which it meets the plane through `origin` square to
    /// `normal`, in order, by [`Path::plane_crossings`]' rules: a point within the resolution's
    /// zone of the plane is on it, so an end there is counted once and a crossing within the zone
    /// of such an end is that end. Where a spline is part of the centerline, the station
    /// ([`Centerline::at`]) at each is on the plane within that zone, so a crossing at a joint is
    /// that of the piece after it.
    ///
    /// # Errors
    ///
    /// Those of [`Path::plane_crossings`], [`FrameError::InPlane`] for a stretch of a spline in the
    /// plane too; [`LoftRefusal::CenterlineFrame`] where the station of a crossing, or of a place
    /// the search could not tell from one, is not on the plane; the budget's and the stop's.
    pub(super) fn plane_crossings(
        &self,
        origin: Point3,
        normal: UnitVec3,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, MakeError> {
        let mut out = Vec::new();
        // Whether the run before ended on the plane: this one starts at that point.
        let mut ended_on = false;
        for run in &self.runs {
            let met = match &run.of {
                Of::Path(p) => p
                    .plane_crossings(origin, normal.as_vec(), res)
                    .map_err(|e| numbered(e, run.first))?,
                Of::Nurbs(s) => s.plane_crossings(origin, normal, run.first, res, budget, stop)?,
            };
            out.extend(
                met.iter()
                    .filter(|&&f| !(ended_on && f == 0.0))
                    .map(|&f| self.fraction(run, f)),
            );
            ended_on = met.last() == Some(&1.0);
        }
        if self.is_sampled() {
            for &u in &out {
                let off = (self.at(u)?.at - origin).dot(normal.as_vec()).abs();
                if off.is_nan() || off > res.zone().mm() {
                    let piece = self.run_at(u).map_or(0, |r| r.first);
                    return Err(refused(LoftRefusal::CenterlineFrame { piece }));
                }
            }
        }
        Ok(out)
    }
}

impl Of {
    fn length(&self) -> f64 {
        match self {
            Self::Path(p) => p.length(),
            Self::Nurbs(s) => s.length,
        }
    }

    fn tangent_turn(&self) -> f64 {
        match self {
            Self::Path(p) => p.tangent_turn(),
            Self::Nurbs(s) => s.turn,
        }
    }

    /// The station at the fraction `f` of its own length, its frame turned from its own start.
    /// `first` numbers its first piece, for the errors.
    fn at(&self, f: f64, first: usize) -> Result<Station, MakeError> {
        match self {
            Self::Path(p) => {
                let made = frames(p, &[At::At(f)]).map_err(|e| numbered(e, first))?;
                Ok(*made
                    .first()
                    .ok_or(LoftError::Defect(LoftDefect::Matching))?)
            }
            Self::Nurbs(s) => s.at(f, first, |knot| knot.total_cmp(&f)),
        }
    }
}

/// `e` with its piece numbered from `first`.
fn numbered(e: FrameError, first: usize) -> MakeError {
    match e {
        FrameError::Gap { index, gap } => FrameError::Gap {
            index: index + first,
            gap,
        },
        FrameError::DoublesBack { index } => FrameError::DoublesBack {
            index: index + first,
        },
        FrameError::InPlane { index } => FrameError::InPlane {
            index: index + first,
        },
        FrameError::HelixCrossing { index } => FrameError::HelixCrossing {
            index: index + first,
        },
        e => e,
    }
    .into()
}

/// Whether two unit tangents are one at a joint: [`Path::new`]'s rule.
fn joined(a: UnitVec3, b: UnitVec3) -> bool {
    (b.as_vec() - a.as_vec()).length() <= G1_TANGENTS
}

/// An integrand that cannot fail: a point it does not have is not a number, which the integrator
/// refuses.
#[derive(Debug)]
enum Never {}

impl fmt::Display for Never {
    fn fmt(&self, _: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {}
    }
}

impl EvalError for Never {
    fn ends_solve(&self) -> bool {
        match *self {}
    }
    fn passes_through(&self) -> bool {
        match *self {}
    }
    fn never_ignored(&self) -> bool {
        match *self {}
    }
}

impl Span {
    /// The first two derivatives at `s`, read from inside the span.
    fn derivs(&self, s: f64) -> Option<(Vec3, Vec3)> {
        let [_, v, a] = self.curve.derivs::<3>(s, inside(s)).ok()?;
        Some((Vec3::from_array(v), Vec3::from_array(a)))
    }

    /// The point and the unit tangent at `s`.
    fn place(&self, s: f64) -> Option<(Point3, UnitVec3)> {
        let [p, v] = self.curve.derivs::<2>(s, inside(s)).ok()?;
        Some((Point3::from_array(p), Vec3::from_array(v).normalized()?))
    }

    /// The length over its first `to`.
    fn length_to(&self, to: f64) -> Option<f64> {
        if to <= 0.0 {
            return Some(0.0);
        }
        let speed = |s: f64| {
            let v = self.derivs(s).map_or(f64::NAN, |(v, _)| v.length());
            Ok::<_, Never>(v)
        };
        Quadrature::new(ACCURACY).integrate(0.0, to, speed).ok()
    }

    /// The angle its tangent turns through over its first `to`, `share` its part of the whole
    /// curve's domain.
    fn tangent_turn(&self, to: f64, share: f64) -> Option<f64> {
        if to <= 0.0 {
            return Some(0.0);
        }
        let rate = |s: f64| {
            let turn = self
                .derivs(s)
                .map_or(f64::NAN, |(v, a)| v.cross(a).length() / v.dot(v));
            Ok::<_, Never>(turn)
        };
        // Each step held to its share of the domain: the turn so far is no measure, for it may
        // start at zero.
        Quadrature {
            rate: Some(share),
            ..Quadrature::new(TURN_ACCURACY)
        }
        .integrate(0.0, to, rate)
        .ok()
    }

    /// The frame's rotation from the spline's start, carried over the span's first `to`.
    fn carried(&self, to: f64) -> Option<Carried<Rotation>> {
        let first = |of| Carried { of, retried: false };
        if to <= 0.0 {
            return Some(first(self.turn));
        }
        if let Some(normal) = self.normal {
            // However it bends between, in a plane it is the turn from the one tangent to the other.
            let (from, to) = (self.place(0.0)?.1.as_vec(), self.place(to)?.1.as_vec());
            let angle = atan2(normal.dot(from.cross(to)), from.dot(to));
            return Some(first(Rotation::about(normal, angle).after(&self.turn)));
        }
        if let Some(turn) = self.integrated(to, ACCURACY) {
            return Some(first(turn));
        }
        // Owed::PinRetry (RD112): at a sharp bend [`ACCURACY`] is below what the samples' rounding
        // leaves and the integration gives up; it is asked again for [`BENT_ACCURACY`] (the pin's
        // `spline_at`, #37374).
        let of = self.integrated(to, BENT_ACCURACY)?;
        Some(Carried { of, retried: true })
    }

    /// [`Span::carried`], integrated to `accuracy`.
    fn integrated(&self, to: f64, accuracy: f64) -> Option<Rotation> {
        let Rotation(start) = self.turn;
        // The nine numbers of the rotation less the start's: the integrator starts at zero.
        let columns = |y: &[f64; 9]| {
            let &[a, b, c, d, e, f, g, h, i] = y;
            let [x, y, z] = start;
            [
                x + Vec3::new(a, b, c),
                y + Vec3::new(d, e, f),
                z + Vec3::new(g, h, i),
            ]
        };
        let ode = OdeIntegrator {
            scale: Some([1.0; 9]),
            ..OdeIntegrator::new(accuracy, 1.0, 0.0)
        };
        let made = ode
            .integrate(0.0, to, |s, y: &[f64; 9]| {
                let spin = self
                    .derivs(s)
                    .map_or(Vec3::new(f64::NAN, 0.0, 0.0), |(v, a)| {
                        v.cross(a) * (1.0 / v.dot(v))
                    });
                let [p, q, r] = columns(y).map(|k| spin.cross(k));
                Ok::<_, Never>([p.x, p.y, p.z, q.x, q.y, q.z, r.x, r.y, r.z])
            })
            .ok()?;
        // Square and unit again: the integrator leaves them so to its accuracy only.
        let [x, _, z] = columns(&made.values);
        let frame = Frame::new(Point3::ORIGIN, z, x)?;
        Some(Rotation([*frame.x(), *frame.y(), *frame.z()]))
    }

    /// The station at `s`, its frame turned from the spline's start; `piece` for the refusals.
    fn station(&self, s: f64, piece: usize) -> Result<Carried<Station>, MakeError> {
        let (at, tangent) = self
            .place(s)
            .ok_or_else(|| refused(LoftRefusal::CenterlineStops { piece }))?;
        let Carried { of: turn, retried } = self
            .carried(s)
            .ok_or_else(|| refused(LoftRefusal::CenterlineFrame { piece }))?;
        Ok(Carried {
            of: Station { at, tangent, turn },
            retried,
        })
    }

    /// The parameter `want` along it, to within `aim`; `None` where no step reaches it.
    fn parameter(&self, want: f64, aim: f64) -> Option<f64> {
        let (mut lo, mut hi) = (0.0, 1.0);
        let mut s = (want / self.length).clamp(0.0, 1.0);
        for _ in 0..STATION_STEPS {
            let length = if s < 1.0 {
                self.length_to(s)?
            } else {
                self.length
            };
            let off = length - want;
            if off.abs() <= aim {
                return Some(s);
            }
            if off > 0.0 {
                hi = s;
            } else {
                lo = s;
            }
            let next = s - off / self.derivs(s)?.0.length();
            s = if lo < next && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        None
    }
}

/// The side a place of `[0, 1]` is read from, inside it.
fn inside(s: f64) -> Approach {
    if s < 1.0 {
        Approach::Above
    } else {
        Approach::Below
    }
}

impl Spline {
    /// `curve` measured, piece `index` of the centerline.
    fn of(
        curve: &NurbsCurve<3>,
        index: usize,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, MakeError> {
        let stops = || refused(LoftRefusal::CenterlineStops { piece: index });
        let unreached = || refused(LoftRefusal::CenterlineFrame { piece: index });
        let zone = res.zone().mm();
        let curve = curve.clamped().map_err(LoftError::from)?;
        let domain = curve.domain();
        let whole = Extent1d::new(0.0, 1.0).ok_or_else(unreached)?;
        let mut knots: Vec<f64> = curve.knots().to_vec();
        knots.dedup();
        let mut made = Self {
            spans: Vec::with_capacity(knots.len()),
            length: 0.0,
            end: Rotation::IDENTITY,
            turn: 0.0,
            corners: Vec::new(),
            retried: false,
        };
        for pair in knots.windows(2) {
            let &[lo, hi] = pair else { continue };
            stop.check()?;
            let over = Extent1d::new(lo, hi).ok_or_else(unreached)?;
            let own = unit(&curve.trimmed_direct(over).map_err(LoftError::from)?)?;
            // No point of it is proved to stop, or one may: a tangent there is no tangent.
            if Curve::Nurbs(Arc::new(own.clone()))
                .stop_within(whole, zone, budget, stop)
                .map_err(LoftError::from)?
                .is_some()
            {
                return Err(stops());
            }
            let size = own
                .points()
                .iter()
                .flatten()
                .fold(1.0_f64, |m, x| m.max(x.abs()));
            let normal = match own.planarity(NEAR * size) {
                Planarity::Flat { normal, .. } => Vec3::from_array(normal).normalized(),
                Planarity::NotFlat { .. } | Planarity::NoPlane => None,
            };
            let mut span = Span {
                curve: own,
                start: made.length,
                length: 0.0,
                turn: made.end,
                bent: made.turn,
                normal,
            };
            if let Some(before) = made.spans.last() {
                let (p, arrives) = before.place(1.0).ok_or_else(stops)?;
                let (q, leaves) = span.place(0.0).ok_or_else(stops)?;
                let gap = p.distance(q);
                if gap > zone {
                    return Err(FrameError::Gap { index, gap }.into());
                }
                if !joined(arrives, leaves) {
                    made.corners.push(made.length);
                }
            }
            span.length = span.length_to(1.0).ok_or_else(unreached)?;
            let end = made.length + span.length;
            // A span that adds nothing to the length has no station inside it.
            if !(end.is_finite() && end > made.length) {
                return Err(unreached());
            }
            made.turn += span
                .tangent_turn(1.0, (hi - lo) / domain.length())
                .ok_or_else(unreached)?;
            let end_turn = span.carried(1.0).ok_or_else(unreached)?;
            made.end = end_turn.of;
            made.retried |= end_turn.retried;
            made.length = end;
            made.spans.push(span);
        }
        if made.length > zone {
            Ok(made)
        } else {
            Err(stops())
        }
    }

    /// The span at the fraction `f` of its length and the parameter there: at a knot, the start of
    /// the span after it. `against` compares a knot's fraction of the length with the place asked
    /// for, by the caller's own fractions: `f` may have been rounded on its way here.
    fn placed(
        &self,
        f: f64,
        index: usize,
        against: impl Fn(f64) -> Ordering,
    ) -> Result<(&Span, f64), MakeError> {
        let (after, span, meets) = self
            .spans
            .iter()
            .rev()
            .enumerate()
            .map(|(after, s)| (after, s, against(s.start / self.length)))
            .find(|(.., meets)| meets.is_le())
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let s = if meets.is_eq() {
            0.0
        } else if after == 0 && f >= 1.0 {
            1.0
        } else {
            let want = (self.length * f - span.start).clamp(0.0, span.length);
            span.parameter(want, ACCURACY * self.length)
                .ok_or_else(|| refused(LoftRefusal::CenterlineFrame { piece: index }))?
        };
        Ok((span, s))
    }

    /// The station at the fraction `f` of its length ([`Spline::placed`]).
    fn at(
        &self,
        f: f64,
        index: usize,
        against: impl Fn(f64) -> Ordering,
    ) -> Result<Station, MakeError> {
        let (span, s) = self.placed(f, index, against)?;
        Ok(span.station(s, index)?.of)
    }

    /// The fractions of its length at which it may meet a plane ([`Centerline::plane_crossings`],
    /// which holds each to the plane): where a span's search finds a zero or cannot rule one out,
    /// and a knot the plane parts the two sides of. Those within the zone of each other along the
    /// curve are one.
    fn plane_crossings(
        &self,
        origin: Point3,
        normal: UnitVec3,
        index: usize,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, MakeError> {
        let zone = res.zone().mm();
        let unreached = || refused(LoftRefusal::CenterlineFrame { piece: index });
        let whole = Extent1d::new(0.0, 1.0).ok_or_else(unreached)?;
        let height = |span: &Span, s: f64| {
            let (p, _) = span.place(s).ok_or_else(unreached)?;
            Ok::<_, MakeError>((p - origin).dot(normal.as_vec()))
        };
        let size = self
            .spans
            .iter()
            .flat_map(|s| s.curve.points())
            .map(|&p| Point3::from_array(p).to_vec().length())
            .fold(origin.to_vec().length().max(1.0), f64::max);
        let plane = Property::Plane { origin, normal };
        // Stretches of the length, in order, each a place or a run along the plane.
        let mut met: Vec<[f64; 2]> = Vec::new();
        let mut ends: Option<[f64; 2]> = None;
        for span in &self.spans {
            let [from, to] = [height(span, 0.0)?, height(span, 1.0)?];
            if let Some([_, before]) = ends
                && (before > 0.0) != (from > 0.0)
            {
                met.push([span.start; 2]);
            }
            ends = Some([ends.map_or(from, |[first, _]| first), to]);
            let zeros = Curve::Nurbs(Arc::new(span.curve.clone()))
                .property_zeros(whole, plane, (NEAR * size).min(zone), budget, stop)
                .map_err(LoftError::from)?;
            for zero in zeros {
                let along = |s| Some(span.start + span.length_to(s)?);
                met.push(match zero {
                    Zero::At(s) | Zero::Near(s) => [along(s).ok_or_else(unreached)?; 2],
                    Zero::Along(e) => [
                        along(e.min()).ok_or_else(unreached)?,
                        along(e.max()).ok_or_else(unreached)?,
                    ],
                });
            }
        }
        met.sort_by(|a, b| a[0].total_cmp(&b[0]));
        met.dedup_by(|next, last| {
            let one = next[0] - last[1] <= zone;
            if one {
                last[1] = last[1].max(next[1]);
            }
            one
        });
        if met.iter().any(|[a, b]| b - a > zone) {
            return Err(FrameError::InPlane { index }.into());
        }
        let [on0, on1] = ends.map_or([false; 2], |e| e.map(|h| h.abs() <= zone));
        let mut out = Vec::new();
        if on0 {
            out.push(0.0);
        }
        for [a, b] in met {
            let at = 0.5 * (a + b);
            if (on0 && at <= zone) || (on1 && self.length - at <= zone) {
                continue;
            }
            let f = at / self.length;
            if f > 0.0 && f < 1.0 {
                out.push(f);
            }
        }
        if on1 {
            out.push(1.0);
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use scx_num::fmath::{asinh, atan};
    use scx_nurbs::KnotVector;

    use super::*;

    fn curve(degree: usize, knots: &[f64], points: &[[f64; 2]]) -> Spline {
        let made = NurbsCurve::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            points.iter().map(|&[x, y]| [x, y, 0.0]).collect(),
            None,
        );
        let res = scx_brep::Document::default().resolution();
        let mut budget = Budget::unlimited();
        Spline::of(&made.unwrap(), 0, res, &mut budget, &Stop::new()).unwrap()
    }

    /// The centerline of one spline.
    fn alone(c: Spline) -> Centerline {
        Centerline {
            length: c.length,
            corners: Vec::new(),
            runs: vec![Run {
                first: 0,
                start: 0.0,
                length: c.length,
                before: Rotation::IDENTITY,
                of: Of::Nurbs(c),
            }],
        }
    }

    fn crossings(line: &Centerline, x: f64) -> Result<Vec<f64>, MakeError> {
        let normal = Vec3::X.normalized().unwrap();
        let res = scx_brep::Document::default().resolution();
        let at = Point3::new(x, 0.0, 0.0);
        line.plane_crossings(at, normal, res, &mut Budget::unlimited(), &Stop::new())
    }

    fn off(a: &Rotation, b: &Rotation) -> f64 {
        (0..3)
            .map(|i| (a.0[i] - b.0[i]).length())
            .fold(0.0, f64::max)
    }

    /// Solidcore's `a_spline_centerline_uses_exact_crossings_and_planar_transport`: the parabola
    /// `(20 t, 4 t (1 - t))` meets x = 10 half way along by its symmetry, at (10, 1), and in its
    /// plane the frame turns about the plane's normal, back again where the tangent does.
    #[test]
    fn a_parabola_is_crossed_at_its_middle_and_turned_in_its_plane() {
        let c = curve(
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            &[[0.0, 0.0], [10.0, 2.0], [20.0, 0.0]],
        );
        let line = alone(c);
        let met = crossings(&line, 10.0).unwrap();
        assert!(met.len() == 1 && (met[0] - 0.5).abs() < 1e-10, "{met:?}");
        let middle = line.at(0.5).unwrap();
        assert!(middle.at.distance(Point3::new(10.0, 1.0, 0.0)) < 1e-9);
        // From the slope 0.2 to 0, and to -0.2.
        let z = Vec3::Z.normalized().unwrap();
        for (u, angle) in [(0.5, -atan(0.2)), (1.0, -2.0 * atan(0.2))] {
            let turn = line.at(u).unwrap().turn;
            assert!(off(&turn, &Rotation::about(z, angle)) < 1e-10, "{turn:?}");
        }
    }

    /// Solidcore's `a_spline_that_bends_the_other_way_has_its_whole_turn`: 45 degrees to
    /// `-atan(1/2)` at its middle, where its curvature is zero, and back.
    #[test]
    fn a_spline_that_bends_the_other_way_has_its_whole_turn() {
        let points = [[0.0, 0.0], [1.0, 1.0], [2.0, -1.0], [3.0, 0.0]];
        let c = curve(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &points);
        let want = 2.0 * (atan(1.0) + atan(0.5));
        assert!((c.turn - want).abs() < 2e-6, "{} against {want}", c.turn);
    }

    /// Solidcore's `a_spline_s_frame_passes_a_sharp_bend_in_space`, its two cubics (#37374): the
    /// frame arrives as a rotation that carries the first tangent to the last.
    #[test]
    fn a_frame_passes_a_sharp_bend_in_space() {
        for net in [
            [
                [4.86, 2.14, 1.84],
                [0.69, 8.41, 2.91],
                [1.64, 0.56, 7.99],
                [3.24, 8.52, 0.11],
            ],
            [
                [2.07, 5.49, 3.88],
                [1.46, 9.7, 3.0],
                [5.48, 1.33, 6.04],
                [3.65, 1.96, 4.33],
            ],
        ] {
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(knots, net.to_vec(), None).unwrap();
            let res = scx_brep::Document::default().resolution();
            let mut budget = Budget::unlimited();
            let line = alone(Spline::of(&c, 0, res, &mut budget, &Stop::new()).unwrap());
            let (first, last) = (line.at(0.0).unwrap(), line.at(1.0).unwrap());
            let off = last.turn.apply(first.tangent.as_vec()) - last.tangent.as_vec();
            assert!(off.length() < 1e-8, "{net:?}: {:?}", last.turn);
            assert!(last.turn.defect() < 1e-8, "{net:?}: {:?}", last.turn);
            assert!(line.is_retried());
            for i in 1..40 {
                let s = line.at(f64::from(i) / 40.0).unwrap();
                let off = s.turn.apply(first.tangent.as_vec()) - s.tangent.as_vec();
                assert!(off.length() < 1e-8, "{net:?} at {i}: {:?}", s.turn);
            }
        }
    }

    /// Solidcore's `a_flat_spline_s_frame_is_turned_in_its_plane` (#37374): a cubic in a tilted
    /// plane that bends both ways and ends square to its start. Reached in its plane, its frame is
    /// the integration's; lifted out of the plane it has no such turn.
    #[test]
    fn a_flat_span_is_turned_in_its_plane() {
        let (x, y) = (Vec3::new(0.6, 0.0, 0.8), Vec3::Y);
        let spline = |lift: f64| {
            let flat = [(0.0, 0.0), (1.0, 1.0), (2.0, -1.0), (3.0, -2.0)];
            let mut net = flat.map(|(a, b)| x * a + y * b);
            net[3] += x.cross(y) * lift;
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(knots, net.map(|p| [p.x, p.y, p.z]).to_vec(), None).unwrap();
            let res = scx_brep::Document::default().resolution();
            Spline::of(&c, 0, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        assert!(spline(0.1).spans[0].normal.is_none());
        let turned = spline(0.0).spans[0].clone();
        assert!(turned.normal.is_some());
        let carried = |to: f64| turned.carried(to).unwrap().of;
        for to in [0.25, 0.5, 1.0] {
            let (a, b) = (carried(to), turned.integrated(to, ACCURACY).unwrap());
            assert!(off(&a, &b) < 1e-10, "{a:?} against {b:?}");
        }
        let ends = [0.0, 1.0].map(|s| turned.place(s).unwrap().1.as_vec());
        assert!(ends[0].dot(ends[1]).abs() < 1e-14);
        assert!((carried(1.0).apply(ends[0]) - ends[1]).length() < 1e-14);
    }

    /// A span is followed on the numbers the curve was given with. A line of 10 at x = 2^40 whose
    /// homogeneous x is `3 C / 2 + d` over the weight 3/2 (`C = 2^40`, `d = 2^-12`): its quotient
    /// rounds, and a span made again from the points and weights lies 2 d / 3 = 1.6e-4 mm away.
    #[test]
    fn a_span_keeps_the_homogeneous_points_it_was_given() {
        let two = |n: u32| f64::from(1u32 << n);
        let (far, d) = (two(20) * two(20), 1.0 / two(12));
        let x = 1.5 * far + d;
        assert_ne!((x / 1.5) * 1.5, x);
        let given = vec![[x, 0.0, 0.0], [x, 15.0, 0.0]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::from_homogeneous(knots, given.clone(), vec![1.5; 2]).unwrap();
        let res = scx_brep::Document::default().resolution();
        let line = Spline::of(&c, 0, res, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let own = &line.spans[0].curve;
        assert_eq!(own.weighted_points(), Some(&given[..]));
        assert_eq!(own.weights(), Some(&[1.5; 2][..]));
        // Read near its own place, where the numbers do not round: 2 d / 3 past C, half way up.
        let (near, _) = own.less([far, 0.0, 0.0]).unwrap();
        let [x, y, _] = near.point(0.5, Approach::Above).unwrap();
        assert!((x - 2.0 * d / 3.0).abs() < 1e-15 && y == 5.0, "{x} {y}");
    }

    /// The fraction this centerline gives a joint or a knot is that joint: the start of what is
    /// after it, to the bit, though the fraction times the length can round to before it (15 / 22
    /// of 22 does). A bend of 15 and 7 alone, and after two lines with a corner.
    #[test]
    fn a_joint_is_the_start_of_what_is_after_it() {
        let bend = |x: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 1.0, 1.0]).unwrap();
            let points = vec![[x, 0.0, 0.0], [x + 15.0, 0.0, 0.0], [x + 15.0, 7.0, 0.0]];
            CenterlinePiece::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let leg = |a: [f64; 2], b: [f64; 2]| {
            CenterlinePiece::Path(Piece::Line {
                from: Point3::new(a[0], a[1], 0.0),
                to: Point3::new(b[0], b[1], 0.0),
            })
        };
        let of = |pieces: &[CenterlinePiece]| {
            let res = scx_brep::Document::default().resolution();
            Centerline::new(pieces, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let mut rounded = 0;
        for i in 0..20 {
            let x = f64::from(i);
            // The corners, in order, each with what leaves it.
            let (line, corners) = if i == 0 {
                (of(&[bend(0.0)]), vec![([15.0, 0.0], Vec3::Y)])
            } else {
                let pieces = [
                    leg([0.0, -3.0], [0.0, 0.0]),
                    leg([0.0, 0.0], [x, 0.0]),
                    bend(x),
                ];
                let after = vec![([0.0, 0.0], Vec3::X), ([x + 15.0, 0.0], Vec3::Y)];
                (of(&pieces), after)
            };
            assert_eq!(line.corners().len(), corners.len());
            let mut named: Vec<_> = line.corners().iter().copied().zip(corners).collect();
            if let Some(&joint) = line.joints().last().filter(|_| i > 0) {
                named.push((joint, ([x, 0.0], Vec3::X)));
            }
            for (u, ([x, y], leaves)) in named {
                let s = line.at(u).unwrap();
                assert_eq!(s.at, Point3::new(x, y, 0.0), "{i}: {u}");
                assert_eq!(s.tangent.as_vec(), leaves, "{i}: {u}");
            }
            let last = line.runs.last().unwrap();
            let Of::Nurbs(spline) = &last.of else {
                panic!("no spline")
            };
            let start = last.start + spline.spans[1].start;
            rounded += usize::from(line.corners().last().unwrap() * line.length < start);
        }
        assert!(rounded > 0, "no fraction rounds to before its corner");
    }

    /// Solidcore's `a_tiny_last_spline_span_does_not_repeat_the_frame_rotation` and
    /// `a_tiny_last_spline_span_keeps_its_length_and_stations`. The first span, `(2 t, t^2)`,
    /// is `sqrt 2 + asinh 1` long and turns 45 degrees; the last, 1e-13 of the parameter wide,
    /// runs on straight for `2 sqrt 2`, along `y = x - 1`.
    #[test]
    fn a_tiny_last_span_keeps_its_length_its_frame_and_its_stations() {
        let knot = 1.0 - 1e-13;
        let points = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0], [3.0, 2.0], [4.0, 3.0]];
        let c = curve(2, &[0.0, 0.0, 0.0, knot, knot, 1.0, 1.0, 1.0], &points);
        let want = 3.0 * 2f64.sqrt() + asinh(1.0);
        assert!((c.length - want).abs() < 1e-9 * want, "{}", c.length);
        let z = Vec3::Z.normalized().unwrap();
        let turned = Rotation::about(z, core::f64::consts::FRAC_PI_4);
        let line = alone(c);
        assert!(off(&line.at(1.0).unwrap().turn, &turned) < 1e-10);
        // The same curve cut at that knot, its tail a line over [0, 1].
        let nurbs = |degree, knots: Vec<f64>, points: &[[f64; 3]]| {
            let knots = KnotVector::new(degree, knots).unwrap();
            let made = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            CenterlinePiece::Nurbs(Arc::new(made))
        };
        let bend = [[0.0; 3], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0]];
        let cut = Centerline::new(
            &[
                nurbs(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &bend),
                nurbs(1, vec![0.0, 0.0, 1.0, 1.0], &[bend[2], [4.0, 3.0, 0.0]]),
            ],
            scx_brep::Document::default().resolution(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // The tail is 901 floats of the parameter wide: 0.9999 of the length is 0.16 of one from
        // its end.
        for f in [0.3, 0.5, 0.99, 0.999, 0.9999] {
            let back = (1.0 - f) * want / 2f64.sqrt();
            let p = line.at(f).unwrap().at;
            assert!(p.distance(cut.at(f).unwrap().at) < 1e-9, "{f}: {p:?}");
            if f < 0.45 {
                continue;
            }
            let there = Point3::new(4.0 - back, 3.0 - back, 0.0);
            assert!(p.distance(there) < 1e-9, "{f}: {p:?}, not {there:?}");
            // The plane square to x there is met there, and nowhere else.
            let met = crossings(&line, there.x).unwrap();
            assert!(met.len() == 1 && (met[0] - f).abs() < 1e-9, "{f}: {met:?}");
        }
        // The plane through the knot is met once, though both spans end on it.
        let knot = crossings(&line, 2.0).unwrap();
        assert_eq!(knot.len(), 1, "{knot:?}");
    }

    /// A line to x = 10 and a spline on from 8e-6 past it, within the zone of 1e-5. The station at
    /// the joint is the spline's start. A plane between the two is met there once; one 5e-6 before
    /// the line's end is on the line's end by the zone's rule and 1.3e-5 from the spline's start,
    /// so it has no station on it and is refused, not placed off it.
    #[test]
    fn a_crossing_at_a_joint_with_a_gap_is_on_the_plane_or_refused() {
        let from = 10.0 + 8e-6;
        let on = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[from, 0.0, 0.0], [20.0, 0.0, 0.0]],
            None,
        );
        let before = Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(10.0, 0.0, 0.0),
        };
        let line = Centerline::new(
            &[before.into(), CenterlinePiece::Nurbs(Arc::new(on.unwrap()))],
            scx_brep::Document::default().resolution(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let met = crossings(&line, 10.0 + 4e-6).unwrap();
        assert_eq!(met.len(), 1, "{met:?}");
        assert!((line.at(met[0]).unwrap().at.x - from).abs() < 1e-12);
        let e = crossings(&line, 10.0 - 5e-6).unwrap_err();
        assert_eq!(e, refused(LoftRefusal::CenterlineFrame { piece: 1 }));
    }
}
