// Derived from solidcore `solidcore/crates/solidcore/src/sweep/section_blend.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). SolidCraft's
// `loft_blend` (`crates/kernel/src/loft_blend.rs` at 52afe21) and the Hermite rows of its
// `bridge::section`, moved into the kernel so no application builds the surface.
// Changes: the spans are built on the sections' control columns along `v` (interpolation along
// `v` is linear, so this is the pin's net); typed errors; no section/station caps; the end
// derivatives only where the end's order holds them (a G0 end's frames are ignored); the
// definition record, frames builders and open-section turns are MK12b's.

//! The multi-section blend (research 75 §7, task MK12): one B-spline surface through ordered
//! cross-sections that leaves the first and the last of them with the continuity their frames
//! ask for, G0 to G3.
//!
//! **The surface.** The sections run along `u`, each sampled at the same stations along `v`.
//! Section `i` sits at `u = i / (n - 1)` and the surface passes through every station of it.
//! Each section is the curve through its stations (degree `min(3, stations - 1)`, parameters
//! `s / (stations - 1)`, averaged knots), so all sections share one knot vector along `v`.
//! Along `u` the knots are clamped at both ends and repeated `degree` times at every interior
//! section, so every span between two neighbouring sections is one Bezier (the pin's
//! `loft_blend`, PF1569) whose leading and trailing control rows are the Hermite rows of the
//! conditions its two sections hold: position, tangent, curvature and change of curvature,
//! scaled to the span's interval `1 / (n - 1)`. A span whose two sections hold fewer conditions
//! than the degree is elevated exactly. Interpolation along `v` is linear and the same for every
//! row, so the rows are built on the sections' control columns (and the ends' derivatives as
//! control columns through their stations): the pin's net, whose row at section `i` is that
//! section's curve exactly.
//!
//! **The ends.** The first and last section hold what their [`EndOrder`] asks, from the
//! caller's frames: the tangent `leave * speed`, the curvature `bend * speed^2` and the change
//! of curvature from `bend_change` (only its part square to the tangent holds the condition;
//! the rest is a reparametrisation and is left zero). The speed is the station's chord to the
//! neighbouring section over 3, times `1 + crown`, over the interval `1 / (n - 1)`. The last
//! section's frames point back into the blend, so its odd derivatives turn round.
//!
//! **Interior sections** take only their positions from the caller: the run's tangent there is
//! the secant of the two neighbouring sections, its curvature their second difference, and its
//! change of curvature their third difference (symmetric with two sections on each side, else
//! the four-point stencil the sections reach, #13447). The two spans meeting there hold the same
//! rows, so the joint is C3 along `u` with four or more sections, and C2 with three (no fourth
//! section to take the third difference over).
//!
//! **The degree along `u`** is the largest `c + c' - 1` over the spans, `c` and `c'` the
//! conditions at a span's two sections (G0 is 1, an interior section 3 or 4): two G0 sections
//! are degree 1, the ruled surface; at most 7, so the pin's dropping of interior conditions
//! above its own degree cap never applies. A family of sections on a quadratic, with the ends' frames
//! its own, is that quadratic exactly (the differences are exact on it).
//!
//! **Refused**, naming why: fewer than two sections; fewer than 2 stations, or sections of
//! different station counts; a frame that is not finite; a crown outside `-0.9 ..= 3`; a
//! `leave` of no length at an end that uses it; two neighbouring sections that meet at a
//! station. The two floors (a tangent's length and a chord) are exact tests, never an adjusted
//! input.

use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{self, End, FitError};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::{Net, NurbsSurfaceError};
use scx_surface::SurfaceError;
use scx_surface::certificate::{Node, SpanBound, span_bound};

/// Fewest stations a cross-section is sampled at (a straight line across it).
pub const MIN_STATIONS: usize = 2;

/// One station of a cross-section: its point and, at the first and last section, how the blend
/// leaves it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionFrame {
    /// The point.
    pub p: Point3,
    /// The direction the blend leaves in, towards the next section (at the last section, back
    /// into the blend, towards the section before). Its length is ignored.
    pub leave: Vec3,
    /// The curvature vector the blend takes along `leave` (zero for a straight start).
    pub bend: Vec3,
    /// The arc-length derivative of `bend` along `leave`.
    pub bend_change: Vec3,
}

impl SectionFrame {
    /// A station that holds nothing beyond its point (for G0 ends and interior sections).
    #[must_use]
    pub const fn at(p: Point3) -> Self {
        Self {
            p,
            leave: Vec3::new(0.0, 0.0, 0.0),
            bend: Vec3::new(0.0, 0.0, 0.0),
            bend_change: Vec3::new(0.0, 0.0, 0.0),
        }
    }
}

/// The continuity a blend holds at its first or last section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EndOrder {
    /// Position.
    G0,
    /// Position and tangent direction.
    G1,
    /// And curvature.
    G2,
    /// And change of curvature.
    G3,
}

impl EndOrder {
    /// The conditions held: 1 to 4 (position, tangent, curvature, change of curvature).
    #[must_use]
    pub const fn conditions(self) -> usize {
        match self {
            Self::G0 => 1,
            Self::G1 => 2,
            Self::G2 => 3,
            Self::G3 => 4,
        }
    }
}

/// Which input is wrong.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BlendRefusal {
    /// Fewer than two sections.
    Sections {
        /// How many were given.
        count: usize,
    },
    /// A section with fewer than [`MIN_STATIONS`] stations.
    Stations {
        /// How many the first section has.
        count: usize,
    },
    /// A section whose station count differs from the first's.
    Uneven {
        /// The section.
        section: usize,
        /// Its stations.
        count: usize,
        /// The first section's.
        expected: usize,
    },
    /// A crown not in `-0.9 ..= 3` (or not finite).
    Crown {
        /// 0 for the first section's, 1 for the last's.
        end: usize,
        /// The value.
        value: f64,
    },
    /// A frame with a coordinate that is not finite.
    NotFinite {
        /// The section.
        section: usize,
        /// The station.
        station: usize,
    },
    /// An end's `leave` has no length where its order uses it.
    NoDirection {
        /// 0 for the first section, 1 for the last.
        end: usize,
        /// The station.
        station: usize,
    },
    /// Two neighbouring sections meet at a station: no room for a blend there.
    Meet {
        /// The earlier section.
        section: usize,
        /// The station.
        station: usize,
    },
    /// A derivative the end holds is not finite (a tangent without room for the change of
    /// curvature, or an overflow).
    Derivative {
        /// 0 for the first section, 1 for the last.
        end: usize,
        /// The station.
        station: usize,
    },
    /// A section of a closed blend whose last station is not its first: it is no ring.
    NotClosed {
        /// The section.
        section: usize,
    },
    /// Places along `v`, held stations or slopes that do not describe the sections' stations
    /// ([`HeldStations`]).
    Held,
    /// A section of a closed blend between held stations that does not leave its seam as it comes
    /// back to it: its two slopes there differ, or at the first or last section what its order
    /// holds (the direction it leaves in, its bend, the change of that).
    Seam {
        /// The section.
        section: usize,
    },
    /// A blend between held stations whose numbers cannot hold what is asked at a section, or
    /// beside it: a slope along `v` at a held station, or what an end's order holds, is so small
    /// beside the coordinates that it is rounded away or turned, as with stations 1e-13 apart
    /// 10,000 from the origin. Also a ring whose slope along `v` comes so near to nothing somewhere
    /// along its seam that its two sides can't be shown to run on there, as where a section turned
    /// by half a turn faces the one before.
    Rounded {
        /// The section.
        section: usize,
    },
}

/// Why no blend was made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BlendError {
    /// The input is wrong.
    Refused(BlendRefusal),
    /// A fit through a section's stations or derivatives failed. A context frame.
    Station(FitError),
    /// The fitted sections are not compatible curves. A context frame.
    Curves(NurbsError),
    /// The surface's net across the sections could not be made. A context frame.
    Net(NurbsSurfaceError),
    /// A step failed through the module's own fault. A bug.
    Defect {
        /// The step.
        why: &'static str,
    },
}

impl BlendError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Station(e) => e.kind(),
            Self::Curves(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(BlendRefusal::Sections { .. }) => "blend_sections",
            Self::Refused(BlendRefusal::Stations { .. }) => "blend_stations",
            Self::Refused(BlendRefusal::Uneven { .. }) => "blend_uneven",
            Self::Refused(BlendRefusal::Crown { .. }) => "blend_crown",
            Self::Refused(BlendRefusal::NotFinite { .. }) => "blend_not_finite",
            Self::Refused(BlendRefusal::NoDirection { .. }) => "blend_no_direction",
            Self::Refused(BlendRefusal::Meet { .. }) => "blend_meet",
            Self::Refused(BlendRefusal::Derivative { .. }) => "blend_derivative",
            Self::Refused(BlendRefusal::NotClosed { .. }) => "blend_not_closed",
            Self::Refused(BlendRefusal::Held) => "blend_held",
            Self::Refused(BlendRefusal::Seam { .. }) => "blend_seam",
            Self::Refused(BlendRefusal::Rounded { .. }) => "blend_rounded",
            Self::Station(_) => "blend_station_fit",
            Self::Curves(_) => "blend_curves",
            Self::Net(_) => "blend_net",
            Self::Defect { .. } => "blend_defect",
        }
    }
}

impl fmt::Display for BlendError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => match r {
                BlendRefusal::Sections { count } => {
                    write!(f, "a blend runs through at least 2 sections, not {count}")
                }
                BlendRefusal::Stations { count } => {
                    write!(f, "a cross-section takes at least 2 stations, not {count}")
                }
                BlendRefusal::Uneven {
                    section,
                    count,
                    expected,
                } => write!(
                    f,
                    "section {section} has {count} stations, the first has {expected}"
                ),
                BlendRefusal::Crown { end, value } => {
                    write!(f, "the crown {value} of end {end} is not in -0.9 ..= 3")
                }
                BlendRefusal::NotFinite { section, station } => {
                    write!(f, "station {station} of section {section} is not finite")
                }
                BlendRefusal::NoDirection { end, station } => {
                    write!(f, "end {end} leaves station {station} in no direction")
                }
                BlendRefusal::Meet { section, station } => write!(
                    f,
                    "sections {section} and {} meet at station {station}",
                    section + 1
                ),
                BlendRefusal::Derivative { end, station } => write!(
                    f,
                    "end {end} holds a derivative at station {station} that is not finite"
                ),
                BlendRefusal::NotClosed { section } => write!(
                    f,
                    "section {section} of a closed blend does not end where it starts"
                ),
                BlendRefusal::Held => {
                    f.write_str("the held stations do not describe the sections' stations")
                }
                BlendRefusal::Seam { section } => write!(
                    f,
                    "section {section} of a closed blend leaves its seam another way than it comes back to it"
                ),
                BlendRefusal::Rounded { section } => write!(
                    f,
                    "what section {section} of a blend holds is lost in the rounding of its coordinates"
                ),
            },
            Self::Station(_) => f.write_str("a section's stations could not be fitted"),
            Self::Curves(_) => f.write_str("the sections are not compatible curves"),
            Self::Net(_) => f.write_str("the net across the sections could not be made"),
            Self::Defect { why } => write!(f, "internal defect: {why}"),
        }
    }
}

impl std::error::Error for BlendError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Station(e) => Some(e),
            Self::Curves(e) => Some(e),
            Self::Net(e) => Some(e),
            _ => None,
        }
    }
}

/// A blend and how far it misses its stations.
#[derive(Debug, Clone, PartialEq)]
pub struct Blended {
    /// The surface: section `i` of `n` is `S(i / (n - 1), .)`, the stations along `v` at
    /// `s / (stations - 1)`, or where [`HeldStations::at`] puts them.
    pub surface: NurbsSurface<3>,
    /// A bound of `|S(u_i, v) - C_i(v)|` over every section curve `C_i` and every `v`: zero,
    /// as the surface's row at each section is that section's curve (knots repeated there).
    pub through: f64,
    sections: CompatibleCurves<3>,
}

impl Blended {
    /// The curve through section `i`'s stations (the surface's `u = i / (n - 1)` row is within
    /// [`Blended::through`] of it), or `None` past the last.
    #[must_use]
    pub fn section(&self, i: usize) -> Option<NurbsCurve<3>> {
        self.sections.curve(i)
    }

    /// The sections' count.
    #[must_use]
    pub fn count(&self) -> usize {
        self.sections.count()
    }

    /// A proved bound of the distance between the surface and section `i`'s curve as a rail
    /// (`scx_surface::certificate::span_bound`, the correspondence `u = i / (n - 1)`, `v = t`):
    /// the same quantity [`Blended::through`] bounds, from the surface's own patches, so it
    /// also holds for a surface that was edited since. `None` for `i` past the last section.
    ///
    /// # Errors
    ///
    /// As `span_bound`.
    pub fn rail_bound(
        &self,
        i: usize,
        tol: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<SpanBound>, SurfaceError> {
        let Some(rail) = self.section(i) else {
            return Ok(None);
        };
        let n = self.count();
        #[allow(clippy::cast_precision_loss)] // a count of sections
        let u = if i + 1 == n {
            1.0
        } else {
            i as f64 / (n - 1) as f64
        };
        let (t0, t1) = (rail.domain().min(), rail.domain().max());
        let a = Node {
            t: t0,
            uv: Point2::new(u, t0),
        };
        let b = Node {
            t: t1,
            uv: Point2::new(u, t1),
        };
        span_bound(&self.surface, &rail, a, b, tol, budget, stop).map(Some)
    }
}

type Arr = [f64; 3];

fn arr(v: Vec3) -> Arr {
    [v.x, v.y, v.z]
}

fn parr(p: Point3) -> Arr {
    [p.x, p.y, p.z]
}

fn finite(a: Arr) -> bool {
    a.iter().all(|x| x.is_finite())
}

fn add(a: Arr, b: Arr) -> Arr {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: Arr, b: Arr) -> Arr {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: Arr, s: f64) -> Arr {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: Arr, b: Arr) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn length(a: Arr) -> f64 {
    dot(a, a).sqrt()
}

/// The third derivative a curve needs at an end so that the arc-length derivative of its
/// curvature vector is `target`, from its first two derivatives `d1`, `d2` there: only its part
/// square to the tangent holds the condition, the rest is a reparametrisation and is left zero.
/// `None` for a tangent of no length or a result that is not finite.
fn third_derivative(d1: Arr, d2: Arr, target: Arr) -> Option<Arr> {
    let sigma = length(d1);
    if !(sigma.is_finite() && sigma > 0.0) {
        return None;
    }
    let t = scale(d1, 1.0 / sigma);
    let tp = sub(
        scale(d2, 1.0 / sigma),
        scale(d1, dot(d1, d2) / (sigma * sigma * sigma)),
    );
    let nn = sub(d2, scale(t, dot(d2, t)));
    let r = sub(scale(tp, -dot(d2, t)), scale(t, dot(d2, tp)));
    let x = scale(
        add(
            sub(
                scale(target, fmath::powi(sigma, 5)),
                scale(r, sigma * sigma),
            ),
            scale(nn, 2.0 * dot(d1, d2)),
        ),
        1.0 / (sigma * sigma),
    );
    if !finite(x) {
        return None;
    }
    Some(sub(x, scale(t, dot(x, t))))
}

/// The derivatives one end holds at every station: `d[k]` the `(k + 1)`-th.
struct EndData {
    d: [Vec<Arr>; 3],
}

fn end_data(
    frames: &[SectionFrame],
    next: &[SectionFrame],
    order: EndOrder,
    crown: f64,
    step: f64,
    last: bool,
    end: usize,
) -> Result<EndData, BlendError> {
    let c = order.conditions();
    let mut d: [Vec<Arr>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (station, (f, n)) in frames.iter().zip(next).enumerate() {
        let leave = arr(f.leave);
        let len = length(leave);
        if c >= 2 && !(len.is_finite() && len > 0.0) {
            return Err(BlendError::Refused(BlendRefusal::NoDirection {
                end,
                station,
            }));
        }
        let unit = if len > 0.0 {
            scale(leave, 1.0 / len)
        } else {
            leave
        };
        let sign = if last { -1.0 } else { 1.0 };
        let chord = length(sub(parr(f.p), parr(n.p)));
        let speed = chord / 3.0 * (1.0 + crown) / step;
        let d1 = scale(unit, sign * speed);
        let d2 = scale(arr(f.bend), speed * speed);
        let d3 = if c >= 4 {
            let target = arr(f.bend_change);
            let got = if last {
                third_derivative(scale(d1, -1.0), d2, target).map(|x| scale(x, -1.0))
            } else {
                third_derivative(d1, d2, target)
            };
            got.ok_or(BlendError::Refused(BlendRefusal::Derivative {
                end,
                station,
            }))?
        } else {
            [0.0; 3]
        };
        if !(finite(d1) && finite(d2) && finite(d3)) {
            return Err(BlendError::Refused(BlendRefusal::Derivative {
                end,
                station,
            }));
        }
        let [a, b, e] = &mut d;
        a.push(d1);
        b.push(d2);
        e.push(d3);
    }
    Ok(EndData { d })
}

/// The stations of a blend whose sections' curvature jumps at some of them
/// ([`section_blend_held`]).
#[derive(Debug, Clone, Copy)]
pub struct HeldStations<'a> {
    /// Each station's place along `v`, rising from 0 to 1: evenly, to rounding, from each held
    /// station to the next.
    pub at: &'a [f64],
    /// The stations, by number, where the curvature may jump: rising, the first and the last
    /// station among them.
    pub held: &'a [usize],
    /// Each section's derivative along `v` at each held station: round a ring the last is the
    /// first again, to rounding.
    pub slopes: &'a [Vec<Vec3>],
    /// Whether the sections are rings: the last station is the first again.
    pub ring: bool,
}

/// How far a station may lie from its even place, in parts of the spacing: a slope read there is
/// off by about that part of itself. Beside it stands the rounding of a place in `0 ..= 1`.
const UNEVEN: f64 = 1e-9;

/// How far two vectors worked out in two ways may differ and be one, in parts of the larger: the
/// rounding of a few operations.
const ROUNDED: f64 = 16.0 * f64::EPSILON;

/// How far a derivative of the blend as stored may lie from the one asked for, in parts of it:
/// past that it was rounded away or turned. A control point's rounding 10,000 from the origin is
/// some 2e-12, so a tangent handle of 1e-6 is kept and one of 1e-8 is not.
const KEPT: f64 = 1e-5;

/// What a bend or a change of bend that an end holds is measured by beside its own size, in parts
/// of the tangent handle: with [`KEPT`] a slip of 1e-7 of the handle. A straight spline wall asks
/// for a bend of some 1e-31 of it, which is none. Within that slip a bend can be lost whole, one of
/// up to 1e-7 over the handle's length: 3e-3 per mm where the handle is 3e-5 long, 3e-7 at 0.3.
/// Ends 0.05 apart and 10,000 from the origin slip by up to 3e-8 at G3.
const BENT: f64 = 1e-2;

impl HeldStations<'_> {
    /// Whether this describes `sections` of `count` stations each ([`BlendRefusal::Held`]).
    fn describes(&self, sections: usize, count: usize) -> bool {
        let rising = self.at.len() == count
            && self.at.windows(2).all(|w| matches!(w, [a, b] if a < b))
            && self.at.first() == Some(&0.0)
            && self.at.last() == Some(&1.0);
        let held = self.held.windows(2).all(|w| matches!(w, [a, b] if a < b))
            && self.held.first() == Some(&0)
            && self.held.last().copied() == count.checked_sub(1);
        let slopes = self.slopes.len() == sections
            && (self.slopes.iter())
                .all(|s| s.len() == self.held.len() && s.iter().all(|&d| finite(arr(d))));
        // a ring of one other station goes there and back
        rising && held && slopes && (count > 2 || !self.ring) && self.even()
    }

    /// Whether the stations between each held one and the next are even, as the slopes of what an
    /// end holds are read ([`ONE_SIDED`]).
    fn even(&self) -> bool {
        self.held.windows(2).all(|w| {
            let &[a, b] = w else { return false };
            let Some(at @ [t0, .., t1]) = self.at.get(a..=b) else {
                return false;
            };
            #[allow(clippy::cast_precision_loss)] // counts of stations
            let each = (t1 - t0) / (b - a) as f64;
            at.iter().enumerate().all(|(k, t)| {
                #[allow(clippy::cast_precision_loss)]
                let off = t - (t0 + each * k as f64);
                off.abs() <= UNEVEN * each + 4.0 * f64::EPSILON
            })
        })
    }
}

/// Whether `a` and `b` are one vector to rounding, by their components: no square to overflow.
fn alike(a: Arr, b: Arr) -> bool {
    let most = (a.iter().chain(&b)).fold(0.0_f64, |m, x| m.max(x.abs()));
    a.iter()
        .zip(b)
        .all(|(x, y)| (x - y).abs() <= ROUNDED * most)
}

/// Whether what an end of `order` holds at its first station it holds at its last.
fn holds_alike(frames: &[SectionFrame], order: EndOrder) -> bool {
    let (Some(a), Some(b)) = (frames.first(), frames.last()) else {
        return false;
    };
    let unit = |v: Vec3| scale(arr(v), 1.0 / length(arr(v)));
    let c = order.conditions();
    (c < 2 || alike(unit(a.leave), unit(b.leave)))
        && (c < 3 || alike(arr(a.bend), arr(b.bend)))
        && (c < 4 || alike(arr(a.bend_change), arr(b.bend_change)))
}

/// Gives a ring's last station the first one's value, which it has to rounding.
fn shut(column: &mut [Arr]) {
    if let [first, .., last] = column {
        *last = *first;
    }
}

/// How the stations run along `v`: from one end of a section to the other, round a ring
/// whose last station is its first, or in stretches between held stations.
#[derive(Debug, Clone, Copy)]
enum Along<'a> {
    Open,
    Closed,
    Held(HeldStations<'a>),
}

impl Along<'_> {
    /// The curve through `data` at `t` along `v`, of `degree`: the averaged-knot fit of an
    /// open run, or round a ring the periodic cubic through every station but the last (which
    /// is the first again), its derivatives equal at its two ends (the pin's
    /// `bridge_round`, `CurveN::interpolate_closed`, #3458). The knots depend on `t` only, so
    /// every column of one blend shares them.
    ///
    /// Between held stations each stretch is the cubic spline through its stations with the
    /// slopes `slopes` at its two ends (those the data have there, [`held_slopes`], where none
    /// are given).
    fn fit(
        self,
        data: &[Arr],
        t: &[f64],
        degree: usize,
        slopes: Option<&[Arr]>,
    ) -> Result<(KnotVector, Vec<Arr>), BlendError> {
        let whole = match self {
            Self::Open => fit::interpolate(data, t, degree, &End::Point, &End::Point),
            Self::Closed => fit::interpolate_periodic(
                data.get(..data.len().saturating_sub(1)).unwrap_or_default(),
                t,
                degree,
            ),
            Self::Held(h) => {
                return if let Some(slopes) = slopes {
                    held_fit(data, t, degree, h.held, slopes)
                } else {
                    let slopes = held_slopes(data, t, h.held, h.ring)?;
                    held_fit(data, t, degree, h.held, &slopes)
                };
            }
        }
        .map_err(BlendError::Station)?;
        Ok((whole.knot_vector().clone(), whole.points().to_vec()))
    }

    /// The control column of the curve through `data` at `t` on `knots` (the derivative
    /// control column of that derivative along `v`).
    fn polygon(self, knots: &KnotVector, data: &[Arr], t: &[f64]) -> Result<Vec<Arr>, BlendError> {
        match self {
            Self::Open => fit::interpolate_on(knots, data, t, &End::Point, &End::Point)
                .map(|s| s.points().to_vec())
                .map_err(BlendError::Station),
            Self::Closed | Self::Held(_) => {
                let (own, points) = self.fit(data, t, knots.degree(), None)?;
                if own != *knots {
                    return Err(BlendError::Defect {
                        why: "a column fitted on other knots",
                    });
                }
                Ok(points)
            }
        }
    }
}

/// The weights that give the slope at the first of 2 to 5 even stations, times the spacing:
/// the one of the polynomial through them.
const ONE_SIDED: [&[f64]; 4] = [
    &[-1.0, 1.0],
    &[-1.5, 2.0, -0.5],
    &[-11.0 / 6.0, 3.0, -1.5, 1.0 / 3.0],
    &[-25.0 / 12.0, 4.0, -3.0, 4.0 / 3.0, -0.25],
];

/// The slopes of `data` at the held stations: at each the mean of the two slopes the stretches
/// beside it have there, each read from up to five of its own (even) stations; one alone at the
/// end of an open run.
fn held_slopes(
    data: &[Arr],
    t: &[f64],
    held: &[usize],
    ring: bool,
) -> Result<Vec<Arr>, BlendError> {
    let short = BlendError::Defect {
        why: "a held stretch without its stations",
    };
    // each stretch's slopes at its two ends
    let mut ends: Vec<[Arr; 2]> = Vec::with_capacity(held.len());
    for w in held.windows(2) {
        let &[a, b] = w else { return Err(short) };
        let (Some(d), Some(&t0), Some(&t1)) = (data.get(a..=b), t.get(a), t.get(b)) else {
            return Err(short);
        };
        let spans = b - a;
        let weights = *ONE_SIDED.get(spans.min(4).wrapping_sub(1)).ok_or(short)?;
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let each = spans as f64 / (t1 - t0);
        let sum = |points: &mut dyn Iterator<Item = &Arr>| {
            (points.zip(weights)).fold([0.0; 3], |s, (&q, &w)| add(s, scale(q, w)))
        };
        ends.push([
            scale(sum(&mut d.iter()), each),
            scale(sum(&mut d.iter().rev()), -each),
        ]);
    }
    let (Some(first), Some(last)) = (ends.first(), ends.last()) else {
        return Err(short);
    };
    let mean = |x: Arr, y: Arr| scale(add(x, y), 0.5);
    let turn = mean(last[1], first[0]);
    let mut out = vec![if ring { turn } else { first[0] }];
    for w in ends.windows(2) {
        let [x, y] = w else { return Err(short) };
        out.push(mean(x[1], y[0]));
    }
    out.push(if ring { turn } else { last[1] });
    Ok(out)
}

/// The curve through `data` at `t` in stretches between the `held` stations, each the cubic
/// spline with `slopes` at its ends, on one knot vector with a double knot at every held station
/// inside: the two sides have one tangent there and each its own curvature.
fn held_fit(
    data: &[Arr],
    t: &[f64],
    degree: usize,
    held: &[usize],
    slopes: &[Arr],
) -> Result<(KnotVector, Vec<Arr>), BlendError> {
    let short = BlendError::Defect {
        why: "a held stretch without its stations",
    };
    let mut knots: Vec<f64> = Vec::with_capacity(t.len() + held.len() + 2 * degree);
    let mut points: Vec<Arr> = Vec::with_capacity(t.len() + held.len() + degree);
    for (w, d) in held.windows(2).zip(slopes.windows(2)) {
        let (&[a, b], &[d0, d1]) = (w, d) else {
            return Err(short);
        };
        let (Some(q), Some(at)) = (data.get(a..=b), t.get(a..=b)) else {
            return Err(short);
        };
        let (start, end) = (End::Tangent { d1: d0 }, End::Tangent { d1 });
        let s = fit::interpolate(q, at, degree, &start, &end).map_err(BlendError::Station)?;
        // the clamped knots and the end point of the stretch before go: the point lies between
        // its neighbours as the two knot spans do, since the slopes agree, so a double knot
        // holds the same curve
        if points.pop().is_some() {
            knots.truncate(knots.len() - 2);
            knots.extend(s.knot_vector().knots().iter().skip(degree + 1));
            points.extend(s.points().iter().skip(1));
        } else {
            knots.extend(s.knot_vector().knots());
            points.extend(s.points());
        }
    }
    // the curve starts and ends at its first and last station: as given, not as the solve has them
    // to rounding, so a ring is shut
    if let ([start, .., end], [first, .., last]) = (points.as_mut_slice(), data) {
        (*start, *end) = (*first, *last);
    }
    let knots = KnotVector::new(degree, knots).map_err(|e| BlendError::Station(e.into()))?;
    Ok((knots, points))
}

/// The blend through `sections` (each a list of stations), holding `orders` at the first and
/// last section with the crowns `crown` (`-0.9 ..= 3`: the speed leaving each end is the
/// chord to the neighbouring section over 3, times `1 + crown`).
///
/// # Errors
///
/// [`BlendError::Refused`] for input that is not a blend (see the module), the frames of a G0
/// end being ignored; the fits' and the net's own errors as context frames.
pub fn section_blend(
    sections: &[Vec<SectionFrame>],
    orders: [EndOrder; 2],
    crown: [f64; 2],
) -> Result<Blended, BlendError> {
    blend_along(sections, orders, crown, Along::Open)
}

/// [`section_blend`] round closed sections (the pin's `bridge_round` between closed chains):
/// each section's last station is its first again, and along `v` every section and every
/// derivative an end holds is the periodic cubic through its stations, so the surface runs on
/// across its seam `v = 0 = 1` as smoothly as across each inner knot: the same point and the
/// same derivatives along the stations on both sides, no crease (an open fit leaves and
/// returns at different slopes, 1.2e-3 rad between rims of radius 15 and 25 in the pin's
/// #3458).
///
/// # Errors
///
/// As [`section_blend`], with [`BlendRefusal::NotClosed`] for a section whose last station is
/// not exactly its first, and the periodic fit's refusals
/// ([`scx_nurbs::fit::interpolate_periodic`]: at most its points) as context frames.
pub fn section_blend_closed(
    sections: &[Vec<SectionFrame>],
    orders: [EndOrder; 2],
    crown: [f64; 2],
) -> Result<Blended, BlendError> {
    blend_along(sections, orders, crown, Along::Closed)
}

/// [`section_blend`] through sections whose curvature jumps at some stations, as where a line
/// runs smoothly into an arc: a cubic without a knot of its own there smooths the jump over and
/// strays from the section by about the square of its spacing, however it is refined (a slot of
/// radius 3 by 7.5e-5 at 401 stations). Here every section is held to its slope at those
/// stations and has a double knot there, so each stretch between them is fitted by itself: the
/// surface's first derivatives run on across them and its second may jump, and it strays as the
/// fourth power of the spacing. What an end holds is fitted on the same knots, its slopes there
/// those of the stations beside them.
///
/// Within a stretch the stations are even. Round a ring the seam is one of the held stations, and
/// each section leaves it as it comes back: with one slope and, at an end, one direction, bend
/// and change of bend as far as its order holds them. Values that differ by rounding are taken
/// as the first station's. The blend as stored has, to 1e-5 of each, the slopes asked for at the
/// held stations and at every station the direction its ends hold. A bend or a change of bend an
/// end holds it has to 1e-5 of itself and 1e-7 of the tangent handle together, the handle being the
/// stored first derivative across an end times the run's step: a bend of less than 1e-7 over the
/// handle's length can be lost. Round a ring the slopes on the two sides of the seam are one to
/// 1e-5 all along it. Control points are rounded as their coordinates are, so all this is read from
/// them and not taken from the fit.
///
/// # Errors
///
/// As [`section_blend`], with [`BlendRefusal::NotClosed`] as [`section_blend_closed`],
/// [`BlendRefusal::Held`] for `along` that does not describe the stations (also where they are
/// not even within a stretch, and for a ring of fewer than three), [`BlendRefusal::Seam`] for a
/// ring that does not run on across its seam, and [`BlendRefusal::Rounded`] where the stored blend
/// does not have what is asked.
pub fn section_blend_held(
    sections: &[Vec<SectionFrame>],
    orders: [EndOrder; 2],
    crown: [f64; 2],
    along: HeldStations<'_>,
) -> Result<Blended, BlendError> {
    // what is wrong with the sections themselves is told by its own name
    if let [first, _, ..] = sections
        && first.len() >= MIN_STATIONS
        && !along.describes(sections.len(), first.len())
    {
        return Err(BlendError::Refused(BlendRefusal::Held));
    }
    blend_along(sections, orders, crown, Along::Held(along))
}

fn blend_along(
    sections: &[Vec<SectionFrame>],
    orders: [EndOrder; 2],
    crown: [f64; 2],
    along: Along<'_>,
) -> Result<Blended, BlendError> {
    let run = sections.len();
    let Some(first) = sections.first().filter(|_| run >= 2) else {
        return Err(BlendError::Refused(BlendRefusal::Sections { count: run }));
    };
    let samples = first.len();
    if samples < MIN_STATIONS {
        return Err(BlendError::Refused(BlendRefusal::Stations {
            count: samples,
        }));
    }
    for (end, &c) in crown.iter().enumerate() {
        if !(c.is_finite() && (-0.9..=3.0).contains(&c)) {
            return Err(BlendError::Refused(BlendRefusal::Crown { end, value: c }));
        }
    }
    for (section, s) in sections.iter().enumerate() {
        if s.len() != samples {
            return Err(BlendError::Refused(BlendRefusal::Uneven {
                section,
                count: s.len(),
                expected: samples,
            }));
        }
        for (station, f) in s.iter().enumerate() {
            let all = [f.p.x, f.p.y, f.p.z]
                .into_iter()
                .chain(arr(f.leave))
                .chain(arr(f.bend))
                .chain(arr(f.bend_change));
            if !all.into_iter().all(f64::is_finite) {
                return Err(BlendError::Refused(BlendRefusal::NotFinite {
                    section,
                    station,
                }));
            }
        }
    }
    if matches!(
        along,
        Along::Closed | Along::Held(HeldStations { ring: true, .. })
    ) {
        for (section, s) in sections.iter().enumerate() {
            if s.first().map(|f| f.p) != s.last().map(|f| f.p) {
                return Err(BlendError::Refused(BlendRefusal::NotClosed { section }));
            }
        }
    }
    let held_ring = match along {
        Along::Held(h) if h.ring => Some(h),
        _ => None,
    };
    for (section, s) in held_ring.iter().flat_map(|h| h.slopes).enumerate() {
        if !matches!(s.as_slice(), [a, .., b] if alike(arr(*a), arr(*b))) {
            return Err(BlendError::Refused(BlendRefusal::Seam { section }));
        }
    }
    for (section, w) in sections.windows(2).enumerate() {
        if let [a, b] = w {
            for (station, (x, y)) in a.iter().zip(b).enumerate() {
                // exact: no room for a speed of zero, and no tangent to divide by next
                if length(sub(parr(x.p), parr(y.p))) <= 0.0 {
                    return Err(BlendError::Refused(BlendRefusal::Meet { section, station }));
                }
            }
        }
    }
    #[allow(clippy::cast_precision_loss)] // counts of sections and stations
    let (step, stations_t, section_t) = {
        let step = 1.0 / (run - 1) as f64;
        let st: Vec<f64> = match along {
            Along::Held(h) => h.at.to_vec(),
            Along::Open | Along::Closed => (0..samples)
                .map(|s| s as f64 / (samples - 1) as f64)
                .collect(),
        };
        let su: Vec<f64> = (0..run).map(|i| i as f64 / (run - 1) as f64).collect();
        (step, st, su)
    };
    // every section's curve through its stations, on one knot vector
    // round a ring the pin's closed cubic (odd, as the periodic fit needs)
    let degree_v = match along {
        Along::Open => 3.min(samples - 1),
        Along::Closed | Along::Held(_) => 3,
    };
    let mut curves: Vec<NurbsCurve<3>> = Vec::with_capacity(run);
    let mut knots = None;
    for (i, s) in sections.iter().enumerate() {
        let pts: Vec<Arr> = s.iter().map(|f| parr(f.p)).collect();
        let mut slopes: Option<Vec<Arr>> = match along {
            Along::Held(h) => h
                .slopes
                .get(i)
                .map(|d| d.iter().copied().map(arr).collect()),
            Along::Open | Along::Closed => None,
        };
        if held_ring.is_some() {
            slopes.as_deref_mut().map(shut);
        }
        let (own, points) = along.fit(&pts, &stations_t, degree_v, slopes.as_deref())?;
        curves.push(NurbsCurve::new(own.clone(), points, None).map_err(BlendError::Curves)?);
        knots.get_or_insert(own);
    }
    let knots = knots.ok_or(BlendError::Defect {
        why: "no section was fitted",
    })?;
    let rows = CompatibleCurves::from_curves(&curves).map_err(BlendError::Curves)?;
    // the ends, from the first and last sections' frames and their neighbours'
    let (Some(second), Some(before), Some(last)) =
        (sections.get(1), sections.get(run - 2), sections.last())
    else {
        return Err(BlendError::Defect {
            why: "a section is missing",
        });
    };
    let mut start_data = end_data(first, second, orders[0], crown[0], step, false, 0)?;
    let mut end_data = end_data(last, before, orders[1], crown[1], step, true, 1)?;
    if held_ring.is_some() {
        let ends = [(0, first, &mut start_data), (run - 1, last, &mut end_data)];
        for ((section, frames, data), order) in ends.into_iter().zip(orders) {
            if !holds_alike(frames, order) {
                return Err(BlendError::Refused(BlendRefusal::Seam { section }));
            }
            data.d.iter_mut().for_each(|d| shut(d));
        }
    }
    // The conditions each section holds: the ends what their orders ask; an interior section
    // position, tangent and curvature, and the change of curvature where a fourth section is
    // there to take the third difference over (the pin's `third_difference_available`).
    let conditions: Vec<usize> = (0..run)
        .map(|i| {
            if i == 0 {
                orders[0].conditions()
            } else if i + 1 == run {
                orders[1].conditions()
            } else if i >= 2 || i + 2 < run {
                4
            } else {
                3
            }
        })
        .collect();
    // The degree along the run: the largest `c + c' - 1` of a span (at most 7, within
    // `scx_nurbs::MAX_DEGREE`, so the pin's dropping of interior conditions past its own cap
    // never applies).
    let degree = conditions
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(a + b - 1),
            _ => None,
        })
        .max()
        .ok_or(BlendError::Defect {
            why: "a blend with no span",
        })?;
    // Each section's control column along `v` and the run's derivatives there as control
    // columns: interpolation along `v` is linear and the same for every row, so the pin's
    // spans built on the stations and then interpolated are the spans built on the columns.
    let columns: Vec<&[Arr]> = curves.iter().map(NurbsCurve::points).collect();
    let mut shapes: Vec<Shape> = Vec::with_capacity(run);
    for (i, &c) in conditions.iter().enumerate() {
        let d = if i == 0 {
            end_columns(along, &knots, &stations_t, c, &start_data)?
        } else if i + 1 == run {
            end_columns(along, &knots, &stations_t, c, &end_data)?
        } else {
            interior_columns(&columns, i, step, c)?
        };
        let p = columns.get(i).copied().ok_or(BlendError::Defect {
            why: "a section's column is missing",
        })?;
        shapes.push(Shape {
            p: p.to_vec(),
            d,
            conditions: c,
        });
    }
    // One span per pair of neighbouring sections; a span's first row is the one before's last
    // (the shared section), so only the first span writes it.
    let width = knots.point_count();
    let mut net: Vec<Arr> = Vec::with_capacity(((run - 1) * degree + 1) * width);
    for (j, w) in shapes.windows(2).enumerate() {
        let [left, right] = w else {
            return Err(BlendError::Defect {
                why: "a span has no two sections",
            });
        };
        for row in span(left, right, step, degree, width)?
            .into_iter()
            .skip(usize::from(j > 0))
        {
            net.extend(row);
        }
    }
    if let Along::Held(h) = along {
        let data = [&start_data, &end_data];
        held_is_stored(h, &conditions, data, &knots, step, degree, &net)?;
    }
    let count_u = net.len() / width;
    let net = Net::new(count_u, width, net).map_err(BlendError::Net)?;
    let u =
        KnotVector::new(degree, run_knots(&section_t, degree)).map_err(|_| BlendError::Defect {
            why: "the run's knots",
        })?;
    let surface = NurbsSurface::new(u, knots, net, None).map_err(BlendError::Net)?;
    Ok(Blended {
        surface,
        // The run's knots are repeated `degree` times at every section, so the surface's
        // `u_i` row is exactly its control row there, and that row is section `i`'s own
        // control column: the miss is zero.
        through: 0.0,
        sections: rows,
    })
}

/// What the run does at one section: its control column along `v` (`p`), the conditions it
/// holds, and the run's first three derivatives there as control columns (`d[k]` the
/// `(k + 1)`-th, empty where the section does not hold it).
struct Shape {
    p: Vec<Arr>,
    d: [Vec<Arr>; 3],
    conditions: usize,
}

/// Whether the blend with the rows `net` has what is asked of it, read from its control points:
/// [`BlendRefusal::Rounded`] where a slope along `v` at a held station, in any row, or a derivative
/// that an end holds at any station, lies past [`KEPT`] from the one asked for, a bend or a change
/// of bend past that and [`BENT`]; and round a ring where the slopes on the two sides of the seam
/// can't be shown to be one ([`runs_on`]).
fn held_is_stored(
    along: HeldStations<'_>,
    conditions: &[usize],
    ends: [&EndData; 2],
    knots: &KnotVector,
    step: f64,
    degree: usize,
    net: &[Arr],
) -> Result<(), BlendError> {
    let short = BlendError::Defect {
        why: "a held blend without its rows",
    };
    let rounded = |section| BlendError::Refused(BlendRefusal::Rounded { section });
    let rows: Vec<&[Arr]> = net.chunks_exact(knots.point_count()).collect();
    let last = conditions.len() - 1;
    // a row's slope at a held station is a combination of the sections' and of those of what they
    // hold, the one the row itself is
    let asked: Vec<Vec<Arr>> = (along.slopes.iter())
        .map(|s| s.iter().copied().map(arr).collect())
        .collect();
    let columns: Vec<&[Arr]> = asked.iter().map(Vec::as_slice).collect();
    let mut shapes: Vec<Shape> = Vec::with_capacity(asked.len());
    for (i, (&c, p)) in conditions.iter().zip(&asked).enumerate() {
        let d = if i == 0 || i == last {
            let data = if i == 0 { ends[0] } else { ends[1] };
            let mut out: [Vec<Arr>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            for (slot, d) in out.iter_mut().zip(&data.d).take(c - 1) {
                *slot = held_slopes(d, along.at, along.held, along.ring)?;
            }
            out
        } else {
            interior_columns(&columns, i, step, c)?
        };
        shapes.push(Shape {
            p: p.clone(),
            d,
            conditions: c,
        });
    }
    for (j, w) in shapes.windows(2).enumerate() {
        let [left, right] = w else { return Err(short) };
        let want = span(left, right, step, degree, along.held.len())?;
        // the span's slopes at the first held station and the last
        let mut sides: [Vec<Arr>; 2] = [Vec::new(), Vec::new()];
        for (m, &station) in along.held.iter().enumerate() {
            let at = |row: &Vec<Arr>| row.get(m).copied().ok_or(short);
            let most = (want.iter()).try_fold(0.0_f64, |s, row| Ok(s.max(norm(at(row)?))))?;
            for (k, row) in want.iter().enumerate() {
                let want = at(row)?;
                // the rows between may meet in a point, where theirs is none
                let own = norm(want);
                let scale = if (k == 0 || k == degree) && own > 0.0 {
                    own
                } else {
                    most
                };
                let got = (rows.get(j * degree + k))
                    .and_then(|row| slope_at_held(row, knots.knots(), station + m))
                    .ok_or(short)?;
                if !kept(got, want, scale) {
                    return Err(rounded(if 2 * k <= degree { j } else { j + 1 }));
                }
                if m == 0 {
                    sides[0].push(got);
                } else if m + 1 == along.held.len() {
                    sides[1].push(got);
                }
            }
        }
        // a held station inside has one slope, its double knot's; a seam has two
        if along.ring {
            let [out, back] = sides;
            runs_on(out, back).map_err(|u| rounded(if u < 0.5 { j } else { j + 1 }))?;
        }
    }
    for (section, data) in [(0, ends[0]), (last, ends[1])] {
        let held = conditions.get(section).ok_or(short)? - 1;
        // the end's own row and those after it, into the blend
        let near: Vec<&[Arr]> = if section == 0 {
            rows.iter().take(held + 1).copied().collect()
        } else {
            rows.iter().rev().take(held + 1).copied().collect()
        };
        let sign = if section == 0 { 1.0 } else { -1.0 };
        // the differences of the rows, each of those before it
        let mut differences: Vec<Vec<Arr>> = near.iter().map(|r| r.to_vec()).collect();
        // what the k-th derivative is times so that it is a length, and what the k-th difference is
        let (mut each, mut size) = (1.0, 1.0);
        for (k, asked) in data.d.iter().take(held).enumerate() {
            differences = (differences.windows(2))
                .filter_map(|w| match w {
                    [a, b] => Some(a.iter().zip(b).map(|(&a, &b)| sub(b, a)).collect()),
                    _ => None,
                })
                .collect();
            each *= sign * step;
            #[allow(clippy::cast_precision_loss)] // a degree of at most 7
            {
                size *= (degree - k) as f64;
            }
            let column = differences.first().ok_or(short)?;
            let column =
                NurbsCurve::new(knots.clone(), column.clone(), None).map_err(BlendError::Curves)?;
            for ((&t, &want), &first) in along.at.iter().zip(asked).zip(&data.d[0]) {
                let got = column
                    .point(t, Approach::Below)
                    .map_err(BlendError::Curves)?;
                let want = scale(want, each);
                let own = norm(want);
                let room = if k == 0 {
                    own
                } else {
                    own + BENT * (norm(first) * step)
                };
                if !kept(scale(got, size), want, room) {
                    return Err(rounded(section));
                }
            }
        }
    }
    Ok(())
}

/// Whether `got` is `want` to [`KEPT`] of `size`; not where one of them, or what they are apart, is
/// no finite number.
fn kept(got: Arr, want: Arr, size: f64) -> bool {
    let apart = sub(got, want);
    size.is_finite() && finite(got) && finite(want) && finite(apart) && norm(apart) <= KEPT * size
}

/// The length of a finite `a`, its squares neither past the numbers nor lost below them.
fn norm(a: Arr) -> f64 {
    let most = a.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if most > 0.0 {
        most * length(a.map(|x| x / most))
    } else {
        0.0
    }
}

/// The most pieces of a span [`runs_on`] looks at, and the shortest, in parts of the span.
const PIECES: u32 = 256;
const SHORTEST: f64 = 1.0 / 1_073_741_824.0;

/// Whether the curves with the Bezier points `out` and `back`, the slopes of a span on the two sides
/// of a seam, are one to [`KEPT`] of the slope itself everywhere between the span's ends: else the
/// place, from 0 to 1, where that could not be shown. Each row's two slopes may agree and the
/// blend's not, where the rows' slopes cancel between them.
///
/// Over a piece the curves are apart by no more than their points are, and the slope is no less
/// than the least its points reach along one direction; a piece where that does not settle it is
/// halved.
fn runs_on(out: Vec<Arr>, back: Vec<Arr>) -> Result<(), f64> {
    if !out.iter().chain(&back).all(|&a| finite(a)) {
        return Err(0.5);
    }
    let most = (out.iter().chain(&back)).fold(0.0_f64, |m, &a| m.max(norm(a)));
    if most <= 0.0 {
        return Err(0.5);
    }
    // the rounding of the slopes and of 30 halvings of a curve of degree 7 at most
    let noise = 256.0 * f64::EPSILON * most;
    let mut open = vec![(0.0, 1.0, out, back)];
    let mut looked = 0;
    while let Some((from, width, out, back)) = open.pop() {
        looked += 1;
        let apart = (out.iter().zip(&back)).fold(0.0_f64, |m, (&a, &b)| m.max(norm(sub(a, b))));
        let (Some(&first), Some(&last)) = (out.first(), out.last()) else {
            return Err(from);
        };
        // a part of each point, so that no sum is past the numbers
        let part = 1.0 / most;
        let along = out.iter().fold([0.0; 3], |s, &a| add(s, scale(a, part)));
        let size = norm(along);
        let least = if size > 0.0 {
            let along = scale(along, 1.0 / size);
            (out.iter()).fold(f64::INFINITY, |m, &a| m.min(dot(scale(a, part), along)))
        } else {
            f64::NEG_INFINITY
        };
        if apart + noise <= KEPT * (least * most - noise) {
            continue;
        }
        for (at, a, b) in [
            (from, Some(&first), back.first()),
            (from + width, Some(&last), back.last()),
        ] {
            if let (Some(&a), Some(&b)) = (a, b)
                && norm(sub(a, b)) > KEPT * norm(a) + 2.0 * noise
            {
                return Err(at);
            }
        }
        if looked >= PIECES || width <= SHORTEST {
            return Err(from + 0.5 * width);
        }
        let ((a0, a1), (b0, b1)) = (halves(out), halves(back));
        let half = 0.5 * width;
        open.push((from, half, a0, b0));
        open.push((from + half, half, a1, b1));
    }
    Ok(())
}

/// The Bezier points of the two halves of the curve with the points `row`.
fn halves(mut row: Vec<Arr>) -> (Vec<Arr>, Vec<Arr>) {
    let (mut first, mut second) = (Vec::with_capacity(row.len()), Vec::with_capacity(row.len()));
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        first.push(a);
        second.push(b);
        row = (row.windows(2))
            .filter_map(|w| match w {
                [a, b] => Some(add(scale(*a, 0.5), scale(*b, 0.5))),
                _ => None,
            })
            .collect();
    }
    second.reverse();
    (first, second)
}

/// The slope of the curve of degree 3 with control points `row` at a held station: the `i`-th
/// control point of its derivative, which a double knot, or an end's, puts on that curve.
fn slope_at_held(row: &[Arr], knots: &[f64], i: usize) -> Option<Arr> {
    let over = knots.get(i + 4)? - knots.get(i + 1)?;
    Some(scale(sub(*row.get(i + 1)?, *row.get(i)?), 3.0 / over))
}

/// An end's derivative columns: the derivatives `data` holds at the stations, each as the
/// control column of the curve through them on `knots` (only those the `conditions` hold).
fn end_columns(
    along: Along<'_>,
    knots: &KnotVector,
    t: &[f64],
    conditions: usize,
    data: &EndData,
) -> Result<[Vec<Arr>; 3], BlendError> {
    let mut out: [Vec<Arr>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (k, (slot, d)) in out.iter_mut().zip(&data.d).enumerate() {
        if conditions > k + 1 {
            *slot = along.polygon(knots, d, t)?;
        }
    }
    Ok(out)
}

/// An interior section's derivative columns (the pin's `shape` and `third_difference`): the
/// tangent the secant of its neighbours, the curvature their second difference, and (where it
/// holds four conditions) the change of curvature their third difference, symmetric where two
/// sections lie on each side, else the four-point stencil the sections reach (#13447).
fn interior_columns(
    columns: &[&[Arr]],
    i: usize,
    h: f64,
    conditions: usize,
) -> Result<[Vec<Arr>; 3], BlendError> {
    let missing = BlendError::Defect {
        why: "a neighbouring section is missing",
    };
    let at = |k: usize| columns.get(k).copied().ok_or(missing);
    let (before, here, after) = (at(i - 1)?, at(i)?, at(i + 1)?);
    let d1 = before
        .iter()
        .zip(after)
        .map(|(&b, &a)| scale(sub(a, b), 1.0 / (2.0 * h)))
        .collect();
    let d2 = before
        .iter()
        .zip(here)
        .zip(after)
        .map(|((&b, &x), &a)| scale(add(sub(a, scale(x, 2.0)), b), 1.0 / (h * h)))
        .collect();
    let d3 = if conditions >= 4 {
        let cube = h * h * h;
        // (section, weight) taps and the divisor of each stencil
        let (taps, over): ([(usize, f64); 4], f64) = match (i.checked_sub(2), i + 2 < columns.len())
        {
            (Some(k), true) => (
                [(k, -1.0), (i - 1, 2.0), (i + 1, -2.0), (i + 2, 1.0)],
                2.0 * cube,
            ),
            (None, true) => ([(i - 1, -1.0), (i, 3.0), (i + 1, -3.0), (i + 2, 1.0)], cube),
            (Some(k), false) => ([(k, -1.0), (i - 1, 3.0), (i, -3.0), (i + 1, 1.0)], cube),
            (None, false) => {
                return Err(BlendError::Defect {
                    why: "no fourth section for a change of curvature",
                });
            }
        };
        let mut sum = vec![[0.0; 3]; here.len()];
        for (k, c) in taps {
            for (slot, &q) in sum.iter_mut().zip(at(k)?) {
                *slot = add(*slot, scale(q, c));
            }
        }
        sum.into_iter().map(|x| scale(x, 1.0 / over)).collect()
    } else {
        Vec::new()
    };
    Ok([d1, d2, d3])
}

/// The Bezier rows of the span from `left` to `right` (the pin's `span`): one control row per
/// condition at each end (the Hermite rows: position, then the tangent, curvature and change of
/// curvature scaled to the span's interval `h`), elevated exactly to `degree`.
fn span(
    left: &Shape,
    right: &Shape,
    h: f64,
    degree: usize,
    width: usize,
) -> Result<Vec<Vec<Arr>>, BlendError> {
    let (kl, kr) = (left.conditions, right.conditions);
    let m = kl + kr - 1;
    #[allow(clippy::cast_precision_loss)] // a degree of at most 7
    let k = m as f64;
    let one = h / k;
    let two = if m >= 2 { h * h / (k * (k - 1.0)) } else { 0.0 };
    let three = if m >= 3 {
        h * h * h / (k * (k - 1.0) * (k - 2.0))
    } else {
        0.0
    };
    let short = BlendError::Defect {
        why: "a section's derivative column is short",
    };
    let col = |c: &[Arr], s: usize| c.get(s).copied().ok_or(short);
    let mut out = vec![vec![[0.0; 3]; width]; m + 1];
    for s in 0..width {
        let mut put = |row: usize, v: Arr| -> Result<(), BlendError> {
            *out.get_mut(row).and_then(|r| r.get_mut(s)).ok_or(short)? = v;
            Ok(())
        };
        // the near end, position first
        let p = col(&left.p, s)?;
        put(0, p)?;
        if kl >= 2 {
            let q1 = add(p, scale(col(&left.d[0], s)?, one));
            put(1, q1)?;
            if kl >= 3 {
                let q2 = sub(add(scale(col(&left.d[1], s)?, two), scale(q1, 2.0)), p);
                put(2, q2)?;
                if kl >= 4 {
                    let q3 = add(
                        sub(
                            add(scale(col(&left.d[2], s)?, three), scale(q2, 3.0)),
                            scale(q1, 3.0),
                        ),
                        p,
                    );
                    put(3, q3)?;
                }
            }
        }
        // the far end, its conditions read backwards
        let e = col(&right.p, s)?;
        put(m, e)?;
        if kr >= 2 {
            let r1 = sub(e, scale(col(&right.d[0], s)?, one));
            put(m - 1, r1)?;
            if kr >= 3 {
                let r2 = sub(add(scale(col(&right.d[1], s)?, two), scale(r1, 2.0)), e);
                put(m - 2, r2)?;
                if kr >= 4 {
                    let r3 = sub(
                        add(sub(scale(r2, 3.0), scale(r1, 3.0)), e),
                        scale(col(&right.d[2], s)?, three),
                    );
                    put(m - 3, r3)?;
                }
            }
        }
    }
    while out.len() - 1 < degree {
        out = elevate(&out);
    }
    Ok(out)
}

/// One exact degree elevation of a Bezier net of rows: the same curve, one row more (the pin's
/// `elevate`; Piegl and Tiller, *The NURBS Book*, eq. 5.36).
fn elevate(rows: &[Vec<Arr>]) -> Vec<Vec<Arr>> {
    let degree = rows.len() - 1;
    #[allow(clippy::cast_precision_loss)] // a degree of at most 7
    let up = degree as f64 + 1.0;
    let mut out = Vec::with_capacity(rows.len() + 1);
    out.extend(rows.first().cloned());
    for (i, w) in rows.windows(2).enumerate() {
        if let [before, here] = w {
            #[allow(clippy::cast_precision_loss)] // as above
            let a = (i + 1) as f64 / up;
            out.push(
                before
                    .iter()
                    .zip(here)
                    .map(|(&x, &y)| add(scale(x, a), scale(y, 1.0 - a)))
                    .collect(),
            );
        }
    }
    out.extend(rows.last().cloned());
    out
}

/// The run's knots (the pin's `run_knots`): clamped at both ends and repeated `degree` times at
/// every interior section's parameter, so every span is one Bezier and the surface passes
/// through each section's row.
fn run_knots(section_t: &[f64], degree: usize) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    let inner = section_t.len().saturating_sub(2);
    for &t in section_t.iter().skip(1).take(inner) {
        knots.extend(core::iter::repeat_n(t, degree));
    }
    knots.extend(core::iter::repeat_n(1.0, degree + 1));
    knots
}

#[cfg(test)]
mod tests;
