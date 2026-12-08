// Written for solidcorex. Apache-2.0.
//! The DXF writer (research 79 DX4): planar paths to R12 and R2000 entities through DX3's
//! certified conversion and the exact decimal encoding of [`number`](crate::spell_real).
//!
//! A path is a [`PlanarPath`] of [`Seg2`] pieces. For each path:
//!
//! 1. every piece is admitted by [`admit_path`](scx_planar::admit_path), so a refusal names
//!    the original piece;
//! 2. a closed loop that is one circle or one ellipse is written as that
//!    ([`recognized_path`](scx_planar::recognized_path));
//! 3. lines and arcs are chained by [`scx_planar::join`] at the options' resolution, each join
//!    reported with its gap, so a run whose stored ends miss by less than the resolution
//!    closes; a chain of two or more pieces is one polyline with bulges (LWPOLYLINE in R2000,
//!    POLYLINE with VERTEX and SEQEND in R12), its joints the joined points, and the arcs'
//!    fidelity to the stored ones is measured and bounded by the resolution;
//! 4. every other piece (a lone line or arc, a circle, a conic, a cubic, a Bézier) is
//!    converted by [`exact_piece`](scx_planar::exact_piece) with [`dxf_encoding`] and written
//!    as LINE, ARC, CIRCLE, ELLIPSE or SPLINE. R12 has no ELLIPSE or SPLINE: they are refused
//!    ([`WriteCause::NeedsVersion`]), or approximated by a polyline within a stated aim when
//!    the options ask ([`FreeForm::Polyline`]).
//!
//! Every number is written exactly (shortest decimal that reads back bit for bit), so
//! `read(write(p)) = p` for each piece the conversion carries; the tests read the text back
//! with this crate's [`Reader`](crate::Reader) and compare bits.
//!
//! Around the entities the file is, by [`FileModel`], either DX4's bare `HEADER` (`$ACADVER`,
//! and for R2000 `$HANDSEED`), `ENTITIES` and `EOF`, or (the default) the complete file of the
//! version with its tables, blocks and objects (research 79 DX10, the `file` module).

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    BulgeError, Chain, Join, JoinError, MAX_PATH_ITEMS, PathCause, PathRefusal, PathShape,
    PathStyle, PlanarPath, Seg2, Segment, Sense, Vertex, admit_path, bulge_arc, exact_piece, join,
    recognized_path,
};

use crate::file::{self, FileModel, MODEL_RECORD};
use crate::number::{dxf_encoding, spell_real};
use crate::units::Units;

/// The file version written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Version {
    /// R12 (`AC1009`): LINE, CIRCLE, ARC and POLYLINE with VERTEX and SEQEND.
    R12,
    /// R2000 (`AC1015`): adds LWPOLYLINE, ELLIPSE and SPLINE, handles and subclass markers.
    R2000,
}

impl Version {
    pub(crate) const fn acadver(self) -> &'static str {
        match self {
            Self::R12 => "AC1009",
            Self::R2000 => "AC1015",
        }
    }
}

/// What a free-form piece (an ellipse or a spline) becomes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FreeForm {
    /// ELLIPSE and SPLINE entities, exact; refused where the version has none (R12).
    Exact,
    /// A polyline of straight edges every point of whose curve is within `aim` of it.
    Polyline {
        /// The distance the polyline stays within.
        aim: Resolution,
    },
}

/// What to write.
#[derive(Debug, Clone, Copy)]
pub struct WriteOptions<'a> {
    /// The file version.
    pub version: Version,
    /// What an ellipse or spline becomes.
    pub free_form: FreeForm,
    /// The resolution lines and arcs are joined at (`None`: no joining, each piece is its own
    /// entity). It is also the bound on how far a written arc may stand from its source.
    pub join: Option<Resolution>,
    /// The layer name of every entity: printable ASCII without `< > / \ " : ; ? * | = ,` and
    /// the backquote, 255 characters at most.
    pub layer: &'a str,
    /// The most bytes the output may take.
    pub max_bytes: usize,
    /// How much of a file is written around the entities (default: the complete file).
    pub file: FileModel,
    /// The drawing units written as `$INSUNITS` (default: [`Units::Unitless`], 0: the
    /// writer does not know what the drawing's numbers are).
    pub units: Units,
}

impl Default for WriteOptions<'_> {
    fn default() -> Self {
        Self {
            version: Version::R2000,
            free_form: FreeForm::Exact,
            join: Some(Resolution::DEFAULT),
            layer: "0",
            max_bytes: 256 << 20,
            file: FileModel::Complete,
            units: Units::Unitless,
        }
    }
}

/// What kind of free-form piece a version cannot write.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FreeFormKind {
    /// An ELLIPSE.
    Ellipse,
    /// A SPLINE.
    Spline,
}

/// Why a path cannot be written.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum WriteCause {
    /// DX3's conversion refused a piece (its [`PathRefusal`] names the original piece).
    Path(PathRefusal),
    /// The pieces to join have a non-finite coordinate.
    Join(JoinError),
    /// The version has no entity for this piece, and the options do not ask for a polyline.
    NeedsVersion {
        /// What cannot be written.
        shape: FreeFormKind,
        /// The version asked for.
        version: Version,
    },
    /// The aim of a polyline is finer than the arithmetic of the curve's own coordinates can
    /// hold.
    AimTooFine,
    /// A polyline within the aim would need more than [`MAX_PATH_ITEMS`] edges.
    ApproxBudget,
    /// A written arc stands further from its source arc than the join resolution.
    Deviation {
        /// How far, rounded.
        deviation: f64,
    },
    /// The layer name is not a DXF name.
    Layer,
    /// The output would pass `max_bytes`, or the entity or handle count passes its budget.
    OutputBudget,
}

impl WriteCause {
    /// What the caller does next: budgets `Exhausted`, a version without the entity
    /// `Unsupported`, and the rest the caller's own input (`Refused`); a conversion refusal
    /// keeps its own kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(p) => p.kind(),
            Self::ApproxBudget | Self::OutputBudget => ErrorKind::Exhausted,
            Self::NeedsVersion { .. } => ErrorKind::Unsupported,
            Self::Join(_) | Self::AimTooFine | Self::Deviation { .. } | Self::Layer => {
                ErrorKind::Refused
            }
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Path(p) => p.name(),
            Self::Join(_) => "write_join",
            Self::NeedsVersion { .. } => "write_needs_version",
            Self::AimTooFine => "write_aim_too_fine",
            Self::ApproxBudget => "write_approx_budget",
            Self::Deviation { .. } => "write_deviation",
            Self::Layer => "write_layer",
            Self::OutputBudget => "write_output_budget",
        }
    }
}

impl fmt::Display for WriteCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Path(p) => p.fmt(f),
            Self::Join(e) => e.fmt(f),
            Self::NeedsVersion { shape, version } => write!(
                f,
                "{} has no {} entity (ask for a polyline within an aim)",
                match version {
                    Version::R12 => "R12",
                    Version::R2000 => "R2000",
                },
                match shape {
                    FreeFormKind::Ellipse => "ELLIPSE",
                    FreeFormKind::Spline => "SPLINE",
                }
            ),
            Self::AimTooFine => f.write_str("the aim is finer than the curve's coordinates hold"),
            Self::ApproxBudget => f.write_str("a polyline within the aim needs too many edges"),
            Self::Deviation { deviation } => {
                write!(f, "a written arc stands {deviation} from its source")
            }
            Self::Layer => f.write_str("the layer name is not a DXF name"),
            Self::OutputBudget => f.write_str("the output exceeds its budget"),
        }
    }
}

/// A path that cannot be written: which path of the call, and why.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WriteRefusal {
    /// The path, by its index in the call, when the cause is about one.
    pub path: Option<usize>,
    /// Why.
    pub cause: WriteCause,
}

impl WriteRefusal {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        self.cause.name()
    }
}

impl fmt::Display for WriteRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.path {
            Some(p) => write!(f, "path {p}: {}", self.cause),
            None => self.cause.fmt(f),
        }
    }
}

impl core::error::Error for WriteRefusal {}

type Result<T> = core::result::Result<T, WriteRefusal>;

fn refuse(path: Option<usize>, cause: WriteCause) -> WriteRefusal {
    WriteRefusal { path, cause }
}

/// A join made while writing: the path it was in and the join (its ends are piece indices
/// into that path's pieces, counting every piece).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PathJoin {
    /// The path, by its index in the call.
    pub path: usize,
    /// The join, with the indices of the path's own pieces.
    pub join: Join,
}

/// The entities written, by kind.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct EntityCounts {
    /// LINE.
    pub lines: usize,
    /// CIRCLE.
    pub circles: usize,
    /// ARC.
    pub arcs: usize,
    /// ELLIPSE.
    pub ellipses: usize,
    /// SPLINE.
    pub splines: usize,
    /// LWPOLYLINE, or R12 POLYLINE.
    pub polylines: usize,
}

/// What [`write_dxf`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct WrittenDxf {
    /// The file: ASCII text.
    pub text: String,
    /// Every join made, with its gap.
    pub joins: Vec<PathJoin>,
    /// The largest distance a written arc of a joined chain stands from its source arc
    /// (zero when none was joined).
    pub max_deviation: f64,
    /// The entities written.
    pub counts: EntityCounts,
}

// ---- the group writer --------------------------------------------------------------------

struct Out<'a> {
    text: String,
    version: Version,
    layer: &'a str,
    next_handle: u64,
    /// The owner handle written on each R2000 entity (a complete file's model space).
    owner: Option<u64>,
    /// `[min x, min y, max x, max y]` of a box that holds everything written: exact for the
    /// points, a disc's box for an arc (the view and `$EXTMIN` are an enclosure, not a fit).
    extent: Option<[f64; 4]>,
    limit: usize,
    counts: EntityCounts,
}

impl Out<'_> {
    /// The extent grown to hold the box of `c` and radius `r` (`r = 0`: the point).
    fn grow(&mut self, c: Point2, r: f64) {
        let b = [c.x - r, c.y - r, c.x + r, c.y + r];
        self.extent = Some(match self.extent {
            None => b,
            Some(e) => [
                e[0].min(b[0]),
                e[1].min(b[1]),
                e[2].max(b[2]),
                e[3].max(b[3]),
            ],
        });
    }

    fn raw(&mut self, code: i32, value: &str) -> core::result::Result<(), WriteCause> {
        use core::fmt::Write as _;
        if write!(self.text, "{code:>3}\n{value}\n").is_err() || self.text.len() > self.limit {
            return Err(WriteCause::OutputBudget);
        }
        Ok(())
    }

    fn int(&mut self, code: i32, v: i64) -> core::result::Result<(), WriteCause> {
        self.raw(code, &v.to_string())
    }

    fn real(&mut self, code: i32, x: f64) -> core::result::Result<(), WriteCause> {
        // A non-finite number was refused by admission; this is the last line of defence.
        let s = spell_real(x).ok_or(WriteCause::Path(PathRefusal {
            piece: None,
            cause: PathCause::NonFiniteCoordinate,
        }))?;
        self.raw(code, &s)
    }

    /// A point: codes `c`, `c + 10`, `c + 20` (height 0).
    fn point(&mut self, c: i32, p: Point2) -> core::result::Result<(), WriteCause> {
        self.real(c, p.x)?;
        self.real(c + 10, p.y)?;
        self.real(c + 20, 0.0)
    }

    /// `0 KIND`, the handle and subclass markers (R2000), and the layer.
    fn open(&mut self, kind: &str, subclass: &str) -> core::result::Result<(), WriteCause> {
        self.raw(0, kind)?;
        if self.version == Version::R2000 {
            let h = format!("{:X}", self.next_handle);
            self.next_handle = self
                .next_handle
                .checked_add(1)
                .ok_or(WriteCause::OutputBudget)?;
            self.raw(5, &h)?;
            if let Some(o) = self.owner {
                self.raw(330, &format!("{o:X}"))?;
            }
            self.raw(100, "AcDbEntity")?;
        }
        self.raw(8, self.layer)?;
        if self.version == Version::R2000 && !subclass.is_empty() {
            self.raw(100, subclass)?;
        }
        Ok(())
    }

    fn shape(&mut self, shape: &PathShape) -> core::result::Result<(), WriteCause> {
        match shape {
            PathShape::Line(a, b) => {
                self.grow(*a, 0.0);
                self.grow(*b, 0.0);
                self.open("LINE", "AcDbLine")?;
                self.point(10, *a)?;
                self.point(11, *b)?;
                self.counts.lines += 1;
            }
            PathShape::Circle { c, r } => {
                self.grow(*c, *r);
                self.open("CIRCLE", "AcDbCircle")?;
                self.point(10, *c)?;
                self.real(40, *r)?;
                self.counts.circles += 1;
            }
            PathShape::Arc { c, r, a0, a1 } => {
                self.grow(*c, *r);
                self.open("ARC", "AcDbCircle")?;
                self.point(10, *c)?;
                self.real(40, *r)?;
                if self.version == Version::R2000 {
                    self.raw(100, "AcDbArc")?;
                }
                self.real(50, *a0)?;
                self.real(51, *a1)?;
                self.counts.arcs += 1;
            }
            PathShape::Ellipse {
                c,
                major,
                ratio,
                t0,
                t1,
            } => {
                // The ellipse lies in the disc of its major semi-axis.
                self.grow(*c, fmath::hypot(major.x, major.y));
                self.open("ELLIPSE", "AcDbEllipse")?;
                self.point(10, *c)?;
                self.point(11, major.to_point())?;
                self.real(210, 0.0)?;
                self.real(220, 0.0)?;
                self.real(230, 1.0)?;
                self.real(40, *ratio)?;
                self.real(41, *t0)?;
                self.real(42, *t1)?;
                self.counts.ellipses += 1;
            }
            PathShape::Spline {
                degree,
                knots,
                ctrl,
                weights,
            } => {
                // A spline lies in the hull of its control points (positive weights).
                for p in ctrl {
                    self.grow(*p, 0.0);
                }
                self.open("SPLINE", "AcDbSpline")?;
                self.real(210, 0.0)?;
                self.real(220, 0.0)?;
                self.real(230, 1.0)?;
                // Flags: 4 rational, 8 planar.
                self.int(70, 8 + if weights.is_some() { 4 } else { 0 })?;
                self.int(71, i64::from(*degree))?;
                self.int(72, count(knots.len())?)?;
                self.int(73, count(ctrl.len())?)?;
                self.int(74, 0)?;
                for k in knots {
                    self.real(40, *k)?;
                }
                for w in weights.iter().flatten() {
                    self.real(41, *w)?;
                }
                for p in ctrl {
                    self.point(10, *p)?;
                }
                self.counts.splines += 1;
            }
            PathShape::BulgedPolyline { vertices, closed } => {
                self.polyline(vertices, *closed)?;
            }
            // `PathShape` is non-exhaustive: a shape added later has no record here.
            _ => {
                return Err(WriteCause::Path(PathRefusal {
                    piece: None,
                    cause: PathCause::FreeFormNotFitted,
                }));
            }
        }
        Ok(())
    }

    fn polyline(
        &mut self,
        vertices: &[Vertex],
        closed: bool,
    ) -> core::result::Result<(), WriteCause> {
        for (k, v) in vertices.iter().enumerate() {
            self.grow(v.at, 0.0);
            // An arc stands in the disc of its radius `chord (1 + b^2)/(4 |b|)` about its centre,
            // which is within that radius of the chord's midpoint.
            let next = vertices
                .get(k + 1)
                .or_else(|| if closed { vertices.first() } else { None });
            if let (Some(n), true) = (next, v.bulge != 0.0) {
                let chord = fmath::hypot(n.at.x - v.at.x, n.at.y - v.at.y);
                let r = chord * (1.0 + v.bulge * v.bulge) / (4.0 * v.bulge.abs());
                let mid = Point2::new((v.at.x + n.at.x) * 0.5, (v.at.y + n.at.y) * 0.5);
                if r.is_finite() {
                    self.grow(mid, r + chord);
                }
            }
        }
        match self.version {
            Version::R2000 => {
                self.open("LWPOLYLINE", "AcDbPolyline")?;
                self.int(90, count(vertices.len())?)?;
                self.int(70, i64::from(closed))?;
                for v in vertices {
                    self.real(10, v.at.x)?;
                    self.real(20, v.at.y)?;
                    // An absent bulge reads as +0: any other bits are written.
                    if v.bulge.to_bits() != 0 {
                        self.real(42, v.bulge)?;
                    }
                }
            }
            Version::R12 => {
                self.open("POLYLINE", "")?;
                self.int(66, 1)?;
                self.point(10, Point2::new(0.0, 0.0))?;
                self.int(70, i64::from(closed))?;
                for v in vertices {
                    self.open("VERTEX", "")?;
                    self.point(10, v.at)?;
                    if v.bulge.to_bits() != 0 {
                        self.real(42, v.bulge)?;
                    }
                }
                self.open("SEQEND", "")?;
            }
        }
        self.counts.polylines += 1;
        Ok(())
    }
}

fn count(n: usize) -> core::result::Result<i64, WriteCause> {
    i64::try_from(n).map_err(|_| WriteCause::OutputBudget)
}

fn valid_layer(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= 255
        && name
            .bytes()
            .all(|b| (0x20..0x7F).contains(&b) && !b"<>/\\\":;?*|=,`".contains(&b))
}

// ---- the arc of a bulge --------------------------------------------------------------------

/// `tan(sweep / 4)`, a semicircle exactly `+-1`; `None` where it is not a bulge (zero, past a
/// half turn, not finite).
fn arc_bulge(sweep: f64) -> Option<f64> {
    let bulge = if sweep.abs() == core::f64::consts::PI {
        sweep.signum()
    } else {
        fmath::tan(sweep * 0.25)
    };
    (bulge.is_finite() && bulge != 0.0 && bulge.abs() <= 1.0).then_some(bulge)
}

fn unit(angle: f64) -> Vec2 {
    let (s, c) = fmath::sin_cos(angle);
    Vec2::new(c, s)
}

/// The vertices of one chain of joined lines and arcs, and the largest distance a written arc
/// stands from its source.
fn chain_vertices(
    chain: &Chain,
    sources: &[Seg2],
    res: Resolution,
) -> core::result::Result<(Vec<Vertex>, f64), WriteCause> {
    let mut out = Vec::new();
    let mut deviation = 0.0_f64;
    let n = chain.segments.len();
    for (j, (seg, member)) in chain.segments.iter().zip(&chain.members).enumerate() {
        let (a, b) = (seg.start(), seg.end());
        let source = sources.get(member.piece).copied();
        match source {
            Some(Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            }) => {
                // The chain runs a reversed piece the other way: its sweep changes sign.
                let (from, sweep_used) = if member.reversed {
                    (start + sweep, -sweep)
                } else {
                    (start, sweep)
                };
                let halves: &[(f64, f64)] = if sweep_used.abs() > core::f64::consts::PI {
                    &[(0.0, 0.5), (0.5, 1.0)]
                } else {
                    &[(0.0, 1.0)]
                };
                for &(f0, f1) in halves {
                    let sub = sweep_used * (f1 - f0);
                    let bulge = arc_bulge(sub).ok_or(WriteCause::Path(PathRefusal {
                        piece: Some(scx_planar::PieceRef {
                            index: member.piece,
                            total: sources.len(),
                        }),
                        cause: PathCause::BulgeArc(BulgeError::Geometry),
                    }))?;
                    let point_at = |f: f64| -> Point2 {
                        if f == 0.0 {
                            a
                        } else if f == 1.0 {
                            b
                        } else {
                            (centre.to_vec() + unit(from + sweep_used * f) * radius).to_point()
                        }
                    };
                    let (va, vb) = (point_at(f0), point_at(f1));
                    out.push(Vertex { at: va, bulge });
                    // Fidelity: the written arc through (va, bulge, vb) against the source.
                    let written = bulge_arc(Vertex { at: va, bulge }, vb).map_err(|e| {
                        WriteCause::Path(PathRefusal {
                            piece: Some(scx_planar::PieceRef {
                                index: member.piece,
                                total: sources.len(),
                            }),
                            cause: PathCause::BulgeArc(e),
                        })
                    })?;
                    if let Seg2::Arc {
                        centre: wc,
                        radius: wr,
                        start: ws,
                        sweep: wsw,
                    } = written
                    {
                        let wm = wc.to_vec() + unit(ws + wsw * 0.5) * wr;
                        let sm =
                            centre.to_vec() + unit(from + sweep_used * (0.5 * (f0 + f1))) * radius;
                        let d = fmath::hypot(wm.x - sm.x, wm.y - sm.y);
                        let d = d
                            .max(point_dist(
                                va,
                                source_point(centre, radius, from, sweep_used, f0),
                            ))
                            .max(point_dist(
                                vb,
                                source_point(centre, radius, from, sweep_used, f1),
                            ));
                        deviation = deviation.max(d);
                    }
                }
            }
            _ => out.push(Vertex { at: a, bulge: 0.0 }),
        }
        if j + 1 == n && !chain.closed {
            out.push(Vertex { at: b, bulge: 0.0 });
        }
    }
    if deviation > res.zone().mm() {
        return Err(WriteCause::Deviation { deviation });
    }
    Ok((out, deviation))
}

fn source_point(centre: Point2, radius: f64, from: f64, sweep: f64, f: f64) -> Point2 {
    (centre.to_vec() + unit(from + sweep * f) * radius).to_point()
}

fn point_dist(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

// ---- polylines within an aim ----------------------------------------------------------------

/// The distance from `p` to the segment `a`-`b`.
fn dist_to_segment(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    fmath::hypot(p[0] - (a[0] + t * dx), p[1] - (a[1] + t * dy))
}

/// Whether `aim / 2` is coarse enough for coordinates of `scale` to be evaluated to it: it
/// must exceed 64 units in the last place.
fn aim_holds(aim: f64, scale: f64) -> bool {
    let ulp = scale.max(f64::MIN_POSITIVE).next_up() - scale.max(f64::MIN_POSITIVE);
    aim * 0.5 > 64.0 * ulp
}

/// Points of an ellipse arc such that every point of the arc is within `aim / 2` of the
/// polyline through them: the chord of a parameter step `h` stands at most `a h^2 / 8` from
/// the arc, `a` the semi-major length bounding `|P''|`.
fn ellipse_points(
    c: Point2,
    major: Vec2,
    ratio: f64,
    t0: f64,
    t1: f64,
    aim: f64,
) -> core::result::Result<(Vec<Point2>, bool), WriteCause> {
    let a = fmath::hypot(major.x, major.y);
    let scale = a.max(c.x.abs()).max(c.y.abs());
    if !aim_holds(aim, scale) {
        return Err(WriteCause::AimTooFine);
    }
    let mut sweep = t1 - t0;
    if sweep <= 0.0 {
        sweep += core::f64::consts::TAU;
    }
    let whole = sweep >= core::f64::consts::TAU;
    let h = (4.0 * aim / a).sqrt();
    let steps = (sweep / h).ceil();
    if !(steps.is_finite() && steps <= MAX_PATH_ITEMS as f64) {
        return Err(WriteCause::ApproxBudget);
    }
    let n = (steps as usize).max(1);
    let mut pts = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let t = if i == n {
            t0 + sweep
        } else {
            t0 + sweep * (i as f64) / (n as f64)
        };
        let (s, co) = fmath::sin_cos(t);
        let k = ratio * s;
        pts.push(Point2::new(
            c.x + (major.x * co - major.y * k),
            c.y + (major.y * co + major.x * k),
        ));
    }
    if whole {
        pts.pop();
    }
    Ok((pts, whole))
}

/// The projection of a homogeneous control `[x w, y w, w]`.
fn project(h: [f64; 3]) -> [f64; 2] {
    [h[0] / h[2], h[1] / h[2]]
}

/// One de Casteljau split at `1/2` of homogeneous controls: the left and right halves.
fn split(ctrl: &[[f64; 3]]) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let mut left = Vec::with_capacity(ctrl.len());
    let mut right = Vec::with_capacity(ctrl.len());
    let mut row: Vec<[f64; 3]> = ctrl.to_vec();
    while !row.is_empty() {
        if let Some(&first) = row.first() {
            left.push(first);
        }
        if let Some(&last) = row.last() {
            right.push(last);
        }
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(p, q)| {
                [
                    (p[0] + q[0]) * 0.5,
                    (p[1] + q[1]) * 0.5,
                    (p[2] + q[2]) * 0.5,
                ]
            })
            .collect();
    }
    right.reverse();
    (left, right)
}

/// A polyline every point of whose Bézier (positive weights) is within `aim / 2` of it: a
/// piece is accepted when every control point is within `aim / 2` of the segment between its
/// ends (distance to a segment is convex, so the piece, in the hull of its controls, is too).
fn bezier_points(
    ctrl: &[Point2],
    weights: Option<&[f64]>,
    aim: f64,
) -> core::result::Result<Vec<Point2>, WriteCause> {
    let scale = ctrl
        .iter()
        .fold(0.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
    if !aim_holds(aim, scale) {
        return Err(WriteCause::AimTooFine);
    }
    let hom: Vec<[f64; 3]> = ctrl
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let w = weights.and_then(|w| w.get(i)).copied().unwrap_or(1.0);
            [p.x * w, p.y * w, w]
        })
        .collect();
    let (Some(first), Some(last)) = (ctrl.first(), ctrl.last()) else {
        return Err(WriteCause::AimTooFine);
    };
    let mut pts = vec![*first];
    // Pieces left to right: a stack with the right half pushed first. A piece carries its
    // end points as projected (the original controls for the outer ends).
    let mut stack: Vec<(Vec<[f64; 3]>, usize)> = vec![(hom, 0)];
    while let Some((piece, depth)) = stack.pop() {
        let (Some(&h0), Some(&hn)) = (piece.first(), piece.last()) else {
            continue;
        };
        let (a, b) = (project(h0), project(hn));
        let flat = piece
            .iter()
            .all(|&h| dist_to_segment(project(h), a, b) <= aim * 0.5);
        if flat || depth >= 48 {
            if depth >= 48 && !flat {
                return Err(WriteCause::AimTooFine);
            }
            let end = if stack.is_empty() {
                *last
            } else {
                Point2::new(b[0], b[1])
            };
            pts.push(end);
            if pts.len() > MAX_PATH_ITEMS {
                return Err(WriteCause::ApproxBudget);
            }
        } else {
            let (l, r) = split(&piece);
            stack.push((r, depth + 1));
            stack.push((l, depth + 1));
        }
    }
    Ok(pts)
}

fn polyline_of(points: &[Point2], closed: bool) -> Vec<Vertex> {
    let _ = closed;
    points.iter().map(|&at| Vertex { at, bulge: 0.0 }).collect()
}

// ---- the file --------------------------------------------------------------------------------

/// Write `paths` as a DXF file (see the [module](self)).
///
/// # Errors
///
/// [`WriteRefusal`]: a layer that is not a DXF name, a path that is refused (the cause names
/// the original piece and the path), a version without the entity a free-form piece needs
/// (unless the options ask for a polyline within an aim), an aim finer than the curve's own
/// coordinates, a written arc further from its source than the join resolution, or the output
/// budget. No partial file is returned.
pub fn write_dxf(paths: &[PlanarPath<'_>], options: &WriteOptions<'_>) -> Result<WrittenDxf> {
    if !valid_layer(options.layer) {
        return Err(refuse(None, WriteCause::Layer));
    }
    let mut out = new_out(options);
    let mut joins = Vec::new();
    let mut max_deviation = 0.0_f64;
    for (pi, path) in paths.iter().enumerate() {
        let here = |c: WriteCause| refuse(Some(pi), c);
        write_path(&mut out, *path, options, pi, &mut joins, &mut max_deviation).map_err(here)?;
    }
    finish(&out, joins, max_deviation, options)
}

/// One piece converted and written.
fn write_exact(
    out: &mut Out<'_>,
    seg: &Seg2,
    index: usize,
    total: usize,
    options: &WriteOptions<'_>,
) -> core::result::Result<(), WriteCause> {
    let shape = exact_piece(seg, index, total, dxf_encoding()).map_err(WriteCause::Path)?;
    write_shape(out, &shape, options)
}

/// One shape written as its entity, or as a polyline within the aim when it is free-form and
/// the options ask (or the version needs it and they do).
fn write_shape(
    out: &mut Out<'_>,
    shape: &PathShape,
    options: &WriteOptions<'_>,
) -> core::result::Result<(), WriteCause> {
    let kind = match shape {
        PathShape::Ellipse { .. } => Some(FreeFormKind::Ellipse),
        PathShape::Spline { .. } => Some(FreeFormKind::Spline),
        _ => None,
    };
    let Some(kind) = kind else {
        return out.shape(shape);
    };
    match (options.free_form, options.version) {
        (FreeForm::Exact, Version::R2000) => out.shape(shape),
        (FreeForm::Exact, version) => Err(WriteCause::NeedsVersion {
            shape: kind,
            version,
        }),
        (FreeForm::Polyline { aim }, _) => {
            let aim = aim.zone().mm();
            let (points, closed) = match shape {
                PathShape::Ellipse {
                    c,
                    major,
                    ratio,
                    t0,
                    t1,
                } => ellipse_points(*c, *major, *ratio, *t0, *t1, aim)?,
                PathShape::Spline { ctrl, weights, .. } => {
                    (bezier_points(ctrl, weights.as_deref(), aim)?, false)
                }
                _ => return out.shape(shape),
            };
            out.polyline(&polyline_of(&points, closed), closed)
        }
    }
}

/// Write converted shapes (what [`scx_planar::path_shapes`] or [`scx_planar::exact_piece`]
/// gives) as a DXF file, one entity each; a free-form shape follows the options'
/// [`FreeForm`]. The shapes are written as given: nothing is joined, recognised or certified
/// here.
///
/// # Errors
///
/// [`WriteRefusal`] (the `path` is the shape's index): a layer that is not a DXF name, a
/// version without the entity a free-form shape needs (unless the options ask for a
/// polyline), an aim finer than the curve's coordinates, or the output budget.
pub fn write_shapes(shapes: &[PathShape], options: &WriteOptions<'_>) -> Result<WrittenDxf> {
    if !valid_layer(options.layer) {
        return Err(refuse(None, WriteCause::Layer));
    }
    let mut out = new_out(options);
    for (i, shape) in shapes.iter().enumerate() {
        write_shape(&mut out, shape, options).map_err(|c| refuse(Some(i), c))?;
    }
    finish(&out, Vec::new(), 0.0, options)
}

fn new_out<'a>(options: &WriteOptions<'a>) -> Out<'a> {
    Out {
        text: String::new(),
        version: options.version,
        layer: options.layer,
        next_handle: 0x100,
        owner: (options.file == FileModel::Complete && options.version == Version::R2000)
            .then_some(MODEL_RECORD),
        extent: None,
        limit: options.max_bytes,
        counts: EntityCounts::default(),
    }
}

fn finish(
    out: &Out<'_>,
    joins: Vec<PathJoin>,
    max_deviation: f64,
    options: &WriteOptions<'_>,
) -> Result<WrittenDxf> {
    let seed = (options.version == Version::R2000).then_some(out.next_handle);
    let mut text = file::before(
        options.version,
        options.file,
        &options.units,
        options.layer,
        seed,
        out.extent,
    );
    text.push_str(&out.text);
    text.push_str(&file::after(options.version, options.file));
    if text.len() > options.max_bytes {
        return Err(refuse(None, WriteCause::OutputBudget));
    }
    Ok(WrittenDxf {
        text,
        joins,
        max_deviation,
        counts: out.counts,
    })
}

fn write_path(
    out: &mut Out<'_>,
    path: PlanarPath<'_>,
    options: &WriteOptions<'_>,
    path_index: usize,
    joins: &mut Vec<PathJoin>,
    max_deviation: &mut f64,
) -> core::result::Result<(), WriteCause> {
    let style = PathStyle::Exact;
    admit_path(path).map_err(WriteCause::Path)?;
    let pieces: &[Seg2] = match path {
        PlanarPath::Open(s) => s,
        PlanarPath::Closed(lp) => lp.segs.as_slice(),
    };
    if let Some(shape) = recognized_path(path, style, dxf_encoding()).map_err(WriteCause::Path)? {
        return write_shape(out, &shape, options);
    }
    let total = pieces.len();
    // The pieces a join can chain: lines and arcs short of a turn.
    let joinable: Vec<usize> = pieces
        .iter()
        .enumerate()
        .filter(|(_, s)| match s {
            Seg2::Line { .. } => true,
            Seg2::Arc { sweep, .. } => sweep.abs() < core::f64::consts::TAU,
            _ => false,
        })
        .map(|(i, _)| i)
        .collect();
    // Entities in the order of their first piece.
    let mut entities: Vec<(usize, Entity)> = Vec::new();
    let mut in_chain = vec![false; total];
    if let (Some(res), true) = (options.join, !joinable.is_empty()) {
        let sources: Vec<Seg2> = joinable
            .iter()
            .filter_map(|&i| pieces.get(i).copied())
            .collect();
        let segments: Vec<Segment> = sources.iter().filter_map(to_segment).collect();
        let joined = join(&segments, res).map_err(WriteCause::Join)?;
        let index_of = |k: usize| joinable.get(k).copied().unwrap_or(0);
        for j in &joined.joins {
            let mut j = *j;
            j.a.piece = index_of(j.a.piece);
            j.b.piece = index_of(j.b.piece);
            joins.push(PathJoin {
                path: path_index,
                join: j,
            });
        }
        for chain in &joined.chains {
            if chain.members.len() < 2 {
                continue;
            }
            let (vertices, dev) = chain_vertices(chain, &sources, res)?;
            *max_deviation = max_deviation.max(dev);
            let first = chain
                .members
                .iter()
                .map(|m| index_of(m.piece))
                .min()
                .unwrap_or(0);
            for m in &chain.members {
                if let Some(f) = in_chain.get_mut(index_of(m.piece)) {
                    *f = true;
                }
            }
            entities.push((
                first,
                Entity::Shape(PathShape::BulgedPolyline {
                    vertices,
                    closed: chain.closed,
                }),
            ));
        }
    }
    for (i, seg) in pieces.iter().enumerate() {
        if in_chain.get(i).copied().unwrap_or(false) {
            continue;
        }
        entities.push((i, Entity::Piece(*seg, i)));
    }
    entities.sort_by_key(|(first, _)| *first);
    for (_, e) in entities {
        match e {
            Entity::Shape(shape) => write_shape(out, &shape, options)?,
            Entity::Piece(seg, i) => write_exact(out, &seg, i, total, options)?,
        }
    }
    Ok(())
}

enum Entity {
    Shape(PathShape),
    Piece(Seg2, usize),
}

fn to_segment(seg: &Seg2) -> Option<Segment> {
    match *seg {
        Seg2::Line { a, b } => Some(Segment::line(a, b)),
        Seg2::Arc { centre, sweep, .. } => {
            let (a, b) = (seg.start()?, seg.end()?);
            Some(Segment::arc(
                centre,
                a,
                b,
                if sweep > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            ))
        }
        _ => None,
    }
}
