// Written for solidcorex. Apache-2.0.
//! What a read gives: [`Drawing`], its [`Entity`]s and [`Block`]s.
//!
//! Every coordinate is in the file's drawing units (see [`Units`]): nothing is scaled.
//! Every [`Geometry`] is in the world plane `z = elevation` seen from above: an entity in an
//! object coordinate system with extrusion `(0, 0, -1)` is mirrored in x on reading, exactly
//! (a negation), and its [`Normal`] says it was.

use std::collections::BTreeMap;

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::NurbsCurve;
use scx_planar::wire3d::MEET;
use scx_planar::{EllipseArc2, Segment};

use crate::space::{closing_limit, gap_and_limit};
use crate::text::{CodePage, DecodeError, Encoding, RawName, decode};
use crate::units::Units;

/// Which way an entity's extrusion direction points: the only two the plane allows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Normal {
    /// `(0, 0, 1)` (or `(0, 0, c)` with `c > 0`): the object coordinate system is the world's.
    Up,
    /// `(0, 0, -1)` (or `(0, 0, c)` with `c < 0`): the object coordinate system's x runs
    /// the other way, so the entity read as drawn from the normal is the mirror image in x.
    Down,
}

impl Normal {
    /// `1.0` for [`Normal::Up`], `-1.0` for [`Normal::Down`].
    #[must_use]
    pub const fn sign(self) -> f64 {
        match self {
            Self::Up => 1.0,
            Self::Down => -1.0,
        }
    }
}

/// A layer of the drawing: an index into [`Drawing::layers`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LayerId(pub u32);

/// A connected run of segments from one polyline: each starts exactly where the one before
/// ends.
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    /// The segments, in order.
    pub segments: Vec<Segment>,
    /// Whether the entity is closed: its last segment ends at the first segment's start
    /// (and is the closing segment, with the last vertex's bulge).
    pub closed: bool,
}

/// Where a spline's curve came from.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum SplineSource {
    /// The control points, knots and weights the file gives, as given.
    Control,
    /// The file gives only fit points: the curve interpolates them (chord-length parameters,
    /// the degree of group 71 or 3, an end tangent where group 12 or 13 gives one, scaled to
    /// the chord length of the data). A fit is this crate's reading, not the file's own.
    FitPoints,
}

/// A `SPLINE`.
#[derive(Clone, Debug, PartialEq)]
pub struct Spline {
    /// The curve.
    pub curve: NurbsCurve<2>,
    /// Whether the curve is the file's or a fit to its fit points.
    pub source: SplineSource,
    /// The closed flag (group 70, bit 1) as read.
    pub closed: bool,
    /// The fit points the file gives, as given (empty when it gives none).
    pub fit_points: Vec<Point2>,
}

/// An `INSERT` of a block: a reference and a placement, expanded only by
/// [`Drawing::expand`] (or by the caller, through [`Insert::transform`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Insert {
    /// The block's name.
    pub block: RawName,
    /// The insertion point, in the insert's object coordinate system.
    pub at: Point2,
    /// The scale in x, y and z (group 41, 42, 43; 1 when absent).
    pub scale: [f64; 3],
    /// The rotation in degrees (group 50; 0 when absent).
    pub rotation_degrees: f64,
    /// The array's columns (group 70; 1 when absent).
    pub columns: u32,
    /// The array's rows (group 71; 1 when absent).
    pub rows: u32,
    /// The distance between columns (group 44), along the insert's rotated x.
    pub column_spacing: f64,
    /// The distance between rows (group 45), along the insert's rotated y.
    pub row_spacing: f64,
}

/// What an entity is.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Geometry {
    /// A `POINT`.
    Point(Point2),
    /// A `LINE`, `CIRCLE` or `ARC`.
    Segment(Segment),
    /// An `ELLIPSE` (a whole one or an arc).
    Ellipse(EllipseArc2),
    /// A `LWPOLYLINE` or a `POLYLINE` of 2-D or 3-D vertices at one height, as exact lines
    /// and arcs.
    Path(Path),
    /// A `SPLINE`.
    Spline(Spline),
    /// An `INSERT`.
    Insert(Insert),
}

/// What an `ARC` over a half turn leaves out of its circle, by the file's own numbers. They hold
/// where the arc's two points do not: far from the origin these round, even to one point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpenTurn {
    /// The radius as written (times the scale of the inserts, once expanded). Of an ellipse arc,
    /// which unequal scales make of an `ARC`: the distance from the centre to the `ARC`'s start.
    pub radius: f64,
    /// The degrees from the arc's end on to its start (of an ellipse arc, in its parameter).
    pub left_out: f64,
    /// The direction from the centre to the `ARC`'s start, a unit vector (turned and mirrored with
    /// the inserts, once expanded).
    pub towards_start: Vec2,
}

/// What [`Entity::close_circle`] tells of an `ARC`'s ends, for the import report.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TurnEnds {
    /// The arc is a circle now, or the ellipse arc a whole ellipse.
    Closed(ClosedArc),
    /// The arc is open, and its points no longer show it.
    Lost(LostGap),
}

/// An `ARC` left open whose ends, as rounded where it lies, are one point to a sketch or have passed
/// each other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LostGap {
    /// The line of the entity, as [`Entity::line`].
    pub line: u64,
    /// The distance between the arc's ends (mm), by its radius and angles.
    pub gap: f64,
    /// The arc's ends as rounded.
    pub ends: [Point2; 2],
}

/// An `ARC` made the circle its writer did not close ([`Entity::close_circle`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosedArc {
    /// The line of the entity, as [`Entity::line`].
    pub line: u64,
    /// The distance between the arc's ends (mm), by its radius and angles.
    pub gap: f64,
    /// The limit it is under (mm).
    pub limit: f64,
    /// The arc's ends as they were: another entity may have met one.
    pub ends: [Point2; 2],
}

/// One entity read.
#[derive(Clone, Debug, PartialEq)]
pub struct Entity {
    /// What it is.
    pub geometry: Geometry,
    /// Its layer (group 8; `0` when absent, as the format's default).
    pub layer: LayerId,
    /// The height of its plane in world coordinates (the elevation: group 30 of a circle,
    /// arc, point, insert or 2-D polyline, group 38 of a `LWPOLYLINE`, the common z of a line,
    /// ellipse, spline or 3-D polyline), negated for an extrusion of [`Normal::Down`]. `0`
    /// when the file gives none.
    pub elevation: f64,
    /// The extent of its thickness (group 39, extruded along the normal) as a z extent in
    /// world coordinates: negative when [`Normal::Down`] extrudes it downward. `0` when absent.
    pub thickness: f64,
    /// The extrusion direction the file gave.
    pub normal: Normal,
    /// Whether the entity is in paper space (group 67).
    pub paper_space: bool,
    /// The line (or group place, in binary) of the entity's `0` group.
    pub line: u64,
    /// For an `ARC` over a half turn, what it leaves open. Its segment's two ends may be one point,
    /// by rounding: [`Entity::close_circle`] tells.
    pub open_turn: Option<OpenTurn>,
}

impl Entity {
    /// Makes an `ARC` that its writer all but closed the circle of its own centre and radius, as a
    /// `CIRCLE` is read, and tells the gap for the import report. `scale` is the millimetres of
    /// the sketch in one unit of the drawing, its placement's scale included. Reading joins
    /// nothing, as it cannot know that scale: an import calls this on each entity, after
    /// [`Drawing::expand`].
    ///
    /// The rule is [`crate::arc_pieces`]'s: over 359 degrees with the ends under 0.001 mm apart, or
    /// over a half turn with ends that a sketch takes as one point. It is asked of the radius and
    /// the angles, so where the arc lies changes nothing. An `ARC` that unequal scales made an
    /// ellipse arc is closed to its whole ellipse by the same rule.
    ///
    /// An arc that stays open, but whose ends its place has rounded to one point (or past each
    /// other), is [`TurnEnds::Lost`] and is not changed: its segment has no length, or almost
    /// none, and the import names it. `None`, and nothing changed, for any other entity, and for a
    /// scale that is not finite and above 0. A non-finite [`OpenTurn::left_out`] also returns
    /// `None` without changing the entity: the gap is unknown, not necessarily open.
    pub fn close_circle(&mut self, scale: f64) -> Option<TurnEnds> {
        let turn = self.open_turn?;
        if !(scale.is_finite() && scale > 0.0 && turn.left_out.is_finite()) {
            return None;
        }
        let line = self.line;
        let (whole, ends, (gap, limit), passed) = match &self.geometry {
            Geometry::Segment(Segment::Arc {
                centre,
                start,
                end,
                sense,
            }) => {
                let (a, b) = (*start - *centre, *end - *centre);
                (
                    Geometry::Segment(Segment::circle(*centre, turn.radius, *sense)),
                    [*start, *end],
                    gap_and_limit(turn.radius, turn.left_out, scale),
                    // As written, the end lies behind the start in the arc's own sense.
                    a.dot(b) > 0.0 && a.cross(b) * sense.sign() >= 0.0,
                )
            }
            Geometry::Ellipse(arc) => {
                let whole = EllipseArc2::from_sweep(
                    arc.centre(),
                    arc.major(),
                    arc.ratio(),
                    arc.start(),
                    core::f64::consts::TAU,
                );
                (
                    Geometry::Ellipse(whole.ok()?),
                    [arc.start_point(), arc.end_point()],
                    (
                        ellipse_gap(arc, turn.left_out) * scale,
                        closing_limit(turn.left_out),
                    ),
                    // It holds its sweep as a number, which no rounding of its ends turns over.
                    false,
                )
            }
            _ => return None,
        };
        if gap < limit {
            self.geometry = whole;
            self.open_turn = None;
            return Some(TurnEnds::Closed(ClosedArc {
                line,
                gap,
                limit,
                ends,
            }));
        }
        let lost = passed || ends[0].distance(ends[1]) * scale < MEET;
        lost.then_some(TurnEnds::Lost(LostGap { line, gap, ends }))
    }
}

/// The distance between the ends of an ellipse arc that leaves `left_out` degrees of its parameter
/// out of its turn: the chord over them, taken about their middle, so that a small one keeps its
/// digits.
fn ellipse_gap(arc: &EllipseArc2, left_out: f64) -> f64 {
    let half = left_out * 0.5;
    let (s, c) = fmath::sin_cos(arc.start() - half.to_radians());
    let (m, n) = (arc.major(), arc.major().perp() * arc.ratio());
    2.0 * fmath::sincosd(half).0 * (n * c - m * s).length()
}

/// One group of a record, owned.
#[derive(Clone, Debug, PartialEq)]
pub struct RawGroup {
    /// The group code.
    pub code: i32,
    /// The value.
    pub value: RawValue,
}

/// A raw group's value.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum RawValue {
    /// Text bytes.
    Text(Vec<u8>),
    /// An integer.
    Int(i64),
    /// A real.
    Real(f64),
}

/// Why a record is returned raw instead of as geometry.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum SkipReason {
    /// A kind that is not a curve this crate reads (`TEXT`, `MTEXT`, `HATCH`, `DIMENSION`,
    /// `ATTRIB`, ...).
    NotCurve,
    /// An extrusion other than `(0, 0, c)`: the object coordinate system is tilted
    /// (arbitrary-axis transforms are not read).
    OutOfPlane {
        /// The extrusion as given (components absent from the record take the format's
        /// defaults `0, 0, 1`).
        normal: [f64; 3],
    },
    /// Points at different heights: a sloped line, a 3-D spline or polyline.
    Sloped,
    /// An entity of no length: an arc whose angles are written as one (within 1e-9 degrees) or
    /// whose ends coincide (one of a whole turn is a circle), a polyline of fewer than two
    /// vertices.
    Degenerate,
    /// A `POLYLINE` of curve-fit or spline-fit vertices (flags 2 and 4), a polygon mesh or a
    /// polyface mesh.
    PolylineKind,
    /// A periodic `SPLINE` (flag 2), or a closed one given only by fit points.
    SplineKind,
    /// A `SPLINE` of fit points only that the interpolation cannot fit (the curve layer's
    /// name for why).
    SplineFit(&'static str),
}

/// A record returned raw.
#[derive(Clone, Debug, PartialEq)]
pub struct Skipped {
    /// The record kind (`TEXT`, `HATCH`, ...).
    pub kind: RawName,
    /// The line of its `0` group.
    pub line: u64,
    /// Why it is not geometry.
    pub reason: SkipReason,
    /// Its groups, from the `0 KIND` group on (a `POLYLINE` includes its vertices and
    /// `SEQEND`).
    pub groups: Vec<RawGroup>,
    /// Whether it is in paper space.
    pub paper_space: bool,
}

/// A block definition.
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    /// The name (group 2).
    pub name: RawName,
    /// The base point (group 10, 20; 0 when absent): the point of the block that an insert
    /// puts at its insertion point.
    pub base: Point2,
    /// The block's base height (group 30).
    pub base_z: f64,
    /// The flags (group 70): 4 an external reference, 8 an overlay, 1 anonymous.
    pub flags: i64,
    /// The entities.
    pub entities: Vec<Entity>,
    /// The records returned raw.
    pub skipped: Vec<Skipped>,
}

impl Block {
    /// Whether the block is an external reference or its overlay (its geometry is in
    /// another file).
    #[must_use]
    pub const fn is_external(&self) -> bool {
        self.flags & 0b1100 != 0
    }
}

/// The blocks, found by name (ASCII case is not significant).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Blocks {
    list: Vec<Block>,
    by_name: BTreeMap<Vec<u8>, usize>,
}

impl Blocks {
    pub(crate) fn push(&mut self, block: Block) -> bool {
        let key = block.name.0.to_ascii_uppercase();
        if self.by_name.contains_key(&key) {
            return false;
        }
        self.by_name.insert(key, self.list.len());
        self.list.push(block);
        true
    }

    /// The number of blocks.
    #[must_use]
    pub fn len(&self) -> usize {
        self.list.len()
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    /// The index of the block called `name`.
    #[must_use]
    pub fn index_of(&self, name: &[u8]) -> Option<usize> {
        self.by_name.get(&name.to_ascii_uppercase()).copied()
    }

    /// The block at `index`.
    #[must_use]
    pub fn get(&self, index: usize) -> Option<&Block> {
        self.list.get(index)
    }

    /// The block called `name`.
    #[must_use]
    pub fn find(&self, name: &[u8]) -> Option<&Block> {
        self.index_of(name).and_then(|i| self.list.get(i))
    }
}

impl Blocks {
    /// The blocks in file order.
    pub fn iter(&self) -> core::slice::Iter<'_, Block> {
        self.list.iter()
    }
}

impl<'a> IntoIterator for &'a Blocks {
    type Item = &'a Block;
    type IntoIter = core::slice::Iter<'a, Block>;

    /// The blocks in file order.
    fn into_iter(self) -> Self::IntoIter {
        self.list.iter()
    }
}

/// A DXF file read.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawing {
    /// The drawing units (`$INSUNITS`).
    pub units: Units,
    /// `$ACADVER` as read (`AC1015`, ...), when the header has it.
    pub version: Option<RawName>,
    /// `$DWGCODEPAGE` as read, when the header has it.
    pub code_page: Option<CodePage>,
    /// The layers named by entities, in order of first use, with `0` first.
    pub layers: Vec<RawName>,
    /// The entities of the `ENTITIES` section, in file order.
    pub entities: Vec<Entity>,
    /// The records of that section returned raw.
    pub skipped: Vec<Skipped>,
    /// The block definitions.
    pub blocks: Blocks,
}

impl Drawing {
    /// The name of layer `id`.
    #[must_use]
    pub fn layer(&self, id: LayerId) -> Option<&RawName> {
        self.layers.get(usize::try_from(id.0).ok()?)
    }

    /// The encoding of the file's text: UTF-8 from R2007 (`$ACADVER` `AC1021` and later),
    /// otherwise the `$DWGCODEPAGE`; with neither, ASCII (the only thing knowable).
    ///
    /// # Errors
    ///
    /// [`DecodeError::UnsupportedCodePage`] for a code page this crate has no table for.
    pub fn encoding(&self) -> Result<Encoding, DecodeError> {
        let release = self.version.as_ref().and_then(|v| {
            let digits = v.0.strip_prefix(b"AC")?;
            core::str::from_utf8(digits).ok()?.parse::<u32>().ok()
        });
        if release.is_some_and(|r| r >= 1021) {
            return Ok(Encoding::Utf8);
        }
        match &self.code_page {
            None | Some(CodePage::Ascii) => Ok(Encoding::Ascii),
            Some(CodePage::Latin1) => Ok(Encoding::Latin1),
            Some(CodePage::Windows1252) => Ok(Encoding::Windows1252),
            Some(CodePage::Utf8) => Ok(Encoding::Utf8),
            Some(CodePage::Other(_)) => Err(DecodeError::UnsupportedCodePage),
        }
    }

    /// `name` decoded by the file's encoding ([`Drawing::encoding`]).
    ///
    /// # Errors
    ///
    /// [`DecodeError`].
    pub fn decode(&self, name: &RawName) -> Result<String, DecodeError> {
        decode(&name.0, self.encoding()?)
    }
}
