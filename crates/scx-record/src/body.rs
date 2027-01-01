// Written for solidcorex. Apache-2.0.
//! The body record (research 63 RE3): a [`Brep`]'s tables by id, each record's constructor
//! inputs and nothing derived, read back through a [`Draft`] and [`Draft::finish`].
//!
//! - **What is stored.** Every table in kind order: regions (from id 1: the outside is the
//!   one every [`Draft::new`] starts with), shells, faces, edges, vertices. Ids are kept,
//!   deleted slots as runs ([`Sink::slots`]). A shell is its region, wires and lone
//!   vertices; a face its surface, its two sides and its loops of uses; an edge its shape,
//!   ends, accuracy and fins in radial order; a vertex its point and accuracy. Each pcurve
//!   is stored exactly as written (63 D10), so a decoded body never refits. After the
//!   tables, the features the body's operations left out as thinner than the resolution
//!   ([`Brep::removed`], from version 15): each one's way out, area and volume bound, in
//!   order; then the sampled decisions and retries its operations took ([`Brep::noted`], from
//!   version 18), each its kind and owed proof, once; then whether its closed shells' sides
//!   hold ([`Brep::sides_hold`], from version 26); then the contacts some of the features left
//!   out were collapsed into ([`Brep::removed_on`], from version 27): each one's index in that
//!   list, its kind and figures (a piece of a line, its two ends) and the edges along it
//!   ([`Brep::removed_along`]), in the order of the features; then the runs of the crossings
//!   noted at vertices ([`scx_brep::Vertex::crossing_runs`], from version 38): each such vertex's
//!   index and its runs, each the point, the two walls and the length.
//! - **What is not.** Cells, which are rebuilt on demand; the face list of a shell and the
//!   edges of a vertex, which views find; the resolution, which is the reader's
//!   [`Document`]'s, as at every `finish`.
//! - **Reading checks everything.** The tables are read whole, the input must end there,
//!   and then the draft is finished: with the orientation check where the record says the
//!   sides hold (so the claim is proved, never trusted), and without it
//!   ([`Draft::finish_unoriented`]) where it says they are unknown, as the body was made; a
//!   record before version 26 says nothing and is checked. A body `finish` refuses is
//!   [`ReadCause::Invalid`] with its cause, so every decoded body is a valid one, and a
//!   dangling id or a loop off its edges keeps its typed cause. No record can name a
//!   pending curve, so bytes never reach the `MissingCurve` defect (63 D8). A removed
//!   feature's area or bound below 0 is [`ReadCause::BadRemoved`], as is an edge it names that
//!   the body does not have.
//!
//! The fins are stored, not left to [`Draft::add_face`]: their order is the radial order, a
//! constructor input the faces do not fix (BR10 accepts any cyclic shift, and the sides
//! decide only where the sectors differ). The set is checked by `finish` against the uses
//! ([`StructureCause::UseWithoutFin`], [`StructureCause::FinWithoutUse`],
//! [`StructureCause::RepeatedFin`]).
//!
//! [`StructureCause::UseWithoutFin`]: scx_brep::StructureCause::UseWithoutFin
//! [`StructureCause::FinWithoutUse`]: scx_brep::StructureCause::FinWithoutUse
//! [`StructureCause::RepeatedFin`]: scx_brep::StructureCause::RepeatedFin

use std::sync::Arc;

use scx_brep::op::{Removal, Removed};
use scx_brep::{
    Brep, CrossingRun, CrossingRuns, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse,
    EntityKind, FaceId, FaceRecord, Fin, LinePiece, LoopRecord, RegionId, ShellId, ShellRecord,
    TableFull, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{
    Basis, Cert, Claim, Debts, EdgeEnd, MAX_READS, Method, Owed, Reads, Recorded, SeveralDebts,
};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::binary::{Reader, Writer};
use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::geom::{Record, put_all, put_sense, take_sense};
use crate::tag::Tag;
use crate::tags;
use crate::text::{TextReader, TextWriter};
use crate::wire::{Magic, Sink, Source, WrittenBy};

/// The magic of a body record: `SCXB`.
pub const BODY: Magic = Magic(*b"SCXB");

/// How much a body record may make its reader allocate beyond its own bytes.
///
/// A live record takes bytes on the wire, but a run of deleted slots is a few bytes for any
/// number of slots, each of which the decoded body holds. So each table's length is capped:
/// over the cap is [`ReadCause::TooMany`], kind `Exhausted`, before anything is allocated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Limits {
    /// The most slots in any one table, live and deleted, the outside region counted.
    pub slots: u32,
}

impl Limits {
    /// The default cap: 2^20 slots per table, which bounds a decode's memory past its input
    /// to about 0.3 GB at worst (every table a run of deleted slots).
    pub const DEFAULT: Self = Self { slots: 1 << 20 };

    /// The cap of `slots` per table.
    #[must_use]
    pub const fn new(slots: u32) -> Self {
        Self { slots }
    }
}

impl Default for Limits {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The body's binary record.
///
/// # Errors
///
/// [`WriteError`] when a value cannot be written: a certificate bound that is not finite
/// ([`WriteCause::NonFinite`](crate::WriteCause::NonFinite): [`Cert::bound`] is not checked
/// at construction), a geometry kind with no record yet
/// ([`WriteCause::NoRecord`](crate::WriteCause::NoRecord)), or a rational NURBS value
/// neither form keeps ([`WriteCause::MixedRational`](crate::WriteCause::MixedRational)).
pub fn encode(body: &Brep) -> Result<Vec<u8>, WriteError> {
    let mut w = Writer::new();
    put_body(body, &mut w)?;
    Ok(w.finish())
}

/// The body's text record: the binary record's fields, one word each.
///
/// # Errors
///
/// As [`encode`].
pub fn write_text(body: &Brep) -> Result<String, WriteError> {
    let mut w = TextWriter::new();
    put_body(body, &mut w)?;
    Ok(w.finish())
}

/// The body a binary record holds, finished in `doc`.
///
/// The body may be inside out where [`Brep::sides_hold`] is false: the record made no claim of
/// its sides, and none was checked. A caller that needs oriented sides checks that state first,
/// and finishes the body with the check or declines it (the crate's docs, Bodies).
///
/// # Errors
///
/// [`ReadError`] when the bytes are not a body record, when a value does not build (its
/// constructor's cause), when a table is over `limits`, or when the body does not finish
/// ([`ReadCause::Invalid`], with the [`FinishCause`](scx_brep::FinishCause)).
pub fn decode(bytes: &[u8], doc: &Document, limits: Limits) -> Result<Brep, ReadError> {
    decode_written_by(bytes, doc, limits, WrittenBy::Unstated)
}

/// [`decode`] whose proofs and fits charge `budget` and end when `stop` is set: a record states
/// surfaces that are proved, or built, again as they are read, and the body is finished within the same
/// budget ([`scx_brep::Draft::finish_within`]). Not yet within the budget nor ended by `stop`: path
/// sweeps, canals, tapered walls, the check of a stored blend net
/// ([`scx_surface::blend::BlendNet::from_parts`]), and the finish's checks of the body's geometry and
/// orientation. Reading the numbers themselves charges nothing and does not look at `stop`.
///
/// # Errors
///
/// As [`decode`], and of kind [`ErrorKind::Exhausted`] when the budget runs out and
/// [`ErrorKind::Cancelled`] when `stop` is set.
///
/// [`ErrorKind::Exhausted`]: scx_num::error::ErrorKind::Exhausted
/// [`ErrorKind::Cancelled`]: scx_num::error::ErrorKind::Cancelled
pub fn decode_within(
    bytes: &[u8],
    doc: &Document,
    limits: Limits,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Brep, ReadError> {
    let mut r = Reader::new(bytes)
        .into_model(doc.resolution())
        .within(*budget, stop);
    let body = take_body(&mut r, bytes.len(), *doc, limits);
    *budget = *r.work().0;
    body
}

/// [`read_text`] whose proofs and fits charge `budget` and end when `stop` is set, with the same
/// left out as in [`decode_within`].
///
/// # Errors
///
/// As [`decode_within`].
pub fn read_text_within(
    text: &str,
    doc: &Document,
    limits: Limits,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Brep, ReadError> {
    let mut r = TextReader::new(text)
        .into_model(doc.resolution())
        .within(*budget, stop);
    let body = take_body(&mut r, text.len(), *doc, limits);
    *budget = *r.work().0;
    body
}

/// [`decode`] of a record the caller knows was written by `by` ([`WrittenBy`]).
///
/// A false `by` can read another shape than the one written, silently: it must rest on what
/// the caller knows of the record from elsewhere, stated once, before the read. Never call
/// this because [`decode`] refused, nor again with another writer.
///
/// # Errors
///
/// As [`decode`].
pub fn decode_written_by(
    bytes: &[u8],
    doc: &Document,
    limits: Limits,
    by: WrittenBy,
) -> Result<Brep, ReadError> {
    take_body(
        &mut Reader::new(bytes)
            .into_model(doc.resolution())
            .written_by(by),
        bytes.len(),
        *doc,
        limits,
    )
}

/// The body a text record holds, finished in `doc`; as from [`decode`], its sides may be
/// unchecked ([`Brep::sides_hold`] false).
///
/// # Errors
///
/// As [`decode`].
pub fn read_text(text: &str, doc: &Document, limits: Limits) -> Result<Brep, ReadError> {
    read_text_written_by(text, doc, limits, WrittenBy::Unstated)
}

/// [`read_text`] of a record the caller knows was written by `by` ([`WrittenBy`]).
///
/// A false `by` can read another shape than the one written, silently: it must rest on what
/// the caller knows of the record from elsewhere, stated once, before the read. Never call
/// this because [`read_text`] refused, nor again with another writer.
///
/// # Errors
///
/// As [`decode`].
pub fn read_text_written_by(
    text: &str,
    doc: &Document,
    limits: Limits,
    by: WrittenBy,
) -> Result<Brep, ReadError> {
    take_body(
        &mut TextReader::new(text)
            .into_model(doc.resolution())
            .written_by(by),
        text.len(),
        *doc,
        limits,
    )
}

// ---- tags --------------------------------------------------------------------------------

tags! {
    /// [`EdgeShape`] on the wire.
    enum ShapeKind: "edge_shape" {
        Curve = 0, "curve";
        Collapsed = 1, "collapsed";
    }
}

tags! {
    /// [`UseGeom`] on the wire.
    enum UseKind: "use_geom" {
        Pcurve = 0, "pcurve";
        Point = 1, "point";
    }
}

tags! {
    /// [`Removal`] on the wire.
    enum RemovalKind: "removal" {
        Opened = 0, "opened";
        Closed = 1, "closed";
        Collapsed = 2, "collapsed";
        Rounded = 3, "rounded";
    }
}

tags! {
    /// What a removed feature was collapsed into on the wire ([`Brep::removed_on`]): the kind
    /// comes before its figures, so another kind of contact is a new tag.
    enum ContactKind: "contact" {
        LinePiece = 0, "line_piece";
    }
}

tags! {
    /// A body-level note's basis on the wire ([`Brep::noted`]): only these two are notes.
    enum NoteKind: "note" {
        Sampled = 0, "sampled";
        Decided = 1, "decided";
    }
}

tags! {
    /// [`Basis`] on the wire.
    enum BasisKind: "basis" {
        Measured = 0, "measured";
        Certified = 1, "certified";
        Unproven = 2, "unproven";
        Stated = 3, "stated";
        Sampled = 4, "sampled";
        Deferred = 5, "deferred";
        Decided = 6, "decided";
        Several = 7, "several";
    }
}

tags! {
    /// One proof of a [`Basis::Several`] on the wire: how it is owed, before its [`Owed`].
    enum DebtKind: "debt" {
        Sampled = 0, "sampled";
        Decided = 1, "decided";
        Deferred = 2, "deferred";
    }
}

/// [`Owed`] on the wire: the proof a [`Basis::Sampled`] record owes, a [`Basis::Deferred`]
/// one skipped, or the site a [`Basis::Decided`] one was decided at. Each kind's byte and word
/// are fixed in `scx-num`'s table of kinds (`Owed::record_code`, `Owed::record_word`), so a new
/// kind needs nothing here.
impl Tag for Owed {
    const RECORD: &'static str = "owed";

    fn code(self) -> u8 {
        self.record_code()
    }

    fn from_code(code: u8) -> Option<Self> {
        Self::from_record_code(code)
    }

    fn name(self) -> &'static str {
        self.record_word()
    }

    fn from_name(name: &str) -> Option<Self> {
        Self::from_record_word(name)
    }
}

tags! {
    /// [`Claim`] on the wire, the edge end folded in.
    enum ClaimKind: "claim" {
        PcurveOnSurface = 0, "pcurve_on_surface";
        CurveToIntersection = 1, "curve_to_intersection";
        NetToDefinition = 2, "net_to_definition";
        EndsAtStart = 3, "ends_at_start";
        EndsAtEnd = 4, "ends_at_end";
        Outward = 5, "outward";
        BackwardTangent = 6, "backward_tangent";
        CutAtBoundary = 7, "cut_at_boundary";
        CurveOnSurfaces = 8, "curve_on_surfaces";
    }
}

tags! {
    /// [`Method`] on the wire.
    enum MethodKind: "method" {
        Interval = 0, "interval";
        Bernstein = 1, "bernstein";
        Taylor = 2, "taylor";
        Krawczyk = 3, "krawczyk";
    }
}

// ---- writing -----------------------------------------------------------------------------

/// The ids of a table of `slots` slots.
fn ids(slots: usize) -> core::ops::Range<u32> {
    0..u32::try_from(slots).unwrap_or(u32::MAX)
}

fn put_body<S: Sink>(b: &Brep, w: &mut S) -> Result<(), WriteError> {
    w.header(BODY);
    // Regions from id 1: the outside is the draft's own, void by construction.
    let regions = ids(b.region_slots()).skip(1).map(|i| {
        b.region(RegionId::from_raw(i))
            .map(scx_brep::Region::record)
    });
    w.slots(regions, |w, r| {
        w.bool(r.solid);
        Ok(())
    })?;
    let shells =
        ids(b.shell_slots()).map(|i| b.shell(ShellId::from_raw(i)).map(scx_brep::Shell::record));
    w.slots(shells, put_shell)?;
    let faces =
        ids(b.face_slots()).map(|i| b.face(FaceId::from_raw(i)).map(scx_brep::Face::record));
    w.slots(faces, put_face)?;
    let edges = ids(b.edge_slots()).map(|i| b.edge(EdgeId::from_raw(i)));
    w.slots(
        edges.collect::<Vec<_>>().iter().map(Option::as_ref),
        |w, e| put_edge(w, e.geometry(), &e.adjacency().fins),
    )?;
    let vertices = ids(b.vertex_slots()).map(|i| {
        b.vertex(VertexId::from_raw(i))
            .map(scx_brep::Vertex::record)
    });
    w.slots(vertices, |w, v| {
        put_point3(w, v.point)?;
        put_recorded(w, v.accuracy.as_deref())
    })?;
    w.line();
    w.list(b.removed(), |w, r| {
        w.line();
        put_removed(w, r)
    })?;
    w.line();
    w.list(b.noted(), |w, n| {
        w.line();
        put_note(w, *n)
    })?;
    w.line();
    w.bool(b.sides_hold());
    w.line();
    let along: Vec<(u32, LinePiece)> = (0u32..)
        .zip(b.removed())
        .filter_map(|(i, _)| Some((i, b.removed_on(i as usize)?)))
        .collect();
    w.list(&along, |w, (i, piece)| {
        w.line();
        w.u32(*i);
        w.tag(ContactKind::LinePiece);
        for p in piece.ends() {
            put_point3(w, p)?;
        }
        let edges: Vec<EdgeId> = b.removed_along(*i as usize).collect();
        w.list(&edges, |w, e| {
            w.u32(e.raw());
            Ok(())
        })
    })?;
    w.line();
    let noted: Vec<(u32, &[CrossingRun])> = ids(b.vertex_slots())
        .filter_map(|i| Some((i, b.vertex(VertexId::from_raw(i))?.crossing_runs())))
        .filter(|(_, runs)| !runs.is_empty())
        .collect();
    w.list(&noted, |w, (i, runs)| {
        w.line();
        w.u32(*i);
        w.list(runs, |w, r| {
            put_point3(w, r.at())?;
            for wall in r.walls() {
                Surface::Cylinder(wall).put(w)?;
            }
            w.f64(r.length().mm())
        })
    })
}

fn put_note<S: Sink>(w: &mut S, n: Basis) -> Result<(), WriteError> {
    match n {
        Basis::Sampled { owed } => {
            w.tag(NoteKind::Sampled);
            w.tag(owed);
        }
        Basis::Decided { owed } => {
            w.tag(NoteKind::Decided);
            w.tag(owed);
        }
        // `Brep::noted` holds no other basis.
        Basis::Measured
        | Basis::Certified(_)
        | Basis::Unproven(_)
        | Basis::Stated
        | Basis::Deferred { .. }
        | Basis::Several(_) => {
            return Err(WriteError::new(
                w.at(),
                WriteCause::NoRecord { record: "note" },
            ));
        }
    }
    Ok(())
}

fn put_removed<S: Sink>(w: &mut S, r: &Removed) -> Result<(), WriteError> {
    w.tag(match r.how {
        Removal::Opened => RemovalKind::Opened,
        Removal::Closed => RemovalKind::Closed,
        Removal::Collapsed => RemovalKind::Collapsed,
        Removal::Rounded => RemovalKind::Rounded,
        // A way out added to `scx-brep` after this format.
        _ => {
            return Err(WriteError::new(
                w.at(),
                WriteCause::NoRecord { record: "removal" },
            ));
        }
    });
    put_all(w, &[r.area, r.bound])?;
    w.bool(r.owed.is_some());
    if let Some(owed) = r.owed {
        w.tag(owed);
    }
    Ok(())
}

fn put_ids<S: Sink>(w: &mut S, ids: impl ExactSizeIterator<Item = u32>) -> Result<(), WriteError> {
    w.count(ids.len())?;
    for id in ids {
        w.u32(id);
    }
    Ok(())
}

fn put_shell<S: Sink>(w: &mut S, s: &ShellRecord) -> Result<(), WriteError> {
    w.u32(s.region.raw());
    put_ids(w, s.wires.iter().map(|e| e.raw()))?;
    put_ids(w, s.lone_vertices.iter().map(|v| v.raw()))
}

fn put_face<S: Sink>(w: &mut S, f: &FaceRecord) -> Result<(), WriteError> {
    f.surface.put(w)?;
    w.u32(f.sides[0].raw());
    w.u32(f.sides[1].raw());
    w.list(&f.loops, |w, lp| {
        w.line();
        w.list(&lp.uses, |w, u| {
            w.line();
            put_use(w, u)
        })
    })
}

fn put_use<S: Sink>(w: &mut S, u: &EdgeUse) -> Result<(), WriteError> {
    w.u32(u.edge.raw());
    put_sense(w, u.sense);
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            w.tag(UseKind::Pcurve);
            curve.put(w)?;
            put_interval(w, *interval)?;
        }
        UseGeom::Point(p) => {
            w.tag(UseKind::Point);
            put_all(w, &[p.x, p.y])?;
        }
    }
    put_recorded(w, u.bound.as_deref())
}

fn put_edge<S: Sink>(w: &mut S, g: &EdgeGeom, fins: &[Fin]) -> Result<(), WriteError> {
    match &g.shape {
        EdgeShape::Curve { curve, interval } => {
            w.tag(ShapeKind::Curve);
            curve.put(w)?;
            put_interval(w, *interval)?;
        }
        EdgeShape::Collapsed => w.tag(ShapeKind::Collapsed),
    }
    w.u32(g.ends[0].raw());
    w.u32(g.ends[1].raw());
    put_recorded(w, g.accuracy.as_deref())?;
    w.list(fins, |w, fin| {
        w.u32(fin.face.raw());
        put_sense(w, fin.sense);
        Ok(())
    })
}

fn put_point3<S: Sink>(w: &mut S, p: Point3) -> Result<(), WriteError> {
    put_all(w, &[p.x, p.y, p.z])
}

fn take_point3<R: Source>(r: &mut R) -> Result<Point3, ReadError> {
    Ok(Point3::new(r.f64()?, r.f64()?, r.f64()?))
}

fn put_interval<S: Sink>(w: &mut S, e: Extent1d) -> Result<(), WriteError> {
    put_all(w, &[e.min(), e.max()])
}

fn put_recorded<S: Sink>(w: &mut S, rec: Option<&Recorded>) -> Result<(), WriteError> {
    let Some(rec) = rec else {
        w.bool(false);
        return Ok(());
    };
    w.bool(true);
    w.f64(rec.acc.length().mm())?;
    match rec.basis {
        Basis::Measured => w.tag(BasisKind::Measured),
        Basis::Stated => w.tag(BasisKind::Stated),
        Basis::Certified(c) => {
            w.tag(BasisKind::Certified);
            put_cert(w, &c)?;
        }
        Basis::Unproven(c) => {
            w.tag(BasisKind::Unproven);
            put_cert(w, &c)?;
        }
        Basis::Sampled { owed } => {
            w.tag(BasisKind::Sampled);
            w.tag(owed);
        }
        Basis::Deferred { owed } => {
            w.tag(BasisKind::Deferred);
            w.tag(owed);
        }
        Basis::Decided { owed } => {
            w.tag(BasisKind::Decided);
            w.tag(owed);
        }
        Basis::Several(several) => {
            w.tag(BasisKind::Several);
            let debts: Vec<Basis> = several.debts().iter().collect();
            w.list(&debts, |w, b| put_debt(w, *b))?;
        }
    }
    Ok(())
}

/// One proof of a [`Basis::Several`].
fn put_debt<S: Sink>(w: &mut S, debt: Basis) -> Result<(), WriteError> {
    let (kind, owed) = match debt {
        Basis::Sampled { owed } => (DebtKind::Sampled, owed),
        Basis::Decided { owed } => (DebtKind::Decided, owed),
        Basis::Deferred { owed } => (DebtKind::Deferred, owed),
        // `Debts::iter` gives no other basis.
        Basis::Measured
        | Basis::Certified(_)
        | Basis::Unproven(_)
        | Basis::Stated
        | Basis::Several(_) => {
            return Err(WriteError::new(
                w.at(),
                WriteCause::NoRecord { record: "debt" },
            ));
        }
    };
    w.tag(kind);
    w.tag(owed);
    Ok(())
}

fn put_cert<S: Sink>(w: &mut S, c: &Cert) -> Result<(), WriteError> {
    w.tag(match c.claim {
        Claim::PcurveOnSurface => ClaimKind::PcurveOnSurface,
        Claim::CurveToIntersection => ClaimKind::CurveToIntersection,
        Claim::NetToDefinition => ClaimKind::NetToDefinition,
        Claim::EndsAtVertex(EdgeEnd::Start) => ClaimKind::EndsAtStart,
        Claim::EndsAtVertex(EdgeEnd::End) => ClaimKind::EndsAtEnd,
        Claim::Outward => ClaimKind::Outward,
        Claim::BackwardTangent => ClaimKind::BackwardTangent,
        Claim::CutAtBoundary => ClaimKind::CutAtBoundary,
        Claim::CurveOnSurfaces => ClaimKind::CurveOnSurfaces,
    });
    w.f64(c.bound.mm())?;
    w.tag(match c.method {
        Method::Interval => MethodKind::Interval,
        Method::Bernstein => MethodKind::Bernstein,
        Method::Taylor => MethodKind::Taylor,
        Method::Krawczyk => MethodKind::Krawczyk,
    });
    w.list(c.reads.keys(), |w, k| {
        w.u64(*k);
        Ok(())
    })
}

// ---- reading -----------------------------------------------------------------------------

/// A live edge as read: its geometry and its fins.
type EdgeEntry = (EdgeGeom, Vec<Fin>);

/// `end` is the input's length: where a refusal of the body as a whole is placed.
fn take_body<R: Source + Clone>(
    r: &mut R,
    end: usize,
    doc: Document,
    limits: Limits,
) -> Result<Brep, ReadError> {
    // Versions 1 to 14 are this layout without the removed list: versions 2 to 14 each only
    // add a kind's tag (version 4 a tag inside a net). Version 15 adds the list after the
    // vertices; a body of an earlier version left nothing out that it knew of, so it reads
    // with none. Version 18 adds the list of notes after it ([`Brep::noted`]); an earlier
    // body reads with none (its notes are on its records, where it kept them). Version 27 adds
    // the contacts the removed features were collapsed into ([`Brep::removed_on`]); an earlier
    // body reads with none. Version 35 adds the proof a removed feature's volume lacks
    // ([`Removed::owed`]); an earlier one does not say, so all but a rounded one read as unproved
    // ([`Owed::LegacyRemoved`]). A version whose layout differs gets its own arm here, at the record
    // boundary (63 §7.2).
    let version = r.header(BODY)?;
    let regions = r.slots(limits.slots.saturating_sub(1), |r, _| r.bool())?;
    let shells = r.slots(limits.slots, |r, _| take_shell(r))?;
    let faces = r.slots(limits.slots, |r, id| {
        take_face(r).map_err(|e| e.in_face(FaceId::from_raw(id)))
    })?;
    let edges = r.slots(limits.slots, |r, _| take_edge(r))?;
    let mut vertices = r.slots(limits.slots, |r, _| take_vertex(r))?;
    let removed = if version >= REMOVED_SINCE {
        r.line();
        r.list(|r| {
            r.line();
            take_removed(r, version)
        })?
    } else {
        Vec::new()
    };
    let noted = if version >= NOTED_SINCE {
        r.line();
        r.list(|r| {
            r.line();
            take_note(r)
        })?
    } else {
        Vec::new()
    };
    // An earlier body has no flag and is checked, as it always was read.
    let sides_hold = if version >= ORIENTED_SINCE {
        r.line();
        r.bool()?
    } else {
        true
    };
    let mut along: Vec<(u32, LinePiece, Vec<EdgeId>)> = Vec::new();
    if version >= ALONG_SINCE {
        r.line();
        let has = |e: EdgeId| edges.get(e.raw() as usize).is_some_and(Option::is_some);
        let list = r.list(|r| {
            r.line();
            let at = r.at();
            let bad = || ReadError::new(at, ReadCause::BadRemoved);
            let feature = r.u32()?;
            let ends = match r.tag()? {
                ContactKind::LinePiece => [take_point3(r)?, take_point3(r)?],
            };
            let named = r.list(|r| r.u32().map(EdgeId::from_raw))?;
            // A feature, a piece of a line and edges the body has.
            let piece = LinePiece::new(ends).ok_or_else(bad)?;
            if removed.get(feature as usize).is_none()
                || named.is_empty()
                || !named.iter().all(|&e| has(e))
            {
                return Err(bad());
            }
            Ok((at, (feature, piece, named)))
        })?;
        for (at, x) in list {
            // Ascending, each once, as they are written.
            if along.last().is_some_and(|last| last.0 >= x.0) || !x.2.is_sorted_by(|p, q| p < q) {
                let record = "removed_along";
                return Err(ReadError::new(at, ReadCause::NonCanonical { record }));
            }
            along.push(x);
        }
    }
    if version >= RUNS_SINCE {
        r.line();
        take_crossing_runs(r, &mut vertices)?;
    }
    r.clone().finish()?;
    // each note once: a repeat is a second spelling of the same body
    for (i, &(at, n)) in noted.iter().enumerate() {
        if noted.iter().take(i).any(|&(_, m)| m == n) {
            return Err(ReadError::new(
                at,
                ReadCause::NonCanonical { record: "note" },
            ));
        }
    }

    let full = |_: TableFull| {
        ReadError::new(
            end,
            ReadCause::TooMany {
                count: u32::MAX,
                limit: limits.slots,
            },
        )
    };
    let mut d = Draft::new();
    fill(&mut d, EntityKind::Region, regions, |d, solid| {
        d.add_region(solid).map(drop)
    })
    .map_err(full)?;
    fill(&mut d, EntityKind::Shell, shells, |d, s| {
        d.add_shell(s).map(drop)
    })
    .map_err(full)?;
    fill(&mut d, EntityKind::Face, faces, |d, f| {
        d.add_face(f).map(drop)
    })
    .map_err(full)?;
    fill(&mut d, EntityKind::Edge, edges, |d, (g, fins)| {
        let id = d.add_edge(g)?;
        // The stored radial order replaces whatever the faces appended.
        if let Some(adj) = d.adjacency_mut(id) {
            adj.fins = fins;
        }
        Ok(())
    })
    .map_err(full)?;
    fill(&mut d, EntityKind::Vertex, vertices, |d, v| {
        d.add_vertex(v).map(drop)
    })
    .map_err(full)?;
    for (i, x) in (0u32..).zip(removed) {
        // Ascending by feature, as they were read.
        match along.binary_search_by_key(&i, |a| a.0) {
            Ok(at) => {
                if let Some((_, piece, edges)) = along.get(at) {
                    d.note_removed_along(x, *piece, edges.iter().copied());
                }
            }
            Err(_) => d.note_removed(x),
        }
    }
    for (_, n) in noted {
        d.note(n);
    }
    // A claim that the sides hold is proved here, as by any `finish`; a body that makes none
    // is checked for everything else and keeps making none.
    let (budget, stop) = r.work();
    let finished = if sides_hold {
        d.finish_within(&doc, budget, stop)
    } else {
        d.finish_unoriented_within(&doc, budget, stop)
    };
    match finished {
        Ok((body, _)) => Ok(body),
        Err(unfinished) => Err(ReadError::new(
            end,
            ReadCause::Invalid(Box::new(unfinished.cause)),
        )),
    }
}

/// Adds a table's records to `d` in id order, its deleted slots as skipped ids.
fn fill<T>(
    d: &mut Draft,
    kind: EntityKind,
    slots: Vec<Option<T>>,
    mut add: impl FnMut(&mut Draft, T) -> Result<(), TableFull>,
) -> Result<(), TableFull> {
    let mut run = 0u32;
    for slot in slots {
        match slot {
            None => run += 1,
            Some(record) => {
                d.skip(kind, run)?;
                run = 0;
                add(d, record)?;
            }
        }
    }
    d.skip(kind, run)
}

fn take_ids<R: Source, I>(r: &mut R, id: impl Fn(u32) -> I) -> Result<Vec<I>, ReadError> {
    r.list(|r| r.u32().map(&id))
}

fn take_shell<R: Source>(r: &mut R) -> Result<ShellRecord, ReadError> {
    let mut s = ShellRecord::new(RegionId::from_raw(r.u32()?));
    s.wires = take_ids(r, EdgeId::from_raw)?;
    s.lone_vertices = take_ids(r, VertexId::from_raw)?;
    Ok(s)
}

fn take_face<R: Source>(r: &mut R) -> Result<FaceRecord, ReadError> {
    let surface = Surface::take(r)?;
    let sides = [ShellId::from_raw(r.u32()?), ShellId::from_raw(r.u32()?)];
    let loops = r.list(|r| {
        r.line();
        r.list(|r| {
            r.line();
            take_use(r)
        })
        .map(LoopRecord::new)
    })?;
    Ok(FaceRecord::new(surface, sides, loops))
}

fn take_use<R: Source>(r: &mut R) -> Result<EdgeUse, ReadError> {
    let edge = EdgeId::from_raw(r.u32()?);
    let sense = take_sense(r)?;
    let geom = match r.tag()? {
        UseKind::Pcurve => {
            let curve = Curve2::take(r)?;
            UseGeom::Pcurve {
                curve,
                interval: take_interval(r)?,
            }
        }
        UseKind::Point => UseGeom::Point(Point2::new(r.f64()?, r.f64()?)),
    };
    let mut u = EdgeUse::new(edge, sense, geom);
    u.bound = take_recorded(r)?;
    Ok(u)
}

fn take_edge<R: Source>(r: &mut R) -> Result<EdgeEntry, ReadError> {
    let shape = match r.tag()? {
        ShapeKind::Curve => {
            let curve = Curve::take(r)?;
            EdgeShape::Curve {
                curve,
                interval: take_interval(r)?,
            }
        }
        ShapeKind::Collapsed => EdgeShape::Collapsed,
    };
    let ends = [VertexId::from_raw(r.u32()?), VertexId::from_raw(r.u32()?)];
    let mut g = EdgeGeom::new(shape, ends);
    g.accuracy = take_recorded(r)?;
    let fins = r.list(|r| {
        let face = FaceId::from_raw(r.u32()?);
        Ok(Fin::new(face, take_sense(r)?))
    })?;
    Ok((g, fins))
}

fn take_vertex<R: Source>(r: &mut R) -> Result<VertexRecord, ReadError> {
    let mut v = VertexRecord::new(take_point3(r)?);
    v.accuracy = take_recorded(r)?;
    Ok(v)
}

/// The first format version that stores [`Brep::removed`].
const REMOVED_SINCE: u16 = 15;

/// The first format version that stores [`Removed::owed`].
const REMOVED_OWED_SINCE: u16 = 35;

/// The first format version that stores [`Brep::noted`].
const NOTED_SINCE: u16 = 18;

/// The first format version that stores [`Brep::sides_hold`].
const ORIENTED_SINCE: u16 = 26;

/// The first format version that stores [`Brep::removed_on`] and [`Brep::removed_along`].
const ALONG_SINCE: u16 = 27;

/// The first format version that stores [`scx_brep::Vertex::crossing_runs`].
const RUNS_SINCE: u16 = 38;

/// The runs of crossings, each noted at its vertex of `vertices`: vertices the body has, in
/// ascending order, each with one run or more and each run once, as they are written.
fn take_crossing_runs<R: Source>(
    r: &mut R,
    vertices: &mut [Option<VertexRecord>],
) -> Result<(), ReadError> {
    let list = r.list(|r| {
        r.line();
        let at = r.at();
        let vertex = r.u32()?;
        let runs = r.list(|r| {
            let at = r.at();
            let bad = || ReadError::new(at, ReadCause::BadCrossingRun);
            let point = take_point3(r)?;
            let mut wall = || match Surface::take(r)? {
                Surface::Cylinder(c) => Ok(c),
                _ => Err(bad()),
            };
            let walls = [wall()?, wall()?];
            CrossingRun::new(point, walls, Length::from_mm(r.f64()?)).ok_or_else(bad)
        })?;
        Ok((at, vertex, runs))
    })?;
    let mut last = None;
    for (at, vertex, runs) in list {
        let twice = || {
            let record = "crossing_run";
            ReadError::new(at, ReadCause::NonCanonical { record })
        };
        let v = (vertices.get_mut(vertex as usize)).and_then(Option::as_mut);
        let v = v.ok_or_else(|| ReadError::new(at, ReadCause::BadCrossingRun))?;
        if last.is_some_and(|l| l >= vertex) || runs.is_empty() {
            return Err(twice());
        }
        last = Some(vertex);
        let mut list = CrossingRuns::default();
        if !runs.into_iter().all(|run| list.note(run)) {
            return Err(twice());
        }
        v.set_crossing_runs(list);
    }
    Ok(())
}

/// A note of [`Brep::noted`] and where it starts in the input.
fn take_note<R: Source>(r: &mut R) -> Result<(usize, Basis), ReadError> {
    let at = r.at();
    let note = match r.tag()? {
        NoteKind::Sampled => Basis::Sampled { owed: r.tag()? },
        NoteKind::Decided => Basis::Decided { owed: r.tag()? },
    };
    Ok((at, note))
}

fn take_removed<R: Source>(r: &mut R, version: u16) -> Result<Removed, ReadError> {
    let how = match r.tag()? {
        RemovalKind::Opened => Removal::Opened,
        RemovalKind::Closed => Removal::Closed,
        RemovalKind::Collapsed => Removal::Collapsed,
        RemovalKind::Rounded => Removal::Rounded,
    };
    let at = r.at();
    let (area, bound) = (r.f64()?, r.f64()?);
    // `f64` reads refuse a NaN or an infinity; a negative area or bound bounds nothing.
    if area < 0.0 || bound < 0.0 {
        return Err(ReadError::new(at, ReadCause::BadRemoved));
    }
    let owed = if version >= REMOVED_OWED_SINCE {
        if r.bool()? { Some(r.tag()?) } else { None }
    } else {
        // Known exact: the flat is the round's.
        (how != Removal::Rounded).then_some(Owed::LegacyRemoved)
    };
    Ok(Removed {
        how,
        area,
        bound,
        owed,
    })
}

fn take_interval<R: Source>(r: &mut R) -> Result<Extent1d, ReadError> {
    let at = r.at();
    let (min, max) = (r.f64()?, r.f64()?);
    Extent1d::new(min, max).ok_or_else(|| ReadError::new(at, ReadCause::BadInterval))
}

fn take_recorded<R: Source>(r: &mut R) -> Result<Option<Arc<Recorded>>, ReadError> {
    if !r.bool()? {
        return Ok(None);
    }
    let at = r.at();
    let bound = r.f64()?;
    // `Accuracy::new` reads -0 as 0, which would write back as 0: a second spelling.
    if bound.to_bits() == (-0.0f64).to_bits() {
        return Err(ReadError::new(
            at,
            ReadCause::NonCanonical { record: "accuracy" },
        ));
    }
    let acc = Accuracy::new(Length::from_mm(bound))
        .ok_or_else(|| ReadError::new(at, ReadCause::BadAccuracy))?;
    let basis = match r.tag()? {
        BasisKind::Measured => Basis::Measured,
        BasisKind::Stated => Basis::Stated,
        BasisKind::Certified => Basis::Certified(take_cert(r)?),
        BasisKind::Unproven => Basis::Unproven(take_cert(r)?),
        BasisKind::Sampled => Basis::Sampled { owed: r.tag()? },
        BasisKind::Deferred => Basis::Deferred { owed: r.tag()? },
        BasisKind::Decided => Basis::Decided { owed: r.tag()? },
        BasisKind::Several => take_several(r)?,
    };
    Ok(Some(Arc::new(Recorded { acc, basis })))
}

/// The proofs of a [`Basis::Several`]: two or more, each once, in the order they are written
/// ([`Debts::iter`]), so a basis has one spelling.
fn take_several<R: Source>(r: &mut R) -> Result<Basis, ReadError> {
    let at = r.at();
    let read = r.list(|r| {
        Ok(match r.tag()? {
            DebtKind::Sampled => Basis::Sampled { owed: r.tag()? },
            DebtKind::Decided => Basis::Decided { owed: r.tag()? },
            DebtKind::Deferred => Basis::Deferred { owed: r.tag()? },
        })
    })?;
    let debts = (read.iter()).fold(Debts::default(), |all, b| all.with(b.debts()));
    SeveralDebts::new(debts)
        .filter(|_| debts.iter().eq(read))
        .map(Basis::Several)
        .ok_or_else(|| ReadError::new(at, ReadCause::NonCanonical { record: "debts" }))
}

fn take_cert<R: Source>(r: &mut R) -> Result<Cert, ReadError> {
    let claim = match r.tag()? {
        ClaimKind::PcurveOnSurface => Claim::PcurveOnSurface,
        ClaimKind::CurveToIntersection => Claim::CurveToIntersection,
        ClaimKind::NetToDefinition => Claim::NetToDefinition,
        ClaimKind::EndsAtStart => Claim::EndsAtVertex(EdgeEnd::Start),
        ClaimKind::EndsAtEnd => Claim::EndsAtVertex(EdgeEnd::End),
        ClaimKind::Outward => Claim::Outward,
        ClaimKind::BackwardTangent => Claim::BackwardTangent,
        ClaimKind::CutAtBoundary => Claim::CutAtBoundary,
        ClaimKind::CurveOnSurfaces => Claim::CurveOnSurfaces,
    };
    let bound = Length::from_mm(r.f64()?);
    let method = match r.tag()? {
        MethodKind::Interval => Method::Interval,
        MethodKind::Bernstein => Method::Bernstein,
        MethodKind::Taylor => Method::Taylor,
        MethodKind::Krawczyk => Method::Krawczyk,
    };
    let at = r.at();
    let count = r.u32()?;
    if count as usize > MAX_READS {
        return Err(ReadError::new(at, ReadCause::BadReads { count }));
    }
    let mut keys = [0u64; MAX_READS];
    let keys = keys.get_mut(..count as usize).unwrap_or_default();
    for k in keys.iter_mut() {
        *k = r.u64()?;
    }
    let reads =
        Reads::new(keys).ok_or_else(|| ReadError::new(at, ReadCause::BadReads { count }))?;
    Ok(Cert {
        claim,
        bound,
        method,
        reads,
    })
}
