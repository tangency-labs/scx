// Written for solidcorex. Apache-2.0.
//! Content identity (research 84 RB5): a hash that finds candidates and a full compare that
//! decides, per face, per edge and per body.
//!
//! A rebuild that keeps each feature's output body needs two answers cheaply: "did the edited
//! step give the same body as last time?" (early cutoff: every later step's output stands)
//! and, per face, "is there an earlier face with this content?" (a later step whose inputs
//! are partly unchanged finds what to reuse). [`Brep::content_hash`],
//! [`Face::content_hash`] and [`Edge::content_hash`] find candidates;
//! [`Brep::same_content`], [`Face::same_content`] and [`Edge::same_content`] decide. A hash
//! never accepts: equal hashes with different content are possible, and only cost a compare.
//!
//! **What each covers.**
//!
//! - A face: its surface (its sense included) and each loop's uses in order: the use's
//!   sense, its pcurve and interval (or its point) and its recorded bound. Not its id, its
//!   sides or its uses' edge ids, so a face a Boolean keeps or renumbers is a candidate.
//! - An edge: its shape (the curve and its interval, or collapsed) and its recorded
//!   accuracy. Not its id or its end vertices' ids.
//! - A body: its resolution, then every table in id order with its slot count (which fixes
//!   the ids the next edit gives): each region's solidity; each shell's region, wires and
//!   lone vertices; each face's content with its sides and its uses' edge ids; each edge's
//!   content with its ends and its fins in radial order; each vertex's point and accuracy.
//!   Two bodies with the same content are the same input to any operation, ids included.
//!
//! **Exact.** Every number is compared and hashed by its bits, so `0.0` and `-0.0` differ
//! and a one-ulp change is a change. Each value is written as a sequence of words that
//! is a prefix code given its type (a kind's tag first, every list's length before it), so
//! equal words mean equal values. The words are the record format's fields (research 63
//! RE2: what a constructor takes; everything else is derived from them by deterministic
//! code), plus a NURBS value's weighted points, so values built by different constructors
//! never compare equal by accident.
//!
//! **Payloads with no word form.** A procedural surface, and a kind added to a
//! `#[non_exhaustive]` enum after this module, are written as their tag and, in a compare,
//! their address: equal only when the same value is shared (an `Arc` a Boolean kept).
//! Their hash holds the tag alone, never an address, so it stays the same across runs. A
//! rebuilt procedural face is so never the same as the earlier one: reuse lost, never a
//! wrong answer (research 84 RB5, Open: an interner, RB7, shares the `Arc`).
//!
//! **Deterministic.** The hash is [`mix`]'s step over the words: wrapping integer arithmetic
//! on bits, no address, no map order. The same history gives the same hashes on every run
//! and target.
//!
//! **Cells.** A face's and an edge's hash live in their record's cells, a body's in its
//! body cells; each is filled on first read and follows the cell rules (01 §3.2): a write
//! through a draft resets it, and a clone keeps it, so a body that shares a record with
//! the body it came from (most faces of a Boolean's result) reuses its hash. Nothing fills
//! them unless asked: no existing path reads them.
//!
//! [`mix`]: scx_base::hash::mix

use scx_base::hash::finalize;
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, Chart, ChartKind, Curve, Curve2};
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Recorded};
use scx_num::frame::{Frame, Frame2, Sense};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::brep::Brep;
use crate::record::{EdgeGeom, EdgeShape, EdgeUse, FaceRecord, UseGeom, VertexRecord};
use crate::table::{Id, Table};
use crate::tables::Tables;
use crate::view::{Edge, Face, Finished};

/// Where a value's words go: a hash, a list, or a check against a list.
trait Words {
    /// One word.
    fn word(&mut self, w: u64);

    /// The address of a payload with no word form: compared, never hashed.
    fn address(&mut self, at: usize);

    fn f64(&mut self, x: f64) {
        self.word(x.to_bits());
    }

    fn len(&mut self, n: usize) {
        self.word(n as u64);
    }

    fn all(&mut self, xs: &[f64]) {
        for &x in xs {
            self.f64(x);
        }
    }

    fn sense(&mut self, s: Sense) {
        self.word(match s {
            Sense::Forward => 0,
            Sense::Reversed => 1,
        });
    }
}

/// `SplitMix64`'s increment, as in [`scx_base::hash::mix`].
const GAMMA: u64 = 0x9E37_79B9_7F4A_7C15;

/// The hash of the words: [`scx_base::hash::mix`]'s fold, one step per word.
#[derive(Default)]
struct Hash(u64);

impl Words for Hash {
    fn word(&mut self, w: u64) {
        self.0 = finalize((self.0 ^ w).wrapping_add(GAMMA));
    }

    fn address(&mut self, _: usize) {}
}

/// The words, kept for a compare.
#[derive(Default)]
struct List(Vec<u64>);

impl Words for List {
    fn word(&mut self, w: u64) {
        self.0.push(w);
    }

    fn address(&mut self, at: usize) {
        self.0.push(at as u64);
    }
}

/// A check of the words against a list: equal while every word matches in order.
struct Check<'a> {
    rest: core::slice::Iter<'a, u64>,
    same: bool,
}

impl Check<'_> {
    fn next(&mut self, w: u64) {
        if self.same {
            self.same = self.rest.next() == Some(&w);
        }
    }

    /// Whether every word matched and the list is used up.
    fn done(mut self) -> bool {
        self.same && self.rest.next().is_none()
    }
}

impl Words for Check<'_> {
    fn word(&mut self, w: u64) {
        self.next(w);
    }

    fn address(&mut self, at: usize) {
        self.next(at as u64);
    }
}

/// Whether `put` writes the same words for `a` and `b`.
fn same_words<T: ?Sized>(a: &T, b: &T, put: impl Fn(&mut dyn Words, &T)) -> bool {
    let mut list = List::default();
    put(&mut list, a);
    let mut check = Check {
        rest: list.0.iter(),
        same: true,
    };
    put(&mut check, b);
    check.done()
}

// ---- geometry -----------------------------------------------------------------------------

/// The tag of a kind with no word form, then its address.
fn opaque<T>(w: &mut dyn Words, tag: u64, value: &T) {
    w.word(tag);
    w.address(core::ptr::from_ref(value) as usize);
}

fn frame(w: &mut dyn Words, f: &Frame) {
    let (o, x, z) = (f.origin(), *f.x(), *f.z());
    w.all(&[o.x, o.y, o.z, x.x, x.y, x.z, z.x, z.y, z.z]);
}

fn frame2(w: &mut dyn Words, f: &Frame2) {
    let (o, x) = (f.origin(), *f.x());
    w.all(&[o.x, o.y, x.x, x.y]);
}

fn knots(w: &mut dyn Words, k: &KnotVector) {
    w.len(k.degree());
    w.len(k.knots().len());
    w.all(k.knots());
}

/// Points, then (rational) the weights and weighted points, each list with its length.
fn control<const D: usize>(
    w: &mut dyn Words,
    points: &[[f64; D]],
    rational: Option<(&[f64], &[[f64; D]])>,
) {
    w.len(points.len());
    for p in points {
        w.all(p);
    }
    match rational {
        None => w.word(0),
        Some((weights, weighted)) => {
            w.word(1);
            w.len(weights.len());
            w.all(weights);
            w.len(weighted.len());
            for p in weighted {
                w.all(p);
            }
        }
    }
}

fn nurbs_curve<const D: usize>(w: &mut dyn Words, n: &NurbsCurve<D>) {
    knots(w, n.knot_vector());
    control(w, n.points(), n.weights().zip(n.weighted_points()));
}

fn nurbs_surface(w: &mut dyn Words, n: &NurbsSurface<3>) {
    knots(w, n.knot_vector(ParamAxis::U));
    knots(w, n.knot_vector(ParamAxis::V));
    let rational = n
        .weights()
        .zip(n.weighted_points())
        .map(|(a, b)| (a.points(), b.points()));
    control(w, n.points().points(), rational);
    // What a parameter past an end of the domain means: two nets apart in this alone are not
    // the same input.
    for axis in [ParamAxis::U, ParamAxis::V] {
        w.word(u64::from(n.period(axis).is_some()));
    }
}

fn arcs(w: &mut dyn Words, a: Arcs) {
    if let Some(span) = a.mobius_span() {
        w.word(2);
        w.f64(span);
    } else if a.is_turn() {
        w.word(1);
        w.f64(a.length());
    } else {
        w.word(0);
    }
}

fn chart(w: &mut dyn Words, c: &Chart) {
    match c.kind() {
        ChartKind::Plane => w.word(1),
        ChartKind::Cylinder { radius } => {
            w.word(2);
            w.f64(radius.mm());
        }
        ChartKind::Cone => w.word(3),
        ChartKind::Sphere => w.word(4),
        ChartKind::Torus { major } => {
            w.word(5);
            w.f64(major.mm());
        }
        _ => opaque(w, 0, c),
    }
    frame(w, c.frame());
    w.sense(c.sense());
}

fn curve(w: &mut dyn Words, c: &Curve) {
    match c {
        Curve::Line(l) => {
            w.word(1);
            let (o, d) = (l.origin(), l.direction());
            w.all(&[o.x, o.y, o.z, d.x, d.y, d.z]);
        }
        Curve::Circle(c) => {
            w.word(2);
            frame(w, c.frame());
            w.f64(c.radius().mm());
            w.sense(c.sense());
        }
        Curve::Ellipse(e) => {
            w.word(3);
            frame(w, e.frame());
            w.all(&[e.semi_x().mm(), e.semi_y().mm()]);
            w.sense(e.sense());
        }
        Curve::Parabola(p) => {
            w.word(4);
            frame(w, p.frame());
            w.f64(p.focal().mm());
            w.sense(p.sense());
        }
        Curve::Hyperbola(h) => {
            w.word(5);
            frame(w, h.frame());
            w.all(&[h.semi_x().mm(), h.semi_y().mm()]);
            w.sense(h.sense());
        }
        Curve::Nurbs(n) => {
            w.word(6);
            nurbs_curve(w, n);
        }
        _ => opaque(w, 0, c),
    }
}

fn curve2(w: &mut dyn Words, c: &Curve2) {
    match c {
        Curve2::Line(l) => {
            w.word(1);
            let (o, d) = (l.origin(), l.direction());
            w.all(&[o.x, o.y, d.x, d.y]);
        }
        Curve2::Circle(c) => {
            w.word(2);
            frame2(w, c.frame());
            w.f64(c.radius().mm());
            w.sense(c.sense());
        }
        Curve2::Ellipse(e) => {
            w.word(3);
            frame2(w, e.frame());
            w.all(&[e.semi_x().mm(), e.semi_y().mm()]);
            w.sense(e.sense());
        }
        Curve2::Parabola(p) => {
            w.word(4);
            frame2(w, p.frame());
            w.f64(p.focal().mm());
            w.sense(p.sense());
        }
        Curve2::Hyperbola(h) => {
            w.word(5);
            frame2(w, h.frame());
            w.all(&[h.semi_x().mm(), h.semi_y().mm()]);
            w.sense(h.sense());
        }
        Curve2::Nurbs(n) => {
            w.word(6);
            nurbs_curve(w, n);
        }
        Curve2::AngleLine(a) => {
            w.word(7);
            arcs(w, a.arcs());
            w.word(match a.axis() {
                AngleAxis::U => 0,
                AngleAxis::V => 1,
            });
            w.f64(a.start());
            w.sense(a.sense());
            w.all(&[a.other(), a.rate()]);
            if a.arcs().is_mobius() {
                w.f64(a.offset());
            }
        }
        Curve2::AngleWave(a) => {
            w.word(8);
            arcs(w, a.arcs());
            w.f64(a.start());
            w.sense(a.sense());
            let (c, s) = a.amplitudes();
            w.all(&[a.mean(), c, s]);
        }
        Curve2::BoostLine(a) => {
            w.word(10);
            let b = a.boosts();
            w.all(&[b.start(), b.end()]);
            w.word(u64::from(b.pieces()));
            w.word(match a.axis() {
                AngleAxis::U => 0,
                AngleAxis::V => 1,
            });
            w.f64(a.start());
            w.sense(a.sense());
            w.all(&[a.other(), a.rate()]);
        }
        Curve2::OnChart(o) => {
            w.word(9);
            curve(w, o.curve());
            chart(w, o.chart());
            let ([a, b], over, shift) = (o.reference(), o.over(), o.shift());
            w.all(&[over.min(), over.max(), a.x, a.y, b.x, b.y]);
            w.all(&[shift.by(), shift.stretch()]);
        }
        _ => opaque(w, 0, c),
    }
}

fn surface(w: &mut dyn Words, s: &Surface) {
    match s {
        Surface::Plane(p) => {
            w.word(1);
            frame(w, p.frame());
        }
        Surface::Cylinder(c) => {
            w.word(2);
            frame(w, c.frame());
            w.f64(c.radius().mm());
            w.sense(c.sense());
        }
        Surface::Cone(c) => {
            w.word(3);
            frame(w, c.frame());
            w.all(&[c.radius().mm(), c.half_angle()]);
            w.sense(c.sense());
        }
        Surface::Sphere(s) => {
            w.word(4);
            frame(w, s.frame());
            w.f64(s.radius().mm());
            w.sense(s.sense());
        }
        Surface::Torus(t) => {
            w.word(5);
            frame(w, t.frame());
            w.all(&[t.major().mm(), t.minor().mm()]);
            w.sense(t.sense());
        }
        Surface::Nurbs(n) => {
            w.word(6);
            nurbs_surface(w, n);
        }
        Surface::Procedural(p) => opaque(w, 7, &**p),
        _ => opaque(w, 0, s),
    }
}

fn cert(w: &mut dyn Words, c: &Cert) {
    w.word(match c.claim {
        Claim::PcurveOnSurface => 0,
        Claim::CurveToIntersection => 1,
        Claim::NetToDefinition => 2,
        Claim::EndsAtVertex(EdgeEnd::Start) => 3,
        Claim::EndsAtVertex(EdgeEnd::End) => 4,
        Claim::Outward => 5,
        Claim::BackwardTangent => 6,
        Claim::CutAtBoundary => 7,
        Claim::CurveOnSurfaces => 8,
    });
    w.f64(c.bound.mm());
    w.word(match c.method {
        Method::Interval => 0,
        Method::Bernstein => 1,
        Method::Taylor => 2,
        Method::Krawczyk => 3,
    });
    let keys = c.reads.keys();
    w.len(keys.len());
    for &k in keys {
        w.word(k);
    }
}

fn recorded(w: &mut dyn Words, r: Option<&Recorded>) {
    let Some(r) = r else {
        w.word(0);
        return;
    };
    w.word(1);
    w.f64(r.acc.length().mm());
    basis(w, &r.basis);
}

/// A basis: its kind and what it holds; each debt of several, as a record owing it alone.
fn basis(w: &mut dyn Words, b: &Basis) {
    match b {
        Basis::Measured => w.word(0),
        Basis::Certified(c) => {
            w.word(1);
            cert(w, c);
        }
        Basis::Unproven(c) => {
            w.word(2);
            cert(w, c);
        }
        Basis::Stated => w.word(3),
        Basis::Sampled { owed } => {
            w.word(4);
            w.word(*owed as u64);
        }
        Basis::Deferred { owed } => {
            w.word(5);
            w.word(*owed as u64);
        }
        Basis::Decided { owed } => {
            w.word(6);
            w.word(*owed as u64);
        }
        Basis::Several(several) => {
            let debts = several.debts();
            w.word(7);
            w.len(debts.iter().count());
            for debt in debts.iter() {
                basis(w, &debt);
            }
        }
    }
}

// ---- records ------------------------------------------------------------------------------

/// A face's content: its surface and its loops' uses, no ids.
fn face(w: &mut dyn Words, rec: &FaceRecord) {
    surface(w, &rec.surface);
    w.len(rec.loops.len());
    for lp in &rec.loops {
        w.len(lp.uses.len());
        for u in &lp.uses {
            edge_use(w, u);
        }
    }
}

/// A use's content: its sense, its pcurve and interval (or its point) and its recorded
/// bound, not its edge's id.
fn edge_use(w: &mut dyn Words, u: &EdgeUse) {
    w.sense(u.sense);
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            w.word(0);
            curve2(w, curve);
            w.all(&[interval.min(), interval.max()]);
        }
        UseGeom::Point(p) => {
            w.word(1);
            w.all(&[p.x, p.y]);
        }
    }
    recorded(w, u.bound.as_deref());
}

/// Whether two surfaces have the same content (module doc), as a face's content holds it.
pub(crate) fn same_surface(a: &Surface, b: &Surface) -> bool {
    core::ptr::eq(a, b) || same_words(a, b, surface)
}

/// Whether two uses have the same content (module doc), as a face's content holds each.
pub(crate) fn same_use(a: &EdgeUse, b: &EdgeUse) -> bool {
    core::ptr::eq(a, b) || same_words(a, b, edge_use)
}

/// An edge's content: its shape and accuracy, no ids.
fn edge(w: &mut dyn Words, g: &EdgeGeom) {
    match &g.shape {
        EdgeShape::Curve {
            curve: c,
            interval: i,
        } => {
            w.word(0);
            curve(w, c);
            w.all(&[i.min(), i.max()]);
        }
        EdgeShape::Collapsed => w.word(1),
    }
    recorded(w, g.accuracy.as_deref());
}

/// The face's content hash, filled on first read.
pub(crate) fn face_hash(rec: &FaceRecord) -> u64 {
    *rec.cells.content().get_or_init(|| {
        let mut h = Hash::default();
        face(&mut h, rec);
        h.0
    })
}

/// The edge's content hash, filled on first read.
pub(crate) fn edge_hash(g: &EdgeGeom) -> u64 {
    *g.cells.content().get_or_init(|| {
        let mut h = Hash::default();
        edge(&mut h, g);
        h.0
    })
}

/// Whether two hash cells, where both are filled, rule out equal content.
fn cells_differ(a: Option<&u64>, b: Option<&u64>) -> bool {
    matches!((a, b), (Some(a), Some(b)) if a != b)
}

/// Whether two face records have the same content (module doc).
pub(crate) fn same_face(a: &FaceRecord, b: &FaceRecord) -> bool {
    if core::ptr::eq(a, b) {
        return true;
    }
    if cells_differ(a.cells.content().get(), b.cells.content().get()) {
        return false;
    }
    same_words(a, b, face)
}

/// Whether two edge geometry parts have the same content (module doc).
pub(crate) fn same_edge(a: &EdgeGeom, b: &EdgeGeom) -> bool {
    if core::ptr::eq(a, b) {
        return true;
    }
    if cells_differ(a.cells.content().get(), b.cells.content().get()) {
        return false;
    }
    same_words(a, b, edge)
}

// ---- bodies -------------------------------------------------------------------------------

/// The ids and topology of a body beside its records' contents, as words: each table's slot
/// count, then each live record's slot and what `rec` writes of it. A face and an edge
/// write their content hash here; [`same_body`] compares their content in its place.
fn table<I: Id, T>(w: &mut dyn Words, t: &Table<I, T>, mut rec: impl FnMut(&mut dyn Words, &T)) {
    w.len(t.slots());
    w.len(t.live());
    for (id, r) in t.iter() {
        w.len(id.slot());
        rec(w, r);
    }
}

/// The ids a face holds: its sides and its uses' edges, loop by loop.
fn face_ids(w: &mut dyn Words, rec: &FaceRecord) {
    rec.sides.iter().for_each(|s| w.len(s.slot()));
    for lp in &rec.loops {
        w.len(lp.uses.len());
        lp.uses.iter().for_each(|u| w.len(u.edge.slot()));
    }
}

/// Whether two faces hold the same ids: sides, and their uses' edges loop by loop.
pub(crate) fn same_ids(a: &FaceRecord, b: &FaceRecord) -> bool {
    a.sides == b.sides
        && a.loops.len() == b.loops.len()
        && a.loops.iter().zip(&b.loops).all(|(p, q)| {
            p.uses.len() == q.uses.len()
                && p.uses.iter().zip(&q.uses).all(|(u, v)| u.edge == v.edge)
        })
}

/// Every part of a body but its faces' and edges' contents; `face` and `edge` write those.
fn body(
    w: &mut dyn Words,
    zone: f64,
    t: &Tables,
    face: &dyn Fn(&mut dyn Words, &FaceRecord),
    edge: &dyn Fn(&mut dyn Words, &EdgeGeom),
) {
    w.f64(zone);
    table(w, &t.regions, |w, r| w.word(u64::from(r.solid)));
    table(w, &t.shells, |w, s| {
        w.len(s.region.slot());
        w.len(s.wires.len());
        s.wires.iter().for_each(|e| w.len(e.slot()));
        w.len(s.lone_vertices.len());
        s.lone_vertices.iter().for_each(|v| w.len(v.slot()));
    });
    table(w, &t.faces, |w, f| {
        face(w, f);
        face_ids(w, f);
    });
    table(w, &t.edges, |w, g| {
        edge(w, g);
        g.ends.iter().for_each(|v| w.len(v.slot()));
    });
    table(w, &t.adjacency, |w, a| {
        w.len(a.fins.len());
        for fin in &a.fins {
            w.len(fin.face.slot());
            w.sense(fin.sense);
        }
    });
    table(w, &t.vertices, |w, v| {
        w.all(&[v.point.x, v.point.y, v.point.z]);
        recorded(w, v.accuracy.as_deref());
    });
}

/// The body's content hash, filled on first read; fills its faces' and edges' hash cells.
pub(crate) fn body_hash(b: &Brep) -> u64 {
    *b.body_content().get_or_init(|| {
        let mut h = Hash::default();
        body(
            &mut h,
            b.resolution().zone().mm(),
            b.tables(),
            &|w, f| w.word(face_hash(f)),
            &|w, g| w.word(edge_hash(g)),
        );
        h.0
    })
}

/// Whether two tables of the same kind have the same live records in the same slots, as
/// `same` decides, sharing the table at once.
fn same_table<I: Id, T>(a: &Table<I, T>, b: &Table<I, T>, same: impl Fn(&T, &T) -> bool) -> bool {
    a.ptr_eq(b)
        || (a.slots() == b.slots()
            && a.live() == b.live()
            && a.iter()
                .zip(b.iter())
                .all(|((i, x), (j, y))| i.slot() == j.slot() && same(x, y)))
}

/// Whether two bodies have the same content (module doc): records compared by content,
/// shared records and tables at once.
pub(crate) fn same_body(a: &Brep, b: &Brep) -> bool {
    if a.resolution().zone().mm().to_bits() != b.resolution().zone().mm().to_bits() {
        return false;
    }
    if cells_differ(a.body_content().get(), b.body_content().get()) {
        return false;
    }
    let (s, t) = (a.tables(), b.tables());
    same_table(&s.regions, &t.regions, |x, y| x.solid == y.solid)
        && same_table(&s.shells, &t.shells, |x, y| {
            x.region == y.region && x.wires == y.wires && x.lone_vertices == y.lone_vertices
        })
        && same_table(&s.faces, &t.faces, |x, y| same_face(x, y) && same_ids(x, y))
        && same_table(&s.edges, &t.edges, |x, y| {
            x.ends == y.ends && same_edge(x, y)
        })
        && same_table(&s.adjacency, &t.adjacency, |x, y| x.fins == y.fins)
        && same_table(&s.vertices, &t.vertices, same_vertex)
}

/// Whether two vertices have the same point and accuracy, to the bit.
pub(crate) fn same_vertex(x: &VertexRecord, y: &VertexRecord) -> bool {
    [x.point.x, x.point.y, x.point.z]
        .iter()
        .zip([y.point.x, y.point.y, y.point.z])
        .all(|(p, q)| p.to_bits() == q.to_bits())
        && same_words(x, y, |w, v| recorded(w, v.accuracy.as_deref()))
}

// ---- the public reads ---------------------------------------------------------------------

impl Brep {
    /// The body's content hash (`content` module, research 84 RB5): equal for bodies with
    /// the same content, ids included, on every run and target. It finds candidates and
    /// never decides: [`Brep::same_content`] does. Filled on first read with its faces' and
    /// edges' hash cells; a face shared with an earlier body keeps its cell.
    #[must_use]
    pub fn content_hash(&self) -> u64 {
        body_hash(self)
    }

    /// Whether `other` has the same content to the bit: the same resolution, ids, topology
    /// and records (every number compared by its bits), so any operation on either gives the
    /// same result. Shared records and tables compare at once; filled hash cells that differ
    /// answer `false` at once; nothing else reads a hash.
    #[must_use]
    pub fn same_content(&self, other: &Self) -> bool {
        same_body(self, other)
    }
}

impl Face<'_, Finished> {
    /// The face's content hash: its surface and its uses' geometry and bounds, not its id,
    /// sides or edge ids (`content` module). It finds candidates; [`Face::same_content`]
    /// decides. Filled on first read.
    #[must_use]
    pub fn content_hash(self) -> u64 {
        face_hash(self.rec)
    }

    /// Whether `other` has the same surface and uses' geometry and bounds to the bit, in the
    /// same order (ids not compared).
    #[must_use]
    pub fn same_content(self, other: Face<'_, Finished>) -> bool {
        same_face(self.rec, other.rec)
    }

    /// Whether `other` lies on the same surface to the bit, whatever its loops: `==` on
    /// surfaces takes `-0.0` for `0.0`, and points read off two such surfaces can differ in a
    /// zero's sign.
    #[must_use]
    pub fn same_surface(self, other: Face<'_, Finished>) -> bool {
        same_surface(&self.rec.surface, &other.rec.surface)
    }
}

impl Edge<'_, Finished> {
    /// The edge's content hash: its shape and accuracy, not its id or its ends' ids
    /// (`content` module). It finds candidates; [`Edge::same_content`] decides. Filled on
    /// first read.
    #[must_use]
    pub fn content_hash(self) -> u64 {
        edge_hash(self.geom)
    }

    /// Whether `other` has the same shape and accuracy to the bit (ids not compared).
    #[must_use]
    pub fn same_content(self, other: Edge<'_, Finished>) -> bool {
        same_edge(self.geom, other.geom)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cylinder, Plane, Surface};

    use super::{face_hash, same_face};
    use crate::table::Id;
    use crate::*;

    /// Two plane faces in the outside region's shell, each a lone vertex on a collapsed edge.
    fn sheets() -> (Brep, [FaceId; 2]) {
        let mut d = Draft::new();
        // One shell per sheet: a shell must be connected.
        let face = |d: &mut Draft, x: f64| {
            let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
            let v = d
                .add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))
                .unwrap();
            let e = d
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .unwrap();
            let lone = EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::new(x, 0.0)));
            d.add_face(FaceRecord::new(
                Surface::Plane(Plane::new(Frame::WORLD)),
                [shell, shell],
                vec![LoopRecord::new(vec![lone])],
            ))
            .unwrap()
        };
        let f = [face(&mut d, 0.0), face(&mut d, 1.0)];
        (d.finish(&Document::default()).unwrap().0, f)
    }

    /// Two faces on one closed net, one with its period recorded: a pcurve past the net's end
    /// is on the one and off the other, so neither stands for the other.
    #[test]
    fn a_net_with_a_period_is_another_surface() {
        let (b, [f, _]) = sheets();
        let on = |net| {
            let mut r = b.face(f).unwrap().record().clone();
            r.surface = Surface::Nurbs(Arc::new(net));
            fresh(&r)
        };
        let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [2.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let (open, closed) = (on(net.clone()), on(net.with_periods()));
        assert!(same_face(&open, &open.clone()) && same_face(&closed, &closed.clone()));
        assert!(!same_face(&open, &closed));
        assert_ne!(face_hash(&open), face_hash(&closed));
    }

    #[test]
    fn a_stale_cell_on_a_written_clone_cannot_make_a_compare_say_same() {
        let (b, [f, _]) = sheets();
        let rec = b.face(f).unwrap().record();
        let _ = face_hash(rec);
        let mut stale = rec.clone();
        stale.loops[0].uses[0].geom = UseGeom::Point(Point2::new(0.5, 0.0));
        assert!(!same_face(rec, &stale));
        assert!(same_face(rec, &rec.clone()));
    }

    /// `rec` with its cells emptied, as a draft takes a record in.
    fn fresh(rec: &FaceRecord) -> FaceRecord {
        let mut r = rec.clone();
        r.cells.reset();
        r
    }

    /// Asserts `a` and `b` differ in content and in a hash filled from nothing.
    fn differs(a: &FaceRecord, b: &FaceRecord) {
        assert!(!same_face(a, b));
        assert_ne!(face_hash(&fresh(a)), face_hash(&fresh(b)));
    }

    #[test]
    fn an_orientation_change_is_another_face_and_ids_are_not() {
        let (b, [f, _]) = sheets();
        let rec = b.face(f).unwrap().record();
        let mut turned = fresh(rec);
        turned.loops[0].uses[0].sense = Sense::Reversed;
        differs(rec, &turned);
        // The plane turned over: its z, so its natural normal, reversed.
        let mut over = fresh(rec);
        let w = Frame::WORLD;
        over.surface = Surface::Plane(Plane::new(
            Frame::from_axes(w.origin(), *w.x(), -*w.z()).unwrap(),
        ));
        differs(rec, &over);
        // A cylinder's sense.
        let cyl = |sense| {
            let mut r = fresh(rec);
            let c = Cylinder::new(Frame::WORLD, Length::from_mm(2.0), sense).unwrap();
            r.surface = Surface::Cylinder(c);
            r
        };
        differs(&cyl(Sense::Forward), &cyl(Sense::Reversed));
        // Zero's sign is a change: compared by bits.
        let at = |x: f64| {
            let mut r = fresh(rec);
            r.loops[0].uses[0].geom = UseGeom::Point(Point2::new(x, 0.0));
            r
        };
        differs(&at(0.0), &at(-0.0));
        // Sides and edge ids are not the face's content.
        let mut swapped = fresh(rec);
        swapped.sides.swap(0, 1);
        swapped.loops[0].uses[0].edge = EdgeId::from_slot(5);
        assert!(same_face(rec, &swapped));
        assert_eq!(face_hash(rec), face_hash(&swapped));
    }

    #[test]
    fn cells_fill_on_first_read_only_and_survive_sharing() {
        let (b, [f, g]) = sheets();
        let cell = |b: &Brep, f| {
            b.tables()
                .faces
                .get(f)
                .unwrap()
                .cells
                .content()
                .get()
                .copied()
        };
        let _ = b.bounding_box();
        let _ = b.face(f).unwrap().uv_box();
        assert!(cell(&b, f).is_none() && b.body_content().get().is_none());
        let h = b.content_hash();
        assert!(cell(&b, f).is_some() && cell(&b, g).is_some());
        // An edit that writes one face: the other is shared and keeps its cell.
        let mut d = b.edit();
        let _ = d.face_mut(g).unwrap();
        let e = d.finish(&Document::default()).unwrap().0;
        assert_eq!(cell(&e, f), cell(&b, f));
        assert!(cell(&e, g).is_none() && e.body_content().get().is_none());
        // The written face kept its fields, so the body has the same content.
        assert_eq!(e.content_hash(), h);
        assert!(e.same_content(&b));
    }
}
