// Written for solidcorex. Apache-2.0.
//! A certified enclosure of a volume, and the sign it decides (the pin's `enclosure.rs`,
//! research 72 §14.16): the volume of a shell, or of the body's solid, as an interval that
//! holds the true value, refined until it is as narrow as asked or excludes zero.
//!
//! - **The flux.** A face's volume is the flux of `(0, 0, z - z0)` through it, `z0` one
//!   grid point for the whole set of faces (their edges' box's middle), so the sum is a volume
//!   whatever `z0` is. Green's theorem in the face's uv, as the estimate takes it (the
//!   `face` module): each trim piece over `t` and the span from the face's `base` to the
//!   piece's `v(t)` over `s in [0, 1]` is a cell `Φ(t, s) = S(u(t), a + s b(t))` whose
//!   integrand is `-(Φ_z - z0) (Φ_t x Φ_s)_z`. Here and below `z` is the field's axis
//!   and `z0` its value ([`Flux`], the pin's choice): `z` itself, or across a set long
//!   along `z` the shorter of `x` and `y`, every reader taking the coordinates in the
//!   cyclic order that puts that axis last.
//! - **A cell.** The integrand's Taylor polynomial of degree `n - 1` at the cell's middle,
//!   integrated exactly, and the Lagrange remainder from the degree-`n` coefficients over
//!   the whole cell ([`Ser`] seeded over the box), every step in [`Ivl`]. A cell over a
//!   surface break line (an arc join, a knot) is enclosed by the integrand's range, hulled
//!   over each patch it meets, times its area, and split until it is clear of the line.
//! - **Columns.** Each piece's columns end at its trim's knots and where it crosses a break
//!   line. A traced trim has a knot per step, so when the set's columns would pass
//!   `SETUP_COLUMNS` only every few knots ends one. A cell across a knot where its trim is
//!   `C^k` is taken to order `k` (its range at `0`), a strip cell across one by its Lipschitz
//!   bound, and either is split at its middle knot before anything else.
//! - **The gaps.** The faces' trims and the edges' curves need not meet: each use adds a
//!   strip between `S(pcurve(t))` and the edge's `C(t)`, ruled (`C(t) + s D(t)`), its flux
//!   integrated as a cell's where `D` is smooth over it and else bounded by its area times
//!   the largest `|z - z0|` (the pin bounds every strip so, row PF2032), and each corner of a loop a cap whose area is bounded by its own
//!   half perimeter squared (the pin squares the caps' summed perimeter). With the edges'
//!   uses balanced (each edge's weighted senses summing to zero, checked), faces,
//!   strips and caps close, so the enclosure holds the volume of the closed boundary.
//! - **Refinement.** The widest cell first (ties by age, so the order is deterministic): a
//!   cell at the first order whose remainder dominates is raised to [`ORDER`]; otherwise it
//!   is split, along `t` or `s` by its remainder's powers. A rigorous sum (outward
//!   rounding) confirms each decision, and the result is the intersection of every
//!   rigorous sum, so refining never widens it.
//! - **Outcomes.** As narrow as asked ([`Settle::Reached`]), or the cell cap or the floor
//!   of the arithmetic first; the sign of an enclosure that still holds zero is a typed
//!   refusal ([`MassUnsupported::SignUndecided`]), never a guess. A sign the corners' caps
//!   alone leave open is refused as soon as the cells show it: no refinement narrows the
//!   caps, so none of the cells to come could decide it. The budget is charged per
//!   cell evaluation; running out is [`MassError::Exhausted`], never a sign.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, VecDeque};
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Loop, RegionId, ShellId, UseGeom,
};
use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::ring::Ring;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{NetProof, Surface};

use crate::breaks::{
    Corners, Dir, Extent, Lines, base_v, bracket, crossings, edge_joins, edge_knots, in_order,
    knots_of, net_lines, sure_joins, surface_breaks,
};
use crate::closed;
use crate::error::{MassDefect, MassError, MassRefusal, MassUnsupported};
use crate::face::{self as face_mass, fail};
use crate::flux::Flux;
use crate::integrand::Set as Integral;
use crate::kronrod::Meter;
use crate::patch::{self, P3, PatchFail};
use crate::rechart;
use crate::sign_memo;
use crate::tseries::{LEN, SMALL, SMALL_TOP, Ser, len};

/// The order a cell starts at.
const FIRST_ORDER: usize = 3;
/// The order a cell is raised to when it is the widest and its remainder dominates.
pub const ORDER: usize = 8;
/// The order of a strip's bound.
const STRIP_ORDER: usize = 4;
// A strip evaluates in the small capacity.
const _: () = assert!(STRIP_ORDER <= SMALL_TOP);
/// The cells an enclosure may hold before it settles.
pub const CELL_BUDGET: usize = 1 << 17;
/// The splits a cell may take.
const MAX_DEPTH: u32 = 60;
/// The patches a cell over a break line may meet before it is enclosed as the whole line.
pub(crate) const MAX_PATCHES: usize = 64;
/// The samples a piece is read at to find its crossings of the break lines.
const SAMPLES: u32 = 16;

/// Why an enclosure stopped refining.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Settle {
    /// It is as narrow as asked (or its sign is decided).
    Reached,
    /// It holds [`CELL_BUDGET`] cells.
    CellCap,
    /// No cell can be split further, or, for a width, most of what is left seems to be in
    /// cells that cannot: the arithmetic's floor. It tells of the width alone: the range
    /// holds the volume as any other does, and no sign is decided by it.
    Floor,
}

/// A volume enclosure: the true volume lies in `[lo, hi]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VolumeEnclosure {
    /// The lower bound.
    pub lo: f64,
    /// The upper bound.
    pub hi: f64,
    /// Why refinement stopped.
    pub settle: Settle,
    /// The cells it was refined to.
    pub cells: usize,
}

impl VolumeEnclosure {
    /// `hi - lo`.
    #[must_use]
    pub fn width(&self) -> f64 {
        self.hi - self.lo
    }

    /// Whether `v` lies in it.
    #[must_use]
    pub fn holds(&self, v: f64) -> bool {
        self.lo <= v && v <= self.hi
    }
}

/// A certified sign.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sign {
    /// Above zero.
    Positive,
    /// Below zero.
    Negative,
    /// Exactly zero: a shell with no face counted once (sheets only).
    Zero,
}

/// A shell's certified sign with the enclosure that decided it: the true volume lies in
/// `[lo, hi]`, which excludes zero unless the shell has no face counted once (then both are
/// zero and the sign is [`Sign::Zero`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SignedVolume {
    /// The sign.
    pub sign: Sign,
    /// The enclosure's low end.
    pub lo: f64,
    /// The enclosure's high end.
    pub hi: f64,
}

impl SignedVolume {
    /// The sign of a shell with no face counted once.
    const ZERO: Self = Self {
        sign: Sign::Zero,
        lo: 0.0,
        hi: 0.0,
    };

    /// The sign `[lo, hi]` decides, if it excludes zero.
    #[must_use]
    pub fn of(lo: f64, hi: f64) -> Option<Self> {
        let sign = if lo > 0.0 {
            Sign::Positive
        } else if hi < 0.0 {
            Sign::Negative
        } else {
            return None;
        };
        Some(Self { sign, lo, hi })
    }

    /// Whether the enclosure lies at least its own width from zero: firm enough that a
    /// change's enclosure ([`net_volume_since`]) can decide the sign beside it cheaply. A
    /// sign decided only just (the enclosure barely past zero) leaves a change nothing to
    /// spend, and the sum stays undecided whatever the change.
    #[must_use]
    pub fn is_firm(self) -> bool {
        firm(Ivl::new(self.lo, self.hi), 1.0)
    }

    /// The volume of the shell's mirror (its faces' weights negated).
    #[must_use]
    pub const fn negated(self) -> Self {
        Self {
            sign: match self.sign {
                Sign::Positive => Sign::Negative,
                Sign::Negative => Sign::Positive,
                Sign::Zero => Sign::Zero,
            },
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}

/// Whether the enclosure reads a procedural face as its net.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Nets {
    /// Read the net of a procedural face whose net is certified over its whole domain
    /// ([`NetProof::Certified`]) and widen the enclosure by [`net_pad`]: the definition's
    /// volume is then enclosed. Refuse any other procedural face
    /// ([`MassUnsupported::ProceduralGap`]).
    Refused,
    /// Read the net as the face.
    Read,
}

/// What a piece of a loop runs along.
#[derive(Clone, Copy)]
enum Path<'a> {
    /// A pcurve.
    Curve(&'a Curve2),
    /// A straight path `a + t d`, `t` in `[0, 1]`.
    Segment { a: Point2, d: Vec2 },
}

/// A piece of a face's boundary over `[lo, hi]`, counted with `sign`.
#[derive(Clone, Copy)]
struct Piece<'a> {
    path: Path<'a>,
    lo: f64,
    hi: f64,
    sign: f64,
}

impl Piece<'_> {
    fn point(&self, t: f64) -> Point2 {
        match self.path {
            Path::Curve(c) => c.point(t),
            Path::Segment { a, d } => a + d * t,
        }
    }

    /// The exact value of coordinate `k` (`0` for `u`, `1` for `v`) when the path holds it
    /// constant: a line or join along the other coordinate, an angle line at rate zero.
    fn level(&self, k: usize) -> Option<f64> {
        let pick = |p: Point2, d: Vec2| {
            let (o, r) = if k == 0 { (p.x, d.x) } else { (p.y, d.y) };
            (r == 0.0).then_some(o)
        };
        match self.path {
            Path::Segment { a, d } => pick(a, d),
            Path::Curve(Curve2::Line(l)) => pick(l.origin(), l.direction()),
            Path::Curve(Curve2::AngleLine(a)) => {
                let other = match a.axis() {
                    AngleAxis::U => 1,
                    AngleAxis::V => 0,
                };
                (k == other && a.rate() == 0.0).then_some(a.other())
            }
            Path::Curve(_) => None,
        }
    }

    /// `[u, v]` Taylor coefficients at `t` (a point or a box) up to degree `n`; a
    /// coordinate the path holds constant is exact (rounding would blur it across a line
    /// it lies on).
    fn coeffs(&self, t: Ivl, n: usize) -> Vec<[Ivl; 2]> {
        let out = match self.path {
            Path::Curve(c) => patch::coeffs2(c, t, n),
            Path::Segment { a, d } => {
                let at = |o: f64, s: f64| Ivl::from(o) + t * Ivl::from(s);
                let mut out = vec![[at(a.x, d.x), at(a.y, d.y)]];
                if n >= 1 {
                    out.push([Ivl::from(d.x), Ivl::from(d.y)]);
                }
                out
            }
        };
        self.exact(out)
    }

    /// `out` with each coordinate the path holds constant set to its exact value.
    fn exact(&self, mut out: Vec<[Ivl; 2]>) -> Vec<[Ivl; 2]> {
        for k in 0..2 {
            if let Some(c) = self.level(k) {
                for (i, x) in out.iter_mut().enumerate() {
                    if let Some(slot) = x.get_mut(k) {
                        *slot = Ivl::from(if i == 0 { c } else { 0.0 });
                    }
                }
            }
        }
        out
    }
}

/// A use's strip: its pcurve against the edge's curve (or the pole's point).
struct Strip<'a> {
    pcurve: &'a Curve2,
    edge: Target<'a>,
    lo: f64,
    hi: f64,
    /// `max |z - z0|` over the boxes of the surface over the pcurve's and of the edge.
    reach: f64,
    /// The use's sense: `1` where its loop runs the pcurve forward, else `-1`.
    sign: f64,
}

/// What a use's strip closes onto.
#[derive(Clone, Copy)]
enum Target<'a> {
    Curve(&'a Curve),
    Point(Point3),
}

/// The columns the start lays across a set's pieces and strips before it groups a trim's
/// knots: an eighth of the cell cap, leaving the rest to refinement.
const SETUP_COLUMNS: usize = CELL_BUDGET / 8;

/// How many curve coefficient sets [`Recent`] keeps.
const RECENT: usize = 4;

/// The last few coefficient sets of curves of kind `K` at degree [`patch::JET`], each by
/// its curve (by address) and the parameter's bits. A cell asks for its curve over its box
/// and at its middle more than once (its ranges, its series, the remainder's), and a
/// use's strip cell for the same ones as its piece's span over the same column; each
/// answer is the kept set cut to the degree asked, which is what [`patch::coeffs2`] or
/// [`patch::coeffs3`] gives at that degree, bit for bit.
struct Recent<'a, K, C> {
    slots: Vec<(&'a K, u64, u64, Vec<C>)>,
    next: usize,
}

impl<'a, K, C: Copy> Recent<'a, K, C> {
    fn new() -> Self {
        Self {
            slots: Vec::with_capacity(RECENT),
            next: 0,
        }
    }

    /// The coefficients of `curve` at `t` up to degree `n <= JET`, from `full` (the set
    /// at degree `JET`) when not kept.
    fn get(&mut self, curve: &'a K, t: Ivl, n: usize, full: impl FnOnce() -> Vec<C>) -> Vec<C> {
        let (lo, hi) = (t.lo.to_bits(), t.hi.to_bits());
        let kept = self
            .slots
            .iter()
            .find(|s| std::ptr::eq(s.0, curve) && s.1 == lo && s.2 == hi);
        if let Some(s) = kept {
            return s.3.iter().take(n + 1).copied().collect();
        }
        let set = full();
        let out = set.iter().take(n + 1).copied().collect();
        let slot = (curve, lo, hi, set);
        if let Some(old) = self.slots.get_mut(self.next) {
            *old = slot;
        } else {
            self.slots.push(slot);
        }
        self.next = (self.next + 1) % RECENT;
        out
    }
}

/// The curves' recent coefficient sets: the pcurves' and the edges'.
struct Memo<'a> {
    pcurves: Recent<'a, Curve2, [Ivl; 2]>,
    edges: Recent<'a, Curve, [Ivl; 3]>,
}

impl<'a> Memo<'a> {
    fn new() -> Self {
        Self {
            pcurves: Recent::new(),
            edges: Recent::new(),
        }
    }

    /// [`Piece::coeffs`], through the recent sets.
    fn coeffs(&mut self, p: &Piece<'a>, t: Ivl, n: usize) -> Vec<[Ivl; 2]> {
        match p.path {
            Path::Curve(c) if n <= patch::JET => {
                let out = self
                    .pcurves
                    .get(c, t, n, || patch::coeffs2(c, t, patch::JET));
                p.exact(out)
            }
            _ => p.coeffs(t, n),
        }
    }

    /// [`target_at`], through the recent sets.
    fn target(&mut self, target: Target<'a>, at: Ivl, n: usize) -> Vec<[Ivl; 3]> {
        match target {
            Target::Curve(c) if n <= patch::JET => self
                .edges
                .get(c, at, n, || patch::coeffs3(c, at, patch::JET)),
            _ => target_at(target, at, n),
        }
    }

    /// The `u` and `v` ranges of a piece over `[t0, t1]`, and whether its `u` is constant.
    fn ranges(&mut self, p: &Piece<'a>, t0: f64, t1: f64) -> (Ivl, Ivl, bool) {
        let c = self.coeffs(p, Ivl::new(t0, t1), 1);
        let [u, v] = c.first().copied().unwrap_or([Ivl::whole(); 2]);
        let du = c.get(1).map_or(Ivl::whole(), |x| x[0]);
        (u, v, du.lo == 0.0 && du.hi == 0.0)
    }

    /// `u` and `v`, a piece's ranges over `[t0, t1]`, each cut to its values at the ends
    /// where its derivative over the cell keeps one sign (the mean value theorem): a box
    /// evaluation's wrapping can otherwise push the range across a knot line the piece
    /// never reaches (the pin's `tighten_monotone`).
    fn tightened(&mut self, p: &Piece<'a>, (t0, t1): (f64, f64), u: Ivl, v: Ivl) -> (Ivl, Ivl) {
        if t0 >= t1 {
            return (u, v);
        }
        let d = self
            .coeffs(p, Ivl::new(t0, t1), 1)
            .get(1)
            .copied()
            .unwrap_or([Ivl::whole(); 2]);
        let mono = |x: Ivl| x.lo >= 0.0 || x.hi <= 0.0;
        let (mono_u, mono_v) = (mono(d[0]), mono(d[1]));
        if !mono_u && !mono_v {
            return (u, v);
        }
        let mut at = |t: f64| self.coeffs(p, Ivl::from(t), 0).first().copied();
        let (Some(a), Some(b)) = (at(t0), at(t1)) else {
            return (u, v);
        };
        let clamp = |cur: Ivl, h: Ivl| {
            let (lo, hi) = (cur.lo.max(h.lo), cur.hi.min(h.hi));
            if lo <= hi { Ivl::new(lo, hi) } else { cur }
        };
        (
            if mono_u { clamp(u, a[0].hull(b[0])) } else { u },
            if mono_v { clamp(v, a[1].hull(b[1])) } else { v },
        )
    }
}

/// A trim's knots, each with how smooth the trim is across it (see [`sure_joins`]).
type Joins = Vec<(f64, usize)>;

/// The joins of `joins` strictly inside `(t0, t1)`.
fn within(joins: &[(f64, usize)], t0: f64, t1: f64) -> &[(f64, usize)] {
    let a = joins.partition_point(|j| j.0 <= t0);
    let b = joins.partition_point(|j| j.0 < t1).max(a);
    joins.get(a..b).unwrap_or(&[])
}

/// The place in `[t0, t1]` that a run's Taylor form is taken about ([`patch::short_of`]).
fn middle(t0: f64, t1: f64) -> f64 {
    patch::short_of(t0 + (t1 - t0) / 2.0, t0, t1)
}

/// A face as the enclosure reads it.
struct FaceData<'a> {
    face: Face<'a>,
    weight: f64,
    base: f64,
    pieces: Vec<Piece<'a>>,
    strips: Vec<Strip<'a>>,
    /// Each piece's joins, and each strip's ([`strip_joins`]).
    piece_joins: Vec<Joins>,
    strip_joins: Vec<Joins>,
    /// Each piece's joins at no float, and each strip's.
    piece_corners: Vec<Arc<Corners>>,
    strip_corners: Vec<Arc<Corners>>,
    /// Each piece's proved brackets about its crossings of the break lines.
    piece_brackets: Vec<Vec<Bracket>>,
}

/// A proved bracket `[lo, hi]` about a piece's crossing of a break line at the column end
/// `at`: the trim's coordinate lies on one side of the line at `lo` and on the other at
/// `hi` ([`crate::breaks::bracket`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Bracket {
    at: f64,
    lo: f64,
    hi: f64,
}

/// A span end in `v`: a constant or the piece's `v(t)`.
#[derive(Clone, Copy, Debug)]
enum End {
    Const(f64),
    Curve,
}

/// What a cell covers.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// A Taylor cell: `s` over `[s0, s1]` of the span `[a, b]`.
    Span {
        face: usize,
        piece: usize,
        a: End,
        b: End,
        s0: f64,
        s1: f64,
        order: usize,
    },
    /// A strip's piece.
    Strip { face: usize, strip: usize },
    /// A whole column of a piece on a net, enclosed from its knot spans' control nets
    /// ([`Engine::column_bound`]) until it is refined into its span cells.
    Column { face: usize, piece: usize },
}

/// A cell and its enclosure.
#[derive(Clone, Copy, Debug)]
struct Cell {
    kind: Kind,
    t0: f64,
    t1: f64,
    depth: u32,
    value: Ivl,
    /// The remainder's share of the width.
    rem: f64,
    /// Whether the remainder asks for a split along `t` (else `s`).
    split_t: bool,
}

/// A heap entry: the widest first, then the oldest.
#[derive(Clone, Copy)]
struct Entry {
    width: f64,
    seq: u64,
    cell: usize,
}

impl PartialEq for Entry {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Entry {}
impl PartialOrd for Entry {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Entry {
    fn cmp(&self, o: &Self) -> Ordering {
        self.width
            .total_cmp(&o.width)
            .then_with(|| o.seq.cmp(&self.seq))
    }
}

/// `x` rounded up past its rounding.
fn up(x: f64) -> f64 {
    Ivl::checked(x, x).hi
}

/// The magnitude bound of `x` as an interval `[0, |x|]`'s top.
fn mag(x: Ivl) -> Ivl {
    Ivl::from(x.mag())
}

/// `x` less the whole multiple of `period` nearest it.
fn reduce(x: f64, period: Option<f64>) -> f64 {
    match period {
        Some(p) => x - (x / p).round() * p,
        None => x,
    }
}

/// The weighted faces of a volume and their common `z0`.
struct Set<'a> {
    faces: Vec<FaceData<'a>>,
    flux: Flux,
    /// The caps' bound, and the weighted values of the faces taken whole ([`rechart`]).
    caps: Ivl,
    /// The weighted values of the faces taken whole alone.
    whole: Ivl,
    /// The caps' bound alone, at least zero: no refinement narrows it.
    corners: f64,
    /// Whether any face was taken whole.
    recharted: bool,
}

/// The faces of `shell` with their weights: `+1` for a back side, `-1` for a front side, a
/// face with both sides in the shell (a sheet) cancelling.
pub(crate) fn shell_weights(
    body: &Brep,
    shell: ShellId,
) -> Result<Vec<(Face<'_>, f64)>, MassError> {
    let s = body
        .shell(shell)
        .ok_or(MassError::Refused(MassRefusal::NoShell { shell }))?;
    let mut out: BTreeMap<FaceId, (Face<'_>, f64)> = BTreeMap::new();
    for (f, side) in s.faces() {
        let w = match side {
            FaceSide::Back => 1.0,
            FaceSide::Front => -1.0,
        };
        out.entry(f.id()).or_insert((f, 0.0)).1 += w;
    }
    Ok(out.into_values().filter(|&(_, w)| w != 0.0).collect())
}

/// The body's faces weighted as the volume of its solid counts them: `+1` with the solid
/// behind, `-1` in front, `0` between two solids or two voids.
fn body_weights(body: &Brep) -> Vec<(Face<'_>, f64)> {
    body.faces()
        .filter_map(|f| {
            let solid = |side| f.shell(side).region().is_solid();
            let w = f64::from(i8::from(solid(FaceSide::Back)) - i8::from(solid(FaceSide::Front)));
            (w != 0.0).then_some((f, w))
        })
        .collect()
}

/// Whether `shell` is closed: the uses of each of its edges by its faces, a sheet's two sides
/// cancelling, balance, so that it has an inside and a volume to enclose.
///
/// # Errors
///
/// [`MassRefusal::NoShell`] for a shell the body does not have, [`MassRefusal::OpenBoundary`]
/// for an edge whose uses do not balance.
pub fn shell_closed(body: &Brep, shell: ShellId) -> Result<(), MassError> {
    balanced(&shell_weights(body, shell)?)
}

/// Refuses a weighted face set whose edges' uses do not balance: its boundary is open.
fn balanced(faces: &[(Face<'_>, f64)]) -> Result<(), MassError> {
    let mut sum: BTreeMap<EdgeId, i64> = BTreeMap::new();
    for &(f, w) in faces {
        for lp in f.loops() {
            for u in lp.uses() {
                let e = u.edge();
                if matches!(e.shape(), EdgeShape::Collapsed) {
                    continue;
                }
                let s: i64 = match u.sense() {
                    Sense::Forward => 1,
                    Sense::Reversed => -1,
                };
                *sum.entry(e.id()).or_insert(0) += s * w as i64;
            }
        }
    }
    match sum.into_iter().find(|&(_, s)| s != 0) {
        Some((edge, _)) => Err(MassError::Refused(MassRefusal::OpenBoundary { edge })),
        None => Ok(()),
    }
}

fn no_box(at: Entity) -> MassError {
    MassError::Unsupported(MassUnsupported::NoBox { at })
}

/// The box of the weighted faces' edges: it places `z0`, which any finite value would
/// serve (a closed boundary's flux does not depend on it). The edges' and not the faces'
/// boxes, so the enclosure reads the boundary alone: a face whose region's box the body
/// cannot prove (a thin planar annulus, its loops' boxes overlapping) still encloses.
fn set_box(faces: &[(Face<'_>, f64)]) -> Result<Option<Extent3d>, MassError> {
    let mut b: Option<Extent3d> = None;
    for &(f, _) in faces {
        for lp in f.loops() {
            for u in lp.uses() {
                let e = u.edge();
                let eb = e
                    .bounding_box()
                    .ok_or_else(|| no_box(Entity::from(e.id())))?;
                b = Some(b.map_or(eb, |x| x.union(eb)));
            }
        }
    }
    Ok(b)
}

/// The deepest halving of a pcurve span whose enclosure is not finite, and the most
/// halvings of one span ([`SPLIT_BUDGET`], the 64 pieces six levels of a whole tree make): a
/// circle passing a hair from a sphere's pole is not finite only in the chain of pieces next
/// to the pass, two a level, which six levels do not reach.
const SPLITS: u32 = 40;
/// The most halvings of one span ([`SPLITS`]).
const SPLIT_BUDGET: u32 = 63;

/// A box holding `surface` over the uv image of `curve` on `[lo, hi]`: the whole span's
/// enclosure, or the hull of its halves' where that is not finite (a pcurve seen through a
/// chart's inverse, near the chart's pole, encloses only in pieces), to `depth` halvings.
fn strip_box(surface: &Surface, curve: &Curve2, lo: f64, hi: f64, depth: u32) -> Option<Extent3d> {
    let mut left = SPLIT_BUDGET;
    strip_box_within(surface, curve, lo, hi, depth, &mut left)
}

/// [`strip_box`], at most `left` halvings in all.
fn strip_box_within(
    surface: &Surface,
    curve: &Curve2,
    lo: f64,
    hi: f64,
    depth: u32,
    left: &mut u32,
) -> Option<Extent3d> {
    let trim = curve.enclose_over(lo, hi);
    let whole = Extent2d::from_bounds(trim.x.lo, trim.y.lo, trim.x.hi, trim.y.hi)
        .map(|uv| within_domain(surface, uv))
        .and_then(|uv| surface.box_over(uv));
    if whole.is_some() {
        return whole;
    }
    let mid = 0.5 * (lo + hi);
    if depth == 0 || *left == 0 || !(lo < mid && mid < hi) {
        return None;
    }
    *left -= 1;
    let a = strip_box_within(surface, curve, lo, mid, depth - 1, left)?;
    let b = strip_box_within(surface, curve, mid, hi, depth - 1, left)?;
    Some(a.union(b))
}

/// `uv` cut to the ends of each bounded direction of `surface`'s domain: a trim lies on the
/// surface, so its enclosure's rounding past an end it runs along (a net's knots end at
/// exactly `0` and `1`) is not part of it, and a box over the domain is one the surface
/// can enclose. The same rounding past the cut of a closed net is taken off. A box that does
/// not meet the domain, and an open direction or an analytic kind's turn, are left as they are.
pub(crate) fn within_domain(surface: &Surface, uv: Extent2d) -> Extent2d {
    let uv = within_ends(surface, uv);
    if !matches!(surface, Surface::Nurbs(_)) {
        return uv;
    }
    let d = surface.domain();
    let (u0, u1) = d.u.up_to_cut(uv.min().x, uv.max().x);
    let (v0, v1) = d.v.up_to_cut(uv.min().y, uv.max().y);
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(uv)
}

/// `uv` cut to the ends of each bounded direction of `surface`'s domain, and past the cut of a closed
/// net as it is given, however little: a box that says how far a path may reach
/// ([`crate::closure::area_off`]) must not end before it does. [`within_domain`] takes off what is
/// inside the cut's rounding, which where the knots lie far out is a length of the surface.
pub(crate) fn within_ends(surface: &Surface, uv: Extent2d) -> Extent2d {
    let d = surface.domain();
    let cut = |d: ParamDomain, lo: f64, hi: f64| match d {
        ParamDomain::Bounded(e) if e.min() <= hi && lo <= e.max() => {
            (lo.max(e.min()), hi.min(e.max()))
        }
        _ => (lo, hi),
    };
    let (u0, u1) = cut(d.u, uv.min().x, uv.max().x);
    let (v0, v1) = cut(d.v, uv.min().y, uv.max().y);
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(uv)
}

/// `x` less its rounding at each end (a few units in the last place of its larger end), for
/// reading which lines of a surface a pcurve's range crosses ([`Engine::strip`]): the
/// surface's formula on one side of a line continued a rounding past it is the surface there
/// to within that rounding. A range no wider than twice that is its middle.
fn unrounded(x: Ivl) -> Ivl {
    if !x.is_finite() {
        return x;
    }
    let e = 8.0 * f64::EPSILON * x.lo.abs().max(x.hi.abs()).max(1.0);
    if x.hi - x.lo > 2.0 * e {
        Ivl::new(x.lo + e, x.hi - e)
    } else {
        Ivl::from(x.mid())
    }
}

/// `max |z - z0|` over a box.
fn reach(b: &Extent3d, flux: Flux) -> f64 {
    let (lo, hi) = (flux.coord(b.min()), flux.coord(b.max()));
    up((hi - flux.at).abs().max((lo - flux.at).abs()))
}

/// The surface's point on the patch holding `near`, at series `u` and `v`.
fn eval<const L: usize>(
    face: Face<'_>,
    u: &Ser<L>,
    v: &Ser<L>,
    near: Point2,
) -> Result<P3<L>, MassError> {
    patch::eval(face.surface(), u, v, near).map_err(|e| match e {
        PatchFail::Kind => MassError::Unsupported(MassUnsupported::NoSeries { face: face.id() }),
        PatchFail::Table => MassError::Defect(MassDefect::IntegrandNotFinite {
            at: Entity::from(face.id()),
        }),
    })
}

/// The spans of a column from `base` to a piece whose `v` ranges over `v`: the lines
/// between them, from the base toward it, in `(base, v.lo]` above it, `[v.hi, base)` below;
/// a piece straddling a line has its last span straddle it too, enclosed by its range until
/// split clear. A piece held exactly at `level` on a line adds no span from that line to
/// itself: the span is empty, its integrand zero (the pin's `constant_v_at`).
fn column_spans(s: &Surface, base: f64, v: Ivl, level: Option<f64>) -> Vec<(End, End)> {
    let ends: Vec<f64> = if v.lo >= base {
        rough(s, Dir::V, base, f64::next_up(v.lo))
    } else if v.hi <= base {
        let mut b = rough(s, Dir::V, f64::next_down(v.hi), base);
        b.reverse();
        b
    } else {
        Vec::new()
    };
    let mut out = Vec::with_capacity(ends.len() + 1);
    let mut a = End::Const(base);
    for b in ends.into_iter().map(End::Const).chain([End::Curve]) {
        let empty = matches!((a, b, level), (End::Const(x), End::Curve, Some(l)) if x == l);
        if !empty {
            out.push((a, b));
        }
        a = b;
    }
    out
}

/// The lines across which `s` may not be smooth, strictly inside `(lo, hi)`: an analytic
/// kind's arc joins (its uv is the rational quarter arcs', C1 at a join: each arc's formula
/// continued past its end is the circle at other angles) and a NURBS surface's inner knots.
/// A NURBS surface's end knots are not lines: its end span's formula continued past the
/// domain's edge is as smooth as inside it, and a face reaching that edge has every cell's
/// rounded range straddle it, so counting it would leave those cells unbounded. A closed
/// net's cuts are, where a box runs past one by more than a rounding: past it lies the next
/// copy's first span, not the end span continued (coil-sign-2).
fn rough(s: &Surface, dir: Dir, lo: f64, hi: f64) -> Vec<f64> {
    if s.net().is_some() {
        // A closed net's other copies have the same inner knots, a whole period over
        // (PF826): a box on one is cut there as on the net's own.
        return net_lines(s, dir, (lo, hi), Lines::Inner);
    }
    surface_breaks(s, dir, lo, hi)
}

/// [`rough`] along `u`, for tests elsewhere in the crate.
#[cfg(test)]
pub(crate) fn rough_lines(s: &Surface, lo: f64, hi: f64) -> Vec<f64> {
    rough(s, Dir::U, lo, hi)
}

/// Whether `s` may be discontinuous across a line in `x` (its ends included): a NURBS
/// knot of full multiplicity inside the knot vector.
fn torn(s: &Surface, dir: Dir, x: Ivl) -> bool {
    let Some(n) = s.net() else {
        return false;
    };
    let kv = n.knot_vector(match dir {
        Dir::U => ParamAxis::U,
        Dir::V => ParamAxis::V,
    });
    let knots = kv.knots();
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return false;
    };
    knots.chunk_by(|a, b| a == b).any(|run| {
        run.len() > kv.degree()
            && run
                .first()
                .is_some_and(|&k| first < k && k < last && x.lo <= k && k <= x.hi)
    })
}

/// Every patch a box `[u] x [v]` meets, as its part of the box: `[u] x [v]` cut at the lines
/// across which `s` may not be smooth ([`rough`]). `None` when it meets more than
/// [`MAX_PATCHES`] or is not finite. Each part is read by its own patch's formula alone
/// ([`Patch::clip`]), as the pin's `partials_over` reads each piece over its own span:
/// a patch's formula continued over the rest of the box can be unbounded there (a span a
/// rounding wide, from a quarter arc's parametrisation, has coefficients of its inverse
/// width's powers).
fn patches(s: &Surface, u: Ivl, v: Ivl) -> Option<Vec<Patch>> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    let parts = |dir, x: Ivl| {
        let mut ends = vec![x.lo];
        ends.extend(rough(s, dir, x.lo, x.hi));
        ends.push(x.hi);
        ends.windows(2)
            .filter_map(|w| match *w {
                [a, b] => Some(Ivl::new(a, b)),
                _ => None,
            })
            .collect::<Vec<Ivl>>()
    };
    let (us, vs) = (parts(Dir::U, u), parts(Dir::V, v));
    if us.len() * vs.len() > MAX_PATCHES {
        return None;
    }
    Some(
        us.iter()
            .flat_map(|&a| vs.iter().map(move |&b| Patch { u: a, v: b }))
            .collect(),
    )
}

/// A patch's part of a box ([`patches`]).
#[derive(Clone, Copy)]
struct Patch {
    u: Ivl,
    v: Ivl,
}

impl Patch {
    /// The point its formula is taken about: the middle.
    fn near(&self) -> Point2 {
        Point2::new(
            self.u.lo + (self.u.hi - self.u.lo) / 2.0,
            self.v.lo + (self.v.hi - self.v.lo) / 2.0,
        )
    }

    /// The series `u` and `v` with their constant terms (their ranges over the box) met with
    /// the part: the box's points on this patch. `None` when either misses it (no point of
    /// the box lies on it).
    fn clip<const L: usize>(&self, u: &Ser<L>, v: &Ser<L>) -> Option<(Ser<L>, Ser<L>)> {
        let meets = |x: Ivl, p: Ivl| x.lo.max(p.lo) <= x.hi.min(p.hi);
        (meets(u.at(0, 0), self.u) && meets(v.at(0, 0), self.v)).then(|| {
            (
                u.clip_constant(self.u.lo, self.u.hi),
                v.clip_constant(self.v.lo, self.v.hi),
            )
        })
    }

    /// [`Patch::clip`] where a series that misses the part is moved to its nearest end: to
    /// weigh a split, never to enclose.
    fn nearest<const L: usize>(&self, u: &Ser<L>, v: &Ser<L>) -> (Ser<L>, Ser<L>) {
        let to = |s: &Ser<L>, p: Ivl| {
            let x = s.at(0, 0);
            if x.lo.max(p.lo) <= x.hi.min(p.hi) {
                s.clip_constant(p.lo, p.hi)
            } else {
                let end = if x.hi < p.lo { p.lo } else { p.hi };
                (*s + Ser::constant(Ivl::from(end) - x, 1)).clip_constant(p.lo, p.hi)
            }
        };
        (to(u, self.u), to(v, self.v))
    }
}

/// The hull of `span(i, j)` (a span's range of `(z0 - z) (x_u y_v - x_v y_u)`, [`span_g`])
/// over the knot spans of `n` that the box `[u] x [v]` meets. `None` where the box reaches
/// past the knots, meets more than `cap` spans, or a span's range cannot be read.
fn net_range(
    n: &NurbsSurface<3>,
    u: Ivl,
    v: Ivl,
    cap: usize,
    mut span: impl FnMut(usize, usize) -> Option<Ivl>,
) -> Option<Ivl> {
    let su = spans_over(n.knot_vector(ParamAxis::U), u)?;
    let sv = spans_over(n.knot_vector(ParamAxis::V), v)?;
    if su.len() * sv.len() > cap {
        return None;
    }
    let mut out: Option<Ivl> = None;
    for &i in &su {
        for &j in &sv {
            let g = span(i, j)?;
            out = Some(out.map_or(g, |x| x.hull(g)));
        }
    }
    out
}

/// The knot spans `i` (`k[i] < k[i + 1]`) whose closed interval meets `x`, of a knot
/// vector's domain `[k[p], k[m - p]]`; `None` where `x` is not finite or reaches past it.
fn spans_over(kv: &KnotVector, x: Ivl) -> Option<Vec<usize>> {
    let (k, p) = (kv.knots(), kv.degree());
    let last_span = k.len().checked_sub(p + 2)?;
    let (first, last) = (*k.get(p)?, *k.get(last_span + 1)?);
    if !(x.is_finite() && first <= x.lo && x.hi <= last) {
        return None;
    }
    let mut i = k.partition_point(|&t| t < x.lo).saturating_sub(1).max(p);
    let mut out = Vec::new();
    while i <= last_span {
        let (a, b) = (*k.get(i)?, *k.get(i + 1)?);
        if a > x.hi {
            break;
        }
        if a < b && x.lo <= b {
            out.push(i);
        }
        i += 1;
    }
    Some(out)
}

/// The range of `(z0 - z) (x_u y_v - x_v y_u)` over knot span `(i, j)` of `n`, from its
/// control net: the point in its points' hull, `S_u` and `S_v` of the homogeneous point and
/// the weight in their difference nets' hulls (a B-spline's derivative is the B-spline of
/// its scaled differences), a rational span's by the quotient rule `S_u = (A_u - S W_u) / W`
/// with every weight positive (`None` otherwise). Taken about the span's first control
/// point, so the hulls grow with the span's size, not with its distance from the origin.
fn span_g(n: &NurbsSurface<3>, i: usize, j: usize, flux: Flux) -> Option<Ivl> {
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let (p, q) = (ku.degree(), kv.degree());
    let (i0, j0) = (i.checked_sub(p)?, j.checked_sub(q)?);
    let pts = n.points();
    let ws = n.weights();
    // In the field's turned frame ([`Flux::turn`]).
    let o = flux.turn(*pts.get(i0, j0)?);
    // `(P - o, w)` at a control point.
    let at = |a: usize, b: usize| -> Option<([Ivl; 3], Ivl)> {
        let pt = pts.get(a, b)?;
        let w = match ws {
            Some(ws) => *ws.get(a, b)?,
            None => 1.0,
        };
        let ([px, py, pz], [ox, oy, oz]) = (flux.turn(*pt), o);
        let d = [(px, ox), (py, oy), (pz, oz)].map(|(p, q)| Ivl::from(p) - Ivl::from(q));
        Some((d, Ivl::from(w)))
    };
    let hull3 = |acc: Option<[Ivl; 3]>, x: [Ivl; 3]| {
        Some(acc.map_or(x, |[a0, a1, a2]| {
            let [x0, x1, x2] = x;
            [a0.hull(x0), a1.hull(x1), a2.hull(x2)]
        }))
    };
    let hull1 = |acc: Option<Ivl>, x: Ivl| Some(acc.map_or(x, |a| a.hull(x)));
    let (mut d, mut w) = (None, None);
    for a in i0..=i {
        for b in j0..=j {
            let (x, y) = at(a, b)?;
            d = hull3(d, x);
            w = hull1(w, y);
        }
    }
    let (d, w) = (d?, w?);
    if w.lo <= 0.0 || w.lo.is_nan() {
        return None;
    }
    // The derivative's coefficients along one direction: `deg (Q[a+1] - Q[a]) / (k[a +
    // deg + 1] - k[a + 1])` for the homogeneous point `w (P - o)` and the weight.
    let diffs = |along_u: bool| -> Option<([Ivl; 3], Ivl)> {
        let (deg, knots) = if along_u {
            (p, ku.knots())
        } else {
            (q, kv.knots())
        };
        let zero = Ivl::from(0.0);
        if deg == 0 {
            return Some(([zero; 3], zero));
        }
        let (mut da, mut dw) = (None, None);
        let (alo, ahi, blo, bhi) = if along_u {
            (i0, i, j0, j)
        } else {
            (j0, j, i0, i)
        };
        for a in alo..ahi {
            let den = Ivl::from(*knots.get(a + deg + 1)?) - Ivl::from(*knots.get(a + 1)?);
            if den.lo <= 0.0 || den.lo.is_nan() {
                return None;
            }
            let scale = Ivl::from(deg as f64) / den;
            for b in blo..=bhi {
                let ((x0, w0), (x1, w1)) = if along_u {
                    (at(a, b)?, at(a + 1, b)?)
                } else {
                    (at(b, a)?, at(b, a + 1)?)
                };
                let ([a0, a1, a2], [b0, b1, b2]) = (x0, x1);
                let h = [(a0, b0), (a1, b1), (a2, b2)].map(|(p, q)| (w1 * q - w0 * p) * scale);
                da = hull3(da, h);
                dw = hull1(dw, (w1 - w0) * scale);
            }
        }
        Some((da?, dw?))
    };
    let (au, wu) = diffs(true)?;
    let (av, wv) = diffs(false)?;
    let quotient = |a: Ivl, x: Ivl, dw: Ivl| {
        if ws.is_some() { (a - x * dw) / w } else { a }
    };
    let (xu, yu) = (quotient(au[0], d[0], wu), quotient(au[1], d[1], wu));
    let (xv, yv) = (quotient(av[0], d[0], wv), quotient(av[1], d[1], wv));
    let jac = xu * yv - xv * yu;
    let h = Ivl::from(flux.at) - (Ivl::from(o[2]) + d[2]);
    let g = h * jac;
    g.is_finite().then_some(g)
}

/// Whether a line across which `s` may not be smooth lies strictly inside `x`.
fn crosses(s: &Surface, dir: Dir, x: Ivl) -> bool {
    !x.is_finite() || !rough(s, dir, x.lo, x.hi).is_empty()
}

/// One loop as the enclosure reads it: its pieces, its uses' strips, its corners' cap
/// areas ([`cap_area`]) and its net `u` winding.
struct Walked<'a> {
    pieces: Vec<Piece<'a>>,
    strips: Vec<Strip<'a>>,
    caps: Ivl,
    wind_u: f64,
}

/// A loop's pcurve uses as pieces, each with its target, its entry and exit parameters and
/// its end vertices' points.
type LoopUse<'a> = (Piece<'a>, Target<'a>, f64, f64, Point3, Point3);

/// A loop's pcurve uses (`LoopUse`).
fn loop_uses(lp: Loop<'_>) -> Vec<LoopUse<'_>> {
    let mut uses = Vec::new();
    for u in lp.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        let target = match u.edge().shape() {
            EdgeShape::Curve { curve: c, .. } => Target::Curve(c),
            EdgeShape::Collapsed => Target::Point(u.start().point()),
        };
        let sign = match u.sense() {
            Sense::Forward => 1.0,
            Sense::Reversed => -1.0,
        };
        let (lo, hi) = (interval.min(), interval.max());
        let (t_in, t_out) = if sign < 0.0 { (hi, lo) } else { (lo, hi) };
        uses.push((
            Piece {
                path: Path::Curve(curve),
                lo,
                hi,
                sign,
            },
            target,
            t_in,
            t_out,
            u.start().point(),
            u.end().point(),
        ));
    }
    uses
}

/// The joins of a loop's uses: for each use, where it ends and the straight step (reduced
/// by the periods) to the next use's start.
fn loop_joins(uses: &[LoopUse<'_>], periods: (Option<f64>, Option<f64>)) -> Vec<(Point2, Vec2)> {
    uses.iter()
        .enumerate()
        .map(|(i, a)| {
            let b = uses.get((i + 1) % uses.len()).unwrap_or(a);
            let e = a.0.point(a.3);
            let gap = b.0.point(b.2) - e;
            (
                e,
                Vec2::new(reduce(gap.x, periods.0), reduce(gap.y, periods.1)),
            )
        })
        .collect()
}

/// A loop's net winding in `u` and `v`, its pieces and joins summed.
fn loop_winding(uses: &[LoopUse<'_>], joins: &[(Point2, Vec2)]) -> (f64, f64) {
    let (mut wind_u, mut wind_v) = (0.0, 0.0);
    for (a, &(e, d)) in uses.iter().zip(joins) {
        let s = a.0.point(a.2);
        wind_u += (e.x - s.x) + d.x;
        wind_v += (e.y - s.y) + d.y;
    }
    (wind_u, wind_v)
}

/// The periods of a face's surface domain.
fn face_periods(face: Face<'_>) -> (Option<f64>, Option<f64>) {
    let domain = face.surface().domain();
    (domain.u.period(), domain.v.period())
}

/// Refuses a loop winding round the `v` period; else its `u` winding.
fn checked_winding(face: Face<'_>, lp: Loop<'_>) -> Result<f64, MassError> {
    if let Some((_, d)) = crate::face::pole_turn(face, lp) {
        return Ok(d.x);
    }
    let periods = face_periods(face);
    let uses = loop_uses(lp);
    let (wind_u, wind_v) = loop_winding(&uses, &loop_joins(&uses, periods));
    if let Some(pv) = periods.1
        && wind_v.abs() > 0.5 * pv
    {
        return Err(MassError::Unsupported(MassUnsupported::VWrap {
            face: face.id(),
        }));
    }
    Ok(wind_u)
}

/// Refuses `u` windings that do not cancel over a face's loops.
fn check_net_winding(face: Face<'_>, net_u: f64) -> Result<(), MassError> {
    if let Some(pu) = face_periods(face).0
        && net_u.abs() > 0.5 * pu
    {
        return Err(MassError::Unsupported(MassUnsupported::NetWinding {
            face: face.id(),
        }));
    }
    Ok(())
}

/// One loop of `face` as pieces, joined straight where consecutive pcurves do not meet (the
/// estimate's walk, `face::pieces`); its strips; its caps' areas added to `caps` (a face's
/// walk sums its loops' in one run); its `u` winding.
fn walk_loop<'a>(
    face: Face<'a>,
    lp: Loop<'a>,
    flux: Flux,
    mut caps: Ivl,
) -> Result<Walked<'a>, MassError> {
    if let Some((a, d)) = crate::face::pole_turn(face, lp) {
        // The entire parallel maps to a point, so no gap strip or cap.
        return Ok(Walked {
            pieces: vec![Piece {
                path: Path::Segment { a, d },
                lo: 0.0,
                hi: 1.0,
                sign: 1.0,
            }],
            strips: Vec::new(),
            caps,
            wind_u: d.x,
        });
    }
    let id = face.id();
    let surface = face.surface();
    let periods = face_periods(face);
    let uses = loop_uses(lp);
    let mut strips = Vec::with_capacity(uses.len());
    for (u, a) in lp
        .uses()
        .filter(|u| matches!(u.geom(), UseGeom::Pcurve { .. }))
        .zip(&uses)
    {
        let edge = u.edge();
        let ebox = edge
            .bounding_box()
            .ok_or_else(|| no_box(Entity::from(edge.id())))?;
        let Path::Curve(curve) = a.0.path else {
            continue;
        };
        let sbox = strip_box(surface, curve, a.0.lo, a.0.hi, SPLITS)
            .ok_or_else(|| no_box(Entity::from(id)))?;
        strips.push(Strip {
            pcurve: curve,
            edge: a.1,
            lo: a.0.lo,
            hi: a.0.hi,
            reach: reach(&sbox.union(ebox), flux),
            sign: a.0.sign,
        });
    }
    let joins = loop_joins(&uses, periods);
    let mut pieces = Vec::with_capacity(2 * uses.len());
    for (i, (a, &(e, d))) in uses.iter().zip(&joins).enumerate() {
        let b = uses.get((i + 1) % uses.len()).unwrap_or(a);
        pieces.push(a.0);
        if d.x != 0.0 {
            pieces.push(Piece {
                path: Path::Segment { a: e, d },
                lo: 0.0,
                hi: 1.0,
                sign: 1.0,
            });
        }
        // The corner's cap: from S at a's end along the join to S at b's start, to the
        // edges' ends and the vertex between them.
        caps = caps
            + cap_area(
                gap_at(face, &a.0, a.1, a.3, a.5)?
                    + gap_at(face, &b.0, b.1, b.2, b.4)?
                    + join_length(face, e, d)?,
            );
    }
    let (wind_u, wind_v) = loop_winding(&uses, &joins);
    if let Some(pv) = periods.1
        && wind_v.abs() > 0.5 * pv
    {
        return Err(MassError::Unsupported(MassUnsupported::VWrap { face: id }));
    }
    Ok(Walked {
        pieces,
        strips,
        caps,
        wind_u,
    })
}

/// A face's loops as pieces ([`walk_loop`]), its strips, and its caps' areas.
fn walk(face: Face<'_>, flux: Flux) -> Result<(Vec<Piece<'_>>, Vec<Strip<'_>>, Ivl), MassError> {
    let mut pieces = Vec::new();
    let mut strips = Vec::new();
    let mut caps = Ivl::from(0.0);
    let mut net_u = 0.0;
    for lp in face.loops() {
        let w = walk_loop(face, lp, flux, caps)?;
        pieces.extend(w.pieces);
        strips.extend(w.strips);
        caps = w.caps;
        net_u += w.wind_u;
    }
    check_net_winding(face, net_u)?;
    Ok((pieces, strips, caps))
}

/// `|S(pcurve(t)) - C(t)| + |C(t) - vertex|` at a use's end.
fn gap_at(
    face: Face<'_>,
    p: &Piece<'_>,
    target: Target<'_>,
    t: f64,
    vertex: Point3,
) -> Result<Ivl, MassError> {
    let q = p.coeffs(Ivl::from(t), 0);
    let Some(&[u, v]) = q.first() else {
        return Ok(Ivl::whole());
    };
    let near = Point2::new(u.mid(), v.mid());
    let s = eval(
        face,
        &Ser::<SMALL>::constant(u, 0),
        &Ser::constant(v, 0),
        near,
    )?;
    let c = target_at(target, Ivl::from(t), 0);
    let first = |x: &Vec<[Ivl; 3]>| x.first().copied().unwrap_or([Ivl::whole(); 3]);
    let c0 = first(&c);
    let d = [0, 1, 2].map(|k| {
        s.get(k).map_or(Ivl::whole(), |x| x.at(0, 0)) - c0.get(k).copied().unwrap_or(Ivl::whole())
    });
    let w = [vertex.x, vertex.y, vertex.z];
    let e = [0, 1, 2].map(|k| {
        c0.get(k).copied().unwrap_or(Ivl::whole()) - Ivl::from(w.get(k).copied().unwrap_or(0.0))
    });
    Ok(norm(d) + norm(e))
}

/// A target's Taylor coefficients (a point's: itself, then zeros).
fn target_at(t: Target<'_>, at: Ivl, n: usize) -> Vec<[Ivl; 3]> {
    match t {
        Target::Curve(c) => patch::coeffs3(c, at, n),
        Target::Point(p) => {
            let mut out = vec![[Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)]];
            out.resize(n + 1, [Ivl::from(0.0); 3]);
            out
        }
    }
}

/// Whether `target` is a NURBS curve with a knot strictly inside `(t0, t1)`.
fn knot_inside(target: Target<'_>, t0: f64, t1: f64) -> bool {
    let Target::Curve(Curve::Nurbs(n)) = target else {
        return false;
    };
    let ks = n.knots();
    ks.get(ks.partition_point(|&k| k <= t0))
        .is_some_and(|&k| k < t1)
}

/// An upper bound of `|x|` as an interval.
fn norm(x: [Ivl; 3]) -> Ivl {
    let s = x.iter().fold(Ivl::from(0.0), |a, &c| {
        let m = mag(c);
        a + m * m
    });
    Ivl::from(s.sqrt().hi)
}

/// A bound on the length of the image of the uv segment from `e` by `d`.
fn join_length(face: Face<'_>, e: Point2, d: Vec2) -> Result<Ivl, MassError> {
    image_length(face.surface(), e, d).map_err(|e| match e {
        PatchFail::Kind => MassError::Unsupported(MassUnsupported::NoSeries { face: face.id() }),
        PatchFail::Table => MassError::Defect(MassDefect::IntegrandNotFinite {
            at: Entity::from(face.id()),
        }),
    })
}

/// A bound on the length of the image by `s` of the uv segment from `e` by `d`: the
/// surface's speeds along `u` and `v` hulled over each patch the segment's box meets, read
/// on that patch's part of the box alone, so a long span beside a short one never enters
/// the short one's bound (the pin's #23718, `side_speed_bound` on the active spans).
fn image_length(s: &Surface, e: Point2, d: Vec2) -> Result<Ivl, PatchFail> {
    if d.x == 0.0 && d.y == 0.0 {
        return Ok(Ivl::from(0.0));
    }
    let u = Ivl::from(e.x).hull(Ivl::from(e.x) + Ivl::from(d.x));
    let v = Ivl::from(e.y).hull(Ivl::from(e.y) + Ivl::from(d.y));
    let Some(near) = patches(s, u, v) else {
        return Ok(Ivl::whole());
    };
    let (mut su, mut sv) = (Ivl::from(0.0), Ivl::from(0.0));
    let (us, vs) = (Ser::<SMALL>::var_t(u, 1), Ser::var_s(v, 1));
    for n in near {
        let Some((us, vs)) = n.clip(&us, &vs) else {
            continue;
        };
        let p = patch::eval(s, &us, &vs, n.near())?;
        su = su.hull(norm(p.map(|c| c.at(1, 0))));
        sv = sv.hull(norm(p.map(|c| c.at(0, 1))));
    }
    Ok(mag(su) * mag(Ivl::from(d.x)) + mag(sv) * mag(Ivl::from(d.y)))
}

/// What a span cell's `u(t)` follows: the trim, or the chord from `u0` at `t0` with slope
/// `k` (a cell between two constant ends, see [`Engine::span`]).
#[derive(Clone, Copy)]
enum Trace {
    Trim,
    Chord { u0: Ivl, k: Ivl, t0: f64 },
}

impl Trace {
    /// The `[u, v]` Taylor coefficients at `t` up to degree `n`; a chord's `v` is zero, as
    /// a cell between constant ends never reads it.
    fn coeffs<'a>(self, memo: &mut Memo<'a>, p: &Piece<'a>, t: Ivl, n: usize) -> Vec<[Ivl; 2]> {
        match self {
            Self::Trim => memo.coeffs(p, t, n),
            Self::Chord { u0, k, t0 } => {
                let zero = Ivl::from(0.0);
                let mut out = vec![[u0 + (t - Ivl::from(t0)) * k, zero]];
                if n >= 1 {
                    out.push([k, zero]);
                }
                out.resize(n + 1, [zero, zero]);
                out
            }
        }
    }
}

/// The range of a span's `v = a + s (b - a)` over `s` in `[s0, s1]`, `a` and `b` held in `va`
/// and `vb`: `v` is linear in `s` at each `t`, so it lies between its values at `s0` and
/// `s1`, and at `s = 0` (`1`) it is `a` (`b`) itself. Taken this way a span's end on a break
/// line (a constant end, which the columns put there) stays on it; the product form
/// `va + [s0, s1] (vb - va)` rounds a hair past it, so every cell at that end would be read as
/// over the line and enclosed by its range, never by its series, however far it is split.
fn span_range(va: Ivl, vb: Ivl, s0: f64, s1: f64) -> Ivl {
    let at = |s: f64| {
        if s == 0.0 {
            va
        } else if s == 1.0 {
            vb
        } else {
            va + Ivl::from(s) * (vb - va)
        }
    };
    at(s0).hull(at(s1))
}

/// `∫ dt^i` over `[dl, dh]`, and `∫ |dt|^i`, for `i <= n`.
fn moments(dl: Ivl, dh: Ivl, n: usize) -> (Vec<Ivl>, Vec<Ivl>) {
    let (al, ah) = (mag(dl), mag(dh));
    let (mut pl, mut ph, mut ql, mut qh) = (dl, dh, al, ah);
    let mut plain = Vec::with_capacity(n + 1);
    let mut abs = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let k = Ivl::from((i + 1) as f64);
        plain.push((ph - pl) / k);
        abs.push((qh + ql) / k);
        pl = pl * dl;
        ph = ph * dh;
        ql = ql * al;
        qh = qh * ah;
    }
    (plain, abs)
}

/// The work a cell evaluation at order `n` is charged: its series' coefficients.
fn work(n: usize) -> u64 {
    (len(n) + len(n + 1)) as u64
}

struct Engine<'a, 'm> {
    set: Set<'a>,
    meter: Meter<'m>,
    cells: Vec<Cell>,
    heap: BinaryHeap<Entry>,
    seq: u64,
    lo: f64,
    hi: f64,
    /// The cells whose enclosure is not finite, left out of `lo` and `hi`.
    open: usize,
    /// A bound of the rounding `lo` and `hi` have taken on, the largest magnitude tallied
    /// in or out times the epsilon, summed; a cell once huge and then refined away can
    /// leave the sums far from the cells', and they are summed afresh when it shows.
    drift: f64,
    /// The width of the cells that refine no further and may hold a corner at no float
    /// ([`Corners`]), summed in floats: about what refining cannot take away. It proves
    /// nothing of the enclosures to come, and only ends a search for a width.
    stuck: f64,
    /// The curves' recent coefficient sets.
    memo: Memo<'a>,
    /// Each face's knot spans' ranges of `(z0 - z) J` read so far ([`span_g`]), by face and
    /// span: a bracketed cell's parts read them at every split.
    spans: BTreeMap<(usize, usize, usize), Option<Ivl>>,
    /// The strips' runs evaluated.
    #[cfg(test)]
    runs_read: usize,
}

impl<'a> Engine<'a, '_> {
    fn charge(&mut self, face: usize, n: usize) -> Result<(), MassError> {
        let at = self.set.faces.get(face).map_or_else(
            || Entity::from(RegionId::OUTSIDE),
            |f| Entity::from(f.face.id()),
        );
        self.meter.charge(work(n)).map_err(|f| fail(at, f))
    }

    fn face(&self, i: usize) -> Option<&FaceData<'a>> {
        self.set.faces.get(i)
    }

    /// The trim's joins strictly inside a cell: where a coarse column (laid across some of
    /// a traced trim's knots at the start) has not yet been split down to its knots, and
    /// where a knot lies too near another column end to be one ([`merge_close`]).
    fn joins(&self, c: &Cell) -> &[(f64, usize)] {
        let (face, list, i) = match c.kind {
            Kind::Span { face, piece, .. } | Kind::Column { face, piece } => (face, false, piece),
            Kind::Strip { face, strip } => (face, true, strip),
        };
        let joins = self.face(face).and_then(|f| {
            if list {
                f.strip_joins.get(i)
            } else {
                f.piece_joins.get(i)
            }
        });
        joins.map_or(&[], |j| within(j, c.t0, c.t1))
    }

    /// The cells of a piece's column over `[t0, t1]`: the spans from the base to the
    /// piece, split at the lines across which the surface may not be smooth.
    fn column(
        &mut self,
        face: usize,
        piece: usize,
        t0: f64,
        t1: f64,
        depth: u32,
    ) -> Result<(), MassError> {
        for c in self.column_cells(face, piece, t0, t1, depth)? {
            self.insert(c);
        }
        Ok(())
    }

    /// The span cells of a piece's column over `[t0, t1]`, evaluated, in order ([`Engine::column`]).
    fn column_cells(
        &mut self,
        face: usize,
        piece: usize,
        t0: f64,
        t1: f64,
        depth: u32,
    ) -> Result<Vec<Cell>, MassError> {
        let Some(f) = self.face(face) else {
            return Ok(Vec::new());
        };
        let Some(p) = f.pieces.get(piece).copied() else {
            return Ok(Vec::new());
        };
        let s = f.face.surface();
        let base = f.base;
        let (_, v, flat) = self.memo.ranges(&p, t0, t1);
        if flat {
            return Ok(Vec::new());
        }
        let spans = column_spans(s, base, v, p.level(1));
        let mut out = Vec::with_capacity(spans.len());
        for (a, b) in spans {
            let mut cell = Cell {
                kind: Kind::Span {
                    face,
                    piece,
                    a,
                    b,
                    s0: 0.0,
                    s1: 1.0,
                    order: FIRST_ORDER,
                },
                t0,
                t1,
                depth,
                value: Ivl::whole(),
                rem: 0.0,
                split_t: true,
            };
            self.evaluate(&mut cell)?;
            out.push(cell);
        }
        Ok(out)
    }

    /// A piece's column over `[t0, t1]` on a net laid as one [`Kind::Column`] cell where its
    /// bound reads ([`Engine::column_bound`]), else as its span cells.
    fn coarse_column(
        &mut self,
        face: usize,
        piece: usize,
        t0: f64,
        t1: f64,
    ) -> Result<(), MassError> {
        let flat = match self.face(face).and_then(|f| f.pieces.get(piece).copied()) {
            Some(p) => self.memo.ranges(&p, t0, t1).2,
            None => return Ok(()),
        };
        if flat {
            return Ok(());
        }
        match self.column_bound(face, piece, t0, t1) {
            Some(value) => {
                self.charge(face, 1)?;
                self.insert(Cell {
                    kind: Kind::Column { face, piece },
                    t0,
                    t1,
                    depth: 0,
                    value,
                    rem: 0.0,
                    split_t: true,
                });
                Ok(())
            }
            None => self.column(face, piece, t0, t1, 0),
        }
    }

    /// An enclosure of a piece's whole column over `[t0, t1]` on a net, no series: the
    /// column's integral is `∫ u'(t) (v(t) - base) g dt` with `g = (z0 - z) J` at a mean
    /// value over `[base, v(t)]`, so it lies in `(t1 - t0) u' (v - base) g` with `u'` and `v`
    /// the trim's enclosures over the column and `g` the hull of the knot spans' ranges the
    /// column's box meets ([`net_range`], [`span_g`]), as [`Engine::slivers`] reads its parts.
    /// Every span the box meets is read, however many (row PF2039): a column of a dense net
    /// (a 128 x 128 span fill) is one cell, its spans' ranges each read once and kept, where
    /// laying its span cells at the start would pass [`CELL_BUDGET`] on a few such faces.
    /// `None` off a net, past the knots, or not finite.
    fn column_bound(&mut self, face: usize, piece: usize, t0: f64, t1: f64) -> Option<Ivl> {
        let f = self.set.faces.get(face)?;
        let net = f.face.surface().net()?;
        let p = f.pieces.get(piece).copied()?;
        let (base, w, flux) = (f.base, f.weight, self.set.flux);
        let c = self.memo.coeffs(&p, Ivl::new(t0, t1), 1);
        let [u, v] = *c.first()?;
        let du = c.get(1)?[0];
        let rise = v - Ivl::from(base);
        let spans = &mut self.spans;
        let g = net_range(net, u, v.hull(Ivl::from(base)), usize::MAX, |i, j| {
            *spans
                .entry((face, i, j))
                .or_insert_with(|| span_g(net, i, j, flux))
        })?;
        let value = (Ivl::from(t1) - Ivl::from(t0)) * du * rise * g * Ivl::from(p.sign * w);
        value.is_finite().then_some(value)
    }

    /// Evaluates and adds a cell.
    fn add(&mut self, kind: Kind, t0: f64, t1: f64, depth: u32) -> Result<(), MassError> {
        let mut cell = Cell {
            kind,
            t0,
            t1,
            depth,
            value: Ivl::whole(),
            rem: 0.0,
            split_t: true,
        };
        self.evaluate(&mut cell)?;
        let i = self.cells.len();
        self.cells.push(cell);
        self.tally(cell.value, true);
        self.push(i);
        Ok(())
    }

    /// Adds a cell's enclosure to the running sums (`add`), or takes it out.
    fn tally(&mut self, v: Ivl, add: bool) {
        if v.is_finite() {
            let k = if add { 1.0 } else { -1.0 };
            self.lo += k * v.lo;
            self.hi += k * v.hi;
            let big =
                v.lo.abs()
                    .max(v.hi.abs())
                    .max(self.lo.abs())
                    .max(self.hi.abs());
            self.drift += 2.0 * f64::EPSILON * big;
        } else if add {
            self.open += 1;
        } else {
            self.open = self.open.saturating_sub(1);
        }
    }

    fn push(&mut self, i: usize) {
        if let Some(c) = self.cells.get(i) {
            self.seq += 1;
            self.heap.push(Entry {
                width: c.value.hi - c.value.lo,
                seq: self.seq,
                cell: i,
            });
        }
    }

    /// Replaces cell `i` by `c`, keeping the running sums.
    fn replace(&mut self, i: usize, c: Cell) {
        if let Some(slot) = self.cells.get_mut(i) {
            let old = slot.value;
            *slot = c;
            self.tally(old, false);
            self.tally(c.value, true);
        }
        self.push(i);
    }

    fn evaluate(&mut self, cell: &mut Cell) -> Result<(), MassError> {
        match cell.kind {
            Kind::Span {
                face,
                piece,
                a,
                b,
                s0,
                s1,
                order,
            } => self.span(cell, face, piece, (a, b), (s0, s1), order),
            Kind::Strip { face, strip } => self.strip(cell, face, strip),
            Kind::Column { face, piece } => {
                cell.value = self
                    .column_bound(face, piece, cell.t0, cell.t1)
                    .unwrap_or(Ivl::whole());
                Ok(())
            }
        }
    }

    /// The span's `v(t, s) = a + s (b - a)` in series.
    fn span_v<const L: usize>(ends: (End, End), vt: &Ser<L>, s: &Ser<L>) -> Ser<L> {
        let at = |e: End| match e {
            End::Const(c) => Ser::lift(c),
            End::Curve => *vt,
        };
        let (a, b) = (at(ends.0), at(ends.1));
        a + *s * (b - a)
    }

    /// The integrand `-(Φ_k - c)(Φ_t x Φ_s)_k` of `Φ` (the field along axis `k` from `c`,
    /// read in the turned frame, [`Flux::turn`]); with `top`, its coefficients at its degree
    /// alone (the lower ones zero), the ones a remainder reads, bit for bit.
    fn integrand<const L: usize>(phi: &P3<L>, flux: Flux, top: bool) -> Ser<L> {
        let [x, y, z] = flux.turn([&phi[0], &phi[1], &phi[2]]);
        let (xt, xs, yt, ys) = (x.deriv_t(), x.deriv_s(), y.deriv_t(), y.deriv_s());
        let jac = xt * ys - yt * xs;
        let h = Ser::lift(flux.at) - *z;
        if top { h.product_top(&jac) } else { h * jac }
    }

    fn span(
        &mut self,
        cell: &mut Cell,
        face: usize,
        piece: usize,
        ends: (End, End),
        (s0, s1): (f64, f64),
        n: usize,
    ) -> Result<(), MassError> {
        // Across a join of smoothness `k < n` the trim's Taylor form fails, but each run
        // between such joins is smooth to its ends: the cell is the sum of one series per
        // run, each charged as a cell of its own. (A traced trim's thousands of `C^0` knots
        // would otherwise need a cell each before any series held, past the cell cap.)
        let cuts: Vec<f64> = self
            .joins(cell)
            .iter()
            .filter(|j| j.1 < n)
            .map(|j| j.0)
            .collect();
        let Some(f) = self.set.faces.get(face) else {
            return Ok(());
        };
        let Some(p) = f.pieces.get(piece).copied() else {
            return Ok(());
        };
        let (fc, w, flux) = (f.face, f.weight, self.set.flux);
        let (t0, t1) = (cell.t0, cell.t1);
        // A cell along a straight iso-`v` trim on a sphere, cylinder, cone or torus is the
        // integral of the integrand over a rectangle of `(u, v)`: closed form, no remainder.
        if cuts.is_empty()
            && let Some(value) = closed_cell(&p, fc.surface(), ends, ((t0, t1), (s0, s1)), flux)
        {
            self.charge(face, 1)?;
            cell.value = value * Ivl::from(p.sign * w);
            cell.rem = 0.0;
            cell.split_t = true;
            // Exact: splitting it would narrow nothing.
            cell.depth = MAX_DEPTH;
            return Ok(());
        }
        // Between two constant ends the integrand is `g(u(t), s) u'(t)`: its integral over
        // `t` is that of `g` over `u` from `u(t0)` to `u(t1)` whatever the trim does between,
        // so a cell across joins follows the chord instead, one smooth run.
        let (trace, mut cuts, mut u, mut v) =
            if let (End::Const(_), End::Const(_), false) = (ends.0, ends.1, cuts.is_empty()) {
                let at = |memo: &mut Memo<'a>, t: f64| {
                    memo.coeffs(&p, Ivl::from(t), 0)
                        .first()
                        .map_or(Ivl::whole(), |c| c[0])
                };
                let (u0, u1) = (at(&mut self.memo, t0), at(&mut self.memo, t1));
                let k = (u1 - u0) / (Ivl::from(t1) - Ivl::from(t0));
                let trace = Trace::Chord { u0, k, t0 };
                (trace, Vec::new(), u0.hull(u1), Ivl::whole())
            } else {
                let (u, v, _) = self.memo.ranges(&p, t0, t1);
                (Trace::Trim, cuts, u, v)
            };
        // A column end where the trim crosses a break line is a bisected `t`: the cell's
        // range there straddles the line by a rounding however far it is split, so every
        // cell at that end would be read over each patch it meets. The proved brackets about
        // its ends are taken apart ([`Engine::slivers`]); the rest is read on its own.
        let (mut t0, mut t1, mut sliver) = (t0, t1, Ivl::from(0.0));
        if matches!(trace, Trace::Trim)
            && let Some((ta, tb, e)) = self.slivers(face, piece, ends, (t0, t1), (s0, s1))
        {
            (t0, t1, sliver) = (ta, tb, e * Ivl::from(p.sign * w));
            (u, v, _) = self.memo.ranges(&p, t0, t1);
            cuts.retain(|&c| t0 < c && c < t1);
        }
        let surface = fc.surface();
        let at = |v: Ivl, e: End| match e {
            End::Const(c) => Ivl::from(c),
            End::Curve => v,
        };
        let reads = |u: Ivl, v: Ivl| {
            let (va, vb) = (at(v, ends.0), at(v, ends.1));
            let vr = span_range(va, vb, s0, s1);
            let on = (crosses(surface, Dir::U, u), crosses(surface, Dir::V, vr));
            (va, vb, vr, on)
        };
        let (mut va, mut vb, mut vr, (mut on_u, mut on_v)) = reads(u, v);
        // A trim cell that seems to cross a line is read again with its ranges cut by
        // monotonicity first, as the pin does before it ranges a cell.
        if (on_u || on_v) && matches!(trace, Trace::Trim) {
            let (ut, vt) = self.memo.tightened(&p, (t0, t1), u, v);
            u = ut;
            (va, vb, vr, (on_u, on_v)) = reads(u, vt);
        }
        if on_u || on_v {
            // Over a line where the surface may not be smooth: the integrand's range,
            // hulled over each patch the cell meets, times the cell's area.
            // Along `t` when `u` is on the line, or when `v` is and its range over the cell
            // comes more from the curve's `v` moving along `t` than from `s`: splitting `s`
            // alone never takes a cell clear of a line the trim itself crosses. A cell over a
            // `u` line goes along `s` instead where its range comes more from `s` than from
            // `t` (below): each patch read over its own part (`Patch::clip`) is bounded, but
            // over the whole span of `s` it can be wide (a rational surface's weight over it),
            // and splitting `t` never narrows that.
            let dv = vb - va;
            let from_t = s0.abs().max(s1.abs()) * (dv.hi - dv.lo);
            let from_s = (s1 - s0) * dv.mag();
            cell.rem = 0.0;
            cell.split_t = on_u || (on_v && from_t >= from_s) || !cuts.is_empty();
            self.charge(face, 1)?;
            let memo = &mut self.memo;
            let Some(near) = patches(surface, u, vr) else {
                // Too many patches to read one by one. Where most of them are `v`'s lines
                // and the cell's `v` span comes more from `s` than from `t`, only splitting
                // `s` takes it under the cap: a trim running along a `u` line straddles it
                // by a rounding however far `t` is split, so splitting `t` alone never ends
                // (PF2314: a G2 fill's 128-span net, its trim along a knot line).
                if from_s > from_t && u.is_finite() && vr.is_finite() {
                    let lines = |dir, x: Ivl| rough(surface, dir, x.lo, x.hi).len();
                    if lines(Dir::V, vr) > lines(Dir::U, u) {
                        cell.split_t = false;
                    }
                }
                cell.value = Ivl::whole();
                return Ok(());
            };
            let c = trace.coeffs(memo, &p, Ivl::new(t0, t1), 1);
            let cu: Vec<Ivl> = c.iter().map(|x| x[0]).collect();
            let cv: Vec<Ivl> = c.iter().map(|x| x[1]).collect();
            let (ut, vt) = (Ser::<SMALL>::in_t(&cu, 1), Ser::in_t(&cv, 1));
            let vv = Self::span_v(ends, &vt, &Ser::var_s(Ivl::new(s0, s1), 1));
            // `s` held at its middle, and `t`, read only where they decide the split
            let rational = surface.net().is_some_and(|n| n.weights().is_some());
            let by_s = rational && on_u && cuts.is_empty() && s0 < s1;
            let vm = Self::span_v(ends, &vt, &Ser::var_s(Ivl::from(s0 + (s1 - s0) / 2.0), 1));
            let mut range: Option<Ivl> = None;
            // the widest patch, its range's width, and that with `s` held
            let mut widest: Option<(&Patch, f64, f64)> = None;
            for q in &near {
                let Some((uq, vq)) = q.clip(&ut, &vv) else {
                    continue;
                };
                let phi = eval(fc, &uq, &vq, q.near())?;
                let r = Self::integrand(&phi, flux, false).at(0, 0);
                range = Some(range.map_or(r, |x| x.hull(r)));
                let w = r.hi - r.lo;
                if by_s
                    && widest.is_none_or(|(_, x, _)| w > x)
                    && let Some((uq, vq)) = q.clip(&ut, &vm)
                {
                    let phi = eval(fc, &uq, &vq, q.near())?;
                    let h = Self::integrand(&phi, flux, false).at(0, 0);
                    widest = Some((q, w, h.hi - h.lo));
                }
            }
            // Along `s` where one patch of a rational net makes most of the width and most of
            // its own comes from `s`; where the patches' ranges differ (a jump across the
            // line) only `t` narrows the hull, and a polynomial patch's range over `s` is no
            // wider than its net. "Comes from `s`" is against `t` held in its turn: from a pole
            // the integrand grows as `s`, so holding `s` halves the range of a cell there at
            // every split, however much of it is the trim's own slope over a wide `t`, which
            // no split of `s` narrows (PF8486).
            // perf: one more reading of a patch, only where `s` held halves its range.
            if let (Some(r), Some((q, w, h))) = (range, widest)
                && 2.0 * w > r.hi - r.lo
                && 2.0 * h < w
            {
                let c = trace.coeffs(memo, &p, Ivl::from(t0 + (t1 - t0) / 2.0), 1);
                let cu: Vec<Ivl> = c.iter().map(|x| x[0]).collect();
                let cv: Vec<Ivl> = c.iter().map(|x| x[1]).collect();
                let (ut, vt) = (Ser::<SMALL>::in_t(&cu, 1), Ser::in_t(&cv, 1));
                let vv = Self::span_v(ends, &vt, &Ser::var_s(Ivl::new(s0, s1), 1));
                let (uq, vq) = q.nearest(&ut, &vv);
                let phi = eval(fc, &uq, &vq, q.near())?;
                let k = Self::integrand(&phi, flux, false).at(0, 0);
                cell.split_t = k.hi - k.lo < h;
            }
            let area = (Ivl::from(t1) - Ivl::from(t0)) * (Ivl::from(s1) - Ivl::from(s0));
            let value = range.unwrap_or(Ivl::whole()) * area * Ivl::from(p.sign * w) + sliver;
            cell.value = if value.is_finite() {
                value
            } else {
                // A rational surface's weight over a box this wide can hold zero, and
                // splitting `t` alone never narrows `s`: alternate, as the smooth cells do.
                cell.split_t = cell.depth.is_multiple_of(2);
                Ivl::whole()
            };
            return Ok(());
        }
        let near = Point2::new(u.mid(), vr.mid());
        let sm = s0 + (s1 - s0) / 2.0;
        let (mut taylor, mut rem) = (Ivl::from(0.0), Ivl::from(0.0));
        let (mut wt, mut ws) = (0.0, 0.0);
        let mut from = t0;
        for to in cuts.iter().copied().chain([t1]) {
            // Where a join may lie inside the run, at no float, the integrand's range.
            let ranged =
                matches!(trace, Trace::Trim) && self.piece_loose(piece, face, (from, to), n);
            let n = if ranged { 0 } else { n };
            self.charge(face, n)?;
            let part = Self::series_part(
                &mut self.memo,
                (&p, trace),
                fc,
                ends,
                (from, to),
                (s0, s1, sm),
                n,
                (near, flux),
            )?;
            taylor = taylor + part.0;
            rem = rem + part.1;
            wt += part.2;
            ws += part.3;
            from = to;
        }
        let value = (taylor + rem) * Ivl::from(p.sign * w) + sliver;
        cell.value = if value.is_finite() {
            value
        } else {
            Ivl::whole()
        };
        cell.rem = rem.hi - rem.lo;
        // An unbounded remainder weighs nothing (its `0 x inf` is NaN): halve `t` and `s`
        // in turn, since a box's ranges can widen an enclosure past any bound along either
        // (a rational surface's weight over a wide box can hold zero).
        cell.split_t = if wt.is_finite() && ws.is_finite() {
            wt >= ws
        } else {
            cell.depth.is_multiple_of(2)
        };
        Ok(())
    }

    /// The parts of a span cell over `[t0, t1]` inside the proved brackets about its ends
    /// (crossings of a break line), with an enclosure of the cell's integral over them, and
    /// the rest `[ta, tb]`. Over a part the integrand `(z0 - z) J u' (b - a)` (`J` the
    /// surface's `x_u y_v - x_v y_u`) has `u'` and `b - a` from the trim's enclosure over the
    /// part and `(z0 - z) J` in the range of every knot span the part's box meets, read from
    /// the spans' control nets ([`net_range`]): no series, whatever side of the line each
    /// point of the part lies on. The bracket's sides are what lets the rest clear the line;
    /// the enclosure holds whether or not it does. `None` where no end is bracketed, the
    /// rest is empty, or a part's range cannot be read from the net.
    fn slivers(
        &mut self,
        face: usize,
        piece: usize,
        ends: (End, End),
        (t0, t1): (f64, f64),
        (s0, s1): (f64, f64),
    ) -> Option<(f64, f64, Ivl)> {
        let f = self.set.faces.get(face)?;
        let list = f.piece_brackets.get(piece)?;
        let find = |t: f64| {
            list.binary_search_by(|b| b.at.total_cmp(&t))
                .ok()
                .and_then(|i| list.get(i))
                .copied()
        };
        let (b0, b1) = (find(t0), find(t1));
        if b0.is_none() && b1.is_none() {
            return None;
        }
        let net = f.face.surface().net()?;
        let p = f.pieces.get(piece).copied()?;
        let flux = self.set.flux;
        let (mut ta, mut tb) = (t0, t1);
        let mut parts = Vec::with_capacity(2);
        if let Some(b) = b0 {
            let e = b.hi.min(t1);
            if t0 < e {
                parts.push((t0, e));
                ta = e;
            }
        }
        if let Some(b) = b1 {
            let e = b.lo.max(t0);
            if e < t1 {
                parts.push((e, t1));
                tb = e;
            }
        }
        if ta >= tb || ta.is_nan() || tb.is_nan() || parts.is_empty() {
            return None;
        }
        let mut total = Ivl::from(0.0);
        for (a, b) in parts {
            let c = self.memo.coeffs(&p, Ivl::new(a, b), 1);
            let [uq, vq] = *c.first()?;
            let du = c.get(1)?[0];
            let at = |e: End| match e {
                End::Const(x) => Ivl::from(x),
                End::Curve => vq,
            };
            let (va, vb) = (at(ends.0), at(ends.1));
            let spans = &mut self.spans;
            let g = net_range(net, uq, span_range(va, vb, s0, s1), MAX_PATCHES, |i, j| {
                *spans
                    .entry((face, i, j))
                    .or_insert_with(|| span_g(net, i, j, flux))
            })?;
            let area = (Ivl::from(b) - Ivl::from(a)) * (Ivl::from(s1) - Ivl::from(s0));
            total = total + area * du * (vb - va) * g;
        }
        total.is_finite().then_some((ta, tb, total))
    }

    /// One smooth run `[t0, t1]` of a span cell: the Taylor part at its middle, degree
    /// `n - 1`, its remainder, and the remainder's weights along `t` and `s`; in series of
    /// the least capacity that holds the remainder's degree `n`.
    #[allow(clippy::too_many_arguments)]
    fn series_part(
        memo: &mut Memo<'a>,
        piece: (&Piece<'a>, Trace),
        fc: Face<'a>,
        ends: (End, End),
        t: (f64, f64),
        s: (f64, f64, f64),
        n: usize,
        at: (Point2, Flux),
    ) -> Result<(Ivl, Ivl, f64, f64), MassError> {
        if n < SMALL_TOP {
            Self::series_part_in::<SMALL>(memo, piece, fc, ends, t, s, n, at)
        } else {
            Self::series_part_in::<LEN>(memo, piece, fc, ends, t, s, n, at)
        }
    }

    /// [`Engine::series_part`] in series of capacity `L`, which holds degree `n + 1`.
    #[allow(clippy::too_many_arguments)]
    fn series_part_in<const L: usize>(
        memo: &mut Memo<'a>,
        (p, trace): (&Piece<'a>, Trace),
        fc: Face<'a>,
        ends: (End, End),
        (t0, t1): (f64, f64),
        (s0, s1, sm): (f64, f64, f64),
        n: usize,
        (near, flux): (Point2, Flux),
    ) -> Result<(Ivl, Ivl, f64, f64), MassError> {
        let tm = middle(t0, t1);
        // The Taylor part at the middle, degree n - 1.
        // Over the box only the remainder's degree `n` is read (`top`).
        let mut series = |t: Ivl, s: Ivl, n: usize, top: bool| -> Result<Ser<L>, MassError> {
            let c = trace.coeffs(memo, p, t, n);
            let cu: Vec<Ivl> = c.iter().map(|x| x[0]).collect();
            let cv: Vec<Ivl> = c.iter().map(|x| x[1]).collect();
            let (ut, vt) = (Ser::<L>::in_t(&cu, n), Ser::in_t(&cv, n));
            let sv = Ser::var_s(s, n);
            let phi = eval(fc, &ut, &Self::span_v(ends, &vt, &sv), near)?;
            Ok(Self::integrand(&phi, flux, top))
        };
        // perf: at degree 0 the remainder is all, and nothing is read at the middle.
        let mid = if n == 0 {
            Ser::lift(0.0)
        } else {
            series(Ivl::from(tm), Ivl::from(sm), n, false)?
        };
        let over = series(Ivl::new(t0, t1), Ivl::new(s0, s1), n + 1, true)?;
        let (it, at) = moments(
            Ivl::from(t0) - Ivl::from(tm),
            Ivl::from(t1) - Ivl::from(tm),
            n,
        );
        let (is, as_) = moments(
            Ivl::from(s0) - Ivl::from(sm),
            Ivl::from(s1) - Ivl::from(sm),
            n,
        );
        let get = |v: &Vec<Ivl>, k: usize| v.get(k).copied().unwrap_or(Ivl::whole());
        let mut taylor = Ivl::from(0.0);
        for d in 0..n {
            for j in 0..=d {
                let i = d - j;
                let c = mid.at(i, j);
                if c.lo == 0.0 && c.hi == 0.0 {
                    continue;
                }
                taylor = taylor + c * get(&it, i) * get(&is, j);
            }
        }
        let mut rem = Ivl::from(0.0);
        let (mut wt, mut ws) = (0.0, 0.0);
        for j in 0..=n {
            let i = n - j;
            let c = over.at(i, j);
            if c.lo == 0.0 && c.hi == 0.0 {
                continue;
            }
            let m = c.mid();
            let r = up((c.hi - m).max(m - c.lo));
            let spread = Ivl::from(r) * get(&at, i) * get(&as_, j);
            let term = Ivl::from(m) * get(&it, i) * get(&is, j) + Ivl::new(-spread.hi, spread.hi);
            let e = spread.hi;
            wt += i as f64 * e;
            ws += j as f64 * e;
            rem = rem + term;
        }
        Ok((taylor, rem, wt, ws))
    }

    /// A strip cell: its flux is at most `max |z - z0|` times its area, at most
    /// `int |D| (|C'| + |D'|) dt` with `D = S(pcurve) - C`; where `D` is smooth over the
    /// cell, also the ruled strip's flux integrated ([`Engine::ruled_part`]).
    fn strip(&mut self, cell: &mut Cell, face: usize, strip: usize) -> Result<(), MassError> {
        let ends = self.charge_runs(cell, (face, strip))?;
        self.strip_runs(cell, (face, strip), &ends)
    }

    /// The runs of a strip's cell ([`Engine::runs`]), each charged: a series, or a range
    /// where a join may lie inside at no float. (A span's such run reads nothing at its
    /// middle. A strip's does: `D` is continuous across the join, so its bound is taken
    /// from `|D|` there.)
    fn charge_runs(&mut self, c: &Cell, at: (usize, usize)) -> Result<Vec<f64>, MassError> {
        let ends = self.runs(c, at);
        let mut run = *c;
        for &to in &ends {
            run.t1 = to;
            let ranged = ends.len() > 1 && self.loose(&run, at);
            self.charge(at.0, if ranged { 0 } else { STRIP_ORDER })?;
            run.t0 = to;
        }
        Ok(ends)
    }

    /// Where the runs of a strip's cell end, the last at its own end. Between two joins the
    /// strip is smooth: a split cell across joins is the sum of its runs, each bounded as a
    /// cell of its own, as in [`Engine::span`]. A start cell is one run, whose coarse bound
    /// most strips never need to better, but for the few joins that stand about one knot of
    /// a moved pcurve: every column of such a pcurve has them.
    fn runs(&self, c: &Cell, at: (usize, usize)) -> Vec<f64> {
        let joins = self.joins(c);
        let split = c.depth > 0 || (joins.len() <= 4 && self.loose(c, at));
        let joins = if split { joins } else { &[] };
        joins.iter().map(|j| j.0).chain([c.t1]).collect()
    }

    /// Whether a strip's pcurve may have a join inside a cell, at no float ([`Corners`]).
    fn loose(&self, c: &Cell, (face, strip): (usize, usize)) -> bool {
        let x = self.face(face).and_then(|f| f.strip_corners.get(strip));
        x.is_some_and(|x| x.within(c.t0, c.t1, STRIP_ORDER))
    }

    /// Whether a piece may have a join rougher than `C^n` inside `(t0, t1)`, at no float.
    fn piece_loose(&self, piece: usize, face: usize, (t0, t1): (f64, f64), n: usize) -> bool {
        let x = self.face(face).and_then(|f| f.piece_corners.get(piece));
        x.is_some_and(|x| x.within(t0, t1, n))
    }

    /// The value of a strip's cell whose runs end at `ends` ([`Engine::runs`]), not charged.
    fn strip_runs(
        &mut self,
        cell: &mut Cell,
        at: (usize, usize),
        ends: &[f64],
    ) -> Result<(), MassError> {
        let (whole, mut sum) = (*cell, None);
        for &to in ends {
            cell.t1 = to;
            let coarse = !self.joins(cell).is_empty() || self.loose(cell, at);
            #[cfg(test)]
            {
                self.runs_read += 1;
            }
            Self::strip_value(&self.set, &mut self.memo, cell, at, coarse)?;
            sum = Some(sum.map_or(cell.value, |x: Ivl| x + cell.value));
            cell.t0 = to;
        }
        (cell.t0, cell.t1) = (whole.t0, whole.t1);
        cell.value = sum.unwrap_or(Ivl::whole());
        Ok(())
    }

    /// [`Engine::strip`] without the charge; `coarse` when the pcurve or the edge has a join
    /// inside the cell, where `D` is only continuous and its bound is the Lipschitz one.
    fn strip_value(
        set: &Set<'a>,
        memo: &mut Memo<'a>,
        cell: &mut Cell,
        (face, strip): (usize, usize),
        coarse: bool,
    ) -> Result<(), MassError> {
        let Some(f) = set.faces.get(face) else {
            return Ok(());
        };
        let Some(st) = f.strips.get(strip) else {
            return Ok(());
        };
        let (fc, w) = (f.face, f.weight);
        let (pc, target, reach, sense) = (st.pcurve, st.edge, st.reach, st.sign);
        let (t0, t1) = (cell.t0, cell.t1);
        // An edge whose series over the cell does not enclose (a traced edge's knots inside,
        // each of full multiplicity) is only continuous there: the cell takes the Lipschitz
        // bound, as across a join of the pcurve. The series is the one the Taylor bound
        // reads, kept in the memo.
        let coarse = coarse
            || (knot_inside(target, t0, t1)
                && !memo
                    .target(target, Ivl::new(t0, t1), STRIP_ORDER)
                    .iter()
                    .flatten()
                    .all(|x| x.is_finite()));
        let tm = middle(t0, t1);
        let n = STRIP_ORDER;
        cell.rem = 0.0;
        cell.split_t = true;
        let boxed = Ivl::new(t0, t1);
        let path = Piece {
            path: Path::Curve(pc),
            lo: t0,
            hi: t1,
            sign: 1.0,
        };
        let c = memo.coeffs(&path, boxed, 1);
        let [u, v] = c.first().copied().unwrap_or([Ivl::whole(); 2]);
        let s = fc.surface();
        // D(t) = S(pcurve(t)) - C(t) in series.
        let diff =
            |memo: &mut Memo<'a>, t: Ivl, n: usize, near: Point2| -> Result<P3<SMALL>, MassError> {
                let c = memo.coeffs(&path, t, n);
                let cu: Vec<Ivl> = c.iter().map(|x| x[0]).collect();
                let cv: Vec<Ivl> = c.iter().map(|x| x[1]).collect();
                let phi = eval(fc, &Ser::<SMALL>::in_t(&cu, n), &Ser::in_t(&cv, n), near)?;
                let e = memo.target(target, t, n);
                let mut out = phi;
                for (k, o) in out.iter_mut().enumerate() {
                    let ck: Vec<Ivl> = e
                        .iter()
                        .map(|x| x.get(k).copied().unwrap_or(Ivl::whole()))
                        .collect();
                    *o = *o - Ser::in_t(&ck, n);
                }
                Ok(out)
            };
        let coeff = |d: &P3<SMALL>, k: usize| norm(d.map(|x| x.at(k, 0)));
        let (dl, dh) = (Ivl::from(t0) - Ivl::from(tm), Ivl::from(t1) - Ivl::from(tm));
        let (_, abs) = moments(dl, dh, n);
        let get = |k: usize| abs.get(k).copied().unwrap_or(Ivl::whole());
        let h = Ivl::from(mag(dl).hi.max(mag(dh).hi));
        // The Taylor bound on one patch: `int |D|` over the cell, and `max |D'|`.
        let taylor = |memo: &mut Memo<'a>, near: Point2| -> Result<(Ivl, Ivl), MassError> {
            let mid = diff(memo, Ivl::from(tm), n, near)?;
            let over = diff(memo, boxed, n, near)?;
            let (mut g, mut sl, mut hp) = (Ivl::from(0.0), Ivl::from(0.0), Ivl::from(1.0));
            for k in 0..n {
                let m = coeff(&mid, k);
                g = g + m * get(k);
                if k >= 1 {
                    sl = sl + m * Ivl::from(k as f64) * hp;
                    hp = hp * h;
                }
            }
            let last = coeff(&over, n);
            Ok((g + last * get(n), sl + last * Ivl::from(n as f64) * hp))
        };
        // the lines the pcurve's range crosses only by its rounding are not crossed: a cell
        // that ends on a line (a join there) has its range's rounding straddle it, and a span
        // a rounding wide (a traced net's last step) read over the cell is not bounded
        let (iu, iv) = (unrounded(u), unrounded(v));
        let (cu, cv) = (crosses(s, Dir::U, iu), crosses(s, Dir::V, iv));
        let rough = cu || cv || coarse;
        let (gap, slope) = if rough {
            let near = if cu || cv {
                patches(s, iu, iv).map(|ps| ps.iter().map(Patch::near).collect())
            } else {
                Some(vec![Point2::new(u.mid(), v.mid())])
            };
            let Some(near) = near else {
                cell.value = Ivl::whole();
                return Ok(());
            };
            let (mut d0, mut d1) = (Ivl::from(0.0), Ivl::from(0.0));
            for q in near {
                let d = diff(memo, boxed, 1, q)?;
                d0 = d0.hull(coeff(&d, 0));
                d1 = d1.hull(coeff(&d, 1));
            }
            if torn(s, Dir::U, u) || torn(s, Dir::V, v) {
                (d0 * get(0), d1)
            } else {
                // D is continuous on the cell, so |D(t)| <= |D(tm)| + |D'| |t - tm|.
                let at = memo.coeffs(&path, Ivl::from(tm), 0);
                let [um, vm] = at.first().copied().unwrap_or([Ivl::whole(); 2]);
                let near = Point2::new(um.mid(), vm.mid());
                let dm = coeff(&diff(memo, Ivl::from(tm), 0, near)?, 0);
                (dm * get(0) + d1 * get(1), d1)
            }
        } else {
            taylor(memo, Point2::new(u.mid(), v.mid()))?
        };
        let cp = match target {
            Target::Curve(_) => {
                let j = memo.target(target, boxed, 1);
                norm(j.get(1).copied().unwrap_or([Ivl::whole(); 3]))
            }
            Target::Point(_) => Ivl::from(0.0),
        };
        let width = Ivl::from(reach) * gap * (cp + slope) * Ivl::from(w.abs());
        let b = width.hi;
        let bound = if b.is_finite() {
            Ivl::new(-b, b)
        } else {
            Ivl::whole()
        };
        // Where `D` is smooth over a split cell the ruled strip's flux is integrated, its
        // enclosure narrowing as the cell is split, where the bound above holds the strip's
        // area times the reach however far it is split (row PF2032). A start cell keeps the
        // bound alone: most strips are a rounding wide and never split, and the series
        // would only add work there (perf: a split strip cell costs a degree-5 series). The
        // integrand is the pieces' `-(Φ_k - c)(Φ_t x Φ_s)_k`, minus the flux along
        // `Φ_t x Φ_s`; that normal is the strip's outward one where the loop runs the
        // pcurve forward (the strip's side at `s = 1` then runs against the face's), so the
        // flux is `-sense * w` times the integral.
        let ruled = if rough || cell.depth == 0 {
            Ivl::whole()
        } else {
            let near = Point2::new(u.mid(), v.mid());
            let at = (near, set.flux);
            let part = if n < SMALL_TOP {
                Self::ruled_part::<SMALL>(memo, fc, (&path, target), (t0, t1), n, at)?
            } else {
                Self::ruled_part::<LEN>(memo, fc, (&path, target), (t0, t1), n, at)?
            };
            part * Ivl::from(-sense * w)
        };
        cell.value = if ruled.is_finite() {
            intersect(bound, ruled)
        } else {
            bound
        };
        Ok(())
    }

    /// The flux of the ruled strip `Φ(t, s) = C(t) + s D(t)`, `D = S(pcurve(t)) - C(t)`, over
    /// the cell `[t0, t1]` and `s in [0, 1]`, its use's sense and its face's weight not
    /// applied: the integrand's ([`Engine::integrand`]) Taylor part at the cell's middle and
    /// `s = 1/2`, degree `n - 1`, integrated exactly, and its Lagrange remainder from the
    /// degree-`n` coefficients over the cell, as [`Engine::series_part`] takes a span cell;
    /// in series of capacity `L`, which holds degree `n + 1`.
    fn ruled_part<const L: usize>(
        memo: &mut Memo<'a>,
        fc: Face<'a>,
        (path, target): (&Piece<'a>, Target<'a>),
        (t0, t1): (f64, f64),
        n: usize,
        (near, flux): (Point2, Flux),
    ) -> Result<Ivl, MassError> {
        let tm = middle(t0, t1);
        let mut series = |t: Ivl, s: Ivl, n: usize, top: bool| -> Result<Ser<L>, MassError> {
            let c = memo.coeffs(path, t, n);
            let cu: Vec<Ivl> = c.iter().map(|x| x[0]).collect();
            let cv: Vec<Ivl> = c.iter().map(|x| x[1]).collect();
            let mut phi = eval(fc, &Ser::<L>::in_t(&cu, n), &Ser::in_t(&cv, n), near)?;
            let e = memo.target(target, t, n);
            let sv = Ser::var_s(s, n);
            for (k, o) in phi.iter_mut().enumerate() {
                let ck: Vec<Ivl> = e
                    .iter()
                    .map(|x| x.get(k).copied().unwrap_or(Ivl::whole()))
                    .collect();
                let edge = Ser::in_t(&ck, n);
                *o = edge + sv * (*o - edge);
            }
            Ok(Self::integrand(&phi, flux, top))
        };
        let mid = series(Ivl::from(tm), Ivl::from(0.5), n, false)?;
        let over = series(Ivl::new(t0, t1), Ivl::new(0.0, 1.0), n + 1, true)?;
        let (it, at) = moments(
            Ivl::from(t0) - Ivl::from(tm),
            Ivl::from(t1) - Ivl::from(tm),
            n,
        );
        let (is, as_) = moments(Ivl::from(-0.5), Ivl::from(0.5), n);
        let get = |v: &Vec<Ivl>, k: usize| v.get(k).copied().unwrap_or(Ivl::whole());
        let mut sum = Ivl::from(0.0);
        for d in 0..n {
            for j in 0..=d {
                let c = mid.at(d - j, j);
                if c.lo == 0.0 && c.hi == 0.0 {
                    continue;
                }
                sum = sum + c * get(&it, d - j) * get(&is, j);
            }
        }
        for j in 0..=n {
            let i = n - j;
            let c = over.at(i, j);
            if c.lo == 0.0 && c.hi == 0.0 {
                continue;
            }
            let m = c.mid();
            let r = up((c.hi - m).max(m - c.lo));
            let spread = (Ivl::from(r) * get(&at, i) * get(&as_, j)).hi;
            sum = sum + Ivl::from(m) * get(&it, i) * get(&is, j) + Ivl::new(-spread, spread);
        }
        Ok(sum)
    }

    /// A strip's cell over `[t0, t1]` at the start, charged and evaluated as [`Engine::add`]
    /// would but not added.
    fn strip_cell(
        &mut self,
        face: usize,
        strip: usize,
        t0: f64,
        t1: f64,
    ) -> Result<Cell, MassError> {
        let mut cell = Cell {
            kind: Kind::Strip { face, strip },
            t0,
            t1,
            depth: 0,
            value: Ivl::whole(),
            rem: 0.0,
            split_t: true,
        };
        self.strip(&mut cell, face, strip)?;
        Ok(cell)
    }

    /// Refines cell `i`: raise its order, or split it; `false` when it can do neither.
    fn refine(&mut self, i: usize) -> Result<bool, MassError> {
        let Some(c) = self.cells.get(i).copied() else {
            return Ok(false);
        };
        if let Kind::Column { face, piece } = c.kind {
            if c.depth >= MAX_DEPTH {
                return Ok(false);
            }
            // A flat column (no span cells) is spent: zero, never refined again.
            let mut cells = self.column_cells(face, piece, c.t0, c.t1, 0)?.into_iter();
            match cells.next() {
                Some(first) => self.replace(i, first),
                None => self.replace(
                    i,
                    Cell {
                        value: Ivl::from(0.0),
                        depth: MAX_DEPTH,
                        ..c
                    },
                ),
            }
            for x in cells {
                self.insert(x);
            }
            return Ok(true);
        }
        // A cell across joins splits along `t` at its middle join: its runs are each
        // smooth, and a split elsewhere would leave them as they are.
        let joins = self.joins(&c);
        let at_join = joins.get(joins.len() / 2).map(|j| j.0);
        if let Kind::Span { order, .. } = c.kind
            && order < ORDER
            && c.rem > 0.5 * (c.value.hi - c.value.lo)
        {
            let mut d = c;
            if let Kind::Span { order: o, .. } = &mut d.kind {
                *o = ORDER;
            }
            self.evaluate(&mut d)?;
            self.replace(i, d);
            return Ok(true);
        }
        if c.depth >= MAX_DEPTH {
            return Ok(false);
        }
        let along_s = matches!(c.kind, Kind::Span { .. }) && !c.split_t;
        if along_s {
            let Kind::Span {
                face,
                piece,
                a,
                b,
                s0,
                s1,
                order,
            } = c.kind
            else {
                return Ok(false);
            };
            let sm = s0 + (s1 - s0) / 2.0;
            if !(s0 < sm && sm < s1) {
                return Ok(false);
            }
            let half = |lo, hi| Cell {
                kind: Kind::Span {
                    face,
                    piece,
                    a,
                    b,
                    s0: lo,
                    s1: hi,
                    order,
                },
                depth: c.depth + 1,
                ..c
            };
            let (mut x, mut y) = (half(s0, sm), half(sm, s1));
            self.evaluate(&mut x)?;
            self.evaluate(&mut y)?;
            self.replace(i, x);
            self.insert(y);
            return Ok(true);
        }
        let tm = at_join.unwrap_or(c.t0 + (c.t1 - c.t0) / 2.0);
        if !(c.t0 < tm && tm < c.t1) {
            return Ok(false);
        }
        let (mut x, mut y) = (
            Cell {
                t1: tm,
                depth: c.depth + 1,
                ..c
            },
            Cell {
                t0: tm,
                depth: c.depth + 1,
                ..c
            },
        );
        self.evaluate(&mut x)?;
        self.evaluate(&mut y)?;
        self.replace(i, x);
        self.insert(y);
        Ok(true)
    }

    fn insert(&mut self, c: Cell) {
        let i = self.cells.len();
        self.cells.push(c);
        self.tally(c.value, true);
        self.push(i);
    }

    /// `lo` and `hi` summed afresh from the cells.
    fn resum(&mut self) {
        let (mut lo, mut hi) = (0.0, 0.0);
        for c in &self.cells {
            if c.value.is_finite() {
                lo += c.value.lo;
                hi += c.value.hi;
            }
        }
        (self.lo, self.hi, self.drift) = (lo, hi, 0.0);
    }

    /// The rigorous sum: every cell and the caps, rounded outward.
    fn total(&self) -> Ivl {
        self.cells.iter().fold(self.set.caps, |a, c| a + c.value)
    }

    /// The rigorous sum without the caps' bound: what refining narrows.
    fn inner(&self) -> Ivl {
        self.cells.iter().fold(self.set.whole, |a, c| a + c.value)
    }

    /// Refines until `done` holds of the enclosure, the cell cap, or the floor.
    fn run(&mut self, done: impl Fn(Ivl) -> bool) -> Result<(Ivl, Settle), MassError> {
        self.run_unless(done, |_, _, _| false)
    }

    /// [`Engine::run`], ended as at the floor once `spent(inner, corners, stuck)` says, of the
    /// enclosure without the caps' bound, of that bound and of [`Engine::stuck`], that no
    /// refinement can bring about `done`.
    fn run_unless(
        &mut self,
        done: impl Fn(Ivl) -> bool,
        spent: impl Fn(Ivl, f64, f64) -> bool,
    ) -> Result<(Ivl, Settle), MassError> {
        let mut best = self.total();
        let (mut next_check, mut next_resum) = (0, 0);
        let mut next_spent = 0;
        loop {
            if self.drift > 1e-9 * (1.0 + self.lo.abs().max(self.hi.abs()))
                && self.cells.len() >= next_resum
            {
                self.resum();
                next_resum = self.cells.len() + self.cells.len() / 8 + 1;
            }
            let quick = Ivl::new(self.lo + self.set.caps.lo, self.hi + self.set.caps.hi);
            if self.open == 0 && done(quick) && self.cells.len() >= next_check {
                best = intersect(best, self.total());
                if done(best) {
                    return Ok((best, Settle::Reached));
                }
                next_check = self.cells.len() + self.cells.len() / 8 + 1;
            }
            let quick = Ivl::new(self.lo + self.set.whole.lo, self.hi + self.set.whole.hi);
            if self.open == 0
                && spent(quick, self.set.corners, self.stuck)
                && self.cells.len() >= next_spent
            {
                if spent(self.inner(), self.set.corners, self.stuck) {
                    return Ok((intersect(best, self.total()), Settle::Floor));
                }
                next_spent = self.cells.len() + self.cells.len() / 8 + 1;
            }
            if self.cells.len() >= CELL_BUDGET {
                return Ok((intersect(best, self.total()), Settle::CellCap));
            }
            let Some(e) = self.heap.pop() else {
                best = intersect(best, self.total());
                let settle = if done(best) {
                    Settle::Reached
                } else {
                    Settle::Floor
                };
                return Ok((best, settle));
            };
            // A stale entry: the cell changed since it was pushed.
            let current = self
                .cells
                .get(e.cell)
                .is_some_and(|c| (c.value.hi - c.value.lo).total_cmp(&e.width) == Ordering::Equal);
            if !current {
                continue;
            }
            if !self.refine(e.cell)? && self.holds_corner(e.cell) {
                self.stuck += e.width;
            }
        }
    }

    /// Whether cell `i` may hold a corner of a moved pcurve, at no float ([`Corners`]).
    fn holds_corner(&self, i: usize) -> bool {
        self.cells.get(i).is_some_and(|c| match c.kind {
            Kind::Strip { face, strip } => self.loose(c, (face, strip)),
            Kind::Span { face, piece, .. } | Kind::Column { face, piece } => {
                self.piece_loose(piece, face, (c.t0, c.t1), ORDER)
            }
        })
    }
}

/// A span cell's integral in closed form (the `closed` module) when its trim is a straight
/// path at constant `v` (a line or segment along `u`) on a surface that has one: the
/// rectangle `u(t0)..u(t1)` by `v(s0)..v(s1)` of the span `a + s (b - a)`.
fn closed_cell(
    p: &Piece<'_>,
    surface: &Surface,
    (a, b): (End, End),
    ((t0, t1), (s0, s1)): ((f64, f64), (f64, f64)),
    flux: Flux,
) -> Option<Ivl> {
    let vc = p.level(1)?;
    let end = |e: End| match e {
        End::Const(c) => Ivl::from(c),
        End::Curve => Ivl::from(vc),
    };
    let (va, vb) = (end(a), end(b));
    let v_at = |s: f64| va + Ivl::from(s) * (vb - va);
    let v = (v_at(s0), v_at(s1));
    let value = match p.path {
        // The angle itself is affine in `t` on an angle line along `u`.
        Path::Curve(Curve2::AngleLine(l)) if l.axis() == AngleAxis::U => {
            let at = |t: f64| Ivl::from(l.start()) + Ivl::from(t) * Ivl::from(l.sense().sign());
            closed::rect_angles(surface, flux, (at(t0), at(t1)), v)?
        }
        Path::Segment { a, d } => {
            let u_at = |t: f64| Ivl::from(a.x) + Ivl::from(t) * Ivl::from(d.x);
            closed::rect(surface, flux, (u_at(t0), u_at(t1)), v)?
        }
        Path::Curve(Curve2::Line(l)) => {
            let u_at = |t: f64| Ivl::from(l.origin().x) + Ivl::from(t) * Ivl::from(l.direction().x);
            closed::rect(surface, flux, (u_at(t0), u_at(t1)), v)?
        }
        Path::Curve(_) => return None,
    };
    value.is_finite().then_some(value)
}

/// The intersection of two enclosures of the same value (the second when they miss, which
/// only rounding past both could cause).
fn intersect(a: Ivl, b: Ivl) -> Ivl {
    a.meet(b).unwrap_or(b)
}

/// Sets up the enclosure of the weighted faces.
/// Refuses a procedural face [`net_pad`] refuses, under [`Nets::Refused`].
fn refuse_procedural(faces: &[(Face<'_>, f64)], nets: Nets) -> Result<(), MassError> {
    if nets == Nets::Refused {
        net_pad(faces)?;
    }
    Ok(())
}

/// How far the volume of the weighted faces read with their procedural faces' nets may be
/// from the volume with the definitions (io4, ruled 12-05): for each procedural face that
/// is not exactly its net, its weight times a bound on the area of its region on the net
/// times [`Procedural::bound`](scx_surface::Procedural::bound). Every point of such a net is
/// within the bound of the definition over the whole domain, so the region between the
/// face's part of the net and its part of the definition holds at most that volume. The
/// area bound is the area of the face's uv box ([`region_box`]) times the largest `|S_u|`
/// and `|S_v|` over it, enclosed copy for copy on the net. It was the whole domain's
/// (PF3163): a coil's lens of 1.5e-6 cut off one turn's tube carried the pad of the whole
/// two-turn tube, 6.6e-3, and its sign never showed. Zero for a set with no procedural face.
///
/// # Errors
///
/// [`MassUnsupported::ProceduralGap`] for a procedural face whose net's bound is not
/// certified ([`NetProof::Unproven`](scx_surface::NetProof::Unproven)) or not finite, or
/// whose partials cannot be enclosed.
fn net_pad(faces: &[(Face<'_>, f64)]) -> Result<f64, MassError> {
    let mut pad = 0.0_f64;
    for &(f, w) in faces {
        let Surface::Procedural(p) = f.surface() else {
            continue;
        };
        if p.exact_net().is_some() {
            continue;
        }
        let refused = || MassError::Unsupported(MassUnsupported::ProceduralGap { face: f.id() });
        let NetProof::Certified { bound } = p.proof() else {
            return Err(refused());
        };
        let net = p.net();
        let box_ = region_box(f.surface(), net, f.uv_box());
        let jet = net
            .partials_over_copies::<1>(box_, About::Middle)
            .map_err(|_| refused())?;
        let size = |v: Option<[Ivl; 3]>| -> Option<f64> {
            let v = v?;
            let m = v.iter().fold(0.0, |acc, c| {
                let a = c.lo.abs().max(c.hi.abs());
                round_up(acc + round_up(a * a))
            });
            Some(round_up(m.sqrt()))
        };
        let (su, sv) = (size(jet.get(1, 0)), size(jet.get(0, 1)));
        let (Some(su), Some(sv)) = (su, sv) else {
            return Err(refused());
        };
        let span = round_up(round_up(box_[0].hi - box_[0].lo) * round_up(box_[1].hi - box_[1].lo));
        let area = round_up(round_up(span * su) * sv);
        pad = round_up(pad + round_up(round_up(w.abs() * area) * bound));
        if !pad.is_finite() {
            return Err(refused());
        }
    }
    Ok(pad)
}

/// The uv box [`net_pad`] reads a procedural face's net over: the face's uv box (an
/// enclosure of its region), taken direction by direction.
/// - Along a direction where the face's surface is closed with the net one period of it
///   ([`patch::copies`], as the integrand reads the net): the box as it lies, copies over or
///   across the cut, which [`NurbsSurface::partials_over_copies`] reads on the domain, when the
///   net itself has that period and the box is under a period wide; else the whole domain
///   (one period). The integrand reads such a direction copy for copy whether or not the net
///   was proved to close there ([`NurbsSurface::with_period`]), so the period is decided by
///   the surface, not the net (coil-sign-2).
/// - Along any other direction: the box kept to the net's domain, where it leaves it by at
///   most a rounding; the whole domain where it leaves it by more.
///
/// The whole domain where the face has no box. Never wider than the whole domain.
fn region_box(surface: &Surface, net: &NurbsSurface<3>, uv: Option<Extent2d>) -> [Ivl; 2] {
    let d = net.domain();
    let whole = [
        Ivl::new(d.x_min(), d.x_max()),
        Ivl::new(d.y_min(), d.y_max()),
    ];
    let Some(uv) = uv else {
        return whole;
    };
    let mut out = whole;
    for (k, (axis, (lo, hi))) in [
        (ParamAxis::U, (uv.x_min(), uv.x_max())),
        (ParamAxis::V, (uv.y_min(), uv.y_max())),
    ]
    .into_iter()
    .enumerate()
    {
        let Some(own) = out.get_mut(k) else {
            continue;
        };
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return whole;
        }
        if let ParamDomain::Periodic { period, .. } = patch::copies(surface, axis) {
            if net.period(axis).is_some() && hi - lo < period {
                *own = Ivl::new(lo, hi);
            }
            continue;
        }
        let near = scx_num::consts::EPS_REL * (lo.abs().max(hi.abs()) + (own.hi - own.lo));
        if lo < own.lo - near || own.hi + near < hi {
            return whole;
        }
        let (lo, hi) = (lo.max(own.lo), hi.min(own.hi));
        if lo > hi {
            return whole;
        }
        *own = Ivl::new(lo, hi);
    }
    out
}

/// `v` widened by `pad` both ways.
fn padded(v: Ivl, pad: f64) -> Ivl {
    if pad == 0.0 {
        v
    } else {
        Ivl::new(round_down(v.lo - pad), round_up(v.hi + pad))
    }
}

/// The sampled extents of `pieces`.
fn extents(pieces: &[Piece<'_>]) -> Vec<Extent> {
    let of = |p: &Piece<'_>| {
        Extent::of(
            (0..=SAMPLES)
                .map(|k| p.point(p.lo + (p.hi - p.lo) * f64::from(k) / f64::from(SAMPLES))),
        )
    };
    pieces.iter().map(of).collect()
}

/// A bound on the area of a surface spanning a closed curve of length `perimeter`: the cone
/// over one of its points, every point within `perimeter / 2` of it, has area at most
/// `(perimeter / 2)^2`.
fn cap_area(perimeter: Ivl) -> Ivl {
    let half = perimeter * Ivl::from(0.5);
    half * half
}

/// The caps' bound from their weighted areas ([`cap_area`], each corner's own: their sum, not
/// the square of the summed perimeters, row PF2032) and the largest reach.
fn caps_bound(areas: Ivl, reach_all: f64) -> Ivl {
    let caps = Ivl::from(reach_all) * areas;
    let b = caps.hi;
    if b.is_finite() {
        Ivl::new(-b, b)
    } else {
        Ivl::whole()
    }
}

/// The set of weighted faces, walked: nothing is charged. With `rechart`, the faces
/// [`rechart`] takes are taken whole.
fn prepare<'a>(faces: &[(Face<'a>, f64)], nets: Nets, rechart: bool) -> Result<Set<'a>, MassError> {
    balanced(faces)?;
    refuse_procedural(faces, nets)?;
    let flux = Flux::of(set_box(faces)?);
    let mut data = Vec::new();
    let mut areas = Ivl::from(0.0);
    let mut reach_all = 0.0_f64;
    let mut whole = Ivl::from(0.0);
    let mut recharted = false;
    for &(f, w) in faces {
        let (pieces, strips, caps) = walk(f, flux)?;
        areas = areas + caps * Ivl::from(w.abs());
        for s in &strips {
            reach_all = reach_all.max(s.reach);
        }
        // A face the closed form takes whole: its value, and no cells. Its walk still
        // runs (its refusals stand) and its corners stay in the caps.
        let (pieces, strips) = match rechart.then(|| rechart::value(f, flux)).flatten() {
            Some(v) => {
                whole = whole + v * Ivl::from(w);
                recharted = true;
                (Vec::new(), Vec::new())
            }
            None => (pieces, strips),
        };
        let base = base_v(f.surface(), &extents(&pieces));
        data.push(FaceData {
            face: f,
            weight: w,
            base,
            pieces,
            strips,
            piece_joins: Vec::new(),
            strip_joins: Vec::new(),
            piece_corners: Vec::new(),
            strip_corners: Vec::new(),
            piece_brackets: Vec::new(),
        });
    }
    let corners = caps_bound(areas, reach_all);
    Ok(Set {
        faces: data,
        flux,
        caps: corners + whole,
        whole,
        corners: corners.hi,
        recharted,
    })
}

fn engine<'a, 'm>(
    faces: &[(Face<'a>, f64)],
    meter: Meter<'m>,
    nets: Nets,
    rechart: bool,
    start: Start,
) -> Result<Engine<'a, 'm>, MassError> {
    build(prepare(faces, nets, rechart)?, meter, start)
}

/// How a net face's columns are laid at the start.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Start {
    /// Each column as its span cells, in series: an enclosure asked narrow refines them all.
    Spans,
    /// Each column as one cell bounded from its knot spans' control nets ([`Kind::Column`]),
    /// laid as its span cells only when it is the widest: a sign is decided where the
    /// faces' coarse bounds already exclude zero without a series per span (SD143).
    Columns,
}

/// What an enclosure is refined for.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Goal {
    /// A width: refining is worth its cost to the end, unless corners at no float seem to
    /// leave it wider than asked and most of what is left is theirs.
    Width,
    /// A sign, and what is asked only of a decided one: over once [`signless`].
    Sign,
}

/// Whether no refinement can decide the sign: `inner`, the enclosure without the corners'
/// caps, lies within their bound `corners` and the nets' `pad`. The true value `inner` holds
/// is then within them too, and every enclosure to come holds that value widened by both, so
/// it holds zero.
fn signless(inner: Ivl, corners: f64, pad: f64) -> bool {
    let fixed = at_least(corners + pad);
    -fixed <= inner.lo && inner.hi <= fixed
}

/// `x`, a rounded sum, moved below its true value; an unbounded one as it is.
fn at_least(x: f64) -> f64 {
    if x.is_finite() { round_down(x) } else { x }
}

/// Refines the weighted faces' enclosure until `done`, the faces [`rechart`] takes taken
/// whole. When that stops short of `done` (a thin body, whose closed forms' pads are wider
/// than it), the cells alone run too and the two enclosures, both true, are intersected:
/// the result is never less certain than the cells' alone.
fn settle(
    faces: &[(Face<'_>, f64)],
    budget: &mut Budget,
    stop: &Stop,
    (nets, start): (Nets, Start),
    goal: Goal,
    done: impl Fn(Ivl) -> bool,
) -> Result<(Ivl, Settle, usize), MassError> {
    let pad = if nets == Nets::Refused {
        net_pad(faces)?
    } else {
        0.0
    };
    let done = |x: Ivl| done(padded(x, pad));
    let spent = |inner: Ivl, corners: f64, stuck: f64| match goal {
        Goal::Sign => signless(inner, corners, pad),
        // By these sums the rest refined to the end would about halve the width at most: a
        // reason to stop, not a bound of what could come. perf: such a body went
        // on to the cell cap, some seconds.
        Goal::Width => {
            stuck > 0.0 && inner.hi - inner.lo <= 2.0 * stuck && !done(Ivl::new(0.0, stuck))
        }
    };
    let (v, settle, cells) = settle_nets(faces, budget, stop, (nets, start), done, spent)?;
    Ok((padded(v, pad), settle, cells))
}

/// [`settle`] before the nets' pad.
fn settle_nets(
    faces: &[(Face<'_>, f64)],
    budget: &mut Budget,
    stop: &Stop,
    (nets, start): (Nets, Start),
    done: impl Fn(Ivl) -> bool,
    spent: impl Fn(Ivl, f64, f64) -> bool,
) -> Result<(Ivl, Settle, usize), MassError> {
    let (v, settle, cells, recharted) = {
        let mut e = engine(faces, Meter::new(budget, stop), nets, true, start)?;
        let (v, settle) = e.run_unless(&done, &spent)?;
        (v, settle, e.cells.len(), e.set.recharted)
    };
    if done(v) || !recharted {
        return Ok((v, settle, cells));
    }
    let mut e = engine(faces, Meter::new(budget, stop), nets, false, start)?;
    let (w, settle) = e.run_unless(&done, &spent)?;
    let both = Ivl::new(v.lo.max(w.lo), v.hi.min(w.hi));
    let settle = if done(both) { Settle::Reached } else { settle };
    Ok((both, settle, cells + e.cells.len()))
}

/// The engine over a prepared set, its start's cells laid (as `start` says) and charged.
fn build<'a, 'm>(
    set: Set<'a>,
    meter: Meter<'m>,
    start: Start,
) -> Result<Engine<'a, 'm>, MassError> {
    let mut e = unlaid(set, meter);
    lay(&mut e, start)?;
    Ok(e)
}

/// The engine over a prepared set, with no cells yet.
fn unlaid<'a, 'm>(set: Set<'a>, meter: Meter<'m>) -> Engine<'a, 'm> {
    Engine {
        set,
        meter,
        cells: Vec::new(),
        heap: BinaryHeap::new(),
        seq: 0,
        lo: 0.0,
        hi: 0.0,
        open: 0,
        drift: 0.0,
        stuck: 0.0,
        memo: Memo::new(),
        spans: BTreeMap::new(),
        #[cfg(test)]
        runs_read: 0,
    }
}

/// Lays the start's cells ([`build`]).
fn lay(e: &mut Engine<'_, '_>, start: Start) -> Result<(), MassError> {
    // Every piece's and strip's column ends and joins, and how many of the joins the
    // start's columns end at: all, unless the set's columns would pass `SETUP_COLUMNS`
    // (a traced trim has a knot per step), then every `every`-th.
    let mut ends: Vec<Prepared> = Vec::new();
    let mut count = 0_usize;
    for f in &e.set.faces {
        let x = prepared(f, &mut e.meter)?;
        for (x, j, _) in x.pieces.iter().chain(&x.strips) {
            count += (x.len() + j.len()).saturating_sub(1);
        }
        ends.push(x);
    }
    let every = count.div_ceil(SETUP_COLUMNS).max(1);
    for (fi, x) in ends.into_iter().enumerate() {
        let (piece_ends, strip_ends, pairs) = (x.pieces, x.strips, x.pairs);
        let (columns, strips) = {
            let Some(f) = e.set.faces.get_mut(fi) else {
                continue;
            };
            let mut columns = Vec::new();
            for (pi, (x, j, _)) in piece_ends.iter().enumerate() {
                for (a, b) in columns_of(x, j, every) {
                    columns.push((pi, a, b));
                }
            }
            let mut strips = Vec::new();
            for (si, (x, j, _)) in strip_ends.iter().enumerate() {
                for (a, b) in columns_of(x, j, every) {
                    strips.push((si, a, b));
                }
            }
            f.piece_brackets = piece_ends.iter().map(|(_, _, b)| b.clone()).collect();
            // Also where every join is asked for: `merge_close` may have dropped one.
            f.piece_joins = piece_ends.into_iter().map(|(_, j, _)| j).collect();
            f.strip_joins = strip_ends
                .into_iter()
                .zip(x.edges)
                .map(|((_, j, _), edge)| strip_joins(j, edge))
                .collect();
            (f.piece_corners, f.strip_corners) = (x.piece_corners, x.strip_corners);
            (columns, strips)
        };
        // Each use's strip has its piece's pcurve and columns: its cell over a column is
        // charged and evaluated beside the piece's spans over it (sharing their curve
        // coefficients), and added after every column, in the order the strips came. A strip
        // cell at the start is its value alone (its remainder is zero and it splits along `t`).
        let mut first = vec![usize::MAX; pairs.len()];
        for (j, &(si, _, _)) in strips.iter().enumerate().rev() {
            if let Some(x) = first.get_mut(si) {
                *x = j;
            }
        }
        let mut early: Vec<Option<Ivl>> = vec![None; strips.len()];
        for (pi, a, b) in columns {
            match start {
                Start::Spans => e.column(fi, pi, a, b, 0)?,
                Start::Columns => e.coarse_column(fi, pi, a, b)?,
            }
            if let Some(&Some(si)) = pairs.get(pi)
                && let Some(j) = first.get_mut(si)
                && let Some(&(sj, sa, sb)) = strips.get(*j)
                && (sj, sa, sb) == (si, a, b)
                && let Some(slot) = early.get_mut(*j)
            {
                *slot = Some(e.strip_cell(fi, si, a, b)?.value);
                *j += 1;
            }
        }
        for ((si, a, b), done) in strips.into_iter().zip(early) {
            let cell = Cell {
                kind: Kind::Strip {
                    face: fi,
                    strip: si,
                },
                t0: a,
                t1: b,
                depth: 0,
                value: done.unwrap_or(Ivl::whole()),
                rem: 0.0,
                split_t: true,
            };
            if done.is_some() {
                e.insert(cell);
            } else {
                e.add(cell.kind, a, b, 0)?;
            }
        }
    }
    Ok(())
}

/// A face's loops in the change set: those of one body's face left unmatched by the other's,
/// counted at `weight` (the after body's weight, or the before body's negated), and the
/// group whose faces share a base (the two versions of one face share one, so their matched
/// loops' spans would have been equal and cancel).
struct Part<'a> {
    face: Face<'a>,
    weight: f64,
    loops: Vec<Loop<'a>>,
    group: usize,
    /// Whether the face is the after body's.
    after: bool,
}

/// The faces of `shell` keyed by id, with their weights.
fn weights_by_id(
    body: &Brep,
    shell: ShellId,
) -> Result<BTreeMap<FaceId, (Face<'_>, f64)>, MassError> {
    Ok(shell_weights(body, shell)?
        .into_iter()
        .map(|x| (x.0.id(), x))
        .collect())
}

/// The change from `before`'s faces of `shell` to `after`'s (`net_volume_since`): a face
/// held by both with the same weight and surface keeps out the loops the two share bit for
/// bit, a loop counted once in each; every other face is in whole. `None` when nothing
/// differs.
fn change_parts<'a>(
    before: &'a Brep,
    after: &'a Brep,
    shell: ShellId,
) -> Result<Vec<Part<'a>>, MassError> {
    let wb = weights_by_id(before, shell)?;
    let wa = weights_by_id(after, shell)?;
    let ids: std::collections::BTreeSet<FaceId> = wb.keys().chain(wa.keys()).copied().collect();
    let mut parts = Vec::new();
    let mut group = 0;
    for id in ids {
        let (a, b) = (wa.get(&id).copied(), wb.get(&id).copied());
        if let (Some((fa, w)), Some((fb, v))) = (a, b)
            && w == v
            && let Some(sa) = sign_memo::surface_bits(fa)
            && sign_memo::surface_bits(fb).is_some_and(|sb| sb == sa)
        {
            // Each after loop takes the first unmatched before loop with its bits.
            let mut by_bits: BTreeMap<Vec<u8>, VecDeque<usize>> = BTreeMap::new();
            let before_loops: Vec<Loop<'a>> = fb.loops().collect();
            for (i, lp) in before_loops.iter().enumerate() {
                if let Some(k) = sign_memo::loop_bits(*lp) {
                    by_bits.entry(k).or_default().push_back(i);
                }
            }
            let mut matched = vec![false; before_loops.len()];
            let mut ua = Vec::new();
            for lp in fa.loops() {
                let hit = sign_memo::loop_bits(lp)
                    .and_then(|k| by_bits.get_mut(&k).and_then(VecDeque::pop_front));
                match hit.and_then(|i| matched.get_mut(i)) {
                    Some(m) => *m = true,
                    None => ua.push(lp),
                }
            }
            let ub: Vec<Loop<'a>> = before_loops
                .into_iter()
                .zip(&matched)
                .filter_map(|(lp, &m)| (!m).then_some(lp))
                .collect();
            if !ua.is_empty() || !ub.is_empty() {
                // The after face's matched loops: winding read here, as its walk would.
                let mut net_u = 0.0;
                for lp in fa.loops() {
                    net_u += checked_winding(fa, lp)?;
                }
                check_net_winding(fa, net_u)?;
            }
            if !ua.is_empty() {
                parts.push(Part {
                    face: fa,
                    weight: w,
                    loops: ua,
                    group,
                    after: true,
                });
            }
            if !ub.is_empty() {
                parts.push(Part {
                    face: fb,
                    weight: -v,
                    loops: ub,
                    group,
                    after: false,
                });
            }
            group += 1;
            continue;
        }
        if let Some((fa, w)) = a {
            parts.push(Part {
                face: fa,
                weight: w,
                loops: fa.loops().collect(),
                group,
                after: true,
            });
            group += 1;
        }
        if let Some((fb, v)) = b {
            parts.push(Part {
                face: fb,
                weight: -v,
                loops: fb.loops().collect(),
                group,
                after: false,
            });
            group += 1;
        }
    }
    Ok(parts)
}

/// Refuses a change whose edges' uses do not balance. An edge with the same shape in both
/// bodies is one key; an edge whose shape changed, or which only one body has, is a key per
/// body. With both bodies' shells balanced and the matched loops equal bit for bit, the
/// after shell balances exactly when this does.
fn change_balanced(parts: &[Part<'_>], before: &Brep, after: &Brep) -> Result<(), MassError> {
    let mut same: BTreeMap<EdgeId, bool> = BTreeMap::new();
    let mut sum: BTreeMap<(EdgeId, u8), i64> = BTreeMap::new();
    for p in parts {
        let tag = if p.after { 1 } else { 2 };
        for lp in &p.loops {
            for u in lp.uses() {
                let e = u.edge();
                if matches!(e.shape(), EdgeShape::Collapsed) {
                    continue;
                }
                let id = e.id();
                let shared =
                    *same
                        .entry(id)
                        .or_insert_with(|| match (before.edge(id), after.edge(id)) {
                            (Some(x), Some(y)) => sign_memo::shape_bits(x.shape())
                                .is_some_and(|b| sign_memo::shape_bits(y.shape()) == Some(b)),
                            _ => false,
                        });
                let s: i64 = match u.sense() {
                    Sense::Forward => 1,
                    Sense::Reversed => -1,
                };
                *sum.entry((id, if shared { 0 } else { tag })).or_insert(0) += s * p.weight as i64;
            }
        }
    }
    match sum.into_iter().find(|&(_, s)| s != 0) {
        Some(((edge, _), _)) => Err(MassError::Refused(MassRefusal::OpenBoundary { edge })),
        None => Ok(()),
    }
}

/// The change set walked (`change_parts`), or `None` when nothing differs: nothing is
/// charged.
fn change_set<'a>(
    before: &'a Brep,
    after: &'a Brep,
    shell: ShellId,
    nets: Nets,
) -> Result<Option<Set<'a>>, MassError> {
    let parts = change_parts(before, after, shell)?;
    if parts.is_empty() {
        return Ok(None);
    }
    change_balanced(&parts, before, after)?;
    let faces: Vec<(Face<'a>, f64)> = parts.iter().map(|p| (p.face, p.weight)).collect();
    refuse_procedural(&faces, nets)?;
    let mut b: Option<Extent3d> = None;
    for p in &parts {
        for lp in &p.loops {
            for u in lp.uses() {
                let e = u.edge();
                let eb = e
                    .bounding_box()
                    .ok_or_else(|| no_box(Entity::from(e.id())))?;
                b = Some(b.map_or(eb, |x| x.union(eb)));
            }
        }
    }
    let flux = Flux::of(b);
    let mut areas = Ivl::from(0.0);
    let mut reach_all = 0.0_f64;
    let mut walked = Vec::with_capacity(parts.len());
    for p in &parts {
        let (mut pieces, mut strips, mut caps) = (Vec::new(), Vec::new(), Ivl::from(0.0));
        for &lp in &p.loops {
            let w = walk_loop(p.face, lp, flux, caps)?;
            pieces.extend(w.pieces);
            strips.extend(w.strips);
            caps = w.caps;
        }
        areas = areas + caps * Ivl::from(p.weight.abs());
        for s in &strips {
            reach_all = reach_all.max(s.reach);
        }
        walked.push((pieces, strips));
    }
    // A face's two versions share one base, over both's pieces (their surface is one).
    let mut groups: BTreeMap<usize, (&Surface, Vec<Extent>)> = BTreeMap::new();
    for (p, (pieces, _)) in parts.iter().zip(&walked) {
        let g = groups
            .entry(p.group)
            .or_insert_with(|| (p.face.surface(), Vec::new()));
        g.1.extend(extents(pieces));
    }
    let bases: BTreeMap<usize, f64> = groups
        .into_iter()
        .map(|(g, (s, extents))| (g, base_v(s, &extents)))
        .collect();
    let mut data = Vec::with_capacity(parts.len());
    for (p, (pieces, strips)) in parts.iter().zip(walked) {
        let base = bases.get(&p.group).copied().unwrap_or(0.0);
        data.push(FaceData {
            face: p.face,
            weight: p.weight,
            base,
            pieces,
            strips,
            piece_joins: Vec::new(),
            strip_joins: Vec::new(),
            piece_corners: Vec::new(),
            strip_corners: Vec::new(),
            piece_brackets: Vec::new(),
        });
    }
    let caps = caps_bound(areas, reach_all);
    Ok(Some(Set {
        faces: data,
        flux,
        caps,
        whole: Ivl::from(0.0),
        corners: caps.hi,
        recharted: false,
    }))
}

/// What a face's columns are laid from: each piece's and strip's ends and joins, the pieces'
/// strips ([`strip_of_piece`]) and the strips' edges' corners ([`edge_corners`]).
struct Prepared {
    pieces: Vec<ColumnEnds>,
    strips: Vec<ColumnEnds>,
    pairs: Vec<Option<usize>>,
    edges: Vec<Joins>,
    piece_corners: Vec<Arc<Corners>>,
    strip_corners: Vec<Arc<Corners>>,
}

/// The work of finding a trim's column ends, charged before it: its samples, and the `knots`
/// its joins are read from.
fn setup_work(knots: usize) -> u64 {
    1 + knots as u64 / 16
}

/// [`Prepared`] of a face, each part charged before it is read. A strip's edge has its corners
/// where its trim crosses the surface's lines (a wall over a spline): both the strip and its
/// piece end their columns at the corner, so a paired strip has its piece's ends.
/// perf: they were found again for it.
fn prepared(f: &FaceData<'_>, meter: &mut Meter<'_>) -> Result<Prepared, MassError> {
    let s = f.face.surface();
    let id = Entity::from(f.face.id());
    let mut charge = |work| meter.charge(work).map_err(|x| fail(id, x));
    let mut looked = 0_usize;
    let pairs = strip_of_piece(&f.pieces, &f.strips, || {
        looked += 1;
        if looked.is_multiple_of(PAIRS_A_UNIT) {
            charge(1)?;
        }
        Ok(())
    })?;
    let mut edges = Vec::with_capacity(f.strips.len());
    for st in &f.strips {
        if let Target::Curve(c) = st.edge {
            charge(edge_knots(c, st.lo, st.hi) as u64 / 16)?;
        }
        edges.push(edge_corners(st));
    }
    let mut find = |p: &Piece<'_>, edge: Option<&Joins>, prove: bool| {
        let (knots, corners) = match p.path {
            Path::Curve(c) => (knots_of(c, p.lo, p.hi), Some(c)),
            Path::Segment { .. } => (0, None),
        };
        charge(setup_work(knots))?;
        let corners = corners.map_or_else(Corners::default, |c| Corners::of(c, p.lo, p.hi, ORDER));
        Ok::<_, MassError>((piece_ends(s, p, edge, prove), Arc::new(corners)))
    };
    let (mut pieces, mut piece_corners) = (Vec::new(), Vec::new());
    let mut own: Vec<Option<(ColumnEnds, Arc<Corners>)>> = vec![None; f.strips.len()];
    for (p, si) in f.pieces.iter().zip(&pairs) {
        let edge = si.and_then(|i| edges.get(i));
        let (x, corners) = find(p, edge, true)?;
        if let Some(slot) = si.and_then(|i| own.get_mut(i)) {
            *slot = Some(((x.0.clone(), x.1.clone(), Vec::new()), Arc::clone(&corners)));
        }
        pieces.push(x);
        piece_corners.push(corners);
    }
    let (mut strips, mut strip_corners) = (Vec::new(), Vec::new());
    for ((st, edge), own) in f.strips.iter().zip(&edges).zip(own) {
        let (x, corners) = if let Some(x) = own {
            x
        } else {
            let p = Piece {
                path: Path::Curve(st.pcurve),
                lo: st.lo,
                hi: st.hi,
                sign: 1.0,
            };
            find(&p, Some(edge), false)?
        };
        strips.push(x);
        strip_corners.push(corners);
    }
    Ok(Prepared {
        pieces,
        strips,
        pairs,
        edges,
        piece_corners,
        strip_corners,
    })
}

/// How many pieces and strips are looked at for one unit of work.
const PAIRS_A_UNIT: usize = 64;

/// For each piece, the strip of the same use: the first not yet taken with its pcurve and
/// range (a piece's columns depend on no more, so the two have the same columns). Each piece
/// and strip is looked at once, `look` called before it.
fn strip_of_piece(
    pieces: &[Piece<'_>],
    strips: &[Strip<'_>],
    mut look: impl FnMut() -> Result<(), MassError>,
) -> Result<Vec<Option<usize>>, MassError> {
    // The curve itself, not its shape. `-0.0 + 0.0` is `0.0`: the two are one end.
    let key = |c: &Curve2, lo: f64, hi: f64| {
        let at = std::ptr::from_ref(c).addr();
        (at, (lo + 0.0).to_bits(), (hi + 0.0).to_bits())
    };
    let mut free: BTreeMap<_, VecDeque<usize>> = BTreeMap::new();
    for (i, st) in strips.iter().enumerate() {
        look()?;
        let k = key(st.pcurve, st.lo, st.hi);
        free.entry(k).or_default().push_back(i);
    }
    let mut out = Vec::with_capacity(pieces.len());
    for p in pieces {
        look()?;
        out.push(match p.path {
            Path::Curve(c) => free
                .get_mut(&key(c, p.lo, p.hi))
                .and_then(VecDeque::pop_front),
            Path::Segment { .. } => None,
        });
    }
    Ok(out)
}

/// The samples lying exactly on one of `lines` that a neighbour leaves (a sign change
/// through a sample, which [`crossings`] sees on neither side of it).
fn on_lines(samples: &[(f64, f64)], lines: &[f64]) -> Vec<f64> {
    let mut out = Vec::new();
    for (i, &(t, c)) in samples.iter().enumerate() {
        let off = |j: Option<usize>| j.and_then(|j| samples.get(j)).is_some_and(|&(_, d)| d != c);
        if lines.contains(&c) && (off(i.checked_sub(1)) || off(Some(i + 1))) {
            out.push(t);
        }
    }
    out
}

/// A piece's column ends, and apart its own joins (its trim's knots, see [`sure_joins`])
/// and the proved brackets about its crossings of the break lines (sorted by `at`).
type ColumnEnds = (Vec<f64>, Joins, Vec<Bracket>);

/// A strip's joins: its pcurve's (`joins`), and its edge's ([`edge_corners`]).
/// No column ends at a join of the edge alone, so a strip's cell can have it inside.
fn strip_joins(mut joins: Joins, edge: Joins) -> Joins {
    joins.extend(edge);
    in_order(&mut joins);
    joins
}

/// The joins of a strip's edge where the strip's Taylor form fails.
fn edge_corners(st: &Strip<'_>) -> Joins {
    let Target::Curve(c) = st.edge else {
        return Vec::new();
    };
    let mut joins = edge_joins(c, st.lo, st.hi);
    joins.retain(|j| j.1 < STRIP_ORDER);
    joins
}

/// The join of `joins` that a crossing found at `t` is, to its last bits; else `t`.
/// perf: a column that ends beside its edge's corner, and not on it, has the corner inside:
/// its strip is then bounded across it, and split there.
fn at_corner(joins: &[(f64, usize)], t: f64) -> f64 {
    let i = joins.partition_point(|j| j.0 < t);
    let off = |x: f64| (x - t).abs();
    [i.checked_sub(1), Some(i)]
        .into_iter()
        .flatten()
        .filter_map(|i| joins.get(i).map(|j| j.0))
        .filter(|&x| few_ulps(x, t))
        .min_by(|a, b| off(*a).total_cmp(&off(*b)))
        .unwrap_or(t)
}

/// A piece's columns: split at its own breaks and where it crosses a break line.
#[cfg(test)]
fn piece_columns(s: &Surface, p: &Piece<'_>) -> Vec<(f64, f64)> {
    let (ends, joins, _) = piece_ends(s, p, None, false);
    columns_of(&ends, &joins, 1)
}

/// The columns between `ends` and every `every`-th of `joins`, in order.
fn columns_of(ends: &[f64], joins: &[(f64, usize)], every: usize) -> Vec<(f64, f64)> {
    let mut ends = ends.to_vec();
    ends.extend(
        joins
            .iter()
            .skip(every.saturating_sub(1))
            .step_by(every.max(1))
            .map(|j| j.0),
    );
    ends.sort_by(f64::total_cmp);
    ends.dedup();
    let ends = merge_close(&ends);
    ends.windows(2)
        .filter_map(|w| match *w {
            [a, b] if a < b => Some((a, b)),
            _ => None,
        })
        .collect()
}

/// Whether two column ends are too near for a column between them.
fn few_ulps(a: f64, b: f64) -> bool {
    (b - a).abs() <= 8.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.0)
}

/// Sorted column ends with each interior end a few ulps from the one before it dropped
/// (the last end moves onto the last kept place instead, so the first and last stay put).
/// A column that thin is no column: its `t` cannot be halved, so a cell over it never
/// narrows, while the column it joins covers the same `t` and splits where a break line
/// it may now straddle by an ulp says to (a cell over a line hulls every patch it meets).
/// A dropped end can be a corner of the trim, however short the span is that it ends: the cell
/// over it finds it in its piece's joins ([`Engine::joins`]).
fn merge_close(ends: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::with_capacity(ends.len());
    for (i, &e) in ends.iter().enumerate() {
        let last_end = i + 1 == ends.len();
        match out.last().copied() {
            // The first end stays; a close end after it goes unless it is the last.
            Some(prev) if few_ulps(prev, e) && out.len() == 1 && !last_end => {}
            Some(prev) if few_ulps(prev, e) && out.len() > 1 => {
                if last_end {
                    out.pop();
                    out.push(e);
                }
            }
            _ => out.push(e),
        }
    }
    out
}

/// A piece's ends and where it crosses a break line (in `[lo, hi]`), and its own joins;
/// a crossing at a corner of its edge (`edge`, [`edge_corners`]) is put on it ([`at_corner`]);
/// with `prove` on a net, a proved bracket about each crossing whose sides its point
/// enclosures decide.
fn piece_ends(s: &Surface, p: &Piece<'_>, edge: Option<&Joins>, prove: bool) -> ColumnEnds {
    // Only a net's cells take a bracket apart ([`Engine::slivers`]).
    let prove = prove && s.net().is_some();
    let pts: Vec<(f64, Point2)> = (0..=SAMPLES)
        .map(|i| {
            let t = p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(SAMPLES);
            (t, p.point(t))
        })
        .collect();
    let (mut ulo, mut uhi, mut vlo, mut vhi) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for (_, q) in &pts {
        ulo = ulo.min(q.x);
        uhi = uhi.max(q.x);
        vlo = vlo.min(q.y);
        vhi = vhi.max(q.y);
    }
    let mut ends = vec![p.lo, p.hi];
    let mut brackets = Vec::new();
    let joins = match p.path {
        Path::Curve(c) => sure_joins(c, p.lo, p.hi),
        Path::Segment { .. } => Vec::new(),
    };
    if ulo <= uhi && vlo <= vhi {
        let us: Vec<(f64, f64)> = pts.iter().map(|(t, q)| (*t, q.x)).collect();
        let vs: Vec<(f64, f64)> = pts.iter().map(|(t, q)| (*t, q.y)).collect();
        let (du, dv) = ((uhi - ulo).max(1.0), (vhi - vlo).max(1.0));
        let lu = surface_breaks(s, Dir::U, ulo - du, uhi + du);
        let lv = surface_breaks(s, Dir::V, vlo - dv, vhi + dv);
        for (k, (samples, lines)) in [(&us, &lu), (&vs, &lv)].into_iter().enumerate() {
            let coord = |t: f64| {
                let q = p.point(t);
                if k == 0 { q.x } else { q.y }
            };
            for mut c in crossings(samples, lines, coord) {
                c.at = edge.map_or(c.at, |e| at_corner(e, c.at));
                ends.push(c.at);
                let side = |t: f64| {
                    let x = p
                        .coeffs(Ivl::from(t), 0)
                        .first()
                        .and_then(|q| q.get(k).copied())?;
                    (x.hi < c.line)
                        .then_some(Ordering::Less)
                        .or_else(|| (x.lo > c.line).then_some(Ordering::Greater))
                };
                if let (true, Some((lo, hi))) = (prove, bracket(&c, side)) {
                    brackets.push(Bracket { at: c.at, lo, hi });
                }
            }
        }
        ends.extend(on_lines(&us, &lu));
        ends.extend(on_lines(&vs, &lv));
    }
    ends.retain(|t| p.lo <= *t && *t <= p.hi);
    brackets.retain(|b| p.lo <= b.lo && b.hi <= p.hi);
    brackets.sort_by(|a, b| a.at.total_cmp(&b.at));
    (ends, joins, brackets)
}

/// Encloses the volume of the weighted faces to `width`.
fn enclose(
    faces: &[(Face<'_>, f64)],
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
    nets: Nets,
) -> Result<VolumeEnclosure, MassError> {
    let (v, settle, cells) = settle(
        faces,
        budget,
        stop,
        (nets, Start::Spans),
        Goal::Width,
        |x| x.hi - x.lo <= width,
    )?;
    Ok(VolumeEnclosure {
        lo: v.lo,
        hi: v.hi,
        settle,
        cells,
    })
}

fn sign_of(
    faces: &[(Face<'_>, f64)],
    shell: ShellId,
    budget: &mut Budget,
    stop: &Stop,
    nets: Nets,
) -> Result<SignedVolume, MassError> {
    if faces.is_empty() {
        return Ok(SignedVolume::ZERO);
    }
    let (v, _, _) = settle(
        faces,
        budget,
        stop,
        (nets, Start::Columns),
        Goal::Sign,
        |x| x.lo > 0.0 || x.hi < 0.0,
    )?;
    SignedVolume::of(v.lo, v.hi).ok_or(MassError::Unsupported(MassUnsupported::SignUndecided {
        shell,
    }))
}

/// Checks a width: finite and at least zero.
fn checked_width(width: f64) -> Result<f64, MassError> {
    if width.is_finite() && width >= 0.0 {
        Ok(width)
    } else {
        Err(MassError::Refused(MassRefusal::BadWidth { value: width }))
    }
}

/// An enclosure of the volume of the body's solid, refined until it is at most `width`
/// wide (or the cell cap or the floor first: see [`VolumeEnclosure::settle`]).
///
/// # Errors
///
/// [`MassRefusal::BadWidth`] for a width that is not finite and at least zero;
/// [`MassRefusal::OpenBoundary`] when the edges' uses do not balance;
/// [`MassUnsupported::ProceduralGap`] for a procedural face ([`enclose_net_volume`] reads
/// its net); [`MassUnsupported::NoSeries`] for a face kind with no series form; a winding the trims
/// do not close, a face with no box; the budget and the stop flag.
pub fn enclose_volume(
    body: &Brep,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<VolumeEnclosure, MassError> {
    let width = checked_width(width)?;
    enclose(&body_weights(body), width, budget, stop, Nets::Refused)
}

/// As [`enclose_volume`] for the body whose procedural faces are their nets (a NURBS surface
/// each, within [`Procedural::bound`](scx_surface::Procedural::bound) of the definition in
/// value): a true enclosure of that body, with no term for the gap between a net and its
/// definition, whose slope the net does not certify, nor for a definition that rests on an estimate
/// ([`scx_surface::Surface::rests_on`]). Identical to [`enclose_volume`] on a body with no procedural
/// face.
///
/// # Errors
///
/// As [`enclose_volume`], except that a procedural face is read.
pub fn enclose_net_volume(
    body: &Brep,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<VolumeEnclosure, MassError> {
    let width = checked_width(width)?;
    enclose(&body_weights(body), width, budget, stop, Nets::Read)
}

/// An enclosure of the volume a shell bounds, its faces counted from the shell's side:
/// positive for a region's outer shell, negative for the outside's shell round a solid.
///
/// # Errors
///
/// As [`enclose_volume`], and [`MassRefusal::NoShell`] for a shell the body does not have.
pub fn enclose_shell(
    body: &Brep,
    shell: ShellId,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<VolumeEnclosure, MassError> {
    let width = checked_width(width)?;
    enclose(
        &shell_weights(body, shell)?,
        width,
        budget,
        stop,
        Nets::Refused,
    )
}

/// The certified sign of the volume a shell bounds (as [`enclose_shell`] counts it): refined
/// until its enclosure excludes zero. A shell of sheets only is [`Sign::Zero`].
///
/// A decided sign is kept in `scratch`, keyed by everything the enclosure reads (the
/// `sign_memo` module): a later call on a shell with the same faces, in this body or another,
/// is a hit, which charges the recorded work and gives the same sign.
///
/// # Errors
///
/// [`MassUnsupported::SignUndecided`] when the enclosure still holds zero at the cell cap or
/// the floor (a volume below the rounding), or as soon as no refinement can decide it (a
/// vertex so far off its faces and edges that the gap there may hold the volume); otherwise
/// as [`enclose_shell`].
pub fn volume_sign(
    body: &Brep,
    shell: ShellId,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sign, MassError> {
    kept_sign(body, shell, scratch, budget, stop, Nets::Refused).map(|s| s.sign)
}

/// As [`volume_sign`] for a shell that must bound a solid at least `zone` across: refused
/// with [`MassUnsupported::NoVolume`] as soon as the enclosure is proved inside
/// ±`zone` × the shell's area / [`THIN_RATIO`], less than a ball `zone` across bounds for
/// its area, the least of any solid every part of which is that thick (a slab has half its
/// thickness per area, a rod a quarter): a sheet closed on itself, a patch that is the
/// face it fills. The refusal comes before the cell cap; a sign decided first is
/// [`volume_sign`]'s, kept in `scratch` as it keeps it.
///
/// # Errors
///
/// [`MassUnsupported::NoVolume`] as above; otherwise as [`volume_sign`].
pub fn solid_sign(
    body: &Brep,
    shell: ShellId,
    zone: f64,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sign, MassError> {
    let faces = shell_weights(body, shell)?;
    if faces.is_empty() {
        return Ok(Sign::Zero);
    }
    sign_memo::sign(
        &faces,
        shell,
        Nets::Refused,
        false,
        scratch,
        budget,
        stop,
        |budget| thick_sign_of(&faces, shell, (zone, Thin::Refused), budget, stop),
    )
    .map(|s| s.sign)
}

/// As [`volume_sign`], sought only as far as a solid at least `zone` across needs it: where
/// [`solid_sign`] refuses a shell as bounding no volume, its sign is left undecided, for that
/// refusal rests on an estimate of the shell's area. A face with no box, or whose area is not
/// supported, has no such test: its shell's enclosure runs on as [`volume_sign`]'s.
///
/// # Errors
///
/// As [`volume_sign`].
pub fn resolved_sign(
    body: &Brep,
    shell: ShellId,
    zone: f64,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sign, MassError> {
    let faces = shell_weights(body, shell)?;
    if faces.is_empty() {
        return Ok(Sign::Zero);
    }
    sign_memo::sign(
        &faces,
        shell,
        Nets::Refused,
        false,
        scratch,
        budget,
        stop,
        |budget| thick_sign_of(&faces, shell, (zone, Thin::Undecided), budget, stop),
    )
    .map(|s| s.sign)
}

/// What [`thick_sign_of`] says of a shell thinner than its zone.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Thin {
    /// It bounds no volume ([`solid_sign`]); a test that cannot be made is an error.
    Refused,
    /// Its sign is undecided ([`resolved_sign`]); a test that cannot be made is left out.
    Undecided,
}

/// A bound no enclosure lies within: the thin test left out.
const NO_THIN_TEST: f64 = -1.0;

/// The bound below which a shell of the measured `area` is thinner than `zone`. An area that
/// is not supported leaves the test out under [`Thin::Undecided`]; every other error, a defect
/// among them, is the caller's.
fn thin_limit(area: Result<f64, MassError>, zone: f64, on_thin: Thin) -> Result<f64, MassError> {
    match area {
        Ok(area) => Ok(round_down(round_down(zone * area) / THIN_RATIO).max(0.0)),
        Err(MassError::Unsupported(_)) if on_thin == Thin::Undecided => Ok(NO_THIN_TEST),
        Err(e) => Err(e),
    }
}

/// The relative accuracy of [`thick_sign_of`]'s area: only its scale is read.
const THIN_AREA_ACCURACY: f64 = 1e-3;

/// Area times thickness over volume for a ball: the volume a ball `d` across bounds is
/// `d / 6` of its area, the least for a solid at least `d` thick everywhere.
const THIN_RATIO: f64 = 6.0;

/// [`sign_of`] (cells refused at nets) with [`solid_sign`]'s thin test. The test reads the
/// shell's area only once the enclosure is inside ±`zone` × the faces' box surfaces /
/// [`THIN_RATIO`], a
/// cheap figure above twice the area of a face that does not fold over itself: a shell
/// whose enclosure never comes that near zero charges no area (PF2313).
fn thick_sign_of(
    faces: &[(Face<'_>, f64)],
    shell: ShellId,
    (zone, on_thin): (f64, Thin),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SignedVolume, MassError> {
    let pad = net_pad(faces)?;
    let decided = |x: Ivl| {
        let x = padded(x, pad);
        x.lo > 0.0 || x.hi < 0.0
    };
    let inside = |x: Ivl, t: f64| {
        let x = padded(x, pad);
        x.lo >= -t && x.hi <= t
    };
    // Neither can come: no sign ([`signless`]), and past `t` the least of what is enclosed.
    let spent = |inner: Ivl, corners: f64, t: f64| {
        let least = inner.lo.max(-inner.hi).max(0.0);
        signless(inner, corners, pad) && at_least(least + corners) > t
    };
    let mut gate = 0.0_f64;
    let mut boxed = true;
    for &(f, _) in faces {
        let Some(b) = f.bounding_box() else {
            if on_thin == Thin::Undecided {
                boxed = false;
                break;
            }
            return Err(no_box(Entity::from(f.id())));
        };
        let (x, y, z) = (
            b.x_max() - b.x_min(),
            b.y_max() - b.y_min(),
            b.z_max() - b.z_min(),
        );
        gate = round_up(gate + 2.0 * (x * y + y * z + z * x));
    }
    let gate = if boxed {
        round_up(round_up(zone * gate) / THIN_RATIO)
    } else {
        NO_THIN_TEST
    };
    let no_volume = || {
        MassError::Unsupported(match on_thin {
            Thin::Refused => MassUnsupported::NoVolume { shell },
            Thin::Undecided => MassUnsupported::SignUndecided { shell },
        })
    };
    let (v, thin, recharted) = {
        let mut e = engine(
            faces,
            Meter::new(budget, stop),
            Nets::Refused,
            true,
            Start::Columns,
        )?;
        let mut thin: Option<f64> = None;
        let v = loop {
            let t = thin.unwrap_or(gate);
            let (v, _) = e.run_unless(|x| decided(x) || inside(x, t), |x, c, _| spent(x, c, t))?;
            if decided(v) || !inside(v, t) {
                break v;
            }
            if thin.is_some() {
                return Err(no_volume());
            }
            // Near zero: the shell's area, less its error, sets the test. The error is an
            // estimate, not a bound: the refusal owes `Owed::NoVolumeArea` (its caller records it).
            let area = faces.iter().try_fold(0.0_f64, |area, &(f, w)| {
                let r = face_mass::integrate(f, Integral::Area, THIN_AREA_ACCURACY, &mut e.meter)?;
                Ok(area + w.abs() * (r.value[0] - r.error[0]).max(0.0))
            });
            thin = Some(thin_limit(area, zone, on_thin)?);
        };
        (v, thin, e.set.recharted)
    };
    let v = if decided(v) || !recharted {
        v
    } else {
        // As `settle_nets`: the cells alone, intersected.
        let mut e = engine(
            faces,
            Meter::new(budget, stop),
            Nets::Refused,
            false,
            Start::Columns,
        )?;
        let t = thin.unwrap_or(0.0);
        let (w, _) = e.run_unless(
            |x| decided(x) || (thin.is_some() && inside(x, t)),
            |x, c, _| {
                if thin.is_some() {
                    spent(x, c, t)
                } else {
                    signless(x, c, pad)
                }
            },
        )?;
        Ivl::new(v.lo.max(w.lo), v.hi.min(w.hi))
    };
    if !decided(v) && thin.is_some_and(|t| inside(v, t)) {
        return Err(no_volume());
    }
    let v = padded(v, pad);
    SignedVolume::of(v.lo, v.hi).ok_or(MassError::Unsupported(MassUnsupported::SignUndecided {
        shell,
    }))
}

/// As [`volume_sign`], with the enclosure that decided it (a procedural face's net pad
/// included: [`Nets::Refused`]).
///
/// # Errors
///
/// As [`volume_sign`].
pub fn volume_signed(
    body: &Brep,
    shell: ShellId,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SignedVolume, MassError> {
    kept_sign(body, shell, scratch, budget, stop, Nets::Refused)
}

/// As [`volume_sign`] for the body whose procedural faces are their nets (see
/// [`enclose_net_volume`]). Kept in `scratch` apart from [`volume_sign`]'s signs (the reading
/// of nets is part of the memo's input).
///
/// # Errors
///
/// As [`volume_sign`], except that a procedural face is read.
pub fn net_volume_sign(
    body: &Brep,
    shell: ShellId,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sign, MassError> {
    net_volume_signed(body, shell, scratch, budget, stop).map(|s| s.sign)
}

/// As [`net_volume_sign`], with the enclosure that decided it: the certificate
/// [`net_volume_since`] starts from. Kept in `scratch` as [`net_volume_sign`] keeps it (one
/// entry serves both), so the two charge the same work.
///
/// # Errors
///
/// As [`net_volume_sign`].
pub fn net_volume_signed(
    body: &Brep,
    shell: ShellId,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SignedVolume, MassError> {
    kept_sign(body, shell, scratch, budget, stop, Nets::Read)
}

/// The shell's sign under `nets`, through the sign memo.
fn kept_sign(
    body: &Brep,
    shell: ShellId,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
    nets: Nets,
) -> Result<SignedVolume, MassError> {
    let faces = shell_weights(body, shell)?;
    if faces.is_empty() {
        return Ok(SignedVolume::ZERO);
    }
    sign_memo::sign(
        &faces,
        shell,
        nets,
        false,
        scratch,
        budget,
        stop,
        |budget| sign_of(&faces, shell, budget, stop, nets),
    )
}

/// How far from zero, in its own widths, [`net_volume_certified`] refines an enclosure.
const CERTIFIED: f64 = 4.0;

/// The width a change is refined to in [`net_volume_since`], as a share of the prior's
/// distance from zero.
const CHAIN: f64 = 1.0 / 64.0;

/// Whether `x` excludes zero by at least `k` times its width.
fn firm(x: Ivl, k: f64) -> bool {
    let w = x.hi - x.lo;
    (x.lo > 0.0 && x.lo >= k * w) || (x.hi < 0.0 && -x.hi >= k * w)
}

/// As [`net_volume_signed`], refined past the sign until the enclosure lies four times its
/// width from zero ([`SignedVolume::is_firm`] with room to spare), so a chain of changes
/// ([`net_volume_since`]) can start from it. Kept in `scratch` beside the sign memo's
/// entries, under its own key, so proving a rebuilt shell again charges the recorded work
/// and skips the enclosure (as [`net_volume_signed`]). If the cell cap or the floor ends the
/// refinement first, the enclosure reached is returned as long as it decides the sign.
///
/// # Errors
///
/// As [`net_volume_sign`].
pub fn net_volume_certified(
    body: &Brep,
    shell: ShellId,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SignedVolume, MassError> {
    let faces = shell_weights(body, shell)?;
    if faces.is_empty() {
        return Ok(SignedVolume::ZERO);
    }
    sign_memo::sign(
        &faces,
        shell,
        Nets::Read,
        true,
        scratch,
        budget,
        stop,
        |budget| {
            let (v, _, _) = settle(
                &faces,
                budget,
                stop,
                (Nets::Read, Start::Columns),
                Goal::Sign,
                |x| firm(x, CERTIFIED),
            )?;
            SignedVolume::of(v.lo, v.hi).ok_or(MassError::Unsupported(
                MassUnsupported::SignUndecided { shell },
            ))
        },
    )
}

/// An enclosure of the volume `shell` bounds in `after` (as [`enclose_shell`] counts it,
/// procedural faces read as their nets), from `prior`, the shell's certified volume in
/// `before` ([`net_volume_signed`], or an earlier call of this): the change between the two
/// face sets is enclosed and added to `prior`, refined until the sum excludes zero (or the
/// cell cap or the floor first: see [`VolumeEnclosure::settle`]; the caller then falls back
/// to [`net_volume_certified`] on `after`). Past the sign the change is refined until it is
/// at most a sixty-fourth of `prior`'s distance from zero wide, so the sum's width grows
/// slowly over a chain of changes and the next can start from it; it stops early when no
/// refinement could decide (the prior is too loose). A caller starts it only from a firm
/// prior ([`SignedVolume::is_firm`]).
///
/// **The change** (research 74 CF7). A shell's volume is a sum over its faces, and a face's
/// over its loops' pieces and strips, its spans measured from one base `v` and one `z0`.
/// A face both bodies hold with the same weight and surface keeps out every loop the two
/// share bit for bit (uses' senses, pcurves, intervals, edges' ids and shapes, end
/// points): the two are equal terms of the two sums. The rest — the faces only one body
/// holds, those whose surface or weight changed, and the unmatched loops — is enclosed as one
/// set, the before body's terms negated, with one `z0` and one base for a face's two
/// versions; the caps are bounded over its corners alone. So the cost is the change's, not
/// the shell's. The set's edges' uses must balance (an edge whose shape changed is a key
/// per body), which with `before`'s shell closed proves `after`'s is.
///
/// A shell with nothing changed returns `prior` at no cost.
///
/// # Errors
///
/// As [`enclose_shell`] (on the change set), and [`MassRefusal::NoShell`] for a shell either
/// body lacks.
pub fn net_volume_since(
    before: &Brep,
    after: &Brep,
    shell: ShellId,
    prior: SignedVolume,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<VolumeEnclosure, MassError> {
    let Some(set) = change_set(before, after, shell, Nets::Read)? else {
        return Ok(VolumeEnclosure {
            lo: prior.lo,
            hi: prior.hi,
            settle: Settle::Reached,
            cells: 0,
        });
    };
    let p = Ivl::new(prior.lo, prior.hi);
    // The prior's distance from zero: the change is refined to a sixty-fourth of it, so a
    // chain of changes keeps the sum firm for many steps before one is certified whole.
    let reach = CHAIN * prior.lo.max(-prior.hi);
    let mut e = build(set, Meter::new(budget, stop), Start::Spans)?;
    let (d, settle) = e.run(|x| {
        let t = p + x;
        ((t.lo > 0.0 || t.hi < 0.0) && x.hi - x.lo <= reach)
            // No refinement of the change can decide: the prior's own width spans zero.
            || (p.lo + x.hi <= 0.0 && p.hi + x.lo >= 0.0)
    })?;
    let t = p + d;
    Ok(VolumeEnclosure {
        lo: t.lo,
        hi: t.hi,
        settle,
        cells: e.cells.len(),
    })
}

/// Checks that every shell faces the way its region says: the outside's shells are not
/// [`Sign::Positive`], and every other region has a positive (outer) shell. Each face is
/// between two shells, so a face set inside out shows on one of them.
///
/// # Errors
///
/// [`MassRefusal::NotOutward`] naming the first shell that faces the wrong way; otherwise
/// as [`volume_sign`].
pub fn outward(
    body: &Brep,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), MassError> {
    for region in body.regions() {
        let mut positive = None;
        let mut first = None;
        for s in region.shells() {
            first = first.or_else(|| Some(s.id()));
            let sign = volume_sign(body, s.id(), scratch, budget, stop)?;
            if sign == Sign::Positive {
                if region.is_outside() {
                    return Err(MassError::Refused(MassRefusal::NotOutward {
                        shell: s.id(),
                    }));
                }
                positive = Some(s.id());
            }
        }
        if !region.is_outside()
            && positive.is_none()
            && let Some(shell) = first
        {
            return Err(MassError::Refused(MassRefusal::NotOutward { shell }));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;

    /// A net sign closer to zero than its procedural faces' pad is not decided: the padded
    /// enclosure holds zero, so the sign is refused (`SignUndecided`), never taken from
    /// the net alone. Farther than the pad, it is decided as before.
    #[test]
    fn a_net_sign_within_the_pad_is_undecided() {
        let near = Ivl::new(1e-12, 2e-12);
        assert!(SignedVolume::of(near.lo, near.hi).is_some());
        let p = padded(near, 5e-12);
        assert!(p.lo < 0.0 && p.hi > 0.0);
        assert!(SignedVolume::of(p.lo, p.hi).is_none());
        let far = padded(Ivl::new(1.0, 2.0), 5e-12);
        assert!(far.lo > 0.0 && far.lo <= 1.0 - 5e-12 && far.hi >= 2.0 + 5e-12);
        assert_eq!(padded(near, 0.0), near);
    }

    /// PF8999: only an unsupported area leaves the thin test out, and only where a thin shell
    /// is undecided. A defect, a cancellation and a spent budget are never lost.
    #[test]
    fn only_an_unsupported_area_leaves_the_thin_test_out() {
        let shell = ShellId::from_raw(0);
        let unsupported = MassError::Unsupported(MassUnsupported::SignUndecided { shell });
        assert_eq!(
            thin_limit(Err(unsupported), 1e-5, Thin::Undecided),
            Ok(NO_THIN_TEST)
        );
        assert_eq!(
            thin_limit(Err(unsupported), 1e-5, Thin::Refused),
            Err(unsupported)
        );
        let at = Entity::from(shell);
        for e in [
            MassError::Defect(MassDefect::IntegrandNotFinite { at }),
            MassError::Defect(MassDefect::StepControl { at }),
            MassError::Cancelled,
            MassError::Exhausted { limit: 7 },
        ] {
            for on_thin in [Thin::Undecided, Thin::Refused] {
                assert_eq!(thin_limit(Err(e), 1e-5, on_thin), Err(e));
            }
        }
        for on_thin in [Thin::Undecided, Thin::Refused] {
            let t = thin_limit(Ok(6.0), 1e-5, on_thin).unwrap();
            assert!(t <= 1e-5 && t > 0.999e-5, "{t}");
        }
    }

    /// PF3163: the net is read over the face's own uv box, not the whole domain. Along a
    /// direction with a period the box is kept as it lies (copies over, or across the cut:
    /// [`NurbsSurface::partials_over_copies`] reads it on the domain); along one without, it
    /// is kept to the domain, and a box that leaves the domain by more than a rounding, or no
    /// box, reads the whole; a box a period wide or wider reads one period (coil-sign-2).
    #[test]
    fn a_net_pad_reads_the_face_s_own_box() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        // a square tube, closed in u (the last column is the first), open in v
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let mut pts = Vec::new();
        for [x, y] in ring {
            for z in [0.0, 2.0] {
                pts.push([x, y, z]);
            }
        }
        let ku = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(5, 2, pts).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        let s = Surface::Nurbs(Arc::new(net.clone()));
        let whole = [Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)];
        let ivls = |b: [Ivl; 2]| [b[0].lo, b[0].hi, b[1].lo, b[1].hi];
        assert_eq!(ivls(region_box(&s, &net, None)), ivls(whole));
        let on = |a: f64, b: f64, c: f64, d: f64| Extent2d::from_bounds(a, b, c, d);
        // a period over and across the cut in u; past the domain's end in v by a rounding
        let b = region_box(&s, &net, on(1.9, 0.4, 2.1, 1.0 + 1e-15));
        assert_eq!(ivls(b), [1.9, 2.1, 0.4, 1.0]);
        assert!(net.partials_over_copies::<1>(b, About::Middle).is_ok());
        // missing the domain in v, or leaving it by more than a rounding: the whole domain
        assert_eq!(
            ivls(region_box(&s, &net, on(0.1, 1.5, 0.2, 1.6))),
            ivls(whole)
        );
        assert_eq!(
            ivls(region_box(&s, &net, on(0.1, 0.5, 0.2, 1.01))),
            ivls(whole)
        );
        // coil-sign-2: a box a period wide or wider in u reads one period, never more
        let b = region_box(&s, &net, on(-0.2, 0.4, 0.8, 0.6));
        assert_eq!(ivls(b), [0.0, 1.0, 0.4, 0.6]);
    }

    /// No procedural face: no pad.
    #[test]
    fn no_procedural_face_has_no_pad() {
        assert_eq!(net_pad(&[]).unwrap(), 0.0);
    }

    /// The pin's `bounds_round_up`: an upper bound is never below the value it bounds.
    #[test]
    fn bounds_round_up() {
        for x in [1.0, 0.1, 1e-300, 3.0e300, -2.5] {
            assert!(up(x) >= x);
        }
        let n = norm([Ivl::from(3.0), Ivl::from(-4.0), Ivl::new(-1e-20, 1e-20)]);
        assert!(n.lo >= 5.0, "{n:?}");
    }

    /// Ulp-thin columns merge into their neighbour; the outer ends stay where they were.
    #[test]
    fn ulp_thin_columns_merge() {
        let t: f64 = 2.679_491_924_311_227_6;
        let t2 = f64::from_bits(t.to_bits() + 2);
        assert_eq!(merge_close(&[0.0, t, t2, 4.0]), vec![0.0, t, 4.0]);
        assert_eq!(merge_close(&[0.0, 1.0, t, t2]), vec![0.0, 1.0, t2]);
        assert_eq!(merge_close(&[t, t2, 4.0]), vec![t, 4.0]);
        assert_eq!(merge_close(&[t, t2]), vec![t, t2]);
        assert_eq!(merge_close(&[0.0, 0.5, 1.0]), vec![0.0, 0.5, 1.0]);
    }

    fn block() -> Brep {
        let doc = scx_brep::Document::default();
        let d = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Block, 0, 1)
            .unwrap()
            .draft;
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The seed-0 block with its top face a bumped cubic net of 6 x 6 knot spans.
    fn bumped_block() -> Brep {
        bumped_block_of(6)
    }

    /// [`bumped_block`] with `spans` knot spans each way on its top.
    fn bumped_block_of(spans: u32) -> Brep {
        use scx_nurbs_surface::Net;
        let doc = scx_brep::Document::default();
        let generated = || {
            scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Block, 0, 1)
                .unwrap()
                .draft
        };
        let found = generated().finish(&doc).map_err(|u| u.cause).unwrap().0;
        let top = found
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
            .unwrap();
        let (id, uv) = (top.id(), top.uv_box().unwrap());
        let mut d = generated();
        let rec = d.face_mut(id).unwrap();
        let flat = rec.surface.clone();
        let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
        let normal = (at(1.0, 0.0) - at(0.0, 0.0))
            .cross(at(0.0, 1.0) - at(0.0, 0.0))
            .normalized()
            .unwrap();
        let unit: Vec<f64> = {
            let mut k = vec![0.0; 4];
            k.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
            k.extend([1.0; 4]);
            k
        };
        let knots = |lo: f64, hi: f64| {
            KnotVector::new(3, unit.iter().map(|t| lo + t * (hi - lo)).collect()).unwrap()
        };
        let n = usize::try_from(spans + 3).unwrap();
        // Greville points: the net of the plane itself, then bumped inside its rim.
        let greville = |i: usize| unit[i + 1..=i + 3].iter().sum::<f64>() / 3.0;
        let mut pts = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let u = uv.x_min() + greville(i) * (uv.x_max() - uv.x_min());
                let v = uv.y_min() + greville(j) * (uv.y_max() - uv.y_min());
                let bump = if (1..n - 1).contains(&i) && (1..n - 1).contains(&j) {
                    0.3 * ((i + 2 * j) % 3) as f64
                } else {
                    0.0
                };
                let q = at(u, v) + scx_num::vector3d::Vec3::from(normal) * bump;
                pts.push([q.x, q.y, q.z]);
            }
        }
        let net = NurbsSurface::new(
            knots(uv.x_min(), uv.x_max()),
            knots(uv.y_min(), uv.y_max()),
            Net::new(n, n, pts).unwrap(),
            None,
        )
        .unwrap();
        rec.surface = Surface::Nurbs(Arc::new(net));
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// PF2039: a net face whose columns each meet more than [`MAX_PATCHES`] knot spans (100
    /// each way) still starts as one column cell each, not as its span cells, and each
    /// column's bound holds its span cells; the sign is decided, and holds the volume.
    #[test]
    fn a_column_over_many_spans_is_one_cell() {
        let b = bumped_block_of(100);
        let faces = body_weights(&b);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let spans = build(
            prepare(&faces, Nets::Refused, false).unwrap(),
            Meter::new(&mut budget, &stop),
            Start::Spans,
        )
        .unwrap()
        .cells
        .len();
        let mut e = build(
            prepare(&faces, Nets::Refused, false).unwrap(),
            Meter::new(&mut budget, &stop),
            Start::Columns,
        )
        .unwrap();
        let columns: Vec<Cell> = e
            .cells
            .iter()
            .copied()
            .filter(|c| matches!(c.kind, Kind::Column { .. }))
            .collect();
        assert!(
            !columns.is_empty() && e.cells.len() * 10 < spans,
            "{} {} {spans}",
            columns.len(),
            e.cells.len()
        );
        for c in columns {
            let Kind::Column { face, piece } = c.kind else {
                unreachable!()
            };
            let cells = e.column_cells(face, piece, c.t0, c.t1, 0).unwrap();
            let sum = cells.iter().fold(Ivl::from(0.0), |a, x| a + x.value);
            assert!(
                sum.lo <= c.value.hi && c.value.lo <= sum.hi,
                "column {face} {piece}: {:?} against its spans' {sum:?}",
                c.value
            );
        }
        let w = enclose_volume(&b, 1e-6, &mut budget, &stop).unwrap();
        let shell = b
            .regions()
            .find(|r| r.is_solid())
            .unwrap()
            .shells()
            .next()
            .unwrap()
            .id();
        let sign = volume_signed(&b, shell, &mut Scratch::new(), &mut budget, &stop).unwrap();
        assert!(
            w.lo > 0.0 && sign.lo > 0.0 && sign.lo <= w.lo && w.hi <= sign.hi,
            "{sign:?} against {w:?}"
        );
    }

    /// SD143: a sign laid by [`Start::Columns`] starts a net face's columns as one cell each,
    /// bounded from the knot spans' nets; refined whole, every column becomes its span
    /// cells, and the enclosure holds the one [`Start::Spans`] refines to. The sign it decides
    /// is the volume's.
    #[test]
    fn a_net_column_holds_its_spans_and_refines_into_them() {
        let b = bumped_block();
        let faces = body_weights(&b);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let start = |s: Start, budget: &mut Budget| {
            let e = build(
                prepare(&faces, Nets::Refused, false).unwrap(),
                Meter::new(budget, &stop),
                s,
            )
            .unwrap();
            let columns = e
                .cells
                .iter()
                .filter(|c| matches!(c.kind, Kind::Column { .. }))
                .count();
            (columns, e.cells.len())
        };
        let (none, spans) = start(Start::Spans, &mut budget);
        let (columns, coarse) = start(Start::Columns, &mut budget);
        assert_eq!(none, 0);
        assert!(columns > 0 && coarse < spans, "{columns} {coarse} {spans}");
        // Each column's bound holds its own span cells refined narrow.
        let mut e = build(
            prepare(&faces, Nets::Refused, false).unwrap(),
            Meter::new(&mut budget, &stop),
            Start::Columns,
        )
        .unwrap();
        let laid: Vec<Cell> = e
            .cells
            .iter()
            .copied()
            .filter(|c| matches!(c.kind, Kind::Column { .. }))
            .collect();
        for c in laid {
            let Kind::Column { face, piece } = c.kind else {
                unreachable!()
            };
            let cells = e.column_cells(face, piece, c.t0, c.t1, 0).unwrap();
            let sum = cells.iter().fold(Ivl::from(0.0), |a, x| a + x.value);
            assert!(
                sum.lo <= c.value.hi && c.value.lo <= sum.hi,
                "column {face} {piece} [{}, {}]: {:?} against its spans' {sum:?}",
                c.t0,
                c.t1,
                c.value
            );
        }
        // Refined to a narrow width, the coarse start meets the series start.
        let narrow = |x: Ivl| x.hi - x.lo <= 1e-6;
        let (v, settle) = e.run(narrow).unwrap();
        assert_eq!(settle, Settle::Reached);
        // Every column but those along the base (a rounding wide) was laid as its spans.
        let left: Vec<&Cell> = e
            .cells
            .iter()
            .filter(|c| matches!(c.kind, Kind::Column { .. }) && c.value.hi - c.value.lo > 1e-200)
            .collect();
        let kept = e
            .cells
            .iter()
            .filter(|c| matches!(c.kind, Kind::Column { .. }))
            .count();
        assert!(
            left.is_empty() && kept < columns,
            "{left:?} {kept} {columns}"
        );
        let w = enclose_volume(&b, 1e-6, &mut budget, &stop).unwrap();
        assert!(v.lo <= w.hi && w.lo <= v.hi, "{v:?} against {w:?}");
        let shell = b
            .regions()
            .find(|r| r.is_solid())
            .unwrap()
            .shells()
            .next()
            .unwrap()
            .id();
        let sign = volume_signed(&b, shell, &mut Scratch::new(), &mut budget, &stop).unwrap();
        assert!(
            w.lo > 0.0 && sign.lo > 0.0 && sign.lo <= w.lo && w.hi <= sign.hi,
            "{sign:?} against {w:?}"
        );
    }

    /// The pin's `a_face_use_without_its_mate_is_refused_by_name`: a face set missing a
    /// face leaves its edges' uses unbalanced, and the first such edge is named.
    #[test]
    fn a_face_use_without_its_mate_is_refused_by_name() {
        let b = block();
        let all = body_weights(&b);
        assert!(balanced(&all).is_ok());
        let some: Vec<_> = all.iter().copied().skip(1).collect();
        let missing = all.first().unwrap().0;
        let edges: Vec<_> = missing
            .loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .collect();
        match balanced(&some) {
            Err(MassError::Refused(MassRefusal::OpenBoundary { edge })) => {
                assert!(edges.contains(&edge), "{edge}");
            }
            other => panic!("{other:?}"),
        }
    }

    /// The pin's `constant_u_is_exact_on_the_piece_control_points`: a join at constant `u`
    /// gives `u` exactly, over a box of `t` too, and no higher term.
    #[test]
    fn constant_u_is_exact_on_the_piece() {
        let u = core::f64::consts::FRAC_PI_2;
        let p = Piece {
            path: Path::Segment {
                a: Point2::new(u, 0.25),
                d: Vec2::new(0.0, 0.5),
            },
            lo: 0.0,
            hi: 1.0,
            sign: 1.0,
        };
        let c = p.coeffs(Ivl::new(0.0, 1.0), 4);
        assert_eq!(c[0][0], Ivl::from(u));
        assert_eq!(c[1][0], Ivl::from(0.0));
        assert!(c[0][1].lo <= 0.25 && c[0][1].hi >= 0.75);
    }

    /// The pin's `a_piece_of_constant_u_adds_no_cell`: a piece lying on a cylinder's arc
    /// join (`u = pi / 2`) is one column, a piece crossing it two.
    #[test]
    fn a_piece_on_a_break_line_adds_no_column() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let u = core::f64::consts::FRAC_PI_2;
        let along = Piece {
            path: Path::Segment {
                a: Point2::new(u, 0.0),
                d: Vec2::new(0.0, 1.0),
            },
            lo: 0.0,
            hi: 1.0,
            sign: 1.0,
        };
        assert_eq!(piece_columns(&s, &along), vec![(0.0, 1.0)]);
        let across = Piece {
            path: Path::Segment {
                a: Point2::new(1.0, 0.5),
                d: Vec2::new(1.0, 0.0),
            },
            ..along
        };
        let cols = piece_columns(&s, &across);
        assert_eq!(cols.len(), 2, "{cols:?}");
        assert!((cols[0].1 - (u - 1.0)).abs() < 1e-12, "{cols:?}");
    }

    /// The pin's `constant_v_at_is_exact_on_the_piece_control_points`: a piece held at
    /// `v` on a sphere's one `v` line (its arcs' join) adds no span from the line to itself; a
    /// piece whose `v` only reaches the line, or held off it, keeps its last span.
    #[test]
    fn a_piece_held_on_a_v_line_adds_no_empty_span() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let s = Surface::Sphere(
            scx_surface::Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        // the sphere's one `v` line, its arcs' join
        let lines = rough(&s, Dir::V, -10.0, 10.0);
        let [l] = lines.as_slice() else {
            panic!("{lines:?}")
        };
        let l = *l;
        let (lo, hi) = (l - 0.5, l + 0.5);
        let on = column_spans(&s, lo, Ivl::from(l), Some(l));
        assert!(
            matches!(on.as_slice(), [(End::Const(a), End::Const(b))] if *a == lo && *b == l),
            "{on:?}"
        );
        assert_eq!(column_spans(&s, lo, Ivl::from(l), None).len(), 2);
        assert_eq!(
            column_spans(&s, lo, Ivl::new(l, l + 0.25), Some(l + 0.1)).len(),
            2
        );
        assert_eq!(
            column_spans(&s, lo, Ivl::from(l + 0.25), Some(l + 0.25)).len(),
            2
        );
        let below = column_spans(&s, hi, Ivl::from(l), Some(l));
        assert!(
            matches!(below.as_slice(), [(End::Const(a), End::Const(b))] if *a == hi && *b == l),
            "{below:?}"
        );
    }

    /// A kept coefficient set cut to each degree is the curve's own coefficients at that
    /// degree, bit for bit, at a point and over a box, and a second ask is served from it.
    #[test]
    fn recent_sets_cut_to_a_degree_are_the_curves_own() {
        use scx_num::frame::Frame2;
        use scx_num::units::Length;
        let frame = Frame2::new(Point2::new(0.5, -0.25), Vec2::new(1.0, 0.0)).unwrap();
        let c = Curve2::Circle(
            scx_curve::Circle2::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let e = Curve::Circle(
            scx_curve::Circle::new(
                scx_num::frame::Frame::new(
                    Point3::ORIGIN,
                    scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
                    scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                Length::from_mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let bits2 = |v: &[[Ivl; 2]]| -> Vec<u64> {
            v.iter()
                .flatten()
                .flat_map(|x| [x.lo.to_bits(), x.hi.to_bits()])
                .collect()
        };
        let bits3 = |v: &[[Ivl; 3]]| -> Vec<u64> {
            v.iter()
                .flatten()
                .flat_map(|x| [x.lo.to_bits(), x.hi.to_bits()])
                .collect()
        };
        let mut r2 = Recent::new();
        let mut r3 = Recent::new();
        for t in [Ivl::from(0.3), Ivl::new(0.25, 0.375), Ivl::new(1.0, 2.5)] {
            for n in 0..=patch::JET {
                for _ in 0..2 {
                    let got = r2.get(&c, t, n, || patch::coeffs2(&c, t, patch::JET));
                    assert_eq!(got.len(), n + 1);
                    assert_eq!(bits2(&got), bits2(&patch::coeffs2(&c, t, n)), "{t:?} {n}");
                    let got = r3.get(&e, t, n, || patch::coeffs3(&e, t, patch::JET));
                    assert_eq!(bits3(&got), bits3(&patch::coeffs3(&e, t, n)), "{t:?} {n}");
                }
            }
            // Kept: the second ask does not compute.
            let again = r2.get(&c, t, 2, || panic!("recomputed"));
            assert_eq!(bits2(&again), bits2(&patch::coeffs2(&c, t, 2)));
        }
        // Past its slots the oldest set is dropped, and another curve at the same `t` is
        // its own entry.
        let other = c.clone();
        let t = Ivl::from(0.3);
        let got = r2.get(&other, t, 1, || patch::coeffs2(&other, t, patch::JET));
        assert_eq!(bits2(&got), bits2(&patch::coeffs2(&other, t, 1)));
        assert!(r2.slots.len() <= RECENT);
    }

    /// Each curve piece pairs with its own use's strip, the first untaken of its pcurve
    /// and range; a segment pairs with none.
    #[test]
    fn a_piece_pairs_with_its_own_strip() {
        let c = Curve2::Line(scx_curve::Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
        let d = Curve2::Line(scx_curve::Line2::new(Point2::ORIGIN, Vec2::new(0.0, 1.0)).unwrap());
        let piece = |cv: &'static Curve2, lo, hi| Piece {
            path: Path::Curve(cv),
            lo,
            hi,
            sign: -1.0,
        };
        let strip = |cv: &'static Curve2, lo, hi| Strip {
            pcurve: cv,
            edge: Target::Point(Point3::ORIGIN),
            lo,
            hi,
            reach: 1.0,
            sign: -1.0,
        };
        let (c, d): (&'static Curve2, &'static Curve2) =
            (Box::leak(Box::new(c)), Box::leak(Box::new(d)));
        let seg = Piece {
            path: Path::Segment {
                a: Point2::ORIGIN,
                d: Vec2::new(1.0, 0.0),
            },
            lo: 0.0,
            hi: 1.0,
            sign: 1.0,
        };
        let pieces = [
            piece(d, 0.0, 1.0),
            seg,
            piece(c, 0.0, 1.0),
            piece(c, 0.0, 1.0),
            piece(c, 0.0, 2.0),
        ];
        let strips = [strip(c, 0.0, 1.0), strip(d, 0.0, 1.0), strip(c, 0.0, 1.0)];
        assert_eq!(
            strip_of_piece(&pieces, &strips, || Ok(())).unwrap(),
            vec![Some(1), None, Some(0), Some(2), None]
        );
        // the two zeros are one end
        let (pieces, strips) = ([piece(c, -0.0, 1.0)], [strip(c, 0.0, 1.0)]);
        let pairs = strip_of_piece(&pieces, &strips, || Ok(())).unwrap();
        assert_eq!(pairs, vec![Some(0)]);
    }

    /// Both middles a run is read about lie in it and before its end, for a range of any size
    /// and place: one float wide, subnormal, or so wide that its length overflows.
    #[test]
    fn a_run_s_middle_is_before_its_end() {
        let tiny = f64::from_bits(1);
        let mut from = vec![
            0.0,
            1.0,
            0.4,
            1e6,
            1e-300,
            1e308,
            f64::MIN_POSITIVE,
            f64::MAX,
        ];
        from.extend((1..9_u64).map(f64::from_bits));
        from.extend(from.clone().iter().map(|x| -x));
        let mut ranges = vec![(-f64::MAX, f64::MAX), (-tiny, tiny), (-1.0, tiny)];
        for lo in from {
            let mut hi = lo;
            for _ in 0..9 {
                hi = hi.next_up();
                ranges.push((lo, hi));
            }
            ranges.extend([(lo, lo + 1.0), (lo, lo + 1e300), (lo, f64::MAX)]);
        }
        ranges.retain(|&(lo, hi)| lo < hi && hi.is_finite());
        assert!(ranges.len() > 300);
        for (lo, hi) in ranges {
            for m in [middle(lo, hi), patch::short_of(0.5 * lo + 0.5 * hi, lo, hi)] {
                assert!(lo <= m && m < hi, "{lo:e} {hi:e}: {m:e}");
            }
        }
    }

    /// A start grouping a trim's knots keeps every `every`-th of them and every other end.
    #[test]
    fn grouped_columns_keep_every_other_end() {
        let joins: Vec<(f64, usize)> = (1..10).map(|i| (f64::from(i) / 10.0, 1)).collect();
        let ends = [0.0, 1.0, 0.35];
        assert_eq!(columns_of(&ends, &joins, 1).len(), 11);
        let cols = columns_of(&ends, &joins, 3);
        let at: Vec<f64> = cols.iter().map(|c| c.0).chain([1.0]).collect();
        assert_eq!(at, vec![0.0, 0.3, 0.35, 0.6, 0.9, 1.0]);
        assert_eq!(within(&joins, 0.3, 0.6), &joins[3..5]);
        assert!(within(&joins, 0.3, 0.4).is_empty());
    }

    /// A plane face of a block, and a polyline on it through `points` with the inner knots
    /// `inner` of `[0, 1]`, moved by `shift`: its edge, its pcurve through the plane's chart,
    /// and their range.
    fn moved_trim<'b>(
        b: &'b Brep,
        inner: &[f64],
        points: &[(f64, f64)],
        shift: scx_curve::ParamShift,
    ) -> (Face<'b>, Curve, Curve2, (f64, f64)) {
        use scx_curve::{Chart, ChartKind, OnChart, shifted_nurbs};
        use scx_num::extent1d::Extent1d;
        use scx_nurbs::NurbsCurve;
        let (face, _) = body_weights(b).into_iter().next().unwrap();
        let Surface::Plane(p) = face.surface() else {
            panic!("a block's face is a plane");
        };
        let chart = Chart::new(*p.frame(), Sense::Forward, ChartKind::Plane).unwrap();
        let at = |&(u, v): &(f64, f64)| {
            let q = p.point(Point2::new(u, v));
            [q.x, q.y, q.z]
        };
        let mut knots = vec![0.0, 0.0];
        knots.extend(inner);
        knots.extend([1.0, 1.0]);
        let knots = KnotVector::new(1, knots).unwrap();
        let c = NurbsCurve::new(knots, points.iter().map(at).collect(), None).unwrap();
        let edge = Curve::Nurbs(Arc::new(shifted_nurbs(&c, shift).unwrap()));
        let end = |q: Option<&(f64, f64)>| q.map(|&(u, v)| Point2::new(u, v)).unwrap();
        let line = [end(points.first()), end(points.last())];
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let on = OnChart::new(Curve::Nurbs(Arc::new(c)), chart, over, line).unwrap();
        let pcurve = Curve2::OnChart(Arc::new(on.reparametrized(shift).unwrap()));
        (face, edge, pcurve, (shift.apply(0.0), shift.apply(1.0)))
    }

    fn piece_of(c: &Curve2, (lo, hi): (f64, f64)) -> Piece<'_> {
        Piece {
            path: Path::Curve(c),
            lo,
            hi,
            sign: 1.0,
        }
    }

    fn strip_on<'x>(c: &'x Curve2, edge: &'x Curve, (lo, hi): (f64, f64)) -> Strip<'x> {
        Strip {
            pcurve: c,
            edge: Target::Curve(edge),
            lo,
            hi,
            reach: 1.0,
            sign: 1.0,
        }
    }

    fn one_face<'x>(face: Face<'x>, pieces: Vec<Piece<'x>>, strips: Vec<Strip<'x>>) -> Set<'x> {
        Set {
            faces: vec![FaceData {
                face,
                weight: 1.0,
                base: 0.0,
                pieces,
                strips,
                piece_joins: Vec::new(),
                strip_joins: Vec::new(),
                piece_corners: Vec::new(),
                strip_corners: Vec::new(),
                piece_brackets: Vec::new(),
            }],
            flux: Flux::z(-3.0),
            caps: Ivl::from(0.0),
            whole: Ivl::from(0.0),
            corners: 0.0,
            recharted: false,
        }
    }

    /// A strip beside its own piece, whose cells the start evaluates early, is charged what it
    /// is charged alone but for its column ends, which are its piece's: a series for each run
    /// about a moved pcurve's knots. Whatever the budget, no run is evaluated before it is paid.
    #[test]
    fn a_strip_beside_its_piece_is_charged_for_its_runs() {
        let b = block();
        let shift = scx_curve::ParamShift::try_affine(0.37, 0.3).unwrap();
        let points = [(0.1, 0.1), (0.3, 0.2), (0.9, 0.8)];
        let (face, edge, pcurve, over) = moved_trim(&b, &[0.4], &points, shift);
        let run = |piece: bool, strip: bool, limit: u64| {
            let pieces = piece.then(|| piece_of(&pcurve, over));
            let strips = strip.then(|| strip_on(&pcurve, &edge, over));
            let set = one_face(
                face,
                pieces.into_iter().collect(),
                strips.into_iter().collect(),
            );
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut e = unlaid(set, Meter::new(&mut budget, &stop));
            let done = lay(&mut e, Start::Spans);
            let runs = e.runs_read;
            (done, budget.used(), runs)
        };
        let used = |piece, strip| run(piece, strip, u64::MAX).1;
        let alone = used(false, true);
        // more than one series for a column
        assert!(alone > 2 * work(STRIP_ORDER), "{alone}");
        let both = used(true, true);
        assert_eq!(both, used(true, false) + alone - setup_work(1));
        for limit in 0..both {
            let (done, _, runs) = run(true, true, limit);
            assert!(matches!(done, Err(MassError::Exhausted { .. })), "{done:?}");
            assert!(runs as u64 * work(0) <= limit, "{runs} runs for {limit}");
        }
        // the last charge is a strip's, and its cell is not evaluated without it
        assert!(run(true, true, both - 1).2 < run(true, true, both).2);
    }

    /// A face of 4,096 pieces, their strips the other way round and half of them another
    /// curve's: each is looked at once, and the walk is paid for and can be stopped.
    #[test]
    fn a_large_split_face_is_paired_in_one_walk() {
        const N: usize = 4096;
        let b = block();
        let shift = scx_curve::ParamShift::NONE;
        let (face, edge, c, _) = moved_trim(&b, &[], &[(0.1, 0.1), (0.9, 0.8)], shift);
        let d = c.clone();
        let over = |i: usize| (i as f64 / N as f64, (i + 1) as f64 / N as f64);
        let pieces: Vec<Piece<'_>> = (0..N).map(|i| piece_of(&c, over(i))).collect();
        let strips: Vec<Strip<'_>> = (0..N)
            .rev()
            .map(|i| strip_on(if i % 2 == 0 { &c } else { &d }, &edge, over(i)))
            .collect();
        let mut looked = 0;
        let pairs = strip_of_piece(&pieces, &strips, || {
            looked += 1;
            Ok(())
        });
        let right = (0..N).map(|i| (i % 2 == 0).then(|| N - 1 - i));
        assert_eq!(pairs.unwrap(), right.collect::<Vec<_>>());
        assert_eq!(looked, 2 * N);
        // a stop seen on the way ends it there, among the strips or the pieces
        for last in [100, N + 100] {
            let mut looked = 0;
            let stopped = strip_of_piece(&pieces, &strips, || {
                looked += 1;
                if looked == last {
                    return Err(MassError::Cancelled);
                }
                Ok(())
            });
            assert!(matches!(stopped, Err(MassError::Cancelled)) && looked == last);
        }
        let set = one_face(face, pieces, strips);
        let prepare = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let x = prepared(&set.faces[0], &mut Meter::new(&mut budget, stop));
            (x.map(|x| x.pairs.len()), budget.used())
        };
        // a unit for 64 looks, one for each piece, and for each strip that has no piece
        let (all, used) = prepare(u64::MAX, &Stop::new());
        assert_eq!(
            (all.unwrap(), used),
            (N, (2 * N / PAIRS_A_UNIT + N + N / 2) as u64)
        );
        for limit in [0, 3, 200, used - 1] {
            let (short, used) = prepare(limit, &Stop::new());
            assert!(matches!(short, Err(MassError::Exhausted { .. })), "{limit}");
            assert_eq!(used, limit + 1);
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, used) = prepare(u64::MAX, &stop);
        assert!(matches!(stopped, Err(MassError::Cancelled)) && used == 0);
    }

    /// A moved trim of 4,096 spans cut into 256 pieces: each knot is read a few times in all,
    /// not once for each piece, and its strips read none again. A small budget, or a stop, ends
    /// the preparation.
    #[test]
    fn a_dense_moved_trim_is_read_once() {
        const N: usize = 4096;
        const CUTS: usize = 256;
        let b = block();
        let shift = scx_curve::ParamShift::try_affine(0.37, 0.3).unwrap();
        let at = |i: usize| i as f64 / N as f64;
        let inner: Vec<f64> = (1..N).map(at).collect();
        let points: Vec<(f64, f64)> = (0..=N)
            .map(|i| (0.1 + 0.8 * at(i), 0.2 + 0.1 * (i % 2) as f64))
            .collect();
        let (face, edge, pcurve, _) = moved_trim(&b, &inner, &points, shift);
        // cut between the knots
        let cut = |i: usize| match i {
            0 | CUTS => shift.apply((i / CUTS) as f64),
            _ => shift.apply((i as f64 + 0.03) / CUTS as f64),
        };
        let over = |i| (cut(i), cut(i + 1));
        let set = one_face(
            face,
            (0..CUTS).map(|i| piece_of(&pcurve, over(i))).collect(),
            (0..CUTS)
                .map(|i| strip_on(&pcurve, &edge, over(i)))
                .collect(),
        );
        // what the joins and the corners are read from: a few knots more than all, once
        let knots: usize = (0..CUTS)
            .map(|i| knots_of(&pcurve, cut(i), cut(i + 1)))
            .sum();
        assert!((N - 1..N + CUTS).contains(&knots), "{knots}");
        let on_edge: usize = (0..CUTS)
            .map(|i| edge_knots(&edge, cut(i), cut(i + 1)))
            .sum();
        assert_eq!(on_edge, N - 1);
        let prepare = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let x = prepared(&set.faces[0], &mut Meter::new(&mut budget, stop));
            (x, budget.used())
        };
        let (x, used) = prepare(u64::MAX, &Stop::new());
        let x = x.unwrap();
        // each piece's knots and its edge's, the strips' none again
        let pays = (CUTS + 2 * CUTS / PAIRS_A_UNIT) as u64;
        let most = pays + 2 * (N / 16) as u64;
        assert!((most - 2 * CUTS as u64..=most).contains(&used), "{used}");
        for (i, corners) in x.piece_corners.iter().enumerate() {
            let (lo, hi) = (cut(i), cut(i + 1));
            assert!(corners.within(lo, hi, 1) && corners.within(lo, hi, ORDER));
            // two a knot; the trim's own end is none
            let knots = N / CUTS - usize::from(i + 1 == CUTS);
            assert_eq!(x.pieces[i].1.len(), 2 * knots);
            assert!(Arc::ptr_eq(corners, &x.strip_corners[i]));
        }
        for limit in [0, 1, 50, 300, used - 1] {
            let (short, _) = prepare(limit, &Stop::new());
            assert!(matches!(short, Err(MassError::Exhausted { .. })), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, used) = prepare(u64::MAX, &stop);
        assert!(matches!(stopped, Err(MassError::Cancelled)) && used == 0);
    }

    /// A span across a trim's `C^1` joins (a quadratic's simple knots, its second
    /// derivative jumping) holds the cells between them, each enclosed to its full order
    /// (at the full order across the joins it would not); it is split at its middle join.
    #[test]
    fn a_cell_across_joins_holds_the_cells_between_them() {
        use crate::breaks::curve_joins;
        use scx_nurbs::{KnotVector, NurbsCurve};
        let b = block();
        // A face of constant `z`, clear of `z0`.
        let flux = Flux::z(-3.0);
        let face = body_weights(&b)
            .into_iter()
            .map(|(f, _)| f)
            .find(|f| {
                let s = f.surface();
                let at = |u, v| s.point(Point2::new(u, v)).z;
                let z = at(0.0, 0.0);
                (z - at(0.0, 1.0)).abs() < 1e-12 && (z - at(1.0, 0.0)).abs() < 1e-12
            })
            .unwrap();
        let mut knots = vec![0.0; 3];
        knots.extend((1..10).map(|i| f64::from(i) / 10.0));
        knots.extend([1.0; 3]);
        // `v` linear in `t` and `u` quadratic with a second derivative that jumps: on each
        // span the integrand's third derivative is zero, so a full order there is exact,
        // and across the joins it would be wrong.
        let points: Vec<[f64; 2]> = (0..12)
            .map(|i| {
                let g = 0.5 * (knots[i + 1] + knots[i + 2]);
                let bump = if i % 2 == 0 { 0.0 } else { 0.05 };
                [g * g + bump, 0.2 + 0.5 * g]
            })
            .collect();
        let c = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap(),
        ));
        let joins = curve_joins(&c, 0.0, 1.0);
        assert_eq!(joins.len(), 9);
        assert!(joins.iter().all(|j| j.1 == 1));
        let piece = Piece {
            path: Path::Curve(&c),
            lo: 0.0,
            hi: 1.0,
            sign: 1.0,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut e = Engine {
            set: Set {
                faces: vec![FaceData {
                    face,
                    weight: 1.0,
                    base: 0.0,
                    pieces: vec![piece],
                    strips: Vec::new(),
                    piece_joins: vec![joins.clone()],
                    strip_joins: Vec::new(),
                    piece_corners: Vec::new(),
                    strip_corners: Vec::new(),
                    piece_brackets: Vec::new(),
                }],
                flux,
                caps: Ivl::from(0.0),
                whole: Ivl::from(0.0),
                corners: 0.0,
                recharted: false,
            },
            meter: Meter::new(&mut budget, &stop),
            cells: Vec::new(),
            heap: BinaryHeap::new(),
            seq: 0,
            lo: 0.0,
            hi: 0.0,
            open: 0,
            drift: 0.0,
            stuck: 0.0,
            memo: Memo::new(),
            spans: BTreeMap::new(),
            #[cfg(test)]
            runs_read: 0,
        };
        let span = |t0: f64, t1: f64, order: usize| Cell {
            kind: Kind::Span {
                face: 0,
                piece: 0,
                a: End::Const(0.0),
                b: End::Curve,
                s0: 0.0,
                s1: 1.0,
                order,
            },
            t0,
            t1,
            depth: 0,
            value: Ivl::whole(),
            rem: 0.0,
            split_t: true,
        };
        let mut coarse = span(0.0, 1.0, FIRST_ORDER);
        e.evaluate(&mut coarse).unwrap();
        let mut fine = Ivl::from(0.0);
        let ends: Vec<f64> = [0.0]
            .into_iter()
            .chain(joins.iter().map(|j| j.0))
            .chain([1.0])
            .collect();
        for w in ends.windows(2) {
            for k in 0..16 {
                let at = |k: i32| w[0] + (w[1] - w[0]) * f64::from(k) / 16.0;
                let mut c = span(at(k), at(k + 1), ORDER);
                e.evaluate(&mut c).unwrap();
                fine = fine + c.value;
            }
        }
        assert!(fine.hi - fine.lo < 1e-9 && fine.mag() > 0.1, "{fine:?}");
        // One series per run between the joins: the coarse cell is as tight as the fine
        // ones it stands for, and they agree.
        let v = coarse.value;
        assert!(v.hi - v.lo < 1e-9, "{v:?}");
        assert!(v.lo <= fine.hi && fine.lo <= v.hi, "{v:?} {fine:?}");
        e.insert(coarse);
        assert!(e.refine(0).unwrap());
        assert_eq!((e.cells[0].t0, e.cells[0].t1), (0.0, 0.5));
        assert_eq!((e.cells[1].t0, e.cells[1].t1), (0.5, 1.0));
        // Between two constant ends the coarse cell follows the chord, one run in place of
        // ten, and holds what the runs between the joins sum to.
        let flat = |t0: f64, t1: f64| {
            let mut c = span(t0, t1, FIRST_ORDER);
            if let Kind::Span { b, .. } = &mut c.kind {
                *b = End::Const(0.5);
            }
            c
        };
        let mut chord = flat(0.0, 1.0);
        e.evaluate(&mut chord).unwrap();
        let mut runs = Ivl::from(0.0);
        for w in ends.windows(2) {
            let mut c = flat(w[0], w[1]);
            e.evaluate(&mut c).unwrap();
            runs = runs + c.value;
        }
        let v = chord.value;
        assert!(
            v.hi - v.lo < 1e-12 && runs.hi - runs.lo < 1e-12,
            "{v:?} {runs:?}"
        );
        assert!(
            v.lo <= runs.hi && runs.lo <= v.hi && v.mag() > 0.1,
            "{v:?} {runs:?}"
        );
    }

    #[test]
    fn a_spans_range_keeps_its_constant_end() {
        // The product form `a + [0, 1/2] (b - a)` rounds below `a`; the end stays put.
        let (a, b) = (Ivl::from(0.1), Ivl::new(0.7, 0.9));
        let r = span_range(a, b, 0.0, 0.5);
        assert_eq!(r.lo, 0.1);
        assert!(r.hi >= 0.5 && r.hi < 0.51, "{r:?}");
        assert_eq!(span_range(a, b, 0.5, 1.0).hi, 0.9);
        assert!((a + Ivl::new(0.0, 0.5) * (b - a)).lo < 0.1);
    }

    /// The moments of `dt^i` over `[-1, 2]` hold `(2^(i+1) - (-1)^(i+1)) / (i + 1)`, and
    /// those of `|dt|^i` `(2^(i+1) + 1) / (i + 1)`.
    #[test]
    fn moments_hold_their_closed_forms() {
        let (p, a) = moments(Ivl::from(-1.0), Ivl::from(2.0), 5);
        for i in 0..=5 {
            let k = (i + 1) as f64;
            let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
            let two = (0..=i).fold(1.0, |a, _| a * 2.0);
            let want = (two + sign) / k;
            let abs = (two + 1.0) / k;
            assert!(p[i].lo <= want && want <= p[i].hi, "{i}: {:?}", p[i]);
            assert!(a[i].lo <= abs && abs <= a[i].hi, "{i}: {:?}", a[i]);
        }
    }

    /// PF1020: a span a rounding wide (a quarter arc's parametrisation over a box a rounding
    /// past the quarter) has a formula of its inverse width's powers; over a cell that
    /// crosses its knot it is read on its own part of the cell alone, which stays bounded,
    /// where read over the whole cell it is some 1e13 wide.
    #[test]
    fn a_patch_is_read_over_its_own_part_of_a_cell() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let sliver = 3e-14;
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, sliver, sliver, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let xs = [0.0, 0.0, 1e-13, 0.5, 1.0];
        let pts: Vec<[f64; 3]> = xs
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, Net::new(5, 2, pts).unwrap(), None).unwrap(),
        ));
        let (u, v) = (Ivl::new(0.0, 0.5), Ivl::new(0.25, 0.75));
        let parts = patches(&s, u, v).unwrap();
        assert_eq!(parts.len(), 2);
        let (us, vs) = (Ser::<SMALL>::var_t(u, 1), Ser::var_s(v, 1));
        let x = |p: &Patch, clip: bool| {
            let (a, b) = if clip {
                p.clip(&us, &vs).unwrap()
            } else {
                (us, vs)
            };
            patch::eval(&s, &a, &b, p.near()).unwrap()[0].at(0, 0)
        };
        let sliver_part = parts.first().unwrap();
        assert!(x(sliver_part, false).hi > 1e12);
        for p in &parts {
            let got = x(p, true);
            assert!(-1e-12 <= got.lo && got.hi <= 0.5 + 1e-12, "{got:?}");
        }
        // a cell whose `u` misses a part reads none of it
        let right = Ser::<SMALL>::var_t(Ivl::new(0.25, 0.5), 1);
        assert!(sliver_part.clip(&right, &vs).is_none());
    }

    /// The pin's `short_side_length_uses_only_active_control_points` (#23718): a span
    /// 1e-6 long beside one reaching 400 away, polynomial and with uneven weights. A join
    /// along the short span's side is bounded near its own length, never by the far control
    /// point; one that crosses into the long span still holds its true length.
    #[test]
    fn a_short_sides_length_reads_only_its_own_span() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        for (w1, w2) in [(1.0, 1.0), (2.0, 0.001)] {
            let ku = KnotVector::new(1, vec![0.0, 0.0, 1e-6, 1.0, 1.0]).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let xs = [0.0, 1e-6, 400.0];
            let ws = [1.0, w1, w2];
            let pts: Vec<[f64; 3]> = xs
                .iter()
                .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
                .collect();
            let wts: Vec<f64> = ws.iter().flat_map(|&w| [w, w]).collect();
            let s = Surface::Nurbs(Arc::new(
                NurbsSurface::new(
                    ku,
                    kv,
                    Net::new(3, 2, pts).unwrap(),
                    Some(Net::new(3, 2, wts).unwrap()),
                )
                .unwrap(),
            ));
            let position = |t: f64| 1e-6 * t * w1 / (1.0 - t + t * w1);
            let exact = position(0.75) - position(0.25);
            for side in [0.0, 1.0] {
                let e = Point2::new(0.25e-6, side);
                let bound = image_length(&s, e, Vec2::new(0.5e-6, 0.0)).unwrap();
                assert!(
                    bound.hi >= exact && bound.hi <= 3e-6,
                    "{w1} {w2} side {side}: {bound:?}, exact {exact}"
                );
            }
            let crossed =
                image_length(&s, Point2::new(0.5e-6, 0.0), Vec2::new(0.5 - 0.5e-6, 0.0)).unwrap();
            let t = (0.5 - 1e-6) / (1.0 - 1e-6);
            let x = (1e-6 * w1 * (1.0 - t) + 400.0 * w2 * t) / (w1 * (1.0 - t) + w2 * t);
            assert!(crossed.hi >= x - position(0.5), "{w1} {w2}: {crossed:?}");
        }
    }

    /// A half cylinder of two rational quarter arcs (a `C0` knot between them), sheared so
    /// its `J` is no product of one-variable factors: every span's net range holds
    /// `(z0 - z) (x_u y_v - x_v y_u)` at sampled points (central differences); the knot's
    /// box meets both spans, and a box past the knots is not read.
    #[test]
    fn a_spans_net_range_holds_its_integrand() {
        use scx_nurbs::Approach;
        use scx_nurbs_surface::Net;
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let arc = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)];
        let mut pts = Vec::new();
        for &(x, z) in &arc {
            for v in [0.0, 1.0] {
                pts.push([x, 2.0 * v + 0.3 * x + 0.1 * z, z + 0.2 * v]);
            }
        }
        let wts = vec![1.0, 1.0, h, h, 1.0, 1.0, h, h, 1.0, 1.0];
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(
            ku,
            kv,
            Net::new(5, 2, pts).unwrap(),
            Some(Net::new(5, 2, wts).unwrap()),
        )
        .unwrap();
        let side = [Approach::Above; 2];
        let d = 1e-6;
        // The field along each axis: the points read in its turned frame.
        for (axis, (i, (lo, hi))) in scx_num::vector3d::Axis::ALL
            .into_iter()
            .flat_map(|a| [(2, (0.0, 0.5)), (4, (0.5, 1.0))].map(|x| (a, x)))
        {
            let flux = Flux { axis, at: 0.2 };
            let at = |u: f64, v: f64| flux.turn(n.point([u, v], side).unwrap());
            let g = span_g(&n, i, 1, flux).unwrap();
            let pad = 1e-6 * g.mag().max(1.0);
            for a in 1..8 {
                for b in 0..=8 {
                    let u = lo + (hi - lo) * f64::from(a) / 8.0;
                    let v = f64::from(b) / 8.0;
                    let (pu, mu) = (at(u + d, v), at(u - d, v));
                    let vp = (v + d).min(1.0);
                    let vm = (v - d).max(0.0);
                    let (pv, mv) = (at(u, vp), at(u, vm));
                    let su = [0, 1].map(|k| (pu[k] - mu[k]) / (2.0 * d));
                    let sv = [0, 1].map(|k| (pv[k] - mv[k]) / (vp - vm));
                    let want = (flux.at - at(u, v)[2]) * (su[0] * sv[1] - sv[0] * su[1]);
                    assert!(
                        g.lo - pad <= want && want <= g.hi + pad,
                        "{axis:?} span {i} at ({u}, {v}): {want} outside {g:?}"
                    );
                }
            }
        }
        let ku = n.knot_vector(ParamAxis::U);
        assert_eq!(spans_over(ku, Ivl::new(0.49, 0.51)), Some(vec![2, 4]));
        assert_eq!(spans_over(ku, Ivl::new(0.5, 0.5)), Some(vec![2, 4]));
        assert_eq!(spans_over(ku, Ivl::new(0.1, 0.2)), Some(vec![2]));
        assert_eq!(spans_over(ku, Ivl::new(0.9, 1.0 + 1e-12)), None);
        let flux = Flux::z(0.2);
        let both = net_range(
            &n,
            Ivl::new(0.49, 0.51),
            Ivl::new(0.0, 1.0),
            MAX_PATCHES,
            |i, j| span_g(&n, i, j, flux),
        )
        .unwrap();
        let one = span_g(&n, 2, 1, flux)
            .unwrap()
            .hull(span_g(&n, 4, 1, flux).unwrap());
        assert_eq!((both.lo, both.hi), (one.lo, one.hi));
    }
}
