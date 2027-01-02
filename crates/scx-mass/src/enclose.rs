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
use std::convert::Infallible;
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Loop, RegionId, Shell, ShellId,
    UseGeom,
};
use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::key_bits;
use scx_num::ring::Ring;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::closure::PoleBox;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{NetProof, Surface};

use crate::breaks::{
    Corners, Dir, Extent, Lines, POLL, SpanAt, axis_of, base_v, between, bracket, control_range,
    crossings, cuts, edge_joins, edge_knots, in_order, inner_lines_within, knots_of, line_hits,
    looked_at, lost_spans_within, places, spline_knots, sure_breaks, sure_joins, surface_breaks,
    untold,
};
use crate::closed;
use crate::error::{MassDefect, MassError, MassRefusal, MassUnsupported};
use crate::face::{self as face_mass, fail};
use crate::flux::Flux;
use crate::integrand::Set as Integral;
use crate::kronrod::Meter;
use crate::patch::{self, P3, PatchFail};
use crate::sign_memo;
use crate::tseries::{LEN, SMALL, SMALL_TOP, Ser, len};
use crate::{rechart, screwed};

/// The order a cell starts at.
const FIRST_ORDER: usize = 3;
/// The order a cell is raised to when it is the widest and its remainder dominates.
pub const ORDER: usize = 8;
/// The order of a strip's bound.
const STRIP_ORDER: usize = 4;
// A strip evaluates in the small capacity.
const _: () = assert!(STRIP_ORDER <= SMALL_TOP);
/// The cells an enclosure may hold before it settles. A sign still open there may go on to
/// [`sign_cap`].
pub const CELL_BUDGET: usize = 1 << 17;
/// A cell split this often whose halves along `t` are together over [`STUCK`] of its width is
/// stuck where its trim runs along a line ([`Engine::on_a_line`]): the split made little progress.
/// It proves nothing of the next one.
const STUCK_DEPTH: u32 = 6;
/// See [`STUCK_DEPTH`].
const STUCK: f64 = 0.9;
/// The part of the stuck cells' width that the rest may be where a width is given up
/// ([`Engine::floored`]).
const FLOOR_REST: f64 = 0.125;
/// How many times the cells of its start a sign still open at [`CELL_BUDGET`] may hold. A
/// thread's start and its sign both take cells by the turn, about twice as many for the sign, so
/// past some 160 turns a fixed number ran out with the sign open (#739).
/// perf: only a sign refused at [`CELL_BUDGET`] before goes on, with at most [`SIGN_EXTRA`]
/// cells more than its start.
const SIGN_GROWTH: usize = 4;
/// The most cells a sign may add to its start past [`CELL_BUDGET`], whatever its size: at 144
/// bytes a cell with its heap entry, 302 MB of them, beside what a step or a move of an array
/// takes for a while. A thread of 1500 turns, the longest that is made,
/// starts with 644,454 cells and may add 1,933,362.
const SIGN_EXTRA: usize = 1 << 21;
/// The splits a cell may take.
const MAX_DEPTH: u32 = 60;
/// The parts of a face's lines whose slips [`seams`] bounds one by one at most, a million: the work
/// of some seconds, for a net of a thousand lines each way.
const MAX_SEAM_PARTS: usize = 1 << 20;
/// The patches a cell over a break line may meet before it is enclosed as the whole line.
pub(crate) const MAX_PATCHES: usize = 64;
/// The samples a piece is read at to find its crossings of the break lines.
const SAMPLES: u32 = 16;

/// Why an enclosure stopped refining.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Settle {
    /// It is as narrow as asked (or its sign is decided).
    Reached,
    /// It holds as many cells as it may ([`CELL_BUDGET`]), or a sign that went on past them
    /// ended there: decided, or with no room for more.
    CellCap,
    /// No cell can be split further, or, for a width, most of what is left seems to be in
    /// cells that cannot: the arithmetic's floor. It tells of the width alone: the range
    /// holds the volume as any other does, and no sign is decided by it. A slit in a face, along
    /// the cut of a closed net whose ends are apart, is as wide in any number of cells.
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

/// The exact value of `u` and of `v` where a path holds it constant and that is known.
type Held = [Option<f64>; 2];

impl Path<'_> {
    /// How many control points [`Path::held`] may look at.
    fn points(&self) -> usize {
        match self {
            Path::Curve(Curve2::Nurbs(n)) if n.weights().is_none() => n.points().len(),
            _ => 0,
        }
    }

    /// Each coordinate that the path holds constant: a line or join along the other
    /// coordinate, an angle line at rate zero, a spline whose control points all have it. (A
    /// spline's derivative there, zero but for its rounding, is times the integrand of a steep
    /// span wider than any split narrows.) It looks at a spline's control points
    /// ([`Path::points`]): once a curve, paid before.
    fn held(&self) -> Held {
        let straight =
            |p: Point2, d: Vec2| [(d.x == 0.0).then_some(p.x), (d.y == 0.0).then_some(p.y)];
        match self {
            Path::Segment { a, d } => straight(*a, *d),
            Path::Curve(Curve2::Line(l)) => straight(l.origin(), l.direction()),
            Path::Curve(Curve2::AngleLine(a)) => {
                let other = (a.rate() == 0.0).then_some(a.other());
                match a.axis() {
                    AngleAxis::U => [None, other],
                    AngleAxis::V => [other, None],
                }
            }
            // A rational one's points may be its homogeneous ones divided, and so rounded.
            Path::Curve(Curve2::Nurbs(n)) if n.weights().is_none() => {
                let Some(&first) = n.points().first() else {
                    return [None; 2];
                };
                let mut held = first.map(Some);
                for p in n.points() {
                    looked_at(1);
                    for (h, x) in held.iter_mut().zip(p) {
                        *h = h.filter(|h| h == x);
                    }
                    if held == [None; 2] {
                        break;
                    }
                }
                held
            }
            Path::Curve(_) => [None; 2],
        }
    }
}

/// A piece of a face's boundary over `[lo, hi]`, counted with `sign`.
#[derive(Clone, Copy)]
struct Piece<'a> {
    path: Path<'a>,
    /// What each coordinate is held at ([`Path::held`]), read once a curve.
    held: Held,
    lo: f64,
    hi: f64,
    sign: f64,
}

impl Piece<'_> {
    /// The straight path from `a` by `d`, counted once.
    fn segment(a: Point2, d: Vec2) -> Self {
        let path = Path::Segment { a, d };
        Self {
            path,
            held: path.held(),
            lo: 0.0,
            hi: 1.0,
            sign: 1.0,
        }
    }

    fn point(&self, t: f64) -> Point2 {
        match self.path {
            Path::Curve(c) => c.point(t),
            Path::Segment { a, d } => a + d * t,
        }
    }

    /// The exact value of coordinate `k` (`0` for `u`, `1` for `v`) when the path holds it
    /// constant ([`Path::held`]).
    fn level(&self, k: usize) -> Option<f64> {
        self.held.get(k).copied().flatten()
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
    /// Its pcurve's ([`Path::held`]).
    held: Held,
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
        (
            if mono_u { met(u, a[0].hull(b[0])) } else { u },
            if mono_v { met(v, a[1].hull(b[1])) } else { v },
        )
    }
}

/// `x` met with `by`, another range of the same values.
fn met(x: Ivl, by: Ivl) -> Ivl {
    let (lo, hi) = (x.lo.max(by.lo), x.hi.min(by.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { x }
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
    slits: Slits,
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
    /// Whether little progress was seen on it: the last split along `t` left it about as wide, or
    /// it refines no further and may hold a corner at no float ([`Corners`]). A higher order or a
    /// split along `s` keeps the mark only where it made little progress too. See
    /// [`Engine::floored`].
    stuck: bool,
}

/// Whether the cells `to`, which take the place of `from`, are together about as wide
/// ([`STUCK`]).
fn little_progress(from: &Cell, to: &[Cell]) -> bool {
    let width = |c: &Cell| c.value.hi - c.value.lo;
    width(from).is_finite() && to.iter().map(width).sum::<f64>() > STUCK * width(from)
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
/// chart's inverse, near the chart's pole, encloses only in pieces), to `depth` halvings. A
/// thread's edge takes the [`whole_turn`] at its heights and is not halved.
///
/// `poles` are those of the surface, kept for the next strip of the face, and `pay` is asked at each
/// piece and before the poles are read: its error ends the search and is no missing box.
fn strip_box<P: FnMut(u64) -> Result<(), MassError>>(
    surface: &Surface,
    curve: &Curve2,
    over: (f64, f64),
    depth: u32,
    poles: &mut Poles,
    mut pay: P,
) -> Result<Option<Extent3d>, MassError> {
    let mut left = SPLIT_BUDGET;
    strip_box_within(surface, curve, over, (depth, &mut left), poles, &mut pay)
}

/// [`strip_box`], to `depth` halvings and at most `left` in all.
fn strip_box_within<P: FnMut(u64) -> Result<(), MassError>>(
    surface: &Surface,
    curve: &Curve2,
    (lo, hi): (f64, f64),
    (depth, left): (u32, &mut u32),
    poles: &mut Poles,
    pay: &mut P,
) -> Result<Option<Extent3d>, MassError> {
    pay(0)?;
    let trim = curve.enclose_over(lo, hi);
    let uv = Extent2d::from_bounds(trim.x.lo, trim.y.lo, trim.x.hi, trim.y.hi)
        .or_else(|| whole_turn(surface, curve, (lo, hi), trim.y));
    if let Some(uv) = uv
        && let Some(on) = surface.box_over(within_ends(surface, uv))
        && let Some(whole) = with_past_ends(surface, uv, on, poles, pay)?
    {
        return Ok(Some(whole));
    }
    let mid = 0.5 * (lo + hi);
    if depth == 0 || *left == 0 || !(lo < mid && mid < hi) {
        return Ok(None);
    }
    *left -= 1;
    let mut out = None::<Extent3d>;
    for half in [(lo, mid), (mid, hi)] {
        let b = strip_box_within(surface, curve, half, (depth - 1, &mut *left), poles, pay)?;
        let Some(b) = b else {
            return Ok(None);
        };
        out = Some(out.map_or(b, |a| a.union(b)));
    }
    Ok(out)
}

/// One turn of a cylinder or cone at the heights `v`, for a pcurve on its chart that winds round it
/// more than once over `[lo, hi]` and whose angle has no range (#739). It holds the surface over the
/// pcurve: `S(u, v)` has the period in `u` at every `v`, past a cone's tip too, so whichever copy the
/// angle is lifted to, and wherever the seam lies, its point is on this turn. Nothing is asked of the
/// angle. The heights are enclosed apart from it, as the chart reads them along its axis alone.
///
/// Up to a turn and a half the span is halved instead ([`strip_box`]): the pieces' box is narrower
/// where they leave part of the turn out (half a side at half a turn), and at most six pieces do.
/// Past a turn both go all the way round, and the pieces only grow in number, four a turn. The
/// limit lies clear of one turn, so that a closed edge's rounding doesn't choose.
///
/// On other surfaces the angle may bear on the height (a ball's near its pole), and a plane has no
/// turn.
fn whole_turn(surface: &Surface, curve: &Curve2, (lo, hi): (f64, f64), v: Ivl) -> Option<Extent2d> {
    if !matches!(curve, Curve2::OnChart(_))
        || !matches!(surface, Surface::Cylinder(_) | Surface::Cone(_))
    {
        return None;
    }
    let period = surface.domain().u.period()?;
    let round = (curve.point(hi).x - curve.point(lo).x).abs();
    (round > 1.5 * period)
        .then(|| Extent2d::from_bounds(0.0, v.lo, period, v.hi))
        .flatten()
}

/// `uv` cut to the ends of each bounded direction of `surface`'s domain: a trim lies on the
/// surface, so its enclosure's rounding past an end it runs along (a net's knots end at
/// exactly `0` and `1`) is not part of it, and a box over the domain is one the surface
/// can enclose. The same rounding past the cut of a closed net is taken off. A box that does
/// not meet the domain, and an open direction or an analytic kind's turn, are left as they are.
///
/// Past the cut of a closed net the box stays as it is given, however little: a box that says how
/// far a path may reach ([`crate::closure::area_off`], [`Strip::reach`]) must not end before it
/// does, and the cut's rounding is a length of the surface where the knots lie far out.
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

/// `on`, a box of `s` over [`within_ends`] of `uv`, with the net over the parts of `uv` past its open
/// ends, which that cuts off: a trim may pass an end, by a tolerance or between two samples of it, and the net runs on there by
/// its end span's formula, however steep. For another surface `on` as it is. `None` where such a part
/// cannot be enclosed.
///
/// The box of a part on more patches than [`formula_box`] reads, as along a side of a net of
/// thousands of spans, is that of all the net's `poles`; `pay`'s error is that of reading them.
fn with_past_ends(
    s: &Surface,
    uv: Extent2d,
    on: Extent3d,
    poles: &mut Poles,
    pay: &mut impl FnMut(u64) -> Result<(), MassError>,
) -> Result<Option<Extent3d>, MassError> {
    if s.net().is_none() {
        return Ok(Some(on));
    }
    let d = s.domain();
    let (u, v) = (
        Ivl::new(uv.min().x, uv.max().x),
        Ivl::new(uv.min().y, uv.max().y),
    );
    let past = |d: ParamDomain, x: Ivl| match d {
        ParamDomain::Bounded(e) => [(x.lo, x.hi.min(e.min())), (x.lo.max(e.max()), x.hi)],
        _ => [(0.0, 0.0); 2],
    };
    let mut out = on;
    let parts =
        (past(d.u, u).map(|x| (x, true)).into_iter()).chain(past(d.v, v).map(|x| (x, false)));
    for ((lo, hi), along_u) in parts {
        if lo < hi {
            let x = Ivl::new(lo, hi);
            let [u, v] = if along_u { [x, v] } else { [u, x] };
            let there = match formula_box(s, [u, v]) {
                None => poles.over(s, [u, v], pay)?,
                there => there,
            };
            let Some(there) = there else {
                return Ok(None);
            };
            out = out.union(there);
        }
    }
    Ok(Some(out))
}

/// The box of all the poles of a face's net ([`NurbsSurface::pole_box`]): read when the first strip
/// asks for it, and once, whatever comes of it. Widening it for a range reads no pole again.
#[derive(Default)]
enum Poles {
    #[default]
    Unread,
    /// `None` where the net has no such box.
    Read(Option<PoleBox>),
}

impl Poles {
    /// A box holding the net `s` over `[u] x [v]`, past an open end too. `pay` is asked before each
    /// block of the poles is read. `None` where the weights leave no bound.
    fn over(
        &mut self,
        s: &Surface,
        [u, v]: [Ivl; 2],
        pay: &mut impl FnMut(u64) -> Result<(), MassError>,
    ) -> Result<Option<Extent3d>, MassError> {
        let Some(n) = s.net() else {
            return Ok(None);
        };
        let poles = match *self {
            Self::Read(poles) => poles,
            Self::Unread => {
                let poles = n.pole_box(|numbers| pay(walked(numbers)))?;
                *self = Self::Read(poles);
                poles
            }
        };
        Ok(poles
            .and_then(|poles| n.box_past(&poles, (u.lo, u.hi), (v.lo, v.hi)))
            .and_then(|[a, b]| Extent3d::from_corners(a, b)))
    }
}

/// A box holding a net over `[u] x [v]`, by the formula of each patch it meets, continued past an
/// open end as the net is. `None` where that has no bound.
fn formula_box(s: &Surface, [u, v]: [Ivl; 2]) -> Option<Extent3d> {
    let mut out = None::<Extent3d>;
    for q in patches(s, u, v)? {
        let (x, y) = (Ser::<SMALL>::constant(q.u, 0), Ser::constant(q.v, 0));
        let [x, y, z] = patch::eval(s, &x, &y, q.near()).ok()?.map(|c| c.at(0, 0));
        if !(x.is_finite() && y.is_finite() && z.is_finite()) {
            return None;
        }
        let b =
            Extent3d::from_corners(Point3::new(x.lo, y.lo, z.lo), Point3::new(x.hi, y.hi, z.hi))?;
        out = Some(out.map_or(b, |a| a.union(b)));
    }
    out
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
    // Lines that cannot be told split nothing: the one span is then found to cross them.
    let lines = column_range(base, v).and_then(|(lo, hi)| rough(s, Dir::V, lo, hi));
    Spans::new(base, lines.unwrap_or_default(), level).collect()
}

/// Where the lines of a column from `base` to a piece ranging over `v` lie; none where the
/// range crosses the base.
fn column_range(base: f64, v: Ivl) -> Option<(f64, f64)> {
    if v.lo >= base {
        Some((base, f64::next_up(v.lo)))
    } else if v.hi <= base {
        Some((f64::next_down(v.hi), base))
    } else {
        None
    }
}

/// The spans of [`column_spans`], one after the other, from the lines it has.
#[derive(Default)]
struct Spans {
    /// Where the next span starts; none past the last.
    from: Option<End>,
    lines: std::vec::IntoIter<f64>,
    level: Option<f64>,
}

impl Spans {
    /// The spans from `base` over `lines`, given in increasing order, to the piece.
    fn new(base: f64, mut lines: Vec<f64>, level: Option<f64>) -> Self {
        if lines.first().is_some_and(|&l| l < base) {
            lines.reverse();
        }
        Self {
            from: Some(End::Const(base)),
            lines: lines.into_iter(),
            level,
        }
    }

    /// Whether the piece is held at `end`: no span lies between.
    fn empty(end: End, level: Option<f64>) -> bool {
        matches!((end, level), (End::Const(x), Some(l)) if x == l)
    }

    /// How many are left.
    fn left(&self) -> usize {
        let last = self.lines.as_slice().last().map(|&l| End::Const(l));
        self.from.map_or(0, |from| {
            let held = Self::empty(last.unwrap_or(from), self.level);
            self.lines.len() + usize::from(!held)
        })
    }
}

impl Iterator for Spans {
    type Item = (End, End);

    fn next(&mut self) -> Option<Self::Item> {
        let from = self.from.take()?;
        if let Some(l) = self.lines.next() {
            self.from = Some(End::Const(l));
            return Some((from, End::Const(l)));
        }
        (!Self::empty(from, self.level)).then_some((from, End::Curve))
    }
}

/// What refining a cell past [`CELL_BUDGET`] lays, found and given room beforehand
/// ([`Engine::room_for`]): a column's spans, and an empty vector that holds their cells.
#[derive(Default)]
struct Room {
    spans: Spans,
    cells: Vec<Cell>,
}

/// The lines across which `s` may not be smooth, strictly inside `(lo, hi)`: an analytic
/// kind's arc joins (its uv is the rational quarter arcs', C1 at a join: each arc's formula
/// continued past its end is the circle at other angles) and a NURBS surface's inner knots.
/// A NURBS surface's end knots are not lines: its end span's formula continued past the
/// domain's edge is as smooth as inside it, and a face reaching that edge has every cell's
/// rounded range straddle it, so counting it would leave those cells unbounded. A closed
/// net's cuts are, however little a box runs past one: past it lies the next copy's first
/// span, not the end span continued (coil-sign-2, issue #953). A closed net's other copies have
/// the same inner knots, a whole period over (PF826): a box on one is cut there as on the net's
/// own. `None` where the lines cannot all be told, which does not say that none is crossed.
fn rough(s: &Surface, dir: Dir, lo: f64, hi: f64) -> Option<Vec<f64>> {
    sure_breaks(s, dir, (lo, hi), Lines::Inner, usize::MAX)
}

/// [`rough`] along `u`, for tests elsewhere in the crate.
#[cfg(test)]
pub(crate) fn rough_lines(s: &Surface, lo: f64, hi: f64) -> Vec<f64> {
    rough(s, Dir::U, lo, hi).unwrap()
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
    // perf: a cell looks at the knots in its range alone, not at all of a long net's.
    let near = between(knots, 0.0, (x.lo, x.hi));
    near.chunk_by(|a, b| a == b)
        .any(|run| run.len() > kv.degree() && run.first().is_some_and(|&k| first < k && k < last))
}

/// Every patch a box `[u] x [v]` meets, as its part of the box: `[u] x [v]` cut at the lines
/// across which `s` may not be smooth ([`rough`]). `None` when it meets more than
/// [`MAX_PATCHES`], is not finite, or has lines that cannot all be told. Each part is read by its own patch's formula alone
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
        // perf: more lines than parts are not walked.
        let lines = sure_breaks(s, dir, (x.lo, x.hi), Lines::Inner, MAX_PATCHES)?;
        if lines.len() >= MAX_PATCHES {
            return None;
        }
        ends.extend(lines);
        ends.push(x.hi);
        let part = |w: &[f64]| match *w {
            [a, b] => Some(Ivl::new(a, b)),
            _ => None,
        };
        Some(ends.windows(2).filter_map(part).collect::<Vec<Ivl>>())
    };
    let (us, vs) = (parts(Dir::U, u)?, parts(Dir::V, v)?);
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
    /// The point its formula is taken about: the middle, or the low end where the middle
    /// rounds onto the high one, a line that the next patch holds.
    fn near(&self) -> Point2 {
        let middle = |x: Ivl| {
            let m = x.lo + (x.hi - x.lo) / 2.0;
            if m < x.hi { m } else { x.lo }
        };
        Point2::new(middle(self.u), middle(self.v))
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

/// Whether a line across which `s` may not be smooth lies strictly inside `x`, or may.
fn crosses(s: &Surface, dir: Dir, x: Ivl) -> bool {
    // perf: one line tells.
    !x.is_finite()
        || sure_breaks(s, dir, (x.lo, x.hi), Lines::Inner, 0).is_none_or(|lines| !lines.is_empty())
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

/// A loop's pcurve uses (`LoopUse`), what their curves hold constant not yet read.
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
                held: [None; 2],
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
///
/// A use's control points and the surface's knots, which its ends are found among, are paid
/// before they are read. `poles` are the face's, for all its loops.
fn walk_loop<'a>(
    face: Face<'a>,
    lp: Loop<'a>,
    flux: Flux,
    (slits, poles): (&Slits, &mut Poles),
    mut caps: Ivl,
    meter: &mut Meter<'_>,
) -> Result<Walked<'a>, MassError> {
    if let Some((a, d)) = crate::face::pole_turn(face, lp) {
        // The entire parallel maps to a point, so no gap strip or cap.
        return Ok(Walked {
            pieces: vec![Piece::segment(a, d)],
            strips: Vec::new(),
            caps,
            wind_u: d.x,
        });
    }
    let id = face.id();
    let surface = face.surface();
    let periods = face_periods(face);
    let mut uses = loop_uses(lp);
    let lines = surface_knots(surface);
    for (p, ..) in &mut uses {
        let work = walked(p.path.points().saturating_add(lines));
        meter.charge(work).map_err(|x| fail(Entity::from(id), x))?;
        p.held = p.path.held();
    }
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
        let over = (a.0.lo, a.0.hi);
        let sbox = strip_box(surface, curve, over, SPLITS, poles, lines_paid(face, meter))?
            .ok_or_else(|| no_box(Entity::from(id)))?;
        let mut reach = reach(&sbox.union(ebox), flux);
        if slits.beside != 0.0 {
            reach = up(reach + slits.beside);
        }
        strips.push(Strip {
            pcurve: curve,
            held: a.0.held,
            edge: a.1,
            lo: a.0.lo,
            hi: a.0.hi,
            reach,
            sign: a.0.sign,
        });
    }
    let joins = loop_joins(&uses, periods);
    let mut pieces = Vec::with_capacity(2 * uses.len());
    for (i, (a, &(e, d))) in uses.iter().zip(&joins).enumerate() {
        let b = uses.get((i + 1) % uses.len()).unwrap_or(a);
        pieces.push(a.0);
        if d.x != 0.0 {
            pieces.push(Piece::segment(e, d));
        }
        // The corner's cap: from S at a's end along the join to S at b's start, to the
        // edges' ends and the vertex between them.
        caps = caps
            + cap_area(
                gap_at(face, slits, &a.0, (a.1, a.3), a.5, meter)?
                    + gap_at(face, slits, &b.0, (b.1, b.2), b.4, meter)?
                    + join_length(face, slits, e, d, meter)?,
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
fn walk<'a>(
    face: Face<'a>,
    flux: Flux,
    slits: &Slits,
    meter: &mut Meter<'_>,
) -> Result<(Vec<Piece<'a>>, Vec<Strip<'a>>, Ivl), MassError> {
    let mut pieces = Vec::new();
    let mut strips = Vec::new();
    let mut caps = Ivl::from(0.0);
    let mut net_u = 0.0;
    let mut poles = Poles::default();
    for lp in face.loops() {
        let w = walk_loop(face, lp, flux, (slits, &mut poles), caps, meter)?;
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
    slits: &Slits,
    p: &Piece<'_>,
    (target, t): (Target<'_>, f64),
    vertex: Point3,
    meter: &mut Meter<'_>,
) -> Result<Ivl, MassError> {
    let q = p.coeffs(Ivl::from(t), 0);
    let Some(&at) = q.first() else {
        return Ok(Ivl::whole());
    };
    let (s, [u, v]) = (face.surface(), slits.read(at));
    let Some(parts) = patches(s, u, v) else {
        return Ok(Ivl::whole());
    };
    let c = target_at(target, Ivl::from(t), 0);
    let first = |x: &Vec<[Ivl; 3]>| x.first().copied().unwrap_or([Ivl::whole(); 3]);
    let c0 = first(&c);
    let mut far = Ivl::from(0.0);
    for q in &parts {
        let (u, v) = (Ser::<SMALL>::constant(q.u, 0), Ser::constant(q.v, 0));
        let at = eval(face, &u, &v, q.near())?;
        let d = [0, 1, 2].map(|k| {
            at.get(k).map_or(Ivl::whole(), |x| x.at(0, 0))
                - c0.get(k).copied().unwrap_or(Ivl::whole())
        });
        far = far.hull(norm(d));
    }
    let w = [vertex.x, vertex.y, vertex.z];
    let e = [0, 1, 2].map(|k| {
        c0.get(k).copied().unwrap_or(Ivl::whole()) - Ivl::from(w.get(k).copied().unwrap_or(0.0))
    });
    // On a line whose sides are apart, `parts` may have one of them alone.
    let apart = slits.met(s, [u, v], &mut lines_paid(face, meter))?;
    if apart == [0.0; 2] {
        return Ok(end_gap(far.hi, parts.len() == 1, norm(e)));
    }
    let far = far + Ivl::from(apart[0]) + Ivl::from(apart[1]);
    Ok(end_gap(far.hi, false, norm(e)))
}

/// The way from the surface to the edge, `far` at most, and by `rest` to the vertex. An end on a
/// line (not `one` patch) may be on either side, and what the two are apart, by way of the edge,
/// is a part of the corner too.
fn end_gap(far: f64, one: bool, rest: Ivl) -> Ivl {
    let sides = if one { 1.0 } else { 2.0 };
    Ivl::from(far) * Ivl::from(sides) + rest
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
fn join_length(
    face: Face<'_>,
    slits: &Slits,
    e: Point2,
    d: Vec2,
    meter: &mut Meter<'_>,
) -> Result<Ivl, MassError> {
    let length = image_length(face.surface(), slits, e, d, &mut lines_paid(face, meter))?;
    length.map_err(|e| match e {
        PatchFail::Kind => MassError::Unsupported(MassUnsupported::NoSeries { face: face.id() }),
        PatchFail::Table => MassError::Defect(MassDefect::IntegrandNotFinite {
            at: Entity::from(face.id()),
        }),
    })
}

/// A bound on the length of the image by `s` of the uv segment from `e` by `d`: the
/// surface's speeds along `u` and `v` hulled over each patch the segment's box meets, read
/// on that patch's part of the box alone, so a long span beside a short one never enters
/// the short one's bound (the pin's #23718, `side_speed_bound` on the active spans). A line on
/// its way adds what the line's two sides are apart ([`Slits`]); `pay` is asked as [`Slits::met`]
/// does.
fn image_length<E>(
    s: &Surface,
    slits: &Slits,
    e: Point2,
    d: Vec2,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Result<Ivl, PatchFail>, E> {
    if d.x == 0.0 && d.y == 0.0 {
        return Ok(Ok(Ivl::from(0.0)));
    }
    let [u, v] = slits.read([
        Ivl::from(e.x).hull(Ivl::from(e.x) + Ivl::from(d.x)),
        Ivl::from(e.y).hull(Ivl::from(e.y) + Ivl::from(d.y)),
    ]);
    let Some(near) = patches(s, u, v) else {
        return Ok(Ok(Ivl::whole()));
    };
    let (mut su, mut sv) = (Ivl::from(0.0), Ivl::from(0.0));
    let (us, vs) = (Ser::<SMALL>::var_t(u, 1), Ser::var_s(v, 1));
    for n in near {
        let Some((us, vs)) = n.clip(&us, &vs) else {
            continue;
        };
        let p = match patch::eval(s, &us, &vs, n.near()) {
            Ok(p) => p,
            Err(e) => return Ok(Err(e)),
        };
        su = su.hull(norm(p.map(|c| c.at(1, 0))));
        sv = sv.hull(norm(p.map(|c| c.at(0, 1))));
    }
    let way = mag(su) * mag(Ivl::from(d.x)) + mag(sv) * mag(Ivl::from(d.y));
    Ok(Ok(match slits.met(s, [u, v], pay)? {
        [0.0, 0.0] => way,
        [a, b] => way + Ivl::from(a) + Ivl::from(b),
    }))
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

/// The work of a walk over `n` numbers, a comparison or two each: few are none.
pub(crate) fn walked(n: usize) -> u64 {
    n as u64 / 16
}

/// How many knots a net has, along both directions; none for another surface.
fn surface_knots(s: &Surface) -> usize {
    s.net().map_or(0, |n| {
        n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len()
    })
}

struct Engine<'a, 'm> {
    set: Set<'a>,
    meter: Meter<'m>,
    cells: Vec<Cell>,
    /// The most cells it may hold once it goes on past [`CELL_BUDGET`].
    cap: usize,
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
    /// The curves' recent coefficient sets.
    memo: Memo<'a>,
    /// Each face's knot spans' ranges of `(z0 - z) J` read so far ([`span_g`]), by face and
    /// span: a bracketed cell's parts read them at every split.
    spans: BTreeMap<(usize, usize, usize), Option<Ivl>>,
    /// The width asked for, where one is, and how much each end of the enclosure is moved out by
    /// after the cells ([`net_pad`]).
    asked: Option<(f64, f64)>,
    /// The strips' runs evaluated.
    #[cfg(test)]
    runs_read: usize,
}

impl<'a> Engine<'a, '_> {
    fn charge(&mut self, face: usize, n: usize) -> Result<(), MassError> {
        self.pay(face, work(n))
    }

    /// Charges `work` units, the stop flag looked at first.
    fn pay(&mut self, face: usize, work: u64) -> Result<(), MassError> {
        let at = self.set.faces.get(face).map_or_else(
            || Entity::from(RegionId::OUTSIDE),
            |f| Entity::from(f.face.id()),
        );
        self.meter.charge(work).map_err(|f| fail(at, f))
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
        for c in self.column_cells((face, piece), (t0, t1), depth)? {
            self.insert(c);
        }
        Ok(())
    }

    /// A piece's column over `[t0, t1]`: its base, its range of `v` and the `v` it is held at.
    /// None where it is flat.
    fn column_at(
        &mut self,
        (face, piece): (usize, usize),
        (t0, t1): (f64, f64),
    ) -> Option<(&'a Surface, f64, Ivl, Option<f64>)> {
        let f = self.set.faces.get(face)?;
        let p = f.pieces.get(piece).copied()?;
        let (_, v, flat) = self.memo.ranges(&p, t0, t1);
        (!flat).then(|| (f.face.surface(), f.base, v, p.level(1)))
    }

    /// The span cells of a piece's column over `[t0, t1]`, evaluated, in order
    /// ([`Engine::column`]).
    fn column_cells(
        &mut self,
        at: (usize, usize),
        t: (f64, f64),
        depth: u32,
    ) -> Result<Vec<Cell>, MassError> {
        let spans = self
            .column_at(at, t)
            .map_or_else(Vec::new, |(s, base, v, level)| {
                column_spans(s, base, v, level)
            });
        let out = Vec::with_capacity(spans.len());
        self.lay(at, t, depth, spans, out)
    }

    /// The cells of `spans` of a piece's column over `[t0, t1]`, evaluated, put into `out`.
    fn lay(
        &mut self,
        (face, piece): (usize, usize),
        (t0, t1): (f64, f64),
        depth: u32,
        spans: impl IntoIterator<Item = (End, End)>,
        mut out: Vec<Cell>,
    ) -> Result<Vec<Cell>, MassError> {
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
                stuck: false,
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
                    stuck: false,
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
            stuck: false,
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
            if let Path::Curve(c) = p.path {
                self.pay(face, walked(spline_knots(c, t0, t1)))?;
            }
            let (mut ut, mut vt) = self.memo.tightened(&p, (t0, t1), u, v);
            if let Path::Curve(c) = p.path
                && let Some([a, b]) = control_range(c, t0, t1)
            {
                (ut, vt) = (met(ut, a), met(vt, b));
            }
            u = ut;
            (va, vb, vr, (on_u, on_v)) = reads(u, vt);
        }
        // A cell that ends on a net's line, or runs along one, passes it by its range's rounding
        // however far it is split: one formula reads it all, and `rim` bounds what that leaves out.
        // Nothing is read where the lines cannot all be told: `patches` gives no part there.
        // Off a net only the factors are taken, and the parts are read one by one below. Every cell
        // under the seam of a cylinder is over a line of it, and where the trim's `u` is known to its
        // rounding only (a spline on the chart) nothing else shows that it takes in nothing (#3629).
        let (mut factors, mut one) = (Ivl::whole(), None);
        // perf: one unit more than without `rim`, and one part in four over a few.
        let on_net = (on_u || on_v) && surface.net().is_some();
        let factored = on_net || on_u;
        let mut parts = None;
        if factored {
            self.charge(face, 1)?;
            parts = patches(surface, u, vr);
        }
        if let Some(parts) = &parts {
            self.pay(face, parts.len() as u64 / 4 * work(1))?;
            // perf: few cells come here, and the count walks the trim's knots.
            let hits = match (trace, p.path) {
                (Trace::Trim, Path::Curve(c)) => {
                    self.pay(face, walked(spline_knots(c, t0, t1)))?;
                    line_hits(c, t0, t1)
                }
                _ => 1.0,
            };
            let du = trace
                .coeffs(&mut self.memo, &p, Ivl::new(t0, t1), 1)
                .get(1)
                .map_or(Ivl::whole(), |c| c[0]);
            let run = Run {
                u: (du, Ivl::from(t1) - Ivl::from(t0)),
                v: (vb - va, Ivl::from(s1) - Ivl::from(s0)),
                hits,
            };
            (factors, one) = rim(fc, flux, parts, (u, vr), &run)?;
            one = one.filter(|_| on_net);
        }
        if (on_u || on_v) && one.is_none() {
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
            if !factored {
                parts = patches(surface, u, vr);
            }
            let Some(near) = parts else {
                // Too many patches to read one by one. Where most of them are `v`'s lines
                // and the cell's `v` span comes more from `s` than from `t`, only splitting
                // `s` takes it under the cap: a trim running along a `u` line straddles it
                // by a rounding however far `t` is split, so splitting `t` alone never ends
                // (PF2314: a G2 fill's 128-span net, its trim along a knot line).
                if from_s > from_t && u.is_finite() && vr.is_finite() {
                    let walk = |axis, x: Ivl| copies_knots(surface, axis, x.hi - x.lo);
                    self.pay(
                        face,
                        walked(walk(ParamAxis::U, u).saturating_add(walk(ParamAxis::V, vr))),
                    )?;
                    let lines = |dir, x: Ivl| {
                        rough(surface, dir, x.lo, x.hi).map_or(usize::MAX, |lines| lines.len())
                    };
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
            let mut value = range.unwrap_or(Ivl::whole()) * area;
            if factors.is_finite() {
                value = intersect(value, factors);
            }
            let value = value * Ivl::from(p.sign * w) + sliver;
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
        let near = (one.as_ref()).map_or_else(|| Patch { u, v: vr }.near(), |r| r.near);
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
        let mut value = (taylor + rem) * Ivl::from(p.sign * w);
        if let Some(r) = &one {
            value = value + either_way(r.past, w);
            if factors.is_finite() {
                value = intersect(value, factors * Ivl::from(p.sign * w));
            }
        }
        let value = value + sliver;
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
        let trim = (self.face(at.0))
            .and_then(|f| f.strips.get(at.1))
            .map(|s| s.pcurve);
        for &to in &ends {
            run.t1 = to;
            // What its range and its crossings of a line are read from.
            let knots = trim.map_or(0, |c| spline_knots(c, run.t0, to));
            self.pay(at.0, walked(2 * knots))?;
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
            Self::strip_value(
                &self.set,
                (&mut self.memo, &mut self.meter),
                cell,
                at,
                coarse,
            )?;
            sum = Some(sum.map_or(cell.value, |x: Ivl| x + cell.value));
            cell.t0 = to;
        }
        (cell.t0, cell.t1) = (whole.t0, whole.t1);
        cell.value = sum.unwrap_or(Ivl::whole());
        Ok(())
    }

    /// [`Engine::strip`] without the charge but for the lost spans on its lines ([`Slits::met`]);
    /// `coarse` when the pcurve or the edge has a join inside the cell, where `D` is only continuous and its bound is the Lipschitz one.
    fn strip_value(
        set: &Set<'a>,
        (memo, meter): (&mut Memo<'a>, &mut Meter<'_>),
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
            held: st.held,
            lo: t0,
            hi: t1,
            sign: 1.0,
        };
        let c = memo.coeffs(&path, boxed, 1);
        let [mut u, mut v] = c.first().copied().unwrap_or([Ivl::whole(); 2]);
        // A range can have an end below where its series has none (a rational trim's over a wide
        // cell): then no formula is read over the series, only over each patch's part of it.
        let told = u.is_finite() && v.is_finite();
        let s = fc.surface();
        // The series' range is rounded out: a trim on a line seems to pass it.
        if (crosses(s, Dir::U, u) || crosses(s, Dir::V, v))
            && let Some([a, b]) = control_range(pc, t0, t1)
        {
            (u, v) = (met(u, a), met(v, b));
        }
        // Where the trim keeps to one side of a cut, `D` is to that side.
        [u, v] = f.slits.read([u, v]);
        // D(t) = S(pcurve(t)) - C(t) in series: by the formula at `q`'s middle, over the
        // part of the box on `q` alone where `clip`; `None` where no part of it is.
        let diff = |memo: &mut Memo<'a>,
                    t: Ivl,
                    n: usize,
                    q: &Patch,
                    clip: bool|
         -> Result<Option<P3<SMALL>>, MassError> {
            let c = memo.coeffs(&path, t, n);
            let cu: Vec<Ivl> = c.iter().map(|x| x[0]).collect();
            let cv: Vec<Ivl> = c.iter().map(|x| x[1]).collect();
            let at = (Ser::<SMALL>::in_t(&cu, n), Ser::in_t(&cv, n));
            let Some((us, vs)) = (if clip { q.clip(&at.0, &at.1) } else { Some(at) }) else {
                return Ok(None);
            };
            let phi = eval(fc, &us, &vs, q.near())?;
            let e = memo.target(target, t, n);
            let mut out = phi;
            for (k, o) in out.iter_mut().enumerate() {
                let ck: Vec<Ivl> = e
                    .iter()
                    .map(|x| x.get(k).copied().unwrap_or(Ivl::whole()))
                    .collect();
                *o = *o - Ser::in_t(&ck, n);
            }
            Ok(Some(out))
        };
        let coeff = |d: &P3<SMALL>, k: usize| norm(d.map(|x| x.at(k, 0)));
        let (dl, dh) = (Ivl::from(t0) - Ivl::from(tm), Ivl::from(t1) - Ivl::from(tm));
        let (_, abs) = moments(dl, dh, n);
        let get = |k: usize| abs.get(k).copied().unwrap_or(Ivl::whole());
        let h = Ivl::from(mag(dl).hi.max(mag(dh).hi));
        // The Taylor bound on one patch: `int |D|` over the cell, `max |D'|` and `max |D|`.
        let taylor = |memo: &mut Memo<'a>, q: &Patch| -> Result<(Ivl, Ivl, Ivl), MassError> {
            let whole = [Ser::constant(Ivl::whole(), n); 3];
            let mid = diff(memo, Ivl::from(tm), n, q, false)?.unwrap_or(whole);
            let over = diff(memo, boxed, n, q, false)?.unwrap_or(whole);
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
            let sl = sl + last * Ivl::from(n as f64) * hp;
            Ok((g + last * get(n), sl, coeff(&mid, 0) + sl * h))
        };
        // The largest `|D|` and `|D'|` over `t`, each patch the box meets read over its own
        // part alone, as a span cell reads it.
        let largest = |memo: &mut Memo<'a>, t: Ivl, n: usize| -> Result<(Ivl, Ivl), MassError> {
            let c = memo.coeffs(&path, t, n);
            let [u, v] = (f.slits).read(c.first().copied().unwrap_or([Ivl::whole(); 2]));
            let Some(parts) = patches(s, u, v) else {
                return Ok((Ivl::whole(), Ivl::whole()));
            };
            let (mut d0, mut d1) = (Ivl::from(0.0), Ivl::from(0.0));
            let mut read = false;
            for q in &parts {
                if let Some(d) = diff(memo, t, n, q, true)? {
                    d0 = d0.hull(coeff(&d, 0));
                    d1 = d1.hull(coeff(&d, 1));
                    read = true;
                }
            }
            // A range read at its face's end can miss the series' own: nothing read is no bound.
            Ok(if read {
                (d0, d1)
            } else {
                (Ivl::whole(), Ivl::whole())
            })
        };
        let cp = match target {
            Target::Curve(_) => {
                let j = memo.target(target, boxed, 1);
                norm(j.get(1).copied().unwrap_or([Ivl::whole(); 3]))
            }
            Target::Point(_) => Ivl::from(0.0),
        };
        // Within the bound `x`, before the weight, either way.
        let within = |x: Ivl| either_way(x, w);
        let [du, dv] = c.get(1).copied().unwrap_or([Ivl::whole(); 2]);
        let tears = torn(s, Dir::U, u) || torn(s, Dir::V, v);
        let mut pay = lines_paid(fc, meter);
        let past = overrun(s, (u, v), (du, dv), &f.slits, &mut pay)?;
        let step = match &past {
            Some(p) => p.step,
            None if f.slits.meet() => Ivl::from(0.0),
            None => Ivl::whole(),
        };
        cell.value = Ivl::whole();
        // Over lines `D` is only continuous, and where a line's two sides are apart it steps by
        // that gap: the triangle between the edge and the two sides closes the strip there. A
        // path that goes one way crosses a line once, one that turns as often as its kind can.
        // (`!`: a NaN end is a turn.)
        let turns = |dir, x: Ivl, d: Ivl| !(d.lo > 0.0 || d.hi < 0.0) && crosses(s, dir, x);
        let hits = if step.hi > 0.0 && (turns(Dir::U, u, du) || turns(Dir::V, v, dv)) {
            line_hits(pc, t0, t1)
        } else {
            1.0
        };
        // Between a line's float and its place a span is read past its end, up to `step` off the
        // surface that `reach` holds.
        let far = if step.hi > 0.0 {
            Ivl::from(reach) + step
        } else {
            Ivl::from(reach)
        };
        // Each patch the cell meets read over its own part.
        let by_parts = |memo: &mut Memo<'a>| -> Result<Ivl, MassError> {
            let (d0, d1) = largest(memo, boxed, 1)?;
            let gap = if tears || step.hi > 0.0 {
                d0 * get(0)
            } else {
                // |D(t)| <= |D(tm)| + |D'| |t - tm|.
                largest(memo, Ivl::from(tm), 0)?.0 * get(0) + d1 * get(1)
            };
            // Between a line's float and its place a span is read past its end, up to `step` off
            // the surface that `reach` holds.
            let far = if step.hi > 0.0 {
                Ivl::from(reach) + step
            } else {
                Ivl::from(reach)
            };
            Ok(within(
                far * (gap * (cp + d1) + d0 * step * Ivl::from(hits / 2.0)),
            ))
        };
        // The formula of one patch over the whole cell, though the cell pass some lines: a
        // cell that ends on a line, or whose pcurve runs along one, has its range's rounding
        // straddle it however far it is split, and by the bound above it would not narrow.
        let Some(past) = past.filter(|_| told && !(coarse || tears)) else {
            cell.value = by_parts(memo)?;
            return Ok(());
        };
        let (gap, slope, most) = taylor(memo, &past.own)?;
        let bound = within(far * gap * (cp + slope));
        // Where `D` is smooth over a split cell the ruled strip's flux is integrated, its
        // enclosure narrowing as the cell is split, where the bound above holds the strip's
        // area times the reach however far it is split (row PF2032). A start cell keeps the
        // bound alone: most strips are a rounding wide and never split, and the series
        // would only add work there (perf: a split strip cell costs a degree-5 series). The
        // integrand is the pieces' `-(Φ_k - c)(Φ_t x Φ_s)_k`, minus the flux along
        // `Φ_t x Φ_s`; that normal is the strip's outward one where the loop runs the
        // pcurve forward (the strip's side at `s = 1` then runs against the face's), so the
        // flux is `-sense * w` times the integral.
        let ruled = if cell.depth == 0 {
            Ivl::whole()
        } else {
            let at = (past.own.near(), set.flux);
            let part = if n < SMALL_TOP {
                Self::ruled_part::<SMALL>(memo, fc, (&path, target), (t0, t1), n, at)?
            } else {
                Self::ruled_part::<LEN>(memo, fc, (&path, target), (t0, t1), n, at)?
            };
            part * Ivl::from(-sense * w)
        };
        let mut value = if ruled.is_finite() {
            intersect(bound, ruled)
        } else {
            bound
        };
        // Both are of the strip to the formula, not to the surface. A cell that only ends on a
        // line whose sides are apart is on the surface, but the next one may be read on the line's
        // other side: the triangle between the two is counted in it.
        let own = value;
        if past.off.hi != 0.0 || past.step.hi != 0.0 {
            let high = Ivl::from(reach) + past.off.hull(past.step);
            let (r, run) = (high, cp + slope + past.turn);
            let len = Ivl::from(t1) - Ivl::from(t0);
            let off = strays(past.off, past.turn, (past.step, hits), most, run, r, len);
            value = value + either_way(off, w);
        }
        // perf: a second reading only where what the formula leaves out is most of the value, and
        // not in a start cell: most are a rounding wide, and one that is not is split.
        if past.off.hi != 0.0
            && (!value.is_finite()
                || cell.depth > 0 && value.hi - value.lo > 2.0 * (own.hi - own.lo))
        {
            value = intersect(by_parts(memo)?, value);
        }
        cell.value = value;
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
            stuck: false,
        };
        self.strip(&mut cell, face, strip)?;
        Ok(cell)
    }

    /// Refines cell `i`: raise its order, or split it; `false` when it can do neither. A
    /// column's cells are those of `room` where it is given ([`Engine::room_for`]).
    fn refine(&mut self, i: usize, room: Option<Room>) -> Result<bool, MassError> {
        let Some(c) = self.cells.get(i).copied() else {
            return Ok(false);
        };
        if let Kind::Column { face, piece } = c.kind {
            if c.depth >= MAX_DEPTH {
                return Ok(false);
            }
            // A flat column (no span cells) is spent: zero, never refined again.
            let (at, t) = ((face, piece), (c.t0, c.t1));
            let mut cells = match room {
                Some(room) => self.lay(at, t, 0, room.spans, room.cells)?,
                None => self.column_cells(at, t, 0)?,
            }
            .into_iter();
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
            for (k, x) in cells.enumerate() {
                if k % POLL == 0 {
                    self.poll()?;
                }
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
            // What was seen at the lower order is asked again of this one.
            d.stuck = c.stuck && little_progress(&c, &[d]);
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
            // What was seen along `t` was of the whole of `s`: it is asked again of the halves.
            x.stuck = c.stuck && little_progress(&c, &[x, y]);
            y.stuck = x.stuck;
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
        x.stuck = c.depth >= STUCK_DEPTH
            && little_progress(&c, &[x, y])
            && (self.on_a_line(&c) || self.over_a_slit(&c));
        y.stuck = x.stuck;
        self.replace(i, x);
        self.insert(y);
        Ok(true)
    }

    /// Whether the trim of `c` runs along a line of its surface to a rounding, on it or on either
    /// side: one that only passes a line leaves it as it is split.
    fn on_a_line(&mut self, c: &Cell) -> bool {
        let (Kind::Span { face, .. } | Kind::Column { face, .. } | Kind::Strip { face, .. }) =
            c.kind;
        let Some(f) = self.set.faces.get(face) else {
            return false;
        };
        let path = match c.kind {
            Kind::Strip { strip, .. } => {
                (f.strips.get(strip)).map(|s| (Path::Curve(s.pcurve), s.held))
            }
            Kind::Span { piece, .. } | Kind::Column { piece, .. } => {
                f.pieces.get(piece).map(|p| (p.path, p.held))
            }
        };
        let (s, Some((path, held))) = (f.face.surface(), path) else {
            return false;
        };
        let piece = Piece {
            path,
            held,
            lo: c.t0,
            hi: c.t1,
            sign: 1.0,
        };
        let (u, v, _) = self.memo.ranges(&piece, c.t0, c.t1);
        let along = |dir, axis, x: Ivl| {
            let long = s.net().map_or(1.0, |n| {
                let (a, b) = n.knot_vector(axis).ends();
                b - a
            });
            x.hi - x.lo <= 2.0 * scx_num::domain::cut_rounding(long, x.lo)
                && crosses(s, dir, Ivl::new(x.lo.next_down(), x.hi.next_up()))
        };
        along(Dir::U, ParamAxis::U, u) || along(Dir::V, ParamAxis::V, v)
    }

    /// Whether a strip's cell `c` passes a cut whose sides are apart, or a line with a lost span
    /// ([`Slits::walls`]): it holds the triangle between the two sides, as wide however far the cell is split.
    fn over_a_slit(&mut self, c: &Cell) -> bool {
        let Kind::Strip { face, strip } = c.kind else {
            return false;
        };
        let Some((f, st)) =
            (self.set.faces.get(face)).and_then(|f| f.strips.get(strip).map(|s| (f, s)))
        else {
            return false;
        };
        if f.slits.walls == Walls::Unknown {
            return true;
        }
        if f.slits.open == [0.0; 2] && f.slits.walls == Walls::None {
            return false;
        }
        let piece = Piece {
            path: Path::Curve(st.pcurve),
            held: st.held,
            lo: c.t0,
            hi: c.t1,
            sign: 1.0,
        };
        let (u, v, _) = self.memo.ranges(&piece, c.t0, c.t1);
        let s = f.face.surface();
        let [u, v] = f.slits.read([u, v]);
        [(Dir::U, u), (Dir::V, v)].into_iter().any(|(dir, x)| {
            let slip = of(f.slits.slips, dir);
            let near = padded(x, slip);
            of(f.slits.open, dir) != 0.0 && cuts(s, dir, ends_too(x)) > 0.0
                || !f.slits.walls.on(dir, near).is_empty()
        })
    }

    /// Whether what no split narrows (the corners' bound, the lines' slips and the slits in it; the
    /// faces taken whole; the nets' `pad` at each end) and the stuck cells (a
    /// trim along a line that its rounding passes or over a slit, a corner of a moved pcurve at no
    /// float) are together wider than `asked`, and the rest is small beside them. Then little
    /// progress was observed, and an early stop is taken: no proof that more cells would not reach
    /// the width, but where the pad alone is over it.
    fn floored(&self, (asked, pad): (f64, f64)) -> bool {
        let whole = self.set.whole.hi - self.set.whole.lo;
        let (mut fixed, mut rest) = (2.0 * (self.set.corners + pad) + whole, 0.0);
        for c in &self.cells {
            let sum = if c.stuck { &mut fixed } else { &mut rest };
            *sum += c.value.hi - c.value.lo;
        }
        fixed > asked && rest <= FLOOR_REST * fixed
    }

    fn insert(&mut self, c: Cell) {
        let i = self.cells.len();
        self.cells.push(c);
        self.tally(c.value, true);
        self.push(i);
    }

    /// Looks at the stop flag, charging nothing: the walks over the cells do no work a budget
    /// counts.
    fn poll(&self) -> Result<(), MassError> {
        let at = Entity::from(RegionId::OUTSIDE);
        self.meter.poll().map_err(|f| fail(at, f))
    }

    /// `lo` and `hi` summed afresh from the cells.
    fn resum(&mut self) -> Result<(), MassError> {
        let (mut lo, mut hi) = (0.0, 0.0);
        for block in self.cells.chunks(POLL) {
            self.poll()?;
            for c in block {
                if c.value.is_finite() {
                    lo += c.value.lo;
                    hi += c.value.hi;
                }
            }
        }
        (self.lo, self.hi, self.drift) = (lo, hi, 0.0);
        Ok(())
    }

    /// `from` and every cell, rounded outward once ([`summed`]).
    fn sum(&self, from: Ivl) -> Result<Ivl, MassError> {
        summed(from, self.cells.iter().map(|c| c.value), || self.poll())
    }

    /// The rigorous sum: every cell and the caps, rounded outward.
    fn total(&self) -> Result<Ivl, MassError> {
        self.sum(self.set.caps)
    }

    /// The rigorous sum without the caps' bound: what refining narrows.
    fn inner(&self) -> Result<Ivl, MassError> {
        self.sum(self.set.whole)
    }

    /// Makes room for all the cells it may hold past [`CELL_BUDGET`] in one step, so none of
    /// them grows an array again; `false` when it may hold no more or the memory is declined.
    /// The heap has at most one entry a cell.
    fn go_on(&mut self) -> bool {
        let more = self.cap.saturating_sub(self.cells.len());
        let entries = self.cap.saturating_sub(self.heap.len());
        more > 0
            && self.cells.try_reserve_exact(more).is_ok()
            && self.heap.try_reserve_exact(entries).is_ok()
    }

    /// Past [`CELL_BUDGET`]: room for the cells that refining cell `i` lays, all of them; `None`
    /// when they would pass the cap or the memory is declined. A column's lines are walked no
    /// further than its cells fit.
    fn room_for(&mut self, i: usize) -> Result<Option<Room>, MassError> {
        // Cell `i` gives its place to the first of them.
        let free = self.cap.saturating_sub(self.cells.len()).saturating_add(1);
        let Some(&Cell {
            kind: Kind::Column { face, piece },
            t0,
            t1,
            ..
        }) = self.cells.get(i)
        else {
            return Ok((free >= 2).then(Room::default));
        };
        let Some((s, base, v, level)) = self.column_at((face, piece), (t0, t1)) else {
            return Ok(Some(Room::default()));
        };
        // Its surface has a net ([`Engine::column_bound`]), and as many lines as spans at most.
        let lines = match column_range(base, v) {
            Some(range) => inner_lines_within(s, Dir::V, range, free, || self.poll())?,
            None => Some(Vec::new()),
        };
        let Some(lines) = lines else {
            return Ok(None);
        };
        let spans = Spans::new(base, lines, level);
        let (laid, mut cells) = (spans.left(), Vec::new());
        let fits = laid <= free && cells.try_reserve_exact(laid).is_ok();
        Ok(fits.then_some(Room { spans, cells }))
    }

    /// Refines until `done` holds of the enclosure, the cell cap, or the floor.
    fn run(&mut self, done: impl Fn(Ivl) -> bool) -> Result<(Ivl, Settle), MassError> {
        self.run_unless(done, |_, _| false, |_| true)
    }

    /// [`Engine::run`], ended as at the floor once `spent(inner, corners)` says, of the
    /// enclosure without the caps' bound and of that bound, that no refinement can bring about
    /// `done`, or once little progress toward the width asked was observed
    /// ([`Engine::floored`]).
    ///
    /// The first time it holds [`CELL_BUDGET`] cells, its start's included, it ends with the
    /// enclosure reached if its caller `accepts` that, narrow or not. Else it goes on, up to
    /// [`Engine::cap`], to the first rigorous check the caller accepts. Where memory for that is
    /// declined, or a column's cells don't all fit, it ends with the enclosure reached.
    fn run_unless(
        &mut self,
        done: impl Fn(Ivl) -> bool,
        spent: impl Fn(Ivl, f64) -> bool,
        accepts: impl Fn(Ivl) -> bool,
    ) -> Result<(Ivl, Settle), MassError> {
        let mut best = self.total()?;
        let (mut next_check, mut next_resum) = (0, 0);
        let mut next_spent = 0;
        let mut next_floor = 0;
        let mut past = false;
        let mut steps = 0_usize;
        loop {
            // A cell that can't be refined charges nothing.
            steps = steps.wrapping_add(1);
            if steps.is_multiple_of(POLL) {
                self.poll()?;
            }
            // Also where it could hide that the enclosure is as narrow as asked.
            if (self.drift > 1e-9 * (1.0 + self.lo.abs().max(self.hi.abs()))
                || 4.0 * self.drift > self.hi - self.lo)
                && self.cells.len() >= next_resum
            {
                self.resum()?;
                next_resum = self.cells.len() + self.cells.len() / 8 + 1;
            }
            let quick = Ivl::new(self.lo + self.set.caps.lo, self.hi + self.set.caps.hi);
            if self.open == 0
                && (done(quick) || past && accepts(quick))
                && self.cells.len() >= next_check
            {
                best = intersect(best, self.total()?);
                if done(best) {
                    return Ok((best, Settle::Reached));
                }
                if past && accepts(best) {
                    return Ok((best, Settle::CellCap));
                }
                next_check = self.cells.len() + self.cells.len() / 8 + 1;
            }
            let quick = Ivl::new(self.lo + self.set.whole.lo, self.hi + self.set.whole.hi);
            if self.open == 0 && spent(quick, self.set.corners) && self.cells.len() >= next_spent {
                if spent(self.inner()?, self.set.corners) {
                    return Ok((intersect(best, self.total()?), Settle::Floor));
                }
                next_spent = self.cells.len() + self.cells.len() / 8 + 1;
            }
            if let Some(asked) = self.asked
                && self.open == 0
                && self.cells.len() >= next_floor
            {
                if self.floored(asked) {
                    return Ok((intersect(best, self.total()?), Settle::Floor));
                }
                next_floor = self.cells.len() + self.cells.len() / 8 + 1;
            }
            if !past && self.cells.len() >= CELL_BUDGET {
                best = intersect(best, self.total()?);
                if accepts(best) || !self.go_on() {
                    return Ok((best, Settle::CellCap));
                }
                past = true;
            }
            let Some(e) = self.heap.pop() else {
                best = intersect(best, self.total()?);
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
            let room = if past {
                let Some(room) = self.room_for(e.cell)? else {
                    self.heap.push(e);
                    return Ok((intersect(best, self.total()?), Settle::CellCap));
                };
                Some(room)
            } else {
                None
            };
            if !self.refine(e.cell, room)?
                && self.holds_corner(e.cell)
                && let Some(c) = self.cells.get_mut(e.cell)
            {
                c.stuck = true;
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

/// The most cells a sign whose start laid `start` may hold past [`CELL_BUDGET`].
const fn sign_cap(start: usize) -> usize {
    let (grown, most) = (
        start.saturating_mul(SIGN_GROWTH),
        start.saturating_add(SIGN_EXTRA),
    );
    let cap = if grown < most { grown } else { most };
    if cap < CELL_BUDGET { CELL_BUDGET } else { cap }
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

/// `from` and all of `values`, their roundings added up on their own and only the total rounded
/// outward: rounded outward one by one, the sum of a body's many cells would be the wider the more
/// there are. `poll` is asked before each [`POLL`] of them, and its error ends the walk.
fn summed<E>(
    from: Ivl,
    values: impl Iterator<Item = Ivl> + Clone,
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<Ivl, E> {
    let zero = Ivl::from(0.0);
    let (mut lo, mut hi) = ((from.lo, zero), (from.hi, zero));
    for (i, v) in values.clone().enumerate() {
        if i.is_multiple_of(POLL) {
            poll()?;
        }
        for (sum, x) in [(&mut lo, v.lo), (&mut hi, v.hi)] {
            let (s, rest) = two_sum(sum.0, x);
            *sum = (s, sum.1 + Ivl::from(rest));
        }
    }
    let (lo, hi) = (Ivl::from(lo.0) + lo.1, Ivl::from(hi.0) + hi.1);
    if lo.is_finite() && hi.is_finite() {
        return Ok(Ivl::new(lo.lo, hi.hi));
    }
    // An unbounded value, or a sum that overflows, has no exact rest.
    let mut sum = from;
    for (i, v) in values.enumerate() {
        if i.is_multiple_of(POLL) {
            poll()?;
        }
        sum = sum + v;
    }
    Ok(sum)
}

/// The intersection of two enclosures of the same value (the second when they miss, which
/// two correct ones cannot: each is rounded outward).
fn intersect(a: Ivl, b: Ivl) -> Ivl {
    a.meet(b).unwrap_or(b)
}

/// How far the flux of the strip `(C' + s D') x D` to a formula is, per unit of `t`, from that of
/// the strip to the surface, `D + E` in place of `D`: `off` bounds `|E|`, `turn` `|E'|`, `most`
/// `|D|`, `run` `|C'| + |D'| + |E'|` and `r` the height.
fn apart(off: Ivl, turn: Ivl, most: Ivl, run: Ivl, r: Ivl) -> Ivl {
    off * run * most + r * (run * off + turn * (most + off))
}

/// [`apart`] over `len` of `t`, and the triangles where the path steps by `step` over the lines
/// whose sides are apart, each line `hits` times at most: a triangle has half its two sides'
/// product.
fn strays(
    off: Ivl,
    turn: Ivl,
    (step, hits): (Ivl, f64),
    most: Ivl,
    run: Ivl,
    r: Ivl,
    len: Ivl,
) -> Ivl {
    let smooth = apart(off, turn, most, run, r) * len;
    if step.hi == 0.0 {
        return smooth;
    }
    // past its first line the path can be `off` from the formula already
    smooth + r * (most + off) * step * Ivl::from(hits / 2.0)
}

/// Every number up to the top of `x |w|`, either way.
fn either_way(x: Ivl, w: f64) -> Ivl {
    let b = (x * Ivl::from(w.abs())).hi;
    if b.is_finite() {
        Ivl::new(-b, b)
    } else {
        Ivl::whole()
    }
}

/// `bound` and, along `u` and along `v`, `per` for each unit of `by`.
fn grown(bound: Ivl, per: [Ivl; 2], by: [Ivl; 2]) -> Ivl {
    bound + per[0] * by[0] + per[1] * by[1]
}

/// What the formula of the patch `own` leaves out over a box that passes some lines
/// ([`overrun`]).
struct Past {
    own: Patch,
    /// How far the surface stands from the formula, at most.
    off: Ivl,
    /// How fast that changes along the path, at most.
    turn: Ivl,
    /// How far apart the two sides of the lines are on them, a part of `off`.
    step: Ivl,
}

/// How far the surface over the box `[u] x [v]` stands from the formula of its middle's patch
/// continued over the lines the box passes, and how fast that distance `E` changes along a path
/// of speeds `du`, `dv`. `E` is zero on the line, or what its two sides are apart ([`Slits`]), and
/// from there it grows by the difference of the two formulas' partials across the line. A box that
/// only ends on a line is on one patch, and has the line's `step`.
/// `None` where a patch cannot be read. `pay` is asked as [`Slits::met`] does.
fn overrun<E>(
    s: &Surface,
    (u, v): (Ivl, Ivl),
    speeds: (Ivl, Ivl),
    slits: &Slits,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Past>, E> {
    let Some(parts) = patches(s, u, v) else {
        return Ok(None);
    };
    let apart = slits.met(s, [u, v], pay)?;
    Ok(overrun_by(s, &parts, (u, v), speeds, slits.slips, apart))
}

/// [`overrun`] of a box on the patches `parts`, the sides of its lines `apart` along `u` and `v`.
fn overrun_by(
    s: &Surface,
    parts: &[Patch],
    (u, v): (Ivl, Ivl),
    (du, dv): (Ivl, Ivl),
    slips: [f64; 2],
    apart: [f64; 2],
) -> Option<Past> {
    let holds = |x: Ivl, m: f64| x.lo <= m && m <= x.hi;
    let own = *parts
        .iter()
        .find(|q| holds(q.u, u.mid()) && holds(q.v, v.mid()))?;
    let zero = Ivl::from(0.0);
    let (mut off, mut turn) = (zero, zero);
    // Exactly zero where the two sides of each line meet: `Ivl` rounds a sum out.
    let step = if apart == [0.0; 2] {
        zero
    } else {
        Ivl::from(apart[0]) + Ivl::from(apart[1])
    };
    if parts.len() == 1 {
        return Some(Past {
            own,
            off,
            turn,
            step,
        });
    }
    for q in parts {
        if q.u == own.u && q.v == own.v {
            continue;
        }
        // perf: the mixed partial is read below only times how far the trim runs along the line:
        // a rim, which runs along one parameter, needs none.
        let (on_u, on_v) = (q.u != own.u, q.v != own.v);
        let still = |d: Ivl| d.lo == 0.0 && d.hi == 0.0;
        let mixed = !((on_v || still(dv)) && (on_u || still(du)));
        let n = if mixed { 2 } else { 1 };
        let x = Ser::<SMALL>::var_t(padded(q.u, slips[0]), n);
        let y = Ser::var_s(padded(q.v, slips[1]), n);
        let there = patch::eval(s, &x, &y, q.near()).ok()?;
        // Whether `q` lies past a line, and how far past it reaches.
        let past = |x: Ivl, of: Ivl| {
            if x == of {
                (false, zero)
            } else {
                (true, Ivl::from(x.hi) - Ivl::from(x.lo))
            }
        };
        let ((on_u, run_u), (on_v, run_v)) = (past(q.u, own.u), past(q.v, own.v));
        if !(on_u || on_v) {
            continue;
        }
        let here = patch::eval(s, &x, &y, own.near()).ok()?;
        let jump = |i, j| {
            norm([0, 1, 2].map(|k: usize| match (there.get(k), here.get(k)) {
                (Some(a), Some(b)) => a.at(i, j) - b.at(i, j),
                _ => Ivl::whole(),
            }))
        };
        let (across_u, across_v) = (jump(1, 0), jump(0, 1));
        // On a line where the two sides meet, the partials along it are one.
        let along = |met: bool, across: Ivl, run: Ivl| {
            if met && mixed {
                jump(1, 1) * run
            } else {
                across
            }
        };
        let along_u = along(!on_u && apart[1] == 0.0, across_u, run_v);
        let along_v = along(!on_v && apart[0] == 0.0, across_v, run_u);
        off = grown(off, [across_u, across_v], [run_u, run_v]);
        turn = grown(turn, [along_u, along_v], [mag(du), mag(dv)]);
    }
    off = off + step;
    Some(Past {
        own,
        off,
        turn,
        step,
    })
}

/// How far a span cell runs over its box.
struct Run {
    /// `u'` and the length of `t`.
    u: (Ivl, Ivl),
    /// `b - a` and the length of `s`.
    v: (Ivl, Ivl),
    /// How often its trace crosses one line at most ([`line_hits`]).
    hits: f64,
}

/// How a span cell that passes a net's lines by a rounding is read ([`rim`]).
struct Rim {
    /// The place whose patch's formula stands for the surface over all of the cell.
    near: Point2,
    /// How much of the flux that leaves out at most.
    past: Ivl,
}

/// The integral of a span cell over the box `[u] x [v]` and its `parts`, one for each patch
/// ([`patches`]), in the ranges of its factors: along a crease `u'` is zero and so is the
/// integral, which the series' product of `x_t y_s` and `x_s y_t`, each read alone, does not show
/// however far `t` is split. And, where the box passes each of its lines by no more than a
/// rounding, how one patch's formula reads all of it. No [`Rim`] where a line is passed by more,
/// or where the rounding is all of the cell.
///
/// The integrand is `g(u, v) u' (b - a)`, `g = (z0 - z) (x_u y_v - x_v y_u)`. Over the part of the
/// box past a line it is wrong by the two formulas' `g` apart, times that part's area as the cell
/// runs over it: for each `s`, `|u'|` over the `t` with `u` in the part integrates to the part's
/// width as often as the trace crosses it, and to `|u'| dt` at most; for each `t`, `|b - a|` over
/// the `s` with `v` in it, to its width.
///
/// A join of the trim inside the cell, told or at no float ([`Corners`]), changes none of it: the
/// trim is continuous, `u'` is the hull over every span that the cell meets, and the crossings are
/// counted span by span ([`line_hits`]).
fn rim(
    face: Face<'_>,
    flux: Flux,
    parts: &[Patch],
    (u, v): (Ivl, Ivl),
    run: &Run,
) -> Result<(Ivl, Option<Rim>), MassError> {
    let s = face.surface();
    let holds = |x: Ivl, m: f64| x.lo <= m && m <= x.hi;
    let own = (parts.iter()).find(|q| holds(q.u, u.mid()) && holds(q.v, v.mid()));
    let g = |q: &Patch, near: Point2| -> Result<Ivl, MassError> {
        let (x, y) = (Ser::<SMALL>::var_t(q.u, 1), Ser::var_s(q.v, 1));
        Ok(Engine::integrand(&eval(face, &x, &y, near)?, flux, false).at(0, 0))
    };
    let (ran_u, ran_v) = (mag(run.u.0) * run.u.1, mag(run.v.0) * run.v.1);
    // How far the cell runs over a part `x` past a line, `None` where that is no rounding.
    let over = |axis, x: Ivl, hits: f64, ran: Ivl| {
        let long = s.net().map_or(1.0, |n| {
            let (a, b) = n.knot_vector(axis).ends();
            b - a
        });
        let width = Ivl::from(x.hi) - Ivl::from(x.lo);
        let most = width * Ivl::from(hits);
        (width.hi <= scx_num::domain::cut_rounding(long, x.lo)).then_some(if most.hi < ran.hi {
            most
        } else {
            ran
        })
    };
    let zero = Ivl::from(0.0);
    let (mut all, mut past, mut area) = (None::<Ivl>, Some(zero), zero);
    for q in parts {
        let there = g(q, q.near())?;
        all = Some(all.map_or(there, |x| x.hull(there)));
        let (Some(own), Some(sum)) = (own, past) else {
            past = None;
            continue;
        };
        let (on_u, on_v) = (q.u != own.u, q.v != own.v);
        if !(on_u || on_v) {
            continue;
        }
        let past_u = on_u.then(|| over(ParamAxis::U, q.u, run.hits, ran_u));
        let past_v = on_v.then(|| over(ParamAxis::V, q.v, 1.0, ran_v));
        past = match (past_u.unwrap_or(Some(ran_u)), past_v.unwrap_or(Some(ran_v))) {
            (Some(x), Some(y)) => {
                // Both bound it: past a line of `u`, and past one of `v`.
                let ran = if !on_v || (on_u && (x * ran_v).hi < (ran_u * y).hi) {
                    x * ran_v
                } else {
                    ran_u * y
                };
                area = area + ran;
                Some(sum + mag(there - g(q, own.near())?) * ran)
            }
            _ => None,
        };
    }
    let all = all.unwrap_or(Ivl::whole()) * (run.u.0 * run.u.1) * (run.v.0 * run.v.1);
    let all = if all.is_finite() { all } else { Ivl::whole() };
    let whole = (ran_u * ran_v).hi;
    let rim = own
        .zip(past)
        .filter(|(_, past)| past.is_finite() && area.hi < whole);
    let rim = rim.map(|(own, past)| Rim {
        near: own.near(),
        past,
    });
    Ok((all, rim))
}

/// How far a knot line that `x` reaches along `axis` may lie from its place, by rounding, on the
/// copies of a closed net it borders: `k + m period` is written in one float, and the two copies'
/// formulas are read there `m` and `m - 1` whole periods back. Zero where nothing rounds: the range
/// is inside the net's own knots, or every move is exact.
///
/// `poll` is asked at each copy and before each [`POLL`] of its knots; its error ends the walk.
fn slip<E>(
    s: &Surface,
    dir: Dir,
    (lo, hi): (f64, f64),
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<f64, E> {
    let axis = axis_of(dir);
    let (Some(n), Some(period)) = (s.net(), patch::copies(s, axis).period()) else {
        return Ok(0.0);
    };
    let (first, last) = n.knot_vector(axis).ends();
    if first < lo && hi < last {
        return Ok(0.0);
    }
    let (m0, m1) = (
        ((lo - first) / period).floor() - 1.0,
        ((hi - first) / period).ceil() + 1.0,
    );
    let mut exact = |m: f64| -> Result<bool, E> {
        let (at, rest) = two_prod(m, period);
        poll()?;
        if rest != 0.0 {
            return Ok(false);
        }
        for (i, block) in between(n.knots(axis), at, (lo, hi))
            .chunks(POLL)
            .enumerate()
        {
            if i > 0 {
                poll()?;
            }
            if block.iter().any(|&k| two_sum(k, at).1 != 0.0) {
                return Ok(false);
            }
        }
        Ok(true)
    };
    // From `2^53` on, `m + 1.0` can be `m`, and the walk would not end.
    if two_sum(last, -first) == (period, 0.0)
        && m0.abs().max(m1.abs()) < 9_007_199_254_740_992.0
        && m1 - m0 <= MAX_PATCHES as f64
    {
        let (mut m, mut all) = (m0, true);
        while all && m <= m1 {
            all = exact(m)?;
            m += 1.0;
        }
        if all {
            return Ok(0.0);
        }
    }
    let far = lo.abs().max(hi.abs()).max(first.abs()).max(last.abs());
    Ok(4.0 * f64::EPSILON * far)
}

/// How far apart the two sides of a line are where a face passes it: a closed net's copies round
/// its lines ([`slip`]), and a net counts as closed where its two ends are within a tolerance
/// ([`NurbsSurface::with_period`]), so a cut can be a slit in the surface.
#[derive(Clone, Debug, PartialEq)]
struct Slits {
    /// How far the lines that the face reaches may lie from their places, along `u` and along `v`.
    slips: [f64; 2],
    /// How far a box of the surface may be from the side of a cut that a trim along it is read on:
    /// the gaps of the net's cuts, wherever the face is.
    beside: f64,
    /// How far apart the two sides of a cut are at most, along `u` and along `v`: zero where they
    /// meet, and where the face lies on one side of each cut that it reaches.
    open: [f64; 2],
    /// The ranges of the face's loops along `u` and along `v`, their joins included and what of them
    /// runs past an open end. `None` where no cut has its sides apart, or no range is known.
    range: Option<[Ivl; 2]>,
    /// The ranges of the face's loops, whether a cut has its sides apart or not. `None` where they
    /// are not known.
    reach: Option<[Ivl; 2]>,
    /// The lines of the face with a lost span on them.
    walls: Walls,
}

impl Slits {
    /// The two sides of each line meet.
    const NONE: Self = Self {
        slips: [0.0; 2],
        beside: 0.0,
        open: [0.0; 2],
        range: None,
        reach: None,
        walls: Walls::None,
    };

    /// Whether the two sides of each line that the face passes meet.
    fn meet(&self) -> bool {
        [self.slips, self.open] == [[0.0; 2]; 2]
    }

    /// Of `face`. `pay` is asked before the net's ends are read, and before each [`BLOCK`] of the
    /// numbers of the loops, their uses counted too, those of a trim before it is read
    /// ([`Toll`]).
    fn of(
        face: Face<'_>,
        mut pay: impl FnMut(u64) -> Result<(), MassError>,
    ) -> Result<Self, MassError> {
        let s = face.surface();
        let axes = [ParamAxis::U, ParamAxis::V];
        let closed = axes.map(|axis| patch::copies(s, axis).period().is_some());
        if closed == [false; 2] {
            return Ok(Self::NONE);
        }
        pay(1 + walked(surface_knots(s)))?;
        // The proof of a period bounds the gap: without a bound it would be one of any width.
        let gap_over = |k: usize, along: Option<Ivl>| {
            let ends = |x: Ivl| (x.lo, x.hi);
            match (s.net(), axes.get(k), closed.get(k)) {
                (Some(n), Some(&axis), Some(true)) => along
                    .map_or_else(|| n.cut_gap(axis), |x| n.cut_gap_over(axis, ends(x)))
                    .unwrap_or(f64::INFINITY),
                _ => 0.0,
            }
        };
        let gaps = [0, 1].map(|k| gap_over(k, None));
        // The box of the loops is made of all their numbers where nothing has read it yet.
        let mut toll = Toll::new(&mut pay);
        for u in face.loops().flat_map(Loop::uses) {
            toll.add(1 + numbers(u.geom()))?;
        }
        toll.settle()?;
        // Not `uv_box`, which takes off what passes a cut by a rounding's bar: those lines count.
        // Nor a box cut to an open end: the net runs on past it, and a trim may too. No check of a
        // body refuses that where it is no farther from its edge than a tolerance, or between two
        // samples.
        let uv = face.uv_reach_by(|n| toll.add(usize::try_from(n).unwrap_or(usize::MAX)))?;
        toll.settle()?;
        let Some(uv) = uv else {
            let open = gaps.map(|gap| if gap == 0.0 { 0.0 } else { f64::INFINITY });
            return Ok(Self {
                slips: [f64::INFINITY; 2],
                beside: open[0].max(open[1]),
                open,
                range: None,
                reach: None,
                walls: Walls::Unknown,
            });
        };
        let mut u = Ivl::new(uv.x_min(), uv.x_max());
        let mut v = Ivl::new(uv.y_min(), uv.y_max());
        if gaps != [0.0; 2] {
            joined(face, [&mut u, &mut v], &mut toll)?;
        }
        toll.settle()?;
        let long = |axis, x: Ivl| copies_knots(s, axis, x.hi - x.lo);
        pay(walked(
            long(ParamAxis::U, u).saturating_add(long(ParamAxis::V, v)),
        ))?;
        let slips = [
            slip(s, Dir::U, (u.lo, u.hi), || pay(1))?,
            slip(s, Dir::V, (v.lo, v.hi), || pay(1))?,
        ];
        for (axis, x, slip) in [(ParamAxis::U, u, slips[0]), (ParamAxis::V, v, slips[1])] {
            if slip != 0.0 {
                pay(walked(long(axis, x)))?;
            }
        }
        let walls = Walls::of(s, slips, [u, v], || pay(1))?;
        if gaps == [0.0; 2] {
            return Ok(Self {
                slips,
                reach: Some([u, v]),
                walls,
                ..Self::NONE
            });
        }
        // The ends of a net part by more past an open end of the other direction.
        pay(walked(surface_knots(s)))?;
        let gaps = [
            if gaps[0] == 0.0 {
                0.0
            } else {
                gap_over(0, Some(v))
            },
            if gaps[1] == 0.0 {
                0.0
            } else {
                gap_over(1, Some(u))
            },
        ];
        let open = |gap: f64, dir, x: Ivl| {
            if gap == 0.0 || cuts(s, dir, (x.lo, x.hi)) == 0.0 {
                0.0
            } else {
                gap
            }
        };
        Ok(Self {
            slips,
            beside: up(gaps[0] + gaps[1]),
            open: [open(gaps[0], Dir::U, u), open(gaps[1], Dir::V, v)],
            range: Some([u, v]),
            reach: Some([u, v]),
            walls,
        })
    }

    /// The ranges `x` of a trim met with the face's own. A trim along the upper end of them is
    /// read from a float below: a net is read from above at a line, so on a cut that would be the
    /// cut's other side, where the face is not. The float of a trim's end can be rounded out of the
    /// ranges: its place is in them, so it is read at the end that it is past.
    fn read(&self, x: [Ivl; 2]) -> [Ivl; 2] {
        let Some([u, v]) = self.range else {
            return x;
        };
        let one = |x: Ivl, of: Ivl| {
            let end = if x.lo > of.hi { of.hi } else { of.lo };
            let x = x.meet(of).unwrap_or_else(|| Ivl::from(end));
            if x.lo == of.hi {
                Ivl::new(x.hi.next_down(), x.hi)
            } else {
                x
            }
        };
        [one(x[0], u), one(x[1], v)]
    }

    /// What the surface steps by at the lines that the box `[u] x [v]` meets, along `u` and along
    /// `v`: a line on its end counts, as the surface there is read from either side. Exactly zero
    /// where the two sides of each line meet.
    ///
    /// So does a line within a slip of an end: two lines can be a float apart, as the last knots of
    /// a copy and the cut can. Of two cells that end on the one, each has the steps of both.
    ///
    /// `pay` is asked for the lost spans alone ([`Slits::lost`]), as many reads as there are; the
    /// rest is bounded by [`MAX_PATCHES`], a part of what the caller pays. Its error ends the walk.
    fn met<E>(
        &self,
        s: &Surface,
        [u, v]: [Ivl; 2],
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<[f64; 2], E> {
        let mut out = [0.0; 2];
        for (out, (dir, x, y)) in out.iter_mut().zip([(Dir::U, u, v), (Dir::V, v, u)]) {
            if of(self.slips, dir) == 0.0 && of(self.open, dir) == 0.0 {
                continue;
            }
            // A box on more patches than that is on none ([`patches`]).
            let most = 2 * MAX_PATCHES;
            let slip = of(self.slips, dir);
            let near = padded(x, slip);
            let lost = self.walls.on(dir, near);
            // `most` bounds this walk: no more looks at the stop flag than the caller's.
            let Ok(passed) = Passed::over(s, dir, (near.lo, near.hi), slip, lost, most, || {
                Ok::<_, Infallible>(())
            });
            let Some(passed) = passed.filter(|p| !p.many) else {
                *out = f64::INFINITY;
                continue;
            };
            let mut sum = 0.0;
            for &c in &passed.lines {
                let gap = self.apart(s, dir, c, y, pay)?;
                if gap != 0.0 {
                    sum = up(sum + gap);
                }
                if sum == f64::INFINITY {
                    break;
                }
            }
            *out = if passed.times == 1.0 || sum == 0.0 {
                sum
            } else {
                up(sum * passed.times)
            };
        }
        Ok(out)
    }

    /// What the two sides of the line `c` across `dir` are apart at most over the other
    /// parameter's range `y`: the gap of an open cut, and the way that each side's formula has
    /// from the line's float to its place. `pay` is asked as [`Slits::lost`] does.
    fn apart<E>(
        &self,
        s: &Surface,
        dir: Dir,
        c: f64,
        y: Ivl,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<f64, E> {
        let (open, slip) = (self.at(s, dir, c), of(self.slips, dir));
        if slip == 0.0 {
            return Ok(open);
        }
        // `fast` below has only the spans on either side: `way` is a lost span's own part.
        let way = self.lost(s, dir, c, y, pay)?.map(|l| l.way);
        if way.is_some_and(|w| !w.is_finite()) {
            return Ok(f64::INFINITY);
        }
        // Two parts, cut at `c`: the first is read from the float below it, by the span before it.
        let sides = Ivl::new(c.next_down(), c.next_up());
        let turned = |x: Ivl, y: Ivl| match dir {
            Dir::U => (x, y),
            Dir::V => (y, x),
        };
        let (u, v) = turned(sides, y);
        let Some(parts) = patches(s, u, v) else {
            return Ok(f64::INFINITY);
        };
        let mut fast = Ivl::from(0.0);
        for q in &parts {
            let (u, v) = turned(sides, turned(q.u, q.v).1);
            let u = Ser::<SMALL>::var_t(padded(u, self.slips[0]), 1);
            let v = Ser::var_s(padded(v, self.slips[1]), 1);
            let Ok(p) = patch::eval(s, &u, &v, q.near()) else {
                return Ok(f64::INFINITY);
            };
            fast = fast.hull(norm(p.map(|c| match dir {
                Dir::U => c.at(1, 0),
                Dir::V => c.at(0, 1),
            })));
        }
        let apart = Ivl::from(2.0 * slip) * fast + Ivl::from(open);
        Ok(way.map_or(apart, |w| apart + w).hi)
    }

    /// How many parts [`Slits::lost`] reads at most.
    fn lost_parts(&self, dir: Dir, c: f64, y: Ivl) -> usize {
        let other = match dir {
            Dir::U => Dir::V,
            Dir::V => Dir::U,
        };
        let across = self.walls.on(dir, Ivl::from(c)).len();
        across.saturating_mul(self.walls.on(other, y).len() + MAX_PATCHES)
    }

    /// What the spans across `dir` that have no float but `c` ([`lost_spans`]) are at most over the
    /// other parameter's range `y`. `None` where there are none, and no bound where they are not all
    /// told or are more than [`MAX_LOST_PARTS`]. `pay` is asked once, before the first formula is read, for
    /// as many as are read.
    fn lost<E>(
        &self,
        s: &Surface,
        dir: Dir,
        c: f64,
        y: Ivl,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Lost>, E> {
        let across = self.walls.on(dir, Ivl::from(c));
        if across.is_empty() && self.walls != Walls::Unknown {
            return Ok(None);
        }
        let turned = |x, y| match dir {
            Dir::U => (x, y),
            Dir::V => (y, x),
        };
        let (other, slip) = match dir {
            Dir::U => (Dir::V, self.slips[1]),
            Dir::V => (Dir::U, self.slips[0]),
        };
        let unread = Some(Lost {
            way: Ivl::whole(),
            area: Ivl::whole(),
            along: Ivl::whole(),
        });
        let beside = self.walls.on(other, y);
        if self.walls == Walls::Unknown || self.lost_parts(dir, c, y) > MAX_LOST_PARTS {
            return Ok(unread);
        }
        let (u, v) = turned(Ivl::from(c), y);
        let Some(parts) = patches(s, u, v) else {
            return Ok(unread);
        };
        // The parts of `y`, each with the place that its formula is read at.
        let mut along: Vec<(Ivl, f64)> = Vec::new();
        for q in &parts {
            let near = q.near();
            along.push(match dir {
                Dir::U => (padded(q.v, slip), near.y),
                Dir::V => (padded(q.u, slip), near.x),
            });
        }
        // A lost span is read on the net's own copy, by its own formula.
        let own = |[a, b]: [f64; 2]| (Ivl::new(a, b), a);
        along.extend(beside.iter().map(|&(_, span)| own(span)));
        pay(across.len().saturating_mul(along.len()) as u64)?;
        let length = |x: Ivl| Ivl::from(x.hi) - Ivl::from(x.lo);
        let (mut way, mut area, mut slowest) = (Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
        for &(_, span) in across {
            let (x, at) = own(span);
            let mut fastest = Ivl::from(0.0);
            for &(y, beside) in &along {
                let (u, v) = turned(x, y);
                let near = match dir {
                    Dir::U => Point2::new(at, beside),
                    Dir::V => Point2::new(beside, at),
                };
                let (us, vs) = (Ser::<SMALL>::var_t(u, 1), Ser::var_s(v, 1));
                let Ok(p) = patch::eval(s, &us, &vs, near) else {
                    return Ok(unread);
                };
                let speeds = (norm(p.map(|c| c.at(1, 0))), norm(p.map(|c| c.at(0, 1))));
                let (fast, slow) = match dir {
                    Dir::U => speeds,
                    Dir::V => (speeds.1, speeds.0),
                };
                fastest = fastest.hull(fast);
                slowest = slowest.hull(slow);
                area = area + length(x) * fast * slow * length(y);
            }
            way = way + length(x) * fastest;
        }
        Ok(Some(Lost {
            way,
            area,
            along: slowest,
        }))
    }

    /// The gap of the line `c` across `dir`: nothing where it is no open cut, or where the whole
    /// face is on one side of it. In a face too many periods long to tell its lines ([`untold`]) `c`
    /// stands for the lines of all copies ([`Passed`]).
    fn at(&self, s: &Surface, dir: Dir, c: f64) -> f64 {
        let open = of(self.open, dir);
        let inside = (self.range.map(|r| of(r, dir)))
            .is_none_or(|x| untold(s, dir, ends_too(x)) || (x.lo < c && c < x.hi));
        if open == 0.0 || !inside || cuts(s, dir, ends_too(Ivl::from(c))) == 0.0 {
            0.0
        } else {
            open
        }
    }
}

/// Bounds of the spans that have no float but one line's ([`Slits::lost`]).
#[derive(Clone, Copy, Debug)]
struct Lost {
    /// How far the surface moves over them. No cell reads them, so the two sides of the line are
    /// this far apart: a rounding where the net only has two knots near each other, and the height
    /// of a wall that stands over them.
    way: Ivl,
    area: Ivl,
    /// The surface's speed along the line: its rows there are these spans' ends.
    along: Ivl,
}

/// The lines of a face with a lost span on them ([`Slits::lost`]): a bound of its own, that no split
/// narrows.
#[derive(Clone, Debug, PartialEq)]
enum Walls {
    None,
    /// The spans that the face may reach across `u` and across `v`, in the order of their lines.
    On(Arc<[Vec<SpanAt>; 2]>),
    /// There may be some, not told one by one: too many, or on copies that cannot be told apart.
    Unknown,
}

impl Walls {
    /// Of a face over `[u] x [v]` whose lines may lie `slips` off their places. A line that a
    /// rounding of the range reaches counts. `poll` is asked as [`lost_spans_within`] does.
    fn of<E>(
        s: &Surface,
        slips: [f64; 2],
        [u, v]: [Ivl; 2],
        mut poll: impl FnMut() -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut out = [Vec::new(), Vec::new()];
        for (out, (dir, x)) in out.iter_mut().zip([(Dir::U, u), (Dir::V, v)]) {
            let slip = of(slips, dir);
            if slip == 0.0 {
                continue;
            }
            let near = padded(x, 2.0 * slip);
            let near = (near.lo, near.hi);
            match lost_spans_within(s, dir, near, 2.0 * slip, MAX_SEAM_PARTS, &mut poll)? {
                Some(all) => *out = all,
                None => return Ok(Self::Unknown),
            }
        }
        Ok(if out.iter().all(Vec::is_empty) {
            Self::None
        } else {
            Self::On(Arc::new(out))
        })
    }

    /// Those across `dir` on the lines in `x`.
    fn on(&self, dir: Dir, x: Ivl) -> &[SpanAt] {
        let Self::On(all) = self else {
            return &[];
        };
        let [u, v] = &**all;
        let all = match dir {
            Dir::U => u,
            Dir::V => v,
        };
        let from = all.partition_point(|l| l.0 < x.lo);
        let to = all.partition_point(|l| l.0 <= x.hi);
        all.get(from..to).unwrap_or_default()
    }
}

/// The most pairs of lost spans and parts across them that one place on a line is read over.
const MAX_LOST_PARTS: usize = 1 << 13;

/// The most numbers that [`Slits::of`] reads between two looks at the stop flag and the budget, but
/// for those of one trim, which are paid whole before it is read.
pub(crate) const BLOCK: usize = 1 << 10;

/// Counts the numbers of a walk and pays for them block by block: a walk over many small things is
/// charged as one over their numbers, and ends in the block where the budget does.
pub(crate) struct Toll<'x, P> {
    pay: &'x mut P,
    owed: usize,
}

impl<'x, P: FnMut(u64) -> Result<(), MassError>> Toll<'x, P> {
    pub(crate) fn new(pay: &'x mut P) -> Self {
        Self { pay, owed: 0 }
    }

    /// `n` numbers more, about to be read.
    pub(crate) fn add(&mut self, n: usize) -> Result<(), MassError> {
        self.owed = self.owed.saturating_add(n);
        if self.owed < BLOCK {
            return Ok(());
        }
        self.settle()
    }

    /// Pays what is counted so far.
    pub(crate) fn settle(&mut self) -> Result<(), MassError> {
        let owed = core::mem::take(&mut self.owed);
        (self.pay)(walked(owed))
    }
}

/// How many numbers a use's pcurve is read from, or the curve seen through its chart.
pub(crate) fn numbers(u: &UseGeom) -> usize {
    let of = |points: usize, rational: bool| points.saturating_mul(if rational { 2 } else { 1 });
    match u {
        UseGeom::Point(_) => 0,
        UseGeom::Pcurve { curve, .. } => match curve {
            Curve2::Nurbs(n) => of(n.points().len(), n.weights().is_some()),
            Curve2::OnChart(c) => match c.curve() {
                Curve::Nurbs(n) => of(n.points().len(), n.weights().is_some()),
                _ => 0,
            },
            _ => 0,
        },
    }
}

/// Widens the ranges `of` the loops of `face` by the joins between their uses.
fn joined<P: FnMut(u64) -> Result<(), MassError>>(
    face: Face<'_>,
    [u, v]: [&mut Ivl; 2],
    toll: &mut Toll<'_, P>,
) -> Result<(), MassError> {
    let periods = face_periods(face);
    let mut join = |e: Point2, to: Point2| {
        let raw = to - e;
        let (dx, dy) = (reduce(raw.x, periods.0), reduce(raw.y, periods.1));
        for (x, at, d, raw) in [(&mut *u, e.x, dx, raw.x), (&mut *v, e.y, dy, raw.y)] {
            if d != 0.0 {
                *x = x.hull(Ivl::from(at) + Ivl::from(d));
            }
            // A join over whole periods, which no finished body has: the face passes a
            // cut that no trim shows. As far each way, each cut near is inside.
            if d != raw {
                let over = Ivl::from(raw) - Ivl::from(d);
                *x = x.hull(*x + over).hull(*x - over);
            }
        }
    };
    for lp in face.loops() {
        // Where the loop's first pcurve starts, and where the last one read ends.
        let mut ends = None::<(Point2, Point2)>;
        for a in lp.uses() {
            // Two points of its pcurve.
            toll.add(16)?;
            let UseGeom::Pcurve { curve, interval } = a.geom() else {
                continue;
            };
            let (lo, hi) = (curve.point(interval.min()), curve.point(interval.max()));
            let (from, to) = match a.sense() {
                Sense::Forward => (lo, hi),
                Sense::Reversed => (hi, lo),
            };
            let first = ends.map_or(from, |(first, e)| {
                join(e, from);
                first
            });
            ends = Some((first, to));
        }
        if let Some((first, e)) = ends {
            join(e, first);
        }
    }
    Ok(())
}

/// A bound on the area of `s`, a net, over the span `[a, b]` of its knots across `dir` and the
/// range `over` of the other parameter; not finite where it cannot be read. `pay` is asked for
/// each patch before it is read, and for the lines between them block by block.
pub(crate) fn span_area<E>(
    s: &Surface,
    dir: Dir,
    [a, b]: [f64; 2],
    (lo, hi): (f64, f64),
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<f64, E> {
    let (other, axis) = match dir {
        Dir::U => (Dir::V, ParamAxis::V),
        Dir::V => (Dir::U, ParamAxis::U),
    };
    let Some(n) = s.net() else {
        return Ok(f64::INFINITY);
    };
    // Over more than the net's own copy, as often as the range has copies in it.
    let (first, last) = n.knot_vector(axis).ends();
    let times = match patch::copies(s, axis).period() {
        Some(p) if lo < first || last < hi => ((hi - lo) / p).ceil() + 1.0,
        _ => 1.0,
    };
    let (lo, hi) = if times == 1.0 {
        (lo, hi)
    } else {
        (first, last)
    };
    let mut block = 0;
    let lines = inner_lines_within(s, other, (lo, hi), MAX_SEAM_PARTS, || {
        pay(core::mem::replace(&mut block, walked(POLL)))
    })?;
    let Some(mut ends) = lines else {
        return Ok(f64::INFINITY);
    };
    ends.insert(0, lo);
    ends.push(hi);
    let mut area = Ivl::from(0.0);
    for w in ends.windows(2) {
        let [c, d] = *w else { continue };
        pay(work(1))?;
        // Both within their spans, whose high ends are the next ones' ([`Patch::near`]).
        let near = Patch {
            u: Ivl::new(a, b),
            v: Ivl::new(c, d),
        }
        .near();
        let across = (Ivl::new(a, b), near.x);
        let along = (Ivl::new(c, d), near.y);
        let ((u, nu), (v, nv)) = match dir {
            Dir::U => (across, along),
            Dir::V => (along, across),
        };
        let (us, vs) = (Ser::<SMALL>::var_t(u, 1), Ser::var_s(v, 1));
        let Ok(p) = patch::eval(s, &us, &vs, Point2::new(nu, nv)) else {
            return Ok(f64::INFINITY);
        };
        let speeds = norm(p.map(|c| c.at(1, 0))) * norm(p.map(|c| c.at(0, 1)));
        area = area + speeds * (Ivl::from(b) - Ivl::from(a)) * (Ivl::from(d) - Ivl::from(c));
    }
    let area = area * Ivl::from(times);
    Ok(if area.is_finite() {
        area.hi
    } else {
        f64::INFINITY
    })
}

/// The one of `[along u, along v]` that is along `dir`.
fn of<T: Copy>(x: [T; 2], dir: Dir) -> T {
    match dir {
        Dir::U => x[0],
        Dir::V => x[1],
    }
}

/// `x` a float further each way: what is strictly inside is in `x`, its ends included.
fn ends_too(x: Ivl) -> (f64, f64) {
    (x.lo.next_down(), x.hi.next_up())
}

/// The lines across a direction that a range passes, its ends included.
struct Passed {
    /// The lines, or for a range whose lines are not all told ([`untold`]) those of the net's own
    /// copy, the cut at its end with them: on each copy the two sides of a line are these, moved.
    lines: Vec<f64>,
    /// The range, or the net's own copy.
    over: (f64, f64),
    /// How many copies the range meets at most: one where the lines are all told.
    times: f64,
    /// Whether there are more lines than were asked for: then `lines` has none of them.
    many: bool,
}

impl Passed {
    /// Of a range whose lines may lie `slip` off their places.
    ///
    /// Copies start a period apart, so an open range of the length `L` holds less than
    /// `L / period + 1` places of the cut, and as many of each inner knot, and it meets less than
    /// `L / period + 2` copies. A line's float is in the range only where its place is in the range
    /// with `slip` added at each end. `None` where one copy cannot be told from the next at an end
    /// of the range: what stands for all of them is then a bound of none.
    ///
    /// The list never grows past `most` lines, and `poll` is asked as [`inner_lines_within`] does.
    fn over<E>(
        s: &Surface,
        dir: Dir,
        (lo, hi): (f64, f64),
        slip: f64,
        lost: &[SpanAt],
        most: usize,
        poll: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let (a, b) = ends_too(Ivl::new(lo, hi));
        let axis = axis_of(dir);
        let period = patch::copies(s, axis).period();
        let of = |lines: Option<Vec<f64>>, over, times| Self {
            many: lines.is_none(),
            lines: lines.unwrap_or_default(),
            over,
            times,
        };
        let (true, Some(n), Some(period)) = (untold(s, dir, (a, b)), s.net(), period) else {
            let mut lines = inner_lines_within(s, dir, (a, b), most, poll)?;
            // The walk should have each line with a lost span on it, but it goes over fewer copies
            // than that for the lost spans, and a span without its line is in no bound. A line counts
            // once, however many spans it has, and `most` ends this too.
            if let Some(all) = lines.as_mut().filter(|_| !lost.is_empty()) {
                let on = |x: &f64| lo <= *x && *x <= hi;
                let more = places(lost, |l| l.0).filter(on);
                all.extend(more.take(most.saturating_add(1)));
                all.sort_unstable_by(f64::total_cmp);
                all.dedup();
            }
            let lines = lines.filter(|all| all.len() <= most);
            return Ok(Some(of(lines, (lo, hi), 1.0)));
        };
        if untold(s, dir, (a, a)) || untold(s, dir, (b, b)) {
            return Ok(None);
        }
        let (first, last) = n.knot_vector(axis).ends();
        let length = Ivl::from(b) - Ivl::from(a) + Ivl::from(2.0 * slip);
        let lines = inner_lines_within(s, dir, (first, last.next_up()), most, poll)?;
        let times = (length / Ivl::from(period) + Ivl::from(2.0)).hi;
        Ok(Some(of(lines, (first, last), times)))
    }

    /// How many lines there are, for a count of the parts between them.
    const fn count(&self) -> usize {
        if self.many {
            usize::MAX
        } else {
            self.lines.len()
        }
    }
}

/// How many knots of a net's copies along `axis` a walk over a range `long` looks at, at most: on
/// the copies that the range meets and two more each way, a walk having [`MAX_PATCHES`] at most.
fn copies_knots(s: &Surface, axis: ParamAxis, long: f64) -> usize {
    let knots = s.net().map_or(0, |n| n.knots(axis).len());
    let copies = patch::copies(s, axis).period().map_or(0.0, |p| long / p);
    // A count past the walk's bound, or none, is its bound.
    let copies = if copies < MAX_PATCHES as f64 {
        copies.ceil() as usize
    } else {
        MAX_PATCHES
    };
    knots.saturating_mul(copies + 4)
}

/// Charges `meter` for the walks over `face`'s lines, the stop flag looked at first.
fn lines_paid<'x, 'm>(
    face: Face<'_>,
    meter: &'x mut Meter<'m>,
) -> impl FnMut(u64) -> Result<(), MassError> + use<'x, 'm> {
    let id = Entity::from(face.id());
    move |work| meter.charge(work).map_err(|x| fail(id, x))
}

/// A bound on the area between the two sides of all the lines that `face` passes ([`Slits`]), and
/// the largest `|z - z0|` there. The faces, strips and caps close only with it. `pay` is asked
/// before each walk ([`lines_paid`]); over more than [`MAX_SEAM_PARTS`] the bound is infinite.
fn seams(
    face: Face<'_>,
    flux: Flux,
    slits: &Slits,
    mut pay: impl FnMut(u64) -> Result<(), MassError>,
) -> Result<(Ivl, f64), MassError> {
    let s = face.surface();
    if slits.meet() {
        return Ok((Ivl::from(0.0), 0.0));
    }
    let whole = (Ivl::whole(), f64::INFINITY);
    let Some([u, v]) = slits.reach else {
        return Ok(whole);
    };
    let Some(uv) = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi) else {
        return Ok(whole);
    };
    // The box may read every control point of the net.
    let points = s.net().map_or(0, |n| {
        (n.knots(ParamAxis::U).len()).saturating_mul(n.knots(ParamAxis::V).len())
    });
    pay(walked(points))?;
    // Of what lies past an open end each part below adds its own height.
    let Some(far) = s.box_over(within_ends(s, uv)) else {
        return Ok(whole);
    };
    let mut far = reach(&far, flux);
    let (mut area, mut widest) = (Ivl::from(0.0), [Ivl::from(0.0); 2]);
    let mut passed = |dir, x: Ivl| {
        pay(1 + walked(copies_knots(s, axis_of(dir), x.hi - x.lo)))?;
        let slip = of(slits.slips, dir);
        let lost = slits.walls.on(dir, x);
        Passed::over(s, dir, (x.lo, x.hi), slip, lost, MAX_SEAM_PARTS, || pay(1))
    };
    let (Some(pu), Some(pv)) = (passed(Dir::U, u)?, passed(Dir::V, v)?) else {
        return Ok(whole);
    };
    let (pu, pv) = (&pu, &pv);
    let sides = |dir| of(slits.slips, dir) != 0.0 || of(slits.open, dir) != 0.0;
    // Every line against every part of the other direction, where a line's sides may be apart.
    let parts = [(Dir::U, pu, pv), (Dir::V, pv, pu)]
        .iter()
        .filter(|(dir, ..)| sides(*dir))
        .fold(0_usize, |n, (_, a, b)| {
            n.saturating_add(a.count().saturating_mul(b.count().saturating_add(1)))
        });
    if parts > MAX_SEAM_PARTS {
        return Ok(whole);
    }
    let a_part = 1 + walked(surface_knots(s));
    for (k, (across, along)) in [(pu, pv), (pv, pu)].into_iter().enumerate() {
        let dir = if k == 0 { Dir::U } else { Dir::V };
        if !sides(dir) {
            continue;
        }
        let pad = of(slits.slips, dir);
        let (lo, hi) = along.over;
        let open_ends = match if k == 0 { s.domain().v } else { s.domain().u } {
            ParamDomain::Bounded(d) => (d.min(), d.max()),
            _ => (f64::NEG_INFINITY, f64::INFINITY),
        };
        let mut ends = vec![lo];
        for (i, block) in along.lines.chunks(POLL).enumerate() {
            if i > 0 {
                pay(1)?;
            }
            ends.extend(block.iter().filter(|&&x| lo < x && x < hi));
        }
        ends.push(hi);
        for (i, &c) in across.lines.iter().enumerate() {
            // Lines with no gap pay for no part.
            if i > 0 && i.is_multiple_of(POLL) {
                pay(1)?;
            }
            let open = slits.at(s, dir, c);
            if pad == 0.0 && open == 0.0 {
                continue;
            }
            // The formulas of both sides of an open cut.
            let sides = if open == 0.0 {
                Ivl::from(c)
            } else {
                Ivl::new(c.next_down(), c.next_up())
            };
            for w in ends.windows(2) {
                let [a, b] = *w else { continue };
                pay(a_part)?;
                let (x, mut y) = (padded(sides, pad), Ivl::new(a, b));
                if along.times != 1.0 {
                    // The other copies' lines, moved to these, are a rounding off them.
                    y = padded(y, slits.slips[0].max(slits.slips[1]));
                }
                let [fast, slow] = speeds(face, if k == 0 { [x, y] } else { [y, x] })?;
                let speeds = if k == 0 { [fast, slow] } else { [slow, fast] };
                for (a, b) in [(a, b.min(open_ends.0)), (a.max(open_ends.1), b)] {
                    if a < b {
                        pay(a_part)?;
                        let y = Ivl::new(a, b);
                        let there = formula_box(s, if k == 0 { [x, y] } else { [y, x] });
                        far = far.max(there.map_or(f64::INFINITY, |b| reach(&b, flux)));
                    }
                }
                let along = Ivl::new(a, b);
                let lost = slits.lost(s, dir, c, along, &mut pay)?;
                let (gap, between) = sides_area((pad, open), speeds, lost, (a, b));
                area = area + between;
                if let Some(w) = widest.get_mut(k) {
                    *w = w.hull(gap);
                }
            }
        }
    }
    // Where a line along `u` meets one along `v`, the four-sided hole between the sides.
    let [gu, gv] = widest;
    let corner = cap_area(Ivl::from(2.0) * (gu + gv));
    area = area + corner * Ivl::from((pu.lines.len() * pv.lines.len()) as f64);
    // Each line over each copy across it, where the lines above stand for those of all copies.
    if (pu.times, pv.times) != (1.0, 1.0) {
        area = area * Ivl::from(pu.times) * Ivl::from(pv.times);
    }
    let far = (Ivl::from(far) + gu + gv).hi;
    Ok((area, far))
}

/// How far apart the two sides of a line are over `(a, b)` along it, at most, and the area between
/// them. The line's float is `pad` off its place, and the line is a cut `open` by that much. The
/// speeds are those of the spans on either side, across the line and along it.
///
/// Of the spans `lost` on the line, `speeds` has none. An open cut beside one starts at its end
/// row, which can be longer than the rows that `speeds` has.
fn sides_area(
    (pad, open): (f64, f64),
    [fast, slow]: [Ivl; 2],
    lost: Option<Lost>,
    (a, b): (f64, f64),
) -> (Ivl, Ivl) {
    let mut gap = Ivl::from(2.0 * pad) * fast;
    if open != 0.0 {
        gap = gap + Ivl::from(open);
    }
    let length = Ivl::from(b) - Ivl::from(a);
    match lost {
        None => (gap, gap * slow * length),
        Some(l) => (gap + l.way, gap * slow.hull(l.along) * length + l.area),
    }
}

/// The largest speeds of `face`'s surface along `u` and `v` over the box `[u] x [v]`, the formula
/// of each patch it meets read over all of it.
fn speeds(face: Face<'_>, [u, v]: [Ivl; 2]) -> Result<[Ivl; 2], MassError> {
    let Some(parts) = patches(face.surface(), u, v) else {
        return Ok([Ivl::whole(); 2]);
    };
    let (us, vs) = (Ser::<SMALL>::var_t(u, 1), Ser::var_s(v, 1));
    let mut out = [Ivl::from(0.0); 2];
    for q in &parts {
        let p = eval(face, &us, &vs, q.near())?;
        out[0] = out[0].hull(norm(p.map(|c| c.at(1, 0))));
        out[1] = out[1].hull(norm(p.map(|c| c.at(0, 1))));
    }
    Ok(out)
}

/// Whether any of the faces is procedural.
fn has_procedural(faces: &[(Face<'_>, f64)]) -> bool {
    (faces.iter()).any(|(f, _)| matches!(f.surface(), Surface::Procedural(_)))
}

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

/// The set of weighted faces, walked: the trims' points and the closed nets' lines are paid for.
/// With `rechart`, the faces [`rechart`] takes are taken whole.
#[cfg(test)]
fn prepare<'a>(
    faces: &[(Face<'a>, f64)],
    nets: Nets,
    rechart: bool,
    meter: &mut Meter<'_>,
) -> Result<Set<'a>, MassError> {
    prepare_beside(faces, nets, (rechart, None), meter)
}

/// [`prepare`] beside the faces already taken whole by their definition ([`screwed`]), whose
/// value is in the set's and which are not walked.
fn prepare_beside<'a>(
    faces: &[(Face<'a>, f64)],
    nets: Nets,
    (rechart, screwed): (bool, Option<&screwed::Whole>),
    meter: &mut Meter<'_>,
) -> Result<Set<'a>, MassError> {
    balanced(faces)?;
    refuse_procedural(faces, nets)?;
    let flux = Flux::of(set_box(faces)?);
    let mut data = Vec::new();
    let mut areas = Ivl::from(0.0);
    let mut reach_all = 0.0_f64;
    let mut whole = screwed.map_or_else(|| Ivl::from(0.0), |x| x.value);
    let mut recharted = false;
    for (k, &(f, w)) in faces.iter().enumerate() {
        if is_taken(screwed, k) {
            continue;
        }
        let slits = Slits::of(f, lines_paid(f, meter))?;
        let (pieces, strips, caps) = walk(f, flux, &slits, meter)?;
        let (between, far) = seams(f, flux, &slits, lines_paid(f, meter))?;
        areas = areas + (caps + between) * Ivl::from(w.abs());
        reach_all = reach_all.max(far);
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
            slits,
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

/// Whether face `k` of a set was taken whole by its definition.
fn is_taken(screwed: Option<&screwed::Whole>, k: usize) -> bool {
    screwed.is_some_and(|x| x.taken.get(k) == Some(&true))
}

fn engine<'a, 'm>(
    faces: &[(Face<'a>, f64)],
    meter: Meter<'m>,
    nets: Nets,
    rechart: bool,
    start: Start,
) -> Result<Engine<'a, 'm>, MassError> {
    engine_beside(faces, meter, nets, (rechart, None), start)
}

/// [`engine`] beside the faces already taken whole ([`prepare_beside`]).
fn engine_beside<'a, 'm>(
    faces: &[(Face<'a>, f64)],
    mut meter: Meter<'m>,
    nets: Nets,
    whole: (bool, Option<&screwed::Whole>),
    start: Start,
) -> Result<Engine<'a, 'm>, MassError> {
    let set = prepare_beside(faces, nets, whole, &mut meter)?;
    build(set, meter, start)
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
#[derive(Clone, Copy, PartialEq)]
enum Goal {
    /// This width, until little progress toward it is observed ([`Engine::floored`]).
    Width(f64),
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
/// than it), the cells alone run too and the two enclosures, both true, are intersected
/// ([`both_of`]): the result is never less certain than the cells' alone.
fn settle(
    faces: &[(Face<'_>, f64)],
    budget: &mut Budget,
    stop: &Stop,
    (nets, start): (Nets, Start),
    goal: Goal,
    done: impl Fn(Ivl) -> bool,
) -> Result<(Ivl, Settle, usize), MassError> {
    // A width is asked of the volume with the definitions: the walls a screw sweeps are taken by
    // theirs, and have no net to pad for.
    let screwed = match (goal, nets) {
        (Goal::Width(w), Nets::Refused) if has_procedural(faces) => {
            let flux = Flux::of(set_box(faces)?);
            screwed::whole(faces, flux, w, &mut Meter::new(budget, stop))?
        }
        _ => None,
    };
    let screwed = screwed.as_ref();
    let pad = if nets == Nets::Refused {
        let left: Vec<_> = (faces.iter().enumerate())
            .filter(|&(k, _)| !is_taken(screwed, k))
            .map(|(_, f)| *f)
            .collect();
        net_pad(&left)?
    } else {
        0.0
    };
    let done = |x: Ivl| done(padded(x, pad));
    let spent = |inner: Ivl, corners: f64| goal == Goal::Sign && signless(inner, corners, pad);
    let asked = match goal {
        // At zero, what is asked is the narrowest.
        Goal::Width(w) if w > 0.0 => Some((w, pad)),
        _ => None,
    };
    // At the cell cap a caller that asks for a sign takes any, firm or not.
    let accepts = |x: Ivl| {
        let x = padded(x, pad);
        matches!(goal, Goal::Width(_)) || x.lo > 0.0 || x.hi < 0.0
    };
    let how = (nets, start, asked, screwed);
    let (v, settle, cells) = settle_nets(faces, budget, stop, how, done, (spent, accepts))?;
    Ok((padded(v, pad), settle, cells))
}

/// [`settle`] before the nets' pad.
fn settle_nets(
    faces: &[(Face<'_>, f64)],
    budget: &mut Budget,
    stop: &Stop,
    (nets, start, asked, screwed): (Nets, Start, Option<(f64, f64)>, Option<&screwed::Whole>),
    done: impl Fn(Ivl) -> bool,
    (spent, accepts): (impl Fn(Ivl, f64) -> bool, impl Fn(Ivl) -> bool),
) -> Result<(Ivl, Settle, usize), MassError> {
    let (v, settle, cells, recharted) = {
        let whole = (true, screwed);
        let mut e = engine_beside(faces, Meter::new(budget, stop), nets, whole, start)?;
        e.asked = asked;
        let (v, settle) = e.run_unless(&done, &spent, &accepts)?;
        (v, settle, e.cells.len(), e.set.recharted)
    };
    if done(v) || !recharted {
        return Ok((v, settle, cells));
    }
    let whole = (false, screwed);
    let mut e = engine_beside(faces, Meter::new(budget, stop), nets, whole, start)?;
    e.asked = asked;
    let with = |w: Ivl| Ivl::new(v.lo.max(w.lo), v.hi.min(w.hi));
    let (w, settle) = e.run_unless(&done, &spent, |w| accepts(with(w)))?;
    let both = both_of(v, w)?;
    let settle = if done(both) { Settle::Reached } else { settle };
    Ok((both, settle, cells + e.cells.len()))
}

/// The common part of two enclosures of one volume, neither padded yet. Each is rounded outward,
/// so two correct ones have one: where it is empty an enclosure is wrong, and its ends, the wrong
/// way round, would pass for a narrow range with a sign.
///
/// # Errors
///
/// [`MassDefect::RangesApart`].
fn both_of(v: Ivl, w: Ivl) -> Result<Ivl, MassError> {
    let both = Ivl::new(v.lo.max(w.lo), v.hi.min(w.hi));
    if both.lo > both.hi {
        return Err(MassError::Defect(MassDefect::RangesApart));
    }
    Ok(both)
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
        cap: CELL_BUDGET,
        heap: BinaryHeap::new(),
        seq: 0,
        lo: 0.0,
        hi: 0.0,
        open: 0,
        drift: 0.0,
        memo: Memo::new(),
        spans: BTreeMap::new(),
        asked: None,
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
                stuck: false,
            };
            if done.is_some() {
                e.insert(cell);
            } else {
                e.add(cell.kind, a, b, 0)?;
            }
        }
    }
    // With faces taken whole the cells alone run after this ([`settle_nets`]) and may decide it:
    // going on here would only put that off.
    if start == Start::Columns && !e.set.recharted {
        e.cap = sign_cap(e.cells.len());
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

/// The change set walked (`change_parts`), or `None` when nothing differs; its walks are paid as
/// [`prepare`]'s.
fn change_set<'a>(
    before: &'a Brep,
    after: &'a Brep,
    shell: ShellId,
    nets: Nets,
    meter: &mut Meter<'_>,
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
        let slits = Slits::of(p.face, lines_paid(p.face, meter))?;
        let mut poles = Poles::default();
        for &lp in &p.loops {
            let w = walk_loop(p.face, lp, flux, (&slits, &mut poles), caps, meter)?;
            pieces.extend(w.pieces);
            strips.extend(w.strips);
            caps = w.caps;
        }
        let (between, far) = seams(p.face, flux, &slits, lines_paid(p.face, meter))?;
        areas = areas + (caps + between) * Ivl::from(p.weight.abs());
        reach_all = reach_all.max(far);
        for s in &strips {
            reach_all = reach_all.max(s.reach);
        }
        walked.push((pieces, strips, slits));
    }
    // A face's two versions share one base, over both's pieces (their surface is one).
    let mut groups: BTreeMap<usize, (&Surface, Vec<Extent>)> = BTreeMap::new();
    for (p, (pieces, ..)) in parts.iter().zip(&walked) {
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
    for (p, (pieces, strips, slits)) in parts.iter().zip(walked) {
        let base = bases.get(&p.group).copied().unwrap_or(0.0);
        data.push(FaceData {
            face: p.face,
            weight: p.weight,
            base,
            slits,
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
                held: st.held,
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
    // The curve itself, not its shape. `-0.0` and `0.0` are one end.
    let key = |c: &Curve2, lo: f64, hi: f64| {
        let at = std::ptr::from_ref(c).addr();
        (at, key_bits(lo), key_bits(hi))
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
        Goal::Width(width),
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
/// do not close, a face with no box; [`MassDefect::RangesApart`] when two enclosures of the
/// volume contradict each other; the budget and the stop flag.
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
            let ends = |x: Ivl| decided(x) || inside(x, t);
            let (v, _) = e.run_unless(ends, |x, c| spent(x, c, t), ends)?;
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
        let with = |w: Ivl| Ivl::new(v.lo.max(w.lo), v.hi.min(w.hi));
        let (w, _) = e.run_unless(
            |x| decided(x) || (thin.is_some() && inside(x, t)),
            |x, c| {
                if thin.is_some() {
                    spent(x, c, t)
                } else {
                    signless(x, c, pad)
                }
            },
            |w| decided(with(w)) || (thin.is_some() && inside(with(w), t)),
        )?;
        both_of(v, w)?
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
    let mut meter = Meter::new(budget, stop);
    let Some(set) = change_set(before, after, shell, Nets::Read, &mut meter)? else {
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
    let mut e = build(set, meter, Start::Spans)?;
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

/// The outer one of `shells`, the shells of one region with a finite volume, and the others,
/// the linings of its voids, in the order given. The outer shell is the one whose
/// [`volume_sign`] is [`Sign::Positive`], and every other one has to be [`Sign::Negative`].
///
/// `None` where that does not tell them apart: no shell at all, none that is positive, a
/// second positive one, or one that is [`Sign::Zero`]. The signs are read in order, and none
/// after the one that shows it.
///
/// A single shell bounds the region alone. It is the outer one without its sign being read, so
/// nothing is charged and a shell that is inside out is not noticed ([`outward`] checks that).
///
/// # Errors
///
/// As [`volume_sign`].
pub fn outer_shell<'b>(
    body: &Brep,
    shells: &[Shell<'b>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Shell<'b>, Vec<Shell<'b>>)>, MassError> {
    if let [only] = shells {
        return Ok(Some((*only, Vec::new())));
    }
    let mut outer = None;
    let mut voids = Vec::new();
    for &shell in shells {
        match volume_sign(body, shell.id(), &mut Scratch::new(), budget, stop)? {
            Sign::Positive if outer.is_none() => outer = Some(shell),
            Sign::Negative => voids.push(shell),
            Sign::Positive | Sign::Zero => return Ok(None),
        }
    }
    Ok(outer.map(|outer| (outer, voids)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;
    use crate::breaks::{Of, curve_joins};

    #[test]
    fn two_enclosures_of_one_volume_with_no_common_part_are_an_error() {
        let at = |v: Ivl, w: Ivl| both_of(v, w).map(|r| (r.lo.to_bits(), r.hi.to_bits()));
        let is = |lo: f64, hi: f64| Ok((lo.to_bits(), hi.to_bits()));
        let apart = Err(MassError::Defect(MassDefect::RangesApart));
        // One volume cannot be in both: the ends the wrong way round would read as `[1, -1]`.
        assert_eq!(at(Ivl::new(1.0, 2.0), Ivl::new(-2.0, -1.0)), apart);
        assert_eq!(at(Ivl::new(-2.0, -1.0), Ivl::new(1.0, 2.0)), apart);
        assert_eq!(
            at(Ivl::new(1.0, 1.0), Ivl::new(1.0_f64.next_up(), 2.0)),
            apart
        );
        // A common end is a common part.
        assert_eq!(at(Ivl::new(1.0, 2.0), Ivl::new(2.0, 3.0)), is(2.0, 2.0));
        assert_eq!(at(Ivl::new(1.0, 4.0), Ivl::new(2.0, 3.0)), is(2.0, 3.0));
        assert_eq!(at(Ivl::new(-1.0, 2.0), Ivl::whole()), is(-1.0, 2.0));
    }

    #[test]
    fn a_winding_strip_needs_no_halvings_to_cover_every_lift() {
        use core::f64::consts::TAU;
        use scx_curve::{Circle, OnChart};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_surface::{Cone, Cylinder, Plane};

        let frame = Frame::new(Point3::new(1.0, 3.0, 7.0), Vec3::Y, Vec3::Z).unwrap();
        let r = Length::from_mm(2.0);
        let end = 200.0 * TAU;
        for s in [
            Surface::Cylinder(Cylinder::new(frame, r, Sense::Forward).unwrap()),
            Surface::Cone(Cone::new(frame, r, 0.4, Sense::Forward).unwrap()),
        ] {
            let circle = Curve::Circle(Circle::new(frame, r, Sense::Forward).unwrap());
            let u = 200.0 * s.domain().u.period().unwrap();
            let ends = [Point2::new(0.0, 0.0), Point2::new(u, 0.0)];
            let over = Extent1d::new(0.0, end).unwrap();
            let pc = OnChart::new(circle.clone(), s.chart().unwrap(), over, ends).unwrap();
            let trim = pc.enclose_over(0.0, end);
            assert!(!trim.x.is_finite() && trim.y.is_finite());
            let curve = Curve2::from(pc);
            let b = trim_box(&s, &curve, (0.0, end), 0).unwrap();
            for i in 0..4 {
                assert!(b.contains_point(circle.point(f64::from(i) * TAU / 4.0), 0.0));
            }
            // An unbounded u on a plane cannot be replaced by a turn.
            let plane = Surface::Plane(Plane::new(frame));
            assert!(trim_box(&plane, &curve, (0.0, end), 0).is_none());
        }
    }

    /// Where a pcurve's angle has no range, the whole turn at its heights holds the surface at
    /// every parameter: 200 turns, wobbling in height, on a cylinder and on cones that open
    /// either way, on both senses, turned, at the origin and 1e5 from it. The heights of the
    /// cones' curves go through the tip.
    #[test]
    fn a_whole_turn_holds_a_winding_curve_through_the_tip() {
        use core::f64::consts::TAU;
        use scx_curve::{Circle, OnChart};
        use scx_num::extent1d::Extent1d;
        use scx_num::fmath::tan;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_surface::{Cone, Cylinder};

        let mm = Length::from_mm;
        let end = 200.0 * TAU;
        let over = Extent1d::new(0.0, end).unwrap();
        let axis = Vec3::new(1.0, 2.0, 3.0);
        for origin in [Point3::ORIGIN, Point3::new(1e5, -7e4, 3e4)] {
            let frame = Frame::new(origin, axis, Vec3::new(3.0, 0.0, -1.0)).unwrap();
            for sense in [Sense::Forward, Sense::Reversed] {
                // The radius and the height of the tip, where there is one.
                for (s, tip) in [
                    (
                        Surface::from(Cylinder::new(frame, mm(2.0), sense).unwrap()),
                        0.0,
                    ),
                    (
                        Cone::new(frame, mm(2.0), 0.4, sense).unwrap().into(),
                        -2.0 / tan(0.4),
                    ),
                    (
                        Cone::new(frame, mm(2.0), -0.4, sense).unwrap().into(),
                        2.0 / tan(0.4),
                    ),
                ] {
                    let along = frame.z().as_vec() * (tip * sense.sign());
                    let tilted = axis + Vec3::new(0.9, -0.3, 0.2);
                    let at = Frame::new(origin + along, tilted, Vec3::X).unwrap();
                    let circle = Circle::new(at, mm(1.5), Sense::Forward).unwrap();
                    let u = 200.0 * s.domain().u.period().unwrap();
                    let ends = [Point2::new(0.0, tip), Point2::new(u, tip)];
                    let pc = OnChart::new(circle.into(), s.chart().unwrap(), over, ends).unwrap();
                    let trim = pc.enclose_over(0.0, end);
                    assert!(!trim.x.is_finite());
                    assert!(trim.y.lo < tip && tip < trim.y.hi, "{trim:?} {tip}");
                    let curve = Curve2::from(pc);
                    let b = trim_box(&s, &curve, (0.0, end), 0).unwrap();
                    for i in 0..5000 {
                        let p = s.point(curve.point(end * f64::from(i) / 5000.0));
                        assert!(b.contains_point(p, 1e-10), "{s:?} {i}: {p:?} {b:?}");
                    }
                }
            }
        }
    }

    /// An edge of up to a turn and a half is boxed by its pieces, as it was before there was a
    /// [`whole_turn`], and half a turn has half the cylinder's box; past that the turn is taken.
    #[test]
    fn part_of_a_turn_keeps_its_own_box() {
        use core::f64::consts::PI;
        use scx_curve::{Circle, OnChart};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_surface::Cylinder;

        let r = Length::from_mm(2.0);
        let s = Surface::from(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
        let u = s.domain().u.period().unwrap();
        let circle = Circle::new(Frame::WORLD, r, Sense::Forward).unwrap();
        for (turns, low, whole) in [
            (0.5, 0.0, false),
            (1.0, -2.0, false),
            (1.49, -2.0, false),
            (1.51, -2.0, true),
            (3.0, -2.0, true),
        ] {
            let over = Extent1d::new(0.0, 2.0 * PI * turns).unwrap();
            let ends = [Point2::new(0.0, 0.0), Point2::new(turns * u, 0.0)];
            let pc = OnChart::new(circle.into(), s.chart().unwrap(), over, ends).unwrap();
            let curve = Curve2::from(pc);
            assert_eq!(
                whole_turn(&s, &curve, (0.0, over.max()), Ivl::from(0.0)).is_some(),
                whole,
                "{turns}"
            );
            let b = trim_box(&s, &curve, (0.0, over.max()), SPLITS).unwrap();
            assert!((b.min().y - low).abs() < 0.3, "{turns}: {b:?}");
        }
    }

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

    /// A net closed along `u` with the period 32.
    fn period_32() -> Surface {
        use scx_nurbs_surface::Net;
        let points: Vec<[f64; 3]> = [[0.0, 0.0], [1.0, 1.0], [0.0, 0.0]]
            .iter()
            .flat_map(|p| [0.0, 1.0].map(|z| [p[0], p[1], z]))
            .collect();
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 32.0, 32.0, 32.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()))
    }

    /// The area at a face's lines is over every copy's, also where the face runs over more
    /// periods than one range tells the lines of.
    #[test]
    fn the_lines_of_a_long_face_are_all_found() {
        let s = period_32();
        for turns in [1.0, 31.0, 32.0, 33.0, 64.0, 65.0, 200.0] {
            for from in [0.0, -96.0, -7.5 * 32.0] {
                let over = (from, from + 32.0 * turns);
                let passed = passed(&s, Dir::U, over, 0.0).unwrap();
                let first = (over.0 / 32.0).ceil() as i64;
                let last = (over.1 / 32.0).floor() as i64;
                let want: Vec<f64> = (first..=last).map(|k| k as f64 * 32.0).collect();
                if turns < 64.0 {
                    assert_eq!((passed.lines, passed.times), (want, 1.0), "{over:?}");
                    continue;
                }
                let counted = passed.lines.len() as f64 * passed.times;
                let n = want.len() as f64;
                assert!(n <= counted && counted < n + 2.5, "{over:?}: {counted}");
            }
        }
    }

    /// The one cell from `v = 0` to the path through four `points`, on `face`, at each order, and
    /// whether the path's joins are told: once the plain path, and once on another parameter.
    fn cells_over(face: Face<'_>, points: &[[f64; 2]]) -> Vec<(bool, usize, Ivl)> {
        use scx_curve::{Chart, ChartKind, OnChart, ParamShift, shifted_nurbs};
        let plain = polyline(points.to_vec());
        // The same path through a plane's chart, on the parameter that `shift` gives.
        let shift = ParamShift::try_affine(0.1, 1.0 / 3.0).unwrap();
        let Curve2::Nurbs(n) = &plain else { panic!() };
        let c = scx_nurbs::NurbsCurve::new(
            n.knot_vector().clone(),
            points.iter().map(|&[u, v]| [u, v, 0.0]).collect(),
            None,
        );
        let c = shifted_nurbs(&c.unwrap(), ParamShift::NONE).unwrap();
        let chart = Chart::new(
            scx_num::frame::Frame::WORLD,
            Sense::Forward,
            ChartKind::Plane,
        );
        let ends = [points[0], points[3]].map(|[u, v]| Point2::new(u, v));
        let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let on = OnChart::new(Curve::Nurbs(Arc::new(c)), chart.unwrap(), over, ends).unwrap();
        let moved = Curve2::OnChart(Arc::new(on.reparametrized(shift).unwrap()));
        let mut out = Vec::new();
        for (c, told) in [(&plain, true), (&moved, false)] {
            let (lo, hi) = if told {
                (0.0, 1.0)
            } else {
                (shift.apply(0.0), shift.apply(1.0))
            };
            let mut set = one_face(face, vec![piece_of(c, (lo, hi))], Vec::new());
            let joins = if told {
                sure_joins(c, lo, hi)
            } else {
                Vec::new()
            };
            let corners = Corners::of(c, lo, hi, ORDER);
            assert_eq!(joins.len() == 2, told);
            assert_eq!(corners.within(lo, hi, 1), !told);
            set.faces[0].piece_joins = vec![joins];
            set.faces[0].piece_corners = vec![Arc::new(corners)];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut e = unlaid(set, Meter::new(&mut budget, &stop));
            for order in [FIRST_ORDER, ORDER] {
                let mut cell = Cell {
                    kind: Kind::Span {
                        face: 0,
                        piece: 0,
                        a: End::Const(0.0),
                        b: End::Curve,
                        s0: 0.0,
                        s1: 1.0,
                        order,
                    },
                    t0: lo,
                    t1: hi,
                    depth: 0,
                    value: Ivl::whole(),
                    rem: 0.0,
                    split_t: true,
                    stuck: false,
                };
                e.evaluate(&mut cell).unwrap();
                out.push((told, order, cell.value));
            }
        }
        out
    }

    /// The same where the trim passes the crease by less than `cut_rounding`, so that one formula
    /// reads the cell and [`rim`] bounds what it leaves out: without that bound the cell of the
    /// moved trim misses.
    #[test]
    fn a_rim_past_a_crease_holds_what_its_formula_leaves_out() {
        let (d, short, steep) = (6e-13, 1e-10, 1e6);
        let s = creased(
            &[(0.0, 0.0), (1.0, 1.0), (1.0 + short, 1.0 + short * steep)],
            Dir::V,
            false,
        );
        let (b, top) = topped(s);
        let face = b.faces().find(|f| f.id() == top).unwrap();
        let points: Vec<[f64; 2]> = [-d, d, d, -d]
            .into_iter()
            .zip(0..)
            .map(|(y, i)| [f64::from(i) / 3.0, 1.0 + y])
            .collect();
        // `h` times the mean place across the crease: `v` before it, `steep` times as far past it.
        let exact = -4.0 * (1.0 + d / 3.0 + (steep - 1.0) * d / 2.0);
        for (told, order, v) in cells_over(face, &points) {
            assert!(
                v.lo <= exact && exact <= v.hi,
                "{told} {order}: {v:?} {exact}"
            );
            // By its parts it is as wide as the two slopes are apart.
            assert!(v.hi - v.lo < 1e-4, "{told} {order}: {v:?}");
        }
    }

    /// Many values add up to their own widths and a rounding of the sum, not one of each; and one
    /// without a bound leaves the sum without one.
    #[test]
    fn a_sum_of_many_cells_rounds_once() {
        // Whole numbers of `2^-60`, so that the exact sums are integers.
        let unit = 1.0 / (1_u64 << 60) as f64;
        let cells: Vec<(i128, i128)> = (0..50_000_i128)
            .map(|i| {
                let at = (i * 7_919 % 1_000_003 - 500_000) * (1 << 30) + i;
                (at, at + i % 3)
            })
            .collect();
        let value = |&(a, b): &(i128, i128)| Ivl::new(a as f64 * unit, b as f64 * unit);
        let exact = (cells.iter()).fold((0, 0), |s: (i128, i128), c| (s.0 + c.0, s.1 + c.1));
        let mut looks = 0;
        let look = || {
            looks += 1;
            Ok::<_, ()>(())
        };
        let sum = summed(Ivl::from(0.0), cells.iter().map(value), look).unwrap();
        assert_eq!(looks, cells.len().div_ceil(POLL));
        let told = |x: f64| (x / unit) as i128;
        assert!(
            told(sum.lo) <= exact.0 && exact.1 <= told(sum.hi),
            "{sum:?} {exact:?}"
        );
        let wide = (sum.hi - sum.lo) - (exact.1 - exact.0) as f64 * unit;
        assert!(wide <= 8.0 * f64::EPSILON * sum.mag(), "{wide:e} {sum:?}");
        let one_by_one = cells.iter().map(value).fold(Ivl::from(0.0), |a, v| a + v);
        assert!(one_by_one.hi - one_by_one.lo > sum.hi - sum.lo);
        let open = [Ivl::from(1.0), Ivl::whole(), Ivl::from(2.0)];
        let sum = summed(Ivl::from(0.0), open.into_iter(), || Ok::<_, ()>(()));
        assert!(!sum.unwrap().is_finite());
        let over = [Ivl::from(f64::MAX), Ivl::from(f64::MAX)];
        let sum = summed(Ivl::from(0.0), over.into_iter(), || Ok::<_, ()>(()));
        assert_eq!(sum.unwrap().hi, f64::INFINITY);
        let stopped = summed(Ivl::from(0.0), cells.iter().map(value), || Err(()));
        assert_eq!(stopped, Err(()));
    }

    /// A cell on a crease holds its integral with joins of its trim inside: told ones, and those of
    /// a trim on another parameter, at no float. In the middle the trim runs along the line, so its
    /// derivative there alone would say that the cell is empty.
    #[test]
    fn a_cell_on_a_crease_holds_what_its_trim_does_across_its_joins() {
        use scx_curve::{Chart, ChartKind, OnChart, ParamShift, shifted_nurbs};
        let (d, short, steep) = (3e-12, 1e-10, 1e6);
        let s = creased(
            &[(0.0, 0.0), (1.0, 1.0), (1.0 + short, 1.0 + short * steep)],
            Dir::U,
            false,
        );
        let (b, top) = topped(s);
        let face = b.faces().find(|f| f.id() == top).unwrap();
        let points = [-d, d, d, -d].into_iter().zip(0..);
        let points: Vec<[f64; 2]> = points
            .map(|(x, i)| [1.0 + x, 0.1 + 0.8 * f64::from(i) / 3.0])
            .collect();
        let plain = polyline(points.clone());
        // The same path through a plane's chart, on the parameter that `shift` gives.
        let shift = ParamShift::try_affine(0.1, 1.0 / 3.0).unwrap();
        let Curve2::Nurbs(n) = &plain else { panic!() };
        let c = scx_nurbs::NurbsCurve::new(
            n.knot_vector().clone(),
            points.iter().map(|&[u, v]| [u, v, 0.0]).collect(),
            None,
        );
        let c = shifted_nurbs(&c.unwrap(), ParamShift::NONE).unwrap();
        let chart = Chart::new(
            scx_num::frame::Frame::WORLD,
            Sense::Forward,
            ChartKind::Plane,
        );
        let ends = [points[0], points[3]].map(|[u, v]| Point2::new(u, v));
        let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let on = OnChart::new(Curve::Nurbs(Arc::new(c)), chart.unwrap(), over, ends).unwrap();
        let moved = Curve2::OnChart(Arc::new(on.reparametrized(shift).unwrap()));
        // `h x_u u' v`, `h = -4`, `x_u` one before the line and `steep` past it.
        let area = |a: f64, b: f64| (b - a) * (0.1 + 0.4 * (a + b));
        let sides = |low: f64, high: f64| low + steep * high;
        let rise = sides(area(0.0, 1.0 / 6.0), area(1.0 / 6.0, 1.0 / 3.0));
        let fall = sides(area(5.0 / 6.0, 1.0), area(2.0 / 3.0, 5.0 / 6.0));
        let exact = -4.0 * 6.0 * d * (rise - fall);
        assert!(exact > 4e-6);
        for (c, told) in [(&plain, true), (&moved, false)] {
            let (lo, hi) = if told {
                (0.0, 1.0)
            } else {
                (shift.apply(0.0), shift.apply(1.0))
            };
            let mut set = one_face(face, vec![piece_of(c, (lo, hi))], Vec::new());
            let joins = if told {
                sure_joins(c, lo, hi)
            } else {
                Vec::new()
            };
            let corners = Corners::of(c, lo, hi, ORDER);
            assert_eq!(joins.len() == 2, told);
            assert_eq!(corners.within(lo, hi, 1), !told);
            set.faces[0].piece_joins = vec![joins];
            set.faces[0].piece_corners = vec![Arc::new(corners)];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut e = unlaid(set, Meter::new(&mut budget, &stop));
            for order in [FIRST_ORDER, ORDER] {
                let mut cell = Cell {
                    kind: Kind::Span {
                        face: 0,
                        piece: 0,
                        a: End::Const(0.0),
                        b: End::Curve,
                        s0: 0.0,
                        s1: 1.0,
                        order,
                    },
                    t0: lo,
                    t1: hi,
                    depth: 0,
                    value: Ivl::whole(),
                    rem: 0.0,
                    split_t: true,
                    stuck: false,
                };
                e.evaluate(&mut cell).unwrap();
                let v = cell.value;
                // The trim's floats are `1e-16` off its numbers, which the steep span makes `4e-10`.
                let near = Ivl::new(v.lo - 2e-9, v.hi + 2e-9);
                assert!(
                    near.lo <= exact && exact <= near.hi,
                    "{told} {order}: {v:?} {exact:e}"
                );
                assert!(v.hi - v.lo < 1e-3, "{told} {order}: {v:?}");
            }
        }
    }

    /// Where the copies cannot be told apart no list says that nothing is crossed: at `2^53` periods
    /// a walk over them did not end. The same past the turns whose arcs are listed.
    #[test]
    fn lines_that_cannot_be_told_are_crossed() {
        const M: f64 = 9_007_199_254_740_992.0;
        let s = period_32();
        let turned = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Cone, 1, 1);
        let turned = turned.unwrap().draft.finish(&scx_brep::Document::default());
        let turned = turned.map_err(|u| u.cause).unwrap().0;
        let cone = (turned.faces())
            .map(|f| f.surface().clone())
            .find(|s| matches!(s, Surface::Cone(_)))
            .unwrap();
        for (s, lo, hi) in [
            (&s, 32.0 * (M - 2.0), 32.0 * (M - 1.0)),
            (&s, -32.0 * (M - 1.0), -32.0 * (M - 2.0)),
            (&s, 3200.0, 3200.0 + 64.0 * 32.0),
            (&cone, 0.0, 1e6),
        ] {
            let u = Ivl::new(lo, hi);
            assert_eq!(rough(s, Dir::U, lo, hi), None);
            assert!(crosses(s, Dir::U, u) && patches(s, u, Ivl::new(0.2, 0.3)).is_none());
            // Places to split at: none, and the search ends.
            assert!(surface_breaks(s, Dir::U, lo, hi).len() <= 1);
        }
        let far = (32.0 * (M - 2.0), 32.0 * (M - 1.0));
        assert!(passed(&s, Dir::U, far, 1.0).is_none());
        // Lines from the base that cannot be told: one span, which is found to cross them.
        let long = turned_on_v();
        let v = Ivl::new(5000.0, 5000.5);
        assert_eq!(column_spans(&long, 0.0, v, None).len(), 1);
        assert!(crosses(&long, Dir::V, v.hull(Ivl::from(0.0))));
    }

    /// [`period_32`]'s kind of net closed along `v`, with the period 1.
    fn turned_on_v() -> Surface {
        creased(&[(0.0, 0.0), (0.5, 1.0), (1.0, 0.0)], Dir::V, true)
    }

    /// A net at `z = 1` of degree (1, 1) with the speed 1 across `dir`, and along `dir` the
    /// polyline through `rows`, each a knot and the place there.
    fn creased(rows: &[(f64, f64)], dir: Dir, closed: bool) -> Surface {
        use scx_nurbs_surface::Net;
        let ends = |k: Vec<f64>| {
            let (a, b) = (k[0], k[k.len() - 1]);
            KnotVector::new(1, [vec![a], k, vec![b]].concat()).unwrap()
        };
        let along = ends(rows.iter().map(|r| r.0).collect());
        let across = ends(vec![0.0, 1.0]);
        let (n, of) = (rows.len(), |i: usize| rows[i].1);
        let (u, v, net) = match dir {
            Dir::U => {
                let points = (0..n).flat_map(|i| [0.0, 1.0].map(|y| [of(i), y, 1.0]));
                (along, across, Net::new(n, 2, points.collect()).unwrap())
            }
            Dir::V => {
                let points = [0.0, 1.0].map(|x| (0..n).map(move |j| [x, rows[j].1, 1.0]));
                let points = points.into_iter().flatten().collect();
                (across, along, Net::new(2, n, points).unwrap())
            }
        };
        let net = NurbsSurface::new(u, v, net, None).unwrap();
        Surface::Nurbs(Arc::new(match (closed, dir) {
            (false, _) => net,
            (true, Dir::U) => net.with_period(ParamAxis::U).unwrap(),
            (true, Dir::V) => net.with_period(ParamAxis::V).unwrap(),
        }))
    }

    /// The seed-0 block with `s` for the surface of its top.
    fn topped(s: Surface) -> (Brep, FaceId) {
        let b = block();
        let top = (b.faces())
            .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
            .unwrap()
            .id();
        let mut d = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Block, 0, 1)
            .unwrap()
            .draft;
        d.face_mut(top).unwrap().surface = s;
        let b = d.finish(&scx_brep::Document::default());
        (b.map_err(|u| u.cause).unwrap().0, top)
    }

    /// A line of degree 1 over `[0, 1]`.
    fn straight(a: [f64; 2], b: [f64; 2]) -> Curve2 {
        polyline(vec![a, b])
    }

    /// A polyline over `[0, 1]`, its corners evenly apart.
    fn polyline(points: Vec<[f64; 2]>) -> Curve2 {
        let n = points.len() - 1;
        let inner = (0..=n).map(|i| i as f64 / n as f64);
        let knots = [0.0].into_iter().chain(inner).chain([1.0]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve2::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ))
    }

    /// A range one float wide that ends on a line, whose middle rounds onto the line where that is
    /// its high end, is read by the formula inside it: at either end of a line, along `u` and `v`,
    /// either way round, at an inner knot and at a closed net's cut on its first copies.
    #[test]
    fn a_range_one_float_wide_is_read_on_its_own_side_of_a_line() {
        let e = 1.0 / 1_073_741_824.0;
        // The slope just below the line at 1 (at the cut 2) and just above it: 2048 and 1, or 1
        // and 2048.
        let x = 2048.0 * e;
        let inner = [
            vec![(0.0, 0.0), (1.0 - e, 1.0 - x), (1.0, 1.0), (2.0, 2.0)],
            vec![(0.0, 0.0), (1.0, 1.0), (1.0 + e, 1.0 + x), (2.0, 2.0)],
        ];
        let closed = [
            vec![(0.0, 0.0), (1.0, 1.0), (2.0 - e, -x), (2.0, 0.0)],
            vec![(0.0, 0.0), (e, x), (1.0, 1.0), (2.0, 0.0)],
        ];
        let mut cases = Vec::new();
        for steep_below in [true, false] {
            let i = usize::from(!steep_below);
            cases.push((&inner[i], false, 1.0_f64, steep_below));
            for cut in [2.0, 4.0, -2.0] {
                cases.push((&closed[i], true, cut, steep_below));
            }
        }
        let mut read = 0;
        for (rows, closed, line, below) in cases {
            for dir in [Dir::U, Dir::V] {
                let (b, top) = topped(creased(rows, dir, closed));
                let face = b.face(top).unwrap();
                // The steep side; the flat one is read as well by the wrong formula.
                let (lo, hi) = if below {
                    (line.next_down(), line)
                } else {
                    (line, line.next_up())
                };
                for turned in [false, true] {
                    // Along `u`: from `v = 0` to a trim that crosses the range. Along `v`: from
                    // `v = lo` to one that rises over it.
                    let (mut p, mut q, base) = match dir {
                        Dir::U => ([lo, 0.25], [hi, 0.75], 0.0),
                        Dir::V => ([0.25, lo], [0.75, hi], lo),
                    };
                    if turned {
                        std::mem::swap(&mut p, &mut q);
                    }
                    let c = straight(p, q);
                    let along = match dir {
                        // `v` is a half in the mean.
                        Dir::U => (hi - lo) * 0.5,
                        // `u` runs a half, `v - lo` half the range in the mean.
                        Dir::V => 0.5 * (hi - lo) * 0.5,
                    };
                    let want = -4.0 * 2048.0 * along * if turned { -1.0 } else { 1.0 };
                    let mut set = one_face(face, vec![piece_of(&c, (0.0, 1.0))], Vec::new());
                    set.faces[0].base = base;
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut e = unlaid(set, Meter::new(&mut budget, &stop));
                    let what = format!("{line} {dir:?} below {below} turned {turned}");
                    let mut cell = Cell {
                        kind: Kind::Span {
                            face: 0,
                            piece: 0,
                            a: End::Const(base),
                            b: End::Curve,
                            s0: 0.0,
                            s1: 1.0,
                            order: FIRST_ORDER,
                        },
                        t0: 0.0,
                        t1: 1.0,
                        depth: 0,
                        value: Ivl::whole(),
                        rem: 0.0,
                        split_t: true,
                        stuck: false,
                    };
                    e.evaluate(&mut cell).unwrap();
                    let holds = |x: Ivl| x.lo <= want && want <= x.hi;
                    assert!(holds(cell.value), "{what}: {:?} {want:e}", cell.value);
                    lay(&mut e, Start::Spans).unwrap();
                    let total = e.total().unwrap();
                    assert!(holds(total), "{what}: {total:?} {want:e}");
                    read += 1;
                }
            }
        }
        assert_eq!(read, 32);
    }

    /// A trim along the side of a net of 4,400 spans that leans over its open end by a rounding, as the
    /// side of an imported lid does: more patches than a box's formulas take, however it is halved
    /// ([`SPLIT_BUDGET`]), have a box all the same, no farther off than the net's own.
    #[test]
    fn a_trim_past_the_side_of_a_long_net_has_a_box() {
        use scx_nurbs_surface::Net;
        let n = 4_400_usize;
        let knots = |ends: usize| {
            let inner = (0..=ends).map(|i| i as f64);
            KnotVector::new(
                1,
                [0.0]
                    .into_iter()
                    .chain(inner)
                    .chain([ends as f64])
                    .collect(),
            )
        };
        let points = (0..=n).flat_map(|i| [0.0, 1.0].map(|y| [i as f64, y, (i % 2) as f64]));
        let net = Net::new(n + 1, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(knots(n).unwrap(), knots(1).unwrap(), net, None).unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        let (past, long) = (-f64::EPSILON, n as f64);
        let ends = vec![[0.0, -past], [long, past]];
        let k = KnotVector::new(1, vec![0.0, 0.0, long, long]).unwrap();
        let trim = Curve2::Nurbs(Arc::new(scx_nurbs::NurbsCurve::new(k, ends, None).unwrap()));
        let mut poles = Poles::default();
        let b = strip_box(&s, &trim, (0.0, long), SPLITS, &mut poles, |_| Ok(())).unwrap();
        // The formulas alone have none.
        assert!(matches!(poles, Poles::Read(Some(_))));
        let b = b.unwrap();
        assert!(b.y_min() <= past && b.y_min() > -1e-9, "{b:?}");
        assert!(
            b.x_min() <= 0.0 && long <= b.x_max() && b.x_max() < long + 1e-6,
            "{b:?}"
        );
        assert!(
            b.z_min() <= 0.0 && 1.0 <= b.z_max() && b.z_max() < 1.0 + 1e-9,
            "{b:?}"
        );
    }

    /// A net at `z = 1` closed both ways with the period 1.3 from 0.1, `n` spans each way, a
    /// multiple of 13: over the square from 0 to 1, which its cuts cross, the point `(u, v)`.
    fn closed_both_ways(n: usize) -> Surface {
        use scx_nurbs_surface::Net;
        let at = |i: usize| 0.1 + 1.3 * i as f64 / n as f64;
        let knots = || {
            let inner = (0..=n).map(at);
            let ends = [at(0)].into_iter().chain(inner).chain([at(n)]);
            KnotVector::new(1, ends.collect()).unwrap()
        };
        // Up to 1, back to 0, and on to where the next copy starts.
        let (top, foot) = (9 * n / 13, 12 * n / 13);
        let way = |i: usize| {
            if i <= top {
                at(i)
            } else if i <= foot {
                (foot - i) as f64 / (foot - top) as f64
            } else {
                at(i) - 1.3
            }
        };
        let points = (0..=n).flat_map(|i| (0..=n).map(move |j| [way(i % n), way(j % n), 1.0]));
        let net = Net::new(n + 1, n + 1, points.collect()).unwrap();
        let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()))
    }

    /// [`Passed::over`] with room for every line.
    fn passed(s: &Surface, dir: Dir, over: (f64, f64), slip: f64) -> Option<Passed> {
        let most = usize::MAX;
        let Ok(passed) = Passed::over(s, dir, over, slip, &[], most, || Ok::<_, Infallible>(()));
        passed
    }

    /// [`strip_box`], never stopped.
    fn trim_box(s: &Surface, c: &Curve2, over: (f64, f64), depth: u32) -> Option<Extent3d> {
        strip_box(s, c, over, depth, &mut Poles::default(), |_| Ok(())).unwrap()
    }

    /// A net of degree 1 and `n` by `n` poles over `[from, to]` both ways, `z = 1` but for a ripple, the
    /// weights `1` and `w` by turns.
    fn dense(n: usize, [from, to]: [f64; 2], w: Option<f64>) -> Surface {
        use scx_nurbs_surface::Net;
        let at = |i: usize| from + (to - from) * (i as f64 / (n - 1) as f64);
        let knots = || {
            let all = (0..n + 2).map(|i| at(i.saturating_sub(1).min(n - 1)));
            KnotVector::new(1, all.collect()).unwrap()
        };
        let odd = |i: usize| (i / n + i % n) % 2 == 1;
        let points = (0..n * n).map(|i| {
            let z = if odd(i) { 1.0 + 1e-9 } else { 1.0 };
            [at(i / n), at(i % n), z]
        });
        let points = Net::new(n, n, points.collect()).unwrap();
        let w = w.map(|w| {
            let all = (0..n * n).map(|i| if odd(i) { w } else { 1.0 });
            Net::new(n, n, all.collect()).unwrap()
        });
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), points, w).unwrap(),
        ))
    }

    /// The box of all the poles of a net, a million here, is paid before each block of them and read
    /// once for the strips of a face, also where the weights leave no bound and every piece of the
    /// trim asks again. A stop or a short grant in the walk is that and no missing box.
    #[test]
    fn the_poles_of_a_dense_net_are_paid_and_read_once() {
        let n = 1024;
        let trim = straight([0.0, 1.0 - 1e-15], [1.0, 1.0 + 1e-15]);
        let at = Entity::from(block().faces().next().unwrap().id());
        for (w, has, numbers) in [
            (None, true, 1),
            (Some(2.0), true, 3),
            (Some(1e20), false, 3),
        ] {
            let s = dense(n, [0.0, 1.0], w);
            let run = |poles: &mut Poles, last: usize| {
                let mut paid = Vec::new();
                let b = strip_box(&s, &trim, (0.0, 1.0), SPLITS, poles, |work| {
                    paid.push(work);
                    if paid.len() == last {
                        return Err(MassError::Cancelled);
                    }
                    Ok(())
                });
                (b, paid)
            };
            let mut poles = Poles::default();
            let (b, paid) = run(&mut poles, usize::MAX);
            assert_eq!(b.unwrap().is_some(), has, "{w:?}");
            let block = numbers * n as u64 / 16;
            assert_eq!(paid.iter().filter(|&&x| x > 0).count(), n);
            assert!(paid.iter().all(|&x| x == 0 || x == block), "{w:?}");
            // The next strip of the face.
            let (b, again) = run(&mut poles, usize::MAX);
            assert_eq!(b.unwrap().is_some(), has);
            assert!(again.iter().all(|&x| x == 0));
            for last in [1, 2, n / 2, n + 1] {
                let (b, paid) = run(&mut Poles::default(), last);
                assert!(matches!(b, Err(MassError::Cancelled)), "{w:?} {last}");
                assert_eq!(paid.len(), last);
            }
            let used = block * n as u64;
            for limit in [0, block, used / 2, used - 1, used] {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let mut meter = Meter::new(&mut budget, &stop);
                let b = strip_box(&s, &trim, (0.0, 1.0), SPLITS, &mut Poles::default(), |x| {
                    meter.charge(x).map_err(|f| fail(at, f))
                });
                assert_eq!(matches!(b, Err(MassError::Exhausted { .. })), limit < used);
                assert_eq!(b.is_ok_and(|b| b.is_some()), has && limit == used);
            }
        }
    }

    /// Two sides of a face lean over the open ends of its net along all of its spans: one reading of its
    /// poles serves both.
    #[test]
    fn the_sides_of_a_face_read_its_poles_once() {
        let n = 200;
        // The other two sides, at 0, are inside the net: on its end their roundings would pass it.
        let used = |end: f64| {
            let (b, top) = topped(dense(n, [-0.5, end], None));
            let mut d = b.edit();
            let mut leaning = 0;
            for u in d
                .face_mut(top)
                .unwrap()
                .loops
                .iter_mut()
                .flat_map(|l| &mut l.uses)
            {
                let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                    panic!("a side has a trim")
                };
                let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
                let mut ends = ends.map(|p| [p.x, p.y]);
                for k in 0..2 {
                    if ends[0][k] == 1.0 && ends[1][k] == 1.0 {
                        leaning += 1;
                        (ends[0][k], ends[1][k]) = (1.0 - 1e-9, 1.0 + 1e-9);
                    }
                }
                *curve = straight(ends[0], ends[1]);
                *interval = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
            }
            assert_eq!(leaning, 2);
            let b = (d.finish(&scx_brep::Document::default())).map_err(|u| u.cause);
            let b = b.unwrap().0;
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let face = b.face(top).unwrap();
            walk(face, Flux::z(0.0), &Slits::NONE, &mut meter).unwrap();
            budget.used()
        };
        assert_eq!(used(1.0) - used(1.5), (n * n / 16) as u64);
    }

    /// The slits of a face over `over`, with no open cut, its lines `slips` off their places.
    fn walled(s: &Surface, slips: [f64; 2], over: [(f64, f64); 2]) -> Slits {
        let over = over.map(|(lo, hi)| Ivl::new(lo, hi));
        let Ok(walls) = Walls::of(s, slips, over, || Ok::<_, Infallible>(()));
        Slits {
            slips,
            walls,
            ..Slits::NONE
        }
    }

    fn met_by(slits: &Slits, s: &Surface, x: [Ivl; 2]) -> [f64; 2] {
        let Ok(met) = slits.met(s, x, &mut |_| Ok::<_, Infallible>(()));
        met
    }

    /// Those of the line `c` across `u`.
    fn lost_on(slits: &Slits, s: &Surface, c: f64, y: Ivl) -> Option<Lost> {
        let Ok(lost) = slits.lost(s, Dir::U, c, y, &mut |_| Ok::<_, Infallible>(()));
        lost
    }

    fn length_of(s: &Surface, slits: &Slits, e: Point2, d: Vec2) -> Ivl {
        let Ok(length) = image_length(s, slits, e, d, &mut |_| Ok::<_, Infallible>(()));
        length.unwrap()
    }

    /// [`slip`], never stopped.
    fn slip_of(s: &Surface, dir: Dir, over: (f64, f64)) -> f64 {
        let Ok(slip) = slip(s, dir, over, || Ok::<_, Infallible>(()));
        slip
    }

    /// The slips of a net's lines, both ways dense: each part is paid before it is read, a stop or
    /// a short grant ends the walk where it is, and too many parts are not begun.
    #[test]
    fn the_seams_of_a_dense_net_are_paid_part_by_part() {
        let flux = Flux::z(-3.0);
        let (b, top) = topped(closed_both_ways(65));
        let face = b.face(top).unwrap();
        let slits = Slits::of(face, |_| Ok(())).unwrap();
        let mut paid = Vec::new();
        let all = seams(face, flux, &slits, |work| {
            paid.push(work);
            Ok(())
        })
        .unwrap();
        assert!(
            slits.slips[0] > 0.0 && slits.slips[1] > 0.0 && all.0.is_finite(),
            "{slits:?} {all:?}"
        );
        let count = |dir, over| {
            let passed = passed(face.surface(), dir, over, 0.0).unwrap();
            assert_eq!(passed.times, 1.0);
            passed.lines.len()
        };
        let uv = face.uv_cover().unwrap();
        let (nu, nv) = (
            count(Dir::U, (uv.x_min(), uv.x_max())),
            count(Dir::V, (uv.y_min(), uv.y_max())),
        );
        assert!(nu >= 49 && nv >= 49, "{nu} {nv}");
        // The parts between the lines, and what is read before them.
        let parts = nu * (nv - 1) + nv * (nu - 1);
        assert!(
            (parts..=parts + 2 * (nu + nv) + 6).contains(&paid.len()),
            "{parts} {}",
            paid.len()
        );
        assert!(paid.iter().all(|&w| w > 0), "each walk costs");
        for last in [1, 2, 4, 6, 100, paid.len() / 2, paid.len()] {
            let mut asked = 0;
            let stopped = seams(face, flux, &slits, |_| {
                asked += 1;
                if asked == last {
                    return Err(MassError::Cancelled);
                }
                Ok(())
            });
            assert!(matches!(stopped, Err(MassError::Cancelled)), "{last}");
            assert_eq!(asked, last);
        }
        let used: u64 = paid.iter().sum();
        let run = |limit: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            seams(face, flux, &slits, lines_paid(face, &mut meter)).map(|_| ())
        };
        for limit in [0, 1, used / 2, used - 1] {
            assert!(
                matches!(run(limit), Err(MassError::Exhausted { .. })),
                "{limit}"
            );
        }
        assert!(run(used).is_ok());

        // Some 730 lines each way: over a million parts, none begun.
        let (b, top) = topped(closed_both_ways(949));
        let slits = Slits::of(b.face(top).unwrap(), |_| Ok(())).unwrap();
        let mut asked = 0;
        let whole = seams(b.face(top).unwrap(), flux, &slits, |_| {
            asked += 1;
            Ok(())
        })
        .unwrap();
        assert!(!whole.0.is_finite() && asked < 10, "{whole:?} {asked}");
    }

    /// A net at `z = 1` closed along `u` with the period 1.3 from 0.1, `n` spans round, a multiple of
    /// 13: over the square from 0 to 1 the point `(u, v)`.
    fn closed_along_u(n: usize) -> Surface {
        let at = |i: usize| 0.1 + 1.3 * i as f64 / n as f64;
        let (top, foot) = (9 * n / 13, 12 * n / 13);
        let way = |i: usize| match i % n {
            i if i <= top => at(i),
            i if i <= foot => (foot - i) as f64 / (foot - top) as f64,
            i => at(i) - 1.3,
        };
        let rows: Vec<_> = (0..=n).map(|i| (at(i), way(i))).collect();
        creased(&rows, Dir::U, true)
    }

    /// A net of 200,005 spans over 60 of its periods, which are few enough to tell its 12 million
    /// lines one by one: the list of them ends at the count of the parts that a bound is made of, a
    /// stop is heard in it, and the area has no bound then.
    #[test]
    fn the_lines_of_a_dense_net_are_listed_to_a_limit() {
        let (b, top) = topped(closed_along_u(200_005));
        let face = b.face(top).unwrap();
        let s = face.surface();
        let long = (0.0, 60.0 * 1.3);
        assert!(!untold(s, Dir::U, long));
        let mut polls = 0;
        let all = Passed::over(s, Dir::U, long, 0.0, &[], MAX_SEAM_PARTS, || {
            polls += 1;
            Ok::<_, Infallible>(())
        });
        let Ok(all) = all;
        let all = all.unwrap();
        assert!(all.many && all.lines.is_empty() && all.count() == usize::MAX);
        assert!((200..300).contains(&polls), "{polls}");
        for last in [1, 100] {
            let mut asked = 0;
            let ended = Passed::over(s, Dir::U, long, 0.0, &[], MAX_SEAM_PARTS, || {
                asked += 1;
                if asked == last { Err("stop") } else { Ok(()) }
            });
            assert!(ended.is_err() && asked == last, "{last} {asked}");
        }
        // The same over the face, were it so long; and with the lines of the other direction alone.
        let flux = Flux::z(-3.0);
        let slits = Slits {
            slips: [1e-14, 0.0],
            reach: Some([Ivl::new(long.0, long.1), Ivl::new(0.0, 1.0)]),
            ..Slits::NONE
        };
        let whole = seams(face, flux, &slits, |_| Ok(())).unwrap();
        assert!(!whole.0.is_finite() && whole.1 == f64::INFINITY);
        let across = Slits {
            slips: [0.0, 1e-14],
            ..slits
        };
        let none = seams(face, flux, &across, |_| Ok(())).unwrap();
        assert!(none.0.is_finite() && none.0.hi < 1e-290, "{none:?}");
    }

    /// `closed` along `dir`, its two ends meeting up to `last` across and `g` apart at its open end 1,
    /// the cut in the middle of the square from 0 to 1.
    fn opening(dir: Dir, last: f64, g: f64) -> Surface {
        use scx_nurbs_surface::Net;
        let along = [(0.5, 0.5), (1.0, 1.0), (2.0, 0.0), (2.5, 0.5)];
        let across = [0.0, last, 1.0];
        let ends =
            |k: &[f64]| KnotVector::new(1, [&k[..1], k, &k[k.len() - 1..]].concat()).unwrap();
        let at = |i: usize, j: usize| {
            let open = if i == 3 && j == 2 { g } else { 0.0 };
            [along[i].1 - open, across[j]]
        };
        let (a, b) = (ends(&along.map(|r| r.0)), ends(&across));
        let net = match dir {
            Dir::U => {
                let points = (0..4).flat_map(|i| (0..3).map(move |j| (i, j)));
                let points = points.map(|(i, j)| at(i, j)).map(|[x, y]| [x, y, 1.0]);
                let net = Net::new(4, 3, points.collect()).unwrap();
                NurbsSurface::new(a, b, net, None).unwrap()
            }
            Dir::V => {
                let points = (0..3).flat_map(|j| (0..4).map(move |i| (i, j)));
                let points = points.map(|(i, j)| at(i, j)).map(|[y, x]| [x, y, 1.0]);
                let net = Net::new(3, 4, points.collect()).unwrap();
                NurbsSurface::new(b, a, net, None).unwrap()
            }
        };
        Surface::Nurbs(Arc::new(net.with_period(axis_of(dir)).unwrap()))
    }

    /// The seed-0 block with `s` for its top, each trim there a polyline of 32 steps with `bend` of
    /// its points: the odd ones are between the samples that a body is checked at.
    fn bent(s: Surface, bend: impl Fn(usize, [f64; 2]) -> [f64; 2]) -> (Brep, FaceId) {
        let top = topped(s.clone()).1;
        let mut d = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Block, 0, 1)
            .unwrap()
            .draft;
        let face = d.face_mut(top).unwrap();
        face.surface = s;
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                continue;
            };
            let (lo, hi) = (interval.min(), interval.max());
            let (p, q) = (curve.point(lo), curve.point(hi));
            let on = |a: f64, b: f64, i: usize| {
                if a == b {
                    a
                } else {
                    a + (b - a) * i as f64 / 32.0
                }
            };
            let points = (0..=32).map(|i| bend(i, [on(p.x, q.x, i), on(p.y, q.y, i)]));
            let knots = [lo]
                .into_iter()
                .chain((0..=32).map(|i| on(lo, hi, i)))
                .chain([hi]);
            let knots = KnotVector::new(1, knots.collect()).unwrap();
            let c = scx_nurbs::NurbsCurve::new(knots, points.collect(), None).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c)),
                interval: *interval,
            };
        }
        let b = d.finish(&scx_brep::Document::default());
        (b.map_err(|u| u.cause).unwrap().0, top)
    }

    /// A trim that passes the open end of a net closed the other way, between two samples of it, is
    /// read where it is, and the cut's two sides are as far apart there as the end span's formula
    /// takes them: twice their distance at the end where the trim is one short last span past it.
    /// One that is past the end by a rounding alone keeps the distance of the end rows.
    #[test]
    fn a_slit_is_as_wide_as_it_is_past_an_open_end() {
        let (g, h) = (1e-9, 1.0 / 1_073_741_824.0);
        for (dir, k) in [(Dir::U, 1), (Dir::V, 0)] {
            // Twice as wide there, and the bound is three times.
            for (last, past, times, most) in [(1.0 - h, h, 2.0, 3.0), (0.5, f64::EPSILON, 1.0, 1.0)]
            {
                let (b, top) = bent(opening(dir, last, g), |i, mut p| {
                    if i % 2 == 1 && p[k] == 1.0 {
                        p[k] += past;
                    }
                    p
                });
                let face = b.face(top).unwrap();
                let s = face.surface();
                let slits = Slits::of(face, |_| Ok(())).unwrap();
                let range = slits.range.unwrap()[k];
                assert!(
                    (1.0 + past..=1.0 + 1.01 * past).contains(&range.hi),
                    "{range:?}"
                );
                let open = of(slits.open, dir);
                assert!((times * g..=1.001 * most * g).contains(&open), "{open:e}");
                assert!(slits.beside >= open && slits.beside < 1.001 * open);
                let mut at = [Ivl::from(0.25); 2];
                at[k] = Ivl::new(1.0, 1.0 + past);
                assert_eq!(slits.read(at), at);
                // A join across the cut out there takes that step.
                let (mut e, mut d) = ([0.4; 2], [0.2; 2]);
                (e[k], d[k]) = (1.0 + past, 0.0);
                let [e, d] = [e, d].map(|x| Vec2::new(x[0], x[1]));
                let way = length_of(s, &slits, Point2::new(e.x, e.y), d);
                assert!(way.hi >= 0.2 + 0.9 * times * g, "{way:?}");
                let (area, _) = seams(face, Flux::z(0.0), &slits, |_| Ok(())).unwrap();
                assert!(area.hi >= g / 4.0 && area.hi < 3.0 * times * g, "{area:?}");
            }
        }
    }

    /// A disk of 3,000 straight edges with `s` for its top at `z = 1`, the last edge ending at `(0, 1)`.
    fn many_sided(s: Surface) -> (Brep, FaceId) {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_testkit::bodies::made::{Region, Segment, Span, extrude};
        let doc = scx_brep::Document::default();
        let n = 3000;
        let at = |i: usize| {
            let (sin, cos) = scx_num::fmath::sin_cos(core::f64::consts::TAU * i as f64 / n as f64);
            Point2::new(if i.is_multiple_of(n) { 0.0 } else { -sin }, cos)
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at((i + 1) % n)));
        let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let b = extrude(&region, &frame, span, &doc).unwrap().body;
        let top = (b.faces())
            .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
            .unwrap()
            .id();
        let mut d = b.edit();
        d.face_mut(top).unwrap().surface = s;
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, top)
    }

    /// The area over a span is read on the patch of each part, also where the part is one float wide
    /// and its middle rounds onto the next one's: a unit square, 0.98 of it over such a part, with the
    /// parameter that has it along `v` and along `u`, over the whole of the other and over a span of
    /// one float there.
    #[test]
    fn a_part_one_float_wide_is_read_on_its_own_patch() {
        use scx_nurbs_surface::Net;
        let (c, d) = (0.5 + f64::EPSILON / 2.0, 0.5 + f64::EPSILON);
        assert_eq!((c.next_up(), c + (d - c) / 2.0), (d, d));
        let knots = |k: Vec<f64>| KnotVector::new(1, k).unwrap();
        let plain = (vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 1.0]);
        let steep = (vec![0.0, 0.0, c, d, 1.0, 1.0], vec![0.0, 0.01, 0.99, 1.0]);
        for (first, span, least) in [(&plain, [0.0, 1.0], 1.0), (&steep, [c, d], 0.98)] {
            for swapped in [false, true] {
                let (u, v) = if swapped {
                    (&steep, first)
                } else {
                    (first, &steep)
                };
                let points = (u.1.iter()).flat_map(|&x| v.1.iter().map(move |&y| [x, y, 0.0]));
                let net = Net::new(u.1.len(), v.1.len(), points.collect()).unwrap();
                let net = NurbsSurface::new(knots(u.0.clone()), knots(v.0.clone()), net, None);
                let s = Surface::Nurbs(Arc::new(net.unwrap()));
                let dir = if swapped { Dir::V } else { Dir::U };
                let area = span_area(&s, dir, span, (0.0, 1.0), |_| Ok::<_, ()>(())).unwrap();
                assert!(area >= least && area < 1.1, "{span:?} {swapped}: {area}");
            }
        }
    }

    /// What the samples can pass by of a face with many trims is paid while it is looked for: a stop
    /// at any payment ends it there, and so does a grant short by one.
    #[test]
    fn the_short_spans_of_a_face_of_many_trims_are_paid_block_by_block() {
        use crate::face::passed_by;
        use crate::integrand::Set;
        use scx_nurbs_surface::Net;
        let ends =
            |k: &[f64]| KnotVector::new(1, [&k[..1], k, &k[k.len() - 1..]].concat()).unwrap();
        let k = [-1.5, 0.25, 0.25_f64.next_up(), 1.5];
        let points = k.iter().flat_map(|&x| [[x, -1.5, 1.0], [x, 1.5, 1.0]]);
        let net = Net::new(4, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(ends(&k), ends(&[-1.5, 1.5]), net, None).unwrap();
        let (b, id) = many_sided(Surface::Nurbs(Arc::new(net)));
        let face = b.face(id).unwrap();
        let run = |last: usize| {
            let (mut paid, mut error) = (Vec::new(), [0.0; 10]);
            let done = passed_by(face, Set::Volume, 1.0, &mut error, |work| {
                paid.push(work);
                if paid.len() == last {
                    return Err(MassError::Cancelled);
                }
                Ok(())
            });
            (done, paid)
        };
        let (done, paid) = run(usize::MAX);
        done.unwrap();
        // 3,000 trims, 17 samples and 16 parts of each, once to read them and once for the span.
        assert!(paid.len() > 90, "{}", paid.len());
        assert!(paid.iter().all(|&w| w <= 2 * BLOCK as u64 / 8), "{paid:?}");
        for last in 1..=paid.len() {
            let (done, asked) = run(last);
            assert!(matches!(done, Err(MassError::Cancelled)), "{last}");
            assert_eq!(asked.len(), last);
        }
        let used: u64 = paid.iter().sum();
        for limit in [0, used / 2, used - 1, used] {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let done = passed_by(
                face,
                Set::Volume,
                1.0,
                &mut [0.0; 10],
                lines_paid(face, &mut meter),
            );
            assert_eq!(done.is_ok(), limit == used, "{limit}");
        }
    }

    /// The uses of a face are counted and paid block by block before and while they are read, straight
    /// ones too, which have no points: a stop or a short grant ends the walk in its block. The one
    /// vertex of 3,000 that is past the net's open end, by less than a tolerance, is found.
    #[test]
    fn many_straight_uses_are_paid_block_by_block() {
        use scx_nurbs_surface::Net;
        let ends =
            |k: &[f64]| KnotVector::new(1, [&k[..1], k, &k[k.len() - 1..]].concat()).unwrap();
        let (rows, top) = ([(-1.5, -1.5), (1.5, 1.5), (4.5, -1.5 - 1e-9)], 1.0 - 1e-6);
        let points = rows.iter().flat_map(|r| [-1.5, top].map(|y| [r.1, y, 1.0]));
        let net = NurbsSurface::new(
            ends(&rows.map(|r| r.0)),
            ends(&[-1.5, top]),
            Net::new(3, 2, points.collect()).unwrap(),
            None,
        );
        let net = net.unwrap().with_period(ParamAxis::U).unwrap();
        let (b, id) = many_sided(Surface::Nurbs(Arc::new(net)));
        let face = b.face(id).unwrap();
        assert_eq!(face.uses().count(), 3000);
        assert!(face.uses().all(|u| numbers(u.geom()) == 0));
        let mut paid = Vec::new();
        let slits = Slits::of(face, |work| {
            paid.push(work);
            Ok(())
        });
        let v = slits.unwrap().range.unwrap()[1];
        assert!((1.0..1.0 + 1e-12).contains(&v.hi), "{v:?}");
        // Each use once, and its two ends.
        assert!(paid.len() > 45 && paid.iter().sum::<u64>() >= 17 * 3000 / 16 - 60);
        assert!(paid.iter().all(|&w| w <= 2 * BLOCK as u64 / 16), "{paid:?}");
        for last in 1..=paid.len() {
            let mut asked = 0;
            let ended = Slits::of(face, |_| {
                asked += 1;
                if asked == last {
                    return Err(MassError::Cancelled);
                }
                Ok(())
            });
            assert!(matches!(ended, Err(MassError::Cancelled)) && asked == last);
        }
        let used: u64 = paid.iter().sum();
        for limit in [0, 1, used / 4, used / 2, used - 1, used] {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let got = Slits::of(face, lines_paid(face, &mut meter));
            let short = matches!(got, Err(MassError::Exhausted { .. }));
            assert_eq!(short, limit < used, "{limit}");
        }
    }

    /// The change between two bodies pays for the lines of its closed nets too, before any cell.
    #[test]
    fn a_change_pays_for_its_seams() {
        let (a, (b, top)) = (block(), topped(closed_both_ways(65)));
        let shell = (b.shells()).find(|s| s.region().is_solid()).unwrap().id();
        let run = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let set = change_set(
                &a,
                &b,
                shell,
                Nets::Read,
                &mut Meter::new(&mut budget, stop),
            );
            (set.map(|s| s.unwrap().faces.len()), budget.used())
        };
        let (all, used) = run(u64::MAX, &Stop::new());
        assert_eq!(all.unwrap(), 2);
        let mut own = 0;
        let flux = Flux::z(-3.0);
        let slits = Slits::of(b.face(top).unwrap(), |_| Ok(())).unwrap();
        seams(b.face(top).unwrap(), flux, &slits, |work| {
            own += work;
            Ok(())
        })
        .unwrap();
        assert!(own > 3000 && used >= own, "{own} {used}");
        for limit in [0, own / 2, used - 1] {
            let (short, spent) = run(limit, &Stop::new());
            assert!(matches!(short, Err(MassError::Exhausted { .. })), "{limit}");
            assert!(spent <= limit + 100, "{spent} for {limit}");
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            run(u64::MAX, &stop),
            (Err(MassError::Cancelled), 0)
        ));
    }

    /// The numbers of the trims walked while `f` runs ([`looked_at`]).
    fn looked<T>(f: impl FnOnce() -> T) -> (T, usize) {
        looked_of(Of::Trims, f)
    }

    fn looked_of<T>(of: Of, f: impl FnOnce() -> T) -> (T, usize) {
        use crate::breaks::looked_so_far;
        let before = looked_so_far(of);
        let out = f();
        (out, looked_so_far(of) - before)
    }

    /// A trim of 4,097 points that holds one coordinate, laid as 4,096 columns: its points are
    /// looked at once, before any column and paid, not at every reading of a coefficient.
    #[test]
    fn a_long_flat_trim_is_looked_at_once() {
        use scx_brep::record::UseGeom as Geom;
        const N: usize = 4096;
        let top = topped(creased(&[(0.0, 0.0), (1.0, 1.0)], Dir::U, false)).1;
        let mut d = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Block, 0, 1)
            .unwrap()
            .draft;
        let mut dense = 0;
        for l in &mut d.face_mut(top).unwrap().loops {
            for u in &mut l.uses {
                let Geom::Pcurve { curve, interval } = &u.geom else {
                    continue;
                };
                let (lo, hi) = (interval.min(), interval.max());
                let (p, q) = (curve.point(lo), curve.point(hi));
                let at = |i: usize| i as f64 / N as f64;
                let on = |a: f64, b: f64, t: f64| if a == b { a } else { a + (b - a) * t };
                let points: Vec<[f64; 2]> = (0..=N)
                    .map(|i| [on(p.x, q.x, at(i)), on(p.y, q.y, at(i))])
                    .collect();
                let inner = (0..=N).map(|i| if i == N { hi } else { on(lo, hi, at(i)) });
                let knots = [lo].into_iter().chain(inner).chain([hi]).collect();
                let c =
                    scx_nurbs::NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None);
                u.geom = Geom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c.unwrap())),
                    interval: *interval,
                };
                dense += 1;
            }
        }
        assert_eq!(dense, 4);
        let b = d.finish(&scx_brep::Document::default());
        let b = b.map_err(|u| u.cause).unwrap().0;
        let faces: Vec<_> = (body_weights(&b).into_iter())
            .filter(|(f, _)| f.id() == top)
            .collect();
        let run = |limit: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let flux = Flux::z(-3.0);
            looked(|| {
                let (pieces, strips, _) = walk(faces[0].0, flux, &Slits::NONE, &mut meter)?;
                let mut e = unlaid(one_face(faces[0].0, pieces, strips), meter);
                lay(&mut e, Start::Spans)?;
                // And as each cell is refined.
                for i in 0..e.cells.len() {
                    e.refine(i, None)?;
                }
                Ok::<_, MassError>(e.cells.len())
            })
        };
        let (cells, seen) = run(u64::MAX);
        assert!(cells.unwrap() > 4 * N);
        assert_eq!(seen, 4 * (N + 1));
        // Nothing is looked at that is not paid.
        let (short, seen) = run((N / 16) as u64 - 1);
        assert!(matches!(short, Err(MassError::Exhausted { .. })) && seen == 0);
    }

    /// A trim of 4,097 points that wiggles a float about a closed net's cut: each of its cells
    /// reads its own part of the points, not all.
    #[test]
    fn a_long_trim_about_a_cut_is_looked_at_part_by_part() {
        const N: usize = 4096;
        let rows = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)];
        let (b, top) = topped(creased(&rows, Dir::V, true));
        let cut = 2.0_f64;
        let v = [cut.next_down(), cut.next_up()];
        let c = polyline((0..=N).map(|i| [i as f64 / N as f64, v[i % 2]]).collect());
        let set = one_face(
            b.face(top).unwrap(),
            vec![piece_of(&c, (0.0, 1.0))],
            Vec::new(),
        );
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut e = unlaid(set, Meter::new(&mut budget, &stop));
        let ((), seen) = looked(|| lay(&mut e, Start::Spans).unwrap());
        assert!(e.cells.len() >= N, "{}", e.cells.len());
        // Its points are read by `control_range`, two a column of one span.
        assert!((2 * N..=16 * N).contains(&seen), "{seen}");
        assert!(e.total().unwrap().is_finite());
    }

    /// A stuck cell whose order is raised, or that is split along `s`, is judged again: its mark
    /// goes where that narrows it, and stays where it too makes little progress.
    #[test]
    fn a_stuck_cell_is_judged_again_when_the_evidence_changes() {
        let (b, top) = topped(creased(&[(0.0, 0.0), (1.0, 1.0)], Dir::U, false));
        let c = straight([0.1, 0.2], [0.9, 0.8]);
        for (raise, cells) in [(true, 1), (false, 2)] {
            // Of a wide cell little is left; one narrower than its parts' rounding does not narrow.
            for (value, stays) in [(Ivl::new(-1.0, 0.0), false), (Ivl::new(0.0, 1e-30), true)] {
                for stuck in [true, false] {
                    let piece = vec![piece_of(&c, (0.0, 1.0))];
                    let set = one_face(b.face(top).unwrap(), piece, Vec::new());
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut e = unlaid(set, Meter::new(&mut budget, &stop));
                    e.insert(Cell {
                        kind: Kind::Span {
                            face: 0,
                            piece: 0,
                            a: End::Const(0.0),
                            b: End::Curve,
                            s0: 0.0,
                            s1: 1.0,
                            order: FIRST_ORDER,
                        },
                        t0: 0.0,
                        t1: 1.0,
                        depth: STUCK_DEPTH,
                        value,
                        rem: if raise { 1.0 } else { 0.0 },
                        split_t: false,
                        stuck,
                    });
                    assert!(e.refine(0, None).unwrap());
                    assert_eq!(e.cells.len(), cells);
                    assert!(e.cells.iter().all(|c| c.stuck == (stuck && stays)));
                }
            }
        }
    }

    /// The rounding of a closed net's cuts is counted however far out a range lies: from `2^53`
    /// periods on the next copy has the same number, and a walk over the copies would not end.
    #[test]
    fn a_slip_is_found_past_the_last_copy_a_float_can_count() {
        let s = period_32();
        // `2^58`.
        let far = 288_230_376_151_711_744.0;
        let found = slip_of(&s, Dir::U, (far + 64.0, far + 128.0));
        assert!(found >= f64::EPSILON * far, "{found}");
        // Exact copies near the net have none.
        assert_eq!(slip_of(&s, Dir::U, (-40.0, 70.0)), 0.0);
    }

    /// A net closed along `u`, out and back over a triangle, its period `last`, its last row `g` off
    /// its first.
    fn closed_net(last: f64, g: f64) -> Surface {
        use scx_nurbs_surface::Net;
        let points = [[0.0, 0.0], [0.7, 1.0], [1.4, 0.0], [g, 0.0]]
            .iter()
            .flat_map(|p| [0.0, 1.0].map(|z| [p[0], p[1], z * (1.0 + p[0])]))
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.7, 1.5, last, last]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()))
    }

    /// A net closed both ways, a square ring of a square section: a box of too many turns along
    /// either direction, forward or back from the net's own copy, has no parts, whatever it does
    /// along the other; one of three turns over the seams has each patch it meets, and no part of
    /// it holds a line.
    #[test]
    fn a_box_of_many_turns_of_a_net_closed_both_ways_has_no_parts() {
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| ring.map(|[r, z]| [(3.0 + r) * x, (3.0 + r) * y, z]));
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let net = scx_nurbs_surface::Net::new(5, 5, points.collect()).unwrap();
        let net = NurbsSurface::new(kv(), kv(), net, None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        let s = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()));
        let short = Ivl::new(-0.1, 0.1);
        for from in [0.3, -70.3] {
            let long = Ivl::new(from, from + 66.0);
            assert!(crosses(&s, Dir::U, long) && crosses(&s, Dir::V, long));
            assert!(patches(&s, long, short).is_none() && patches(&s, short, long).is_none());
            let three = Ivl::new(from, from + 3.0);
            for (u, v) in [(three, short), (short, three)] {
                let parts = patches(&s, u, v).unwrap();
                assert_eq!(parts.len(), 13 * 2);
                assert!(
                    (parts.iter()).all(|q| !crosses(&s, Dir::U, q.u) && !crosses(&s, Dir::V, q.v))
                );
            }
        }
    }

    /// Over a thousand turns of a cylinder no arc join is given one by one: a range there is not
    /// one arc's, and it is not read by the patches of a list that is empty.
    #[test]
    fn a_range_of_too_many_turns_of_a_cylinder_is_on_no_one_arc() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let turn = s.domain().u.period().unwrap();
        for (turns, told) in [(1000.0, true), (1100.0, false)] {
            let u = Ivl::new(0.1, 0.1 + turns * turn);
            assert_eq!(rough(&s, Dir::U, u.lo, u.hi).is_some(), told, "{turns}");
            assert!(crosses(&s, Dir::U, u), "{turns}");
            assert!(patches(&s, u, Ivl::new(0.0, 1.0)).is_none(), "{turns}");
        }
        assert!(!crosses(&s, Dir::U, Ivl::new(0.1, 0.1 + 0.125 * turn)));
    }

    /// A square ring's wall about the unit square's corners, closed along `u` with the period 1.
    fn ring() -> Surface {
        use scx_nurbs_surface::Net;
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]));
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(5, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(u, v, net, None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()))
    }

    /// Beside a cut two copies can have a line on one float. A list that stopped with 65 lines lost
    /// two of them so: its 63 were taken for all 84, and one patch was read across 21 lines.
    #[test]
    fn a_box_over_more_lines_than_are_told_is_not_read() {
        use scx_nurbs_surface::Net;
        let (first, last) = (-3.345_983_226_087_408, -2.979_011_146_220_043);
        let period: f64 = last - first;
        let inside = (1..=40).map(|i| first + period * f64::from(i) / 41.0);
        let ends = [
            -3.345_983_226_087_407,
            -2.979_011_146_220_045_7,
            -2.979_011_146_220_044,
        ];
        let mut knots: Vec<f64> = [first, first, last, last].into_iter().collect();
        knots.extend(inside.chain(ends));
        knots.sort_by(f64::total_cmp);
        let n = knots.len() - 2;
        // A zigzag that comes back to where it starts.
        let x = |i: usize| ((i % 2 + 1) * usize::from(0 < i && i + 1 < n)) as f64;
        let points = (0..n).flat_map(|i| [0.0, 1.0].map(|z| [x(i), 0.0, z]));
        let net = Net::new(n, 2, points.collect()).unwrap();
        let u = KnotVector::new(1, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, net, None).unwrap();
        let s = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()));
        let at = |turns: f64| first + turns * period;
        let (lo, hi) = (at(46.0) - 0.02 * period, at(48.0) - 0.01 * period);
        let lines = |most| sure_breaks(&s, Dir::U, (lo, hi), Lines::Inner, most).unwrap();
        let all = lines(usize::MAX);
        assert_eq!(all.len(), 84);
        for most in 0..100 {
            let some = lines(most);
            assert!(some == all || some.len() > most, "{most}: {}", some.len());
        }
        assert!(patches(&s, Ivl::new(lo, hi), Ivl::from(0.5)).is_none());
        // `patches` asks for 64: a stopped list has more, whatever the number of its lines, and
        // the first box of fewer lines than that where the walk did not stop is read.
        for (short, count, read) in [
            (19, 65, false),
            (20, 64, false),
            (21, 63, false),
            (22, 62, true),
        ] {
            let hi = hi - f64::from(short) * period / 41.0;
            let lines = |most| sure_breaks(&s, Dir::U, (lo, hi), Lines::Inner, most).unwrap();
            assert_eq!(lines(usize::MAX).len(), count);
            let some = lines(64);
            assert!(
                some.len() == if read { count } else { 67 },
                "{short}: {}",
                some.len()
            );
            let patched = patches(&s, Ivl::new(lo, hi), Ivl::from(0.5));
            assert_eq!(patched.is_some(), read, "{short}");
        }
    }

    /// A box about a cut has the part on each side of it, each read by its own formula, on a copy
    /// `2^40` periods off as on the first: there the box was read as one part, `4.4e12` off.
    #[test]
    fn a_box_about_a_cut_far_out_is_read_on_both_sides() {
        let (s, h) = (ring(), 1.0 / 2048.0);
        let far = (1_u64 << 40) as f64;
        // `x` grows to 1 at the cut and falls behind it, `y` rises over it.
        for cut in [1.0, 2.0, far, -far] {
            let u = Ivl::new(cut - h, cut + h);
            assert!(crosses(&s, Dir::U, u), "{cut}");
            let parts = patches(&s, u, Ivl::from(0.5)).unwrap();
            let read = parts.iter().map(|q| {
                let (x, y) = (Ser::<SMALL>::var_t(q.u, 1), Ser::var_s(q.v, 1));
                patch::eval(&s, &x, &y, q.near()).unwrap()
            });
            let read: Vec<_> = read.collect();
            assert_eq!(read.len(), 2, "{cut}");
            for (p, slopes) in read.iter().zip([[4.0, 4.0], [-4.0, 4.0]]) {
                // A float is `h / 2` there: the place on the copy is one wide each way.
                let float = if cut.abs() == far { 2.0 * h } else { 0.0 };
                let wide = Ivl::new(1.0 - 4.1 * h - float, 1.0 + 0.1 * h + float);
                let x = p[0].at(0, 0);
                assert!(x.lo <= 1.0 && 1.0 <= x.hi, "{cut}: {x:?}");
                assert!(wide.lo <= x.lo && x.hi <= wide.hi, "{cut}: {x:?}");
                for (c, slope) in p.iter().zip(slopes) {
                    let d = c.at(1, 0);
                    assert!((d.mid() - slope).abs() < 1e-9, "{cut}: {d:?}");
                }
            }
        }
    }

    /// Over 64 periods and more the lines are not told one by one: a box so long is never read by
    /// one patch, though it holds no knot of the net's own copy, and the count of the copies that
    /// stands for its lines is no less than they are, and no more than a few above it.
    #[test]
    fn a_range_of_many_periods_counts_its_lines() {
        let s = closed_net(2.2, 0.0);
        for (lo, turns) in [(2.3, 64.0), (-0.1, 63.9), (6.6, 64.0), (-300.1, 200.3)] {
            let hi = lo + turns * 2.2;
            let slip = slip_of(&s, Dir::U, (lo, hi));
            let passed = passed(&s, Dir::U, (lo, hi), slip).unwrap();
            let far = untold(&s, Dir::U, ends_too(Ivl::new(lo, hi)));
            // Each line on its own, of the cut and of the two inner knots.
            let (from, to) = ends_too(Ivl::new(lo, hi));
            let places = (-400..400).flat_map(|m| [0.0, 0.7, 1.5].map(|k| k + f64::from(m) * 2.2));
            let all = places.filter(|&c| from < c && c < to).count() as f64;
            let counted = passed.lines.len() as f64 * passed.times;
            assert!(all <= counted, "{lo} {turns}: {all} {counted}");
            assert_eq!(far, turns > 63.95, "{lo} {turns}");
            if far {
                assert!(counted <= all + 9.0, "{lo} {turns}: {all} {counted}");
                let u = Ivl::new(lo, hi.next_up());
                assert!(crosses(&s, Dir::U, u), "{lo} {turns}");
                assert!(patches(&s, u, Ivl::new(0.2, 0.3)).is_none());
            }
        }
        // So far out that a float cannot count the copies, a walk over them would not end.
        let far = 1.152_921_504_606_847e18;
        assert!(crosses(&s, Dir::U, Ivl::new(far, far + 1024.0)));
        assert_eq!(cuts(&s, Dir::U, (far, far + 1024.0)), f64::INFINITY);
    }

    /// A span with no float on a copy counts on that copy alone, as what the surface moves over it:
    /// the height of a wall, or a rounding. Where two such spans cross, across `u` and across `v`,
    /// the wall over their corner counts too, though no patch of either range has it.
    #[test]
    fn a_line_with_a_lost_span_on_it_has_the_height_of_its_wall() {
        use scx_nurbs_surface::Net;
        // Closed along `u` and `v`. The row and the column past the short spans step by `high`,
        // and their crossing by `spike` more.
        let made = |high: f64, spike: f64| {
            let at = [0.0, 1.0, 1.0, 0.0];
            let step = |i: usize| if i == 2 { high } else { 0.0 };
            let points = (0..4)
                .flat_map(|i| (0..4).map(move |j| (i, j)))
                .map(|(i, j)| {
                    let up = if (i, j) == (1, 1) { spike } else { 0.0 };
                    [at[i], at[j], step(i) + step(j) + up]
                })
                .collect();
            let k = vec![0.0, 0.0, 0.5, 0.5_f64.next_up(), 1.0, 1.0];
            let [u, v] = [k.clone(), k].map(|k| KnotVector::new(1, k).unwrap());
            let net = NurbsSurface::new(u, v, Net::new(4, 4, points).unwrap(), None).unwrap();
            let net = net.with_period(ParamAxis::U).unwrap();
            Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()))
        };
        let part = |m: f64| [Ivl::new(m + 0.4, m + 0.6), Ivl::new(m + 0.1, m + 0.2)];
        for m in [0.0, 1.0, 2.0] {
            for turned in [false, true] {
                let met = |high| {
                    let (s, mut x) = (made(high, 0.0), part(m));
                    let range = (m + 0.1, m + 0.6);
                    let slips = [Dir::U, Dir::V].map(|dir| slip_of(&s, dir, range));
                    let slits = walled(&s, slips, [range; 2]);
                    if turned {
                        x.reverse();
                    }
                    met_by(&slits, &s, x)[usize::from(turned)]
                };
                let (wall, none) = (met(0.25), met(0.0));
                assert!(none < 1e-13, "{m}: {none}");
                if m == 0.0 {
                    assert_eq!(wall, 0.0);
                } else {
                    assert!((0.25..0.2501).contains(&wall), "{m}: {wall}");
                }
            }
        }
        let area = |spike| {
            let s = made(0.0, spike);
            let slits = walled(&s, [slip_of(&s, Dir::U, (1.1, 1.9)); 2], [(1.1, 1.9); 2]);
            let y = Ivl::new(1.5_f64.next_down(), 1.5_f64.next_up());
            lost_on(&slits, &s, 1.5, y).unwrap()
        };
        assert!(area(0.0).way.hi < 1e-13 && area(3.0).way.hi >= 3.0);
    }

    /// A last knot that rounds to a float below the next copy's start, and an inner knot with it: the
    /// float is a line, where the span before it ends. The two sides of the cut were read there by
    /// the last span alone, and the steep span before was in no step.
    #[test]
    fn the_span_before_a_lost_last_span_is_read() {
        use scx_nurbs_surface::Net;
        let last = 1.787_041_915_789_577_2_f64;
        let k = last.next_down();
        let (x0, c) = (50.0 * last + last, 51.0 * last);
        assert_eq!((k + 50.0 * last, x0.next_up()), (x0, c));
        let y = Ivl::new(0.25, 0.75);
        // The steep span before `k`: some floats of the copy long, or one.
        for long in [2e-14, 1e-10] {
            let knots = vec![0.0, 0.0, 0.5, k - long, k, last, last];
            let points = [0.0, 0.0, 1.0, 0.0, 0.0]
                .iter()
                .flat_map(|&x| [[x, 0.0, 0.0], [x, 0.0, 1.0]])
                .collect();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let u = KnotVector::new(1, knots).unwrap();
            let net = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
            let net = net.with_period(ParamAxis::U).unwrap();
            let s = Surface::Nurbs(Arc::new(net));
            let range = (89.4, 91.6);
            let slits = walled(&s, [slip_of(&s, Dir::U, range), 0.0], [range, (0.0, 1.0)]);
            assert!(matches!(slits.walls, Walls::On(_)));
            // The cut is a quarter of a float past the place of `k`, where the steep span ends.
            let steep = 0.25 * (c - x0) / long;
            let from = (k - 0.5 * long) + 50.0 * last;
            // Over the cut, and each of two cells that end on it.
            for u in [(from, 91.6), (from, c), (c, 91.6)].map(|(a, b)| Ivl::new(a, b)) {
                assert!(met_by(&slits, &s, [u, y])[0] >= steep, "{long:e} {u:?}");
            }
            let parts = patches(&s, Ivl::new(x0 - 0.1, 91.6), y).unwrap();
            let fast = |q: &Patch| {
                let (u, v) = (Ser::<SMALL>::var_t(q.u, 1), Ser::var_s(y, 1));
                let p = patch::eval(&s, &u, &v, q.near()).unwrap();
                norm(p.map(|c| c.at(1, 0))).hi
            };
            let speeds: Vec<(Ivl, f64)> = parts.iter().map(|q| (q.u, fast(q))).collect();
            assert!(speeds.iter().any(|s| s.1 > 0.9 / long), "{speeds:?}");
        }
    }

    /// The lost spans are listed once a face: the walk hears a stop, it ends at a limit, and it ends at
    /// once where the copies are not told and a span may be lost. Then nothing bounds the lines.
    #[test]
    fn the_lost_spans_are_listed_to_a_limit() {
        // Pairs of neighbouring floats, 20,000 of them.
        let mut rows = vec![(0.0, 0.0)];
        for i in 1..=20_000 {
            let k = 0.4 + 0.2 * f64::from(i) / 20_000.0;
            rows.extend([(k, 1.0), (k.next_up(), 1.0)]);
        }
        rows.push((1.0, 0.0));
        let s = creased(&rows, Dir::U, true);
        let list = |over, most, last: usize| {
            let mut asked = 0;
            let all = lost_spans_within(&s, Dir::U, over, 1e-13, most, || {
                asked += 1;
                if asked == last { Err("stop") } else { Ok(()) }
            });
            (all, asked)
        };
        let (all, asked) = list((4.0, 34.0), usize::MAX, usize::MAX);
        let all = all.unwrap().unwrap();
        assert!(all.len() > 500_000 && all.is_sorted_by(|a, b| a.0 <= b.0));
        assert!(asked > 150, "{asked}");
        assert!(matches!(
            list((4.0, 34.0), all.len() - 1, usize::MAX),
            (Ok(None), _)
        ));
        for last in [1, 100] {
            assert_eq!(list((4.0, 34.0), usize::MAX, last), (Err("stop"), last));
        }
        // Over more periods than are told one by one.
        assert!(matches!(
            list((4.0, 104.0), usize::MAX, usize::MAX),
            (Ok(None), 1)
        ));
        let slits = walled(&s, [1e-13, 0.0], [(4.0, 104.0), (0.0, 1.0)]);
        assert_eq!(slits.walls, Walls::Unknown);
        assert!(
            slits
                .apart(&s, Dir::U, 0.5, Ivl::new(0.2, 0.3), &mut |_| Ok::<
                    _,
                    Infallible,
                >(
                    ()
                ))
                .unwrap()
                .is_infinite()
        );
        // Without such a span the same range has none.
        let plain = creased(&[(0.0, 0.0), (0.5, 1.0), (1.0, 0.0)], Dir::U, true);
        let slits = walled(&plain, [1e-13, 0.0], [(4.0, 104.0), (0.0, 1.0)]);
        assert_eq!(slits.walls, Walls::None);
    }

    /// A hundred thousand knots on one float of a far copy: a cell that passes the line finds it by a
    /// search, and has no bound, as they are too many to read. Fewer are read and paid before, and a
    /// short grant or a stop ends the cell there: no step is left out.
    #[test]
    fn a_cell_on_a_line_of_many_lost_spans_searches_and_pays() {
        let turns = 1_073_741_824.0;
        let over = (turns + 0.4, turns + 0.6);
        let u = Ivl::new(turns + 0.5 - 1e-5, turns + 0.5 + 1e-5);
        let cell = (u, Ivl::new(0.2, 0.3));
        let made = |spans: usize| {
            let rows = std::iter::successors(Some(0.5_f64), |k| Some(k.next_up())).enumerate();
            let rows = rows.take(spans + 1);
            let mut all = vec![(0.0, 0.0)];
            all.extend(rows.map(|(i, k)| (k, if i % 2 == 0 { 0.5 } else { 0.25 })));
            all.push((1.0, 0.0));
            let s = creased(&all, Dir::U, true);
            let slits = walled(&s, [slip_of(&s, Dir::U, over), 0.0], [over, (0.0, 1.0)]);
            let x = Ivl::from(turns + 0.5);
            assert_eq!(slits.walls.on(Dir::U, x).len(), spans);
            (s, slits)
        };
        let at = Entity::from(block().faces().next().unwrap().id());
        let read = |(s, slits): &(Surface, Slits), limit, halt| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if halt {
                stop.set();
            }
            let mut meter = Meter::new(&mut budget, &stop);
            let past = overrun(s, cell, (Ivl::from(1.0), Ivl::from(0.0)), slits, &mut |x| {
                meter.charge(x).map_err(|f| fail(at, f))
            });
            (past.map(|p| p.unwrap().step.hi), budget.used())
        };
        let many = made(99_999);
        let ((step, used), looks) = looked_of(Of::Lines, || read(&many, 0, false));
        assert_eq!((step.unwrap(), used), (f64::INFINITY, 0));
        assert!(looks < 1_000, "{looks}");
        let few = made(32);
        let (step, used) = read(&few, u64::MAX, false);
        assert!((8.0..8.1).contains(&step.unwrap()));
        assert_eq!(used, 32);
        assert!(read(&few, used, false).0.is_ok());
        assert!(matches!(
            read(&few, used - 1, false).0,
            Err(MassError::Exhausted { .. })
        ));
        assert!(matches!(
            read(&few, used, true).0,
            Err(MassError::Cancelled)
        ));
    }

    /// An open cut beside a lost span is as long as that span's end row, here six times as long as
    /// the rows that the cells read on either side of the cut.
    #[test]
    fn an_open_cut_beside_a_lost_span_has_the_length_of_its_end_row() {
        use scx_nurbs_surface::Net;
        // Closed to 5e-9: the last row is `6 h` long, and the others are `h`.
        let h = 1e-9;
        let points = [(0.0, h), (1.0, h), (0.0, h), (0.0, 6.0 * h)]
            .iter()
            .flat_map(|&(x, y)| [[x, 0.0, 0.0], [x, y, 0.0]])
            .collect();
        let u = vec![0.0, 0.0, 0.5, 1.0_f64.next_down(), 1.0, 1.0];
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, h, h]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        let net = net.with_stated_period(ParamAxis::U).unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        let (y, open) = (Ivl::new(0.0, h), 5.0 * h);
        let slips = [slip_of(&s, Dir::U, (1.6, 2.4)), 0.0];
        let slits = Slits {
            open: [open, 0.0],
            ..walled(&s, slips, [(1.6, 2.4), (0.0, h)])
        };
        let beside = Ivl::new(2.0_f64.next_down(), 2.0_f64.next_up());
        let mut speeds = [Ivl::from(0.0); 2];
        for q in patches(&s, beside, y).unwrap() {
            let (u, v) = (Ser::<SMALL>::var_t(beside, 1), Ser::var_s(y, 1));
            let p = patch::eval(&s, &u, &v, q.near()).unwrap();
            speeds[0] = speeds[0].hull(norm(p.map(|c| c.at(1, 0))));
            speeds[1] = speeds[1].hull(norm(p.map(|c| c.at(0, 1))));
        }
        assert!(speeds[1].hi < 1.01, "{speeds:?}");
        let lost = lost_on(&slits, &s, 2.0, y);
        let wall = lost.unwrap().area.hi;
        let (gap, area) = sides_area((slits.slips[0], open), speeds, lost, (0.0, h));
        assert!(gap.hi >= 2.0 * open, "{gap:?}");
        assert!(area.hi - wall >= open * 5.99 * h, "{area:?} {wall}");
    }

    /// A trim's end that rounds a float past the end of its face's range, a slit, is read on the
    /// face's side of it as the end itself is.
    #[test]
    fn an_end_rounded_past_a_slit_is_read_on_the_side_of_its_face() {
        let s = closed_net(2.2, 1e-9);
        let slits = Slits {
            range: Some([Ivl::new(0.0, 2.2), Ivl::new(0.0, 1.0)]),
            ..Slits::NONE
        };
        let (below, on) = (Ivl::new(2.2_f64.next_down(), 2.2), Ivl::from(2.2));
        let over = Ivl::from(2.2_f64.next_up());
        assert_eq!(slits.read([on, on])[0], below);
        assert_eq!(slits.read([over, on])[0], below);
        let under = Ivl::from(0.0_f64.next_down());
        assert_eq!(slits.read([under, under]), [Ivl::from(0.0); 2]);
        // The last row is `1 + 1e-9` long, the first `1`.
        let length = |x| length_of(&s, &slits, Point2::new(x, 0.0), Vec2::new(0.0, 1.0));
        for x in [2.2, 2.2_f64.next_up()] {
            assert!(length(x).hi > 1.0 + 0.9e-9, "{x}");
        }
        assert!(length(0.0).hi < 1.0 + 0.1e-9);
    }

    /// Two cells of a trim that ends on a line of a moved copy, to the bit: each is on one patch,
    /// and what the two sides of the line are apart by its rounding is in the step of both.
    #[test]
    fn a_cell_that_ends_on_a_moved_line_has_its_step() {
        use scx_nurbs::NurbsCurve;
        use scx_nurbs_surface::Net;
        let points = [[0.0, 0.0], [0.7, 1.0], [0.0, 0.0]]
            .iter()
            .flat_map(|p| [0.0, 1.0].map(|z| [p[0], p[1], z]))
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.7, 2.2, 2.2]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()));
        let line = rough(&s, Dir::U, 6.0, 7.0).unwrap()[0];
        // A cell over whole spans has its control points' hull, which nothing rounds.
        let ks = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let ps = [-0.2, -0.1, 0.0, 0.1, 0.2].map(|x| [line + x, 0.5 + x]);
        let c = NurbsCurve::new(KnotVector::new(1, ks).unwrap(), ps.to_vec(), None).unwrap();
        let c = Curve2::Nurbs(Arc::new(c));
        let slits = Slits {
            slips: [slip_of(&s, Dir::U, (6.0, 7.0)), 0.0],
            ..Slits::NONE
        };
        assert!(slits.slips[0] > 0.0);
        for (t0, t1) in [(0.0, 2.0), (2.0, 4.0)] {
            let at = patch::coeffs2(&c, Ivl::new(t0, t1), 1);
            let ([u, v], [du, dv]) = (at[0], at[1]);
            assert!(u.lo == line || u.hi == line, "{u:?}");
            assert_eq!(patches(&s, u, v).unwrap().len(), 1);
            let past = overrun(&s, (u, v), (du, dv), &slits, &mut |_| {
                Ok::<_, Infallible>(())
            })
            .unwrap()
            .unwrap();
            assert!(past.step.hi > 0.0, "{t0}: {:?}", past.step);
            // A line that is in its place has none.
            let past = overrun(&s, (u, v), (du, dv), &Slits::NONE, &mut |_| {
                Ok::<_, Infallible>(())
            })
            .unwrap()
            .unwrap();
            assert_eq!((past.step.lo, past.step.hi), (0.0, 0.0));
        }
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
        let spans = engine(
            &faces,
            Meter::new(&mut budget, &stop),
            Nets::Refused,
            false,
            Start::Spans,
        )
        .unwrap()
        .cells
        .len();
        let mut e = engine(
            &faces,
            Meter::new(&mut budget, &stop),
            Nets::Refused,
            false,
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
            let cells = e.column_cells((face, piece), (c.t0, c.t1), 0).unwrap();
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
            let e = engine(&faces, Meter::new(budget, &stop), Nets::Refused, false, s).unwrap();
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
        let mut e = engine(
            &faces,
            Meter::new(&mut budget, &stop),
            Nets::Refused,
            false,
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
            let cells = e.column_cells((face, piece), (c.t0, c.t1), 0).unwrap();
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
        let p = Piece::segment(Point2::new(u, 0.25), Vec2::new(0.0, 0.5));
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
        let along = Piece::segment(Point2::new(u, 0.0), Vec2::new(0.0, 1.0));
        assert_eq!(piece_columns(&s, &along), vec![(0.0, 1.0)]);
        let across = Piece::segment(Point2::new(1.0, 0.5), Vec2::new(1.0, 0.0));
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
        let lines = rough(&s, Dir::V, -10.0, 10.0).unwrap();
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
            held: [None; 2],
            lo,
            hi,
            sign: -1.0,
        };
        let strip = |cv: &'static Curve2, lo, hi| Strip {
            pcurve: cv,
            held: [None; 2],
            edge: Target::Point(Point3::ORIGIN),
            lo,
            hi,
            reach: 1.0,
            sign: -1.0,
        };
        let (c, d): (&'static Curve2, &'static Curve2) =
            (Box::leak(Box::new(c)), Box::leak(Box::new(d)));
        let seg = Piece::segment(Point2::ORIGIN, Vec2::new(1.0, 0.0));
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
            held: Path::Curve(c).held(),
            lo,
            hi,
            sign: 1.0,
        }
    }

    fn strip_on<'x>(c: &'x Curve2, edge: &'x Curve, (lo, hi): (f64, f64)) -> Strip<'x> {
        Strip {
            pcurve: c,
            held: Path::Curve(c).held(),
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
                slits: Slits::NONE,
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

    /// A face of constant `z` of `b`, clear of [`level_engine`]'s `z0`.
    fn level_face(b: &Brep) -> Face<'_> {
        body_weights(b)
            .into_iter()
            .map(|(f, _)| f)
            .find(|f| {
                let s = f.surface();
                let at = |u, v| s.point(Point2::new(u, v)).z;
                let z = at(0.0, 0.0);
                (z - at(0.0, 1.0)).abs() < 1e-12 && (z - at(1.0, 0.0)).abs() < 1e-12
            })
            .unwrap()
    }

    /// `v` linear in `t` and `u` quadratic with a second derivative that jumps at nine knots: on
    /// each span the integrand's third derivative is zero, so a full order there is exact, and
    /// across the joins it would be wrong.
    fn jumping_trim() -> Curve2 {
        use scx_nurbs::NurbsCurve;
        let mut knots = vec![0.0; 3];
        knots.extend((1..10).map(|i| f64::from(i) / 10.0));
        knots.extend([1.0; 3]);
        let points: Vec<[f64; 2]> = (0..12)
            .map(|i| {
                let g = 0.5 * (knots[i + 1] + knots[i + 2]);
                let bump = if i % 2 == 0 { 0.0 } else { 0.05 };
                [g * g + bump, 0.2 + 0.5 * g]
            })
            .collect();
        Curve2::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap(),
        ))
    }

    /// An engine with no cells over one piece, all of `c`, on `face`.
    fn level_engine<'a, 'm>(face: Face<'a>, c: &'a Curve2, meter: Meter<'m>) -> Engine<'a, 'm> {
        Engine {
            set: Set {
                faces: vec![FaceData {
                    face,
                    weight: 1.0,
                    base: 0.0,
                    slits: Slits::NONE,
                    pieces: vec![piece_of(c, (0.0, 1.0))],
                    strips: Vec::new(),
                    piece_joins: vec![curve_joins(c, 0.0, 1.0)],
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
            },
            meter,
            cells: Vec::new(),
            cap: CELL_BUDGET,
            heap: BinaryHeap::new(),
            seq: 0,
            lo: 0.0,
            hi: 0.0,
            open: 0,
            drift: 0.0,
            memo: Memo::new(),
            spans: BTreeMap::new(),
            asked: None,
            #[cfg(test)]
            runs_read: 0,
        }
    }

    /// A span cell of [`level_engine`], not evaluated.
    fn level_span(t0: f64, t1: f64, order: usize) -> Cell {
        Cell {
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
            stuck: false,
        }
    }

    /// The cell of [`level_engine`] over the whole trim, evaluated, then `by` its size wider
    /// at each end.
    fn widened(b: &Brep, c: &Curve2, by: f64) -> Cell {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut cell = level_span(0.0, 1.0, FIRST_ORDER);
        let mut e = level_engine(level_face(b), c, Meter::new(&mut budget, &stop));
        e.evaluate(&mut cell).unwrap();
        let (v, d) = (cell.value, by * cell.value.mag());
        assert!(v.lo > 0.0);
        cell.value = Ivl::new(v.lo - d, v.hi + d);
        cell
    }

    fn signed(x: Ivl) -> bool {
        x.lo > 0.0 || x.hi < 0.0
    }

    /// A sign's start of [`CELL_BUDGET`] cells ends with the range it has, one that is signed but
    /// not firm, as an enclosure at that count always did: with no work left it is no spent
    /// budget ([`net_volume_certified`]). An open one goes on, and then the spent budget is said;
    /// a stop is its own error on both.
    #[test]
    fn a_sign_with_the_cells_of_an_enclosure_is_taken_as_it_is() {
        let (b, c) = (block(), jumping_trim());
        let run = |by: f64, stopped: bool| {
            let (mut budget, stop) = (Budget::new(0), Stop::new());
            let mut e = level_engine(level_face(&b), &c, Meter::new(&mut budget, &stop));
            let cell = widened(&b, &c, by);
            for _ in 0..CELL_BUDGET {
                e.insert(cell);
            }
            e.cap = sign_cap(e.cells.len());
            assert_eq!(e.cap, 4 * CELL_BUDGET);
            if stopped {
                stop.set();
            }
            let r = e.run_unless(|x| firm(x, CERTIFIED), |_, _| false, signed);
            (r, e.cells.len(), budget.used())
        };
        let (r, cells, used) = run(0.3, false);
        let (v, settle) = r.unwrap();
        assert_eq!((settle, cells, used), (Settle::CellCap, CELL_BUDGET, 0));
        assert!(signed(v) && !firm(v, CERTIFIED), "{v:?}");
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6 * b;
        assert!(
            near(v.lo, 152_672.665_597_6) && near(v.hi, 283_534.950_404_8),
            "{v:?}"
        );
        // Open: it goes on, and there is no work for that.
        let (r, cells, _) = run(1.2, false);
        assert!(matches!(r, Err(MassError::Exhausted { limit: 0 })), "{r:?}");
        assert_eq!(cells, CELL_BUDGET);
        for by in [0.3, 1.2] {
            let (r, _, used) = run(by, true);
            assert!(matches!(r, Err(MassError::Cancelled)), "{r:?}");
            assert_eq!(used, 0);
        }
    }

    /// A sign open at [`CELL_BUDGET`] cells is found by going on, and it ends there: not firm,
    /// as asked, but signed. An enclosure that may not go on ends open.
    #[test]
    fn a_sign_open_at_the_cells_of_an_enclosure_goes_on() {
        let (b, c) = (block(), jumping_trim());
        let cell = widened(&b, &c, 1.2);
        let run = |cap: usize| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut e = level_engine(level_face(&b), &c, Meter::new(&mut budget, &stop));
            for _ in 0..CELL_BUDGET {
                e.insert(cell);
            }
            e.cap = cap;
            let (v, settle) = e
                .run_unless(|x| firm(x, CERTIFIED), |_, _| false, signed)
                .unwrap();
            assert_eq!(settle, Settle::CellCap);
            (v, e.cells.len())
        };
        let (open, cells) = run(CELL_BUDGET);
        assert!(!signed(open) && cells == CELL_BUDGET, "{open:?}");
        let (v, cells) = run(sign_cap(CELL_BUDGET));
        assert!(signed(v) && !firm(v, CERTIFIED), "{v:?}");
        assert!(open.lo <= v.lo && v.hi <= open.hi, "{v:?} {open:?}");
        assert!(CELL_BUDGET < cells && cells < 2 * CELL_BUDGET, "{cells}");
    }

    /// Memory declined past [`CELL_BUDGET`] leaves the cells and the range as they are.
    #[test]
    fn a_declined_growth_keeps_the_range() {
        let (b, c) = (block(), jumping_trim());
        let cell = widened(&b, &c, 1.2);
        let (mut budget, stop) = (Budget::new(0), Stop::new());
        let mut e = level_engine(level_face(&b), &c, Meter::new(&mut budget, &stop));
        for _ in 0..CELL_BUDGET {
            e.insert(cell);
        }
        let before = e.total().unwrap();
        // More than an address space holds: the reservation itself fails.
        e.cap = usize::MAX;
        let (v, settle) = e.run_unless(signed, |_, _| false, signed).unwrap();
        assert_eq!((v, settle), (before, Settle::CellCap));
        assert_eq!((e.cells.len(), e.heap.len()), (CELL_BUDGET, CELL_BUDGET));
        assert_eq!(budget.used(), 0);
    }

    /// Past [`CELL_BUDGET`] a net's column is refined whole or not at all: where its span cells
    /// don't fit it stays one cell, still queued, and the range holds the volume.
    #[test]
    fn a_column_that_does_not_fit_stays_whole() {
        let b = bumped_block();
        let faces = body_weights(&b);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let want = enclose_volume(&b, 1e-6, &mut budget, &stop).unwrap();
        let mut meter = Meter::new(&mut budget, &stop);
        let set = prepare(&faces, Nets::Refused, false, &mut meter).unwrap();
        let mut e = build(set, meter, Start::Columns).unwrap();
        // The widest cell is a column of more than two spans; the rest up to the count are zero.
        let columns: Vec<Cell> = e
            .cells
            .iter()
            .copied()
            .filter(|c| matches!(c.kind, Kind::Column { .. }))
            .collect();
        let (i, spans) = columns
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let Kind::Column { face, piece } = c.kind else {
                    unreachable!()
                };
                let laid = e.column_cells((face, piece), (c.t0, c.t1), 0).unwrap();
                (i, laid.len())
            })
            .max_by_key(|x| x.1)
            .unwrap();
        assert!(spans > 2, "{spans}");
        let tall = columns[i];
        let zero = Cell {
            value: Ivl::from(0.0),
            depth: MAX_DEPTH,
            ..tall
        };
        while e.cells.len() < CELL_BUDGET {
            e.insert(zero);
        }
        let at = e
            .cells
            .iter()
            .position(|c| {
                matches!(c.kind, Kind::Column { .. })
                    && (c.t0, c.t1, c.value) == (tall.t0, tall.t1, tall.value)
            })
            .unwrap();
        // The tall column alone is queued, with room for all its cells but one.
        let queued = e.heap.drain().find(|x| x.cell == at).unwrap();
        e.heap.push(queued);
        e.cap = CELL_BUDGET + spans - 2;
        let used = e.meter.used();
        let (v, settle) = e.run_unless(|_| false, |_, _| false, |_| false).unwrap();
        assert_eq!((settle, e.cells.len()), (Settle::CellCap, CELL_BUDGET));
        assert_eq!((e.heap.len(), e.meter.used()), (1, used));
        assert!(matches!(e.cells[at].kind, Kind::Column { .. }));
        assert!(v.lo <= want.lo && want.hi <= v.hi, "{v:?} {want:?}");
        // With room for the last one too, all of them are laid.
        e.cap += 1;
        let (w, _) = e.run_unless(|_| false, |_, _| false, |_| false).unwrap();
        assert_eq!(e.cells.len(), e.cap);
        assert!(matches!(e.cells[at].kind, Kind::Span { .. }));
        assert!(v.lo <= w.lo && w.hi <= v.hi, "{w:?} {v:?}");
        assert!(w.lo <= want.lo && want.hi <= w.hi, "{w:?} {want:?}");
    }

    /// A column's lines are found under the stop flag: set by then, it is the error, and the
    /// column stays as it is.
    #[test]
    fn a_stop_is_seen_while_a_column_is_prepared() {
        let b = bumped_block();
        let faces = body_weights(&b);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut meter = Meter::new(&mut budget, &stop);
        let set = prepare(&faces, Nets::Refused, false, &mut meter).unwrap();
        let mut e = build(set, meter, Start::Columns).unwrap();
        e.cap = 2 * CELL_BUDGET;
        let columns: Vec<usize> = (0..e.cells.len())
            .filter(|&i| matches!(e.cells[i].kind, Kind::Column { .. }))
            .collect();
        let (at, laid) = columns
            .into_iter()
            .map(|i| (i, e.room_for(i).unwrap().unwrap().spans.left()))
            .max_by_key(|x| x.1)
            .unwrap();
        assert!(laid > 2, "{laid}");
        let (cells, used) = (e.cells.len(), e.meter.used());
        stop.set();
        let r = e.room_for(at).map(|room| room.is_some());
        assert!(matches!(r, Err(MassError::Cancelled)), "{r:?}");
        assert_eq!((e.cells.len(), e.meter.used()), (cells, used));
        assert!(matches!(e.cells[at].kind, Kind::Column { .. }));
    }

    /// Room for a column holds the spans it is refined to, from above its base and below it, held
    /// on a line and between lines.
    #[test]
    fn a_columns_spans_are_counted_as_they_come() {
        for base in [0.0, 2.5, 9.0] {
            for level in [None, Some(3.0), Some(base)] {
                let lines: Vec<f64> = match base {
                    9.0 => vec![3.0, 4.0, 5.0],
                    0.0 => vec![1.0, 2.0, 3.0],
                    _ => Vec::new(),
                };
                let mut spans = Spans::new(base, lines, level);
                let mut left = spans.left();
                while spans.next().is_some() {
                    left -= 1;
                    assert_eq!(spans.left(), left, "{base} {level:?}");
                }
                assert_eq!(left, 0, "{base} {level:?}");
            }
        }
    }

    /// Cells that can't be refined charge nothing: a stop set while they are drained is seen
    /// within a block of them.
    #[test]
    fn a_stop_is_seen_among_cells_that_are_done() {
        use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
        let (b, c) = (block(), jumping_trim());
        let cell = Cell {
            depth: MAX_DEPTH,
            ..widened(&b, &c, 1.2)
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut e = level_engine(level_face(&b), &c, Meter::new(&mut budget, &stop));
        for _ in 0..CELL_BUDGET {
            e.insert(cell);
        }
        e.cap = sign_cap(CELL_BUDGET);
        let after = AtomicUsize::new(0);
        let r = e.run_unless(
            |_| false,
            |_, _| {
                after.fetch_add(usize::from(stop.is_set()), Relaxed);
                false
            },
            |_| {
                stop.set();
                false
            },
        );
        assert!(matches!(r, Err(MassError::Cancelled)), "{r:?}");
        let after = after.into_inner();
        assert!(after <= POLL, "{after}");
    }

    /// How far a sign may go on: four times its start, by no more than [`SIGN_EXTRA`] cells.
    #[test]
    fn a_signs_cells_are_bounded() {
        assert_eq!(sign_cap(CELL_BUDGET / 4), CELL_BUDGET);
        assert_eq!(sign_cap(644_454), 2_577_816);
        assert_eq!(sign_cap(10_000_000), 10_000_000 + SIGN_EXTRA);
        assert_eq!(sign_cap(usize::MAX), usize::MAX);
        assert_eq!(size_of::<Cell>() + size_of::<Entry>(), 144);
    }

    /// A span across a trim's `C^1` joins (a quadratic's simple knots, its second
    /// derivative jumping) holds the cells between them, each enclosed to its full order
    /// (at the full order across the joins it would not); it is split at its middle join.
    #[test]
    fn a_cell_across_joins_holds_the_cells_between_them() {
        let (b, c) = (block(), jumping_trim());
        let joins = curve_joins(&c, 0.0, 1.0);
        assert_eq!(joins.len(), 9);
        assert!(joins.iter().all(|j| j.1 == 1));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut e = level_engine(level_face(&b), &c, Meter::new(&mut budget, &stop));
        let span = level_span;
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
        assert!(e.refine(0, None).unwrap());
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
            let length = |e, d| length_of(&s, &Slits::NONE, e, d);
            for side in [0.0, 1.0] {
                let e = Point2::new(0.25e-6, side);
                let bound = length(e, Vec2::new(0.5e-6, 0.0));
                assert!(
                    bound.hi >= exact && bound.hi <= 3e-6,
                    "{w1} {w2} side {side}: {bound:?}, exact {exact}"
                );
            }
            let crossed = length(Point2::new(0.5e-6, 0.0), Vec2::new(0.5 - 0.5e-6, 0.0));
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
