// Written for solidcorex. Apache-2.0.
//! A face's boundary crossing itself (row `PF776`): under [`Scope::Full`](crate::Scope), two
//! edges of one face that pass through each other, or that lie along each other, away from
//! a vertex they share. Neither `Draft::finish` nor the contract asks this: the records of
//! such a face are consistent, its loops close, and its volume is a number.
//!
//! **Which pairs.** Every edge with a curve that bounds the face, each once, of every loop,
//! against every other whose box comes within the pair's allowance: neighbours too, and a
//! NURBS edge against itself (a line or a conic over at most a period does not cross
//! itself). The pair's allowance `allowed` is the sum of the two edges' reaches: the true
//! edges lie anywhere within them. All of it is read in space, so a seam, a pole or a
//! pcurve's parameterization does not matter.
//!
//! **A crossing** ([`Finding::LoopsCross`]). Take a frame on the surface where the edges
//! meet: `T` along both, `N` across them, `up` the normal. Over a window of `x = T . p` where
//! both edges move along `T`, they are graphs `y_a(x)` and `y_b(x)`, and `D = y_a - y_b`.
//! With `D'` enclosed clear of zero over the window and `D` of opposite signs at its ends,
//! the pieces cross exactly once. Each graph's slope is enclosed, so an end of one piece
//! lies at least `|D| / sqrt(1 + slope^2)` from the whole of the other piece. Where that is past
//! `allowed` at both ends of the window, no movement of the two edges by their reaches
//! takes an end of one across the other, so the parity of their crossings cannot change: the
//! true edges cross. The window's patch of the surface must be one sheet over the frame's
//! plane, which its enclosed partials prove (a map of a convex box whose preconditioned
//! Jacobian has a positive definite symmetric part is one to one). The window is doubled
//! while the proof holds, and `depth` is the best bound reached.
//!
//! **Clear.** A pair of pieces is dropped when
//!
//! - their boxes are further apart than `allowed`, or their heights off the frame's plane are
//!   (each piece's height enclosed over its box and, about its middle, by the mean value
//!   theorem: two edges round a thin tube lie side by side in the frame's plane and apart
//!   along its normal, row `PF1541`);
//! - they leave a shared vertex with no chord of one along a chord of the other (the enclosed
//!   derivatives' cross product or scalar product is clear of zero): they meet there only.
//!   An edge stopping at the vertex with zero speed exactly (a collapsed handle, row
//!   `PF3223`) has its chords there read from its second derivative instead (`Piece::chord`);
//! - `D` is clear of zero over the window, or is monotone with one sign at both ends;
//! - `D` is monotone or bends one way, and the crossings that leaves are no deeper than the
//!   allowance: the dip between two of them is within it (a tangent contact), or an edge
//!   ends within it of the other (a vertex on an edge, two edges leaving a shared vertex in
//!   one direction). A crossing's depth is at most the distance its shortest arm gets to.
//!
//! `D'` is enclosed as the difference of the slopes and, to second order, as its value at
//! the window's middle plus the difference of the bends times the window: two arcs that
//! run beside each other 1e-4 apart are parted over windows of a hundredth of their
//! radius, not of 1e-4 (a piece's slope alone varies more than the arcs' directions
//! differ). Other pairs are halved, the longer piece first.
//!
//! **An overlap** ([`Finding::EdgesOverlap`]) is looked for first, since halving never ends on
//! one. The run goes from one end of an edge to another, both within `same` of the other
//! edge, and the whole of it is within `same` of the other edge by the certified one-sided
//! Hausdorff distance (`scx_surface::curve_curve_gap`). `same` is the wider of the two
//! edges' reaches, not their sum: one edge lies inside the other's own reach. Two edges
//! further apart than that are two, as two vertices are (a coil whose end stands a hair
//! past a resolution over its start has such a wall), though neither is proved clear of
//! the other. It must be longer than [`LONG`]` same`. A run that starts or stops because the edges part is none: a tangent
//! contact, and two edges that leave a vertex at a small angle, are within any allowance
//! of each other over some length. A vertex splitting an edge does not change that: a run
//! from a vertex both edges have to an end of one that the other passes is none where the
//! crossing rules read the two clear over it (`Pair::parts`, row `PF1693`: a seam vertex a
//! little off a touch).
//!
//! **The rule for a contact line.** A solid may touch itself along a line (two round holes
//! that meet along a ruling). The face may then have two edges that lie along each other
//! from one vertex to another, and the records tell it by three things:
//!
//! - *both edges end at both ends of the overlap.* Where only one does, the other passes the
//!   vertex without ending, so the boundary folds back along itself (a spike) or runs along
//!   another loop unsplit: the finding;
//! - *in uv the two lie whole periods apart, in one loop.* A loop is a closed chain in uv, so
//!   the face goes all the way round its surface from one to the other: a wall that
//!   touches itself, and no entry;
//! - otherwise the two coincide in uv too, with none of the face between them or all of it.
//!   A lens of no width has the same records as a contact there: undecided
//!   ([`Why::Contact`]).
//!
//! **Budget** (74 R6): each face in order gets an equal share of what is left, and each of its
//! pairs an equal share of that; one unit per piece enclosed, and one per [`A_UNIT`] spans of the
//! face's edges. A pair that spends its share
//! or [`PIECES`] pieces is [`Why::Exhausted`]. Each pair has at most one undecided entry.

use std::collections::BTreeMap;
use std::rc::Rc;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, Bracket, GapError, Short, Surface, curve_curve_gap, point_curve_gap};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, NEAR, reach};

mod spans;

use spans::Spans;

/// An overlap is longer than this many times the distance its edges lie within.
pub(crate) const LONG: f64 = 10.0;

/// The most piece pairs one pair of edges is cut into.
const PIECES: u32 = 4096;

/// The most times one piece is halved.
const CUTS: u32 = 40;

/// The windows a crossing's proof is tried on, each twice the last.
const WINDOWS: usize = 40;

/// What the frame's rounding can take off a distance, as a share of it: the frame's vectors
/// are unit and perpendicular to a few ulps, and this is thousands.
const FRAME: f64 = 1e-12;

/// Every crossing and overlap of a face's own edges (see the module doc).
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let n = body.faces().len();
    let mut read = Read::new();
    for (i, f) in body.faces().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i).max(1) as u64;
        let mut sub = Budget::new(share);
        face(body, f, &mut read, &mut sub, stop, &mut out)?;
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(out)
}

/// The edges' enclosures, which the two faces of an edge share.
type Read<'a> = BTreeMap<EdgeId, Rc<Spans<'a>>>;

/// How many spans of an edge are read for one unit of the budget.
const A_UNIT: usize = 64;

/// A boundary edge of the face.
#[derive(Clone)]
struct Bound<'a> {
    id: EdgeId,
    curve: &'a Curve,
    spans: Rc<Spans<'a>>,
    /// Its pcurves on the face, one a use, and the loop each is in.
    uv: Vec<(usize, &'a Curve2)>,
    lo: f64,
    hi: f64,
    ends: [VertexId; 2],
    bx: Point3<Ivl>,
    reach: f64,
    /// The derivative is continuous, so a second-order form holds over any piece.
    smooth: bool,
    /// Whether the curve stops at each end with zero speed, exactly ([`Curve::stops_at`],
    /// row `PF3223`): a piece from such an end has its chords read from `C''`.
    stops: [bool; 2],
}

/// A piece of an edge: its box, its derivative's, and whether it holds the edge's ends.
#[derive(Clone, Copy)]
struct Piece {
    lo: f64,
    hi: f64,
    p: Point3<Ivl>,
    d: Vec3<Ivl>,
    /// A box holding a positive multiple of every chord of the piece, taken the edge's way:
    /// `d`, or on a piece from an end where the edge stops with zero speed exactly, `C''`
    /// over the piece (signed the edge's way): there `C'(t) = (t - e) M`, `M` in the hull of
    /// `C''` between `e` and `t`, so a chord, the integral of `C'` over a run of one sign
    /// of `t - e`, is a positive multiple of a mean of `M` (row `PF3223`: a collapsed handle
    /// leaving a shared vertex, whose `d` holds zero there however fine the piece).
    chord: Vec3<Ivl>,
    ends: [bool; 2],
    cuts: u32,
}

impl Bound<'_> {
    fn piece(&self, lo: f64, hi: f64, ends: [bool; 2], cuts: u32) -> Piece {
        let j = self.spans.jet(lo, hi);
        let [d] = j.d;
        let from = |k: usize| {
            ends.get(k).copied().unwrap_or(false) && self.stops.get(k).copied().unwrap_or(false)
        };
        let chord = match (from(0), from(1)) {
            (true, false) => self.spans.jet2(lo, hi).d[1],
            (false, true) => {
                let m = self.spans.jet2(lo, hi).d[1];
                let zero = Ivl::from(0.0);
                Vec3::new(zero - m.x, zero - m.y, zero - m.z)
            }
            _ => d,
        };
        Piece {
            lo,
            hi,
            p: j.point,
            d,
            chord,
            ends,
            cuts,
        }
    }

    fn whole(&self) -> Piece {
        self.piece(self.lo, self.hi, [true; 2], 0)
    }

    fn halves(&self, p: &Piece) -> [Piece; 2] {
        let m = p.lo + 0.5 * (p.hi - p.lo);
        let [first, last] = p.ends;
        [
            self.piece(p.lo, m, [first, false], p.cuts + 1),
            self.piece(m, p.hi, [false, last], p.cuts + 1),
        ]
    }

    /// The edge's parameter at an end.
    const fn end(&self, i: usize) -> f64 {
        if i == 0 { self.lo } else { self.hi }
    }

    /// The parameter of the point nearest `p`, as Newton's steps find it from the nearest of
    /// a few samples: a guess, never part of a proof.
    fn foot(&self, p: Point3) -> f64 {
        const SAMPLES: u32 = 16;
        let w = self.hi - self.lo;
        let mut s = self.lo;
        let mut best = f64::INFINITY;
        for k in 0..=SAMPLES {
            let t = self.lo + w * f64::from(k) / f64::from(SAMPLES);
            let d = self.curve.point(t).distance_squared(p);
            if d < best {
                (best, s) = (d, t);
            }
        }
        for _ in 0..24 {
            let j = self.curve.jet::<1>(s, Approach::Above);
            let [d] = j.d;
            let next = (s + (p - j.point).dot(d) / d.dot(d)).clamp(self.lo, self.hi);
            if next.is_nan() || (next - s).abs() <= 1e-15 * w {
                break;
            }
            s = next;
        }
        s
    }
}

const fn clear(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// A lower bound on the distance between two boxes.
fn gap(a: &Point3<Ivl>, b: &Point3<Ivl>) -> f64 {
    let g = |x: Ivl, y: Ivl| {
        round_down(x.lo - y.hi)
            .max(round_down(y.lo - x.hi))
            .max(0.0)
    };
    let (x, y, z) = (g(a.x, b.x), g(a.y, b.y), g(a.z, b.z));
    let sum = round_down(round_down(round_down(x * x) + round_down(y * y)) + round_down(z * z));
    round_down(sum.max(0.0).sqrt()).max(0.0)
}

/// The longest side of a box.
fn side(a: &Point3<Ivl>) -> f64 {
    let w = |x: Ivl| x.hi - x.lo;
    w(a.x).max(w(a.y)).max(w(a.z))
}

/// `dir . v`.
fn along(dir: Vec3, v: Vec3<Ivl>) -> Ivl {
    v.x.times_point(dir.x) + v.y.times_point(dir.y) + v.z.times_point(dir.z)
}

/// No chord of a piece with derivatives `a` is parallel to a chord of one with `b`.
fn skew(a: Vec3<Ivl>, b: Vec3<Ivl>) -> bool {
    clear(a.y * b.z - a.z * b.y) || clear(a.z * b.x - a.x * b.z) || clear(a.x * b.y - a.y * b.x)
}

/// What both hold; `a` when rounding leaves nothing (they enclose one value).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

/// Directions on the surface where two pieces meet (module doc).
#[derive(Clone, Copy)]
struct Frame {
    o: Point3,
    t: Vec3,
    n: Vec3,
    up: Vec3,
}

impl Frame {
    fn new(surface: &Surface, a: &Bound<'_>, s: f64, b: &Bound<'_>, t: f64) -> Option<Self> {
        let (ja, jb) = (
            a.curve.jet::<1>(s, Approach::Above),
            b.curve.jet::<1>(t, Approach::Above),
        );
        let ([da], [db]) = (ja.d, jb.d);
        let (da, db) = (da.normalized()?.as_vec(), db.normalized()?.as_vec());
        let db = if da.dot(db) < 0.0 { -db } else { db };
        let dir = (da + db).normalized()?.as_vec();
        let up =
            a.uv.first()
                .and_then(|(_, c)| surface.normal(c.point(s), [Approach::Above; 2]))
                .map(UnitVec3::as_vec)
                .filter(|n| dir.dot(*n).abs() < 0.5)?;
        let n = up.cross(dir).normalized()?.as_vec();
        let up = dir.cross(n).normalized()?.as_vec();
        Some(Self {
            o: ja.point,
            t: dir,
            n,
            up,
        })
    }

    fn at(&self, dir: Vec3, p: Point3<Ivl>) -> Ivl {
        along(
            dir,
            Vec3::new(
                p.x - Ivl::from(self.o.x),
                p.y - Ivl::from(self.o.y),
                p.z - Ivl::from(self.o.z),
            ),
        )
    }
}

/// A piece of an edge as a graph `y(x)` in a frame.
struct Graph<'a> {
    curve: &'a Curve,
    frame: Frame,
    lo: f64,
    hi: f64,
    /// Whether `x` rises with the parameter.
    up: bool,
    /// `x` at the left and right ends, and whether the edge ends there.
    left: (Ivl, bool),
    right: (Ivl, bool),
    slope: Ivl,
    /// `y''`, for a smooth edge.
    bend: Option<Ivl>,
    /// The height off the frame's plane.
    z: Ivl,
}

impl<'a> Graph<'a> {
    fn new(b: &Bound<'a>, lo: f64, hi: f64, ends: [bool; 2], f: Frame) -> Option<Self> {
        let (p, d, dd) = if b.smooth {
            let j = b.spans.jet2(lo, hi);
            let [d, dd] = j.d;
            (j.point, d, Some(dd))
        } else {
            let j = b.spans.jet(lo, hi);
            let [d] = j.d;
            (j.point, d, None)
        };
        let (dx, dy) = (along(f.t, d), along(f.n, d));
        if !clear(dx) {
            return None;
        }
        let x = |t: f64| f.at(f.t, b.curve.point_over(Ivl::from(t)));
        let [first, last] = ends;
        let (l, r) = ((x(lo), first), (x(hi), last));
        let up = dx.lo > 0.0;
        let (left, right) = if up { (l, r) } else { (r, l) };
        let bend = dd
            .map(|dd| (along(f.n, dd) * dx - dy * along(f.t, dd)) / (dx * dx * dx))
            .filter(|b| b.is_finite());
        // The height's mean value form about the middle too: across an arc's piece the
        // height off the frame's plane varies at second order where the box's does at first
        // (two edges round a tube, apart along its normal, PF1541).
        let m = lo + 0.5 * (hi - lo);
        let off = Ivl::new(round_down(lo - m), round_up(hi - m));
        let z = meet(
            f.at(f.up, p),
            f.at(f.up, b.curve.point_over(Ivl::from(m))) + along(f.up, d) * off,
        );
        let mut g = Self {
            curve: b.curve,
            frame: f,
            lo,
            hi,
            up,
            left,
            right,
            slope: dy / dx,
            bend,
            z,
        };
        if !g.slope.is_finite() || !left.0.is_finite() || !right.0.is_finite() {
            return None;
        }
        // The slope's mean value form about the middle.
        if let Some(bend) = g.bend {
            let m = left.0.hull(right.0).mid();
            let (_, at) = g.read(m);
            let s = at + bend * (left.0.hull(right.0) - Ivl::from(m));
            g.slope = meet(g.slope, s);
        }
        Some(g)
    }

    /// `y` and `y'` at `x` (past the piece's ends, of its continuation within its bounds).
    fn read(&self, x: f64) -> (Ivl, Ivl) {
        let f = &self.frame;
        let (l, r) = (self.left.0.mid(), self.right.0.mid());
        let share = if r > l { (x - l) / (r - l) } else { 0.5 };
        let share = if self.up { share } else { 1.0 - share };
        let mut t = (self.lo + share * (self.hi - self.lo)).clamp(self.lo, self.hi);
        for _ in 0..8 {
            let j = self.curve.jet::<1>(t, Approach::Above);
            let [d] = j.d;
            let next = (t + (x - f.t.dot(j.point - f.o)) / f.t.dot(d)).clamp(self.lo, self.hi);
            if next.is_nan() || (next - t).abs() <= 1e-15 * (self.hi - self.lo) {
                break;
            }
            t = next;
        }
        let t = if t.is_nan() { self.lo } else { t };
        let j = self.curve.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
        let [d] = j.d;
        let off = Ivl::from(x) - f.at(f.t, j.point);
        let y = f.at(f.n, j.point) + self.slope * off;
        let slope = self.bend.map_or(self.slope, |b| {
            meet(self.slope, along(f.n, d) / along(f.t, d) + b * off)
        });
        (y, slope)
    }
}

/// Two graphs over the `x` they share.
struct Window {
    lo: f64,
    hi: f64,
    /// `D` at the ends, and whether an edge ends there.
    left: (Ivl, bool),
    right: (Ivl, bool),
    /// `D` over the window.
    all: Ivl,
    /// `D'` and `D''` over the window.
    slope: Ivl,
    bend: Option<Ivl>,
    /// The largest slope of either graph.
    steep: f64,
}

impl Window {
    /// `None` when the pieces share no `x`.
    fn new(a: &Graph<'_>, b: &Graph<'_>) -> Option<Self> {
        let lo = a.left.0.lo.max(b.left.0.lo);
        let hi = a.right.0.hi.min(b.right.0.hi);
        if lo > hi {
            return None;
        }
        let m = lo + 0.5 * (hi - lo);
        let diff = |x: f64| {
            let ((ya, sa), (yb, sb)) = (a.read(x), b.read(x));
            (ya - yb, sa - sb)
        };
        let off = Ivl::new(round_down(lo - m), round_up(hi - m));
        let (ym, sm) = diff(m);
        let mut slope = a.slope - b.slope;
        let bend = a.bend.zip(b.bend).map(|(x, y)| x - y);
        if let Some(c) = bend {
            slope = meet(slope, sm + c * off);
        }
        let mut all = ym + slope * off;
        if let Some(c) = bend {
            let sq = Ivl::new(0.0, round_up(off.mag() * off.mag()));
            all = meet(all, ym + sm * off + c * sq * Ivl::from(0.5));
        }
        let ends = |x: f64, p: (Ivl, bool), q: (Ivl, bool)| {
            // The edge whose piece stops there, if it is the edge's end.
            (
                diff(x).0,
                (p.1 && p.0.lo <= x && x <= p.0.hi) || (q.1 && q.0.lo <= x && x <= q.0.hi),
            )
        };
        Some(Self {
            lo,
            hi,
            left: ends(lo, a.left, b.left),
            right: ends(hi, a.right, b.right),
            all,
            slope,
            bend,
            steep: a.slope.mag().max(b.slope.mag()),
        })
    }

    /// A lower bound on the distance from an end to the whole of the other piece.
    fn apart(&self, d: Ivl) -> f64 {
        let s = round_up(round_up(1.0 + round_up(self.steep * self.steep)).sqrt());
        round_down(round_down(d.mig() / s) * (1.0 - FRAME)).max(0.0)
    }

    /// The zero of a monotone `D`: Newton's steps, or the chord's where one leaves the
    /// bracket. A guess.
    fn root(&self, a: &Graph<'_>, b: &Graph<'_>) -> f64 {
        let (mut lo, mut hi) = (self.lo, self.hi);
        let (l, r) = (self.left.0.mid(), self.right.0.mid());
        let inside = |x: f64, lo: f64, hi: f64| {
            if lo <= x && x <= hi {
                x
            } else {
                lo + 0.5 * (hi - lo)
            }
        };
        let mut x = inside(lo + (hi - lo) * (l / (l - r)), lo, hi);
        for _ in 0..24 {
            let ((ya, sa), (yb, sb)) = (a.read(x), b.read(x));
            let d = (ya - yb).mid();
            if (d > 0.0) == (l > 0.0) {
                lo = x;
            } else {
                hi = x;
            }
            let next = inside(x - d / (sa - sb).mid(), lo, hi);
            let step = (next - x).abs();
            x = next;
            if step <= 1e-12 * (self.hi - self.lo) {
                break;
            }
        }
        x
    }
}

/// What a window says of its two pieces.
enum Look {
    /// Nothing in them is a crossing deeper than the allowance.
    Clear,
    /// At most one crossing: `D` is monotone.
    Once,
    /// Cut finer.
    Cut,
}

/// Reads a window (module doc, **Clear**). `end` is the allowance at an edge's end.
fn look(w: &Window, allowed: f64, end: f64) -> Look {
    if clear(w.all) {
        return Look::Clear;
    }
    let ((l, l_end), (r, r_end)) = (w.left, w.right);
    let stops = |d: Ivl, e: bool| e && d.mag() <= end;
    let same = (l.lo > 0.0 && r.lo > 0.0) || (l.hi < 0.0 && r.hi < 0.0);
    if clear(w.slope) {
        if same || stops(l, l_end) || stops(r, r_end) {
            return Look::Clear;
        }
        return Look::Once;
    }
    if let Some(c) = w.bend.filter(|c| clear(*c)) {
        // Bends up: look at it upside down where it bends down.
        let (l, r, all) = if c.lo > 0.0 {
            (l, r, w.all)
        } else {
            (-l, -r, -w.all)
        };
        let (below_l, below_r) = (l.hi < 0.0, r.hi < 0.0);
        if (below_r && (below_l || stops(l, l_end))) || (below_l && stops(r, r_end)) {
            return Look::Clear;
        }
        let (above_l, above_r) = (l.lo > 0.0 || stops(l, l_end), r.lo > 0.0 || stops(r, r_end));
        if above_l && above_r && all.lo >= -allowed {
            return Look::Clear;
        }
    }
    Look::Cut
}

/// The uv box of the window's two pieces, the second moved by whole periods next to the
/// first.
fn patch(surface: &Surface, a: (&Curve2, f64, f64), b: (&Curve2, f64, f64)) -> Option<Extent2d> {
    let (p, q) = (a.0.enclose_over(a.1, a.2), b.0.enclose_over(b.1, b.2));
    let domain = surface.domain();
    let near = |x: Ivl, y: Ivl, period: Option<f64>| {
        let k = period.map_or(0.0, |w| ((x.mid() - y.mid()) / w).round() * w);
        x.hull(y + Ivl::from(k))
    };
    let (u, v) = (
        near(p.x, q.x, domain.u.period()),
        near(p.y, q.y, domain.v.period()),
    );
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// Whether the surface over `uv` is one sheet over the frame's plane (module doc).
fn one_sheet(surface: &Surface, uv: Extent2d, f: &Frame) -> bool {
    let Some(j) = surface.jet1_over(uv) else {
        return false;
    };
    let (a, b) = (along(f.t, j.su), along(f.t, j.sv));
    let (c, d) = (along(f.n, j.su), along(f.n, j.sv));
    let (ma, mb, mc, md) = (a.mid(), b.mid(), c.mid(), d.mid());
    let det = ma * md - mb * mc;
    if det == 0.0 || !det.is_finite() {
        return false;
    }
    // The inverse at the middle, times the enclosure.
    let (ia, ib, ic, id) = (md / det, -mb / det, -mc / det, ma / det);
    let xx = a.times_point(ia) + c.times_point(ib);
    let xy = b.times_point(ia) + d.times_point(ib);
    let yx = a.times_point(ic) + c.times_point(id);
    let yy = b.times_point(ic) + d.times_point(id);
    let off = xy + yx;
    xx.lo > 0.0 && yy.lo > 0.0 && (xx * yy * Ivl::from(4.0) - off * off).lo > 0.0
}

/// What a crossing turned out to be.
enum Settled {
    /// No deeper than the allowance, or none.
    Shallow,
    Crossing {
        at: Point3,
        depth: Bracket,
        /// The parameters of the first edge it was proved over, and of the second.
        over: Over,
    },
    Open(Why),
}

/// Two edges of the face.
struct Pair<'a, 'b> {
    surface: &'a Surface,
    a: &'b Bound<'a>,
    b: &'b Bound<'a>,
    /// `joint[i][j]`: end `i` of `a` is end `j` of `b`.
    joint: [[bool; 2]; 2],
    allowed: f64,
    /// What an overlap's edges lie within: the wider reach.
    same: f64,
    /// The allowance at an edge's end: a shared vertex's own reach is added on both sides.
    end: f64,
}

impl Pair<'_, '_> {
    /// The one crossing of `a` near `s` and `b` near `t`, over windows doubled while the
    /// proof holds.
    fn settle(&self, f: Frame, s: f64, t: f64, budget: &mut Budget) -> Settled {
        let (a, b) = (self.a, self.b);
        let speed = |c: &Curve, t: f64| {
            let [d] = c.jet::<1>(t, Approach::Above).d;
            (f.t.dot(d).abs(), f.n.dot(d) / f.t.dot(d))
        };
        let ((va, sa), (vb, sb)) = (speed(a.curve, s), speed(b.curve, t));
        let (at_a, at_b) = (a.curve.point(s), b.curve.point(t));
        let mut h = 2.0 * self.allowed / (sa - sb).abs();
        let mut best: Option<(f64, [(f64, f64); 2])> = None;
        let mut why = Why::Precision;
        for step in 0..WINDOWS {
            if budget.charge(2).is_err() {
                why = Why::Exhausted;
                break;
            }
            let over = |c: &Bound<'_>, m: f64, v: f64| {
                let (lo, hi) = (m - h / v, m + h / v);
                (lo.max(c.lo), hi.min(c.hi), [lo <= c.lo, hi >= c.hi])
            };
            let (ia, ib) = (over(a, s, va), over(b, t, vb));
            if !(ia.0 < ia.1 && ib.0 < ib.1) {
                break;
            }
            let graphs = Graph::new(a, ia.0, ia.1, ia.2, f).zip(Graph::new(b, ib.0, ib.1, ib.2, f));
            let Some((ga, gb)) = graphs else {
                break;
            };
            let Some(w) = Window::new(&ga, &gb).filter(|w| clear(w.slope)) else {
                break;
            };
            // Over the first windows: passing one above the other is not meeting.
            if step < 4 && (ga.z - gb.z).mig() > self.allowed {
                return Settled::Shallow;
            }
            let ((l, l_end), (r, r_end)) = (w.left, w.right);
            let whole = ia.2 == [true; 2] && ib.2 == [true; 2];
            if (l.lo > 0.0 && r.lo > 0.0) || (l.hi < 0.0 && r.hi < 0.0) {
                if whole {
                    return Settled::Shallow;
                }
                h *= 2.0;
                continue;
            }
            if best.is_none()
                && ((l_end && self.ends_by(l, w.lo, &ga, &gb))
                    || (r_end && self.ends_by(r, w.hi, &ga, &gb)))
            {
                return Settled::Shallow;
            }
            let depth = w.apart(l).min(w.apart(r));
            if depth > self.allowed && clear(l) && clear(r) && best.is_none_or(|(d, _)| depth > d) {
                let sheet = a.uv.iter().any(|(_, ca)| {
                    b.uv.iter().any(|(_, cb)| {
                        patch(self.surface, (ca, ia.0, ia.1), (cb, ib.0, ib.1))
                            .is_some_and(|uv| one_sheet(self.surface, uv, &f))
                    })
                });
                if sheet {
                    best = Some((depth, [(ia.0, ia.1), (ib.0, ib.1)]));
                } else {
                    why = Why::Enclosure;
                }
            }
            if whole {
                if best.is_none() && depth <= self.allowed {
                    why = Why::AtAllowance;
                }
                break;
            }
            h *= 2.0;
        }
        let Some((depth, over)) = best else {
            return Settled::Open(why);
        };
        // No arm gets further from the crossing than it is long.
        let arm = |c: &Bound<'_>, lo: f64, hi: f64| {
            let [p, q] = [c.spans.jet(lo.min(hi), lo.max(hi)).point; 2];
            (q - p).norm().hi
        };
        let longest = [
            arm(a, a.lo, s),
            arm(a, s, a.hi),
            arm(b, b.lo, t),
            arm(b, t, b.hi),
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min);
        Settled::Crossing {
            at: at_a.midpoint(at_b),
            depth: Bracket::new(depth, longest.max(depth))
                .unwrap_or_else(|| unreachable!("a finite lower bound")),
            over,
        }
    }

    /// Whether the edge that ends at `x`, where the graphs are `d` apart, ends within the
    /// allowance of the other edge.
    fn ends_by(&self, d: Ivl, x: f64, a: &Graph<'_>, b: &Graph<'_>) -> bool {
        if d.mag() <= self.end {
            return true;
        }
        // Straight across is further than the nearest point: the foot, from either side.
        let (p, q) = (
            self.a.curve.point(param(a, x)),
            self.b.curve.point(param(b, x)),
        );
        let near = |p: Point3, onto: &Graph<'_>| {
            let j = onto.curve.jet::<1>(param(onto, x), Approach::Above);
            let [d] = j.d;
            let t = param(onto, x) + (p - j.point).dot(d) / d.dot(d);
            let foot = onto.curve.point_over(Ivl::from(t.clamp(onto.lo, onto.hi)));
            let off = |x: Ivl, y: f64| x - Ivl::from(y);
            Vec3::new(off(foot.x, p.x), off(foot.y, p.y), off(foot.z, p.z))
                .norm()
                .hi
                <= self.end
        };
        near(p, b) && near(q, a)
    }

    /// Whether `at` is within a shared vertex's reach.
    fn at_joint(&self, at: Point3) -> bool {
        self.joint.iter().enumerate().any(|(i, row)| {
            row.iter().any(|j| *j) && self.a.curve.point(self.a.end(i)).distance(at) <= self.end
        })
    }

    /// Whether one edge, from a vertex both have to the far end of its piece, stays within the
    /// allowance of the vertex: a crossing there has an arm no longer than that.
    fn by_joint(&self, pa: &Piece, pb: &Piece) -> bool {
        let short = |e: &Bound<'_>, p: &Piece, i: usize| {
            let (lo, hi) = if i == 0 { (e.lo, p.hi) } else { (p.lo, e.hi) };
            let at = e.curve.point(e.end(i));
            let arm = e.spans.jet(lo, hi).point;
            let off = |x: Ivl, y: f64| x - Ivl::from(y);
            Vec3::new(off(arm.x, at.x), off(arm.y, at.y), off(arm.z, at.z))
                .norm()
                .hi
                <= self.end
        };
        self.joint.iter().enumerate().any(|(i, row)| {
            row.iter()
                .enumerate()
                .any(|(j, hit)| *hit && (short(self.a, pa, i) || short(self.b, pb, j)))
        })
    }

    /// The crossings of the two pieces, halved until each pair of parts is told.
    fn search(&self, start: &(Piece, Piece), budget: &mut Budget) -> Told {
        let (a, b) = (self.a, self.b);
        let mut found: Vec<(Point3, Bracket, Over)> = Vec::new();
        let mut open: Option<(Point3, Why)> = None;
        let mut stack = vec![*start];
        let mut used = 0;
        while let Some((pa, pb)) = stack.pop() {
            if gap(&pa.p, &pb.p) > self.allowed {
                continue;
            }
            let mut shared = None;
            let mut joints = 0;
            for (i, row) in self.joint.iter().enumerate() {
                for (j, hit) in row.iter().enumerate() {
                    let at = |e: &[bool; 2], i: usize| e.get(i).copied().unwrap_or(false);
                    if *hit && at(&pa.ends, i) && at(&pb.ends, j) {
                        shared = Some((i, j));
                        joints += 1;
                    }
                }
            }
            if let (Some((i, j)), 1) = (shared, joints) {
                // Directed away from the vertex both have: no chord of one along the other's.
                let d = pa.chord.dot(pb.chord);
                let against = if i == j { d.hi < 0.0 } else { d.lo > 0.0 };
                if against || skew(pa.chord, pb.chord) {
                    continue;
                }
            }
            used += 1;
            let middle = |p: &Piece| p.lo + 0.5 * (p.hi - p.lo);
            if used > PIECES || budget.charge(2).is_err() {
                open = open.or_else(|| Some((a.curve.point(middle(&pa)), Why::Exhausted)));
                break;
            }
            let (s, t) = (middle(&pa), middle(&pb));
            if let Some(f) = Frame::new(self.surface, a, s, b, t)
                && let Some(ga) = Graph::new(a, pa.lo, pa.hi, pa.ends, f)
                && let Some(gb) = Graph::new(b, pb.lo, pb.hi, pb.ends, f)
            {
                // Heights off the frame's plane further apart than the allowance: the pieces
                // are, in space (module doc, **Clear**).
                if round_down((ga.z - gb.z).mig() * (1.0 - FRAME)) > self.allowed {
                    continue;
                }
                let Some(w) = Window::new(&ga, &gb) else {
                    continue;
                };
                match look(&w, self.allowed, self.end) {
                    Look::Clear => continue,
                    Look::Once => {
                        let x = w.root(&ga, &gb);
                        let (s, t) = (param(&ga, x), param(&gb, x));
                        let inside = |c: &Over| {
                            let [p, q] = c;
                            p.0 <= s && s <= p.1 && q.0 <= t && t <= q.1
                        };
                        if found.iter().any(|(_, _, over)| inside(over)) {
                            continue;
                        }
                        if self.at_joint(a.curve.point(s)) {
                            continue;
                        }
                        match self.settle(f, s, t, budget) {
                            Settled::Shallow => continue,
                            Settled::Crossing { at, depth, over } => {
                                found.push((at, depth, over));
                                continue;
                            }
                            Settled::Open(why @ (Why::AtAllowance | Why::Exhausted)) => {
                                open = open.or_else(|| Some((a.curve.point(s), why)));
                                continue;
                            }
                            Settled::Open(_) => {}
                        }
                    }
                    Look::Cut => {}
                }
            }
            let (la, lb) = (side(&pa.p), side(&pb.p));
            if pa.cuts.min(pb.cuts) >= CUTS || la.max(lb) <= NEAR * self.allowed {
                if shared.is_none() && !self.by_joint(&pa, &pb) {
                    open = open.or_else(|| Some((a.curve.point(s), Why::Precision)));
                }
                continue;
            }
            if budget.charge(2).is_err() {
                open = open.or_else(|| Some((a.curve.point(s), Why::Exhausted)));
                break;
            }
            if (la >= lb && pa.cuts < CUTS) || pb.cuts >= CUTS {
                stack.extend(a.halves(&pa).map(|h| (h, pb)));
            } else {
                stack.extend(b.halves(&pb).map(|h| (pa, h)));
            }
        }
        (found.into_iter().map(|(p, d, _)| (p, d)).collect(), open)
    }

    /// The run of one edge along the other from an end to an end, if there is one.
    fn overlap(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Run>, CheckError> {
        let (a, b) = (self.a, self.b);
        // The ends of either edge on the other: the parameters, and whether both end there.
        let mut marks: Vec<(f64, f64, bool)> = Vec::new();
        for (i, row) in self.joint.iter().enumerate() {
            for (j, hit) in row.iter().enumerate() {
                if *hit {
                    marks.push((a.end(i), b.end(j), true));
                }
            }
        }
        let [a0, a1] = [0, 1].map(|i| self.joint.get(i).is_some_and(|r| r.contains(&true)));
        let [b0, b1] = [0, 1].map(|j| self.joint.iter().any(|r| r.get(j) == Some(&true)));
        for (from, onto, i, shared) in [(a, b, 0, a0), (a, b, 1, a1), (b, a, 0, b0), (b, a, 1, b1)]
        {
            if shared {
                continue;
            }
            let p = from.curve.point(from.end(i));
            let boxed = Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z));
            if gap(&boxed, &onto.bx) > self.same {
                continue;
            }
            let t = onto.foot(p);
            if onto.curve.point(t).distance(p) > self.same {
                continue;
            }
            let own = from.end(i);
            marks.push(if core::ptr::eq(from, a) {
                (own, t, false)
            } else {
                (t, own, false)
            });
        }
        // The furthest two apart along `a`, then along `b` (where `a` is closed).
        let far = |key: fn(&(f64, f64, bool)) -> f64| {
            let by = |x: &&(f64, f64, bool), y: &&(f64, f64, bool)| key(x).total_cmp(&key(y));
            marks
                .iter()
                .min_by(by)
                .zip(marks.iter().max_by(by))
                .map(|(p, q)| (*p, *q))
        };
        let (Some((p, q)), Some((u, v))) = (far(|m| m.0), far(|m| m.1)) else {
            return Ok(None);
        };
        for (on, other, (lo, hi), (from, to), shared) in [
            (a, b, (p.0, q.0), (p.1, q.1), [p.2, q.2]),
            (b, a, (u.1, v.1), (u.0, v.0), [u.2, v.2]),
        ] {
            if let Some((length, gap)) = self.run_along(on, other, lo, hi, budget, stop)? {
                // From a vertex both edges have, the edges part however slowly: a contact.
                let joints = shared == [true; 2];
                if !joints && self.parts(on, other, [lo, hi], [from, to], shared) {
                    continue;
                }
                return Ok(Some(Run {
                    ends: [on.curve.point(lo), on.curve.point(hi)],
                    length,
                    gap,
                    joints,
                }));
            }
        }
        Ok(None)
    }

    /// Whether a run of `on` over `run` along `other` (from `over` on it), from a vertex both
    /// have at one end to an end of one that the other passes at the other, is a contact:
    /// over one window in the frame at the shared vertex, the crossing rules read the two
    /// clear (module doc, **Clear**: `D` leaves the vertex one way, or bends one way and
    /// stays within the allowance), so the edges part from the vertex and do not lie along
    /// each other, as they would were the edge not split there (module doc, the run; row
    /// `PF1693`: a seam vertex a little off a touch). Edges that lie along each other give
    /// `D` no sign, slope or bend to read, and stay an overlap.
    fn parts(
        &self,
        on: &Bound<'_>,
        other: &Bound<'_>,
        run: [f64; 2],
        over: [f64; 2],
        shared: [bool; 2],
    ) -> bool {
        let (s, t) = match shared {
            [true, false] => (run[0], over[0]),
            [false, true] => (run[1], over[1]),
            _ => return false,
        };
        let Some(f) = Frame::new(self.surface, on, s, other, t) else {
            return false;
        };
        let (Some(ga), Some(gb)) = (piece(on, run, f), piece(other, over, f)) else {
            return false;
        };
        Window::new(&ga, &gb)
            .is_some_and(|w| matches!(look(&w, self.allowed, self.end), Look::Clear))
    }

    /// Whether the face goes round its surface from one edge to the other: in uv, where a
    /// loop is a closed chain, each use of one lies whole periods from each use of the
    /// other, in one loop (module doc, the contact line).
    fn round(&self) -> bool {
        let d = self.surface.domain();
        let turns = |x: Point2, y: Point2| {
            let k = |x: f64, y: f64, w: Option<f64>| w.map_or(0.0, |w| ((x - y) / w).round());
            [k(x.x, y.x, d.u.period()), k(x.y, y.y, d.v.period())]
        };
        // `a`'s ends as ends of `b`: the same vertex at the same end, or the other way.
        let [[same, _], [_, too]] = self.joint;
        let (b0, b1) = if same && too {
            (self.b.lo, self.b.hi)
        } else {
            (self.b.hi, self.b.lo)
        };
        let apart = |(i, p): &(usize, &Curve2), (j, q): &(usize, &Curve2)| {
            let k = turns(p.point(self.a.lo), q.point(b0));
            i == j && k != [0.0; 2] && k == turns(p.point(self.a.hi), q.point(b1))
        };
        let mut uses = self.a.uv.iter().zip(core::iter::repeat(&self.b.uv));
        !self.a.uv.is_empty()
            && !self.b.uv.is_empty()
            && uses.all(|(p, all)| all.iter().all(|q| apart(p, q)))
    }

    /// The length and gap of `on` over `[lo, hi]` along `other`, when it is proved within
    /// `same` all the way and long enough.
    fn run_along(
        &self,
        on: &Bound<'_>,
        other: &Bound<'_>,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Bracket, Bracket)>, CheckError> {
        const PARTS: u32 = 8;
        let at = |k: u32| {
            on.curve
                .point(lo + (hi - lo) * f64::from(k) / f64::from(PARTS))
        };
        let mut length = 0.0;
        for k in 0..PARTS {
            let (p, q) = (at(k), at(k + 1));
            let d = |x: f64, y: f64| Ivl::from(x) - Ivl::from(y);
            length =
                round_down(length + Vec3::new(d(p.x, q.x), d(p.y, q.y), d(p.z, q.z)).norm().lo);
        }
        if length.is_nan() || length <= LONG * self.same {
            return Ok(None);
        }
        let (Some(over), Some(range)) = (Extent1d::new(lo, hi), Extent1d::new(other.lo, other.hi))
        else {
            return Ok(None);
        };
        let aim = Aim::Decide {
            allowance: self.same,
            width: NEAR * self.same,
        };
        // A few points first: a chain's neighbours and a lens's two sides are out at once.
        for k in [PARTS / 2, 1, PARTS - 1] {
            let p = at(k);
            if other.curve.point(other.foot(p)).distance(p) <= self.same {
                continue;
            }
            match point_curve_gap(p, other.curve, &range, aim, budget, stop) {
                Ok(g) if g.exceeds(self.same) == Some(false) => {}
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(CheckError::Cancelled),
                _ => return Ok(None),
            }
        }
        match curve_curve_gap(on.curve, &over, other.curve, &range, aim, budget, stop) {
            Ok(g) if g.exceeds(self.same) == Some(false) => {
                let j = on.spans.jet(lo, hi);
                let [d] = j.d;
                let most = round_up(d.norm().hi * round_up(hi - lo)).max(length);
                Ok(Bracket::new(length, most).map(|l| (l, g)))
            }
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(CheckError::Cancelled),
            _ => Ok(None),
        }
    }
}

/// The graph of an edge between two parameters in either order.
fn piece<'c>(e: &Bound<'c>, [x, y]: [f64; 2], f: Frame) -> Option<Graph<'c>> {
    let (lo, hi) = (x.min(y), x.max(y));
    let ends = [lo <= e.lo, hi >= e.hi];
    (lo < hi).then(|| Graph::new(e, lo, hi, ends, f)).flatten()
}

/// An edge along another.
struct Run {
    ends: [Point3; 2],
    length: Bracket,
    gap: Bracket,
    /// Both edges end at both ends of it.
    joints: bool,
}

/// The parameter of the graph's edge at `x`: a guess.
fn param(g: &Graph<'_>, x: f64) -> f64 {
    let f = &g.frame;
    let mut t = g.lo + 0.5 * (g.hi - g.lo);
    for _ in 0..24 {
        let j = g.curve.jet::<1>(t, Approach::Above);
        let [d] = j.d;
        let next = (t + (x - f.t.dot(j.point - f.o)) / f.t.dot(d)).clamp(g.lo, g.hi);
        if next.is_nan() || (next - t).abs() <= 1e-15 * (g.hi - g.lo) {
            break;
        }
        t = next;
    }
    t
}

/// Whether a curve's derivative is continuous inside `[lo, hi]`.
fn smooth(c: &Curve, lo: f64, hi: f64) -> bool {
    let Curve::Nurbs(n) = c else {
        return true;
    };
    let inside: Vec<f64> = n
        .knots()
        .iter()
        .copied()
        .filter(|t| lo < *t && *t < hi)
        .collect();
    inside
        .chunk_by(|x, y| x == y)
        .all(|same| same.len() < n.degree())
}

/// The face's edges with a curve, each once, by id; `Err` the first that has no box.
fn bounds<'a>(body: &Brep, f: Face<'a>, read: &mut Read<'a>) -> Result<Vec<Bound<'a>>, EdgeId> {
    let mut out: BTreeMap<EdgeId, Bound<'a>> = BTreeMap::new();
    for (k, l) in f.loops().enumerate() {
        for u in l.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let uv = match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some((k, curve)),
                UseGeom::Point(_) => None,
            };
            if let Some(b) = out.get_mut(&e.id()) {
                b.uv.extend(uv);
                continue;
            }
            let (lo, hi) = (interval.min(), interval.max());
            let spans = read
                .entry(e.id())
                .or_insert_with(|| Rc::new(Spans::new(curve, lo, hi)));
            let bx = spans.jet(lo, hi).point;
            if !(bx.x.is_finite() && bx.y.is_finite() && bx.z.is_finite()) {
                return Err(e.id());
            }
            let bound = Bound {
                id: e.id(),
                curve,
                spans: Rc::clone(spans),
                uv: uv.into_iter().collect(),
                lo,
                hi,
                ends: e.ends(),
                bx,
                reach: reach(e.accuracy(), body.resolution()),
                smooth: smooth(curve, lo, hi),
                stops: [curve.stops_at(lo), curve.stops_at(hi)],
            };
            out.insert(e.id(), bound);
        }
    }
    Ok(out.into_values().collect())
}

/// The face's pairs (see the module doc).
fn face<'a>(
    body: &Brep,
    f: Face<'a>,
    read: &mut Read<'a>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let edges = match bounds(body, f, read) {
        Ok(e) => e,
        Err(edge) => {
            out.undecided.push(Undecided::NotFinite {
                edge,
                face: Some(f.id()),
            });
            return Ok(());
        }
    };
    let spans: usize = edges.iter().map(|e| e.spans.count() / A_UNIT).sum();
    let _ = budget.charge(budget.remaining().min(spans as u64));
    // The boxes that meet, by a sweep along x.
    let mut order: Vec<(usize, &Bound<'_>)> = edges.iter().enumerate().collect();
    order.sort_by(|(i, a), (j, b)| a.bx.x.lo.total_cmp(&b.bx.x.lo).then(i.cmp(j)));
    let widest = edges.iter().map(|b| b.reach).fold(0.0, f64::max);
    let mut near: Vec<(usize, usize)> = Vec::new();
    for (k, &(i, a)) in order.iter().enumerate() {
        if matches!(a.curve, Curve::Nurbs(_)) {
            near.push((i, i));
        }
        for &(j, b) in order.iter().skip(k + 1) {
            if b.bx.x.lo > a.bx.x.hi + 2.0 * widest {
                break;
            }
            if gap(&a.bx, &b.bx) <= round_up(a.reach + b.reach) {
                near.push((i.min(j), i.max(j)));
            }
        }
    }
    near.sort_unstable();
    let n = near.len();
    for (k, (i, j)) in near.into_iter().enumerate() {
        let (Some(a), Some(b)) = (edges.get(i), edges.get(j)) else {
            continue;
        };
        let share = budget.remaining() / (n - k).max(1) as u64;
        let mut sub = Budget::new(share);
        if i == j {
            own(body, f, a, &mut sub, stop, out)?;
        } else {
            two(body, f, a, b, &mut sub, stop, out)?;
        }
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(())
}

/// One pair of different edges.
fn two(
    body: &Brep,
    f: Face<'_>,
    a: &Bound<'_>,
    b: &Bound<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let joint = a.ends.map(|x| b.ends.map(|y| x == y));
    let allowed = round_up(a.reach + b.reach);
    let wide = a
        .ends
        .iter()
        .filter(|v| b.ends.contains(v))
        .filter_map(|v| body.vertex(*v))
        .map(|v| reach(v.accuracy(), body.resolution()))
        .fold(0.0, f64::max);
    let pair = Pair {
        surface: f.surface(),
        a,
        b,
        joint,
        allowed,
        same: a.reach.max(b.reach),
        end: 2.0 * wide + allowed,
    };
    let mm = Length::from_mm(allowed);
    if let Some(run) = pair.overlap(budget, stop)? {
        let [from, to] = run.ends;
        if run.joints && pair.round() {
            return Ok(());
        }
        if run.joints {
            out.undecided.push(Undecided::LoopsCross {
                face: f.id(),
                a: a.id,
                b: b.id,
                near: from.midpoint(to),
                allowed: mm,
                why: Why::Contact,
            });
        } else {
            out.list.push(Finding::EdgesOverlap {
                face: f.id(),
                a: a.id,
                b: b.id,
                ends: [from, to],
                length: run.length,
                gap: run.gap,
                allowed: Length::from_mm(pair.same),
            });
        }
        return Ok(());
    }
    if budget.charge(2).is_err() {
        out.undecided.push(starved(f, a, b, mm));
        return Ok(());
    }
    report(f, &pair, pair.search(&(a.whole(), b.whole()), budget), out);
    Ok(())
}

fn starved(f: Face<'_>, a: &Bound<'_>, b: &Bound<'_>, allowed: Length) -> Undecided {
    Undecided::LoopsCross {
        face: f.id(),
        a: a.id,
        b: b.id,
        near: a.curve.point(a.lo),
        allowed,
        why: Why::Exhausted,
    }
}

/// The parameter ranges of the two edges one crossing was told over.
type Over = [(f64, f64); 2];

/// The crossings of a pair, and where and why it is undecided.
type Told = (Vec<(Point3, Bracket)>, Option<(Point3, Why)>);

fn report(f: Face<'_>, pair: &Pair<'_, '_>, told: Told, out: &mut Found) {
    let (found, open) = told;
    let (face, a, b) = (f.id(), pair.a.id, pair.b.id);
    let allowed = Length::from_mm(pair.allowed);
    out.list.extend(
        found
            .into_iter()
            .map(|(witness, depth)| Finding::LoopsCross {
                face,
                a,
                b,
                witness,
                depth,
                allowed,
            }),
    );
    if let Some((near, why)) = open {
        out.undecided.push(Undecided::LoopsCross {
            face,
            a,
            b,
            near,
            allowed,
            why,
        });
    }
}

/// A NURBS edge against itself: cut until each piece moves one way along an axis (and so
/// does not cross itself), each cut's two sides searched as two edges that share the cut.
fn own(
    body: &Brep,
    f: Face<'_>,
    e: &Bound<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let allowed = 2.0 * e.reach;
    let mm = Length::from_mm(allowed);
    let [v0, v1] = e.ends;
    let wide = body
        .vertex(v0)
        .map_or(0.0, |v| reach(v.accuracy(), body.resolution()));
    let mut all: Told = (Vec::new(), None);
    let mut stack = vec![e.whole()];
    while let Some(p) = stack.pop() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        if clear(p.d.x) || clear(p.d.y) || clear(p.d.z) || side(&p.p) <= allowed {
            continue;
        }
        if budget.charge(2).is_err() || p.cuts >= CUTS {
            all.1 = all
                .1
                .or_else(|| Some((e.curve.point(p.lo), Why::Exhausted)));
            break;
        }
        let [mut l, mut r] = e.halves(&p);
        stack.extend([r, l]);
        // The two sides as two edges with the cut a vertex of both, and the whole of a
        // closed edge its own vertex.
        let closed = v0 == v1 && p.cuts == 0;
        (l.ends, r.ends) = ([true; 2], [true; 2]);
        let part = |q: &Piece| Bound {
            lo: q.lo,
            hi: q.hi,
            bx: q.p,
            ..e.clone()
        };
        let (a, b) = (part(&l), part(&r));
        let pair = Pair {
            surface: f.surface(),
            a: &a,
            b: &b,
            joint: [[false, closed], [true, false]],
            allowed,
            same: e.reach,
            end: if closed {
                2.0 * wide + allowed
            } else {
                allowed
            },
        };
        let (found, open) = pair.search(&(l, r), budget);
        all.0.extend(found);
        all.1 = all.1.or(open);
    }
    let (found, open) = all;
    out.list.extend(
        found
            .into_iter()
            .map(|(witness, depth)| Finding::LoopsCross {
                face: f.id(),
                a: e.id,
                b: e.id,
                witness,
                depth,
                allowed: mm,
            }),
    );
    out.undecided
        .extend(open.map(|(near, why)| Undecided::LoopsCross {
            face: f.id(),
            a: e.id,
            b: e.id,
            near,
            allowed: mm,
            why,
        }));
    Ok(())
}

#[cfg(test)]
mod tests;
