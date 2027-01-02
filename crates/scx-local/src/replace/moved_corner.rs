// Written for solidcorex. Apache-2.0.
//! Where a move takes a corner (row `PF10145`): the place its new crossing is looked for from.
//!
//! Three faces moved along their normals keep a corner between them, and the corner runs along
//! a path as they go. Their new surfaces may cross at other places too: the flat end of a
//! thread's groove cuts the flank once a turn. The crossing nearest the *old* corner is then the
//! wrong one as soon as the move carries the corner past half way to the next turn (from a wall of
//! about 0.43 at pitch 1), and each such corner still lies on all its faces.
//!
//! **The path.** With `f_i(x)` the signed gap of `x` from face `i`'s new surface along that
//! surface's normal `n_i`, and `d_i` the face's move along it, the corner after the part `s` of
//! the move is where `f_i(x) = (s - 1) d_i`. It is followed from the old corner, `f_i = -d_i`, to
//! the new surfaces, `f_i = 0`, step by step. Only the new surfaces are read, so a face that must
//! run on past its end to the corner is read where it does.
//!
//! **Each step is proved** ([`proved`]). A crossing can lie on all three surfaces and be another
//! branch's, and the readings at both ends of a step may show no bend between them, so nothing
//! read at places tells the branch. With `x` the last place and `r` a room about it:
//!
//! 1. *One foot* ([`Side::kept`]). A foot `u` of `y` solves `H(u, y) = (y - S) . (S_u, S_v) = 0`.
//!    With `M` near the inverse of `-H_u` at `x`, `u + M H(u, y)` takes a box about the foot of
//!    `x` into itself and brings its points nearer each other, for every `y` within `r`: read from
//!    the surface's jet enclosed over the whole box, over which its first partials do not step.
//!    So each such `y` has one foot in the box, which moves with it without a jump, and there the
//!    gap's slope is the normal at that foot.
//! 2. *One corner.* With `c_i` near the columns of the inverse of the normals `n_i` at `x` and
//!    `t_i` how far normal `i` turns over its box, `y - sum c_i (f_i(y) - target_i)` brings points
//!    of the ball nearer each other by `q = |I - sum c_i n_i^T| + sum |c_i| t_i`, and takes the
//!    ball into itself where `|sum c_i (target_i - f_i(x))| + q r < r`. So for each part of the
//!    move between the step's ends the ball holds one corner of these feet, and the path runs
//!    through them without leaving it.
//! 3. *The same one.* The next place is solved for in `f64`, which proves nothing. The ball about
//!    it holds its corner within a radius that is read too, and the step holds only where that
//!    smaller ball lies in the ball before, and its feet in the boxes before: there each ball has
//!    one corner, so it is the path's. The last place has a ball of its own.
//!
//! Every box is rounded outward, and every sum and residual above is an interval's.
//!
//! **Joints** ([`Mend`]). A thread's flank is a net of arcs, and a net run on past its end continues
//! its end piece. In exact numbers their first partials pass each such knot without a step, but the
//! stored points and weights are rounded, so they step by some `1e-16` of their size, and `H` with
//! them. No contraction holds across that, however small the step. So the path is read on another
//! surface, whose first partials do not step at all: past each such knot `k`, away from the foot the
//! path starts at, it is the stored one less `j(v) (u - k)`, `j` the step along the knot's line. Its
//! points and partials are the stored surface's within bounds on that change ([`Side::jet_over`]).
//! The path is proved for this surface, whose corner at the end is within `|c|` times the change of
//! the stored surfaces' own. What is allowed is a change of that size ([`MENDED`]), whatever made the
//! step: that it is small does not say that the joint was meant smooth. A knot that takes more is a
//! crease: the surface is read no farther than there.
//!
//! A step that is not proved is halved; past [`LEAST`] of the move or [`MOST`] steps tried,
//! nothing is told. A box that meets more than [`PIECES`] pieces of a net counts as not proved, and
//! each box is paid for by the pieces it meets before it is read.
//!
//! **What it decides.** Nothing but which of the crossings found is the corner, and only against the
//! one nearest the old corner: where that one is the nearest to the place the moves point to as
//! well, taking the faces as flat, no path is read. A crossing is within the tolerance of its three
//! surfaces, so within `sqrt(3) |c| tol` of the corner they share, `|c|` the inverse's Frobenius norm. The crossings that near the place are kept, where
//! every other is farther by that much again; else, and wherever the path is not read (a face
//! whose move the caller does not give, normals with a triple product under [`SQUARE`], a step not
//! proved, a surface that ends first), the old corner decides as it does without it.
//!
//! **On a seam** (row `PF9743`). Where an edge crosses the seam of a face, two faces meet and the
//! seam is the third: it goes out along its face's normal, so it stays in the plane of that normal
//! and its own direction, a side that does not move. For a bore, whose seam is a straight ruling,
//! that plane holds the whole seam before and after. The seam is left where it lies. On a general
//! net the plane is the seam's at the old corner alone: the moved seam may leave it, and may meet it
//! again elsewhere, so the place it gives proves nothing of the seam. It still only chooses among
//! the crossings found, as above, each of which lies on its surfaces: with none as near the place,
//! the old corner decides.
//!
//! The pin takes the crossing nearest the old corner (`trim_extended_edge_ends`), and has this
//! rule for the corners of a rounded thread alone (`thread_land_end_on_original_turn`: "use this
//! end instead of a root on another turn").

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::patch::Jet;
use scx_surface::{Plane, Surface, SurfaceError};

use super::turned_arc::Flank;
use super::{SIDES, SQUARE, Work, absent};
use crate::error::LocalError;

/// The most steps of a path that are tried. A bend a tenth of the path long takes about 70.
const MOST: u32 = 256;
/// The least part of the move a step is halved to.
const LEAST: f64 = 1.0 / 1024.0;
/// How much wider than the foot's own way the box is that is to hold it.
const WIDE: f64 = 2.0;
/// The room about a place, in lengths of the step's own solve.
const ROOM: f64 = 1.25;
/// How much longer than a step that held the next one is tried.
const GROW: f64 = 1.25;
/// The most a surface is changed to take its joints' steps out, in tolerances.
const MENDED: f64 = 1.0e-3;
/// The most joints that are taken out each way from the foot: with [`MENDED`] shared evenly among
/// those of the four ways, a joint of rounded arcs stays some 30 times under its part.
const JOINTS: u8 = 32;
/// The most pieces of a net one box is read over: between two looks at the stop no more is done.
const PIECES: usize = 64;
/// The knots, and the rows of points across a joint, that are read between two looks at the stop.
const KNOTS: usize = 1024;
const ROWS: usize = 64;
/// The most solves that close a step, or find a foot. Each squares the last one's error.
const SOLVES: u32 = 12;

/// How the faces move, as the caller gives it, and the places read from it.
#[derive(Default)]
pub(crate) struct Moves {
    /// Each moved face's distance along its old surface's natural normal; a face not named
    /// here stays. Empty where the caller knows none: no place is read.
    pub(crate) along: BTreeMap<FaceId, f64>,
    places: BTreeMap<(VertexId, [FaceId; 3]), Option<Place>>,
    /// The surfaces read for a thread's flank, by where each is kept, with what they were read as
    /// ([`super::turned_arc`]).
    pub(super) flanks: BTreeMap<usize, (Surface, Option<Arc<Flank>>)>,
    /// The rails where a wall runs smoothly into a shell's flat opening ([`super::step`]).
    pub(super) slid: BTreeMap<EdgeId, super::step::RevArc>,
    /// The plane of each of a shell's openings, its normal out of the material, once read; `None`
    /// for one that is not flat.
    pub(super) flats: BTreeMap<FaceId, Option<(Point3, Vec3)>>,
    /// How many uses each wall has whose uses were looked through once.
    pub(super) looked: BTreeMap<FaceId, usize>,
    /// Where the moves point each corner, read once.
    pointed: BTreeMap<(VertexId, [FaceId; 3]), Option<Point3>>,
    /// The seams whose ends passed each other below a face a hole breaks out of
    /// ([`super::Work::seam_passes`]), written the other way round for the caller to cut the
    /// breakout; `None` where the caller cuts none, and such an edge is refused.
    pub(super) passed: Option<BTreeSet<EdgeId>>,
    /// Whether a body is offset inward whole, as for a shell's cavity
    /// ([`super::Offsetting::Body`] with `inset`): an edge whose ends pass each other may stay one,
    /// turned over ([`super::ear`]).
    pub(super) inset: bool,
}

impl Moves {
    /// The moves `along`, no place read yet.
    pub(crate) const fn new(along: BTreeMap<FaceId, f64>) -> Self {
        Self {
            along,
            flanks: BTreeMap::new(),
            slid: BTreeMap::new(),
            flats: BTreeMap::new(),
            looked: BTreeMap::new(),
            places: BTreeMap::new(),
            pointed: BTreeMap::new(),
            passed: None,
            inset: false,
        }
    }
}

/// Where three moved faces take their corner.
#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    pub(super) at: Point3,
    /// How far a crossing of the three may stand from it.
    pub(super) off: f64,
}

impl Place {
    /// Which of the crossings `far` from the place are the corner: those within reach of it, where
    /// every other is farther than the nearest by the reach again. `None` where that is not told.
    pub(super) fn tells(&self, far: &[f64]) -> Option<Vec<bool>> {
        let near = far.iter().copied().fold(f64::INFINITY, f64::min);
        let kept: Vec<bool> = far.iter().map(|&d| d <= self.off).collect();
        let clear = far
            .iter()
            .zip(&kept)
            .all(|(&d, &kept)| kept || d > near + self.off);
        (kept.contains(&true) && clear).then_some(kept)
    }
}

/// One face of the corner: its new surface, its move along that surface's normal and the foot
/// followed on it.
struct Side {
    surface: Surface,
    move_by: f64,
    uv: Point2,
    /// The net's own joints taken out, where it has any.
    mend: Mend,
}

/// A face at a place: the signed gap from its new surface and the normal there.
#[derive(Clone, Copy)]
struct Stand {
    gap: f64,
    normal: Vec3,
}

/// What is proved of a face's feet for all places in a ball.
struct Kept {
    /// Half the box of parameters that holds them.
    half: [f64; 2],
    /// Half the box that holds the foot of the ball's middle.
    rest: [f64; 2],
    /// The signed gap at that foot.
    gap: Ivl,
    /// The most the normal over the box is from the one at the place.
    turn: f64,
}

/// Why nothing is proved.
enum Cut {
    Unproved,
    /// The budget ran out or the stop is set.
    End(SurfaceError),
}

impl From<SurfaceError> for Cut {
    fn from(e: SurfaceError) -> Self {
        Self::End(e)
    }
}

/// Every number within `r` of 0.
fn within(r: f64) -> Ivl {
    Ivl::new(-r, r)
}

/// The most a vector enclosed in `v` is long.
fn most(v: Vec3<Ivl>) -> f64 {
    norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()])
}

fn exact(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

fn apart(a: Vec3, b: Vec3) -> Vec3<Ivl> {
    let [x, y, z] = [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| Ivl::difference(a, b));
    Vec3::new(x, y, z)
}

/// The rectangle `half` about `at`, rounded outward.
fn about(at: Point2, half: [f64; 2]) -> Option<Extent2d> {
    let [u, v] = [(at.x, half[0]), (at.y, half[1])].map(|(q, h)| Ivl::from(q) + within(h));
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// The change that takes the steps out of a net's joints (module docs).
#[derive(Default)]
struct Mend {
    /// The part of the net it is made on, no joint stepping inside it; `None` for a surface left as
    /// it is.
    on: Option<Extent2d>,
    /// The most the point and the partials change there: `S`, `S_u`, `S_v`, `S_uu`, `S_uv`, `S_vv`.
    change: [f64; 6],
}

/// An inner knot of a net as often repeated as the degree, or more: the knot, the ones before and
/// after it, and its own row of points.
struct Joint {
    at: f64,
    last: f64,
    next: f64,
    own: usize,
    /// It is repeated more often: the surface itself is cut there.
    cut: bool,
}

/// Sums over the joints of one direction, each times the most its step is along its line, with the
/// line's first and second derivative of it; then the same times the way on to the end of the part.
#[derive(Clone, Copy)]
struct Steps {
    count: Ivl,
    ways: Ivl,
    step: [Ivl; 3],
    grown: [Ivl; 3],
}

impl Mend {
    /// The change of `n` about the foot `from`, no point by more than `room`.
    ///
    /// Along one direction the steps are taken out one by one, each change linear past its knot and
    /// so without a step at the others. With joints in both, the second direction's are those of the
    /// surface already changed: what the first one's change adds to them is linear past each of its
    /// knots by the step of `j'`, so the two together step nowhere, and that part is bounded by twice
    /// `j'`.
    ///
    /// # Errors
    ///
    /// Where `budget` runs out or `stop` is set.
    fn of(
        n: &NurbsSurface<3>,
        from: Point2,
        room: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SurfaceError> {
        let zero = Ivl::from(0.0);
        let mut sums = [Steps {
            count: zero,
            ways: zero,
            step: [zero; 3],
            grown: [zero; 3],
        }; 2];
        let mut pay = |units| charge(units, budget, stop);
        let (along_u, rate_u) = joints_of(n, ParamAxis::U, &mut pay)?;
        let (along_v, rate_v) = joints_of(n, ParamAxis::V, &mut pay)?;
        if along_u.is_empty() && along_v.is_empty() {
            return Ok(Self::default());
        }
        let each = room / (4.0 * f64::from(JOINTS));
        let mut on = [[0.0; 2]; 2];
        let ways = [
            (ParamAxis::U, along_u, rate_v, from.x),
            (ParamAxis::V, along_v, rate_u, from.y),
        ];
        for ((axis, joints, rate, foot), (on, sum)) in
            ways.into_iter().zip(on.iter_mut().zip(&mut sums))
        {
            let (start, end) = n.knot_vector(axis).ends();
            let (left, right) = joints.split_at(joints.partition_point(|j| j.at < foot));
            let left: Vec<&Joint> = left.iter().rev().collect();
            let ways = [(left, start), (right.iter().collect(), end)];
            for (out, (joints, last)) in on.iter_mut().zip(ways) {
                // the part's end this way
                let mut to = joints.get(usize::from(JOINTS)).map_or(last, |j| j.at);
                let mut kept = Vec::new();
                for j in joints.iter().take(usize::from(JOINTS)) {
                    let steps = step_across(n, axis, j, rate, &mut pay)?;
                    let way = Ivl::from(Ivl::difference(to, j.at).mag());
                    match steps {
                        Some(s) if (s[0] * way).hi <= each => kept.push((j.at, s)),
                        _ => {
                            to = j.at;
                            break;
                        }
                    }
                }
                *out = to;
                for (at, steps) in kept {
                    let way = Ivl::from(Ivl::difference(to, at).mag());
                    sum.count = sum.count + Ivl::from(1.0);
                    sum.ways = sum.ways + way;
                    for ((step, grown), s) in sum.step.iter_mut().zip(&mut sum.grown).zip(steps) {
                        *step = *step + s;
                        *grown = *grown + s * way;
                    }
                }
            }
        }
        let [u, v] = sums;
        let two = Ivl::from(2.0);
        let change = [
            u.grown[0] + v.grown[0] + two * u.grown[1] * v.ways,
            u.step[0] + v.grown[1] + two * u.step[1] * v.ways,
            v.step[0] + u.grown[1] + two * u.grown[1] * v.count,
            v.grown[2],
            u.step[1] + v.step[1] + two * u.step[1] * v.count,
            u.grown[2],
        ]
        .map(|x| x.hi);
        let [[u0, u1], [v0, v1]] = on;
        // too large a change proves nothing
        let change = if change[0] <= room {
            change
        } else {
            [f64::INFINITY; 6]
        };
        Ok(Self {
            on: Extent2d::from_bounds(u0, v0, u1, v1),
            change,
        })
    }

    /// Whether the box `uv` lies in the part the change is made on.
    fn holds(&self, uv: Extent2d) -> bool {
        self.on.is_none_or(|on| {
            on.min().x <= uv.min().x
                && on.min().y <= uv.min().y
                && uv.max().x <= on.max().x
                && uv.max().y <= on.max().y
        })
    }

    /// The jet of the changed surface over a box it holds, `over` the stored one's.
    fn read(&self, over: &Jet) -> Jet {
        let [p, u, v, uu, uv, vv] = self.change.map(|r| {
            let r = within(r);
            Vec3::new(r, r, r)
        });
        Jet {
            p: over.p + p,
            su: over.su + u,
            sv: over.sv + v,
            suu: over.suu + uu,
            suv: over.suv + uv,
            svv: over.svv + vv,
        }
    }
}

/// The most `j`, the step of the partial along `axis` over the line of `joint`, and its first two
/// derivatives along the line are, `rate` the line's degree over its shortest span. `None` where a
/// row is missing or a weight is not positive.
///
/// With `A = w (S - m)` the homogeneous points from a place `m` of the line, `j = (dA - (S - m) dw)
/// / w`, `dA` and `dw` the steps of their partials: combinations of the differences of the rows
/// beside the line's own, by the line's functions. A common factor `l` of the own row, `dA = l A`
/// and `dw = l w`, falls out of `j` (the joint of two arcs) and is left out of both first. A
/// function whose points are within `r` has a derivative within `2 rate r`.
///
/// `A` is read from the points as they are stored, `w S`, less `w m` exactly, and the steps less the
/// factor are exact until they are enclosed: points divided by their weights are rounded, which can
/// hide the whole of a step.
///
/// # Errors
///
/// Those of `pay`, asked before each [`ROWS`] rows.
fn step_across(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    joint: &Joint,
    rate: f64,
    pay: &mut impl FnMut(usize) -> Result<(), SurfaceError>,
) -> Result<Option<[Ivl; 3]>, SurfaceError> {
    let across = match axis {
        ParamAxis::U => n.points().ncols(),
        ParamAxis::V => n.points().nrows(),
    };
    let rows = if joint.cut {
        None
    } else {
        Rows::beside(n, axis, joint)
    };
    let Some(rows) = rows else {
        return Ok(None);
    };
    let mut most = Largest::default();
    for k in 0..across {
        if k % ROWS == 0 {
            pay(3 * ROWS.min(across - k))?;
        }
        if rows.read(k).map(|row| most.take(&row)).is_none() {
            return Ok(None);
        }
    }
    Ok(most.steps(rate, n.weights().is_some()))
}

/// The three rows of points beside a joint, its own the middle one.
struct Rows<'n> {
    n: &'n NurbsSurface<3>,
    axis: ParamAxis,
    own: usize,
    /// The spans before and after the joint.
    spans: [Expansion; 2],
    /// The degree over the product of the two: what the steps read here are to be multiplied by.
    by: Ivl,
    /// A point near the line.
    middle: [f64; 3],
    /// The own row's common factor in the steps; any number will do, the same all along the line.
    factor: Expansion,
}

/// What is read of the rows at one place across the joint.
struct Row {
    /// The homogeneous points' and the weights' steps, less the common factor.
    steps: (Vec3<Ivl>, Ivl),
    /// The own row's homogeneous point from the middle, and its weight.
    own: (Vec3<Ivl>, Ivl),
}

impl<'n> Rows<'n> {
    fn beside(n: &'n NurbsSurface<3>, axis: ParamAxis, joint: &Joint) -> Option<Self> {
        let degree = Ivl::from(f64::from(u32::try_from(n.degree(axis)).ok()?));
        let spans = [
            Expansion::difference(joint.at, joint.last),
            Expansion::difference(joint.next, joint.at),
        ];
        let [before, after] = &spans;
        let mut rows = Self {
            n,
            axis,
            own: joint.own,
            by: degree / (before.enclosure() * after.enclosure()),
            spans,
            middle: [0.0; 3],
            factor: Expansion::default(),
        };
        let (i, k) = rows.at(joint.own, 0);
        rows.middle = *n.points().get(i, k)?;
        if n.weights().is_some() {
            let w =
                [joint.own.checked_sub(1)?, joint.own, joint.own + 1].map(|r| rows.weight(r, 0));
            let [a, b, c] = w;
            let own = b.clone()?;
            rows.factor = Expansion::of(rows.step(&a?, &b?, &c?).quotient(&own));
        }
        Some(rows)
    }

    /// The indices of the point `k` across in the row `row` along.
    const fn at(&self, row: usize, k: usize) -> (usize, usize) {
        match self.axis {
            ParamAxis::U => (row, k),
            ParamAxis::V => (k, row),
        }
    }

    fn weight(&self, row: usize, k: usize) -> Option<Expansion> {
        let (i, k) = self.at(row, k);
        Some(Expansion::of(self.n.weights()?.get(i, k).copied()?))
    }

    /// The step at the joint of the function with the coefficients `a`, `b`, `c` in the three rows.
    fn step(&self, a: &Expansion, b: &Expansion, c: &Expansion) -> Expansion {
        let [before, after] = &self.spans;
        c.sub(b).mul(before).sub(&b.sub(a).mul(after))
    }

    fn read(&self, k: usize) -> Option<Row> {
        let rows = [self.own.checked_sub(1)?, self.own, self.own + 1];
        let Some(weighted) = self.n.weighted_points() else {
            // the middle and the factor fall out where there are no weights
            let point = |row: usize| {
                let (i, k) = self.at(row, k);
                self.n.points().get(i, k).copied()
            };
            let [a, b, c] = rows.map(point);
            let (a, b, c) = (a?, b?, c?);
            let one = |i: fn(&[f64; 3]) -> f64| {
                let [a, b, c] = [&a, &b, &c].map(|p| Expansion::of(i(p)));
                self.step(&a, &b, &c).enclosure()
            };
            let step = Vec3::new(one(|p| p[0]), one(|p| p[1]), one(|p| p[2]));
            return Some(Row {
                steps: (step * self.by, Ivl::from(0.0)),
                own: (
                    apart(Vec3::from(b), Vec3::from(self.middle)),
                    Ivl::from(1.0),
                ),
            });
        };
        let [u, v, w] = rows.map(|row| self.weight(row, k));
        let weights = [u?, v?, w?];
        let stored = |row: usize| {
            let (i, k) = self.at(row, k);
            weighted.get(i, k).copied()
        };
        let [a, b, c] = rows.map(stored);
        let points = [a?, b?, c?];
        // a step less the common factor, and the own row's value
        let part = |[a, b, c]: [Expansion; 3]| {
            let step = self.step(&a, &b, &c).sub(&b.mul(&self.factor));
            (step.enclosure() * self.by, b.enclosure())
        };
        let one = |i: fn(&[f64; 3]) -> f64| {
            let m = Expansion::of(i(&self.middle));
            let [a, b, c] = &points;
            let [u, v, w] = &weights;
            part([(a, u), (b, v), (c, w)].map(|(p, w)| Expansion::of(i(p)).sub(&w.mul(&m))))
        };
        let [(dx, x), (dy, y), (dz, z)] = [one(|p| p[0]), one(|p| p[1]), one(|p| p[2])];
        let (dw, w) = part(weights);
        Some(Row {
            steps: (Vec3::new(dx, dy, dz), dw),
            own: (Vec3::new(x, y, z), w),
        })
    }
}

/// The largest of what is read across a joint.
#[derive(Default)]
struct Largest {
    points: f64,
    weights: f64,
    reach: f64,
    weight: Option<Ivl>,
}

impl Largest {
    fn take(&mut self, row: &Row) {
        let ((d, dw), (q, w)) = (row.steps, row.own);
        self.points = self.points.max(most(d));
        self.weights = self.weights.max(dw.mag());
        self.reach = self.reach.max(most(q));
        self.weight = Some(self.weight.map_or(w, |was| was.hull(w)));
    }

    /// The step and its derivatives along the line ([`step_across`]).
    fn steps(&self, rate: f64, rational: bool) -> Option<[Ivl; 3]> {
        let weight = self.weight?;
        if !(weight.is_positive() && self.points.is_finite() && self.weights.is_finite()) {
            return None;
        }
        let two = Ivl::from(2.0);
        let (k, least) = (two * Ivl::from(rate), Ivl::from(weight.lo));
        // the weights' derivatives, and those of `s = S - m`: `s w = A`
        let (w1, w2) = if rational {
            (k * Ivl::from(weight.hi), k * k * Ivl::from(weight.hi))
        } else {
            (Ivl::from(0.0), Ivl::from(0.0))
        };
        let a = Ivl::from(self.reach);
        let s = a / least;
        let s1 = (k * a + s * w1) / least;
        let s2 = (k * k * a + two * s1 * w1 + s * w2) / least;
        let (r, d) = (Ivl::from(self.points), Ivl::from(self.weights));
        let j = (r + s * d) / least;
        let j1 = (k * r + s1 * d + s * k * d + j * w1) / least;
        let j2 = (k * k * r + s2 * d + two * s1 * k * d + s * k * k * d + two * j1 * w1 + j * w2)
            / least;
        let j = [j, j1, j2].map(|x| Ivl::from(x.hi));
        j.iter().all(|x| x.is_finite()).then_some(j)
    }
}

/// Work of `units`, and whether to stop.
fn charge(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), SurfaceError> {
    if stop.is_set() {
        return Err(SurfaceError::Stopped);
    }
    budget.charge(units as u64).map_err(SurfaceError::Exhausted)
}

/// The inner knots of `n` along `axis` that are as often repeated as the degree, in order, and the
/// degree over the shortest span. None of a closed net: its lines are met again past its period.
///
/// # Errors
///
/// Those of `pay`, asked for each knot before it is read, [`KNOTS`] at a time.
fn joints_of(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    pay: &mut impl FnMut(usize) -> Result<(), SurfaceError>,
) -> Result<(Vec<Joint>, f64), SurfaceError> {
    let mut found = Vec::new();
    let (knots, degree) = (n.knots(axis), n.degree(axis));
    let (_, end) = n.knot_vector(axis).ends();
    let mut shortest = f64::INFINITY;
    let (mut own, mut paid) = (degree, 0);
    // the scan looks one row of points past the last knot paid for
    let mut reach = |to: usize| {
        while paid < to.min(knots.len()) {
            let part = KNOTS.min(knots.len() - paid);
            pay(part)?;
            paid += part;
        }
        Ok::<_, SurfaceError>(())
    };
    while let (Some(&from), Some(&at)) = (knots.get(own), knots.get(own + 1)) {
        if from >= end {
            break;
        }
        reach(own + degree + 2)?;
        let times = knots.iter().skip(own + 1).take_while(|&&k| k == at).count();
        shortest = shortest.min(Ivl::difference(at, from).lo);
        if at < end
            && times >= degree
            && let Some(&next) = knots.get(own + 1 + times)
        {
            found.push(Joint {
                at,
                last: from,
                next,
                own,
                cut: times > degree,
            });
        }
        own += times;
    }
    reach(knots.len())?;
    if n.period(axis).is_some() {
        found.clear();
    }
    let p = Ivl::from(f64::from(u32::try_from(degree).unwrap_or(u32::MAX)));
    Ok((found, (p / Ivl::from(shortest)).hi))
}

/// Whether `n` is known to have no crease along `axis` over `over`, read on another copy of a
/// period than its own: no full knot in the ranges of its own knots it is read at, their ends
/// among them. Written on that copy, a line may fall on an end of `over` by its rounding.
fn smooth_at_home(n: &NurbsSurface<3>, axis: ParamAxis, over: Extent1d) -> bool {
    if n.read_in_place(axis, over.min(), over.max()) {
        return true;
    }
    let knots = n.knots(axis);
    let own = n.parts_read(axis, Ivl::new(over.min(), over.max()));
    own.is_some_and(|parts| {
        parts.into_iter().all(|t| {
            let mut from = knots.partition_point(|&k| k < t.lo);
            while let Some(&at) = knots.get(from).filter(|&&k| k <= t.hi) {
                let next = knots.partition_point(|&k| k <= at);
                if next - from >= n.degree(axis) {
                    return false;
                }
                from = next;
            }
            true
        })
    })
}

impl Side {
    /// The side of a face on `surface`, a net changed by no more than `room` at its joints.
    ///
    /// # Errors
    ///
    /// Where `budget` runs out or `stop` is set, reading the net.
    fn new(
        surface: Surface,
        (move_by, uv): (f64, Point2),
        room: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SurfaceError> {
        // a surface that is its net exactly is read as that net, joints and all
        let surface = match &surface {
            Surface::Procedural(p) => match p.exact_shared_net() {
                Some(net) => Surface::Nurbs(net.clone()),
                None => surface,
            },
            _ => surface,
        };
        let mend = match &surface {
            Surface::Nurbs(n) => Mend::of(n, uv, room, budget, stop)?,
            _ => Mend::default(),
        };
        Ok(Self {
            surface,
            move_by,
            uv,
            mend,
        })
    }

    /// The jet over the box `uv` of the surface the path is read on (module docs, joints), paid for
    /// by the control points of the pieces of a net it meets.
    ///
    /// # Errors
    ///
    /// [`Cut::Unproved`] where it is not enclosed, past the part of a net its joints are taken out
    /// of, and over more than [`PIECES`] pieces: a shorter step has a smaller box.
    fn jet_over(&self, uv: Extent2d, budget: &mut Budget, stop: &Stop) -> Result<Jet, Cut> {
        if !self.mend.holds(uv) {
            return Err(Cut::Unproved);
        }
        let s = &self.surface;
        // counted on the knots the box is read at, as the enclosure cuts it
        let met = s.jet_parts(uv, PIECES).ok_or(Cut::Unproved)?;
        let each = match s {
            Surface::Nurbs(n) => (n.degree(ParamAxis::U) + 1) * (n.degree(ParamAxis::V) + 1),
            _ => 1,
        };
        charge(met * each, budget, stop)?;
        let over = match s {
            Surface::Procedural(p) => s.swept_jet_over(uv).or_else(|| p.defining_jet_over(uv)),
            _ => s.jet_over(uv),
        };
        Ok(self.mend.read(&over.ok_or(Cut::Unproved)?))
    }

    /// Whether the first partials are known to go over the box `uv` without a step: a crease, or a
    /// joint its parameters pass at another speed, makes the foot's equation jump. The end of an
    /// open range is no step: the end piece goes on past it.
    fn runs_smooth(&self, uv: Extent2d) -> bool {
        let domain = self.surface.domain();
        let axes = [
            (ParamAxis::U, domain.u, uv.x_interval()),
            (ParamAxis::V, domain.v, uv.y_interval()),
        ];
        let end = |range: ParamDomain, at: f64| matches!(range, ParamDomain::Bounded(e) if at <= e.min() || at >= e.max());
        match &self.surface {
            // the box lies in the part the joints are taken out of (`jet_over`)
            Surface::Nurbs(n) => axes.into_iter().all(|(axis, range, over)| {
                n.period(axis).is_none()
                    || n.knot_lines(axis, over.min(), over.max())
                        .is_some_and(|mut lines| {
                            lines.all(|k| k.times < n.degree(axis) || end(range, k.at))
                        })
                        && smooth_at_home(n, axis, over)
            }),
            Surface::Procedural(p) => {
                let steps = p.smoothness(uv).below(1);
                // no line is of the least order, which stands for lines that could not be told
                steps.inside(Ivl::whole(), Ivl::whole()) != Some(i32::MIN)
                    && axes.into_iter().all(|(axis, range, _)| {
                        let mut lines = steps.lines(axis).iter();
                        lines.all(|&(at, _)| end(range, at))
                    })
            }
            _ => true,
        }
    }

    /// The face at `x`, its foot found from the last one; `None` where the surface ends or
    /// folds before it.
    fn stand(&mut self, x: Point3, still: f64) -> Option<Stand> {
        let domain = self.surface.domain();
        for _ in 0..SOLVES {
            let j = self.surface.jet::<2>(self.uv, SIDES);
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            let to = x - j.get(0, 0)?.to_point();
            let (e, f, g) = (
                su.dot(su) - to.dot(j.get(2, 0)?),
                su.dot(sv) - to.dot(j.get(1, 1)?),
                sv.dot(sv) - to.dot(j.get(0, 2)?),
            );
            let (a, b) = (to.dot(su), to.dot(sv));
            let det = e * g - f * f;
            if !(e > 0.0 && det > 0.0) {
                return None;
            }
            let (du, dv) = ((a * g - b * f) / det, (b * e - a * f) / det);
            self.uv = Point2::new(self.uv.x + du, self.uv.y + dv);
            if !(domain.u.holds(self.uv.x) && domain.v.holds(self.uv.y)) {
                return None;
            }
            if (su * du + sv * dv).length() <= still {
                let normal = self.surface.normal(self.uv, SIDES)?.as_vec();
                let gap = (x - self.surface.point(self.uv)).dot(normal);
                return Some(Stand { gap, normal });
            }
        }
        None
    }

    /// That every place within `room` of `x`, whose foot is near `self.uv`, has one foot in a box
    /// about that one (module docs, 1), `normal` the normal there.
    ///
    /// # Errors
    ///
    /// [`Cut::Unproved`] where it is not proved.
    fn kept(
        &self,
        x: Point3,
        normal: Vec3,
        room: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Kept, Cut> {
        let j = self.surface.jet::<2>(self.uv, SIDES);
        let part = |u, v| j.get(u, v).ok_or(Cut::Unproved);
        let (su, sv) = (part(1, 0)?, part(0, 1)?);
        let to = x - part(0, 0)?.to_point();
        let (e, f, g) = (
            su.dot(su) - to.dot(part(2, 0)?),
            su.dot(sv) - to.dot(part(1, 1)?),
            sv.dot(sv) - to.dot(part(0, 2)?),
        );
        let det = e * g - f * f;
        if !(e > 0.0 && det > 0.0) {
            return Err(Cut::Unproved);
        }
        let rows = [[g / det, -f / det], [-f / det, e / det]];
        let place = exact(x.to_vec());
        // how far off zero the foot was left, and the foot's way over the ball
        let mut over = |half: [f64; 2]| {
            let uv = about(self.uv, half).ok_or(Cut::Unproved)?;
            Ok::<_, Cut>((uv, self.jet_over(uv, budget, stop)?))
        };
        let (_, there) = over([0.0; 2])?;
        let to = place - there.p;
        let ends = [to.dot(there.su), to.dot(there.sv)];
        let late = rows.map(|r| (ends[0].times_point(r[0]) + ends[1].times_point(r[1])).mag());
        let mut half = [0.0; 2];
        for ((h, r), late) in half.iter_mut().zip(rows).zip(late) {
            *h = WIDE * (late + (su * r[0] + sv * r[1]).length() * room);
        }
        let (uv, all) = over(half)?;
        if !self.runs_smooth(uv) {
            return Err(Cut::Unproved);
        }
        let r = within(room);
        let off = place + Vec3::new(r, r, r) - all.p;
        let (e, f, g) = (
            all.su.dot(all.su) - off.dot(all.suu),
            all.su.dot(all.sv) - off.dot(all.suv),
            all.sv.dot(all.sv) - off.dot(all.svv),
        );
        // the part of the box that already holds the middle's own foot
        let mut inner = 0.0_f64;
        for (((row, one), late), h) in rows
            .into_iter()
            .zip([[1.0, 0.0], [0.0, 1.0]])
            .zip(late)
            .zip(half)
        {
            let ([a, b], [one_u, one_v]) = (row.map(Ivl::from), one.map(Ivl::from));
            let along_u = Ivl::from((one_u - (a * e + b * f)).mag()) * Ivl::from(half[0]);
            let along_v = Ivl::from((one_v - (a * f + b * g)).mag()) * Ivl::from(half[1]);
            let along = along_u + along_v;
            let way = Ivl::from(most(all.su * a + all.sv * b)) * Ivl::from(room);
            // not `>=`: a NaN proves nothing
            let held = (Ivl::from(late) + way + along).hi < h;
            if !held {
                return Err(Cut::Unproved);
            }
            inner = inner.max((Ivl::from(late) / (Ivl::from(h) - along)).hi);
        }
        let rest = half.map(|h| (Ivl::from(inner) * Ivl::from(h)).hi);
        let (_, near) = over(rest)?;
        // the surface's own normal may be the partials' cross product turned round
        let side = if su.cross(sv).dot(normal) < 0.0 {
            -1.0
        } else {
            1.0
        };
        let up = near.su.cross(near.sv).unit().ok_or(Cut::Unproved)?;
        let turn = turned(
            all.su.cross(all.sv) * Ivl::from(side),
            su / su.length(),
            normal,
        );
        Ok(Kept {
            half,
            rest,
            gap: (place - near.p).dot(up).times_point(side),
            turn: turn.ok_or(Cut::Unproved)?,
        })
    }
}

/// The most the unit vectors along those in `n` are from `normal`, `across` a unit vector square to
/// it but for rounding; `None` where they are not all within a right angle of it.
///
/// With `A` the three axes, the frame nearest to them is within `|A^T A - I|` of them. In that
/// frame the tangent of an angle is no less than its chord.
fn turned(n: Vec3<Ivl>, across: Vec3, normal: Vec3) -> Option<f64> {
    let axes = [across, normal.cross(across), normal].map(exact);
    let [a, b, c] = axes;
    let one = Ivl::from(1.0);
    let long = axes.map(|x| (x.dot(x) - one).mag());
    // each of these twice in the matrix
    let square = [a.dot(b), b.dot(c), c.dot(a)].map(|x| (x * Ivl::from(1.5)).mag());
    let lean = norm3_upper([norm3_upper(long), norm3_upper(square), 0.0]);
    let slack = Ivl::from(lean) * Ivl::from(most(n));
    let aside = norm3_upper([n.dot(a).mag(), n.dot(b).mag(), 0.0]);
    let up = Ivl::from(n.dot(c).lo) - slack;
    (up.lo > 0.0).then(|| ((Ivl::from(aside) + slack) / Ivl::from(up.lo) + Ivl::from(lean)).hi)
}

/// The columns of the inverse of three normals; `None` where they are nearly dependent.
fn inverse([a, b, c]: [Vec3; 3]) -> Option<[Vec3; 3]> {
    let det = a.dot(b.cross(c));
    (det.abs() > SQUARE).then(|| [b.cross(c), c.cross(a), a.cross(b)].map(|x| x / det))
}

/// A place of the path: the corner, its three sides there, the inverse of their normals.
struct Step {
    at: Point3,
    stands: [Stand; 3],
    columns: [Vec3; 3],
}

impl Step {
    fn new(sides: &mut [Side; 3], at: Point3, still: f64) -> Option<Self> {
        let [a, b, c] = sides;
        let stands = [
            a.stand(at, still)?,
            b.stand(at, still)?,
            c.stand(at, still)?,
        ];
        Some(Self {
            at,
            stands,
            columns: inverse(stands.map(|s| s.normal))?,
        })
    }

    /// The solve from here toward the corner once the part `done` of the moves is.
    fn toward(&self, moves: [f64; 3], done: f64) -> Vec3 {
        let mut dx = Vec3::ZERO;
        for ((stand, column), by) in self.stands.iter().zip(self.columns).zip(moves) {
            dx += column * ((done - 1.0) * by - stand.gap);
        }
        dx
    }
}

/// What is proved about a place for a part of the move: the ball about it, and the feet's boxes.
struct Proved {
    at: Point3,
    room: f64,
    feet: [Point2; 3],
    kept: [Kept; 3],
    /// How far from the place the corner at the part's start is.
    near: f64,
}

/// The step of the path about `here`, from where the part `from` of the moves is done to the part
/// `to` (module docs, 1 and 2), its corner that of the ball `last` (3).
///
/// # Errors
///
/// [`Cut::Unproved`] where it is not proved.
fn proved(
    sides: &[Side; 3],
    here: &Step,
    (from, to): (f64, f64),
    tol: f64,
    last: Option<&Proved>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proved, Cut> {
    let [a, b, c] = sides;
    let (moves, feet) = ([a.move_by, b.move_by, c.move_by], [a.uv, b.uv, c.uv]);
    let far = (here.toward(moves, from).length()).max(here.toward(moves, to).length());
    let room = ROOM * far + tol;
    let [p, q, r] = here.stands.map(|s| s.normal);
    let kept = [
        a.kept(here.at, p, room, budget, stop)?,
        b.kept(here.at, q, room, budget, stop)?,
        c.kept(here.at, r, room, budget, stop)?,
    ];
    let columns = here.columns.map(exact);
    // the rows of `I - sum c_i n_i^T`
    let unit = [Vec3::X, Vec3::Y, Vec3::Z].map(exact);
    let mut lean = unit;
    for (column, normal) in columns.iter().zip([p, q, r]) {
        let n = exact(normal);
        for (row, by) in lean.iter_mut().zip([column.x, column.y, column.z]) {
            *row = *row - n * by;
        }
    }
    let mut pull = Ivl::from(norm3_upper(lean.map(most)));
    for (&column, k) in columns.iter().zip(&kept) {
        pull = pull + Ivl::from(most(column)) * Ivl::from(k.turn);
    }
    let off = |done: f64| {
        let left = Ivl::difference(done, 1.0);
        let o = Ivl::from(0.0);
        let mut dx = Vec3::new(o, o, o);
        for ((&column, k), by) in columns.iter().zip(&kept).zip(moves) {
            dx = dx + column * (left.times_point(by) - k.gap);
        }
        Ivl::from(most(dx))
    };
    let (start, end) = (off(from), off(to));
    let pulled = pull * Ivl::from(room);
    // not `>=`: a NaN proves nothing
    let held = (start + pulled).hi < room && (end + pulled).hi < room;
    if !held {
        return Err(Cut::Unproved);
    }
    let near = (start / (Ivl::from(1.0) - pull)).hi;
    if let Some(last) = last {
        let way = most(apart(here.at.to_vec(), last.at.to_vec()));
        let mut same = (Ivl::from(way) + Ivl::from(near)).hi < last.room;
        for (((k, was), foot), from) in kept.iter().zip(&last.kept).zip(feet).zip(last.feet) {
            let ways = [
                Ivl::difference(foot.x, from.x),
                Ivl::difference(foot.y, from.y),
            ];
            for ((d, rest), half) in ways.into_iter().zip(k.rest).zip(was.half) {
                same &= (Ivl::from(d.mag()) + Ivl::from(rest)).hi < half;
            }
        }
        if !same {
            return Err(Cut::Unproved);
        }
    }
    Ok(Proved {
        at: here.at,
        room,
        feet,
        kept,
        near,
    })
}

/// The place where the part `to` of the moves is done, solved for from `here`.
fn next(sides: &mut [Side; 3], here: &Step, to: f64, still: f64) -> Option<Step> {
    let [a, b, c] = &*sides;
    let moves = [a.move_by, b.move_by, c.move_by];
    let mut x = here.at + here.toward(moves, to);
    for _ in 0..SOLVES {
        let step = Step::new(sides, x, still)?;
        let dx = step.toward(moves, to);
        if dx.length() <= still {
            return Some(step);
        }
        x += dx;
    }
    None
}

/// The corner of `sides` followed from `old`, and how far from it a crossing within `tol` of the
/// three surfaces may be; `None` where a step of the path is not proved.
///
/// # Errors
///
/// Where `budget` runs out or `stop` is set.
fn followed(
    sides: &mut [Side; 3],
    old: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Place>, SurfaceError> {
    let still = 1.0e-3 * tol;
    let knots = |s: &Side| match &s.surface {
        Surface::Nurbs(n) => n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len(),
        _ => 1,
    };
    let units: usize = sides.iter().map(knots).sum();
    let Some(mut here) = Step::new(sides, old, still) else {
        return Ok(None);
    };
    let reach = |here: &Step| {
        let norm = here.columns.iter().map(|c| c.dot(*c)).sum::<f64>().sqrt();
        3.0_f64.sqrt() * norm.max(1.0) * tol
    };
    let mut last: Option<Proved> = None;
    let (mut done, mut step) = (0.0_f64, 1.0_f64);
    for _ in 0..MOST {
        charge(units, budget, stop)?;
        let to = (done + step).min(1.0);
        let ball = match proved(sides, &here, (done, to), tol, last.as_ref(), budget, stop) {
            Ok(b) => Some(b),
            Err(Cut::Unproved) => None,
            Err(Cut::End(e)) => return Err(e),
        };
        // the path starts at the old corner, which is within the tolerance of its faces
        let ball = ball.filter(|b| last.is_some() || b.near <= 2.0 * reach(&here));
        if done >= 1.0 {
            // the last place's own ball: no shorter part is left to try
            return Ok(ball.map(|b| Place {
                at: here.at,
                off: reach(&here) * (1.0 + MENDED) + b.near,
            }));
        }
        let feet = [sides[0].uv, sides[1].uv, sides[2].uv];
        if let Some(ball) = ball {
            if let Some(there) = next(sides, &here, to, still) {
                (here, done, last) = (there, to, Some(ball));
                step *= GROW;
                continue;
            }
            for (side, was) in sides.iter_mut().zip(feet) {
                side.uv = was;
            }
        }
        step *= 0.5;
        if step < LEAST {
            break;
        }
    }
    Ok(None)
}

impl Work<'_, '_> {
    /// Where the moves of `faces` point their corner `v`, at `old`: where it would go if the faces
    /// were flat. A face named twice stands for itself and its seam at `v`. It decides nothing: where
    /// the crossing chosen without the path is the nearest to it too, the path is not asked for.
    ///
    /// # Errors
    ///
    /// Those of the feet of the old corner.
    pub(super) fn pointed_corner(
        &mut self,
        v: VertexId,
        old: Point3,
        mut faces: [FaceId; 3],
    ) -> Result<Option<Point3>, LocalError> {
        faces.sort_unstable();
        if !faces.iter().any(|f| self.moves.along.contains_key(f)) {
            return Ok(None);
        }
        if let Some(&known) = self.moves.pointed.get(&(v, faces)) {
            return Ok(known);
        }
        let body = self.body;
        let (mut normals, mut moves) = (Vec::with_capacity(3), Vec::with_capacity(3));
        let mut last = None;
        for f in faces {
            if last.replace(f) == Some(f) {
                normals.extend(self.seam_plane(v, f, old)?.map(|p| p.frame().z().as_vec()));
                moves.push(0.0);
                continue;
            }
            let s = body.face(f).ok_or_else(|| absent(f.into()))?.surface();
            let (uv, _) = self.foot(s, old)?;
            normals.extend(s.normal(uv, SIDES).map(UnitVec3::as_vec));
            moves.push(self.moves.along.get(&f).copied().unwrap_or(0.0));
        }
        let columns = <[Vec3; 3]>::try_from(normals).ok().and_then(inverse);
        let at = columns.map(|c| {
            let by = c.into_iter().zip(moves).map(|(c, by)| c * by);
            by.fold(old, |x, d| x + d)
        });
        self.moves.pointed.insert((v, faces), at);
        Ok(at)
    }

    /// Where the moves of `faces` take their corner `v`, at `old` (module docs); read once. A face
    /// named twice stands for itself and its seam at `v`.
    ///
    /// # Errors
    ///
    /// Those of the feet of the old corner and of its images on the new surfaces.
    pub(super) fn moved_corner(
        &mut self,
        v: VertexId,
        old: Point3,
        mut faces: [FaceId; 3],
    ) -> Result<Option<Place>, LocalError> {
        faces.sort_unstable();
        if !faces.iter().any(|f| self.moves.along.contains_key(f)) {
            return Ok(None);
        }
        if let Some(&known) = self.moves.places.get(&(v, faces)) {
            return Ok(known);
        }
        let place = self.read_corner(v, old, faces)?;
        self.moves.places.insert((v, faces), place);
        Ok(place)
    }

    fn read_corner(
        &mut self,
        v: VertexId,
        old: Point3,
        [a, b, c]: [FaceId; 3],
    ) -> Result<Option<Place>, LocalError> {
        // sorted, so a face named twice stands beside itself
        let second = if a == b || b == c {
            let plane = self.seam_plane(v, b, old)?;
            let foot = (0.0, Point2::new(0.0, 0.0));
            let side = plane.map(|p| {
                let room = MENDED * self.tol;
                Side::new(Surface::Plane(p), foot, room, self.budget, self.stop)
            });
            side.transpose()?
        } else {
            self.corner_side(b, old)?
        };
        let (Some(a), Some(b), Some(c)) =
            (self.corner_side(a, old)?, second, self.corner_side(c, old)?)
        else {
            return Ok(None);
        };
        Ok(followed(
            &mut [a, b, c],
            old,
            self.tol,
            self.budget,
            self.stop,
        )?)
    }

    /// The plane the seam of `f` at the vertex `v` moves in: through `old`, along the seam and the
    /// face's normal there. It holds a straight seam whole, any other to first order at `old` only
    /// (module docs, "On a seam"). `None` where `f` has no seam at `v`.
    fn seam_plane(
        &mut self,
        v: VertexId,
        f: FaceId,
        old: Point3,
    ) -> Result<Option<Plane>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut way = None;
        for e in vx.edges() {
            let seam = self.around(e.id())? == [f, f];
            if let (true, EdgeShape::Curve { curve, interval }) = (seam, e.shape()) {
                let (t, from) = if e.start().id() == v {
                    (interval.min(), Approach::Above)
                } else {
                    (interval.max(), Approach::Below)
                };
                way = Some(curve.jet::<1>(t, from).d[0]);
                break;
            }
        }
        let was = body.face(f).ok_or_else(|| absent(f.into()))?.surface();
        let (uv, _) = self.foot(was, old)?;
        let (Some(way), Some(n)) = (way, was.normal(uv, SIDES)) else {
            return Ok(None);
        };
        let n = n.as_vec();
        Ok(Frame::new(old, way.cross(n), n).map(Plane::new))
    }

    /// Face `f` at its old corner `old`: its new surface, with the foot there of the corner's own
    /// image. `None` where the new surface does not hold that image, so is not the old one moved
    /// by the distance given.
    fn corner_side(&mut self, f: FaceId, old: Point3) -> Result<Option<Side>, LocalError> {
        let by = self.moves.along.get(&f).copied().unwrap_or(0.0);
        let was = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let was = was.surface().clone();
        let (uv, _) = self.foot(&was, old)?;
        let Some(n) = was.normal(uv, SIDES) else {
            return Ok(None);
        };
        let surface = self.surface_of(f)?.clone();
        let (uv, d) = self.foot(&surface, old + n.as_vec() * by)?;
        let Some(m) = surface.normal(uv, SIDES).filter(|_| d <= self.tol) else {
            return Ok(None);
        };
        // The place must be the old corner's own sheet, where the surface comes near itself.
        if m.as_vec().cross(n.as_vec()).length() > SQUARE {
            return Ok(None);
        }
        let move_by = if m.as_vec().dot(n.as_vec()) < 0.0 {
            -by
        } else {
            by
        };
        let room = MENDED * self.tol;
        let side = Side::new(surface, (move_by, uv), room, self.budget, self.stop)?;
        Ok(Some(side))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Plane, Surface};

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_surface::SurfaceError;

    use super::{
        Cut, KNOTS, MENDED, Mend, PIECES, Place, ROWS, Side, about, followed, inverse, joints_of,
        step_across,
    };

    const TOL: f64 = 1.0e-5;

    /// What a reading asks before each part of it.
    type Pay<'p> = &'p mut dyn FnMut(usize) -> Result<(), SurfaceError>;

    fn two(to: i32) -> f64 {
        scx_num::fmath::powi(2.0, to)
    }

    fn clamped(degree: usize, inner: &[f64], [from, to]: [f64; 2]) -> KnotVector {
        let ends = [from, to].map(|k| vec![k; degree + 1]);
        KnotVector::new(degree, [&ends[0], inner, &ends[1]].concat()).unwrap()
    }

    fn side(surface: Surface, move_by: f64, foot: [f64; 2]) -> Side {
        let foot = (move_by, Point2::new(foot[0], foot[1]));
        Side::new(
            surface,
            foot,
            MENDED * TOL,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn flat(at: Point3, normal: Vec3, across: Vec3) -> Surface {
        Surface::Plane(Plane::new(Frame::new(at, normal, across).unwrap()))
    }

    fn follow(sides: &mut [Side; 3], old: Point3) -> Option<Place> {
        followed(sides, old, TOL, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The part of `n` about the foot `(u, v)` its joints are taken out of, along `u`, and the change.
    fn mended(n: &NurbsSurface<3>, u: f64, v: f64) -> ([f64; 2], f64) {
        let foot = Point2::new(u, v);
        let mend = Mend::of(
            n,
            foot,
            MENDED * TOL,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let on = mend.on.unwrap();
        ([on.min().x, on.max().x], mend.change[0])
    }

    /// The graph `z = x + 32 x^3 (1 - x)^3` over `x` from -0.125 to 1.125, `y` from -1 to 1, as one
    /// piece, with a plane `y = 0` that stays and a plane that goes up from `z = 0` to `top`. At
    /// `x` 0 and 1 the graph's slope is 1 and its curvature 0; it rises to 1.0430 at 0.589, falls,
    /// and rises again from 0.86.
    fn graph(top: f64) -> [Side; 3] {
        let heights = [
            -0.213_989_257_812_5,
            0.488_728_841_145_833_3,
            -1.203_572_591_145_833_3,
            4.108_520_507_812_5,
            -0.786_905_924_479_166_6,
            1.322_062_174_479_166_7,
            1.036_010_742_187_5,
        ];
        let points = heights.iter().zip(0_u8..).flat_map(|(&z, i)| {
            let x = -0.125 + 1.25 * f64::from(i) / 6.0;
            [[x, -1.0, z], [x, 1.0, z]]
        });
        let net = Net::new(7, 2, points.collect()).unwrap();
        let [u, v] = [6, 1].map(|n| clamped(n, &[], [0.0, 1.0]));
        let graph = NurbsSurface::new(u, v, net, None).unwrap();
        [
            side(Surface::Nurbs(Arc::new(graph)), 0.0, [0.1, 0.5]),
            side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
            side(
                flat(Point3::new(0.0, 0.0, top), Vec3::Z, Vec3::X),
                top,
                [0.0; 2],
            ),
        ]
    }

    /// The sheet `z = m max(x, 0)` of degree one over `x` and `y` from `-far` to `far`, moved by
    /// `deep` along its normal, with a plane `y = 0` that stays and a plane moved from `x = -0.25`
    /// to 0.25 (t2 1343B).
    fn bent(m: f64, far: f64, deep: f64) -> [Side; 3] {
        let rows = [(-far, 0.0), (0.0, 0.0), (far, m * far)];
        let points = rows.map(|(x, z)| [[x, -far, z], [x, far, z]]);
        let sheet = NurbsSurface::new(
            clamped(1, &[0.0], [-far, far]),
            clamped(1, &[], [-far, far]),
            Net::new(3, 2, points.concat()).unwrap(),
            None,
        );
        let wall = Point3::new(0.25, 0.0, 0.0);
        [
            side(Surface::Nurbs(Arc::new(sheet.unwrap())), deep, [-0.25, 0.0]),
            side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
            side(flat(wall, Vec3::X, Vec3::Y), 0.5, [0.0; 2]),
        ]
    }

    /// Where the sheet bends by 2^-31, half way along, a corner 2^18 off it has no foot on either
    /// piece: the two gaps' planes are 1.2e-4 apart there. The bend is more than is
    /// allowed, so nothing is told over it. The flat sheet with the same knots is followed.
    #[test]
    fn a_path_does_not_pass_a_crease_however_slight() {
        let deep = two(18);
        let old = Point3::new(-0.25, 0.0, -deep);
        assert!(follow(&mut bent(two(-31), two(20), deep), old).is_none());
        let place = follow(&mut bent(0.0, two(20), deep), old).unwrap();
        assert!(place.at.distance(Point3::new(0.25, 0.0, 0.0)) < 1.0e-8);
    }

    /// A bend of 2^-37 is 2.9e-11 at the end of a sheet 4 long, a change that is allowed, whether or
    /// not the joint was meant smooth: the path is that of the flat sheet that near, whose corner is
    /// the bent one's as near.
    #[test]
    fn a_bend_within_the_allowed_change_is_followed_on_the_mended_sheet() {
        let old = Point3::new(-0.25, 0.0, -1.0);
        let place = follow(&mut bent(two(-37), 4.0, 1.0), old).unwrap();
        assert!(place.at.distance(Point3::new(0.25, 0.0, 0.0)) < 1.0e-8);
    }

    /// A curved sheet `z = x^3 / 9`, run on from `x` 1 to 3 by the net's own extension, whose points
    /// are rounded: the corner passes the joint as a plane goes from 0.9 to 2.
    #[test]
    fn a_path_passes_the_joint_of_a_run() {
        // the cubic's blossoms over 0.1 to 1
        let (a, b) = (0.1_f64, 1.0_f64);
        let rows = [[a, a, a], [a, a, b], [a, b, b], [b, b, b]].map(|[p, q, r]| {
            let (x, z) = ((p + q + r) / 3.0, p * q * r / 9.0);
            [[x, -1.0, z], [x, 1.0, z]]
        });
        let sheet = NurbsSurface::<3>::new(
            clamped(3, &[], [a, b]),
            clamped(1, &[], [-1.0, 1.0]),
            Net::new(4, 2, rows.concat()).unwrap(),
            None,
        );
        let to = Extent2d::from_bounds(a, -1.0, 3.0, 1.0).unwrap();
        let long = sheet.unwrap().extended(to).unwrap();
        let (on, change) = mended(&long, 0.9, 0.0);
        assert!(on == [a, 3.0] && change < 1.0e-13, "{on:?} {change}");
        let mut sides = [
            side(Surface::Nurbs(Arc::new(long)), 0.0, [0.9, 0.0]),
            side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
            side(
                flat(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y),
                1.1,
                [0.0; 2],
            ),
        ];
        let place = follow(&mut sides, Point3::new(0.9, 0.0, 0.081)).unwrap();
        let want = Point3::new(2.0, 0.0, 8.0 / 9.0);
        assert!(place.at.distance(want) < 1.0e-7, "{:?}", place.at);
    }

    /// A width too small to change the place it is added to still widens the box.
    #[test]
    fn a_box_far_from_the_origin_holds_its_width() {
        let far = two(40);
        let b = about(Point2::new(far, -far), [1.0e-9; 2]).unwrap();
        assert!(b.min().x < far && b.max().x > far);
        assert!(b.min().y < -far && b.max().y > -far);
    }

    #[test]
    fn a_net_is_read_within_the_budget() {
        let (n, go, stop) = (bent(0.0, 4.0, 1.0), Stop::new(), Stop::new());
        let Surface::Nurbs(n) = &n[0].surface else {
            panic!("a net");
        };
        let foot = Point2::new(0.0, 0.0);
        let of = |limit, stop| Mend::of(n, foot, 1.0e-8, &mut Budget::new(limit), stop);
        // 5 and 4 knots, then three rows of two points
        assert!(of(15, &go).is_ok());
        for short in [8, 14] {
            assert!(matches!(of(short, &go), Err(SurfaceError::Exhausted(_))));
        }
        stop.set();
        assert!(matches!(of(15, &stop), Err(SurfaceError::Stopped)));
    }

    /// The sheet `bent` over `x` and `y` from -4 to 4 with the weight 1.5 everywhere, its stored
    /// numerators `b + q` in its first two rows of `x` and `last` in the third, `b = 1.875 m`;
    /// `turned` has `x` run along `v`. With the height all its points are read at.
    fn weighted(m: f64, q: f64, last: f64, turned: bool) -> (NurbsSurface<3>, f64) {
        let b = 1.875 * m;
        let rows = [(-4.0, b + q), (0.0, b + q), (4.0, b + last)];
        let mut points = Vec::new();
        for (x, h) in rows {
            points.extend([-4.0, 4.0].map(|y: f64| [1.5 * x, 1.5 * y, h]));
        }
        let (long, wide) = (
            clamped(1, &[0.0], [-4.0, 4.0]),
            clamped(1, &[], [-4.0, 4.0]),
        );
        let (u, v, rows, columns) = if turned {
            points = [0, 2, 4, 1, 3, 5].map(|i: usize| points[i]).to_vec();
            (wide, long, 2, 3)
        } else {
            (long, wide, 3, 2)
        };
        let sheet = NurbsSurface::from_homogeneous(
            u,
            v,
            Net::new(rows, columns, points).unwrap(),
            Net::new(rows, columns, vec![1.5; 6]).unwrap(),
        )
        .unwrap();
        let z = sheet.points().points()[0][2];
        assert!(sheet.points().points().iter().all(|p| p[2] == z), "{m}");
        (sheet, z)
    }

    /// The numerators of a rational sheet step at its joint where the points read from them, rounded,
    /// are all at one height (t2 1346J): the step is read from the numerators, and with it the joint
    /// takes more than its part of the change, either way along the net. Where the numerators are
    /// equal nothing steps, and the path passes.
    #[test]
    fn a_step_the_rounded_points_hide_is_a_crease() {
        for (m, q) in [(two(28), two(-24)), (two(20), two(-32))] {
            for turned in [false, true] {
                let foot = if turned { [0.0, -0.25] } else { [-0.25, 0.0] };
                let read = |last: f64| {
                    let (sheet, z) = weighted(m, q, last, turned);
                    let mend = Mend::of(
                        &sheet,
                        Point2::new(foot[0], foot[1]),
                        MENDED * TOL,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    let on = mend.on.unwrap();
                    let on = if turned {
                        on.y_interval()
                    } else {
                        on.x_interval()
                    };
                    // the sheet turned over runs the other way round
                    let deep = if turned { -1.0 } else { 1.0 };
                    let mut sides = [
                        side(Surface::Nurbs(Arc::new(sheet)), deep, foot),
                        side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [z, 0.0]),
                        side(
                            flat(Point3::new(0.25, 0.0, 0.0), Vec3::X, Vec3::Y),
                            0.5,
                            [0.0, z],
                        ),
                    ];
                    let place = follow(&mut sides, Point3::new(-0.25, 0.0, z - 1.0));
                    ([on.min(), on.max()], mend.change[0], place, z)
                };
                let (on, _, place, _) = read(2.0 * q);
                assert!(on == [-4.0, 0.0] && place.is_none(), "{m} {turned}: {on:?}");
                let (on, change, place, z) = read(q);
                assert!(
                    on == [-4.0, 4.0] && change < 1.0e-100,
                    "{m} {turned}: {change}"
                );
                let place = place.unwrap();
                assert!(place.at.distance(Point3::new(0.25, 0.0, z)) < 1.0e-6);
            }
        }
    }

    /// The flat sheet over -4 to 4 each way, of degree two with `n` equal spans each way.
    fn dense(n: usize) -> NurbsSurface<3> {
        let step = 8.0 / f64::from(u32::try_from(n).unwrap());
        let inner: Vec<f64> = (1..n).map(|i| i as f64 * step - 4.0).collect();
        let knots = clamped(2, &inner, [-4.0, 4.0]);
        let at: Vec<f64> = (0..n + 2)
            .map(|i| f64::midpoint(knots.knots()[i + 1], knots.knots()[i + 2]))
            .collect();
        let points = at
            .iter()
            .flat_map(|&x| at.iter().map(move |&y| [x, y, 0.0]));
        let net = Net::new(n + 2, n + 2, points.collect()).unwrap();
        NurbsSurface::new(knots.clone(), knots, net, None).unwrap()
    }

    /// On a net dense both ways a box is not read over more than its share of pieces, and is paid
    /// for before it is read: the path takes shorter steps to the same place.
    #[test]
    fn a_dense_net_is_read_a_few_pieces_at_a_time() {
        let sides = |n| {
            [
                side(Surface::Nurbs(Arc::new(dense(n))), 1.0, [-0.25, 0.0]),
                side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
                side(
                    flat(Point3::new(0.25, 0.0, 0.0), Vec3::X, Vec3::Y),
                    0.5,
                    [0.0; 2],
                ),
            ]
        };
        let old = Point3::new(-0.25, 0.0, -1.0);
        for n in [8, 64] {
            let mut budget = Budget::unlimited();
            let place = followed(&mut sides(n), old, TOL, &mut budget, &Stop::new());
            let place = place.unwrap().unwrap();
            assert!(place.at.distance(Point3::new(0.25, 0.0, 0.0)) < 1.0e-8);
            // a caller with one unit less runs out, and is told so
            let mut short = Budget::new(budget.used() - 1);
            let out = followed(&mut sides(n), old, TOL, &mut short, &Stop::new());
            assert!(matches!(out, Err(SurfaceError::Exhausted(_))), "{n}");
        }
        let [net, ..] = &sides(64);
        let foot = Point2::new(0.01, 0.01);
        // `half` a piece's width 0.125: 8 pieces each way, then 9
        let read = |half: f64, budget: &mut Budget, stop: &Stop| {
            net.jet_over(about(foot, [half; 2]).unwrap(), budget, stop)
        };
        let (go, stop) = (Stop::new(), Stop::new());
        let mut budget = Budget::unlimited();
        assert!(matches!(read(0.51, &mut budget, &go), Err(Cut::Unproved)));
        assert_eq!(budget.used(), 0);
        assert!(read(0.48, &mut budget, &go).is_ok());
        assert_eq!(budget.used(), 9 * PIECES as u64);
        let mut short = Budget::new(9 * PIECES as u64 - 1);
        let out = read(0.48, &mut short, &go);
        assert!(matches!(out, Err(Cut::End(SurfaceError::Exhausted(_)))));
        stop.set();
        let out = read(0.48, &mut budget, &stop);
        assert!(matches!(out, Err(Cut::End(SurfaceError::Stopped))));
    }

    /// The crowded net of degree two on 0 to 1 each way, with a period each way: `inner` its inner
    /// knots, its controls `[i mod n, j mod n, 0]` of `n + 1` each way.
    fn crowded(inner: &[f64]) -> Side {
        let knots = clamped(2, inner, [0.0, 1.0]);
        let n = inner.len() + 3;
        let points = (0..n * n).map(|i| [(i / n % (n - 1)) as f64, (i % n % (n - 1)) as f64, 0.0]);
        let net = Net::new(n, n, points.collect()).unwrap();
        let net = NurbsSurface::new(knots.clone(), knots, net, None).unwrap();
        let net = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .fold(net, |s, axis| s.with_period(axis).unwrap());
        side(Surface::Nurbs(Arc::new(net)), 0.0, [0.5; 2])
    }

    /// Knots that all fall on the end of a box as it lies on another copy, by the rounding of
    /// their places there, are counted and paid for as they are read (t2 1347Q): across the seam
    /// and on the next copy. A repeated one of them is a crease.
    #[test]
    fn knots_a_copy_rounds_together_are_counted_and_not_smooth() {
        let go = Stop::new();
        let read = |net: &Side, uv: Extent2d, parts: Option<usize>| {
            let Surface::Nurbs(n) = &net.surface else {
                panic!()
            };
            let lines = n.knot_lines(ParamAxis::U, uv.min().x, uv.max().x);
            let mut budget = Budget::unlimited();
            let out = net.jet_over(uv, &mut budget, &go);
            match parts {
                Some(parts) => {
                    assert!(out.is_ok());
                    let made = net.surface.jets_over(uv).unwrap().len();
                    assert_eq!((made, budget.used()), (parts, 9 * parts as u64));
                }
                None => assert!(matches!(out, Err(Cut::Unproved)) && budget.used() == 0),
            }
            lines.unwrap().count()
        };
        let foot = 1.0 - two(-26);
        let seam = about(Point2::new(foot, foot), [two(-25); 2]).unwrap();
        let end = seam.max().x - 1.0;
        for (n, parts) in [(3, Some(25)), (6, Some(64)), (7, None), (64, None)] {
            let inner: Vec<f64> = (1..=n)
                .rev()
                .map(|i| end - f64::from(i) * two(-61))
                .collect();
            // the seam's line alone
            assert_eq!(read(&crowded(&inner), seam, parts), 1, "{n}");
        }
        let a = two(-25);
        let far = 1.0 + a + two(-51);
        let copy = Extent2d::from_bounds(1.0 + a, 1.0 + a, far, far).unwrap();
        let close = |n: i32| -> Vec<f64> { (1..=n).map(|i| a + f64::from(i) * two(-61)).collect() };
        assert_eq!(read(&crowded(&close(7)), copy, Some(64)), 0);
        assert_eq!(read(&crowded(&close(8)), copy, None), 0);
        assert_eq!(read(&crowded(&close(128)), copy, None), 0);
        assert!(crowded(&close(7)).runs_smooth(copy));
        let twice = a + two(-61);
        let creased = crowded(&[twice, twice]);
        assert_eq!(read(&creased, copy, Some(4)), 0);
        assert!(!creased.runs_smooth(copy) && !creased.runs_smooth(seam));
    }

    /// A stop set while a long row, or a long line of knots, is read ends the reading there.
    #[test]
    fn a_stop_during_a_row_ends_it() {
        let wide = 20 * ROWS;
        let points = (0..3 * wide).map(|i| [(i / wide) as f64, (i % wide) as f64, 0.0]);
        let end = (wide - 1) as f64;
        let inner: Vec<f64> = (1..wide - 1).map(|k| k as f64).collect();
        let sheet = NurbsSurface::new(
            clamped(1, &[1.0], [0.0, 2.0]),
            clamped(1, &inner, [0.0, end]),
            Net::new(3, wide, points.collect()).unwrap(),
            None,
        )
        .unwrap();
        // what is asked for until the stop, set while the part after `parts` is read, is seen
        let asked = |parts: usize, read: &dyn Fn(Pay<'_>) -> bool| {
            let mut asks = Vec::new();
            let ended = read(&mut |units| {
                if asks.len() > parts {
                    return Err(SurfaceError::Stopped);
                }
                asks.push(units);
                Ok(())
            });
            (asks, ended)
        };
        let (joints, rate) = joints_of(&sheet, ParamAxis::U, &mut |_| Ok(())).unwrap();
        let row = |mut pay: Pay<'_>| {
            let out = step_across(&sheet, ParamAxis::U, &joints[0], rate, &mut pay);
            matches!(out, Err(SurfaceError::Stopped))
        };
        assert_eq!(asked(2, &row), (vec![3 * ROWS; 3], true));
        assert_eq!(asked(20, &row), (vec![3 * ROWS; 20], false));
        let line = |mut pay: Pay<'_>| {
            let out = joints_of(&sheet, ParamAxis::V, &mut pay);
            matches!(out, Err(SurfaceError::Stopped))
        };
        let knots = [KNOTS, wide + 2 - KNOTS];
        assert_eq!(asked(0, &line), (vec![KNOTS], true));
        assert_eq!(asked(2, &line), (knots.to_vec(), false));
    }

    /// A cubic sheet run on past its end has a full knot there and no step; with one row beyond it
    /// moved, the partial steps by three times the move over the run's length, and the end is a
    /// crease.
    #[test]
    fn a_run_past_an_end_does_not_step_and_a_crease_does() {
        let sheet = |lift: f64| {
            let rows = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0].map(|x: f64| {
                let z = if x == 4.0 { lift } else { 0.0 };
                [[x, 0.0, z], [x, 1.0, z]]
            });
            let knots = [vec![0.0; 4], vec![0.5; 3], vec![1.0; 4]].concat();
            NurbsSurface::<3>::new(
                KnotVector::new(3, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(7, 2, rows.concat()).unwrap(),
                None,
            )
            .unwrap()
        };
        let (on, change) = mended(&sheet(0.0), 0.4, 0.5);
        assert!(on == [0.0, 1.0] && change < 1.0e-13, "{on:?} {change}");
        assert_eq!(mended(&sheet(0.25), 0.4, 0.5).0, [0.0, 0.5]);
    }

    /// Two quarter arcs of one circle, swept straight: the weights' rate steps at their joint, the
    /// surface's does not. With the second arc run at half the first's speed it does.
    #[test]
    fn the_joint_of_two_arcs_does_not_step() {
        let c = 0.5_f64.sqrt();
        let half = |joint: f64| {
            let arc = [
                ([1.0, 0.0], 1.0),
                ([1.0, 1.0], c),
                ([0.0, 1.0], 1.0),
                ([-1.0, 1.0], c),
                ([-1.0, 0.0], 1.0),
            ];
            let rows = arc.map(|([x, y], _)| [[x, y, 0.0], [x, y, 1.0]]);
            let knots = [vec![0.0; 3], vec![joint; 2], vec![1.0; 3]].concat();
            NurbsSurface::<3>::new(
                KnotVector::new(2, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, rows.concat()).unwrap(),
                Some(Net::new(5, 2, arc.map(|(_, w)| [w, w]).concat()).unwrap()),
            )
            .unwrap()
        };
        let (on, change) = mended(&half(0.5), 0.6, 0.5);
        assert!(on == [0.0, 1.0] && change < 1.0e-13, "{on:?} {change}");
        assert_eq!(mended(&half(1.0 / 3.0), 0.6, 0.5).0, [1.0 / 3.0, 1.0]);
    }

    /// The plane at 1 cuts the graph at 0.5, 0.6947 and 1, all three on both surfaces. The path from
    /// 0 comes to the first; one straight step along the slope at 0 lands on the last.
    #[test]
    fn a_path_does_not_step_over_a_bend_to_another_crossing() {
        let place = follow(&mut graph(1.0), Point3::ORIGIN).unwrap();
        let want = Point3::new(0.5, 0.0, 1.0);
        assert!(place.at.distance(want) < 1.0e-7, "{:?}", place.at);
        let far = [0.5, 0.694_695_341_667_466_8, 1.0]
            .map(|x| Point3::new(x, 0.0, 1.0).distance(place.at));
        assert_eq!(place.tells(&far), Some(vec![true, false, false]));
    }

    /// The same graph with the rising plane stored from an origin 2^39 away, where its points in `f64`
    /// are 1e-4 apart: a place is read from enclosures, so it is the right one or none is told.
    #[test]
    fn a_plane_stored_from_far_away_tells_the_right_corner_or_none() {
        for far in [0.0, 1.0e3, two(39) + two(-13)] {
            for lean in [0.0, 3.0 / 128.0] {
                let mut sides = graph(1.0);
                // `z - lean x = 1 - lean / 2`, through the corner at 0.5
                let (across, up) = (Vec3::new(1.0, 0.0, lean), Vec3::new(-lean, 0.0, 1.0));
                let by = (1.0 - 0.5 * lean) / up.length();
                let foot = Point3::new(0.0, 0.0, 1.0 - 0.5 * lean);
                let at = foot + across * far;
                sides[2] = side(flat(at, up, across), by, [-far * across.length(), 0.0]);
                let place = follow(&mut sides, Point3::ORIGIN);
                let want = Point3::new(0.5, 0.0, 1.0);
                assert!(far > 1.0e4 || place.is_some(), "{far} {lean}");
                assert!(
                    place.is_none_or(|p| p.at.distance(want) <= p.off),
                    "{far} {lean}: {place:?}"
                );
            }
        }
    }

    /// A start a thousandth off the faces is not their old corner.
    #[test]
    fn a_path_starts_at_the_old_corner() {
        assert!(follow(&mut graph(1.0), Point3::new(0.0, 0.0, 1.0e-3)).is_none());
    }

    /// Past the graph's top at 1.0430 the path has ended: the crossings left, near 1.057 and 1.112,
    /// are not the corner's.
    #[test]
    fn a_path_that_ends_at_a_fold_tells_nothing() {
        assert!(follow(&mut graph(1.05), Point3::ORIGIN).is_none());
    }

    #[test]
    fn a_place_tells_only_where_the_other_crossings_stand_clear() {
        let place = Place {
            at: Point3::new(0.0, 0.0, 0.0),
            off: 0.1,
        };
        assert_eq!(place.tells(&[1.0, 0.05]), Some(vec![false, true]));
        // two at the place: both stay for the old corner to choose from
        assert_eq!(
            place.tells(&[0.05, 0.02, 1.0]),
            Some(vec![true, true, false])
        );
        // one beside it, not clear of the nearest
        assert_eq!(place.tells(&[0.05, 0.12]), None);
        // none of them is the corner
        assert_eq!(place.tells(&[0.5, 1.0]), None);
    }

    #[test]
    fn three_nearly_dependent_normals_have_no_inverse() {
        let lean = |t: f64| Vec3::new(1.0, t, 0.0);
        assert!(inverse([Vec3::X, lean(1.0e-4), Vec3::Z]).is_none());
        let [a, b, c] = inverse([Vec3::X, lean(1.0), Vec3::Z]).unwrap_or([Vec3::ZERO; 3]);
        // x = 2, x + y = 5, z = 7
        let x = a * 2.0 + b * 5.0 + c * 7.0;
        assert!((x - Vec3::new(2.0, 3.0, 7.0)).length() < 1.0e-15);
    }
}
