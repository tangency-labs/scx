// Written for solidcorex. Apache-2.0.
//! Whether a spline sheet thickened does not meet itself (research 88 rows `PF655`, `PF509`).
//!
//! The thickened solid of a sheet on one surface `S` is the image of the sheet's uv region
//! and its heights under `P(u, v, s) = S(u, v) + s N(u, v)`, `N` the unit normal. Where `P`
//! is one to one on a box that holds them, the two layers and every wall between them, the
//! boundary of that image, meet only in their shared edges: no pair of faces is left to ask,
//! nor a face against itself. The faces share whole edges, some at a small angle, which a
//! search for crossings of two surfaces has to follow from end to end.
//!
//! **The proof** is by cells of the uv box, each with every height, over every pair of cells
//! (a cell with itself too). A pair is done when
//!
//! - the images lie apart along the line of the cells' middles, or along its part square to
//!   the cells' normals; or
//! - `P`'s derivative over the box round both, interval by interval, is regular
//!   ([`scx_algo::krawczyk::contraction`] below 1, or [`dominant`]): the difference of two
//!   images is a matrix of that box times the difference of the two arguments.
//!
//! Otherwise both cells are halved. In a closed direction the box round both may also run
//! across the seam. The derivative is regular up to the least radius of curvature, so a sheet
//! is refused there and not at a fraction of it. A cell whose middle is past it, the
//! derivative's determinant of the other sign, ends the search. So does a second point proved
//! to have the image of one over the sheet's middle or a side's, asked first.
//!
//! **A meeting** ([`Sweep::hits`]) is two points of the swept material with one image. The
//! first is given; Newton's method only proposes the second. It is proved by Krawczyk's test
//! ([`scx_algo::krawczyk::krawczyk`]) against an enclosure of the first one's image: a box
//! that holds a point with that image, apart from the first (across a seam too), between the
//! heights. Both must lie inside a face the caller keeps: the box swept may run over holes
//! and past the faces' rims, where a crossing is no fault of the solid.
//!
//! **Three answers** ([`Sweeps`], row PF6570): one to one, met, or not decided. A search that
//! ends at its bounds ([`HALVINGS`], [`PAIRS`]) or at a cell it cannot read has found nothing
//! wrong with the sheet, so it is never read as a sheet that meets itself.
//!
//! **A cell's frame** (the tangents, normal and its turns that the derivative is built from)
//! is the box's own jet's, met with a model from its middle's jet, and met with the frame read
//! from the sheet in axes turned onto the middle's tangent and normal (`aligned`). Where a
//! fitted patch's knots bunch (a Forms box's corners) its partials change by a third across a
//! cell, and a hull in the sheet's own axes spreads that change over every component: the
//! normal's enclosure was a hundred times its spread and the pairs ran past their bound. In
//! the turned axes the normal is near the third axis, its enclosure near its spread (row
//! PF3141).
//!
//! The solid's own faces are within the resolution's approximation tolerance of that
//! boundary (`crate::spline_rim`), not on it.

use scx_algo::krawczyk::{contraction, inverse3, krawczyk};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::patch::Jet;

use crate::error::OffsetError;

mod affine;
mod aligned;

use affine::Lin;
use aligned::Aligned;

/// The most times a cell is halved, about a thousandth of a sheet each way, and the most
/// pairs asked: a parabolic trough thickened to 0.975 of its least radius takes 30 000, to
/// 0.75 of it 200.
const HALVINGS: u32 = 20;
const PAIRS: u32 = 1 << 15;

/// The search for a second point with the same image ([`Sweep::hits`]), in parts of the box:
/// the Newton step short enough to ask the proof, and how far inside a side the points over
/// the sides' middles are taken (a point on a face's rim is not inside it). Neither decides
/// anything: the proof does.
const SETTLED: f64 = 1e-6;
const INSIDE: f64 = 1e-6;
/// The most Newton steps to one second point, and the most steps and pairs one search for
/// them takes ([`Sweep::unproved`]), an eighth of the pairs the proof itself may ask.
const NEWTON: u32 = 8;
const SEEK: u32 = 1 << 12;

/// What [`one_to_one`] found of a sheet swept over its heights (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Sweeps {
    /// Proved one to one.
    OneToOne,
    /// It folds (its derivative turned inside out at a point), or two points of it inside the
    /// faces are proved to have one image.
    Meets,
    /// Neither: the search ran to its bounds, or a part of the sheet could not be read.
    Undecided,
}

/// What a proof is made of (module docs).
struct Sweep<'s> {
    surface: &'s Surface,
    domain: [Ivl; 2],
    closed: [bool; 2],
    /// The heights along the surface's natural normal.
    heights: Ivl,
    knots: [Vec<f64>; 2],
    cells: Vec<Cell>,
    /// Whether the whole of a uv box is proved inside one of the faces swept.
    kept: &'s dyn Fn(Extent2d) -> bool,
}

/// A part of the uv box.
struct Cell {
    uv: [Ivl; 2],
    halvings: u32,
    halves: Option<[usize; 2]>,
    /// The middle's point.
    at: Vec3<Ivl>,
    /// How much the derivatives change across the box in each parameter, relative.
    bends: [f64; 2],
    /// The middle's [`Frame::room`]; infinite where its normal is not known to be.
    room: f64,
    /// `None` where the normal is not known to be.
    over: Option<Frame>,
    /// The unit normal at the middle; `None` where it is not known to be.
    up: Option<Vec3<Ivl>>,
}

/// A point of the sheet: its uv, itself and its frame.
type Foot = ([f64; 2], Vec3<Ivl>, Frame);

/// The sheet's derivatives over a box: `S_u`, `S_v`, the unit normal and its derivatives.
#[derive(Clone, Copy)]
struct Frame {
    tangents: [Vec3<Ivl>; 2],
    normal: Vec3<Ivl>,
    turns: [Vec3<Ivl>; 2],
}

fn mid(v: Vec3<Ivl>) -> Vec3 {
    Vec3::new(v.x.mid(), v.y.mid(), v.z.mid())
}

fn mag(v: Vec3<Ivl>) -> f64 {
    v.x.mag().max(v.y.mag()).max(v.z.mag())
}

fn times(v: Vec3<Ivl>, s: Ivl) -> Vec3<Ivl> {
    v.map(|x| x * s)
}

fn along(d: Vec3, v: Vec3<Ivl>) -> Ivl {
    v.x.times_point(d.x) + v.y.times_point(d.y) + v.z.times_point(d.z)
}

fn half(x: Ivl) -> f64 {
    (x.hi - x.lo) / 2.0
}

fn meet3(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.narrowed(b.x), a.y.narrowed(b.y), a.z.narrowed(b.z))
}

fn hull3(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

fn apart(a: Ivl, b: Ivl) -> bool {
    a.hi < b.lo || b.hi < a.lo
}

/// Whether every matrix `I - C` of the box `c` is regular by weighed diagonal dominance: with
/// `m_i` the least of the `i`th diagonal entry and `r_ij` the greatest size of the others,
/// some weights `w > 0` have `m_i w_i > sum_j r_ij w_j` in every row (an H-matrix). The
/// contraction also holds each diagonal entry within 1 of its middle's, which near a sheet's
/// least radius a box may miss though its matrices only grow away from singular (row PF6570).
fn dominant(c: &[[Ivl; 3]; 3]) -> bool {
    let [[a, ab, ad], [ba, b, bd], [da, db, d]] = *c;
    let own = |x: Ivl| (Ivl::from(1.0) - x).lo;
    let other = |x: Ivl| -x.mag();
    let rows = [
        Vec3::new(own(a), other(ab), other(ad)),
        Vec3::new(other(ba), own(b), other(bd)),
        Vec3::new(other(da), other(db), own(d)),
    ];
    let [x, y, z] = rows;
    let columns = [
        Vec3::new(x.x, y.x, z.x),
        Vec3::new(x.y, y.y, z.y),
        Vec3::new(x.z, y.z, z.z),
    ];
    // the weights are only proposed in floating point: the rows below are what proves
    let Some([p, q, r]) = inverse3(columns).map(|m| m.map(|[x, y, z]| x + y + z)) else {
        return false;
    };
    [p, q, r].iter().all(|w| w.is_finite() && *w > 0.0)
        && rows.iter().all(|m| {
            let sum = Ivl::from(m.x).times_point(p)
                + Ivl::from(m.y).times_point(q)
                + Ivl::from(m.z).times_point(r);
            sum.lo > 0.0
        })
}

impl Frame {
    /// `None` where the normal is not known to be.
    fn of(j: &Jet) -> Option<Self> {
        let n = j.normal();
        let len = n.norm();
        let normal = n.unit()?;
        let turn = |d: Vec3<Ivl>| {
            let lean = normal.dot(d);
            (d - times(normal, lean)).map(|x| x / len)
        };
        let turns = [
            turn(j.suu.cross(j.sv) + j.su.cross(j.suv)),
            turn(j.suv.cross(j.sv) + j.su.cross(j.svv)),
        ];
        Some(Self {
            tangents: [j.su, j.sv],
            normal,
            turns,
        })
    }

    /// The frame over a box from first-order models of the surface's partials ([`Lin`]):
    /// each partial's value at the box's middle (`centre`, the jet there) moved by its own
    /// derivatives over the box (`j`'s, and `third`, the third partials `S_uuu`, `S_uuv`,
    /// `S_uvv`, `S_vvv` over the box; without them the second partials are taken as `j`'s
    /// over the box), `half` each way. `None` where the normal's length is not known to be
    /// positive over the box (row `PF1954`).
    fn modelled(
        j: &Jet,
        centre: &Jet,
        third: Option<[Vec3<Ivl>; 4]>,
        half: [Ivl; 2],
    ) -> Option<Self> {
        let model = |c: Vec3<Ivl>, a: Vec3<Ivl>, b: Vec3<Ivl>| {
            Vec3::new(
                Lin::new(c.x, a.x, b.x, half),
                Lin::new(c.y, a.y, b.y, half),
                Lin::new(c.z, a.z, b.z, half),
            )
        };
        let zero = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
        let (suu, suv, svv) = match third {
            Some([uuu, uuv, uvv, vvv]) => (
                model(centre.suu, uuu, uuv),
                model(centre.suv, uuv, uvv),
                model(centre.svv, uvv, vvv),
            ),
            None => (
                model(j.suu, zero, zero),
                model(j.suv, zero, zero),
                model(j.svv, zero, zero),
            ),
        };
        let su = model(centre.su, j.suu, j.suv);
        let sv = model(centre.sv, j.suv, j.svv);
        let n = su.cross(sv);
        let over = n.dot(n).sqrt()?.recip()?;
        let normal = n.map(|x| x * over);
        let turn = |m: Vec3<Lin>| {
            let lean = normal.dot(m);
            (m - normal.map(|x| x * lean)).map(|x| x * over)
        };
        let nu = suu.cross(sv) + su.cross(suv);
        let nv = suv.cross(sv) + su.cross(svv);
        let range = |v: Vec3<Lin>| v.map(|x| x.range());
        Some(Self {
            tangents: [range(su), range(sv)],
            normal: range(normal),
            turns: [range(turn(nu)), range(turn(nv))],
        })
    }

    /// The frame with the normal's third component met with `sqrt(1 - x^2 - y^2)` (it is a
    /// unit vector) and each turn's with `-(x t_x + y t_y) / z` (a turn is square to the
    /// normal), where the third component is known to be positive: in axes whose third is
    /// near the normal ([`Aligned`]) the first two are small and narrow, and the third read
    /// as the quotient of the normal by its length is as wide as that length.
    fn upright(mut self) -> Self {
        let square = |x: Ivl| {
            if x.lo >= 0.0 || x.hi <= 0.0 {
                x * x
            } else {
                Ivl::new(0.0, (x * x).hi)
            }
        };
        let n = self.normal;
        if n.z.lo <= 0.0 {
            return self;
        }
        let rest = Ivl::from(1.0) - square(n.x) - square(n.y);
        if rest.lo > 0.0 {
            self.normal.z = n.z.narrowed(rest.sqrt());
        }
        let n = self.normal;
        for t in &mut self.turns {
            t.z = t.z.narrowed(Ivl::from(0.0) - (n.x * t.x + n.y * t.y) / n.z);
        }
        self
    }

    /// The meet of two enclosures of one frame, part by part.
    fn met(self, o: Self) -> Self {
        let [p, q] = self.tangents;
        let [r, s] = self.turns;
        Self {
            tangents: [meet3(p, o.tangents[0]), meet3(q, o.tangents[1])],
            normal: meet3(self.normal, o.normal),
            turns: [meet3(r, o.turns[0]), meet3(s, o.turns[1])],
        }
    }

    /// The frame over the union of two boxes from each box's.
    fn hull(self, b: Self) -> Self {
        let [p, q] = self.tangents;
        let [r, s] = self.turns;
        Self {
            tangents: [hull3(p, b.tangents[0]), hull3(q, b.tangents[1])],
            normal: hull3(self.normal, b.normal),
            turns: [hull3(r, b.turns[0]), hull3(s, b.turns[1])],
        }
    }

    /// The frame with its normal narrowed to the meet of the box's and `centre`'s (the normal
    /// at the box's middle) moved by the turns over the box, `half` each way from it: each
    /// an enclosure of the normal over the box (the mean value theorem), so their meet is
    /// one too (row `PF1951`).
    fn narrowed(self, centre: Vec3<Ivl>, half: [Ivl; 2]) -> Self {
        let [tu, tv] = self.turns;
        let [du, dv] = half;
        let moved = centre + times(tu, du) + times(tv, dv);
        Self {
            normal: meet3(self.normal, moved),
            ..self
        }
    }

    /// The derivative of `P` over the box and `heights`, its columns the parameters'.
    fn columns(&self, heights: Ivl) -> [Vec3<Ivl>; 3] {
        let [a, b] = self.tangents;
        let [p, q] = self.turns;
        [a + times(p, heights), b + times(q, heights), self.normal]
    }

    /// Whether every matrix of the box is regular, so that `P` is one to one on it.
    fn is_regular(&self, heights: Ivl) -> bool {
        let columns = self.columns(heights);
        // each unknown in the unit that moves the image by one
        let units = columns.map(|c| 1.0 / mid(c).length());
        if !units.iter().all(|u| u.is_finite()) {
            return false;
        }
        let [a, b, n] = columns;
        let [p, q, r] = units;
        let scaled = [(a, p), (b, q), (n, r)].map(|(c, u)| c.map(|x| x.times_point(u)));
        let Some(y) = inverse3(scaled.map(mid)) else {
            return false;
        };
        let rows = [
            scaled.map(|c| c.x),
            scaled.map(|c| c.y),
            scaled.map(|c| c.z),
        ];
        let (c, q) = contraction(&y, &rows);
        q < 1.0 || dominant(&c)
    }

    /// No less than the least determinant of `P`'s derivative at an end of `heights`, over
    /// the sheet's own, at some point of the box: below 0, `P` is turned inside out there.
    fn room(&self, heights: Ivl) -> f64 {
        let [a, b] = self.tangents;
        let own = a.cross(b).dot(self.normal);
        let at = |s| {
            let [a, b, n] = self.columns(Ivl::from(s));
            (a.cross(b).dot(n) / own).hi
        };
        at(heights.lo).min(at(heights.hi))
    }
}

impl Sweep<'_> {
    /// The surface's jet over a box: a net's, or a procedural surface's read from its
    /// definition ([`scx_surface::Procedural::defining_jet_over`]).
    fn box_over(&self, uv: [Ivl; 2]) -> Option<Jet> {
        let [u, v] = uv;
        let b = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        match self.surface {
            Surface::Procedural(p) if p.exact_net().is_none() => p.defining_jet_over(b),
            s => s.jet_over(b),
        }
    }

    /// The third partials `S_uuu`, `S_uuv`, `S_uvv`, `S_vvv` over a box.
    fn third_over(&self, uv: [Ivl; 2]) -> Option<[Vec3<Ivl>; 4]> {
        let [u, v] = uv;
        let j = self
            .surface
            .jet4_over(Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?)?;
        let at = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
        Some([at(3, 0)?, at(2, 1)?, at(1, 2)?, at(0, 3)?])
    }

    /// The frame over a box from its jet `j`, met with its model from the jet at its middle,
    /// `centre`, where that is known ([`Frame::modelled`]), and with the frame read in axes
    /// turned onto the middle's ([`Sweep::aligned`]); then its normal narrowed by the
    /// middle's ([`Frame::narrowed`]). `None` where the normal is not known to be.
    fn narrowed(&self, uv: [Ivl; 2], j: &Jet, centre: Option<&Jet>) -> Option<Frame> {
        let f = Frame::of(j)?;
        let Some(c) = centre else { return Some(f) };
        let half = uv.map(|x| x - Ivl::from(x.mid()));
        let f = Frame::modelled(j, c, self.third_over(uv), half).map_or(f, |g| f.met(g));
        let Some(c) = Frame::of(c) else {
            return Some(f);
        };
        let f = self.aligned(uv, &c).map_or(f, |g| f.met(g));
        Some(f.narrowed(c.normal, half))
    }

    /// The frame over a box read from the sheet mapped by a similarity that turns `centre`'s
    /// tangent and normal onto the axes ([`Aligned`]), made upright ([`Frame::upright`]) and
    /// mapped back. `None` where the map or the mapped jet is not found.
    // perf: one more Bernstein jet per frame of a box (row PF3141); the open box's corners,
    // whose frames it narrows a hundredfold, ask 2 699 pairs per side where they asked 36 403.
    fn aligned(&self, uv: [Ivl; 2], centre: &Frame) -> Option<Frame> {
        let a = Aligned::onto(mid(centre.tangents[0]), mid(centre.normal))?;
        let [u, v] = uv;
        let j = self
            .surface
            .jet_over_mapped(Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?, &a.m)?;
        let f = Frame::of(&j)?.upright();
        Some(Frame {
            tangents: f.tangents.map(|t| a.back(t, 2)),
            normal: a.back(f.normal, 1),
            turns: f.turns.map(|t| a.back(t, 1)),
        })
    }

    /// [`Sweep::narrowed`] over a box, its jets read here.
    fn narrowed_over(&self, uv: [Ivl; 2]) -> Option<Frame> {
        let j = self.box_over(uv)?;
        let centre = self.box_over(uv.map(|x| Ivl::from(x.mid())));
        self.narrowed(uv, &j, centre.as_ref())
    }

    /// A cell over `uv`. A box whose jet is not enclosed (a definition's over a box too wide
    /// for its interval forms, where a net's Bernstein form always is) has no frame and is
    /// halved across its wider side, as one whose frame is not regular is.
    fn cell(&mut self, uv: [Ivl; 2], halvings: u32) -> Option<usize> {
        let j = self.box_over(uv);
        let bends = match &j {
            Some(j) => {
                let (a, b) = (mag(j.su), mag(j.sv));
                [
                    half(uv[0]) * (mag(j.suu) / a + mag(j.suv) / b),
                    half(uv[1]) * (mag(j.suv) / a + mag(j.svv) / b),
                ]
            }
            None => [half(uv[0]), half(uv[1])],
        };
        let middle = self.box_over(uv.map(|x| Ivl::from(x.mid())))?;
        let centre = Frame::of(&middle);
        let room = centre.map_or(f64::INFINITY, |f| f.room(self.heights));
        self.cells.push(Cell {
            uv,
            halvings,
            halves: None,
            at: middle.p,
            bends,
            room,
            over: j.and_then(|j| self.narrowed(uv, &j, Some(&middle))),
            up: centre.map(|f| f.normal),
        });
        Some(self.cells.len() - 1)
    }

    /// The two halves of a cell, across the parameter its derivatives change most in, at the
    /// knot nearest its middle if it holds one.
    fn halves(&mut self, at: usize) -> Option<[usize; 2]> {
        let cell = self.cells.get(at)?;
        if let Some(h) = cell.halves {
            return Some(h);
        }
        let halvings = cell.halvings + 1;
        if halvings > HALVINGS {
            return None;
        }
        let [u, v] = cell.uv;
        let [p, q] = cell.bends;
        let across_u = p >= q;
        let (x, knots) = if across_u {
            (u, &self.knots[0])
        } else {
            (v, &self.knots[1])
        };
        let m = x.mid();
        let cut = knots
            .iter()
            .copied()
            .filter(|k| x.lo < *k && *k < x.hi)
            .min_by(|a, b| (a - m).abs().total_cmp(&(b - m).abs()))
            .unwrap_or(m);
        let (low, high) = (Ivl::new(x.lo, cut), Ivl::new(cut, x.hi));
        let parts = if across_u {
            [[low, v], [high, v]]
        } else {
            [[u, low], [u, high]]
        };
        let halves = [
            self.cell(parts[0], halvings)?,
            self.cell(parts[1], halvings)?,
        ];
        self.cells.get_mut(at)?.halves = Some(halves);
        Some(halves)
    }

    /// The ranges of one parameter round two: the range round both, and in a closed parameter
    /// the two that run from them to its ends.
    fn round(&self, axis: usize, a: Ivl, b: Ivl) -> [Option<[Ivl; 2]>; 2] {
        let d = self.domain.get(axis).copied().unwrap_or(a);
        let (low, high) = if a.lo <= b.lo { (a, b) } else { (b, a) };
        let closed = self.closed.get(axis) == Some(&true);
        [
            Some([a.hull(b); 2]),
            closed.then(|| [Ivl::new(d.lo, low.hi), Ivl::new(high.lo, d.hi)]),
        ]
    }

    /// The frame over the box round two cells: the hull of the cells' own frames and of the
    /// rest of the box's, cut into the rectangles the cells' sides make, each narrowed as a
    /// cell's is ([`Sweep::narrowed_over`]). Each holds the derivative at every point of its
    /// part, so the hull holds it over the box (row `PF1954`).
    // perf: per joined pair, up to seven gap rectangles each read two jets, the third
    // partials and a modelled frame (PF1954); the hood corner, refused at 11.9G per side,
    // builds at 165G (most of it the proof's box jets and interval work); t_rig 15513 flat.
    fn covered(&self, a: &Cell, b: &Cell) -> Option<Frame> {
        let lines = |x: Ivl, y: Ivl| {
            let mut l = [x.lo, x.hi, y.lo, y.hi];
            l.sort_by(f64::total_cmp);
            l
        };
        let inside = |p: [Ivl; 2], c: &Cell| {
            let within = |x: Ivl, y: Ivl| y.lo <= x.lo && x.hi <= y.hi;
            within(p[0], c.uv[0]) && within(p[1], c.uv[1])
        };
        let ([au, av], [bu, bv]) = (a.uv, b.uv);
        let (us, vs) = (lines(au, bu), lines(av, bv));
        let mut frame: Option<Frame> = None;
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    return None;
                };
                if u0 == u1 || v0 == v1 {
                    continue;
                }
                let part = [Ivl::new(u0, u1), Ivl::new(v0, v1)];
                let f = if inside(part, a) {
                    a.over?
                } else if inside(part, b) {
                    b.over?
                } else {
                    self.narrowed_over(part)?
                };
                frame = Some(frame.map_or(f, |g| g.hull(f)));
            }
        }
        frame
    }

    /// Whether `P` is one to one over a box round both cells (module docs): over the box
    /// round them, its frame [`Sweep::covered`]; in a closed parameter, over the boxes run
    /// across the seam, each box's frame as it is. Over the whole box round them the turns of
    /// a twisted strip came back far too wide for cells near each other ever to prove
    /// together (row `PF1954`).
    fn joined(&self, a: &Cell, b: &Cell) -> bool {
        if self
            .covered(a, b)
            .is_some_and(|f| f.is_regular(self.heights))
        {
            return true;
        }
        let us = self.round(0, a.uv[0], b.uv[0]);
        let vs = self.round(1, a.uv[1], b.uv[1]);
        us.iter().enumerate().any(|(i, u)| {
            vs.iter().enumerate().any(|(k, v)| {
                let (Some(u), Some(v)) = (u, v) else {
                    return false;
                };
                (i, k) != (0, 0)
                    && distinct(u)
                        .iter()
                        .flat_map(|x| distinct(v).iter().map(|y| self.box_over([*x, *y])))
                        .reduce(|a, b| Some(a?.hull(&b?)))
                        .flatten()
                        .and_then(|j| Frame::of(&j))
                        .is_some_and(|f| f.is_regular(self.heights))
            })
        })
    }

    /// Whether the cells' images lie apart along a direction (module docs).
    fn parted(&self, a: &Cell, b: &Cell) -> bool {
        let (Some(f), Some(g)) = (a.over, b.over) else {
            return false;
        };
        let line = mid(b.at) - mid(a.at);
        let up = mid(f.normal) + mid(g.normal);
        let lean = line.dot(up) / up.dot(up);
        // Square to the mean normal and to one mean tangent: along it a cell reaches by its
        // extent in the other parameter alone. Where the tangents lean together (a twisted
        // strip) the line of the middles also takes each cell's extent in the parameter the
        // two do not differ in, and only these part cells near each other (row `PF1954`).
        let ([fu, fv], [gu, gv]) = (f.tangents, g.tangents);
        let (su, sv) = (mid(fu) + mid(gu), mid(fv) + mid(gv));
        [line - up * lean, line, sv.cross(up), up.cross(su)]
            .into_iter()
            .any(|d| {
                // The normal over the cell: the box's narrowed by the middle's ([`Frame::narrowed`]),
                // met again with the middle's moved along `d` alone, which keeps the dependence.
                let reach = |c: &Cell, f: &Frame| {
                    let [u, v] = c.uv.map(|x| x - Ivl::from(x.mid()));
                    let [p, q] = f.tangents;
                    let boxed = along(d, f.normal);
                    let leans = c.up.map_or(boxed, |n| {
                        let [tu, tv] = f.turns;
                        boxed.narrowed(along(d, n) + along(d, tu) * u + along(d, tv) * v)
                    });
                    let wide =
                        along(d, c.at) + along(d, p) * u + along(d, q) * v + leans * self.heights;
                    // The reach at one height is linear in it, so its ends hold it over them
                    // all, and there the tangents and the turns are summed before the cell's
                    // size multiplies them: near the least radius a cell's image is far
                    // narrower than the cell, and their separate products do not see it (row
                    // PF6570).
                    let Some(n) = c.up else { return wide };
                    let [tu, tv] = f.turns;
                    let at = |s: f64| {
                        along(d, c.at)
                            + along(d, n).times_point(s)
                            + (along(d, p) + along(d, tu).times_point(s)) * u
                            + (along(d, q) + along(d, tv).times_point(s)) * v
                    };
                    wide.narrowed(at(self.heights.lo).hull(at(self.heights.hi)))
                };
                apart(reach(a, &f), reach(b, &g))
            })
    }

    /// The sheet's derivatives at a uv and its point.
    fn at(&self, uv: [f64; 2]) -> Option<(Vec3<Ivl>, Frame)> {
        let within = |x: f64, d: Ivl| d.lo <= x && x <= d.hi;
        if !(within(uv[0], self.domain[0]) && within(uv[1], self.domain[1])) {
            return None;
        }
        let j = self.box_over(uv.map(Ivl::from))?;
        Some((j.p, Frame::of(&j)?))
    }

    /// Whether the ends of the heights over the middle of the sheet or of one of its sides
    /// (just inside it, [`INSIDE`]) are also the image of another point, sought from each of
    /// the other four ([`Sweep::hits`]): a sheet open by too little, or passing through itself.
    fn meets(&self, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        let [u, v] = self.domain;
        let (a, b) = (u.mid(), v.mid());
        let sides = |d: Ivl| {
            let edge = INSIDE * (d.hi - d.lo);
            [d.lo + edge, d.hi - edge]
        };
        let ([u0, u1], [v0, v1]) = (sides(u), sides(v));
        let from = [[u0, b], [u1, b], [a, v0], [a, v1], [a, b]]
            .map(|uv| self.at(uv).map(|(p, f)| (uv, p, f)));
        let mut seek = SEEK;
        for (i, x) in from.iter().enumerate() {
            let Some(own) = x else { continue };
            for s in [self.heights.lo, self.heights.hi] {
                if s == 0.0 {
                    continue;
                }
                for (j, y) in from.iter().enumerate() {
                    let Some(y) = y.as_ref().filter(|_| i != j) else {
                        continue;
                    };
                    if self.hits(own, s, y, &mut seek, budget, stop)? {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether another point of the swept material is proved to have the image of `own` at the
    /// height `s` (module docs, **a meeting**): sought by Newton's method from the same height
    /// over `from`, and proved ([`Sweep::proved_meeting`]) where a step is short enough to ask.
    /// Each step is one of `seek`, the most the caller's search takes, and one of the budget.
    fn hits(
        &self,
        own: &Foot,
        s: f64,
        from: &Foot,
        seek: &mut u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let to = own.1 + times(own.2.normal, Ivl::from(s));
        let aim = mid(to);
        let (mut uv, mut p, mut f) = *from;
        let mut h = s;
        let [wide, long] = self.domain.map(|d| d.hi - d.lo);
        let tall = self.heights.hi - self.heights.lo;
        for _ in 0..NEWTON {
            let Some(left) = seek.checked_sub(1) else {
                return Ok(false);
            };
            *seek = left;
            step(budget, stop)?;
            let [a, b, n] = f.columns(Ivl::from(h)).map(mid);
            let miss = aim - (mid(p) + n * h);
            let det = a.cross(b).dot(n);
            let [du, dv, dh] = [
                miss.cross(b).dot(n) / det,
                a.cross(miss).dot(n) / det,
                a.cross(b).dot(miss) / det,
            ];
            uv = [uv[0] + du, uv[1] + dv];
            h += dh;
            let Some((q, g)) = self.at(uv) else {
                return Ok(false);
            };
            (p, f) = (q, g);
            // A short step may still miss by far (over a narrow, steep knot span): then the
            // proof fails, and the steps go on.
            let short = du.abs() <= SETTLED * wide
                && dv.abs() <= SETTLED * long
                && dh.abs() <= SETTLED * tall;
            if short && self.proved_meeting(to, own.0, (uv, h), &f, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether a point near `near` (a uv and its height, `f` the frame there) is proved to
    /// have an image in `to`, whichever point of `to` is asked, apart from the point over
    /// `own` and, as `own`, inside the faces swept: Krawczyk's test on `P(u, v, s) - to`, its
    /// box strictly between the heights. Not asked across a knot line where the surface is
    /// only continuous, whose normal jumps, nor on a surface read from its definition, whose
    /// joints are not known here.
    fn proved_meeting(
        &self,
        to: Vec3<Ivl>,
        own: [f64; 2],
        (uv, h): ([f64; 2], f64),
        f: &Frame,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let Some(inverse) = inverse3(f.columns(Ivl::from(h)).map(mid)) else {
            return Ok(false);
        };
        let over = |[u, v, s]: [Ivl; 3]| {
            let within = |x: Ivl, d: Ivl| d.lo <= x.lo && x.hi <= d.hi;
            let [du, dv] = self.domain;
            if !(within(u, du) && within(v, dv) && within(s, self.heights) && self.smooth([u, v])) {
                return None;
            }
            let j = self.box_over([u, v])?;
            let f = Frame::of(&j)?;
            let off = j.p + times(f.normal, s) - to;
            Some((off, f.columns(s)))
        };
        let parts = |v: Vec3<Ivl>| [v.x, v.y, v.z];
        step(budget, stop)?;
        let found = krawczyk(
            [uv[0], uv[1], h],
            inverse,
            |x| Ok(over(x).map(|(off, _)| parts(off))),
            |x| step(budget, stop).map(|()| over(x).map(|(_, c)| c.map(parts))),
        )?;
        let Some([u, v, s]) = found else {
            return Ok(false);
        };
        // a closed parameter's ends are one point
        let away = |x: Ivl, own: f64, d: Ivl, closed: bool| {
            let clear = |x: Ivl| x.lo > 0.0 || x.hi < 0.0;
            let x = x - Ivl::from(own);
            let turn = Ivl::from(d.hi) - Ivl::from(d.lo);
            clear(x) && (!closed || (clear(x - turn) && clear(x + turn)))
        };
        let kept = |[u, v]: [Ivl; 2]| {
            Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi).is_some_and(|b| (self.kept)(b))
        };
        Ok(self.heights.lo < s.lo
            && s.hi < self.heights.hi
            && (away(u, own[0], self.domain[0], self.closed[0])
                || away(v, own[1], self.domain[1], self.closed[1]))
            && kept(own.map(Ivl::from))
            && kept([u, v]))
    }

    /// Whether the sheet's tangents are known to be continuous over a uv box: a net's, across
    /// no knot as many times repeated as its degree.
    fn smooth(&self, uv: [Ivl; 2]) -> bool {
        let Surface::Nurbs(net) = self.surface else {
            return false;
        };
        let across = |axis: ParamAxis, x: Ivl| {
            let knots = net.knots(axis);
            let least = knots.partition_point(|k| *k < x.lo);
            let last = knots.partition_point(|k| *k <= x.hi);
            knots
                .get(least..last)
                .unwrap_or_default()
                .chunk_by(|a, b| a == b)
                .all(|same| same.len() < net.degree(axis))
        };
        across(ParamAxis::U, uv[0]) && across(ParamAxis::V, uv[1])
    }

    /// The answer of a search that ended at its bounds with the pairs of cells `left`: met
    /// where a point over the middle of one cell of a pair is proved to be met again from the
    /// other's ([`Sweep::hits`]), else undecided. The last pairs left are asked first: a sheet
    /// that passes through itself keeps the pairs about the passing to the last. No more than
    /// [`SEEK`] pairs and steps are taken, each one of the budget.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`]: a search cut short by its
    /// caller has no answer, not an undecided one.
    fn unproved(
        &self,
        left: &[(usize, usize)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Sweeps, OffsetError> {
        let middle = |i: usize| {
            let uv = self.cells.get(i)?.uv.map(Ivl::mid);
            self.at(uv).map(|(p, f)| (uv, p, f))
        };
        let mut seek = SEEK;
        for &(i, j) in left.iter().rev() {
            let Some(rest) = seek.checked_sub(1) else {
                break;
            };
            seek = rest;
            step(budget, stop)?;
            if i == j {
                continue;
            }
            let (Some(own), Some(from)) = (middle(i), middle(j)) else {
                continue;
            };
            for s in [self.heights.lo, self.heights.mid(), self.heights.hi] {
                if self.hits(&own, s, &from, &mut seek, budget, stop)? {
                    return Ok(Sweeps::Meets);
                }
            }
        }
        Ok(Sweeps::Undecided)
    }

    /// Whether `P` is one to one (module docs).
    fn proved(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Sweeps, OffsetError> {
        let Some(root) = self.cell(self.domain, 0) else {
            return Ok(Sweeps::Undecided);
        };
        if self.cells.get(root).is_some_and(|c| c.room >= 0.0) && self.meets(budget, stop)? {
            return Ok(Sweeps::Meets);
        }
        // Every cell with itself first: a sheet that folds is found before a pair is asked,
        // and the half with the less room first, so a fold is come upon soon.
        let mut alone = vec![root];
        let mut left = Vec::new();
        while let Some(i) = alone.pop() {
            step(budget, stop)?;
            let Some(cell) = self.cells.get(i) else {
                return Ok(Sweeps::Undecided);
            };
            if cell.room < 0.0 {
                return Ok(Sweeps::Meets);
            }
            if cell.over.is_some_and(|f| f.is_regular(self.heights)) {
                continue;
            }
            let Some([p, q]) = self.halves(i) else {
                return Ok(Sweeps::Undecided);
            };
            let room = |i: usize| self.cells.get(i).map(|c| c.room);
            alone.extend(if room(p) <= room(q) { [q, p] } else { [p, q] });
            left.push((p, q));
        }
        let mut asked = 0;
        while let Some((i, j)) = left.pop() {
            asked += 1;
            if asked > PAIRS {
                left.push((i, j));
                return self.unproved(&left, budget, stop);
            }
            step(budget, stop)?;
            let (Some(a), Some(b)) = (self.cells.get(i), self.cells.get(j)) else {
                return Ok(Sweeps::Undecided);
            };
            if self.parted(a, b) || self.joined(a, b) {
                continue;
            }
            let (Some(p), Some(q)) = (self.halves(i), self.halves(j)) else {
                return self.unproved(&[(i, j)], budget, stop);
            };
            left.extend(p.into_iter().flat_map(|x| q.map(|y| (x, y))));
        }
        Ok(Sweeps::OneToOne)
    }
}

fn step(budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// One of two equal boxes, or both.
fn distinct(x: &[Ivl; 2]) -> &[Ivl] {
    let [a, b] = x;
    if a == b { core::slice::from_ref(a) } else { x }
}

/// Whether the sheet on `surface` over the box `d`, closed in the parameters `closed`,
/// meets itself thickened over `heights` along its natural normal (module docs).
/// A net is read over its whole domain, its knots the cells' first cuts; a procedural surface
/// with no exact net is read from its definition over `d` (its jets,
/// [`scx_surface::Procedural::defining_jet_over`]), the proof then the definition's own.
/// Where neither is found the answer is [`Sweeps::Undecided`], not that it does. `kept` says
/// whether the whole of a uv box is proved inside one of the faces swept: a sweep is said to
/// meet itself only at points there.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
pub(crate) fn one_to_one(
    surface: &Surface,
    d: Extent2d,
    closed: [bool; 2],
    heights: [f64; 2],
    kept: &dyn Fn(Extent2d) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sweeps, OffsetError> {
    let knots = match surface {
        Surface::Nurbs(net) => [ParamAxis::U, ParamAxis::V].map(|a| net.knots(a).to_vec()),
        _ => [Vec::new(), Vec::new()],
    };
    Sweep {
        surface,
        domain: [
            Ivl::new(d.min().x, d.max().x),
            Ivl::new(d.min().y, d.max().y),
        ],
        closed,
        heights: Ivl::new(heights[0], heights[1]),
        knots,
        cells: Vec::new(),
        kept,
    }
    .proved(budget, stop)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The parabolic trough `z = x^2 / 8 - 2` over `y` in `[0, 10]` (least radius 4).
    fn trough() -> Surface {
        let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
        let pts: Vec<[f64; 3]> = [row(-4.0, 2.0), row(0.0, -2.0), row(4.0, 2.0)]
            .iter()
            .flatten()
            .copied()
            .collect();
        let s = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(s))
    }

    fn jet(s: &Surface, [u0, v0, u1, v1]: [f64; 4]) -> Jet {
        s.jet_over(Extent2d::from_bounds(u0, v0, u1, v1).unwrap())
            .unwrap()
    }

    #[test]
    fn meet_of_enclosures_is_their_overlap() {
        let m = Ivl::new(0.0, 2.0).narrowed(Ivl::new(1.0, 3.0));
        assert_eq!((m.lo, m.hi), (1.0, 2.0));
        // apart by rounding only: the first is kept
        let m = Ivl::new(0.0, 1.0).narrowed(Ivl::new(1.5, 2.0));
        assert_eq!((m.lo, m.hi), (0.0, 1.0));
    }

    /// The narrowed normal of a box (row `PF1951`) holds the normal at every sampled point of
    /// it and lies inside the box's own enclosure, narrower across the bend.
    #[test]
    fn a_narrowed_normal_encloses_the_box_and_is_tighter() {
        let s = trough();
        let b = [0.3, 0.2, 0.45, 0.6];
        let boxed = Frame::of(&jet(&s, b)).unwrap();
        let (um, vm) = ((b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0);
        let centre = Frame::of(&jet(&s, [um, vm, um, vm])).unwrap().normal;
        let half = [
            Ivl::new(b[0], b[2]) - Ivl::from(um),
            Ivl::new(b[1], b[3]) - Ivl::from(vm),
        ];
        let n = boxed.narrowed(centre, half).normal;
        for i in 0..=10 {
            for k in 0..=10 {
                let u = b[0] + (b[2] - b[0]) * f64::from(i) / 10.0;
                let v = b[1] + (b[3] - b[1]) * f64::from(k) / 10.0;
                let at = mid(Frame::of(&jet(&s, [u, v, u, v])).unwrap().normal);
                for (x, c) in [(at.x, n.x), (at.y, n.y), (at.z, n.z)] {
                    assert!(c.lo <= x && x <= c.hi, "{x} outside {c:?} at {u}, {v}");
                }
            }
        }
        let width = |x: Ivl| x.hi - x.lo;
        for (a, o) in [
            (n.x, boxed.normal.x),
            (n.y, boxed.normal.y),
            (n.z, boxed.normal.z),
        ] {
            assert!(o.lo <= a.lo && a.hi <= o.hi);
        }
        let pairs = [
            (n.x, boxed.normal.x),
            (n.y, boxed.normal.y),
            (n.z, boxed.normal.z),
        ];
        assert!(
            pairs.iter().any(|&(a, o)| width(a) < width(o)),
            "{n:?} {:?}",
            boxed.normal
        );
    }

    /// A twisted rational strip (a hyperbolic paraboloid's ruled patch, weighted): the
    /// modelled frame of a box (row `PF1954`) holds the frame at every sampled point of it,
    /// and its turns are narrower than the box's own.
    #[test]
    fn a_modelled_frame_encloses_the_box_and_its_turns_are_tighter() {
        let pts: Vec<[f64; 3]> = vec![
            [0.0, 0.0, 0.0],
            [0.0, 5.0, 1.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 3.0],
            [10.0, 5.0, 6.0],
            [10.0, 10.0, 9.0],
        ];
        let s = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(2, 3, pts).unwrap(),
            Some(Net::new(2, 3, vec![1.0, 0.8, 1.0, 1.0, 0.7, 1.0]).unwrap()),
        )
        .unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(s));
        let b = [0.3, 0.2, 0.42, 0.35];
        let (um, vm) = ((b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0);
        let half = [
            Ivl::new(b[0], b[2]) - Ivl::from(um),
            Ivl::new(b[1], b[3]) - Ivl::from(vm),
        ];
        let boxed = jet(&s, b);
        let third = s
            .jet4_over(Extent2d::from_bounds(b[0], b[1], b[2], b[3]).unwrap())
            .unwrap();
        let at3 = |i, k| {
            let [x, y, z] = third.get(i, k).unwrap();
            Vec3::new(x, y, z)
        };
        let third = [at3(3, 0), at3(2, 1), at3(1, 2), at3(0, 3)];
        let centre = jet(&s, [um, vm, um, vm]);
        let f = Frame::modelled(&boxed, &centre, Some(third), half).unwrap();
        let raw = Frame::of(&boxed).unwrap();
        let inside = |c: Vec3<Ivl>, x: Vec3| {
            [(c.x, x.x), (c.y, x.y), (c.z, x.z)]
                .iter()
                .all(|(c, x)| c.lo <= *x && *x <= c.hi)
        };
        for i in 0..=10 {
            for k in 0..=10 {
                let u = b[0] + (b[2] - b[0]) * f64::from(i) / 10.0;
                let v = b[1] + (b[3] - b[1]) * f64::from(k) / 10.0;
                let p = Frame::of(&jet(&s, [u, v, u, v])).unwrap();
                assert!(inside(f.normal, mid(p.normal)), "normal at {u}, {v}");
                assert!(inside(f.tangents[0], mid(p.tangents[0])), "su at {u}, {v}");
                assert!(inside(f.tangents[1], mid(p.tangents[1])), "sv at {u}, {v}");
                assert!(inside(f.turns[0], mid(p.turns[0])), "tu at {u}, {v}");
                assert!(inside(f.turns[1], mid(p.turns[1])), "tv at {u}, {v}");
            }
        }
        let width = |v: Vec3<Ivl>| (v.x.hi - v.x.lo) + (v.y.hi - v.y.lo) + (v.z.hi - v.z.lo);
        for k in 0..2 {
            assert!(
                width(f.turns[k]) < width(raw.turns[k]),
                "{:?} {:?}",
                f.turns[k],
                raw.turns[k]
            );
        }
    }

    /// A bicubic patch whose parameters bunch at its `u = 0, v = 0` corner (its control
    /// points 0, 0.3, 3 and 10 along each side, as a fitted patch's knots bunch at a box's
    /// corner: the second partials there change by a third across a box), on a bowl of
    /// least radius 10, turned so its frames lie across the axes.
    fn bunched() -> NurbsSurface<3> {
        let at = [0.0, 0.3, 3.0, 10.0];
        let mut pts = Vec::new();
        for x in at {
            for y in at {
                pts.push([x, y, 0.05 * (x * x + y * y)]);
            }
        }
        let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(k(), k(), Net::new(4, 4, pts).unwrap(), None).unwrap();
        let turn = scx_num::math::Affine::rotation(
            scx_num::vector3d::Point3::new(1.0, -2.0, 0.5),
            Vec3::new(1.0, 2.0, 3.0),
            0.7,
        )
        .unwrap();
        s.transformed(&turn).unwrap()
    }

    fn sweep_of(s: &Surface, heights: [f64; 2]) -> Sweep<'_> {
        Sweep {
            surface: s,
            domain: [Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)],
            closed: [false, false],
            heights: Ivl::new(heights[0], heights[1]),
            knots: [vec![0.0, 1.0], vec![0.0, 1.0]],
            cells: Vec::new(),
            kept: &|_| true,
        }
    }

    /// Row PF3141: over a box at the bunched corner the frame read in axes turned onto the
    /// box's middle ([`Sweep::aligned`]) holds the frame at every sampled point of the box, and
    /// its normal and turns are five times narrower than the box's own frame met with its model.
    #[test]
    fn a_frame_read_in_turned_axes_encloses_the_box_and_is_five_times_tighter() {
        let s = Surface::Nurbs(std::sync::Arc::new(bunched()));
        let sweep = sweep_of(&s, [-0.8, 0.0]);
        let b = [0.02, 0.03, 0.04, 0.05];
        let (um, vm) = ((b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0);
        let uv = [Ivl::new(b[0], b[2]), Ivl::new(b[1], b[3])];
        let centre = Frame::of(&jet(&s, [um, vm, um, vm])).unwrap();
        let turned = sweep.aligned(uv, &centre).unwrap();
        let boxed = jet(&s, b);
        let half = uv.map(|x| x - Ivl::from(x.mid()));
        let own = Frame::of(&boxed).unwrap();
        let own = Frame::modelled(
            &boxed,
            &jet(&s, [um, vm, um, vm]),
            sweep.third_over(uv),
            half,
        )
        .map_or(own, |g| own.met(g))
        .narrowed(centre.normal, half);
        let inside = |c: Vec3<Ivl>, x: Vec3| {
            [(c.x, x.x), (c.y, x.y), (c.z, x.z)]
                .iter()
                .all(|(c, x)| c.lo <= *x && *x <= c.hi)
        };
        for i in 0..=10 {
            for k in 0..=10 {
                let u = b[0] + (b[2] - b[0]) * f64::from(i) / 10.0;
                let v = b[1] + (b[3] - b[1]) * f64::from(k) / 10.0;
                let p = Frame::of(&jet(&s, [u, v, u, v])).unwrap();
                assert!(inside(turned.normal, mid(p.normal)), "normal at {u}, {v}");
                assert!(
                    inside(turned.tangents[0], mid(p.tangents[0])),
                    "su at {u}, {v}"
                );
                assert!(
                    inside(turned.tangents[1], mid(p.tangents[1])),
                    "sv at {u}, {v}"
                );
                assert!(inside(turned.turns[0], mid(p.turns[0])), "tu at {u}, {v}");
                assert!(inside(turned.turns[1], mid(p.turns[1])), "tv at {u}, {v}");
            }
        }
        let width = |v: Vec3<Ivl>| (v.x.hi - v.x.lo).max(v.y.hi - v.y.lo).max(v.z.hi - v.z.lo);
        // Here 0.057 against 0.38 for the normal, and 2.5 against 19 for each turn.
        assert!(width(turned.normal) * 5.0 < width(own.normal));
        for k in 0..2 {
            assert!(width(turned.turns[k]) * 5.0 < width(own.turns[k]));
        }
    }

    /// Row PF3141: the bunched patch swept 0.7 against its normal is proved one to one within
    /// the pairs allowed (7 255 asked); with the boxes' own frames alone the proof asked past
    /// them (32 603 when it stopped) and was refused.
    #[test]
    fn a_patch_bunched_at_its_corner_is_proved_one_to_one() {
        let s = Surface::Nurbs(std::sync::Arc::new(bunched()));
        let mut sweep = sweep_of(&s, [-0.7, 0.0]);
        let proved = sweep
            .proved(&mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(proved, Sweeps::OneToOne);
    }

    /// The sheet of a net of `rows` over `v` in `[0, 1]`, 10 long in y, of degree `p` by 1 on
    /// `knots`.
    fn drawn(p: usize, knots: Vec<f64>, rows: &[[f64; 2]]) -> Surface {
        let pts = rows
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 10.0, z]])
            .collect();
        let s = NurbsSurface::new(
            KnotVector::new(p, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(rows.len(), 2, pts).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(s))
    }

    /// A loop open by 2 between its ends, whose inner normals lean together and meet at a
    /// height of 91.4 / 60 = 1.52: swept 1.55 inwards its ends pass through each other.
    fn open_loop() -> Surface {
        let knots = [[0.0; 4], [1.0; 4]].concat();
        let rows = [[-1.0, 0.0], [-24.0, 20.0], [24.0, 20.0], [1.0, 0.0]];
        drawn(3, knots, &rows)
    }

    /// Row PF6570: a sheet whose parameter runs through its middle at 3e6 a unit (knot spans
    /// from 1e-7 there, each 4.5 times the one before), hooked round so that its end's layer
    /// stands 0.3 clear of the middle's. Newton's step from the middle to the end's image is
    /// 5e-7 of the parameter, and leaves the span it was read on: the sheet has turned down
    /// and is nowhere near. Taking so short a step for a meeting refused this sheet.
    #[test]
    fn a_short_step_over_a_steep_span_is_no_meeting() {
        let mut spans = vec![0.5];
        let mut size = 1.0;
        for _ in 0..10 {
            size *= 4.5;
            spans.push(spans.last().unwrap() + size);
        }
        let scale = 0.5 / spans.last().unwrap();
        let steps = || spans.iter().take(10).map(|x| x * scale);
        let mut knots = vec![0.0; 3];
        knots.extend(steps().rev().map(|x| 0.5 - x));
        knots.extend(steps().map(|x| 0.5 + x));
        knots.extend([1.0; 3]);
        let mut rows: Vec<[f64; 2]> = (0..12).map(|i| [f64::from(i) - 11.0, 0.0]).collect();
        rows.extend([
            [1.0, 0.0],
            [1.6, -0.8],
            [2.0, -3.0],
            [2.8, -7.0],
            [7.0, -12.0],
            [14.0, -14.0],
            [21.0, -13.0],
            [25.0, -8.0],
            [25.0, -2.0],
            [18.0, 1.0],
            [1.6, 1.0],
        ]);
        let s = drawn(2, knots.clone(), &rows);
        let mut sweep = sweep_of(&s, [0.0, 0.5]);
        sweep.knots[0] = knots;
        // the step itself, from the middle to the image of the end's height 0.5
        let (end, middle) = (sweep.at([1.0, 0.5]).unwrap(), sweep.at([0.5, 0.5]).unwrap());
        let to = mid(end.0) + mid(end.1.normal) * 0.5;
        let miss = to - mid(middle.0) - mid(middle.1.normal) * 0.5;
        let across = mid(middle.1.tangents[0]);
        assert!(miss.length() > 1.0);
        assert!((miss - across * (miss.dot(across) / across.dot(across))).length() < 1e-9);
        assert!(miss.dot(across) / across.dot(across) < SETTLED);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        assert!(!sweep.meets(&mut budget, &stop).unwrap());
        assert_eq!(
            sweep.proved(&mut budget, &stop).unwrap(),
            Sweeps::OneToOne,
            "{} asked",
            budget.used()
        );
    }

    /// Row PF6570: the loop swept to 1.55 meets itself where both its ends are inside the
    /// faces; with either end trimmed away nothing meets, and the search, which reads the
    /// whole box, is left undecided.
    #[test]
    fn a_crossing_trimmed_away_is_no_meeting() {
        let s = open_loop();
        let stop = Stop::new();
        let asked = |heights, kept: &dyn Fn(Extent2d) -> bool| {
            Sweep {
                kept,
                ..sweep_of(&s, heights)
            }
            .proved(&mut Budget::unlimited(), &stop)
            .unwrap()
        };
        let past = [-1.55, 0.0];
        assert_eq!(asked(past, &|_| true), Sweeps::Meets);
        assert_eq!(asked(past, &|b| b.max().x < 0.9), Sweeps::Undecided);
        assert_eq!(asked(past, &|b| b.min().x > 0.1), Sweeps::Undecided);
        assert_eq!(asked([-1.5, 0.0], &|_| true), Sweeps::OneToOne);
    }

    /// Row PF6570: the search over the pairs a proof leaves is charged and polled. The two
    /// ends of the loop at 1.55 are met from each other; a budget of one step short is
    /// [`OffsetError::Exhausted`] and a stop [`OffsetError::Stopped`], never undecided.
    #[test]
    fn the_search_of_the_pairs_left_is_charged_and_stopped() {
        let s = open_loop();
        let mut sweep = sweep_of(&s, [-1.55, 0.0]);
        let v = Ivl::new(0.4, 0.6);
        let ends = [Ivl::new(0.0, 1e-4), Ivl::new(1.0 - 1e-4, 1.0)];
        let [i, j] = ends.map(|u| sweep.cell([u, v], 1).unwrap());
        let left = vec![(i, j); 3];
        let mut whole = Budget::unlimited();
        let met = sweep.unproved(&left, &mut whole, &Stop::new()).unwrap();
        assert_eq!(met, Sweeps::Meets);
        for short in 0..whole.used() {
            let cut = sweep.unproved(&left, &mut Budget::new(short), &Stop::new());
            assert!(matches!(cut, Err(OffsetError::Exhausted)), "{short}");
        }
        let stop = Stop::new();
        stop.set();
        let cut = sweep.unproved(&left, &mut Budget::unlimited(), &stop);
        assert!(matches!(cut, Err(OffsetError::Stopped)));
        // with no point kept nothing is met, and no more than its bound is asked
        let none = Sweep {
            kept: &|_| false,
            ..sweep
        };
        let mut budget = Budget::unlimited();
        let many = vec![(i, j); 2 * SEEK as usize];
        let end = none.unproved(&many, &mut budget, &Stop::new()).unwrap();
        assert_eq!(end, Sweeps::Undecided);
        // each step that is short enough asks one proof of at most 30 boxes
        assert!(budget.used() <= 31 * u64::from(SEEK), "{}", budget.used());
    }
}
