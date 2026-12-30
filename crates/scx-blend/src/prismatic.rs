// Written for solidcorex. Apache-2.0.
//! #2401: a constant ball between two extruded nets, on a straight spine parallel to
//! their rulings. Translating one section along the spine preserves both support normals,
//! the offset equations and the section plane. Each foot therefore runs on a fixed ruling.
//! It can lie along a smooth division of the wall, but cannot cross it. The two rims still
//! cut the rail, even when both feet lie on divisions.
//!
//! A wall turned with its body is an extrusion but for the rounding of its control points. So
//! nothing here asks for exact rulings: how far a foot can stray from its ruling over the whole run
//! is bounded ([`Walls::strays`]), and a division is told only where that, the division's own lean
//! and the foot's distance from it leave no doubt that the foot stays on it, or on one side of it.
//! Any other keeps the usual crossing tests.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Use, UseGeom};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::{Blend, Section, Size, Station};
use scx_surface::patch::Jet;

use crate::TraceError;
use crate::leave::iso;
use crate::wedge::length;

/// How many pairs of weights, uses of a face or poles of a net are read for one unit of the budget
/// and one look at the stop, and the most poles of a trim that are read at all.
const BLOCK: usize = 64;

/// The most poles of two nets that are compared, [`BLOCK`] paid for at a time.
const COMPARED: usize = BLOCK * BLOCK;

/// The most parts a wall is read in about a foot: three along its rulings, the net's and a margin
/// past each end, by three across them, with one knot and the ruled part past the net's end.
const PARTS: usize = 9;

/// How much farther than asked each side of a box goes, of the net's domain ([`Wall::jet`]).
const PAD: f64 = 1e-4;

/// How many zones from a division a foot is read at all ([`divisions`]). Farther off, the usual
/// crossing test finds no crossing where there is none. On the corner of #2401 that failed under
/// exact proofs up to 5 zones off and held from 8 on, so this leaves room for other walls.
// perf: reading the walls about every foot made a round well clear of the division up to 3.6 times
// dearer (58 ms for 16). A round this near pays about 0.4 G instructions.
const NEAR: f64 = 64.0;

/// What a frame's three directions are off square and unit length by, and more.
const FRAME: f64 = 1e-14;

/// What is paid before each block is read, with a look at the stop.
type Pay<'a> = &'a mut dyn FnMut() -> Result<(), TraceError>;

/// The parameter held fixed on each ruling along `direction`, where the net is ruled as
/// [`NurbsSurface::ruling_pairs`] says: read from its degrees, its rows and its first corner. A net
/// of two by two is ruled both ways, and the one more along `direction` is taken.
fn held(net: &NurbsSurface<3>, direction: Vec3) -> Option<usize> {
    let points = net.points();
    let in_u = net.degree(ParamAxis::U) == 1 && points.nrows() == 2;
    let in_v = net.degree(ParamAxis::V) == 1 && points.ncols() == 2;
    if in_u && in_v {
        let at = |i, j| points.get(i, j).map(|p| Vec3::from_array(*p));
        let o = at(0, 0)?;
        let along = |v: Vec3| {
            let v = v - o;
            v.dot(direction).abs() / v.length()
        };
        return Some(usize::from(along(at(1, 0)?) > along(at(0, 1)?)));
    }
    if in_u { Some(1) } else { in_v.then_some(0) }
}

/// Whether the two control points of every ruling have one positive weight: each ruling is then
/// straight and evenly run, `C(t) + h D(t)`. Each [`BLOCK`] pairs are paid for by `pay` before they
/// are read, in a net that fails at its last pair as in one that passes.
fn evenly_run(
    net: &NurbsSurface<3>,
    axis: usize,
    mut pay: impl FnMut() -> Result<(), TraceError>,
) -> Result<bool, TraceError> {
    let Some(w) = net.weights() else {
        return Ok(true);
    };
    let n = if axis == 1 { w.ncols() } else { w.nrows() };
    for k in 0..n {
        if k % BLOCK == 0 {
            pay()?;
        }
        let [a, b] = if axis == 1 {
            [w.get(0, k), w.get(1, k)]
        } else {
            [w.get(k, 0), w.get(k, 1)]
        };
        if a != b || !a.is_some_and(|w| *w > 0.0) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// One support of the run, a ruled net, with the parameter correspondence required to read its
/// face's trims. A ruled extension retains the parameters of the face.
#[derive(Clone, Copy)]
struct Wall<'a> {
    surface: &'a Surface,
    ruled: bool,
    axis: usize,
}

impl<'a> Wall<'a> {
    fn of(surface: &'a Surface, ruled: bool, direction: Vec3) -> Option<Self> {
        let Surface::Nurbs(net) = surface else {
            return None;
        };
        let axis = held(net, direction)?;
        Some(Self {
            surface,
            ruled,
            axis,
        })
    }

    /// The box `x` across the rulings by `h` along them, as `(u, v)`.
    fn cell(&self, x: Ivl, h: Ivl) -> Option<Extent2d> {
        let (x, h) = (Extent1d::new(x.lo, x.hi)?, Extent1d::new(h.lo, h.hi)?);
        Some(if self.axis == 0 {
            Extent2d::from_intervals(x, h)
        } else {
            Extent2d::from_intervals(h, x)
        })
    }

    /// The jet over a box that holds `x` by `h`, along `frame`; `None` in more than [`PARTS`] parts.
    /// The box goes on by [`PAD`] of the domain each way: a partial's enclosure is as wide as the
    /// places' rounding over the box's width, and none is told of a box with no width.
    fn jet(&self, x: Ivl, h: Ivl, frame: &[Vec3; 3]) -> Option<Jet> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let d = net.domain();
        let size = Vec2::new(d.max().x - d.min().x, d.max().y - d.min().y);
        let (across, along) = if self.axis == 0 {
            (size.x, size.y)
        } else {
            (size.y, size.x)
        };
        let wide = |t: Ivl, size: f64| Ivl::new(t.lo - PAD * size, t.hi + PAD * size);
        let over = self.cell(wide(x, across), wide(h, along))?;
        self.surface.jet_parts(over, PARTS)?;
        self.surface
            .jet_over_mapped(over, &frame.map(Vec3::to_array))
    }

    /// `S_th` where the rulings' places are in `x`: how the ruling itself changes across the wall.
    /// The rulings run evenly ([`evenly_run`]), so it is the same all along one, and it is read over
    /// the whole height and the whole knot spans that `x` meets, those on both sides of a knot. That
    /// is as sharp as it can be told, as its enclosure is the places' rounding over both widths of the
    /// box: over 1e-4 of the domain it let a foot on an exact extrusion stray by more than the zone.
    fn skew(&self, x: Ivl, frame: &[Vec3; 3]) -> Option<Vec3<Ivl>> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let axis = if self.axis == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let knots = net.knot_vector(axis).knots();
        let (&first, &last) = (knots.first()?, knots.last()?);
        // past an end the net goes on by its end span
        let past = 0.1 * (last - first);
        let below = knots.get(..knots.partition_point(|&k| k < x.lo))?;
        let above = knots.get(knots.partition_point(|&k| k <= x.hi)..)?;
        let lo = below
            .last()
            .copied()
            .unwrap_or_else(|| x.lo.min(first - past));
        let hi = above
            .first()
            .copied()
            .unwrap_or_else(|| x.hi.max(last + past));
        let over = self.cell(Ivl::new(lo, hi), self.along()?)?;
        self.surface.jet_parts(over, PARTS)?;
        self.surface
            .jet_over_mapped(over, &frame.map(Vec3::to_array))
            .map(|j| j.suv)
    }

    /// The jet's partials across the rulings and along them.
    const fn partials(&self, j: &Jet) -> [Vec3<Ivl>; 2] {
        if self.axis == 0 {
            [j.su, j.sv]
        } else {
            [j.sv, j.su]
        }
    }

    /// `h` over its whole domain.
    fn along(&self) -> Option<Ivl> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let d = net.domain();
        let (lo, hi) = (d.min(), d.max());
        Some(if self.axis == 0 {
            Ivl::new(lo.y, hi.y)
        } else {
            Ivl::new(lo.x, hi.x)
        })
    }
}

/// Both supports of a constant ball on a straight spine.
#[derive(Clone, Copy)]
pub(crate) struct Walls<'a> {
    of: [Wall<'a>; 2],
    direction: Vec3,
    radius: f64,
}

/// Both nets must carry the section. Told from the spine, the size and the nets' degrees and rows:
/// whether they do is read about the feet ([`Walls::strays`]).
pub(crate) fn sections(blend: &Blend, ruled: [bool; 2]) -> Option<Walls<'_>> {
    let (Section::Circle, Size::Constant(r), Some(Curve::Line(line))) =
        (blend.section(), blend.size(), blend.spine().single())
    else {
        return None;
    };
    let [a, b] = blend.supports();
    let [ra, rb] = ruled;
    Some(Walls {
        of: [
            Wall::of(a.surface(), ra, line.direction())?,
            Wall::of(b.surface(), rb, line.direction())?,
        ],
        direction: line.direction(),
        radius: r.mm(),
    })
}

fn dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// What a wall does over a box about a foot, seen in a frame with the spine's direction third.
struct Lean {
    /// The normal toward the ball's centre, seen along the spine.
    normal: [Ivl; 2],
    /// At most the normal's part along the spine.
    rise: f64,
    /// At most a ruling's part square to the spine.
    slant: f64,
    /// The partial across the rulings, its part square to them.
    width: Ivl,
    /// At most how fast the normal turns along a ruling, per length ([`twist`]).
    twist: f64,
    /// The curvature across the rulings, toward the ball.
    bend: Ivl,
}

/// How fast the normal turns along a ruling, per length: `II(s, t)`, `s` the ruling's direction and
/// `t` square to it in the wall. With `n = S_t x S_h` that is `n . S_th / |n|^2`, `skew` being `S_th`
/// ([`Wall::skew`]), since a straight ruling has no curvature of its own.
fn twist(across: Vec3<Ivl>, along: Vec3<Ivl>, skew: Vec3<Ivl>) -> Option<Ivl> {
    let n = across.cross(along);
    let size = length(n);
    (size.lo > 0.0).then(|| dot(n, skew) / (size * size))
}

/// [`Lean`] of the wall whose jet in the frame is `j` and whose rulings change by `skew`, `to` the way
/// from the foot to the centre.
fn lean(wall: &Wall<'_>, j: &Jet, skew: Vec3<Ivl>, to: Vec3<Ivl>) -> Option<Lean> {
    let [st, sh] = wall.partials(j);
    let stt = if wall.axis == 0 { j.suu } else { j.svv };
    let n = st.cross(sh);
    let toward = dot(n, to);
    let side = if toward.lo > 0.0 {
        Ivl::from(1.0)
    } else if toward.hi < 0.0 {
        Ivl::from(-1.0)
    } else {
        return None;
    };
    let turn = twist(st, sh, skew)?;
    let (size, long) = (length(n), length(sh));
    let width = size / long;
    // II(S_t, S_t) = width^2 bend + 2 a width turn, a = S_t's part along the ruling
    let own = Ivl::from(2.0) * dot(st, sh) / long * width * turn;
    let out = Lean {
        normal: [side * n.x / size, side * n.y / size],
        rise: (n.z / size).mag(),
        slant: (length(Vec3::new(sh.x, sh.y, Ivl::from(0.0))) / long).mag(),
        width,
        twist: turn.mag(),
        bend: side * (dot(n, stt) / size - own) / (width * width),
    };
    (out.width.lo > 0.0 && out.bend.is_finite() && out.twist.is_finite()).then_some(out)
}

/// How far each foot may stray from its ruling over a run.
struct Strays {
    by: [f64; 2],
    /// Two directions square to the spine, and the spine's.
    frame: [Vec3; 3],
    /// The most the run goes either way along the spine.
    far: f64,
}

impl Walls<'_> {
    /// At most how far each foot strays from the line along the spine through its place at `st`,
    /// while foot `own` is at the heights `rims` of its net and the other foot on its net's domain.
    /// `None` where none is proved within a few of `zone`.
    ///
    /// Let `d` be the spine's direction, `n_k` the wall's normal at foot `k`, toward the centre,
    /// and `x` the velocity of the centre square to `d`, per length of the spine. The centre stays `r` from both walls, so
    /// `n_k . x = -n_k . d`: the normals' rise along `d` over the sine between them bounds
    /// `|x|`. A foot's velocity is `a t + b s`, `s` along the ruling and `t` square to it in the
    /// wall. The normal's change with it, with `bend` across the ruling, `twist` between the two and none
    /// along it, gives
    ///
    /// `a (1 - r bend) - r twist b = (d + x) . t`, `b - r twist a = (d + x) . s`,
    ///
    /// and `|d . t|` is at most the ruling's lean from `d`. Each is enclosed over a box about the
    /// foot that holds the rulings whole, so no height a foot can reach is outside it, however the
    /// heights of the net go up across the wall. Across the rulings it holds the foot all along: at
    /// the most `a` found there the foot does not reach the box's sides before the run ends.
    ///
    /// The run is as long as the centre goes along `d`. With `S` foot `own`'s place that is the
    /// change of `S . d + r n . d`: the first is enclosed over the same box, so a step across the
    /// rulings counts as one along them does, and the second is at most twice the normal's rise.
    ///
    /// An exact extrusion gives the rounding of the enclosures.
    fn strays(&self, st: &Station, own: usize, rims: Ivl, zone: f64) -> Option<Strays> {
        let d = self.direction.normalized()?.as_vec();
        let e = d.any_perp().as_vec();
        let frame = [e, d.cross(e), d];
        let seen = |v: Vec3<Ivl>| {
            let [x, y, z] = frame.map(|f| dot(Vec3::new(f.x.into(), f.y.into(), f.z.into()), v));
            Vec3::new(x, y, z)
        };
        let r = Ivl::from(self.radius);
        let up = |x: f64| Ivl::from(x) + Ivl::from(FRAME);
        let mut far = None;
        let mut read = Vec::with_capacity(2);
        for (k, wall) in self.of.iter().enumerate() {
            let x = *st.proved().get(2 * k + wall.axis)?;
            let h = *st.proved().get(2 * k + 1 - wall.axis)?;
            let whole = if k == own { rims } else { wall.along()? };
            let run = Ivl::new(whole.lo.min(h.lo), whole.hi.max(h.hi));
            let near = wall.jet(x, run, &frame)?;
            let [st_, _] = wall.partials(&near);
            // a box some zones wide, and more where the ball is large
            let across = length(Vec3::new(st_.x, st_.y, Ivl::from(0.0))).lo;
            let room = (4.0 * zone).max(1e-3 * self.radius) / across;
            let about = Ivl::new(x.lo - room, x.hi + room);
            let j = wall.jet(about, run, &frame)?;
            let foot = lift(*st.feet().get(k)?);
            let to = seen(lift(st.centre()) - foot);
            let skew = wall.skew(about, &frame)?;
            let lean = lean(wall, &j, skew, to)?;
            if k == own {
                let goes = (j.p.z - seen(foot).z).mag();
                let turns = Ivl::from(2.0) * (r * up(lean.rise) + Ivl::from(st.bound()));
                // and what the frame's third direction is off the spine's
                let long = (Ivl::from(goes) + turns) * Ivl::from(1.0 + 1e-9);
                far = Some(long.hi).filter(|f| f.is_finite());
            }
            read.push((lean, room));
        }
        let far = far?;
        let [(a, ra), (b, rb)] = read.as_slice() else {
            return None;
        };
        let ([ax, ay], [bx, by]) = (a.normal, b.normal);
        let sine = (ax * by - ay * bx).mig();
        if sine <= 0.0 {
            return None;
        }
        let drift = (up(a.rise) + up(b.rise)) / Ivl::from(sine);
        let stray = |l: &Lean, room: f64| -> Option<f64> {
            let one = Ivl::from(1.0);
            let turn = r * Ivl::from(l.twist);
            let stiff = one - r * l.bend - turn * turn;
            if stiff.lo.is_nan() || stiff.lo <= 0.0 {
                return None;
            }
            let t = (drift + up(l.slant) + turn * (one + drift)) / Ivl::from(stiff.lo);
            let s = one + drift + turn * t;
            let far = Ivl::from(far);
            let across = far * t / Ivl::from(l.width.lo);
            let by = far * (t + s * up(l.slant));
            (across.hi <= room && by.hi.is_finite()).then_some(by.hi)
        };
        Some(Strays {
            by: [stray(a, *ra)?, stray(b, *rb)?],
            frame,
            far,
        })
    }
}

fn lift(p: Point3) -> Vec3<Ivl> {
    Vec3::from_array(p.to_vec().to_array().map(Ivl::from))
}

/// One smooth upright of a rectangular wall in parameter space, which the run's foot on the wall
/// does not cross.
pub(crate) struct Division {
    pub(crate) edge: EdgeId,
    /// The way into the face in its parameters, where the foot lies along the division all the
    /// run long. Used only to ask the region about the other parameter, never to move a station.
    pub(crate) inward: Option<Vec2>,
}

/// A whole rectangular patch in parameter space.
struct Rectangle {
    sides: [(EdgeId, f64); 2],
    rims: [f64; 2],
}

/// Whether the wall's parameters are those of `face`: its own net, run on or not, or one equal to
/// it. Nets that are not the same in memory are compared up to [`COMPARED`] poles, each [`BLOCK`] of
/// them paid for before; larger ones are taken to differ.
fn own_parameters(face: Face<'_>, wall: &Wall<'_>, pay: Pay<'_>) -> Result<bool, TraceError> {
    let Surface::Nurbs(net) = wall.surface else {
        return Ok(false);
    };
    let own: &NurbsSurface<3> = match face.surface() {
        Surface::Nurbs(own) if wall.ruled || Arc::ptr_eq(own, net) => return Ok(true),
        Surface::Nurbs(own) => own,
        Surface::Procedural(p) => match p.exact_net() {
            Some(own) => own,
            None => return Ok(false),
        },
        _ => return Ok(false),
    };
    let size = |n: &NurbsSurface<3>| (n.points().nrows(), n.points().ncols());
    let (rows, cols) = size(net);
    let poles = rows.saturating_mul(cols);
    if size(own) != (rows, cols) || poles > COMPARED {
        return Ok(false);
    }
    for _ in 0..poles.div_ceil(BLOCK) {
        pay()?;
    }
    Ok(own == &**net)
}

/// The line `(axis, value)` that `edge`'s trim on `face` is; `None` where it is none, where the face
/// uses the edge twice, or where the trim has more than [`BLOCK`] poles. The uses are looked through
/// by the block, each paid for before, and so is the trim.
fn trim(face: Face<'_>, edge: EdgeId, pay: Pay<'_>) -> Result<Option<(usize, f64)>, TraceError> {
    let mut found = None;
    for (i, u) in face.uses().enumerate() {
        if i % BLOCK == 0 {
            pay()?;
        }
        if u.edge().id() == edge && found.replace(u).is_some() {
            return Ok(None);
        }
    }
    let Some(UseGeom::Pcurve { curve, .. }) = found.map(Use::geom) else {
        return Ok(None);
    };
    if matches!(curve, Curve2::Nurbs(n) if n.points().len() > BLOCK) {
        return Ok(None);
    }
    pay()?;
    Ok(iso::iso_of(curve))
}

/// Only a whole rectangular patch of four uses: no holes, partial divider or oblique trim whose
/// crossing could be changed by reading the region towards the middle of the profile. All that
/// grows with the net or its trims is paid for by `pay` before it is read, or not read.
fn rectangle(f: Face<'_>, wall: &Wall<'_>, pay: Pay<'_>) -> Result<Option<Rectangle>, TraceError> {
    let mut sides = Vec::new();
    let mut rims = Vec::new();
    for u in f.uses() {
        let e = u.edge().id();
        let Some((held, at)) = trim(f, e, pay)? else {
            return Ok(None);
        };
        if held == wall.axis {
            sides.push((e, at));
        } else {
            rims.push(at);
        }
    }
    let (&[a, b], &[lo, hi]) = (sides.as_slice(), rims.as_slice()) else {
        return Ok(None);
    };
    let whole = a.1 != b.1
        && lo != hi
        && f.record().is_bounded_region() == Some(true)
        && own_parameters(f, wall, pay)?;
    Ok(whole.then_some(Rectangle {
        sides: [a, b],
        rims: [lo.min(hi), lo.max(hi)],
    }))
}

/// The straight, smooth divisions of the wall `k` that the foot at `st` cannot leave by, over all
/// the heights of its face, of those within [`NEAR`] zones of it there. Sharp edges and the two rims
/// keep the usual crossing tests, and so does every division farther off or where that is not proved.
/// A foot with none near it is told from the edges alone, before any trim or net is read.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn divisions(
    body: &Brep,
    face: FaceId,
    walls: &Walls<'_>,
    k: usize,
    st: &Station,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Division>, TraceError> {
    stop.check()?;
    budget.charge(1)?;
    let mut out = Vec::new();
    let (Some(wall), Some(own)) = (walls.of.get(k), body.face(face)) else {
        return Ok(out);
    };
    if own.loops().len() != 1 || own.uses().take(5).count() != 4 {
        return Ok(out);
    }
    let zone = body.resolution().zone().mm();
    let upright = |edge: EdgeId| match body.edge(edge)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        } => {
            // one that leans more is no ruling, a rim at whose end the foot stands among them
            let (l, d) = (line.direction(), walls.direction);
            (l.dot(d).abs() > 0.5 * l.length() * d.length()).then_some(line)
        }
        _ => None,
    };
    let near = |line: &Line| apart(st, k, line).is_some_and(|gap| gap.lo <= NEAR * zone);
    if !own.uses().any(|u| upright(u.edge().id()).is_some_and(near)) {
        return Ok(out);
    }
    let mut pay = || {
        stop.check()?;
        Ok(budget.charge(1)?)
    };
    let Some(patch) = rectangle(own, wall, &mut pay)? else {
        return Ok(out);
    };
    for w in &walls.of {
        let Surface::Nurbs(net) = w.surface else {
            return Ok(out);
        };
        if !evenly_run(net, w.axis, &mut pay)? {
            return Ok(out);
        }
    }
    let rims = Ivl::new(patch.rims[0], patch.rims[1]);
    // both walls about the foot and over the run
    budget.charge(6 * PARTS as u64)?;
    let Some(strays) = walls.strays(st, k, rims, zone) else {
        return Ok(out);
    };
    for (i, (edge, at)) in patch.sides.into_iter().enumerate() {
        let Some(line) = upright(edge).filter(|line| near(line)) else {
            continue;
        };
        let Some(keeps) = strays.keeps(st, k, line, zone) else {
            continue;
        };
        let Some(other) = body
            .edge(edge)
            .and_then(|e| e.fins().find(|f| f.face != face))
            .and_then(|fin| body.face(fin.face))
        else {
            continue;
        };
        let turned =
            turns(&strays, wall, (at, rims)).zip(turns_beyond(&strays, other, edge, budget, stop)?);
        // the middle's smoothness test applies all along this edge only when both walls keep their
        // normals along it: a crease that opens by the angle `t` moves a foot by `r t`
        let level = |(a, b): (f64, f64)| {
            (Ivl::from(walls.radius) * (Ivl::from(a) + Ivl::from(b))).hi <= zone
        };
        if !turned.is_some_and(level) {
            continue;
        }
        match crate::sides(body, edge, walls.radius, budget, stop) {
            Err(TraceError::Smooth { .. }) => {}
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            _ => continue,
        }
        let inward = match keeps {
            Keeps::Beside => None,
            Keeps::On => {
                // Halfway across the patch, strictly between this side and its opposite.
                let opposite = patch.sides.get(1 - i).map_or(at, |s| s.1);
                let by = (opposite - at) * 0.5;
                let near = (st.proved().get(2 * k + wall.axis))
                    .is_some_and(|x| (*x - Ivl::from(at)).mag() < by.abs());
                if !near {
                    continue;
                }
                Some(if wall.axis == 0 {
                    Vec2::new(by, 0.0)
                } else {
                    Vec2::new(0.0, by)
                })
            }
        };
        out.push(Division { edge, inward });
    }
    Ok(out)
}

/// How far foot `k` of `st` is from `line`, `|(p - o) x l| / |l|`.
fn apart(st: &Station, k: usize, line: &Line) -> Option<Ivl> {
    let l = Vec3::from_array(line.direction().to_array().map(Ivl::from));
    Some(length((lift(*st.feet().get(k)?) - lift(line.origin())).cross(l)) / length(l))
}

/// Where a foot is from a division over the whole run.
enum Keeps {
    /// Within the body's zone, the most that counts as on the boundary, as in the trace's grazing
    /// test.
    On,
    /// Clear of it, on one side.
    Beside,
}

impl Strays {
    /// Where foot `k` stays from the division along `line`, `None` where neither is proved.
    /// Along the run the distance ([`apart`]) changes by no more than the foot strays and the line
    /// leans from the spine.
    fn keeps(&self, st: &Station, k: usize, line: &Line, zone: f64) -> Option<Keeps> {
        let l = Vec3::from_array(line.direction().to_array().map(Ivl::from));
        let [_, _, d] = self
            .frame
            .map(|f| Vec3::from_array(f.to_array().map(Ivl::from)));
        let gap = apart(st, k, line)?;
        let leans = length(d.cross(l)) / length(l) + Ivl::from(FRAME);
        let off = Ivl::from(self.by.get(k).copied()?)
            + Ivl::from(self.far) * leans
            + Ivl::from(st.bound());
        if (gap + off).hi <= zone {
            Some(Keeps::On)
        } else if gap.lo > off.hi {
            Some(Keeps::Beside)
        } else {
            None
        }
    }
}

/// At most how far the wall's normal turns along its ruling at `at`, over `h`.
fn turns(strays: &Strays, wall: &Wall<'_>, (at, h): (f64, Ivl)) -> Option<f64> {
    let j = wall.jet(Ivl::from(at), h, &strays.frame)?;
    let [st, sh] = wall.partials(&j);
    let over = length(sh) * (Ivl::from(h.hi) - Ivl::from(h.lo));
    let skew = wall.skew(Ivl::from(at), &strays.frame)?;
    let by = (twist(st, sh, skew)? * over).mag();
    by.is_finite().then_some(by)
}

/// [`turns`] of the wall `other` across `edge`, which must run along a ruling of it too.
fn turns_beyond(
    strays: &Strays,
    other: Face<'_>,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Surface::Nurbs(net) = other.surface() else {
        return Ok(None);
    };
    let [_, _, spine] = strays.frame;
    let Some(axis) = held(net, spine) else {
        return Ok(None);
    };
    let mut pay = || {
        stop.check()?;
        Ok(budget.charge(1)?)
    };
    let Some((_, at)) = trim(other, edge, &mut pay)?.filter(|p| p.0 == axis) else {
        return Ok(None);
    };
    if !evenly_run(net, axis, &mut pay)? {
        return Ok(None);
    }
    budget.charge(4 * PARTS as u64)?;
    let wall = Wall {
        surface: other.surface(),
        ruled: false,
        axis,
    };
    Ok(wall.along().and_then(|h| turns(strays, &wall, (at, h))))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::Line2;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;
    use scx_planar::{Region, Segment};
    use scx_stitch::{Want, stitch};
    use scx_surface::blend::{Side, Support};

    use super::*;

    /// The end rulings alone cannot distinguish these patches. Change only the
    /// interior control pair of the rational quadratic, or its second weight.
    fn patch(tip: [f64; 3], weight: f64, transpose: bool) -> Surface {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (p, q, r, s, t) = (
            [0., 0., 0.],
            [0., 0., 10.],
            [1., 1., 0.],
            [2., 0., 0.],
            [2., 0., 10.],
        );
        let (a, b, rows, cols, points, w) = if transpose {
            (
                v,
                u,
                2,
                3,
                vec![p, r, s, q, tip, t],
                vec![1., 0.8, 1., 1., weight, 1.],
            )
        } else {
            (
                u,
                v,
                3,
                2,
                vec![p, q, r, tip, s, t],
                vec![1., 1., 0.8, weight, 1., 1.],
            )
        };
        let net = NurbsSurface::new(
            a,
            b,
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, w).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// A ball of 0.3 rolled along Z on the arch of [`patch`], at its top, and against the extruded
    /// wall `x = 1.3`, all of it moved by `far` along X.
    fn between(tip: [f64; 3], transpose: bool, far: f64) -> Blend {
        let arch = patch(tip, 0.8, transpose);
        let Surface::Nurbs(n) = &arch else {
            unreachable!()
        };
        let points = n.points();
        let moved = (0..points.nrows())
            .flat_map(|i| (0..points.ncols()).map(move |j| (i, j)))
            .map(|(i, j)| points.get(i, j).map(|p| [p[0] + far, p[1], p[2]]).unwrap())
            .collect();
        let arch = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            Net::new(points.nrows(), points.ncols(), moved).unwrap(),
            n.weights().cloned(),
        )
        .unwrap();
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let x = far + 1.3;
        let wall = vec![[x, -1., 0.], [x, -1., 10.], [x, 3., 0.], [x, 3., 10.]];
        let wall = Net::new(2, 2, wall).unwrap();
        let wall = NurbsSurface::new(line(), line(), wall, None).unwrap();
        let support = |net, side, at: [f64; 2], way: [f64; 2]| {
            let rail = Line2::new(at.into(), Vec2::new(way[0], way[1])).unwrap();
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(net))),
                side,
                Curve2::Line(rail),
            )
        };
        let arch = if transpose {
            support(arch, Side::Front, [0.0, 0.5], [0.1, 0.0])
        } else {
            support(arch, Side::Back, [0.5, 0.0], [0.0, 0.1])
        };
        let wall = support(wall, Side::Back, [0.45, 0.0], [0.0, 0.1]);
        let spine = Line::new(Point3::new(far + 1.0, 0.75, 0.0), Vec3::Z).unwrap();
        let size = Size::Constant(Length::from_mm(0.3));
        Blend::new([arch, wall], Curve::Line(spine), size, Section::Circle).unwrap()
    }

    const ZONE: f64 = 1e-5;

    /// How far the foot on the arch is told to stray over the walls' height, and how far it does,
    /// from its first and last stations.
    fn told_and_true(blend: &Blend) -> (Option<f64>, Option<f64>) {
        let walls = sections(blend, [false; 2]).unwrap();
        let at = |t: f64| {
            let seed = blend.supports().each_ref().map(|s| s.rail().point(t));
            blend.station_from(t, seed).ok()
        };
        let Some(a) = at(0.0) else {
            return (None, None);
        };
        let told = walls
            .strays(&a, 0, Ivl::new(0.0, 1.0), ZONE)
            .map(|s| s.by[0]);
        let moved = at(10.0).map(|b| {
            let [p, q] = [a.feet()[0], b.feet()[0]];
            scx_num::fmath::hypot(p.x - q.x, p.y - q.y)
        });
        (told, moved)
    }

    #[test]
    fn a_foot_strays_no_farther_than_it_is_told() {
        for transpose in [false, true] {
            // an extrusion, its rulings of one length and of two, the second no crossing's reason
            for tip in [[1., 1., 10.], [1., 1., 9.]] {
                let (told, moved) = told_and_true(&between(tip, transpose, 0.0));
                assert!(told.unwrap() < 1e-3 * ZONE, "{tip:?}: {told:?}");
                assert!(
                    moved.unwrap() <= told.unwrap(),
                    "{tip:?}: {moved:?} {told:?}"
                );
            }
            // only the arch's middle ruling leans, both its end ones are upright: its top rises by
            // 0.8 / 1.8 of that
            for lean in [1e-9, 1e-7, 3e-6, 3e-5, 1e-3] {
                let blend = between([1., 1. + lean, 10.], transpose, 0.0);
                let (told, moved) = told_and_true(&blend);
                let (moved, rise) = (moved.unwrap(), lean * 0.8 / 1.8);
                assert!(
                    (moved - rise).abs() < 1e-2 * rise + 1e-12,
                    "{lean}: {moved}"
                );
                assert!(
                    told.is_none_or(|by| by >= moved),
                    "{lean}: {told:?} {moved}"
                );
                if rise < 0.2 * ZONE {
                    assert!(told.unwrap() < 5.0 * rise + 1e-3 * ZONE, "{lean}: {told:?}");
                }
            }
        }
    }

    /// 2^33 mm out a coordinate rounds by up to 1e-6 mm, but Y keeps every digit there: the lean is
    /// the same, and no place far out may excuse it.
    #[test]
    fn a_lean_is_no_rounding_however_far_out_the_wall_stands() {
        for far in [0.0, 1e3, 1e6, 8_589_934_592.0] {
            for transpose in [false, true] {
                let (told, _) = told_and_true(&between([1., 1. + 3e-5, 10.], transpose, far));
                assert!(told.is_none_or(|by| by > ZONE), "{far}: {told:?}");
            }
        }
        // and a wall that does not lean is still told where the digits allow it
        let (told, _) = told_and_true(&between([1., 1., 10.], false, 1e3));
        assert!(told.unwrap() < 0.1 * ZONE, "{told:?}");
    }

    /// The weights are paid for by the block, a net that differs in its last pair in full, and a
    /// stop inside the row is seen.
    #[test]
    fn a_long_row_of_weights_is_paid_and_stopped() {
        let n = 1000;
        let mut knots = vec![0.0];
        knots.extend((0..n).map(f64::from));
        knots.push(f64::from(n - 1));
        let points = [0.0, 10.0].map(|z| (0..n).map(move |i| [f64::from(i), 0.0, z]));
        let points: Vec<_> = points.into_iter().flatten().collect();
        let row = points.len() / 2;
        let mut w = vec![1.0; 2 * row];
        w[2 * row - 1] = 1.5;
        let net = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, knots).unwrap(),
            Net::new(2, row, points).unwrap(),
            Some(Net::new(2, row, w).unwrap()),
        )
        .unwrap();
        assert_eq!(held(&net, Vec3::Z), Some(1));
        let blocks = row.div_ceil(BLOCK) as u64;
        let read = |grant: u64, stop_after: u64| {
            let (mut budget, stop, mut paid) = (Budget::new(grant), Stop::new(), 0);
            let read = evenly_run(&net, 1, || {
                if paid == stop_after {
                    stop.set();
                }
                paid += 1;
                stop.check()?;
                Ok(budget.charge(1)?)
            });
            (read, paid)
        };
        assert!(matches!(read(blocks, u64::MAX), (Ok(false), p) if p == blocks));
        let short = read(blocks - 1, u64::MAX);
        assert!(matches!(short, (Err(TraceError::Exhausted(_)), _)));
        assert!(matches!(read(blocks, 3), (Err(TraceError::Stopped), 4)));
    }

    /// The ball of [`between`] and a wall `x = 1.3` that ends smoothly a tenth of a thousandth
    /// beside the foot, where the next one goes on; or else at `y = 3`, with no next
    /// one. The wall is a net of `spans` across its rulings, its trims splines of `poles` poles.
    fn walled(near: bool, spans: usize, poles: usize) -> (Brep, FaceId, Blend) {
        let doc = Document::default();
        let sheet = |from: f64, to: f64, spans: usize| {
            let at = |i: usize| from + (to - from) * i as f64 / spans as f64;
            let mut u: Vec<f64> = (0..=spans).map(|i| i as f64 / spans as f64).collect();
            u.insert(0, 0.0);
            u.push(1.0);
            let points = (0..=spans).flat_map(|i| [0.0, 10.0].map(|z| [1.3, at(i), z]));
            let net = NurbsSurface::new(
                KnotVector::new(1, u).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(spans + 1, 2, points.collect()).unwrap(),
                None,
            );
            scx_make::nurbs_sheet(net.unwrap(), None, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        // the arch's top, and the radius
        let foot = 0.8 / 1.8 + 0.3;
        let end = if near { foot + 1e-4 } else { 3.0 };
        let mut body = sheet(-1.0, end, spans);
        if near {
            let sheets = [&body, &sheet(end, 3.0, 1)];
            body = stitch(&sheets, Want::Sheets, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .done
                .body;
        }
        let face = body
            .faces()
            .find(|f| f.uses().any(|u| u.start().point().y < 0.0))
            .unwrap()
            .id();
        let mut draft = body.edit();
        draft
            .edit_face(face, |f| {
                for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                        panic!("a side of the sheet is a point");
                    };
                    let part = |i: usize| i as f64 / (poles - 1) as f64;
                    let long = interval.max() - interval.min();
                    let t: Vec<f64> = (0..poles)
                        .map(|i| interval.min() + long * part(i))
                        .collect();
                    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
                    let points = (0..poles).map(|i| {
                        let way = |a: f64, b: f64| a + (b - a) * part(i);
                        [way(a.x, b.x), way(a.y, b.y)]
                    });
                    let mut knots = vec![t[0]];
                    knots.extend(&t);
                    knots.push(t[poles - 1]);
                    let knots = KnotVector::new(1, knots).unwrap();
                    let line = NurbsCurve::new(knots, points.collect(), None).unwrap();
                    *curve = Curve2::Nurbs(Arc::new(line));
                }
            })
            .unwrap();
        // an extrusion's edges are lines, the sheets' own are their nets' sides
        for e in body.edges() {
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!("an edge of the sheet is a point");
            };
            let (p, q) = (e.start().point(), e.end().point());
            let way = (q - p) * (1.0 / interval.length());
            let line = Line::new(p - way * interval.min(), way).unwrap();
            draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: *interval,
            };
        }
        let body = draft.finish(&doc).unwrap().0;
        let own = body.face(face).unwrap().surface().clone();
        let ball = between([1., 1., 10.], false, 0.0);
        let at = Line2::new(
            [(1.0 + foot) / (1.0 + end), 0.0].into(),
            Vec2::new(0.0, 0.1),
        )
        .unwrap();
        let wall = Support::new(Arc::new(own), Side::Back, Curve2::Line(at));
        let spine = ball.spine().single().unwrap().clone();
        let [arch, _] = ball.supports();
        let ball = Blend::new(
            [arch.clone(), wall],
            spine,
            ball.size().clone(),
            Section::Circle,
        );
        (body, face, ball.unwrap())
    }

    /// What [`divisions`] finds beside the wall's foot in `grant` units, and what it used.
    fn asked(
        (body, face, ball): &(Brep, FaceId, Blend),
        grant: u64,
        stopped: bool,
    ) -> (Result<usize, TraceError>, u64) {
        let walls = sections(ball, [false; 2]).unwrap();
        let seed = ball.supports().each_ref().map(|s| s.rail().point(0.0));
        let st = ball.station_from(0.0, seed).unwrap();
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        if stopped {
            stop.set();
        }
        let found = divisions(body, *face, &walls, 1, &st, &mut budget, &stop);
        (found.map(|d| d.len()), budget.used())
    }

    /// No trim is read for a foot with no division near it, and near one a trim of many poles is not
    /// either: the ordinary crossing tests stay. A stop and a grant that is short end the call.
    #[test]
    fn a_trim_is_read_near_a_division_alone_and_paid_for() {
        for poles in [8, 8192] {
            let far = walled(false, 1, poles);
            let straight = |s: &EdgeShape| {
                matches!(
                    s,
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            };
            assert!(far.0.edges().all(|e| straight(e.shape())));
            assert!(matches!(asked(&far, 1, false), (Ok(0), 1)), "{poles}");
            assert!(matches!(
                asked(&far, 0, false).0,
                Err(TraceError::Exhausted(_))
            ));
            assert!(matches!(asked(&far, 1, true).0, Err(TraceError::Stopped)));
        }
        for (poles, read) in [(8, true), (BLOCK, true), (BLOCK + 1, false), (8192, false)] {
            let near = walled(true, 1, poles);
            let (found, used) = asked(&near, u64::MAX, false);
            assert_eq!(found.unwrap(), usize::from(read), "{poles}");
            assert!(read || used <= 3, "{poles}: {used}");
            assert!(matches!(asked(&near, used, false), (Ok(_), u) if u == used));
            for grant in 0..used {
                let short = asked(&near, grant, false).0;
                assert!(
                    matches!(short, Err(TraceError::Exhausted(_))),
                    "{poles} {grant}"
                );
            }
            assert!(matches!(
                asked(&near, used, true).0,
                Err(TraceError::Stopped)
            ));
        }
    }

    /// Near a division a wall is read about the foot, however many spans it has across.
    #[test]
    fn a_wall_of_many_spans_is_read_about_the_foot() {
        let used = [1, 64, 4096].map(|spans| {
            let (found, used) = asked(&walled(true, spans, 2), u64::MAX, false);
            assert_eq!(found.unwrap(), 1, "{spans}");
            used
        });
        // more only by the searches of the knots
        assert!(used.iter().all(|u| *u < 2 * used[0]), "{used:?}");
    }

    /// The uses of a face are looked through by the block, and a net equal to the wall's is compared
    /// by the block, up to [`COMPARED`] poles.
    #[test]
    fn uses_and_nets_are_paid_for_by_the_block() {
        let paid = |grant: usize, stop_at: usize, read: &mut dyn FnMut(Pay<'_>) -> Ends| {
            let mut paid = 0;
            let out = read(&mut || {
                if paid == stop_at {
                    return Err(TraceError::Stopped);
                }
                if paid == grant {
                    return Err(Budget::new(0).charge(1).unwrap_err().into());
                }
                paid += 1;
                Ok(())
            });
            (out, paid)
        };
        let doc = Document::default();
        let n = 3 * BLOCK;
        let corner = |i: usize| {
            let (s, c) = scx_num::fmath::sin_cos(core::f64::consts::TAU * i as f64 / n as f64);
            Point2::new(50.0 * c, 50.0 * s)
        };
        let sides = (0..n).map(|i| Segment::Line {
            start: corner(i),
            end: corner((i + 1) % n),
        });
        let base = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let post = scx_make::extrude(&base, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
        let post = post.unwrap().body;
        let cap = post.faces().find(|f| f.uses().count() == n).unwrap();
        let edge = cap.uses().next().unwrap().edge().id();
        let mut search = |pay: Pay<'_>| trim(cap, edge, pay).map(|_| ());
        let (whole, blocks) = paid(usize::MAX, usize::MAX, &mut search);
        assert!(whole.is_ok() && (3..=4).contains(&blocks), "{blocks}");
        assert!(matches!(
            paid(2, usize::MAX, &mut search),
            (Err(TraceError::Exhausted(_)), 2)
        ));
        assert!(matches!(
            paid(9, 1, &mut search),
            (Err(TraceError::Stopped), 1)
        ));

        for (spans, same) in [(1023, true), (2047, true), (2048, false)] {
            let (body, face, ball) = walled(false, spans, 2);
            let face = body.face(face).unwrap();
            let Surface::Nurbs(net) = ball.supports()[1].surface() else {
                unreachable!()
            };
            // the face's own net is read by its place in memory
            let copy = Surface::Nurbs(Arc::new((**net).clone()));
            let read = if same {
                (2 * (spans + 1)).div_ceil(BLOCK)
            } else {
                0
            };
            for (surface, blocks, same) in
                [(ball.supports()[1].surface(), 0, true), (&copy, read, same)]
            {
                let wall = Wall::of(surface, false, Vec3::Z).unwrap();
                let mut told = None;
                let mut compare =
                    |pay: Pay<'_>| own_parameters(face, &wall, pay).map(|x| told = Some(x));
                assert_eq!(
                    paid(usize::MAX, usize::MAX, &mut compare).1,
                    blocks,
                    "{spans}"
                );
                if blocks > 0 {
                    let short = paid(blocks - 1, usize::MAX, &mut compare);
                    assert!(matches!(short, (Err(TraceError::Exhausted(_)), _)));
                    let stopped = paid(blocks, 3, &mut compare);
                    assert!(matches!(stopped, (Err(TraceError::Stopped), 3)));
                }
                assert_eq!(told, Some(same), "{spans}");
            }
        }
    }

    type Ends = Result<(), TraceError>;

    /// A wall whose net goes up a thousand times as fast across its rulings as the foot moves across
    /// them: a foot that is moved there by the arch's lean ends at another height of the net than the
    /// centre's travel over the ruling's rise. The ends of the run and both feet are within what is
    /// told, the run measured from either wall.
    #[test]
    fn a_step_across_the_rulings_counts_into_the_height() {
        for lean in [0.0, 1e-6, 1e-5, 1e-4] {
            let ball = between([1., 1. + lean, 10.], false, 0.0);
            let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = [-1.0, 3.0].map(|y| {
                let low = 1000.0 * (y - 0.75) - 5.0;
                [[1.3, y, low], [1.3, y, low + 20.0]]
            });
            let net = Net::new(2, 2, points.concat()).unwrap();
            let net = NurbsSurface::new(line(), line(), net, None).unwrap();
            let rail = Line2::new([0.4375, 0.25].into(), Vec2::new(0.0, 0.05)).unwrap();
            let net = Arc::new(Surface::Nurbs(Arc::new(net)));
            let wall = Support::new(net, Side::Back, Curve2::Line(rail));
            let spine = ball.spine().single().unwrap().clone();
            let supports = [ball.supports()[0].clone(), wall];
            let ball = Blend::new(supports, spine, ball.size().clone(), Section::Circle).unwrap();
            let walls = sections(&ball, [false; 2]).unwrap();
            let [a, b] = [0.0, 10.0].map(|t| {
                let seed = ball.supports().each_ref().map(|s| s.rail().point(t));
                ball.station_from(t, seed).unwrap()
            });
            // the height of the foot in the net is the shear's part less than the ruling's
            let rise = 0.5 * (b.proved()[3].lo + b.proved()[3].hi)
                - 0.5 * (a.proved()[3].lo + a.proved()[3].hi);
            let moved = [0, 1].map(|k| {
                let [p, q] = [a.feet()[k], b.feet()[k]];
                scx_num::fmath::hypot(p.x - q.x, p.y - q.y)
            });
            assert!((rise - (0.5 - 50.0 * (b.feet()[1].y - a.feet()[1].y))).abs() < 1e-6);
            for own in [0, 1] {
                let told = walls.strays(&a, own, Ivl::new(0.0, 1.0), ZONE).unwrap();
                assert!(told.far >= (b.centre() - a.centre()).z, "{lean} {own}");
                for (told, moved) in told.by.into_iter().zip(moved) {
                    assert!(moved <= told, "{lean} {own}: {moved} {told}");
                    assert!(
                        told < 10.0 * moved + 0.1 * ZONE,
                        "{lean} {own}: {moved} {told}"
                    );
                }
            }
        }
    }
}
