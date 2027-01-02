// Written for solidcorex. Apache-2.0.
//! A blend along the edge a slanted plane leaves on a cylinder or cone, ending at both sides of
//! a flat end face its band has swallowed the sharp rim of (row `PF7156`).
//!
//! A cone's flat top `F` is partly cut away by a slanted plane `S`. The picked rim `S`/wall ends
//! at two corners on `F`, where the crease `S`/`F` and `F`'s own rim run on. The body is the one
//! the band along the **whole** ellipse `S`/wall gives, cut by `F`'s plane; where the crease is
//! picked too, its own band is taken as well. While `F`'s rim survives, each corner is built by
//! itself (the turn, or the end on `F`). Once the band's foot on the wall lies below `F` all the
//! way round, that rim is gone and the band is one ring: no corner has an end to find, so this
//! route builds the ring.
//!
//! **Decided before the blend** ([`ahead`]), from closed forms. With heights measured from `F`
//! along its outward normal, the wall's radius `R - k z`, `S` at height `h` on the axis and
//! falling by `t`, the ball's radius `b`, `a = sqrt(1 + k^2)`, `q = sqrt(1 + t^2)`,
//! `H = h - b q` and `A = R - b a - k H`, the centre's distance from the axis at the azimuth of
//! sine `u` (1 where `S` is lowest) is `A / (1 - t k u)`, and the wall's foot is at
//! `H - t A u / (1 - t k u) + b k / a`. Its derivative in `u` is `-t A / (1 - t k u)^2`, so while
//! `A > 0` and `|t k| < 1` it is highest at `u = -1`. That height is enclosed by intervals, the
//! surfaces' places widened by the approximation tolerance and by how far the wall's axis wanders
//! from `F`'s normal over the height the route builds in (more than the tolerance: not taken). The
//! axis is read where it meets `F` ([`wall_of`]), wherever along it the wall's frame stands; the ring is built only where the
//! whole enclosure lies below `F` by more than that tolerance. A straddling enclosure, the exact
//! tangency among them, keeps the corners' own path.
//!
//! **A chamfer** rolls no ball: its feet stand the asked distance `d` from the edge along each
//! face, in the plane square to it. The edge stands `B / (1 - t k u)` from the axis, `B = R - k h`,
//! and at `u = -1` and `u = 1` that plane holds the axis, so the sections are the wall's own
//! ruling and `S`'s line of fall. The wall's foot at `u = -1` is at `h + t B / (1 + t k) - d / a`,
//! the foot on `S` at `u = 1` comes in by `d / q`. The first is what decides: were a foot between
//! higher, the ring's cut by `F` would leave a piece of `F`'s rim, and the body is the same one.
//! On `S` the edge is an ellipse whose sharpest bend is `B / q`, at `u = 1` and `u = -1`: from that
//! distance on its sections cross each other, and the ring is not taken.
//!
//! **Built** ([`ring`]): the wall and `S` run on over `F` until they close (a cap joined on, its
//! seam where the wall's is), the crease's old ends taken off the rim ([`one_rim`]: beside the
//! wall's seam they left a link the rail does not meet the seam on), the whole rim blended, and
//! what lies above `F`'s plane taken away; where the crease is picked, then the sliver past its
//! own band.
//!
//! **`F`'s own rim picked too**, by a chamfer (row `PF8677`; the tangent chain takes it along where
//! it leaves the corners within ten degrees): its band is the chord from `d` in along `F` to `d`
//! down the wall, a cone about the wall's axis, exact on both faces. Each band run on past its
//! corners, what is left is under all of them: at a corner between two of them on the wall that is
//! their mitre, and past it the band run on lies outside the other. So [`ring`] is cut by that cone
//! last ([`WholeRim::own_band`]). The whole of the rim is picked or none of it, and `d` is less than
//! its radius: the chord's foot on `F` does not reach the axis. A round's corners are the ball's,
//! not the bands' mitres: such picks keep the corners' own path. The cone's tool runs on past both
//! feet, deeper than the prism and beside the wall: a face of the same solid that may stand in it is
//! refused by name before anything is built ([`WholeRim::beside`]).
//!
//! **One solid.** Where all else in the body stands clear of the prism and of the cone's tool, the
//! ring is built on the body as it is. Where another solid stands in their way ([`WholeRim::clear`]),
//! the ring is built on the picked post's own solid ([`stock_of`]: with the solids it shares a face,
//! an edge or a vertex with); the body's others are set aside first and joined back as they were, so
//! no tool takes from them. Solids alone can be set aside so. With a wire, a vertex in space or a
//! sheet in the body too ([`loose`]), or in the way itself, the picks are refused by name; where
//! `F`'s own rim is not picked and it is a face that stands in the way, they keep the corners' own
//! path.
//!
//! **The largest size.** The band's foot on `S` is the centre's ellipse moved along `S`'s
//! normal. `S` is used up where that ellipse no longer reaches past the crease (past the
//! crease's own foot on `S` where it is picked), or where it closes to a point (a round's `A = 0`),
//! whichever comes first ([`WholeRim::largest`]). A larger size is refused, naming that one less
//! the fit margin, or no size where the blend does not build it. A trace or a Boolean that refuses
//! below it keeps its own cause, but a trace that reads the ball as too large there is refused as
//! [`KeepError::Planes`], with no size.
//!
//! **Which asks.** The rim's edges may come in several asks of one size. A setback, a turn's or a
//! corner's style asked at the two corners says how they are built, and the ring has none: such a
//! blend keeps the corners' own path.
//!
//! **Left to the other paths:** an end where `F`'s rim continues the picked edge within the
//! pin's fillet tangency and the crease is not picked (the square end of
//! [`crate::EndKind::AtSmooth`]), at every size; a wall that is not a cylinder or cone about `F`'s
//! normal; any other face of the same solid reaching into the prism.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Operand, Origin, RegionId,
    VertexId,
};
use scx_curve::Curve;
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::Size;
use crate::balance::{nested, nested_blend, noted, route, swept};
use crate::flat::line_of;
use crate::insert::{FitSite, blend_step, reported};
use crate::keep_features::{KeepError, carry_made, operand_origins};
use crate::plan::{Bend, Character, character, continues_at};
use crate::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerChoice, InsertError, MadeBlend, MadeFace,
    PlanError, TraceError, TurnChoice,
};

/// How far the prism reaches past what it takes, as a share of that part's own extent.
const PAST: f64 = 0.5;

/// A plane face's point and outward normal.
#[derive(Debug, Clone, Copy)]
struct Flat {
    at: Point3,
    out: Vec3,
}

/// The rim, its faces and their closed form (module docs).
#[derive(Debug, Clone)]
pub(crate) struct WholeRim {
    /// The flat end face `F`.
    end: FaceId,
    /// The slanted plane face `S`.
    slant: FaceId,
    /// The solid they are on, with those that touch it.
    stock: BTreeSet<RegionId>,
    /// Whether another solid stands in the tools' way: the others are set aside for the ring.
    aside: bool,
    /// The picked arc's edges.
    rim: Vec<EdgeId>,
    /// The rim's ask, and the crease's where it is picked.
    asks: (usize, Option<usize>),
    /// The crease's edge.
    crease: EdgeId,
    /// `F`'s own rim where it is picked, with the ask of its first edge.
    own: Option<(Vec<EdgeId>, usize)>,
    /// On the crease, on the plane through the axis square to it.
    at: Point3,
    /// `y` on `F` toward `S`, square to the crease, and `z` out of `F`.
    axes: [Vec3; 2],
    wall: Wall,
    form: Form,
    /// How the band's feet stand.
    band: Band,
}

/// What stands the band's feet along the rim, in mm (module docs).
#[derive(Debug, Clone, Copy)]
enum Band {
    /// A ball of this radius.
    Ball(f64),
    /// Both feet at this distance from the edge, each along its own face.
    Held(f64),
}

impl Band {
    fn of(size: &Size) -> Self {
        match size {
            Size::Radius(r) => Self::Ball(r.mm()),
            s => Self::Held(s.scale().mm()),
        }
    }

    /// The band of `share` times the size.
    fn scaled(self, share: f64) -> Self {
        match self {
            Self::Ball(b) => Self::Ball(b * share),
            Self::Held(d) => Self::Held(d * share),
        }
    }
}

/// The cylinder or cone the wall faces lie on, about `F`'s normal.
#[derive(Debug, Clone, Copy)]
struct Wall {
    /// Where the axis meets `F`.
    at: Point3,
    /// The radius there.
    radius: f64,
    /// How much it narrows per mm out of `F`.
    k: f64,
    /// The way to the seam.
    seam: Vec3,
    /// A bound on the sine of the angle between the axis and `F`'s normal.
    tilt: f64,
}

/// The closed form's numbers (module docs), lengths in mm.
#[derive(Debug, Clone, Copy)]
struct Form {
    /// The wall's radius at `F`.
    radius: Ivl,
    /// How much it narrows per mm of height.
    k: Ivl,
    /// `S`'s fall per mm along `y`.
    t: Ivl,
    /// `S`'s height on the axis.
    h: Ivl,
    /// The axis's place along `y` from the crease.
    axis: Ivl,
}

impl Form {
    /// Every length widened by `off`: the wall's axis stands off `F`'s normal by no more.
    fn widened(self, off: f64) -> Self {
        let by = Ivl::new(-off, off);
        Self {
            radius: self.radius + by,
            h: self.h + by,
            axis: self.axis + by,
            ..self
        }
    }

    fn roots(&self) -> (Ivl, Ivl) {
        let one = Ivl::from(1.0);
        (
            (one + self.k.square()).sqrt(),
            (one + self.t.square()).sqrt(),
        )
    }

    /// `A`, the ball's centre's distance from the axis at `u = 0`; `B`, the edge's, for `b = 0`.
    fn centre(&self, b: Ivl) -> Ivl {
        let (a, q) = self.roots();
        self.radius - b * a - self.k * (self.h - b * q)
    }

    /// Positive while the band's sections do not cross each other on `S`: `A` for a ball, and what
    /// the ellipse's sharpest bend leaves of the distance, `B - d q`, for held feet.
    fn open(&self, band: Band) -> Ivl {
        match band {
            Band::Ball(b) => self.centre(Ivl::from(b)),
            Band::Held(d) => self.centre(Ivl::from(0.0)) - Ivl::from(d) * self.roots().1,
        }
    }

    /// The wall's foot's height over `F` at `u = -1`, a ball's highest.
    fn wall_foot(&self, band: Band) -> Ivl {
        let (a, q) = self.roots();
        let back = Ivl::from(1.0) + self.t * self.k;
        match band {
            Band::Ball(b) => {
                let b = Ivl::from(b);
                self.h - b * q + self.t * self.centre(b) / back + b * self.k / a
            }
            Band::Held(d) => {
                self.h + self.t * self.centre(Ivl::from(0.0)) / back - Ivl::from(d) / a
            }
        }
    }

    /// How far the foot on `S` reaches past the crease along `y`, at `u = 1`.
    fn slant_foot(&self, band: Band) -> Ivl {
        let (_, q) = self.roots();
        let front = Ivl::from(1.0) - self.t * self.k;
        match band {
            Band::Ball(b) => {
                let b = Ivl::from(b);
                self.axis + self.centre(b) / front + b * self.t / q
            }
            Band::Held(d) => self.axis + self.centre(Ivl::from(0.0)) / front - Ivl::from(d) / q,
        }
    }
}

/// The plane of `f`, facing out of the material.
fn flat(body: &Brep, f: FaceId) -> Option<Flat> {
    let face = body.face(f)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let solid = |s: FaceSide| face.shell(s).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return None,
    };
    Some(Flat {
        at: p.frame().origin(),
        out: Vec3::from(p.normal(Point2::new(0.0, 0.0))) * sign,
    })
}

/// The solid behind `f` and every one that touches it, one by another.
fn stock_of(body: &Brep, f: FaceId) -> Option<BTreeSet<RegionId>> {
    let face = body.face(f)?;
    let own = (FaceSide::BOTH.iter())
        .map(|&s| face.shell(s).region())
        .find(|r| r.is_solid())?;
    let mut stock = BTreeSet::from([own.id()]);
    // perf: PF8677: the contacts only of a body of several solids
    if body.lumps().nth(1).is_none() {
        return Some(stock);
    }
    let contacts = body.region_contacts();
    loop {
        let more: Vec<RegionId> = contacts
            .iter()
            .filter(|c| c.regions.iter().any(|r| stock.contains(r)))
            .flat_map(|c| c.regions)
            .filter(|r| !stock.contains(r))
            .collect();
        if more.is_empty() {
            return Some(stock);
        }
        stock.extend(more);
    }
}

/// The corners of the boxes of the body's faces that no solid has, `None` for one with no box.
fn sheets(body: &Brep) -> impl Iterator<Item = Option<[Point3; 8]>> + '_ {
    let solid = |f: &scx_brep::Face<'_>| {
        FaceSide::BOTH
            .iter()
            .any(|&s| f.shell(s).region().is_solid())
    };
    body.faces()
        .filter(move |f| !solid(f))
        .map(|f| f.bounding_box().map(|b| b.corners()))
}

/// The corners of the boxes of the body's wires and lone vertices in space, `None` for one with
/// no box.
fn lines(body: &Brep) -> impl Iterator<Item = Option<[Point3; 8]>> + '_ {
    let space = || body.shells().filter(|s| !s.region().is_solid());
    let wires = space()
        .flat_map(scx_brep::Shell::wires)
        .map(scx_brep::Edge::bounding_box);
    let points = space()
        .flat_map(scx_brep::Shell::lone_vertices)
        .map(scx_brep::Vertex::bounding_box);
    wires.chain(points).map(|b| b.map(|b| b.corners()))
}

/// Whether the body has a sheet, a wire or a vertex in space.
fn loose(body: &Brep) -> bool {
    sheets(body).chain(lines(body)).next().is_some()
}

/// The edges of a face of one loop.
fn loop_edges(body: &Brep, f: FaceId) -> Option<Vec<EdgeId>> {
    let mut loops = body.face(f)?.loops();
    let edges = loops.next()?.uses().map(|u| u.edge().id()).collect();
    loops.next().is_none().then_some(edges)
}

/// `p` from the origin.
fn place(p: Point3) -> Vec3 {
    Vec3::new(p.x, p.y, p.z)
}

/// `x` within `by` either way.
fn about(x: f64, by: f64) -> Ivl {
    Ivl::from(x) + Ivl::new(-by, by)
}

/// The asks' one size: a round of one radius or an equal chamfer, else `None`.
fn size_of(asks: &[BlendAsk]) -> Option<&Size> {
    let first = asks.first()?;
    let taken = matches!(
        (&first.size, first.section),
        (Size::Radius(_), Section::Circle) | (Size::Chamfer(Chamfer::Equal(_)), Section::Chord)
    );
    (taken
        && asks
            .iter()
            .all(|a| a.size == first.size && a.section == first.section))
    .then_some(&first.size)
}

/// The rim whose band has swallowed its flat end face's sharp rim (module docs), or `None`.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where the bands take the whole slanted face;
/// [`InsertError::WholeRim`] where another face of the solid may stand in what the band of the
/// flat's own rim takes ([`KeepError::Beside`]), or what is no solid is in the body with something
/// in the tools' way ([`KeepError::Loose`]);
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<WholeRim>, InsertError> {
    // perf: PF7156: topology and the faces' kinds only on any other blend
    let Some(size) = size_of(asks).filter(|_| plain(opts)) else {
        return Ok(None);
    };
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let Some(mut found) = shape(body, asks, size, tol) else {
        return Ok(None);
    };
    let convex = noted(&mut cx.budget(), cx, |budget, cx| {
        let own = found.own.iter().flat_map(|(es, _)| es);
        for &e in found.rim.iter().chain([&found.crease]).chain(own) {
            match character(body, e, size.scale().mm(), budget, cx.stop) {
                Ok(Character::Sharp(Bend::Convex)) => {}
                Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(PlanError::Stopped) => return Err(InsertError::Stopped),
                _ => return Ok(false),
            }
        }
        Ok(true)
    });
    if !convex? {
        return Ok(None);
    }
    // how far the axis wanders from F's normal over all the route builds
    let off = found.wall.tilt * found.reach(size).span();
    if !(off <= tol) {
        return Ok(None);
    }
    found.form = found.form.widened(off);
    let form = &found.form;
    if !((Ivl::from(1.0) - (form.t * form.k).square()).lo > 0.0) {
        return Ok(None);
    }
    // the scope before any verdict, the refusal by size among them
    let used_up = found.takes_all(size);
    let gone = form.open(found.band).lo > 0.0 && form.wall_foot(found.band).hi < -tol;
    if !(used_up || gone) || !found.alone(body, size) {
        return Ok(None);
    }
    let clear = |ps: Option<[Point3; 8]>| ps.is_some_and(|ps| found.clear(&ps, size, tol));
    let a_face = !found.others_of(body).chain(sheets(body)).all(clear);
    found.aside = a_face || !lines(body).all(clear);
    let mixed = found.aside && loose(body);
    if mixed && a_face && found.own.is_none() {
        return Ok(None);
    }
    if used_up {
        return found.used_up(size, tol).map_or(Ok(None), Err);
    }
    if found.own.is_some()
        && let Some(face) = found.beside(body, size.scale().mm(), tol)
    {
        return Err(found.refuse(KeepError::Beside { face }));
    }
    if mixed {
        return Err(found.refuse(KeepError::Loose));
    }
    Ok(Some(found))
}

/// Whether `opts` ask nothing of the rim's two corners: the ring has no corner to build so.
fn plain(opts: &BlendOptions) -> bool {
    opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.turn == TurnChoice::default()
        && opts.corner == CornerChoice::default()
}

/// The shape: the topology, then the surfaces.
fn shape(body: &Brep, asks: &[BlendAsk], size: &Size, tol: f64) -> Option<WholeRim> {
    let picked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // S is beside the first pick, or the first pick is F's own and S is across the crease from F
    let near = body.edge_face_pair(*picked.first()?)?;
    let across = near.into_iter().filter_map(|f| {
        flat(body, f)?;
        let beside = loop_edges(body, f)?;
        let mut flats = beside.iter().filter_map(|&e| {
            let g = body.edge_face_pair(e)?.into_iter().find(|g| *g != f)?;
            flat(body, g).map(|_| g)
        });
        let s = flats.next()?;
        flats.next().is_none().then_some(s)
    });
    let mut seen: Vec<FaceId> = Vec::with_capacity(4);
    for s in near.into_iter().chain(across) {
        if !seen.contains(&s) {
            seen.push(s);
        }
    }
    seen.into_iter()
        .find_map(|s| shape_on(body, asks, &picked, s, size, tol))
}

/// [`shape`] with `slant` for `S`.
fn shape_on(
    body: &Brep,
    asks: &[BlendAsk],
    picked: &BTreeSet<EdgeId>,
    slant: FaceId,
    size: &Size,
    tol: f64,
) -> Option<WholeRim> {
    let ask_of = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    // S: a plane face of one loop, all of it picked but at most its one edge onto a plane
    flat(body, slant)?;
    let around = loop_edges(body, slant)?;
    if around.len() < 2 {
        return None;
    }
    let mut across = around.iter().filter_map(|&e| {
        let g = body.edge_face_pair(e)?.into_iter().find(|g| *g != slant)?;
        flat(body, g).map(|_| (e, g))
    });
    let (crease, end) = across.next()?;
    if across.next().is_some() || !around.iter().all(|e| *e == crease || picked.contains(e)) {
        return None;
    }
    let rim: Vec<EdgeId> = (picked.iter().copied())
        .filter(|e| *e != crease && around.contains(e))
        .collect();
    let rim_ask = ask_of(*rim.first()?)?;
    let crease_ask = ask_of(crease);
    // F: one loop, the crease and its own rim with the wall
    let top = loop_edges(body, end)?;
    let own: Vec<EdgeId> = top.iter().copied().filter(|e| *e != crease).collect();
    let own_ask = ask_of(*own.first()?);
    // nothing else is picked, and F's own rim whole or not at all; a round's corners there are the
    // ball's, not the bands' mitres
    if !picked.iter().all(|e| around.contains(e) || own.contains(e))
        || !own.iter().all(|e| picked.contains(e) == own_ask.is_some())
        || (own_ask.is_some() && !matches!(size, Size::Chamfer(_)))
    {
        return None;
    }
    // the picks and the ends first: a square end stays one at every size
    if crease_ask.is_none() && own_ask.is_none() && ends_square(body, &rim, &own) {
        return None;
    }
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for (es, from) in [(&rim, slant), (&own, end)] {
        for &e in es {
            walls.insert(body.edge_face_pair(e)?.into_iter().find(|g| *g != from)?);
        }
    }
    let (s, f) = (flat(body, slant)?, flat(body, end)?);
    let edge = body.edge(crease)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (on, along) = line_of(curve, *interval, tol)?;
    let wall = wall_of(body, &walls, f, tol)?;
    // the wall stands about F's normal, not S's: the picks round F's whole edge are S's own where
    // the two are read the other way about
    if !(wall.tilt * wall.radius <= tol) {
        return None;
    }
    let (centre, radius, k) = (wall.at, wall.radius, wall.k);
    // the chord's foot on F stands clear of the axis
    if own_ask.is_some() && !(size.scale().mm() < radius - tol) {
        return None;
    }
    let y = Vec3::from(along.cross(f.out).normalized()?);
    let y = y * y.dot(s.out).signum();
    let (fall, rise) = (s.out.dot(y), s.out.dot(f.out));
    if !(fall > 0.0 && rise > 0.0) {
        return None;
    }
    let t = fall / rise;
    let at = on + along * ((centre - on).dot(along) / along.dot(along));
    let axis = (centre - at).dot(y);
    // a direction known to the tolerance over the wall's radius
    let turn = tol / radius;
    Some(WholeRim {
        end,
        slant,
        stock: stock_of(body, end)?,
        aside: false,
        rim,
        asks: (rim_ask, crease_ask),
        crease,
        own: own_ask.map(|ask| (own, ask)),
        at,
        axes: [y, f.out],
        wall,
        form: Form {
            radius: about(radius, tol),
            k: about(k, turn * (1.0 + k * k)),
            t: about(t, turn * (1.0 + t * t)),
            h: about(-t * axis, tol * (1.0 + t)),
            axis: about(axis, tol),
        },
        band: Band::of(size),
    })
}

/// The one cylinder or cone about `f`'s normal the wall faces lie on.
fn wall_of(body: &Brep, walls: &BTreeSet<FaceId>, f: Flat, tol: f64) -> Option<Wall> {
    let mut wall: Option<Wall> = None;
    for &w in walls {
        let here = wall_on(body.face(w)?.surface(), f, tol)?;
        match wall {
            None => wall = Some(here),
            Some(was) => {
                let same = (was.at - here.at).length() <= tol
                    && (was.radius - here.radius).abs() <= tol
                    && (was.k - here.k).abs() * was.radius <= tol;
                if !same {
                    return None;
                }
                wall = Some(Wall {
                    tilt: was.tilt.max(here.tilt),
                    ..was
                });
            }
        }
    }
    wall
}

/// `s` about `f`'s normal, read where its own axis meets `f`'s plane: a frame carried along the
/// axis is the same wall. `None` where it is no cylinder or cone, or where that place is not
/// enclosed within `tol`.
fn wall_on(s: &Surface, f: Flat, tol: f64) -> Option<Wall> {
    let (frame, sign, radius, slope) = match s {
        Surface::Cylinder(c) => (c.frame(), 1.0, c.radius().mm(), 0.0),
        Surface::Cone(c) => (c.frame(), c.sense().sign(), c.radius().mm(), c.slope()),
        _ => return None,
    };
    let lift = |v: Vec3| v.map(Ivl::from);
    let axis = lift(Vec3::from(frame.z()) * sign);
    let out = lift(f.out);
    let from = frame.origin();
    let to = lift(place(f.at)) - lift(place(from));
    let across = axis.dot(out);
    if !(across.mig() > 0.0) {
        return None;
    }
    let tilt = (axis.cross(out).norm() / Ivl::from(across.mig())).hi;
    // the signed way along the axis to F
    let along = to.dot(out) / across;
    let at = lift(place(from)) + axis * along;
    let here = Ivl::from(radius) + Ivl::from(slope) * along;
    let wide = [at.x, at.y, at.z, here]
        .iter()
        .map(|v| v.hi - v.lo)
        .fold(0.0, f64::max);
    if !(wide <= tol && here.lo > tol) {
        return None;
    }
    Some(Wall {
        at: Point3::new(at.x.mid(), at.y.mid(), at.z.mid()),
        radius: here.mid(),
        k: -slope * across.mid().signum(),
        seam: Vec3::from(frame.x()),
        tilt,
    })
}

/// Whether the picked arc runs on at an end into the flat's own rim, where its band ends square
/// ([`crate::EndKind::AtSmooth`]'s rule).
fn ends_square(body: &Brep, rim: &[EdgeId], own: &[EdgeId]) -> bool {
    let ends = |e: EdgeId| -> Vec<VertexId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| vec![x.start().id(), x.end().id()])
    };
    rim.iter().any(|&e| {
        ends(e).into_iter().any(|v| {
            own.iter()
                .any(|&o| ends(o).contains(&v) && continues_at(body, e, o, v))
        })
    })
}

/// The prism's section, in `y` and `z` from the crease, and its half length along the crease.
struct Reach {
    /// The crease's band's setback along each face, 0 where the crease is not picked.
    setback: f64,
    far: f64,
    near: Point2,
    /// The wall's radius where it and `S` close.
    closes: f64,
    top: f64,
    half: f64,
}

impl Reach {
    /// The farthest the prism and the caps reach from the crease, added up.
    fn span(&self) -> f64 {
        self.far + self.near.x + self.near.y.abs() + self.top + self.setback + self.half
    }
}

/// The share of the way at which a length going from `from` to `to` is zero.
fn zero_at(from: f64, to: f64) -> Option<f64> {
    (from > 0.0 && to < from).then(|| from / (from - to))
}

impl WholeRim {
    /// The refusal of a size that uses `S` up, naming the largest that does not.
    fn used_up(&self, size: &Size, tol: f64) -> Option<InsertError> {
        let edge = self.rim.first().copied().unwrap_or(self.crease);
        let (fits, at) = self.largest(size)?;
        // the size named leaves a strip of `S`
        let fits = (fits - crate::plan::FIT_MARGIN * tol).max(0.0);
        let site = Some(FitSite {
            face: self.slant,
            at: Some(at),
            from: None,
        });
        Some(InsertError::too_large_at(edge, fits, site))
    }

    /// The crease's band's setback along each face: 0 where the crease is not picked.
    fn setback(&self, size: &Size) -> f64 {
        match (self.asks.1, size) {
            (None, _) => 0.0,
            // the radius by the tangent of half the angle S turns down from F
            (_, Size::Radius(r)) => {
                let t = self.form.t.mid();
                r.mm() * t / (1.0 + (1.0 + t * t).sqrt())
            }
            (_, s) => s.scale().mm(),
        }
    }

    /// How far along `y` the crease's own foot on `S` stands.
    fn crease_foot(&self, size: &Size) -> Ivl {
        Ivl::from(self.setback(size)) / self.form.roots().1
    }

    /// Whether the bands take the whole of `S`, by more than the enclosures' own widths.
    fn takes_all(&self, size: &Size) -> bool {
        let f = &self.form;
        let open = f.open(self.band);
        let left = f.slant_foot(self.band) - self.crease_foot(size);
        match self.band {
            Band::Ball(_) => open.hi <= 0.0 || (open.lo > 0.0 && left.hi <= 0.0),
            // held feet that meet before their sections cross: no larger distance leaves more
            Band::Held(_) => {
                left.hi <= 0.0
                    && self
                        .meets(size)
                        .is_some_and(|s| f.open(self.band.scaled(s)).lo > 0.0)
            }
        }
    }

    /// The share of this size at which the foot on `S` meets the crease, or the crease's own foot.
    fn meets(&self, size: &Size) -> Option<f64> {
        let f = &self.form;
        let left = f.slant_foot(self.band) - self.crease_foot(size);
        zero_at(f.slant_foot(self.band.scaled(0.0)).mid(), left.mid())
    }

    /// The largest size that leaves some of `S`, and the point it closes to: each foot's place
    /// is linear in the size.
    fn largest(&self, size: &Size) -> Option<(f64, Point3)> {
        let f = &self.form;
        let closes = match self.band {
            Band::Ball(_) => zero_at(f.open(self.band.scaled(0.0)).mid(), f.open(self.band).mid()),
            Band::Held(_) => None,
        };
        let share = closes
            .into_iter()
            .chain(self.meets(size))
            .reduce(f64::min)?;
        let y = f.slant_foot(self.band.scaled(share)).mid();
        let [along, out] = self.axes;
        let at = self.at + along * y - out * (f.t.mid() * y);
        Some((size.scale().mm() * share, at))
    }

    /// The prism's extent: past the wall and `S` run on over `F`, and past the crease's band.
    fn reach(&self, size: &Size) -> Reach {
        let f = &self.form;
        let (r, k, t, h, axis) = (
            f.radius.mid(),
            f.k.mid(),
            f.t.mid(),
            f.h.mid(),
            f.axis.mid(),
        );
        let setback = self.setback(size);
        // where the wall and S meet at the back
        let back = (r - k * h) / (1.0 + t * k);
        let (wide, high) = (r.max(back), h + t * back);
        let pad = PAST * (wide + high.abs() + setback);
        let q = (1.0 + t * t).sqrt();
        let near = (r + axis).max(setback / q) + pad;
        Reach {
            setback,
            far: (wide - axis).max(setback) + pad,
            near: Point2::new(near, -t * near),
            closes: back,
            top: high.max(0.0) + pad,
            half: wide + pad,
        }
    }

    /// The boxes' corners of the stock's faces but `F`, `S` and the walls; `None` for a face with
    /// no box.
    fn others<'a>(
        &self,
        body: &'a Brep,
    ) -> impl Iterator<Item = (FaceId, Option<[Point3; 8]>)> + use<'a> {
        let mut own: BTreeSet<FaceId> = [self.end, self.slant].into_iter().collect();
        for e in self
            .rim
            .iter()
            .copied()
            .chain(loop_edges(body, self.end).unwrap_or_default())
        {
            own.extend(body.edge_face_pair(e).into_iter().flatten());
        }
        let stock = self.stock.clone();
        body.faces()
            .filter(move |f| {
                !own.contains(&f.id())
                    && FaceSide::BOTH
                        .iter()
                        .any(|&s| stock.contains(&f.shell(s).region().id()))
            })
            .map(|f| (f.id(), f.bounding_box().map(|b| b.corners())))
    }

    /// Whether no other face of the solid reaches into the prism.
    fn alone(&self, body: &Brep, size: &Size) -> bool {
        self.others(body)
            .all(|(_, ps)| ps.is_some_and(|ps| self.off_prism(&ps, size)))
    }

    /// Whether the box of these corners is off the prism.
    fn off_prism(&self, ps: &[Point3; 8], size: &Size) -> bool {
        let reach = self.reach(size);
        let deep = match self.own {
            Some(_) => reach.setback.max(size.scale().mm()),
            None => reach.setback,
        };
        let [y, z] = self.axes;
        let x = y.cross(z);
        let ps = ps.map(|p| p - self.at);
        let apart = |d: Vec3, lo: f64, hi: f64| {
            ps.iter().all(|p| p.dot(d) < lo) || ps.iter().all(|p| p.dot(d) > hi)
        };
        apart(x, -reach.half, reach.half)
            || apart(y, -reach.far, reach.near.x)
            || apart(z, -deep, reach.top)
    }

    /// Whether the box of these corners is clear of the prism and, where `F`'s own rim is picked, of
    /// all that [`Self::own_band`] takes.
    fn clear(&self, ps: &[Point3; 8], size: &Size, tol: f64) -> bool {
        self.off_prism(ps, size)
            && (self.own.is_none() || self.off_band(ps, size.scale().mm(), tol))
    }

    /// The corners of the boxes of the faces of the solids that are not in the stock.
    fn others_of<'a>(&self, body: &'a Brep) -> impl Iterator<Item = Option<[Point3; 8]>> + use<'a> {
        let stock = self.stock.clone();
        body.faces()
            .filter(move |f| {
                let on = FaceSide::BOTH.map(|s| f.shell(s).region());
                on.iter().any(|r| r.is_solid()) && !on.iter().any(|r| stock.contains(&r.id()))
            })
            .map(|f| f.bounding_box().map(|b| b.corners()))
    }

    /// The section of what the band of `F`'s own rim takes, of the chamfer `d`, in `x` from the
    /// wall's axis and `y` out of `F`: the feet's chord run on past both, its end over `F` first,
    /// then its end under the wall's foot, and round the edge outside the wall and over `F`.
    fn own_section(&self, d: f64) -> [Point2; 4] {
        let Wall { radius, k, .. } = self.wall;
        let a = (1.0 + k * k).sqrt();
        let (on_flat, on_wall) = (
            Point2::new(radius - d, 0.0),
            Point2::new(radius + d * k / a, -d / a),
        );
        let chord = on_wall - on_flat;
        let past = PAST.min(0.5 * on_flat.x / chord.x);
        let (inner, outer) = (on_flat - chord * past, on_wall + chord * PAST);
        let wide = outer.x.max(radius) + d;
        [
            inner,
            outer,
            Point2::new(wide, outer.y),
            Point2::new(wide, inner.y),
        ]
    }

    /// A face of the solid, none of the bands' own, that is not proved clear of all that
    /// [`Self::own_band`] takes.
    fn beside(&self, body: &Brep, d: f64, tol: f64) -> Option<FaceId> {
        self.others(body)
            .find(|(_, ps)| !ps.is_some_and(|ps| self.off_band(&ps, d, tol)))
            .map(|(f, _)| f)
    }

    /// Whether the box of these corners is clear of all that [`Self::own_band`] takes: over, under,
    /// outside or within the turned section.
    fn off_band(&self, ps: &[Point3; 8], setback: f64, tol: f64) -> bool {
        let [inner, outer, wide, _] = self.own_section(setback);
        let out = self.axes[1];
        let ps = ps.map(|p| {
            let v = p - self.wall.at;
            let z = v.dot(out);
            (v - out * z, z)
        });
        let highest = ps.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
        if highest < outer.y - tol || ps.iter().all(|p| p.1 > inner.y + tol) {
            return true;
        }
        // beyond a plane along the axis, outside the turned section
        // (added x first, then y, then z, not in the order of [`Extent3d::corners`]: the sum's
        // last bit is the order's, and the plane below is held to a strict bound)
        let [a, b, c, d, e, f, g, h] = &ps;
        let sum = [a, c, b, d, e, g, f, h]
            .into_iter()
            .fold(Vec3::ZERO, |s, p| s + p.0);
        if let Some(way) = sum.normalized() {
            let way = Vec3::from(way);
            if ps.iter().all(|p| p.0.dot(way) > wide.x + tol) {
                return true;
            }
        }
        // nearer the axis than the chord, which stands nearest at the box's highest place
        let at = highest.min(inner.y);
        let chord = inner.x + (inner.y - at) * (outer.x - inner.x) / (inner.y - outer.y);
        ps.iter().all(|p| p.0.length() < chord - tol)
    }

    /// What the band of `F`'s own rim takes, turned about the wall's axis, its face on the band and
    /// the band's definition: the blend of the whole rim of the post under `F`.
    fn own_band(
        &self,
        ask: &BlendAsk,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, FaceId, Option<MadeBlend>), InsertError> {
        let make = |e| self.refuse(KeepError::Make(e));
        let d = ask.size.scale().mm();
        let Wall {
            at: centre,
            radius,
            k,
            seam,
            ..
        } = self.wall;
        let out = self.axes[1];
        let up = Frame::new(centre, out, seam).ok_or(InsertError::Full)?;
        let radial = Vec3::from(up.x());
        let turns = self.own_section(d);
        let sides = (0..4)
            .filter_map(|i| Some(Segment::line(*turns.get(i)?, *turns.get((i + 1) % 4)?)))
            .collect();
        let region =
            Region::new(sides, Vec::new(), cx.doc.resolution()).map_err(|e| make(e.into()))?;
        let half = Frame::new(centre, radial.cross(out), radial).ok_or(InsertError::Full)?;
        let turned = revolve(&region, &half, Turn::Full, cx).map_err(make)?;
        let Some(&scx_make::Wall::Face(face)) = turned.faces.walls.first().and_then(|w| w.first())
        else {
            return Err(InsertError::Full);
        };
        // the post under F, its narrow end on F
        let deep = 2.0 * d;
        let foot = Frame::new(centre - out * deep, out, seam).ok_or(InsertError::Full)?;
        let post = if k == 0.0 {
            scx_make::cylinder(&foot, Length::from_mm(radius), Length::from_mm(deep), cx)
                .map_err(make)?
                .body
        } else {
            let radii = [radius + k * deep, radius].map(Length::from_mm);
            scx_make::cone(&foot, radii, Length::from_mm(deep), cx)
                .map_err(make)?
                .body
        };
        let top = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                matches!(curve, Curve::Circle(_))
                    && (curve.point(interval.mid()) - centre).dot(out).abs() < 0.5 * deep
            }
            EdgeShape::Collapsed => false,
        };
        let alone = BlendAsk {
            edges: post.edges().filter(top).map(scx_brep::Edge::id).collect(),
            size: ask.size.clone(),
            section: ask.section,
        };
        let made = blend_step(&post, &[alone], &BlendOptions::default(), cx)?.made;
        Ok((turned.body, face, made.first().map(|m| m.blend.clone())))
    }

    fn refuse(&self, cause: KeepError) -> InsertError {
        InsertError::WholeRim {
            face: self.end,
            cause,
        }
    }

    /// `e` of the whole rim's blend, a trace's reading of a ball too large named for what it is.
    /// The size is below [`Self::largest`], so `A > 0`: the wall's radius of curvature at the
    /// foot at `u`, `b + a A / (1 - t k u)`, is wider than the ball all the way round, and `S` is
    /// plane. No face is too tight for it. What fails is the trace's planes, square to the edge.
    /// Held feet are only asked for under the edge's sharpest bend on `S` ([`Form::open`]).
    fn off_planes(&self, e: InsertError) -> InsertError {
        match e {
            InsertError::Plan(PlanError::Trace {
                cause:
                    TraceError::TooTight { .. }
                    | TraceError::BallFolds { .. }
                    | TraceError::Folds { .. },
                ..
            }) if let Some(&edge) = self.rim.first() => self.refuse(KeepError::Planes { edge }),
            e => e.end_on_part_of(&self.rim),
        }
    }

    /// The prism on `turns`, in `y` and `z` from the crease, joined by lines, its last side
    /// `closing` where given.
    fn extruded(
        &self,
        turns: &[Point2],
        closing: Option<Segment>,
        half: f64,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, Vec<FaceId>), InsertError> {
        let [y, z] = self.axes;
        let frame = Frame::new(self.at, y.cross(z), y).ok_or(InsertError::Full)?;
        let mut sides: Vec<Segment> = turns
            .windows(2)
            .filter_map(|w| match *w {
                [a, b] => Some(Segment::line(a, b)),
                _ => None,
            })
            .collect();
        sides.extend(closing.or_else(|| Some(Segment::line(*turns.last()?, *turns.first()?))));
        let region = Region::new(sides, Vec::new(), cx.doc.resolution())
            .map_err(|e| self.refuse(KeepError::Make(e.into())))?;
        let span = Span::new(Length::from_mm(-half), Length::from_mm(half));
        let made =
            extrude(&region, &frame, span, cx).map_err(|e| self.refuse(KeepError::Make(e)))?;
        let walls = made.faces.walls.into_iter().next();
        Ok((made.body, walls.ok_or(InsertError::Full)?))
    }

    /// What the wall and `S` hold run on over `F`.
    fn cap(
        &self,
        reach: &Reach,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Brep, InsertError> {
        let (r, k, t) = (self.form.radius.mid(), self.form.k.mid(), self.form.t.mid());
        let Wall {
            at: centre, seam, ..
        } = self.wall;
        let up = Frame::new(centre, self.axes[1], seam).ok_or(InsertError::Full)?;
        // past where they close, short of a cone's apex
        let make = |e| self.refuse(KeepError::Make(e));
        let post = if k == 0.0 {
            scx_make::cylinder(&up, Length::from_mm(r), Length::from_mm(reach.top), cx)
                .map_err(make)?
                .body
        } else {
            let height = if k > 0.0 {
                reach.top.min((r - 0.5 * reach.closes) / k)
            } else {
                reach.top
            };
            let radii = [r, r - k * height].map(Length::from_mm);
            scx_make::cone(&up, radii, Length::from_mm(height), cx)
                .map_err(make)?
                .body
        };
        let high = 2.0 * reach.top + t * reach.far;
        let above = [
            Point2::new(-reach.far, t * reach.far),
            reach.near,
            Point2::new(reach.near.x, high),
            Point2::new(-reach.far, high),
        ];
        let (above, _) = swept(budget, cx, |cx| self.extruded(&above, None, reach.half, cx))?;
        nested(budget, cx, |cx| {
            boolean(&post, &above, BooleanOp::Subtract, cx)
        })
        .map(|d| d.body)
        .map_err(|e| self.refuse(KeepError::Boolean(e)))
    }

    /// The sliver the crease's band takes, its face on the band and the band's definition: the
    /// blend of the crease alone, between the same two planes.
    fn sliver(
        &self,
        ask: &BlendAsk,
        reach: &Reach,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, FaceId, Option<MadeBlend>), InsertError> {
        let t = self.form.t.mid();
        let q = (1.0 + t * t).sqrt();
        let s = reach.setback;
        let (on_flat, on_slant) = (Point2::new(-s, 0.0), Point2::new(s / q, -s * t / q));
        let band = match ask.size {
            Size::Radius(r) => {
                Segment::arc(Point2::new(-s, -r.mm()), on_flat, on_slant, Sense::Reversed)
            }
            _ => Segment::line(on_flat, on_slant),
        };
        let turns = [on_slant, Point2::new(0.0, 0.0), on_flat];
        let (body, walls) = self.extruded(&turns, Some(band), reach.half, cx)?;
        let face = *walls.last().ok_or(InsertError::Full)?;
        let deep = 4.0 * ask.size.scale().mm().max(s);
        let low = -2.0 * deep * (1.0 + t);
        let wedge = [
            Point2::new(0.0, 0.0),
            Point2::new(-deep, 0.0),
            Point2::new(-deep, low),
            Point2::new(deep, low),
            Point2::new(deep, -t * deep),
        ];
        let (wedge, sides) = self.extruded(&wedge, None, reach.half, cx)?;
        let (Some(&f), Some(&g)) = (sides.first(), sides.last()) else {
            return Err(InsertError::Full);
        };
        let alone = BlendAsk {
            edges: vec![crate::corner::shared_edge(&wedge, f, g).ok_or(InsertError::Full)?],
            size: ask.size.clone(),
            section: ask.section,
        };
        let made = blend_step(&wedge, &[alone], &BlendOptions::default(), cx)?.made;
        Ok((body, face, made.first().map(|m| m.blend.clone())))
    }
}

/// The blend of `body` with the whole rim's band (module docs): of the body as it is or, where
/// another solid stands in the way, of the picked post's solid alone, the others joined to it as
/// they are.
///
/// # Errors
///
/// Those of [`ring_alone`], and [`InsertError::WholeRim`] where the others are not set aside or
/// joined back, or something of the body is on neither side ([`KeepError::Loose`]).
// perf: PF8677: with another solid in the way, two parts and one Boolean more than the post alone
pub(crate) fn ring(
    body: &Brep,
    asks: &[BlendAsk],
    found: &WholeRim,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    route(cx, |budget, cx| {
        ring_of(body, asks, found, opts, budget, cx)
    })
}

/// [`ring`] on `budget`, its report's work still to be stated.
///
/// # Errors
///
/// Those of [`ring`].
fn ring_of(
    body: &Brep,
    asks: &[BlendAsk],
    found: &WholeRim,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if !found.aside {
        return ring_alone(body, asks, found, opts, budget, cx);
    }
    let others: Vec<RegionId> = body.lumps().filter(|r| !found.stock.contains(r)).collect();
    let own: Vec<RegionId> = found.stock.iter().copied().collect();
    let aside = |e: scx_brep::PartError| found.refuse(KeepError::Others(e.kind()));
    let (post, apart) = body.part(&own, cx.doc).map_err(aside)?;
    let (rest, _) = body.part(&others, cx.doc).map_err(aside)?;
    // a part keeps what bounds its solids: all else would go with no word
    let carried = body
        .faces()
        .all(|f| post.face(f.id()).is_some() || rest.face(f.id()).is_some())
        && body
            .edges()
            .all(|e| post.edge(e.id()).is_some() || rest.edge(e.id()).is_some())
        && body
            .vertices()
            .all(|v| post.vertex(v.id()).is_some() || rest.vertex(v.id()).is_some());
    if !carried {
        return Err(found.refuse(KeepError::Loose));
    }
    let parts = body.removed_once(
        [post, rest],
        cx.doc,
        &mut |n| crate::touch_strip::pay(n, budget, cx.stop),
        |e| crate::pole_fault::unfinished(cx.doc.resolution())(e),
    )?;
    ring_beside(&parts, apart, asks, found, opts, budget, cx)
}

/// [`ring`] of the picked post's part, which `apart` leads to from the body, with the part of the
/// others joined to it.
///
/// # Errors
///
/// Those of [`ring_alone`], and [`InsertError::WholeRim`] where the others are not joined back.
fn ring_beside(
    [post, rest]: &[Brep; 2],
    apart: Changes,
    asks: &[BlendAsk],
    found: &WholeRim,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = ring_alone(post, asks, found, opts, budget, cx)?;
    let joined = nested(budget, cx, |cx| {
        boolean(&done.body, rest, BooleanOp::Union, cx)
    })
    .map_err(|e| found.refuse(KeepError::Boolean(e)))?;
    // the join's changes of the post alone: a face of the others is no piece of a made one
    let own = operand_origins(joined.changes.clone(), |_| vec![Origin::Free]);
    carry_made(&mut made, &mut corners, &own, &joined.body);
    // the others left with the part and come back from the join, whose operand keeps their ids
    let changes =
        apart
            .then(done.changes, &done.body, |o| o)
            .then(joined.changes, &joined.body, |o| o);
    let changes = operand_origins(changes, |x| match x {
        Entity::Face(f) => vec![Origin::Face(f)],
        Entity::Edge(e) => vec![Origin::Edge(e)],
        Entity::Vertex(v) => vec![Origin::Vertex(v)],
        _ => vec![Origin::Free],
    });
    let report = reported(&joined.body, 0);
    Ok(Blended::new(
        Done::new(joined.body, changes, report),
        made,
        corners,
    ))
}

/// [`ring`] of a body of one solid.
///
/// # Errors
///
/// [`InsertError::WholeRim`] where a step does not finish, and [`blend_step`]'s errors of the
/// body run on over the flat end face.
fn ring_alone(
    body: &Brep,
    asks: &[BlendAsk],
    found: &WholeRim,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let failed = |e| found.refuse(KeepError::Boolean(e));
    let (rim_ask, crease_ask) = found.asks;
    let ask = asks.get(rim_ask).ok_or(InsertError::Full)?;
    let reach = found.reach(&ask.size);
    let free = |c| operand_origins(c, |_| vec![Origin::Free]);
    // perf: PF7156: a cap and its union, the ring's blend and one cut, where the corners refused
    // before; where the crease is picked, its band alone on a wedge and a second cut too, and the same for
    // F's own rim on a post
    let cap = found.cap(&reach, budget, cx)?;
    let open =
        nested(budget, cx, |cx| boolean(body, &cap, BooleanOp::Union, cx)).map_err(failed)?;
    let opened = free(open.changes);
    let slant = descends(&open.body, &opened, found.slant).ok_or(InsertError::Full)?;
    // the crease's old ends part the whole ellipse: beside the wall's seam they leave a link
    // shorter than the rail's own step round the wall, and the rail meets the seam two links on
    let mut parted: Vec<VertexId> = loop_edges(&open.body, slant)
        .ok_or(InsertError::Full)?
        .iter()
        .filter_map(|&e| open.body.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    parted.sort_unstable();
    parted.dedup();
    let allowed = cx.doc.resolution().approx().mm();
    let (whole_body, joined) =
        one_rim(&open.body, &parted, allowed, cx).ok_or(InsertError::Full)?;
    let opened = opened.then(joined, &whole_body, |o| o);
    let whole = BlendAsk {
        edges: loop_edges(&whole_body, slant).ok_or(InsertError::Full)?,
        size: ask.size.clone(),
        section: ask.section,
    };
    let Blended {
        done,
        mut made,
        corners,
        ends: _,
    } = nested_blend(budget, cx, |cx| {
        crate::insert::step_within(&whole_body, &[whole], opts, cx)
    })
    .map_err(|e| found.off_planes(e))?;
    for m in &mut made {
        if !found.rim.contains(&m.edge) {
            m.edge = found.rim.first().copied().unwrap_or(m.edge);
        }
        // the rim's edges may be asked apart: each names the ask it is in
        m.ask = asks
            .iter()
            .position(|a| a.edges.contains(&m.edge))
            .unwrap_or(rim_ask);
    }
    let over = [
        Point2::new(reach.near.x, 0.0),
        Point2::new(reach.near.x, reach.top),
        Point2::new(-reach.far, reach.top),
        Point2::new(-reach.far, 0.0),
    ];
    let (over, sides) = swept(budget, cx, |cx| found.extruded(&over, None, reach.half, cx))?;
    let flat = *sides.last().ok_or(InsertError::Full)?;
    let cut = nested(budget, cx, |cx| {
        boolean(&done.body, &over, BooleanOp::Subtract, cx)
    })
    .map_err(failed)?;
    // what is left of the flat stands for the flat
    let mapped = operand_origins(cut.changes, |e| match e {
        Entity::Face(f) if f == flat => vec![Origin::Face(found.end)],
        _ => vec![Origin::Free],
    });
    let mut corners = crate::made_corner::traced(corners, &opened);
    carry_made(&mut made, &mut corners, &mapped, &cut.body);
    let mut changes = opened
        .then(done.changes, &done.body, |o| o)
        .then(mapped, &cut.body, |o| o);
    let mut at = cut.body;
    // the picked bands the ring does not hold: each stands for its edges, as their own blend
    // names it
    let mut bands = Vec::with_capacity(2);
    if let Some(crease_ask) = crease_ask {
        bands.push((
            swept(budget, cx, |cx| found.sliver(ask, &reach, cx))?,
            vec![found.crease],
            crease_ask,
        ));
    }
    if let Some((own, own_ask)) = &found.own {
        bands.push((
            swept(budget, cx, |cx| found.own_band(ask, cx))?,
            own.clone(),
            *own_ask,
        ));
    }
    for ((tool, face, blend), stands_for, band_ask) in bands {
        let cut = nested(budget, cx, |cx| {
            boolean(&at, &tool, BooleanOp::Subtract, cx)
        })
        .map_err(failed)?;
        let from = Origin::Operand(Operand::from_raw(1), Entity::Face(face));
        let chain = made.iter().map(|m| m.chain + 1).max().unwrap_or(0);
        let band: Vec<FaceId> = cut
            .changes
            .faces
            .created
            .iter()
            .filter(|(p, os)| cut.body.face(*p).is_some() && os.contains(from))
            .map(|(p, _)| *p)
            .collect();
        let mapped = operand_origins(cut.changes, |e| match e {
            Entity::Face(f) if f == face => stands_for.iter().map(|e| Origin::Edge(*e)).collect(),
            _ => vec![Origin::Free],
        });
        carry_made(&mut made, &mut corners, &mapped, &cut.body);
        let edge = *stands_for.first().ok_or(InsertError::Full)?;
        for (face, blend) in band.into_iter().filter_map(|f| Some((f, blend.clone()?))) {
            made.push(MadeFace {
                wedge: None,
                face,
                edge,
                chain,
                ask: band_ask,
                blend,
            });
        }
        changes = changes.then(mapped, &cut.body, |o| o);
        at = cut.body;
    }
    // (the route states the work)
    let report = reported(&at, 0);
    Ok(Blended::new(Done::new(at, changes, report), made, corners))
}

/// `body` with each vertex of `parted` that ends two edges only taken out, the two joined into
/// one. The body's own piece of the ellipse and the cap's come from two readings of the same wall
/// and plane, apart by rounding, and neither records an accuracy: the joined edge records how far
/// the kept curve stands from the two pieces ([`moved`]), a bound on the change and no
/// certificate of the edge. A vertex whose join is refused, or moves a piece further than
/// `allowed`, stays.
fn one_rim(body: &Brep, parted: &[VertexId], allowed: f64, cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let mut draft = body.edit();
    let none = BTreeSet::new();
    for &v in parted {
        let pair: Vec<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
        if pair.len() != 2 || draft.join_edges_at(v, &none, cx.doc).is_ok() {
            continue;
        }
        if let Some(joined) = conics_joined(&draft, v, allowed, cx) {
            draft = joined;
        }
    }
    draft.finish(cx.doc).ok()
}

/// `draft` with the two arcs of one circle or ellipse that meet at `v` as one edge, or `None`.
///
/// The edge's record is the larger of theirs and the whole move together, on what they owe (a
/// sampled piece leaves the edge sampled). A piece with no record lies within the resolution,
/// and takes a zero for the join alone, which refuses an edge with nowhere to record.
fn conics_joined(draft: &Draft, v: VertexId, allowed: f64, cx: &Cx<'_>) -> Option<Draft> {
    let mut out = draft.clone();
    let ends: Vec<EdgeId> = draft.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
    let mut pieces = Vec::with_capacity(2);
    let mut was = 0.0_f64;
    for &e in &ends {
        let edge = draft.edge(e)?;
        let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
            return None;
        };
        // running into `v` first, then out of it
        let into = edge.end().map(scx_brep::Vertex::id) == Some(v);
        let arc = Arc3::of(curve, *interval)?;
        pieces.push(if into == pieces.is_empty() {
            arc
        } else {
            arc.reversed()
        });
        let record = &mut out.edge_mut(e)?.accuracy;
        match record {
            Some(r) => was = was.max(r.acc.length().mm()),
            None => *record = Some(rim_record(0.0, None)?),
        }
    }
    let [first, second] = <[Arc3; 2]>::try_from(pieces).ok()?;
    let kept = out.join_curves_at(v, cx.doc).ok()?.survivor;
    let edge = out.edge_mut(kept)?;
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return None;
    };
    let whole = Arc3::of(curve, *interval)?;
    let by = moved(&first, &second, &whole)
        .into_iter()
        .chain(moved(&first, &second, &whole.reversed()))
        .reduce(f64::min)
        .filter(|by| *by <= allowed)?;
    let owes = edge.accuracy.as_ref().map(|r| r.basis);
    edge.accuracy = Some(rim_record((was + by).next_up(), owes)?);
    Some(out)
}

/// The record of a joined rim within `within`, on the debt `owes`; a certificate of a piece is
/// none of the whole, so its own bound is written anew, unproved.
fn rim_record(within: f64, owes: Option<Basis>) -> Option<Arc<Recorded>> {
    let acc = Accuracy::new(Length::from_mm(within))?;
    let basis = match owes {
        None => Basis::Unproven(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: acc.length(),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
        Some(had) => had.unproven().map_cert(|c| Cert {
            bound: acc.length(),
            ..c
        }),
    };
    Some(Arc::new(Recorded { acc, basis }))
}

/// An arc `centre + x cos t + y sin t` over `over`.
#[derive(Debug, Clone, Copy)]
struct Arc3 {
    centre: Vec3,
    x: Vec3,
    y: Vec3,
    over: Extent1d,
}

impl Arc3 {
    fn of(c: &Curve, over: Extent1d) -> Option<Self> {
        let (frame, a, b, sense) = match c {
            Curve::Circle(k) => (k.frame(), k.radius(), k.radius(), k.sense()),
            Curve::Ellipse(k) => (k.frame(), k.semi_x(), k.semi_y(), k.sense()),
            _ => return None,
        };
        Some(Self {
            centre: place(frame.origin()),
            x: Vec3::from(frame.x()) * a.mm(),
            y: Vec3::from(frame.y()) * (b.mm() * sense.sign()),
            over,
        })
    }

    /// The same arc run the other way.
    fn reversed(self) -> Self {
        Self {
            y: self.y * -1.0,
            over: Extent1d::new(-self.over.max(), -self.over.min()).unwrap_or(self.over),
            ..self
        }
    }

    /// How far `self` stands from the piece of `other` its parameters reach when `by` is added
    /// to them: the two differ by one centre, one cosine's vector and one sine's.
    fn apart(&self, other: &Self, by: Ivl) -> f64 {
        let lift = |v: Vec3| v.map(Ivl::from);
        // the cosine and sine of `by`: within its half width and two roundings of its middle's
        let (mid, half) = (by.mid(), 0.5 * (by.hi - by.lo) + 4.0 * f64::EPSILON);
        let near = |c: f64| Ivl::from(c) + Ivl::new(-half, half);
        let (cos, sin) = (near(fmath::cos(mid)), near(fmath::sin(mid)));
        let (x, y) = (lift(other.x), lift(other.y));
        let dx = x * cos + y * sin - lift(self.x);
        let dy = y * cos - x * sin - lift(self.y);
        let dc = lift(other.centre) - lift(self.centre);
        (dc.norm() + (dx.norm_squared() + dy.norm_squared()).sqrt()).hi
    }
}

/// The most any point of `first` or `second`, end to end, stands from the point of `whole` that
/// takes its place, and any point of `whole` from one of theirs: `first` is laid from the start
/// of `whole` and `second` up to its end, and what their turns leave over or count twice is
/// added at its full length. `None` where nothing bounds it.
fn moved(first: &Arc3, second: &Arc3, whole: &Arc3) -> Option<f64> {
    let i = |x: f64| Ivl::from(x);
    let turn = |a: &Arc3| i(a.over.max()) - i(a.over.min());
    let from = i(whole.over.min()) - i(first.over.min());
    let to = i(whole.over.max()) - i(second.over.max());
    let left = (turn(whole) - turn(first) - turn(second)).mag();
    let speed = whole.x.length().max(whole.y.length());
    let by = first.apart(whole, from).max(second.apart(whole, to)) + left * speed;
    let by = by * (1.0 + 4.0 * f64::EPSILON);
    by.is_finite().then_some(by)
}

/// The one face of `body` that `face` became.
fn descends(body: &Brep, changes: &Changes, face: FaceId) -> Option<FaceId> {
    if body.face(face).is_some() {
        return Some(face);
    }
    let mut made = changes
        .faces
        .created
        .iter()
        .filter(|(p, os)| body.face(*p).is_some() && os.contains(Origin::Face(face)))
        .map(|(p, _)| *p);
    made.next().filter(|_| made.next().is_none())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_num::cert::Owed;
    use scx_surface::Cylinder;

    use super::*;

    /// A box that clears the plane beyond the band by its last bit is clear of it: the plane
    /// stands along the sum of the box's corners, and added y before x they gave a direction one
    /// bit away, in which the nearest corner is short of the bound.
    #[test]
    fn a_box_on_the_edge_of_the_band_is_read_by_its_corners_x_first() {
        let doc = scx_brep::Document::default();
        let at = |x, y| Point2::new(x, y);
        let segs = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
            .windows(2)
            .map(|w| Segment::line(at(w[0].0, w[0].1), at(w[1].0, w[1].1)))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        // (whose face and edge it is, the check does not ask)
        let face = body.faces().next().unwrap().id();
        let edge = body.edges().next().unwrap().id();
        let rim = WholeRim {
            end: face,
            slant: face,
            stock: BTreeSet::new(),
            aside: false,
            rim: vec![edge],
            asks: (0, None),
            crease: edge,
            own: None,
            at: Point3::ORIGIN,
            axes: [Vec3::Y, Vec3::Z],
            wall: Wall {
                at: Point3::ORIGIN,
                radius: 2.0,
                k: 0.0,
                seam: Vec3::X,
                tilt: 0.0,
            },
            form: Form {
                radius: Ivl::from(2.0),
                k: Ivl::from(0.0),
                t: Ivl::from(0.0),
                h: Ivl::from(1.0),
                axis: Ivl::from(0.0),
            },
            band: Band::Held(1.0),
        };
        let near = 3.603_501_218_757_356_3;
        let clear = |y: f64| {
            let (lo, hi) = (Point3::new(0.2, y, -0.5), Point3::new(2.2, y + 0.5, 0.0));
            let b = scx_num::extent3d::Extent3d::from_corners(lo, hi).unwrap();
            rim.off_band(&b.corners(), 1.0, 5e-6)
        };
        assert!(clear(near));
        // and it is the last bit: a hair nearer is not clear
        assert!(!clear(near - 1e-12));
    }

    /// A wall's frame carried along its own axis is the same wall. The cylinder's axis leans 2e-7
    /// from `F`'s normal through the origin; carried 2e6 mm, its frame's origin projected square
    /// onto `F` lay 0.4 mm off, and a round of 8 that leaves 0.1741523 mm of the slanted face
    /// (from the exact front section) read as one that uses it up.
    #[test]
    fn a_frame_carried_along_its_axis_is_the_same_wall() {
        let lean = 2e-7_f64;
        let axis = Vec3::new(0.0, -lean, (1.0 - lean * lean).sqrt());
        let f = Flat {
            at: Point3::new(0.0, 0.0, 0.0),
            out: Vec3::new(0.0, 0.0, 1.0),
        };
        let (t, r) = (0.3_f64, 8.0_f64);
        let q = (1.0 + t * t).sqrt();
        for way in [0.0, 2e6, -2e6] {
            let origin = Point3::new(0.0, 0.0, 0.0) + axis * way;
            let frame = Frame::new(origin, axis, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let s = Surface::Cylinder(
                Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap(),
            );
            let wall = wall_on(&s, f, 5e-7).unwrap();
            assert!(wall.at.y.abs() < 1e-8, "{way}: {:?}", wall.at);
            assert!((wall.tilt - lean).abs() < 1e-12, "{}", wall.tilt);
            let form = Form {
                radius: Ivl::from(wall.radius),
                k: Ivl::from(wall.k),
                t: Ivl::from(t),
                h: Ivl::from(0.9),
                axis: Ivl::from(wall.at.y - 3.0),
            };
            let left = form.slant_foot(Band::Ball(r)) - Ivl::from(r * t / ((1.0 + q) * q));
            // the closed form's wall stands square: within the lean over its height
            assert!((left.mid() - 0.174_152_3).abs() < 1e-5, "{way}: {left:?}");
        }
    }

    /// The top rim of a cylinder in three pieces, the first and last moved by `d0` and `d2`, and
    /// the edges left once the two cuts are joined.
    fn joined(d0: Vec3, d2: Vec3, owes: Option<Basis>) -> (Brep, Vec<EdgeId>) {
        let doc = scx_brep::Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let mm = Length::from_mm;
        let post = scx_make::cylinder(&frame, mm(10.0), mm(5.0), &mut cx)
            .unwrap()
            .body;
        let high = |b: &Brep, e: EdgeId| {
            let e = b.edge(e).unwrap();
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.frame().origin().z - 5.0).abs() < 1e-5)
        };
        let rim = post
            .edges()
            .map(scx_brep::Edge::id)
            .find(|e| high(&post, *e))
            .unwrap();
        let mut draft = post.edit();
        let (v, second) = draft.split_edge(rim, 1.0).unwrap();
        let (w, third) = draft.split_edge(second, 2.0).unwrap();
        for (e, d) in [(rim, d0), (third, d2)] {
            let g = draft.edge_mut(e).unwrap();
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } = &mut g.shape
            else {
                panic!("no circle")
            };
            let at = Frame::new(c.frame().origin() + d, z, Vec3::from(c.frame().x())).unwrap();
            *c = scx_curve::Circle::new(at, c.radius(), c.sense()).unwrap();
        }
        if let Some(basis) = owes {
            draft.edge_mut(rim).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(1e-7)).unwrap(),
                basis,
            }));
        }
        let body = draft.finish(&doc).unwrap().0;
        let out = one_rim(&body, &[v, w], 5e-7, &cx).unwrap().0;
        let left = out
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|e| high(&out, *e))
            .collect();
        (out, left)
    }

    /// Two joins in turn, both moving: the one record covers both moves, its certificate the same
    /// bound, and both faces keep their use. A sampled piece leaves the edge sampled.
    #[test]
    fn a_rim_of_three_pieces_records_both_moves() {
        // the first join moves the second piece 1e-8, the second the first piece 3e-8
        let (d0, d2) = (Vec3::new(1e-8, 0.0, 0.0), Vec3::new(-2e-8, 0.0, 0.0));
        let both = 3e-8;
        let (out, left) = joined(d0, d2, None);
        assert_eq!(left.len(), 1);
        let edge = out.edge(left[0]).unwrap();
        assert_eq!(edge.fins().count(), 2);
        let record = edge.accuracy().unwrap();
        let acc = record.acc.length().mm();
        // each join adds up the shift, the slip in angle it makes (its sine and cosine parts) and
        // the turn that slip leaves over: at most 2 + sqrt(2) times the shift
        let most = (1e-8 + both) * (2.0 + 2f64.sqrt());
        assert!(acc >= both && acc < most, "{acc}");
        assert!(
            matches!(record.basis, Basis::Unproven(c) if c.bound == record.acc.length()),
            "{record:?}"
        );
        let owed = Basis::Sampled {
            owed: Owed::PinRetry,
        };
        let (out, left) = joined(d0, d2, Some(owed));
        assert_eq!(left.len(), 1);
        let record = out.edge(left[0]).unwrap().accuracy().unwrap();
        assert_eq!(record.basis, owed);
        assert!(record.acc.length().mm() >= 1e-7 + both, "{record:?}");
    }

    /// Pieces that together run past a whole turn, here by 2e-9 of a radian, close no ring: the
    /// second join is refused and its vertex stays.
    #[test]
    fn a_ring_past_its_turn_stays_parted() {
        let (_, left) = joined(Vec3::new(1e-8, 0.0, 0.0), Vec3::new(0.0, 2e-8, 0.0), None);
        assert_eq!(left.len(), 2);
    }

    /// A piece further off than the approximation tolerance is not the same rim: its two ends stay
    /// vertices, and the joins it is not in are made.
    #[test]
    fn a_piece_too_far_off_stays() {
        let (_, left) = joined(Vec3::ZERO, Vec3::new(0.0, 0.0, 8e-7), None);
        assert_eq!(left.len(), 2);
    }

    /// The whole change is bounded, the common ends with it: arcs of one circle whose ends at the
    /// joint stand 5e-6 apart along it are moved by no less, though each lies on the other's circle.
    #[test]
    fn a_gap_along_the_circle_counts() {
        let arc = |a: f64, b: f64| Arc3 {
            centre: Vec3::ZERO,
            x: Vec3::new(50.0, 0.0, 0.0),
            y: Vec3::new(0.0, 50.0, 0.0),
            over: Extent1d::new(a, b).unwrap(),
        };
        let gap = 1e-7;
        let by = moved(&arc(0.0, 4.0), &arc(4.0 + gap, 5.0), &arc(0.0, 5.0)).unwrap();
        assert!(by >= 50.0 * gap && by < 51.0 * gap, "{by}");
        let by = moved(&arc(0.0, 4.0), &arc(4.0, 5.0), &arc(0.0, 5.0)).unwrap();
        assert!(by < 1e-12, "{by}");
    }
}
