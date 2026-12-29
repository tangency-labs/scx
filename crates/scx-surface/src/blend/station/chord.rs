// Written for solidcorex. Apache-2.0.
//! Whether the chord of a chamfer held from the edge stays inside its faces' sections (row
//! `PF6641`).

use scx_algo::bernstein::{Bounded, Bounded3};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::{Boundary, NurbsSurface};

use super::cover::Graph;
use super::{
    ABOVE, GAUSS8, Work, alone, heading, held_lengths, lead_on, seam_met, walk_section, wedge_read,
};
use crate::blend::{Blend, ChordCrossing, ChordError, RolledOff, StationError};
use crate::{Surface, SurfaceError};

/// How often a cubic is halved to settle its sign: past 2^-20 of a node's interval it touches
/// zero.
const HALVED: usize = 20;

/// A piece of a support's section: along `surface` from `from` to its point at `uv`; `off` on the
/// face the foot rolled off, 1 the last before its own, 2 the one before that (row `PF1992`).
#[derive(Clone, Copy)]
struct Leg<'a> {
    off: usize,
    surface: &'a Surface,
    from: Vec3,
    uv: Point2,
}

/// A section from the spine's point to its foot, a leg on each face it runs over.
struct Path<'a> {
    legs: Vec<Leg<'a>>,
    foot: Vec3,
}

impl Blend {
    /// The first section the chord is not clear of short of its foot, of the station at `t` with
    /// its feet at `uv`, by its support and which side of the seam it is on; `None` where the
    /// chord stays inside both, and for every size but a chamfer held from the edge. `tol` is how far apart
    /// two points are one. A section that only touches the chord, that runs along it at the foot,
    /// or that comes too near it to be told apart by halving is not clear of it either.
    ///
    /// Such a chamfer holds each foot its distance along its face's section from the spine's
    /// point `c`, however the face bends on the way. What it cuts off is the region between the
    /// two sections and the chord, so both sections run on `c`'s side of the chord from `c` to
    /// their feet. Where a face falls away and rises again, a foot past the valley sees the
    /// other one only through the face: the chord leaves the body and comes back, and no chamfer
    /// of that size is there.
    ///
    /// Read in the station's plane by the signed distance from the chord's line, at the points
    /// and slopes of the section at its ends and at the nodes its length is read at, by the cubic
    /// between each two: sampled, as the length is (`Owed::ChamferAlong`). At the foot the
    /// distance is zero and its slope decides. At a leg's start the slope is that of the plane's
    /// trace on the surface's tangent plane, by its normal there: a pole of a net, where the edge
    /// may run, has a normal and no partials to walk by (row `PF6850`). A
    /// plane's section is a straight line from `c`, which meets the chord at the foot alone.
    /// Where the wedge limits the chamfer (row `PF1992`: its chord brought to touch a face at the
    /// foot, short of the distances asked) the chord runs along that section at the foot by its
    /// law, and only what lies short of it is asked.
    ///
    /// # Errors
    ///
    /// [`StationError::NoSection`] where a section does not read; [`ChordError::Exhausted`] and
    /// [`ChordError::Stopped`] where `budget` runs out or `stop` is set, here or in the inversion
    /// of a seam's point.
    pub fn chord_crosses(
        &self,
        t: f64,
        uv: [Point2; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<ChordCrossing>, ChordError> {
        if !self.size().from_edge() {
            return Ok(None);
        }
        budget.charge(1)?;
        stop.check()?;
        let (c, d) = heading(self, t);
        let unread = |support| StationError::NoSection { t, support };
        let [uv0, uv1] = uv;
        let p0 = self
            .path(0, t, (c, d), uv0, tol, budget, stop)?
            .ok_or_else(|| unread(0))?;
        let p1 = self
            .path(1, t, (c, d), uv1, tol, budget, stop)?
            .ok_or_else(|| unread(1))?;
        // the chord's normal in the plane, toward the spine's point
        let across = d.cross(p1.foot - p0.foot);
        let from = (c - p0.foot).dot(across);
        let across = if from < 0.0 { -across } else { across };
        let work = &mut Work::new(budget, stop);
        let limited = self.limited_at((t, c, d), uv, tol, work);
        if let Some(end) = work.why() {
            return Err(end);
        }
        for (support, (path, limited)) in [p0, p1].iter().zip(limited).enumerate() {
            for (k, leg) in path.legs.iter().enumerate() {
                let end = match (k + 1 == path.legs.len(), limited) {
                    (false, _) => End::Seam,
                    (true, false) => End::Foot,
                    (true, true) => End::Limit,
                };
                if !leg
                    .stays((c, d), across, path.foot, end, tol, budget, stop)?
                    .ok_or_else(|| unread(support))?
                {
                    return Ok(Some(ChordCrossing {
                        support,
                        rolled_off: leg.off,
                    }));
                }
            }
        }
        Ok(None)
    }

    /// The support whose face the chord touches at its foot where the wedge limits the station at
    /// `t`, its feet at `uv`, on a link that narrows ([`Blend::narrowing_to`]); `None` where it
    /// touches neither.
    #[must_use]
    pub fn touched(&self, t: f64, uv: [Point2; 2], tol: f64) -> Option<usize> {
        let (c, d) = heading(self, t);
        alone(|work| self.limited_at((t, c, d), uv, tol, work))
            .iter()
            .position(|l| *l)
    }

    /// Per support, whether the chord touches that support's section at the foot (within `tol`)
    /// at the station at `t` of a link that narrows to an end ([`Blend::narrowing_to`]; no
    /// other's chord may touch a face at its foot): where the wedge limits the chamfer short of the length asked, and
    /// at the station the limit starts from, its length still the one asked.
    fn limited_at(
        &self,
        (t, c, d): (f64, Vec3, Vec3),
        uv: [Point2; 2],
        tol: f64,
        work: &mut Work<'_>,
    ) -> [bool; 2] {
        if self.narrows() == [false; 2] {
            return [false; 2];
        }
        let wedge = held_lengths(self, t, c, d, uv, work)
            .ok()
            .and_then(|held| wedge_read(self, t, c, d, uv, held, work));
        wedge.map_or([false; 2], |w| w.gap.map(|g| g.abs() <= tol))
    }

    /// The section of support `k` to its foot at `uv`; `None` where it does not read.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the inversion of the seam's point.
    #[allow(clippy::too_many_arguments)]
    fn path(
        &self,
        k: usize,
        t: f64,
        at: (Vec3, Vec3),
        uv: Point2,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Path<'_>>, ChordError> {
        let Some(support) = self.supports().get(k) else {
            return Ok(None);
        };
        let lead = support.lead_at(t);
        path_over((support.surface(), lead), 0, t, at, uv, tol, budget, stop)
    }
}

/// The section over `surface` to its point at `uv`, led over `lead`, itself led over the face
/// before it where the foot rolled off one after the other ([`RolledOff::before`]); `off` as
/// [`Leg::off`]. `None` where it does not read.
///
/// # Errors
///
/// The budget's and the stop's, from the inversion of a seam's point.
#[allow(clippy::too_many_arguments)]
fn path_over<'a>(
    (surface, lead): (&'a Surface, Option<&'a RolledOff>),
    off: usize,
    t: f64,
    (c, d): (Vec3, Vec3),
    uv: Point2,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Path<'a>>, ChordError> {
    let Some(foot) = surface.jet::<0>(uv, ABOVE).get(0, 0) else {
        return Ok(None);
    };
    let own = |from| Leg {
        off,
        surface,
        from,
        uv,
    };
    let whole = |from| Path {
        legs: vec![own(from)],
        foot,
    };
    let Some(lead) = lead else {
        return Ok(Some(whole(c)));
    };
    let (seam, s_at) = match seam_met(lead, surface, t, c, d, uv) {
        None => return Ok(None),
        // as the length: the section is the support's own
        Some(None) => return Ok(Some(whole(c))),
        Some(Some(at)) => at,
    };
    let x = seam - Point3::ORIGIN;
    if (x - c).length() <= tol {
        return Ok(Some(whole(x)));
    }
    let at_seam = match lead.surface.point_near(seam, lead.seed, budget, stop) {
        Ok(Some(at)) => at,
        Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
        Err(SurfaceError::Stopped) => return Err(ChordError::Stopped),
        Ok(None) | Err(_) => return Ok(None),
    };
    // the section's way on across the seam, as the length reads it ([`lead_on`])
    let Some(on) = lead_on(lead, at_seam, s_at, d) else {
        return Ok(None);
    };
    // the spine's point past the seam: nothing of the section is on the face rolled off
    if (x - c).dot(on) < 0.0 {
        return Ok(Some(whole(c)));
    }
    let before = lead.before.as_deref().filter(|b| b.holds(t));
    let first = path_over(
        (&lead.surface, before),
        off + 1,
        t,
        (c, d),
        at_seam,
        tol,
        budget,
        stop,
    )?;
    let Some(mut path) = first else {
        return Ok(None);
    };
    // a foot on the seam, or short of it by the faces' tolerance, ends the leg before it
    if (foot - x).length() <= tol || (foot - x).dot(on) < 0.0 {
        path.foot = x;
        return Ok(Some(path));
    }
    path.legs.push(own(x));
    path.foot = foot;
    Ok(Some(path))
}

/// How a leg ends: at a seam the section runs on across, at its foot on the chord, or at a foot
/// the wedge limits, where the section runs along the chord.
#[derive(Clone, Copy, PartialEq, Eq)]
enum End {
    Seam,
    Foot,
    Limit,
}

impl Leg<'_> {
    /// Whether the leg stays on the side `across` points to of the line through `on` square to
    /// `across`, `on` its foot where it ends there (`end`), `tol` how far apart two points are one.
    /// `None` where it does not read.
    ///
    /// Where the wedge limits the chamfer, a section all within `tol` of the chord runs along it
    /// and stays: into an end the faces turn tangent at the chamfer closes to nothing, and its
    /// last chords lie nearer the face than the station's feet are solved to.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from [`Self::leaving`].
    #[allow(clippy::too_many_arguments)]
    fn stays(
        &self,
        (c, d): (Vec3, Vec3),
        across: Vec3,
        on: Vec3,
        end: End,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, ChordError> {
        let side = |p: Vec3| (p - on).dot(across);
        let Some(last_point) = self.surface.jet::<0>(self.uv, ABOVE).get(0, 0) else {
            return Ok(None);
        };
        if matches!(self.surface, Surface::Plane(_)) {
            return Ok(Some(
                side(self.from) > 0.0 && (end != End::Seam || side(last_point) > 0.0),
            ));
        }
        // the distance and its rate by `tau`, from the foot back
        let mut read = Vec::with_capacity(GAUSS8.len() + 2);
        let mut work = Work::new(budget, stop);
        let last = walk_section(
            self.surface,
            (c, d),
            self.from,
            self.uv,
            &mut work,
            None,
            |tau, _, p, v| read.push((tau, side(p), v.dot(across))),
        );
        if let Some(end) = work.why() {
            return Err(end);
        }
        let Some(last) = last else {
            return Ok(None);
        };
        // how far from the start the nearest place read is
        let first = read.last().map_or(1.0, |&(tau, ..)| tau);
        let e = last_point - self.from;
        let leaving = self.leaving(d, e, (last, first), tol, budget, stop)?;
        let mut proof = Work::new(budget, stop);
        let own = || self.own_start((c, d), e, (last, first), tol, &mut proof);
        let result = leaving.map(|v| (self.from, v)).or_else(own);
        if let Some(end) = proof.why() {
            return Err(end);
        }
        let Some((start, leaving)) = result else {
            return Ok(None);
        };
        // the edge's point and the face's beside it: the one nearer the chord counts
        let from = side(self.from).min(side(start));
        read.push((0.0, from, leaving.dot(across)));
        if end == End::Limit
            && read
                .iter()
                .all(|(_, q, _)| q.abs() <= tol * across.length())
        {
            return Ok(Some(true));
        }
        Ok(clear(&read, end))
    }

    /// The section's own point at `tau = 0` and `dP/dtau` there, where the leg's start stands farther
    /// than `tol` off the surface: an edge's curve may, a fitted wall's by as much as the body allows
    /// (report 25210: 6.8e-6 mm for a `tol` of 5e-6), and that says nothing of the chord. By the walk's
    /// two equations from the nearest place read, `last` at `first`, so no tolerance picks it. `None`
    /// at a pole, which [`Self::leaving`] alone reads, and where the point is farther from the start
    /// than that place is along the chord unless a single branch is certified.
    fn own_start(
        &self,
        at: (Vec3, Vec3),
        e: Vec3,
        (last, first): (Point2, f64),
        tol: f64,
        work: &mut Work<'_>,
    ) -> Option<(Vec3, Vec3)> {
        if self.pole(last, tol).is_some() {
            return None;
        }
        let graph = Graph::new(self.surface, at, self.from, self.uv)?;
        let near = (first, last, graph.read(last, first, ABOVE)?);
        let start = graph.settled(graph.ahead(&near, 0.0), 0.0)?;
        let own = start.2;
        let miss = (own.p - self.from).length();
        if miss > first * e.length() {
            if !miss.is_finite() || miss >= e.length() {
                return None;
            }
            graph.one_branch(&start, last, self.uv, work)?;
        }
        Some((own.p, graph.along(&own)))
    }

    /// `dP/dtau` at the start of the section the plane square to `d` cuts, `tau` along `e` as
    /// [`walk_section`] has it: along `n x d`, `n` the surface's normal at the start. Read from the
    /// normal and not from the walk's own system because the normal is there at every start:
    /// where the partials vanish it is their limit ([`NurbsSurface::pole_normal`] at a pole,
    /// [`Surface::stalled_normal`] at a side the surface stands still across), and beside a pole
    /// the parameters turn too fast for the walk's step to follow. `last` is the parameters of the
    /// point nearest the start the walk read, at `first` of `tau`; the start's own are the foot found from there, at most
    /// `tol` from it. `None` where there is none, no normal, a pole of higher order or one
    /// with more than one tangent plane (which of its normals the section leaves by is not read), or
    /// the section starts square to `e`.
    ///
    /// A pole is read by what its net is. Where its side is one point exactly, the iso-lines have
    /// limit normals there, and those are read ([`one_plane`]). Where it is one point to rounding, as
    /// at most weighted nets' poles, it has none, and the section is read out to where the net is
    /// regular ([`one_plane_beside`]).
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the inversion of the start and from the pole's read.
    fn leaving(
        &self,
        d: Vec3,
        e: Vec3,
        (last, first): (Point2, f64),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, ChordError> {
        let normal = if let Some((net, side, at, into)) = self.pole(last, tol) {
            let pole = net.pole_normal(at.to_array(), into, 0.0);
            // a pole of higher order leaves by no field of first partials
            let Some(normal) = pole.ok().filter(|n| n.order == 1) else {
                return Ok(None);
            };
            let normal = Vec3::from_array(normal.normal);
            // the start then moves the section by at most `tol` over its run to the first node
            let Some(slopes) = Slopes::new(normal, (d, e)) else {
                return Ok(None);
            };
            let run = first * slopes.reach;
            let across = match side {
                Boundary::UMin | Boundary::UMax => at.x,
                Boundary::VMin | Boundary::VMax => at.y,
            };
            let held = if net.one_point_exactly(side.along(), across) {
                one_plane(net, side, slopes, tol / run, budget, stop)?
            } else {
                one_plane_beside(net, side, slopes, (self.from, run), tol, budget, stop)?
            };
            held.then_some(normal)
        } else {
            let start = Point3::ORIGIN + self.from;
            let on_start = |at: Point2| {
                let p = self.surface.jet::<0>(at, ABOVE).get(0, 0);
                p.is_some_and(|p| (p - self.from).length() <= tol)
            };
            let near = match self.surface.point_near(start, last, budget, stop) {
                Ok(at) => at.filter(|at| on_start(*at)),
                Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
                Err(SurfaceError::Stopped) => return Err(ChordError::Stopped),
                Err(_) => None,
            };
            let at = match near {
                Some(at) => at,
                // the walk's last parameters may lie outside the net or turns away from the
                // start beside a pole, where the search from them ends elsewhere or nowhere
                None => match self.surface.invert(start, None, None, budget, stop) {
                    Ok(found) => found.foot().at,
                    Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
                    Err(SurfaceError::Stopped) => return Err(ChordError::Stopped),
                    Err(_) => return Ok(None),
                },
            };
            let normal = self.surface.normal(at, ABOVE);
            let normal = normal.or_else(|| self.surface.stalled_normal(at));
            normal.map(UnitVec3::as_vec).filter(|_| on_start(at))
        };
        Ok(normal.and_then(|n| {
            let t = n.cross(d);
            let v = t * (e.dot(e) / e.dot(t));
            (v.x.is_finite() && v.y.is_finite() && v.z.is_finite()).then_some(v)
        }))
    }

    /// The pole the leg starts at: its net and side, the pole's parameters and the direction into the
    /// net there. A side of the net that is one point, the leg's start to `tol`, at the parameter along
    /// it of `last`. `None` where the leg starts at none.
    #[allow(clippy::type_complexity)]
    fn pole(
        &self,
        last: Point2,
        tol: f64,
    ) -> Option<(&NurbsSurface<3>, Boundary, Point2, [f64; 2])> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let (lo, hi) = (net.domain().min(), net.domain().max());
        let last = net.domain().clamp_point(last);
        Boundary::ALL.into_iter().find_map(|side| {
            if !self.surface.collapsed_side(side) {
                return None;
            }
            let (at, into) = match side {
                Boundary::UMin => (Point2::new(lo.x, last.y), [1.0, 0.0]),
                Boundary::UMax => (Point2::new(hi.x, last.y), [-1.0, 0.0]),
                Boundary::VMin => (Point2::new(last.x, lo.y), [0.0, 1.0]),
                Boundary::VMax => (Point2::new(last.x, hi.y), [0.0, -1.0]),
            };
            let point = self.surface.jet::<0>(at, ABOVE).get(0, 0)?;
            ((point - self.from).length() <= tol).then_some((&**net, side, at, into))
        })
    }
}

/// The slopes a section has in the plane square to `d` by the normals of its surface, told against
/// that of one normal `n`.
///
/// In that plane, by the unit vectors `e`, the way the section runs, and `f = d x e`, a normal `N`
/// gives the slope `-(N . e) / (N . f)`, a distance over a distance whatever the length of `d`, the
/// spine's speed. It is within `lean` of `n`'s where two forms linear in `N` have one sign, and
/// their sum, the divisor times `2 lean`, keeps `N . f` and `N` off zero.
struct Slopes {
    n: Vec3,
    e: Vec3,
    f: Vec3,
    /// How far along `e` the section runs for the whole of [`walk_section`]'s `tau`.
    reach: f64,
    slope: f64,
    /// The normals may all point the other way: one sign, the first value's.
    sign: Option<f64>,
}

impl Slopes {
    /// Of the section [`walk_section`] reads along `e` in the plane square to `d`, both of any
    /// length. With `p` the part of `e` in the plane, a point `x` along `p` and `y` square to it is at
    /// `tau |e|^2 = x |p|`. `None` where `d` has no direction or `p` is no more than its rounding.
    fn new(n: Vec3, (d, along): (Vec3, Vec3)) -> Option<Self> {
        let (_, d) = d.length_and_unit()?;
        let d = d.as_vec();
        let (whole, _) = along.length_and_unit()?;
        let p = along - d * along.dot(d);
        // twice: what is left along `d` by the first is a rounding of `along`, not of `p`
        let (part, e) = (p - d * p.dot(d)).length_and_unit()?;
        let e = e.as_vec();
        let f = d.cross(e);
        let reach = whole * (whole / part);
        // the unit of `d`, the product with it and the difference round by 6 epsilon of `along`
        let read = part > 8.0 * f64::EPSILON * whole && reach.is_finite();
        read.then(|| Self {
            n,
            e,
            f,
            reach,
            slope: -n.dot(e) / n.dot(f),
            sign: None,
        })
    }

    /// Whether every one of `normals` gives the slope of `n` to `lean`.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, by the halving.
    fn hold(
        &mut self,
        normals: &Bounded3,
        lean: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, ChordError> {
        let Self { e, f, slope, .. } = *self;
        for a in [e + f * (slope + lean), -(e + f * (slope - lean))] {
            let Some(form) = along(normals, a) else {
                return Ok(false);
            };
            let sign = *self.sign.get_or_insert_with(|| {
                let first = form.f.coefficients().first();
                first.map_or(1.0, |&c| 1.0_f64.copysign(c))
            });
            if !above_zero(&form.scale(sign), HALVED, budget, stop)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// How far, along `f`, the section stands at most from the line of slope [`Self::slope`] through
    /// a point, where the surface keeps within `slab` of the plane of normal `n` through it: a
    /// surface the plane of the section grazes says little of where it runs.
    fn off(&self, slab: f64) -> f64 {
        slab / self.n.dot(self.f).abs()
    }
}

/// `v . a`.
fn along(v: &Bounded3, a: Vec3) -> Option<Bounded> {
    let sum = v.x.scale(a.x).plus_scaled(&v.y, a.y).ok()?;
    sum.plus_scaled(&v.z, a.z).ok()
}

/// What a span of a pole's side is charged: the net it is cut from by its size.
fn span_work(net: &NurbsSurface<3>) -> u64 {
    1 + net.points().points().len() as u64 / 16
}

/// Whether every iso-line leaves the pole side `side` of `net` in one plane as the section sees it:
/// whichever of the pole's normals it leaves by, its slope is the one of `slopes`, to `lean`.
/// [`NurbsSurface::pole_normals`] are polynomials, so that is proved for every iso-line of the side,
/// their rounding counted. A control point alone tells nothing of it: beside the pole it may stand on
/// it, or lean far while the net is long the other way. The side must be one point exactly.
///
/// # Errors
///
/// The budget's and the stop's: each span is charged by the size of the net it is cut from, each
/// halving one unit.
fn one_plane(
    net: &NurbsSurface<3>,
    side: Boundary,
    mut slopes: Slopes,
    lean: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ChordError> {
    let Ok(mut normals) = net.pole_normals(side) else {
        return Ok(false);
    };
    loop {
        budget.charge(span_work(net))?;
        stop.check()?;
        match normals.next() {
            Some(Ok(normals)) if slopes.hold(&normals, lean, budget, stop)? => {}
            Some(_) => return Ok(false),
            None => return Ok(slopes.sign.is_some()),
        }
    }
}

/// Whether the section from `from`, at most `tol` from the side `side` of `net`, runs by the slope of
/// `slopes` to within `tol` over the length `run`, on a side that is one point to rounding alone. Of
/// normals at the side it says nothing, there are none to speak of; it reads the strip of the net
/// along the side out to a line where it is regular ([`NurbsSurface::beside_pole`]).
///
/// - The strip's far line keeps `2 tol` and more from `from`. The side is within `tol` of it, so
///   whichever way the section passes the side, over it or beside it, it starts in the strip.
/// - The strip is within a slab about the plane through `from` that `slopes` is of. That holds the
///   section in it, on every branch, to a distance of the slope's line ([`Slopes::off`]): the spread
///   of the side's own points, the start's miss and the net's bending are all in it.
/// - Where the section comes out through the far line, its slope there is the one of `slopes` to
///   `lean`, by the surface's own normals. Both together, over `run`, are `tol` at most.
///
/// Every span of the side is asked all three, its ends among it: the section may cross from one to
/// the next inside the strip, and is held there by each span's own slab.
///
/// # Errors
///
/// As [`one_plane`].
fn one_plane_beside(
    net: &NurbsSurface<3>,
    side: Boundary,
    mut slopes: Slopes,
    (from, run): (Vec3, f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ChordError> {
    let work = span_work(net);
    let clear = 2.0 * tol;
    // the net read about the start
    budget.charge(work)?;
    stop.check()?;
    let Ok(mut strip) = net.beside_pole(side, from.to_array(), clear) else {
        return Ok(false);
    };
    loop {
        budget.charge(work)?;
        stop.check()?;
        let piece = match strip.next() {
            Some(Ok(piece)) => piece,
            Some(Err(_)) => return Ok(false),
            None => return Ok(slopes.sign.is_some()),
        };
        let outside = || {
            let far = piece.far.dot_wide(&piece.far).ok()?;
            let weight = piece.far_weight.mul_wide(&piece.far_weight).ok()?;
            far.add_scaled(&weight, -clear * clear).ok()
        };
        let Some(outside) = outside() else {
            return Ok(false);
        };
        if !above_zero(&outside, HALVED, budget, stop)? {
            return Ok(false);
        }
        let Some(height) = along(&piece.points, slopes.n) else {
            return Ok(false);
        };
        let least = piece.weight.f.min_coefficient() - piece.weight.err;
        let slab = (height.f.max_abs_coefficient() + height.err) / least;
        let lean = (tol - slopes.off(slab)) / run;
        // nor where one is no number
        let room = least > 0.0 && lean > 0.0;
        if !room || !slopes.hold(&piece.normals, lean, budget, stop)? {
            return Ok(false);
        }
    }
}

/// Whether the polynomial `form` is above zero over its whole range, its rounding counted, by its
/// coefficients and `halved` halvings at most.
///
/// # Errors
///
/// The budget's and the stop's, by the halving.
fn above_zero(
    form: &Bounded,
    halved: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ChordError> {
    if !form.is_finite() {
        return Ok(false);
    }
    if form.f.min_coefficient() > form.err {
        return Ok(true);
    }
    // the end coefficients are values
    let c = form.f.coefficients();
    let ends = [c.first(), c.last()];
    if halved == 0 || ends.iter().any(|v| v.is_none_or(|&v| v <= form.err)) {
        return Ok(false);
    }
    budget.charge(1)?;
    stop.check()?;
    for half in &form.halves_u() {
        if !above_zero(half, halved - 1, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether a section stays clear of the chord's line by `read`: by `tau`, from the foot at 1 back to
/// the start at 0, its distance from the line and that by `tau`, twice where it crosses a line of its
/// surface, its rate on either side of it; `end` how it ends at 1. `None` where a value is not finite.
fn clear(read: &[(f64, f64, f64)], end: End) -> Option<bool> {
    // from the foot back: each cubic from the point nearer the start
    for (k, at) in read.windows(2).enumerate() {
        let &[(far, q1, v1), (near, q0, v0)] = at else {
            return None;
        };
        let third = (far - near) / 3.0;
        let end = if k == 0 { end } else { End::Seam };
        let q1 = if end == End::Seam { q1 } else { 0.0 };
        let v1 = if end == End::Limit { 0.0 } else { v1 };
        let cubic = [q0, q0 + v0 * third, q1 - v1 * third, q1];
        if !cubic.iter().all(|b| b.is_finite()) {
            return None;
        }
        if !positive(cubic, end, HALVED) {
            return Some(false);
        }
    }
    Some(true)
}

/// Whether the cubic of the Bernstein coefficients `b` stays above zero, but for its end where
/// that is zero: with its slope ([`End::Limit`]) or alone ([`End::Foot`]).
fn positive(b: [f64; 4], end: End, halved: usize) -> bool {
    let [b0, b1, b2, b3] = b;
    // before a zero end the cubic has the sign of the coefficient next to it that is not zero
    // by the end's kind
    let last = match end {
        End::Seam => b3,
        End::Foot => b2,
        End::Limit => b1,
    };
    if b0 <= 0.0 || last <= 0.0 {
        return false;
    }
    if b1 > 0.0 && (end == End::Limit || b2 > 0.0) {
        return true;
    }
    if halved == 0 {
        return false;
    }
    let mid = |a: f64, b: f64| 0.5 * (a + b);
    let (ab, bc, cd) = (mid(b0, b1), mid(b1, b2), mid(b2, b3));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    let m = mid(abc, bcd);
    positive([b0, ab, abc, m], End::Seam, halved - 1) && positive([m, bcd, cd, b3], end, halved - 1)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_algo::bernstein::Bernstein2;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::Plane;
    use crate::blend::{RolledOff, Section, Side, Size, Support};

    /// The sheet over `x` in `[-5, 5]` of the cubic through `z` at `y = from, from + 1, ..`:
    /// `y` is `from + 3 v`.
    fn sheet(from: f64, z: [f64; 4]) -> Surface {
        let mut net = Vec::new();
        for x in [-5.0, 5.0] {
            for (y, z) in [0.0, 1.0, 2.0, 3.0].into_iter().zip(z) {
                net.push([x, from + y, z]);
            }
        }
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 4, net).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The plane through the origin of normal `z`, its `u` along `x`.
    fn level() -> Surface {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        Surface::Plane(Plane::new(f))
    }

    const T: f64 = 0.3;
    /// The feet of [`led`]: the first by its face, the second one down the wall.
    fn feet(first: Point2) -> [Point2; 2] {
        [first, Point2::new(T, 1.0)]
    }

    /// A chamfer held from the `x` axis between the wall `y = 0` below it and `onto`, whose foot
    /// rolled off `off` over the seam `y = 3, z = 0`.
    fn led(off: Surface, seed: Point2, onto: Surface) -> Blend {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let line = |o| Curve::Line(Line::new(o, x).unwrap());
        let rail = || Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
        let wall = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap();
        let wall = Surface::Plane(Plane::new(wall));
        let lead = RolledOff {
            surface: Arc::new(off),
            seam: line(Point3::new(0.0, 3.0, 0.0)),
            span: [-5.0, 5.0],
            seed,
            on: [None; 2],
            fin: Sense::Reversed,
            vertex: None,
            before: None,
        };
        let mm = Length::from_mm;
        Blend::new(
            [
                Support::new(Arc::new(onto), Side::Front, rail()).led_by(lead),
                Support::new(Arc::new(wall), Side::Front, rail()),
            ],
            line(Point3::ORIGIN),
            Size::Chords([mm(4.0), mm(1.0)]),
            Section::Chord,
        )
        .unwrap()
    }

    fn crossing(blend: &Blend, first: Point2) -> Option<ChordCrossing> {
        blend
            .chord_crosses(T, feet(first), 1e-6, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    #[test]
    fn a_short_leg_needs_a_unique_section_when_its_edge_misses_the_first_node() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let cylinder = Surface::Cylinder(
            crate::Cylinder::new(frame, Length::from_mm(10.), Sense::Forward).unwrap(),
        );
        let stop = Stop::new();
        let try_start = |miss: f64, limit: u64| {
            let mut budget = Budget::new(limit);
            let mut work = Work::new(&mut budget, &stop);
            let leg = Leg {
                off: 0,
                surface: &cylinder,
                from: Vec3::new(10. + miss, 0., 0.),
                uv: Point2::new(0., 0.01),
            };
            let at = (leg.from, Vec3::Y);
            let graph = Graph::new(leg.surface, at, leg.from, leg.uv).unwrap();
            let e = leg.surface.jet::<0>(leg.uv, ABOVE).get(0, 0).unwrap() - leg.from;
            let (_, near, _) = graph.settled(leg.uv, 0.02).unwrap();
            assert!(miss > 0.02 * e.length());
            let found = leg.own_start(at, e, (near, 0.02), 5e-6, &mut work);
            (found, work.ended())
        };
        let (p, ended) = try_start(0.0005, 100);
        assert!(!ended);
        let (p, _) = p.unwrap();
        assert!((p.x - 10.).abs() < 1e-12 && p.y.abs() < 1e-12);
        assert!(try_start(0.0005, 0).1);
    }

    /// Report 25210: a wall the edge stands a few thousandths or hundredths of a micron off, as a
    /// fitted wall's edge does, still says whether the chord crosses it; one bulging over the chord is
    /// crossed either way.
    #[test]
    fn an_edge_off_its_wall_is_still_read() {
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        for off in [0.0, 6.8e-6, 5e-5] {
            for (bend, clear) in [(0.05, true), (-0.05, false)] {
                // z over x: 0 at both ends, up by half of `bend` between them; the start `off` above
                let net = [[0.0, 0.0], [0.5, bend], [1.0, 0.0]];
                let net = net
                    .iter()
                    .flat_map(|&[x, z]| [-1.0, 1.0].map(|y| [x, y, z]));
                let net = Net::new(3, 2, net.collect()).unwrap();
                let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let wall = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
                let leg = Leg {
                    surface: &wall,
                    from: Vec3::new(0.0, 0.0, off),
                    uv: Point2::new(1.0, 0.5),
                    off: 0,
                };
                // the chord comes to the foot from above the wall's own line, by a hundredth in one
                let across = Vec3::new(-0.01, 0.0, 1.0);
                let got = leg.stays(
                    (leg.from, Vec3::Y),
                    across,
                    Vec3::new(1.0, 0.0, 0.0),
                    End::Foot,
                    5e-6,
                    &mut free,
                    &stop,
                );
                assert_eq!(got.unwrap(), Some(clear), "{off} {bend}");
            }
        }
    }

    /// The leg the chord comes out through is the one named. The chord runs from `(0, -1)` in
    /// `(y, z)`. To a foot at `(4, 0)` on a level face it stands at -0.75 at `y = 1`: the sheet
    /// rolled off is at `-4 (4/9)` = -1.78 there with its control at -4, and at -0.44 with it at
    /// -1, which the chord clears; the level leg stays above it. With the level face rolled off,
    /// the foot at `y = 5.94` near the end of a sheet falling to `-4 (4/9)` at `y = 5`, only
    /// that sheet is crossed.
    #[test]
    fn the_leg_the_chord_crosses_is_named() {
        let near = Point2::new(0.5, 0.9);
        let on = Point2::new(T, 4.0);
        let deep = led(sheet(0.0, [0.0, -4.0, 0.0, 0.0]), near, level());
        let named = |rolled_off| {
            Some(ChordCrossing {
                support: 0,
                rolled_off,
            })
        };
        assert_eq!(crossing(&deep, on), named(1));
        let shallow = led(sheet(0.0, [0.0, -1.0, 0.0, 0.0]), near, level());
        assert_eq!(crossing(&shallow, on), None);
        let past = led(
            level(),
            Point2::new(T, 2.9),
            sheet(3.0, [0.0, 0.0, -4.0, 0.0]),
        );
        let foot = Point2::new((T + 5.0) / 10.0, 0.98);
        assert_eq!(crossing(&past, foot), named(0));
    }

    /// The sheet over `x` in `[-5, 5]` with `y = 3 v` whose section in `z` is the cubic spline with
    /// a triple knot at `v = a`: the cubic of the controls `0, dip, 0, 0` before it, zero after.
    fn dipping(a: f64, dip: f64) -> Surface {
        let ys = [0.0, a, 2.0 * a, 3.0 * a, 1.0 + 2.0 * a, 2.0 + a, 3.0];
        let mut net = Vec::new();
        for x in [-5.0, 5.0] {
            for (k, y) in ys.into_iter().enumerate() {
                net.push([x, y, if k == 1 { dip } else { 0.0 }]);
            }
        }
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = vec![0.0, 0.0, 0.0, 0.0, a, a, a, 1.0, 1.0, 1.0, 1.0];
        let v = KnotVector::new(3, v).unwrap();
        let net = Net::new(2, 7, net).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// A regular start's slope is read: the sheet dips between the edge and the first node of the
    /// walk, and is level at every node. At `v = a / 3` its `z` is `4 / 9` of the control, -1.33 at
    /// -3, where the chord from `(0, -1)` to `(4, 0)` stands at `-1 + a / 4`, -0.995; at -1 it is
    /// -0.44, above the chord.
    #[test]
    fn a_dip_before_the_first_node_is_read_by_the_starts_slope() {
        let (near, on) = (Point2::new(0.5, 0.9), Point2::new(T, 4.0));
        let deep = led(dipping(0.019, -3.0), near, level());
        let named = ChordCrossing {
            support: 0,
            rolled_off: 1,
        };
        assert_eq!(crossing(&deep, on), Some(named));
        let shallow = led(dipping(0.019, -1.0), near, level());
        assert_eq!(crossing(&shallow, on), None);
    }

    /// The slope a leg from the origin to `uv` starts with in the plane `x = 0`, its foot's point
    /// and whether it stays above the line through `on` along `y`.
    fn started(surface: &Surface, uv: Point2, on: Vec3) -> (Vec3, Vec3, Option<bool>) {
        let from = Vec3::ZERO;
        let leg = Leg {
            off: 0,
            surface,
            from,
            uv,
        };
        let (d, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        let e = surface.jet::<0>(uv, ABOVE).get(0, 0).unwrap();
        let last = Point2::new(uv.x, 0.1 * uv.y);
        let slope = leg.leaving(d, e, (last, GAUSS8[0].0), 1e-6, &mut free, &stop);
        let stays = leg.stays((from, d), up, on, End::Seam, 1e-6, &mut free, &stop);
        (slope.unwrap().unwrap(), e, stays.unwrap())
    }

    /// A net that stands still across its edge has no partial there and still a slope: the sheet of
    /// `(y, z) = 3 v^2 (1 - v) (3, a) + v^3 (3, 0)` leaves `v = 0` along `(3, a)`.
    #[test]
    fn a_start_the_net_stands_still_at_is_read_by_its_limit_normal() {
        for a in [0.0, -1.0] {
            let mut net = Vec::new();
            for x in [-5.0, 5.0] {
                for (y, z) in [(0.0, 0.0), (0.0, 0.0), (3.0, a), (3.0, 0.0)] {
                    net.push([x, y, z]);
                }
            }
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let net = Net::new(2, 4, net).unwrap();
            let still = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
            let on = Vec3::new(0.0, 0.0, -1.0);
            let (slope, e, stays) = started(&still, Point2::new(0.5, 0.5), on);
            let along = Vec3::new(0.0, 3.0, a);
            let want = along * (e.dot(e) / e.dot(along));
            assert!((slope - want).length() < 1e-6, "{a}: {slope:?} {want:?}");
            assert_eq!(stays, Some(true), "{a}");
        }
    }

    /// The sheet that leaves the pole `v = 0` by a different plane at each `u`:
    /// `(8 v (u - f), 3 v, -K (u - 3/4)^2 t (1 - t)^2)` with `t = v / a`, `a = 1/64` and
    /// `f = 1/4 + (4 t^3 - 3 t^4) / 2` to `v = a`, and `(8 v (u - 3/4), 3 v, 0)` past it. Its section
    /// at `x = 0` runs along `u = f`, from `u = 1/4` at the pole.
    fn sharp(k: f64) -> Surface {
        sharp_as(k, |_| ())
    }

    /// [`sharp`] with its net of three rows of eleven changed by `edit`.
    fn sharp_as(k: f64, edit: impl Fn(&mut [[f64; 3]])) -> Surface {
        let a = 1.0 / 64.0;
        let shift = [0.0, 0.0, 0.0, 0.0, 0.4, 0.5];
        let dip = [0.0, 0.2, 0.2, 0.1, 0.0, 0.0];
        let mut net = Vec::new();
        for (u, h) in [(0.0, 9.0 / 16.0), (0.5, -3.0 / 16.0), (1.0, 1.0 / 16.0)] {
            for ((t, s), z) in (0..6).map(|j| f64::from(j) / 5.0).zip(shift).zip(dip) {
                net.push([8.0 * a * (t * (u - 0.25) - s), 3.0 * a * t, -k * h * z]);
            }
            for j in 1..=5 {
                let v = a + (1.0 - a) * f64::from(j) / 5.0;
                net.push([8.0 * v * (u - 0.75), 3.0 * v, 0.0]);
            }
        }
        edit(&mut net);
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = [vec![0.0; 6], vec![a; 5], vec![1.0; 6]].concat();
        let v = KnotVector::new(5, v).unwrap();
        let net = Net::new(3, 11, net).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// At a sharp pole the section leaves by the plane of one iso-line, which the first node does
    /// not tell: there `u = 3/4`, where the sheet is level, and at the pole `u = 1/4`, where it falls
    /// at `-16 K` by `v`. At `K = 36` it is at `z = -1.140` at `v = a / 4`, under the chord's -0.997
    /// (t2, 1222oA), at 12 above it. Neither is read: both are refused by name. So are two nets whose
    /// row beside the pole looks level (t2, 1222pN): at `K = 72` with that row on the pole itself,
    /// a pole of higher order, its section at `z = -1.100` against the chord's -0.997; and at
    /// `K = 36` stretched along `x` by `2^27`, its section at `x = 0` the same as before.
    #[test]
    fn a_section_from_a_sharp_pole_is_refused() {
        let repeated = sharp_as(72.0, |net| {
            for row in net.chunks_mut(11) {
                row[1] = row[0];
            }
        });
        let stretched = sharp_as(36.0, |net| {
            for p in net {
                p[0] *= 134_217_728.0;
            }
        });
        for (k, sheet) in [
            ("36", sharp(36.0)),
            ("12", sharp(12.0)),
            ("repeated", repeated),
            ("stretched", stretched),
        ] {
            let blend = led(sheet, Point2::new(0.75, 0.9), level());
            let feet = [Point2::new(0.0, 4.0), Point2::new(0.0, 1.0)];
            let got = blend.chord_crosses(0.0, feet, 1e-6, &mut Budget::unlimited(), &Stop::new());
            let unread = StationError::NoSection { t: 0.0, support: 0 };
            assert_eq!(got, Err(ChordError::Station(unread)), "{k}");
        }
    }

    /// The fan `(s t, t, 1 + rise s)` over `spans` spans of `s`, its side `t = 0` a pole at
    /// `(0, 0, 1)` for `rise` zero, and what the leg up its middle from there reads in the plane
    /// square to `(1, 0, 1)`.
    fn fan(
        rise: f64,
        spans: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, ChordError> {
        let knots = |n: u32| {
            let inner = (0..=n).map(|k| f64::from(k) / f64::from(n));
            let all = core::iter::once(0.0).chain(inner).chain([1.0]).collect();
            KnotVector::new(1, all).unwrap()
        };
        let row = (0..=spans).map(|k| f64::from(k) / f64::from(spans));
        let net = row.flat_map(|s| [0.0, 1.0].map(|t| [s * t, t, 1.0 + rise * s]));
        let rows = usize::try_from(spans).unwrap() + 1;
        let net = Net::new(rows, 2, net.collect()).unwrap();
        let net = NurbsSurface::new(knots(spans), knots(1), net, None).unwrap();
        assert!(net.boundary_collapsed(Boundary::VMin, 0.0).unwrap());
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let leg = Leg {
            off: 0,
            surface: &Surface::Nurbs(Arc::new(net)),
            from: Vec3::new(0.0, 0.0, 1.0),
            uv: Point2::new(0.0, 1.0),
        };
        let (d, e) = (Vec3::new(half, 0.0, half), Vec3::new(0.0, 1.0, 0.0));
        leg.leaving(
            d,
            e,
            (Point2::new(0.5, 0.02), GAUSS8[0].0),
            1e-6,
            budget,
            stop,
        )
    }

    /// The fan is the plane `z = 1` and leaves its pole along `y`. With its side drawn out by one
    /// unit in the last place, a pole to rounding still, its normals at the side are level and not
    /// the ones it is approached by (t2, 1222qZ), yet `s (t + rise) = 0` is its section, along `y`
    /// too: read from the strip beside the side, not from the side.
    #[test]
    fn a_side_that_is_a_pole_to_rounding_alone_is_read_beside_it() {
        let free = &mut Budget::unlimited();
        let stop = Stop::new();
        for spans in [1, 7] {
            for rise in [0.0, f64::EPSILON] {
                let slope = fan(rise, spans, free, &stop).unwrap().unwrap();
                let along = Vec3::new(0.0, 1.0, 0.0);
                assert!((slope - along).length() < 1e-9, "{spans} {rise}: {slope:?}");
            }
        }
    }

    /// The bilinear net of the homogeneous rows `(0, 0, 10, 1), (0, 0, 7, w)` and
    /// `(0, 1, 10, 1), (w, w, 7, w)` at `w = 0.7` (t2, 1222tO): one control point at `t = 0` as
    /// numbers, its stored rows `2^-51` off one another and its normal there level. In the plane
    /// `x + z = 10` it is `s (w t + 7 - 10 w) = 0`, the line along `y`.
    #[test]
    fn a_pole_whose_stored_rows_round_is_read_beside_it() {
        let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let w = 0.7;
        let rows = [
            [0.0, 0.0, 10.0],
            [0.0, 1.0, 10.0],
            [0.0, 0.0, 7.0],
            [w, w, 7.0],
        ];
        let rows = Net::new(2, 2, rows.to_vec()).unwrap();
        let weights = Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap();
        let net = NurbsSurface::from_homogeneous(ends(), ends(), rows, weights).unwrap();
        assert!(net.pole_normals(Boundary::VMin).is_err());
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let leg = Leg {
            off: 0,
            surface: &Surface::Nurbs(Arc::new(net)),
            from: Vec3::new(0.0, 0.0, 10.0),
            uv: Point2::new(0.0, 1.0),
        };
        let (d, e) = (Vec3::new(half, 0.0, half), Vec3::new(0.0, 1.0, 0.0));
        let (mut free, last) = (Budget::unlimited(), Point2::new(0.5, 0.02));
        let slope = leg.leaving(d, e, (last, GAUSS8[0].0), 1e-6, &mut free, &Stop::new());
        let slope = slope.unwrap().unwrap();
        assert!((slope - e).length() < 1e-9, "{slope:?}");
    }

    /// The sharp sheet raised to `z = 10`, its pole one point exactly and with one of its points a
    /// unit in the last place off, either way: the strip beside a rounded pole tells its planes
    /// apart as the limits at an exact one do. Nearly flat, both read it level. At `K = 0.004` its
    /// section dips by 1.27e-4 at `v = a / 4`, before the first node, and a strip fits beside the
    /// pole. The spine's speed is no part of it: each is read the same at any (t2, 1222zH).
    #[test]
    fn a_sharp_pole_is_refused_beside_it_too() {
        for ulps in [0.0, 1.0, -1.0] {
            for (k, read) in [(36.0, false), (0.004, false), (1e-9, true)] {
                let sheet = sharp_as(k, |net| {
                    for p in &mut *net {
                        p[2] += 10.0;
                    }
                    net[11][2] += ulps * 8.0 * f64::EPSILON;
                });
                let Surface::Nurbs(net) = &sheet else {
                    unreachable!()
                };
                assert_eq!(net.pole_normals(Boundary::VMin).is_ok(), ulps == 0.0);
                let leg = Leg {
                    off: 0,
                    surface: &sheet,
                    from: Vec3::new(0.0, 0.0, 10.0),
                    uv: Point2::new(0.75, 0.5),
                };
                let (e, last) = (Vec3::new(0.0, 1.5, 0.0), Point2::new(0.75, 0.02));
                for speed in SPEEDS {
                    let (d, mut free) = (Vec3::new(speed, 0.0, 0.0), Budget::unlimited());
                    let slope =
                        leg.leaving(d, e, (last, GAUSS8[0].0), 1e-6, &mut free, &Stop::new());
                    let slope = slope.unwrap();
                    assert_eq!(slope.is_some(), read, "{k} {ulps} {speed}: {slope:?}");
                    if let Some(slope) = slope {
                        assert!((slope - e).length() < 1e-6, "{k} {ulps} {speed}: {slope:?}");
                    }
                }
            }
        }
    }

    /// Lengths a station's direction may have, the speed of its spine's parameter.
    const SPEEDS: [f64; 5] = [1e-9, 1e-3, 1.0, 1e4, 1e9];

    /// [`sharp`] from its pole at the origin: at `K = 36` its normals tell slopes up to 240 apart and
    /// the section dips to -1.140 before the first node, at any speed of the spine (t2, 1222zH: at 1e9
    /// it was read as level). Nearly flat it is read, at any speed too.
    #[test]
    fn a_sharp_pole_is_refused_at_any_speed_of_the_spine() {
        let [(first, _), ..] = GAUSS8;
        for (k, read) in [(36.0, false), (1e-9, true)] {
            let sheet = sharp(k);
            let leg = Leg {
                off: 0,
                surface: &sheet,
                from: Vec3::ZERO,
                uv: Point2::new(0.75, 1.0),
            };
            let (e, last) = (Vec3::new(0.0, 3.0, 0.0), Point2::new(0.75, first));
            for speed in SPEEDS {
                let (d, mut free) = (Vec3::new(speed, 0.0, 0.0), Budget::unlimited());
                let slope = leg.leaving(d, e, (last, GAUSS8[0].0), 1e-6, &mut free, &Stop::new());
                let slope = slope.unwrap();
                assert_eq!(slope.is_some(), read, "{k} {speed}: {slope:?}");
            }
        }
    }

    /// The axes slopes are told by are unit ones in the plane and the run is a distance in it: along
    /// `(3, 4, 0)` in the plane `x = 0` the section is at `y = tau 25 / 4`. A normal `(0, 3, 5)`
    /// slopes by `-3 / 5`. No direction, and an `e` square to the plane to rounding, are refused.
    #[test]
    fn slopes_are_told_in_distance_in_the_stations_plane() {
        let n = Vec3::new(0.0, 3.0, 5.0);
        let along = Vec3::new(3.0, 4.0, 0.0);
        for speed in SPEEDS {
            let slopes = Slopes::new(n, (Vec3::new(speed, 0.0, 0.0), along)).unwrap();
            assert_eq!(slopes.e, Vec3::new(0.0, 1.0, 0.0), "{speed}");
            assert_eq!(slopes.f, Vec3::new(0.0, 0.0, 1.0), "{speed}");
            assert!((slopes.reach - 6.25).abs() < 1e-14, "{speed}");
            assert!((slopes.slope + 0.6).abs() < 1e-15, "{speed}");
        }
        assert!(Slopes::new(n, (Vec3::ZERO, along)).is_none());
        let d = Vec3::new(1.0, 1.0, 1.0);
        assert!(Slopes::new(n, (d, d * 0.7)).is_none());
        assert!(Slopes::new(n, (d, Vec3::ZERO)).is_none());
    }

    /// Half a ball of 10 as an import may give it: one stored product of its pole's row a unit in the
    /// last place off, either way, in each coordinate. The section is in the plane `x = 0`, so `y` and
    /// `z` leave the row's points in it and `x` does not. All start along `y`, as the ball does.
    #[test]
    fn a_balls_pole_moved_by_a_rounding_is_read() {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = crate::Sphere::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
        let net = Surface::Sphere(ball).to_nurbs(&over).unwrap();
        let (free, stop) = (&mut Budget::unlimited(), Stop::new());
        let pole = Vec3::new(0.0, 0.0, 10.0);
        let foot = Vec3::new(0.0, 10.0 * fmath::sin(0.1), 10.0 * fmath::cos(0.1));
        let (d, e) = (Vec3::new(1.0, 0.0, 0.0), foot - pole);
        let (weighted, weights) = (net.weighted_points().unwrap(), net.weights().unwrap());
        let (rows, cols) = (weighted.nrows(), weighted.ncols());
        // the row at the pole's height, and one of its inner points
        let top = |i: usize| (net.points().get(i, cols - 1).unwrap()[2] - 10.0).abs() < 1e-12;
        assert!((0..rows).all(top));
        for i in [0, 1, rows - 1] {
            for axis in 0..3 {
                for way in [1.0, -1.0] {
                    let what = format!("row {i} axis {axis} way {way}");
                    let mut stored = weighted.points().to_vec();
                    let point = &mut stored[i * cols + cols - 1];
                    let unit = point[2].next_up() - point[2];
                    point[axis] += way * unit;
                    let moved = NurbsSurface::from_homogeneous(
                        net.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
                        net.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
                        Net::new(rows, cols, stored).unwrap(),
                        weights.clone(),
                    )
                    .unwrap();
                    assert!(moved.pole_normals(Boundary::VMax).is_err(), "{what}");
                    let s = Surface::Nurbs(Arc::new(moved));
                    let at = s.invert(Point3::ORIGIN + foot, None, None, free, &stop);
                    let near = Point3::ORIGIN + pole + e * 0.02;
                    let last = s.invert(near, None, None, free, &stop);
                    let leg = Leg {
                        off: 0,
                        surface: &s,
                        from: pole,
                        uv: at.unwrap().foot().at,
                    };
                    let last = last.unwrap().foot().at;
                    let slope = leg
                        .leaving(d, e, (last, GAUSS8[0].0), 1e-6, free, &stop)
                        .unwrap();
                    let slope = slope.unwrap_or_else(|| panic!("{what}: no slope"));
                    let want = Vec3::new(0.0, e.dot(e) / e.y, 0.0);
                    assert!((slope - want).length() < 1e-7, "{what}: {slope:?} {want:?}");
                }
            }
        }
    }

    /// The read of a pole pays for each span of its side by the size of the net, ends where the
    /// budget does and polls the stop.
    #[test]
    fn a_poles_read_is_charged_by_its_spans_and_polls_the_stop() {
        let free = Stop::new();
        // a pole exactly, and one to rounding
        for rise in [0.0, f64::EPSILON] {
            let mut whole = Budget::unlimited();
            assert!(fan(rise, 320, &mut whole, &free).unwrap().is_some());
            // 642 points: 41 units for each of the 320 spans and for the end
            assert!(whole.used() >= 321 * 41, "{}", whole.used());
            let mut short = Budget::new(whole.used() - 1);
            let got = fan(rise, 320, &mut short, &free);
            assert!(matches!(got, Err(ChordError::Exhausted(_))), "{got:?}");
            // out at the third charge, not after the side
            let mut few = Budget::new(100);
            let got = fan(rise, 320, &mut few, &free);
            assert!(matches!(got, Err(ChordError::Exhausted(e)) if e.limit == 100));
            assert!(few.used() < 200, "{}", few.used());
            let set = Stop::new();
            set.set();
            let got = fan(rise, 320, &mut Budget::unlimited(), &set);
            assert_eq!(got, Err(ChordError::Stopped));
        }
    }

    /// A ball of 10 whose edge runs through the pole of its frame, on itself and on its nets over
    /// half a turn and a whole one: from an edge at any angle from the pole, at it and on both
    /// sides, the section square to the edge starts along `y`, and the chord to a point 1 out along
    /// the radius is clear. At 5e-4 the walk of a net's parameters to the edge itself found no
    /// partials (CI, `Prove`).
    #[test]
    fn a_section_starts_at_and_beside_a_pole_as_everywhere() {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = crate::Sphere::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let net = |turn: f64| {
            let over = Extent2d::from_bounds(0.0, 0.0, turn, 1.0).unwrap();
            Surface::Nurbs(Arc::new(ball.to_nurbs(&over).unwrap()))
        };
        let (half, whole) = (net(0.5), net(1.0));
        let free = &mut Budget::unlimited();
        let stop = Stop::new();
        for (name, s) in [("ball", &ball), ("half", &half), ("whole", &whole)] {
            for angle in [
                0.0, 1e-12, 1e-9, 1e-8, 9e-8, 1.1e-7, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 1.6e-3, 3e-3,
                1e-2, 0.1, 0.5,
            ] {
                for angle in [angle, -angle] {
                    let what = format!("{name} {angle:e}");
                    let (sin, cos) = (fmath::sin(angle), fmath::cos(angle));
                    let c = Vec3::new(10.0 * sin, 0.0, 10.0 * cos);
                    let d = Vec3::new(cos, 0.0, -sin);
                    let foot = c * fmath::cos(0.1) + Vec3::new(0.0, 10.0 * fmath::sin(0.1), 0.0);
                    let at = s.invert(Point3::ORIGIN + foot, None, None, free, &stop);
                    let uv = at.unwrap().foot().at;
                    let leg = Leg {
                        off: 0,
                        surface: s,
                        from: c,
                        uv,
                    };
                    let e = foot - c;
                    let last = s.invert(Point3::ORIGIN + c + e * 0.02, None, None, free, &stop);
                    let last = last.unwrap().foot().at;
                    let slope = leg
                        .leaving(d, e, (last, GAUSS8[0].0), 1e-6, free, &stop)
                        .unwrap();
                    let want = Vec3::new(0.0, e.dot(e) / e.y, 0.0);
                    let slope = slope.unwrap_or_else(|| panic!("{what}: no slope"));
                    assert!((slope - want).length() < 1e-7, "{what}: {slope:?} {want:?}");
                    let across = d.cross(c * 1.1 - foot);
                    let across = across * (c - foot).dot(across).signum();
                    let stays = leg.stays((c, d), across, foot, End::Foot, 1e-6, free, &stop);
                    assert_eq!(stays, Ok(Some(true)), "{what}");
                }
            }
        }
    }

    /// The section of a ball of radius 10 on its net past the net's pole, from a point `back` short of
    /// it to one a tenth of a radian on, `beside` it by that angle: its arc is 1 long, however far the
    /// parameters jump on the way. Read along the parameters alone it came out as another length, or
    /// none.
    #[test]
    fn a_section_past_a_pole_has_its_own_length() {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = crate::Sphere::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let net = Surface::Nurbs(Arc::new(ball.to_nurbs(&over).unwrap()));
        let free = &mut Budget::unlimited();
        let stop = Stop::new();
        for back in [0.005, 0.017_453_3, 0.05, 0.09] {
            for beside in [0.0, 1e-9, 1e-6, 1e-4, 1e-3, 3e-3, 0.01, 0.03] {
                let (sin, cos) = (fmath::sin(beside), fmath::cos(beside));
                // the great circle through the pole's direction leant by `beside` about y
                let up = Vec3::new(sin, 0.0, cos);
                let on = |a: f64| up * (10.0 * fmath::cos(a)) + Vec3::Y * (10.0 * fmath::sin(a));
                let (c, foot) = (on(-back), on(0.1 - back));
                let d = Vec3::new(cos, 0.0, -sin);
                let at = net.invert(Point3::ORIGIN + foot, None, None, free, &stop);
                let got =
                    alone(|w| super::super::section_arc(&net, c, d, c, at.unwrap().foot().at, w));
                let off = got.map(|l| l - 1.0);
                assert!(
                    off.is_some_and(|x| x.abs() < 1e-9),
                    "{back} {beside}: {off:?}"
                );
            }
        }
    }

    /// A stop set, or a budget spent, while the seam's point is inverted on the sheet rolled off
    /// comes out as itself, never as a section with no answer.
    #[test]
    fn a_walk_cut_short_in_the_seams_inversion_says_why() {
        let b = led(
            sheet(0.0, [0.0, -1.0, 0.0, 0.0]),
            Point2::new(0.5, 0.9),
            level(),
        );
        let foot = Point2::new(T, 4.0);
        let set = Stop::new();
        set.set();
        // the leg's own read, past the poll each station starts with
        let got = b.path(
            0,
            T,
            heading(&b, T),
            foot,
            1e-6,
            &mut Budget::unlimited(),
            &set,
        );
        assert_eq!(got.err(), Some(ChordError::Stopped));
        let free = Stop::new();
        let walk =
            |budget: &mut Budget, stop: &Stop| b.chord_crosses(T, feet(foot), 1e-6, budget, stop);
        assert_eq!(
            walk(&mut Budget::unlimited(), &set),
            Err(ChordError::Stopped)
        );
        // one unit is the station's: the inversion's first step has none
        let mut one = Budget::new(1);
        let got = walk(&mut one, &free);
        assert!(matches!(got, Err(ChordError::Exhausted(e)) if e.limit == 1));
        let mut whole = Budget::unlimited();
        assert_eq!(walk(&mut whole, &free), Ok(None));
        assert!(whole.used() > 1);
        // and no limit under what the walk takes is read as anything but spent
        for limit in 0..whole.used() {
            let got = walk(&mut Budget::new(limit), &free);
            assert!(
                matches!(got, Err(ChordError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
    }

    /// Cubics by their Bernstein coefficients: above zero throughout, dipping below it between
    /// its ends, touching it, and ending at zero from above and from below.
    #[test]
    fn a_cubic_is_read_between_its_ends() {
        assert!(positive([1.0, 1.0, 1.0, 1.0], End::Seam, 20));
        // its middle is (1 - 3 + 3 (-1) + 1) / 8 < 0
        assert!(!positive([1.0, -1.0, -1.0, 1.0], End::Seam, 20));
        // its middle is (1 - 0.3 - 0.3 + 1) / 8 > 0, its inner coefficients below zero
        assert!(positive([1.0, -0.1, -0.1, 1.0], End::Seam, 20));
        // 3 (1 - 2 t)^2: a double zero at the middle
        assert!(!positive([3.0, -1.0, -1.0, 3.0], End::Seam, 20));
        assert!(positive([1.0, 1.0, 0.1, 0.0], End::Foot, 20));
        assert!(!positive([1.0, 1.0, -0.1, 0.0], End::Foot, 20));
        assert!(!positive([1.0, 1.0, 0.0, 0.0], End::Foot, 20));
        // (1 - t)^2: runs along zero at its end
        assert!(positive([1.0, 1.0 / 3.0, 0.0, 0.0], End::Limit, 20));
        assert!(!positive([1.0, -0.1, 0.0, 0.0], End::Limit, 20));
        // dips and comes back above zero before the zero end
        assert!(!positive([1.0, -2.0, 0.5, 0.0], End::Foot, 20));
    }

    /// Quadratics by their coefficients: `1 - 3 t (1 - t)` is 1/4 at its least with a coefficient
    /// below zero, `(1 - 2 t)^2` touches zero, and neither a value under the rounding nor one that is
    /// no number is above zero.
    #[test]
    fn a_form_is_read_above_zero_past_its_rounding() {
        let above_zero = |form: &Bounded, halved| {
            above_zero(form, halved, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let form = |c: [f64; 3], err| Bounded {
            f: Bernstein2::new(2, 0, c.to_vec()).unwrap(),
            err,
        };
        assert!(above_zero(&form([1.0, -0.5, 1.0], 0.0), HALVED));
        assert!(above_zero(&form([1.0, -0.5, 1.0], 0.2), HALVED));
        assert!(!above_zero(&form([1.0, -0.5, 1.0], 0.3), HALVED));
        assert!(!above_zero(&form([1.0, -1.0, 1.0], 0.0), HALVED));
        assert!(!above_zero(&form([1.0, f64::NAN, 1.0], 0.0), HALVED));
        assert!(!above_zero(&form([0.0; 3], 0.0), HALVED));
    }
}
