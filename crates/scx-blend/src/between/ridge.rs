// Written for solidcorex. Apache-2.0.
//! The filling under a [`Crest`], as a closed body: the rounds in front and behind cut off along
//! the ridge they meet in.
//!
//! A round's own surface folds over itself between the saddle and the ridge ([`super::crest`]),
//! and there it lies behind the ridge, where the filling does not reach. The body is still to be
//! sound face by face, its surfaces whole and not only within their edges. So each round is made
//! of up to three surfaces: its own net ([`sheet`]) from below the fold downwards, and beside each
//! wall the crest runs out over a *wing* from the saddle to that net. A wing is the same round
//! from the wall to the crest alone: its sections are the exact arcs from the contact to the place
//! where the arc meets the plane through both axes, so the crest is a side of its box and it holds
//! nothing behind. Wings and nets meet along an arc of both and are tangent there.
//!
//! In front and behind stay two faces also where the wings join over the saddle's arc, smooth:
//! one face would hold the ridge as a slit from its middle to its side.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Blend;

use super::crest::{Crest, Top};
use super::sheet::{
    DEGREE, END, Filling, PAST, Parts, Rounds, Shop, along_wall, circle, facing, fitted, rolled,
    row, sheet, through,
};
use super::track::{Run, Track};
use super::{BetweenError, one};

/// How many of a ridged filling's rounds are the nets of [`sheet`], with their proof: the first,
/// before the wings, which owe theirs ([`scx_num::cert::Owed::RidgeWingNet`]).
pub(super) const WHOLE: usize = 2;

/// A curve on a surface, with the bound on its distance from its edge.
type Lying = (Curve2, f64);

/// A round's face while its edges are found: each with its pcurve where that is known.
struct Panel {
    surface: Surface,
    /// Whether the surface's front faces the ball.
    front: Sense,
    blend: Blend,
    edges: Vec<(usize, Option<Lying>)>,
}

/// A round's own net: its face, and its rails with the bound on their distance from the walls.
struct Main {
    panel: Panel,
    rails: [(Curve, f64); 2],
    bound: f64,
}

/// The edges of the filling beside one wall.
struct Shore {
    /// The corners on the lower plane, in front and behind, and on the upper one.
    low: [usize; 2],
    top: Option<[usize; 2]>,
    /// Where the ridge between the rounds' own nets ends, and the place on the arc there.
    knee: (usize, f64),
    /// The wings, in front before behind.
    wings: Vec<Panel>,
    /// The edges on the wall, and those on the upper plane.
    wall: Vec<usize>,
    level: Vec<usize>,
}

fn lost() -> BetweenError {
    BetweenError::Definition
}

fn extent(a: f64, b: f64) -> Result<Extent1d, BetweenError> {
    Extent1d::new(a.min(b), a.max(b)).ok_or_else(lost)
}

/// `p`, in front or, for `half` 1, behind.
fn to_half(half: usize, p: Vec3) -> Vec3 {
    if half == 0 {
        p
    } else {
        Vec3::new(p.x, -p.y, p.z)
    }
}

/// `over` as it is, or, for `half` 1, on the other side of the saddle.
fn to_run(half: usize, over: Extent1d) -> Result<Extent1d, BetweenError> {
    if half == 0 {
        Ok(over)
    } else {
        extent(-over.max(), -over.min())
    }
}

/// The filling under `crest` between the heights `levels`.
pub(super) fn ridged(
    shop: &mut Shop<'_>,
    crest: &Crest,
    levels: [f64; 2],
) -> Result<Filling, BetweenError> {
    let [low, high] = levels;
    let track = crest.track;
    let mut build = Build {
        crest,
        high,
        feet: [0.0; 2],
        parts: Parts::default(),
        shop,
    };
    for (foot, s) in build.feet.iter_mut().zip(END) {
        *foot = track.at_level(Run::Over, s, low).ok_or_else(lost)?;
    }
    let mut mains = build.mains()?;
    let [front, behind] = &mut mains;
    let shores = [
        build.shore(0, [front, behind])?,
        build.shore(1, [front, behind])?,
    ];
    let Build {
        mut parts, shop, ..
    } = build;
    let rounds = Rounds::Crest(*crest);
    // the ridge between the nets, and the curves on the lower plane
    let unit = extent(0.0, 1.0)?;
    let [(from, a), (to, b)] = [0, 1].map(|i| one(&shores, i).knee);
    let seat = shop.seat;
    let ridge = |t: f64| Some(seat.place(crest.over(a + (b - a) * t)?));
    let ridge = through(shop, &ridge, unit, [None; 2])?;
    let ridge = parts.edge(ridge, unit, [from, to]);
    let mut bottom = Vec::with_capacity(4);
    for (half, main) in mains.iter_mut().enumerate() {
        let across = |t: f64| Some(seat.place(rounds.level_point(half, 1.0 - 2.0 * t, low)?));
        let ends = [0, 1].map(|i| along_wall(shop, &rounds, (half, i), low));
        let curve = through(shop, &across, unit, ends)?;
        let ends = [0, 1].map(|i| *one(&one(&shores, i).low, half));
        let edge = parts.edge(curve, unit, ends);
        main.panel.edges.extend([(ridge, None), (edge, None)]);
        bottom.push(edge);
    }
    // the walls' circles
    let mut flats = vec![(low, false, bottom)];
    let mut walls = [Vec::new(), Vec::new()];
    let mut blends = Vec::with_capacity(6);
    let [front, behind] = mains;
    let mut panels = vec![front.panel, behind.panel];
    for ((i, shore), wall) in shores.into_iter().enumerate().zip(&mut walls) {
        *wall = shore.wall;
        let mut add = |z: f64, corners: [usize; 2]| {
            let feet = [0, 1].map(|half| rounds.level_point(half, *one(&END, i), z));
            let [Some(front), Some(behind)] = feet else {
                return Err(lost());
            };
            let (curve, over) = circle(shop, &rounds, (i, z), [front, behind]).ok_or_else(lost)?;
            // counter-clockwise about the axes, A's runs from behind to in front
            let [from, to] = if i == 0 { [1, 0] } else { [0, 1] };
            let edge = parts.edge(curve, over, [*one(&corners, from), *one(&corners, to)]);
            wall.push(edge);
            Ok(edge)
        };
        let edge = add(low, shore.low)?;
        if let Some((_, _, bottom)) = flats.first_mut() {
            bottom.push(edge);
        }
        if let Some(top) = shore.top {
            let mut edges = shore.level;
            edges.push(add(high, top)?);
            flats.push((high, true, edges));
        }
        panels.extend(shore.wings);
    }
    for panel in panels {
        let edges: Vec<usize> = panel.edges.iter().map(|e| e.0).collect();
        let ring = parts.ring(&edges).ok_or_else(lost)?;
        let mut uses = Vec::with_capacity(ring.len());
        for (edge, sense) in ring {
            let known = panel.edges.iter().find(|e| e.0 == edge);
            let (pcurve, bound) = match known.and_then(|e| e.1.clone()) {
                Some(known) => known,
                None => shop.pcurve(&parts, edge, &panel.surface)?,
            };
            uses.push(parts.lies(edge, sense, pcurve, bound)?);
        }
        parts.face(panel.surface, uses, panel.front);
        blends.push(panel.blend);
    }
    parts.walls(shop, &walls)?;
    parts.planes(shop, &flats)?;
    parts.close(shop, blends)
}

/// The filling while its rounds are made.
struct Build<'a, 's> {
    crest: &'a Crest,
    /// The upper plane's height.
    high: f64,
    /// The sections that leave the two walls at the lower one.
    feet: [f64; 2],
    parts: Parts,
    shop: &'a mut Shop<'s>,
}

impl Build<'_, '_> {
    fn run(&self) -> (Track, Run) {
        (self.crest.track, Run::Over)
    }

    /// The corners at `s` of the arcs at `p` in front and behind.
    fn corners(&mut self, p: f64, s: f64) -> Result<[usize; 2], BetweenError> {
        let at = self.crest.at(p, s).ok_or_else(lost)?;
        Ok([0, 1].map(|half| self.parts.point(self.shop.at(to_half(half, at)))))
    }

    /// The crest's corner where the arc at `p` meets it at `s`.
    fn corner(&mut self, p: f64, s: f64) -> Result<usize, BetweenError> {
        let at = self.crest.in_plane(p, s).ok_or_else(lost)?;
        Ok(self.parts.point(self.shop.at(at)))
    }

    /// The rounds' own nets, from the wings down to a little below the lower plane.
    fn mains(&mut self) -> Result<[Main; 2], BetweenError> {
        let crest = self.crest;
        let [a, b] = self.feet;
        let far = a.max(b);
        // the sections their corners stand on: on the walls below and above, and the first of
        // all, on the crest
        let mut stands = vec![a, b];
        let mut first = f64::INFINITY;
        for end in &crest.ends {
            let from = end.wing(crest.join);
            if let Top::Plane { peak: [p, _], foot } = end {
                first = first.min(from.map_or(*p, |_| crest.join));
                if *foot > crest.join {
                    stands.push(*foot);
                }
            } else {
                first = crest.join;
            }
        }
        // with no wings there is room above
        let start = (first - PAST * (far - first)).max(crest.join);
        let over = extent(start, far + PAST * (far - start))?;
        let run = self.run();
        let mut main = |half: usize| {
            let sign = if half == 0 { 1.0 } else { -1.0 };
            let stands: Vec<f64> = stands.iter().map(|p| p * sign).collect();
            let made = sheet(self.shop, run, to_run(half, over)?, &stands)?;
            Ok::<Main, BetweenError>(Main {
                panel: Panel {
                    surface: made.surface,
                    front: made.front,
                    blend: made.blend,
                    edges: Vec::new(),
                },
                rails: made.rails,
                bound: made.bound,
            })
        };
        Ok([main(0)?, main(1)?])
    }

    /// The corners, edges and wings beside the wall of side `i`; the edges of `mains` there are
    /// added to them.
    fn shore(&mut self, i: usize, mains: [&mut Main; 2]) -> Result<Shore, BetweenError> {
        let crest = self.crest;
        let join = crest.join;
        let contact = *one(&END, i);
        let foot = *one(&self.feet, i);
        let end = *one(&crest.ends, i);
        let low = self.corners(foot, contact)?;
        let (top, peak) = match end {
            Top::Wall => (None, self.corner(0.0, contact)?),
            Top::Plane { peak: [p, s], foot } => {
                (Some(self.corners(foot, contact)?), self.corner(p, s)?)
            }
        };
        let mut out = Shore {
            low,
            top,
            knee: (peak, contact),
            wings: Vec::with_capacity(2),
            wall: Vec::with_capacity(5),
            level: Vec::with_capacity(4),
        };
        let from = end.wing(join);
        if let (None, Some(top), Top::Plane { peak: at, foot }) = (from, top, end) {
            // the crest ends on the upper plane below where the wings would
            let [_, s] = at;
            out.knee = (peak, s);
            for (half, main) in mains.into_iter().enumerate() {
                let top = *one(&top, half);
                let edge = self.level_from((half, i), s, [peak, top])?;
                main.panel.edges.push((edge, None));
                out.level.push(edge);
                let rail = self.rail(main, (half, i), foot, [top, *one(&low, half)])?;
                out.wall.push(rail);
            }
            return Ok(out);
        }
        let from = from.ok_or_else(lost)?;
        // the section between the wings and the nets, from the wall or the upper plane to the
        // ridge
        let high = self.high;
        let (joint_at, split) = match end {
            Top::Plane { foot, .. } if foot > join => {
                let s = crest.track.arc_at_level(join, i, high);
                (s.ok_or_else(lost)?, true)
            }
            _ => (contact, false),
        };
        let joint = self.corners(join, joint_at)?;
        let knee = crest.meets(join, i).ok_or_else(lost)?;
        out.knee = (self.corner(join, knee)?, knee);
        let over = extent(0.5 * from, join)?;
        let nets = [self.wing((i, 0), over)?, self.wing((i, 1), over)?];
        let [front, behind] = &nets;
        let mut panels = [self.panel(front, 0, over)?, self.panel(behind, 1, over)?];
        self.crest_edges(i, front, [peak, out.knee.0], &mut panels)?;
        for (((half, main), net), panel) in
            mains.into_iter().enumerate().zip(&nets).zip(&mut panels)
        {
            let joint = *one(&joint, half);
            // the section between them
            let v = self.on_wing(i, join, joint_at).ok_or_else(lost)?;
            let section = iso(net, ParamAxis::U, join)?;
            let over = extent(v, 1.0)?;
            let edge = self.parts.edge(section, over, [joint, out.knee.0]);
            panel.edges.push((edge, across(join)));
            main.panel.edges.push((edge, None));
            // down the wall, and before that along the upper plane where the crest ends on it
            let bottom = *one(&low, half);
            let rail = match (end, top) {
                (Top::Plane { peak: [p, _], foot }, Some(top)) if split => {
                    let top = *one(&top, half);
                    let edge = self.level((half, i), [p, join], [peak, joint])?;
                    panel.edges.push((edge, None));
                    out.level.push(edge);
                    let edge = self.level((half, i), [join, foot], [joint, top])?;
                    main.panel.edges.push((edge, None));
                    out.level.push(edge);
                    self.rail(main, (half, i), foot, [top, bottom])?
                }
                (end, top) => {
                    let (start, corner) = match (end, top) {
                        (Top::Plane { peak: [p, _], foot }, Some(top)) => {
                            let top = *one(&top, half);
                            let edge = self.level((half, i), [p, foot], [peak, top])?;
                            panel.edges.push((edge, None));
                            out.level.push(edge);
                            (foot, top)
                        }
                        _ => (0.0, peak),
                    };
                    let rail = iso(net, ParamAxis::V, 0.0)?;
                    let edge = self.parts.edge(rail, extent(start, join)?, [corner, joint]);
                    panel.edges.push((edge, row(0.0).map(|c| (c, 0.0))));
                    out.wall.push(edge);
                    self.rail(main, (half, i), join, [joint, bottom])?
                }
            };
            out.wall.push(rail);
        }
        out.wings.extend(panels);
        Ok(out)
    }

    /// The part of `main`'s rail on side `i` between the section `from` and the lower plane, with
    /// its `ends` from above.
    fn rail(
        &mut self,
        main: &mut Main,
        (half, i): (usize, usize),
        from: f64,
        [above, below]: [usize; 2],
    ) -> Result<usize, BetweenError> {
        let (curve, v) = one(&main.rails, i);
        let over = to_run(half, extent(from, *one(&self.feet, i))?)?;
        let ends = if half == 0 {
            [above, below]
        } else {
            [below, above]
        };
        let edge = self.parts.edge(curve.clone(), over, ends);
        let lying = row(*v).map(|c| (c, main.bound));
        main.panel.edges.push((edge, lying));
        Ok(edge)
    }

    /// The curve on the upper plane of the round of `half` beside side `i`, from the place `from`
    /// on the sections' arcs to the wall.
    fn level_from(
        &mut self,
        (half, i): (usize, usize),
        from: f64,
        ends: [usize; 2],
    ) -> Result<usize, BetweenError> {
        let (seat, high) = (self.shop.seat, self.high);
        let rounds = Rounds::Crest(*self.crest);
        let to = *one(&END, i);
        let curve = |t: f64| {
            let at = rounds.level_point(half, from + (to - from) * t, high)?;
            Some(seat.place(at))
        };
        let along = along_wall(self.shop, &rounds, (half, i), high).ok_or_else(lost)?;
        let unit = extent(0.0, 1.0)?;
        let curve = through(self.shop, &curve, unit, [None, Some(along)])?;
        Ok(self.parts.edge(curve, unit, ends))
    }

    /// The curve on the upper plane over the sections `[from, to]` of the round of `half` beside
    /// side `i`.
    fn level(
        &mut self,
        (half, i): (usize, usize),
        [from, to]: [f64; 2],
        ends: [usize; 2],
    ) -> Result<usize, BetweenError> {
        let (crest, high) = (self.crest, self.high);
        let Top::Plane { foot, .. } = *one(&crest.ends, i) else {
            return Err(lost());
        };
        let seat = self.shop.seat;
        let curve = |p: f64| {
            let at = if p >= foot {
                crest.at(p, *one(&END, i))?
            } else {
                crest.at(p, crest.track.arc_at_level(p, i, high)?)?
            };
            Some(seat.place(to_half(half, at)))
        };
        // where it runs into the wall it touches the wall's circle
        let along = (to >= foot)
            .then(|| {
                along_wall(self.shop, &Rounds::Crest(*crest), (half, i), high).ok_or_else(lost)
            })
            .transpose()?;
        let over = extent(from, to)?;
        let curve = through(self.shop, &curve, over, [None, along])?;
        Ok(self.parts.edge(curve, over, ends))
    }

    /// The crest beside side `i`, from `peak` to `knee`: two edges, over the saddle and the ridge
    /// from its tip on, or the ridge alone where the crest ends below its tip. `front` is the net
    /// in front; the edges are of both `wings`.
    fn crest_edges(
        &mut self,
        i: usize,
        front: &NurbsSurface<3>,
        [peak, knee]: [usize; 2],
        wings: &mut [Panel; 2],
    ) -> Result<(), BetweenError> {
        let crest = self.crest;
        let join = crest.join;
        let start = match one(&crest.ends, i) {
            Top::Wall => *one(&END, i),
            Top::Plane { peak: [p, _], .. } if *p > 0.0 => {
                let ridge = iso(front, ParamAxis::V, 1.0)?;
                let edge = self.parts.edge(ridge, extent(*p, join)?, [peak, knee]);
                for wing in wings {
                    wing.edges.push((edge, row(1.0).map(|c| (c, 0.0))));
                }
                return Ok(());
            }
            Top::Plane { peak: [_, s], .. } => *s,
        };
        let tip = crest.meets(0.0, i).ok_or_else(lost)?;
        let tip = self.corner(0.0, tip)?;
        let over = extent(self.on_wing(i, 0.0, start).ok_or_else(lost)?, 1.0)?;
        let arc = iso(front, ParamAxis::U, 0.0)?;
        let arc = self.parts.edge(arc, over, [peak, tip]);
        // The ridge leaves its tip with the square of `p`: by `p` it would stand still there.
        let seat = self.shop.seat;
        let ridge = |t: f64| {
            let p = join * t.sqrt();
            Some(seat.place(crest.in_plane(p, crest.meets(p, i)?)?))
        };
        let unit = extent(0.0, 1.0)?;
        let ridge = through(self.shop, &ridge, unit, [None; 2])?;
        // `t` as near as moves a point by the fits' own aim: the ridge falls by `join^2` over it
        // and runs sideways by about as much as the ball is large
        let aim = self.shop.fine() / (join * join + crest.track.size);
        let line = root_line(join, aim).ok_or_else(lost)?;
        let ridge = self.parts.edge(ridge, unit, [tip, knee]);
        for wing in wings {
            let bound = self.shop.gap(&self.parts, ridge, &wing.surface, &line)?;
            wing.edges
                .extend([(arc, across(0.0)), (ridge, Some((line.clone(), bound)))]);
        }
        Ok(())
    }

    /// A wing: the round's own surface beside the wall of side `i`, in front (`half` 0) or
    /// behind, over the sections `over`, from its contact with the wall to the crest.
    fn wing(
        &mut self,
        (i, half): (usize, usize),
        over: Extent1d,
    ) -> Result<NurbsSurface<3>, BetweenError> {
        /// The knots of a section: two arcs of three control points each.
        const KNOTS: [f64; 8] = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
        const ALONG: usize = 5;
        let (seat, crest) = (self.shop.seat, self.crest);
        let points = |p: f64| -> Option<[f64; 4 * ALONG]> {
            let station = crest.track.station(Run::Over, p)?;
            let (from, to) = (*one(&END, i), crest.meets(p, i)?);
            let quarter = 0.25 * (to - from);
            let out = 1.0 / fmath::cos(station.half * quarter);
            let mut row = [0.0; 4 * ALONG];
            for (k, point) in row.as_chunks_mut::<4>().0.iter_mut().enumerate() {
                let on = station.on_arc(from + quarter * k as f64);
                // one between two of the arc's points stands where their tangents meet
                let reach = if k % 2 == 1 { out } else { 1.0 };
                let mut at = station.centre + (on - station.centre) * reach;
                if k + 1 == ALONG || p == 0.0 {
                    at.y = 0.0;
                }
                let [x, y, z] = seat.place(to_half(half, at)).to_vec().to_array();
                let weight = 1.0 / reach;
                *point = [x * weight, y * weight, z * weight, weight];
            }
            Some(row)
        };
        let aim = self.shop.fine();
        let net = fitted(self.shop, &points, over, aim, [None; 2])?;
        let rows = net.points().len();
        let all = || net.points().iter().flat_map(|r| r.as_chunks::<4>().0);
        let weights = Net::new(rows, ALONG, all().map(|[_, _, _, w]| *w).collect());
        let points = Net::new(
            rows,
            ALONG,
            all().map(|[x, y, z, _]| [*x, *y, *z]).collect(),
        );
        let (Ok(weights), Ok(points), Ok(v)) =
            (weights, points, KnotVector::new(2, KNOTS.to_vec()))
        else {
            return Err(lost());
        };
        NurbsSurface::from_homogeneous(net.knot_vector().clone(), v, points, weights)
            .map_err(|_| lost())
    }

    /// The face of a wing's `net` over the sections `over`.
    fn panel(
        &mut self,
        net: &NurbsSurface<3>,
        half: usize,
        over: Extent1d,
    ) -> Result<Panel, BetweenError> {
        let surface = Surface::Nurbs(Arc::new(net.clone()));
        let run = self.run();
        let station = run.0.station(run.1, over.mid()).ok_or_else(lost)?;
        let ball = self.shop.at(to_half(half, station.centre));
        Ok(Panel {
            front: facing(&surface, Point2::new(over.mid(), 0.5), ball).ok_or_else(lost)?,
            surface,
            blend: rolled(self.shop, run, to_run(half, over)?, &[])?,
            edges: Vec::with_capacity(5),
        })
    }

    /// The parameter, along the section of side `i`'s wings at `p`, of the place `s` of the arc.
    fn on_wing(&self, i: usize, p: f64, s: f64) -> Option<f64> {
        let (from, to) = (*one(&END, i), self.crest.meets(p, i)?);
        let share = 2.0 * (s - from) / (to - from);
        let first = if share < 1.0 { 0.0 } else { 1.0 };
        // an arc of three control points runs evenly in the tangent of half the turn from its
        // middle
        let quarter = 0.25 * (to - from) * self.crest.track.station(Run::Over, p)?.half;
        let tan = |t: f64| fmath::sin(t) / fmath::cos(t);
        let t = 0.5 * (1.0 + tan((share - first - 0.5) * quarter) / tan(0.5 * quarter));
        Some(0.5 * (first + t))
    }
}

/// The curve of `net` at `at` of `axis`.
fn iso(net: &NurbsSurface<3>, axis: ParamAxis, at: f64) -> Result<Curve, BetweenError> {
    net.iso(axis, at)
        .map(|c| Curve::Nurbs(Arc::new(c)))
        .map_err(|_| lost())
}

/// The line at `u` of a net on which it is an edge's own parameter that runs along `v`.
fn across(u: f64) -> Option<Lying> {
    Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0))
        .ok()
        .map(|c| (Curve2::Line(c), 0.0))
}

/// The line at `v = 1` of a wing's net with `u = join sqrt(t)` for `t` from 0 to 1, `t` met to
/// `aim` everywhere: the pcurve of the ridge from its tip on.
///
/// The root has no slope at the tip. A cubic runs from there to `aim`, and each piece after it
/// meets the root's value and two derivatives at both ends.
fn root_line(join: f64, aim: f64) -> Option<Curve2> {
    let mut points: Vec<f64> = vec![0.0];
    let mut knots = vec![0.0; DEGREE + 1];
    let mut piece = |from: [f64; 3], (a, b): (f64, f64)| {
        let h = b - a;
        let root = b.sqrt();
        let to = [root, 0.5 / root, -0.25 / (root * b)];
        let near =
            |[f, d, dd]: [f64; 3], h: f64| [f + 0.2 * h * d, f + 0.4 * h * d + 0.05 * h * h * dd];
        let ([b1, b2], [b4, b3]) = (near(from, h), near(to, -h));
        points.extend([b1, b2, b3, b4, root]);
        knots.extend([b; DEGREE]);
        to
    };
    let mut a = aim.min(1.0);
    let start = a.sqrt();
    let mut at = piece([0.0, 1.875 / start, -2.5 / (start * a)], (0.0, a));
    while a < 1.0 {
        // the piece's error is at most `6.4e-4 a (h / a)^6`
        let step = fmath::cbrt(aim / (6.4e-4 * a)).sqrt().min(1.0);
        let b = if a * (1.0 + 1.5 * step) >= 1.0 {
            1.0
        } else {
            a * (1.0 + step)
        };
        at = piece(at, (a, b));
        a = b;
    }
    knots.push(1.0);
    let points = points.iter().map(|p| [p * join, 1.0]).collect();
    let curve = NurbsCurve::new(KnotVector::new(DEGREE, knots).ok()?, points, None).ok()?;
    Some(Curve2::Nurbs(Arc::new(curve)))
}
