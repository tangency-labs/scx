// Written for solidcorex. Apache-2.0.
//! Straight full rounds across smooth splits of their walls, one or several in a call.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, KeptIndex, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    Asked, BlendedFull, Contact, Contacts, Corner, Flat, Full, FullAsk, FullError, Ivl, Named,
    STRAY, Taken, across, build, extent, one_solid, outlines, pay, shared_walls,
};
use crate::full_exact::Plan;
use crate::full_trace::{Failure, one_section};
use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with, radius_supported};

/// One ask alone: its round, and the walls it is built on where a split of theirs had to go.
pub(super) fn read(
    body: &Brep,
    ask: &FullAsk,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Full, Option<Walls>), FullError> {
    let strip = Strip::read(body, ask, unsupported, budget, cx.stop)?;
    let mut splits = Splits::default();
    let sides = strip.splits(body, &mut splits, budget, cx.stop)?;
    let walls = Walls::join(body, splits, budget, cx)?;
    let round = strip.judged(body, &sides, walls.as_ref(), budget, cx.stop)?;
    Ok((round, walls))
}

/// Several asks in one call, one or more of them over a wall split into panels.
///
/// Each is judged as it would be alone, on the part with only the splits taken out that its own
/// ball reaches: what one ask names is not there for another. Then every split any of the balls
/// reaches goes at once, the balls' strips are held against each other on the walls so joined,
/// and all the rounds are built in one go. What is left of the splits is put back last.
pub(super) fn together(
    body: &Brep,
    asks: &[FullAsk],
    named: &[Asked],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let stop = cx.stop;
    let mut rounds = Vec::with_capacity(asks.len());
    let mut copies: Vec<Copy> = Vec::new();
    for (i, (ask, faces)) in asks.iter().zip(named).enumerate() {
        stop.check()?;
        let Some(face) = faces.more else {
            let round = Full::read(body, faces.first, None, budget, stop)?;
            rounds.push((i, round));
            continue;
        };
        let mut middle = ask.middle.iter();
        if let Some(&face) = middle.find(|&&f| f != faces.first.middle) {
            return Err(FullError::SeveralFaces { face });
        }
        let unsupported = FullError::SeveralFaces { face };
        let strip = Strip::read(body, ask, unsupported, budget, stop)?;
        let mut splits = Splits::default();
        let sides = strip.splits(body, &mut splits, budget, stop)?;
        if splits.out.is_empty() {
            rounds.push((i, strip.judged(body, &sides, None, budget, stop)?));
            continue;
        }
        // Asks that share no panel are judged on one copy, so the ribs of a comb take one, however
        // many there are.
        // perf: a panel is looked up in every copy before the one that takes the ask
        pay(
            copies.len() * (ask.sides[0].len() + ask.sides[1].len()),
            budget,
            stop,
        )?;
        let panels = || ask.sides.iter().flatten().copied();
        let free = |c: &&mut Copy| !panels().any(|f| c.panels.contains(&f));
        if copies.iter_mut().find(free).is_none() {
            copies.push(Copy::default());
        }
        let copy = copies.iter_mut().find(free).ok_or(FullError::NotPlaced)?;
        copy.panels.extend(panels());
        copy.splits.add(splits);
        copy.strips.push((i, strip, sides));
    }
    let mut all = Splits::default();
    let mut strips = Vec::new();
    let mut only = None;
    let one = copies.len() == 1;
    for copy in copies {
        if !one {
            all.add(copy.splits.clone());
        }
        let walls = Walls::join(body, copy.splits, budget, cx)?;
        for (i, strip, sides) in copy.strips {
            stop.check()?;
            let mut round = strip.judged(body, &sides, walls.as_ref(), budget, stop)?;
            // from here on by the edges of the part, like the others
            round.edges = strip.edges();
            for ask in &mut round.plan.rounds {
                ask.edges = round.edges.concat();
            }
            rounds.push((i, round));
            strips.push(strip);
        }
        only = walls;
    }
    let walls = if one {
        only
    } else {
        all.close(body, &strips, budget, stop)?;
        Walls::join(body, all, budget, cx)?
    };
    rounds.sort_by_key(|&(i, _)| i);
    let rounds = rounds.into_iter().map(|(_, r)| r);
    let Some(walls) = walls else {
        let rounds: Vec<Full> = rounds.collect();
        shared_walls(body, &rounds, |_, wall, _| wall, budget, stop)?;
        return build(body, rounds, None, budget, cx);
    };
    let edges = &walls.changes.edges;
    let edges = edges.kept_index(|n| pay(n, budget, stop))?;
    let rounds = rounds
        .map(|r| r.on(&walls.body, &edges, budget, stop))
        .collect::<Result<Vec<_>, _>>()?;
    let told = |i: usize, wall: FaceId, lost: &Contact| {
        let sides = asks.get(i).map(|ask| &ask.sides);
        walls.panel(body, sides.into_iter().flatten().flatten(), wall, lost)
    };
    shared_walls(&walls.body, &rounds, told, budget, stop)?;
    build(body, rounds, Some(walls), budget, cx)
}

/// Asks no two of which name one panel, to be judged on one copy of the part.
#[derive(Default)]
struct Copy {
    panels: BTreeSet<FaceId>,
    splits: Splits,
    /// Each with its place in the call and the panels of its sides that count.
    strips: Vec<(usize, Strip, [Vec<FaceId>; 2])>,
}

/// One straight strip with square sides, as the part has it.
///
/// A split changes the trims, not the planes. Restrict this construction to
/// one straight strip with square sides. The end cuts must preserve the
/// section. In particular neither a wedge nor a ring is built here.
///
/// Square, opposite and on one plane hold within [`STRAY`] of the resolution over the
/// strip and its walls, as the numbers of a turned part are rounded. The section then
/// settles the ball: no station of a trace is asked, as one can fall on an opening of a
/// wall, which does not count against the contact.
struct Strip {
    ask: FullAsk,
    unsupported: FullError,
    middle: FaceId,
    top: Flat,
    /// The first panel of each side at the middle.
    walls: [Flat; 2],
    /// The edges of the middle, by the face across.
    rims: BTreeMap<FaceId, Vec<EdgeId>>,
    band: Band,
    /// Whether the walls fall away from the middle face.
    falls: bool,
    /// The sides with a panel that does not reach from the middle to the contact.
    short: [bool; 2],
}

impl Strip {
    fn read(
        body: &Brep,
        ask: &FullAsk,
        unsupported: FullError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, FullError> {
        let &[middle] = ask.middle.as_slice() else {
            return Err(unsupported);
        };
        let zone = body.resolution().zone().mm();
        let stray = STRAY * zone;
        let rims = rims_of(body, middle, budget, stop)?;
        let top = Flat::read(body, middle)?;
        let from = corner_of(body, middle).ok_or(FullError::NotSolid { face: middle })?;
        let mut long = far(body, middle, |p| (p - from).length());
        let mut walls = Vec::new();
        for group in &ask.sides {
            pay(group.len(), budget, stop)?;
            // The first face named may be below the split, without a rim of its own.
            let &first = group
                .iter()
                .find(|f| rims.contains_key(f))
                .or_else(|| group.first())
                .ok_or(FullError::NoFaces)?;
            let wall = Flat::read(body, first)?;
            let on = corner_of(body, first).ok_or(FullError::NotSolid { face: first })?;
            for &face in group {
                outlines(body, face, budget, stop)?;
                long = long.max(far(body, face, |p| (p - from).length()));
                // where it is one plane with the first, every corner of it is on that plane
                if !matches!(
                    body.face(face).map(scx_brep::Face::surface),
                    Some(Surface::Plane(_))
                ) || far(body, face, |p| (p - on).dot(wall.out).abs()) > stray
                {
                    return Err(unsupported);
                }
            }
            walls.push(wall);
        }
        let &[a, b] = walls.as_slice() else {
            return Err(unsupported);
        };
        let square = |w: &Flat| w.out.dot(top.out).abs() * long <= stray;
        if !(square(&a) && square(&b) && (a.out + b.out).length() * long <= stray) {
            return Err(unsupported);
        }
        one_solid(body, [a.face, b.face, middle])?;
        let corner = |wall: &Flat, other: &Flat, budget: &mut Budget| {
            let edges = rims.get(&wall.face).cloned().unwrap_or_default();
            Corner::on(body, [&top, wall, other], edges, budget, stop)
        };
        let ca = corner(&a, &b, budget)?;
        let cb = corner(&b, &a, budget)?;
        let width = (ca.at - cb.at).dot(a.out);
        let radius = width.abs() * 0.5;
        if !radius.is_finite() || !radius_supported(radius, zone) {
            return Err(FullError::TooNarrow {
                radius: Length::from_mm(radius),
            });
        }
        let falls = width > 0.0;
        // A side whose every panel meets the middle and reaches the contact stays as it is.
        let mut short = [false; 2];
        for ((group, short), (wall, other)) in
            ask.sides.iter().zip(&mut short).zip([(a, b), (b, a)])
        {
            for &face in group {
                pay(1, budget, stop)?;
                let panel = Flat::read(body, face)?;
                // a panel turned over bounds the material from its other side
                if panel.out.dot(wall.out) <= 0.0 {
                    return Err(unsupported);
                }
                *short = !rims.contains_key(&face) || {
                    let on = corner(&panel, &other, budget)?;
                    let (reaches, _) =
                        on.reach(body, (&top, &panel), falls, radius, budget, stop)?;
                    reaches < radius - zone
                };
                if *short {
                    break;
                }
            }
        }
        Ok(Self {
            ask: ask.clone(),
            unsupported,
            middle,
            top,
            walls: [a, b],
            band: Band {
                at: from,
                down: if falls { -top.out } else { top.out },
                radius,
                rounds: 0.5 * rounding(ca.at, cb.at, a.out),
            },
            rims,
            falls,
            short,
        })
    }

    /// The middle's edges with each side, as the part has them, ascending.
    fn edges(&self) -> [Vec<EdgeId>; 2] {
        self.ask.sides.each_ref().map(|group| {
            let rims = group.iter().filter_map(|f| self.rims.get(f));
            let edges: BTreeSet<EdgeId> = rims.flatten().copied().collect();
            edges.into_iter().collect()
        })
    }

    /// The round, its edges those of `joined`, the copy with this ask's splits taken out, or of
    /// the part where none had to go. `sides` are the panels that count ([`Self::splits`]).
    fn judged(
        &self,
        body: &Brep,
        sides: &[Vec<FaceId>; 2],
        joined: Option<&Walls>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Full, FullError> {
        let zone = body.resolution().zone().mm();
        let Self { middle, top, .. } = *self;
        let (falls, radius) = (self.falls, self.band.radius);
        // Index the rim edges by the walls they now border.
        let (whole, rims) = match joined {
            Some(w) => (&w.body, Cow::Owned(rims_of(&w.body, middle, budget, stop)?)),
            None => (body, Cow::Borrowed(&self.rims)),
        };
        let ask = FullAsk {
            sides: joined.map_or_else(|| sides.clone(), |w| w.sides(sides)),
            middle: self.ask.middle.clone(),
        };
        let mut edges = [Vec::new(), Vec::new()];
        let mut contacts: [Vec<Taken>; 2] = [Vec::new(), Vec::new()];
        // Check the whole outline left after joining. A ledge between stations
        // or a missing stretch of the lower panel still limits the depth.
        let out = edges.iter_mut().zip(&mut contacts);
        let groups = ask.sides.iter().zip(&self.ask.sides).zip(out);
        let [a, b] = self.walls;
        for (((group, named), (rim, strips)), (wall, other)) in groups.zip([(a, b), (b, a)]) {
            let mut met = Vec::new();
            let mut side = None;
            for &face in group {
                pay(1, budget, stop)?;
                let panel = Flat::read(whole, face)?;
                if panel.out.dot(wall.out) <= 0.0 {
                    return Err(self.unsupported.clone());
                }
                let edges = rims.get(&face).cloned().unwrap_or_default();
                let on = Corner::on(whole, [&top, &panel, &other], edges, budget, stop)?;
                let (reaches, contacts) =
                    on.reach(whole, (&top, &panel), falls, radius, budget, stop)?;
                if reaches < radius - zone {
                    let face = match joined {
                        Some(w) => w.ends_at(
                            body,
                            named,
                            (face, &on, &contacts),
                            radius - zone,
                            budget,
                            stop,
                        )?,
                        None => face,
                    };
                    return Err(FullError::TooShort {
                        face,
                        reaches: Length::from_mm(reaches),
                        needed: Length::from_mm(radius),
                        radius: Length::from_mm(radius),
                    });
                }
                met.extend(contacts.into_iter().map(|c| (face, c)));
                rim.extend(on.edges.iter().copied());
                side = Some(on);
            }
            rim.sort_unstable();
            if let Some(side) = side {
                *strips = side.strips(whole, rim, met, budget, stop)?;
            }
        }
        let straight = one_section(whole, &ask, budget, stop).map_err(|e| match e {
            Failure::Stopped => FullError::Stopped,
            Failure::Exhausted(x) => FullError::Exhausted(x),
            e => FullError::Trace(e),
        })?;
        if !straight {
            return Err(self.unsupported.clone());
        }
        let radius = Length::from_mm(radius);
        let round = BlendAsk {
            edges: edges.concat(),
            size: Size::Radius(radius),
            section: Section::Circle,
        };
        Ok(Full {
            faces: Named {
                sides: [a.face, b.face],
                middle,
            },
            edges,
            plan: Plan {
                rounds: vec![round],
                design: [radius; 2],
                construction: [radius; 2],
            },
            contacts: Contacts::Flat(contacts),
        })
    }

    /// Follow shared edges of the named panels only. A gap between two coplanar
    /// faces, however small, supplies no join. Only a side that is `short` is
    /// joined, and there every split the ball reaches, between two panels at the
    /// middle too: the wall is one there, however it is cut up. A split out of the
    /// ball's reach stays the edge it is, but for one between panels that are joined
    /// elsewhere, which would be left inside a face. A panel that goes on from the
    /// wall below the ball is not asked for a rim of its own. Adds the splits that go to
    /// `out`, and returns the panels of each side that count.
    fn splits(
        &self,
        body: &Brep,
        out: &mut Splits,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[Vec<FaceId>; 2], FullError> {
        let (rims, band) = (&self.rims, &self.band);
        let mut sides = self.ask.sides.clone();
        let zone = body.resolution().zone().mm();
        for (group, short) in sides.iter_mut().zip(self.short) {
            let mut named = BTreeMap::new();
            for (i, &id) in group.iter().enumerate() {
                pay(1, budget, stop)?;
                if named.insert(id, i).is_some() {
                    return Err(FullError::Trace(Failure::Face(id)));
                }
            }
            if !short {
                continue;
            }
            let shared = band.shared(body, group, &named, budget, stop)?;
            // the panels joined, and those the wall goes on to in any way
            let mut one: Vec<usize> = (0..group.len()).collect();
            let mut wall = one.clone();
            for s in &shared {
                let [i, j] = s.panels;
                join(&mut wall, i, j);
                // Less than the resolution of wall between a split and the contact goes with
                // the round, exactly the resolution stays: hence the numbers' own rounding.
                if s.depths[0] < band.radius + zone - s.rounds {
                    join(&mut one, i, j);
                }
            }
            for s in shared {
                let [i, j] = s.panels;
                if root(&mut one, i) != root(&mut one, j) {
                    continue;
                }
                let stays = s.depths[1] >= band.radius + zone - s.rounds;
                out.take(s.edge, stays.then_some((s.face, s.cut)));
            }
            let mut met = [BTreeSet::new(), BTreeSet::new()];
            for (_, &i) in named.iter().filter(|(id, _)| rims.contains_key(id)) {
                pay(1, budget, stop)?;
                met[0].insert(root(&mut one, i));
                met[1].insert(root(&mut wall, i));
            }
            // the panels at the middle first: they are the ones that can be too short
            group.sort_by_key(|id| !rims.contains_key(id));
            group.retain(|id| {
                named.get(id).is_none_or(|&i| {
                    met[0].contains(&root(&mut one, i)) || !met[1].contains(&root(&mut wall, i))
                })
            });
        }
        Ok(sides)
    }
}

/// All edges of the middle indexed by the face across, read once per body.
fn rims_of(
    body: &Brep,
    middle: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Vec<EdgeId>>, FullError> {
    let mut rims: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in outlines(body, middle, budget, stop)?.into_iter().flatten() {
        if let Some(wall) = across(&e, middle) {
            rims.entry(wall).or_default().push(e.id());
        }
    }
    for rim in rims.values_mut() {
        rim.sort_unstable();
        rim.dedup();
    }
    Ok(rims)
}

/// A corner of `face`.
fn corner_of(body: &Brep, face: FaceId) -> Option<Point3> {
    let first = body.face(face)?.uses().next()?;
    Some(first.edge().start().point())
}

/// The greatest of `measure` over the corners of `face`.
fn far(body: &Brep, face: FaceId, measure: impl Fn(Point3) -> f64) -> f64 {
    extent(body, face, measure)[1]
}

/// What rounding can make of the distance from `q` to `p` along the unit `way`: the parts of
/// their places that count along it, and what the direction is rounded by.
fn rounding(p: Point3, q: Point3, way: Vec3) -> f64 {
    let along = |p: Point3| (way.x * p.x).abs() + (way.y * p.y).abs() + (way.z * p.z).abs();
    4.0 * f64::EPSILON * (along(p) + along(q) + (p - q).length())
}

/// The part of a square wall from the middle face to the ball's line of contact.
struct Band {
    at: Point3,
    down: Vec3,
    radius: f64,
    /// What rounding can make of the radius.
    rounds: f64,
}

/// Where an outer edge of a panel ends the wall.
struct Ending {
    panel: FaceId,
    edge: EdgeId,
    depth: Ivl,
    /// How much of the run it is under.
    wide: f64,
}

impl Ending {
    /// The one of `all` least far down. Of those as far down within `near`, and like it surely
    /// less than `line`, the one along the run: a step's upright begins where its ledge does,
    /// and is the end of the sound wall beside it.
    fn least(mut all: Vec<Self>, line: f64, near: f64) -> Option<Self> {
        let depth = all.iter().map(|e| e.depth.hi).min_by(f64::total_cmp)?;
        all.retain(|e| e.depth.hi <= depth || (e.depth.lo <= depth + near && e.depth.hi < line));
        all.into_iter().max_by(|a, b| a.wide.total_cmp(&b.wide))
    }
}

/// A working copy with the panels joined across the splits the ball reaches.
/// The middle keeps its id on this copy.
pub(super) struct Walls {
    body: Brep,
    changes: Changes,
    /// What became of a panel.
    faces: KeptIndex<FaceId>,
    /// The splits taken out, by their ids on the part.
    splits: BTreeSet<EdgeId>,
    /// Where a slant runs on below the contact, put that part back on the wall.
    cuts: Vec<(FaceId, Vec<Cut>)>,
}

/// The splits that go for the rounds.
#[derive(Debug, Clone, Default)]
struct Splits {
    out: BTreeSet<EdgeId>,
    /// Those a ball takes whole.
    whole: BTreeSet<EdgeId>,
    /// The others once each, with a panel beside it and its line, in the order they were found.
    back: Vec<(EdgeId, FaceId, Cut)>,
}

impl Splits {
    /// Takes `edge` out, to be put `back` unless a ball takes all of it.
    fn take(&mut self, edge: EdgeId, back: Option<(FaceId, Cut)>) {
        let new = self.out.insert(edge);
        match back {
            Some((face, cut)) if new => self.back.push((edge, face, cut)),
            Some(_) => {}
            None => {
                self.whole.insert(edge);
            }
        }
    }

    /// Adds those of other asks.
    fn add(&mut self, others: Self) {
        for (edge, face, cut) in others.back {
            self.take(edge, Some((face, cut)));
        }
        self.out.extend(others.out);
        self.whole.extend(others.whole);
    }

    /// Takes out what is left between two panels that are one face without the others. Where two
    /// splits cross, one ask may join the panels on one way round the crossing and another ask
    /// on the other way, and the split neither reaches would be left inside the face.
    // perf: each edge of the panels joined is read once, and held against every strip if it goes
    fn close(
        &mut self,
        body: &Brep,
        strips: &[Strip],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), FullError> {
        let zone = body.resolution().zone().mm();
        let mut places = BTreeMap::new();
        let mut one = Vec::new();
        for edge in self.out.iter().filter_map(|&e| body.edge(e)) {
            pay(1, budget, stop)?;
            let mut last = None;
            for fin in edge.fins() {
                let place = *places.entry(fin.face).or_insert_with(|| {
                    one.push(one.len());
                    one.len() - 1
                });
                if let Some(last) = last.replace(place) {
                    join(&mut one, last, place);
                }
            }
        }
        for (&face, &i) in &places {
            for edge in outlines(body, face, budget, stop)?.into_iter().flatten() {
                // each once, by its lesser panel
                let Some(next) = across(&edge, face).filter(|next| *next > face) else {
                    continue;
                };
                let Some(&j) = places.get(&next) else {
                    continue;
                };
                if self.out.contains(&edge.id()) || root(&mut one, i) != root(&mut one, j) {
                    continue;
                }
                // a curved one stays, and the walls are refused as not joined ([`Walls::join`])
                let Some(cut) = straight(&edge) else {
                    continue;
                };
                pay(strips.len(), budget, stop)?;
                let whole = strips.iter().any(|s| {
                    let on = |side: &Vec<FaceId>| side.contains(&face) && side.contains(&next);
                    s.ask.sides.iter().any(on) && s.band.takes(&edge, zone)
                });
                self.take(edge.id(), (!whole).then_some((face, cut)));
            }
        }
        Ok(())
    }
}

impl Band {
    /// The straight edges between two of the panels `named`, each once, by its lesser panel.
    fn shared(
        &self,
        body: &Brep,
        group: &[FaceId],
        named: &BTreeMap<FaceId, usize>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Shared>, FullError> {
        let mut out = Vec::new();
        for (i, &face) in group.iter().enumerate() {
            for edge in outlines(body, face, budget, stop)?.into_iter().flatten() {
                let next = across(&edge, face).and_then(|f| named.get(&f));
                let Some(&j) = next.filter(|&&j| i < j) else {
                    continue;
                };
                let Some(cut) = straight(&edge) else {
                    continue;
                };
                let (depths, rounds) = self.depths(&edge);
                out.push(Shared {
                    edge: edge.id(),
                    face,
                    panels: [i, j],
                    depths,
                    rounds,
                    cut,
                });
            }
        }
        Ok(out)
    }

    /// How far below the middle the straight `edge` begins and ends, the lesser first, and what
    /// rounding can make of a depth and the radius it is held against.
    fn depths(&self, edge: &Edge<'_>) -> ([f64; 2], f64) {
        let ends = [edge.start(), edge.end()].map(scx_brep::Vertex::point);
        let [a, b] = ends.map(|p| (p - self.at).dot(self.down));
        let [ra, rb] = ends.map(|p| rounding(p, self.at, self.down));
        ([a.min(b), a.max(b)], self.rounds + ra.max(rb))
    }

    /// Whether the ball takes all of the straight `edge` ([`Strip::splits`]).
    fn takes(&self, edge: &Edge<'_>, zone: f64) -> bool {
        let (depths, rounds) = self.depths(edge);
        depths[1] < self.radius + zone - rounds
    }
}

/// `edge` to be drawn again, where it is straight.
fn straight(edge: &Edge<'_>) -> Option<Cut> {
    match edge.shape() {
        EdgeShape::Curve { curve, interval } if curve.as_line().is_some() => {
            Some(Cut::over(curve.clone(), *interval))
        }
        _ => None,
    }
}

/// A straight split between two panels of a side.
struct Shared {
    edge: EdgeId,
    /// The first of the two panels.
    face: FaceId,
    /// Both, by their places in the side.
    panels: [usize; 2],
    /// How far below the middle it begins and ends, the lesser first.
    depths: [f64; 2],
    /// What rounding can make of a depth and the radius it is held against.
    rounds: f64,
    /// Itself, to be put back.
    cut: Cut,
}

impl Walls {
    /// `body` with `splits` taken out, or `None` where there are none.
    fn join(
        body: &Brep,
        splits: Splits,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Self>, FullError> {
        let stop = cx.stop;
        if splits.out.is_empty() {
            // nothing to join, so the body stays as it is and its rounds are built on it
            return Ok(None);
        }

        // Merge whole groups in one pass. The draft only joins identical
        // surfaces with matching sides. No other edge can be taken with them.
        let mut held = BTreeSet::new();
        for edge in body.edges() {
            pay(1, budget, stop)?;
            if !splits.out.contains(&edge.id()) {
                held.insert(edge.id());
            }
        }
        let whole = body.edges().len();
        pay(whole, budget, stop)?;
        let mut draft = body.edit();
        let made = draft
            .merge_faces(&held, cx.doc)
            .map_err(|_| FullError::NotPlaced)?;
        let gone: BTreeSet<_> = made.faces.into_iter().flat_map(|m| m.removed).collect();
        if let Some(&id) = splits.out.difference(&gone).next() {
            return Err(FullError::Unread { edge: id });
        }
        // A split may also have divided the edge it ended on: down the end of the part, or
        // along the middle. Rejoin only there: any other vertex is the part's own. A rim
        // joined here is read anew on the copy, and picked whole. A pair that is no one edge
        // (a corner) stays.
        let mut ends = BTreeSet::new();
        for &e in &gone {
            pay(1, budget, stop)?;
            ends.extend(body.edge(e).into_iter().flat_map(Edge::ends));
        }
        pay(whole, budget, stop)?;
        let _joined = draft.join_edges_among(&ends, cx.doc);
        pay(whole, budget, stop)?;
        let (body, changes) = draft.finish(cx.doc).map_err(|_| FullError::NotPlaced)?;
        let index = changes.faces.kept_index(|n| pay(n, budget, stop))?;
        let mut cuts = BTreeMap::<FaceId, Vec<Cut>>::new();
        for (edge, f, cut) in splits.back {
            if splits.whole.contains(&edge) {
                continue;
            }
            let onto = index.of(f).next().ok_or(FullError::NotPlaced)?;
            cuts.entry(onto).or_default().push(cut);
        }
        Ok(Some(Self {
            body,
            changes,
            faces: index,
            splits: splits.out,
            cuts: cuts.into_iter().collect(),
        }))
    }

    /// What the panels of each side became, in their order, each face once.
    fn sides(&self, panels: &[Vec<FaceId>; 2]) -> [Vec<FaceId>; 2] {
        panels.each_ref().map(|group| {
            let mut seen = BTreeSet::new();
            let mut faces: Vec<FaceId> = group.iter().flat_map(|&f| self.faces.of(f)).collect();
            faces.retain(|&f| seen.insert(f));
            faces
        })
    }

    /// The panel of `named` to tell where a round finds too little of the joined `wall`: the one
    /// the middle of the line it loses, `lost`, lies on, or the first where that is on none.
    fn panel<'a>(
        &self,
        body: &Brep,
        named: impl Iterator<Item = &'a FaceId>,
        wall: FaceId,
        lost: &Contact,
    ) -> FaceId {
        let at = lost.point(0.5 * (lost.line[0] + lost.line[1]));
        let holds = |f: &FaceId| {
            let Some(face) = body.face(*f) else {
                return false;
            };
            let Surface::Plane(plane) = face.surface() else {
                return false;
            };
            let (frame, p) = (plane.frame(), at - plane.frame().origin());
            let uv = Point2::new(p.dot(*frame.x()), p.dot(*frame.y()));
            let side = face.record().contains_uv(uv);
            matches!(side, Some(UvSide::Inside | UvSide::Near))
        };
        let became = |f: &FaceId| self.faces.of(*f).any(|g| g == wall);
        let panels: Vec<FaceId> = named.copied().filter(became).collect();
        let on = panels.iter().find(|f| holds(f)).or_else(|| panels.first());
        on.copied().unwrap_or(wall)
    }

    /// The panel of `named` where the joined wall `face` reaches least far down: the one with
    /// the edge that ends it there. The edges the wall was joined from are read on `body`, the
    /// part itself, under the same runs and as [`Corner::reach`] reads the joined ones, so an
    /// edge knows its panel and its own depth. Only one that surely ends above the contact is
    /// told, less than `line` down; where none does, the wall is not read.
    ///
    /// Of edges that surely end the wall too soon and are as far down within a hundredth of the
    /// resolution, any may be told, the wider under the run first. The `reaches` of the refusal is
    /// the joined wall's limit, and not promised to be the told panel's own.
    fn ends_at(
        &self,
        body: &Brep,
        named: &[FaceId],
        (face, corner, contacts): (FaceId, &Corner, &[Contact]),
        line: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FaceId, FullError> {
        let edges = self.changes.edges.kept_index(|n| pay(n, budget, stop))?;
        // the outer edges of the panels, each with the joined edge it is a piece of
        let mut pieces = Vec::new();
        for &panel in named {
            pay(1, budget, stop)?;
            if !self.faces.of(panel).any(|f| f == face) {
                continue;
            }
            for e in outlines(body, panel, budget, stop)?.into_iter().flatten() {
                if !self.splits.contains(&e.id())
                    && let Some(now) = edges.of(e.id()).next()
                    && corner.edges.binary_search(&now).is_err()
                {
                    pieces.push((panel, e, now));
                }
            }
        }
        let wall = outlines(&self.body, face, budget, stop)?;
        let mut least: Option<Ending> = None;
        for (run, contact) in corner.runs(&self.body).into_iter().zip(contacts) {
            pay(wall.iter().map(Vec::len).sum(), budget, stop)?;
            let ends = run.map(scx_brep::Vertex::id);
            // the bounds that count, and which of them leave the ends of the run
            let bounds = wall.iter().enumerate();
            let bounds: BTreeMap<EdgeId, bool> = bounds
                .filter(|&(i, _)| i == 0 || i == contact.own)
                .flat_map(|(_, l)| l)
                .map(|e| (e.id(), e.ends().iter().any(|v| ends.contains(v))))
                .collect();
            let under = &contact.under;
            let mut shallow = Vec::new();
            let mut deepest: Option<Ending> = None;
            for (panel, e, now) in &pieces {
                pay(1, budget, stop)?;
                let Some(&leaves) = bounds.get(now) else {
                    continue;
                };
                let Some([least, most]) = under.edge_depths(e, budget, stop)? else {
                    continue;
                };
                if most.lo <= 0.0 {
                    continue;
                }
                let [s, t] = [e.start(), e.end()].map(|v| {
                    let [place, _] = under.place(v.point());
                    place.clamp(under.stretch[0], under.stretch[1])
                });
                let ending = |depth| Ending {
                    panel: *panel,
                    edge: e.id(),
                    depth,
                    wide: (t - s).abs(),
                };
                if deepest.as_ref().is_none_or(|d| most.hi > d.depth.hi) {
                    deepest = Some(ending(most));
                }
                if !leaves {
                    shallow.push(ending(least));
                }
            }
            let ends_run = Ending::least(shallow, line, under.near)
                .into_iter()
                .chain(deepest)
                .reduce(|a, b| if b.depth.hi < a.depth.hi { b } else { a });
            if let Some(e) = ends_run
                && least.as_ref().is_none_or(|l| e.depth.hi < l.depth.hi)
            {
                least = Some(e);
            }
        }
        match least {
            Some(e) if e.depth.hi < line => Ok(e.panel),
            Some(e) => Err(FullError::Unread { edge: e.edge }),
            None => Err(FullError::NotPlaced),
        }
    }

    /// Build once on the same walls whose outer edges passed the reach check.
    /// Keep the history relative to the original panels.
    pub(super) fn blend(
        self,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, InsertError> {
        crate::split_back::restore(
            self.changes,
            (&self.cuts, &[]),
            crate::split_back::MayGo::Yes,
            &mut cx.budget(),
            cx,
            |cx| blend_with(&self.body, asks, opts, cx),
        )
    }
}
