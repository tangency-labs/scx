// Written for solidcorex. Apache-2.0.
//! One straight full round across smooth splits of its walls.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    Contact, Contacts, Corner, Flat, Full, FullAsk, FullError, Ivl, Named, STRAY, across, extent,
    one_solid, outlines, pay,
};
use crate::full_exact::Plan;
use crate::full_trace::{Failure, one_section};
use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with, radius_supported};

/// A split changes the trims, not the planes. Restrict this construction to
/// one straight strip with square sides. The end cuts must preserve the
/// section. In particular neither a wedge nor a ring is built here.
///
/// Square, opposite and on one plane hold within [`STRAY`] of the resolution over the
/// strip and its walls, as the numbers of a turned part are rounded. The section then
/// settles the ball: no station of a trace is asked, as one can fall on an opening of a
/// wall, which does not count against the contact.
pub(super) fn read(
    body: &Brep,
    ask: &FullAsk,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Full, Option<Walls>), FullError> {
    let stop = cx.stop;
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
    let corner = |body: &Brep,
                  rims: &BTreeMap<FaceId, Vec<EdgeId>>,
                  wall: &Flat,
                  other: &Flat,
                  budget: &mut Budget| {
        let edges = rims.get(&wall.face).cloned().unwrap_or_default();
        Corner::on(body, [&top, wall, other], edges, budget, stop)
    };
    let ca = corner(body, &rims, &a, &b, budget)?;
    let cb = corner(body, &rims, &b, &a, budget)?;
    let width = (ca.at - cb.at).dot(a.out);
    let radius = width.abs() * 0.5;
    if !radius.is_finite() || !radius_supported(radius, zone) {
        return Err(FullError::TooNarrow {
            radius: Length::from_mm(radius),
        });
    }
    let falls = width > 0.0;
    let band = Band {
        at: from,
        down: if falls { -top.out } else { top.out },
        radius,
        rounds: 0.5 * rounding(ca.at, cb.at, a.out),
    };
    // A side whose every panel meets the middle and reaches the contact stays as it is.
    let mut short = [false; 2];
    for ((group, short), (wall, other)) in ask.sides.iter().zip(&mut short).zip([(a, b), (b, a)]) {
        for &face in group {
            pay(1, budget, stop)?;
            let panel = Flat::read(body, face)?;
            // a panel turned over bounds the material from its other side
            if panel.out.dot(wall.out) <= 0.0 {
                return Err(unsupported);
            }
            *short = !rims.contains_key(&face) || {
                let on = corner(body, &rims, &panel, &other, budget)?;
                let (reaches, _) = on.reach(body, (&top, &panel), falls, radius, budget, stop)?;
                reaches < radius - zone
            };
            if *short {
                break;
            }
        }
    }
    let (walls_asked, joined) = band.join(body, ask, (&rims, short), budget, cx)?;
    // Index the rim edges by the walls they now border.
    let whole = (
        joined.as_ref().map_or(body, |w| &w.body),
        walls_asked.as_ref().unwrap_or(ask),
    );
    let whole_rims = match &joined {
        Some(w) => Cow::Owned(rims_of(&w.body, middle, budget, stop)?),
        None => Cow::Borrowed(&rims),
    };
    let mut edges = [Vec::new(), Vec::new()];
    // Check the whole outline left after joining. A ledge between stations
    // or a missing stretch of the lower panel still limits the depth.
    let sides = whole.1.sides.iter().zip(&ask.sides).zip(&mut edges);
    for (((group, named), rim), (wall, other)) in sides.zip([(a, b), (b, a)]) {
        for &face in group {
            pay(1, budget, stop)?;
            let panel = Flat::read(whole.0, face)?;
            if panel.out.dot(wall.out) <= 0.0 {
                return Err(unsupported);
            }
            let on = corner(whole.0, &whole_rims, &panel, &other, budget)?;
            let (reaches, contacts) =
                on.reach(whole.0, (&top, &panel), falls, radius, budget, stop)?;
            if reaches < radius - zone {
                let face = match &joined {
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
            rim.extend(on.edges);
        }
        rim.sort_unstable();
    }
    let straight = one_section(whole.0, whole.1, budget, stop).map_err(|e| match e {
        Failure::Stopped => FullError::Stopped,
        Failure::Exhausted(x) => FullError::Exhausted(x),
        e => FullError::Trace(e),
    })?;
    if !straight {
        return Err(unsupported);
    }
    let radius = Length::from_mm(radius);
    let round = BlendAsk {
        edges: edges.concat(),
        size: Size::Radius(radius),
        section: Section::Circle,
    };
    Ok((
        Full {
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
            // A single ask cannot compete for its wall with another ask.
            contacts: Contacts::Flat([Vec::new(), Vec::new()]),
        },
        joined,
    ))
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
    /// The splits taken out, by their ids on the part.
    splits: BTreeSet<EdgeId>,
    /// Where a slant runs on below the contact, put that part back on the wall.
    cuts: Vec<(FaceId, Vec<Cut>)>,
}

impl Band {
    /// Follow shared edges of the named panels only. A gap between two coplanar
    /// faces, however small, supplies no join. Only a side that is `short` is
    /// joined, and there every split the ball reaches, between two panels at the
    /// middle too: the wall is one there, however it is cut up. A split out of the
    /// ball's reach stays the edge it is, but for one between panels that are joined
    /// elsewhere, which would be left inside a face. A panel that goes on from the
    /// wall below the ball is not asked for a rim of its own. Returns the ask on what is
    /// joined, where it is another, and the copy, where a split went.
    fn join(
        &self,
        body: &Brep,
        ask: &FullAsk,
        (rims, short): (&BTreeMap<FaceId, Vec<EdgeId>>, [bool; 2]),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Option<FullAsk>, Option<Walls>), FullError> {
        let stop = cx.stop;
        let mut splits = BTreeSet::new();
        let mut restore = Vec::new();
        let mut sides = ask.sides.clone();
        let zone = body.resolution().zone().mm();
        for (group, short) in sides.iter_mut().zip(short) {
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
            let shared = self.shared(body, group, &named, budget, stop)?;
            // the panels joined, and those the wall goes on to in any way
            let mut one: Vec<usize> = (0..group.len()).collect();
            let mut wall = one.clone();
            for s in &shared {
                let [i, j] = s.panels;
                join(&mut wall, i, j);
                // Less than the resolution of wall between a split and the contact goes with
                // the round, exactly the resolution stays: hence the numbers' own rounding.
                if s.depths[0] < self.radius + zone - s.rounds {
                    join(&mut one, i, j);
                }
            }
            for s in shared {
                let [i, j] = s.panels;
                if root(&mut one, i) != root(&mut one, j) {
                    continue;
                }
                if s.depths[1] >= self.radius + zone - s.rounds {
                    restore.push((s.face, s.cut));
                }
                splits.insert(s.edge);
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
        if splits.is_empty() {
            // nothing to join, so the body stays as it is and its rounds are built on it
            let fewer = (sides != ask.sides).then(|| FullAsk {
                sides,
                middle: ask.middle.clone(),
            });
            return Ok((fewer, None));
        }

        // Merge whole groups in one pass. The draft only joins identical
        // surfaces with matching sides. No other edge can be taken with them.
        let mut held = BTreeSet::new();
        for edge in body.edges() {
            pay(1, budget, stop)?;
            if !splits.contains(&edge.id()) {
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
        if let Some(&id) = splits.difference(&gone).next() {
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
        // in the order of the panels, each face they became once
        let sides = sides.map(|group| {
            let mut seen = BTreeSet::new();
            let mut faces: Vec<FaceId> = group.iter().flat_map(|&f| index.of(f)).collect();
            faces.retain(|&f| seen.insert(f));
            faces
        });
        let mut cuts = BTreeMap::<FaceId, Vec<Cut>>::new();
        for (f, cut) in restore {
            let onto = index.of(f).next().ok_or(FullError::NotPlaced)?;
            cuts.entry(onto).or_default().push(cut);
        }
        let ask = FullAsk {
            sides,
            middle: ask.middle.clone(),
        };
        let walls = Walls {
            body,
            changes,
            splits,
            cuts: cuts.into_iter().collect(),
        };
        Ok((Some(ask), Some(walls)))
    }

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
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                if curve.as_line().is_none() {
                    continue;
                }
                let ends = [edge.start(), edge.end()].map(scx_brep::Vertex::point);
                let [a, b] = ends.map(|p| (p - self.at).dot(self.down));
                let rounds = ends.map(|p| rounding(p, self.at, self.down));
                out.push(Shared {
                    edge: edge.id(),
                    face,
                    panels: [i, j],
                    depths: [a.min(b), a.max(b)],
                    rounds: self.rounds + rounds[0].max(rounds[1]),
                    cut: Cut::over(curve.clone(), *interval),
                });
            }
        }
        Ok(out)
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
        let faces = self.changes.faces.kept_index(|n| pay(n, budget, stop))?;
        let edges = self.changes.edges.kept_index(|n| pay(n, budget, stop))?;
        // the outer edges of the panels, each with the joined edge it is a piece of
        let mut pieces = Vec::new();
        for &panel in named {
            pay(1, budget, stop)?;
            if !faces.of(panel).any(|f| f == face) {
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
