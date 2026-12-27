// Written for solidcorex. Apache-2.0.
//! A split of one surface that ends on a corner's sharp edge within the blend's reach, taken
//! out for the blend and put back after (rows `PF2374`, `PF2375`, ruled 12-08).
//!
//! A split of one surface into two faces is not a feature of the solid: a blend of the split
//! body must be the blend of the body without it (the split suite, row `PF2350`). Where such a
//! split ends at a vertex of an edge not asked, on the way from a corner of the chain (a vertex
//! an asked edge ends at) to the edge's other end, within the reach of the blend asked there,
//! the corner's sharp edge is two edges and its side face two faces: a rail reaching the
//! lower piece leaves onto a face that does not hold the corner, and a turn's side edge is
//! the upper piece only. The pin, which traces on the surfaces and trims every face by the
//! blend's sheet, keeps the split and builds the corner as without it.
//!
//! **Here** ([`ahead`]), decided before any blend, from the body alone: the faces across the
//! split are merged on a copy and the edges left at its ends joined (the merge
//! [`crate::split_support`] makes, [`merged`]), the copy is blended once, and the split's own
//! curve is imprinted on what the merged face became ([`blend_put_back`],
//! [`scx_boolean::imprint_curves`]): its stretches the blend took are gone, the rest are as
//! the split body had them. The solid is the pin's; the pin's round is cut where its rail
//! crosses the split, scx's is one face (docs/04, 12-08 PF2374/PF2375).
//!
//! **When.** An asked edge's end `c`; an edge `E` at `c`, not asked, between faces on two
//! surfaces; `E`'s other end `v` of three edges: `E`, an edge not asked, and a split `S` (two
//! faces of one surface, [`splits_at`], not along that surface's own seam, [`on_seam`]) not
//! asked; `v` within the reach of the largest ask at `c` (its scale and the zone). `S`'s
//! other end is joined too where it is a vertex of the same kind (three edges, the other two
//! not asked).
//!
//! **A lens** (row `PF2357`, ruled 12-09). A face beside an asked edge whose one loop is
//! that edge and one split of its surface (not asked, not along its seam) ending at the edge's
//! two ends ([`lens_split`]): a chord that cuts a lens off a closed rim's top. The split is
//! merged out the same way, with no edges joined (the asked edge's pieces keep their
//! vertices), and its curve imprinted back. A chord wholly in the band puts nothing back: the
//! top is one face, as the pin's; the chamfer stays cut at the rim's vertices, three faces
//! where the pin has three too. A chord past the band is put back outside it.
//!
//! **A floor in pieces** (row `PF9587`). A flat face beside a whole asked circle, square to its
//! axis, cut into pieces by lines drawn on it, where the blend's band crosses a split
//! ([`floor_splits`]): a boss's foot rounded over the sides of a square drawn round it. The rail
//! leaves the piece it starts on and comes back to it at each line, and the solid has no edge
//! there. Every split the band crosses is merged out, and every edge that went is put back at
//! once, so lines that end on each other still do. The blend may leave the floor in several pieces: each takes the curves that
//! cut it.
//!
//! **Nothing to put back.** Where the split's curve cuts nothing of that face (the imprint's
//! certified [`CutRefusal::Misses`]: the whole split lay in what the blend took, or along its
//! rail), the blend stands as built, with no split, as [`crate::split_support`] leaves none.
//!
//! **Refused.** Where nothing is left of the merged face of a corner's split or a lens, or the imprint refuses
//! otherwise, as [`InsertError::SplitBack`] with the cause. Nothing falls back to the split
//! body.

use scx_boolean::{BooleanError, BooleanRefusal, Cut, CutRefusal, NoItems, imprint_curves};
use scx_brep::op::{Cx, Done, Warning, carried, marked};
use scx_brep::seam::seam_frame;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::insert::{blend_placed, reported};
use crate::plan::BlendAsk;
use crate::split_support::{Crossed, Merged, finished, merged, splits_at};
use crate::swath::{Rim, Swath};
use crate::{Blended, InsertError};

/// The body with a split taken out, and the split's curve to put back.
pub(crate) struct PutBack {
    on: Merged,
    cuts: Vec<Cut>,
    /// Whether the blend may take the whole of the face ([`floor_splits`]).
    may_go: bool,
}

/// Why a split taken out for the blend was not put back ([`InsertError::SplitBack`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BackError {
    /// The merged face became this many faces in the blend, not one.
    Pieces(usize),
    /// The imprint of the split's curve refused or failed.
    Imprint(BooleanError),
}

impl BackError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Pieces(_) => ErrorKind::Unsupported,
            Self::Imprint(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for BackError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Pieces(n) => write!(f, "the merged face became {n} faces, not one"),
            Self::Imprint(e) => write!(f, "the split's curve is not imprinted: {e}"),
        }
    }
}

/// The edges at `v`.
fn edges_at(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .map(Edge::id)
        .collect()
}

/// Whether `e` lies between two faces on two surfaces: not a split of one surface, nor a
/// closed face's own seam.
fn sharp(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    matches!(faces.as_slice(), &[a, b] if a != b && surface(a) != surface(b))
}

/// Whether split `s` runs along the seam of its first face's closed surface ([`on_seam_of`]).
/// Such a split is the seam's own route's ([`crate::seam_pieces::off_seam_splits`], row
/// `PF2226`, or the rail handed across it, row `BL9o`); merged out here, its curve lies on the
/// merged face's seam and is not imprinted back (the cut dangles: the pin tests' lone round
/// over the lobes' seam and the capped tube's foot beside its cap's seam, and blend-track
/// 20980). Reads only.
fn on_seam(body: &Brep, s: Edge<'_>) -> bool {
    s.fins()
        .next()
        .is_some_and(|fin| on_seam_of(body, s, fin.face))
}

/// Whether edge `s` runs along the seam of face `f`'s closed surface (the `u = 0` half-plane
/// of [`seam_frame`], the axis included: a sphere's meridian to its pole): its two ends and its
/// curve's middle, each within its accuracy and the zone. Reads only.
pub(crate) fn on_seam_of(body: &Brep, s: Edge<'_>, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let Ok(frame) = seam_frame(face.surface(), f) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = s.shape() else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let within =
        |acc: Option<&scx_num::cert::Recorded>| acc.map_or(zone, |a| a.acc.length().mm().max(zone));
    let (ruling, across) = (frame.x().as_vec(), frame.y().as_vec());
    let on = |p: Point3, w: f64| {
        let d = p - frame.origin();
        d.dot(ruling) >= -w && d.dot(across).abs() <= w
    };
    s.ends().iter().all(|&v| {
        body.vertex(v)
            .is_some_and(|x| on(x.point(), within(x.accuracy())))
    }) && on(curve.point(interval.mid()), within(s.accuracy()))
}

/// Whether `v` holds three edges: one split of one surface not asked, and two edges not
/// asked that are not splits. The split, if so. A split along its closed surface's own seam
/// ([`on_seam`]) is not one.
fn split_vertex(body: &Brep, v: VertexId, asked: &impl Fn(EdgeId) -> bool) -> Option<EdgeId> {
    let edges = edges_at(body, v);
    let splits: Vec<EdgeId> = splits_at(body, v)
        .filter(|&s| !on_seam(body, s))
        .map(Edge::id)
        .collect();
    (edges.len() == 3 && splits.len() == 1 && !edges.iter().any(|&e| asked(e)))
        .then(|| splits.first().copied())
        .flatten()
}

/// [`PutBack`] for `asks` on `body` (module docs); `None` where no split ends on a corner's
/// sharp edge within reach and none cuts a lens beside an asked edge, or the merge is not
/// made.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<PutBack> {
    let asked = |e: EdgeId| {
        asks.iter().any(|a| a.edges.contains(&e)) || opts.setbacks.iter().any(|s| s.edge == e)
    };
    let zone = body.resolution().zone().mm();
    for ask in asks {
        for &a in &ask.edges {
            for c in body.edge(a)?.ends() {
                // the largest reach of the asks at the corner
                let reach = asks
                    .iter()
                    .filter(|b| {
                        b.edges
                            .iter()
                            .any(|&e| body.edge(e).is_some_and(|e| e.ends().contains(&c)))
                    })
                    .map(|b| b.size.scale().mm())
                    .fold(0.0, f64::max)
                    + zone;
                let at = body.vertex(c)?.point();
                for e in edges_at(body, c) {
                    if asked(e) || !sharp(body, e) {
                        continue;
                    }
                    let ends = body.edge(e)?.ends();
                    let Some(&v) = ends.iter().find(|&&v| v != c) else {
                        continue;
                    };
                    let Some(split) = split_vertex(body, v, &asked) else {
                        continue;
                    };
                    let d = (body.vertex(v)?.point() - at).length();
                    if d.is_nan() || d > reach {
                        continue;
                    }
                    let s = body.edge(split)?;
                    let EdgeShape::Curve { curve, interval } = s.shape() else {
                        continue;
                    };
                    let mut joins = vec![v];
                    if let Some(&w) = s.ends().iter().find(|&&w| w != v)
                        && split_vertex(body, w, &asked) == Some(split)
                    {
                        joins.push(w);
                    }
                    let crossed = [Crossed { split, joins }];
                    if let Some(on) = merged(body, asks, &crossed, asked, cx) {
                        return Some(PutBack {
                            on,
                            cuts: vec![Cut::over(curve.clone(), *interval)],
                            may_go: false,
                        });
                    }
                }
            }
        }
    }
    // a lens beside an asked edge: a split of its face's surface that ends where the edge
    // ends (row PF2357)
    // perf: each asked edge's faces' loops read once; where it applies, a merge and one
    // imprint
    for ask in asks {
        for &a in &ask.edges {
            let Some(split) = lens_split(body, a, &asked) else {
                continue;
            };
            let s = body.edge(split)?;
            let EdgeShape::Curve { curve, interval } = s.shape() else {
                continue;
            };
            let crossed = [Crossed {
                split,
                joins: Vec::new(),
            }];
            if let Some(on) = merged(body, asks, &crossed, asked, cx) {
                return Some(PutBack {
                    on,
                    cuts: vec![Cut::over(curve.clone(), *interval)],
                    may_go: false,
                });
            }
        }
    }
    None
}

/// [`ahead`] for a floor in pieces (module docs, row `PF9587`): the splits a constant blend's band
/// crosses on the flat floor square to the axis of a circle asked whole ([`whole_circle`]). The band is the ring from the edge to its contact
/// ([`Swath`]), read in closed form in one section through the axis, the same all round
/// ([`crate::crease::turned_contact`]). `None` where none is crossed, an edge to merge out is asked for,
/// or the merge is not made.
///
/// # Errors
///
/// A spent budget and a stop: each edge of a floor read is charged, and the section.
// perf: PF9587: each asked circular edge's flat faces' edges read once; only where one of them is a
// split, one section read; where it applies, the merges and an imprint
pub(crate) fn floor_splits(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<PutBack>, InsertError> {
    let asked = |e: EdgeId| {
        asks.iter().any(|a| a.edges.contains(&e)) || opts.setbacks.iter().any(|s| s.edge == e)
    };
    for (i, ask) in asks.iter().enumerate() {
        if matches!(ask.size, crate::Size::Law(_)) {
            continue;
        }
        for &a in &ask.edges {
            for floor in flat_floors(body, a) {
                cx.stop.check()?;
                budget.charge(uses_of(body, floor))?;
                if splits_of(body, floor).next().is_none() {
                    continue;
                }
                budget.charge(ask.edges.len() as u64)?;
                if !whole_circle(body, a, &ask.edges) {
                    continue;
                }
                let Some(band) =
                    crate::crease::turned_contact(body, (i, ask), a, floor, budget, cx)?
                        .and_then(|foot| band_to(body, a, foot))
                else {
                    continue;
                };
                let mut crossed = Vec::new();
                let mut pieces = vec![floor];
                let mut at = 0;
                while let Some(&f) = pieces.get(at) {
                    at += 1;
                    cx.stop.check()?;
                    budget.charge(uses_of(body, f))?;
                    for s in splits_of(body, f) {
                        if crossed.contains(&s.id()) || !met(&band, s) {
                            continue;
                        }
                        crossed.push(s.id());
                        for g in s.fins().map(|x| x.face) {
                            if !pieces.contains(&g) {
                                pieces.push(g);
                            }
                        }
                    }
                }
                if !crossed.is_empty()
                    && let Some(value) = floor_merged(body, asks, &crossed, asked, cx)
                {
                    return Ok(Some(value));
                }
            }
        }
    }
    Ok(None)
}

/// The flat faces beside the circular edge `a` square to its axis.
fn flat_floors(body: &Brep, a: EdgeId) -> Vec<FaceId> {
    let Some(edge) = body.edge(a) else {
        return Vec::new();
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return Vec::new();
    };
    let axis = Vec3::from(c.frame().z());
    edge.fins()
        .map(|x| x.face)
        .filter(|&f| {
            body.face(f).is_some_and(|f| match f.surface() {
                Surface::Plane(p) => {
                    Vec3::from(p.frame().z()).cross(axis).length() <= crate::fill_past_rim::SQUARE
                }
                _ => false,
            })
        })
        .collect()
}

/// Whether the asked `edges` on the circle of the edge `a` make the whole of it.
fn whole_circle(body: &Brep, a: EdgeId, edges: &[EdgeId]) -> bool {
    let circle = |e: EdgeId| match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } => Some((*c, *interval)),
        _ => None,
    };
    let Some((of, _)) = circle(a) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let axis = Vec3::from(of.frame().z());
    let turned: f64 = edges
        .iter()
        .filter_map(|&e| circle(e))
        .filter(|(c, _)| {
            (c.frame().origin() - of.frame().origin()).length() <= zone
                && (c.radius().mm() - of.radius().mm()).abs() <= zone
                && Vec3::from(c.frame().z()).cross(axis).length() <= crate::fill_past_rim::SQUARE
        })
        .map(|(_, i)| i.max() - i.min())
        .sum();
    (turned - core::f64::consts::TAU).abs() * of.radius().mm() <= zone
}

/// How many edges the loops of `f` run along, each once a use: the work of reading them.
fn uses_of(body: &Brep, f: FaceId) -> u64 {
    body.face(f).map_or(0, |f| f.uses().count() as u64)
}

/// The splits of `f`'s surface among its edges ([`splits_at`]), each once a use.
fn splits_of(body: &Brep, f: FaceId) -> impl Iterator<Item = Edge<'_>> {
    body.face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .filter_map(move |u| {
            let e = body.edge(u.record().edge)?;
            let v = *e.ends().first()?;
            splits_at(body, v).find(|s| s.id() == e.id())
        })
}

/// The ring between the circular edge `a` and the circle about its axis through `foot`, in the
/// edge's plane.
fn band_to(body: &Brep, a: EdgeId, foot: Point3) -> Option<Swath> {
    let edge = body.edge(a)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let tol = body.resolution().zone().mm();
    let (centre, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let foot = foot - axis * (foot - centre).dot(axis);
    Swath::new(centre, axis, (edge.start().point(), foot), None, tol)
}

/// Whether the split `s`, a line or a circle in the band's plane, enters `band`; so taken where
/// it is another curve.
fn met(band: &Swath, s: Edge<'_>) -> bool {
    let EdgeShape::Curve { curve, interval } = s.shape() else {
        return false;
    };
    let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
    let trace = match curve {
        Curve::Line(_) => match band.line(a, b) {
            Some(t) => t,
            None => return false,
        },
        Curve::Circle(c) => {
            let closed = s.start().id() == s.end().id();
            band.circle((c.frame().origin(), c.radius().mm()), [a, m, b], closed)
        }
        _ => return true,
    };
    !matches!(band.met(&trace), Rim::Clear)
}

/// The copy of `body` with the pieces across each of `crossed` merged into one face, and the curves
/// of every edge that went; `None` where one of them is asked for or is not a split, the
/// pieces do not become one face, or a merge is not made.
fn floor_merged(
    body: &Brep,
    asks: &[BlendAsk],
    crossed: &[EdgeId],
    asked: impl Fn(EdgeId) -> bool,
    cx: &Cx<'_>,
) -> Option<PutBack> {
    let mut draft = body.edit();
    let mut took: Vec<(FaceId, FaceId)> = Vec::new();
    let mut gone: Vec<EdgeId> = Vec::new();
    for &s in crossed {
        // two pieces that meet along several splits merge across them all at once
        if gone.contains(&s) {
            continue;
        }
        let made = draft
            .merge_faces_across(s, &std::collections::BTreeSet::new(), cx.doc)
            .ok()?;
        gone.extend(&made.removed);
        took.push((made.absorbed, made.survivor));
    }
    let mut cuts = Vec::with_capacity(gone.len());
    for &e in &gone {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        if asked(e) {
            return None;
        }
        cuts.push(Cut::over(curve.clone(), *interval));
    }
    Some(PutBack {
        on: finished(draft, &took, asks, cx)?,
        cuts,
        may_go: true,
    })
}

/// Row `PF2357`: the split that, with asked edge `a`, bounds a face beside `a` (one loop of
/// the two): a split of the face's surface, not asked and not along its seam ([`on_seam`]),
/// that ends where `a` ends, as a chord cuts a lens off a closed rim's face. `None` where no
/// face beside `a` is one.
fn lens_split(body: &Brep, a: EdgeId, asked: &impl Fn(EdgeId) -> bool) -> Option<EdgeId> {
    let edge = body.edge(a)?;
    let mut ends = edge.ends();
    ends.sort_unstable();
    for fin in edge.fins() {
        let face = body.face(fin.face)?;
        if face.loops().len() != 1 {
            continue;
        }
        let uses: Vec<EdgeId> = face.uses().map(|u| u.record().edge).collect();
        let s = match *uses.as_slice() {
            [x, y] if x == a && y != a => y,
            [x, y] if y == a && x != a => x,
            _ => continue,
        };
        if asked(s) {
            continue;
        }
        let Some(split) = splits_at(body, ends[0]).find(|e| e.id() == s) else {
            continue;
        };
        let mut at = split.ends();
        at.sort_unstable();
        if at == ends && !on_seam(body, split) {
            return Some(s);
        }
    }
    None
}

/// The merged body blended as asked, the split's curve then imprinted on what the merged face
/// became, its changes told from `body`'s, `budget` charged.
///
/// # Errors
///
/// The blend's own; [`InsertError::SplitBack`] where the split is not put back; a spent
/// budget and a stop.
pub(crate) fn blend_put_back(
    back: PutBack,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let before = cx.scratch.charged();
    let built = put_back(back, opts, budget, cx);
    // the blend's work is in the scratch already; the reads before it and the imprints are not
    let blend = cx.scratch.charged().saturating_sub(before);
    let own = budget.used().saturating_sub(blend);
    match built {
        Ok(_) => cx.scratch.note_charged(own),
        Err(_) => cx.scratch.note_unreported(own),
    }
    built
}

/// [`blend_put_back`], all of it on `budget`.
fn put_back(
    back: PutBack,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let PutBack { on, cuts, may_go } = back;
    let blended = cx.metered(budget, |cx| {
        blend_placed(
            &on.body,
            &on.asks,
            opts,
            crate::plan::Earlier::default(),
            cx,
        )
    })?;
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = drawn_back(blended, on.face, (&cuts, may_go), budget, cx)?;
    let corners = crate::made_corner::traced(corners, &on.changes);
    let changes = on.changes.then(done.changes, &done.body, |o| o);
    Ok(Blended::new(
        Done::new(done.body, changes, done.report),
        made,
        corners,
    ))
}

/// `blended` with those of `cuts` that cut what its face `face` became drawn on it again, all it
/// said kept. The face may be gone where `may_go`.
///
/// # Errors
///
/// [`InsertError::SplitBack`], a spent `budget` and a stop.
fn drawn_back(
    blended: Blended,
    face: FaceId,
    (cuts, may_go): (&[Cut], bool),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = blended;
    let became: Vec<FaceId> = match done.changes.faces.split_of(face) {
        Some(s) => s.pieces.clone(),
        None if done.body.face(face).is_some() => vec![face],
        None => Vec::new(),
    };
    if became.is_empty() && !may_go {
        let cause = BackError::Pieces(0);
        return Err(InsertError::SplitBack { face, cause });
    }
    let mut changes = done.changes;
    let mut body = done.body;
    // what the blend says of an entity it used up (a pick) stands; the rest goes on to what the
    // imprints make of it
    let (mut said, mut of_body): (Vec<Warning>, Vec<Warning>) = done
        .report
        .warnings
        .into_iter()
        .partition(|w| gone(&body, w.entity));
    for onto in became {
        let imprinted =
            imprint_met(&body, onto, cuts.to_vec(), budget, cx).map_err(|e| match e {
                BooleanError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
                BooleanError::Cancelled => InsertError::Stopped,
                e => InsertError::SplitBack {
                    face,
                    cause: BackError::Imprint(e),
                },
            })?;
        let Some(next) = imprinted else { continue };
        of_body = carried(&of_body, None, &next.changes, &next.body);
        of_body.extend(next.report.warnings);
        changes = changes.then(next.changes, &next.body, |o| o);
        body = next.body;
    }
    let mut report = reported(&body, budget.used());
    said.append(&mut of_body);
    said.append(&mut report.warnings);
    said.sort();
    report.warnings = marked(said, &body);
    report.warnings.dedup();
    Ok(Blended::new(
        Done::new(body, changes, report),
        made,
        corners,
    ))
}

/// Whether `body` no longer has the face, edge or vertex `entity`.
pub(crate) fn gone(body: &Brep, entity: Entity) -> bool {
    match entity {
        Entity::Face(f) => body.face(f).is_none(),
        Entity::Edge(e) => body.edge(e).is_none(),
        Entity::Vertex(v) => body.vertex(v).is_none(),
        Entity::Region(_) | Entity::Shell(_) => false,
    }
}

/// Those of `cuts` that cut the face `onto` of `body`, imprinted on it at once; `None` where none
/// does. One the imprint certifies cuts nothing of the face ([`CutRefusal::Misses`]) is left out: the
/// whole split lay in what the blend took (or along its rail) or on another piece, and nothing is
/// put back, as `crate::split_support` leaves none (not a second try: the blend is the one built).
/// Every reading comes off `budget`, one that ends at such a curve too.
///
/// # Errors
///
/// The imprint's other refusals, a spent `budget` and a stop.
// perf: PF9587: each curve left out costs the reading of the curves again
fn imprint_met(
    body: &Brep,
    onto: FaceId,
    mut cuts: Vec<Cut>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, BooleanError> {
    while !cuts.is_empty() {
        let since = cx.scratch.unreported();
        let made = cx.metered(budget, |cx| imprint_curves(body, onto, &cuts, cx));
        let work = match &made {
            Ok(i) => i.done.report.work,
            Err(_) => cx.scratch.take_unreported(since),
        };
        budget
            .charge(work)
            .map_err(|e| BooleanError::Exhausted { limit: e.limit })?;
        match made {
            Ok(i) => return Ok(Some(i.done)),
            Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(i))))
                if i < cuts.len() =>
            {
                cuts.remove(i);
            }
            Err(e) => return Err(e),
        }
    }
    Ok(None)
}

impl scx_brep::Located for BackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Imprint(c0) => c0.loci(),
            Self::Pieces(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests;
