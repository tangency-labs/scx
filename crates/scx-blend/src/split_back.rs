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
//! **Nothing to put back.** Where the split's curve cuts nothing of that face (the imprint's
//! certified [`CutRefusal::Misses`]: the whole split lay in what the blend took, or along its
//! rail), the blend stands as built, with no split, as [`crate::split_support`] leaves none.
//!
//! **Refused.** Where what the merged face became is not one face, or the imprint refuses
//! otherwise, as [`InsertError::SplitBack`] with the cause. Nothing falls back to the split
//! body.

use scx_boolean::{BooleanError, BooleanRefusal, Cut, CutRefusal, imprint_curves};
use scx_brep::op::{Cx, Done};
use scx_brep::seam::seam_frame;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;

use crate::corner::BlendOptions;
use crate::insert::{blend_placed, reported};
use crate::plan::BlendAsk;
use crate::split_support::{Crossed, Merged, merged, splits_at};
use crate::{Blended, InsertError};

/// The body with a split taken out, and the split's curve to put back.
pub(crate) struct PutBack {
    on: Merged,
    curve: Curve,
    interval: Extent1d,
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
    let on = |p: scx_num::vector3d::Point3, w: f64| {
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
                            curve: curve.clone(),
                            interval: *interval,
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
                    curve: curve.clone(),
                    interval: *interval,
                });
            }
        }
    }
    None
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
    let PutBack {
        on,
        curve,
        interval,
    } = back;
    let face = on.face;
    let Blended {
        done,
        made,
        corners,
    } = cx.metered(budget, |cx| blend_placed(&on.body, &on.asks, opts, cx))?;
    // what the merged face became: itself, or its pieces
    let became: Vec<FaceId> = match done.changes.faces.split_of(face) {
        Some(s) => s.pieces.clone(),
        None if done.body.face(face).is_some() => vec![face],
        None => Vec::new(),
    };
    let refused = |cause| InsertError::SplitBack { face, cause };
    let &[onto] = became.as_slice() else {
        return Err(refused(BackError::Pieces(became.len())));
    };
    let cut = Cut::over(curve, interval);
    let corners = crate::made_corner::traced(corners, &on.changes);
    let changes = on.changes.then(done.changes, &done.body, |o| o);
    // the split's curve, certified against the face's boundary, cuts nothing of it: the
    // whole split lay in what the blend took (or along its rail), and nothing is put back,
    // as `crate::split_support` leaves none (not a second try: the blend is the one built)
    let (body, changes) =
        match cx.metered(budget, |cx| imprint_curves(&done.body, onto, &[cut], cx)) {
            Ok(imprinted) => {
                let changes = changes.then(imprinted.done.changes, &imprinted.done.body, |o| o);
                (imprinted.done.body, changes)
            }
            Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(_)))) => {
                (done.body, changes)
            }
            Err(e) => return Err(refused(BackError::Imprint(e))),
        };
    let report = reported(&body, budget.used());
    Ok(Blended::new(
        Done::new(body, changes, report),
        made,
        corners,
    ))
}

impl scx_brep::Located for BackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Imprint(c0) => c0.loci(),
            Self::Pieces(..) => Vec::new(),
        }
    }
}
