// Written for solidcorex. Apache-2.0.
//! The crease trim of a chain whose section changes along it (row `BL63c`): a convex chain
//! off its face from the start (`Overflow::Off`) whose links are not lines between planes,
//! the case [`crate::crease`] refuses as `RollWhy::NotLine`.
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`, `trim_sheet_into`):
//! the round's sheet, traced on the supports continued past their faces and across the
//! smooth seams its feet cross, is sectioned by the body's faces (the creases); the pieces
//! in the material are kept, the supports extended to them, the faces between taken off
//! and the sheet sewn in.
//!
//! **Here**, as [`crate::crease`] does for an exact section: one Boolean, `B \ W`, where `W`
//! is the solid between the sheet and the edge. The chain is traced past its face
//! ([`crate::plan::plan_past`]); its sections are sampled at stations of each run, each
//! solved on the face its foot lies on ([`crate::trace::chords_at`]), the stations halved
//! where the sheet strays from its chords. Each section of `W` is
//! the triangle of the chord between the feet, run on a little past both feet, and a point
//! beyond the edge on the line from the ball's centre through the chord's middle (for a chamfer
//! held from the edge, from there through the edge's own point, row `PF11521`); `W` is
//! the loft through them, cut at each end of the chain by its end face's plane. Where a foot
//! rolls over a seam onto the next face (its rail turns a corner there, where the support's
//! curvature jumps), a station is solved on the seam
//! ([`chords_and_seams`](crate::trace::chords_and_seams)) and the loft turns a corner at it
//! ([`Loft::with_corners`]), its walls cut into faces there: the pin's sheet is one piece per
//! pair of supports, split where its rail rolls over (row `PF2260`). Each piece between
//! corners keeps [`PIECE`] stations at least, as the loft's cubic across them needs. The face
//! `W`'s chord wall leaves in the body is the blend's face, made along the chain's first
//! link.
//!
//! **Sampled** ([`Owed::CreaseTrim`]): the sheet between the stations is the loft's
//! interpolant. It is read against [`READS`] sections of every interval between stations,
//! and again about the largest of those readings ([`peak`]); an interval that misses by more
//! than the tolerance gets another station. The sections the sheet goes through are proved
//! stations, the ones it is only read against are not
//! ([`Blend::feet_from`](scx_surface::blend::Blend::feet_from)). The largest reading is
//! recorded as the accuracy of every edge the blend's face has. It is the largest distance
//! read, not a bound: between the sections read the sheet may be farther off. Owed (row
//! `PF829`): a proved distance between the sheet and its chords.
//!
//! **Refused**, leaving the crease's own refusal: more than one chain (row `BL63d`: the
//! insert blends a plan's other chains first and trims the chain alone on that body; chamfers that
//! turn into each other at sharp corners go to [`corners`], row `PF11521`), a concave chain, a face the chain runs off that is not a face of every link (decided on the
//! topology before the trace past it, row `BL63c-cost`), a chain with no trace past its
//! face, an end vertex with no one plane end face, a section that does not solve, a loft or
//! Boolean that does not finish, or a sheet off its chords by more than the tolerance.
//!
//! **Refused early** (row `PF106`): a chain whose solid is proved, before any loft, to take a
//! corner of a face of the blends made before it (`cuts_into`). The pin refuses two bands on
//! one face where a rail of one is inside the other by more than the tolerance; here the
//! Boolean would cut the made face and the insert would drop the result. The proof is the
//! answer (row `PF831`): the two bands overlap on that face, refused
//! [`InsertError::BandsCross`] as the pin refuses them (`refuse_overlapping_bands`,
//! `NoRoomReason::BandsOverlap`), naming the chain's edge, the edge whose blend made the face,
//! the face and the corner. A corner of a corner fill's face only names no blend: the trim
//! does not take the plan. Bands that touch, and cuts that take no corner, go on to the
//! Boolean.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, FaceId, VertexId};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::polyhedron;
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Plane, Surface, SurfaceError};

use crate::balance::on_balance;
use crate::crease::{oriented, own};
use crate::trace::Chord;
use crate::{Bend, InsertError, MadeCorner, MadeFace, Plan};

pub(crate) type Creased = (Brep, Changes, Vec<MadeFace>, Vec<MadeCorner>);

pub(crate) mod corners;

/// The intervals each run's stations start from.
const START: usize = 16;
/// The most rounds of halving the intervals whose middle the sheet misses.
const ROUNDS: usize = 16;
/// How many sections of every interval between stations the finished sheet is read against:
/// odd, so that one is the middle.
const READS: usize = 9;
/// The share of the sheet's largest reading from which an interval is read again about its
/// own largest ([`peak`]), and the sections that takes to each side of it.
const PEAK: f64 = 0.75;
const CLOSER: usize = 4;
/// The most stations of a chain's sheet.
const MOST: usize = 1200;
/// How far each chord is run on past its feet, as a share of its length.
const PAST_FEET: f64 = 0.1;
/// How far past the chord's middle the section's apex stands, in chord lengths: past
/// the edge itself where the section is held from it.
const APEX: f64 = 2.0;
const SHARES: Shares = Shares {
    feet: PAST_FEET,
    apex: APEX,
};

/// How far a section's triangle runs past the feet and beyond the edge, in chord lengths.
#[derive(Debug, Clone, Copy)]
struct Shares {
    feet: f64,
    apex: f64,
}

/// The crease trim of `plan` (traced past its face, [`crate::plan::plan_past`]) on `body`
/// (the module docs); `None` where it does not take the plan. `kept` are the faces of the
/// blends made before it, each with the edge whose blend made it (`None` for a corner fill),
/// made faces first.
///
/// # Errors
///
/// A spent budget or a stop. [`InsertError::BandsCross`] where its first sections show,
/// before any loft, that it cuts a face a blend of another edge made ([`cuts_into`], row
/// `PF831`): the two bands overlap on that face, the pin's `refuse_overlapping_bands`
/// (`NoRoomReason::BandsOverlap`). A cut only into a corner fill's face names no edge, and
/// the trim does not take the plan (`None`).
pub(crate) fn crease_trim(
    body: &Brep,
    plan: &Plan,
    kept: &[(FaceId, Option<EdgeId>)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    if planned.bend() != Bend::Convex {
        return Ok(None);
    }
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    // the chord wall is a chamfer's section only: a round's arc is not its loft (row PF1174)
    if trace
        .runs()
        .iter()
        .any(|r| r.blend().section() != scx_surface::blend::Section::Chord)
    {
        return Ok(None);
    }
    let chain = planned.chain();
    // each link's one edge, where its end planes are read (row PF7118)
    if chain.one_edge_each().is_err() {
        return Ok(None);
    }
    let Some((runs, stations, corners)) = started(body, chain, trace, None, tol, budget, cx)?
    else {
        return Ok(None);
    };
    let chords = in_order(&runs, &stations, tol);
    let Some(within) = chords.get(chords.len() / 2).map(mid) else {
        return Ok(None);
    };
    // the chain's end vertices and their end faces' planes, each keeping the chain's side
    let Some(first) = chain.links().first() else {
        return Ok(None);
    };
    let Some((ends, chain_faces)) = ends_of(body, chain, trace) else {
        return Ok(None);
    };
    let [Some(p0), Some(p1)] = ends.map(|v| end_plane(body, v, &chain_faces, within)) else {
        return Ok(None);
    };
    if let Some((face, other, at)) =
        cuts_into(body, kept, &runs, &stations, [p0, p1], tol, budget, cx)?
    {
        return match other {
            Some(other) => Err(InsertError::BandsCross {
                edges: [first.lead(), other],
                face,
                at,
                past_ends: Vec::new(),
                near_ends: Vec::new(),
            }),
            None => Ok(None),
        };
    }
    // the sheet, its stations refined until it keeps within the tolerance of its chords
    let Some(Sheet {
        lofted,
        all,
        middle,
        off,
    }) = sheet(body, &runs, stations, &corners, SHARES, tol, budget, cx)?
    else {
        return Ok(None);
    };

    let Some(w) = between_ends(&lofted.body, &all, [p0, p1], budget, cx)? else {
        return Ok(None);
    };
    let Some(round) = chord_wall(&w, middle, false, tol, budget, cx)? else {
        return Ok(None);
    };
    budget.charge(1)?;
    cx.stop.check()?;
    let done = match crate::set_aside::cut(body, first.lead(), &w, budget, cx) {
        Ok(done) => done,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    let done = done.ok_or_else(|| InsertError::InTheWay { edge: first.lead() })?;
    let (changes, rounds) = own(done.changes, &[(round, first.lead())]);
    let made_faces: Vec<FaceId> = changes
        .faces
        .created
        .iter()
        .map(|(f, _)| *f)
        .filter(|f| rounds.contains(f))
        .collect();
    if made_faces.is_empty() {
        return Ok(None);
    }
    let offs: Vec<(FaceId, f64)> = made_faces.iter().map(|&f| (f, off)).collect();
    let Some(out) = recorded(&done.body, &offs, cx) else {
        return Ok(None);
    };
    let blend = trace
        .runs()
        .iter()
        .find(|r| first.pieces().same(r.pieces()))
        .map(|r| r.blend().clone());
    let Some(blend) = blend else {
        return Ok(None);
    };
    let made = made_faces
        .into_iter()
        .map(|face| MadeFace {
            wedge: None,
            face,
            edge: first.lead(),
            chain: 0,
            ask: planned.ask(),
            blend: crate::MadeBlend::Rolled(blend.clone()),
        })
        .collect();
    Ok(Some((out, changes, made, Vec::new())))
}

/// The end vertices of the open `chain`, in its order, and the faces beside its links and its
/// `trace`'s runs.
fn ends_of(
    body: &Brep,
    chain: &crate::Chain,
    trace: &crate::Trace,
) -> Option<([VertexId; 2], Vec<FaceId>)> {
    let links = chain.links();
    let (first, last) = (links.first()?, links.last()?);
    let end_of = |e: EdgeId, start: bool, forward: bool| {
        body.edge(e).map(|x| {
            let [a, b] = x.ends();
            if start == forward { a } else { b }
        })
    };
    let ends = [
        end_of(first.lead(), true, first.is_forward())?,
        end_of(last.lead(), false, last.is_forward())?,
    ];
    let mut faces: Vec<FaceId> = Vec::new();
    for l in links {
        if let Some(x) = body.edge(l.lead()) {
            faces.extend(x.fins().map(|f| f.face));
        }
    }
    for r in trace.runs() {
        faces.extend(r.faces());
    }
    Some((ends, faces))
}

/// The part of the loft `lofted`, `all` its sections' corners, that both `ends` keep. `share` is
/// whose budget the slab and the Boolean are on.
///
/// # Errors
///
/// A spent budget or a stop.
fn between_ends(
    lofted: &Brep,
    all: &[Point3],
    [p0, p1]: [Cut; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some((at, rings)) = slab(all, p0, p1) else {
        return Ok(None);
    };
    // the maker charges the scratch itself
    let slab = match on_balance(budget, cx, |cx| polyhedron(&at, &rings, cx), |_| 0)? {
        Ok(made) => made.body,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    budget.charge(1)?;
    cx.stop.check()?;
    let kept = on_balance(
        budget,
        cx,
        |cx| boolean(lofted, &slab, BooleanOp::Intersect, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )?;
    match kept {
        Ok(w) => Ok(Some(w.body)),
        Err(e) if crate::carry_on::stops(e.kind()) => Err(crate::carry_on::stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// The face of `w` that holds `probe`, the middle of its middle section's chord, and is no plane unless `flat`:
/// a spent budget or a set stop ends the trim (PF1489); any other refusal of an inversion is a
/// face that does not hold it.
///
/// # Errors
///
/// A spent budget or a stop.
fn chord_wall(
    w: &Brep,
    probe: Point3,
    flat: bool,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<FaceId>, InsertError> {
    for f in w.faces() {
        let inv = match f.surface().invert(probe, None, None, budget, cx.stop) {
            Ok(inv) => inv,
            Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
            Err(SurfaceError::Stopped) => return Err(Stopped.into()),
            Err(_) => continue,
        };
        if (f.surface().point(inv.foot().at) - probe).length() <= tol
            && (flat || !matches!(f.surface(), Surface::Plane(_)))
        {
            return Ok(Some(f.id()));
        }
    }
    Ok(None)
}

/// `body` with every edge of the blend's faces recorded sampled, owed its sheet's bound: `made` is
/// each face with its sheet's, an edge between two owing the larger; `None` where the draft does
/// not finish.
fn recorded(body: &Brep, made: &[(FaceId, f64)], cx: &Cx<'_>) -> Option<Brep> {
    let mut edges: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for &(f, off) in made {
        let off = off.max(f64::EPSILON);
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            let most = edges.entry(u.record().edge).or_insert(off);
            *most = most.max(off);
        }
    }
    let mut draft = body.edit();
    for (e, off) in edges {
        let acc = Accuracy::new(Length::from_mm(off))?;
        let record = Arc::new(Recorded {
            acc,
            basis: Basis::Sampled {
                owed: Owed::CreaseTrim,
            },
        });
        if let Some(g) = draft.edge_mut(e) {
            let keep = g
                .accuracy
                .as_deref()
                .is_some_and(|r| r.acc.length().mm() > acc.length().mm());
            let new_record = Some(if keep {
                let r = g.accuracy.as_deref().copied().unwrap_or(*record);
                Arc::new(Recorded {
                    acc: r.acc,
                    basis: record.basis,
                })
            } else {
                Arc::clone(&record)
            });
            scx_brep::op::rewrite(&mut g.accuracy, new_record);
        }
    }
    draft.finish(cx.doc).ok().map(|(out, _)| out)
}

/// The sheet lofted through a chain's sampled sections, and how far it is from them.
struct Sheet {
    lofted: scx_make::Made<scx_make::loft::LoftFaces>,
    /// Every corner of every section.
    all: Vec<Point3>,
    /// The middle section's chord's middle.
    middle: Point3,
    /// The chord wall's largest distance from the chords it is read against between stations.
    off: f64,
}

/// A run of a chain and whether the chain takes it forwards.
type Taken<'a> = (&'a crate::trace::Run, bool);

/// The runs of `trace` along `chain`, the first stations of each, [`START`] intervals of it
/// and its seam sections among them, and each run's seam sections' parameters (the corners);
/// `None` where a link has no run or a section does not solve. `over`: the part of a lone run they
/// are taken over, all it reaches where not given.
#[allow(clippy::type_complexity)]
fn started<'a>(
    body: &Brep,
    chain: &crate::Chain,
    trace: &'a crate::Trace,
    over: Option<[f64; 2]>,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Vec<Taken<'a>>, Vec<Vec<(f64, Chord)>>, Vec<Vec<f64>>)>, InsertError> {
    let mut runs: Vec<Taken<'a>> = Vec::new();
    for link in chain.links() {
        let Some(run) = trace.runs().iter().find(|r| link.pieces().same(r.pieces())) else {
            return Ok(None);
        };
        runs.push((run, link.is_forward()));
    }
    let mut stations: Vec<Vec<(f64, Chord)>> = Vec::with_capacity(runs.len());
    let mut corners: Vec<Vec<f64>> = Vec::with_capacity(runs.len());
    for (run, _) in &runs {
        let [lo, hi] = match crate::trace::station_reach(body, run) {
            Ok(reach) => over.unwrap_or(reach),
            Err(crate::TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
        let ts: Vec<f64> = (0..=START)
            .map(|i| lo + (hi - lo) * (i as f64) / (START as f64))
            .collect();
        let (at, seams) = match crate::trace::chords_and_seams(body, run, &ts, tol, budget, cx.stop)
        {
            Ok(found) => found,
            Err(crate::TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
        let mut st: Vec<(f64, Chord)> = ts.into_iter().zip(at).collect();
        let mut these: Vec<f64> = Vec::with_capacity(seams.len());
        for (t, c) in seams {
            if let Some(t) = seated(&mut st, t, c) {
                these.push(t);
            }
        }
        if !pieces_filled(body, run, &mut st, &these, tol, budget, cx)? {
            return Ok(None);
        }
        stations.push(st);
        corners.push(these);
    }
    Ok(Some((runs, stations, corners)))
}

/// The seam section `c` at `t` seated among the stations `st` (in increasing parameter): in
/// place of a station within [`SEAM_NEAR`] of its interval from it, else a station of its own.
/// Gives its parameter, or `None` where it is at or past an end of `st` (the run's ends are no
/// corners of it) or the station it is near is an end.
fn seated(st: &mut Vec<(f64, Chord)>, t: f64, c: Chord) -> Option<f64> {
    let i = st.partition_point(|s| s.0 < t);
    let (lo, hi) = (st.get(i.checked_sub(1)?)?.0, st.get(i)?.0);
    let near = SEAM_NEAR * (hi - lo);
    let last = st.len() - 1;
    let k = if t - lo <= near {
        i - 1
    } else if hi - t <= near {
        i
    } else {
        st.insert(i, (t, c));
        return Some(t);
    };
    if k == 0 || k == last {
        return None;
    }
    let s = st.get_mut(k)?;
    *s = (t, c);
    Some(t)
}

/// Each piece of the run's stations `st` between its ends and its corners (parameters among
/// them) brought to [`PIECE`] stations at least, by halving every interval of a short one;
/// `false` where a section does not solve.
fn pieces_filled(
    body: &Brep,
    run: &crate::trace::Run,
    st: &mut Vec<(f64, Chord)>,
    corners: &[f64],
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    if corners.is_empty() {
        return Ok(true);
    }
    loop {
        let mut ends: Vec<usize> = vec![0];
        ends.extend(
            st.iter()
                .enumerate()
                .filter(|(_, s)| corners.contains(&s.0))
                .map(|(k, _)| k),
        );
        ends.push(st.len() - 1);
        let short: Vec<[usize; 2]> = ends
            .windows(2)
            .filter_map(|w| match *w {
                [a, b] if b + 1 < a + PIECE => Some([a, b]),
                _ => None,
            })
            .collect();
        if short.is_empty() {
            return Ok(true);
        }
        let ts: Vec<f64> = short
            .iter()
            .flat_map(|&[a, b]| {
                let piece = st.get(a..=b).unwrap_or_default();
                piece
                    .iter()
                    .zip(piece.iter().skip(1))
                    .map(|(x, y)| 0.5 * (x.0 + y.0))
                    .collect::<Vec<_>>()
            })
            .collect();
        let Some(at) = solved(body, run, &ts, true, tol, budget, cx)? else {
            return Ok(false);
        };
        st.extend(ts.into_iter().zip(at));
        st.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
}

/// Where the solid to be taken off is proved to cut a face of `kept`: a corner of the face
/// is inside the section through it, between the two end cuts. Gives the first face of
/// `kept` holding that corner, its edge and the corner. `stations` are the first of
/// `runs`; the section through a corner is solved between the two it lies between
/// ([`section_at`]).
///
/// The sheet is taken only where it keeps within `tol` of the sections read between its
/// stations, so a corner further than that inside its section is inside the solid, and the
/// Boolean takes it away. A corner on a section or nearer, and a cut that takes no corner, is
/// no proof: `false` leaves the answer to the Boolean.
#[allow(clippy::too_many_arguments)]
fn cuts_into(
    body: &Brep,
    kept: &[(FaceId, Option<EdgeId>)],
    runs: &[Taken<'_>],
    stations: &[Vec<(f64, Chord)>],
    ends: [Cut; 2],
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(FaceId, Option<EdgeId>, Point3)>, InsertError> {
    // each corner with the first face of `kept` holding it (its place in `kept`, the face
    // and its edge)
    let mut corners: Vec<(VertexId, usize, FaceId, Option<EdgeId>)> = kept
        .iter()
        .enumerate()
        .filter_map(|(i, &(id, edge))| body.face(id).map(|f| (i, f, id, edge)))
        .flat_map(|(i, f, id, edge)| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.record().edge))
                .collect::<Vec<_>>()
                .into_iter()
                .map(move |e| (i, e, id, edge))
        })
        .filter_map(|(i, e, id, edge)| body.edge(e).map(|x| x.ends().map(|v| (v, i, id, edge))))
        .flatten()
        .collect();
    corners.sort_unstable_by_key(|c| (c.0, c.1));
    corners.dedup_by_key(|c| c.0);
    let corners = corners
        .into_iter()
        .filter_map(|(v, _, face, edge)| body.vertex(v).map(|v| (v.point(), face, edge)))
        .filter(|(p, ..)| ends.iter().all(|c| (*p - c.at).dot(c.normal) > tol));
    for (p, face, edge) in corners {
        for ((run, _), st) in runs.iter().zip(stations) {
            for (a, b) in st.iter().zip(st.iter().skip(1)) {
                let tips = [triangle(&a.1), triangle(&b.1)];
                let near = Extent3d::hull(tips.into_iter().flatten().flatten());
                if !near.is_some_and(|n| n.contains_point(p, 0.0)) {
                    continue;
                }
                let at = section_at(body, run, a, b, p, tol, budget, cx)?;
                if at.is_some_and(|c| depth(&c, p) > 3.0 * tol) {
                    return Ok(Some((face, edge, p)));
                }
            }
        }
    }
    Ok(None)
}

/// The most sections [`section_at`] solves.
const FALSE_POSITIONS: usize = 12;

/// The fewest stations of a run's piece between its ends and its seam sections: a cubic's
/// ([`Loft::with_corners`]).
const PIECE: usize = 4;

/// The share of an interval within which a seam section takes the place of the station it
/// is that near, instead of a station of its own.
const SEAM_NEAR: f64 = 1e-3;

/// The section of `run` between its neighbouring sections `a` and `b` whose plane `p` is
/// within `tol` of, by false position; `None` where `p` is not between their planes, or no
/// such section is found beside them.
#[allow(clippy::too_many_arguments)]
fn section_at(
    body: &Brep,
    run: &crate::trace::Run,
    a: &(f64, Chord),
    b: &(f64, Chord),
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Chord>, InsertError> {
    let (Some(fa), Some(fb)) = (ahead(&a.1, p), ahead(&b.1, p)) else {
        return Ok(None);
    };
    if fa * fb > 0.0 {
        return Ok(None);
    }
    let apart = (b.1.centre - a.1.centre).length();
    let (mut lo, mut hi) = ((a.0, fa), (b.0, fb));
    for _ in 0..FALSE_POSITIONS {
        let t = lo.0 + (hi.0 - lo.0) * lo.1 / (lo.1 - hi.1);
        if !(lo.0..=hi.0).contains(&t) {
            return Ok(None);
        }
        let Some(c) =
            solved(body, run, &[t], true, tol, budget, cx)?.and_then(|c| c.first().copied())
        else {
            return Ok(None);
        };
        // a section solved elsewhere is not the chain's
        if [&a.1, &b.1]
            .iter()
            .any(|x| (c.centre - x.centre).length() > 2.0 * apart)
        {
            return Ok(None);
        }
        let Some(f) = ahead(&c, p) else {
            return Ok(None);
        };
        if f.abs() <= tol {
            return Ok(Some(c));
        }
        // the end kept twice is halved (Illinois), or one end could stay for good
        if f * lo.1 > 0.0 {
            lo = (t, f);
            hi.1 *= 0.5;
        } else {
            hi = (t, f);
            lo.1 *= 0.5;
        }
    }
    Ok(None)
}

/// How far `p` is ahead of the plane of `c`'s triangle, signed by the triangle's own turn.
fn ahead(c: &Chord, p: Point3) -> Option<f64> {
    let [a, b, apex] = triangle(c)?;
    let n = (b - a).cross(apex - a);
    let d = (p - a).dot(n) / n.length();
    d.is_finite().then_some(d)
}

/// How far `p` is inside `c`'s triangle, seen along the triangle's normal; negative outside.
fn depth(c: &Chord, p: Point3) -> f64 {
    let Some([a, b, apex]) = triangle(c) else {
        return f64::NEG_INFINITY;
    };
    let Some(frame) = Frame::new(a, (b - a).cross(apex - a), b - a) else {
        return f64::NEG_INFINITY;
    };
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let flat = |q: Point3| Point2::new((q - a).dot(x), (q - a).dot(y));
    inside([a, b, apex].map(flat), flat(p))
}

/// How far `p` is inside the triangle `t`, the least of its distances to the sides' lines;
/// negative outside.
fn inside(t: [Point2; 3], p: Point2) -> f64 {
    let [a, b, c] = t;
    let turn = crate::mixed::cross(b - a, c - a).signum();
    [(a, b), (b, c), (c, a)]
        .iter()
        .map(|&(s, e)| turn * crate::mixed::cross(e - s, p - s) / (e - s).length())
        .fold(f64::INFINITY, f64::min)
}

/// An interval between two neighbouring stations of a run, and the sections the sheet is read
/// against in it.
#[derive(Clone, Default)]
struct Between {
    /// None yet, the middle one, or [`READS`] evenly spaced, in the run's order.
    sections: Vec<Chord>,
    /// The sheet's largest distance from them, as last read.
    off: f64,
    /// Which of them that is from.
    at: usize,
    /// The round whose sheet that was read on; `None` where the interval is to be read again.
    on: Option<usize>,
}

/// The sheet through `stations` of `runs` (the module docs), refined. Each round lofts the
/// sheet and reads its chord wall against the middle section of every interval and, once it
/// keeps to those, against [`READS`] sections of every interval; an interval it misses by
/// more than `tol` is halved, for at most [`ROUNDS`] rounds and [`MOST`] stations. Each
/// section is solved once. A round reads the halves and the intervals beside them, where the
/// new stations move the sheet; the sheet taken is read in full, and its largest distance is
/// the one answered.
fn sheet(
    body: &Brep,
    runs: &[Taken<'_>],
    mut stations: Vec<Vec<(f64, Chord)>>,
    corners: &[Vec<f64>],
    shares: Shares,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Sheet>, InsertError> {
    let mut between: Vec<Vec<Between>> = stations
        .iter()
        .map(|s| vec![Between::default(); s.len().saturating_sub(1)])
        .collect();
    for round in 0..ROUNDS {
        let chords = in_order(runs, &stations, tol);
        let at = corners_in_order(runs, &stations, corners, tol);
        let Some((lofted, all, middle)) = lofted(&chords, &at, shares, budget, cx)? else {
            return Ok(None);
        };
        // the chord wall: the last wall, one face per piece between corners. A wall collapsed
        // onto an edge the sections share has no faces (PF3059): the chord wall's would leave
        // the last faces another wall's, so the trim is not made then (the chords would have to
        // lie on the caps' shared edge); a collapse of another wall leaves the last faces the
        // chords'.
        if lofted.faces.collapsed.iter().any(|&(j, _)| j == CHORD_WALL) {
            return Ok(None);
        }
        let walls = &lofted.faces.walls;
        let Some(faces) = walls.get(walls.len().saturating_sub(at.len() + 1)..) else {
            return Ok(None);
        };
        let Some(wall) = faces
            .iter()
            .map(|&f| lofted.body.face(f).map(scx_brep::Face::surface))
            .collect::<Option<Vec<&Surface>>>()
        else {
            return Ok(None);
        };
        let mut worst = f64::INFINITY;
        for (reads, whole) in [(1, false), (READS, false), (READS, true)] {
            for (((run, _), st), bs) in runs.iter().zip(&stations).zip(&mut between) {
                if !read_at(body, run, st, bs, reads, tol, budget, cx)? {
                    return Ok(None);
                }
                if whole {
                    for b in bs.iter_mut().filter(|b| b.on != Some(round)) {
                        b.on = None;
                    }
                }
            }
            if !read(&wall, runs, &mut between, round, budget, cx)? {
                return Ok(None);
            }
            worst = between.iter().flatten().map(|b| b.off).fold(0.0, f64::max);
            if worst > tol {
                break;
            }
        }
        if worst <= tol {
            for (((run, _), st), bs) in runs.iter().zip(&stations).zip(&mut between) {
                for (b, ends) in bs.iter_mut().zip(st.windows(2)) {
                    if b.off >= PEAK * worst && !peak(body, run, &wall, b, ends, tol, budget, cx)? {
                        return Ok(None);
                    }
                }
            }
            worst = between.iter().flatten().map(|b| b.off).fold(0.0, f64::max);
        }
        if worst <= tol {
            return Ok(Some(Sheet {
                lofted,
                all,
                middle,
                off: worst,
            }));
        }
        for (st, bs) in stations.iter_mut().zip(&mut between) {
            halve(st, bs, tol);
        }
        if stations.iter().map(Vec::len).sum::<usize>() > MOST {
            return Ok(None);
        }
    }
    Ok(None)
}

/// Solves the sections of `run` that the intervals `between` its stations `st` lack of
/// `reads` (an odd number) each, evenly spaced; one that has its middle keeps it. `false`
/// where one does not solve.
#[allow(clippy::too_many_arguments)]
fn read_at(
    body: &Brep,
    run: &crate::trace::Run,
    st: &[(f64, Chord)],
    between: &mut [Between],
    reads: usize,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let lacks = |b: &Between| b.sections.len() < reads;
    let held = |b: &Between, k: usize| b.sections.len() == 1 && k == reads / 2;
    let ts: Vec<f64> = st
        .iter()
        .zip(st.iter().skip(1))
        .zip(between.iter())
        .filter(|(_, b)| lacks(b))
        .flat_map(|((lo, hi), b)| {
            (0..reads).filter(move |&k| !held(b, k)).map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let at = (k + 1) as f64 / (reads + 1) as f64;
                lo.0 + (hi.0 - lo.0) * at
            })
        })
        .collect();
    if ts.is_empty() {
        return Ok(true);
    }
    let Some(solved) = solved(body, run, &ts, reads == 1, tol, budget, cx)? else {
        return Ok(false);
    };
    let mut solved = solved.into_iter();
    for b in between.iter_mut().filter(|b| lacks(b)) {
        b.on = None;
        let middle = b.sections.pop();
        let before = if middle.is_some() { reads / 2 } else { reads };
        b.sections.extend(solved.by_ref().take(before));
        if let Some(m) = middle {
            b.sections.push(m);
            b.sections.extend(solved.by_ref().take(reads / 2));
        }
    }
    Ok(true)
}

/// The distances of `points` from the chord wall `wall` (its faces' surfaces, one per piece
/// between corners): the least over them. `None` where a distance is not found.
///
/// # Errors
///
/// A spent budget or a stop.
fn distances(
    wall: &[&Surface],
    points: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<f64>>, InsertError> {
    let mut least: Option<Vec<f64>> = None;
    for s in wall {
        let offs = match s.distances_along(points, budget, stop) {
            Ok(offs) => offs,
            Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
            Err(SurfaceError::Stopped) => return Err(Stopped.into()),
            Err(_) => return Ok(None),
        };
        least = Some(match least {
            None => offs,
            Some(l) => l.into_iter().zip(offs).map(|(a, b)| a.min(b)).collect(),
        });
    }
    Ok(least)
}

/// Reads `wall`, the sheet of `round`, against the sections of the intervals still to be
/// read, at both feet and the middle of each chord; `false` where a distance is not found.
fn read(
    wall: &[&Surface],
    runs: &[Taken<'_>],
    between: &mut [Vec<Between>],
    round: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    // in the chain's order, a stretch of neighbouring intervals at a time, so that each point
    // of it is near the last
    let mut order: Vec<(&mut Between, bool)> = Vec::new();
    for ((_, forward), bs) in runs.iter().zip(between) {
        let at = order.len();
        order.extend(bs.iter_mut().map(|b| (b, *forward)));
        if !forward && let Some(these) = order.get_mut(at..) {
            these.reverse();
        }
    }
    for stretch in order.chunk_by_mut(|a, b| a.0.on.is_none() == b.0.on.is_none()) {
        if stretch.first().is_none_or(|(b, _)| b.on.is_some()) {
            continue;
        }
        let mut points: Vec<Point3> = Vec::new();
        for (b, forward) in stretch.iter() {
            let each = b.sections.iter().map(|c| [c.feet[0], mid(c), c.feet[1]]);
            if *forward {
                points.extend(each.flatten());
            } else {
                points.extend(each.rev().flatten());
            }
        }
        budget.charge(u64::try_from(points.len()).unwrap_or(u64::MAX))?;
        let Some(offs) = distances(wall, &points, budget, cx.stop)? else {
            return Ok(false);
        };
        let mut offs = offs.into_iter();
        for (b, forward) in stretch {
            let n = b.sections.len();
            (b.off, b.at) = (0.0, n / 2);
            for k in 0..n {
                let off = offs.by_ref().take(3).fold(0.0, f64::max);
                if off > b.off {
                    (b.off, b.at) = (off, if *forward { k } else { n - 1 - k });
                }
            }
            b.on = Some(round);
        }
    }
    Ok(true)
}

/// Reads the interval `b` between the stations `ends` again about its largest reading,
/// [`CLOSER`] sections to each side of it as far as the next one, twice over, so that a
/// distance that peaks between two sections (beside the crossing of a rail from one face to
/// the next) is found. `false` where a section or a distance is not.
#[allow(clippy::too_many_arguments)]
fn peak(
    body: &Brep,
    run: &crate::trace::Run,
    wall: &[&Surface],
    b: &mut Between,
    ends: &[(f64, Chord)],
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let (Some((lo, _)), Some((hi, _))) = (ends.first(), ends.last()) else {
        return Ok(false);
    };
    let [mut at, mut step] = {
        #[allow(clippy::cast_precision_loss)]
        let [k, n] = [b.at + 1, b.sections.len() + 1].map(|k| k as f64);
        [lo + (hi - lo) * (k / n), (hi - lo) / n]
    };
    for _ in 0..2 {
        #[allow(clippy::cast_precision_loss)]
        let closer = CLOSER as f64 + 1.0;
        step /= closer;
        let mut ts: Vec<f64> = Vec::with_capacity(2 * CLOSER);
        let mut d = -closer + 1.0;
        while d < closer {
            let t = at + step * d;
            if d != 0.0 && *lo < t && t < *hi {
                ts.push(t);
            }
            d += 1.0;
        }
        let Some(chords) = solved(body, run, &ts, false, tol, budget, cx)? else {
            return Ok(false);
        };
        let points: Vec<Point3> = chords
            .iter()
            .flat_map(|c| [c.feet[0], mid(c), c.feet[1]])
            .collect();
        budget.charge(u64::try_from(points.len()).unwrap_or(u64::MAX))?;
        let Some(offs) = distances(wall, &points, budget, cx.stop)? else {
            return Ok(false);
        };
        for (t, off) in ts.iter().zip(offs.chunks(3)) {
            let off = off.iter().copied().fold(0.0, f64::max);
            if off > b.off {
                (b.off, at) = (off, *t);
            }
        }
    }
    Ok(true)
}

/// Each interval of `st` that the sheet misses by more than `tol` halved at its middle (its
/// section kept as the new station), its two halves' sections not yet solved, and the
/// intervals beside it to be read again.
fn halve(st: &mut Vec<(f64, Chord)>, between: &mut Vec<Between>, tol: f64) {
    let mut s2: Vec<(f64, Chord)> = Vec::with_capacity(2 * st.len());
    let mut b2: Vec<Between> = Vec::with_capacity(2 * between.len());
    let mut split = false;
    for ((a, b), mut x) in st.iter().zip(st.iter().skip(1)).zip(between.drain(..)) {
        s2.push(*a);
        match x.sections.get(x.sections.len() / 2) {
            Some(c) if x.off > tol => {
                if let Some(before) = b2.last_mut() {
                    before.on = None;
                }
                s2.push((0.5 * (a.0 + b.0), *c));
                b2.extend([Between::default(), Between::default()]);
                split = true;
            }
            _ => {
                if split {
                    x.on = None;
                }
                b2.push(x);
                split = false;
            }
        }
    }
    if let Some(last) = st.last() {
        s2.push(*last);
    }
    *st = s2;
    *between = b2;
}

/// The stations of every run in the chain's order, one kept where two runs meet.
fn in_order(runs: &[Taken<'_>], stations: &[Vec<(f64, Chord)>], tol: f64) -> Vec<Chord> {
    let mut chords: Vec<Chord> = Vec::new();
    for ((_, forward), st) in runs.iter().zip(stations) {
        let mut these: Vec<Chord> = st.iter().map(|(_, c)| *c).collect();
        if !forward {
            these.reverse();
        }
        for c in these {
            if !chords
                .last()
                .is_some_and(|l| (l.centre - c.centre).length() <= tol)
            {
                chords.push(c);
            }
        }
    }
    chords
}

/// The places of the `corners` (each run's seam sections' parameters) among the stations of
/// every run in the chain's order, as [`in_order`] lists them.
fn corners_in_order(
    runs: &[Taken<'_>],
    stations: &[Vec<(f64, Chord)>],
    corners: &[Vec<f64>],
    tol: f64,
) -> Vec<usize> {
    let mut at: Vec<usize> = Vec::new();
    let mut last: Option<Chord> = None;
    let mut count = 0usize;
    for (((_, forward), st), cs) in runs.iter().zip(stations).zip(corners) {
        let mut these: Vec<&(f64, Chord)> = st.iter().collect();
        if !forward {
            these.reverse();
        }
        for (t, c) in these {
            let kept = !last.is_some_and(|l| (l.centre - c.centre).length() <= tol);
            if kept {
                count += 1;
                last = Some(*c);
            }
            if cs.contains(t) {
                at.push(count - 1);
            }
        }
    }
    at.dedup();
    at
}

/// The sections of `run` at `ts`, each proved a station where `proved`; `None` where one
/// does not solve.
#[allow(clippy::too_many_arguments)]
fn solved(
    body: &Brep,
    run: &crate::trace::Run,
    ts: &[f64],
    proved: bool,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Chord>>, InsertError> {
    match crate::trace::chords_at(body, run, ts, proved, tol, budget, cx.stop) {
        Ok(c) => Ok(Some(c)),
        Err(crate::TraceError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
        Err(crate::TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The index of the chord wall among the loft's walls: each section's last segment is its chord
/// ([`lofted`]).
const CHORD_WALL: usize = 2;

/// The loft through the triangles of `chords` (the module docs), every corner of them and
/// the middle chord's middle; `None` where a triangle or the loft is not made.
#[allow(clippy::type_complexity)]
fn lofted(
    chords: &[Chord],
    corners: &[usize],
    shares: Shares,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<
    Option<(
        scx_make::Made<scx_make::loft::LoftFaces>,
        Vec<Point3>,
        Point3,
    )>,
    InsertError,
> {
    if chords.len() < 4 {
        return Ok(None);
    }
    let middle = chords.get(chords.len() / 2).map_or(Point3::ORIGIN, mid);
    // the loft's sections, each the triangle of its chord (module docs)
    let dir_of = |i: usize| -> Vec3 {
        let a = chords.get(i.saturating_sub(1)).map_or(middle, mid);
        let b = chords
            .get((i + 1).min(chords.len() - 1))
            .map_or(middle, mid);
        b - a
    };
    let mut sections = Vec::with_capacity(chords.len());
    let mut all: Vec<Point3> = Vec::with_capacity(3 * chords.len());
    for (i, c) in chords.iter().enumerate() {
        let Some(tri) = triangle_by(c, shares) else {
            return Ok(None);
        };
        let [a, b, apex] = tri;
        let m = mid(c);
        // counterclockwise about the way the chain runs, the chord last either way, so that the
        // loft's last wall is the chords', and the corner the loft's chord lengths count twice
        // (the last piece's start) is one of theirs, not the apex
        let mut normal = (b - a).cross(apex - m);
        let (first, second) = if normal.dot(dir_of(i)) < 0.0 {
            normal *= -1.0;
            (b, a)
        } else {
            (a, b)
        };
        let Some(frame) = Frame::new(m, normal, second - first) else {
            return Ok(None);
        };
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let local = |p: Point3| Point2::new((p - m).dot(x), (p - m).dot(y));
        let (la, lb, lc) = (local(first), local(second), local(apex));
        sections.push(Section::new(
            frame,
            vec![
                Segment::line(lb, lc),
                Segment::line(lc, la),
                Segment::line(la, lb),
            ],
        ));
        all.extend([a, b, apex]);
    }
    // the round's walk of its sections, then the loft, which charges the scratch itself
    cx.stop.check()?;
    budget.charge(chords.len() as u64)?;
    let rule = Loft::new(LoftRules::as_saved()).with_corners(corners.to_vec());
    let lofted = match on_balance(budget, cx, |cx| loft(&sections, &rule, cx), |_| 0)? {
        Ok(lofted) => lofted,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    Ok(Some((lofted, all, middle)))
}

/// The chord's middle.
fn mid(c: &Chord) -> Point3 {
    let [a, b] = c.feet;
    a + (b - a) * 0.5
}

/// The section triangle of `c`: its chord run on past both feet, and the apex beyond the
/// edge (module docs).
fn triangle(c: &Chord) -> Option<[Point3; 3]> {
    triangle_by(c, SHARES)
}

/// [`triangle`] by the `shares` of the chord's length it runs past the feet and beyond the edge.
fn triangle_by(c: &Chord, shares: Shares) -> Option<[Point3; 3]> {
    let [f0, f1] = c.feet;
    let along = f1 - f0;
    let len = along.length();
    let m = mid(c);
    let out = if c.on_edge {
        c.centre - m
    } else {
        m - c.centre
    };
    let reach = out.length();
    if !(len > 0.0 && reach > 0.0 && len.is_finite() && reach.is_finite()) {
        return None;
    }
    // past the corner a held section's feet may stand closer together than the edge is off them
    let beyond = shares.apex * len + if c.on_edge { reach } else { 0.0 };
    Some([
        f0 - along * shares.feet,
        f1 + along * shares.feet,
        m + out * (beyond / reach),
    ])
}

/// A plane cut: a point on it and its normal toward the side kept.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cut {
    pub(crate) at: Point3,
    pub(crate) normal: Vec3,
}

/// The plane of the one face at `v` that is not among `chain_faces`, its normal turned
/// toward `keep`; `None` where there is no such face or it is not a plane.
pub(crate) fn end_plane(
    body: &Brep,
    v: VertexId,
    chain_faces: &[FaceId],
    keep: Point3,
) -> Option<Cut> {
    end_face_plane(body, v, chain_faces, keep).map(|(_, c)| c)
}

/// [`end_plane`] with the end face it is the plane of.
pub(crate) fn end_face_plane(
    body: &Brep,
    v: VertexId,
    chain_faces: &[FaceId],
    keep: Point3,
) -> Option<(FaceId, Cut)> {
    let end = end_face(body, v, chain_faces)?;
    plane_cut(body, end, keep).map(|cut| (end, cut))
}

/// The plane of the face `end`, its normal turned toward `keep`; `None` where it is not a plane.
pub(crate) fn plane_cut(body: &Brep, end: FaceId, keep: Point3) -> Option<Cut> {
    let face = body.face(end)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    Some(turned(p, keep))
}

/// `p` as a cut, its normal turned toward `keep`.
pub(crate) fn turned(p: &Plane, keep: Point3) -> Cut {
    let frame = p.frame();
    let at = frame.origin();
    let mut normal: Vec3 = frame.z().into();
    if (keep - at).dot(normal) < 0.0 {
        normal *= -1.0;
    }
    Cut { at, normal }
}

/// The one face at `v` that is not among `chain_faces`; `None` where there is not one.
pub(crate) fn end_face(body: &Brep, v: VertexId, chain_faces: &[FaceId]) -> Option<FaceId> {
    let vx = body.vertex(v)?;
    let mut ends: Vec<FaceId> = Vec::new();
    for e in vx.edges() {
        for f in e.fins() {
            if !chain_faces.contains(&f.face) && !ends.contains(&f.face) {
                ends.push(f.face);
            }
        }
    }
    match *ends.as_slice() {
        [end] => Some(end),
        _ => None,
    }
}

/// The corners and faces of a polyhedron, as its maker takes them.
type Corners = (Vec<Point3>, Vec<Vec<usize>>);

/// The slab kept by both cuts about the points `all`: a hexahedron whose four sides run
/// along the line between the cuts' sides, padded past the points.
fn slab(all: &[Point3], c0: Cut, c1: Cut) -> Option<Corners> {
    let n = all.len().max(1) as f64;
    let centre = Point3::ORIGIN
        + all.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, p| {
            acc + (*p - Point3::ORIGIN)
        }) / n;
    // along: from the start cut's side to the end cut's
    let d = c0.normal - c1.normal;
    let frame = Frame::new(centre, d, Vec3::new(1.0, 0.0, 0.0))
        .or_else(|| Frame::new(centre, d, Vec3::new(0.0, 1.0, 0.0)))?;
    let (x, y, z): (Vec3, Vec3, Vec3) = (frame.x().into(), frame.y().into(), frame.z().into());
    let (mut lx, mut hx, mut ly, mut hy) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in all {
        let (qx, qy) = ((*p - centre).dot(x), (*p - centre).dot(y));
        (lx, hx, ly, hy) = (lx.min(qx), hx.max(qx), ly.min(qy), hy.max(qy));
    }
    // where along the side through `base` each cut meets it
    let meet = |base: Point3, c: &Cut| {
        let den = z.dot(c.normal);
        let t = (c.at - base).dot(c.normal) / den;
        (den.abs() > 1e-9 && t.is_finite()).then_some(t)
    };
    // how far the end cut stands past the start cut along the side through `base`
    let length = |base: Point3| Some(meet(base, &c1)? - meet(base, &c0)?);
    let pad = 0.5 * (hx - lx).max(hy - ly) + 1.0;
    // cuts that are not parallel meet in a line, past which the sides would run backwards: a
    // side of the quad whose full pad would reach it is padded half way to where its
    // corners' length is zero instead (row PF1986: the end faces of a quarter turn at right
    // angles); every slab that built before keeps its full pad
    let dirs = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let box_corner = |k: usize| {
        let (sx, sy) = dirs.get(k).copied().unwrap_or((0.0, 0.0));
        let qx = if sx < 0.0 { lx } else { hx };
        let qy = if sy < 0.0 { ly } else { hy };
        (qx, qy, sx, sy)
    };
    let mut pads = [pad; 4];
    for (k, p) in pads.iter_mut().enumerate() {
        let (qx, qy, sx, sy) = box_corner(k);
        let at = |d: f64| length(centre + x * (qx + sx * d) + y * (qy + sy * d));
        let (Some(l0), Some(l1)) = (at(0.0), at(1.0)) else {
            return None;
        };
        let slope = l1 - l0;
        if slope < 0.0 && l0 > 0.0 && l0 + slope * pad <= 0.0 {
            *p = 0.5 * l0 / -slope;
        }
    }
    let quad: Vec<Vec3> = (0..4)
        .map(|k| {
            let (qx, qy, sx, sy) = box_corner(k);
            let d = pads.get(k).copied().unwrap_or(pad);
            x * (qx + sx * d) + y * (qy + sy * d)
        })
        .collect();
    let mut corners = Vec::with_capacity(8);
    for c in [c0, c1] {
        for q in &quad {
            let base = centre + *q;
            corners.push(base + z * meet(base, &c)?);
        }
    }
    // the start cut's corners before the end cut's along the slab; where they are not, the
    // cuts' line of meeting runs through the points' box even at the half pad, and the kept
    // part is the wedge between the cuts instead (row PF1986)
    for k in 0..4 {
        let (Some(a), Some(b)) = (corners.get(k), corners.get(k + 4)) else {
            return None;
        };
        if (*b - *a).dot(z) <= 0.0 {
            return wedge(all, c0, c1);
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2, 3],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ],
    );
    Some((corners, rings))
}

/// The wedge kept by both cuts about the points `all`, where the cuts' planes meet in a line
/// that [`slab`]'s hexahedron cannot stand clear of (row PF1986: the end faces of a quarter
/// turn at right angles, a round reaching round past where they meet): a prism on that line,
/// its two sides on the cuts, its far side and ends padded past the points. `None` where the
/// cuts are parallel.
fn wedge(all: &[Point3], c0: Cut, c1: Cut) -> Option<Corners> {
    let (n0, n1) = (c0.normal, c1.normal);
    let m = n0.cross(n1);
    let below = m.dot(m);
    if below.is_nan() || below <= 0.0 {
        return None;
    }
    let u = m / below.sqrt();
    let n = all.len().max(1) as f64;
    let centre = all.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, p| {
        acc + (*p - Point3::ORIGIN)
    }) / n;
    // the point of the meeting line level with the points' centre along it: on both planes,
    // and at the centre's place along `u` (`m` square to both normals)
    let (d0, d1) = (
        n0.dot(c0.at - Point3::ORIGIN),
        n1.dot(c1.at - Point3::ORIGIN),
    );
    let du = centre.dot(u) * below.sqrt();
    let apex = Point3::ORIGIN + (n1.cross(m) * d0 + m.cross(n0) * d1 + m * du) / below;
    // each side runs from the line along its cut, into the other cut's kept side
    let side = |on: Vec3, other: Vec3| {
        let a = u.cross(on);
        if a.dot(other) < 0.0 { a * -1.0 } else { a }
    };
    let (a0, a1) = (side(n0, n1), side(n1, n0));
    let (k0, k1) = (a0.dot(n1), a1.dot(n0));
    if !(k0 > 0.0 && k1 > 0.0) {
        return None;
    }
    // how far each point stands out from the line (along `a0` by its height over cut 1's
    // plane, along `a1` by its height over cut 0's), and along the line
    let (mut reach, mut lo, mut hi) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for p in all {
        let r = *p - apex;
        reach = reach.max(r.dot(n1) / k0 + r.dot(n0) / k1);
        lo = lo.min(r.dot(u));
        hi = hi.max(r.dot(u));
    }
    if lo.is_nan() || hi.is_nan() || lo > hi {
        return None;
    }
    let pad = 0.5 * (hi - lo).max(reach) + 1.0;
    let (lo, hi, reach) = (lo - pad, hi + pad, reach + pad);
    let mut corners = Vec::with_capacity(6);
    for s in [lo, hi] {
        let on = apex + u * s;
        corners.extend([on, on + a0 * reach, on + a1 * reach]);
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
    );
    Some((corners, rings))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::{Budget, Stop};

    use super::*;

    /// The chord from `(x, 1, 0)` to `(x, 0, 1)` of a ball at `(x, 1, 1)`, its feet swapped
    /// where `swapped`.
    fn chord(x: f64, swapped: bool) -> Chord {
        let (a, b) = (Point3::new(x, 1.0, 0.0), Point3::new(x, 0.0, 1.0));
        Chord {
            centre: Point3::new(x, 1.0, 1.0),
            feet: if swapped { [b, a] } else { [a, b] },
            on_edge: false,
        }
    }

    /// The loft's last wall is the chords' whichever way they run and whichever foot is
    /// first: every chord's middle is on it.
    #[test]
    fn the_last_wall_is_the_chords_either_way_along_the_chain() {
        for (back, swapped) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut chords: Vec<Chord> = [0.0, 1.0, 2.0, 3.0, 4.0]
                .map(|x| chord(x, swapped))
                .to_vec();
            if back {
                chords.reverse();
            }
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let (made, _, _) = lofted(&chords, &[], SHARES, &mut Budget::unlimited(), &mut cx)
                .unwrap()
                .unwrap();
            let wall = made.body.face(*made.faces.walls.last().unwrap()).unwrap();
            for c in &chords {
                let on = wall
                    .surface()
                    .invert(mid(c), None, None, &mut Budget::unlimited(), &stop)
                    .unwrap();
                let d = (wall.surface().point(on.foot().at) - mid(c)).length();
                assert!(d < 1e-9, "{back} {swapped}: {d}");
            }
        }
    }

    /// A sheet turning a corner at a seam section: the chord wall is one face per piece, the
    /// last `corners + 1` of the walls, and every chord's middle is on one of them (row
    /// `PF2260`).
    #[test]
    fn the_chord_wall_turns_its_corner_in_two_faces() {
        let chords: Vec<Chord> = (0..9).map(|i| chord(f64::from(i), false)).collect();
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (made, _, _) = lofted(&chords, &[4], SHARES, &mut Budget::unlimited(), &mut cx)
            .unwrap()
            .unwrap();
        // three walls (the triangle's sides), each cut at the corner
        let walls = &made.faces.walls;
        assert_eq!(walls.len(), 6);
        let wall: Vec<&Surface> = walls[4..]
            .iter()
            .map(|&f| made.body.face(f).unwrap().surface())
            .collect();
        let points: Vec<Point3> = chords.iter().map(mid).collect();
        let offs = distances(&wall, &points, &mut Budget::unlimited(), &stop)
            .unwrap()
            .unwrap();
        for (k, d) in offs.iter().enumerate() {
            assert!(*d < 1e-9, "chord {k}: {d}");
        }
    }

    /// A seam section is a station of its own inside an interval, takes the place of a station
    /// within [`SEAM_NEAR`] of its interval from it, and is no corner at or past the run's ends.
    #[test]
    fn a_seam_section_is_seated_among_the_stations() {
        let stations = || -> Vec<(f64, Chord)> {
            (0..5)
                .map(|i| (f64::from(i), chord(f64::from(i), false)))
                .collect()
        };
        let mut st = stations();
        assert_eq!(seated(&mut st, 1.5, chord(1.5, false)), Some(1.5));
        assert_eq!(st.len(), 6);
        assert_eq!(st[2].0, 1.5);
        let mut st = stations();
        assert_eq!(seated(&mut st, 2.0005, chord(2.0005, false)), Some(2.0005));
        assert_eq!(st.len(), 5);
        assert_eq!(st[2].0, 2.0005);
        for t in [0.0004, 3.9996, -1.0, 4.0, 5.0] {
            let mut st = stations();
            assert_eq!(seated(&mut st, t, chord(t, false)), None, "{t}");
            assert_eq!(st.len(), 5);
        }
    }

    /// How deep a point is in a section: past the chord, on it, and on the kept side of it;
    /// seen along the section's normal, so a point off its plane is as deep.
    #[test]
    fn a_point_is_as_deep_in_a_section_as_it_is_past_the_chord() {
        for swapped in [false, true] {
            let c = chord(0.0, swapped);
            let h = 0.5_f64.sqrt();
            for past in [-0.1, -1e-6, 0.0, 1e-6, 0.1] {
                for off in [0.0, 0.3] {
                    let p = Point3::new(off, 0.5 - past * h, 0.5 - past * h);
                    assert!((depth(&c, p) - past).abs() < 1e-12, "{swapped} {past}");
                    assert!((ahead(&c, p).unwrap().abs() - off).abs() < 1e-12);
                }
            }
        }
    }

    /// The halves of a split interval and the intervals beside it are read again, the others
    /// not; the middle section becomes the station between the halves.
    #[test]
    fn a_split_interval_and_its_neighbours_are_read_again() {
        let mut st: Vec<(f64, Chord)> = (0..6)
            .map(|i| (f64::from(i), chord(f64::from(i), false)))
            .collect();
        let mut between: Vec<Between> = (0..5)
            .map(|i| Between {
                sections: vec![chord(f64::from(i) + 0.5, false)],
                off: if i == 3 { 2.0 } else { 0.5 },
                at: 0,
                on: Some(7),
            })
            .collect();
        halve(&mut st, &mut between, 1.0);
        let at: Vec<f64> = st.iter().map(|s| s.0).collect();
        assert_eq!(at, [0.0, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0]);
        assert_eq!(st.get(4).map(|s| s.1), Some(chord(3.5, false)));
        let on: Vec<Option<usize>> = between.iter().map(|b| b.on).collect();
        assert_eq!(on, [Some(7), Some(7), None, None, None, None]);
        let held: Vec<usize> = between.iter().map(|b| b.sections.len()).collect();
        assert_eq!(held, [1, 1, 1, 0, 0, 1]);
    }

    /// Row `PF11521`: the section's apex stands beyond the edge, on the open side of the chord, both
    /// where the centre is a ball's in the material and where it is the edge's own point.
    #[test]
    fn the_apex_stands_beyond_the_edge_from_either_centre() {
        // the material below z = 0 and left of x = 0, its edge along y through the origin
        let feet = [Point3::new(-1.0, 0.0, 0.0), Point3::new(0.0, 0.0, -1.0)];
        let ball = Point3::new(-1.0, 0.0, -1.0);
        for (centre, on_edge) in [(ball, false), (Point3::ORIGIN, true)] {
            let section = Chord {
                centre,
                feet,
                on_edge,
            };
            let apex = triangle(&section).map(|[_, _, apex]| apex);
            assert!(
                apex.is_some_and(|a| a.x > 0.0 && a.z > 0.0),
                "on the edge {on_edge}: {apex:?}"
            );
        }
    }
}
