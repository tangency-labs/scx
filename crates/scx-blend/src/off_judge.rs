// Written for solidcorex. Apache-2.0.
//! The pin's judgement of whether a round whose rail is off its face at the edge's middle
//! ([`Overflow::Off`](crate::Overflow::Off)) overflows that face between the edge's ends
//! (row `PF4488`; the pin's `rails_fit_their_faces_judged_with_ops`, `fillet_solver::p5::
//! rails_fit`, for an open rail): its rails, classified against the faces they lie on, are
//! off a face between the ends only where a run of the rail off the face neither starts nor
//! ends at an end of the rail, or runs off at an end across an edge of the face other than
//! the face's side edge there (`leaves_past_an_end`, `side_edge_ends`). A run off the face
//! at an end, crossing the side edge at that end, lies past the end: the corner there trims
//! it, and the round is not refused (the pin builds a square pyramid's apex chamfer so,
//! whose rails run off their triangles past the apex).
//!
//! **Sampled.** The rails are read at [`STATIONS`] even stations of the edge, each the
//! ball's section as Newton leaves it ([`crate::trace::sections_along`], the pin's own
//! sections of the rail before its classification), and each foot told against its face
//! ([`crate::tight::on_face_within`]); where a rail goes off its face, the crossing is found by
//! halving between the stations, and the edge of the face it crosses is the one nearest the
//! crossing. A rail off its face at every station overflows it (the pin's `!on_face`), but
//! on a concave chain with the concave-overflow trim on: where a concave chamfer fills the face
//! over whole up to the walls past its rims (row PF4500, [`crate::rims`], the pin's
//! `concave_blend_rims_of_face`), that rail fits, the walls trimming it, and the chain's other
//! rails decide; with the trim off (the pin's retry of a blend that took the trim and failed,
//! `blend_session`; asked only where scx's build refuses), that rail overflows, and a chain
//! none of whose rails took the trim is not judged (undecided), as the pin retries only a
//! blend that took it. Any other such rail leaves the judgement undecided, to the build, in
//! either reading. Fewer than half the stations solved, a rail on two faces, or a crossing near no edge leaves the judgement undecided (`None`): the caller
//! keeps its own answer. A closed edge (one vertex, no end to trim a run past) is judged only
//! where each rail is wholly on its face or wholly off it.
//!
//! **Into the material** (row PF4475, the pin's `RailsFit::into_material` and
//! `RoundIntoMaterial`): a convex round's rail nowhere on its face, whose point at the edge's
//! middle lies nearest an edge of the face concave there (a counterbore's floor below the
//! band the round's rim rolls on), runs into the body's material ([`Judged::IntoMaterial`]);
//! the pin refuses it so before it classes the overflow otherwise. A chord (the pin's linear
//! generator) is not judged so, as in the pin, nor is a round the pin reads as ending under a
//! taller wall before its executives run ([`crate::carried_down`], row PF4759), whose
//! judgement is left to the build. The pin's closed rails, continued cliffs,
//! pinched ends, runs past both ends and a run off between the ends judged into the material
//! are not read here (ledger: partial).

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::TraceError;
use crate::trace::{At, SectionNear};
use crate::{BlendAsk, InsertError, Plan};

/// The pin's judgement of an Off chain's rails ([`judged`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Judged {
    /// Every rail stays on its face between the edge's ends.
    Fits,
    /// A rail runs off its face between the edge's ends.
    Off,
    /// A convex round's rail, nowhere on face `face`, runs into the material past `across`, an
    /// edge of the face concave there (module docs).
    IntoMaterial {
        /// The asked edge.
        edge: EdgeId,
        /// The face's edge nearest the rail.
        across: EdgeId,
        /// The face the rail is off.
        face: FaceId,
    },
}

/// The stations each rail is read at, the edge's ends among them.
pub(crate) const STATIONS: usize = 33;

/// How many tolerances from an edge (or a vertex) a crossing is read as on it.
const NEAR: f64 = 1.0e3;

/// The points of an edge read for its distance from a crossing.
const EDGE_SAMPLES: usize = 64;

/// The halvings that find where a rail leaves its face between two stations.
const HALVINGS: usize = 12;

/// Whether the rails of every edge of chain `chain` stay on their faces between the edge's
/// ends as the pin judges it, its concave-overflow trim on or off (`trim`, module docs):
/// [`Judged::Fits`] where they do, [`Judged::Off`]
/// where one runs off its face between the ends, [`Judged::IntoMaterial`] (before either)
/// where a convex round's rail runs into the material, `None` undecided.
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)]
pub(crate) fn judged(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    chain: usize,
    trim: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Judged>, InsertError> {
    let Some(planned) = plan.chains().get(chain) else {
        return Ok(None);
    };
    let Some(ask) = asks.get(planned.ask()) else {
        return Ok(None);
    };
    let edges: Vec<EdgeId> = planned
        .chain()
        .links()
        .iter()
        .flat_map(|l| l.pieces().iter())
        .collect();
    let concave = planned.bend() == crate::Bend::Concave;
    // the pin retries with the trim off only a blend that took it (`blend_session`,
    // `trim.taken`): a convex chain never takes it
    if !trim && !concave {
        return Ok(None);
    }
    let mut judged = Judged::Fits;
    let mut taken = false;
    for &e in &edges {
        match edge_judged(body, &edges, e, ask, (concave, trim), tol, budget, stop)? {
            Some((Judged::Fits, took)) => taken |= took,
            Some((Judged::Off, took)) => {
                taken |= took;
                judged = Judged::Off;
            }
            // a round ending under a taller wall the pin builds before its executives judge
            // anything ([`crate::carried_down`], row PF4759): left to the build
            Some((Judged::IntoMaterial { .. }, _))
                if crate::carried_down::may_hold(body, asks, tol) =>
            {
                return Ok(None);
            }
            Some((into @ Judged::IntoMaterial { .. }, _)) => return Ok(Some(into)),
            None => return Ok(None),
        }
    }
    // with the trim off, read only where a rail had taken it (as above)
    if !trim && !taken {
        return Ok(None);
    }
    Ok(Some(judged))
}

/// [`judged`] for the one edge `e` of the chain of `edges`, and whether a rail of it took the
/// concave-overflow trim (a concave rail nowhere on its face, filling it up to the walls past
/// its rims).
#[allow(clippy::too_many_arguments)]
fn edge_judged(
    body: &Brep,
    edges: &[EdgeId],
    e: EdgeId,
    ask: &BlendAsk,
    (concave, trim): (bool, bool),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Judged, bool)>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    let ends = edge.ends();
    // a closed edge (one vertex) has no end to trim a run past
    let closed = ends[0] == ends[1];
    let (ta, tb) = (interval.min(), interval.max());
    #[allow(clippy::cast_precision_loss)] // a few dozen stations
    let stations: Vec<f64> = (0..STATIONS)
        .map(|i| ta + (tb - ta) * i as f64 / (STATIONS - 1) as f64)
        .collect();
    let read = Reader {
        body,
        edges,
        e,
        ask,
        tol,
    };
    // the stations a section is solved at (the pin's rail is the untrimmed blend's, whole
    // along the edge; a station Newton does not solve is read past), at least half of them
    let solved = read.sections(&stations, budget, stop)?;
    let (at, sections): (Vec<f64>, Vec<SectionNear>) = stations
        .iter()
        .zip(solved)
        .filter_map(|(&t, s)| s.map(|s| (t, s)))
        .unzip();
    if 2 * sections.len() < STATIONS {
        return Ok(None);
    }
    let mut fit = true;
    let mut taken = false;
    for rail in 0..2 {
        let mut on = Vec::with_capacity(at.len());
        let mut face = None;
        for s in &sections {
            let (Some(&f), Some(&foot)) = (s.faces.get(rail), s.near.feet.get(rail)) else {
                return Ok(None);
            };
            if face.is_some_and(|g| g != f) {
                return Ok(None);
            }
            face = Some(f);
            match crate::tight::on_face_within(body, f, foot, tol, false, budget, stop)? {
                Some(x) => on.push(x),
                None => return Ok(None),
            }
        }
        let Some(face) = face else {
            return Ok(None);
        };
        // a rail nowhere on its face overflows it (the pin's `!on_face`). On a concave chain,
        // where a chamfer fills the face over whole up to the walls past its rims (row PF4500,
        // [`crate::rims::rims_of_face`], the pin's `concave_blend_rims_of_face`), that rail
        // fits with the trim on, and overflows with it off (the pin's retry, only where the
        // trim was taken); any other rail of a concave chain is left to the build
        if on.iter().all(|x| !x) {
            if concave {
                let ask = (ask.section, crate::Bend::Concave, ask.size.scale().mm());
                if crate::rims::rims_of_face(body, face, e, ask, budget, stop)?.is_none() {
                    return Ok(None);
                }
                taken = true;
                if !trim {
                    fit = false;
                }
                continue;
            }
            // a round's rail into the material (module docs), read at the station nearest
            // the edge's middle (the pin's rail point nearest the edge's middle)
            if ask.section != scx_surface::blend::Section::Chord {
                let mid = 0.5 * (ta + tb);
                let near_mid = at
                    .iter()
                    .zip(&sections)
                    .min_by(|a, b| (a.0 - mid).abs().total_cmp(&(b.0 - mid).abs()))
                    .and_then(|(_, s)| s.near.feet.get(rail).copied());
                let Some(foot) = near_mid else {
                    return Ok(None);
                };
                let Some(across) = nearest_edge(body, face, None, foot).map(|(_, g)| g) else {
                    return Ok(None);
                };
                let character =
                    crate::plan::character(body, across, ask.size.scale().mm(), budget, stop)
                        .map_err(InsertError::Plan)?;
                if character == crate::plan::Character::Sharp(crate::Bend::Concave) {
                    return Ok(Some((
                        Judged::IntoMaterial {
                            edge: e,
                            across,
                            face,
                        },
                        false,
                    )));
                }
            }
            fit = false;
            continue;
        }
        // a closed edge's rail partly on its face: its runs off are not judged here
        if closed {
            if on.iter().any(|x| !x) {
                return Ok(None);
            }
            continue;
        }
        // each run off the face, by its first and last station
        for (first, last) in off_runs(&on) {
            let (from_start, to_end) = (first == 0, last + 1 == on.len());
            if !from_start && !to_end {
                // off the face between the ends
                fit = false;
                continue;
            }
            // off at an end: where the rail leaves, between the run's station nearest the
            // middle and the station on the face beside it
            let station = |i: Option<usize>| i.and_then(|i| at.get(i).copied());
            let (off_t, on_t, end) = if from_start {
                (station(Some(last)), station(last.checked_add(1)), ends[0])
            } else {
                (station(Some(first)), station(first.checked_sub(1)), ends[1])
            };
            let (Some(off_t), Some(on_t)) = (off_t, on_t) else {
                return Ok(None);
            };
            let Some(crossing) = read.crossing(face, rail, [on_t, off_t], budget, stop)? else {
                return Ok(None);
            };
            match crossed_side(body, e, face, end, crossing, tol) {
                Some(true) => {}
                Some(false) => fit = false,
                None => return Ok(None),
            }
        }
    }
    Ok(Some((if fit { Judged::Fits } else { Judged::Off }, taken)))
}

/// Whether edge `g` of `face` runs inside the band the blend of `e` by `ask` lays on that face
/// (row PF6951): read on whatever surfaces and curves there are, a net as a net. From each of
/// [`STATIONS`] even points of `g`, the station of `e` nearest it, and the blend's foot on the
/// face there: the point is in the band where it lies between `e` and that foot, more than
/// `tol` from either. Read from `g`'s side, so a wall shorter than the stations of `e` stand
/// apart is not stepped over. `None` where no point tells and a station past which one lies is
/// not solved.
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)]
pub(crate) fn foot_in_band(
    body: &Brep,
    edges: &[EdgeId],
    e: EdgeId,
    ask: &BlendAsk,
    (face, g): (FaceId, EdgeId),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let (Some(x), Some(y)) = (body.edge(e), body.edge(g)) else {
        return Ok(None);
    };
    let (
        EdgeShape::Curve { curve, interval },
        EdgeShape::Curve {
            curve: foot,
            interval: along,
        },
    ) = (x.shape(), y.shape())
    else {
        return Ok(None);
    };
    let closed = x.ends()[0] == x.ends()[1];
    let read = Reader {
        body,
        edges,
        e,
        ask,
        tol,
    };
    let mut told = true;
    for i in 0..STATIONS {
        #[allow(clippy::cast_precision_loss)] // a few dozen stations
        let q = foot.point(along.evaluate(i as f64 / (STATIONS - 1) as f64));
        let t = match curve.invert_within(q, Some(interval), budget, stop) {
            Ok(i) => i.foot().at,
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => {
                told = false;
                continue;
            }
        };
        // past an end of the edge, or within `tol` of its level: the end's, not the band's
        let from = curve.point(t);
        let at_end = |t: f64| (curve.point(t) - from).length() <= tol;
        let past = t <= interval.min() || t >= interval.max();
        if !closed && (past || at_end(interval.min()) || at_end(interval.max())) {
            continue;
        }
        let section = read.sections(&[t], budget, stop)?.pop().flatten();
        let Some(to) = section.and_then(|s| {
            let rail = s.faces.iter().position(|&f| f == face)?;
            s.near.feet.get(rail).copied()
        }) else {
            told = false;
            continue;
        };
        let reach = to - from;
        let deep = reach.length();
        let at = (q - from).dot(reach) / deep;
        if at > tol && at < deep - tol {
            return Ok(Some(true));
        }
    }
    Ok(told.then_some(false))
}

/// The runs of `false` in `on`, each by its first and last index.
fn off_runs(on: &[bool]) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut start = None;
    for (i, &x) in on.iter().enumerate() {
        match (x, start) {
            (false, None) => start = Some(i),
            (true, Some(s)) => {
                runs.push((s, i.saturating_sub(1)));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = start {
        runs.push((s, on.len().saturating_sub(1)));
    }
    runs
}

/// The ball's sections of one edge, read through the trace.
struct Reader<'a> {
    body: &'a Brep,
    edges: &'a [EdgeId],
    e: EdgeId,
    ask: &'a BlendAsk,
    tol: f64,
}

impl Reader<'_> {
    /// The section at each of `at`, `None` at a station not solved (every one where the
    /// trace refuses the edge).
    fn sections(
        &self,
        at: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Option<SectionNear>>, InsertError> {
        let asked: Vec<Option<f64>> = at.iter().copied().map(Some).collect();
        let mut got = Vec::with_capacity(at.len());
        let read = crate::trace::sections_along(
            self.body,
            self.edges,
            self.e,
            &self.ask.size,
            self.ask.section,
            Length::from_mm(self.tol),
            &asked,
            budget,
            stop,
            &crate::closed::Rims::new(self.body),
            |c| {
                got.push(match c {
                    At::Contact(c) => Some(c),
                    At::None | At::Unsolved => None,
                });
                true
            },
        );
        match read {
            Ok(None) => {}
            Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(Some(_)) | Err(_) => return Ok(vec![None; at.len()]),
        }
        got.resize(at.len(), None);
        Ok(got)
    }

    /// Where rail `rail` leaves `face` between the edge parameters `[on, off]` (its foot on
    /// the face at `on`, off it at `off`), by halving; `None` where a section is not solved.
    fn crossing(
        &self,
        face: FaceId,
        rail: usize,
        [mut on, mut off]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point3>, InsertError> {
        let mut last = None;
        for _ in 0..HALVINGS {
            let mid = 0.5 * (on + off);
            let Some(foot) = self
                .sections(&[mid], budget, stop)?
                .pop()
                .flatten()
                .and_then(|s| s.near.feet.get(rail).copied())
            else {
                return Ok(None);
            };
            let side =
                crate::tight::on_face_within(self.body, face, foot, self.tol, false, budget, stop)?;
            let Some(inside) = side else {
                return Ok(None);
            };
            if inside {
                on = mid;
            } else {
                off = mid;
            }
            last = Some(foot);
        }
        Ok(last)
    }
}

/// Whether the edge of `face` nearest `crossing` is a side edge of `e` at its end vertex
/// `end` (an edge of the face other than `e` through `end`), or the crossing is at a vertex
/// of one (the pin's `side_edge_ends`); `None` where no edge of the face is near.
fn crossed_side(
    body: &Brep,
    e: EdgeId,
    face: FaceId,
    end: VertexId,
    crossing: Point3,
    tol: f64,
) -> Option<bool> {
    let sides: Vec<EdgeId> = body
        .face(face)?
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|g| g.id() != e && g.ends().contains(&end))
        .map(scx_brep::Edge::id)
        .collect();
    let (d, g) = nearest_edge(body, face, Some(e), crossing)?;
    // the halving and the edge's samples leave the crossing near the edge it crosses
    if d > NEAR * tol {
        return None;
    }
    if sides.contains(&g) {
        return Some(true);
    }
    // through a vertex of a side edge
    let near_vertex = |v: VertexId| {
        body.vertex(v)
            .is_some_and(|x| x.point().distance(crossing) <= NEAR * tol)
    };
    Some(
        sides.iter().any(|&s| {
            body.edge(s)
                .is_some_and(|x| x.ends().iter().any(|&v| v != end && near_vertex(v)))
        }) || near_vertex(end),
    )
}

/// The edge of `face` (but `skip`) nearest `p`, with its distance; `None` where the face has
/// no curved edge. Sampled: the nearest of the chords between each edge's points at even
/// parameters.
fn nearest_edge(
    body: &Brep,
    face: FaceId,
    skip: Option<EdgeId>,
    p: Point3,
) -> Option<(f64, EdgeId)> {
    let mut nearest: Option<(f64, EdgeId)> = None;
    for u in body.face(face)?.uses() {
        let g = u.edge();
        if Some(g.id()) == skip {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            continue;
        };
        #[allow(clippy::cast_precision_loss)] // a few dozen samples
        let pts: Vec<Point3> = (0..=EDGE_SAMPLES)
            .map(|i| {
                curve.point(
                    interval.min()
                        + (interval.max() - interval.min()) * i as f64 / EDGE_SAMPLES as f64,
                )
            })
            .collect();
        let d = pts
            .iter()
            .zip(pts.iter().skip(1))
            .map(|(&a, &b)| scx_num::line::distance_to_segment(p, a, b))
            .fold(f64::INFINITY, f64::min);
        if nearest.is_none_or(|(n, _)| d < n) {
            nearest = Some((d, g.id()));
        }
    }
    nearest
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_surface::blend::Section;

    use super::*;
    use crate::flat::Halt;

    /// Each foot a rail is judged by is looked up on the caller's budget, beside the section it is of, and the look
    /// hears the caller's stop. An apex chamfer of a square pyramid whose rails leave their faces past the apex has
    /// feet of every kind: at the stations, and where the crossing is halved for.
    #[test]
    fn the_feet_a_rail_is_judged_by_are_on_the_callers_budget_and_stop() {
        let at = [
            [10.0, 10.0, 0.0],
            [-10.0, 10.0, 0.0],
            [-10.0, -10.0, 0.0],
            [10.0, -10.0, 0.0],
            [0.0, 0.0, 10.0],
        ]
        .map(Point3::from_array);
        let rings: [&[usize]; 5] = [
            &[3, 2, 1, 0],
            &[0, 1, 4],
            &[1, 2, 4],
            &[2, 3, 4],
            &[3, 0, 4],
        ];
        let doc = Document::default();
        let made = scx_make::polyhedron(&at, &rings, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        let apex = Point3::new(0.0, 0.0, 10.0);
        let edge = (body.edges())
            .find(|e| {
                let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
                ends.contains(&apex) && ends.iter().any(|p| p.x > 9.0 && p.y > 9.0)
            })
            .unwrap();
        let (e, EdgeShape::Curve { interval, .. }) = (edge.id(), edge.shape()) else {
            panic!("an edge with no curve")
        };
        let asks = [BlendAsk {
            edges: vec![e],
            size: crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(15.0))),
            section: Section::Chord,
        }];
        let (near, go) = (doc.resolution().approx(), Stop::new());
        let plan = crate::plan::plan(&body, &asks, near, &mut Budget::unlimited(), &go).unwrap();
        let tol = near.mm();
        let used = crate::bend_corner::halts(&|budget, stop| {
            match judged(&body, &plan, &asks, 0, true, tol, budget, stop) {
                Ok(got) => assert_eq!(got, Some(Judged::Fits)),
                Err(InsertError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
                Err(InsertError::Stopped) => return Err(Halt::Stopped),
                Err(e) => panic!("{e:?}"),
            }
            Ok(())
        });
        // the sections of the stations, and what looking up their feet takes, each read by itself
        let read = Reader {
            body: &body,
            edges: &[e],
            e,
            ask: &asks[0],
            tol,
        };
        let (mut sections, mut feet) = (Budget::unlimited(), Budget::unlimited());
        for i in 0..STATIONS {
            #[allow(clippy::cast_precision_loss)] // a few dozen stations
            let t = interval.evaluate(i as f64 / (STATIONS - 1) as f64);
            let Some(s) = read.sections(&[t], &mut sections, &go).unwrap().remove(0) else {
                continue;
            };
            for (&f, &foot) in s.faces.iter().zip(&s.near.feet) {
                crate::tight::on_face_within(&body, f, foot, tol, false, &mut feet, &go).unwrap();
            }
        }
        let [sections, feet] = [sections, feet].map(|b| b.charged());
        assert!(feet > 1_000, "{feet}");
        assert!(used > sections + feet, "{used}: {sections} and {feet}");
    }
}
