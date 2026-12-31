// Written for solidcorex. Apache-2.0.
//! A result checked as SolidCraft checks it.
//!
//! SolidCraft checks every result a feature keeps with [`scx_check::check`] (its
//! `EachFeature` validation, the pin's `check(All)`), and reads the findings by the swap's
//! rule (ruled 12-06, PF1488). SolidCraft's per-feature check maps to
//! [`Scope::Feature`](scx_check::Scope::Feature), every test of [`Scope::Full`] but the face
//! pairs (PF2573); the rig and the difftest result checks read through here keep
//! [`Scope::Full`] on purpose (ruled 12-09), since the tests are where crossings are caught.
//! The rule:
//!
//! - a definite finding fails the result, as the pin's refused check fails the feature;
//! - [`Finding::VertexNotManifold`] alone passes, with a warning (the pin has no such test);
//! - what the check leaves undecided passes, with a warning naming it;
//! - a fault the body had before the step, on what the step left alone or only trimmed, passes with
//!   a warning, where the check is given that body ([`Findings::carried`], row PF12554);
//! - a check that runs out of budget ([`CheckError::Exhausted`]) reads as undecided;
//! - a cancelled check is cancelled.
//!
//! [`verdict`] is that rule, so the rig's replay and SolidCraft read a result the same way.
//! The pin's exemption of a result that only inherits an operand's stored-geometry faults
//! (SolidCraft's `validation::inherited`) is [`inherited`]: a finding is taken off only when
//! the operand already has it, the same kind on the same entities with a value no worse, and
//! the operation's [`Changes`] leave those entities as they were, or (ruled 12-06) left a
//! trim's pcurve bit-identical or only trimmed a wide edge's curve (PF2140, PF2144).
//! Anything new, refit, or otherwise touched still fails. [`verdict_from`] is [`verdict`] with that subtraction.
//! [`verdict_feature`] is SolidCraft's check after each feature (row PF3765, ruled 12-13): Full
//! under Prove; under Defer and Sample the pairs of the feature's faces, every other face pair
//! owed ([`FeatureRead::owed_faces`]), read as "Full except owed pairs", never as Full.

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, CrossProof, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, Origin, Touch,
    Tracked, UseGeom, VertexId,
};
use scx_check::{CheckError, FeatureScope, Finding, Findings, PAIRS_OWED, Scope};
use scx_num::frame::Sense;

/// How a result reads by SolidCraft's rule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// Nothing found, nothing undecided.
    Clean,
    /// Passes with a warning: `undecided` items left open, `non_manifold` vertices found (the
    /// only findings, if any), `carried` faults the body had before the step, or the check ran out
    /// of budget (`exhausted`).
    Warned {
        /// Items the check left undecided.
        undecided: usize,
        /// [`Finding::VertexNotManifold`] findings, passed with a warning.
        non_manifold: usize,
        /// Faults the body had before the step, on what it left alone or only trimmed
        /// ([`Findings::carried`], row PF12554).
        carried: usize,
        /// The check ran out of budget.
        exhausted: bool,
    },
    /// Fails: the kinds of the definite findings ([`kind`]), sorted, each once.
    Fails(Vec<String>),
}

impl Verdict {
    /// Whether SolidCraft keeps the result.
    #[must_use]
    pub const fn passes(&self) -> bool {
        !matches!(self, Self::Fails(_))
    }
}

/// `body` checked at [`Scope::Full`] under `cx`'s settings and read by SolidCraft's rule.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set. Running out of budget is not an error: it
/// reads as undecided ([`Verdict::Warned`]).
pub fn verdict(body: &Brep, cx: &mut Cx<'_>) -> Result<Verdict, CheckError> {
    match scx_check::check(body, cx, Scope::Full) {
        Ok(found) => Ok(read(&found)),
        Err(CheckError::Exhausted { .. }) => Ok(Verdict::Warned {
            undecided: 0,
            non_manifold: 0,
            carried: 0,
            exhausted: true,
        }),
        Err(e) => Err(e),
    }
}

/// How a feature's result reads by SolidCraft's rule ([`verdict_feature`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FeatureRead {
    /// The verdict on what the check asked.
    pub verdict: Verdict,
    /// What was asked: [`FeatureScope::Full`] under Prove; under Defer and Sample
    /// [`FeatureScope::FullExceptOwedPairs`], never plain Full.
    pub scope: FeatureScope,
    /// The faces whose pairs were left unasked, owing [`PAIRS_OWED`]'s kind (row PF3765): not
    /// checked. Empty under [`FeatureScope::Full`].
    pub owed_faces: Vec<FaceId>,
}

/// A feature's result `body`, built from `base` with the operation's cross proofs `cross`,
/// checked as SolidCraft checks each feature ([`scx_check::check_feature`]: [`Scope::Full`]
/// under Prove; under Defer and Sample the pairs of the faces the feature made or changed,
/// every other pair owed, row PF3765, ruled 12-13) and read by SolidCraft's rule ([`read`]).
/// The owed pairs are named in [`FeatureRead::owed_faces`] and never read as checked.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set. Running out of budget is not an error: it
/// reads as undecided ([`Verdict::Warned`]).
pub fn verdict_feature(
    body: &Brep,
    base: &Brep,
    cross: &[CrossProof],
    cx: &mut Cx<'_>,
) -> Result<FeatureRead, CheckError> {
    let scope = FeatureScope::of(cx);
    let (verdict, owed_faces) = match scx_check::check_feature(body, base, cross, cx) {
        Ok(found) => {
            let owed = found
                .unchecked
                .iter()
                .filter_map(|&(e, o)| match e {
                    Entity::Face(f) if Some(o) == PAIRS_OWED.deferred() => Some(f),
                    _ => None,
                })
                .collect();
            (read(&found), owed)
        }
        Err(CheckError::Exhausted { .. }) => (
            Verdict::Warned {
                undecided: 0,
                non_manifold: 0,
                carried: 0,
                exhausted: true,
            },
            Vec::new(),
        ),
        Err(e) => return Err(e),
    };
    Ok(FeatureRead {
        verdict,
        scope,
        owed_faces,
    })
}

/// `found` read by SolidCraft's rule.
#[must_use]
pub fn read(found: &Findings) -> Verdict {
    let non_manifold = found
        .list
        .iter()
        .filter(|f| matches!(f, Finding::VertexNotManifold { .. }))
        .count();
    let mut kinds: Vec<String> = found
        .list
        .iter()
        .filter(|f| !matches!(f, Finding::VertexNotManifold { .. }))
        .map(kind)
        .collect();
    kinds.sort();
    kinds.dedup();
    if !kinds.is_empty() {
        Verdict::Fails(kinds)
    } else if non_manifold == 0 && found.undecided.is_empty() && found.carried.is_empty() {
        Verdict::Clean
    } else {
        Verdict::Warned {
            undecided: found.undecided.len(),
            non_manifold,
            carried: found.carried.len(),
            exhausted: false,
        }
    }
}

/// What [`inherited`] took off a result's findings.
#[derive(Debug, Clone, PartialEq)]
pub struct Inherited {
    /// The result's findings less those it inherits.
    pub kept: Findings,
    /// Findings taken off whose entities the edit left untouched.
    pub inherited: usize,
    /// [`Finding::TrimShape`]s taken off on an untouched edge whose face's boundary changed
    /// elsewhere, the edge's uses on the face bit-identical to the operand's.
    pub by_pcurve: usize,
    /// [`Finding::WideEdge`]s and [`Finding::LooseEdge`]s taken off on an edge the edit trimmed: the operand's curve
    /// value over a sub-range of its interval, no wider.
    pub by_trim: usize,
    /// The findings on an untouched entity that the operand has, the same kind on the same
    /// entities, but with a worse value: `(operand's, result's)`. Each is still in `kept`.
    pub rises: Vec<(Finding, Finding)>,
}

/// The entities a stored-geometry finding names: the findings the pin's exemption can waive
/// (SolidCraft's `STORAGE_TESTS`: a curve's or surface's stored shape, a trim, a recorded
/// accuracy). Any other finding is never inherited.
fn stored(f: &Finding) -> Option<(&[FaceId], &[EdgeId], &[VertexId])> {
    match f {
        Finding::CurveShape { edge, .. }
        | Finding::WideEdge { edge, .. }
        | Finding::LooseEdge { edge, .. } => Some((&[], core::slice::from_ref(edge), &[])),
        Finding::TrimShape { face, edge, .. } => Some((
            core::slice::from_ref(face),
            core::slice::from_ref(edge),
            &[],
        )),
        Finding::SurfaceFlaw { face, .. } => Some((core::slice::from_ref(face), &[], &[])),
        Finding::WideVertex { vertex, .. } => Some((&[], &[], core::slice::from_ref(vertex))),
        _ => None,
    }
}

/// Whether `id` is not made, merged, found coincident, removed or split by the edit: kept,
/// with its record changed or not.
fn kept_whole<I: Tracked>(c: &EntityChanges<I>, id: I) -> bool {
    c.origins(id).is_none()
        && c.split_of(id).is_none()
        && !c.split.iter().any(|s| s.pieces.contains(&id))
        && !c
            .merged
            .iter()
            .any(|m| m.survivor == id || m.absorbed.contains(&id))
        && !c.coincident.iter().any(|k| k.onto == id)
        && !c.removed.contains(&id)
}

/// Whether `id` came through the edit as it was: kept whole, its record unchanged.
fn untouched<I: Tracked>(c: &EntityChanges<I>, id: I) -> bool {
    c.touch(id).is_none() && kept_whole(c, id)
}

/// The uses of `edge` on `face` in `body`: their senses and images in the face's uv.
fn uses_on(body: &Brep, face: FaceId, edge: EdgeId) -> Vec<(Sense, UseGeom)> {
    body.face(face).map_or_else(Vec::new, |f| {
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .filter(|u| u.record().edge == edge)
            .map(|u| (u.sense(), u.geom().clone()))
            .collect()
    })
}

/// Whether a trim on `edge` in `face` reads as the operand's: the edge untouched, the face
/// kept with only its boundary changed (its surface the same), and the edge's uses on the
/// face bit-identical to the operand's (ruled 12-06: the pcurve itself, not only the
/// finding's value).
fn same_trim(face: FaceId, edge: EdgeId, body: &Brep, operand: &Brep, changes: &Changes) -> bool {
    if !untouched(&changes.edges, edge)
        || !kept_whole(&changes.faces, face)
        || changes.faces.touch(face) == Some(Touch::Geometry)
    {
        return false;
    }
    let now = uses_on(body, face, edge);
    !now.is_empty() && now == uses_on(operand, face, edge)
}

/// Whether `now` is `was` trimmed: the same curve value over a sub-range of its interval
/// (not a refit or a re-intersection, whose curve is another value).
fn trimmed(now: &EdgeShape, was: &EdgeShape) -> bool {
    match (now, was) {
        (
            EdgeShape::Curve {
                curve: c,
                interval: i,
            },
            EdgeShape::Curve {
                curve: d,
                interval: j,
            },
        ) => c == d && j.min() <= i.min() && i.max() <= j.max(),
        _ => false,
    }
}

/// The operand edge a wide edge `edge` reads as, where it is that edge only trimmed
/// ([`trimmed`]): `edge` itself kept whole, or the one operand edge a new `edge` was made a
/// piece of (its origins exactly that edge: a new edge's [`Origin::Edge`] is always a piece).
/// `None` for a refit, a new edge with any other origins, or an edge made by a merge or split.
fn trimmed_from(edge: EdgeId, body: &Brep, operand: &Brep, changes: &Changes) -> Option<EdgeId> {
    let from = if kept_whole(&changes.edges, edge) {
        edge
    } else {
        match changes.edges.origins(edge)?.as_slice() {
            [Origin::Edge(e)] => *e,
            _ => return None,
        }
    };
    let (now, was) = (body.edge(edge)?, operand.edge(from)?);
    trimmed(now.shape(), was.shape()).then_some(from)
}

/// Whether `now` is no worse than `was`, a finding of the same kind on the same entities: a
/// recorded accuracy no wider, any other finding the same exactly (an untouched entity's
/// stored geometry is the same, so its test reads the same).
fn no_worse(was: &Finding, now: &Finding) -> bool {
    match (was, now) {
        (
            Finding::WideEdge {
                edge: a,
                accuracy: x,
                limit: l,
            },
            Finding::WideEdge {
                edge: b,
                accuracy: y,
                limit: m,
            },
        )
        | (
            Finding::LooseEdge {
                edge: a,
                accuracy: x,
                zone: l,
            },
            Finding::LooseEdge {
                edge: b,
                accuracy: y,
                zone: m,
            },
        ) => a == b && l == m && y.mm() <= x.mm(),
        (
            Finding::WideVertex {
                vertex: a,
                accuracy: x,
                limit: l,
            },
            Finding::WideVertex {
                vertex: b,
                accuracy: y,
                limit: m,
            },
        ) => a == b && l == m && y.mm() <= x.mm(),
        _ => was == now,
    }
}

/// Whether `a` and `b` are the same kind on the same entities.
fn same_place(a: &Finding, b: &Finding) -> bool {
    kind(a) == kind(b) && stored(a) == stored(b)
}

/// How a result's finding may be inherited.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Route {
    Untouched,
    Pcurve,
    /// A trim of this operand edge ([`trimmed_from`]).
    Trim(EdgeId),
}

/// `found`, the findings of `body`, less those it inherits from `given`, the findings of
/// `operand`, the operation's input, by the pin's exemption (SolidCraft's
/// `validation::inherited`, ruled 12-06 for PF2140/PF2144). A stored-geometry finding
/// ([`Finding::CurveShape`], [`Finding::TrimShape`], [`Finding::SurfaceFlaw`],
/// [`Finding::WideEdge`], [`Finding::LooseEdge`], [`Finding::WideVertex`]) is taken off when the operand has a
/// finding of the same kind on the same entities with a value no worse, each of the
/// operand's findings waiving one, and either
///
/// - every entity it names is untouched by `changes`;
/// - it is a [`Finding::TrimShape`] on an untouched edge whose face kept its surface, the
///   edge's uses on the face bit-identical to the operand's ([`Inherited::by_pcurve`]); or
/// - it is a [`Finding::WideEdge`] or [`Finding::LooseEdge`] on an edge whose curve is one operand edge's curve value
///   over a sub-range of its interval, a trim and not a refit ([`Inherited::by_trim`]): the
///   edge kept whole, or a new edge made as a piece of that one operand edge (PF2140), matched
///   against the operand's finding on that edge.
///
/// A finding of any other kind, on a new edge, a refit or another touched entity, with no
/// match, or worse than its match (listed in [`Inherited::rises`]) is kept.
#[must_use]
pub fn inherited(
    found: &Findings,
    body: &Brep,
    given: &Findings,
    operand: &Brep,
    changes: &Changes,
) -> Inherited {
    let mut free: Vec<&Finding> = given.list.iter().filter(|f| stored(f).is_some()).collect();
    let mut kept = Vec::new();
    let mut rises = Vec::new();
    let (mut plain, mut by_pcurve, mut by_trim) = (0, 0, 0);
    for f in &found.list {
        let route = stored(f).and_then(|(faces, edges, vertices)| {
            let whole = faces.iter().all(|&i| untouched(&changes.faces, i))
                && edges.iter().all(|&i| untouched(&changes.edges, i))
                && vertices.iter().all(|&i| untouched(&changes.vertices, i));
            if whole {
                return Some(Route::Untouched);
            }
            match *f {
                Finding::TrimShape { face, edge, .. }
                    if same_trim(face, edge, body, operand, changes) =>
                {
                    Some(Route::Pcurve)
                }
                Finding::WideEdge { edge, .. } | Finding::LooseEdge { edge, .. } => {
                    trimmed_from(edge, body, operand, changes).map(Route::Trim)
                }
                _ => None,
            }
        });
        // the finding as it reads on the operand's entities: a trim's on its operand edge
        let was = match (route, *f) {
            (
                Some(Route::Trim(from)),
                Finding::WideEdge {
                    accuracy, limit, ..
                },
            ) => Finding::WideEdge {
                edge: from,
                accuracy,
                limit,
            },
            (Some(Route::Trim(from)), Finding::LooseEdge { accuracy, zone, .. }) => {
                Finding::LooseEdge {
                    edge: from,
                    accuracy,
                    zone,
                }
            }
            _ => *f,
        };
        let matched = route.and_then(|r| {
            free.iter()
                .position(|w| same_place(w, &was) && no_worse(w, &was))
                .map(|at| (r, at))
        });
        if let Some((r, at)) = matched {
            free.swap_remove(at);
            match r {
                Route::Untouched => plain += 1,
                Route::Pcurve => by_pcurve += 1,
                Route::Trim(_) => by_trim += 1,
            }
            continue;
        }
        if route.is_some()
            && let Some(w) = free.iter().find(|w| same_place(w, &was))
        {
            rises.push((**w, *f));
        }
        kept.push(*f);
    }
    let mut left = found.clone();
    left.list = kept;
    Inherited {
        kept: left,
        inherited: plain,
        by_pcurve,
        by_trim,
        rises,
    }
}

/// How a result reads by SolidCraft's rule less what it inherits ([`verdict_from`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ReadFrom {
    /// The verdict on the findings left.
    pub verdict: Verdict,
    /// Findings taken off as inherited, untouched ([`Inherited::inherited`]).
    pub inherited: usize,
    /// Trims taken off by their bit-identical pcurves ([`Inherited::by_pcurve`]).
    pub by_pcurve: usize,
    /// Wide edges taken off as trims of the operand's ([`Inherited::by_trim`]).
    pub by_trim: usize,
    /// Carried findings worse than the operand's ([`Inherited::rises`]), still failing.
    pub rises: Vec<(Finding, Finding)>,
}

/// [`verdict`] of `body`, the result of an operation on `operand` that changed `changes`, less
/// what it inherits ([`inherited`]). The operand is checked too, only when the result has a
/// finding it could inherit; an operand whose check runs out of budget waives nothing.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set.
pub fn verdict_from(
    body: &Brep,
    operand: &Brep,
    changes: &Changes,
    cx: &mut Cx<'_>,
) -> Result<ReadFrom, CheckError> {
    let plain = |verdict| ReadFrom {
        verdict,
        inherited: 0,
        by_pcurve: 0,
        by_trim: 0,
        rises: Vec::new(),
    };
    let found = match scx_check::check(body, cx, Scope::Full) {
        Ok(found) => found,
        Err(CheckError::Exhausted { .. }) => {
            return Ok(plain(Verdict::Warned {
                undecided: 0,
                non_manifold: 0,
                carried: 0,
                exhausted: true,
            }));
        }
        Err(e) => return Err(e),
    };
    if found.list.iter().all(|f| stored(f).is_none()) {
        return Ok(plain(read(&found)));
    }
    // perf: the operand is checked as well, only when the result has a finding it could inherit
    let given = match scx_check::check(operand, cx, Scope::Full) {
        Ok(given) => given,
        Err(CheckError::Exhausted { .. }) => return Ok(plain(read(&found))),
        Err(e) => return Err(e),
    };
    let left = inherited(&found, body, &given, operand, changes);
    Ok(ReadFrom {
        verdict: read(&left.kept),
        inherited: left.inherited,
        by_pcurve: left.by_pcurve,
        by_trim: left.by_trim,
        rises: left.rises,
    })
}

/// A finding's kind, with no entity or value: its variant's name, and for a curve, trim or
/// surface shape the test it fails (`CurveShape:InnerPoles`, `TrimShape:Slow`,
/// `SurfaceFlaw:Point`). The same text on every run.
#[must_use]
pub fn kind(f: &Finding) -> String {
    match f {
        Finding::CurveShape { test, .. } => format!("CurveShape:{test:?}"),
        Finding::TrimShape { fault, .. } => format!("TrimShape:{fault:?}"),
        Finding::SurfaceFlaw { flaw, .. } => format!("SurfaceFlaw:{}", head(&format!("{flaw:?}"))),
        _ => head(&format!("{f:?}")).to_owned(),
    }
}

/// The variant name at the head of a `Debug` text.
fn head(text: &str) -> &str {
    let end = text
        .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .unwrap_or(text.len());
    &text[..end]
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::ShellId;
    use scx_curve::ShapeTest;
    use scx_num::extent1d::Extent1d;

    #[test]
    fn a_kind_names_the_finding_and_its_test_with_no_entity() {
        let curve = Finding::CurveShape {
            edge: EdgeId::from_raw(9),
            test: ShapeTest::InnerPoles,
            at: 0.25,
        };
        assert_eq!(kind(&curve), "CurveShape:InnerPoles");
        let solid = Finding::NotSolid {
            shell: ShellId::from_raw(0),
        };
        assert_eq!(kind(&solid), "NotSolid");
        let pinched = Finding::VertexNotManifold {
            vertex: VertexId::from_raw(3),
            pieces: 2,
        };
        assert_eq!(kind(&pinched), "VertexNotManifold");
    }

    #[test]
    fn a_variant_name_is_read_up_to_its_fields() {
        assert_eq!(head("FacesCross { a: 1 }"), "FacesCross");
        assert_eq!(head("Point"), "Point");
        assert_eq!(head("InternalPole { axis: U }"), "InternalPole");
    }

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::units::Length;

    fn checked_full(b: &Brep) -> Findings {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::check(b, &mut cx, Scope::Full).unwrap()
    }

    /// A unit block, clean.
    fn block() -> Brep {
        use scx_num::frame::Frame;
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx)
            .unwrap()
            .body;
        assert!(checked_full(&b).is_clean());
        b
    }

    /// Hand-written findings (`Findings` is made by the check).
    fn with(b: &Brep, list: Vec<Finding>) -> Findings {
        let mut f = checked_full(b);
        f.list = list;
        f
    }

    fn wide(edge: u32, accuracy: f64) -> Finding {
        Finding::WideEdge {
            edge: EdgeId::from_raw(edge),
            accuracy: Length::from_mm(accuracy),
            limit: Length::from_mm(0.01),
        }
    }

    fn kink(edge: u32, at: f64) -> Finding {
        Finding::CurveShape {
            edge: EdgeId::from_raw(edge),
            test: ShapeTest::Kink,
            at,
        }
    }

    /// A sharp-trim finding on `face` and `edge`.
    fn sharp(face: FaceId, edge: EdgeId) -> Finding {
        Finding::TrimShape {
            face,
            edge,
            fault: scx_check::TrimFault::Sharp,
            at: 0.5,
            value: 1e-8,
            tol: 1e-4,
            basis: scx_num::cert::Basis::Measured,
        }
    }

    /// The block's first face and the edge of its first use.
    fn face_and_edge(b: &Brep) -> (FaceId, EdgeId) {
        let f = b.faces().next().unwrap();
        let u = f.loops().next().unwrap().uses().next().unwrap();
        (f.id(), u.record().edge)
    }

    #[test]
    fn a_finding_carried_on_an_untouched_edge_is_inherited() {
        let b = block();
        let given = with(&b, vec![wide(4, 0.02), kink(5, 0.5)]);
        let found = with(&b, vec![wide(4, 0.02), kink(5, 0.5)]);
        let left = inherited(&found, &b, &given, &b, &Changes::default());
        assert_eq!(left.inherited, 2);
        assert!(left.kept.list.is_empty() && left.rises.is_empty());
        assert_eq!(read(&left.kept), Verdict::Clean);
        // an accuracy narrower than the operand's is no worse
        let found = with(&b, vec![wide(4, 0.015)]);
        let left = inherited(&found, &b, &given, &b, &Changes::default());
        assert_eq!(left.inherited, 1);
    }

    #[test]
    fn a_carried_edge_whose_finding_got_worse_still_fails_and_records_the_rise() {
        let b = block();
        let given = with(&b, vec![wide(4, 0.02), kink(5, 0.5)]);
        let found = with(&b, vec![wide(4, 0.03), kink(5, 0.25)]);
        let left = inherited(&found, &b, &given, &b, &Changes::default());
        assert_eq!(left.inherited, 0);
        assert_eq!(left.kept.list, found.list);
        assert_eq!(
            left.rises,
            vec![
                (wide(4, 0.02), wide(4, 0.03)),
                (kink(5, 0.5), kink(5, 0.25))
            ]
        );
        assert_eq!(
            read(&left.kept),
            Verdict::Fails(vec!["CurveShape:Kink".into(), "WideEdge".into()])
        );
    }

    #[test]
    fn a_new_edge_with_the_same_kind_still_fails() {
        let b = block();
        let given = with(&b, vec![wide(4, 0.02)]);
        // the operand's edge 4 is gone and a new edge took its number: made by the edit
        let mut changes = Changes::default();
        changes.edges.created = vec![(EdgeId::from_raw(4), scx_brep::Origins::new(Vec::new()))];
        let found = with(&b, vec![wide(4, 0.02)]);
        let left = inherited(&found, &b, &given, &b, &changes);
        assert_eq!(
            (left.inherited, left.by_trim, left.kept.list.len()),
            (0, 0, 1)
        );
        // a new edge of another number with the operand's kind: nothing to inherit from
        let found = with(&b, vec![wide(9, 0.02)]);
        let left = inherited(&found, &b, &given, &b, &Changes::default());
        assert_eq!((left.inherited, left.kept.list.len()), (0, 1));
    }

    #[test]
    fn a_finding_on_a_split_edge_or_of_another_kind_still_fails() {
        let b = block();
        let given = with(&b, vec![wide(4, 0.02)]);
        let found = with(&b, vec![wide(4, 0.02)]);
        let mut changes = Changes::default();
        changes.edges.split = vec![scx_brep::Split {
            from: EdgeId::from_raw(4),
            pieces: vec![EdgeId::from_raw(4), EdgeId::from_raw(7)],
        }];
        let left = inherited(&found, &b, &given, &b, &changes);
        assert_eq!(left.inherited + left.by_trim, 0);
        // a structural finding is never inherited, even unchanged
        let solid = Finding::NotSolid {
            shell: ShellId::from_raw(0),
        };
        let left = inherited(
            &with(&b, vec![solid]),
            &b,
            &with(&b, vec![solid]),
            &b,
            &Changes::default(),
        );
        assert_eq!((left.inherited, left.kept.list.len()), (0, 1));
    }

    #[test]
    fn each_operand_finding_waives_one() {
        let b = block();
        let given = with(&b, vec![kink(5, 0.5)]);
        let found = with(&b, vec![kink(5, 0.5), kink(5, 0.5)]);
        let left = inherited(&found, &b, &given, &b, &Changes::default());
        assert_eq!((left.inherited, left.kept.list.len()), (1, 1));
    }

    #[test]
    fn a_trim_on_a_face_whose_boundary_changed_elsewhere_is_inherited_by_its_same_pcurve() {
        let b = block();
        let (f, e) = face_and_edge(&b);
        let given = with(&b, vec![sharp(f, e)]);
        let found = with(&b, vec![sharp(f, e)]);
        let mut changes = Changes::default();
        changes.faces.replaced = vec![(f, Touch::Boundary)];
        let left = inherited(&found, &b, &given, &b, &changes);
        assert_eq!((left.inherited, left.by_pcurve), (0, 1));
        assert!(left.kept.list.is_empty());
        // a face whose surface changed is not
        changes.faces.replaced = vec![(f, Touch::Geometry)];
        let left = inherited(&found, &b, &given, &b, &changes);
        assert_eq!((left.by_pcurve, left.kept.list.len()), (0, 1));
    }

    #[test]
    fn a_trim_whose_pcurve_was_rewritten_is_not_inherited() {
        let b = block();
        let (f, e) = face_and_edge(&b);
        // the same use, its uv line moved by a bit: the finding reads the same, the pcurve
        // does not
        let mut d = b.edit();
        let geom = &mut d.face_mut(f).unwrap().loops[0].uses[0].geom;
        let UseGeom::Pcurve {
            curve: scx_curve::Curve2::Line(l),
            ..
        } = geom
        else {
            panic!("{geom:?}")
        };
        let o = l.origin();
        let moved = scx_num::vector2d::Point2::new(o.x + 1e-15, o.y);
        *l = scx_curve::Line2::new(moved, l.direction()).unwrap();
        let (b2, _) = d.finish(&Document::default()).unwrap();
        assert_ne!(uses_on(&b2, f, e), uses_on(&b, f, e));
        let mut changes = Changes::default();
        changes.faces.replaced = vec![(f, Touch::Boundary)];
        let given = with(&b, vec![sharp(f, e)]);
        let found = with(&b2, vec![sharp(f, e)]);
        let left = inherited(&found, &b2, &given, &b, &changes);
        assert_eq!(
            (left.inherited, left.by_pcurve, left.kept.list.len()),
            (0, 0, 1)
        );
    }

    #[test]
    fn a_wide_edge_trimmed_from_the_operand_s_is_inherited_and_a_refit_is_not() {
        let b = block();
        let (_, e) = face_and_edge(&b);
        let shape = b.edge(e).unwrap().shape().clone();
        let EdgeShape::Curve { curve, interval } = shape.clone() else {
            panic!("{shape:?}")
        };
        // the same curve over a sub-range is a trim; the whole range is one too
        let part = Extent1d::new(interval.min(), interval.mid()).unwrap();
        let cut = EdgeShape::Curve {
            curve: curve.clone(),
            interval: part,
        };
        assert!(trimmed(&cut, &shape) && trimmed(&shape, &shape));
        assert!(!trimmed(&shape, &cut), "longer than the operand's");
        // the line refit as a NURBS curve over the same range is another curve value
        let refit = EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(std::sync::Arc::new(
                curve.nurbs_over(interval).unwrap(),
            )),
            interval,
        };
        assert!(!trimmed(&refit, &shape));
        // end to end: a replaced edge with the same curve is inherited at the same accuracy
        let mut changes = Changes::default();
        changes.edges.replaced = vec![(e, Touch::Geometry)];
        let w = |acc| Finding::WideEdge {
            edge: e,
            accuracy: Length::from_mm(acc),
            limit: Length::from_mm(0.01),
        };
        let given = with(&b, vec![w(0.01)]);
        let left = inherited(&with(&b, vec![w(0.01)]), &b, &given, &b, &changes);
        assert_eq!((left.inherited, left.by_trim), (0, 1));
        // and the refit edge at the same accuracy is not
        let mut d = b.edit();
        d.edge_mut(e).unwrap().shape = refit;
        let (b2, _) = d.finish(&Document::default()).unwrap();
        let left = inherited(&with(&b2, vec![w(0.01)]), &b2, &given, &b, &changes);
        assert_eq!((left.by_trim, left.kept.list.len()), (0, 1));
    }

    #[test]
    fn a_wide_edge_made_as_a_piece_of_one_operand_edge_is_inherited_from_it() {
        // PF2140: a blend remakes a wide operand edge between two faces it rebuilds under a
        // new id, a piece of that edge (`Origin::Edge`) on the same curve
        let b = block();
        let (f, e) = face_and_edge(&b);
        let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape().clone() else {
            panic!()
        };
        let mut d = b.edit();
        let (_, piece) = d.split_edge(e, interval.mid()).unwrap();
        let (b2, _) = d.finish(&Document::default()).unwrap();
        assert!(b.edge(piece).is_none(), "the piece is a new edge");
        let at = |edge: EdgeId, acc| Finding::WideEdge {
            edge,
            accuracy: Length::from_mm(acc),
            limit: Length::from_mm(0.01),
        };
        let made = |origins: Vec<Origin>| {
            let mut c = Changes::default();
            c.edges.created = vec![(piece, scx_brep::Origins::new(origins))];
            c
        };
        let given = with(&b, vec![at(e, 0.01)]);
        let piece_of_e = made(vec![Origin::Edge(e)]);
        assert_eq!(trimmed_from(piece, &b2, &b, &piece_of_e), Some(e));
        let left = inherited(
            &with(&b2, vec![at(piece, 0.01)]),
            &b2,
            &given,
            &b,
            &piece_of_e,
        );
        assert_eq!((left.by_trim, left.kept.list.len()), (1, 0));
        // wider than the operand's: kept, and the rise names both
        let left = inherited(
            &with(&b2, vec![at(piece, 0.02)]),
            &b2,
            &given,
            &b,
            &piece_of_e,
        );
        assert_eq!((left.by_trim, left.kept.list.len()), (0, 1));
        assert_eq!(left.rises, vec![(at(e, 0.01), at(piece, 0.02))]);
        // the operand edge's one finding waives one of the two pieces only
        let both = with(&b2, vec![at(e, 0.01), at(piece, 0.01)]);
        let mut split = piece_of_e.clone();
        split.edges.replaced = vec![(e, Touch::Geometry)];
        let left = inherited(&both, &b2, &given, &b, &split);
        assert_eq!((left.by_trim, left.kept.list.len()), (1, 1));
        // made along the edge and a face: not a piece of the one edge, kept
        let other = made(vec![Origin::Edge(e), Origin::Face(f)]);
        assert_eq!(trimmed_from(piece, &b2, &b, &other), None);
        let left = inherited(&with(&b2, vec![at(piece, 0.01)]), &b2, &given, &b, &other);
        assert_eq!((left.by_trim, left.kept.list.len()), (0, 1));
        // a piece of another operand edge, whose curve this is not: kept
        let g = b.edges().map(scx_brep::Edge::id).find(|&x| x != e).unwrap();
        let given_g = with(&b, vec![at(g, 0.01)]);
        let piece_of_g = made(vec![Origin::Edge(g)]);
        assert_eq!(trimmed_from(piece, &b2, &b, &piece_of_g), None);
        let left = inherited(
            &with(&b2, vec![at(piece, 0.01)]),
            &b2,
            &given_g,
            &b,
            &piece_of_g,
        );
        assert_eq!((left.by_trim, left.kept.list.len()), (0, 1));
    }

    #[test]
    fn only_a_definite_finding_fails() {
        assert!(Verdict::Clean.passes());
        let warned = Verdict::Warned {
            undecided: 0,
            non_manifold: 1,
            carried: 0,
            exhausted: true,
        };
        assert!(warned.passes());
        assert!(!Verdict::Fails(vec!["NotSolid".into()]).passes());
    }
}
