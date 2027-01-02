// Written for solidcorex. Apache-2.0.
//! The body contract (research 72 §7, task CK1): [`contract`] proves a finished body is a
//! manifold, closed, outward solid and returns it as [`Proved`], the only way to build one.
//!
//! An operation does not call it; the kernel's edge does, on what an operation returns or a
//! caller hands in (04 row 106). What the contract adds to `Draft::finish`: finish proves
//! the records are consistent (every fin has its use, each shell is connected, the sides of
//! a face agree with its edges' radial order) and accepts sheets, wires, non-manifold
//! edges, lone vertices and faces with no outer loop. The contract refuses all of those
//! and proves the orientation by the certified sign, which no estimate can contradict.
//!
//! **The tests**, in this order; the first that fails is named, at its lowest id:
//!
//! 1. **Not empty.** At least one face ([`Breach::Empty`]).
//! 2. **Every face bounds material.** One side of each face is a solid region and the other
//!    is not ([`Breach::FaceNotBounding`]): a sheet, a face inside a solid, or a face
//!    between two solids (a stack) is refused.
//! 3. **Manifold.** Every edge with a curve has exactly two fins
//!    ([`Breach::NonManifoldEdge`]); a wire edge has none. [`Contacts::Radial`] lets an edge
//!    of an even number of fins past if it passes the radial test below. A collapsed edge (a pole or an
//!    apex) is a point and bounds nothing, so it is not counted: finish proves each of its
//!    uses lies on its one vertex. No shell holds a lone vertex ([`Breach::LoneVertex`]).
//! 4. **Every face is bounded and proved.** Its region's orientation is decided by the
//!    loops' enclosed signed area ([`ContractError::Undecided`] when it is not), and it has
//!    a box ([`Breach::FaceUnbounded`]: a first loop wound the wrong way on a plane or a
//!    cylinder gives the face the whole unbounded rest of the surface).
//! 5. **Outward.** `scx_mass::outward`'s rule: each solid region has a shell whose
//!    certified volume sign (`scx_mass::volume_sign`) is positive and no shell of the
//!    outside is positive ([`Breach::NotOutward`]). The sign is proved, so a contradiction
//!    smaller than the volume estimate's error, which `scx_mass::volume`'s guard lets
//!    through, is refused.
//! 6. **Nested** (PT304). Each shell of a region lies on that region's side of every other
//!    shell of the region ([`Breach::NotNested`]): a bounded region's cavities inside its
//!    one skin and outside each other, the outside's shells each outside the rest (the
//!    pin's `AssertValid` tests 8 and 12). Certified by `scx_bodyq::shell_side`'s rays; a
//!    side no ray decides is [`ContractError::NestUndecided`]. A region of one shell is not
//!    read.
//!
//! **Each mirror pair is certified once.** A shell's volume is the flux through its faces,
//! each counted `+1` from its back and `-1` from its front. Two shells whose weighted faces
//! are each other's negation (the two sides of one closed surface: a body's skin seen from
//! the solid and from the outside, a cavity's lining from the solid and from the void) have
//! volumes that are exact negatives, so one certificate signs both. The pairs are found from
//! the weights themselves, not assumed; a shell with no mirror is certified on its own. A
//! certificate is about half of what `scx_mass::outward`, which signs every shell, spends.
//!
//! **Radial edges** ([`Contacts`], 72 §14.37). Where a body meets itself along an edge
//! (two blocks sharing a corner line, D5), the edge has four or more fins. The default
//! [`Contacts::Refused`] refuses it; [`Contacts::Radial`] admits it when, at the middle of
//! the edge's interval with `T` the tangent, each fin's face leaves the edge in
//! `d = sense (N x T)` (`N` the face's normal at the use's pcurve), and
//!
//! - the count is even,
//! - the fins in the edge's order turn once counter-clockwise about `T`: each gap from a
//!   fin's `d` to the next's, the wrap-round one included, is above `1e-9` rad, or within
//!   it (faces leaving in one direction, tangent along the edge) with the next face
//!   bending further counter-clockwise (its normal curvature along `d`, with the use's
//!   sense) by more than both bends' slack, as scx-brep's radial check orders them
//!   (BO22); faces whose bends tie agree to second order and are refused, and
//! - the region after each fin is solid and void by turns, and
//! - the order holds along the whole edge (`CF2c`, 74 §3.3): every pair of consecutive
//!   fins not tied at the middle keeps its angle clear of zero over the whole interval,
//!   by the certificate [`check`] uses (interval enclosures of the normals and tangent over
//!   pieces, halved until each pair is shown clear). A pair tied at the middle is ordered
//!   by its bends there only: no enclosure of the bends along the edge is built.
//!
//! Anything else is [`Breach::NonManifoldEdge`] (an odd count, or a count under two) or
//! [`Breach::EdgeNotRadial`] (the angles, the sectors, or a pair proved to pass through
//! zero along the edge), naming the edge; a certificate that cannot close (a piece it
//! cannot cut finer, the budget), or angles out of order by an estimate of the bends and by
//! nothing else, is [`ContractError::EdgeUndecided`]. Only edges of more
//! than two fins are tested, so a body without one costs what it did.
//!
//! **Closed** follows from 2 and 3 with finish: two fins per edge, both faces bounding the
//! same solid and void (finish's radial check), leave no edge of a shell open.
//!
//! **Vertices** (CF1, research 74 §18). A body may touch itself at a vertex with no shared
//! edge (two blocks at a corner): the Boolean builds such a union on purpose (BO7), so the
//! default [`Contacts::Refused`] and [`Contacts::Radial`] admit it. [`Contacts::Manifold`]
//! refuses it: after the edges, every vertex's faces must be in one piece
//! ([`Breach::VertexNotManifold`]). It is the pass [`check`] runs (`structure`'s
//! `pinched`), reported there as a finding.
//!
//! **Gaps** (`CF2a`, research 74 §28). After the structure, [`check`] certifies the
//! geometry against finish's allowances: each edge against its faces, its uses and its
//! vertices, a degenerate edge, and under [`Scope::Full`] a vertex or edge too wide for the
//! resolution. Each answer is proved or listed as [`Undecided`]; NURBS faces take
//! the same certified gaps (77 FT4), as do blend faces, which are exactly their NURBS nets
//! (research 74 §89); other procedural faces are [`Undecided::Procedural`].
//!
//! **Not tested** here: the self-intersection and coincidence of faces, and a face whose own
//! edges cross or lie along each other (`PF776`), which [`check`] owns. Asking the second of
//! every body the corpora build adds 0.7% to the instructions of the fillets suite and 4.6%
//! to the booleans suite's, most of it on threads and coils; [`loops_cross`] asks it alone.
//!
//! **Reads only.** The body is `&Brep`; the [`Proved`] holds a clone, which shares every
//! table and cell. The work goes to a fresh budget of `cx`'s settings and polls `cx.stop`.
//! Each shell's certified volume is kept in `cx.scratch` (`scx_mass::net_volume_certified`:
//! refined past the sign until firm, so a later [`contract_since`] can start from it), so proving
//! a body whose shells were proved before, in a rebuild that left them as they were, charges
//! their recorded work and skips the enclosure; the verdict is the same warm or cold.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod carried;
mod clearance;
mod crease_turn;
mod cross;
mod curves;
mod edited;
mod error;
pub mod faulty;
mod findings;
mod fold;
mod gaps;
mod health;
mod knee;
mod largest_gap;
mod left;
mod loops;
mod nest;
mod nest_loops;
mod outward;
mod pair_debt;
mod pinched_walls;
mod radial;
mod rolled;
mod sampled;
mod slits;
mod structure;
mod trims;
mod tube;

use std::borrow::Cow;
use std::collections::BTreeMap;

use core::convert::Infallible;
use core::f64::consts::TAU;
use scx_brep::op::{Cx, Done, Outcome, Report, Scratch};
use scx_brep::{
    Brep, Changes, ContractProof, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, ShellId,
    Since, UseGeom,
};
use scx_mass::{MassError, MassRefusal, Sign, SignedVolume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

pub use curves::{passes_as_an_edge, radius_run_ends};
pub use error::{Breach, CheckError, ContractError};
pub use findings::{
    CrossedEach, FacePair, FeatureScope, Finding, Findings, PAIRS_OWED, Scope, ShapeOpen, Spent,
    Taken, TrimFault, Undecided, VanishingTouch, Why, check, check_edit, check_feature,
    check_proved, check_since, edge_gaps, faces_cross, faces_cross_each, faces_cross_except,
    faces_cross_lifted, faces_cross_new, faces_cross_of, faces_cross_of_capped, faces_cross_pairs,
    faces_cross_pairs_marched, faces_cross_since, faces_since, faces_touch_pairs,
    faces_touch_pairs_within, gaps, lifts_by_samples, loops_cross, pairs_since, pairs_since_by,
    pairs_taken, radius_failures, radius_failures_read, shapes, trim_shape, tube_clearance,
    vertex_clearance,
};
pub use knee::{Knee, knees_pass, reads_knees, true_knee};
pub use largest_gap::{Along, Gap, GapAt, largest_gap};
pub use loops::{LoopTouch, loops_cross_beside, loops_crossed, loops_touching};
pub use nest::{Placed, ShellOutline, shell_side_of, shells_placed};
pub use nest_loops::{loops_unnested, loops_unnested_paid};
/// What [`contract`] does with an edge of more than two fins (see the crate doc); defined
/// in scx-brep beside the proof a contract keeps on a body ([`ContractProof`]).
pub use scx_brep::Contacts;
pub use scx_surface::Bracket;
pub use structure::{Class, Pinch, pinched};
pub use trims::{sharp_places, sharp_trim};

/// A body that [`contract`] proved: manifold, closed and outward. Only `contract` builds it.
#[derive(Debug, Clone)]
pub struct Proved {
    body: Brep,
    volume: Ivl,
}

impl Proved {
    /// The body.
    #[must_use]
    pub const fn body(&self) -> &Brep {
        &self.body
    }

    /// The body, given up.
    #[must_use]
    pub fn into_body(self) -> Brep {
        self.body
    }

    /// A certified enclosure of the volume of the body's solid regions, as the contract
    /// reached it proving test 5 (procedural faces read as their nets): the sum, rounded
    /// outward, of the certified volumes of the solid regions' shells, each as its region
    /// counts it (an outer shell positive, a cavity's lining negative). The true volume
    /// lies in it. Its width is what proving the signs took, not an accuracy asked for:
    /// refining it further costs far more than an estimate (`scx_mass::volume`) to the same
    /// width (research 80, row `XT12g`), so it checks an estimate, it does not replace one.
    #[must_use]
    pub const fn volume(&self) -> Ivl {
        self.volume
    }
}

impl AsRef<Brep> for Proved {
    fn as_ref(&self) -> &Brep {
        &self.body
    }
}

/// What a feature returns: a proved body, what changed and the report. One type for every
/// feature family; each family's exit builds it from a [`scx_brep::op::Done`] once the
/// contract has proved the body (R19).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Featured<C> {
    /// The body, proved manifold, closed and outward. The next feature reads
    /// `featured.body.body()`.
    pub body: Proved,
    /// What the feature changed in the body it was given, by entity id (R21).
    pub changes: Changes,
    /// What the feature says besides.
    pub report: Report<C>,
}

impl<C> Outcome for Featured<C> {
    fn body(&self) -> &Brep {
        self.body.body()
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.body.into_body()
    }
}

impl<C> Featured<C> {
    /// The proved `body` with what changed and the report. A [`Proved`] only comes from
    /// [`contract`] or [`contract_since`], so a `Featured` always holds a proved body.
    #[must_use]
    pub const fn new(body: Proved, changes: Changes, report: Report<C>) -> Self {
        Self {
            body,
            changes,
            report,
        }
    }

    /// Proves `done`'s body with [`contract`] and returns it as [`Featured`] alongside `done`'s
    /// changes and report.
    ///
    /// # Errors
    ///
    /// As [`contract`].
    pub fn prove(
        done: Done<C>,
        cx: &mut Cx<'_>,
        contacts: Contacts,
    ) -> Result<Self, ContractError> {
        let Done {
            body,
            changes,
            report,
        } = done;
        let proved = contract(&body, cx, contacts)?;
        Ok(Self::new(proved, changes, report))
    }

    /// Proves `done`'s body with [`contract_since`] against `base` and returns it as
    /// [`Featured`] alongside `done`'s changes and report.
    ///
    /// # Errors
    ///
    /// As [`contract_since`].
    pub fn prove_since(
        base: &Brep,
        done: Done<C>,
        cx: &mut Cx<'_>,
        contacts: Contacts,
    ) -> Result<Self, ContractError> {
        let Done {
            body,
            changes,
            report,
        } = done;
        let proved = contract_since(&body, base, cx, contacts)?;
        Ok(Self::new(proved, changes, report))
    }
}

/// The enclosure [`Proved::volume`] gives: the solid regions' shells' certified volumes,
/// summed. Test 5 signed every shell of every region, so each is in `shells`.
fn solid_volume(body: &Brep, shells: &BTreeMap<ShellId, SignedVolume>) -> Ivl {
    body.regions()
        .filter(|r| r.is_solid())
        .flat_map(scx_brep::Region::shells)
        .fold(Ivl::from(0.0), |sum, s| {
            sum + shells
                .get(&s.id())
                .map_or(Ivl::whole(), |v| Ivl::new(v.lo, v.hi))
        })
}

/// Proves `body` keeps the contract (see the crate doc) and returns it as [`Proved`];
/// `contacts` says whether an edge of more than two fins may pass.
///
/// # Errors
///
/// [`ContractError::Broken`] naming the first test the body fails, at its lowest id;
/// [`ContractError::Undecided`] for a face whose region the loops' area cannot sign;
/// [`ContractError::EdgeUndecided`] for a radial edge whose order along it the certificate
/// cannot close, or whose order rests on an estimate that the body does not note, or that reads
/// it as wrong;
/// [`ContractError::Mass`] when the certified sign cannot be finished (a sign still
/// undecided at its cap, the budget, the stop flag).
pub fn contract(body: &Brep, cx: &mut Cx<'_>, contacts: Contacts) -> Result<Proved, ContractError> {
    let mut budget = cx.budget();
    contract_with_budget(body, cx, contacts, &mut budget)
}

/// As [`contract`], spending the caller's remaining work across this check
/// and any earlier steps of the same operation.
///
/// # Errors
///
/// The same as [`contract`].
pub fn contract_with_budget(
    body: &Brep,
    cx: &mut Cx<'_>,
    contacts: Contacts,
    budget: &mut Budget,
) -> Result<Proved, ContractError> {
    structure(body, &Reach::ALL, contacts, budget)?;
    bounded(body, None)?;
    let known = outward(body, None, cx.scratch, budget, cx.stop).map_err(contract_mass)?;
    nest::nested(body, &known, None, budget, cx.stop)?;
    keep(body, contacts, &known);
    Ok(Proved {
        body: body.clone(),
        volume: solid_volume(body, &known),
    })
}

/// As [`contract`], proving only what an edit of `base` could have broken (research 74 CF7):
/// the records of `body` that differ from `base`'s ([`Brep::changed_since`]) and their
/// neighbours, and each shell's sign from `base`'s certified volume plus the change's
/// (`scx_mass::net_volume_since`). Used by a feature on its result, `base` its input.
///
/// **When it scopes.** Only when `base` carries the certificate an earlier contract under
/// the same `contacts` kept on it ([`Brep::contract_proof`]): a body that was proved. Otherwise
/// (an import, a body never proved, another resolution) it is [`contract`] itself.
///
/// **What it reads.** With `C` the records that differ:
///
/// - test 2 on `C`'s faces (every face when the regions' table changed);
/// - test 3 on `C`'s edges (with the edges of `C`'s faces under [`Contacts::Radial`], whose
///   order reads the faces); lone vertices only when the shells' table changed; the vertex
///   test ([`Contacts::Manifold`]) on the whole body;
/// - test 4 on `C`'s faces and the faces at `C`'s edges and at the edges of `C`'s vertices
///   (a face's box reads its edges' and their ends' accuracy);
/// - test 5 by each shell's change: the sum `base`'s certificate plus the change, refined
///   until it excludes zero. A shell `base` has no certificate for, whose certificate is not
///   firm ([`SignedVolume::is_firm`]; both contracts certify firm, so only where the cell
///   cap or the floor stopped the refinement), whose sum cannot decide, or whose change the
///   enclosure refuses, is certified whole and firm (`scx_mass::net_volume_certified`), so
///   the next change can start from it. Every other record is `base`'s, bit for bit, and passed
///   there.
///
/// So its verdict is [`contract`]'s on any body `base` proved, the first failure named the
/// same, and it never passes a body [`contract`] would refuse by its tests. A record the
/// edit left alone is not read again: a defect `base` carried in one could only have been
/// let through by a broken `base`, and that is by design not looked for.
///
/// # Errors
///
/// As [`contract`].
pub fn contract_since(
    body: &Brep,
    base: &Brep,
    cx: &mut Cx<'_>,
    contacts: Contacts,
) -> Result<Proved, ContractError> {
    let mut budget = cx.budget();
    contract_since_with_budget(body, base, cx, contacts, &mut budget)
}

/// As [`contract_since`], spending the caller's remaining work across this check
/// and any earlier steps of the same operation.
///
/// # Errors
///
/// As [`contract`].
pub fn contract_since_with_budget(
    body: &Brep,
    base: &Brep,
    cx: &mut Cx<'_>,
    contacts: Contacts,
    budget: &mut Budget,
) -> Result<Proved, ContractError> {
    let Some(cert) = base.contract_proof().filter(|c| c.contacts == contacts) else {
        return contract_with_budget(body, cx, contacts, budget);
    };
    let Some(since) = body.changed_since(base) else {
        return contract_with_budget(body, cx, contacts, budget);
    };
    let reach = Reach::of(body, &since, contacts);
    structure(body, &reach, contacts, budget)?;
    bounded(body, Some(&reach.bounded))?;
    let known =
        outward(body, Some((base, cert)), cx.scratch, budget, cx.stop).map_err(contract_mass)?;
    nest::nested(body, &known, reach.nest.as_ref(), budget, cx.stop)?;
    keep(body, contacts, &known);
    Ok(Proved {
        body: body.clone(),
        volume: solid_volume(body, &known),
    })
}

/// Keeps what was just proved of `body` ([`ContractProof`]: `contacts` and each shell's
/// certified volume) on it for [`contract_since`]; a body proved before keeps its first.
#[allow(clippy::disallowed_methods)] // The contract has just proved `body` (scx-brep's `proof`).
fn keep(body: &Brep, contacts: Contacts, shells: &BTreeMap<ShellId, SignedVolume>) {
    let shells = shells
        .iter()
        .map(|(&s, v)| (s, Ivl::new(v.lo, v.hi)))
        .collect();
    let _already = body.keep_contract_proof(ContractProof::new(contacts, shells));
}

fn contract_mass(e: MassError) -> ContractError {
    match e {
        MassError::Refused(MassRefusal::NotOutward { shell }) => {
            ContractError::Broken(Breach::NotOutward { shell })
        }
        e => ContractError::Mass(e),
    }
}

/// Which records the structure tests read: all, or those an edit touched.
struct Reach {
    /// Test 2's faces; `None` for all.
    sides: Option<Vec<FaceId>>,
    /// Test 3's edges; `None` for all.
    edges: Option<Vec<EdgeId>>,
    /// Whether the shells' lone vertices are read.
    shells: bool,
    /// Test 4's faces (only a scoped reach has them).
    bounded: Vec<FaceId>,
    /// Test 6's shells: a pair is read when either is here; `None` for all.
    nest: Option<std::collections::BTreeSet<ShellId>>,
}

impl Reach {
    const ALL: Self = Self {
        sides: None,
        edges: None,
        shells: true,
        bounded: Vec::new(),
        nest: None,
    };

    /// The records an edit touched (see [`contract_since`]).
    ///
    /// - Test 3 reads an edge's record and fins only (its shape, its fin count), so it
    ///   needs `C`'s edges, which already list every edge whose record or fins differ. Under
    ///   [`Contacts::Radial`] an edge of more than two fins also reads its faces' normals,
    ///   so the edges of `C`'s faces are added.
    /// - Test 4 reads a face's record (its loops' area) and its box, which reads its uses'
    ///   edges' accuracy and their ends' accuracy: `C`'s faces, and the faces at `C`'s edges
    ///   and at the edges of `C`'s vertices.
    fn of(body: &Brep, since: &Since, contacts: Contacts) -> Self {
        let bounded = touched_faces(body, since);
        let mut edges: Vec<EdgeId> = since.edges.clone();
        if contacts == Contacts::Radial {
            for &f in &since.faces {
                if let Some(f) = body.face(f) {
                    edges.extend(f.uses().map(|u| u.edge().id()));
                }
            }
            edges.sort_unstable();
            edges.dedup();
        }
        // Test 6 reads a shell's faces, edges and vertices, so a shell is touched when a
        // face test 4 reads (`C`'s faces and the faces at `C`'s edges and vertices) is in
        // it; every pair when the shells or regions changed.
        let nest = (since.shells_same && since.regions_same).then(|| {
            bounded
                .iter()
                .filter_map(|&f| body.face(f))
                .flat_map(|f| [f.shell(FaceSide::Back).id(), f.shell(FaceSide::Front).id()])
                .collect()
        });
        Self {
            sides: since.regions_same.then(|| since.faces.clone()),
            edges: Some(edges),
            shells: !since.shells_same,
            bounded,
            nest,
        }
    }
}

/// The faces of `body` an edit could have moved, given what differs from its base
/// (`since`): the faces that differ, and the faces at the edges that differ and at the edges
/// of the vertices that differ (a face's region is bounded by its uses' edges and their ends,
/// read with their accuracies). In id order. Every other face is the base's, its surface,
/// uses and the records round it bit for bit. What [`contract_since`]'s test 4 reads and
/// what [`check_since`] asks the face pairs of.
pub(crate) fn touched_faces(body: &Brep, since: &Since) -> Vec<FaceId> {
    let Ok(faces) = touched_faces_by(body, since, |_| Ok::<_, Infallible>(()));
    faces
}

/// [`touched_faces`] for a caller that pays: a unit for each edge and each face come to, before it is
/// listed, and the edges at the vertices where any differs ([`Brep::read_stars_by`]).
pub(crate) fn touched_faces_by<E>(
    body: &Brep,
    since: &Since,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let mut near: Vec<EdgeId> = since.edges.clone();
    if !since.vertices.is_empty() {
        body.read_stars_by(&mut pay)?;
    }
    for &v in &since.vertices {
        pay(1)?;
        if let Some(v) = body.vertex(v) {
            for e in v.edges() {
                pay(1)?;
                near.push(e.id());
            }
        }
    }
    near.sort_unstable();
    near.dedup();
    let mut faces: Vec<FaceId> = since.faces.clone();
    for &e in &near {
        pay(1)?;
        if let Some(e) = body.edge(e) {
            for fin in e.fins() {
                pay(1)?;
                faces.push(fin.face);
            }
        }
    }
    faces.sort_unstable();
    faces.dedup();
    Ok(faces)
}

/// Test 4 on `faces` (every face when `None`).
fn bounded(body: &Brep, faces: Option<&[FaceId]>) -> Result<(), ContractError> {
    for f in faces_in(body, faces) {
        if !f.is_region_proved() {
            return Err(ContractError::Undecided { face: f.id() });
        }
        if f.bounding_box().is_none() {
            return Err(ContractError::Broken(Breach::FaceUnbounded {
                face: f.id(),
            }));
        }
    }
    Ok(())
}

/// The faces `ids` names in order, or every face when `None`.
fn faces_in<'a>(body: &'a Brep, ids: Option<&'a [FaceId]>) -> impl Iterator<Item = Face<'a>> {
    ids.is_none()
        .then(|| body.faces())
        .into_iter()
        .flatten()
        .chain(ids.into_iter().flatten().filter_map(|&id| body.face(id)))
}

/// The edges `ids` names in order, or every edge when `None`.
fn edges_in<'a>(body: &'a Brep, ids: Option<&'a [EdgeId]>) -> impl Iterator<Item = Edge<'a>> {
    ids.is_none()
        .then(|| body.edges())
        .into_iter()
        .flatten()
        .chain(ids.into_iter().flatten().filter_map(|&id| body.edge(id)))
}

/// Test 5, `scx_mass::outward`'s rule in its order (regions, then their shells, by id), with
/// each shell's sign certified once per mirror pair (see the crate doc); with `prior`, a
/// shell its certificate holds is signed by its change ([`contract_since`]). The shells
/// signed, with their certified volumes.
fn outward(
    body: &Brep,
    prior: Option<(&Brep, &ContractProof)>,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<ShellId, SignedVolume>, MassError> {
    let mut signs = Signs::new(body, prior);
    for region in body.regions() {
        let mut positive = false;
        let mut first = None;
        for s in region.shells() {
            first = first.or_else(|| Some(s.id()));
            if signs.of(s.id(), scratch, budget, stop)?.sign == Sign::Positive {
                if region.is_outside() {
                    return Err(MassError::Refused(MassRefusal::NotOutward {
                        shell: s.id(),
                    }));
                }
                positive = true;
            }
        }
        if !region.is_outside()
            && !positive
            && let Some(shell) = first
        {
            return Err(MassError::Refused(MassRefusal::NotOutward { shell }));
        }
    }
    Ok(signs.known)
}

/// A shell's faces with their weights: `+1` from the back, `-1` from the front, a face with
/// both sides in the shell cancelling (as `scx_mass` weighs a shell's volume).
type Weights = BTreeMap<FaceId, i32>;

/// The certified signs asked so far, and each shell's mirror.
struct Signs<'a> {
    body: &'a Brep,
    prior: Option<(&'a Brep, &'a ContractProof)>,
    mirror: BTreeMap<ShellId, ShellId>,
    known: BTreeMap<ShellId, SignedVolume>,
}

impl<'a> Signs<'a> {
    /// Pairs each shell with the shell whose weights are its own negated, if there is one.
    fn new(body: &'a Brep, prior: Option<(&'a Brep, &'a ContractProof)>) -> Self {
        let weights: BTreeMap<ShellId, Weights> = body
            .shells()
            .map(|s| {
                let mut w = Weights::new();
                for (f, side) in s.faces() {
                    *w.entry(f.id()).or_insert(0) += match side {
                        FaceSide::Back => 1,
                        FaceSide::Front => -1,
                    };
                }
                w.retain(|_, x| *x != 0);
                (s.id(), w)
            })
            .collect();
        let mut mirror = BTreeMap::new();
        for (&id, w) in &weights {
            // The candidate: the shell on the other side of the shell's first face.
            let Some(f) = w.keys().next().and_then(|&f| body.face(f)) else {
                continue;
            };
            let other = [FaceSide::Back, FaceSide::Front]
                .map(|side| f.shell(side).id())
                .into_iter()
                .find(|&o| o != id);
            if let Some(o) = other
                && let Some(ow) = weights.get(&o)
                && ow.len() == w.len()
                && w.iter().all(|(face, x)| ow.get(face) == Some(&-x))
            {
                mirror.insert(id, o);
            }
        }
        Self {
            body,
            prior,
            mirror,
            known: BTreeMap::new(),
        }
    }

    /// The shell's certified volume: its mirror's negated when that is known, else by its
    /// change from the prior certificate when that decides, else certified whole and firm,
    /// so that the next change can start from it.
    fn of(
        &mut self,
        shell: ShellId,
        scratch: &mut Scratch,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SignedVolume, MassError> {
        if let Some(&s) = self.known.get(&shell) {
            return Ok(s);
        }
        if let Some(&s) = self.mirror.get(&shell).and_then(|m| self.known.get(m)) {
            let s = s.negated();
            self.known.insert(shell, s);
            return Ok(s);
        }
        // Firm, so that the next change can start from it (74 CF7b: at import too).
        let s = match self.since(shell, budget, stop)? {
            FromPrior::Decided(s) => s,
            FromPrior::NoPrior => {
                scx_mass::net_volume_certified(self.body, shell, scratch, budget, stop)?
            }
            FromPrior::Undecided => {
                let s = scx_mass::net_volume_certified(self.body, shell, scratch, budget, stop)?;
                // Owed::ScxRetry (PF1225, G8): scx's own fallback, which the pin does not have
                // (no incremental certificate there): the change from the prior certificate
                // was refused or left the sign open, and the shell was certified whole.
                scratch.owe(Owed::ScxRetry, Some(Entity::Shell(shell)));
                s
            }
        };
        self.known.insert(shell, s);
        Ok(s)
    }

    /// The shell's volume from the prior certificate and its change, when the sum decides
    /// its sign ([`FromPrior::Decided`]); [`FromPrior::NoPrior`] when there is no prior for it
    /// or the prior is not firm ([`SignedVolume::is_firm`]: a change beside it could not be
    /// decided cheaply), both known before any work; [`FromPrior::Undecided`] when the
    /// enclosure refuses the change or the sum still holds zero. Only the budget and the stop
    /// flag are errors.
    fn since(
        &self,
        shell: ShellId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FromPrior, MassError> {
        let Some((base, cert)) = self.prior else {
            return Ok(FromPrior::NoPrior);
        };
        let Some(prior) = cert
            .shells
            .get(&shell)
            .and_then(|v| SignedVolume::of(v.lo, v.hi))
            .filter(|p| p.is_firm())
        else {
            return Ok(FromPrior::NoPrior);
        };
        match scx_mass::net_volume_since(base, self.body, shell, prior, budget, stop) {
            Ok(v) => {
                Ok(SignedVolume::of(v.lo, v.hi).map_or(FromPrior::Undecided, FromPrior::Decided))
            }
            Err(e @ (MassError::Exhausted { .. } | MassError::Cancelled)) => Err(e),
            Err(_) => Ok(FromPrior::Undecided),
        }
    }
}

/// What a shell's prior certificate says of its volume now ([`Signs::since`]).
enum FromPrior {
    /// The prior and the change decide the sign.
    Decided(SignedVolume),
    /// No firm prior for the shell: it is certified whole, the route chosen up front.
    NoPrior,
    /// The change was refused or left the sign open: it is certified whole after all,
    /// owing [`Owed::ScxRetry`].
    Undecided,
}

/// Tests 1 to 3 and the vertex test: the records, and a radial edge's order along it,
/// charged to `budget`.
fn structure(
    body: &Brep,
    reach: &Reach,
    contacts: Contacts,
    budget: &mut Budget,
) -> Result<(), ContractError> {
    let broken = |b| Err(ContractError::Broken(b));
    if body.faces().len() == 0 {
        return broken(Breach::Empty);
    }
    for f in faces_in(body, reach.sides.as_deref()) {
        let solid = |side| f.shell(side).region().is_solid();
        if solid(FaceSide::Front) == solid(FaceSide::Back) {
            return broken(Breach::FaceNotBounding { face: f.id() });
        }
    }
    let zone = body.resolution().zone().mm();
    for e in edges_in(body, reach.edges.as_deref()) {
        let fins = e.fins().len();
        if fins == 2 || matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        if contacts == Contacts::Radial && fins > 2 && fins % 2 == 0 {
            match radial(e, zone) {
                Ring::InOrder => {}
                // whatever the body notes: a note is the whole body's, and names neither this
                // edge nor the way the estimate went (row PF6831)
                Ring::Estimated(_) => {
                    return Err(ContractError::EdgeUndecided {
                        edge: e.id(),
                        why: Why::Tangent,
                    });
                }
                Ring::Out => {
                    return broken(Breach::EdgeNotRadial { edge: e.id() });
                }
            }
            along(e, zone, body.noted(), budget)?;
        } else {
            return broken(Breach::NonManifoldEdge { edge: e.id(), fins });
        }
    }
    for s in body.shells().filter(|_| reach.shells) {
        if let Some(v) = s.lone_vertices().next() {
            return broken(Breach::LoneVertex { vertex: v.id() });
        }
    }
    if contacts == Contacts::Manifold
        && let Some(p) = pinched(body).first()
    {
        return broken(Breach::VertexNotManifold {
            vertex: p.vertex,
            pieces: p.pieces,
        });
    }
    Ok(())
}

/// The order of a radial edge (already in order at its middle) along the whole interval:
/// each pair not tied at the middle (within its spread) certified clear of zero (see the
/// crate doc). A pair ordered by an estimated lens, or within its spread by bends that are
/// estimates (row PF6972), is taken only where the body `noted` that it rests on one
/// ([`Owed::LensBends`], row PF6831): the contract has no warning to give it in.
fn along(
    edge: Edge<'_>,
    zone: f64,
    noted: &[Basis],
    budget: &mut Budget,
) -> Result<(), ContractError> {
    let id = edge.id();
    let Some(w) = radial::Edgewise::new(edge, zone) else {
        return Err(ContractError::EdgeUndecided {
            edge: id,
            why: Why::Enclosure,
        });
    };
    if let Some(owed) = w.lens_owed().or_else(|| w.spread_owed())
        && !notes(noted, owed)
    {
        return Err(ContractError::EdgeUndecided {
            edge: id,
            why: Why::Tangent,
        });
    }
    let ask: Vec<usize> = w
        .pairs()
        .iter()
        .enumerate()
        .filter(|(_, p)| !p.tied() && w.lens_theta(p).is_none())
        .map(|(k, _)| k)
        .collect();
    // The contract takes no flag from its caller: its budget alone ends it.
    match w.certify(&ask, budget, &Stop::new()) {
        radial::Verdict::Kept => Ok(()),
        radial::Verdict::Swapped { .. } => {
            Err(ContractError::Broken(Breach::EdgeNotRadial { edge: id }))
        }
        radial::Verdict::Open { why, .. } => Err(ContractError::EdgeUndecided { edge: id, why }),
    }
}

/// Whether a body's notes say that it rests on evidence that owes `owed`.
fn notes(noted: &[Basis], owed: Owed) -> bool {
    noted.iter().any(|n| n.owes() == Some(owed))
}

/// Two directions closer than this, in radians, are one: the faces are tangent.
pub(crate) const TIED: f64 = 1e-9;

/// The relative rounding of a curvature from an analytic surface's second partials.
const CURVATURE_SLACK: f64 = 1e-9;

/// How a fin's face leaves its edge at the edge's middle.
#[derive(Debug, Clone, Copy)]
struct Leaving {
    /// The unit direction `sense (N x T)`.
    d: Vec3,
    /// The face's normal curvature along `d` with the use's sense: its bend toward the
    /// counter-clockwise side past `d`.
    bend: f64,
    /// How far `bend` may be from the true bend.
    slack: f64,
    /// How far `d` may be from the true direction: the fin's radial spread,
    /// `2 k rho + TIED / 2` (as [`radial`]'s certificate spreads it).
    spread: f64,
    /// Whether the sector after the fin is solid.
    solid: bool,
    /// The face's largest principal curvature there (not finite along a stalled side).
    kmax: f64,
    /// The face's surface's [`scx_surface::Surface::quadric_tan`].
    quadric: Option<f64>,
    /// The edge's reach.
    rho: f64,
}

/// The order of an edge's fins at its middle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ring {
    /// Strict radial order.
    InOrder,
    /// Not in order by the way an estimate orders one pair or more by their bends, and by nothing
    /// else: read the other way those pairs leave the fins turning once. No proof that the order
    /// is wrong; what it owes (row PF6831).
    Estimated(Owed),
    /// Not in order.
    Out,
}

/// Whether the fins of `edge` (an even number, over two) leave it in strict radial order
/// with solid and void sectors by turns (see the crate doc); `zone` is the body's
/// resolution, how far a lift may stand from the edge where no accuracy is recorded.
fn radial(edge: Edge<'_>, zone: f64) -> Ring {
    leavings(edge, zone).map_or(Ring::Out, |(tan, fins)| ring(tan, &fins))
}

/// How the two faces of a two-fin edge meet at its middle (CF3, the contact classifier
/// `FacesCross` asks first).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Fold {
    /// The faces leave the edge in directions more than `TIED` apart: a crease or a smooth
    /// joint, the faces meeting along the edge and nowhere near it. `smooth` where they leave
    /// in nearly opposite directions (within [`SMOOTH`] of a straight angle): a smooth joint,
    /// along which the faces part from each other only at second order.
    Apart {
        /// Whether the edge is a smooth joint.
        smooth: bool,
    },
    /// The faces leave in one direction (a fold), and their bends part by more than both
    /// slacks: they separate at second order.
    Parted,
    /// The faces leave in one direction and their bends tie: they agree to second order
    /// and the classifier cannot say which lies where.
    Tied,
}

/// The [`Fold`] of the faces `pair` along `edge`, by the leaving test [`radial`] uses, read on
/// their two fins alone: on a two-fin edge its own fins, on an edge of more fins (a sheet
/// standing on a solid's edge, PF1963) the one use of each face. How two faces leave an edge
/// is theirs alone; the other fins do not move it. `None` when a fin's leaving cannot be read
/// (no tangent or normal at the middle, a use with no pcurve) or the pair has not one use
/// each on the edge.
pub(crate) fn fold(edge: Edge<'_>, pair: [FaceId; 2], zone: f64) -> Option<Fold> {
    let (tan, fins) = leavings_of(edge, pair, zone, middle(edge)?)?;
    let [a, b] = fins[..] else {
        return None;
    };
    let theta = fmath::atan2(a.d.cross(b.d).dot(tan), a.d.dot(b.d));
    Some(if theta.abs() > TIED {
        Fold::Apart {
            smooth: theta.abs() >= core::f64::consts::PI - SMOOTH,
        }
    } else if (b.bend - a.bend).abs() > a.slack + b.slack {
        Fold::Parted
    } else {
        Fold::Tied
    })
}

/// The angle between the faces `pair`'s leaving directions from `edge` at its middle, at a
/// crease or a smooth joint (a [`Fold::Apart`]), in `(TIED, PI]`, read on their two fins as
/// [`fold`] reads them; `None` for a fold or an edge whose leaving cannot be read.
pub(crate) fn parting(edge: Edge<'_>, pair: [FaceId; 2], zone: f64) -> Option<f64> {
    let (tan, fins) = leavings_of(edge, pair, zone, middle(edge)?)?;
    let [a, b] = fins[..] else {
        return None;
    };
    let theta = fmath::atan2(a.d.cross(b.d).dot(tan), a.d.dot(b.d)).abs();
    (theta > TIED).then_some(theta)
}

/// How far, in radians, from a straight angle two faces' leaving directions may be for
/// their edge to be a smooth joint ([`Fold::Apart`]): about 6 degrees.
pub(crate) const SMOOTH: f64 = 0.1;

/// Whether the faces `pair` leave `edge` as a crease at either of its ends: apart, and short of
/// a straight angle by over [`SMOOTH`], both past what the two directions may be off
/// ([`Leaving::spread`]). An end that cannot be read shows nothing. One crease disproves a joint
/// smooth all along, and no more: an edge [`fold`] reads as smooth at its middle may be tangent
/// up to any place short of that end (a crease's turn cut off as an edge of its own is near
/// tangent at its middle alone, row `PF6383`; a spline may peel away on its last span).
pub(crate) fn creased_at_an_end(edge: Edge<'_>, pair: [FaceId; 2], zone: f64) -> bool {
    let EdgeShape::Curve { interval: on, .. } = edge.shape() else {
        return false;
    };
    [on.min(), on.max()].into_iter().any(|at| {
        let Some((tan, fins)) = leavings_of(edge, pair, zone, at) else {
            return false;
        };
        let [a, b] = fins[..] else {
            return false;
        };
        let theta = fmath::atan2(a.d.cross(b.d).dot(tan), a.d.dot(b.d)).abs();
        let off = a.spread + b.spread;
        theta - off > TIED && theta + off < core::f64::consts::PI - SMOOTH
    })
}

/// The middle of `edge`'s interval, where its faces' leavings are read; `None` with no curve.
fn middle(edge: Edge<'_>) -> Option<f64> {
    let EdgeShape::Curve { interval: on, .. } = edge.shape() else {
        return None;
    };
    Some(0.5 * (on.min() + on.max()))
}

/// The [`Leaving`]s of the faces `pair`'s fins on `edge` (module doc of [`fold`]) at the
/// parameter `at`, in the edge's order, with the unit tangent: one use of each face, or `None`.
fn leavings_of(
    edge: Edge<'_>,
    pair: [FaceId; 2],
    zone: f64,
    at: f64,
) -> Option<(Vec3, Vec<Leaving>)> {
    let [a, b] = pair;
    let mine = |f: FaceId| edge.uses().filter(|u| u.face().id() == f).count();
    if a == b || mine(a) != 1 || mine(b) != 1 {
        return None;
    }
    let (tan, fins) = leavings_where(edge, zone, at, |f| f == a || f == b)?;
    (fins.len() == 2).then_some((tan, fins))
}

/// Each fin's [`Leaving`] at the middle of `edge`'s interval, in the edge's order, with the
/// unit tangent there; `None` where one cannot be read.
fn leavings(edge: Edge<'_>, zone: f64) -> Option<(Vec3, Vec<Leaving>)> {
    leavings_where(edge, zone, middle(edge)?, |_| true)
}

/// [`leavings`] at the parameter `s`, of the fins whose face `keep` takes.
fn leavings_where(
    edge: Edge<'_>,
    zone: f64,
    s: f64,
    keep: impl Fn(FaceId) -> bool,
) -> Option<(Vec3, Vec<Leaving>)> {
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return None;
    };
    let tan = curve.tangent_dir(s, Approach::Above)?.as_vec();
    let rho = gaps::reach_mm(edge.accuracy(), zone);
    let mut fins = Vec::with_capacity(edge.fins().len());
    for u in edge.uses().filter(|u| keep(u.face().id())) {
        let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
            return None;
        };
        let surface = u.face().surface();
        let uv = pc.point(s);
        // The sector after the fin: the front of a forward use, the back of a reversed one.
        let side = match u.sense() {
            Sense::Forward => FaceSide::Front,
            Sense::Reversed => FaceSide::Back,
        };
        let solid = u.face().shell(side).region().is_solid();
        let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
            // A use along a stalled side (`S_u` zero along the whole line, a collapsed
            // handle's wall, PF3223): the face leaves along its exact limit normal
            // (`scx_surface::Stall`). Its bend is unbounded there (the wall's curvature
            // grows as the inverse root of the distance), so the bend is unknown: a tie
            // reads as tied, never as parted or ordered by bends. Its spread is the turn of
            // its normal within the reach ([`scx_surface::Surface::stalled_turn`]).
            let n = surface.stalled_normal(uv)?;
            let spread = surface.stalled_turn(uv, rho)? + 0.5 * TIED;
            let d = (n.as_vec().cross(tan) * u.sense().sign())
                .normalized()?
                .as_vec();
            fins.push(Leaving {
                d,
                bend: 0.0,
                slack: f64::INFINITY,
                spread,
                solid,
                kmax: f64::NAN,
                quadric: None,
                rho,
            });
            continue;
        };
        let d = (n.as_vec().cross(tan) * u.sense().sign())
            .normalized()?
            .as_vec();
        let bend = surface.normal_curvature(uv, [Approach::Above; 2], d)?;
        let k = bend.largest;
        fins.push(Leaving {
            d,
            bend: bend.along * u.sense().sign(),
            // The lift within `rho` of the edge moves the bend by about twice `k^2 rho`,
            // doubled for the change of curvature the jet does not bound.
            slack: 4.0 * k * k * rho + CURVATURE_SLACK * k.max(bend.along.abs()),
            spread: 2.0 * k * rho + 0.5 * TIED,
            solid,
            kmax: k,
            quadric: surface.quadric_tan(),
            rho,
        });
    }
    Some((tan, fins))
}

/// The test of the crate doc on each fin's leaving, in the edge's order, about the unit
/// tangent `tan`: the counter-clockwise gaps from each fin to the next make one turn, each
/// over the pair's spread, or within it with the next bending further counter-clockwise by
/// more than both bends' slack (faces tangent along the edge at the body's resolution,
/// ordered past it by their bends; PF1672, as the Boolean's `order_fins` ties them).
///
/// A pair in order by its bends is a gap of nothing and one out of order a whole turn. Where the
/// bends are an estimate ([`scx_brep::radial_tie::Lens`]) it may be either.
fn ring(tan: Vec3, fins: &[Leaving]) -> Ring {
    let n = fins.len();
    // the turn with each pair estimated by its bends in order, and with each out of it
    let (mut turn, mut most) = (0.0, 0.0);
    let (mut opposed, mut owes) = (false, None);
    for (i, a) in fins.iter().enumerate() {
        let Some(b) = fins.get((i + 1) % n) else {
            return Ring::Out;
        };
        let theta = fmath::atan2(a.d.cross(b.d).dot(tan), a.d.dot(b.d));
        let spread = a.spread + b.spread;
        // Further apart than the spread, but with the bends ordering them against their
        // directions and the faces parting by no more than the reach between their two
        // crossings: a lens under the reach, ordered by bend as a tie is
        // ([`scx_brep::radial_tie`], PF3410; the build's and the finish's rule).
        let pair = [a, b].map(|v| scx_brep::radial_tie::Leave {
            bend: v.bend,
            kmax: v.kmax,
            quadric: v.quadric,
        });
        let (gap, rho) = (theta.abs() + spread, a.rho.max(b.rho));
        let bends = b.bend - a.bend;
        let by_bends = if theta.abs() <= spread {
            Some(scx_brep::radial_tie::spread_tied(gap, pair, rho))
        } else if n > 2 && bends.signum() != theta.signum() {
            scx_brep::radial_tie::lens_tied(gap, pair, rho)
        } else {
            None
        };
        let Some(lens) = by_bends else {
            let gap = if theta > 0.0 { theta } else { theta + TAU };
            turn += gap;
            most += gap;
            continue;
        };
        if bends.abs() <= a.slack + b.slack {
            return Ring::Out;
        }
        match lens.owed() {
            Some(owed) => {
                owes = Some(owed);
                most += TAU;
                opposed |= bends < 0.0;
            }
            None if bends < 0.0 => return Ring::Out,
            None => {}
        }
    }
    let by_turns = fins
        .windows(2)
        .all(|w| matches!(w, [x, y] if x.solid != y.solid))
        && matches!((fins.first(), fins.last()), (Some(x), Some(y)) if x.solid != y.solid);
    if !by_turns {
        return Ring::Out;
    }
    // The gaps add up to a whole number of turns; anything but one is out of order.
    if !opposed && (0.5 * TAU..1.5 * TAU).contains(&turn) {
        return Ring::InOrder;
    }
    match owes {
        Some(owed) if turn < 1.5 * TAU && most >= 0.5 * TAU => Ring::Estimated(owed),
        _ => Ring::Out,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const T: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    fn dir(angle: f64) -> Vec3 {
        Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0)
    }

    fn fins(angles: &[f64]) -> Vec<Leaving> {
        angles
            .iter()
            .enumerate()
            .map(|(i, &a)| Leaving {
                d: dir(a),
                bend: 0.0,
                slack: 0.0,
                spread: 0.5 * TIED,
                solid: i % 2 == 0,
                kmax: 0.0,
                quadric: None,
                rho: 0.0,
            })
            .collect()
    }

    fn in_order(tan: Vec3, fins: &[Leaving]) -> bool {
        ring(tan, fins) == Ring::InOrder
    }

    const Q: f64 = core::f64::consts::FRAC_PI_2;

    #[test]
    fn four_fins_in_order_with_sectors_by_turns_pass() {
        assert!(in_order(
            T,
            &fins(&[0.3, 0.3 + Q, 0.3 + 2.0 * Q, 0.3 + 3.0 * Q])
        ));
        // Any rotation of the list, and a start behind the wrap.
        assert!(in_order(
            T,
            &fins(&[5.0, 5.0 + Q, 5.0 + 2.0 * Q, 5.0 + 3.0 * Q])
        ));
        assert!(in_order(T, &fins(&[0.0, 0.5, 3.0, 3.5, 4.0, 5.0])));
    }

    #[test]
    fn a_swapped_or_reversed_order_is_refused() {
        assert!(!in_order(T, &fins(&[0.0, 2.0 * Q, Q, 3.0 * Q])));
        assert!(!in_order(T, &fins(&[0.0, 3.0 * Q, 2.0 * Q, Q])));
        assert!(!in_order(T, &fins(&[0.0, 0.5, 3.0, 2.0, 4.0, 5.0])));
    }

    #[test]
    fn tangent_fins_are_refused() {
        assert!(!in_order(T, &fins(&[0.0, Q, Q + 1e-11, 3.0 * Q])));
        assert!(!in_order(T, &fins(&[0.0, Q, 2.0 * Q, TAU - 1e-11])));
        assert!(!in_order(T, &fins(&[0.0, 0.0, 2.0 * Q, 3.0 * Q])));
    }

    #[test]
    fn tangent_fins_bending_apart_pass_in_bend_order() {
        // Two fins leaving along Q: the one bending further counter-clockwise comes after.
        let mut f = fins(&[0.0, Q, Q, 2.0 * Q]);
        f[1].bend = -0.5;
        f[2].bend = 0.5;
        f[1].slack = 1e-9;
        f[2].slack = 1e-9;
        assert!(in_order(T, &f));
        f.swap(1, 2);
        f[1].solid = false;
        f[2].solid = true;
        assert!(!in_order(T, &f));
        // Bends within their slack are refused.
        let mut g = fins(&[0.0, Q, Q, 2.0 * Q]);
        g[1].slack = 1.0;
        g[2].bend = 0.5;
        assert!(!in_order(T, &g));
        // A tie across the wrap: the last fin leaves with the first, bending less.
        let mut w = fins(&[0.0, Q, 2.0 * Q, 0.0]);
        w[0].bend = 1.0;
        assert!(in_order(T, &w));
    }

    /// Rows PF6831 and PF6972: two faces listed against their bends, a thousandth of a radian apart
    /// the other way (a lens) or within their spread. Out of order by a proof on a cylinder, by an
    /// estimate that says so on a surface of no known form; and out of order for good where the
    /// rest of the ring, or its sectors, are wrong whichever way the two lie.
    #[test]
    fn an_order_wrong_by_an_estimate_alone_is_not_proved_wrong() {
        for apart in [1e-3, 0.0] {
            for (quadric, says) in [
                (Some(0.0), Ring::Out),
                (None, Ring::Estimated(Owed::LensBends)),
            ] {
                // the second leaves ahead of the first, which bends past it by 1 a millimetre
                let mut f = fins(&[Q, Q + apart, 2.0 * Q, 3.0 * Q]);
                for v in &mut f {
                    (v.quadric, v.rho) = (Some(0.0), 5e-6);
                    v.slack = 1e-9;
                }
                (f[0].bend, f[0].kmax, f[0].quadric) = (1.0, 1.0, quadric);
                assert_eq!(ring(T, &f), says, "{apart} {quadric:?}");
                let mut right = f.clone();
                right.swap(0, 1);
                (right[0].solid, right[1].solid) = (true, false);
                assert_eq!(ring(T, &right), Ring::InOrder, "{apart} {quadric:?}");
                let mut worse = f.clone();
                worse.swap(2, 3);
                (worse[2].solid, worse[3].solid) = (true, false);
                assert_eq!(ring(T, &worse), Ring::Out, "{apart} {quadric:?}");
                f[2].solid = false;
                assert_eq!(ring(T, &f), Ring::Out, "{apart} {quadric:?}");
            }
        }
    }

    #[test]
    fn sectors_that_do_not_alternate_are_refused() {
        let mut f = fins(&[0.0, Q, 2.0 * Q, 3.0 * Q]);
        f[1].solid = true;
        assert!(!in_order(T, &f));
        // Alternating over the list but not across the wrap: an odd count.
        assert!(!in_order(T, &fins(&[0.0, Q, 2.0 * Q])));
    }

    /// By design the scoped contract does not read a record the edit left alone (74 CF7):
    /// a base that carried a defect could only have been certified by a check that let it
    /// through. Here the certificate is forged onto a body set inside out, and an edit that
    /// writes nothing then passes scoped while the whole contract refuses it.
    #[test]
    fn an_untouched_broken_record_is_not_read() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Settings};
        use scx_testkit::bodies::{Kind, generate};

        let doc = Document::default();
        let fin = |d: scx_brep::Draft| d.finish_unoriented(&doc).ok().map(|x| x.0);
        let g = fin(generate(Kind::Block, 0, 1).unwrap().draft).unwrap();
        let mut d = g.edit();
        for f in g.faces() {
            d.face_mut(f.id()).unwrap().sides.swap(0, 1);
        }
        let broken = fin(d).unwrap();
        let shells = broken
            .regions()
            .flat_map(|r| {
                let v = if r.is_outside() {
                    SignedVolume::of(-2.0, -1.0)
                } else {
                    SignedVolume::of(1.0, 2.0)
                };
                r.shells()
                    .map(move |s| (s.id(), v.unwrap()))
                    .collect::<Vec<_>>()
            })
            .collect();
        keep(&broken, Contacts::Refused, &shells);
        let same = fin(broken.edit()).unwrap();
        let settings = Settings::new();
        let stop = Stop::new();
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        assert!(matches!(
            contract(&same, &mut cx, Contacts::Refused),
            Err(ContractError::Broken(Breach::NotOutward { .. }))
        ));
        assert!(contract_since(&same, &broken, &mut cx, Contacts::Refused).is_ok());
    }
}
