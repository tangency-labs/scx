// Written for solidcorex. Apache-2.0.
//! Stage 6, build: where the result meets itself, and where its shells nest (BO7, 72
//! §14.36; D5 in 04).
//!
//! - **Radial order.** An edge four or more kept faces bound is an edge where the result
//!   meets itself (two solids touching along a line, or one touching itself). Its fins are
//!   listed counter-clockwise about the edge's direction, as scx-brep's radial check wants:
//!   each face leaves the edge at its midpoint in the direction `d = σ N × T` (`T` the
//!   edge's tangent, `N` the face's normal at the use's lift, `σ` the use's sense), and
//!   the fins are sorted by the angle of `d`. Two faces leaving in one direction are
//!   tangent along the edge (BO22): past the edge the one bending further
//!   counter-clockwise (its normal curvature along `d`, with the use's sense) lies
//!   further counter-clockwise, so the bends order them, in closed form on the analytic
//!   kinds. Bends that tie are faces agreeing to second order, which may meet inside a
//!   face as well: [`BooleanUnsupported::NonManifold`]. An odd count is a defect in a
//!   regular result (a closed result's edge has as many fins of each sense); a selection
//!   that keeps laminas or sheets (BO25) may end one at the edge.
//! - **Links.** Shells meeting across a sector of such an edge are one shell: the sector is
//!   one piece of space. A sector between a material and a void shell is a defect.
//! - **Nesting.** Each shell gets its region from its volume's sign (read off a supporting
//!   plane or its connected set of faces where they settle it, else measured) and the
//!   shells that enclose it: a positive material shell bounds a solid region of its own (a
//!   new one where another positive shell has its region), a
//!   negative one (a cavity's wall) goes to the region of the innermost positive material
//!   shell holding it; a positive void shell (inside a cavity) bounds a new void region, a
//!   negative one (round a lump) goes to the innermost positive void shell's region holding
//!   it, else to the outside. Which shell holds which is a point-in-shell test per pair,
//!   run only where the boxes leave a choice; two shells sharing a face (across a wall)
//!   never hold each other, and a shell of laminas only (no volume) lies in the region round
//!   it: a void one in the void, a material one in the material shell holding it.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_bodyq::{BodyqError, PointClass, classify_point_under};
use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Fin, FinOrderError,
    RadialOrder, RegionId, ShellId, ShellRecord, UvSide, VertexId,
};
use scx_curve::{Circle, Curve};
use scx_mass::{MassError, Sign, volume_sign};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::recorded;

mod extreme;

/// Two faces leaving an edge closer than this, in radians, leave it in one direction.
pub(crate) const TIED: f64 = 1e-9;

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

const fn non_manifold(at: Entity) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::NonManifold { at })
}

/// Lists the fins of `edge` (three or more) counter-clockwise about its direction
/// ([`Draft::order_fins`], the one radial rule). An odd count is a defect unless `free` (a
/// lamina or a sheet may end at the edge); `zone` is the body's resolution, how far a lift
/// may stand from the edge where none is recorded. Bends that tie are faces agreeing to
/// second order across the edge, so the result may meet itself inside a face:
/// [`BooleanUnsupported::NonManifold`].
pub fn order_fins(
    draft: &mut Draft,
    edge: EdgeId,
    free: bool,
    zone: f64,
) -> Result<(), BooleanError> {
    let e = draft.edge(edge).ok_or_else(defect)?;
    if !free && e.fins().len() % 2 == 1 {
        return Err(defect());
    }
    draft
        .order_fins(edge, zone)
        .map_err(|cause| fin_order(edge, cause))
}

/// The fins of `edge` in the radial order [`order_fins`] would put them in, read without
/// moving them (a sector's faces, read before the build: [`crate::mouth::sole_links`]).
///
/// # Errors
///
/// As [`order_fins`]: [`BooleanUnsupported::NonManifold`] for bends that tie, else a defect.
pub(crate) fn radial_order(
    draft: &Draft,
    edge: EdgeId,
    zone: f64,
) -> Result<RadialOrder, BooleanError> {
    draft
        .radial_order(edge, zone)
        .map_err(|cause| fin_order(edge, cause))
}

/// The Boolean's error for a radial order not proved at `edge`.
const fn fin_order(edge: EdgeId, cause: FinOrderError) -> BooleanError {
    match cause {
        FinOrderError::Tied { .. } => non_manifold(Entity::Edge(edge)),
        _ => defect(),
    }
}

/// The face side a fin's sector comes after, turning about the edge: a forward use's
/// front, a reversed use's back (as scx-brep's structure check reads it).
pub(crate) const fn after(sense: Sense) -> usize {
    match sense {
        Sense::Forward => 0,
        Sense::Reversed => 1,
    }
}

/// The root of `s` in the union-find `parent`.
fn root(parent: &BTreeMap<ShellId, ShellId>, mut s: ShellId) -> ShellId {
    while let Some(&p) = parent.get(&s) {
        if p == s {
            break;
        }
        s = p;
    }
    s
}

/// Joins the shells that meet across a sector of an edge with more than two fins: the
/// lowest id of each joined set stays, the others' faces are moved to it and they leave
/// `claimed`. Returns each moved shell with the shell it was joined to.
pub(crate) fn link(
    draft: &mut Draft,
    claimed: &mut BTreeSet<ShellId>,
) -> Result<BTreeMap<ShellId, ShellId>, BooleanError> {
    let mut parent: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    let mut any = false;
    for e in draft.edges() {
        let fins: Vec<Fin> = e.fins().collect();
        if fins.len() <= 2 {
            continue;
        }
        any = true;
        let n = fins.len();
        for (i, &fin) in fins.iter().enumerate() {
            let next = fins.get((i + 1) % n).copied().ok_or_else(defect)?;
            let side = |f: Fin, k: usize| {
                draft
                    .face(f.face)
                    .and_then(|v| v.record().sides.get(k).copied())
            };
            let a = side(fin, after(fin.sense)).ok_or_else(defect)?;
            let b = side(next, 1 - after(next.sense)).ok_or_else(defect)?;
            let solid = |s: ShellId| {
                draft
                    .shell(s)
                    .and_then(scx_brep::Shell::region)
                    .map(scx_brep::Region::is_solid)
            };
            if solid(a).is_none() || solid(a) != solid(b) {
                return Err(defect());
            }
            let (ra, rb) = (root(&parent, a), root(&parent, b));
            if ra != rb {
                parent.insert(ra.max(rb), ra.min(rb));
            }
        }
    }
    let mut stands: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    if !any {
        return Ok(stands);
    }
    let moved: BTreeMap<ShellId, ShellId> = parent
        .keys()
        .map(|&s| (s, root(&parent, s)))
        .filter(|(s, r)| s != r)
        .collect();
    if moved.is_empty() {
        return Ok(stands);
    }
    let faces: Vec<_> = draft
        .faces()
        .map(|f| (f.id(), f.record().sides))
        .filter(|(_, sides)| sides.iter().any(|s| moved.contains_key(s)))
        .collect();
    for (f, sides) in faces {
        let to = sides.map(|s| moved.get(&s).copied().unwrap_or(s));
        draft.face_mut(f).ok_or_else(defect)?.sides = to;
    }
    for (&s, &r) in &moved {
        claimed.remove(&s);
        stands.insert(s, r);
    }
    Ok(stands)
}

/// What one shell is, for nesting.
#[derive(Debug, Clone)]
struct Placed {
    shell: ShellId,
    material: bool,
    sign: Sign,
    bbox: Extent3d,
    /// Its faces, in id order.
    faces: Vec<FaceId>,
}

impl Placed {
    /// The shells of `all` that may hold `self`: positive, of `material`, their boxes
    /// holding its box, and no face of theirs one of its own (a shell across a wall from
    /// it, which lies outside it there).
    fn holders(&self, all: &[Self], material: bool) -> Vec<Self> {
        all.iter()
            .filter(|q| {
                q.material == material
                    && q.sign == Sign::Positive
                    && q.shell != self.shell
                    && self.bbox.is_contained_by(&q.bbox, 0.0)
                    && !shares(&self.faces, &q.faces)
            })
            .cloned()
            .collect()
    }
}

impl Placed {
    /// The positive material shells whose boxes meet `self`'s, no face shared: the
    /// candidates when no box holds `self`'s. A face's box is an enclosure, not the
    /// tightest box (a sphere's reaches past its poles), so a cavity's wall can outgrow the
    /// box of the shell round it; the point test then decides (the box less its inscribed
    /// ball, whose wall touches each face at a point).
    fn holders_loose(&self, all: &[Self]) -> Vec<Self> {
        all.iter()
            .filter(|q| {
                q.material
                    && q.sign == Sign::Positive
                    && q.shell != self.shell
                    && !self.bbox.are_disjoint(&q.bbox, 0.0)
                    && !shares(&self.faces, &q.faces)
            })
            .cloned()
            .collect()
    }
}

/// Whether two id-ordered lists share an id.
fn shares(p: &[FaceId], q: &[FaceId]) -> bool {
    let (mut i, mut j) = (0, 0);
    while let (Some(a), Some(b)) = (p.get(i), q.get(j)) {
        match a.cmp(b) {
            core::cmp::Ordering::Less => i += 1,
            core::cmp::Ordering::Greater => j += 1,
            core::cmp::Ordering::Equal => return true,
        }
    }
    false
}

/// Where a shell goes.
#[derive(Debug, Clone, Copy)]
enum Goes {
    /// It stays in its region.
    Stays,
    /// To the region of this shell.
    With(ShellId),
    /// To a new region, solid or void.
    New { solid: bool },
    /// To the outside.
    Outside,
}

const fn nesting() -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Nesting)
}

/// Gives every shell in `shells` its region (see the module doc). `mirrored` lists the
/// pairs of shells on the two sides of one set of faces: the second's sign is the first's
/// turned over. `known` holds the signs already settled (a set that is an operand shell
/// whole); the rest are read off a face whose plane supports the shell ([`supported`]),
/// then off their connected sets of faces ([`by_component`]), then off a certified extreme
/// point of a NURBS face ([`extreme::extreme`]), and only where none settles one is the signed
/// volume measured.
pub(crate) fn nest(
    draft: &mut Draft,
    shells: &[ShellId],
    mirrored: &[(ShellId, ShellId)],
    known: &BTreeMap<ShellId, Sign>,
    (doc, proofs): (Document, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    // A trial body whose shells the signs below decide: it may be inside out meanwhile.
    let (body, _) = draft
        .clone()
        .finish_unoriented(&doc)
        .map_err(|_| defect())?;
    let mirror: BTreeMap<ShellId, ShellId> = mirrored.iter().map(|&(m, v)| (v, m)).collect();
    let mut sign: BTreeMap<ShellId, Sign> = BTreeMap::new();
    let mut pending: Vec<ShellId> = Vec::new();
    for &s in shells.iter().filter(|s| !mirror.contains_key(s)) {
        match known.get(&s).copied() {
            Some(v) => {
                sign.insert(s, v);
            }
            None => match supported(&body, s, budget)? {
                Some(v) => {
                    sign.insert(s, v);
                }
                None => pending.push(s),
            },
        }
    }
    if !pending.is_empty() {
        pending = by_component(&body, &pending, &mirror, &mut sign, budget)?;
    }
    for s in pending {
        // A certified extreme point first (SD13): exact, so it only decides; the volume's
        // enclosure where it gives none.
        let v = match extreme::extreme(&body, s, budget)? {
            Some(v) => v,
            None => volume_sign(&body, s, &mut Scratch::new(), budget, stop).map_err(mass)?,
        };
        sign.insert(s, v);
    }
    for (&v, &m) in &mirror {
        let turned = match sign.get(&m).copied().ok_or_else(defect)? {
            Sign::Positive => Sign::Negative,
            Sign::Negative => Sign::Positive,
            Sign::Zero => Sign::Zero,
        };
        sign.insert(v, turned);
    }
    let mut placed = Vec::with_capacity(shells.len());
    for &s in shells {
        let sh = body.shell(s).ok_or_else(defect)?;
        let mut bbox: Option<Extent3d> = None;
        for (f, _) in sh.faces() {
            let b = f.bounding_box().ok_or_else(defect)?;
            bbox = Some(bbox.map_or(b, |x| x.union(b)));
        }
        let sign = sign.get(&s).copied().ok_or_else(defect)?;
        let material = sh.region().is_solid();
        // A shell of laminas or sheets only bounds no volume: it lies in the region round
        // it, as a negative shell does (a void one in the void, a solid one in the material
        // shell holding it: a split's sheet ending inside the body, PF1191).
        let sign = match sign {
            Sign::Zero => Sign::Negative,
            s => s,
        };
        placed.push(Placed {
            shell: s,
            material,
            sign,
            bbox: bbox.ok_or_else(defect)?,
            faces: sh.faces().map(|(f, _)| f.id()).collect(),
        });
    }
    let mut tests = Tests::default();
    let mut goes: Vec<(ShellId, Goes)> = Vec::with_capacity(placed.len());
    // The solid regions with a skin: a shell reused from an operand's cavity can be the skin of
    // a second lump in the operand's region (PF940).
    let mut skinned: BTreeSet<RegionId> = BTreeSet::new();
    for p in &placed {
        let g = match (p.material, p.sign) {
            (true, Sign::Positive) => {
                let region = draft.shell(p.shell).ok_or_else(defect)?.record().region;
                if skinned.insert(region) {
                    Goes::Stays
                } else {
                    Goes::New { solid: true }
                }
            }
            (false, Sign::Positive) => Goes::New { solid: false },
            // A cavity's wall: some positive material shell holds it.
            (true, _) => match p.holders(&placed, true).as_slice() {
                [] => match p.holders_loose(&placed).as_slice() {
                    [] => return Err(nesting()),
                    [one] => Goes::With(one.shell),
                    many => {
                        let held =
                            tests.holding(draft, &body, p, many, (doc, proofs), budget, stop)?;
                        Goes::With(innermost(&held)?.ok_or_else(nesting)?)
                    }
                },
                [one] => Goes::With(one.shell),
                many => {
                    let held = tests.holding(draft, &body, p, many, (doc, proofs), budget, stop)?;
                    Goes::With(innermost(&held)?.ok_or_else(nesting)?)
                }
            },
            // Round a lump: a cavity's void may hold it.
            (false, _) => {
                let cands = p.holders(&placed, false);
                if cands.is_empty() {
                    Goes::Outside
                } else {
                    let held =
                        tests.holding(draft, &body, p, &cands, (doc, proofs), budget, stop)?;
                    innermost(&held)?.map_or(Goes::Outside, Goes::With)
                }
            }
        };
        goes.push((p.shell, g));
    }
    // New regions first, so the shells they hold can follow them.
    for &(s, g) in &goes {
        if let Goes::New { solid } = g {
            let r = draft.add_region(solid).map_err(|_| defect())?;
            draft.shell_mut(s).ok_or_else(defect)?.region = r;
        }
    }
    for &(s, g) in &goes {
        let r = match g {
            Goes::Stays | Goes::New { .. } => continue,
            Goes::Outside => RegionId::OUTSIDE,
            Goes::With(h) => draft.shell(h).ok_or_else(defect)?.record().region,
        };
        draft.shell_mut(s).ok_or_else(defect)?.region = r;
    }
    Ok(())
}

/// Signs the shells of `pending` that their connected set of faces settles, returning the
/// rest. A connected set of faces leaves the unbounded part of its complement one connected
/// frontier (space is unicoherent): of its shells exactly one faces that part, and it is the
/// negative one; every other shell encloses the part it faces and is positive. So a shell is
/// negative when every other shell of its set is positive, and positive when another is
/// negative or when its box falls short of a vertex of the set (see [`settle`]). Passes
/// repeat while they sign something, one charge of the faces and edges each. A shell is left
/// to be measured when it bounds no volume on its own faces (each face on both its sides:
/// laminas), when it is one of a mirrored pair (its partner then settles nothing), when
/// its set settles nothing, or when its set meets itself along an edge.
///
/// The last (PF9299): "exactly one" holds of shells whose fins lie round such an edge as the
/// solids do. Where a film thinner than the resolution joins two parts, its two rims are one
/// edge, and the faces leave it in the order the film gives them. The outside then has a shell
/// round each part, touching the others along that edge alone, and all of them are negative:
/// the rule took the smaller ones for cavities, and the body came out inside out.
fn by_component(
    body: &Brep,
    pending: &[ShellId],
    mirror: &BTreeMap<ShellId, ShellId>,
    sign: &mut BTreeMap<ShellId, Sign>,
    budget: &mut Budget,
) -> Result<Vec<ShellId>, BooleanError> {
    budget.charge(body.faces().len() as u64 + body.edges().len() as u64)?;
    // The faces' connected sets, joined across edges.
    let mut root: BTreeMap<FaceId, FaceId> = body.faces().map(|f| (f.id(), f.id())).collect();
    for e in body.edges() {
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        let a = find(&root, first.face);
        for fin in fins {
            let b = find(&root, fin.face);
            if a != b {
                root.insert(b, a);
            }
        }
    }
    let meets_itself: BTreeSet<FaceId> = body
        .edges()
        .filter(|e| e.fins().len() > 2)
        .filter_map(|e| Some(find(&root, e.fins().next()?.face)))
        .collect();
    let paired: BTreeSet<ShellId> = mirror.iter().flat_map(|(&v, &m)| [v, m]).collect();
    let slack = body.resolution().xsect().mm();
    // perf: a shell of such a set is measured (its volume's sign enclosed) where the rule read
    // it off the others for nothing. Only results that meet themselves along an edge pay, and
    // only for a shell no supporting plane signs.
    let (measured, mut rest): (Vec<ShellId>, Vec<ShellId>) =
        pending.iter().copied().partition(|&p| {
            body.shell(p)
                .and_then(|s| s.faces().next())
                .is_some_and(|(f, _)| meets_itself.contains(&find(&root, f.id())))
        });
    loop {
        budget.charge(body.faces().len() as u64 + body.edges().len() as u64)?;
        let before = rest.len();
        let mut left = Vec::new();
        for &p in &rest {
            match settle(body, p, &root, &paired, sign, slack)? {
                Some(v) => {
                    sign.insert(p, v);
                }
                None => left.push(p),
            }
        }
        rest = left;
        if rest.is_empty() || rest.len() == before {
            break;
        }
    }
    rest.extend(measured);
    Ok(rest)
}

/// The root of `f`'s set in the union-find `root`.
fn find(root: &BTreeMap<FaceId, FaceId>, mut f: FaceId) -> FaceId {
    while let Some(&r) = root.get(&f) {
        if r == f {
            break;
        }
        f = r;
    }
    f
}

/// One shell's sign from its connected set of faces ([`by_component`]), where the set
/// settles it: negative when every other shell of the set is positive, positive when
/// another is negative or when its box falls short of a vertex of the set along an axis
/// (the shell facing the unbounded part reaches every extreme of the set, and a vertex is
/// a point of the set: a shell short of one faces a bounded part).
fn settle(
    body: &Brep,
    p: ShellId,
    root: &BTreeMap<FaceId, FaceId>,
    paired: &BTreeSet<ShellId>,
    sign: &BTreeMap<ShellId, Sign>,
    slack: f64,
) -> Result<Option<Sign>, BooleanError> {
    let sh = body.shell(p).ok_or_else(defect)?;
    let Some((first, _)) = sh.faces().next() else {
        return Ok(None);
    };
    let lamina_only = sh
        .faces()
        .all(|(f, _)| f.shell(FaceSide::Front).id() == f.shell(FaceSide::Back).id());
    if lamina_only || paired.contains(&p) {
        return Ok(None);
    }
    let set = find(root, first.id());
    let mut others: BTreeSet<ShellId> = BTreeSet::new();
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for f in body.faces().filter(|f| find(root, f.id()) == set) {
        for side in [FaceSide::Front, FaceSide::Back] {
            let s = f.shell(side).id();
            if s != p {
                others.insert(s);
            }
        }
        for l in f.loops() {
            for u in l.uses() {
                let q = u.start().point().to_vec().to_array();
                for (k, c) in q.into_iter().enumerate() {
                    if let (Some(a), Some(b)) = (lo.get_mut(k), hi.get_mut(k)) {
                        *a = a.min(c);
                        *b = b.max(c);
                    }
                }
            }
        }
    }
    let mut negatives = 0usize;
    let mut settled = true;
    for s in &others {
        match sign.get(s) {
            Some(Sign::Positive) => {}
            Some(Sign::Negative) => negatives += 1,
            Some(Sign::Zero) | None => settled = false,
        }
    }
    if settled {
        return Ok(match negatives {
            0 => Some(Sign::Negative),
            1 => Some(Sign::Positive),
            _ => None,
        });
    }
    if negatives > 0 {
        return Ok(Some(Sign::Positive));
    }
    let mut bbox: Option<Extent3d> = None;
    for (f, _) in sh.faces() {
        let b = f.bounding_box().ok_or_else(defect)?;
        bbox = Some(bbox.map_or(b, |x| x.union(b)));
    }
    let Some(bbox) = bbox else { return Ok(None) };
    let (bl, bh) = (
        bbox.min().to_vec().to_array(),
        bbox.max().to_vec().to_array(),
    );
    let short = (0..3).any(|k| match (bl.get(k), bh.get(k), lo.get(k), hi.get(k)) {
        (Some(&bl), Some(&bh), Some(&lo), Some(&hi)) => bl > lo + slack || bh < hi - slack,
        _ => false,
    });
    Ok(short.then_some(Sign::Positive))
}

/// The sign of `shell` read off a face whose plane supports it, where one does: a planar
/// face with one side in the shell, and every other face of the shell in one closed
/// half-space of its plane (lying in the plane, or by its box, grown by twice the
/// resolution for the boxes' own growth, or, where that box crosses the plane, by
/// [`reach`]). The open half-space beyond holds none of the shell, so the face's far side
/// reaches infinity without crossing it: the region's side of the face is the bounded
/// side, and the shell positive, exactly where the region lies towards the rest of the
/// shell. The candidates are, for each axis direction, the planar face reaching the planar
/// faces' box there whose normal lies closest to that axis; each test charges a unit a
/// face. `None` where no candidate supports the shell (a curved extreme, or a neighbour
/// that crosses the plane as far as [`reach`] can tell): the caller measures the volume.
pub(crate) fn supported(
    body: &Brep,
    shell: ShellId,
    budget: &mut Budget,
) -> Result<Option<Sign>, BooleanError> {
    struct Part<'b> {
        face: Face<'b>,
        side: FaceSide,
        bbox: Extent3d,
        plane: Option<(Vec3, f64)>,
        lamina: bool,
    }
    let sh = body.shell(shell).ok_or_else(defect)?;
    let mut sides: Vec<Part<'_>> = Vec::new();
    for (face, side) in sh.faces() {
        if let Some(other) = sides.iter_mut().find(|s| s.face.id() == face.id()) {
            other.lamina = true;
            continue;
        }
        let plane = match face.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                Some((n, n.dot(p.frame().origin().to_vec())))
            }
            _ => None,
        };
        sides.push(Part {
            face,
            side,
            bbox: face.bounding_box().ok_or_else(defect)?,
            plane,
            lamina: false,
        });
    }
    if sides.is_empty() {
        return Err(defect());
    }
    // The planar faces' extremes: their boxes are tight, where a curved face's box may
    // overhang it (a cap's uv box spans latitudes it does not reach). A curved face that
    // truly reaches further fails the test below.
    let planar = sides.iter().filter(|s| s.plane.is_some() && !s.lamina);
    let Some(bbox) = planar.map(|s| s.bbox).reduce(Extent3d::union) else {
        return Ok(None);
    };
    let slack = body.resolution().xsect().mm();
    let zone = body.resolution().zone().mm();
    let axes = |v: Vec3| v.to_array();
    let (lo, hi) = (axes(bbox.min().to_vec()), axes(bbox.max().to_vec()));
    let mut tried: Vec<FaceId> = Vec::new();
    for (axis, (lo, hi)) in lo.into_iter().zip(hi).enumerate() {
        for up in [true, false] {
            let reaches = |s: &Part<'_>| {
                let (a, b) = (axes(s.bbox.min().to_vec()), axes(s.bbox.max().to_vec()));
                if up {
                    b.get(axis).is_some_and(|&b| b >= hi - slack)
                } else {
                    a.get(axis).is_some_and(|&a| a <= lo + slack)
                }
            };
            let lean = |n: Vec3| axes(n).get(axis).map_or(0.0, |c| c.abs());
            let best = sides
                .iter()
                .filter(|s| !s.lamina && reaches(s))
                .filter_map(|s| s.plane.map(|(n, _)| (s, lean(n))))
                .filter(|&(_, l)| l > 0.0)
                .reduce(|a, b| if b.1 > a.1 { b } else { a });
            let Some((cand, _)) = best else { continue };
            if tried.contains(&cand.face.id()) {
                continue;
            }
            tried.push(cand.face.id());
            budget.charge(sides.len() as u64)?;
            let Some((n, d)) = cand.plane else { continue };
            let (mut above, mut below) = (false, false);
            for s in sides.iter().filter(|s| s.face.id() != cand.face.id()) {
                let flat = s.plane.is_some_and(|(m, e)| {
                    m.cross(n).dot(m.cross(n)) <= TIED * TIED
                        && (if m.dot(n) > 0.0 { e - d } else { -e - d }).abs() <= slack
                });
                if flat {
                    continue;
                }
                let (lo, hi) = along_box(s.bbox, n);
                let (mut up, mut down) = (hi - d > slack, lo - d < -slack);
                if up && down {
                    // The box crosses the plane, as a curved face's does when its uv box
                    // overhangs its region; its edges and critical points may not.
                    if let Some(tight) = reach(s.face, n, d, slack, zone, budget)? {
                        (up, down) = tight;
                    }
                }
                above |= up;
                below |= down;
                if above && below {
                    break;
                }
            }
            // The shell lies behind the natural normal (`!above`) or before it (`!below`);
            // all of it in the plane bounds nothing to tell by.
            let behind = match (above, below) {
                (false, true) => true,
                (true, false) => false,
                _ => continue,
            };
            let towards = (cand.side == FaceSide::Back) == behind;
            return Ok(Some(if towards {
                Sign::Positive
            } else {
                Sign::Negative
            }));
        }
    }
    Ok(None)
}

/// How deep [`reach`] cuts a face's uv box: at most `4^REACH_DEPTH` leaves.
const REACH_DEPTH: u32 = 4;

/// The range of `n . p` over a box.
fn along_box(bx: Extent3d, n: Vec3) -> (f64, f64) {
    let (c, h) = (bx.mid().to_vec(), bx.size());
    let reach = 0.5 * (n.x.abs() * h.x + n.y.abs() * h.y + n.z.abs() * h.z);
    let at = n.dot(c);
    (at - reach, at + reach)
}

/// The range of `n . p` over a circle's arc: its ends', widened to its centre's level
/// give or take the amplitude where the arc passes an extreme. On the circle
/// `n . p = n . o + a cos t + b sin t`, extreme at `t = atan2(b, a)` and half a turn on.
fn arc_along(c: &Circle, t: Extent1d, n: Vec3) -> (f64, f64) {
    let at = |s: f64| n.dot(c.point(s).to_vec());
    let o = n.dot(c.frame().origin().to_vec());
    let (a, b) = (at(0.0) - o, at(FRAC_PI_2) - o);
    let (e0, e1) = (at(t.min()), at(t.max()));
    let (mut lo, mut hi) = (e0.min(e1), e0.max(e1));
    let amp = (a * a + b * b).sqrt();
    let top = fmath::atan2(b, a);
    let passes = |phase: f64| phase + ((t.min() - phase) / TAU).ceil() * TAU <= t.max();
    if passes(top) {
        hi = o + amp;
    }
    if passes(top + PI) {
        lo = o - amp;
    }
    (lo, hi)
}

/// Whether `face` reaches past `slack` above and below the plane `n . p = d`, judged
/// tighter than its box. An extreme of `n . S` over the face's region lies on its boundary
/// (its edges) or at a point where both partials of `n . S` vanish (a pole among them,
/// where a partial is 0 whatever `n`). So the face reaches no further than the hull of its
/// edges along `n` (a line's and a circle's arc's range exactly, another edge by its box)
/// and the ranges of the parts of its uv box that may hold such a point: a part where
/// [`Surface::along`] shows a partial excluding 0 holds none, and a part the region misses
/// holds no point of the face, so neither adds. The others are cut in four down to
/// [`REACH_DEPTH`] and taken whole. A line's or arc's range and the parts are grown by the
/// face's accuracy (its uses' pcurve bounds: the face's points on its boundary are within
/// them of the edge curves) and `zone`; an edge's box,
/// grown by the edge's own already, by the face's accuracy. `None` when an edge or a part
/// cannot be enclosed or the face has no bounded uv box: its box decides then. One unit of
/// `budget` per edge and per part.
fn reach(
    face: Face<'_>,
    n: Vec3,
    d: f64,
    slack: f64,
    zone: f64,
    budget: &mut Budget,
) -> Result<Option<(bool, bool)>, BooleanError> {
    // An edge's box is grown by its own accuracy and the zone already; the face's accuracy
    // covers its uses (a pcurve's image off its edge). A line's or arc's range is grown by
    // its edge's and end vertices' own records, there only: a record counts where it is
    // (research 98, PF2329 S3), not over the whole face.
    let l1 = n.x.abs() + n.y.abs() + n.z.abs();
    let mm = |r: Option<Accuracy>| r.map_or(0.0, |a| a.length().mm());
    let acc = mm(face.accuracy()) * l1;
    let wide = acc + zone * l1;
    let side = |lo: f64, hi: f64, w: f64| (hi + w - d > slack, lo - w - d < -slack);
    let (mut above, mut below) = (false, false);
    for lp in face.loops() {
        for u in lp.uses() {
            budget.charge(1)?;
            let e = u.edge();
            let ends = mm(recorded(e.start().accuracy())).max(mm(recorded(e.end().accuracy())));
            let own = mm(recorded(e.accuracy())).max(ends) * l1;
            let (lo, hi, w) = match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(l),
                    interval,
                } => {
                    let a = n.dot(l.point(interval.min()).to_vec());
                    let b = n.dot(l.point(interval.max()).to_vec());
                    (a.min(b), a.max(b), wide + own)
                }
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                } => {
                    let (lo, hi) = arc_along(c, *interval, n);
                    (lo, hi, wide + own)
                }
                _ => match e.bounding_box() {
                    Some(bx) => {
                        // The box holds the edge's own record; its ends' are added.
                        let (lo, hi) = along_box(bx, n);
                        (lo, hi, acc + ends * l1)
                    }
                    None => return Ok(None),
                },
            };
            let (a, b) = side(lo, hi, w);
            above |= a;
            below |= b;
            if above && below {
                return Ok(Some((true, true)));
            }
        }
    }
    let Some(uv) = face.uv_box() else {
        return Ok(None);
    };
    let excludes = |i: Ivl| i.lo > 0.0 || i.hi < 0.0;
    let mut parts = vec![(uv, 0)];
    while let Some((part, depth)) = parts.pop() {
        budget.charge(1)?;
        if face.side_of_cell(part) == Some(UvSide::Outside) {
            continue;
        }
        // (read past a side where a partial may step: a ridge there has a slope of one sign over
        // the part on either side of it, PF10912)
        let s = face.surface();
        let read = s.past_steps(part, uv);
        let Some(at) = s.along(n, read.uv) else {
            return Ok(None);
        };
        let (a, b) = side(at.range.lo, at.range.hi, wide);
        let (du, dv) = (
            read.told(ParamAxis::U, at.du),
            read.told(ParamAxis::V, at.dv),
        );
        if ((above || !a) && (below || !b)) || excludes(du) || excludes(dv) {
            continue;
        }
        if depth == REACH_DEPTH {
            above |= a;
            below |= b;
            if above && below {
                break;
            }
            continue;
        }
        let (lo, mid, hi) = (part.min(), part.mid(), part.max());
        for (u0, u1) in [(lo.x, mid.x), (mid.x, hi.x)] {
            for (v0, v1) in [(lo.y, mid.y), (mid.y, hi.y)] {
                let Some(quarter) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    return Ok(None);
                };
                parts.push((quarter, depth + 1));
            }
        }
    }
    Ok(Some((above, below)))
}

/// The innermost of shells that all hold one shell: the one with the smallest box (shells
/// of a valid body do not cross, so holders of one shell nest, and an inner one's box is
/// inside an outer one's). Two with one box cannot be told apart: [`nesting`].
fn innermost(held: &[Placed]) -> Result<Option<ShellId>, BooleanError> {
    let volume = |p: &Placed| {
        let s = p.bbox.size();
        s.x * s.y * s.z
    };
    let mut best: Option<&Placed> = None;
    let mut tie = false;
    for h in held {
        match best {
            None => best = Some(h),
            Some(b) => match volume(h).total_cmp(&volume(b)) {
                std::cmp::Ordering::Less => {
                    best = Some(h);
                    tie = false;
                }
                std::cmp::Ordering::Equal => tie = true,
                std::cmp::Ordering::Greater => {}
            },
        }
    }
    if tie {
        return Err(nesting());
    }
    Ok(best.map(|b| b.shell))
}

/// The point-in-shell tests run so far: a body per holder shell, its one shell's enclosed
/// side solid.
#[derive(Default)]
struct Tests {
    bodies: BTreeMap<ShellId, (Brep, RegionId)>,
}

impl Tests {
    /// The shells of `cands` that hold `p`: a point inside a face of `p` is inside them.
    #[allow(clippy::too_many_arguments)]
    fn holding(
        &mut self,
        draft: &Draft,
        body: &Brep,
        p: &Placed,
        cands: &[Placed],
        (doc, proofs): (Document, Proofs),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Placed>, BooleanError> {
        let (face, _) = body
            .shell(p.shell)
            .and_then(|s| s.faces().next())
            .ok_or_else(defect)?;
        let view = draft.face(face.id()).ok_or_else(defect)?;
        let q: Point3 = view.surface().point(view.inner_uv().ok_or_else(defect)?);
        let mut held = Vec::new();
        for c in cands {
            stop.check()?;
            if let Entry::Vacant(v) = self.bodies.entry(c.shell) {
                v.insert(shell_body(draft, c.shell, doc)?);
            }
            let (b, solid) = self.bodies.get(&c.shell).ok_or_else(defect)?;
            match classify_point_under(b, q, proofs, budget, stop).map_err(bodyq)? {
                PointClass::In(r) if r == *solid => held.push(c.clone()),
                PointClass::In(_) => {}
                _ => return Err(nesting()),
            }
        }
        Ok(held)
    }
}

/// A body of `draft`'s shell `p` alone, with the side it encloses solid, and that region.
fn shell_body(draft: &Draft, p: ShellId, doc: Document) -> Result<(Brep, RegionId), BooleanError> {
    let mut d = draft.clone();
    let solid = d.add_region(true).map_err(|_| defect())?;
    let out = d
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(|_| defect())?;
    d.shell_mut(p).ok_or_else(defect)?.region = solid;
    let faces: Vec<_> = d.faces().map(|f| (f.id(), f.record().sides)).collect();
    for (f, sides) in faces {
        match sides {
            // A lamina inside it: no part of what it encloses.
            [a, b] if a == p && b == p => {
                d.remove_face(f);
            }
            [a, b] if a == p || b == p => {
                d.face_mut(f).ok_or_else(defect)?.sides =
                    sides.map(|s| if s == p { p } else { out });
            }
            _ => {
                d.remove_face(f);
            }
        }
    }
    let loose: Vec<EdgeId> = d
        .edges()
        .filter(|e| e.fins().len() == 0)
        .map(scx_brep::Edge::id)
        .collect();
    for e in loose {
        d.remove_edge(e);
    }
    let shells: Vec<ShellId> = d
        .shells()
        .map(scx_brep::Shell::id)
        .filter(|&s| s != p && s != out)
        .collect();
    for s in shells {
        d.remove_shell(s);
    }
    let mut used: BTreeSet<VertexId> = BTreeSet::new();
    for e in d.edges() {
        used.extend(e.ends());
    }
    for s in d.shells() {
        used.extend(s.record().lone_vertices.iter().copied());
    }
    let gone: Vec<VertexId> = d
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !used.contains(v))
        .collect();
    for v in gone {
        d.remove_vertex(v);
    }
    let regions: Vec<RegionId> = d
        .regions()
        .map(scx_brep::Region::id)
        .filter(|&r| r != RegionId::OUTSIDE && r != solid)
        .collect();
    for r in regions {
        d.remove_region(r);
    }
    let (b, _) = d.finish(&doc).map_err(|_| defect())?;
    Ok((b, solid))
}

/// A mass query's error, as the Boolean's: what scx-mass does not measure yet stays
/// `Unsupported` with its cause (a shell beside a traced edge whose volume sign the
/// enclosure cannot settle, 73 §27); a refusal or defect of a query the build asks of its
/// own result is the build's defect.
fn mass(e: MassError) -> BooleanError {
    match e {
        MassError::Exhausted { limit } => BooleanError::Exhausted { limit },
        MassError::Cancelled => BooleanError::Cancelled,
        MassError::Unsupported(cause) => BooleanError::Unsupported(BooleanUnsupported::Mass(cause)),
        _ => defect(),
    }
}

/// A point query's error, as the Boolean's.
fn bodyq(e: BodyqError) -> BooleanError {
    match e {
        BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
        BodyqError::Cancelled => BooleanError::Cancelled,
        _ => defect(),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_num::budget::Budget;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::Vec3;
    use scx_testkit::bodies::made::{block, torus};

    use super::{Extent2d, Scratch, Sign, Surface, reach};

    /// Research 98 (PF2329 S3): a face reaches past a plane by its own accuracy, and by an
    /// edge's record only at that edge. The unit block's top, its edge on y = 0 recorded
    /// 1e-3, against the plane y = 1 + 5e-4: the face lies below it (its far edge y = 1
    /// records nothing), where the whole rim's record (1e-3 on every edge) made it reach
    /// above too.
    #[test]
    fn a_face_reaches_past_a_plane_by_its_own_accuracy_not_its_edges_record() {
        let doc = Document::default();
        let frame = Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let top = made.faces.top;
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let edge = made
            .body
            .face(top)
            .unwrap()
            .uses()
            .find(|u| {
                let e = u.edge();
                let (p, q) = (e.start().point(), e.end().point());
                near(p.y, 0.0) && near(q.y, 0.0)
            })
            .expect("the top's edge on y = 0")
            .edge()
            .id();
        let mut d = made.body.edit();
        d.edge_mut(edge).expect("edge").accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let face = body.face(top).unwrap();
        let zone = body.resolution().zone().mm();
        let mut budget = Budget::unlimited();
        let got = reach(
            face,
            Vec3::new(0.0, 1.0, 0.0),
            1.0 + 5e-4,
            1e-9,
            zone,
            &mut budget,
        )
        .unwrap();
        assert_eq!(got, Some((false, true)));
        // At the recorded edge, its record counts: the plane y = -5e-4 is reached from both
        // sides.
        let got = reach(
            face,
            Vec3::new(0.0, 1.0, 0.0),
            -5e-4,
            1e-9,
            zone,
            &mut budget,
        )
        .unwrap();
        assert_eq!(got, Some((true, true)));
    }

    /// The solid torus R 6, r 2 with its face written as its exact NURBS image, in the same
    /// uv: its shells' signs, read off a certified extreme point (SD13), are the measured
    /// volume's (the solid's shell positive, the outside's negative). The net's tilted copy
    /// leaves no extreme on an axis passed through, and gives no answer.
    #[test]
    fn a_whole_nurbs_torus_is_signed_by_an_extreme_point() {
        let doc = Document::default();
        let net = |tilt: Vec3| {
            let frame = Frame::new(
                scx_num::vector3d::Point3::new(1.0, -2.0, 0.5),
                tilt,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let made = torus(&frame, Length::from_mm(6.0), Length::from_mm(2.0), &doc).unwrap();
            let mut d = made.body.edit();
            let ids: Vec<_> = made.body.faces().map(scx_brep::Face::id).collect();
            for id in ids {
                let f = d.face_mut(id).unwrap();
                let Surface::Torus(t) = &f.surface else {
                    continue;
                };
                let dom = f.surface.domain();
                let span = |p: &scx_num::domain::ParamDomain| match *p {
                    scx_num::domain::ParamDomain::Periodic { period, base, .. } => {
                        (base, base + period)
                    }
                    scx_num::domain::ParamDomain::Bounded(e) => (e.min(), e.max()),
                    _ => unreachable!(),
                };
                let ((u0, u1), (v0, v1)) = (span(&dom.u), span(&dom.v));
                let over = Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
                f.surface = Surface::Nurbs(Arc::new(t.to_nurbs(&over).unwrap()));
            }
            d.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let body = net(Vec3::new(0.0, 0.0, 1.0));
        let mut budget = Budget::unlimited();
        let mut signs = Vec::new();
        for sh in body.shells() {
            let got = super::extreme::extreme(&body, sh.id(), &mut budget).unwrap();
            let want = scx_mass::volume_sign(
                &body,
                sh.id(),
                &mut Scratch::new(),
                &mut budget,
                &scx_num::budget::Stop::new(),
            )
            .unwrap();
            assert_eq!(got, Some(want), "{:?}", sh.id());
            signs.push(want);
        }
        signs.sort_by_key(|s| matches!(s, Sign::Negative));
        assert_eq!(signs, [Sign::Positive, Sign::Negative]);
        // Tilted off every axis: no control point passed through is highest along one.
        let body = net(Vec3::new(0.3, 0.4, 1.0));
        for sh in body.shells() {
            assert_eq!(
                super::extreme::extreme(&body, sh.id(), &mut budget).unwrap(),
                None
            );
        }
    }
}
