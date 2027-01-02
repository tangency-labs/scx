// Written for solidcorex.
//! The entity plan of a body: its shells and their faces as entity ids, read from the exchange
//! without building geometry. SP2 to SP4 fill each face with its surface, loops and edges.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_p21::error::EntityCause;
use scx_p21::exchange::InIdOrder;
use scx_p21::product::{BodyKind, body_kind, body_of};
use scx_p21::{Exchange, Instance, P21Error, Param};

use crate::build::few_enough_uses;
use crate::complete::is_new;
use crate::{ClosedModels, ImportedBody, SolidOrSheet};

/// What a shell is to its body.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShellRole {
    /// The outer shell of a solid: of one of its lumps where a solid has several.
    Outer,
    /// A void of a solid (`BREP_WITH_VOIDS`).
    Void,
    /// A sheet's shell: no material on either side of its faces.
    Sheet,
    /// A shell of a surface model (`SHELL_BASED_SURFACE_MODEL`), or a shell the file lists
    /// in no body, whatever the file names it: an outer shell bounding material of its own
    /// (a lump) where every edge its faces use has two uses or more, else a sheet's, decided
    /// where the body is assembled, from those uses (rows PF3605 and PF3606; the pin's
    /// `Assembly::closed` over `Kind::Model`). Shells that stay open and share edges are one
    /// shell there. The assembly makes the shells that do not
    /// close [`ShellRole::Sheet`] and keeps this role on those that do. One that faces inward
    /// in another is that one's hollow, told where the body is finished
    /// ([`Note::ClosedShellWithin`](crate::Note::ClosedShellWithin)).
    Model,
    /// A shell of a surface model read as the surface it is ([`ClosedModels::Surfaces`], and
    /// any of a `FACE_BASED_SURFACE_MODEL`, whose faces bound nothing), or a shell on its own in
    /// a file that ends early ([`Exchange::ends_early`]):
    /// where its edges close, it bounds a region that holds no material; the assembly makes
    /// one that does not close [`ShellRole::Sheet`].
    ///
    /// [`ClosedModels::Surfaces`]: crate::ClosedModels::Surfaces
    Surface,
}

/// One face of a shell.
#[derive(Clone, Debug, PartialEq)]
pub struct FacePlan {
    /// The `ADVANCED_FACE`, `FACE_SURFACE` or `FACE` of polygons (the face an `ORIENTED_FACE` in
    /// the shell wraps); what the shell lists itself where that does not read ([`Self::reads`]).
    pub entity: u64,
    /// Whether the face's own records read. What a shell lists may not be in the file, or be no
    /// face, or a face without a surface, a sense or a list of bounds. Such a face is planned by
    /// its number alone, the attributes below being those of no face (0, empty, `false`): the
    /// build refuses the body at it, or leaves it out of a body kept as surfaces, with what is
    /// wrong.
    pub reads: bool,
    /// Its surface entity. A `FACE` of polygons (`POLY_LOOP`s) has none: it lies on the plane
    /// they span, and this is the face itself.
    pub surface: u64,
    /// The surface's entity type, as the file names it (the finite pending list of 04 is made
    /// of these); empty where the file has no such entity.
    pub surface_kind: String,
    /// The face's `same_sense`: whether its normal is the surface's.
    pub same_sense: bool,
    /// How many bounds (loops) it lists.
    pub bounds: usize,
    /// Whether an `ORIENTED_FACE` listing it reverses it (ISO 10303-42: its normal and
    /// each of its bounds turned).
    pub reversed: bool,
    /// Its place among the faces its solid or surface model lists, from 0: the shells in their
    /// order, a face listed again counted again, one that does not read too
    /// ([`Numbering::File`](crate::Numbering::File)).
    pub place: usize,
}

/// One shell of a body.
#[derive(Clone, Debug, PartialEq)]
pub struct ShellPlan {
    /// The `CLOSED_SHELL` or `OPEN_SHELL` (the shell an oriented shell wraps); for a face
    /// read on its own ([`Unlisted::Face`]), the face; for the faces of a
    /// `FACE_BASED_SURFACE_MODEL`, all its sets in one, the model.
    pub entity: u64,
    /// Its role in the body.
    pub role: ShellRole,
    /// Whether the file calls the shell closed (a `CLOSED_SHELL`). Only which of a surface
    /// model's shells are bodies of their own follows it ([`ShellRole::Model`]); whether the
    /// shell closes is read from its edges' uses.
    pub closed: bool,
    /// Whether an `ORIENTED_*_SHELL` reverses it.
    pub reversed: bool,
    /// Its faces, in the file's order.
    pub faces: Vec<FacePlan>,
    /// Its place among the shells its surface model lists, from 0. Those of a solid are all of its
    /// one body, and those of a `FACE_BASED_SURFACE_MODEL` one shell: 0.
    pub place: usize,
}

pub(crate) type Result<T> = core::result::Result<T, P21Error>;

/// What the build reads a face bound's loop as, with that record's parameters.
#[derive(Clone, Copy)]
pub(crate) enum Loop<'a> {
    /// A `VERTEX_LOOP`.
    Vertex(&'a [Param]),
    /// A `POLY_LOOP`.
    Poly(&'a [Param]),
    /// An `EDGE_LOOP`.
    Edge(&'a [Param]),
}

impl<'a> Loop<'a> {
    /// `e` as a loop: of an instance with the records of more than one kind of loop, the first
    /// of the kinds above. `None` where it is no loop.
    pub(crate) fn of(e: &'a Instance) -> Option<Self> {
        e.record("VERTEX_LOOP")
            .map(Self::Vertex)
            .or_else(|| e.record("POLY_LOOP").map(Self::Poly))
            .or_else(|| e.record("EDGE_LOOP").map(Self::Edge))
    }
}

pub(crate) fn fail(id: u64, cause: EntityCause) -> P21Error {
    P21Error::entity(id, cause)
}

pub(crate) fn get(ex: &Exchange, id: u64) -> Result<&Instance> {
    ex.get(id).ok_or_else(|| fail(id, EntityCause::Missing))
}

/// The most bytes of an entity's name that a refusal holds: more than any name of the standard
/// has. A name in a file has no limit, and one instance may be at fault for any number of others.
pub(crate) const NAME_HELD: usize = 128;

pub(crate) fn wrong(e: &Instance, id: u64, expected: &'static str) -> P21Error {
    let name = e.name();
    // a long name is cut before it is copied
    let found = if name.len() > NAME_HELD {
        let mut cut: String = name.chars().take(NAME_HELD / 4).collect();
        cut.push_str("...");
        cut
    } else {
        name.to_owned()
    };
    fail(id, EntityCause::WrongType { expected, found })
}

pub(crate) fn param<'a>(
    id: u64,
    p: &'a [Param],
    index: usize,
    expected: &'static str,
) -> Result<&'a Param> {
    p.get(index)
        .ok_or_else(|| fail(id, EntityCause::BadParam { index, expected }))
}

pub(crate) fn reference(id: u64, p: &[Param], index: usize) -> Result<u64> {
    param(id, p, index, "an entity reference")?
        .as_ref_id()
        .ok_or_else(|| {
            fail(
                id,
                EntityCause::BadParam {
                    index,
                    expected: "an entity reference",
                },
            )
        })
}

/// The references of the list at `index` of the attributes `p` of `#id`.
pub(crate) fn refs(id: u64, p: &[Param], index: usize) -> Result<Vec<u64>> {
    refs_while(id, p, index, || Ok(()))
}

/// How many references of a list are read at a time.
pub(crate) const REFS_AT_ONCE: usize = 1_024;

/// [`refs`], which ends with what `each` gives where that is an error: asked before every
/// [`REFS_AT_ONCE`] of them are read.
pub(crate) fn refs_while<E: From<P21Error>>(
    id: u64,
    p: &[Param],
    index: usize,
    mut each: impl FnMut() -> core::result::Result<(), E>,
) -> core::result::Result<Vec<u64>, E> {
    let list = param(id, p, index, "a list of entity references")?
        .as_list()
        .ok_or_else(|| {
            fail(
                id,
                EntityCause::BadParam {
                    index,
                    expected: "a list of entity references",
                },
            )
        })?;
    let mut out = Vec::with_capacity(list.len());
    for some in list.chunks(REFS_AT_ONCE) {
        each()?;
        for x in some {
            out.push(x.as_ref_id().ok_or_else(|| {
                fail(
                    id,
                    EntityCause::BadParam {
                        index,
                        expected: "a list of entity references",
                    },
                )
            })?);
        }
    }
    Ok(out)
}

/// Gives `on` each reference of the list at `index` of the attributes `p` of `#id`, in turn, none
/// of them kept: what `on` gives ends the walk.
pub(crate) fn each_ref<E: From<P21Error>>(
    id: u64,
    p: &[Param],
    index: usize,
    mut on: impl FnMut(u64) -> core::result::Result<(), E>,
) -> core::result::Result<(), E> {
    let expected = "a list of entity references";
    let bad = || fail(id, EntityCause::BadParam { index, expected });
    let list = param(id, p, index, expected)?.as_list().ok_or_else(bad)?;
    for x in list {
        on(x.as_ref_id().ok_or_else(bad)?)?;
    }
    Ok(())
}

/// Parameter `index` of `#id` as a boolean.
pub(crate) fn boolean(id: u64, p: &[Param], index: usize) -> Result<bool> {
    param(id, p, index, "a boolean")?.as_bool().ok_or_else(|| {
        fail(
            id,
            EntityCause::BadParam {
                index,
                expected: "a boolean",
            },
        )
    })
}

/// What a listed face that does not read costs.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Costs {
    /// Itself: it is planned as one that does not read ([`FacePlan::reads`]).
    Itself,
    /// The body, which ends at it: an operand of a solid is used whole or not at all.
    Body,
}

/// The faces of one body that were read and do not read, by their own numbers, each with why: any
/// number of `ORIENTED_FACE`s may wrap one, and a shell may list it any number of times. A list of
/// bounds with a fault at its end is walked once for all of them.
#[derive(Default)]
pub(crate) struct Faults(BTreeMap<u64, P21Error>);

impl Faults {
    /// [`plain_face`], once for each that does not read.
    fn face(&mut self, ex: &Exchange, id: u64, each: Each<'_>) -> Result<FacePlan> {
        if let Some(why) = self.0.get(&id) {
            return Err(why.clone());
        }
        let read = plain_face(ex, id, each);
        // What `each` gives is not of the face.
        if let Err(why) = &read
            && why.kind() == ErrorKind::Refused
        {
            self.0.insert(id, why.clone());
        }
        read
    }

    /// Why the face `plan` does not read ([`FacePlan::reads`]); nothing where it does. The plan
    /// holds no cause, so it is read again for that, `each` asked before.
    ///
    /// # Errors
    ///
    /// The face's fault, or what `each` gives.
    pub(crate) fn why(&mut self, ex: &Exchange, plan: &FacePlan, each: Each<'_>) -> Result<()> {
        if plan.reads {
            return Ok(());
        }
        each()?;
        let read = face(ex, plan.entity, self, each);
        read.map(|_| ()).map_err(|x| x.within(plan.entity))
    }
}

/// The plan of what a shell lists as `#id`: its [`face`], or one that does not read. That is this
/// face's fault, and the body's others do not need it (row PF12200), but where it `costs` the body.
///
/// # Errors
///
/// What `each` gives, which is of the read and not of the face; and the face's, for
/// [`Costs::Body`].
fn listed_face(
    ex: &Exchange,
    id: u64,
    (costs, faults): (Costs, &mut Faults),
    each: Each<'_>,
) -> Result<FacePlan> {
    match face(ex, id, faults, each) {
        Err(e) if costs == Costs::Itself && e.kind() == ErrorKind::Refused => Ok(FacePlan {
            entity: id,
            reads: false,
            surface: 0,
            surface_kind: String::new(),
            same_sense: false,
            bounds: 0,
            reversed: false,
            place: 0,
        }),
        read => read.map_err(|x| x.within(id)),
    }
}

/// A face's plan: an `ADVANCED_FACE`, a `FACE_SURFACE` or a `FACE` of polygons, or an
/// `ORIENTED_FACE` of one.
fn face(ex: &Exchange, id: u64, faults: &mut Faults, each: Each<'_>) -> Result<FacePlan> {
    let e = get(ex, id)?;
    if let Some(p) = e.record("ORIENTED_FACE") {
        // (name, bounds (derived, `*`), face_element, orientation). One level only: the
        // standard forbids an oriented face of an oriented face (WR1), and this keeps a
        // cycle of them from recursing.
        let inner = reference(id, p, 2)?;
        let orientation = boolean(id, p, 3)?;
        let mut f = faults.face(ex, inner, each).map_err(|x| x.within(id))?;
        f.reversed ^= !orientation;
        return Ok(f);
    }
    faults.face(ex, id, each)
}

/// The attributes of a face with a surface, which the build makes a face of: an `ADVANCED_FACE`
/// or `FACE_SURFACE`. Also those of a [`flat`] `FACE`, which gives its plane by its corners.
fn face_params<'a>(
    e: &'a Instance,
    all: impl Fn(u64) -> Option<&'a Instance>,
) -> Option<&'a [Param]> {
    e.record("ADVANCED_FACE")
        .or_else(|| e.record("FACE_SURFACE"))
        .or_else(|| flat(e, all))
}

/// Whether the build makes a face of `e`: one with a surface, or a [`flat`] one.
pub(crate) fn is_face(ex: &Exchange, e: &Instance) -> bool {
    face_params(e, |i| ex.get(i)).is_some()
}

/// The attributes of a `FACE` of polygons: it names no surface, and none is missing, as a
/// `POLY_LOOP` lies in a plane (ISO 10303-42), so its corners say which. Decided by its first
/// bound; the build refuses one with a bound of another kind beside it. `None` for any other
/// face: one with a surface, or a `FACE` whose edges leave the surface open.
pub(crate) fn flat<'a>(
    e: &'a Instance,
    all: impl Fn(u64) -> Option<&'a Instance>,
) -> Option<&'a [Param]> {
    let p = e.record("FACE").filter(|_| !e.is_complex())?;
    let b = all(p.get(1)?.as_list()?.first()?.as_ref_id()?)?;
    let bound = b
        .record("FACE_OUTER_BOUND")
        .or_else(|| b.record("FACE_BOUND"))?;
    let l = all(bound.get(1)?.as_ref_id()?)?;
    matches!(Loop::of(l), Some(Loop::Poly(_))).then_some(p)
}

/// Whether the face `plan` plans is a [`flat`] `FACE`, which is its own surface
/// ([`FacePlan::surface`]). A face with a surface that names itself as that surface is none: its
/// surface does not read.
pub(crate) fn is_own_plane(ex: &Exchange, plan: &FacePlan) -> bool {
    plan.surface == plan.entity
        && (ex.get(plan.entity)).is_some_and(|e| flat(e, |i| ex.get(i)).is_some())
}

/// The face the build makes of `e`, `#id`, by the id it lists it under ([`FacePlan::entity`]): its
/// own, or the face an `ORIENTED_FACE` wraps. As [`face`] reads them, one level only.
pub(crate) fn face_entity(all: &InIdOrder<'_>, id: u64, e: &Instance) -> Option<u64> {
    // A complex instance has the two attributes of its own in its record, after no others.
    let wraps = if e.is_complex() { 0 } else { 2 };
    let id = match e.record("ORIENTED_FACE") {
        Some(p) => p.get(wraps)?.as_ref_id()?,
        None => id,
    };
    face_params(all.get(id)?, |i| all.get(i)).map(|_| id)
}

/// The edge the build makes of `e`, `#id`, by the id it lists it under: an `EDGE_CURVE`'s own, or
/// that of the one an `ORIENTED_EDGE` or `SEAM_EDGE` wraps.
pub(crate) fn edge_entity(all: &InIdOrder<'_>, id: u64, e: &Instance) -> Option<u64> {
    let wrapped = e.record("ORIENTED_EDGE").or_else(|| e.record("SEAM_EDGE"));
    let wraps = if e.is_complex() { 0 } else { 3 };
    let id = match wrapped {
        Some(p) => p.get(wraps)?.as_ref_id()?,
        None => id,
    };
    all.get(id)?.has("EDGE_CURVE").then_some(id)
}

/// An `ADVANCED_FACE`, a `FACE_SURFACE` or a `FACE` of polygons.
fn plain_face(ex: &Exchange, id: u64, each: Each<'_>) -> Result<FacePlan> {
    let e = get(ex, id)?;
    let p = face_params(e, |i| ex.get(i)).ok_or_else(|| wrong(e, id, "a face with a surface"))?;
    let bounds = refs_while(id, p, 1, each)?.len();
    if flat(e, |i| ex.get(i)).is_some() {
        return Ok(FacePlan {
            entity: id,
            reads: true,
            surface: id,
            surface_kind: e.name().to_owned(),
            same_sense: true,
            bounds,
            reversed: false,
            place: 0,
        });
    }
    let surface = reference(id, p, 2)?;
    let same_sense = param(id, p, 3, "a boolean")?.as_bool().ok_or_else(|| {
        fail(
            id,
            EntityCause::BadParam {
                index: 3,
                expected: "a boolean",
            },
        )
    })?;
    // A surface that is not in the file is the fault of this face, which its build names. The
    // body's other faces do not need it (row PF12146).
    let surface_kind = ex
        .get(surface)
        .map_or_else(String::new, |s| s.name().to_owned());
    Ok(FacePlan {
        entity: id,
        reads: true,
        surface,
        surface_kind,
        same_sense,
        bounds,
        reversed: false,
        place: 0,
    })
}

/// Asked before each face of a shell is read, and in every list ([`refs_while`]); what it gives ends
/// the read.
type Each<'a> = &'a mut dyn FnMut() -> Result<()>;

/// A shell's plan: `CLOSED_SHELL`, `OPEN_SHELL`, or an `ORIENTED_*_SHELL` of one.
fn shell(
    ex: &Exchange,
    id: u64,
    role: ShellRole,
    costs: Costs,
    each: Each<'_>,
) -> Result<ShellPlan> {
    let e = get(ex, id)?;
    if let Some(p) = e
        .record("ORIENTED_CLOSED_SHELL")
        .or_else(|| e.record("ORIENTED_OPEN_SHELL"))
    {
        let inner = reference(id, p, 2)?;
        let same = param(id, p, 3, "a boolean")?.as_bool().ok_or_else(|| {
            fail(
                id,
                EntityCause::BadParam {
                    index: 3,
                    expected: "a boolean",
                },
            )
        })?;
        // One level only: an oriented shell of an oriented shell is not a shell, and this
        // keeps a cycle of them from recursing.
        let mut s = plain(ex, inner, role, costs, each).map_err(|x| x.within(id))?;
        s.reversed ^= !same;
        return Ok(s);
    }
    plain(ex, id, role, costs, each)
}

/// Refuses `e`, `#id`, a body by its shells written as several types that are not one body: the plan
/// is made of one kind, so what the other types list would be lost. A `BREP_WITH_VOIDS` and a
/// `FACETED_BREP` are both a `MANIFOLD_SOLID_BREP`, so these three stand together. No other two
/// types of a body do, and none stands twice.
fn one_body(e: &Instance, id: u64) -> Result<()> {
    let by_shells = body_of(e).filter(|k| e.is_complex() && !k.is_constructed());
    let Some(kind) = by_shells else {
        return Ok(());
    };
    let is_solid = |k: BodyKind| {
        matches!(
            k,
            BodyKind::ManifoldSolidBrep | BodyKind::BrepWithVoids | BodyKind::FacetedBrep
        )
    };
    let mut met = Vec::new();
    for of in e.records().iter().filter_map(|r| body_kind(&r.name)) {
        if of != kind && !(is_solid(of) && is_solid(kind)) {
            return Err(wrong(e, id, "a body of one kind"));
        }
        if met.contains(&of) {
            return Err(wrong(e, id, "a body with each of its types once"));
        }
        met.push(of);
    }
    if lists_another(e, id, kind) {
        return Err(wrong(e, id, "a body whose types list the same shells"));
    }
    Ok(())
}

/// Whether a type of the body `e`, `#id`, of `kind`, names a shell where its plan does not look: the
/// plan takes each type's shells from that type's own attribute ([`own`]), so another outer shell
/// than that of the solid, or a second list, would be lost. One that lacks an attribute is left to
/// the plan, which refuses it.
fn lists_another(e: &Instance, id: u64, kind: BodyKind) -> bool {
    let taken: &[(&str, usize)] = match kind {
        BodyKind::BrepWithVoids => &[("MANIFOLD_SOLID_BREP", 1), ("BREP_WITH_VOIDS", 2)],
        BodyKind::ShellBasedSurfaceModel => &[("SHELL_BASED_SURFACE_MODEL", 1)],
        BodyKind::FaceBasedSurfaceModel => &[("FACE_BASED_SURFACE_MODEL", 1)],
        _ => &[("MANIFOLD_SOLID_BREP", 1)],
    };
    let mut at: Vec<&Param> = Vec::with_capacity(taken.len());
    for &(name, inherited) in taken {
        let Some(p) = own(e, id, name, inherited).ok().and_then(|(p, i)| p.get(i)) else {
            return false;
        };
        at.push(p);
    }
    let outer = at.first().and_then(|p| p.as_ref_id());
    let of_bodies = e.records().iter().filter(|r| body_kind(&r.name).is_some());
    of_bodies.flat_map(|r| r.params.iter()).any(|p| {
        !at.iter().any(|t| core::ptr::eq(*t, p))
            && match p {
                Param::List(l) => l.iter().any(|x| x.as_ref_id().is_some()),
                p => p.as_ref_id().is_some_and(|shell| Some(shell) != outer),
            }
    })
}

/// The shells that the body `e`, `#id`, lists, each without the `ORIENTED_*_SHELL` that turns it, and
/// the list of its faces: what a plan of the body holds, told before there is one. A body whose types
/// are not one is refused first ([`one_body`]).
pub(crate) fn listed<'a>(ex: &'a Exchange, id: u64, e: &'a Instance) -> Result<Listed<'a>> {
    one_body(e, id)?;
    if !e.is_complex() {
        return Ok(listed_by_first(ex, e));
    }
    // What each of its types that lists shells has.
    let lists = e.records().iter().filter(|r| body_kind(&r.name).is_some());
    Ok(faces_of(ex, lists.flat_map(|r| r.params.iter())))
}

/// [`listed`] of the first record of `e` alone, which has the name before all that it lists.
pub(crate) fn listed_by_first<'a>(ex: &'a Exchange, e: &'a Instance) -> Listed<'a> {
    faces_of(ex, e.params().iter().skip(1))
}

/// Shells, each with the list of its faces.
type Listed<'a> = Box<dyn Iterator<Item = (u64, &'a [Param])> + 'a>;

/// The shells that `lists` name, or have in a list.
fn faces_of<'a>(ex: &'a Exchange, lists: impl Iterator<Item = &'a Param> + 'a) -> Listed<'a> {
    let of = lists.flat_map(|p| match p {
        Param::List(l) => l.as_slice(),
        p => core::slice::from_ref(p),
    });
    Box::new(of.filter_map(Param::as_ref_id).map(|shell| {
        let inner = |e: &Instance| {
            let turned = ["ORIENTED_CLOSED_SHELL", "ORIENTED_OPEN_SHELL"];
            turned.iter().find_map(|n| e.record(n)?.get(2)?.as_ref_id())
        };
        let shell = ex.get(shell).and_then(inner).unwrap_or(shell);
        let faces = ex.get(shell).and_then(|e| {
            let p = e.record("CLOSED_SHELL").or_else(|| e.record("OPEN_SHELL"));
            p?.get(1)?.as_list()
        });
        (shell, faces.unwrap_or_default())
    }))
}

/// The face that a shell lists as `id`, without the `ORIENTED_FACE` that turns it, and how many bounds
/// it has: all of them are read for its plan ([`face`]).
pub(crate) fn bounds_listed(ex: &Exchange, id: u64) -> Option<(u64, usize)> {
    let e = ex.get(id)?;
    let id = match e.record("ORIENTED_FACE") {
        Some(p) => p.get(2)?.as_ref_id()?,
        None => id,
    };
    let bounds = face_params(ex.get(id)?, |i| ex.get(i))?.get(1)?.as_list()?;
    Some((id, bounds.len()))
}

/// A `CLOSED_SHELL` or `OPEN_SHELL`, or the `CONNECTED_FACE_SET` they are kinds of.
fn plain(
    ex: &Exchange,
    id: u64,
    role: ShellRole,
    costs: Costs,
    each: Each<'_>,
) -> Result<ShellPlan> {
    let e = get(ex, id)?;
    let (p, closed) = if let Some(p) = e.record("CLOSED_SHELL") {
        (p, true)
    } else if let Some(p) = e.record("OPEN_SHELL") {
        (p, false)
    } else if role == ShellRole::Surface
        && let Some(p) = e.record("CONNECTED_FACE_SET")
    {
        (p, false)
    } else {
        return Err(wrong(e, id, "a shell"));
    };
    let ids = refs_while(id, p, 1, &mut *each)?;
    let mut faults = Faults::default();
    let faces = ids
        .into_iter()
        .map(|f| {
            each()?;
            listed_face(ex, f, (costs, &mut faults), each).map_err(|x| x.within(id))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(ShellPlan {
        entity: id,
        role,
        closed,
        reversed: false,
        faces,
        place: 0,
    })
}

/// A body's kind and shells. A `FACETED_BREP` is a manifold solid whose faces are planar
/// polygons (`POLY_LOOP` bounds, ISO 10303-42), read as one (the pin's `item_shells`). A
/// solid's shells are read whatever the file names them, `CLOSED_SHELL` or `OPEN_SHELL`: the
/// build decides from the edges' uses whether they close (the pin's `Assembly::finish`, row
/// PF3605), and a solid whose shell does not close is refused there.
pub(crate) fn body(
    ex: &Exchange,
    id: u64,
    kind: BodyKind,
    closed_models: ClosedModels,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    let whole = &mut || Ok(());
    body_at(ex, id, (kind, closed_models), Costs::Itself, whole)
}

/// [`body`] of an operand, which ends at a face that does not read, and with what `each` gives
/// before a face or in a list where that is an error.
pub(crate) fn body_while(
    ex: &Exchange,
    id: u64,
    kind: BodyKind,
    closed_models: ClosedModels,
    each: Each<'_>,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    body_at(ex, id, (kind, closed_models), Costs::Body, each)
}

/// Whether `e` is a body by its shells of several types that has the attributes of each in the
/// record of that type. A simple one has them all in one, and so has one whose first record has more
/// than its own, which was always read by that.
pub(crate) fn is_apart(e: &Instance) -> bool {
    let whole = body_kind(e.name()).is_some() && e.params().len() > 1;
    e.is_complex() && !whole && body_of(e).is_some_and(|k| !k.is_constructed())
}

/// Where the own attributes of `e`'s type `name` are: its parameters, and which is the first of them.
/// They come after the `inherited` ones, or alone in the record of that type where `e` is of several
/// ([`is_apart`]). A record of that type without any does not hide those of a first one that has
/// them all.
pub(crate) fn own<'a>(
    e: &'a Instance,
    id: u64,
    name: &'static str,
    inherited: usize,
) -> Result<(&'a [Param], usize)> {
    match e.record(name) {
        Some(p) if e.is_complex() && !p.is_empty() => {
            Ok((p, if p.len() > inherited { inherited } else { 0 }))
        }
        _ if is_apart(e) => Err(wrong(e, id, name)),
        _ => Ok((e.params(), inherited)),
    }
}

/// [`body`]'s shells, which end with what `each` gives.
#[cfg(test)]
pub(crate) fn body_sparing(
    ex: &Exchange,
    id: u64,
    kind: BodyKind,
    each: Each<'_>,
) -> Result<Vec<ShellPlan>> {
    body_at(ex, id, (kind, ClosedModels::Solids), Costs::Itself, each).map(|read| read.1)
}

fn body_at(
    ex: &Exchange,
    id: u64,
    (kind, closed_models): (BodyKind, ClosedModels),
    costs: Costs,
    each: Each<'_>,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    one_body(get(ex, id)?, id)?;
    by_kind(ex, id, (kind, closed_models), own, costs, each)
}

/// How many bodies 0.8.0 made of `#id`, which is refused now: it read one of several types by the
/// first, where that has all the attributes, whatever the others list.
pub(crate) fn once_read(ex: &Exchange, id: u64, closed_models: ClosedModels) -> usize {
    let several = |e: &&Instance| e.is_complex() && !is_apart(e);
    let first = ex.get(id).filter(several).and_then(|e| body_kind(e.name()));
    let read = first.and_then(|kind| {
        let of = (kind, closed_models);
        by_kind(ex, id, of, OF_FIRST, Costs::Itself, &mut || Ok(())).ok()
    });
    read.map_or(0, |plan| pieces(plan).len())
}

/// [`body_while`] of the first type of `#id`, `kind`, whatever else it is, as 0.8.0 read it.
pub(crate) fn first_while(
    ex: &Exchange,
    id: u64,
    kind: BodyKind,
    closed_models: ClosedModels,
    each: Each<'_>,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    let of = (kind, closed_models);
    by_kind(ex, id, of, OF_FIRST, Costs::Body, each)
}

/// As if the first record had the attributes of every type.
const OF_FIRST: Own = |e, _, _, inherited| Ok((e.params(), inherited));

/// Where a type's own attributes are: [`own`], or as if the first record had them all.
type Own = for<'a> fn(&'a Instance, u64, &'static str, usize) -> Result<(&'a [Param], usize)>;

/// [`body_at`] by `kind`, whatever else `#id` is, its attributes where `own` says.
fn by_kind(
    ex: &Exchange,
    id: u64,
    (kind, closed_models): (BodyKind, ClosedModels),
    own: Own,
    costs: Costs,
    each: Each<'_>,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    let e = get(ex, id)?;
    let (kind, mut shells) = match kind {
        BodyKind::ManifoldSolidBrep | BodyKind::FacetedBrep | BodyKind::BrepWithVoids => {
            let (p, at) = own(e, id, "MANIFOLD_SOLID_BREP", 1)?;
            let outer = shell(ex, reference(id, p, at)?, ShellRole::Outer, costs, each);
            let mut shells = vec![outer.map_err(|x| x.within(id))?];
            if kind == BodyKind::BrepWithVoids {
                let (p, at) = own(e, id, "BREP_WITH_VOIDS", 2)?;
                for v in refs_while(id, p, at, &mut *each)? {
                    shells.push(
                        shell(ex, v, ShellRole::Void, costs, each).map_err(|x| x.within(id))?,
                    );
                }
            }
            (SolidOrSheet::Solid, shells)
        }
        BodyKind::ShellBasedSurfaceModel => {
            let (p, at) = own(e, id, "SHELL_BASED_SURFACE_MODEL", 1)?;
            let mut shells = refs_while(id, p, at, &mut *each)?
                .into_iter()
                .map(|s| shell(ex, s, ShellRole::Model, costs, each).map_err(|x| x.within(id)))
                .collect::<Result<Vec<_>>>()?;
            // Several open shells may close together ([`crate::build`]'s `together`).
            let as_surface = shells.iter().all(|s| s.closed)
                || (shells.len() > 1 && shells.iter().all(|s| !s.closed));
            if closed_models == ClosedModels::Surfaces && as_surface {
                for s in &mut shells {
                    s.role = ShellRole::Surface;
                }
            }
            for (place, s) in shells.iter_mut().enumerate() {
                s.place = place;
            }
            (SolidOrSheet::Sheet, shells)
        }
        BodyKind::FaceBasedSurfaceModel => {
            // Its sets may meet along edges, as the faces of one do, so all are one shell, a set
            // turned by its orientation turned face by face.
            let mut all = ShellPlan {
                entity: id,
                role: ShellRole::Surface,
                closed: false,
                reversed: false,
                faces: Vec::new(),
                place: 0,
            };
            let (p, at) = own(e, id, "FACE_BASED_SURFACE_MODEL", 1)?;
            for set in refs_while(id, p, at, &mut *each)? {
                let set =
                    shell(ex, set, ShellRole::Surface, costs, each).map_err(|x| x.within(id))?;
                all.faces.extend(set.faces.into_iter().map(|mut f| {
                    f.reversed ^= set.reversed;
                    f
                }));
            }
            (SolidOrSheet::Sheet, vec![all])
        }
        _ => return Err(wrong(e, id, "a body this crate reads")),
    };
    number_faces(&mut shells);
    Ok((kind, shells))
}

/// Gives each face of `shells`, all that a solid or surface model lists, its place in them.
fn number_faces(shells: &mut [ShellPlan]) {
    let faces = shells.iter_mut().flat_map(|s| &mut s.faces);
    for (place, f) in faces.enumerate() {
        f.place = place;
    }
}

/// The bodies a body's plan is read as, each one body: the plan itself, but for a surface
/// model with both `CLOSED_SHELL`s and `OPEN_SHELL`s (a part with a sheet beside a solid:
/// Poppy Humanoid's thighs, row PF3095) each closed shell is a body of its own and the open
/// shells another: one body of all of them where there is one, else each open shell a body of
/// its own (the pin's `items`, solidcore-step's topology). A model of open shells only, or of
/// closed shells only, stays one body: closed shells that touch come apart where they are built
/// ([`touching`]). The closed shells come first, in the file's order, then
/// the open ones. Every piece stays a surface model of [`ShellRole::Model`] shells: which of
/// them bound material is decided from their edges' uses where each is built (row PF3605: a
/// `CLOSED_SHELL` whose edges do not close is a sheet, as the pin reads it).
pub(crate) fn pieces(plan: (SolidOrSheet, Vec<ShellPlan>)) -> Vec<(SolidOrSheet, Vec<ShellPlan>)> {
    let (kind, shells) = plan;
    let model = kind == SolidOrSheet::Sheet && shells.iter().all(|s| s.role == ShellRole::Model);
    if !model || shells.iter().all(|s| s.closed) || !shells.iter().any(|s| s.closed) {
        return vec![(kind, shells)];
    }
    let (closed, open): (Vec<ShellPlan>, Vec<ShellPlan>) =
        shells.into_iter().partition(|s| s.closed);
    let closed = closed.into_iter().map(|s| (kind, vec![s]));
    let sheets: Vec<_> = if open.len() == 1 {
        vec![(kind, open)]
    } else {
        open.into_iter().map(|s| (kind, vec![s])).collect()
    };
    closed.chain(sheets).collect()
}

/// Whether `body` is several closed shells of one surface model: only such a one can be a body a
/// shell ([`touching`]).
pub(crate) fn closed_together(body: &ImportedBody) -> bool {
    let of_model = |s: &ShellPlan| s.closed && s.role == ShellRole::Model;
    body.kind == SolidOrSheet::Sheet && body.shells.len() > 1 && body.shells.iter().all(of_model)
}

/// Whether `body` is a surface model of closed shells only that are solids that touch (#3237): there
/// are two or more, each uses every one of its `EDGE_CURVE`s twice, so it closes without the others,
/// and the edges that two of them share tie all of them together. The plan has them as one body
/// still: only a build of all of them can tell a solid from a hollow ([`crate::build_bodies`]).
///
/// One body can't hold them as read: which two of an edge's four uses or more bound one solid is
/// not told by the edge, only by the shells. A shell that shares no edge may be the hollow of one
/// that does, which only a body of both can tell, so with one of those the model stays one body.
///
/// A shell with something in it that does not read need not close, as long as one that reads does:
/// an edge of it that does read ties it to the others, and it is refused on its own, not with them.
/// A model with a loop that is no `EDGE_LOOP` stays one body. So does one that lists the same faces
/// as two shells, which would be one solid twice, and one with so many uses that no body is made
/// of it ([`few_enough_uses`]), which is asked before the loops are walked. After a `stop` nothing
/// is built, and the answer is no.
pub(crate) fn touching(ex: &Exchange, body: &ImportedBody, stop: &Stop) -> bool {
    let shells = &body.shells;
    if !closed_together(body) {
        return false;
    }
    if !few_enough_uses(ex, shells.iter().flat_map(|s| &s.faces)) {
        return false;
    }
    let mut met: BTreeSet<BTreeSet<u64>> = BTreeSet::new();
    if !(shells.iter()).all(|s| met.insert(s.faces.iter().map(|f| f.entity).collect())) {
        return false;
    }
    // each edge's first shell, and the shells tied together
    let mut first: BTreeMap<u64, usize> = BTreeMap::new();
    let mut tied = Sets::default();
    let mut groups = shells.len();
    let mut closes = false;
    for (k, shell) in shells.iter().enumerate() {
        let mut uses: BTreeMap<u64, usize> = BTreeMap::new();
        let mut whole = true;
        for face in &shell.faces {
            if stop.is_set() {
                return false;
            }
            let Some(read) = edges_of(ex, face.entity, &mut uses) else {
                return false;
            };
            whole &= read;
        }
        if whole && (uses.is_empty() || uses.values().any(|&n| n != 2)) {
            return false;
        }
        closes |= whole;
        for e in uses.into_keys() {
            let other = *first.entry(e).or_insert(k);
            groups -= usize::from(tied.join(other, k));
        }
    }
    closes && groups == 1
}

/// Counts in `uses` each use of an `EDGE_CURVE` in the loops of the face `#id`, and gives whether
/// all of them read; `None` where a loop is a `VERTEX_LOOP` or a `POLY_LOOP`.
fn edges_of(ex: &Exchange, id: u64, uses: &mut BTreeMap<u64, usize>) -> Option<bool> {
    fn listed(p: &[Param]) -> Option<&[Param]> {
        p.get(1)?.as_list()
    }
    let at = |p: Option<&Param>| ex.get(p?.as_ref_id()?);
    let face = ex.get(id).and_then(|e| face_params(e, |i| ex.get(i)));
    let Some(bounds) = face.and_then(listed) else {
        return Some(false);
    };
    let mut whole = true;
    for bound in bounds {
        let bound = at(Some(bound));
        let p = bound.and_then(|b| {
            b.record("FACE_OUTER_BOUND")
                .or_else(|| b.record("FACE_BOUND"))
        });
        let used = match at(p.and_then(|p| p.get(1))).and_then(Loop::of) {
            Some(Loop::Edge(p)) => listed(p),
            Some(Loop::Vertex(_) | Loop::Poly(_)) => return None,
            None => None,
        };
        let Some(used) = used else {
            whole = false;
            continue;
        };
        for used in used {
            let used = at(Some(used));
            let p = used.and_then(|u| u.record("ORIENTED_EDGE").or_else(|| u.record("SEAM_EDGE")));
            let edge = p.and_then(|p| p.get(3)).and_then(Param::as_ref_id);
            match edge.filter(|&e| ex.get(e).is_some_and(|e| e.has("EDGE_CURVE"))) {
                Some(e) => *uses.entry(e).or_default() += 1,
                None => whole = false,
            }
        }
    }
    Some(whole)
}

/// What an item of the file's unlisted topology is read as ([`unlisted`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Unlisted {
    /// A solid or surface model, read as wherever a representation lists it.
    Body(BodyKind),
    /// A shell no solid, model or other shell lists: a sheet of that one shell.
    Shell,
    /// A face no shell lists: a sheet of that one face.
    Face,
}

/// The shells a file may hold outside any solid or surface model.
const SHELL_ITEMS: [&str; 4] = [
    "CLOSED_SHELL",
    "OPEN_SHELL",
    "ORIENTED_CLOSED_SHELL",
    "ORIENTED_OPEN_SHELL",
];
/// The faces a file may hold outside any shell.
const FACE_ITEMS: [&str; 4] = ["ADVANCED_FACE", "FACE_SURFACE", "FACE", "ORIENTED_FACE"];
/// How deep a parameter's lists are searched for references: the pin's bound in
/// `solidcore_step::topology::roots`.
const REFER_DEPTH: usize = 64;

/// The topology a file holds outside any representation, as bodies to read (a file of bare
/// geometry, or one whose topology no shape representation lists): every solid or surface
/// model no other entity refers to, then every shell no solid, model or other shell lists,
/// then every face no shell lists (each a one-face sheet), in id order within each. A
/// presentation's reference (a style, a layer, an invisibility) does not count: a styled loose
/// shell is still unlisted. The pin's `solidcore_step::topology::roots`, which knows no
/// `FACE_BASED_SURFACE_MODEL` and no solid by construction: one that nothing lists is not read.
pub(crate) fn unlisted(ex: &Exchange) -> Vec<(u64, Unlisted)> {
    fn refer(p: &Param, out: &mut BTreeSet<u64>, depth: usize) {
        match p {
            Param::Ref(id) => {
                out.insert(*id);
            }
            Param::List(items) if depth < REFER_DEPTH => {
                for q in items {
                    refer(q, out, depth + 1);
                }
            }
            Param::Typed { value, .. } if depth < REFER_DEPTH => refer(value, out, depth + 1),
            _ => {}
        }
    }
    let presentation = |name: &str| {
        name.ends_with("STYLED_ITEM")
            || matches!(name, "PRESENTATION_LAYER_ASSIGNMENT" | "INVISIBILITY")
    };
    let mut referenced = BTreeSet::new();
    for (_, e) in ex.instances() {
        for r in e.records().iter().filter(|r| !presentation(&r.name)) {
            for p in &r.params {
                refer(p, &mut referenced, 0);
            }
        }
    }
    let kind = |e: &Instance| {
        let name = e.name();
        body_of(e)
            .filter(|k| !is_new(*k))
            .map(Unlisted::Body)
            .or_else(|| SHELL_ITEMS.contains(&name).then_some(Unlisted::Shell))
            .or_else(|| FACE_ITEMS.contains(&name).then_some(Unlisted::Face))
    };
    let mut out: Vec<(u64, Unlisted)> = ex
        .instances()
        .filter(|(id, _)| !referenced.contains(id))
        .filter_map(|(id, e)| kind(e).map(|k| (id, k)))
        .collect();
    let rank = |k: &Unlisted| match k {
        Unlisted::Body(_) => 0,
        Unlisted::Shell => 1,
        Unlisted::Face => 2,
    };
    out.sort_by_key(|(id, k)| (rank(k), *id));
    out.dedup_by_key(|(id, _)| *id);
    out
}

/// An unlisted item's kind and shells ([`unlisted`]): a solid or model as [`body`] reads it,
/// a shell on its own as a surface model of it ([`ShellRole::Model`]: material where its edges
/// close, as the pin's `item_shells` reads it), a face on its own as a sheet of it.
///
/// Of a file that ends early ([`Exchange::ends_early`]) a shell on its own is the surface it is
/// ([`ShellRole::Surface`]), never material: the record that listed it may be missing, and with
/// it the solid's other shells (a solid without its voids would read as a whole one).
pub(crate) fn unlisted_body(
    ex: &Exchange,
    id: u64,
    kind: Unlisted,
    closed_models: ClosedModels,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    match kind {
        Unlisted::Body(k) => body(ex, id, k, closed_models),
        Unlisted::Shell => {
            let role = if ex.ends_early.is_some() {
                ShellRole::Surface
            } else {
                ShellRole::Model
            };
            let mut shells = vec![shell(ex, id, role, Costs::Itself, &mut || Ok(()))?];
            number_faces(&mut shells);
            Ok((SolidOrSheet::Sheet, shells))
        }
        Unlisted::Face => Ok((
            SolidOrSheet::Sheet,
            vec![ShellPlan {
                entity: id,
                role: ShellRole::Sheet,
                closed: false,
                reversed: false,
                faces: vec![face(ex, id, &mut Faults::default(), &mut || Ok(()))?],
                place: 0,
            }],
        )),
    }
}
