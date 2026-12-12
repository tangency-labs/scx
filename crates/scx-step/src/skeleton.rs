// Written for solidcorex.
//! The entity plan of a body: its shells and their faces as entity ids, read from the exchange
//! without building geometry. SP2 to SP4 fill each face with its surface, loops and edges.

use std::collections::BTreeSet;

use scx_p21::error::EntityCause;
use scx_p21::product::BodyKind;
use scx_p21::{Exchange, Instance, P21Error, Param};

use crate::SolidOrSheet;

/// What a shell is to its body.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShellRole {
    /// The outer shell of a solid: of one of its lumps where a solid has several.
    Outer,
    /// A void of a solid (`BREP_WITH_VOIDS`).
    Void,
    /// A shell of a sheet model (`SHELL_BASED_SURFACE_MODEL`), open or closed.
    Sheet,
}

/// One face of a shell.
#[derive(Clone, Debug, PartialEq)]
pub struct FacePlan {
    /// The `ADVANCED_FACE` or `FACE_SURFACE` (the face an `ORIENTED_FACE` in the shell
    /// wraps).
    pub entity: u64,
    /// Its surface entity.
    pub surface: u64,
    /// The surface's entity type, as the file names it (the finite pending list of 04 is made
    /// of these).
    pub surface_kind: String,
    /// The face's `same_sense`: whether its normal is the surface's.
    pub same_sense: bool,
    /// How many bounds (loops) it lists.
    pub bounds: usize,
    /// Whether an `ORIENTED_FACE` listing it reverses it (ISO 10303-42: its normal and
    /// each of its bounds turned).
    pub reversed: bool,
}

/// One shell of a body.
#[derive(Clone, Debug, PartialEq)]
pub struct ShellPlan {
    /// The `CLOSED_SHELL` or `OPEN_SHELL` (the shell an oriented shell wraps); for a face
    /// read on its own ([`Unlisted::Face`]), the face.
    pub entity: u64,
    /// Its role in the body.
    pub role: ShellRole,
    /// Whether the file calls the shell closed.
    pub closed: bool,
    /// Whether an `ORIENTED_*_SHELL` reverses it.
    pub reversed: bool,
    /// Its faces, in the file's order.
    pub faces: Vec<FacePlan>,
}

pub(crate) type Result<T> = core::result::Result<T, P21Error>;

pub(crate) fn fail(id: u64, cause: EntityCause) -> P21Error {
    P21Error::entity(id, cause)
}

pub(crate) fn get(ex: &Exchange, id: u64) -> Result<&Instance> {
    ex.get(id).ok_or_else(|| fail(id, EntityCause::Missing))
}

pub(crate) fn wrong(e: &Instance, id: u64, expected: &'static str) -> P21Error {
    fail(
        id,
        EntityCause::WrongType {
            expected,
            found: e.name().to_owned(),
        },
    )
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

pub(crate) fn refs(id: u64, p: &[Param], index: usize) -> Result<Vec<u64>> {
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
    list.iter()
        .map(|x| {
            x.as_ref_id().ok_or_else(|| {
                fail(
                    id,
                    EntityCause::BadParam {
                        index,
                        expected: "a list of entity references",
                    },
                )
            })
        })
        .collect()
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

/// A face's plan: an `ADVANCED_FACE` or `FACE_SURFACE`, or an `ORIENTED_FACE` of one.
fn face(ex: &Exchange, id: u64) -> Result<FacePlan> {
    let e = get(ex, id)?;
    if let Some(p) = e.record("ORIENTED_FACE") {
        // (name, bounds (derived, `*`), face_element, orientation). One level only: the
        // standard forbids an oriented face of an oriented face (WR1), and this keeps a
        // cycle of them from recursing.
        let inner = reference(id, p, 2)?;
        let orientation = boolean(id, p, 3)?;
        let mut f = plain_face(ex, inner).map_err(|x| x.within(id))?;
        f.reversed ^= !orientation;
        return Ok(f);
    }
    plain_face(ex, id)
}

/// An `ADVANCED_FACE` or `FACE_SURFACE`.
fn plain_face(ex: &Exchange, id: u64) -> Result<FacePlan> {
    let e = get(ex, id)?;
    let p = e
        .record("ADVANCED_FACE")
        .or_else(|| e.record("FACE_SURFACE"))
        .ok_or_else(|| wrong(e, id, "a face with a surface"))?;
    let bounds = refs(id, p, 1)?.len();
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
    let surface_kind = get(ex, surface)?.name().to_owned();
    Ok(FacePlan {
        entity: id,
        surface,
        surface_kind,
        same_sense,
        bounds,
        reversed: false,
    })
}

/// A shell's plan: `CLOSED_SHELL`, `OPEN_SHELL`, or an `ORIENTED_*_SHELL` of one.
fn shell(ex: &Exchange, id: u64, role: ShellRole) -> Result<ShellPlan> {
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
        let mut s = plain(ex, inner, role).map_err(|x| x.within(id))?;
        s.reversed ^= !same;
        return Ok(s);
    }
    plain(ex, id, role)
}

/// A `CLOSED_SHELL` or `OPEN_SHELL`.
fn plain(ex: &Exchange, id: u64, role: ShellRole) -> Result<ShellPlan> {
    let e = get(ex, id)?;
    let (p, closed) = if let Some(p) = e.record("CLOSED_SHELL") {
        (p, true)
    } else if let Some(p) = e.record("OPEN_SHELL") {
        (p, false)
    } else {
        return Err(wrong(e, id, "a shell"));
    };
    let ids = refs(id, p, 1)?;
    let faces = ids
        .into_iter()
        .map(|f| face(ex, f).map_err(|x| x.within(id)))
        .collect::<Result<Vec<_>>>()?;
    Ok(ShellPlan {
        entity: id,
        role,
        closed,
        reversed: false,
        faces,
    })
}

/// A body's kind and shells. A solid's outer shell and voids must be closed. A `FACETED_BREP`
/// is a manifold solid whose faces are planar polygons (`POLY_LOOP` bounds, ISO 10303-42), read
/// as one (the pin's `item_shells`).
pub(crate) fn body(
    ex: &Exchange,
    id: u64,
    kind: BodyKind,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    let e = get(ex, id)?;
    let p = e.params();
    match kind {
        BodyKind::ManifoldSolidBrep | BodyKind::FacetedBrep | BodyKind::BrepWithVoids => {
            let mut shells =
                vec![shell(ex, reference(id, p, 1)?, ShellRole::Outer).map_err(|x| x.within(id))?];
            if kind == BodyKind::BrepWithVoids {
                for v in refs(id, p, 2)? {
                    shells.push(shell(ex, v, ShellRole::Void).map_err(|x| x.within(id))?);
                }
            }
            for s in &shells {
                if !s.closed {
                    return Err(fail(
                        s.entity,
                        EntityCause::WrongType {
                            expected: "a closed shell",
                            found: "OPEN_SHELL".to_owned(),
                        },
                    )
                    .within(id));
                }
            }
            Ok((SolidOrSheet::Solid, shells))
        }
        BodyKind::ShellBasedSurfaceModel => {
            let shells = refs(id, p, 1)?
                .into_iter()
                .map(|s| shell(ex, s, ShellRole::Sheet).map_err(|x| x.within(id)))
                .collect::<Result<Vec<_>>>()?;
            Ok((SolidOrSheet::Sheet, shells))
        }
        _ => Err(wrong(e, id, "a body this crate reads")),
    }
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
/// shell is still unlisted. The pin's `solidcore_step::topology::roots`.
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
    let kind = |name: &str| {
        scx_p21::product::body_kind(name)
            .map(Unlisted::Body)
            .or_else(|| SHELL_ITEMS.contains(&name).then_some(Unlisted::Shell))
            .or_else(|| FACE_ITEMS.contains(&name).then_some(Unlisted::Face))
    };
    let mut out: Vec<(u64, Unlisted)> = ex
        .instances()
        .filter(|(id, _)| !referenced.contains(id))
        .filter_map(|(id, e)| kind(e.name()).map(|k| (id, k)))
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
/// a shell or face on its own as a sheet of it.
pub(crate) fn unlisted_body(
    ex: &Exchange,
    id: u64,
    kind: Unlisted,
) -> Result<(SolidOrSheet, Vec<ShellPlan>)> {
    match kind {
        Unlisted::Body(k) => body(ex, id, k),
        Unlisted::Shell => Ok((SolidOrSheet::Sheet, vec![shell(ex, id, ShellRole::Sheet)?])),
        Unlisted::Face => Ok((
            SolidOrSheet::Sheet,
            vec![ShellPlan {
                entity: id,
                role: ShellRole::Sheet,
                closed: false,
                reversed: false,
                faces: vec![face(ex, id)?],
            }],
        )),
    }
}
