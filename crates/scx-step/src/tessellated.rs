// Written for solidcorex. Apache-2.0.
//! AP242 tessellated geometry (PT29, the pin's `step_in/tessellated.rs`): each
//! `TRIANGULATED_SURFACE_SET` a representation lists, read as a [`TriMesh`] in millimetres
//! (its representation's units), welded exactly (`scx_mesh::weld`). The read is from the
//! public EXPRESS definitions of `TRIANGULATED_SURFACE_SET` and `COORDINATES_LIST`.
//!
//! Every other tessellated item (`TRIANGULATED_FACE`, `COMPLEX_TRIANGULATED_SURFACE_SET`,
//! `TESSELLATED_SHELL`, `TESSELLATED_SOLID`, ...) needs its own topology decoding and is
//! [`TessellatedError::Unsupported`], as in the pin. A file's counts and indices are
//! untrusted: each is checked against the file's own counts and the caps here.

use core::fmt;
use std::collections::BTreeMap;

use scx_brep::Document;
use scx_mesh::{MeshError, TriMesh, Weld, weld};
use scx_num::vector3d::Point3;
use scx_p21::units::{MissingUnits, Unit, UnitsFault, context};
use scx_p21::{Exchange, Instance, Param};

use crate::ReadOptions;

/// Most coordinates one set lists (the pin's bound).
pub const MAX_VERTICES: usize = 1_000_000;
/// Most triangles one set lists (the pin's bound).
pub const MAX_TRIANGLES: usize = 2_000_000;
/// Coordinates at or past this magnitude (mm) are refused (the pin's bound).
const MAX_COORDINATE: f64 = 1e9;

/// Why a tessellated item gave no mesh.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum TessellatedError {
    /// A tessellated item other than a `TRIANGULATED_SURFACE_SET`, or one written as a
    /// complex instance: its entity type.
    Unsupported {
        /// The item.
        entity: u64,
        /// Its entity type.
        kind: String,
    },
    /// The item's data is not what its entity needs: which part is wrong.
    Malformed {
        /// The item (or its `COORDINATES_LIST`).
        entity: u64,
        /// What is wrong.
        what: Malformed,
    },
    /// The representation's units do not read.
    Units {
        /// The representation.
        representation: u64,
        /// Why.
        fault: UnitsFault,
    },
    /// The triangles do not weld into a manifold mesh.
    Mesh {
        /// The item.
        entity: u64,
        /// The weld's refusal.
        cause: MeshError,
    },
}

/// What is wrong with a tessellated item's data.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Malformed {
    /// The coordinates are not a `COORDINATES_LIST`.
    Coordinates,
    /// A count is not an integer in `1..=` its cap.
    Count,
    /// A list is missing.
    List,
    /// The coordinates are not as many as `npoints`.
    PointCount,
    /// A coordinate is not three finite numbers below the cap.
    Coordinate,
    /// The normals are neither none, one nor `pnmax`.
    NormalCount,
    /// `pnindex` is neither empty (with `pnmax = npoints`) nor `pnmax` long.
    IndexCount,
    /// An index names no point.
    Index,
    /// No triangles, or more than the cap.
    TriangleCount,
    /// A triangle is not three indices.
    Triangle,
}

impl fmt::Display for Malformed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Coordinates => "the coordinates are not a coordinates list",
            Self::Count => "a count is not an integer in range",
            Self::List => "a list is missing",
            Self::PointCount => "the coordinates are not as many as the point count",
            Self::Coordinate => "a coordinate is not three finite numbers below the cap",
            Self::NormalCount => "the normals are neither none, one nor the stated count",
            Self::IndexCount => "the normal indices are not as many as stated",
            Self::Index => "an index names no point",
            Self::TriangleCount => "there are no triangles, or more than the cap",
            Self::Triangle => "a triangle is not three indices",
        })
    }
}

impl TessellatedError {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unsupported { .. } => "tessellated_unsupported",
            Self::Malformed { .. } => "tessellated_malformed",
            Self::Units { .. } => "tessellated_units",
            Self::Mesh { .. } => "tessellated_mesh",
        }
    }
}

impl fmt::Display for TessellatedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported { entity, kind } => {
                write!(f, "#{entity}: tessellated geometry {kind} is not read")
            }
            Self::Malformed { entity, what } => write!(f, "#{entity}: malformed ({what})"),
            Self::Units {
                representation,
                fault,
            } => write!(
                f,
                "#{representation}: units do not read ({})",
                match fault {
                    UnitsFault::Missing(_) => "the context names no such unit",
                    UnitsFault::Conflicting(_) => "the context names two different such units",
                }
            ),
            Self::Mesh { entity, cause } => write!(f, "#{entity}: {cause}"),
        }
    }
}

impl std::error::Error for TessellatedError {}

/// One tessellated item a representation lists.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Tessellated {
    /// The item.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// The first representation (by id) that lists it.
    pub representation: u64,
    /// Its mesh in millimetres, or why not.
    pub mesh: Result<TriMesh, TessellatedError>,
}

/// Whether an entity type is a tessellated item (not a representation of them).
#[must_use]
pub fn is_name(name: &str) -> bool {
    (name.contains("TESSELLATED") || name.contains("TRIANGULATED"))
        && !name.ends_with("REPRESENTATION")
}

pub(crate) fn is_item(e: &Instance) -> bool {
    e.records().iter().any(|r| is_name(&r.name))
}

/// Every tessellated item the file's representations list, by entity id, each read as a mesh
/// in millimetres within `doc` (welded exactly), or why not. A representation's units are
/// its context's, `opts`'s assumed units where it names none.
#[must_use]
pub fn tessellated(ex: &Exchange, opts: &ReadOptions, doc: &Document) -> Vec<Tessellated> {
    // Item -> (representation, context): the first representation listing it.
    let mut items: BTreeMap<u64, (u64, Option<u64>)> = BTreeMap::new();
    for (id, e) in ex.instances() {
        if !e.name().ends_with("REPRESENTATION") || e.is_complex() {
            continue;
        }
        let p = e.params();
        let Some(list) = p.get(1).and_then(Param::as_list) else {
            continue;
        };
        let ctx = p.get(2).and_then(Param::as_ref_id);
        for item in list.iter().filter_map(Param::as_ref_id) {
            if ex.get(item).is_some_and(is_item) {
                items.entry(item).or_insert((id, ctx));
            }
        }
    }
    items
        .into_iter()
        .map(|(entity, (representation, ctx))| {
            let name = ex
                .get(entity)
                .and_then(|e| e.params().first())
                .and_then(Param::as_str)
                .unwrap_or("")
                .to_owned();
            let mesh = length(ex, ctx, opts)
                .map_err(|fault| TessellatedError::Units {
                    representation,
                    fault,
                })
                .and_then(|len| mesh(ex, entity, len, doc));
            Tessellated {
                entity,
                name,
                representation,
                mesh,
            }
        })
        .collect()
}

/// The mesh of tessellated item `id`, its coordinates scaled by `len` (millimetres per file
/// unit).
///
/// # Errors
///
/// [`TessellatedError`] as its variants say.
pub fn mesh(ex: &Exchange, id: u64, len: f64, doc: &Document) -> Result<TriMesh, TessellatedError> {
    let bad = |what| TessellatedError::Malformed { entity: id, what };
    let e = ex.get(id).ok_or_else(|| bad(Malformed::List))?;
    if e.is_complex() || e.name() != "TRIANGULATED_SURFACE_SET" {
        return Err(TessellatedError::Unsupported {
            entity: id,
            kind: e.name().to_owned(),
        });
    }
    let p = e.params();
    let cid = p
        .get(1)
        .and_then(Param::as_ref_id)
        .ok_or_else(|| bad(Malformed::Coordinates))?;
    let coords = ex
        .get(cid)
        .filter(|c| !c.is_complex() && c.name() == "COORDINATES_LIST")
        .ok_or_else(|| bad(Malformed::Coordinates))?;
    let cbad = |what| TessellatedError::Malformed { entity: cid, what };
    let cp = coords.params();
    let npoints = count(cp.get(1), MAX_VERTICES).ok_or_else(|| cbad(Malformed::Count))?;
    let points = cp
        .get(2)
        .and_then(Param::as_list)
        .ok_or_else(|| cbad(Malformed::List))?;
    if points.len() != npoints {
        return Err(cbad(Malformed::PointCount));
    }
    let pnmax = count(p.get(2), MAX_VERTICES).ok_or_else(|| bad(Malformed::Count))?;
    let normals = p
        .get(3)
        .and_then(Param::as_list)
        .ok_or_else(|| bad(Malformed::List))?;
    if !normals.is_empty() && normals.len() != 1 && normals.len() != pnmax {
        return Err(bad(Malformed::NormalCount));
    }
    let pnindex = p
        .get(4)
        .and_then(Param::as_list)
        .ok_or_else(|| bad(Malformed::List))?;
    if (pnindex.is_empty() && pnmax != npoints) || (!pnindex.is_empty() && pnindex.len() != pnmax) {
        return Err(bad(Malformed::IndexCount));
    }
    let facets = p
        .get(5)
        .and_then(Param::as_list)
        .ok_or_else(|| bad(Malformed::List))?;
    if facets.is_empty() || facets.len() > MAX_TRIANGLES {
        return Err(bad(Malformed::TriangleCount));
    }
    let mut positions = Vec::with_capacity(npoints);
    for point in points {
        let xyz = point.as_list().ok_or_else(|| cbad(Malformed::Coordinate))?;
        let [x, y, z] = xyz else {
            return Err(cbad(Malformed::Coordinate));
        };
        let n = |q: &Param| q.as_f64().map(|v| v * len);
        let (Some(x), Some(y), Some(z)) = (n(x), n(y), n(z)) else {
            return Err(cbad(Malformed::Coordinate));
        };
        if [x, y, z]
            .iter()
            .any(|v| v.is_nan() || v.abs() >= MAX_COORDINATE)
        {
            return Err(cbad(Malformed::Coordinate));
        }
        positions.push(Point3::new(x, y, z));
    }
    let positions: Vec<Point3> = if pnindex.is_empty() {
        positions
    } else {
        pnindex
            .iter()
            .map(|q| index(q, npoints).and_then(|i| positions.get(i).copied()))
            .collect::<Option<_>>()
            .ok_or_else(|| bad(Malformed::Index))?
    };
    let mut soup = Vec::with_capacity(facets.len());
    for facet in facets {
        let Some([a, b, c]) = facet.as_list() else {
            return Err(bad(Malformed::Triangle));
        };
        let corner = |q: &Param| index(q, pnmax).and_then(|i| positions.get(i).copied());
        let (Some(a), Some(b), Some(c)) = (corner(a), corner(b), corner(c)) else {
            return Err(bad(Malformed::Index));
        };
        soup.push([a, b, c]);
    }
    weld(&soup, Weld::Exact, doc).map_err(|cause| TessellatedError::Mesh { entity: id, cause })
}

/// Millimetres per length unit of context `ctx`: its own, else `opts`'s assumed one. Only
/// the length unit is needed (a mesh has no angles).
fn length(ex: &Exchange, ctx: Option<u64>, opts: &ReadOptions) -> Result<f64, UnitsFault> {
    let fault = MissingUnits {
        length: true,
        angle: false,
    };
    match ctx.map(|c| context(ex, c).length) {
        Some(Unit::Conflicting) => Err(UnitsFault::Conflicting(fault)),
        Some(Unit::Named(f)) => Ok(f),
        _ => opts
            .assume_units
            .map(|u| u.len)
            .ok_or(UnitsFault::Missing(fault)),
    }
}

/// A count in `1..=limit`.
fn count(p: Option<&Param>, limit: usize) -> Option<usize> {
    let n = usize::try_from(p?.as_i64()?).ok()?;
    (1..=limit).contains(&n).then_some(n)
}

/// A 1-based index below `len`, 0-based.
fn index(p: &Param, len: usize) -> Option<usize> {
    let i = usize::try_from(p.as_i64()?).ok()?.checked_sub(1)?;
    (i < len).then_some(i)
}
