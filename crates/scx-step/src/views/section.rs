// Written for solidcorex. Apache-2.0.
//! What a section view leaves of the model (RP 4.1 §9.4.3): planes, their unions and
//! intersections.

use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Param};

use super::Skip;
use crate::callouts::frame;

/// Most planes, unions and intersections the sections of one file have together, one shared by
/// several counted once for each.
pub const MAX_SECTION_PARTS: usize = 100_000;
/// Deepest unions and intersections are nested.
pub(crate) const MAX_DEPTH: usize = 32;

/// The part of space a section view shows.
#[derive(Clone, Debug, PartialEq)]
pub enum Section {
    /// The side of a plane its z axis points to, the plane with it; the other side is cut away.
    /// The plane is the frame's x-y plane.
    Plane(Frame),
    /// What any of these shows (`CAMERA_MODEL_D3_MULTI_CLIPPING_UNION`).
    Union(Vec<Section>),
    /// What all of these show (`CAMERA_MODEL_D3_MULTI_CLIPPING_INTERSECTION`, or a camera with
    /// several planes).
    Intersection(Vec<Section>),
}

impl Section {
    /// Whether `p` stays.
    #[must_use]
    pub fn keeps(&self, p: Point3) -> bool {
        match self {
            Self::Plane(f) => (p - f.origin()).dot(f.z().as_vec()) >= 0.0,
            Self::Union(of) => of.iter().any(|s| s.keeps(p)),
            Self::Intersection(of) => of.iter().all(|s| s.keeps(p)),
        }
    }
}

/// The section of the `shape_clipping` of a camera: the intersection of its elements, or its one
/// element.
pub(super) fn section(
    ex: &Exchange,
    p42: &Reader<'_>,
    clipping: Option<&Param>,
    left: &mut usize,
) -> Result<Section, Skip> {
    let mut of = parts(ex, p42, clipping, left, 0)?;
    match (of.pop(), of.is_empty()) {
        (Some(one), true) => Ok(one),
        (Some(last), false) => {
            of.push(last);
            Ok(Section::Intersection(of))
        }
        (None, _) => Err(Skip::Section),
    }
}

fn parts(
    ex: &Exchange,
    p42: &Reader<'_>,
    list: Option<&Param>,
    left: &mut usize,
    depth: usize,
) -> Result<Vec<Section>, Skip> {
    let list = list.and_then(Param::as_list).ok_or(Skip::Section)?;
    *left = left.checked_sub(list.len()).ok_or(Skip::Section)?;
    if depth >= MAX_DEPTH || list.is_empty() {
        return Err(Skip::Section);
    }
    list.iter()
        .map(|p| {
            let e = p.as_ref_id().and_then(|p| ex.get(p)).ok_or(Skip::Section)?;
            let p = e.params();
            match e.name() {
                "PLANE" => {
                    let at = p.get(1).and_then(Param::as_ref_id).ok_or(Skip::Section)?;
                    Ok(Section::Plane(frame(p42, at).map_err(|_| Skip::Section)?))
                }
                "CAMERA_MODEL_D3_MULTI_CLIPPING_UNION" => {
                    Ok(Section::Union(parts(ex, p42, p.get(1), left, depth + 1)?))
                }
                "CAMERA_MODEL_D3_MULTI_CLIPPING_INTERSECTION" => Ok(Section::Intersection(parts(
                    ex,
                    p42,
                    p.get(1),
                    left,
                    depth + 1,
                )?)),
                _ => Err(Skip::Section),
            }
        })
        .collect()
}
