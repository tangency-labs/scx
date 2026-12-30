// Written for solidcorex. Apache-2.0.
//! What a tessellated item is made of: its faces, curve sets and point sets, each with the
//! placement the `REPOSITIONED_TESSELLATED_ITEM`s above it compose to.
//!
//! A `TESSELLATED_GEOMETRIC_SET` holds any tessellated items, sets too, and an item can be in
//! several, so a short file can describe a great many pieces or a set that holds itself: every
//! child met is charged to the read's budget, and the nesting has a limit.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_num::math::Affine;
use scx_p21::part42;
use scx_p21::product::MAX_ASSEMBLY_DEPTH;
use scx_p21::units::Units;
use scx_p21::{Instance, Param};

use super::facets::Reader;
use super::{
    Counted, MAX_CLOUD_POINTS, MAX_COORDINATE, Malformed, TessellatedError, cloud, unsupported,
};
use crate::presentation::Style;
use crate::turned::{Made, Through, Turn, Turned, Written};

type Result<T> = core::result::Result<T, TessellatedError>;

/// What a tessellated item is, of what matters to a read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Form {
    Set,
    Solid,
    Shell,
    Wire,
    /// Triangles: a face (which has a link) or a surface set, in strips and fans or not.
    Facets {
        face: bool,
        strips: bool,
    },
    Curves,
    Points,
    Edge,
    Vertex,
    /// An edge of cubic curves.
    CubicEdge,
    /// A point cloud.
    Cloud,
    /// Point clouds of one size, the last of no more.
    Clouds,
    /// A scan: point clouds, and what took them.
    Scan,
    /// Not read.
    Other,
}

impl Form {
    pub(super) fn of(e: &Instance) -> Self {
        let facets = |face, strips| Self::Facets { face, strips };
        for r in e.records() {
            return match r.name.as_str() {
                "TESSELLATED_GEOMETRIC_SET" => Self::Set,
                "TESSELLATED_SOLID" => Self::Solid,
                "TESSELLATED_SHELL" => Self::Shell,
                "TESSELLATED_WIRE" => Self::Wire,
                "TRIANGULATED_FACE" => facets(true, false),
                "COMPLEX_TRIANGULATED_FACE" => facets(true, true),
                "TRIANGULATED_SURFACE_SET" => facets(false, false),
                "COMPLEX_TRIANGULATED_SURFACE_SET" => facets(false, true),
                "TESSELLATED_CURVE_SET" => Self::Curves,
                "TESSELLATED_POINT_SET" => Self::Points,
                "TESSELLATED_EDGE" | "TESSELLATED_CONNECTING_EDGE" => Self::Edge,
                "TESSELLATED_VERTEX" => Self::Vertex,
                "CUBIC_BEZIER_TESSELLATED_EDGE" | "CUBIC_TESSELLATED_CONNECTING_EDGE" => {
                    Self::CubicEdge
                }
                "POINT_CLOUD_DATASET"
                | "POINT_CLOUD_DATASET_WITH_COLOURS"
                | "POINT_CLOUD_DATASET_WITH_INTENSITIES"
                | "POINT_CLOUD_DATASET_WITH_NORMALS" => Self::Cloud,
                "POINT_CLOUD_SUPERDATASET" => Self::Clouds,
                "SCAN_3D_MODEL" => Self::Scan,
                // A supertype's or the placement's record of a complex instance.
                _ => continue,
            };
        }
        Self::Other
    }

    /// The records of a complex instance that hold the attributes, the supertype's first; no
    /// name where one record holds them all.
    const fn records(self) -> [&'static str; 2] {
        match self {
            Self::Set => ["TESSELLATED_GEOMETRIC_SET", ""],
            Self::Solid => ["TESSELLATED_SOLID", ""],
            Self::Shell => ["TESSELLATED_SHELL", ""],
            Self::Wire => ["TESSELLATED_WIRE", ""],
            Self::Facets { face, strips } => match (face, strips) {
                (true, false) => ["TESSELLATED_FACE", "TRIANGULATED_FACE"],
                (true, true) => ["TESSELLATED_FACE", "COMPLEX_TRIANGULATED_FACE"],
                (false, false) => ["TESSELLATED_SURFACE_SET", "TRIANGULATED_SURFACE_SET"],
                (false, true) => [
                    "TESSELLATED_SURFACE_SET",
                    "COMPLEX_TRIANGULATED_SURFACE_SET",
                ],
            },
            Self::Curves => ["TESSELLATED_CURVE_SET", ""],
            Self::Points => ["TESSELLATED_POINT_SET", ""],
            Self::Edge | Self::CubicEdge => ["TESSELLATED_EDGE", ""],
            Self::Vertex => ["TESSELLATED_VERTEX", ""],
            Self::Cloud => ["POINT_CLOUD_DATASET", ""],
            Self::Clouds => ["POINT_CLOUD_SUPERDATASET", ""],
            Self::Scan => ["SCAN_3D_MODEL", ""],
            Self::Other => ["", ""],
        }
    }

    /// The attributes of `e`, an item of this form, after its name.
    pub(super) fn attributes(self, e: &Instance) -> Attributes<'_> {
        Attributes(if e.is_complex() {
            self.records()
                .map(|name| e.record(name).unwrap_or_default())
        } else {
            [e.params().get(1..).unwrap_or_default(), &[]]
        })
    }

    /// The exact geometry `e`, an item of this form, stands for.
    pub(super) fn link(self, e: &Instance) -> Option<u64> {
        let at = match self {
            Self::Solid | Self::Shell | Self::Wire | Self::Edge | Self::Vertex => 1,
            Self::Facets { face: true, .. } => 3,
            _ => return None,
        };
        self.attributes(e).get(at)?.as_ref_id()
    }

    /// The items `e`, an item of this form, holds; `None` where it holds none by its type.
    pub(super) fn children(
        self,
        e: &Instance,
    ) -> Option<core::result::Result<&[Param], Malformed>> {
        let at = match self {
            Self::Set | Self::Solid | Self::Shell | Self::Wire => 0,
            // After the size of the clouds, and after what took them.
            Self::Clouds | Self::Scan => 1,
            _ => return None,
        };
        let items = self.attributes(e).get(at).and_then(Param::as_list);
        Some(items.ok_or(Malformed::List))
    }

    /// Whether an item of this form is read in one of form `parent`; `None` where it is no item
    /// that one can have.
    const fn read_in(self, parent: Self) -> Option<bool> {
        match (parent, self) {
            // A solid's and shell's edges and vertices repeat points of its faces.
            (Self::Solid | Self::Shell, Self::Edge | Self::Vertex | Self::CubicEdge) => Some(false),
            (Self::Solid | Self::Shell, Self::Facets { .. })
            | (Self::Wire, Self::Edge | Self::Vertex)
            | (Self::Clouds | Self::Scan, Self::Cloud)
            | (Self::Scan, Self::Clouds) => Some(true),
            // A cloud is no tessellated item.
            (Self::Set, form)
                if !matches!(
                    form,
                    Self::Other | Self::CubicEdge | Self::Cloud | Self::Clouds | Self::Scan
                ) =>
            {
                Some(true)
            }
            _ => None,
        }
    }
}

/// The attributes of an item, in the file: an item can have more than its type does, and be
/// used many times.
#[derive(Clone, Copy)]
pub(super) struct Attributes<'a>([&'a [Param]; 2]);

impl<'a> Attributes<'a> {
    /// The one at place `at`, 0 for the first after the name.
    pub(super) fn get(&self, at: usize) -> Option<&'a Param> {
        let [first, rest] = self.0;
        first.get(at).or_else(|| rest.get(at - first.len()))
    }
}

/// A face, surface set, curve set, edge, point set, vertex or point cloud of an item.
pub(super) struct Piece {
    pub(super) id: u64,
    pub(super) form: Form,
    /// The solid, shell, wire or set that holds it; the item itself where that is the piece.
    pub(super) within: u64,
    /// Its placement, by its place in [`Pieces::placements`].
    pub(super) placement: u32,
    /// The look of the nearest item that holds it and has one, the root left out.
    pub(super) style: Option<Arc<Style>>,
}

/// The pieces of an item, in the file's order.
pub(super) struct Pieces {
    pub(super) of: Vec<Piece>,
    pub(super) skipped_edges: Vec<(u64, u64)>,
    /// The placements; the first is the identity.
    pub(super) placements: Vec<Affine>,
    /// For each, how many it is composed of and how far these may be off.
    pub(super) carried: Vec<(f64, Turned)>,
    /// For each, how far the digits it is written with leave open where a piece is.
    pub(super) through: Vec<Through>,
}

/// An item met and not looked at yet.
struct Met {
    id: u64,
    parent: Option<(u64, Form)>,
    placement: u32,
    depth: usize,
    style: Option<Arc<Style>>,
}

impl Reader<'_> {
    /// The pieces of item `root`, its placements in units of `mm` millimetres.
    pub(super) fn pieces(&mut self, root: u64, mm: f64) -> Result<Pieces> {
        let mut found = Pieces {
            of: Vec::new(),
            skipped_edges: Vec::new(),
            placements: vec![Affine::IDENTITY],
            carried: vec![(0.0, Turned::NONE)],
            through: vec![Through::default()],
        };
        let mut todo = vec![Met {
            id: root,
            parent: None,
            placement: 0,
            depth: 0,
            style: None,
        }];
        while let Some(met) = todo.pop() {
            let holder = met.parent.map_or(root, |(id, _)| id);
            let bad = |entity, what| TessellatedError::Malformed { entity, what };
            let e = self
                .ex
                .get(met.id)
                .ok_or_else(|| bad(holder, Malformed::Item))?;
            let form = Form::of(e);
            let read = match met.parent {
                Some((_, parent)) => form.read_in(parent),
                None => (!matches!(
                    form,
                    Form::Other | Form::Edge | Form::Vertex | Form::CubicEdge
                ))
                .then_some(true),
            };
            match read {
                None => return Err(unsupported(met.id, e)),
                Some(false) if self.edges && form == Form::Edge => {}
                Some(false) => {
                    if form == Form::Edge
                        && let Some(target) = form.link(e)
                    {
                        found.skipped_edges.push((met.id, target));
                    }
                    continue;
                }
                Some(true) => {}
            }
            let placement = match e.record("REPOSITIONED_TESSELLATED_ITEM") {
                None => met.placement,
                Some(location) => {
                    let own = location
                        .first()
                        .and_then(Param::as_ref_id)
                        .and_then(|id| self.placement(id, mm))
                        .ok_or_else(|| bad(met.id, Malformed::Placement))?;
                    let above = found.placements.get(met.placement as usize);
                    let out = above.copied().unwrap_or(Affine::IDENTITY);
                    let placed = out * *own.map();
                    let at = placed.translation_part();
                    if ![at.x, at.y, at.z].iter().all(|c| c.abs() < MAX_COORDINATE) {
                        return Err(bad(met.id, Malformed::Placement));
                    }
                    let above = found.carried.get(met.placement as usize);
                    let (levels, turned) = above.copied().unwrap_or((0.0, Turned::NONE));
                    let turned = turned
                        .then(&own, None)
                        .ok_or_else(|| bad(met.id, Malformed::Placement))?;
                    let turn = Turn::of(Written::of(&own, None), *own.map());
                    let above = found.through.get(met.placement as usize);
                    let above = above.cloned().unwrap_or_default();
                    found
                        .through
                        .push(above.and(&turn, found.placements.len(), out));
                    found.carried.push((levels + 1.0, turned));
                    found.placements.push(placed);
                    // Within `u32`: one for each item met at most.
                    (found.placements.len() - 1) as u32
                }
            };
            let Some(children) = form.children(e) else {
                found.of.push(Piece {
                    id: met.id,
                    form,
                    within: holder,
                    placement,
                    style: met.style,
                });
                continue;
            };
            let children = children.map_err(|what| bad(met.id, what))?;
            // The others hold no set, so they and what they hold are at most two levels more.
            if form == Form::Set && met.depth >= MAX_ASSEMBLY_DEPTH {
                return Err(bad(met.id, Malformed::Nesting));
            }
            if children.len() > self.items {
                return Err(TessellatedError::TooMany {
                    entity: met.id,
                    what: Counted::Items,
                    count: children.len(),
                    left: self.items,
                });
            }
            self.items -= children.len();
            if form == Form::Clouds {
                cloud::sizes(self.ex, e, children, MAX_CLOUD_POINTS)
                    .map_err(|what| bad(met.id, what))?;
            }
            let style = match met.parent {
                None => None,
                Some(_) => self.style(&[Some(met.id), form.link(e)]).or(met.style),
            };
            // Each once, as its items are a set, but for the list of a superdataset; the last on top,
            // so the first is next.
            let mut seen = BTreeSet::new();
            let from = todo.len();
            for child in children {
                let id = child
                    .as_ref_id()
                    .ok_or_else(|| bad(met.id, Malformed::Item))?;
                if seen.insert(id) || form == Form::Clouds {
                    todo.push(Met {
                        id,
                        parent: Some((met.id, form)),
                        placement,
                        depth: met.depth + 1,
                        style: style.clone(),
                    });
                }
            }
            if let Some(children) = todo.get_mut(from..) {
                children.reverse();
            }
        }
        Ok(found)
    }

    /// `AXIS2_PLACEMENT_3D` `id` as the map from the global frame to it.
    fn placement(&self, id: u64, mm: f64) -> Option<Made> {
        let units = Units {
            len: mm,
            ..Units::default()
        };
        let read = part42::read::Reader::new(self.ex, units)
            .placement(id)
            .ok()?;
        Made::placement(&read)
    }
}
