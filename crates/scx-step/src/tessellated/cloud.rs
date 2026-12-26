// Written for solidcorex. Apache-2.0.
//! The point clouds of scans: `POINT_CLOUD_DATASET` and its kinds with normals, colours or
//! intensities. A cloud holds its coordinates itself, in no coordinates list, and what it gives
//! each point beside them is in lists as long as that of its points. One instance of several of
//! the kinds has the lists of them all.

use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, Instance, Param};

use super::facets::numbers;
use super::pieces::{Form, Piece};
use super::soup::{TessellatedMesh, TessellatedPoints};
use super::{Malformed, count};

type Result<T> = core::result::Result<T, Malformed>;

/// A point cloud as the file writes it.
pub(super) struct Cloud<'a> {
    points: &'a [Param],
    /// What it gives each point; empty for what it does not give.
    normals: &'a [Param],
    colours: &'a [Param],
    intensities: &'a [Param],
}

/// The points of `e`, an item of form [`Form::Cloud`], one or more.
fn points(e: &Instance) -> Result<&[Param]> {
    let points = Form::Cloud.attributes(e).get(0).and_then(Param::as_list);
    match points {
        None => Err(Malformed::List),
        Some([]) => Err(Malformed::Run),
        Some(points) => Ok(points),
    }
}

/// The points of the point cloud `id`; `None` where that is none.
pub(super) fn listed(ex: &Exchange, id: u64) -> Option<Result<&[Param]>> {
    let e = ex.get(id).filter(|e| Form::of(e) == Form::Cloud)?;
    Some(points(e))
}

/// Refuses `children`, the clouds of `e`, a `POINT_CLOUD_SUPERDATASET`, where they are not each of
/// as many points as it says, the last of no more. One that is no cloud or has no points is
/// refused in its turn.
pub(super) fn sizes(ex: &Exchange, e: &Instance, children: &[Param], limit: usize) -> Result<()> {
    let stated = count(Form::Clouds.attributes(e).get(0), limit).ok_or(Malformed::Count)?;
    let last = children.len().saturating_sub(1);
    for (i, child) in children.iter().enumerate() {
        let Some(Ok(points)) = child.as_ref_id().and_then(|id| listed(ex, id)) else {
            continue;
        };
        if points.len() > stated || (i < last && points.len() != stated) {
            return Err(Malformed::PointCount);
        }
    }
    Ok(())
}

impl<'a> Cloud<'a> {
    /// Point cloud `e`, its lists as long as that of its points.
    pub(super) fn of(e: &'a Instance) -> Result<Self> {
        let points = points(e)?;
        let list = |kind: &str| {
            // A simple instance has what its kind adds after its name and its points.
            let given = if e.is_complex() {
                e.record(kind).map(<[Param]>::first)
            } else {
                (e.name() == kind).then(|| e.params().get(2))
            };
            let Some(given) = given else {
                return Ok(&[][..]);
            };
            let list = given.and_then(Param::as_list).ok_or(Malformed::List)?;
            if list.len() == points.len() {
                Ok(list)
            } else {
                Err(Malformed::PointDataCount)
            }
        };
        Ok(Self {
            points,
            normals: list("POINT_CLOUD_DATASET_WITH_NORMALS")?,
            colours: list("POINT_CLOUD_DATASET_WITH_COLOURS")?,
            intensities: list("POINT_CLOUD_DATASET_WITH_INTENSITIES")?,
        })
    }

    /// How many points it has, what it gives each checked. The coordinates are not looked at.
    pub(super) fn check(&self) -> Result<usize> {
        let sound = self.normals.iter().all(|n| normal(n).is_some())
            && self.colours.iter().all(|c| colour(c).is_some())
            && self.intensities.iter().all(|i| i.as_f64().is_some());
        if sound {
            Ok(self.points.len())
        } else {
            Err(Malformed::PointData)
        }
    }

    /// Adds its points to `mesh` as `piece`, `mm` millimetres per file unit and placed by
    /// `placed`; `None` where one does not read, which [`Cloud::check`] and the look at its
    /// coordinates have refused.
    pub(super) fn fill(
        &self,
        piece: &Piece,
        mm: f64,
        placed: Option<&Affine>,
        mesh: &mut TessellatedMesh,
    ) -> Option<()> {
        let at = |p: &Param| {
            let p = Point3::from_array(numbers(p)?.map(|c| c * mm));
            Some(placed.map_or(p, |to| to.apply(p)))
        };
        let along = |n: &Param| {
            let n = normal(n)?;
            Some(placed.map_or(n, |to| to.apply_vec(n)))
        };
        // Within `u32`: the budgets of a read are, together.
        let first = mesh.positions.len() as u32;
        mesh.positions.reserve(self.points.len());
        for p in self.points {
            mesh.positions.push(at(p)?);
        }
        mesh.points.push(TessellatedPoints {
            entity: piece.id,
            within: piece.within,
            link: None,
            points: (first..mesh.positions.len() as u32).collect(),
            normals: self.normals.iter().map(along).collect::<Option<_>>()?,
            colours: self.colours.iter().map(colour).collect::<Option<_>>()?,
            intensities: self
                .intensities
                .iter()
                .map(Param::as_f64)
                .collect::<Option<_>>()?,
        });
        Some(())
    }
}

/// The unit normal of the direction ratios `p`, zero where all three are.
fn normal(p: &Param) -> Option<Vec3> {
    let ratios = numbers(p)?;
    // By the greatest first: the square of a ratio can be out of the range of numbers.
    let most = ratios.iter().fold(0.0_f64, |most, r| most.max(r.abs()));
    if most == 0.0 {
        return Some(Vec3::ZERO);
    }
    let [x, y, z] = ratios.map(|r| r / most);
    Vec3::new(x, y, z).normalized().map(|n| *n)
}

/// The red, green and blue `p`.
fn colour(p: &Param) -> Option<[u8; 3]> {
    let [r, g, b] = p.as_list()? else {
        return None;
    };
    let one = |c: &Param| u8::try_from(c.as_i64()?).ok();
    Some([one(r)?, one(g)?, one(b)?])
}
