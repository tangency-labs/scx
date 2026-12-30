// Written for solidcorex. Apache-2.0.
//! Edges a solid keeps though they lie farther off their faces than a thousandth of its size.
//!
//! Some programs write a closed solid whose faces do not quite reach the edges between them. Such
//! a part comes in as a solid ([`Assembler::gaps`]): the gap is the accuracy of the edge it was
//! measured on, a [`Raise`](crate::Raise) and a [`Note::WideGap`](crate::Note::WideGap) name it, and
//! no surface is moved. The volume is then known to about the gap times the area of the faces that
//! lie off.
//!
//! What it may not do is hide a face or join two that do not belong together, so an edge is kept
//! only where
//!
//! - its gap is at most the body's size over [`WIDEST`];
//! - it and every other edge of its faces are longer than the gap (each one's box is, so a small
//!   closed circle is as short as it is wide);
//! - its faces' surfaces come together there ([`come_together`]): by their angle and their bends at
//!   points along it they meet within the widest gap, as the floor of a pocket and the face above
//!   it do not;
//! - the import's check of the whole body is then clean (`blocked` in `build.rs`): the edge, that
//!   wide, runs into nothing else.
//!
//! Any other such edge refuses the body as [`BuildError::GapPastBody`](crate::BuildError::GapPastBody).

use std::collections::BTreeMap;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Assembler, SolidOrSheet, edge_in_box};

/// The body's size over the widest gap an edge of a solid is kept with.
pub(super) const WIDEST: f64 = 50.0;

/// The most faces round an edge that is kept: two, or four where two lumps touch along it.
const MOST_FACES: usize = 4;

/// Where along an edge its faces' angle and bends are read, as shares of its range: its ends and
/// between them, not evenly, so that no quarter turn of a circle repeats another.
const READ_AT: [f64; 5] = [0.0, 0.23, 0.48, 0.71, 1.0];

impl Assembler<'_> {
    /// Whether the edge `curve` over `over` between the faces `faces` is kept though `gap`, the widest
    /// of its gaps from them, is past a thousandth of the body's `size`. `shortest` keeps each face's
    /// [`Self::shortest_side`], read once however many edges ask.
    pub(super) fn keeps_wide(
        &self,
        faces: &[(usize, Option<f64>)],
        (curve, over): (&Curve, Extent1d),
        [gap, size]: [f64; 2],
        shortest: &mut BTreeMap<usize, f64>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> bool {
        let widest = size / WIDEST;
        if self.kind != SolidOrSheet::Solid
            || !(2..=MOST_FACES).contains(&faces.len())
            || gap > widest
        {
            return false;
        }
        let mut surfaces = Vec::with_capacity(faces.len());
        for &(fi, _) in faces {
            let Some(f) = self.faces.get(fi) else {
                return false;
            };
            let short = shortest.entry(fi).or_insert_with(|| self.shortest_side(fi));
            if *short <= gap {
                return false;
            }
            surfaces.push(&f.surface);
        }
        READ_AT.into_iter().all(|share| {
            let t = over.min() + share * (over.max() - over.min());
            let side = if share < 1.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            let Some(along) = curve.tangent_dir(t, side) else {
                return false;
            };
            let at = curve.point(t);
            let stands: Option<Vec<_>> = surfaces
                .iter()
                .map(|s| Stand::of(s, at, along.as_vec(), budget, stop))
                .collect();
            stands.is_some_and(|stands| {
                stands.iter().enumerate().all(|(k, a)| {
                    let others = stands.iter().skip(k + 1);
                    others.into_iter().all(|b| come_together(a, b, widest))
                })
            })
        })
    }

    /// The longest side of the box of the face's shortest edge, by that side; 0 where an edge has no
    /// box, or there is no such face.
    fn shortest_side(&self, face: usize) -> f64 {
        let Some(face) = self.faces.get(face) else {
            return 0.0;
        };
        let side = |e| {
            let b = self.edges.by_id(e).and_then(edge_in_box)?;
            let s = b.size();
            Some(s.x.max(s.y).max(s.z))
        };
        let sides = face.loops.iter().flatten();
        sides.fold(f64::INFINITY, |least, &(e, _)| {
            least.min(side(e).unwrap_or(0.0))
        })
    }
}

/// How a surface stands beside a point of an edge: the point of it nearest that one, its normal
/// there, and how it bends across the edge about that normal.
struct Stand {
    foot: Point3,
    normal: Vec3,
    bend: f64,
}

impl Stand {
    /// `None` where the surface has no nearest point, normal or bend there, or the edge runs along
    /// its normal.
    fn of(s: &Surface, at: Point3, along: Vec3, budget: &mut Budget, stop: &Stop) -> Option<Self> {
        let foot = s.invert(at, None, None, budget, stop).ok()?.into_foot();
        let side = [Approach::Above; 2];
        let normal = s.normal(foot.at, side)?.as_vec();
        let bend = s
            .normal_curvature(foot.at, side, along.cross(normal))?
            .along;
        Some(Self {
            foot: s.point(foot.at),
            normal,
            bend,
        })
    }
}

/// Whether `a` and `b` meet within `widest` of the edge they are read beside. A step `t` across the
/// edge brings two surfaces nearer by their angle's sine times `t` and by half the difference of
/// their bends times `t` squared, so that at `widest` must make up for how far apart they stand.
/// Two parallel planes, or two all but equal rounds, never do. A round that runs into a plane
/// smoothly is off it by its gap whether it cuts it or not: its bend is what tells it from a floor
/// below a lid.
fn come_together(a: &Stand, b: &Stand, widest: f64) -> bool {
    let between = a.foot - b.foot;
    let apart = between.dot(a.normal).abs().max(between.dot(b.normal).abs());
    let sine = a.normal.cross(b.normal).length();
    let turned = if a.normal.dot(b.normal) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let bends = (a.bend - turned * b.bend).abs();
    apart <= widest * sine + 0.5 * bends * widest * widest
}
