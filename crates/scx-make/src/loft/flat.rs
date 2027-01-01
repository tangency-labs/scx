// Written for solidcorex. Apache-2.0.
//! The loft of two sections of lines whose every wall is flat, made as the polyhedron it is
//! (task `CO33`, research 74 "CO33 as built").
//!
//! The skin through two sections is of degree 1 across them, and a section of lines is of
//! degree 1 along it, so each wall is the bilinear patch on its four corners: a point of it
//! is a convex combination of the corners, and it lies within the corners' largest offset
//! from any plane of that plane. Where that offset, from the plane through the wall's
//! centroid along its area vector, is within the document's zone, the plane stands for the
//! wall (the rule a procedural face's net is read by), the wall's edges are the straight
//! lines between its corners, and the body is a [`polyhedron`]: the planes the truth has
//! (a tapered duct's trapezoids, a frustum's sides) in place of bilinear NURBS that are flat.
//! This is the pin's `planar_sides` (`solidcore-ops` `loft`), with its decision read by one
//! rule against the zone in place of three absolute and relative tests, and no stitch: the
//! polyhedron is built with its topology known.
//!
//! Any other loft (more sections, an arc, a square end, a wall off its plane, a wall with no
//! area) is not taken here, before any work is done: the skin makes it.

use scx_brep::op::Cx;
use scx_num::vector3d::{Point3, Vec3};

use super::build::{LoftCertificate, LoftEnd, LoftFaces, Plan};
use crate::error::MakeError;
use crate::{Made, polyhedron};

/// The loft `plan` as a polyhedron when it is two sections of lines whose every wall is flat
/// within the zone; `None` when it is not, for the skin to make.
///
/// # Errors
///
/// The polyhedron's own refusals and defects, which the checks here leave none of but a
/// table running out of ids.
pub(super) fn flat(plan: &Plan, cx: &mut Cx<'_>) -> Result<Option<Made<LoftFaces>>, MakeError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    if plan.placed.len() != 2 {
        return Ok(None);
    }
    if !plan.ends.iter().all(LoftEnd::is_free) {
        return Ok(None);
    }
    // A side drawn in parts is one wall, cut into a face for each of them.
    if corners(plan, 0, &[]).is_none() || corners(plan, 1, &[]).is_none() {
        return Ok(None);
    }
    let cuts = plan.drawn_walls(cx)?;
    let starts = cuts.us.split_last().map_or(&[][..], |(_, starts)| starts);
    let (Some(bottom), Some(top)) = (corners(plan, 0, starts), corners(plan, 1, starts)) else {
        return Ok(None);
    };
    let n = bottom.len();
    if n < 3 || top.len() != n {
        return Ok(None);
    }
    // A corner the two sections share (PF3059): its ruling has no length, so it is one corner
    // of the body. A wall between two shared corners collapses onto the edge the caps share and
    // has no face; one with a shared corner is the triangle on its other three.
    let met: Vec<bool> = bottom
        .iter()
        .zip(&top)
        .map(|(a, b)| a.distance(*b) <= zone)
        .collect();
    let mut corners: Vec<Point3> = bottom.clone();
    let mut up = Vec::with_capacity(n);
    for (j, (&p, &shared)) in top.iter().zip(&met).enumerate() {
        if shared {
            up.push(j);
        } else {
            up.push(corners.len());
            corners.push(p);
        }
    }
    let above = |j: usize| up.get(j % n).copied().unwrap_or(j % n);
    let wall = |j: usize| {
        let mut ring = vec![j, (j + 1) % n, above(j + 1), above(j)];
        ring.dedup();
        if ring.len() > 1 && ring.first() == ring.last() {
            ring.pop();
        }
        ring
    };
    // The walls kept, by index: a collapsed one is left out of the faces and the sources.
    let kept: Vec<usize> = (0..n).filter(|&j| wall(j).len() >= 3).collect();
    // A flat wall with an area; the rings' volume gives their sense.
    let mut six_volume = 0.0;
    let mut rings: Vec<Vec<usize>> = Vec::with_capacity(n + 2);
    rings.push((0..n).rev().collect());
    rings.push(up.clone());
    rings.extend(kept.iter().map(|&j| wall(j)));
    let mean = centroid(&corners, &(0..corners.len()).collect::<Vec<_>>());
    for (k, ring) in rings.iter().enumerate() {
        let c = centroid(&corners, ring);
        let mut twice = Vec3::new(0.0, 0.0, 0.0);
        for (&i, &j) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let (Some(&p), Some(&q)) = (corners.get(i), corners.get(j)) else {
                return Ok(None);
            };
            twice += (p - c).cross(q - c);
        }
        let area2 = twice.length();
        let Some(normal) = twice.normalized().map(Vec3::from) else {
            return Ok(None);
        };
        if area2 <= zone * zone {
            return Ok(None);
        }
        // The caps are the sections' own planes; a wall is flat or the skin's.
        if k >= 2 {
            let off = ring
                .iter()
                .filter_map(|&i| corners.get(i))
                .map(|&p| (p - c).dot(normal).abs())
                .fold(0.0, f64::max);
            if off > zone {
                return Ok(None);
            }
        }
        six_volume += area2 * (c - mean).dot(normal);
    }
    if !six_volume.is_finite() || six_volume == 0.0 {
        return Ok(None);
    }
    if six_volume < 0.0 {
        for ring in &mut rings {
            ring.reverse();
        }
    }
    let made = polyhedron(&corners, &rings, cx)?;
    let faces = made.faces.faces;
    let (Some(&start), Some(&end)) = (faces.first(), faces.get(1)) else {
        return Ok(None);
    };
    // A collapsed wall's pick carries to the start cap's edge between its two shared corners.
    let cap_uses = || {
        made.body
            .face(start)
            .into_iter()
            .flat_map(scx_brep::Face::loops)
            .flat_map(scx_brep::Loop::uses)
    };
    let mut collapsed = Vec::new();
    for j in (0..n).filter(|j| !kept.contains(j)) {
        let (Some(&a), Some(&b)) = (corners.get(j), corners.get((j + 1) % n)) else {
            return Ok(None);
        };
        let Some(e) = cap_uses().find(|u| {
            let [p, q] = [u.start().point(), u.end().point()];
            (p == a && q == b) || (p == b && q == a)
        }) else {
            return Ok(None);
        };
        collapsed.push((cuts.wall(j), e.edge().id()));
    }
    Ok(Some(Made {
        body: made.body,
        faces: LoftFaces {
            start: Some(start),
            end: Some(end),
            walls: faces.get(2..).unwrap_or_default().to_vec(),
            sources: cuts
                .sources(&plan.sources)
                .iter()
                .map(|walls| kept.iter().filter_map(|&j| walls.get(j).cloned()).collect())
                .collect(),
            collapsed,
            // The sections are the caps' own edges, exactly.
            certificate: LoftCertificate {
                through: 0.0,
                wires: 2,
                spans: Vec::new(),
                held: Vec::new(),
                limited: None,
            },
            warnings: plan.warnings.clone(),
        },
    }))
}

/// The points of section `k` at `us`, wall `j`'s part of it over `[j, j + 1]`; `None` when a wall's
/// part of it is not one line.
fn corners(plan: &Plan, k: usize, us: &[f64]) -> Option<Vec<Point3>> {
    let c = plan.curves.curve(k)?;
    let (points, walls) = (c.points(), plan.walls());
    let lines = c.degree() == 1 && !c.is_rational() && points.len() == walls + 1;
    let at = |&u: &f64| {
        let wall = u.floor();
        let from = Point3::from_array(*points.get(wall as usize)?);
        if u == wall {
            return Some(from);
        }
        let to = Point3::from_array(*points.get(wall as usize + 1)?);
        Some(from + (to - from) * (u - wall))
    };
    lines.then(|| us.iter().map(at).collect()).flatten()
}

fn centroid(corners: &[Point3], ring: &[usize]) -> Point3 {
    let k = ring.len().max(1) as f64;
    let s = ring
        .iter()
        .filter_map(|&i| corners.get(i))
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + (*p - Point3::ORIGIN));
    Point3::ORIGIN + s / k
}
