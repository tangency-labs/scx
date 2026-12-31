// Written for solidcorex. Apache-2.0.
//! A level top in several faces made one for the blend that ends on it, and parted again after (row
//! `PF12983`): a split is no feature of the solid, and the blend is the one of the top in one piece.
//!
//! **Taken out** where the faces beside it are one plane to the rounding of their records, or nets proved to
//! lie on one within the approximation tolerance, on the record of that plane, or refused by name ([`BackError::NotOne`]). The vertex at a split's other end goes
//! too where it only parts one line then.
//!
//! **Drawn again** on what the level face becomes. In an inside corner the fill's end goes with the level
//! face, and the split ends within it, at the corner: it goes on from there to the blend, straight on where
//! that leads through the fill, else midway between the two walls.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::{Rise, unit};
use crate::flat::Flats;
use crate::insert::spend_units;
use crate::own_splits::{lies_on_by, one_point_set, put_by};
use crate::split_back::{BackError, Drawn, MayGo, PutBack};
use crate::split_support::{finished, survivors};
use crate::{BlendAsk, InsertError};

/// How far past the blend's chord a split is drawn on, so that it ends beyond the face.
const PAST: f64 = 1e-3;

/// `body` with the splits of the level tops at the ends `up` out, for `asks`; a refusal of the finished copy
/// names `first`. With it each split as it was, for what is left of it to come from.
///
/// # Errors
///
/// [`InsertError::SplitBack`] where one can't be taken out, a spent budget and a stop.
// perf: PF12983: a merge and at most one join a split, one pass over the body's edges for the copy, and the
// curves of the two faces beside each split where they are not on equal records
pub(crate) fn whole(
    body: &Brep,
    asks: &[BlendAsk],
    (up, first): (&[Rise], FaceId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(PutBack, Vec<Drawn>), InsertError> {
    for _ in body.edges() {
        crate::opening::pay(budget, cx.stop)?;
    }
    let mut picks: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        crate::opening::pay(budget, cx.stop)?;
        picks.insert(e);
    }
    let mut draft = body.edit();
    let mut old: Vec<Drawn> = Vec::new();
    let mut took: Vec<(FaceId, FaceId)> = Vec::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut drawn: Vec<(FaceId, Vec<Cut>)> = Vec::new();
    for rise in up {
        let mut cuts = Vec::new();
        let mut on = rise.face;
        let mut far = Vec::new();
        for &split in &rise.splits {
            crate::opening::pay(budget, cx.stop)?;
            // one that runs from one such end to another is out already, and drawn from there
            if gone.contains(&split) {
                continue;
            }
            let refused = |face| InsertError::SplitBack {
                face,
                cause: BackError::NotOne,
            };
            let faces: Vec<FaceId> = draft
                .edge(split)
                .into_iter()
                .flat_map(scx_brep::Edge::fins)
                .map(|f| f.face)
                .collect();
            let &[f, g] = faces.as_slice() else {
                return Err(refused(rise.face));
            };
            let (keep, put_on) = (f.min(g), f.max(g));
            let on_one = match (draft.face(keep), draft.face(put_on)) {
                (Some(a), Some(b)) => {
                    spend_units(budget, cx.stop, net_len(a.surface()))?;
                    a.surface() == b.surface()
                }
                _ => return Err(refused(keep)),
            };
            if !on_one {
                on_a_plane(body, [keep, put_on], &mut draft, budget, cx)?
                    .ok_or_else(|| refused(put_on))?;
            }
            let merge = draft
                .merge_faces_across(split, &BTreeSet::new(), cx.doc)
                .map_err(|_| refused(put_on))?;
            // where the two meet along more edges than this one, those are no splits at the end
            if merge.removed != [split] {
                return Err(refused(put_on));
            }
            gone.insert(split);
            took.push((merge.absorbed, merge.survivor));
            on = merge.survivor;
            let Some(edge) = body.edge(split) else {
                continue;
            };
            far.extend(edge.ends().into_iter().filter(|w| *w != rise.v));
            if let EdgeShape::Curve { curve, interval } = edge.shape() {
                spend_units(budget, cx.stop, curve_len(curve, *interval))?;
                cuts.push(Cut::over(curve.clone(), *interval));
                old.push(Drawn {
                    split,
                    curve: curve.clone(),
                    interval: *interval,
                    far: None,
                });
                if rise.fill
                    && let Some(more) = on_through(body, rise, (split, curve, *interval))
                {
                    cuts.push(more);
                }
            }
        }
        for w in far {
            if joined(&picks, w, &mut draft, budget, cx)?
                && let Some(at) = body.vertex(w).map(scx_brep::Vertex::point)
            {
                for d in &mut old {
                    crate::opening::pay(budget, cx.stop)?;
                    let ends = body.edge(d.split).map(scx_brep::Edge::ends);
                    if ends.is_some_and(|e| e.contains(&w)) {
                        d.far = Some((w, at));
                    }
                }
            }
        }
        if !cuts.is_empty() {
            drawn.push((on, cuts));
        }
    }
    // the merges are gone over here and for the finished copy, whose asks are read once
    spend_units(budget, cx.stop, 2 * took.len() as u64 + asks.len() as u64)?;
    let into = survivors(&took);
    let mut floors: BTreeMap<FaceId, Vec<Cut>> = BTreeMap::new();
    for (f, cuts) in drawn {
        spend_units(budget, cx.stop, cuts.len() as u64)?;
        let f = into.get(&f).copied().unwrap_or(f);
        floors.entry(f).or_default().extend(cuts);
    }
    let on = finished(draft, &took, asks, cx).ok_or(InsertError::SplitBack {
        face: first,
        cause: BackError::NotOne,
    })?;
    let back = PutBack {
        on,
        floors: floors.into_iter().collect(),
        may_go: MayGo::Renamed,
    };
    Ok((back, old))
}

/// How many numbers a comparison or a copy of `s` reads: the poles of its net.
fn net_len(s: &Surface) -> u64 {
    match s {
        Surface::Nurbs(n) => n.points().points().len() as u64,
        Surface::Procedural(p) => p.net().points().points().len() as u64,
        _ => 1,
    }
}

/// The same of `curve` over `interval`, by its spans.
fn curve_len(curve: &Curve, interval: Extent1d) -> u64 {
    1 + curve.spans_over(interval.min(), interval.max()) as u64
}

/// Puts the faces `pair` of `draft` on the plane of one of them: a plane one is on, else the one the first,
/// a net, is proved to be. `None` where a face is not proved to lie on it.
///
/// # Errors
///
/// A spent budget and a stop.
fn on_a_plane(
    body: &Brep,
    pair: [FaceId; 2],
    draft: &mut scx_brep::Draft,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<()>, InsertError> {
    let now = |f: FaceId, draft: &scx_brep::Draft| draft.face(f).map(|f| f.surface().clone());
    // (each is copied, compared, restricted and read; and the uses of its face are gone over)
    for f in pair {
        let net = draft.face(f).map_or(0, |f| net_len(f.surface()));
        spend_units(budget, cx.stop, 4 * net)?;
        for l in body.face(f).into_iter().flat_map(scx_brep::Face::loops) {
            spend_units(budget, cx.stop, 1 + l.len() as u64)?;
        }
        for l in draft.face(f).into_iter().flat_map(scx_brep::Face::loops) {
            spend_units(budget, cx.stop, 1 + l.len() as u64)?;
        }
    }
    let stored = pair
        .into_iter()
        .filter_map(|f| now(f, draft))
        .find(|s| matches!(s, Surface::Plane(_)));
    let plane = match stored {
        Some(plane) => plane,
        None => match Flats::default().plane(body, pair[0], 0, budget, cx)? {
            Some(p) => Surface::Plane(p),
            None => return Ok(None),
        },
    };
    for f in pair {
        crate::insert::spend(budget, cx.stop)?;
        let (Some(own), Some(face)) = (now(f, draft), body.face(f)) else {
            return Ok(None);
        };
        if own == plane {
            continue;
        }
        let bound = match own {
            Surface::Plane(_) => {
                one_point_set(face, face, &own, &plane).map(scx_num::units::Resolution::zone)
            }
            _ => lies_on_by(face, &plane, budget, cx)?,
        };
        let Some(bound) = bound else {
            return Ok(None);
        };
        if put_by(draft, f, (&plane, bound), budget, cx)?.is_none() {
            return Ok(None);
        }
    }
    Ok(Some(()))
}

/// Takes the vertex `w` out of `draft` where it is left with two edges of one curve, none of `picks` among them;
/// whether it did.
///
/// # Errors
///
/// A spent budget and a stop.
fn joined(
    picks: &BTreeSet<EdgeId>,
    w: VertexId,
    draft: &mut scx_brep::Draft,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut count = 0;
    let mut picked = false;
    for e in draft
        .vertex(w)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
    {
        crate::opening::pay(budget, cx.stop)?;
        count += 1;
        picked |= picks.contains(&e.id());
    }
    // where the two are not one curve it is a corner of the solid: the draft is unchanged
    Ok(count == 2 && !picked && draft.join_edges_at_anew(w, cx.doc).is_ok())
}

/// The line from the corner through the fill to its chord, and a little on: that of `split` run on past the
/// corner where it leads between the two walls, else the one midway between them.
fn on_through(
    body: &Brep,
    rise: &Rise,
    (split, curve, interval): (EdgeId, &Curve, Extent1d),
) -> Option<Cut> {
    let at = body.vertex(rise.v)?.point();
    let [f, g] = rise.feet;
    let ends = body.edge(split)?.ends();
    let start = ends.first() == Some(&rise.v);
    let t = if start {
        interval.min()
    } else {
        interval.max()
    };
    let side = if start {
        scx_nurbs::Approach::Above
    } else {
        scx_nurbs::Approach::Below
    };
    let along = Vec3::from(curve.tangent_dir(t, side)?) * if start { -1.0 } else { 1.0 };
    let straight = unit(along).and_then(|d| Some((d, crosses(d, f, g)?)));
    let (way, long) = if let Some(way) = straight {
        way
    } else {
        let d = unit(f + g)?;
        (d, crosses(d, f, g)?)
    };
    let line = Line::new(at, way).ok()?;
    Some(Cut::over(
        Curve::Line(line),
        Extent1d::new(0.0, long + PAST)?,
    ))
}

/// How far from the corner the unit `d` meets the chord between the feet `f` and `g`; `None` where it leads
/// by neither between them.
fn crosses(d: Vec3, f: Vec3, g: Vec3) -> Option<f64> {
    // d s = f (1 - k) + g k
    let n = f.cross(g);
    let nn = n.dot(n);
    let (a, b) = (d.cross(g).dot(n) / nn, f.cross(d).dot(n) / nn);
    (a > 1e-9 && b > 1e-9).then(|| 1.0 / (a + b))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_split_goes_on_to_the_chord_only_between_the_walls() {
        let (f, g) = (Vec3::new(4.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0));
        let near = |a: Option<f64>, b: f64| assert!((a.unwrap() - b).abs() < 1e-12, "{a:?}");
        let d = 0.5f64.sqrt();
        near(crosses(Vec3::new(d, d, 0.0), f, g), 4.0 / 3.0 / d);
        near(crosses(Vec3::new(d, d, 0.0), g, f), 4.0 / 3.0 / d);
        for (x, y) in [(1.0, 0.0), (0.0, 1.0), (-d, d), (d, -d), (-d, -d)] {
            assert_eq!(crosses(Vec3::new(x, y, 0.0), f, g), None);
        }
    }
}
