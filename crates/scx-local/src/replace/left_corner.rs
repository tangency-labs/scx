// Written for solidcorex. Apache-2.0.
//! The corner a parted touch leaves to walls that all stay (row PF11531).
//!
//! One vertex stands for a corner and the line it touches while the two are within the resolution, and
//! then it is off one of them. Parted ([`crate::part`]), each is its own again. A side with a moved face
//! is placed by the replacement; one whose faces all stay is placed by nothing, and a bar's corner would
//! be left where the touch had it, off the bar's own planes. So it is put where they meet, if that is the
//! resolution or more clear of the faces that moved away. Nearer, the two would be too close to be two,
//! and the corner stays where the one vertex stood, within the resolution of its planes.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Draft, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::reach::three_planes;
use crate::error::LocalError;
use crate::runs_on::Meter;

/// A parted corner that goes back on its planes.
struct Corner {
    at: VertexId,
    /// Its three edges, each by the end that stops there.
    edges: [(EdgeId, usize); 3],
    /// The three faces between them.
    faces: BTreeSet<FaceId>,
    to: Point3,
    rounding: f64,
}

/// A use of an edge by a face: its loop, and its place there.
type Place = [usize; 2];

/// Puts each vertex of `split` on its planes where it is a corner of three straight edges between three
/// plane faces of `body` that all stay, and stands off them by more than rounding and no more than one
/// vertex may. Its edges end there, each on the line of its two planes. Any other is left as it is.
///
/// `split` holds, for each vertex parted, that vertex and those made from it, `ends` the ends of the
/// draft's edges at them, and `new` the moved faces' surfaces. The ends are read once, the uses of each face
/// beside a corner once, and each such face is written once, a unit an item, paid before it is touched.
///
/// # Errors
///
/// The meter's. The draft may then hold part of the corners, and is not to be finished.
pub(crate) fn put(
    body: &Brep,
    draft: &mut Draft,
    split: &[Vec<VertexId>],
    ends: &BTreeMap<EdgeId, [VertexId; 2]>,
    new: &BTreeMap<FaceId, Surface>,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    let mut stops: BTreeMap<VertexId, Vec<(EdgeId, usize)>> = BTreeMap::new();
    for &w in split.iter().flatten() {
        meter.spend(1)?;
        stops.insert(w, Vec::new());
    }
    for (&e, at) in ends {
        meter.spend(1)?;
        for (k, w) in at.iter().enumerate() {
            if let Some(stop) = stops.get_mut(w) {
                stop.push((e, k));
            }
        }
    }
    let mut corners = Vec::new();
    for parted in split {
        let three = |w: &VertexId| -> Option<(VertexId, [(EdgeId, usize); 3])> {
            Some((*w, stops.get(w)?.as_slice().try_into().ok()?))
        };
        let threes: Vec<_> = parted.iter().filter_map(three).collect();
        let (Some(&v), false) = (parted.first(), threes.is_empty()) else {
            continue;
        };
        let Some(left) = moved_at(body, v, new, meter)? else {
            continue;
        };
        for (w, edges) in threes {
            corners.extend(corner(body, draft, (w, edges), &left, new, meter)?);
        }
    }
    if corners.is_empty() {
        return Ok(());
    }
    let mine: BTreeSet<EdgeId> = (corners.iter())
        .flat_map(|c| c.edges.iter().map(|e| e.0))
        .collect();
    let beside: BTreeSet<FaceId> = corners.iter().flat_map(|c| c.faces.clone()).collect();
    let mut uses: BTreeMap<(FaceId, EdgeId), Vec<Place>> = BTreeMap::new();
    for &f in &beside {
        let Some(face) = draft.face(f) else {
            continue;
        };
        for (l, lp) in face.record().loops.iter().enumerate() {
            for (i, u) in lp.uses.iter().enumerate() {
                meter.spend(1)?;
                if mine.contains(&u.edge) {
                    uses.entry((f, u.edge)).or_default().push([l, i]);
                }
            }
        }
    }
    let mut images: BTreeMap<FaceId, BTreeMap<Place, UseGeom>> = BTreeMap::new();
    for c in &corners {
        let read: usize = (c.edges.iter())
            .flat_map(|e| c.faces.iter().filter_map(|&f| uses.get(&(f, e.0))))
            .map(Vec::len)
            .sum();
        meter.spend(c.edges.len() + read)?;
        // One whose edges do not run there is left as it is.
        if let Some((runs, on)) = fitted(body, draft, c, &uses) {
            for (e, (line, interval)) in runs {
                if let Some(edge) = draft.edge_mut(e) {
                    edge.shape = EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval,
                    };
                }
            }
            if let Some(w) = draft.vertex_mut(c.at) {
                w.point = c.to;
            }
            for (f, at, image) in on {
                images.entry(f).or_default().insert(at, image);
            }
        }
    }
    for (f, on) in images {
        // The first write copies the face's record.
        let copied = (draft.face(f)).map_or(0, |x| {
            x.record().loops.iter().map(|l| l.uses.len()).sum::<usize>()
        });
        meter.spend(copied)?;
        let Some(face) = draft.face_mut(f) else {
            continue;
        };
        for ([l, i], image) in on {
            if let Some(u) = (face.loops.get_mut(l)).and_then(|l| l.uses.get_mut(i)) {
                u.geom = image;
            }
        }
    }
    Ok(())
}

/// The new planes of the moved faces at the vertex `v` of `body`; `None` where one moves onto no plane.
fn moved_at<'n>(
    body: &Brep,
    v: VertexId,
    new: &'n BTreeMap<FaceId, Surface>,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<&'n Plane>>, LocalError> {
    let mut left: BTreeMap<FaceId, &Plane> = BTreeMap::new();
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        meter.spend(e.fins().len())?;
        for f in e.fins().map(|f| f.face) {
            match new.get(&f) {
                Some(Surface::Plane(p)) => {
                    left.insert(f, p);
                }
                Some(_) => return Ok(None),
                None => {}
            }
        }
    }
    Ok(Some(left.into_values().collect()))
}

/// The vertex `w`, where three `edges` end, as a corner that goes back on its planes; `None` where it is
/// none, or that place is nearer than the resolution to one of the planes `left`.
fn corner(
    body: &Brep,
    draft: &Draft,
    (w, edges): (VertexId, [(EdgeId, usize); 3]),
    left: &[&Plane],
    new: &BTreeMap<FaceId, Surface>,
    meter: &mut Meter<'_>,
) -> Result<Option<Corner>, LocalError> {
    let mut faces = BTreeSet::new();
    for (e, _) in edges {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        meter.spend(edge.fins().len())?;
        faces.extend(edge.fins().map(|f| f.face));
    }
    if faces.len() != 3 || faces.iter().any(|f| new.contains_key(f)) {
        return Ok(None);
    }
    meter.spend(left.len())?;
    let place = || -> Option<(Point3, f64)> {
        let mut planes = faces.iter().map(|&f| match body.face(f)?.surface() {
            Surface::Plane(p) => Some(p.frame()),
            _ => None,
        });
        let frames = [planes.next()??, planes.next()??, planes.next()??];
        let old = draft.vertex(w)?.point();
        // Measured about the old place, so that no coordinate far from the origin is multiplied.
        let normals = frames.map(|p| p.z().as_vec());
        let heights = frames.map(|p| (p.origin() - old).dot(p.z().as_vec()));
        let by: Vec3 = three_planes(normals, heights)?;
        let size = old.to_array().iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let rounding = rounding_of_copies(size).mm();
        let off = by.length();
        if off.is_nan() || off <= rounding || off > body.resolution().xsect().mm() {
            return None;
        }
        let to = old + by;
        let clear = left.iter().all(|p| {
            let off = (to - p.frame().origin()).dot(p.frame().z().as_vec()).abs();
            off + 2.0 * rounding >= body.resolution().zone().mm()
        });
        clear.then_some((to, rounding))
    };
    Ok(place().map(|(to, rounding)| Corner {
        at: w,
        edges,
        faces,
        to,
        rounding,
    }))
}

/// The lines of a corner's edges, and the image of each at its place in a face.
type Fitted = (
    BTreeMap<EdgeId, (Line, Extent1d)>,
    Vec<(FaceId, Place, UseGeom)>,
);

/// How the edges of `c` run to its new place, and their images on its faces, lines of the same parameter,
/// at the places `uses`. `None` where one is no such line.
fn fitted(
    body: &Brep,
    draft: &Draft,
    c: &Corner,
    uses: &BTreeMap<(FaceId, EdgeId), Vec<Place>>,
) -> Option<Fitted> {
    let mut runs = BTreeMap::new();
    for end in c.edges {
        runs.insert(end.0, run(body, draft, end, c.to, c.rounding)?);
    }
    let mut on = Vec::new();
    for &f in &c.faces {
        let face = draft.face(f)?;
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        for (&e, (line, interval)) in &runs {
            for &[l, i] in uses.get(&(f, e)).into_iter().flatten() {
                let UseGeom::Pcurve {
                    curve: Curve2::Line(_),
                    ..
                } = face.record().loops.get(l)?.uses.get(i)?.geom
                else {
                    return None;
                };
                let image = UseGeom::Pcurve {
                    curve: Curve2::Line(image(plane, line)?),
                    interval: *interval,
                };
                on.push((f, [l, i], image));
            }
        }
    }
    Some((runs, on))
}

/// The edge `e` of two planes as it ends in the corner `to`, its end `k`: its own line where that passes
/// there, and else the line of the planes, whose parameter is the old one's. (Run to the shared vertex,
/// the old line may lean.) `None` where the edge is not straight, or its other end is off the line.
fn run(
    body: &Brep,
    draft: &Draft,
    (e, k): (EdgeId, usize),
    to: Point3,
    rounding: f64,
) -> Option<(Line, Extent1d)> {
    let edge = draft.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(own),
        ..
    } = &edge.geometry().shape
    else {
        return None;
    };
    let far = draft.vertex(*edge.geometry().ends.get(1 - k)?)?.point();
    let at = |line: &Line, p: Point3| {
        let along = line.direction();
        (p - line.origin()).dot(along) / along.dot(along)
    };
    let t = at(own, to);
    let line = if own.point(t).distance(to) <= 4.0 * rounding {
        *own
    } else {
        let mut normals =
            (body.edge(e)?.fins()).filter_map(|f| match body.face(f.face)?.surface() {
                Surface::Plane(p) => Some(p.frame().z().as_vec()),
                _ => None,
            });
        let along = normals.next()?.cross(normals.next()?);
        let speed = own
            .direction()
            .length()
            .copysign(along.dot(own.direction()));
        let along = along * (speed / along.length());
        Line::new(to - along * t, along).ok()?
    };
    let end = at(&line, far);
    if line.point(end).distance(far) > body.resolution().zone().mm() {
        return None;
    }
    let run = if k == 0 {
        Extent1d::new(t, end)
    } else {
        Extent1d::new(end, t)
    };
    Some((line, run?))
}

/// `line` in the coordinates of the plane it lies on.
fn image(plane: &Plane, line: &Line) -> Option<Line2> {
    let frame = plane.frame();
    let flat = |v: Vec3| Vec2::new(v.dot(frame.x().as_vec()), v.dot(frame.y().as_vec()));
    let from = flat(line.origin() - frame.origin());
    Line2::new(Point2::new(from.x, from.y), flat(line.direction())).ok()
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_planar::{Region, Segment};

    use super::*;

    /// How far over its planes each corner of the top stands, and how high the top is, mm.
    const OFF: f64 = 3e-6;
    const HIGH: f64 = 5.0;

    /// A prism of `n` sides, the corners of its top `OFF` over it, with those corners by angle, each a
    /// vertex parted, and the ends of every edge.
    #[allow(clippy::type_complexity)]
    fn prism(n: u32) -> (Brep, Vec<Vec<VertexId>>, BTreeMap<EdgeId, [VertexId; 2]>) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at = |i: u32| {
            let turn = std::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            Point2::new(10.0 * fmath::cos(turn), 10.0 * fmath::sin(turn))
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(HIGH));
        let mut draft = extrude(&region, &frame, span, cx).unwrap().body.edit();
        let mut top: Vec<(f64, VertexId)> = (draft.vertices())
            .filter(|v| v.point().z > 1.0)
            .map(|v| (fmath::atan2(v.point().y, v.point().x), v.id()))
            .collect();
        top.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, v) in &top {
            draft.vertex_mut(*v).unwrap().point.z += OFF;
        }
        let body = draft.finish(&doc).unwrap().0;
        let ends = body.edges().map(|e| (e.id(), e.ends())).collect();
        (body, top.iter().map(|v| vec![v.1]).collect(), ends)
    }

    /// The vertices of `split` still off their planes once [`put`] has run, and its work.
    fn left(
        (body, split, ends): &(Brep, Vec<Vec<VertexId>>, BTreeMap<EdgeId, [VertexId; 2]>),
        new: &BTreeMap<FaceId, Surface>,
        spoil: impl FnOnce(&mut Draft),
        (grant, stop): (u64, &Stop),
    ) -> Result<(Vec<VertexId>, u64), LocalError> {
        let mut draft = body.edit();
        spoil(&mut draft);
        let mut budget = Budget::new(grant);
        let mut meter = Meter::new(&mut budget, stop);
        put(body, &mut draft, split, ends, new, &mut meter)?;
        let at = |w: &VertexId| draft.vertex(*w).unwrap().point().z - HIGH;
        let last = split.iter().filter_map(|s| s.last());
        let off = last.filter(|w| at(w).abs() > 1e-12).copied().collect();
        Ok((off, budget.used()))
    }

    const fn as_it_is(_: &mut Draft) {}

    /// All the corners of one outline go back on their planes, and twice as many cost twice as much: the
    /// outline is walked once for them all, and not once a corner.
    #[test]
    fn the_corners_of_one_outline_are_put_in_one_walk() {
        for n in [8, 16, 32, 64] {
            let made = prism(n);
            let (off, work) =
                left(&made, &BTreeMap::new(), as_it_is, (u64::MAX, &Stop::new())).unwrap();
            assert_eq!(off, []);
            // A corner: itself, 3 ends, 6 fins to read what moved and 6 for its faces, 5 uses of the
            // outline and the sides, 3 edges with their 6 uses, and 5 uses written.
            assert_eq!(work, 35 * u64::from(n));
        }
    }

    /// One corner missed at the last test, by an edge whose other end is off its line, or by the plane that
    /// moved, stays where it was. The others are put, for no more work.
    #[test]
    fn a_late_miss_leaves_its_corner_alone() {
        let made = prism(16);
        let (body, split, ends) = &made;
        let last = split.last().unwrap()[0];
        let foot = (ends.values())
            .find_map(|&[a, b]| {
                let other = if a == last { b } else { a };
                let low = body.vertex(other).unwrap().point().z < 1.0;
                ((a == last || b == last) && low).then_some(other)
            })
            .unwrap();
        let aside = |d: &mut Draft| d.vertex_mut(foot).unwrap().point.x += 1.5e-5;
        let all = (u64::MAX, &Stop::new());
        let (off, work) = left(&made, &BTreeMap::new(), aside, all).unwrap();
        assert_eq!(off, [last]);
        assert_eq!(work, 35 * 16);

        // The last corner parted from its foot, whose floor now stands a third of the resolution off it.
        let floor = (body.faces())
            .find(|f| f.uses().all(|u| u.start().point().z < 1.0))
            .unwrap();
        let near = Frame::new(Point3::new(0.0, 0.0, HIGH + OFF), Vec3::Z, Vec3::X).unwrap();
        let new = BTreeMap::from([(floor.id(), Surface::Plane(Plane::new(near)))]);
        let mut split = split.clone();
        split.last_mut().unwrap().insert(0, foot);
        let made = (body.clone(), split, ends.clone());
        let (off, _) = left(&made, &new, as_it_is, all).unwrap();
        assert_eq!(off, [last]);
    }

    /// Every grant too small, and a stop, is the answer, and never a corner left alone.
    #[test]
    fn a_halt_is_an_error() {
        let made = prism(8);
        let new = BTreeMap::new();
        let all = 35 * 8;
        assert!(left(&made, &new, as_it_is, (all, &Stop::new())).is_ok());
        for grant in 0..all {
            let short = left(&made, &new, as_it_is, (grant, &Stop::new()));
            assert_eq!(
                short.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{grant} units"
            );
        }
        let stop = Stop::new();
        stop.set();
        let stopped = left(&made, &new, as_it_is, (u64::MAX, &stop));
        assert_eq!(stopped, Err(LocalError::Stopped));
    }
}
