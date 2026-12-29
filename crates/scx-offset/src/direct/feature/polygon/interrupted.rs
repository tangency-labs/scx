// Written for solidcorex. Apache-2.0.
//! A later turn starts from the committed, clipped walls. A proposed
//! blank is only a hypothesis. Require that cutting it at the *old*
//! planes gives the input in both directions before using the new ones.
use super::super::super::{shoulder, tick, topology};
use super::super::{bore, construction, finish, subtract_section};
use super::{
    BTreeSet, Brep, Cx, Done, FaceId, Frame, Moved, OffsetError, Point3, Request, Section, Surface,
    pairs,
};
use scx_brep::{FaceSide, Origin, op::Report};
use scx_num::{budget::Budget, frame::Sense, units::Length, vector2d::Point2, vector3d::Vec3};
use scx_planar::{Region, Segment};
use std::collections::BTreeMap;

/// Pieces of one oriented support.
struct Side {
    frame: Frame,
    outward: Vec3,
    ids: Vec<FaceId>,
}
struct Bore {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    ids: Vec<FaceId>,
}
struct Blank {
    caps: [Side; 2],
    sides: Vec<Side>,
    bores: Vec<Bore>,
    cut: Vec<Side>,
    open: bool,
}

const EPS: f64 = 128. * f64::EPSILON;

fn order(sides: &mut [Side]) -> Option<()> {
    let first = sides.first()?.outward;
    let axis = sides
        .iter()
        .map(|s| first.cross(s.outward))
        .max_by(|a, b| a.length().total_cmp(&b.length()))?
        .length_and_unit()?
        .1
        .as_vec();
    let across = axis.cross(first);
    sides.sort_by(|a, b| {
        let angle = |s: &Side| scx_num::fmath::atan2(s.outward.dot(across), s.outward.dot(first));
        angle(a).total_cmp(&angle(b))
    });
    pairs(sides)
        .all(|(a, b)| a.outward.cross(b.outward).dot(axis) > EPS)
        .then_some(())
}

/// The two sides face one another and the third plane cuts across
/// both of them. The third need not be perpendicular to the sides.
fn terminal(walls: &[Side], gap: f64) -> Option<usize> {
    let [a, b, c] = walls else {
        return None;
    };
    [(a, b, c), (b, c, a), (c, a, b)]
        .iter()
        .position(|(end, a, b)| {
            (a.outward + b.outward).length() <= EPS
                && (b.frame.origin() - a.frame.origin()).dot(a.outward) > gap
                && end.outward.cross(a.outward).length() > EPS
        })
}

/// A rigid request carries the material side too. A replacement has
/// no such orientation. Continue the old side through the shorter
/// turn and leave a tie to the local edit.
fn direction(into: Vec3, target: &Frame, request: Request<'_>) -> Option<Vec3> {
    let normal = target.z().as_vec();
    let carried = match request {
        Request::Motion(by) => by.rigid()?.apply_vec(into),
        Request::Supports(_) => into,
    };
    let dot = carried.dot(normal);
    (dot.abs() > EPS).then_some(normal * dot.signum())
}

/// A replacement may carry a rigid turn even though the charts have
/// been independently reoriented. Three non-collinear anchors fix its
/// rotation, including past a right angle. Use them only when their
/// map carries every origin and every plane normal line together.
fn anchored(old: &[Frame], new: &[Frame], into: Vec3, zone: f64) -> Option<Vec3> {
    let locate = |planes: &[Frame]| {
        let [a, b, c] = planes else {
            return None;
        };
        let u = a.origin() - b.origin();
        let v = c.origin() - b.origin();
        Frame::new(b.origin(), u.cross(v), u)
    };
    let map = locate(new)?.to_affine() * locate(old)?.to_affine().inverse()?;
    let scale = old
        .iter()
        .chain(new)
        .map(|p| p.origin().max_dimension())
        .fold(0., f64::max);
    let limit = EPS * scale;
    if !limit.is_finite() || limit > zone {
        return None;
    }
    old.iter()
        .zip(new)
        .all(|(a, b)| {
            map.apply(a.origin()).distance(b.origin()) <= limit
                && map.apply_vec(a.z().as_vec()).cross(b.z().as_vec()).length() <= EPS
        })
        .then(|| map.apply_vec(into))
}

/// Close a pair of open half-strips for extrusion only. The temporary
/// planes bound neither old nor new material: both are beyond the
/// supporting planes of the entire recovered stock in their respective
/// directions. Use one span so the same rigid-placement proof applies.
pub(super) fn enclose(
    stock: &Brep,
    old: &mut Vec<Frame>,
    new: &mut Vec<Frame>,
    into: Vec3,
    request: Request<'_>,
) -> Option<()> {
    let before = old.get(1)?;
    let after = new.get(1)?;
    let hint = match request {
        Request::Supports(_) => {
            anchored(old, new, into, stock.resolution().zone().mm()).unwrap_or(into)
        }
        Request::Motion(_) => into,
    };
    let turned = direction(hint, after, request)?;
    let bounds = stock.bounding_box()?;
    let mut reach = 0_f64;
    for corner in bounds.corners() {
        reach = reach
            .max((corner - before.origin()).dot(into))
            .max((corner - after.origin()).dot(turned));
    }
    let span = reach + bounds.max_length();
    if !span.is_finite() || span <= reach {
        return None;
    }
    let far = |f: &Frame, n: Vec3| Frame::new(f.origin() + n * span, n, f.x().as_vec());
    old.push(far(before, into)?);
    new.push(far(after, turned)?);
    Some(())
}

/// When only the terminal moves, both parallel sides can be absent
/// from the request. Keep local edits until the plane reaches or
/// passes another stock vertex. The intersection with a cap may
/// disappear before the entire end leaves the stock.
pub(super) fn single(
    body: &Brep,
    id: FaceId,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let Some((origin, into)) = crate::thin::outward_plane(face) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let asked = crate::blends::charged(cx, &mut budget, |budget, stop| {
        crate::direct::picked(&[id], request, budget, stop)
    })?;
    let Some(Surface::Plane(plane)) = crate::direct::target(body, id, &asked, request) else {
        return Ok(None);
    };
    let frame = plane.frame();
    let Some(turned) = direction(into, frame, request) else {
        return Ok(None);
    };
    if into.cross(turned).length() <= EPS
        && (frame.origin() - origin).dot(into).abs() <= body.resolution().zone().mm()
    {
        return Ok(None);
    }
    // A terminal meets the sides at re-entrant edges. For a usual
    // external cap, stop at its rim instead of scanning the body.
    let mut reflex = false;
    for u in face.uses() {
        tick(cx, &mut budget)?;
        let Some((_, side)) = u
            .edge()
            .fins()
            .find(|f| f.face != id)
            .and_then(|f| body.face(f.face))
            .and_then(crate::thin::outward_plane)
        else {
            continue;
        };
        let chord = u.end().point() - u.start().point();
        let along = if face.shell(FaceSide::Front).region().is_solid() {
            -chord
        } else {
            chord
        };
        if into.cross(along).dot(side) > 0. {
            reflex = true;
            break;
        }
    }
    if !reflex {
        return Ok(None);
    }
    // Inside the resolution a disappearing edge cannot be continued
    // by the local Euler edit. Select the topology-changing route
    // here, still passing the exact requested plane to the Boolean.
    let zone = body.resolution().zone().mm();
    for vertex in body.vertices() {
        tick(cx, &mut budget)?;
        let before = (vertex.point() - origin).dot(into);
        let after = (vertex.point() - frame.origin()).dot(turned);
        if before.abs() > zone && after * before.signum() <= zone {
            return cx.metered(&mut budget, |cx| {
                turn(body, &BTreeSet::from([id]), request, cx)
            });
        }
    }
    Ok(None)
}

fn supports_stock(
    b: &Brep,
    p: Point3,
    n: Vec3,
    gap: f64,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    for v in b.vertices() {
        pay()?;
        if (v.point() - p).dot(n) > gap {
            return Some(false);
        }
    }
    Some(true)
}

impl Blank {
    fn read(
        b: &Brep,
        selected: &BTreeSet<FaceId>,
        pay: &mut dyn FnMut() -> Option<()>,
    ) -> Option<Self> {
        // A through cut can separate a corner from the plate. Never
        // infer material between unselected solids. For several pieces
        // require an explicit wall on each, the complete closed section
        // selected below and the same two-way replay as on one piece.
        let mut pieces = b.lumps();
        pieces.next()?;
        let split = pieces.next().is_some();
        if split {
            let mut touched = BTreeSet::new();
            for &id in selected {
                pay()?;
                let face = b.face(id)?;
                for side in [FaceSide::Front, FaceSide::Back] {
                    touched.insert(face.shell(side).region().id());
                }
            }
            for lump in b.lumps() {
                pay()?;
                if !touched.contains(&lump) {
                    return None;
                }
            }
        }
        let bounds = b.bounding_box()?;
        let gap = EPS * (bounds.max_length() + bounds.max_dimension());
        if !gap.is_finite() || gap > b.resolution().zone().mm() {
            return None;
        }
        let mut stock: Vec<Side> = Vec::new();
        let mut cut: Vec<Side> = Vec::new();
        let mut bores: Vec<Bore> = Vec::new();
        for f in b.faces() {
            pay()?;
            let front = f.shell(FaceSide::Front).region().is_solid();
            if front == f.shell(FaceSide::Back).region().is_solid() {
                return None;
            }
            let Surface::Plane(p) = f.surface() else {
                let (_, c) = bore(b, f.id())?;
                let origin = c.frame().origin();
                let axis = c.frame().z().as_vec();
                let radius = c.radius().mm();
                if let Some(hole) = bores.iter_mut().find(|h| {
                    h.axis.cross(axis).length() <= EPS
                        && (h.origin - origin).cross(axis).length() <= gap
                        && (h.radius - radius).abs() <= gap
                }) {
                    hole.ids.push(f.id());
                } else {
                    bores.push(Bore {
                        origin,
                        axis,
                        radius,
                        ids: vec![f.id()],
                    });
                }
                continue;
            };
            let n = p.frame().z().as_vec() * if front { -1. } else { 1. };
            let convex = supports_stock(b, p.frame().origin(), n, gap, pay)?;
            if convex && selected.contains(&f.id()) {
                return None;
            }
            let group = if convex { &mut stock } else { &mut cut };
            if let Some(side) = group.iter_mut().find(|s| {
                (s.outward - n).length() <= EPS
                    && (s.frame.origin() - p.frame().origin()).dot(n).abs() <= gap
            }) {
                if side
                    .ids
                    .first()
                    .is_none_or(|id| selected.contains(id) != selected.contains(&f.id()))
                {
                    return None;
                }
                side.ids.push(f.id());
            } else {
                group.push(Side {
                    frame: *p.frame(),
                    outward: n,
                    ids: vec![f.id()],
                });
            }
        }
        // A terminal between two facing parallel walls defines an open
        // channel. Its mouth has no fourth support to recover.
        let open = if let Some(end) = terminal(&cut, gap) {
            cut.swap(1, end);
            true
        } else {
            order(&mut cut)?;
            false
        };
        if split
            && (open
                || cut
                    .iter()
                    .any(|s| s.ids.iter().any(|id| !selected.contains(id))))
        {
            return None;
        }
        let mut caps = None;
        for (i, s) in stock.iter().enumerate() {
            let n = s.outward;
            if !bores.iter().all(|h| h.axis.cross(n).length() <= EPS) {
                continue;
            }
            if let Some(j) = stock.iter().position(|f| (f.outward + n).length() <= EPS)
                && i < j
                && stock
                    .iter()
                    .enumerate()
                    .all(|(k, f)| k == i || k == j || f.outward.dot(n).abs() <= EPS)
            {
                caps = Some((i, j));
                break;
            }
        }
        let (i, j) = caps?;
        let end = stock.remove(j);
        let start = stock.remove(i);
        order(&mut stock)?;
        Some(Self {
            caps: [start, end],
            sides: stock,
            bores,
            cut,
            open,
        })
    }

    fn stock(
        &self,
        b: &Brep,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<Done<Moved>>, OffsetError> {
        let [a, z] = &self.caps;
        let normal = z.outward;
        let Some(frame) = Frame::new(a.frame.origin(), normal, a.frame.x().as_vec()) else {
            return Ok(None);
        };
        let height = (z.frame.origin() - a.frame.origin()).dot(normal);
        if height <= b.resolution().zone().mm() {
            return Ok(None);
        }
        let planes = self.sides.iter().map(|s| s.frame).collect::<Vec<_>>();
        let Some(hull) = Section::read(&planes, frame.origin()) else {
            return Ok(None);
        };
        let xy = |p| {
            let q = frame.to_local(p);
            Point2::new(q.x, q.y)
        };
        let outline = pairs(&hull.points)
            .map(|(&p, &q)| Segment::line(xy(p), xy(q)))
            .collect();
        let holes = self
            .bores
            .iter()
            .map(|h| vec![Segment::circle(xy(h.origin), h.radius, Sense::Reversed)])
            .collect();
        let Ok(profile) = Region::new(outline, holes, b.resolution()) else {
            return Ok(None);
        };
        let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(height));
        let (mut draft, made) = cx
            .metered(budget, |cx| {
                scx_make::extrude_in(b.edit_empty(), &profile, &frame, span, cx)
            })
            .map_err(|e| construction(&e))?;
        let mut labels = BTreeMap::new();
        let mut sources = BTreeMap::new();
        let mut link = |face, parents: &[FaceId]| -> Result<(), OffsetError> {
            let &support = parents.first().ok_or_else(|| topology(parents))?;
            labels.insert(face, support);
            for &id in parents {
                tick(cx, budget)?;
                sources.insert(id, support);
                draft
                    .derive(face, Origin::Face(id))
                    .map_err(|e| OffsetError::Defect(crate::OffsetDefect::Lineage(e)))?;
            }
            Ok(())
        };
        link(made.start, &a.ids)?;
        link(made.end, &z.ids)?;
        let Some((rim, holes)) = made.walls.split_first() else {
            return Ok(None);
        };
        if rim.len() != self.sides.len() || holes.len() != self.bores.len() {
            return Ok(None);
        }
        for (&id, side) in rim.iter().zip(self.sides.iter().cycle().skip(1)) {
            link(id, &side.ids)?;
        }
        for (faces, hole) in holes.iter().zip(&self.bores) {
            for &f in faces {
                link(f, &hole.ids)?;
            }
        }
        super::super::reopened::lineage(
            b,
            &mut draft,
            &labels,
            |f| sources.get(&f).copied().unwrap_or(f),
            cx,
            budget,
        )?;
        let (shape, changes) = draft
            .finish(cx.doc)
            .map_err(|u| OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)))?;
        Ok(Some(Done::new(shape, changes, Report::empty(0))))
    }
}

pub(super) fn turn(
    body: &Brep,
    selected: &BTreeSet<FaceId>,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    // A selected plane supporting the entire solid is not part of this
    // opening. Reject it before the complete convexity scan.
    let Some(first) = selected.first().and_then(|&id| body.face(id)) else {
        return Ok(None);
    };
    let Some((origin, n)) = crate::thin::outward_plane(first) else {
        return Ok(None);
    };
    let outside = crate::direct::end::scan(cx, &mut budget, |pay| {
        supports_stock(body, origin, n, 0., pay)
    })?;
    if outside != Some(false) {
        return Ok(None);
    }
    // Account for grouping and matching the planes. The convexity
    // scan charges and polls cancellation at every vertex it visits.
    let count = body.faces().len() as u64;
    let work = count.saturating_mul(count);
    budget.charge(work).map_err(|_| OffsetError::Exhausted)?;
    cx.scratch.note_charged(work);
    let Some(blank) =
        crate::direct::end::scan(cx, &mut budget, |pay| Blank::read(body, selected, pay))?
    else {
        return Ok(None);
    };
    let ids: Vec<_> = blank
        .cut
        .iter()
        .filter_map(|s| s.ids.first().copied())
        .collect();
    if selected.len() == 1 && (!blank.open || ids.get(1) != selected.first()) {
        return Ok(None);
    }
    let recovered = if blank.open {
        let Some(stock) = blank.stock(body, cx, &mut budget)? else {
            return Ok(None);
        };
        Some(stock)
    } else {
        None
    };
    let Some((section, map)) = super::placement(
        body,
        &ids,
        selected,
        request,
        recovered.as_ref().map(|r| &r.body),
    ) else {
        return Ok(None);
    };
    let all: Vec<_> = blank
        .cut
        .iter()
        .flat_map(|s| s.ids.iter().copied())
        .collect();
    let asked = crate::blends::charged(cx, &mut budget, |budget, stop| {
        crate::direct::picked(&all, request, budget, stop)
    })?;
    let bounds = body.bounding_box().ok_or(OffsetError::NoSolid)?;
    for &id in &all {
        tick(cx, &mut budget)?;
        let Some(old) = body.face(id) else {
            return Ok(None);
        };
        let Ok((image, _)) = old.surface().transformed(&map) else {
            return Ok(None);
        };
        let target = crate::direct::target(body, id, &asked, request);
        let asked = if selected.contains(&id) {
            target.as_ref()
        } else {
            Some(old.surface())
        };
        if asked.is_none_or(|s| !scx_surface::same_surface(&image, s, &bounds, body.resolution())) {
            return Ok(None);
        }
    }
    let Some(outline) = section.outline() else {
        return Ok(None);
    };
    let blank = if let Some(stock) = recovered {
        stock
    } else {
        let Some(stock) = blank.stock(body, cx, &mut budget)? else {
            return Ok(None);
        };
        stock
    };
    let id = *ids.first().ok_or_else(|| topology(&all))?;
    let profile = shoulder::profile(body, id, &outline, &section.frame, cx, &mut budget)?;
    let old = subtract_section(&blank.body, &all, &profile, &section.frame, cx, &mut budget)?;
    if !super::super::equivalent::same(&old.body, body, cx, &mut budget)? {
        return Ok(None);
    }
    let (frame, _) = section
        .frame
        .transformed(&map)
        .ok_or_else(|| topology(&all))?;
    let cut = subtract_section(&blank.body, &all, &profile, &frame, cx, &mut budget)?;
    cx.metered(&mut budget, |cx| {
        finish(body, &all, &map, blank.then(cut), cx)
    })
}
