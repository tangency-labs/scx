// Written for solidcorex. Apache-2.0.
//! A rigid turn may arrive as a set of independently replaced planes.
//! A plane's placement is not a placement of its whole opening. Read
//! the polygon normal to the common rulings, both before and after the
//! edit. A rigid match must account for every wall, even a fixed one.

use super::super::{Request, shoulder::Piece};
use super::{Affine, BTreeSet, Brep, Cx, Done, FaceId, Frame, Moved, OffsetError, Point3, Surface};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;

mod interrupted;

/// A single closed inner boundary, in cyclic order.
fn ring(
    body: &Brep,
    picks: &BTreeSet<FaceId>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<FaceId>> {
    let first = body.face(*picks.first()?)?;
    let mut seen = BTreeSet::new();
    for u in first.uses() {
        pay()?;
        let id = u.edge().fins().find(|f| f.face != first.id())?.face;
        if !seen.insert(id) {
            continue;
        }
        let cap = body.face(id)?;
        if !matches!(cap.surface(), Surface::Plane(_)) {
            continue;
        }
        for lp in cap.loops() {
            pay()?;
            if lp.record().is_outer(cap.surface()) != Some(false) {
                continue;
            }
            let ring: Vec<_> = lp
                .uses()
                .map(|u| {
                    pay()?;
                    u.edge().fins().find(|f| f.face != id).map(|f| f.face)
                })
                .collect::<Option<_>>()?;
            let sides: BTreeSet<_> = ring.iter().copied().collect();
            if ring.len() >= 3 && sides.len() == ring.len() && picks.is_subset(&sides) {
                return Some(ring);
            }
        }
    }
    None
}

fn pairs<T>(a: &[T]) -> impl Iterator<Item = (&T, &T)> {
    a.iter().zip(a.iter().cycle().skip(1))
}

struct Section {
    points: Vec<Point3>,
    frame: Frame,
}

impl Section {
    /// Each consecutive pair of planes meets in one ruling. Cut those
    /// rulings by a normal plane near the stock, never by the plate end.
    fn read(planes: &[Frame], near: Point3) -> Option<Self> {
        let normal = |p: &Frame| p.z().as_vec();
        let z = pairs(planes)
            .map(|(a, b)| normal(a).cross(normal(b)))
            .max_by(|a, b| a.length().total_cmp(&b.length()))?
            .length_and_unit()?
            .1
            .as_vec();
        if planes
            .iter()
            .any(|p| normal(p).dot(z).abs() > 64. * f64::EPSILON)
        {
            return None;
        }
        let points = pairs(planes)
            .map(|(a, b)| {
                let u = normal(a);
                let v = normal(b);
                let det = u.cross(v).dot(z);
                if det == 0. {
                    return None;
                }
                let d = (a.origin() - near).dot(u);
                let e = (b.origin() - near).dot(v);
                let p = near + (v.cross(z) * d + z.cross(u) * e) / det;
                p.is_finite().then_some(p)
            })
            .collect::<Option<Vec<_>>>()?;
        let (&p, &q) = pairs(&points).next()?;
        let area = pairs(&points)
            .map(|(&a, &b)| (a - p).cross(b - p).dot(z))
            .sum::<f64>();
        if !area.is_finite() || area == 0. {
            return None;
        }
        // Form the basis from plane normals, never from subtracting
        // rounded world coordinates. Only the direction sign depends
        // on the traversal of this first edge.
        let along = normal(planes.get(1)?).cross(z);
        let frame = Frame::new(p, z * area.signum(), along * along.dot(q - p).signum())?;
        Some(Self { points, frame })
    }

    fn outline(&self) -> Option<Vec<Piece>> {
        let unit = Extent1d::new(0., 1.)?;
        pairs(&self.points)
            .map(|(&p, &q)| Some((Curve::Line(Line::new(p, q - p).ok()?), unit)))
            .collect()
    }
}

fn placement(
    body: &Brep,
    ids: &[FaceId],
    selected: &BTreeSet<FaceId>,
    request: Request<'_>,
    open_stock: Option<&Brep>,
) -> Option<(Section, Affine)> {
    let original = |id| match body.face(id)?.surface() {
        Surface::Plane(p) => Some(*p.frame()),
        _ => None,
    };
    let mut targets = ids
        .iter()
        .map(|&id| {
            let old = original(id)?;
            if !selected.contains(&id) {
                return Some(old);
            }
            match request {
                Request::Supports(with) => match &with.iter().find(|e| e.0 == id)?.1 {
                    Surface::Plane(p) => Some(*p.frame()),
                    _ => None,
                },
                Request::Motion(by) => Some(old.transformed(&by.rigid()?)?.0),
            }
        })
        .collect::<Option<Vec<_>>>()?;
    let mut planes = ids
        .iter()
        .map(|&id| original(id))
        .collect::<Option<Vec<_>>>()?;
    if let Some(stock) = open_stock {
        let (_, into) = crate::thin::outward_plane(body.face(*ids.get(1)?)?)?;
        interrupted::enclose(stock, &mut planes, &mut targets, into, request)?;
    }
    let bounds = body.bounding_box()?;
    let from = Section::read(&planes, bounds.mid())?;
    let to = Section::read(&targets, bounds.mid())?;
    let map = to.frame.to_affine() * from.frame.to_affine().inverse()?;
    // Check agreement over the entire stock. In particular a skew cut,
    // a resized wall or an absent side cannot be treated as a rigid turn.
    let extent =
        4. * bounds.max_length() + bounds.max_dimension() + to.frame.origin().max_dimension();
    let roundoff = 128. * f64::EPSILON * extent;
    if !roundoff.is_finite() || roundoff > body.resolution().zone().mm() {
        return None;
    }
    for ((a, b), (&p, &q)) in planes
        .iter()
        .zip(&targets)
        .zip(from.points.iter().zip(&to.points))
    {
        let normal = b.z().as_vec();
        if map.apply(p).distance(q) > roundoff
            || map.apply_vec(a.z().as_vec()).cross(normal).length() * extent > roundoff
            || (map.apply(a.origin()) - b.origin()).dot(normal).abs() > roundoff
        {
            return None;
        }
    }
    Some((from, map))
}

pub(in super::super) fn turn(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    if let [id] = faces {
        return interrupted::single(body, *id, request, cx);
    }
    // A turn about a side may replace just two opposite supports.
    // Outside end faces point away from one another, unlike the walls
    // of an opening. Leave that common edit to the paired-end route
    // without walking the (potentially large) cap loops.
    let plane = |id| body.face(id).and_then(crate::thin::outward_plane);
    if let [a, b] = faces
        && let (Some((p, n)), Some((q, m))) = (plane(*a), plane(*b))
        && (n + m).length() <= 64. * f64::EPSILON
        && (q - p).dot(n) < -body.resolution().zone().mm()
    {
        return Ok(None);
    }
    let selected: BTreeSet<_> = faces.iter().copied().collect();
    if selected.len() != faces.len()
        || faces.iter().any(|&id| {
            body.face(id)
                .is_none_or(|f| !matches!(f.surface(), Surface::Plane(_)))
        })
    {
        return Ok(None);
    }
    // A translated set of supports can describe a tilted prism as
    // well. Require the complete normal section to move rigidly,
    // including the omitted planes, just as on a turn.
    let mut budget = cx.budget();
    if let Some(walls) =
        crate::direct::end::scan(cx, &mut budget, |pay| ring(body, &selected, pay))?
        && let Some((section, map)) = placement(body, &walls, &selected, request, None)
        && let Some(mut slab) = super::slab(
            body,
            &walls,
            &map,
            Some(section.frame.z().as_vec()),
            cx,
            &mut budget,
        )?
        && let Some(outline) = section.outline()
    {
        slab.frame = section.frame;
        slab.outline = outline;
        return super::cut_prism(body, &walls, &slab, map, cx, &mut budget);
    }
    cx.metered(&mut budget, |cx| {
        interrupted::turn(body, &selected, request, cx)
    })
}
