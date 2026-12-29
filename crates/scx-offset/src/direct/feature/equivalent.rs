// Written for solidcorex. Apache-2.0.
//! Confirm a proposed through-cut by replaying it on the recovered
//! stock. Equal volumes or equal lists of supports would not suffice.
use super::{Brep, Cx, FaceSide, OffsetError, Surface};
use scx_boolean::Membership;
use scx_brep::{EdgeShape, Face, Use};
use scx_curve::Curve;
use scx_num::{budget::Budget, interval::Ivl, vector3d::Point3};
use scx_nurbs::Approach;

fn front(f: Face<'_>) -> bool {
    f.shell(FaceSide::Front).region().is_solid()
}

struct Run<'a> {
    curve: &'a Curve,
    start: Ivl,
    end: Ivl,
    sign: Ivl,
}

impl<'a> Run<'a> {
    fn of(u: Use<'a>) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let forward = (u.sense().sign() > 0.) != front(u.face());
        let (a, b) = if forward {
            (interval.min(), interval.max())
        } else {
            (interval.max(), interval.min())
        };
        Some(Self {
            curve,
            start: a.into(),
            end: b.into(),
            sign: if forward { 1. } else { -1. }.into(),
        })
    }
    fn centre(&self) -> Option<Point3<Ivl>> {
        let frame = match self.curve {
            Curve::Circle(c) => c.frame(),
            Curve::Ellipse(c) => c.frame(),
            _ => return None,
        };
        Some(frame.origin().map(Ivl::from))
    }

    /// Bound the gap for every fraction along the two directed edges.
    /// For an arc with start point p and directed derivative d, the
    /// displacement from its centre o after t radians is
    /// (p-o) cos t + d sin t. A difference of sweep contributes at
    /// most the speed bound times the difference of the two angles.
    fn gap(&self, b: &Self) -> Option<Ivl> {
        let a = self;
        if matches!((a.curve, b.curve), (Curve::Line(_), Curve::Line(_))) {
            let dist = |t: Ivl, u: Ivl| (a.curve.point_over(t) - b.curve.point_over(u)).norm();
            return Some(dist(a.start, b.start).hull(dist(a.end, b.end)));
        }
        let (x, y) = (a.centre()?, b.centre()?);
        let p = a.curve.jet_over::<_, 1>(a.start, Approach::Above);
        let q = b.curve.jet_over::<_, 1>(b.start, Approach::Above);
        let [v] = p.d;
        let [w] = q.d;
        let (a0, b0) = (p.point - x, q.point - y);
        let delta = ((a.end - a.start) * a.sign - (b.end - b.start) * b.sign).mag();
        Some(
            (x - y).norm()
                + (a0 - b0).norm()
                + (v * a.sign - w * b.sign).norm()
                + (a0.norm() + v.norm()) * Ivl::from(delta),
        )
    }
}

fn oriented(a: Face<'_>, b: Face<'_>) -> bool {
    match (a.surface(), b.surface()) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            (p.frame().z().as_vec().dot(q.frame().z().as_vec()) > 0.) == (front(a) == front(b))
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            (p.sense() == q.sense()) == (front(a) == front(b))
        }
        _ => false,
    }
}

/// A bounded patch on a plane or a cylinder is fixed by its directed
/// boundary and side. Seams on one face contribute in both directions
/// and cancel. Match the multiset, including every hole and component.
fn boundary(
    a: Face<'_>,
    b: Face<'_>,
    tol: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let rim = |u: &Use<'_>| u.edge().fins().any(|f| f.face != u.face().id());
    let mut remaining: Vec<_> = b.uses().filter(rim).collect();
    if remaining.is_empty() {
        return Some(false);
    }
    for u in a.uses().filter(rim) {
        tick()?;
        let Some(x) = Run::of(u) else {
            return Some(false);
        };
        let mut found = None;
        for (i, &other) in remaining.iter().enumerate() {
            tick()?;
            if (u.start().point() - other.start().point()).length() > tol
                && (u.start().point() - other.end().point()).length() > tol
            {
                continue;
            }
            if Run::of(other)
                .and_then(|y| x.gap(&y))
                .is_some_and(|gap| gap.hi <= tol)
            {
                found = Some(i);
                break;
            }
        }
        let Some(i) = found else {
            return Some(false);
        };
        remaining.swap_remove(i);
    }
    Some(remaining.is_empty())
}

fn skins(a: &Brep, b: &Brep, tick: &mut dyn FnMut() -> Option<()>) -> Option<()> {
    if a.faces().len() != b.faces().len() {
        return None;
    }
    let extent = a.bounding_box()?.union(b.bounding_box()?);
    let res = a.resolution();
    let mut remaining: Vec<_> = b.faces().collect();
    for f in a.faces() {
        let mut found = None;
        for (i, &g) in remaining.iter().enumerate() {
            tick()?;
            if oriented(f, g)
                && scx_surface::same_surface(f.surface(), g.surface(), &extent, res)
                && boundary(f, g, res.zone().mm(), tick)?
            {
                found = Some(i);
                break;
            }
        }
        remaining.swap_remove(found?);
    }
    Some(())
}

pub(super) fn same(
    a: &Brep,
    b: &Brep,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    for shape in [a, b] {
        if shape.lumps().next().is_none() || !shape.removed().is_empty() {
            return Ok(false);
        }
        for f in shape.faces() {
            super::super::tick(cx, budget)?;
            if front(f) == f.shell(FaceSide::Back).region().is_solid() {
                return Ok(false);
            }
        }
        for e in shape.edges() {
            super::super::tick(cx, budget)?;
            if e.fins().len() != 2 {
                return Ok(false);
            }
        }
        if shape.vertices().any(|v| v.edges().next().is_none()) {
            return Ok(false);
        }
    }
    if super::super::end::scan(cx, budget, |tick| skins(a, b, tick))?.is_some() {
        return Ok(true);
    }
    // The Boolean may split an arc at another seam. One overlay tests
    // both directed differences, independent of the two partitions.
    let cells = super::super::stage(
        cx,
        budget,
        |cx| {
            scx_boolean::merge(&[a, b], cx)
                .and_then(|m| m.cells(cx))
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.done.report),
    )?;
    Ok(cells.done.report.is_clean()
        && cells.done.body.removed().is_empty()
        && cells.regions.values().any(|m| *m == Membership::BOTH)
        && cells
            .regions
            .values()
            .all(|m| *m == Membership::NONE || *m == Membership::BOTH))
}
