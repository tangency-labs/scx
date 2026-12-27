// Written for solidcorex. Apache-2.0.
//! Restoring a lifted end near a tip of a side chord.
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, flat, scan, section};
use crate::direct::{Request, stage, support_chart, topology};
use scx_brep::op::Report;

/// A split produces the discarded side as well. Close to a chord tip
/// its intersection bands can overlap there even though the retained
/// edges are distinct. Choose an interior station in the same interval
/// of parallel sections. The exact requested plane is installed last.
fn interior(b: &Brep, target: &Surface, tick: &mut dyn FnMut() -> Option<()>) -> Option<Surface> {
    use scx_num::{math::Affine, tol::rounding_of_copies, vector3d::Point3};
    let Surface::Plane(plane) = target else {
        return None;
    };
    let p = plane.frame().origin();
    let n = plane.frame().z().as_vec();
    let span = |q: Point3| q.x.abs().max(q.y.abs()).max(q.z.abs());
    let band = b.resolution().xsect().mm();
    let mut below = f64::INFINITY;
    let mut above = f64::INFINITY;
    for v in b.vertices() {
        tick()?;
        let q = v.point();
        let h = flat::travel(q, p, n);
        let acc = v.accuracy().map_or(0., |a| a.acc.length().mm())
            + rounding_of_copies(span(q).max(span(p))).mm();
        if !h.is_finite() || h.abs() <= acc {
            return None;
        }
        // A tip within contact distance along the chord
        // belongs to the splitter's contact decision. Only handle a
        // resolved chord between two planes on a curved wall.
        if h.abs() <= 2. * band {
            let mut chord = false;
            let mut arc = false;
            for e in v.edges() {
                tick()?;
                let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
                    return None;
                };
                if let scx_curve::Curve::Line(l) = curve {
                    if e.fins().all(|u| {
                        b.face(u.face)
                            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
                    }) {
                        let rate = l.direction().dot(n).abs();
                        if rate == 0. || h.abs() <= b.resolution().contact().mm() * rate + acc {
                            return None;
                        }
                        chord = true;
                    }
                } else {
                    arc = true;
                }
            }
            if !(arc && chord) {
                return None;
            }
        }
        if h < 0. {
            below = below.min(-h - acc);
        } else {
            above = above.min(h - acc);
        }
    }
    if below.min(above) > 2. * band || !above.is_finite() || !below.is_finite() {
        return None;
    }
    // A plane cannot touch the interior of a wall across whose
    // rulings it runs. The other critical heights, besides vertices,
    // are the turns of edge conics.
    for f in b.faces() {
        tick()?;
        match f.surface() {
            Surface::Cylinder(c) if c.frame().z().as_vec().dot(n).abs() > 0.5 => {}
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let dir = if above < below { -n } else { n };
    let mut room = above.max(below);
    for e in b.edges() {
        tick()?;
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if matches!(curve, scx_curve::Curve::Line(_)) {
            continue;
        }
        let range = scx_curve::circle_gap::conic_range(curve, *interval, p, dir)?;
        let acc = e.accuracy().map_or(0., |a| a.acc.length().mm());
        // Each extreme is bracketed by an outer bound and a value
        // reached on this trim. Never step across an undecided one.
        for (lo, hi) in [
            (range.holds.lo, range.reached[0].hi),
            (range.reached[1].lo, range.holds.hi),
        ] {
            if hi < -acc {
                continue;
            }
            if lo <= acc {
                return None;
            }
            room = room.min(lo - acc);
        }
    }
    let step = room * 0.5;
    if step <= 2. * band {
        return None;
    }
    Some(target.transformed(&Affine::translation(dir * step)).ok()?.0)
}

pub(super) fn recut(
    stock: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    request: Option<Request<'_>>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(inside) = scan(cx, &mut budget, |tick| interior(&stock.body, target, tick))? else {
        return section(
            stock,
            id,
            target,
            behind,
            request.map(|r| (r, None)),
            cx,
            budget,
        );
    };
    let Some(cut) = cx.metered(&mut budget, |cx| {
        section(stock, id, &inside, behind, None, cx, cx.budget())
    })?
    else {
        return Ok(None);
    };
    let kept = cut.changes.faces.kept(id);
    let [piece] = kept.as_slice() else {
        return Err(topology(&[id]));
    };
    let restored = stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::replace_faces(&cut.body, &[(*piece, target.clone())], cx)
                .map(Done::kind)
                .map_err(|e| match e {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    other => OffsetError::Local(other),
                })
        },
        |v| Some(&v.report),
    )?;
    let mut made = cut.then(restored);
    if let Some(request) = request {
        made = support_chart(made, id, request, cx, &mut budget)?;
    }
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut made.body, cx)
    })?;
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}
