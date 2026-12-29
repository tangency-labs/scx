// Written for solidcorex. Apache-2.0.
//! Restoring a lifted end near a tip of a side chord.
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, flat, scan, section};
use crate::direct::{Request, stage, support_chart, topology};
use scx_brep::op::Report;

/// A split produces the discarded side as well. Close to a chord tip
/// its intersection bands can overlap there even though the retained
/// edges are distinct. Choose an interior station in the same interval
/// of parallel sections. The exact requested plane is installed last.
fn interior(
    b: &Brep,
    target: &Surface,
    behind: bool,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Surface> {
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
        // A chord or an arc that ends within the contact distance is the
        // splitter's. Only handle a resolved chord between two planes on
        // a curved wall.
        if h.abs() <= 2. * band {
            let contact = b.resolution().contact().mm();
            let mut chords = Vec::new();
            let mut ruling = None;
            let mut arc = false;
            for e in v.edges() {
                tick()?;
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let mut planes = e.fins().filter_map(|u| match b.face(u.face)?.surface() {
                    Surface::Plane(p) => Some(p.frame().z().as_vec()),
                    _ => None,
                });
                let sides = planes.next().zip(planes.next());
                if let scx_curve::Curve::Line(l) = curve {
                    let away = if e.start().id() == v.id() { 1. } else { -1. };
                    let l = l.direction() * away;
                    match sides {
                        Some((f, g)) => chords.push((l, [f, g])),
                        None => ruling = Some(l),
                    }
                } else {
                    let ends = [e.start(), e.end()].map(|w| w.id() == v.id());
                    let acc = acc + e.accuracy().map_or(0., |a| a.acc.length().mm());
                    if near_end(curve, *interval, ends, q, (p, n), [contact, acc])? {
                        return None;
                    }
                    arc = true;
                }
            }
            for (l, sides) in &chords {
                let rate = l.dot(n);
                if rate == 0. {
                    return None;
                }
                // Running from the target, the chord does not meet it here.
                if rate * h > 0. {
                    continue;
                }
                if h.abs() <= contact * rate.abs() + acc {
                    return None;
                }
                let a = ruling?;
                let along = a.dot(n);
                if along == 0. {
                    return None;
                }
                let (least, far) = if (h < 0.) == behind {
                    // The corner stays, and the short chord with it. Where
                    // the two planes meet runs from its other end, and has
                    // to pass the corner, and the arc there, out of contact.
                    let end = sides.iter().find(|m| m.dot(a).abs() > 0.5)?;
                    (1. / n.cross(*end).length(), contact)
                } else {
                    // The cut takes the corner away and leaves the short
                    // chord on the target itself, up to the ruling. Both
                    // its ends move as the target is put back, and that
                    // joins them within the intersection tolerance, but
                    // for a face of three edges, which keeps them all.
                    let few = crossed(b, p, n, tick)? <= 3;
                    let far = if few { contact } else { band };
                    ((*l / rate - a / along).length(), far)
                };
                if (h.abs() - acc) * least <= far {
                    return None;
                }
            }
            let chord = !chords.is_empty();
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

/// How often the edges cross the plane through `p`: the corners of the section there. No vertex
/// lies on the plane.
fn crossed(
    b: &Brep,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<usize> {
    let mut count = 0;
    for e in b.edges() {
        tick()?;
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let above = |v: scx_brep::Vertex<'_>| flat::travel(v.point(), p, n) > 0.;
        if above(e.start()) != above(e.end()) {
            count += 1;
        } else if !matches!(curve, scx_curve::Curve::Line(_)) {
            let held = scx_curve::circle_gap::conic_range(curve, *interval, p, n)?.holds;
            count += 2 * usize::from(held.lo < 0. && held.hi > 0.);
        }
    }
    Some(count)
}

/// Whether `curve` may meet the plane within `band` of its vertex at `q`, which stands at the
/// `ends` told. The heights of all of the trim that can be that near are enclosed, and one of
/// them may be nought. `acc` is how far the vertex and the edge may be off.
///
/// Near in space, not along the curve. Two points `d` apart in the parameter are at least
/// `2 r |sin(d / 2)|` apart, `r` the shorter half axis, so those within `reach` lie within
/// `2 asin(reach / 2 r)` of the end, one turn on too.
fn near_end(
    curve: &scx_curve::Curve,
    t: scx_num::extent1d::Extent1d,
    ends: [bool; 2],
    q: scx_num::vector3d::Point3,
    (p, n): (scx_num::vector3d::Point3, scx_num::vector3d::Vec3),
    [band, acc]: [f64; 2],
) -> Option<bool> {
    use scx_num::extent1d::Extent1d;
    // Above the few roundings of each line below.
    const OUT: f64 = 1. + 1e-12;
    let (frame, least) = match curve {
        scx_curve::Curve::Circle(c) => (c.frame(), c.radius().mm()),
        scx_curve::Curve::Ellipse(e) => (e.frame(), e.semi_x().mm().min(e.semi_y().mm())),
        _ => return None,
    };
    // The axes as stored are unit and square only to a tolerance.
    let [x, y] = [frame.x().as_vec(), frame.y().as_vec()];
    let skew = (x.dot(x) - 1.).abs() + (y.dot(y) - 1.).abs() + 2. * x.dot(y).abs();
    if skew.is_nan() || skew > 0.5 {
        return None;
    }
    let least = least * (1. - skew).sqrt() / OUT;
    let length = (t.max() - t.min()).next_up();
    for (at_max, _) in [false, true].into_iter().zip(ends).filter(|(_, at)| *at) {
        let end = if at_max { t.max() } else { t.min() };
        let reach = (off_end(curve, end, q)? + band + acc) * OUT;
        let half = reach / (2. * least);
        // asin x is at most x / sqrt(1 - x x).
        let turn = if half < 0.5 {
            2. * half / (1. - half * half).sqrt() * OUT
        } else {
            f64::INFINITY
        };
        // A trim that comes round to its end again is near it twice.
        let piece = if turn >= length || (length + turn).next_up() >= std::f64::consts::TAU {
            t
        } else if at_max {
            Extent1d::new((end - turn).next_down().max(t.min()), end)?
        } else {
            Extent1d::new(end, (end + turn).next_up().min(t.max()))?
        };
        let held = scx_curve::circle_gap::conic_range(curve, piece, p, n)?.holds;
        if held.lo <= acc && held.hi >= -acc {
            return Some(true);
        }
    }
    Some(false)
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
    let Some(inside) = scan(cx, &mut budget, |tick| {
        interior(&stock.body, target, behind, tick)
    })?
    else {
        return section(
            stock,
            id,
            target,
            behind,
            request.map(|r| (r, super::Stock::Rebuilt)),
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

/// At most how far the point of the conic `curve` at `end` stands from `q`. Enclosed from `q`:
/// the point as rounded can be `q` itself where the conic's is not, once the centre cancels.
fn off_end(curve: &scx_curve::Curve, end: f64, q: scx_num::vector3d::Point3) -> Option<f64> {
    use scx_num::vector3d::Vec3;
    let at = scx_num::extent1d::Extent1d::point(end)?;
    let mut sum = 0_f64;
    for n in [Vec3::X, Vec3::Y, Vec3::Z] {
        let held = scx_curve::circle_gap::conic_range(curve, at, q, n)?.holds;
        sum = (sum + held.lo.abs().max(held.hi.abs())).next_up();
    }
    sum.is_finite().then_some(sum)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::near_end;
    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    const BAND: f64 = 1e-5;

    fn circle(r: f64) -> Curve {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(scx_curve::Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Whether the arc of radius `r` over `t` is read as near its start, or its end, where a
    /// plane crosses it `d` further in.
    fn read(r: f64, t: [f64; 2], from_end: bool, d: f64) -> bool {
        let c = circle(r);
        let t = Extent1d::new(t[0], t[1]).unwrap();
        let s = if from_end { t.max() } else { t.min() };
        let q = c.point(s);
        let along = Vec3::Z.cross(q.to_vec() / r) * if from_end { -1. } else { 1. };
        let p = q + along * (r * scx_num::fmath::sin(d));
        let n = along * 0.6 + Vec3::Z * 0.8;
        near_end(&c, t, [!from_end, from_end], q, (p, n), [BAND, 1e-13]).unwrap()
    }

    /// Far along its own parameter an arc's ends are stored 7.6e-6 apart, and the step inwards
    /// may not round towards the end.
    #[test]
    fn a_near_crossing_is_seen_wherever_the_trim_starts() {
        let far = 34_359_738_368.; // 2^35
        for from_end in [false, true] {
            for a in [0., far, -far] {
                assert!(read(1., [a, a + 1.], from_end, 9e-6), "{from_end} {a}");
            }
        }
    }

    /// On a small circle the arc is longer than its chord: 1.000002e-5 against 9.99998e-6.
    #[test]
    fn a_crossing_is_near_by_the_chord_not_by_the_arc() {
        for from_end in [false, true] {
            assert!(read(0.001, [0., 1.], from_end, 0.010_000_02), "{from_end}");
            for r in [0.001, 0.003, 0.02, 1., 10., 1000.] {
                let angle = |chord: f64| {
                    2. * scx_num::fmath::atan2(chord, (4. * r * r - chord * chord).sqrt())
                };
                assert!(
                    read(r, [0., 1.], from_end, angle(BAND * (1. - 1e-7))),
                    "{from_end} {r}"
                );
                // A resolved arc stays the station's.
                assert!(
                    !read(r, [0., 1.], from_end, angle(BAND * 1.001)),
                    "{from_end} {r}"
                );
            }
        }
    }

    /// All but 5e-6 of a turn: the far end of the trim is as near as the end itself.
    #[test]
    fn a_trim_that_comes_round_is_near_its_end_twice() {
        let c = circle(1.);
        let turn = std::f64::consts::TAU;
        let t = Extent1d::new(0., turn - 5e-6).unwrap();
        // Through the arc 7e-6 short of the full turn, and leaning.
        let p = c.point(turn - 7e-6);
        let n = Vec3::Y * 0.6 + Vec3::Z * 0.8;
        assert_eq!(
            near_end(&c, t, [true, false], c.point(0.), (p, n), [BAND, 1e-13]),
            Some(true)
        );
    }

    /// The end of an ellipse's arc on its long axis, where the curve turns by its short one, and
    /// a vertex that stands off the end of its curve.
    #[test]
    fn a_crossing_is_near_from_the_vertex_and_on_an_ellipse() {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let [x, y] = [3., 0.002].map(Length::from_mm);
        let e = Curve::Ellipse(scx_curve::Ellipse::new(f, x, y, Sense::Forward).unwrap());
        let t = Extent1d::new(0., 1.).unwrap();
        let q = e.point(0.);
        let n = Vec3::Y * 0.6 + Vec3::Z * 0.8;
        let near = |q: Point3, d: f64| {
            let p = Point3::new(0., 0.002 * scx_num::fmath::sin(d), 0.);
            near_end(&e, t, [true, false], q, (p, n), [BAND, 1e-13]).unwrap()
        };
        // At an angle d the point is 3 (1 - cos d) and 0.002 sin d away.
        assert!(near(q, 0.0015));
        assert!(!near(q, 0.02));
        // 4e-6 off its curve's end towards the crossing at 1.2e-5, which is 8e-6 from it.
        let c = circle(1.);
        let off = c.point(0.) + Vec3::Y * 4e-6;
        let at = |q: Point3| {
            let p = c.point(1.2e-5);
            near_end(&c, t, [true, false], q, (p, n), [BAND, 1e-13]).unwrap()
        };
        assert!(at(off));
        assert!(!at(c.point(0.)));
    }

    /// The rounded products of the conic's end cancel its centre, so the end as rounded is the
    /// vertex itself. The conic's own end is 5e-15 off it at R = 100, and the crossing is within
    /// the contact distance of the vertex by 1e-15 only.
    #[test]
    fn a_vertex_is_as_far_off_its_curve_as_the_conic_is() {
        let q = Point3::ORIGIN;
        for r in [100., 1_000_000.] {
            let hint = Vec3::new(0.6, 0.8, 0.);
            let f = Frame::new(Point3::new(-0.6 * r, -0.8 * r, 0.), Vec3::Z, hint).unwrap();
            let c = scx_curve::Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            let u = -c.frame().y().as_vec();
            let c = Curve::Circle(c);
            assert_eq!(c.point(0.), q);
            assert!(super::off_end(&c, 0., q).unwrap() > 0.);
            let n = u * 0.5 + Vec3::Z * 0.75_f64.sqrt();
            let t = Extent1d::new(-1., 0.).unwrap();
            for (d, near) in [(BAND - r * 1e-17, true), (BAND * 1.01, false)] {
                let p = q + u * d;
                let far = p.x.abs().max(p.y.abs()).max(p.z.abs());
                let acc = scx_num::tol::rounding_of_copies(far).mm();
                let stored = Frame::new(p, n, Vec3::Z).unwrap().z().as_vec();
                for n in [n, stored] {
                    let read = near_end(&c, t, [false, true], q, (p, n), [BAND, acc]);
                    assert_eq!(read, Some(near), "{r} {d}");
                }
            }
        }
    }
}
