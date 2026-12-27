// Written for solidcorex. Apache-2.0.
//! A conical bevel can end on a cylinder or grow back into a full ring.
use super::super::{Request, stage};
use super::flat::support::{
    V, add, between, cross, dot, length, mul, plus, scaled, sqrt, stored, sub,
};
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use scx_brep::{EdgeId, FaceSide, Origin, Origins};
use scx_num::fmath::sin_cos;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane};

mod bore;

struct Plan {
    mouth: Option<(bore::Mouth, bore::Ring)>,
    lid: FaceId,
    changes: Vec<(FaceId, Surface)>,
    bevel: FaceId,
    cut: Surface,
    behind: bool,
    second: Option<FaceId>,
    rims: Vec<EdgeId>,
}

/// The asked cone's circle in the asked cap plane, beside the wall. Every
/// length is enclosed, so what is read off it holds in both proof modes.
struct Rim {
    radius: Ivl,
    slope: f64,
    /// Its centre, from the stored point of the wall's axis.
    tip: V,
    from: Point3,
    /// Its two directions, and the wall's two across the axis.
    arms: [V; 2],
    wall: [V; 2],
    axis: V,
    r: f64,
    /// The asked cone's axis and the asked cap's normal, both out of the stock.
    up: V,
    cap: V,
    /// The lengths above, together.
    size: f64,
    /// What they may be off by.
    slack: f64,
}

impl Rim {
    fn new(c: &Cone, p: &Plane, n: Vec3, w: &Cylinder) -> Self {
        let out = |v: Vec3| stored(if v.dot(n) < 0. { -v } else { v });
        let (z, cap) = (c.frame().z().as_vec(), out(p.frame().z().as_vec()));
        let (up, z) = (out(z), stored(z));
        let apart = between(c.frame().origin(), p.frame().origin());
        let h = dot(apart, cap).div_ulp(dot(z, cap));
        let slope = c.slope() * c.sense().sign();
        let radius = add(c.radius().mm().into(), mul(slope.into(), h));
        let foot = between(w.frame().origin(), c.frame().origin());
        let tip = plus(foot, scaled(z, h));
        let r = w.radius().mm();
        let size = length(foot).hi + length(apart).hi + h.mag() + radius.mag() + r;
        let slope = c.slope().abs();
        Self {
            radius,
            slope,
            tip,
            from: w.frame().origin(),
            arms: [c.frame().x(), c.frame().y()].map(|a| stored(a.as_vec())),
            wall: [w.frame().x(), w.frame().y()].map(|a| stored(a.as_vec())),
            axis: stored(w.frame().z().as_vec()),
            r,
            up,
            cap,
            size,
            slack: Self::slack(slope, size),
        }
    }

    /// What the stored axes may be off by over `size`: they are unit and
    /// square to rounding, and the cap is square to the cone within the angle
    /// `plan` allows.
    fn slack(slope: f64, size: f64) -> f64 {
        128. * f64::EPSILON * (1. + slope) * size
    }

    /// The greatest distance of the circle from the wall's axis where the cap
    /// is square to that axis: the centre's distance and the radius.
    ///
    /// Tighter than [`Self::reach`]: how far off the cap's stored origin lies
    /// counts only by the rounding of the sums it enters. What the stored
    /// axes may be off by is taken over these lengths alone.
    fn upright(&self) -> Ivl {
        let off = length(cross(self.tip, self.axis)).div_ulp(length(self.axis));
        let far = add(off, self.radius);
        let slack = Self::slack(self.slope, off.hi + self.radius.mag() + self.r);
        add(far, Ivl::new(-slack, slack))
    }

    /// Whether the wall's end in the plane at `q` with the outward normal
    /// `m` lies below the cap and inside the cone, by more than `zone`.
    ///
    /// The end is an ellipse on oblique stock. How far a point lies past the
    /// cone (its distance from the cone's axis less the cone's radius there)
    /// is convex, and so is its height, so both are greatest at a corner of
    /// any polygon round the end. Off the cone by `d` that excess changes by at
    /// most `d` times the root of 1 + slope squared.
    fn clears(&self, (q, m): (Point3, Vec3), zone: f64) -> bool {
        const CORNERS: u32 = 64;
        // Above 1 / cos(pi / CORNERS), so the corners' rounding is covered.
        const ROUND: f64 = 1.0013;
        let m = stored(m);
        let square = dot(self.axis, m);
        let onto = |v: V| {
            let back = dot(v, m).div_ulp(square);
            plus(v, scaled(self.axis, sub(0.0.into(), back)))
        };
        let below = dot(between(self.from, q), m).div_ulp(square);
        let to_cap = plus(self.tip, scaled(self.axis, sub(0.0.into(), below)));
        let sides = self.wall.map(|v| scaled(onto(v), (-self.r * ROUND).into()));
        let slope = Ivl::from(self.slope);
        let steep = mul(zone.into(), sqrt(add(1.0.into(), slope.square())));
        (0..CORNERS).all(|i| {
            let (s, c) = sin_cos(core::f64::consts::TAU * f64::from(i) / f64::from(CORNERS));
            // From the corner to the circle's centre.
            let v = plus(
                to_cap,
                plus(scaled(sides[0], c.into()), scaled(sides[1], s.into())),
            );
            let slack: Ivl = Self::slack(self.slope, self.size + length(v).hi).into();
            let inside = add(self.radius, mul(dot(v, self.up), slope));
            let past = sub(inside, length(cross(v, self.up)));
            sub(dot(v, self.cap), slack).lo > zone && sub(past, slack).lo > steep.hi
        })
    }

    /// The least and the greatest distance of the circle from the wall's
    /// axis. The least is bounded from above only, by a point of the circle.
    ///
    /// Seen along the axis the circle is `q + M e`, with `e` a unit vector.
    /// Any point of it bounds the greatest distance from below. For any `k`
    /// above both eigenvalues of `N = M'M`, no point is farther, squared,
    /// than `q.q + k + g.(k - N)^-1 g` with `g = M'q`. The farthest point
    /// has `M'(q + M e) = k e`, and that `k` gives its distance itself.
    fn reach(&self) -> [Ivl; 2] {
        type P = [Ivl; 2];
        let seen = |v: V| -> P { self.wall.map(|a| dot(a, v)) };
        let inner = |a: P, b: P| add(mul(a[0], b[0]), mul(a[1], b[1]));
        let q = seen(self.tip);
        let [a, b] = self.arms.map(|e| seen(scaled(e, self.radius)));
        // Rounded: it only finds where the two points lie.
        let squared = |t: f64| {
            let (s, c) = sin_cos(t);
            let on = |q: Ivl, a: Ivl, b: Ivl| q.mid() + c * a.mid() + s * b.mid();
            let (x, y) = (on(q[0], a[0], b[0]), on(q[1], a[1], b[1]));
            x * x + y * y
        };
        let find = |sign: f64| {
            const STEPS: u32 = 64;
            let step = core::f64::consts::TAU / f64::from(STEPS);
            let value = |t: f64| sign * squared(t);
            let mut best = (0..STEPS)
                .map(|i| f64::from(i) * step)
                .max_by(|&x, &y| value(x).total_cmp(&value(y)))
                .unwrap_or(0.);
            let mut wide = step;
            while wide > 1e-9 {
                match [best - wide, best + wide]
                    .into_iter()
                    .find(|&t| value(t) > value(best))
                {
                    Some(t) => best = t,
                    None => wide *= 0.5,
                }
            }
            best
        };
        // A point of the circle, whatever the sine and cosine rounded to.
        let point = |t: f64| -> P {
            let (s, c) = sin_cos(t);
            let e = [c, s].map(Ivl::from);
            let one = sqrt(inner(e, e));
            let on = |q: Ivl, a: Ivl, b: Ivl| add(q, add(mul(a, e[0]), mul(b, e[1])).div_ulp(one));
            [on(q[0], a[0], b[0]), on(q[1], a[1], b[1])]
        };
        let size = |v: P| sqrt(add(v[0].square(), v[1].square()));
        let (low, high) = (point(find(-1.)), point(find(1.)));
        let near = (size(low).hi + self.slack).next_up();
        let least = (size(high).lo - self.slack).next_down();
        // The farthest point's own k, but not below the greater eigenvalue,
        // which it may equal (a circle beside a leaning wall). Raising it a
        // little adds some 1e-9 of the distance and keeps the quotient below
        // clear of its rounding there.
        let [x, y] = [a, b].map(|v| inner(v, high).mid());
        let (na, nb, off) = (inner(a, a).mid(), inner(b, b).mid(), inner(a, b).mid());
        let half = 0.5 * (na - nb);
        let root = scx_num::vector3d::sqrt;
        let top = 0.5 * (na + nb) + root(half * half + off * off);
        let k = Ivl::from(root(x * x + y * y).max(top) * (1. + 4e-9));
        // Eliminated from the larger pivot, so that the small one divides only
        // what vanishes with it.
        let [a, b] = if na < nb { [a, b] } else { [b, a] };
        let (da, db, nab) = (sub(k, inner(a, a)), sub(k, inner(b, b)), inner(a, b));
        let (ga, gb) = (inner(a, q), inner(b, q));
        let last = sub(db, nab.square().div_ulp(da));
        let most = if da.is_positive() && last.is_positive() {
            let left = add(gb, mul(nab, ga).div_ulp(da));
            let rest = add(ga.square().div_ulp(da), left.square().div_ulp(last));
            (sqrt(add(add(inner(q, q), k), rest)).hi + self.slack).next_up()
        } else {
            f64::INFINITY
        };
        [Ivl::new(0., near), Ivl::new(least, most)]
    }
}

fn plan(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Result<Plan, OffsetError>> {
    // On oblique stock the plane circle can cross the wall four
    // times, leaving two separate pieces of the same bevel.
    let mut bands = Vec::new();
    let mut lid = None;
    let mut wall = None;
    for &id in ids {
        tick()?;
        match b.face(id)?.surface() {
            Surface::Plane(_) if lid.replace(id).is_none() => {}
            Surface::Cylinder(_) if wall.replace(id).is_none() => {}
            Surface::Cone(_) => bands.push(id),
            _ => return None,
        }
    }
    if bands.len() != 1 && (bands.len() != 2 || b.faces().len() != 5) {
        return None;
    }
    bands.sort_unstable();
    let bevel = *bands.first()?;
    let second = bands.get(1).copied();
    // A lateral drag leaves the supporting plane invariant. It
    // need not be listed among the changed faces.
    for &id in &bands {
        for fin in b.face(id)?.uses() {
            tick()?;
            for other in fin.edge().fins() {
                if matches!(b.face(other.face)?.surface(), Surface::Plane(_)) {
                    if lid.is_some_and(|old| old != other.face) {
                        return None;
                    }
                    lid = Some(other.face);
                }
            }
        }
    }
    let lid = lid?;
    let target = |id| match request {
        Request::Motion(Motion::Translate(v)) if v.is_finite() => Some(
            b.face(id)?
                .surface()
                .transformed(&Affine::translation(v))
                .ok()?
                .0,
        ),
        Request::Supports(with) => Some(with.iter().find(|(f, _)| *f == id)?.1.clone()),
        Request::Motion(_) => None,
    };
    let cap = b.face(lid)?;
    let band = b.face(bevel)?;
    let Surface::Cone(before) = band.surface() else {
        return None;
    };
    let end = if ids.contains(&lid) {
        target(lid)?
    } else {
        cap.surface().clone()
    };
    let cut = target(bevel)?;
    let mut changes = Vec::new();
    if ids.contains(&lid) {
        changes.push((lid, end.clone()));
    }
    let cylinder = if let Some(id) = wall {
        let Surface::Cylinder(w) = target(id)? else {
            return None;
        };
        changes.push((id, Surface::Cylinder(w)));
        Some((id, w))
    } else {
        None
    };
    if second.is_none()
        && let Some((mouth, next)) = bore::event(b, bevel, lid, &cut, &end, cylinder, tick)
    {
        let Surface::Cone(c) = &cut else { return None };
        let behind = c.sense().sign() < 0.;
        return Some(Ok(Plan {
            lid,
            changes,
            bevel,
            cut,
            behind,
            second,
            rims: vec![mouth.rim],
            mouth: Some((mouth, next)),
        }));
    }
    if wall.is_some() || bands.len() + 3 != b.faces().len() {
        return None;
    }
    if let Some(other) = second {
        let face = b.face(other)?;
        if face.surface() != band.surface()
            || face.shell(FaceSide::Front).region().is_solid()
                != band.shell(FaceSide::Front).region().is_solid()
            || target(other)? != cut
        {
            return None;
        }
    }
    let (Surface::Plane(old), Surface::Plane(p), Surface::Cone(c)) = (cap.surface(), &end, &cut)
    else {
        return None;
    };
    let (_, n) = crate::thin::outward_plane(cap)?;
    let eps = 64. * f64::EPSILON;
    let axis = c.frame().z().as_vec() * c.sense().sign();
    // Only an exterior taper, never the flared mouth of a bore.
    let old_axis = before.frame().z().as_vec() * before.sense().sign();
    if band.shell(FaceSide::Front).region().is_solid() == (before.sense().sign() > 0.)
        || old_axis.cross(n).length() > eps
        || old_axis.dot(n) * before.slope() >= 0.
        || p.frame().z().as_vec().dot(old.frame().z().as_vec()) <= 0.
        || p.frame().z().as_vec().cross(n).length() > eps
        || axis.cross(n).length() > eps
        || axis.dot(n) * c.slope() >= 0.
    {
        return None;
    }
    let other = |f: scx_brep::Face<'_>| f.id() != lid && !bands.contains(&f.id());
    let side = b
        .faces()
        .find(|f| other(*f) && matches!(f.surface(), Surface::Cylinder(_)))?;
    let Surface::Cylinder(w) = side.surface() else {
        return None;
    };
    let base = b.faces().find(|f| other(*f) && f.id() != side.id())?;
    let (q, m) = crate::thin::outward_plane(base)?;
    let u = w.frame().z().as_vec();
    let zone = b.resolution().zone().mm();
    if side.shell(FaceSide::Front).region().is_solid() == (w.sense().sign() > 0.)
        || n.dot(u) * m.dot(u) >= 0.
        || b.lumps().take(2).count() != 1
    {
        return None;
    }
    // A cut through the opposite disk would be a different event.
    for fin in base.uses() {
        tick()?;
        if fin.edge().fins().find(|f| f.face != base.id())?.face != side.id() {
            return None;
        }
    }
    let circle = Rim::new(c, p, n, w);
    if circle.radius.lo <= zone || !circle.clears((q, m), zone) {
        return None;
    }
    let mut meets = false;
    let mut rims = Vec::new();
    for fin in cap.uses() {
        tick()?;
        let e = fin.edge();
        match e.fins().find(|f| f.face != lid)?.face {
            id if id == side.id() => meets = true,
            id if bands.contains(&id) => rims.push((id, e.id())),
            _ => return None,
        }
    }
    // At exact tangency the cap and cylinder have a vertex in common,
    // with no arc between them. Read it from incidence, including seams.
    rims.sort_unstable();
    if !rims.iter().map(|x| x.0).eq(bands) {
        return None;
    }
    let rim = rims.first()?.1;
    let mut touches = false;
    if !meets {
        for edge in b.edge(rim)?.start().edges() {
            tick()?;
            if edge.fins().any(|f| f.face == side.id()) {
                touches = true;
                break;
            }
        }
    }
    let [near, far] = circle.reach();
    let r = w.radius().mm();
    let crosses = far.lo > r + zone && near.hi < r - zone;
    // Axial stock, where the projected rim is a circle.
    let beside = n.cross(u).length() <= eps && near.hi < r - zone;
    // The bevel is a face of its own while its narrowest width, along the
    // slope from the rim to the wall, is above one zone. That is the
    // ordinary move, and the contact below begins where it ends.
    let short = if beside {
        let k = c.slope();
        zone * k.abs() / scx_num::vector3d::sqrt(1. + k * k)
    } else {
        zone
    };
    let closes = far.hi < r - short;
    // An overlap that rounding does not explain is no contact, and up to one
    // zone it is no crossing either: the split of a solid merges the two
    // crossings there without the cap's short edge between them (row PF8129).
    let over = beside && circle.upright().lo > r;
    let tangent = beside && far.lo >= r - short && !over;
    if over && !meets && !crosses {
        return Some(Err(super::super::topology(ids)));
    }
    if !((meets || touches) && closes || !meets && crosses || !touches && tangent) {
        return None;
    }
    let behind = c.sense().sign() > 0.;
    Some(Ok(Plan {
        lid,
        changes,
        bevel,
        cut,
        behind,
        second,
        mouth: None,
        rims: rims.into_iter().map(|x| x.1).collect(),
    }))
}

pub(in crate::direct) fn trim(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(p) = super::scan(cx, &mut budget, |tick| plan(b, ids, request, tick))? else {
        return Ok(None);
    };
    let p = p?;
    let invalid = || super::super::topology(ids);
    // Restore the cylinder before moving its end. The section discards
    // the outer part and carries the old bevel as the cutter's origin.
    let healed = stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_picks_alone(b, &[p.bevel], cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    // The two patches are disconnected. Close their separate
    // boundaries in order, following the surviving face.
    let healed = if let Some(id) = p.second {
        let [next] = healed.changes.faces.kept(id)[..] else {
            return Err(invalid());
        };
        let rest = stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::delete_picks_alone(&healed.body, &[next], cx).map_err(OffsetError::Local)
            },
            |d| Some(&d.report),
        )?;
        healed.then(rest)
    } else {
        healed
    };
    if healed.changes.faces.kept(p.lid).len() != 1 {
        return Err(invalid());
    }
    // Remap the selected stock supports across healing. The cone
    // will be applied to this jointly edited stock, so the sharp
    // ends of the old partial bevel need no individual continuation.
    let mut changes = p.changes;
    let stock = if changes.is_empty() {
        healed.kind::<Moved>()
    } else {
        for (face, _) in &mut changes {
            let [kept] = healed.changes.faces.kept(*face)[..] else {
                return Err(invalid());
            };
            *face = kept;
        }
        let moved = stage(
            cx,
            &mut budget,
            |cx| scx_local::replace_faces(&healed.body, &changes, cx).map_err(OffsetError::Local),
            |d| Some(&d.report),
        )?;
        healed.kind::<Moved>().then(moved.kind())
    };
    let mut made = stage(
        cx,
        &mut budget,
        |cx| super::section(stock, p.bevel, &p.cut, p.behind, None, cx, cx.budget()),
        |v| v.as_ref().map(|r| &r.report),
    )?
    .ok_or_else(invalid)?;
    let [cap] = made.changes.faces.kept(p.lid)[..] else {
        return Err(invalid());
    };
    let cones = made.changes.faces.kept(p.bevel);
    if cones.is_empty() {
        return Err(invalid());
    }
    if let Some((mouth, next)) = p.mouth {
        let [new] = cones[..] else {
            return Err(invalid());
        };
        let [wall] = made.changes.faces.kept(mouth.wall)[..] else {
            return Err(invalid());
        };
        let after = super::scan(cx, &mut budget, |tick| {
            if made.body.faces().len() != b.faces().len() {
                return None;
            }
            for face in b.faces() {
                tick()?;
                if made.changes.faces.kept(face.id()).len() != 1 {
                    return None;
                }
            }
            bore::read(&made.body, new, cap, tick)
        })?
        .ok_or_else(invalid)?;
        if after.wall != wall || after.state != next {
            return Err(invalid());
        }
        for (id, origins) in &mut made.changes.edges.created {
            if after.lips.contains(id) {
                *origins = Origins::new(mouth.lips.iter().copied().map(Origin::Edge).collect());
            }
        }
    }
    if let Some(other) = p.second {
        for (id, origins) in &mut made.changes.faces.created {
            if cones.contains(id) {
                *origins = Origins::new(vec![Origin::Face(p.bevel), Origin::Face(other)]);
            }
        }
    }
    // Only the intersection of these two supports continues the
    // original rim. The new arc on the cylinder is a different edge.
    for (id, origins) in &mut made.changes.edges.created {
        let edge = made.body.edge(*id).ok_or_else(invalid)?;
        if edge.fins().any(|u| u.face == cap) && edge.fins().any(|u| cones.contains(&u.face)) {
            *origins = Origins::new(p.rims.iter().copied().map(Origin::Edge).collect());
        }
    }
    made.report = scx_brep::op::Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    /// The wall along `u` through `at`, radius 10, and a 45 degree bevel with
    /// a rim of 9 about the z axis, its centre at `at + d`.
    fn rim(at: Point3, u: Vec3, d: Vec3) -> Rim {
        let mm = Length::from_mm;
        let x = if u.z.abs() < 0.9 { Vec3::Z } else { Vec3::X };
        let wall = Frame::new(at - u * 7., u, x - u * u.dot(x)).unwrap();
        let w = Cylinder::new(wall, mm(10.), Sense::Forward).unwrap();
        // The bevel's own origin lies 5 below the cap.
        let foot = Frame::new(at + d - Vec3::Z * 5., Vec3::Z, Vec3::X + Vec3::Y).unwrap();
        let c = Cone::new(foot, mm(14.), -core::f64::consts::FRAC_PI_4, Sense::Forward).unwrap();
        let p = Plane::new(Frame::new(at + d + Vec3::Y * 40., Vec3::Z, Vec3::X).unwrap());
        Rim::new(&c, &p, Vec3::Z, &w)
    }

    #[test]
    fn the_rim_is_enclosed_beside_an_upright_and_a_leaning_wall() {
        for at in [Point3::ORIGIN, Point3::new(4e4, -7e4, 2e4)] {
            let within = if at == Point3::ORIGIN { 1e-7 } else { 1e-6 };
            // Upright: a circle of 9 about a centre d away.
            for d in [0., 0.5, 1., 3., 9., 12.] {
                let [near, far] = rim(at, Vec3::Z, Vec3::new(d * 0.6, d * 0.8, 0.)).reach();
                assert!(far.lo <= d + 9. && d + 9. <= far.hi, "{d} {far:?}");
                assert!(far.hi - far.lo < within, "{d} {far:?}");
                assert!(near.hi >= (d - 9.).abs() && near.hi < (d - 9.).abs() + within);
            }
            // Leaning by a: an ellipse of 9 by 9 cos a. Off its long axis by e
            // the farthest point is, with s = sin a, at 9 squared + e squared / s
            // squared where e cos a < 9 s squared, else at e + 9 cos a.
            for (s, c) in [(0.28, 0.96), (0.6, 0.8)] {
                for e in [0., 0.2, 0.7, 3., 7.] {
                    let u = Vec3::new(s, 0., c);
                    let [near, far] = rim(at, u, Vec3::X * (e / c)).reach();
                    let want = if e * c < 9. * s * s {
                        scx_num::vector3d::sqrt(81. + e * e / (s * s))
                    } else {
                        e + 9. * c
                    };
                    assert!(far.lo <= want && want <= far.hi, "{s} {e} {far:?} {want}");
                    assert!(far.hi - far.lo < within, "{s} {e} {far:?}");
                    assert!(
                        (near.hi - (e - 9. * c).abs()).abs() < within,
                        "{s} {e} {near:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn the_opposite_end_must_lie_inside_the_bevel() {
        let r = rim(Point3::ORIGIN, Vec3::Z, Vec3::X * 2.);
        let end = |z: f64, m: Vec3| r.clears((Point3::new(0., 0., z), m), 1e-5);
        // At depth t the bevel is 9 + t about a centre 2 off: 12 reaches the
        // rim. The polygon stands 0.013 outside it.
        assert!(end(-3.02, -Vec3::Z) && !end(-3., -Vec3::Z) && !end(-2.9, -Vec3::Z));
        assert!(!end(1., -Vec3::Z));
        // A leaning end, 7.5 lower at x = 10 and 7.5 higher at x = -10, where
        // it is 12 from the bevel's axis: clear once its middle is 10.5 down.
        let m = Vec3::new(-0.6, 0., -0.8);
        assert!(end(-10.55, m) && !end(-10.45, m));
    }

    #[test]
    fn a_steep_bevel_s_gap_to_the_opposite_end_is_a_distance() {
        // Radius 0.01, a rim of 0.009 moved by 0.002 and slope 5: the bevel
        // meets the wall 0.0006 down. Its distance from an end at depth d is
        // 5 (d - 0.0006) over the root of 26: one resolution at 0.0006102.
        let mm = Length::from_mm;
        let at = Point3::new(0.002, 0., 0.);
        let wall = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let w = Cylinder::new(wall, mm(0.01), Sense::Forward).unwrap();
        let cap = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let c = Cone::new(cap, mm(0.009), -scx_num::fmath::atan(5.), Sense::Forward).unwrap();
        let r = Rim::new(&c, &Plane::new(cap), Vec3::Z, &w);
        let [near, far] = r.reach();
        assert!(far.lo > 0.01 + 1e-5 && near.hi < 0.01 - 1e-5);
        let end = |d: f64| r.clears((Point3::new(0., 0., -d), -Vec3::Z), 1e-5);
        assert!(!end(0.000_605) && !end(0.000_61) && end(0.000_62));
    }
}
