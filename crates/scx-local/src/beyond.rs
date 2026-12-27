// Written for solidcorex. Apache-2.0.
//! Whether a box lies wholly past a face's new surface on the side away from its material, or
//! wholly on its material side (the pin's `offset_executive::reach::beyond_surface`, #18252),
//! and a face's outward normal at the middle of its uv box (the pin's `outward_normal`).
//! Shared by the draft's covered recesses (`draft::covered`) and scx-offset's passed
//! features.

use scx_brep::{Brep, FaceId, FaceSide};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::Implicit;
use scx_ssi::general::axial::{self, Axial};
use scx_surface::Surface;

/// The most pieces [`beyond_surface`] proves a quadric over before it gives up (the pin's
/// `BEYOND_PIECES`).
pub const BEYOND_PIECES: usize = 256;

/// The least cosine between the surface's gradient at the face and the face's outward normal
/// (or its opposite) that decides the side: 60 degrees, the pin's.
const SIDE_COSINE: f64 = 0.5;

type I3 = [Ivl; 3];

/// Whether every point of `extent`, grown by `tolerance` on every side, lies past `surface`
/// on the side away from the material of a face moved onto it (the pin's `beyond_surface`).
/// `surface` must be a plane, cylinder, cone or sphere. Its side is read at `at` from the
/// face's outward normal there, `outward`: the equation's gradient (a plane's normal) at `at`
/// must make less than 60 degrees with it or with its opposite, or nothing is decided. Past a
/// plane, the box's signed height over it has the outward sign throughout; past a quadric, so
/// has the equation's value over the box (its implicit form, whose zero set lies within
/// [`Implicit::shift`] of the surface, the box grown by that too), in rounded interval
/// arithmetic, and where the outward side is the negative one the box is on the quadric's own
/// nappe ([`axial::on_nappe`]), the box halved across its widest side until every piece is
/// proved (at most [`BEYOND_PIECES`]). Any other surface, or a side or sign not decided, is
/// `false`.
#[must_use]
pub fn beyond_surface(
    surface: &Surface,
    at: Vec3,
    outward: Vec3,
    extent: &Extent3d,
    tolerance: f64,
) -> bool {
    let grown = |grow: f64| -> Option<I3> {
        let x = [Axis::X, Axis::Y, Axis::Z]
            .map(|a| Ivl::checked(extent.min_at(a) - grow, extent.max_at(a) + grow));
        x.iter().all(|v| v.is_finite() && v.lo <= v.hi).then_some(x)
    };
    // the sense of the gradient `g` that points out of the material: +1 or -1
    let sense = |g: Vec3| -> Option<f64> {
        let lengths = g.length() * outward.length();
        if lengths.is_nan() || lengths <= f64::MIN_POSITIVE {
            return None;
        }
        let cosine = g.dot(outward) / lengths;
        if cosine >= SIDE_COSINE {
            Some(1.0)
        } else if cosine <= -SIDE_COSINE {
            Some(-1.0)
        } else {
            None
        }
    };
    if let Surface::Plane(p) = surface {
        let f = p.frame();
        let (o, n) = (f.origin().to_vec(), f.z().as_vec());
        let (Some(s), Some(x)) = (sense(n), grown(tolerance)) else {
            return false;
        };
        let mut height = Ivl::from(0.0);
        for (xi, (oi, ni)) in x.iter().zip([(o.x, n.x), (o.y, n.y), (o.z, n.z)]) {
            height = height + (*xi - Ivl::from(oi)) * Ivl::from(ni);
        }
        return if s > 0.0 {
            height.lo > 0.0
        } else {
            height.hi < 0.0
        };
    }
    let Some(form) = Implicit::of(surface) else {
        return false;
    };
    let Some(q) = form.axial() else {
        return false;
    };
    let Some(x) = grown(tolerance + form.shift(form.reach(extent) + tolerance)) else {
        return false;
    };
    let point = [Ivl::from(at.x), Ivl::from(at.y), Ivl::from(at.z)];
    let Some((_, g)) = axial::value_and_gradient(&q, point) else {
        return false;
    };
    let Some(s) = sense(Vec3::new(g[0].mid(), g[1].mid(), g[2].mid())) else {
        return false;
    };
    // A corner or the middle of the box on the material side (or on the surface) can be in
    // no proved piece: not past, without the pieces.
    let ends = |v: Ivl| [v.lo, v.mid(), v.hi];
    for a in ends(x[0]) {
        for b in ends(x[1]) {
            for c in ends(x[2]) {
                let at = [a, b, c].map(Ivl::from);
                match axial::value_and_gradient(&q, at) {
                    Some((v, _)) if (s > 0.0 && v.hi <= 0.0) || (s < 0.0 && v.lo >= 0.0) => {
                        return false;
                    }
                    _ => {}
                }
            }
        }
    }
    pieces_beyond(&q, x, s)
}

/// Whether every point of `x` has `q`'s value of sign `s` (and, for `s` negative, lies on
/// its own nappe), the box halved across its widest side until each piece is proved: the
/// equation's form repeats a coordinate, so its value over a wide box is far wider than its
/// range there.
fn pieces_beyond(q: &Axial, x: I3, s: f64) -> bool {
    let mut pieces = vec![x];
    let mut tried = 0;
    while let Some(piece) = pieces.pop() {
        tried += 1;
        if tried > BEYOND_PIECES {
            return false;
        }
        let Some((value, _)) = axial::value_and_gradient(q, piece) else {
            return false;
        };
        let proved = if s > 0.0 {
            value.lo > 0.0
        } else {
            value.hi < 0.0 && axial::on_nappe(q, piece)
        };
        if proved {
            continue;
        }
        // a point of the piece on the material side: not past
        if (s > 0.0 && value.hi <= 0.0) || (s < 0.0 && value.lo >= 0.0) {
            return false;
        }
        let width = |v: &Ivl| v.hi - v.lo;
        let (low, high) = halved(piece, |a, b| width(a).total_cmp(&width(b)));
        pieces.push(low);
        pieces.push(high);
    }
    true
}

/// `piece` halved across its widest side (the first of equal widths).
fn halved(piece: I3, by: impl Fn(&Ivl, &Ivl) -> core::cmp::Ordering) -> (I3, I3) {
    let [x, y, z] = piece;
    let widest = if by(&x, &y).is_ge() && by(&x, &z).is_ge() {
        0
    } else if by(&y, &z).is_ge() {
        1
    } else {
        2
    };
    let split = |v: Ivl| (Ivl::new(v.lo, v.mid()), Ivl::new(v.mid(), v.hi));
    match widest {
        0 => {
            let (a, b) = split(x);
            ([a, y, z], [b, y, z])
        }
        1 => {
            let (a, b) = split(y);
            ([x, a, z], [x, b, z])
        }
        _ => {
            let (a, b) = split(z);
            ([x, y, a], [x, y, b])
        }
    }
}

/// A point of face `f`'s surface at the middle of its uv box, and the face's outward normal
/// there (the pin's `outward_normal`); `None` for a face with solid on both sides or neither,
/// or no normal there.
#[must_use]
pub fn outward_normal(body: &Brep, f: FaceId) -> Option<(Vec3, Vec3)> {
    let face = body.face(f)?;
    let out = match (
        face.shell(FaceSide::Front).region().is_solid(),
        face.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return None,
    };
    let uv = face.uv_box()?.mid();
    let s = face.surface();
    let n = s.normal(uv, [Approach::Above, Approach::Above])?;
    Some((s.point(uv).to_vec(), n.as_vec() * out))
}

/// Whether a flat with straight edges on `corners` is shown to lie in the material once the
/// face `support` is carried on over it, to the resolution (rows `PF9798`, `PF9761`): what a
/// closure over the flat has to show of each face it carries on before the flat may go with a
/// deleted one. `None` for a support that is neither plane nor cylinder, or has no outward side.
///
/// Behind a plane, and inside a cylinder with its material inside, the material is convex, so
/// the whole flat is where its corners are. Outside a hollow cylinder it is not: there the
/// corners must be past the plane that touches the cylinder on the side of `tip`, the flat's
/// corner on the support.
///
/// The distances are taken from the stored origin and axis and enclosed, as a rounded one can
/// read as within the zone from just past it. One the enclosure leaves open is not shown:
/// `Some(false)`.
#[must_use]
pub fn covers(body: &Brep, support: FaceId, corners: &[Point3], tip: Point3) -> Option<bool> {
    let exact: Vec<(Point3, f64)> = corners.iter().map(|&p| (p, 0.0)).collect();
    covers_hull(body, support, &exact, tip)
}

/// Whether `x` is positive, where its sign is shown.
fn sign(x: Ivl) -> Option<bool> {
    (x.lo > 0.0 || x.hi < 0.0).then_some(x.lo > 0.0)
}

/// `p`, off by at most `by` along each axis, from `o`.
fn from(o: Point3, p: Point3, by: f64) -> Vec3<Ivl> {
    let off = |p: f64, o: f64| Ivl::difference(p, o) + Ivl::new(-by, by);
    Vec3::new(off(p.x, o.x), off(p.y, o.y), off(p.z, o.z))
}

/// Whether the material behind the face `support`, carried on, is convex: behind a plane, and
/// inside a cylinder with its material inside. `None` as in [`covers`].
pub(crate) fn convex_behind(body: &Brep, support: FaceId) -> Option<bool> {
    let (on, out) = outward_normal(body, support)?;
    let out = out.map(Ivl::from);
    match body.face(support)?.surface() {
        Surface::Plane(p) => sign(p.frame().z().as_vec().map(Ivl::from).dot(out)).map(|_| true),
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec().map(Ivl::from);
            let arm = from(c.frame().origin(), on.to_point(), 0.0).cross(axis);
            sign(arm.dot(out.cross(axis)))
        }
        _ => None,
    }
}

/// [`covers`] for the hull of `points`, each off by at most the length beside it along each
/// axis.
pub(crate) fn covers_hull(
    body: &Brep,
    support: FaceId,
    points: &[(Point3, f64)],
    tip: Point3,
) -> Option<bool> {
    let zone = Ivl::from(body.resolution().zone().mm());
    let convex = convex_behind(body, support)?;
    match body.face(support)?.surface() {
        Surface::Plane(p) => {
            let (o, n) = (p.frame().origin(), p.frame().z().as_vec().map(Ivl::from));
            let outward = sign(n.dot(outward_normal(body, support)?.1.map(Ivl::from)))?;
            let most = zone * n.norm();
            Some(points.iter().all(|&(v, by)| {
                let height = from(o, v, by).dot(n);
                let height = if outward { height } else { -height };
                height.hi <= most.lo
            }))
        }
        Surface::Cylinder(c) => {
            let (o, axis) = (c.frame().origin(), c.frame().z().as_vec().map(Ivl::from));
            // at a right angle to the axis, as long as `p` is far from it times the axis' length
            let arm = |p: Point3, by: f64| from(o, p, by).cross(axis);
            let r = Ivl::from(c.radius().mm());
            if convex {
                let most = (r + zone) * axis.norm();
                return Some(
                    points
                        .iter()
                        .all(|&(v, by)| arm(v, by).norm().hi <= most.lo),
                );
            }
            let side = arm(tip, 0.0);
            let least = (r - zone) * axis.norm() * side.norm();
            Some(
                points
                    .iter()
                    .all(|&(v, by)| arm(v, by).dot(side).lo >= least.hi),
            )
        }
        _ => None,
    }
}
