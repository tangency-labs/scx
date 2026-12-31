// Written for solidcorex. Apache-2.0.
//! The plane sections of the analytic kinds (research 63 SS5; the table in [`super`]).
//!
//! Each kind works in its own axes ([`Axes`]: z along the axis times the sense), with the
//! plane's normal `n = (nx, ny, nz)` there and `d = n . (p0 - o)`, the plane's offset from
//! the kind's origin. Where the plane leans off the axis, `s = |(nx, ny)|`, `e_r` is the
//! horizontal unit vector along `(nx, ny)` and `e_t = z x e_r`: `e_t` lies in the plane.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::VecDeque;

use scx_curve::Curve2;
use scx_num::expansion::{Expansion as Exact, difference3, dot3, vec3};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cone, Cylinder, Definition, Plane, Sphere, Surface, Torus};

use super::Contact::{Tangent, Transversal};
use super::clip::{Axes, Clip, Part, Raw, Shape, Side, Tip, step_bounds};
use super::extruded::parallel::beside;
use super::{BallAtPlane, Intersection, extruded, nodal, swept};
use crate::general::Branch;

pub(super) mod hyperboloid;
pub(super) mod mouth;

/// A conic's semi-axis longer than this many units of its last place past the tolerance is
/// beyond the precision of the closed form: [`Closed::General`]. `2^-50`, a few units of
/// the last place.
const PRECISION: f64 = 8.881_784_197_001_252e-16;

/// What a kind's section found before clipping: the curves, the touch points and the
/// branch points where the curves cross (the surfaces tangent there).
#[derive(Default)]
pub(super) struct Found {
    pub(super) raws: Vec<Raw>,
    pub(super) touches: Vec<Point3>,
    pub(super) branches: Vec<Point3>,
    /// Points of the curves where a surface can write no pcurve for them
    /// ([`super::IntersectionPoint::narrow`]).
    unwritable: Vec<Point3>,
}

impl Found {
    pub(super) fn conic(
        &mut self,
        c: Point3,
        a: Vec3,
        b: Vec3,
        circle: bool,
        contact: super::Contact,
    ) {
        self.raws
            .push(Raw::new(Shape::Conic { c, a, b, circle }, contact));
    }

    fn parabola(&mut self, v: Point3, x: Vec3, y: Vec3) {
        self.raws
            .push(Raw::new(Shape::Parabola { v, x, y }, Transversal));
    }

    fn hyperbola(&mut self, c: Point3, a: Vec3, b: Vec3) {
        self.raws
            .push(Raw::new(Shape::Hyperbola { c, a, b }, Transversal));
    }

    pub(super) fn line(&mut self, o: Point3, d: Vec3, contact: super::Contact) -> Option<()> {
        let d = *d.normalized()?;
        self.raws.push(Raw::new(Shape::Line { o, d }, contact));
        Some(())
    }
}

/// Which of the pair the plane is: its curves run along the first's normal across the
/// second's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Order {
    /// `n_s x n_plane`.
    PlaneSecond,
    /// `n_plane x n_s`.
    PlaneFirst,
}

/// Whether the pair is a net that is an extrusion and a plane along its sweep that may meet within
/// `tol`: the rulings where ([`extruded::may_meet`]).
pub(crate) fn may_meet(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    tol: Length,
) -> Vec<[Point3; 2]> {
    match (a, b) {
        (Surface::Nurbs(n), Surface::Plane(p)) => extruded::may_meet(n, ae, p, be, tol.mm()),
        (Surface::Plane(p), Surface::Nurbs(n)) => extruded::may_meet(n, be, p, ae, tol.mm()),
        _ => Vec::new(),
    }
}

/// The touch of two level tubes a hair off being alike, where no method tells at `tol` whether they
/// meet ([`super::level::undecided`]); `None` for any other pair.
pub(crate) fn unresolved_touch(s: [&Surface; 2], e: [&Extent2d; 2], tol: Length) -> Option<Point3> {
    super::level::undecided(s, e, tol.mm())
}

/// A place where a net of degree one along one parameter may meet a plane farther than `tol` from each
/// of the tangent `curves` it was found to touch it along; `None` where there is none, and for any
/// other pair ([`beside::beside`]).
pub(crate) fn beside_tangents(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    tol: Length,
    curves: &[Branch],
) -> Option<Point3> {
    let (first, n, ne, p, pe) = match (a, b) {
        (Surface::Nurbs(n), Surface::Plane(p)) => (true, n, ae, p, be),
        (Surface::Plane(p), Surface::Nurbs(n)) => (false, n, be, p, ae),
        _ => return None,
    };
    let found: Vec<beside::Found<'_>> = curves
        .iter()
        .map(|c| {
            let [on_a, on_b] = &c.pcurves;
            let image: &[[f64; 2]] = match if first { on_a } else { on_b } {
                Curve2::Nurbs(q) => q.points(),
                _ => &[],
            };
            (&*c.curve, image)
        })
        .collect();
    beside::beside(n, ne, p, pe, tol.mm(), &found)
}

/// The section of `s` over `se` by `plane` over `pe` within `tol`, its curves oriented by
/// `order`; two planar faces read by `rims` (`s`'s, then `plane`'s) where given.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, the tolerances, the order and the rims"
)]
pub(super) fn section(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: Length,
    res: Resolution,
    order: Order,
    rims: super::Rims,
    beyond: super::Beyond<'_>,
) -> Closed<Intersection> {
    let tol = tol.mm();
    if let Surface::Procedural(q) = s
        && let Definition::Extrusion(e) = q.definition()
        && let Some(answer) = extruded::in_plane(s, e, se, plane, pe, tol)
    {
        // The surface is first here; plane-first swaps it back.
        return Closed::Solved(answer);
    }
    if let Surface::Procedural(q) = s
        && let Definition::Extrusion(e) = q.definition()
        && let Some(answer) = extruded::across(e, se, plane, pe, tol, order)
    {
        return Closed::Solved(answer);
    }
    if let Surface::Procedural(q) = s
        && let Some(answer) = super::screw_plane::section(q, se, plane, pe, tol, order)
    {
        // A screw sweep of a line: its section on the net in closed form (PF1572, PF1577).
        return Closed::Solved(answer);
    }
    if let Surface::Nurbs(n) = s
        && let Some(answer) = extruded::ruled(n, se, plane, pe, tol, order)
    {
        return Closed::Solved(answer);
    }
    // perf: an extrusion's net that `ruled` left open is read once more to be told as one.
    if let Surface::Nurbs(n) = s
        && !extruded::is_along(n, se, plane, tol)
        && let Some(answer) = swept::plane(n, se, plane, pe, tol, res.zone().mm(), order)
    {
        return Closed::Solved(answer);
    }
    if let Surface::Procedural(q) = s
        && let Some(answer) = super::meridian_plane::section(q, se, plane, pe, tol, order)
    {
        // A plane through a revolution's axis: the generator turned into its halves (PF2641).
        // perf: a definition match, the generator's NURBS and its reach per revolution-plane
        // pair; the half-plane test only where the plane holds the axis.
        return Closed::Solved(answer);
    }
    if let Surface::Procedural(q) = s
        && let Definition::Revolution(r) = q.definition()
        && let Some(h) = hyperboloid::Hyperboloid::of(r, se)
    {
        // A line revolved about a skew axis: the hyperboloid's conic.
        let flat = Part::plane(plane, pe);
        let clip = match order {
            Order::PlaneSecond => Clip::new(Part::hyperboloid(h), flat, tol),
            Order::PlaneFirst => Clip::new(flat, Part::hyperboloid(h), tol),
        };
        let mut found = Found::default();
        if h.section(*plane.frame().z(), plane.frame().origin(), tol, &mut found)
            .is_none()
        {
            return Closed::General;
        }
        return clipped(&clip, found, tol);
    }
    if let Some(answer) = super::spindle::plane(s, se, plane, pe, tol, order) {
        // A spindle torus's part cut through its axis: the torus's meridians (PF1529).
        return answer;
    }
    let Some(part) = Part::of(s, se) else {
        // A plane square to the axis of a revolution with a section of its own (row PF12005). A
        // net is left to the general method: its rims are splines, and where one lies in the plane
        // a Boolean places the circle's points on it by feet it does not prove, which it need not
        // for the rim alone.
        if !matches!(s, Surface::Procedural(_)) {
            return Closed::General;
        }
        let (flat, zone) = (Surface::Plane(*plane), res.zone().mm());
        let met = match order {
            Order::PlaneSecond => super::parallels::meet(s, se, &flat, pe, tol, zone),
            Order::PlaneFirst => super::parallels::meet(&flat, pe, s, se, tol, zone),
        };
        return met.map_or(Closed::General, Closed::Solved);
    };
    let flat = Part::plane(plane, pe);
    let clip = match order {
        Order::PlaneSecond => Clip::new(part, flat, tol).over_seams(beyond.parts()),
        Order::PlaneFirst => Clip::new(flat, part, tol).over_seams(beyond.swapped().parts()),
    };
    let n = *plane.frame().z();
    let p0 = plane.frame().origin();
    if let Surface::Torus(k) = s
        && let Some(answer) = nodal::torus_plane(
            &Axes::new(k.frame(), k.sense()),
            [k.major().mm(), k.minor().mm()],
            (n, p0),
            &clip,
            tol,
        )
    {
        return answer;
    }
    let mut found = Found::default();
    let solved = match s {
        Surface::Plane(k) => match plane_plane(s, k, se, plane, pe, tol, &clip, rims, &mut found) {
            Some(PlanePlane::Coincident(o)) => {
                // The surface is first here; plane-first swaps it back.
                return Closed::Solved(Intersection::Coincident(vec![o]));
            }
            Some(PlanePlane::Banded(answer)) => return answer,
            Some(PlanePlane::Other) => Some(()),
            None => None,
        },
        Surface::Cylinder(k) => {
            // perf: four corner points per plane-cylinder pair. A cylinder taller than the
            // plane face it nears now reads tangent where it leans within the zone over the
            // face, so the boolean opens it by the mouth (its lines cut and proved) rather
            // than as a film: about twice the Boolean (research 88, PF2938).
            let span = heights(&Axes::new(k.frame(), k.sense()), plane, pe);
            cylinder(k, se, n, p0, span, tol, &mut found)
                .and_then(|()| cylinder_kept(k, se, (plane, pe), span, &clip, &mut found))
        }
        // Either way's line is held to the faces' trims, which an extent does not tell of.
        Surface::Cone(k) => cone_touch(k, se, (plane, pe), &clip, &mut found)
            .or_else(|| cone(k, se, n, p0, tol, &mut found))
            .and_then(|()| cone_kept(k, se, (plane, pe), &clip, &mut found))
            .filter(|()| cone_touches_held(k, se, (n, p0), &found.raws, tol))
            .map(|()| {
                for raw in &mut found.raws {
                    if let Shape::Conic { circle, .. } = raw.shape {
                        let cut = tip_cut(k, se, n, p0, circle, tol);
                        raw.tip = cut.0;
                        found.unwritable.extend(cut.1);
                    }
                }
            }),
        Surface::Sphere(k) => {
            sphere(k, plane, [tol, res.zone().mm()], &mut found);
            Some(())
        }
        Surface::Torus(k) => torus(k, &clip, n, p0, [tol, res.zone().mm()], &mut found),
        _ => None,
    };
    if solved.is_none() {
        return Closed::General;
    }
    clipped(&clip, found, tol)
}

/// The found curves and points clipped to both extents, the curves cut at the branch points
/// on them (each within `tol` of a curve).
pub(super) fn clipped(clip: &Clip<'_>, found: Found, tol: f64) -> Closed<Intersection> {
    let Found {
        mut raws,
        touches,
        branches,
        unwritable,
    } = found;
    for raw in &mut raws {
        for &p in &branches {
            raw.branch_at(p, tol);
        }
    }
    let (mut curves, mut points) = (Vec::new(), Vec::new());
    if clip.clip(raws, &mut curves, &mut points).is_none() {
        return Closed::General;
    }
    for p in touches.into_iter().chain(branches) {
        clip.point(p, Tangent, &mut points);
    }
    let first = points.len();
    for p in unwritable {
        clip.point(p, Transversal, &mut points);
    }
    for p in points.iter_mut().skip(first) {
        p.narrow = true;
    }
    Closed::Solved(Intersection::pieces(curves, points))
}

/// The local normal, `s`, `e_r` and `e_t` (both zero when `s` is).
fn lean(axes: &Axes, n: Vec3) -> ([f64; 3], f64, [f64; 3], [f64; 3]) {
    let l = axes.local_vec(n);
    let [nx, ny, _] = l;
    let s = fmath::hypot(nx, ny);
    if s == 0.0 {
        return (l, s, [0.0; 3], [0.0; 3]);
    }
    (l, s, [nx / s, ny / s, 0.0], [-ny / s, nx / s, 0.0])
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    a.map(|x| x * k)
}

const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// Whether the part of a cylinder or cone between two rims, each `(height, radius)` in its
/// axes, lies off the plane `n . p = d` (`nz` and `s` the normal's axial and radial parts)
/// by more than `tol` on one side. Each generator is a segment from one rim to the other,
/// so the part lies in the rims' convex hull; a rim's signed distances from the plane span
/// `nz v - d` give or take `|rho| s`.
fn apart(d: f64, nz: f64, s: f64, rims: [(f64, f64); 2], tol: f64) -> bool {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (v, rho) in rims {
        let (c, w) = (nz * v - d, rho.abs() * s);
        lo = lo.min(c - w);
        hi = hi.max(c + w);
    }
    lo > tol || hi < -tol
}

enum PlanePlane {
    Coincident(super::Overlap),
    /// The band about a shallow crossing ([`super::band::planes`]).
    Banded(Closed<Intersection>),
    Other,
}

/// Two planes: a line, coincident over an overlap, or apart.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, the tolerance, the clip and the rims"
)]
fn plane_plane(
    s: &Surface,
    k: &Plane,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    clip: &Clip<'_>,
    rims: super::Rims,
    found: &mut Found,
) -> Option<PlanePlane> {
    let (fs, fp) = (k.frame(), plane.frame());
    let n = *fp.z();
    let p0 = fp.origin();
    let a = n.dot(*fs.x());
    let b = n.dot(*fs.y());
    let c = n.dot(fs.origin() - p0);
    let f = |u: f64, v: f64| a * u + b * v + c;
    let fc = corners_of(se).map(|(u, v)| f(u, v));
    // The other face's corners off this plane: the gap is affine, so the corners of either
    // extent bound it over that face, and the faces share only what lies over both. A small
    // face within `tol` of a large one's plane is one place with it wherever they meet, read
    // from whichever face is the small one, so the answer does not hang on the order of the
    // operands (PF3191: a pin's end tilted 1e-5 rad against a block's face).
    let (nk, k0) = (*fs.z(), fs.origin());
    let fo = corners_of(pe).map(|(u, v)| nk.dot(plane.point(Point2::new(u, v)) - k0));
    // Within `tol` is the same place; at it, not (Brett's 12-10 sub-resolution ruling,
    // clause (e): nothing at or above the resolution is removed, PF2788). Two planes exactly
    // `tol` apart are two planes, apart.
    let within = |c: &[f64; 4]| c.iter().all(|x| x.abs() < tol);
    if within(&fc) || within(&fo) {
        return Some(match super::overlap::planes(k, se, plane, pe, tol) {
            Some(o) => PlanePlane::Coincident(o),
            None => PlanePlane::Other,
        });
    }
    if fc.iter().all(|&x| x >= tol) || fc.iter().all(|&x| x <= -tol) {
        return Some(PlanePlane::Other);
    }
    // Under the small-angle bar, where the exact route cannot decide a side of the crossing,
    // the band about it is one place (PF3261, PF3262; [`super::band::planes`]).
    if let Some(answer) = super::band::planes::planes(s, (k, se), (plane, pe), tol, clip, rims) {
        return Some(PlanePlane::Banded(answer));
    }
    let m = se.mid();
    let fm = f(m.x, m.y);
    let g = a * a + b * b;
    let at = k.point(Point2::new(m.x - fm * a / g, m.y - fm * b / g));
    found.line(at, fs.z().cross(n), Transversal)?;
    Some(PlanePlane::Other)
}

fn corners_of(e: &Extent2d) -> [(f64, f64); 4] {
    let (u0, u1, v0, v1) = (e.x_min(), e.x_max(), e.y_min(), e.y_max());
    [(u0, v0), (u1, v0), (u0, v1), (u1, v1)]
}

/// The heights along `axes`' axis that the plane face over `pe` spans: its extent's corners'
/// heights (a height is linear in the plane's parameters, so the corners bound it).
pub(super) fn heights(axes: &Axes, plane: &Plane, pe: &Extent2d) -> [f64; 2] {
    let (u0, u1, v0, v1) = (pe.x_min(), pe.x_max(), pe.y_min(), pe.y_max());
    [(u0, v0), (u1, v0), (u0, v1), (u1, v1)]
        .map(|(u, v)| axes.local(plane.point(Point2::new(u, v)))[2])
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &h| {
            [lo.min(h), hi.max(h)]
        })
}

/// The heights of a cylinder face over `se` (its step bounds' second span) where the plane
/// face can meet it, `span` the plane face's ([`heights`]): the two cut to one another, `None`
/// where they do not overlap. Past the plane face's span the cylinder meets no face of the
/// plane, so the depth rule and the mouth read their lean and depth over the cut heights
/// only: a hole taller than the wall it is tilted through is read where the wall is (PF2938).
pub(super) fn cut_heights(face: [f64; 2], span: [f64; 2]) -> Option<[f64; 2]> {
    let (v0, v1) = (face[0].max(span[0]), face[1].min(span[1]));
    (v0 <= v1).then_some([v0, v1])
}

/// The ends of a line along a cylinder's wall as a plane face and the cylinder's own clip it
/// (PF7630), heights from some middle; the first past the second where they leave nothing. `off`
/// is the line's signed distance from the plane at that middle, `nz` and `s` the plane normal's
/// parts along the axis and across it, `face` the cylinder face's heights and `span` the plane
/// face's.
///
/// The plane face clips the line by the line's projection onto the plane, not by its height.
/// `t` along the line it stands `off + nz t` from the plane, so its foot is at
/// `t - nz (off + nz t) = s^2 t - nz off`. The line therefore does not end with the heights the
/// two faces share, nor evenly about them: past each end the plane face sets it runs on, or
/// stops short, by `nz / s^2` times its distance from the plane there. For a plane along the axis
/// that is nothing; for a narrow face nearly square to it the line can lie wholly to one side of
/// the heights it was read over.
fn line_ends(off: f64, (nz, s): (f64, f64), face: [f64; 2], span: [f64; 2]) -> [f64; 2] {
    let along = |h: f64| (h + nz * off) / (s * s);
    [face[0].max(along(span[0])), face[1].min(along(span[1]))]
}

/// Whether a line clipped to `ends` ([`line_ends`]) ends more than `tol` past the heights
/// `shared` by the two faces.
fn runs_on(ends: [f64; 2], shared: [f64; 2], tol: f64) -> bool {
    shared[0] - ends[0] > tol || ends[1] - shared[1] > tol
}

/// A cylinder: an ellipse, a circle, two lines or a tangent line; its face over `se` read
/// only over the heights `span` (a plane face's, [`heights`]; unbounded for a whole plane).
pub(super) fn cylinder(
    k: &Cylinder,
    se: &Extent2d,
    n: Vec3,
    p0: Point3,
    span: [f64; 2],
    tol: f64,
    found: &mut Found,
) -> Option<()> {
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let nz = nl[2];
    let d = n.dot(p0 - axes.o);
    let ([u0, u1], face) = step_bounds(|p| k.to_step(p), se);
    let Some([v0, v1]) = cut_heights(face, span) else {
        return Some(());
    };
    if apart(d, nz, s, [(v0, r), (v1, r)], tol) {
        return Some(());
    }
    if nz != 0.0 && r * s <= tol * nz.abs() {
        // Square to the axis within the tolerance: a circle about the axis's point in the
        // plane, of the cylinder's radius, written in the plane (PF2776). The true section is
        // the ellipse of semi-axes `r` and `r / |nz|`; the circle lies on the plane exactly and
        // within `r (1 - |nz|) = r s^2 / (1 + |nz|)` of the cylinder (a hair over `r s^2 / 2`,
        // and under `r s^2`), inside it (a point whose in-plane direction rises `w . z <= s`
        // stands `r sqrt(1 - (w . z)^2) >= r |nz|` from the axis). The
        // circle square to the axis instead stands `r s / |nz|` off the plane, a first-order
        // error a face in that plane cannot read as its own edge (PF2683).
        let c = axes.point([0.0, 0.0, d / nz]);
        let (x, y) = if s == 0.0 {
            (axes.x, axes.y)
        } else {
            in_plane(&axes, n)?
        };
        found.conic(c, x * r, y * r, true, Transversal);
        return Some(());
    }
    let (vm, hh) = (0.5 * (v0 + v1), 0.5 * (v1 - v0));
    if nz.abs() * hh <= tol {
        // Along the axis within the tolerance over the height: lines, if the true ellipse
        // stays within the tolerance of them.
        let delta = |v: f64| (d - nz * v) / s;
        let half = |dl: f64| half_chord(r, dl);
        let dm = delta(vm);
        // The plane within the tolerance of the generator at the deepest over the whole
        // height (row PF839): one tangent line, by the depth rule. The depth `s (r - |delta|)`
        // is linear in `v` while the plane stays on one side of the axis, so its two ends
        // bound it. Read from the depths, not the half-widths below: near tangency a
        // half-width is `sqrt(2 r depth)`, so a lean that rounding alone gives a copy far from
        // the origin (1e-11 over 30 mm) moves it past the tolerance while the plane stays
        // within 1e-9 of the generator.
        let ends = [delta(v0), delta(v1)];
        let one_side = ends[0].signum() == ends[1].signum();
        let near = |dl: f64| (s * (r - dl.abs())).abs() <= tol;
        let touch = one_side && ends.iter().all(|&dl| near(dl));
        let deepest = scale(e_r, dm.signum());
        // The line proposed, its direction in the axes: the wall's deepest generator, or the
        // face's own end, which stands elsewhere. That very line is held to the tolerance twice:
        // over the shared heights it lies within `tol` of the plane, and as clipped it ends no
        // more than `tol` past them ([`runs_on`]). The distance is linear along it, so the ends
        // bound both, and nowhere is it `2 tol` off the plane. `None` where it fails: then the
        // section itself is the answer, never a miss.
        let line = || {
            let end = touched_end([u0, u1], deepest, |c| s * (r * c - dm.abs()), tol);
            let c = end.map_or(1.0, |e| e[0] * deepest[0] + e[1] * deepest[1]);
            let off = |dl: f64| s * (r * c - dl * dm.signum());
            let from = |[a, b]: [f64; 2]| [a - vm, b - vm];
            let (face, span, shared) = (from(face), from(span), from([v0, v1]));
            let held = ends.iter().all(|&dl| off(dl).abs() <= tol)
                && !runs_on(
                    line_ends(dm.signum() * off(dm), (nz, s), face, span),
                    shared,
                    tol,
                );
            held.then_some(end.unwrap_or(deepest))
        };
        let tangent = |dir: [f64; 3], found: &mut Found| {
            let at = add(scale(dir, r), scale(Z, vm));
            found.line(axes.point(at), axes.z, Tangent)
        };
        if touch && let Some(dir) = line() {
            tangent(dir, found)?;
            return Some(());
        }
        // A touch no line stands for is not a miss: its section is read below.
        if one_side && !touch && ends.iter().all(|&dl| half(dl) <= tol) {
            // Both ends on one side of the axis, each missing the cylinder or dipping into it
            // by a chord no wider than the tolerance (half-width `sqrt(2 r depth)` at most
            // `tol`: no mouth the resolution can tell from a touch), and one standing off it
            // past the tolerance (else `touch`). The depth is linear in `v` there, so between
            // the ends the plane dips no deeper than at them, and nowhere is it within the
            // tolerance of the generator from end to end. No section: the depth rule's tangent
            // line would stand past the tolerance at the far end (PF3259: a hole leaning 1e-6
            // away from a block's side, 1e-6 off it at the bottom and 1.1e-5 at the top, read
            // as one tangent line over the whole height, `Defect(LooseSection)`). An end is
            // judged by its chord, not by `|delta| > r`, so an end tangent to within rounding
            // or a tilt's second-order bulge reads alike on both sides of tangency (PF3288: the
            // pivot at the block's bottom, r 1 at -2e-6, the bottom 2e-12 into the hole, fell
            // to the half-widths below and read the tangent line, `Defect(LooseSection)`).
            // A deeper dip, whose chord is wider than the tolerance, is a mouth: its crossings
            // stand (the conic below).
            return Some(());
        }
        let hm = half(dm);
        if lines_stand(r, (nz, s), d, [v0, v1], tol) {
            // The lines no deeper than the tolerance into the cylinder between them (or a miss
            // within it): one tangent line at the deepest, where it stands. Where it does not,
            // the two lines do, which lie in the plane at `vm`, if they are two; else the ellipse.
            let shallow = s * (r - dm.abs()) <= tol;
            if shallow && let Some(dir) = line() {
                tangent(dir, found)?;
                return Some(());
            }
            if !shallow || hm > tol {
                return two_lines(&axes, (e_r, e_t), [dm, hm], vm, found);
            }
        }
    }
    if nz == 0.0 || s == 0.0 {
        return None;
    }
    ellipse(&axes, r, n, p0, tol, found)
}

/// Half the chord a circle of radius `r` leaves on a line `dl` from its middle.
fn half_chord(r: f64, dl: f64) -> f64 {
    ((r - dl.abs()) * (r + dl.abs())).max(0.0).sqrt()
}

/// Whether the section of a cylinder of radius `r` by a plane (`nz` and `s` its normal's parts
/// along the axis and across it, `d` its offset) stays within `tol` of the two lines through its
/// points at the middle of the heights `[v0, v1]`, and they within `tol` of the plane.
///
/// A line of the plane at the middle `vm`, as the plane face clips it, reaches `hh / s^2` from
/// there (the foot in [`line_ends`], `off` 0), where it stands `|nz| hh / s^2` off the plane:
/// within the tolerance.
///
/// The section at height `v` is `(delta(v), +-half(delta(v)))` across the axis, on the
/// circle of radius `r`; the generator is its point at `vm`. Both coordinates count: a
/// narrow overlap about the axis has equal half-chords at its ends while the section
/// runs across the generator (PF7630). The ends bound the whole overlap: `delta` is
/// linear in `v`, each side's point `r (cos a, +-sin a)` keeps to its half circle, `a`
/// in `[0, pi]` monotone in `delta`, and the chord `2 r sin(|a - a_m| / 2)` grows with
/// `|a - a_m|` up to `pi`. Past `|delta| = r` there is no section, and the end's
/// `hypot` with a half-chord of 0 only grows from its value at `r`. A middle past `r` has
/// a half-chord 0, and its squared distance from the section, `r^2 + dm^2 - 2 dm delta`, is
/// linear in `delta`: largest at an end too.
fn lines_stand(r: f64, (nz, s): (f64, f64), d: f64, [v0, v1]: [f64; 2], tol: f64) -> bool {
    let (vm, hh) = (0.5 * (v0 + v1), 0.5 * (v1 - v0));
    let delta = |v: f64| (d - nz * v) / s;
    let dm = delta(vm);
    let hm = half_chord(r, dm);
    nz.abs() * hh <= tol * s * s
        && [delta(v0), delta(v1)]
            .iter()
            .all(|&dl| fmath::hypot(dl - dm, half_chord(r, dl) - hm) <= tol)
}

/// The two lines along a cylinder's axis at height `vm`, `dm` from it along `e_r` and `hm` to
/// either side along `e_t`.
fn two_lines(
    axes: &Axes,
    (e_r, e_t): ([f64; 3], [f64; 3]),
    [dm, hm]: [f64; 2],
    vm: f64,
    found: &mut Found,
) -> Option<()> {
    for side in [1.0, -1.0] {
        let at = add(add(scale(e_r, dm), scale(e_t, side * hm)), scale(Z, vm));
        found.line(axes.point(at), axes.z, Transversal)?;
    }
    Some(())
}

/// [`cylinder`]'s tangent line held to the faces, the plane face's over `pe` and heights `span`
/// (row PF8112): the line stands for the wall's strip within the tolerance of the plane, as wide
/// as the chord `2 sqrt(2 r depth)`, so a face can hold a side of that strip, where the plane
/// crosses the wall, and not the line. Where one does ([`Clip::loses`]) the crossing itself is the
/// answer. `None` where that has no closed form to tell by and the line is off the faces: an empty
/// answer is given only where neither the line nor the crossing is on both.
fn cylinder_kept(
    k: &Cylinder,
    se: &Extent2d,
    (plane, pe): (&Plane, &Extent2d),
    span: [f64; 2],
    clip: &Clip<'_>,
    found: &mut Found,
) -> Option<()> {
    // Untold: the tangent line is given only where the wall is no deeper than the tolerance in the
    // plane over all the heights the two share ([`cylinder`]'s `line`), so it is a touch.
    if clip.untold() || found.raws.iter().all(|raw| raw.contact == Transversal) {
        return Some(());
    }
    let (n, p0, tol) = (*plane.frame().z(), plane.frame().origin(), clip.tolerance());
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let (nz, d) = (nl[2], n.dot(p0 - axes.o));
    let (sweep, face) = step_bounds(|p| k.to_step(p), se);
    let Some([v0, v1]) = cut_heights(face, span) else {
        return Some(());
    };
    let ends = [v0, v1].map(|v| (r, v));
    let offs = ends.map(|(r, v)| (r, d - nz * v));
    let (half, sure) = widest(offs, s, computed_to(&axes, (r, 0.0), face, p0));
    let (_, deep) = widest(offs, s, read_to(&axes, ends, (n, p0)));
    let to = scale(e_r, (offs[0].1 + offs[1].1).signum());
    let strip = Strip {
        e_t,
        half,
        reach: half + strays((&axes, e_t), &found.raws, face),
        middle: (axes.point(scale(to, r)), axes.z),
        shallow: !deep || half <= tol,
    };
    // The crossing and the line are one place, or the wall ends short of the crossing.
    if strip.reach <= tol || ends_short(sweep, to, r, half + tol) {
        return Some(());
    }
    if !deep && touch_stands(&axes, (plane, pe), &strip, face, clip, &found.raws) {
        return Some(());
    }
    let mut exact = Found::default();
    let told = if lines_stand(r, (nz, s), d, [v0, v1], tol) {
        let vm = 0.5 * (v0 + v1);
        let dm = (d - nz * vm) / s;
        let hm = half_chord(r, dm);
        // No chord: the plane misses the wall within the tolerance.
        if hm > 0.0 {
            two_lines(&axes, (e_r, e_t), [dm, hm], vm, &mut exact)?;
        }
        Some(())
    } else if nz == 0.0 {
        None
    } else {
        ellipse(&axes, r, n, p0, tol, &mut exact)
    };
    // A miss whose depth is within the rounding of its own terms is not told to be one.
    let told = told.filter(|()| sure || half <= tol || !exact.raws.is_empty());
    kept(told, exact, &axes, (plane, pe), &strip, face, clip, found)
}

/// [`cone`]'s generators through the apex held to the faces, as [`cylinder_kept`]: one tangent
/// generator for a wall within the tolerance of the plane, or two for a plane that passes the
/// apex within it. Either may stand `sqrt(2 rho tol)` along the plane from where the plane crosses
/// the cone, so a face can hold the crossing and not the generator (row PF8112).
fn cone_kept(
    k: &Cone,
    se: &Extent2d,
    (plane, pe): (&Plane, &Extent2d),
    clip: &Clip<'_>,
    found: &mut Found,
) -> Option<()> {
    let lines = |raw: &Raw| matches!(raw.shape, Shape::Line { .. });
    if !found.raws.iter().any(lines) {
        return Some(());
    }
    let (n, p0, tol) = (*plane.frame().z(), plane.frame().origin(), clip.tolerance());
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let kk = fmath::tan(k.half_angle());
    let leant = lean(&axes, n);
    let (nl, s, e_r, e_t) = leant;
    let za = -r / kk;
    let (sweep, face) = step_bounds(|p| k.to_step(p), se);
    let d = n.dot(p0 - axes.o);
    // The offset from the apex, from the face's own middle: a slender cone's apex is so far off
    // that its place's rounding is not small beside a depth within the tolerance.
    let delta = d - nl[2] * za;
    let over = delta.abs() / s;
    let rho = face
        .map(|v| (r + kk * v).abs())
        .into_iter()
        .fold(0.0, f64::max);
    let ends = face.map(|v| (r + kk * v, v));
    let offs = ends.map(|(r, v)| (r, d - nl[2] * v));
    let (half, sure) = widest(offs, s, computed_to(&axes, (r, kk), face, p0));
    let (_, deep) = widest(offs, s, read_to(&axes, ends, (n, p0)));
    let to = scale(e_r, (offs[0].1 + offs[1].1).signum());
    let strip = Strip {
        e_t,
        half,
        reach: half + strays((&axes, e_t), &found.raws, face),
        middle: (
            axes.point([0.0, 0.0, za]),
            *axes.vec(add(scale(to, kk), Z)).normalized()?,
        ),
        shallow: !deep || half <= tol,
    };
    // Faces the caller has not told of: a wall no deeper than the tolerance in the plane is a touch,
    // wherever its line runs. The lines alone do not bound that: the plane moved to the apex and two
    // generators taken as one each give up to the tolerance, and the two add (row PF8112).
    if clip.untold()
        && meeting_heights(&axes, e_t, plane, pe, half, face).is_none_or(|[lo, hi]| {
            let past = off_sweep(sweep, to);
            let c = past.map_or(1.0, |apart| fmath::sin_cos(apart).1);
            let side = (offs[0].1 + offs[1].1).signum();
            let sunk = |v: f64| s * (r + kk * v).max(0.0) * c - side * (d - nl[2] * v);
            sunk(lo).max(sunk(hi)) + computed_to(&axes, (r, kk), face, p0) <= tol
        })
    {
        return Some(());
    }
    let least = ends.iter().fold(f64::INFINITY, |m, e| m.min(e.0));
    if ends_short(sweep, to, least, half + tol)
        || !deep && touch_stands(&axes, (plane, pe), &strip, face, clip, &found.raws)
    {
        return Some(());
    }
    let mut exact = Found::default();
    // Moving the plane by `delta` to the apex moves its line across the axis at any height by
    // `over`, and the half-chord there by at most the root of `(2 rho + over) over`: within the
    // tolerance the plane passes the apex.
    let told = if (2.0 * rho + over) * over <= tol * tol {
        let (_, sin, dirs) = generators(&axes, kk, &leant);
        if sin > 0.0 {
            let apex = axes.point([0.0, 0.0, za]);
            for dir in dirs {
                exact.line(apex, dir, Transversal)?;
            }
        }
        Some(())
    } else {
        conic(&axes, (kk, za), &leant, delta, face, tol, &mut exact)
    };
    // A miss whose depth is within the rounding of its own terms is not told to be one.
    let told = told.filter(|()| sure || half <= tol || !exact.raws.is_empty());
    kept(told, exact, &axes, (plane, pe), &strip, face, clip, found)
}

/// Where a plane may cross a wall beside one of its generators, and the lines read for it.
struct Strip {
    /// Across the strip, along the plane, in the wall's axes.
    e_t: [f64; 3],
    /// How far the crossing is from the strip's middle at most.
    half: f64,
    /// And from any of the lines.
    reach: f64,
    /// The deepest generator, the strip's middle: a point and the unit along it.
    middle: (Point3, Vec3),
    /// The crossing's depth is within the rounding it is read to, or it is one place with the middle:
    /// a touch there is as true.
    shallow: bool,
}

/// `found`'s lines, or `exact`, the crossing they stand for, where it runs on both faces and they
/// do not; a touch along the strip's middle, where a crossing that shallow is one and the faces hold
/// it. Where the crossing was not `told` the lines are kept if one of them runs on the faces over
/// all the heights where the plane face meets the strip, or it stays clear of the strip, over the
/// heights `face`; else nothing says what the lines leave out, and there is no answer.
#[expect(
    clippy::too_many_arguments,
    reason = "the two readings, the strip, the plane's face and the clip"
)]
fn kept(
    told: Option<()>,
    exact: Found,
    axes: &Axes,
    (plane, pe): (&Plane, &Extent2d),
    strip: &Strip,
    face: [f64; 2],
    clip: &Clip<'_>,
    found: &mut Found,
) -> Option<()> {
    let stands = if told.is_some() {
        !clip.loses(*plane.frame().z(), &found.raws, &exact.raws, strip.reach)
    } else {
        let Some(all) = meeting_heights(axes, strip.e_t, plane, pe, strip.half, face) else {
            return Some(());
        };
        // Along one of the lines, its runs on the faces reach over all of those heights.
        found.raws.iter().any(|raw| {
            let Shape::Line { o, d } = raw.shape else {
                return false;
            };
            let mut runs = heights_of(axes, (o, d), clip.held_over(o, d));
            runs.extend(clear_heights(axes, all, (o, d), strip, clip));
            swept::covers(runs, all, clip.tolerance())
        })
    };
    if stands {
        return Some(());
    }
    if strip.shallow {
        let mut touch = Found::default();
        touch.line(strip.middle.0, strip.middle.1, Tangent)?;
        let at = Strip {
            reach: strip.half,
            ..*strip
        };
        if touch_stands(axes, (plane, pe), &at, face, clip, &touch.raws) {
            *found = touch;
            return Some(());
        }
    }
    told?;
    *found = exact;
    Some(())
}

/// The heights of `all` over `axes` where one of the pair's own faces is proved to hold nothing of
/// the crossing beside `line`: nothing as near the line as that can be, or nothing in the strip.
fn clear_heights(
    axes: &Axes,
    all: [f64; 2],
    line: (Point3, Vec3),
    strip: &Strip,
    clip: &Clip<'_>,
) -> Vec<[f64; 2]> {
    let clear = |(o, d): (Point3, Vec3), by: f64| {
        let run = over_heights(axes, (o, d), all);
        let clear = run.map(|run| clip.clear_along(o, d, run, by + clip.tolerance()));
        heights_of(axes, (o, d), clear.unwrap_or_default())
    };
    let mut runs = clear(line, strip.reach);
    runs.extend(clear(strip.middle, strip.half));
    runs
}

/// The run of the line `o + t d` over the heights `all` of `axes`; `None` for a line across them.
fn over_heights(axes: &Axes, (o, d): (Point3, Vec3), all: [f64; 2]) -> Option<[f64; 2]> {
    let (at, rise) = (axes.local(o)[2], axes.local_vec(d)[2]);
    let mut run = all.map(|z| (z - at) / rise);
    run.sort_by(f64::total_cmp);
    run.iter().all(|t| t.is_finite()).then_some(run)
}

/// Whether a wall over the angles `[u0, u1]` ends more than `by` short of its generator towards the
/// unit `to` in its axes, `rho` its least radius: then no crossing within `by` of that is on it.
fn ends_short(sweep: [f64; 2], to: [f64; 3], rho: f64, by: f64) -> bool {
    // The chord across the gap, or the whole radius where the gap is wider than a quarter turn.
    off_sweep(sweep, to).is_some_and(|apart| rho * fmath::sin_cos(apart.min(FRAC_PI_2)).0 > by)
}

/// The angle from a wall over the angles `[u0, u1]` to its generator towards the unit `to` in its
/// axes; `None` where that is on the wall.
fn off_sweep([u0, u1]: [f64; 2], to: [f64; 3]) -> Option<f64> {
    let u = fmath::atan2(to[1], to[0]);
    let past = (u - u0).rem_euclid(TAU);
    (past > u1 - u0).then(|| (past - (u1 - u0)).min(TAU - past))
}

/// Half the widest chord a plane may cut from a wall between two ends, each its radius and the
/// plane's offset from the axis along its normal (`s` the normal's part across the axis), the
/// offsets known to `off`, and whether the plane is told to run past the wall at all: the chord's
/// square is `(rho - o) (rho + o)`, `o` the offset across the axis, each factor linear, and the
/// smaller is the depth.
fn widest(ends: [(f64, f64); 2], s: f64, off: f64) -> (f64, bool) {
    let most = |side: f64| {
        ends.iter()
            .map(|&(rho, o)| rho + (side * o + off) / s)
            .fold(0.0, f64::max)
    };
    let (near, far) = (most(-1.0), most(1.0));
    ((near * far).sqrt(), near.min(far) > 2.0 * off / s)
}

/// How far the lines among `raws` stand from the middle between a crossing's two sides, along `e_t`
/// in the axes, over the heights `face`: a wall's sweep may end beside the deepest generator, and the
/// line then stands at that end ([`touched_end`]).
fn strays((axes, e_t): (&Axes, [f64; 3]), raws: &[Raw], face: [f64; 2]) -> f64 {
    let mut most = 0.0_f64;
    for raw in raws {
        if let Shape::Line { o, d } = raw.shape {
            let ([x, y, z], [dx, dy, dz]) = (axes.local(o), axes.local_vec(d));
            for v in face {
                let t = if dz == 0.0 { 0.0 } else { (v - z) / dz };
                most = most.max(((x + t * dx) * e_t[0] + (y + t * dy) * e_t[1]).abs());
            }
        }
    }
    most
}

/// Whether the `lines` stand for a crossing whose depth is within the rounding it is read to, where
/// a touch is as true as the crossing. (A pair made tangent 1e6 mm out reads 1e-10 deep, 4e-5 wide.)
/// One line must be held all along the heights over `face` where the crossing can be (`strip`): by
/// the faces' trims, over their seams, or beside it one of the pair's own faces holds nothing, or from an end
/// of what is held one rim across the strip parts the two by its lean ([`Clip::rims_past`]). The pair's own faces hold some of it, so the
/// answer is never a miss. Elsewhere the crossing is read and compared like any other.
fn touch_stands(
    axes: &Axes,
    (plane, pe): (&Plane, &Extent2d),
    strip: &Strip,
    face: [f64; 2],
    clip: &Clip<'_>,
    lines: &[Raw],
) -> bool {
    let Some(all) = meeting_heights(axes, strip.e_t, plane, pe, strip.half, face) else {
        return false;
    };
    let tol = clip.tolerance();
    lines.iter().any(|raw| {
        let Shape::Line { o, d } = raw.shape else {
            return false;
        };
        let line = (o, d);
        let held = clip.held_over(o, d);
        let mut runs = clear_heights(axes, all, line, strip, clip);
        // From each end of what is held, one rim that leans across the whole strip parts the line and
        // the crossing by no more than its lean, where both faces only end.
        if let Some(run) = over_heights(axes, line, all) {
            let past = clip.rims_past(line, run, &held, strip.reach + tol);
            runs.extend(heights_of(axes, line, past));
        }
        runs.extend(heights_of(axes, line, held));
        swept::covers(runs, all, tol) && clip.runs_held(o, d).iter().any(|&[a, b]| b - a > tol)
    })
}

/// The heights over `axes` of `runs` of the line `o + t d`, each its lower end first.
fn heights_of(axes: &Axes, (o, d): (Point3, Vec3), runs: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    let height = |t: f64| axes.local(o + d * t)[2];
    runs.into_iter()
        .map(|run| {
            let [a, b] = run.map(height);
            [a.min(b), a.max(b)]
        })
        .collect()
}

/// How far the depth of a plane through `p0` past the wall about `axes`, its radius `r + k v` over
/// the heights `v` of `face`, may be from that of the two as they are stored, by the rounding of the
/// terms it is computed from. Places far out are read by their difference, so they add nothing.
fn computed_to(axes: &Axes, (r, k): (f64, f64), face: [f64; 2], p0: Point3) -> f64 {
    let w = p0 - axes.o;
    let high = face.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    scx_num::certified::gamma(16) * (w.x.abs() + w.y.abs() + w.z.abs() + r + (1.0 + k.abs()) * high)
}

/// How far the depth may be from the one meant, the plane (normal `n`, through `p0`) and the wall
/// (`ends` its rims, each its radius and height) being copies rounded where they stand: only what the
/// normal reads of a coordinate counts ([`rounding`](scx_surface::parting::rounding)).
fn read_to(axes: &Axes, ends: [(f64, f64); 2], (n, p0): (Vec3, Point3)) -> f64 {
    let rims: Vec<[f64; 3]> = ends
        .iter()
        .flat_map(|&(r, v)| [[r, 0.0, v], [-r, 0.0, v], [0.0, r, v], [0.0, -r, v]])
        .map(|q| axes.point(q))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    scx_surface::parting::rounding(n, p0, &rims)
}

/// The ellipse a cylinder of radius `r` about `axes` has with the plane through `p0` of unit
/// normal `n`, neither square to the axis nor along it; `None` where it is too long for its
/// precision.
fn ellipse(axes: &Axes, r: f64, n: Vec3, p0: Point3, tol: f64, found: &mut Found) -> Option<()> {
    let (nl, _, _, e_t) = lean(axes, n);
    let nz = nl[2];
    let semi = r / nz.abs();
    if semi * PRECISION > tol {
        return None;
    }
    let w = axes.vec(e_t);
    let a = n.cross(w) * semi;
    let c = axes.point([0.0, 0.0, n.dot(p0 - axes.o) / nz]);
    found.conic(c, a, w * r, false, Transversal);
    Some(())
}

/// [`cylinder`] over the whole plane, a crossing given as the section's own ellipse: not the circle
/// or the two lines that stand up to the tolerance from it, for a caller that states how far its
/// curves stand (PF7179). Where the section is the circle to a double, or the plane holds the axis's
/// direction, those are the section; a touch and a miss are read as there.
pub(super) fn cylinder_exact(
    k: &Cylinder,
    se: &Extent2d,
    n: Vec3,
    p0: Point3,
    tol: f64,
    found: &mut Found,
) -> Option<()> {
    let mut read = Found::default();
    cylinder(
        k,
        se,
        n,
        p0,
        [f64::NEG_INFINITY, f64::INFINITY],
        tol,
        &mut read,
    )?;
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let nz = axes.local_vec(n)[2];
    let crosses = read.raws.iter().any(|raw| raw.contact == Transversal);
    if crosses && nz != 0.0 && r / nz.abs() > r {
        return ellipse(&axes, r, n, p0, tol, found);
    }
    found.raws.append(&mut read.raws);
    Some(())
}

/// Whether [`cylinder`] reads `plane` over `pe` against `k` over `se` within `tol` as crossing:
/// a transversal curve, or no closed form. Not a tangent line or no section.
pub(super) fn cylinder_crosses(
    k: &Cylinder,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
) -> bool {
    let span = heights(&Axes::new(k.frame(), k.sense()), plane, pe);
    let mut found = Found::default();
    let (n, p0) = (*plane.frame().z(), plane.frame().origin());
    cylinder(k, se, n, p0, span, tol, &mut found).is_none()
        || found.raws.iter().any(|raw| raw.contact == Transversal)
}

/// The axes' `x` and `y` turned into the plane of unit normal `n` (a plane all but square to
/// the axis): `x` projected onto the plane and made unit, and `y` completing it with the
/// axes' handedness, so `x cross y` is `n` on the side of `axes.x cross axes.y`. `None` where
/// `x` has no length in the plane (a plane along the axis, never here).
fn in_plane(axes: &Axes, n: Vec3) -> Option<(Vec3, Vec3)> {
    let x = *(axes.x - n * n.dot(axes.x)).normalized()?;
    let m = if n.dot(axes.x.cross(axes.y)) >= 0.0 {
        n
    } else {
        -n
    };
    Some((x, m.cross(x)))
}

/// The direction, in the axes, of the one end of a wall's sweep `[u0, u1]` along which the
/// wall touches a plane it is in contact with: where `gap(cos a)` (the plane's offset from
/// the generator `a` from `deepest`, the tangent line's direction) is within `tol` at one
/// end of a sweep short of a full turn and not at the other. The plane stays within `tol`
/// of the wall from the tangent line to that end, so the strip between them is a touch no
/// deeper than the tolerance (the depth rule, research 04 SS4 thin lens), and the face's own
/// end is the line it touches along: the tangent line off the face (the pin's
/// `sweep_end_on_the_lens`, case 20390-edge-notches) or on it a hair inside the end (a sliver of the face
/// that lies on the plane). `None` otherwise: the tangent line stays.
fn touched_end(
    [u0, u1]: [f64; 2],
    deepest: [f64; 3],
    gap: impl Fn(f64) -> f64,
    tol: f64,
) -> Option<[f64; 3]> {
    if u1 - u0 >= TAU - 1e-12 {
        return None;
    }
    let ends = [u0, u1].map(|u| {
        let (sn, cs) = fmath::sin_cos(u);
        let dir = [cs, sn, 0.0];
        let c = dir[0] * deepest[0] + dir[1] * deepest[1];
        (dir, gap(c).abs() <= tol)
    });
    match ends {
        [(dir, true), (_, false)] | [(_, false), (dir, true)] => Some(dir),
        _ => None,
    }
}

/// A cone's face lying along a plane face: the one tangent line, by the depth rule, where the
/// plane stays within the tolerance of the generator nearest it over all of the face's heights
/// (a [`cylinder`]'s rule, row PF839, for a cone). `None` elsewhere: [`cone`] reads it.
///
/// The generator's depth past the plane, `s rho - |d - nz v|`, is linear in the height `v` while
/// the plane stays on one side of the axis, so its two ends bound it. [`cone`] reads the depth
/// from the apex, which may lie far off the face: a cone tilted so that its narrow rim stands a
/// hair clear of a plate and its wide rim `5e-6` in it was read as two crossings, twice that
/// deep, and the lens between them went from a Boolean's result with no record (PF7624).
///
/// The heights are not cut to the plane face's: a plane square to the axis has next to none there, so
/// any generator would lie along it. Nor is a circle that lies within the tolerance of the plane all
/// round a touch.
///
/// The line stands for the faces' whole meeting only where the extents leave it as long as that
/// ([`meeting_heights`]). A cone face whose sweep misses the deepest generator, or a plane face
/// that keeps the flank and not the line, would clip the line away and leave a miss. Both ends of
/// the line's run must lie on both faces too: a run is kept by its pieces' middles, so along a side
/// nearly parallel to it the run may end past that side by more than the tolerance. Between two
/// ends that hold it holds, its place on the plane being linear and its angle on the cone one, read
/// at the wider rim as well. Elsewhere [`cone`] reads the pair.
fn cone_touch(
    k: &Cone,
    se: &Extent2d,
    (plane, pe): (&Plane, &Extent2d),
    clip: &Clip<'_>,
    found: &mut Found,
) -> Option<()> {
    let (n, p0, tol) = (*plane.frame().z(), plane.frame().origin(), clip.tolerance());
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let kk = fmath::tan(k.half_angle());
    if kk == 0.0 || !kk.is_finite() {
        return None;
    }
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let d = n.dot(p0 - axes.o);
    let (sweep, face) = step_bounds(|p| k.to_step(p), se);
    // Each end's radius and the plane's offset from the axis there, along `n`.
    let ends = face.map(|v| (r + kk * v, d - nl[2] * v));
    let one_side = ends[0].1 * ends[1].1 > 0.0 && ends.iter().all(|&(rho, _)| rho >= 0.0);
    let gap = |c: f64| {
        ends.iter()
            .map(|&(rho, off)| (s * rho * c - off.abs()).abs())
            .fold(0.0, f64::max)
    };
    let turns = ends.iter().any(|&(rho, _)| s * rho > tol);
    if !one_side || !turns || gap(1.0) > tol {
        return None;
    }
    let deepest = scale(e_r, ends[0].1.signum());
    let apex = axes.point([0.0, 0.0, -r / kk]);
    // The gap is a difference of lengths that may have lost it: the generators themselves are held
    // to the plane, the deepest and the one given.
    let sure = |dir: [f64; 3]| {
        let along = *axes.vec(add(scale(dir, kk), Z)).normalized()?;
        touches_plane(&axes, (r, kk), (apex, along), (n, p0), face, tol).then_some(along)
    };
    let mut along = sure(deepest)?;
    if let Some(end) = touched_end(sweep, deepest, gap, tol) {
        along = sure(end)?;
    }
    let runs = clip.runs(apex, along);
    let &[run] = runs.as_slice() else {
        return None;
    };
    if !run.iter().all(|&t| clip.contains(apex + along * t)) {
        return None;
    }
    let (half, _) = widest(ends, s, 0.0);
    let ran = run.map(|t| axes.local(apex + along * t)[2]);
    let ran = [ran[0].min(ran[1]), ran[0].max(ran[1])];
    if let Some([lo, hi]) = meeting_heights(&axes, e_t, plane, pe, half, face)
        && (ran[0] - lo > tol || hi - ran[1] > tol)
    {
        return None;
    }
    // The direction checked, not one made a unit again.
    let line = Shape::Line { o: apex, d: along };
    found.raws.push(Raw::new(line, Tangent));
    Some(())
}

/// The heights along `axes`' axis over which the plane face over `pe` can meet a wall that stays
/// within `half` of the plane through the axis square to `e_t`, over the heights `face`: the
/// face's rectangle cut to that strip, whose points two numbers fix, the offset along `e_t` and
/// the height, where the plane is not square to the axis. `None` where the cut leaves nothing.
fn meeting_heights(
    axes: &Axes,
    e_t: [f64; 3],
    plane: &Plane,
    pe: &Extent2d,
    half: f64,
    face: [f64; 2],
) -> Option<[f64; 2]> {
    let (u0, u1, v0, v1) = (pe.x_min(), pe.x_max(), pe.y_min(), pe.y_max());
    let mut left: Vec<[f64; 2]> = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .into_iter()
        .map(|(u, v)| {
            let [x, y, z] = axes.local(plane.point(Point2::new(u, v)));
            [x * e_t[0] + y * e_t[1], z]
        })
        .collect();
    // Each side of the strip as a function not negative inside it.
    let sides: [&dyn Fn([f64; 2]) -> f64; 4] = [
        &|[y, _]| half - y,
        &|[y, _]| half + y,
        &|[_, z]| z - face[0],
        &|[_, z]| face[1] - z,
    ];
    for inside in sides {
        let mut cut = Vec::with_capacity(left.len() + 1);
        for (&a, &b) in left.iter().zip(left.iter().cycle().skip(1)) {
            let (fa, fb) = (inside(a), inside(b));
            if fa >= 0.0 {
                cut.push(a);
            }
            if (fa >= 0.0) != (fb >= 0.0) {
                let t = fa / (fa - fb);
                cut.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]);
            }
        }
        left = cut;
    }
    left.iter().fold(None, |span, &[_, z]| {
        Some(span.map_or([z, z], |[lo, hi]: [f64; 2]| [lo.min(z), hi.max(z)]))
    })
}

/// A cone: an ellipse, a circle, a parabola, a hyperbola's branch, generators or the apex.
///
/// Worked from the apex, where the cone is `rho = k z'` and the plane is `n . p' = delta`:
/// every size is then `delta` times a factor of the plane's lean, with no cancellation (a
/// plane through the apex gives the apex, not a rounding-sized ellipse).
///
/// In the plane's coordinates `delta n + alpha e1 + beta e_t`, `e1 = -nz e_r + s z`, the
/// section is `e alpha^2 - g alpha + beta^2 + c0 = 0` with `e = nz^2 - k^2 s^2`,
/// `g = 2 delta s nz (1 + k^2)` and `c0 = delta^2 (s^2 - k^2 nz^2)`; `e` decides the kind.
/// A parabola is taken where dropping `e alpha^2` moves no point of the extent's heights by
/// more than the tolerance: there the exact ellipse or hyperbola is longer than its
/// precision, and the parabola is within the tolerance of it (research 63 §3.12).
pub(super) fn cone(
    k: &Cone,
    se: &Extent2d,
    n: Vec3,
    p0: Point3,
    tol: f64,
    found: &mut Found,
) -> Option<()> {
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let kk = fmath::tan(k.half_angle());
    if kk == 0.0 || !kk.is_finite() {
        return None;
    }
    let leant = lean(&axes, n);
    let (nl, s, e_r, _) = leant;
    let nz = nl[2];
    let za = -r / kk;
    let apex = axes.point([0.0, 0.0, za]);
    // A plane given by a point so far off that rounding alone may put it a tolerance away says
    // neither touch nor miss here.
    if ROUNDINGS * f64::EPSILON * (p0 - axes.o).length() > tol {
        return None;
    }
    let delta = n.dot(p0 - apex);
    let (_, [v0, v1]) = step_bounds(|p| k.to_step(p), se);
    let d = n.dot(p0 - axes.o);
    if apart(d, nz, s, [(v0, r + kk * v0), (v1, r + kk * v1)], tol) {
        return Some(());
    }
    // The generator toward `dir` as the touch: [`cone_kept`] and [`touches_plane`] judge it.
    let touch = |dir: [f64; 3], found: &mut Found| {
        found.line(apex, axes.vec(add(scale(dir, kk), Z)), Tangent)
    };
    let den = nz.abs() - s * kk.abs();
    if den > 0.0 && s != 0.0 {
        // Less steep than the generators (`den > 0`, so `e > 0`), but by a hair: the generator
        // nearest the plane leaves it by at most this over the heights. Within the tolerance
        // that generator is the touch (the depth rule, 63 SS4), as it is for a plane a hair
        // steeper (below). The exact section is a needle about it or the apex alone, and for a
        // plane meant to be tangent which of them is the rounding of `nz` and `s kk`.
        let off = delta.abs() + (v0 - za).abs().max((v1 - za).abs()) * den;
        if off <= tol {
            return touch(scale(e_r, -(nz * kk).signum()), found);
        }
    }
    if nz != 0.0 && den > 0.0 {
        let hc = delta / nz;
        let rc = kk * hc;
        if s * rc.abs() * (kk * kk + 1.0).sqrt() <= tol * den {
            // Square to the axis within the tolerance: a circle, the apex or nothing. A circle
            // smaller than the tolerance is the apex only where the plane is within it of the
            // apex: a slim cone's tip stands past the plane by more, and the circle is real.
            if rc.abs() <= tol && delta.abs() <= tol {
                found.touches.push(apex);
            } else if rc > 0.0 {
                let c = apex + axes.z * hc;
                found.conic(c, axes.x * rc, axes.y * rc, true, Transversal);
            }
            return Some(());
        }
    }
    // Off the apex: the conic. An ellipse is that however near the apex the plane passes. Its sign
    // is `den`'s, read once: of a plane tangent along a generator the squares' difference may round
    // to the other side of zero, and the plane was then neither the touch above nor the generators
    // below, but an ellipse of no size, which left the apex alone (row `PF12068`).
    //
    // Within its rounding `den` has no sign, and neither has the kind. Then the plane, through the
    // apex as far as is known, is tangent along the generator nearest it, or no closed form is sure.
    if delta.abs() <= tol && den.abs() <= ROUNDINGS * f64::EPSILON * (1.0 + kk.abs()) {
        return touch(scale(e_r, -(nz * kk).signum()), found);
    }
    let ellipse = den > 0.0;
    if delta.abs() > tol || ellipse && !parabolic((kk, za), (nz, s), delta, [v0, v1], tol) {
        return conic(&axes, (kk, za), &leant, delta, [v0, v1], tol, found);
    }
    if s == 0.0 {
        return None;
    }
    // Through the apex, at least as steep as a generator: the generators in the plane.
    let (cos, sin, dirs) = generators(&axes, kk, &leant);
    let rho = (kk * v0 + r).abs().max((kk * v1 + r).abs());
    // Between the generators the cone leaves the plane by at most `s rho (1 - |cos|)` (at
    // the thin sector's middle); within the tolerance they are one tangent generator there.
    if s * rho * sin * sin / (1.0 + cos.abs()) <= tol {
        touch(scale(e_r, cos.signum()), found)?;
    } else {
        for dir in dirs {
            found.line(apex, dir, Transversal)?;
        }
    }
    Some(())
}

/// The roundings one of [`cone`]'s small differences may gather, in units of the last place of its
/// largest term: a unit vector's three products and sums on a frame's rounded axis, a length and a
/// product more.
const ROUNDINGS: f64 = 8.0;

/// Whether every tangent line in `raws`, a section ([`cone`]) of the cone `k` over `se` by the plane through `p0`
/// square to `n`, is one for sure ([`touches_plane`]).
pub(super) fn cone_touches_held(
    k: &Cone,
    se: &Extent2d,
    at: (Vec3, Point3),
    raws: &[Raw],
    tol: f64,
) -> bool {
    let axes = Axes::new(k.frame(), k.sense());
    let shape = (k.radius().mm(), fmath::tan(k.half_angle()));
    let (_, face) = step_bounds(|p| k.to_step(p), se);
    raws.iter().all(|raw| match raw.shape {
        Shape::Line { o, d } if raw.contact == Tangent => {
            touches_plane(&axes, shape, (o, d), at, face, tol)
        }
        _ => true,
    })
}

/// Whether the generator `(apex, along)` of the cone of radius `r` and slope `kk` about `axes` is
/// within `tol` of the plane through `p0` square to `n` at both `heights`, and so between them.
///
/// Every tangent line of the closed forms passes here in the end ([`cone_touches_held`]), whatever it
/// was found by: a small difference that says "touching" may be nothing but the rounding of what it is taken from, the plane's place far
/// off or a slope times the cone's length (row `PF12068`). So the line as given is measured from the
/// plane as stored, the offset enclosed from their exact differences and products, and what rounding
/// may put between that line and the cone counts in full.
fn touches_plane(
    axes: &Axes,
    (r, kk): (f64, f64),
    (apex, along): (Point3, Vec3),
    (n, p0): (Vec3, Point3),
    heights: [f64; 2],
    tol: f64,
) -> bool {
    let za = -r / kk;
    let still = [axes.o, apex]
        .map(|p| p.to_vec().length())
        .iter()
        .sum::<f64>()
        + za.abs();
    heights.iter().all(|v| {
        let t = (v - za) / along.dot(axes.z);
        let rounded = ROUNDINGS * f64::EPSILON * (still + t.abs() * (1.0 + kk.abs()));
        let off = Exact::height(p0, n, apex + along * t);
        off.lo >= rounded - tol && off.hi <= tol - rounded
    })
}

/// A plane's normal in a kind's axes ([`lean`]).
type Leant = ([f64; 3], f64, [f64; 3], [f64; 3]);

/// The directions, one per unit of height, of the two generators of a cone of slope `kk` in the
/// plane through its apex, and the cosine and sine of the angle about the axis each stands from
/// the plane's lean; the sine 0 where the plane holds none.
fn generators(axes: &Axes, kk: f64, &(nl, s, e_r, e_t): &Leant) -> (f64, f64, [Vec3; 2]) {
    let cos = (-nl[2] / (s * kk)).clamp(-1.0, 1.0);
    let sin = (1.0 - cos * cos).max(0.0).sqrt();
    let dirs = [1.0, -1.0].map(|side| {
        axes.vec(add(
            scale(add(scale(e_r, cos), scale(e_t, side * sin)), kk),
            Z,
        ))
    });
    (cos, sin, dirs)
}

/// Whether the parabola stands for the conic of [`cone`]'s section over the heights: dropping
/// `e alpha^2` moves no point of it by more than the tolerance.
fn parabolic(
    (kk, za): (f64, f64),
    (nz, s): (f64, f64),
    delta: f64,
    [v0, v1]: [f64; 2],
    tol: f64,
) -> bool {
    let e = nz * nz - kk * kk * s * s;
    let g = 2.0 * delta * s * nz * (1.0 + kk * kk);
    // alpha's reach over the heights (linear in the height, so at the ends); the parabola
    // moves a point by e alpha^2 / g to first order, the factor 2 covering the rest.
    let alpha = |v: f64| ((v - za) - delta * nz) / s;
    let reach = alpha(v0).abs().max(alpha(v1).abs());
    s != 0.0 && 2.0 * e.abs() * reach * reach <= tol * g.abs()
}

/// The conic of [`cone`]'s section, `delta` the plane's offset from the apex at the height `za`
/// (not 0), however near the apex it passes: the ellipse, the parabola or the hyperbola's branch
/// over `heights`, nothing where it lies on the other nappe. `None` where it is
/// beyond its precision.
fn conic(
    axes: &Axes,
    (kk, za): (f64, f64),
    &(nl, s, e_r, e_t): &Leant,
    delta: f64,
    heights: [f64; 2],
    tol: f64,
    found: &mut Found,
) -> Option<()> {
    let nz = nl[2];
    let apex = axes.point([0.0, 0.0, za]);
    let e = nz * nz - kk * kk * s * s;
    let g = 2.0 * delta * s * nz * (1.0 + kk * kk);
    let parabolic = parabolic((kk, za), (nz, s), delta, heights, tol);
    if e > 0.0 && !parabolic {
        // An ellipse about apex + delta n + alpha_c e1, e1 = -nz e_r + s z in the plane:
        // semi-axes |delta k| / e along e1 and |delta k| / sqrt(e) along e_t, on the nappe
        // where k delta nz > 0.
        let sa = (delta * kk).abs() / e;
        if sa <= tol && delta.abs() <= tol {
            found.touches.push(apex);
            return Some(());
        }
        if kk * delta * nz < 0.0 {
            return Some(());
        }
        if sa * PRECISION > tol || s == 0.0 {
            return None;
        }
        let sb = (delta * kk).abs() / e.sqrt();
        let ac = delta * s * nz * (1.0 + kk * kk) / e;
        let e1 = add(scale(e_r, -nz), scale(Z, s));
        let c = apex + axes.vec(add(scale(nl, delta), scale(e1, ac)));
        found.conic(c, axes.vec(e1) * sa, axes.vec(e_t) * sb, false, Transversal);
        return Some(());
    }
    if parabolic {
        // The parabola beta^2 = g alpha - c0: its vertex at alpha_v = c0 / g, opening along
        // sign(g) e1, beta = 2 F t for F = |g| / 4. It lies on the nappe where
        // k delta nz > 0, as the ellipse does.
        if kk * delta * nz < 0.0 {
            return Some(());
        }
        let c0 = delta * delta * (s * s - kk * kk * nz * nz);
        let av = c0 / g;
        let f = 0.25 * g.abs();
        if f.max(av.abs()) * PRECISION > tol {
            return None;
        }
        let e1 = add(scale(e_r, -nz), scale(Z, s));
        let v = apex + axes.vec(add(scale(nl, delta), scale(e1, av)));
        let x = axes.vec(e1) * (f * g.signum());
        found.parabola(v, x, axes.vec(e_t) * (2.0 * f));
        return Some(());
    }
    if e < 0.0 {
        // A hyperbola about the ellipse's centre, semi-axes |delta k| / |e| along e1 and
        // |delta k| / sqrt|e| along e_t; its vertices at z' = (delta nz +- s |delta k|) / e,
        // so the branch on the nappe (k z' > 0) opens along sign(k) e1.
        let sa = (delta * kk).abs() / -e;
        let sb = (delta * kk).abs() / (-e).sqrt();
        let ac = delta * s * nz * (1.0 + kk * kk) / e;
        if sa.max(ac.abs()) * PRECISION > tol {
            return None;
        }
        let e1 = add(scale(e_r, -nz), scale(Z, s));
        let c = apex + axes.vec(add(scale(nl, delta), scale(e1, ac)));
        found.hyperbola(c, axes.vec(e1) * (sa * kk.signum()), axes.vec(e_t) * sb);
        return Some(());
    }
    None
}

/// What the plane `n . p = n . p0` does to the tip of a cone's face that runs to its apex, and
/// the point of its section where the cone can write no pcurve for it, if there is one.
///
/// The tip is cut off where the plane is farther than `tol` from the apex and its section lies
/// all on the face. No edge can carry that section where every point of it lies within `tol` of
/// one of the generators that bound the face's sweep (its seam, where the sweep is a whole
/// turn): an edge along it would run along that one all the way. This is the one place that says
/// so, and [`Clip::clip`] follows it. An ellipse that passes the axis within half the tolerance
/// has no pcurve on the cone there; the rest of it may be anywhere.
///
/// Where [`cone`] gave a `circle` for the section it is read too: the edge made is that one,
/// and neither may be too narrow.
fn tip_cut(
    k: &Cone,
    se: &Extent2d,
    n: Vec3,
    p0: Point3,
    circle: bool,
    tol: f64,
) -> (Tip, Option<Point3>) {
    let none = (Tip::None, None);
    let axes = Axes::new(k.frame(), k.sense());
    let kk = fmath::tan(k.half_angle());
    if kk == 0.0 || !kk.is_finite() {
        return none;
    }
    let za = -k.radius().mm() / kk;
    let (sweep, face) = step_bounds(|p| k.to_step(p), se);
    let [z0, z1] = [face[0].min(face[1]) - za, face[0].max(face[1]) - za];
    // The nappe the face is on, from the apex: up or down the axis.
    let up = if z0.abs() <= tol && z1 > tol {
        1.0
    } else if z1.abs() <= tol && z0 < -tol {
        -1.0
    } else {
        return none;
    };
    let tall = z0.abs().max(z1.abs());
    let apex = axes.point([0.0, 0.0, za]);
    let delta = n.dot(p0 - apex);
    if delta.abs() <= tol {
        return none;
    }
    // The generator at `u` is `(kk up cos u, kk up sin u, up)` over the height `z'` from the
    // apex, so the plane meets it at the height `|delta| / (e + f cos(u - at))`.
    let [nx, ny, nz] = axes.local_vec(n * delta.signum());
    let section = Section {
        delta: delta.abs(),
        e: nz * up,
        f: fmath::hypot(nx, ny) * kk.abs(),
        at: fmath::atan2(ny * kk * up, nx * kk * up),
    };
    if !section.highest(sweep).is_some_and(|h| h <= tall) {
        return none;
    }
    let level = Section { f: 0.0, ..section };
    if section.beside(kk, sweep, tol) || circle && level.beside(kk, sweep, tol) {
        return (Tip::Narrow, None);
    }
    let (u, h) = section.lowest(sweep);
    let near = (!circle && 2.0 * h * kk.abs() <= tol).then(|| {
        let rho = kk * up * h;
        axes.point([rho * fmath::cos(u), rho * fmath::sin(u), za + up * h])
    });
    (Tip::Past, near)
}

/// A plane's section of a cone from its apex: at the angle `u` its height from the apex along
/// the axis is `delta / (e + f cos(u - at))`, `f` not negative.
#[derive(Clone, Copy)]
struct Section {
    delta: f64,
    e: f64,
    f: f64,
    at: f64,
}

impl Section {
    /// The height at `u`.
    fn height(&self, u: f64) -> f64 {
        self.delta / (self.e + self.f * fmath::cos(u - self.at))
    }

    /// The greatest height over the angles `over`: opposite `at` where they hold that, else at
    /// an end. `None` where the plane does not meet every generator there.
    fn highest(&self, [lo, hi]: [f64; 2]) -> Option<f64> {
        let least = if holds_angle([lo, hi], self.at + PI) {
            self.e - self.f
        } else {
            let at = |u: f64| self.e + self.f * fmath::cos(u - self.at);
            at(lo).min(at(hi))
        };
        (least > 0.0).then(|| self.delta / least)
    }

    /// The angle in `over` where the height is least, and that height; [`Section::highest`]
    /// holds there.
    fn lowest(&self, [lo, hi]: [f64; 2]) -> (f64, f64) {
        if holds_angle([lo, hi], self.at) {
            return (self.at, self.delta / (self.e + self.f));
        }
        let (a, b) = (self.height(lo), self.height(hi));
        if a <= b { (lo, a) } else { (hi, b) }
    }

    /// Whether every point of the section over `sweep` lies within `tol` of one of the two
    /// generators at its ends, on a cone of the slope `kk`.
    ///
    /// The point at `u` lies `h 2 k q sqrt((1 + k^2 (1 - q^2)) / (1 + k^2))` from the generator
    /// at `w`, `h` its height and `q = |sin((u - w) / 2)|` (the cross product of the two
    /// generators, which keeps its digits on a slim cone, as one less the square of their dot
    /// does not), and `h sqrt(1 + k^2)` from its end at the apex where the two are obtuse. That
    /// grows with `q` and with `h`, so over a stretch of angles it is no more than its value at
    /// the greatest of each. A stretch so bounded is within `tol`; one whose middle is farther
    /// settles the answer; any other is halved, the widest first. The halving stops after
    /// `HALVINGS` times, where two ends have no number between them, and after `VISITS` stretches
    /// in all. That limits how finely the angles are searched and says nothing of how far a
    /// stretch left open is from the bound. Such a stretch is taken as within, for a section
    /// refused is told and a tip left on is not.
    fn beside(&self, kk: f64, sweep: [f64; 2], tol: f64) -> bool {
        const HALVINGS: u32 = 20;
        const VISITS: usize = 1 << 14;
        let k2 = kk * kk;
        let away = |h: f64, q: f64| {
            if 1.0 + k2 * (1.0 - 2.0 * q * q) <= 0.0 {
                h * (1.0 + k2).sqrt()
            } else {
                h * 2.0 * kk.abs() * q * ((1.0 + k2 * (1.0 - q * q)) / (1.0 + k2)).sqrt()
            }
        };
        let q = |u: f64, w: f64| fmath::sin(0.5 * (u - w)).abs();
        let nearest =
            |h: f64, q: &dyn Fn(f64) -> f64| away(h, q(sweep[0])).min(away(h, q(sweep[1])));
        let mut open = VecDeque::from([(sweep, 0)]);
        for _ in 0..VISITS {
            let Some(([lo, hi], halvings)) = open.pop_front() else {
                break;
            };
            let mid = 0.5 * (lo + hi);
            if nearest(self.height(mid), &|w| q(mid, w)) > tol {
                return false;
            }
            let Some(h) = self.highest([lo, hi]) else {
                return false;
            };
            let most = |w: f64| {
                if holds_angle([lo, hi], w + PI) {
                    1.0
                } else {
                    q(lo, w).max(q(hi, w))
                }
            };
            if nearest(h, &most) > tol && halvings < HALVINGS && lo < mid && mid < hi {
                open.extend([([lo, mid], halvings + 1), ([mid, hi], halvings + 1)]);
            }
        }
        true
    }
}

/// Whether the angles from `lo` to `hi` hold `at` or a whole number of turns from it.
fn holds_angle([lo, hi]: [f64; 2], at: f64) -> bool {
    at + ((lo - at) / TAU).ceil() * TAU <= hi
}

/// How the whole ball `k` stands to the whole plane: the one decision of the pair, which
/// [`sphere`] draws and [`super::ball_at_plane`] gives to the callers. The plane's distance is an
/// exact sum of products of the stored numbers, so neither moving both nor taking the plane's origin
/// elsewhere in it changes the answer.
///
/// PF7694: a cap is one touch only where its depth, with its rounding, is proved under the
/// `zone`, as a lens between two balls is ([`super::coaxial`]'s depth rule); at the zone, or
/// where the enclosure straddles it, the two cross in their circle. Whether there is a cap at all,
/// and whether a gap is over the tolerance, is told exactly.
// perf: a few exact sums of some twenty products per ball and plane.
pub(super) fn ball_at_plane(k: &Sphere, plane: &Plane, limits: [f64; 2]) -> BallAtPlane {
    Stand::of(k, plane).told(limits)
}

/// A ball beside a plane, exactly: the plane's distance from the ball's centre along its normal is
/// `far / sqrt(square)`, and `cap` is `(r^2 - distance^2) square`.
struct Stand {
    big: f64,
    far: Exact,
    square: Exact,
    cap: Exact,
}

impl Stand {
    fn of(k: &Sphere, plane: &Plane) -> Self {
        let n = vec3(plane.frame().z().as_vec());
        let from = difference3(plane.frame().origin(), k.frame().origin());
        let mut stand = Self {
            big: k.radius().mm(),
            far: dot3(&from, &n),
            square: dot3(&n, &n),
            cap: Exact::default(),
        };
        stand.cap = stand.within(&Exact::of(stand.big));
        stand
    }

    /// `(r^2 - distance^2) square`: above 0 where the plane is nearer than `r`.
    fn within(&self, r: &Exact) -> Exact {
        r.mul(r).mul(&self.square).sub(&self.far.mul(&self.far))
    }

    /// The decision ([`ball_at_plane`]).
    fn told(&self, [tol, zone]: [f64; 2]) -> BallAtPlane {
        let along = self.far.enclosure() / self.square.enclosure().sqrt();
        let depth = Ivl::from(self.big) - Ivl::new(along.mig(), along.mag());
        if self.cap.sign() <= 0 {
            let out = Exact::of(self.big).add(&Exact::of(tol));
            return if self.within(&out).sign() < 0 {
                BallAtPlane::Apart
            } else {
                BallAtPlane::Touch { depth }
            };
        }
        if depth.hi < zone && depth.lo <= tol {
            BallAtPlane::Touch { depth }
        } else {
            BallAtPlane::Crosses {
                along,
                radius: (self.cap.enclosure() / self.square.enclosure()).sqrt(),
            }
        }
    }

    /// The circle to draw: how far its middle stands from the ball's centre along the normal, and its
    /// radius, each the exact number rounded, not the middle of its enclosure. A plane through the
    /// centre gets the ball's own radius.
    fn drawn(&self) -> [f64; 2] {
        let one = Exact::of(1.0);
        [
            self.far.quotient(&one) / self.square.quotient(&one).sqrt(),
            self.cap.quotient(&self.square).sqrt(),
        ]
    }
}

/// A sphere: a circle, a touch point or nothing ([`ball_at_plane`]).
fn sphere(k: &Sphere, plane: &Plane, limits: [f64; 2], found: &mut Found) {
    let o = k.frame().origin();
    let fp = plane.frame();
    let n = *fp.z();
    let stand = Stand::of(k, plane);
    let [d, rho] = stand.drawn();
    match stand.told(limits) {
        BallAtPlane::Apart => {}
        BallAtPlane::Touch { .. } => found.touches.push(o + n * (d.signum() * stand.big)),
        BallAtPlane::Crosses { .. } => {
            found.conic(o + n * d, *fp.x() * rho, *fp.y() * rho, true, Transversal);
        }
    }
}

/// A torus: circles across the axis, a touch on the tube's outside, meridians along it,
/// else `General`. `tol` is the tolerance, `zone` the resolution's zone.
fn torus(
    k: &Torus,
    clip: &Clip<'_>,
    n: Vec3,
    p0: Point3,
    [tol, zone]: [f64; 2],
    found: &mut Found,
) -> Option<()> {
    let axes = Axes::new(k.frame(), k.sense());
    let (big, small) = (k.major().mm(), k.minor().mm());
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let nz = nl[2];
    let d = n.dot(p0 - axes.o);
    if d.abs() - (s * big + small) > tol {
        // Past the torus's extent along `n`: the core circle's `big s`, and the tube's
        // `small` about it (the torus is the circle swept by a ball).
        return Some(());
    }
    // PF5797: a tube's top or bottom read as a circle where the lean leaves it within half
    // the zone of the plane all round, as its mouth needs ([`mouth`]'s torus); a lean past
    // that, under the tolerance, is read as the leaning plane further on (one touch on the
    // tube's outside), as a lean past the tolerance is. Read as a circle, it had no mouth
    // and the wall was refused `ThinnerThanResolution`, where the pin builds the cavity.
    let near_top = nz != 0.0 && small - (d / nz).abs() <= tol;
    let lean_by = s * (big + small);
    if nz != 0.0 && lean_by <= tol * nz.abs() && !(near_top && lean_by >= 0.5 * zone) {
        let h = d / nz;
        let c = axes.point([0.0, 0.0, h]);
        let c2 = (small - h.abs()) * (small + h.abs());
        if c2 < 0.0 && h.abs() - small > tol {
            return Some(());
        }
        let half = c2.max(0.0).sqrt();
        if small - h.abs() <= tol {
            // The tube's top or bottom no deeper than the tolerance through the plane.
            found.conic(c, axes.x * big, axes.y * big, true, Tangent);
        } else {
            for rho in [big + half, big - half] {
                found.conic(c, axes.x * rho, axes.y * rho, true, Transversal);
            }
        }
        return Some(());
    }
    // Tangent to the tube's outside: the plane stands the core circle's reach `big s` and
    // the tube's `small` from the centre, touching once where the circle's point farthest
    // along `n` sends the tube out to it. The relative form there is definite (the tube's
    // curvature `1 / small` across, the parallel's `s / (big + small s)` along), so the
    // touch is isolated. A cut no deeper than `kappa tol^2 / 2` has its loop within the
    // tolerance (73 §27). PF3553: a cut deeper than that and surely under the resolution
    // (its depth plus the rounding of copies at the pair's coordinates below the zone) is
    // one touch too, by the depth rule the sphere's cap is read by (module docs): the
    // general path read the same lens as a touch at its loop's centroid, off the deepest
    // point by up to `2e-4` (a cut `3e-6` deep), so on a seam of the torus no merged point
    // held it and the union was refused `NonManifold`. A cut at the resolution or past it
    // is a spiric oval (`General`) as before (12-10 (e): nothing at the resolution is
    // removed). The touch is the deepest point exactly.
    // perf: one rounding bound per tube-outside plane pair, no solve.
    let reach = s * big + small;
    let kappa = s / (big + small * s);
    let depth = reach - d.abs();
    let size = [axes.o, p0]
        .iter()
        .flat_map(|q| [q.x, q.y, q.z])
        .fold(0.0_f64, |m, x| m.max(x.abs()))
        + reach;
    let under = depth + scx_num::tol::rounding_of_copies(size).mm() < zone;
    if s > 0.0 && (depth <= 0.5 * kappa * tol * tol || (depth <= tol && under)) {
        let side = d.signum();
        let core = axes.vec(scale(e_r, side * big));
        found.touches.push(axes.o + core + n * (side * small));
        return Some(());
    }
    if s > 0.0 && d.abs() + nz.abs() * small <= tol {
        // Through the axis: two meridians, the tube angle their parameter.
        let tube = clip.tube();
        let z = axes.z;
        for side in [1.0, -1.0] {
            let out = axes.vec(e_t) * side;
            let c = axes.o + out * big;
            let mut raw = Raw::new(
                Shape::Conic {
                    c,
                    a: out * small,
                    b: z * small,
                    circle: true,
                },
                Transversal,
            );
            if let Some(v) = tube {
                for psi in v {
                    let (sn, cs) = fmath::sin_cos(psi);
                    raw.sides.push(Side::through(z * cs - out * sn, c));
                }
            }
            found.raws.push(raw);
        }
        return Some(());
    }
    villarceau(&axes, clip, [big, small], s, nz, d, e_r, e_t, tol, found)
}

/// A bitangent plane through the torus's centre (`s = small / big`): the two Villarceau
/// circles of radius `big` about `+- small e_t`, in the plane of `e_t` and
/// `e1 = -nz e_r + s z`, crossing at `+- sqrt(big^2 - small^2) e1`, where the plane touches
/// the torus. The plane is that one when turning it about `e_t` onto it and moving it onto
/// the centre moves no point of the torus by more than the tolerance; else `None`, as for
/// every other spiric section, and for a tube angle short of a whole turn (its sides are no
/// linear functions on these circles).
#[expect(
    clippy::too_many_arguments,
    reason = "the torus section's own quantities"
)]
fn villarceau(
    axes: &Axes,
    clip: &Clip<'_>,
    [big, small]: [f64; 2],
    s: f64,
    nz: f64,
    d: f64,
    e_r: [f64; 3],
    e_t: [f64; 3],
    tol: f64,
    found: &mut Found,
) -> Option<()> {
    if s == 0.0 || clip.tube().is_some() {
        return None;
    }
    let sv = small / big;
    let cv = ((big - small) * (big + small)).sqrt() / big;
    // The angle between the plane's lean and the bitangent one's, both off the axis.
    let turn = (fmath::atan2(s, nz.abs()) - fmath::atan2(sv, cv)).abs();
    if d.abs() + turn * (big + small) > tol {
        return None;
    }
    let e1 = axes.vec(add(scale(e_r, -cv.copysign(nz)), scale(Z, sv)));
    let et = axes.vec(e_t);
    for side in [1.0, -1.0] {
        let c = axes.o + et * (side * small);
        found.conic(c, et * big, e1 * big, true, Transversal);
    }
    for side in [1.0, -1.0] {
        found.branches.push(axes.o + e1 * (side * big * cv));
    }
    Some(())
}

#[cfg(test)]
mod tests;
