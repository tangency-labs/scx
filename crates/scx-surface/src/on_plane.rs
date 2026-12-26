// Written for solidcorex. Apache-2.0.
//! A net proved near a plane over all of a face on it: over its own knots, and where it goes on
//! past an open end.

use crate::plane::Plane;
use crate::surface::Surface;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

impl Plane {
    /// [`Plane::holds`] over a face that takes the net as far as `over`, its trims not cut to the
    /// net's knots (`scx_brep`'s `Face::net_reach`): past an open end the net goes on as its end span's
    /// polynomial, which may leave the plane though the net on its knots lies in it ([`net_on_plane`]).
    // perf: the net's own points alone where the face stays on its knots.
    #[must_use]
    pub fn holds_over(&self, net: &NurbsSurface<3>, over: &Extent2d, zone: Length) -> bool {
        // Room for the rounding of the normal's length.
        const SLACK: f64 = 1.0 + 8.0 * f64::EPSILON;
        let (u, v) = (over.x_interval(), over.y_interval());
        let over = [Ivl::new(u.min(), u.max()), Ivl::new(v.min(), v.max())];
        let [us, vs] = parts(net, over);
        let plane = (self.frame().origin(), self.frame().z().as_vec());
        let tol = (Ivl::from(zone.mm()) / Ivl::from(SLACK)).lo;
        self.holds(net, zone) && (us.len() + vs.len() == 2 || near(net, [&us, &vs], plane, tol))
    }
}

/// Whether the net `s` is proved within `tol` of the plane through `at` of unit normal `n`, over its
/// whole domain and as it continues past an open end over `over` (`u`, then `v`: a face's trims,
/// not cut to the domain). `false` for any other surface.
///
/// On the stored homogeneous points `(H, w)`, whose combination the surface is: each
/// `n . (H - w at)` is enclosed outward and lies within `tol w`, `w > 0`, so every combination of
/// them with shares of no sign does. The divided points `H / w` are rounded, at `2^32` mm by a
/// fifth of the tolerance (t2 1281P). Past an open end the end span's polynomial goes on, and
/// its own coefficients there are read ([`enclosed_piece`]). A closed direction repeats.
#[must_use]
pub fn net_on_plane(s: &Surface, over: [Ivl; 2], plane: (Point3, Vec3), tol: f64) -> bool {
    let Surface::Nurbs(net) = s else { return false };
    let [us, vs] = parts(net, over);
    near(net, [&us, &vs], plane, tol)
}

/// A part of one direction: the net's own domain (`None`) or a stretch past an open end.
type Part = Option<(f64, f64)>;

/// [`net_on_plane`] over the parts `us` by `vs`.
fn near(net: &NurbsSurface<3>, [us, vs]: [&[Part]; 2], (at, n): (Point3, Vec3), tol: f64) -> bool {
    let weights = net.weights().map(scx_nurbs_surface::Net::points);
    let stored = net.weighted_points().unwrap_or_else(|| net.points());
    let off = |(i, h): (usize, &[f64; 3])| {
        let w = Ivl::from(weights.map_or(Some(1.0), |w| w.get(i).copied())?);
        let along = |h: f64, at: f64, n: f64| (Ivl::from(h) - w * Ivl::from(at)) * Ivl::from(n);
        let d = along(h[0], at.x, n.x) + along(h[1], at.y, n.y) + along(h[2], at.z, n.z);
        Some([d, Ivl::from(0.0), Ivl::from(0.0), w])
    };
    let Some(points) = stored.points().iter().enumerate().map(off).collect() else {
        return false;
    };
    let points: Vec<[Ivl; 4]> = points;
    let cols = net.knot_vector(ParamAxis::V).point_count();
    let near = |q: &[Ivl; 4]| q[3].lo > 0.0 && (q[0] / q[3]).mag() <= tol;
    // each part of the parameters: the domain's own (`None`) or a piece past an end, both ways
    us.iter().all(|&u| {
        let rows: Option<Vec<Vec<[Ivl; 4]>>> = match u {
            None => Some(points.chunks(cols).map(<[_]>::to_vec).collect()),
            Some((lo, hi)) => (0..cols)
                .map(|j| {
                    let column: Vec<_> = points.iter().skip(j).step_by(cols).copied().collect();
                    enclosed_piece(net.knot_vector(ParamAxis::U), &column, lo, hi)
                })
                .collect::<Option<Vec<_>>>()
                .map(|c| {
                    let count = c.first().map_or(0, Vec::len);
                    let row = |i: usize| c.iter().filter_map(|c| c.get(i).copied()).collect();
                    (0..count).map(row).collect()
                }),
        };
        rows.is_some_and(|rows| {
            vs.iter().all(|&v| {
                rows.iter().all(|row| match v {
                    None => row.iter().all(near),
                    Some((lo, hi)) => enclosed_piece(net.knot_vector(ParamAxis::V), row, lo, hi)
                        .is_some_and(|part| part.iter().all(near)),
                })
            })
        })
    })
}

/// The parts of `over` a net is read in, `u` then `v`: its domain, and what `over` passes each open end
/// by.
fn parts(net: &NurbsSurface<3>, over: [Ivl; 2]) -> [Vec<Part>; 2] {
    let one = |axis: ParamAxis, over: Ivl| {
        let mut parts = vec![None];
        if let ParamDomain::Bounded(e) = net.param_domain(axis) {
            parts.extend((over.lo < e.min()).then_some(Some((over.lo, e.min()))));
            parts.extend((over.hi > e.max()).then_some(Some((e.max(), over.hi))));
        }
        parts
    };
    [one(ParamAxis::U, over[0]), one(ParamAxis::V, over[1])]
}
