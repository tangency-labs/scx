// Written for solidcorex. Apache-2.0.
//! One place where two walls of a loft's skin are proved to pass through each other (PF7471).
//!
//! A line of the second wall along the loft, `w -> S(u0, w)`, meets the first wall where
//! `F(u, v, w) = S(u, v) - S(u0, w)` is 0. Krawczyk's test ([`scx_algo::krawczyk`]) encloses `F`
//! and its partials on the surface as it is stored, knots, weights and control lines and all, and
//! proves a root in a box about Newton's. It holds with every matrix in the enclosure of `F'`
//! regular, so the line goes through the wall there and does not only touch it, a knot in the box
//! or not. The box is proved to be inside both walls and clear of the rails they stand on.
//!
//! The rails themselves need not be in one line, or as near to it as a control point's rounding:
//! whatever they miss each other by is in `F`.

use scx_algo::krawczyk::{Invert as _, Linearised, Settle, krawczyk_region, newton_until};
use scx_num::NumError;
use scx_num::fmath::powi;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::crossing::{length, less};
use super::reverse::Reversal;

/// How often the second wall's line is taken half as far from its rail: walls that cross only just
/// beside their rails cross at a line near them. The zone ends it before, but for a wall wider
/// than 1e7 of it.
const NEARER: i32 = 40;
/// The first wall is read at `2^-k` of its way for each such `k` above this, and at even parts of
/// it from there on.
const PARTS: i32 = 5;

/// Two walls of a skin and the places of the rails they leave from.
pub(super) struct Pair {
    /// The rail of each that the other is looked for beside, and its other rail.
    pub(super) walls: [[f64; 2]; 2],
    /// The direction the two rails are apart along.
    pub(super) d: Vec3,
}

impl Pair {
    /// A place on the second wall proved to lie on the first, looked for from where the two rails
    /// meet at `turn`. It is proved further than `zone` from both rails.
    pub(super) fn crossed(
        &self,
        skin: &NurbsSurface<3>,
        turn: &Reversal,
        zone: f64,
    ) -> Option<[f64; 2]> {
        let v = turn.v;
        let [[a, p], [b, s]] = self.walls;
        let along = skin.jet::<1>([a, v], [Approach::Above; 2]).ok()?;
        let up = Vec3::from_array(along.get(0, 1)?).cross(self.d);
        // Both walls at places from the rail out, and how far each place is from it.
        let read = |[from, to]: [f64; 2], parts: Vec<f64>| -> Option<Vec<(f64, Vec3)>> {
            let us: Vec<f64> = core::iter::once(0.0)
                .chain(parts)
                .map(|part| from + (to - from) * part)
                .collect();
            let mut points = vec![[0.0; 3]; us.len()];
            skin.eval_grid(&us, &[v], [Approach::Above; 2], &mut points)
                .ok()?;
            let rail = Point3::from_array(*points.first()?);
            let off = points.iter().map(|&p| Point3::from_array(p) - rail);
            Some(us.into_iter().zip(off).collect())
        };
        // Only for a start: what lies between these places is not looked at.
        let near = (PARTS..=NEARER).rev().map(|k| powi(0.5, k));
        let even = (1..=1_u32 << (PARTS - 1)).map(|k| f64::from(k) * powi(0.5, PARTS - 1));
        let first = read([a, p], near.chain(even).collect())?;
        let second = read([b, s], (1..=NEARER).map(|k| powi(0.5, k)).collect())?;
        for &(u0, off) in second.iter().skip(1) {
            if off.length() <= zone {
                break;
            }
            // Where the first wall is as far to that side; nowhere, if it leaves to the other.
            let side = off.dot(up);
            let level = first.windows(2).find_map(|w| match *w {
                [(u, p), (next, q)] if (p.dot(up) < side) != (q.dot(up) < side) => {
                    let part = (side - p.dot(up)) / (q - p).dot(up);
                    Some((u + (next - u) * part, p + (q - p) * part))
                }
                _ => None,
            });
            let Some((u, across)) = level.filter(|_| side != 0.0) else {
                continue;
            };
            // perf: the walls are level there where the rails are as far apart as the walls have
            // come together. Not started where that is twice what the rails ever are.
            let apart = -(off - across).dot(self.d);
            if apart < 2.0 * turn.widths[0] || apart > 2.0 * turn.widths[1] {
                continue;
            }
            if let Some(w) = self.meets(skin, u0, [u, v, v], zone) {
                return Some([u0, w]);
            }
        }
        None
    }

    /// Where the second wall's line `u0` is proved to go through the first wall, about Newton's
    /// root from `start`.
    fn meets(&self, skin: &NurbsSurface<3>, u0: f64, start: [f64; 3], zone: f64) -> Option<f64> {
        let [[a, p], [b, _]] = self.walls;
        let across = skin.knot_vector(ParamAxis::V).domain();
        let within = |t: f64, [x, y]: [f64; 2]| x.min(y) <= t && t <= x.max(y);
        // perf: Newton is left where it leaves the walls; a line nearer the rails starts nearer a
        // crossing.
        let root = newton_until(start, Settle::Residual, |[u, v, w]| {
            let ends = [across.min(), across.max()];
            let on = within(u, [a, p]) && within(v, ends) && within(w, ends);
            Ok::<Linearised<3>, NumError>(on.then(|| linear(skin, u0, [u, v, w])).flatten())
        });
        let mid = root.ok()??;
        let [u, v, _] = mid;
        // The point the enclosures are formed about, so that far from the origin they are as
        // narrow as near it.
        let o = About::Point(skin.point([u, v], [Approach::Above; 2]).ok()?);
        let point = |u: Ivl, v: Ivl| skin.partials_over::<0>([u, v], 0, o).ok()?.get(0, 0);
        let columns = |[u, v, w]: [Ivl; 3]| {
            let first = skin.partials_over::<1>([u, v], 0, o).ok()?;
            let second = skin.partials_over::<1>([Ivl::from(u0), w], 0, o).ok()?;
            let [x, y, z] = second.get(0, 1)?;
            Some([first.get(1, 0)?, first.get(0, 1)?, [-x, -y, -z]])
        };
        // At a knot the columns are the hull of both sides', and their middle inverts to a
        // matrix that contracts either side.
        let c = columns(mid.map(Ivl::from))?
            .map(|c| c.map(Ivl::mid))
            .inverse_of_columns()?;
        let value = |[u, v, w]: [Ivl; 3]| {
            Ok::<_, NumError>(point(u, v).and_then(|p| Some(less(p, point(Ivl::from(u0), w)?))))
        };
        let proved = krawczyk_region(mid, c, value, |x| Ok(columns(x))).ok()??;
        let [u, v, w] = proved.root;
        let inside = a.min(p) < u.lo && u.hi < a.max(p);
        // The two may be one wall that goes round: not one place of it twice.
        let apart = u0 < u.lo || u.hi < u0;
        let clear = |u: Ivl, v: Ivl, rail: f64| {
            let off = less(point(u, v)?, point(Ivl::from(rail), v)?);
            Some(length(off).lo > zone)
        };
        (inside && apart && clear(u, v, a)? && clear(Ivl::from(u0), w, b)?).then(|| w.mid())
    }
}

/// `F` and its partials at a point, as numbers.
fn linear(skin: &NurbsSurface<3>, u0: f64, [u, v, w]: [f64; 3]) -> Linearised<3> {
    let first = skin.jet::<1>([u, v], [Approach::Above; 2]).ok()?;
    let second = skin.jet::<1>([u0, w], [Approach::Above; 2]).ok()?;
    let f = Point3::from_array(first.get(0, 0)?) - Point3::from_array(second.get(0, 0)?);
    let down = -Vec3::from_array(second.get(0, 1)?);
    Some((
        f.to_array(),
        [first.get(1, 0)?, first.get(0, 1)?, down.to_array()],
    ))
}
