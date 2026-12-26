// Written for solidcorex. Apache-2.0.
//! Certified convex-hull ranges of a NURBS surface's Bézier patches (research 73 §20).
//!
//! [`Hulls::of_net`] extracts the Bézier net of every knot-span rectangle with the error
//! bounds [`crate::bezier`] carries (each homogeneous coordinate is the true one to within
//! its bound), divides each point by its weight in interval arithmetic, and keeps the points
//! as boxes. A rational Bézier patch with positive weights lies in the convex hull of its
//! Euclidean control points, so for any direction the least and greatest of the points'
//! interval dot products (rounded outward) bound the surface over the whole rectangle: a
//! range as cheap as the control points, and certified. Nothing is sampled.
//!
//! A surface's own hulls ([`NurbsSurface::hulls`], [`NurbsSurface::hulls_over`]) are built
//! once, on first use, and kept on the surface beside its patch tree; every clone of the
//! surface shares them (SD48: a boolean asks the same faces' hulls for every edge and face
//! pair, 16 to 28 times a face on the twisted strip).

use core::any::Any;
use std::sync::{Arc, Mutex, OnceLock};

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::bezier::{Patch, patch_at, patches, patches_over, span_grid};
use crate::{NurbsSurface, ParamAxis};

/// The Euclidean control points of one Bézier patch as boxes, with the rectangle it covers.
#[derive(Clone, Debug)]
pub struct Hull {
    uv: Extent2d,
    pts: Vec<[Ivl; 3]>,
    axis: Option<Vec3>,
    /// The control points' box ([`Hull::bbox`]), taken once with the hull: a search over the
    /// surface reads every patch's box for each curve it meets (row PF4799).
    bbox: Option<Extent3d>,
}

impl Hull {
    /// The hull of one patch, each control point's box widened by `pad` (a net's bound from
    /// a surface it stands for, so the hull holds that surface; zero for the net's own);
    /// `None` where a weight is not provably positive or a value is not finite.
    #[must_use]
    pub fn of(p: &Patch, pad: f64) -> Option<Self> {
        let mut pts = Vec::with_capacity(p.net.len());
        for (h, e) in &p.net {
            let [hx, hy, hz, hw] = *h;
            let [ex, ey, ez, ew] = *e;
            let w = Ivl::from(hw) + Ivl::new(-ew, ew);
            if !(w.lo > 0.0 && w.hi.is_finite()) {
                return None;
            }
            let mut q = [(hx, ex), (hy, ey), (hz, ez)]
                .map(|(x, ex)| (Ivl::from(x) + Ivl::new(-ex, ex)) / w);
            if pad > 0.0 {
                q = q.map(|c| c + Ivl::new(-pad, pad));
            }
            if !q.iter().all(|r| r.is_finite()) {
                return None;
            }
            pts.push(q);
        }
        let uv = Extent2d::from_bounds(p.lo.x, p.lo.y, p.hi.x, p.hi.y)?;
        let axis = mean_normal(&pts, p.degrees);
        let bbox = points_box(&pts);
        Some(Self {
            uv,
            pts,
            axis,
            bbox,
        })
    }

    /// The uv rectangle of the Bézier patch (its knot span).
    #[must_use]
    pub const fn uv(&self) -> Extent2d {
        self.uv
    }

    /// The control points as boxes, index `i (q + 1) + j`.
    #[must_use]
    pub fn points(&self) -> &[[Ivl; 3]] {
        &self.pts
    }

    /// An interval holding `dir . S(u, v)` over the whole rectangle: the least and greatest
    /// of the control points' dot products with `dir`, each rounded outward.
    #[must_use]
    pub fn range_along(&self, dir: Vec3) -> Ivl {
        let d = [Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for p in &self.pts {
            let x = d[0] * p[0] + d[1] * p[1] + d[2] * p[2];
            lo = lo.min(x.lo);
            hi = hi.max(x.hi);
        }
        Ivl::new(lo, hi)
    }

    /// A box holding the surface over the whole rectangle: the control points' box, taken
    /// when the hull is made.
    #[must_use]
    pub const fn bbox(&self) -> Option<Extent3d> {
        self.bbox
    }

    /// A direction for slabs across the piece: the mean of the unit normals of its control
    /// net's quadrilaterals (an estimate, floating-point: any direction proves, a good one
    /// proves more). `None` for a net with no usable normal.
    #[must_use]
    pub const fn axis(&self) -> Option<Vec3> {
        self.axis
    }
}

/// The hulls of a NURBS surface's knot-span rectangles, found by the rectangle: a hull at
/// every rectangle of its grid. A surface's own are shared with the hulls it keeps
/// ([`NurbsSurface::hulls`]), each hull built once.
#[derive(Clone, Debug)]
pub struct Hulls {
    us: Vec<f64>,
    vs: Vec<f64>,
    /// `u` spans outer.
    cells: Vec<Arc<Hull>>,
    /// The indexes callers built over these hulls ([`Hulls::index`]).
    indexes: Indexes,
}

/// The most indexes one [`Hulls`] keeps ([`Hulls::index`]); past it the oldest goes. A face's
/// uv box is one key, and a seam-crossing face's two parts are two: the cap holds the faces of
/// one surface a boolean meets many times over, and bounds what a surface split into many
/// faces keeps.
const INDEX_CAP: usize = 32;

/// A key of [`Hulls::index`]: the caller's words, compared bit for bit.
type IndexKey = [u64; 5];

/// What [`Hulls::index`] keeps: each key with its value, oldest first. A clone of the hulls
/// starts with none (a cache, rebuilt on demand to the same bits). Behind an uncontended lock
/// so the hulls stay `Sync`; a poisoned lock builds afresh and keeps nothing.
#[derive(Default)]
struct Indexes {
    held: Mutex<Vec<(IndexKey, Arc<dyn Any + Send + Sync>)>>,
}

impl Clone for Indexes {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl core::fmt::Debug for Indexes {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let n = self.held.lock().map_or(0, |h| h.len());
        f.debug_struct("Indexes").field("held", &n).finish()
    }
}

impl Hulls {
    /// The index and hull of the Bézier patch whose rectangle holds `uv`, if one does.
    #[must_use]
    pub fn containing(&self, uv: &Extent2d) -> Option<(usize, &Hull)> {
        let iu = holding(&self.us, uv.min().x, uv.max().x)?;
        let iv = holding(&self.vs, uv.min().y, uv.max().y)?;
        let k = iu * (self.vs.len() - 1) + iv;
        Some((k, self.cells.get(k)?))
    }

    /// The hull at index `k` (as [`Hulls::containing`] gave it).
    #[must_use]
    pub fn get(&self, k: usize) -> Option<&Hull> {
        self.cells.get(k).map(|h| &**h)
    }

    /// The index a caller builds over these hulls for `key` (its own words: a search's uv box
    /// and tolerance, bit for bit), built by `build` on the first ask and kept, so a later ask
    /// with the same key reads the same value (row PF4799, the pin's one surface cache that
    /// `smsurf_GetSurfaceCache` hands every curve-surface call). The value is a function of
    /// the hulls and the key alone, so whether it was kept changes no result; at most
    /// [`INDEX_CAP`] are kept, the oldest going first.
    pub fn index<T: Any + Send + Sync>(&self, key: IndexKey, build: impl FnOnce() -> T) -> Arc<T> {
        let kept = self.indexes.held.lock().ok().and_then(|held| {
            held.iter()
                .find(|(k, _)| *k == key)
                .and_then(|(_, v)| Arc::clone(v).downcast::<T>().ok())
        });
        if let Some(v) = kept {
            return v;
        }
        let v = Arc::new(build());
        if let Ok(mut held) = self.indexes.held.lock()
            && !held.iter().any(|(k, _)| *k == key)
        {
            if held.len() >= INDEX_CAP {
                held.remove(0);
            }
            held.push((key, Arc::clone(&v) as Arc<dyn Any + Send + Sync>));
        }
        v
    }

    /// The hulls of `n`'s patches, each control point's box widened by `pad` (a procedural
    /// surface's net bound, so the hulls hold its definition; zero for the net's own, which
    /// [`NurbsSurface::hulls`] keeps); `None` where a patch has none.
    #[must_use]
    pub fn of_net(n: &NurbsSurface<3>, pad: f64) -> Option<Self> {
        let [(_, us), (_, vs)] = span_grid(n)?;
        let mut cells = vec![None; (us.len() - 1) * (vs.len() - 1)];
        for p in patches(n) {
            if let Some(slot) = place(&us, &vs, &p).and_then(|k| cells.get_mut(k)) {
                *slot = Some(Arc::new(Hull::of(&p, pad)?));
            }
        }
        let cells = cells.into_iter().collect::<Option<Vec<_>>>()?;
        Some(Self {
            us,
            vs,
            cells,
            indexes: Indexes::default(),
        })
    }

    /// [`Hulls::of_net`] over the knot-span rectangles that meet `uv` (closed) only, each
    /// hull bit for bit the whole net's for its span (a span's window of the net blossomed
    /// alone on the same knots, [`crate::bezier::patch_at`]). [`Hulls::containing`] finds a
    /// rectangle inside `uv` as there; one past it is not found. `None` where no span meets
    /// `uv` or a patch meeting it has none.
    #[must_use]
    pub fn of_net_over(n: &NurbsSurface<3>, uv: &Extent2d, pad: f64) -> Option<Self> {
        let (us, vs, patches) = patches_over(n, uv)?;
        let cells = patches
            .iter()
            .map(|p| Hull::of(p, pad).map(Arc::new))
            .collect::<Option<Vec<_>>>()?;
        Some(Self {
            us,
            vs,
            cells,
            indexes: Indexes::default(),
        })
    }
}

/// The box of the control points `pts`; `None` for no points or a box not had.
fn points_box(pts: &[[Ivl; 3]]) -> Option<Extent3d> {
    let mut m: Option<[Ivl; 3]> = None;
    for &[x, y, z] in pts {
        m = Some(match m {
            None => [x, y, z],
            Some([a, b, c]) => [a.hull(x), b.hull(y), c.hull(z)],
        });
    }
    let [x, y, z] = m?;
    Extent3d::from_bounds(x.lo, y.lo, z.lo, x.hi, y.hi, z.hi)
}

/// The index in a grid on the knot lines `us`, `vs` (`u` outer) of the patch `p`, by its
/// low corner.
fn place(us: &[f64], vs: &[f64], p: &Patch) -> Option<usize> {
    let iu = us.binary_search_by(|x| x.total_cmp(&p.lo.x)).ok()?;
    let iv = vs.binary_search_by(|x| x.total_cmp(&p.lo.y)).ok()?;
    Some(iu * (vs.len().checked_sub(1)?) + iv)
}

/// The span `[t[i], t[i + 1]]` of the knot lines `t` that holds `[lo, hi]`, the later one
/// where `lo` is a line; `None` where none does.
fn holding(t: &[f64], lo: f64, hi: f64) -> Option<usize> {
    let i = t.partition_point(|&x| x <= lo).checked_sub(1)?;
    (hi <= *t.get(i + 1)?).then_some(i)
}

/// The spans `[t[i], t[i + 1]]` of the knot lines `t` that meet `[lo, hi]` (closed): a run,
/// the lines being increasing; `None` where none does.
fn meeting(t: &[f64], lo: f64, hi: f64) -> Option<core::ops::Range<usize>> {
    let first = t.partition_point(|&x| x < lo).saturating_sub(1);
    let end = t
        .partition_point(|&x| x <= hi)
        .min(t.len().saturating_sub(1));
    let first = (first..end).find(|&i| t.get(i + 1).is_some_and(|&b| b >= lo))?;
    Some(first..end)
}

/// The hulls a NURBS surface keeps ([`NurbsSurface::hulls`]): its span grid, each span
/// rectangle's hull built on first use and kept, and the whole surface's [`Hulls`], made from
/// the same hulls on first use.
#[derive(Debug)]
pub(crate) struct Kept {
    /// The knot index of each span along `u` and along `v`, as [`patch_at`] takes it.
    spans: [Vec<usize>; 2],
    /// The knot lines along `u` and along `v`.
    lines: [Vec<f64>; 2],
    /// Each rectangle's hull, `u` spans outer: `None` inside where it has none.
    cells: Vec<OnceLock<Option<Arc<Hull>>>>,
    /// Each rectangle's Bézier patch, `u` spans outer, blossomed alone on first use
    /// ([`patch_at`]): `None` inside where [`patches`] leaves it out (PF1931).
    patches: Vec<OnceLock<Option<Arc<Patch>>>>,
    whole: OnceLock<Option<Arc<Hulls>>>,
}

impl Kept {
    fn new(n: &NurbsSurface<3>) -> Option<Self> {
        let [(su, us), (sv, vs)] = span_grid(n)?;
        let count = su.len() * sv.len();
        let cells = (0..count).map(|_| OnceLock::new()).collect();
        let patches = (0..count).map(|_| OnceLock::new()).collect();
        Some(Self {
            spans: [su, sv],
            lines: [us, vs],
            cells,
            patches,
            whole: OnceLock::new(),
        })
    }

    /// The Bézier patch of rectangle `k` (`u` spans outer), blossomed alone on first use
    /// ([`patch_at`], bit for bit [`patches`]'s) and kept.
    fn patch(&self, n: &NurbsSurface<3>, k: usize) -> Option<Arc<Patch>> {
        let [su, sv] = &self.spans;
        let (iu, iv) = (k.checked_div(sv.len())?, k.checked_rem(sv.len())?);
        self.patches
            .get(k)?
            .get_or_init(|| patch_at(n, *su.get(iu)?, *sv.get(iv)?).map(Arc::new))
            .clone()
    }

    /// The hull of rectangle `(iu, iv)`, built on first use from its patch: the kept one
    /// where [`Kept::patch`] already holds it, else blossomed alone and not kept (bit for bit
    /// the same), so a caller that reads only hulls keeps no patch.
    fn cell(&self, n: &NurbsSurface<3>, iu: usize, iv: usize) -> Option<Arc<Hull>> {
        let [su, sv] = &self.spans;
        let k = iu * sv.len() + iv;
        self.cells
            .get(k)?
            .get_or_init(|| {
                if let Some(kept) = self.patches.get(k).and_then(OnceLock::get) {
                    return Hull::of(kept.as_deref()?, 0.0).map(Arc::new);
                }
                let p = patch_at(n, *su.get(iu)?, *sv.get(iv)?)?;
                Hull::of(&p, 0.0).map(Arc::new)
            })
            .clone()
    }

    /// The whole surface's hulls: every rectangle's, those not yet built taken from one pass
    /// over the net ([`patches`], cheaper than each alone); `None` where one has none.
    fn whole(&self, n: &NurbsSurface<3>) -> Option<Arc<Hulls>> {
        self.whole
            .get_or_init(|| {
                let [us, vs] = &self.lines;
                if self.cells.iter().any(|c| c.get().is_none()) {
                    for p in patches(n) {
                        if let Some(c) = place(us, vs, &p).and_then(|k| self.cells.get(k)) {
                            c.get_or_init(|| Hull::of(&p, 0.0).map(Arc::new));
                        }
                    }
                }
                let cells = self
                    .cells
                    .iter()
                    .map(|c| c.get().cloned().flatten())
                    .collect::<Option<Vec<_>>>()?;
                Some(Arc::new(Hulls {
                    us: us.clone(),
                    vs: vs.clone(),
                    cells,
                    indexes: Indexes::default(),
                }))
            })
            .clone()
    }

    /// The rectangles that meet `uv` (closed), as their own grid; `None` where none meets it
    /// or one meeting it has no hull.
    fn over(&self, n: &NurbsSurface<3>, uv: &Extent2d) -> Option<Hulls> {
        let [us, vs] = &self.lines;
        let ru = meeting(us, uv.x_min(), uv.x_max())?;
        let rv = meeting(vs, uv.y_min(), uv.y_max())?;
        let lines_u = us.get(ru.start..=ru.end)?.to_vec();
        let lines_v = vs.get(rv.start..=rv.end)?.to_vec();
        let cells = ru
            .flat_map(|iu| rv.clone().map(move |iv| (iu, iv)))
            .map(|(iu, iv)| self.cell(n, iu, iv))
            .collect::<Option<Vec<_>>>()?;
        Some(Hulls {
            us: lines_u,
            vs: lines_v,
            cells,
            indexes: Indexes::default(),
        })
    }
}

impl NurbsSurface<3> {
    /// The certified hulls of the surface's Bézier patches ([`Hulls::of_net`] with no pad);
    /// `None` where a patch has none. Built once and kept: every later call, on this surface
    /// or a clone of it, shares them, and a rectangle's hull already built for
    /// [`NurbsSurface::hulls_over`] is not built again.
    #[must_use]
    pub fn hulls(&self) -> Option<Arc<Hulls>> {
        self.kept_hulls()?.whole(self)
    }

    /// The hulls of the knot-span rectangles that meet `uv` (closed) only, for a caller that
    /// reads the surface over `uv` alone (the general intersector over one ask's boxes,
    /// SD47): each rectangle's hull is built on first use alone and kept (shared with
    /// [`NurbsSurface::hulls`] and every clone of the surface), bit for bit
    /// [`Hulls::of_net_over`] with no pad. `None` where no span meets `uv` (a box on another
    /// copy of a closed net) or a patch meeting it has none.
    #[must_use]
    pub fn hulls_over(&self, uv: &Extent2d) -> Option<Hulls> {
        self.kept_hulls()?.over(self, uv)
    }

    /// Visit the same rectangles as [`Self::hulls_over`] in grid order,
    /// without assembling another grid. Returning `None` from the visitor
    /// stops the walk before the next hull is built. Also returns `None`
    /// for an empty range or a missing hull.
    ///
    /// Along a direction the surface repeats in, `uv` is read as the surface reads it, taken
    /// into the knots by whole periods ([`NurbsSurface::parts_read`]): a box that runs on past the
    /// cut visits the rectangles on both sides of it, and one a period away the same
    /// rectangles as at home (row `PF7782`). So a walk that ends in `Some` has visited a
    /// rectangle over every point of `uv`, but for what of it lies past the end of a
    /// direction that does not repeat, where the surface has no rectangle. Where the period,
    /// rounded, does not end on the last knot ([`NurbsSurface::period_meets_knots`]), what of the box
    /// lies on the knots is read there as it is, the last spans too, and only the rest is moved.
    pub fn visit_hulls_over(
        &self,
        uv: &Extent2d,
        mut visit: impl FnMut(&Hull) -> Option<()>,
    ) -> Option<()> {
        let kept = self.kept_hulls()?;
        let [us, vs] = &kept.lines;
        let runs = |axis, lines: &[f64], lo: f64, hi: f64| {
            if self.read_in_place(axis, lo, hi) {
                return Some(vec![meeting(lines, lo, hi)?]);
            }
            (self.parts_read(axis, Ivl::new(lo, hi))?.into_iter())
                .map(|t| meeting(lines, t.lo, t.hi))
                .collect::<Option<Vec<_>>>()
        };
        let ru = runs(ParamAxis::U, us, uv.x_min(), uv.x_max())?;
        let rv = runs(ParamAxis::V, vs, uv.y_min(), uv.y_max())?;
        for iu in ru.into_iter().flatten() {
            for iv in rv.iter().cloned().flatten() {
                visit(kept.cell(self, iu, iv)?.as_ref())?;
            }
        }
        Some(())
    }

    /// The Bézier patch at position `at` of the surface's patches in order (`u` span outer,
    /// as [`NurbsSurface::patch_tree`]'s [`patches`](crate::patch_tree::PatchTree::patches)
    /// lists them), blossomed alone on first use ([`patch_at`], bit for bit [`patches`]'s)
    /// and kept: every later call, on this surface or a clone made after the first call,
    /// shares it. `None` past the patches or where [`patches`] leaves the patch out. For a
    /// caller that reads the same patches for many queries (the nearest-point search over a
    /// net of thousands of patches, asked once for every point of a face check: PF1931).
    #[must_use]
    pub fn kept_patch(&self, at: usize) -> Option<Arc<Patch>> {
        self.kept_hulls()?.patch(self, at)
    }

    /// The Bézier patch whose knot-span rectangle holds `uv`, as [`Hulls::containing`] finds a
    /// hull's, blossomed alone on first use and kept ([`NurbsSurface::kept_patch`]). `None`
    /// where no one rectangle holds `uv`, or as there.
    #[must_use]
    pub fn kept_patch_holding(&self, uv: &Extent2d) -> Option<Arc<Patch>> {
        let kept = self.kept_hulls()?;
        let [us, vs] = &kept.lines;
        let iu = holding(us, uv.x_min(), uv.x_max())?;
        let iv = holding(vs, uv.y_min(), uv.y_max())?;
        kept.patch(self, iu * vs.len().checked_sub(1)? + iv)
    }

    /// A clone of the surface that shares the hulls it keeps (the grid is set up here first
    /// where it is not yet, so every clone made this way builds each hull once between
    /// them): for a caller that copies the same surface for each of many asks (SD48).
    #[must_use]
    pub fn clone_with_hulls(&self) -> Self {
        self.kept_hulls();
        self.clone()
    }

    /// The kept hulls' grid, set up on first use (no hull is built here).
    fn kept_hulls(&self) -> Option<&Arc<Kept>> {
        self.hulls_cell()
            .get_or_init(|| Kept::new(self).map(Arc::new))
            .as_ref()
    }
}

/// The mean of the unit normals over the quadrilaterals of the net (index `i (q + 1) + j`),
/// at the points' middles; a unit vector, or `None` when they cancel or none exists.
fn mean_normal(pts: &[[Ivl; 3]], (p, q): (usize, usize)) -> Option<Vec3> {
    let at = |i: usize, j: usize| {
        let c = pts.get(i * (q + 1) + j)?;
        Some(Point3::new(c[0].mid(), c[1].mid(), c[2].mid()))
    };
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..p {
        for j in 0..q {
            let (a, b, c, d) = (at(i, j)?, at(i + 1, j)?, at(i, j + 1)?, at(i + 1, j + 1)?);
            // The diagonals' cross is the quadrilateral's area normal.
            let n = (d - a).cross(c - b);
            let len = n.length();
            if len > 0.0 && len.is_finite() {
                sum += n * (1.0 / len);
            }
        }
    }
    let len = sum.length();
    (len > 1e-9 && len.is_finite()).then(|| sum * (1.0 / len))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;

    use crate::Net;

    /// A bilinear patch with an interior knot each way: four Bézier patches.
    fn four() -> NurbsSurface<3> {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for i in 0..3_u32 {
            for j in 0..3_u32 {
                let (x, y) = (f64::from(i), f64::from(j));
                points.push([x, y, f64::from((i + j) % 2)]);
            }
        }
        NurbsSurface::new(k(), k(), Net::new(3, 3, points).unwrap(), None).unwrap()
    }

    #[test]
    fn stopped_visit_does_not_build_later_hulls() {
        let n = four();
        let uv = n.domain();
        let mut count = 0;
        let result = n.visit_hulls_over(&uv, |_| {
            count += 1;
            (count < 2).then_some(())
        });
        assert!(result.is_none());
        assert_eq!(count, 2);
        let built = || {
            n.kept_hulls()
                .unwrap()
                .cells
                .iter()
                .filter(|c| c.get().is_some())
                .count()
        };
        assert_eq!(built(), 2);
        let mut visited = Vec::new();
        n.visit_hulls_over(&uv, |h| {
            visited.push(h.range_along(Vec3::X));
            Some(())
        })
        .unwrap();
        assert_eq!(built(), 4);
        let all = n.hulls_over(&uv).unwrap();
        for (i, range) in visited.iter().enumerate() {
            assert_eq!(Some(*range), all.get(i).map(|h| h.range_along(Vec3::X)));
        }
    }

    /// A box past the cut of a closed net, or whole periods away, visits the rectangles the
    /// surface is read on there, on both sides of the cut (row `PF7782`).
    #[test]
    fn a_visit_past_the_cut_of_a_closed_net_reaches_both_sides() {
        // rectangle `i` of four along the closed direction runs between x = 0, 1, 2, 3, 0
        let kc = || KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let ko = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = [0.0, 1.0, 2.0, 3.0, 0.0];
        let along_u: Vec<_> = ring
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        let along_v: Vec<_> = [0.0, 1.0]
            .iter()
            .flat_map(|&y| ring.map(|x| [x, y, 0.0]))
            .collect();
        let u = NurbsSurface::new(kc(), ko(), Net::new(5, 2, along_u).unwrap(), None).unwrap();
        let v = NurbsSurface::new(ko(), kc(), Net::new(2, 5, along_v).unwrap(), None).unwrap();
        for (n, axis) in [(u, ParamAxis::U), (v, ParamAxis::V)] {
            let n = n.with_period(axis).unwrap();
            let seen = |lo: f64, hi: f64| {
                let uv = match axis {
                    ParamAxis::U => Extent2d::from_bounds(lo, 0.0, hi, 1.0),
                    ParamAxis::V => Extent2d::from_bounds(0.0, lo, 1.0, hi),
                };
                let mut mids = Vec::new();
                n.visit_hulls_over(&uv.unwrap(), |h| {
                    let r = h.range_along(Vec3::X);
                    mids.push((r.lo + r.hi).round());
                    Some(())
                })
                .unwrap();
                mids
            };
            for turns in [-2.0, -1.0, 0.0, 1.0] {
                // twice the middle of the last rectangle, then of the first
                assert_eq!(
                    seen(0.8 + turns, 1.2 + turns),
                    [3.0, 1.0],
                    "{axis:?} {turns}"
                );
                assert_eq!(seen(0.3 + turns, 0.4 + turns), [3.0], "{axis:?} {turns}");
                assert_eq!(seen(0.3 + turns, 1.4 + turns).len(), 4, "{axis:?} {turns}");
            }
        }
    }

    /// Row `PF8713`, review 1296D: where the period rounds, the last spans short beside the
    /// domain's start, a box over the knots visits those spans too, and only what lies past them
    /// is moved home by the period, as a parameter there is read (row `PF9314`).
    #[test]
    fn a_visit_by_a_period_that_misses_the_last_knot_keeps_the_last_spans() {
        let (b, h) = (1_099_511_627_776.0_f64, 1.0 / 65536.0);
        let ends = [-b, -b, -0.5 * b, 0.0, h, 2.0 * h, 3.0 * h, 4.0 * h, 4.0 * h];
        let ring = KnotVector::new(1, ends.to_vec()).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 0.0]
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        let n = NurbsSurface::new(ring, line, Net::new(7, 2, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        assert!(!n.period_meets_knots(ParamAxis::U) && n.period_meets_knots(ParamAxis::V));
        let seen = |lo: f64, hi: f64| {
            let mut count = 0;
            n.visit_hulls_over(&Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap(), |_| {
                count += 1;
                Some(())
            })
            .map(|()| count)
        };
        assert_eq!(seen(-b, 4.0 * h), Some(6));
        assert_eq!(seen(-0.25 * b, 4.0 * h), Some(5));
        // five on the knots; past them the first span, and the two that meet where the rounded period
        // ends, as the last knot is less than a rounding past it
        assert_eq!(seen(-0.25 * b, 1.0), Some(8));
        assert_eq!(seen(0.25 * b, 0.5 * b), Some(2));
    }

    /// One patch is made for a box inside one rectangle, the hull's own, and none for a box over
    /// two (row PF6367).
    #[test]
    fn the_patch_holding_a_box_is_made_alone() {
        let n = four();
        let uv = |a, b, c, d| Extent2d::from_bounds(a, b, c, d).unwrap();
        let built = || {
            let kept = n.kept_hulls().unwrap();
            kept.patches.iter().filter(|p| p.get().is_some()).count()
        };
        let p = n.kept_patch_holding(&uv(0.6, 0.1, 0.9, 0.4)).unwrap();
        assert_eq!((p.lo, p.hi), (Point2::new(0.5, 0.0), Point2::new(1.0, 0.5)));
        assert!(n.kept_patch_holding(&uv(0.4, 0.1, 0.9, 0.4)).is_none());
        assert_eq!(built(), 1);
    }

    /// An index is built once for a key and read again after others (row PF4799); past
    /// [`INDEX_CAP`] keys the oldest goes and is built again when asked; a clone of the hulls
    /// keeps none of them.
    #[test]
    fn an_index_is_built_once_a_key_and_the_oldest_goes_past_the_cap() {
        let hulls = four().hulls().unwrap();
        let mut built = 0_u32;
        let ask = |k: u64, built: &mut u32| {
            hulls.index([k, 0, 0, 0, 0], || {
                *built += 1;
                k
            })
        };
        let first = ask(0, &mut built);
        assert_eq!((*first, built), (0, 1));
        assert_eq!(*ask(1, &mut built), 1);
        assert!(Arc::ptr_eq(&first, &ask(0, &mut built)));
        assert_eq!(built, 2);
        for k in 2..=INDEX_CAP as u64 {
            ask(k, &mut built);
        }
        assert_eq!(built, INDEX_CAP as u32 + 1);
        // key 0 went to make room for the last; key 1 is still kept
        assert_eq!(*ask(1, &mut built), 1);
        assert_eq!(built, INDEX_CAP as u32 + 1);
        assert_eq!(*ask(0, &mut built), 0);
        assert_eq!(built, INDEX_CAP as u32 + 2);
        let copy = (*hulls).clone();
        let again = copy.index([1, 0, 0, 0, 0], || 7_u64);
        assert_eq!(*again, 7);
    }

    /// A hull's box is its control points' box, taken when it is made (row PF4799).
    #[test]
    fn a_hull_keeps_its_control_points_box() {
        let hulls = four().hulls().unwrap();
        let mut seen = 0;
        while let Some(h) = hulls.get(seen) {
            assert_eq!(h.bbox(), points_box(h.points()));
            assert!(h.bbox().is_some());
            seen += 1;
        }
        assert_eq!(seen, 4);
    }
}
