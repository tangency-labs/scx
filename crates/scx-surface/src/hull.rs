// Written for solidcorex. Apache-2.0.
//! Certified convex-hull ranges of a surface's Bézier pieces (research 73 §20): a NURBS
//! surface's own ([`NurbsSurface::hulls`], built once and kept on the surface, SD48) and a
//! procedural surface's net's, each control point widened by how far the surface lies from
//! its net ([`Procedural::net_pad`](crate::Procedural::net_pad): 0 for a blend, which is its net).
//!
//! The hulls themselves ([`Hull`], [`Hulls`]) and the certified Bézier extraction they read
//! ([`scx_nurbs_surface::bezier`]) live with the NURBS surface, which keeps them.

use std::sync::Arc;

use scx_num::extent2d::Extent2d;

use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::bezier::patches_over;
pub use scx_nurbs_surface::hull::{Hull, Hulls};

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::nurbs_invert::{Hb, Patch, halved_at, off_half, patches, split_at};

use crate::surface::Surface;

impl Surface {
    /// The certified hulls of a NURBS surface's Bézier patches ([`Hulls`]), kept on the
    /// surface and shared by every later call ([`NurbsSurface::hulls`]), and of a procedural
    /// surface's net's, each control point widened by its pad from the net
    /// ([`Procedural::net_pad`](crate::Procedural::net_pad)) so they hold the
    /// definition over the net's box (built at each call); `None` for the analytic kinds
    /// (their rational images round their data, so their ranges come from their own
    /// formulas), or where a weight of the extraction is not provably positive or a value is
    /// not finite, or the net's pad is an estimate and no bound.
    #[must_use]
    pub fn hulls(&self) -> Option<Arc<Hulls>> {
        match self {
            Self::Nurbs(n) => n.hulls(),
            Self::Procedural(_) => {
                let (net, pad) = net_of(self)?;
                Hulls::of_net(net, pad).map(Arc::new)
            }
            _ => None,
        }
    }
}

impl Surface {
    /// The Bézier patches of a NURBS surface's knot spans, or of a procedural surface's
    /// net's with its pad from the net carried; `None` for the analytic kinds.
    #[must_use]
    pub fn bezier_patches(&self) -> Option<Vec<BezierPatch>> {
        let (n, pad) = net_of(self)?;
        Some(
            patches(n)
                .into_iter()
                .map(|patch| BezierPatch { patch, pad })
                .collect(),
        )
    }
}

impl Surface {
    /// [`Surface::hulls`] of the knot-span rectangles that meet `uv` (closed) only, for a
    /// caller that reads the surface over `uv` alone (the general intersector over one ask's
    /// boxes, SD47). Each hull is bit for bit the one [`Surface::hulls`] gives for its span: a
    /// NURBS surface's are copied from its kept hulls ([`NurbsSurface::hulls_over`]), a
    /// procedural surface's net's are blossomed over those spans alone
    /// ([`Hulls::of_net_over`]). [`Hulls::containing`] finds a rectangle inside `uv` as there;
    /// one past it is not found. `None` for the analytic kinds, where no span meets `uv` (a
    /// box on another copy of a closed net, which `hulls` finds no rectangle for either), or
    /// where a patch meeting `uv` has none.
    #[must_use]
    pub fn hulls_over(&self, uv: &Extent2d) -> Option<Hulls> {
        match self {
            Self::Nurbs(n) => n.hulls_over(uv),
            Self::Procedural(_) => {
                let (net, pad) = net_of(self)?;
                Hulls::of_net_over(net, uv, pad)
            }
            _ => None,
        }
    }

    /// [`Surface::bezier_patches`] of the knot-span rectangles that meet `uv` only, in the
    /// order of [`Surface::hulls_over`]'s cells (an index into one is the same patch's in the
    /// other), each the same bits as there.
    #[must_use]
    pub fn bezier_patches_over(&self, uv: &Extent2d) -> Option<Vec<BezierPatch>> {
        let (n, pad) = net_of(self)?;
        let (_, _, patches) = patches_over(n, uv)?;
        Some(
            patches
                .into_iter()
                .map(|patch| BezierPatch { patch, pad })
                .collect(),
        )
    }
}

impl Surface {
    /// The one patch of [`Surface::bezier_patches`] whose knot-span rectangle holds `uv`, the
    /// same bits as there, made alone and kept with the net
    /// ([`NurbsSurface::kept_patch_holding`]): for a caller that reads a few patches of a net of
    /// thousands. `None` for the analytic kinds and where no one rectangle holds `uv`.
    #[must_use]
    pub fn bezier_patch_holding(&self, uv: &Extent2d) -> Option<BezierPatch> {
        let (n, pad) = net_of(self)?;
        let patch = Patch::clone(&*n.kept_patch_holding(uv)?);
        Some(BezierPatch { patch, pad })
    }
}

impl Surface {
    /// An interval holding the distance from the axis through `o` across which `x` and `y`
    /// are a unit basis (`hypot((S - o) . x, (S - o) . y)`, `x` and `y` as given) of every
    /// point of a NURBS or procedural surface over `uv` (a face's uv box, which holds the
    /// face): the union over its Bézier patches clipped to `uv` of each patch's certified
    /// range ([`BezierPatch::radius_range`]), exact to rounding on a rational arc about the
    /// axis (PF1846; the pin's `face_nurbs_radial_bounds` reads each piece's box, which
    /// reaches an arc's control apex). `None` for the analytic kinds, where no patch meets
    /// `uv`, or where a patch's range is not certified.
    #[must_use]
    pub fn radius_range(&self, uv: &Extent2d, o: Point3, x: Vec3, y: Vec3) -> Option<Ivl> {
        let mut out: Option<Ivl> = None;
        for b in self.bezier_patches_over(uv)? {
            let r = b.clipped(uv).unwrap_or(b).radius_range(o, x, y)?;
            out = Some(out.map_or(r, |a| a.hull(r)));
        }
        out
    }
}

impl BezierPatch {
    /// An interval holding the distance of every point of the patch from the axis through
    /// `o` across which `x` and `y` are a unit basis (taken as given): the square root of
    /// [`Patch::radial_sq_range`](scx_nurbs_surface::bezier::Patch::radial_sq_range), widened
    /// by the pad. `None` where that range is not certified.
    #[must_use]
    pub fn radius_range(&self, o: Point3, x: Vec3, y: Vec3) -> Option<Ivl> {
        let r = self.patch.radial_sq_range(o, x, y)?.sqrt();
        let out = if self.pad > 0.0 {
            Ivl::checked((r.lo - self.pad).max(0.0), r.hi + self.pad)
        } else {
            r
        };
        out.is_finite().then_some(out)
    }
}

/// A NURBS surface's net with no pad, a procedural surface's with its pad; `None` for the
/// analytic kinds, and for a net whose pad is an estimate and no bound
/// ([`Procedural::pad_is_estimate`](crate::Procedural::pad_is_estimate), row PF7071): everything
/// here is certified, whatever mode the surface was made in, and such a net certifies nothing.
fn net_of(s: &Surface) -> Option<(&NurbsSurface<3>, f64)> {
    match s {
        Surface::Nurbs(n) => Some((&**n, 0.0)),
        Surface::Procedural(p) if !p.pad_is_estimate() => Some((p.net(), p.net_pad())),
        _ => None,
    }
}

/// One Bézier patch of a NURBS or procedural surface that can be split further: its hull
/// stays certified at every split (de Casteljau with the error bounds carried), so a search
/// can narrow a range over the surface by subdivision.
#[derive(Clone, Debug)]
pub struct BezierPatch {
    patch: Patch,
    pad: f64,
}

impl BezierPatch {
    /// The uv rectangle the patch covers.
    #[must_use]
    pub fn uv(&self) -> Option<Extent2d> {
        let p = &self.patch;
        Extent2d::from_bounds(p.lo.x, p.lo.y, p.hi.x, p.hi.y)
    }

    /// The patch's certified hull; `None` where a weight is not provably positive or a value
    /// is not finite.
    #[must_use]
    pub fn hull(&self) -> Option<Hull> {
        Hull::of(&self.patch, self.pad)
    }

    /// The two halves of the patch, split at the middle of its `u` range (`along_u`) or of
    /// its `v` range as computed: each half's hull holds the surface over the half's own `uv`.
    #[must_use]
    pub fn halves(&self, along_u: bool) -> (Self, Self) {
        let p = &self.patch;
        let off = if along_u {
            off_half(p.lo.x, p.hi.x)
        } else {
            off_half(p.lo.y, p.hi.y)
        };
        let (a, b) = halved_at(&p.net, p.degrees, along_u, off);
        let m = if along_u {
            Point2::new(0.5 * (p.lo.x + p.hi.x), p.hi.y)
        } else {
            Point2::new(p.hi.x, 0.5 * (p.lo.y + p.hi.y))
        };
        let n = if along_u {
            Point2::new(m.x, p.lo.y)
        } else {
            Point2::new(p.lo.x, m.y)
        };
        (self.part(p.lo, m, a), self.part(n, p.hi, b))
    }

    /// The part of the patch over its rectangle's overlap with `uv`, the rounding of the cuts
    /// in its bounds ([`split_at`]): its hull holds the surface over the exact overlap. `None`
    /// where they do not overlap in a rectangle of positive size.
    #[must_use]
    pub fn clipped(&self, uv: &Extent2d) -> Option<Self> {
        let mut out = self.clone();
        for along_u in [true, false] {
            let pick = |q: Point2| if along_u { q.x } else { q.y };
            let (lo, hi) = (pick(uv.min()), pick(uv.max()));
            let (a, b) = (pick(out.patch.lo), pick(out.patch.hi));
            let (lo, hi) = (lo.max(a), hi.min(b));
            (lo < hi).then_some(())?;
            if lo > a {
                out = out.cut(along_u, lo).1;
            }
            let a = pick(out.patch.lo);
            if hi < pick(out.patch.hi) && hi > a {
                out = out.cut(along_u, hi).0;
            }
        }
        Some(out)
    }

    /// The patch's two parts either side of the parameter `t` inside its `u` range
    /// (`along_u`) or `v` range.
    fn cut(&self, along_u: bool, t: f64) -> (Self, Self) {
        let p = &self.patch;
        let (a, b, lower_hi, upper_lo) = if along_u {
            (
                p.lo.x,
                p.hi.x,
                Point2::new(t, p.hi.y),
                Point2::new(t, p.lo.y),
            )
        } else {
            (
                p.lo.y,
                p.hi.y,
                Point2::new(p.hi.x, t),
                Point2::new(p.lo.x, t),
            )
        };
        let (x, y) = split_at(&p.net, p.degrees, along_u, t, (a, b));
        (self.part(p.lo, lower_hi, x), self.part(upper_lo, p.hi, y))
    }

    /// The patch itself, its pad left behind.
    pub(crate) fn into_patch(self) -> Patch {
        self.patch
    }

    fn part(&self, lo: Point2, hi: Point2, net: Vec<Hb>) -> Self {
        Self {
            patch: Patch {
                lo,
                hi,
                degrees: self.patch.degrees,
                net,
            },
            pad: self.pad,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.3, -0.2, 0.9),
            Vec3::new(1.0, 0.1, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"))
    }

    fn whole() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("box"))
    }

    fn torus_nurbs() -> Surface {
        let t = Torus::new(
            frame(),
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap_or_else(|e| panic!("{e}"));
        Surface::Nurbs(Arc::new(
            t.to_nurbs(&whole()).unwrap_or_else(|e| panic!("{e}")),
        ))
    }

    const DIRS: [[f64; 3]; 4] = [
        [1.0, 0.0, 0.0],
        [0.3, -0.5, 0.8],
        [-2.0, 0.25, 0.1],
        [0.0, 0.0, -1.0],
    ];

    /// Every dense sample of every patch lies in its hull's range along each direction and in
    /// its box; the rectangles are found by `containing`.
    #[test]
    fn hulls_hold_dense_samples() {
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        let ns: Surface = Surface::Nurbs(Arc::new(
            sphere.to_nurbs(&whole()).unwrap_or_else(|e| panic!("{e}")),
        ));
        for s in [torus_nurbs(), ns] {
            let hulls = s.hulls().unwrap_or_else(|| panic!("hulls"));
            let n = 24;
            let mut seen = 0;
            for k in 0.. {
                let Some(h) = hulls.get(k) else { break };
                seen += 1;
                let (lo, hi) = (h.uv().min(), h.uv().max());
                let (found, again) = hulls.containing(&h.uv()).unwrap_or_else(|| panic!("find"));
                assert_eq!(found, k);
                assert_eq!(again.uv(), h.uv());
                let bb = h.bbox().unwrap_or_else(|| panic!("bbox"));
                for i in 0..=n {
                    for j in 0..=n {
                        let t = |a: f64, b: f64, m: usize| a + (b - a) * (m as f64 / n as f64);
                        let p = s.point(Point2::new(t(lo.x, hi.x, i), t(lo.y, hi.y, j)));
                        assert!(
                            bb.expanded(1e-12).unwrap_or(bb).contains_point(p, 0.0),
                            "{p:?} outside {bb:?}"
                        );
                        for d in DIRS {
                            let d = Vec3::new(d[0], d[1], d[2]);
                            let r = h.range_along(d);
                            let x = d.x * p.x + d.y * p.y + d.z * p.z;
                            assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{x} outside {r:?}");
                        }
                    }
                }
            }
            assert!(seen > 1);
        }
    }

    /// A bilinear patch is its own control hull: the range along a direction is exactly the
    /// range of its four corners (to rounding), and a rectangle is found by any inner part.
    #[test]
    fn a_bilinear_patch_has_its_exact_range() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let corners = [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.25],
            [1.0, 0.0, -0.5],
            [1.0, 1.0, 0.1],
        ];
        let pts = Net::new(2, 2, corners.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k.clone(), k, pts, None).unwrap_or_else(|e| panic!("{e}")),
        ));
        let hulls = s.hulls().unwrap_or_else(|| panic!("hulls"));
        let inner = Extent2d::from_bounds(0.25, 0.25, 0.5, 0.75).unwrap_or_else(|| panic!("box"));
        let (_, h) = hulls.containing(&inner).unwrap_or_else(|| panic!("find"));
        for d in DIRS {
            let r = h.range_along(Vec3::new(d[0], d[1], d[2]));
            let dots: Vec<f64> = corners
                .iter()
                .map(|c| d[0] * c[0] + d[1] * c[1] + d[2] * c[2])
                .collect();
            let (lo, hi) = (
                dots.iter().copied().fold(f64::INFINITY, f64::min),
                dots.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            );
            assert!(r.lo <= lo && hi <= r.hi, "{r:?} must hold [{lo}, {hi}]");
            assert!(
                lo - r.lo <= 1e-14 && r.hi - hi <= 1e-14,
                "{r:?} tight to [{lo}, {hi}]"
            );
        }
        // Outside the rectangles nothing is found.
        let past = Extent2d::from_bounds(0.5, 0.5, 1.5, 0.75).unwrap_or_else(|| panic!("box"));
        assert!(hulls.containing(&past).is_none());
        // The axis of a planar quadrilateral net is its normal.
        let a = h.axis().unwrap_or_else(|| panic!("axis"));
        assert!((a.length() - 1.0).abs() < 1e-12);
    }

    /// Only a NURBS surface has hulls: the other kinds' rational images round their data.
    #[test]
    fn analytic_kinds_have_none() {
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(Surface::from(sphere).hulls().is_none());
    }

    /// The same bits on every call.
    #[test]
    fn hulls_are_deterministic() {
        let s = torus_nurbs();
        let (a, b) = (
            s.hulls().unwrap_or_else(|| panic!("a")),
            s.hulls().unwrap_or_else(|| panic!("b")),
        );
        for k in 0.. {
            let (Some(x), Some(y)) = (a.get(k), b.get(k)) else {
                break;
            };
            let d = Vec3::new(0.3, -0.5, 0.8);
            assert_eq!(x.range_along(d), y.range_along(d));
            assert_eq!(x.axis(), y.axis());
        }
    }

    /// A rational biquadratic over 6 x 5 spans of unequal length.
    fn many_spans() -> Surface {
        let ku = KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 0.5, 1.25, 2.0, 2.25, 3.5, 4.0, 4.0, 4.0],
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.5, 3.0, 3.25, 4.0, 4.0, 4.0])
            .unwrap_or_else(|e| panic!("{e}"));
        let (rows, cols) = (8, 7);
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (i as f64, j as f64);
                pts.push([x, y, 0.1 * x * x - 0.05 * x * y + 0.2 * y]);
                ws.push(1.0 + 0.25 * ((i + 2 * j) % 3) as f64);
            }
        }
        let net = Net::new(rows, cols, pts).unwrap_or_else(|e| panic!("{e}"));
        let w = Net::new(rows, cols, ws).unwrap_or_else(|e| panic!("{e}"));
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, net, Some(w)).unwrap_or_else(|e| panic!("{e}")),
        ))
    }

    /// The sheet `x = k (t - at)` over `lo..hi` in `u` (`along_u`) or in `v`, the other
    /// parameter `y` from 0 to 1: a line of degree `d` whose control points are exact.
    fn slope(along_u: bool, d: usize, (lo, hi): (f64, f64), at: f64, k: f64) -> Surface {
        let ends = |d: usize, lo: f64, hi: f64| {
            let knots = [vec![lo; d + 1], vec![hi; d + 1]].concat();
            KnotVector::new(d, knots).unwrap_or_else(|e| panic!("{e}"))
        };
        let x = |i: usize| k * ((lo - at) + (hi - lo) * i as f64 / d as f64);
        let (line, across) = (ends(d, lo, hi), ends(1, 0.0, 1.0));
        let (rows, cols) = if along_u { (d + 1, 2) } else { (2, d + 1) };
        let pts = (0..rows)
            .flat_map(|i| (0..cols).map(move |j| if along_u { (i, j) } else { (j, i) }))
            .map(|(i, j)| [x(i), j as f64, 0.0])
            .collect();
        let net = Net::new(rows, cols, pts).unwrap_or_else(|e| panic!("{e}"));
        let (u, v) = if along_u {
            (line, across)
        } else {
            (across, line)
        };
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(u, v, net, None).unwrap_or_else(|e| panic!("{e}")),
        ))
    }

    /// Row PF8274: a patch cut at a parameter near its end holds the surface at the cut. The
    /// sheet `x = 2^20 (t - at)` over `0..3` is at the origin at `t = at`, so its distance from
    /// there is nought over either part cut at `at`. The share `at / 3` is rounded, and its
    /// error, not charged, was more than the bound of a point made from the near end.
    #[test]
    fn a_patch_cut_near_its_end_holds_the_surface_at_the_cut() {
        let k = 1_048_576.0;
        for along_u in [true, false] {
            for d in [1, 3] {
                for short in std::iter::successors(Some(0.25), |x| Some(0.5 * x)).take(28) {
                    for at in [short, 3.0 - short] {
                        let s = slope(along_u, d, (0.0, 3.0), at, k);
                        for (a, b) in [(0.0, at), (at, 3.0)] {
                            let uv = if along_u {
                                Extent2d::from_bounds(a, 0.0, b, 1.0)
                            } else {
                                Extent2d::from_bounds(0.0, a, 1.0, b)
                            }
                            .unwrap_or_else(|| panic!("box"));
                            let floor =
                                s.distance_floor(Point3::new(0.0, 0.0, 0.0), Some(&uv), 0.0);
                            assert_eq!(floor, Some(0.0), "{along_u} {d} {at} {a}..{b}");
                        }
                    }
                }
            }
        }
    }

    /// `2^n`, for an `n` of a normal number.
    fn two_to(n: i64) -> f64 {
        f64::from_bits(u64::try_from(1023 + n).unwrap_or_else(|e| panic!("{e}")) << 52)
    }

    /// The sheet of weights `w` at its two rows, `x` from 0 to 1 over `lo..hi` in `u`
    /// (`along_u`) or in `v`, cut at `at`: the ranges of `x` over the two parts' hulls.
    fn cut_ranges(
        along_u: bool,
        (lo, hi): (f64, f64),
        w: [f64; 2],
        at: f64,
    ) -> [Option<(f64, f64)>; 2] {
        let line = KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap_or_else(|e| panic!("{e}"));
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let rows = [(0, 0), (0, 1), (1, 0), (1, 1)];
        let of = |(i, j): (usize, usize)| if along_u { (i, j) } else { (j, i) };
        let pts = rows
            .map(of)
            .map(|(i, j)| [i as f64, j as f64, 0.0])
            .to_vec();
        let ws = rows.map(of).map(|(i, _)| w[i]).to_vec();
        let net = Net::new(2, 2, pts).unwrap_or_else(|e| panic!("{e}"));
        let ws = Net::new(2, 2, ws).unwrap_or_else(|e| panic!("{e}"));
        let (u, v) = if along_u {
            (line, across)
        } else {
            (across, line)
        };
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(u, v, net, Some(ws)).unwrap_or_else(|e| panic!("{e}")),
        ));
        let patches = s.bezier_patches().unwrap_or_else(|| panic!("patches"));
        assert_eq!(patches.len(), 1);
        [(lo, at), (at, hi)].map(|(a, b)| {
            let uv = if along_u {
                Extent2d::from_bounds(a, 0.0, b, 1.0)
            } else {
                Extent2d::from_bounds(0.0, a, 1.0, b)
            }
            .unwrap_or_else(|| panic!("box"));
            let part = patches[0].clipped(&uv).unwrap_or_else(|| panic!("part"));
            let x = part.hull()?.range_along(Vec3::new(1.0, 0.0, 0.0));
            Some((x.lo, x.hi))
        })
    }

    /// t2 1264T: over `0..2^1000`, weights `2^-540` and `2^536`, the share of a cut at `2^-76`
    /// is `2^-1076`, no number, and the two rows weigh the same there: `x` is 1/2. A hull of
    /// either part holds that or is not given. The same with the ends exchanged.
    #[test]
    fn a_cut_whose_share_is_no_number_certifies_nothing_false() {
        let (far, near) = (two_to(1000), two_to(-76));
        let (light, heavy) = (two_to(-540), two_to(536));
        for along_u in [true, false] {
            for (ends, w, at) in [
                ((0.0, far), [light, heavy], near),
                ((-far, 0.0), [heavy, light], -near),
            ] {
                for part in cut_ranges(along_u, ends, w, at) {
                    let holds = part.is_none_or(|(lo, hi)| lo <= 0.5 && 0.5 <= hi);
                    assert!(holds, "{along_u} {at:e}: {part:?}");
                }
            }
        }
    }

    /// t2 1264T: a range longer than the largest number is cut as any other. Over
    /// `-2^1023..2^1023` with like weights `x` at 0 is 1/2, and at `-+2^1022` 1/4 and 3/4.
    #[test]
    fn a_range_longer_than_the_largest_number_is_cut_where_asked() {
        let end = two_to(1023);
        for along_u in [true, false] {
            for (at, x) in [(0.0, 0.5), (-0.5 * end, 0.25), (0.5 * end, 0.75)] {
                let [low, high] = cut_ranges(along_u, (-end, end), [1.0, 1.0], at)
                    .map(|r| r.unwrap_or_else(|| panic!("{along_u} {at:e}: no hull")));
                assert!(
                    low.0 <= 0.0 && x <= low.1 && low.1 < x + 1e-12,
                    "{at:e}: {low:?}"
                );
                assert!(
                    x - 1e-12 < high.0 && high.0 <= x && 1.0 <= high.1,
                    "{at:e}: {high:?}"
                );
            }
        }
    }

    /// A half's hull holds the surface over the half's own `uv`, where the middle of the range
    /// is rounded too: over three steps of the numbers there the middle is a sixth of the
    /// range off.
    #[test]
    fn a_half_holds_the_surface_over_its_own_box() {
        let step = 1.0 / 4_294_967_296.0;
        let lo = 1_048_576.0;
        let hi = lo + 3.0 * step;
        let at = 0.5 * (lo + hi);
        for along_u in [true, false] {
            let s = slope(along_u, 1, (lo, hi), at, 1.0 / step);
            let patches = s.bezier_patches().unwrap_or_else(|| panic!("patches"));
            assert_eq!(patches.len(), 1);
            for patch in &patches {
                let (a, b) = patch.halves(along_u);
                for half in [a, b] {
                    let uv = half.uv().unwrap_or_else(|| panic!("uv"));
                    let hull = half.hull().unwrap_or_else(|| panic!("hull"));
                    let x = hull.range_along(Vec3::new(1.0, 0.0, 0.0));
                    let pick = |q: Point2| if along_u { q.x } else { q.y };
                    for t in [pick(uv.min()), pick(uv.max())] {
                        let truth = (t - at) / step;
                        assert!(x.lo <= truth && truth <= x.hi, "{along_u} {t}: {x:?}");
                    }
                }
            }
        }
    }

    fn hull_bits(h: &Hull) -> Vec<u64> {
        h.points()
            .iter()
            .flatten()
            .flat_map(|c| [c.lo.to_bits(), c.hi.to_bits()])
            .collect()
    }

    /// Over a box, the hulls and patches of the spans meeting it are the whole surface's
    /// there, bit for bit, in one order; a rectangle in the box is found, one past it is not,
    /// and a box past the domain has none (SD47).
    #[test]
    fn hulls_over_a_box_are_the_whole_surfaces_there() {
        let s = many_spans();
        let all = s.hulls().unwrap_or_else(|| panic!("hulls"));
        let bx = Extent2d::from_bounds(0.75, 1.2, 2.1, 3.1).unwrap_or_else(|| panic!("box"));
        let some = s.hulls_over(&bx).unwrap_or_else(|| panic!("hulls over"));
        let patches = s
            .bezier_patches_over(&bx)
            .unwrap_or_else(|| panic!("patches"));
        let mut seen = 0;
        for k in 0.. {
            let Some(h) = some.get(k) else { break };
            seen += 1;
            let (_, whole) = all.containing(&h.uv()).unwrap_or_else(|| panic!("in all"));
            assert_eq!(whole.uv(), h.uv());
            assert_eq!(hull_bits(whole), hull_bits(h));
            assert_eq!(whole.axis(), h.axis());
            let (again, _) = some
                .containing(&h.uv())
                .unwrap_or_else(|| panic!("in some"));
            assert_eq!(again, k);
            let p = patches.get(k).unwrap_or_else(|| panic!("patch {k}"));
            assert_eq!(p.uv(), Some(h.uv()));
            let ph = p.hull().unwrap_or_else(|| panic!("patch hull"));
            assert_eq!(hull_bits(&ph), hull_bits(h));
            let alone = s
                .bezier_patch_holding(&h.uv())
                .unwrap_or_else(|| panic!("patch alone"));
            assert_eq!(alone.uv(), Some(h.uv()));
            let ah = alone.hull().unwrap_or_else(|| panic!("hull alone"));
            assert_eq!(hull_bits(&ah), hull_bits(h));
        }
        // u spans [0.5, 1.25], [1.25, 2], [2, 2.25]; v spans [1, 1.5], [1.5, 3], [3, 3.25].
        assert_eq!((seen, patches.len()), (9, 9));
        let inside = Extent2d::from_bounds(0.8, 1.6, 1.2, 2.9).unwrap_or_else(|| panic!("in"));
        assert!(some.containing(&inside).is_some());
        let past = Extent2d::from_bounds(2.5, 1.6, 3.0, 2.9).unwrap_or_else(|| panic!("past"));
        assert!(all.containing(&past).is_some());
        assert!(some.containing(&past).is_none());
        let off = Extent2d::from_bounds(5.0, 5.0, 6.0, 6.0).unwrap_or_else(|| panic!("off"));
        assert!(s.hulls_over(&off).is_none());
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(Surface::from(sphere).hulls_over(&bx).is_none());
    }

    /// A NURBS surface's hulls are built once and kept (SD48): every call, and every call on a
    /// clone, gives the same hulls; a surface equal to it but built apart has its own, with
    /// the same bits.
    #[test]
    fn hulls_are_kept_and_shared_by_clones() {
        let s = torus_nurbs();
        let a = s.hulls().unwrap_or_else(|| panic!("a"));
        assert!(Arc::ptr_eq(
            &a,
            &s.hulls().unwrap_or_else(|| panic!("again"))
        ));
        let copy = s.clone();
        assert!(Arc::ptr_eq(
            &a,
            &copy.hulls().unwrap_or_else(|| panic!("clone"))
        ));
        let apart = torus_nurbs();
        let b = apart.hulls().unwrap_or_else(|| panic!("apart"));
        assert!(!Arc::ptr_eq(&a, &b));
        let mut seen = 0;
        for k in 0.. {
            let (Some(x), Some(y)) = (a.get(k), b.get(k)) else {
                assert!(a.get(k).is_none() && b.get(k).is_none());
                break;
            };
            seen += 1;
            assert_eq!(x.uv(), y.uv());
            assert_eq!(hull_bits(x), hull_bits(y));
        }
        assert!(seen > 1, "{seen}");
    }

    /// Over a box, the hulls copied from a NURBS surface's kept hulls are bit for bit the
    /// ones blossomed over the box's spans alone (SD47's route, which a procedural surface's
    /// net still takes), on the same grid; and asking over a box first keeps the whole hulls
    /// for later calls.
    #[test]
    fn hulls_over_from_the_kept_hulls_are_the_blossomed_ones() {
        let s = many_spans();
        let Surface::Nurbs(n) = &s else {
            panic!("nurbs")
        };
        for (lo, hi) in [
            ((0.75, 1.2), (2.1, 3.1)),
            ((0.0, 0.0), (4.0, 4.0)),
            ((1.25, 1.5), (1.25, 1.5)),
            ((3.9, 0.1), (5.0, 0.2)),
        ] {
            let bx = Extent2d::from_bounds(lo.0, lo.1, hi.0, hi.1).unwrap_or_else(|| panic!("box"));
            let kept = s.hulls_over(&bx).unwrap_or_else(|| panic!("kept {bx:?}"));
            let fresh = Hulls::of_net_over(n, &bx, 0.0).unwrap_or_else(|| panic!("fresh"));
            let mut seen = 0;
            for k in 0.. {
                let (Some(x), Some(y)) = (kept.get(k), fresh.get(k)) else {
                    assert!(kept.get(k).is_none() && fresh.get(k).is_none());
                    break;
                };
                seen += 1;
                assert_eq!(x.uv(), y.uv());
                assert_eq!(hull_bits(x), hull_bits(y));
                assert_eq!(x.axis(), y.axis());
                let (j, _) = kept.containing(&x.uv()).unwrap_or_else(|| panic!("found"));
                assert_eq!(j, k);
            }
            assert!(seen > 0);
        }
        let all = s.hulls().unwrap_or_else(|| panic!("whole"));
        let whole = Hulls::of_net(n, 0.0).unwrap_or_else(|| panic!("of net"));
        for k in 0.. {
            let (Some(x), Some(y)) = (all.get(k), whole.get(k)) else {
                assert!(all.get(k).is_none() && whole.get(k).is_none());
                break;
            };
            assert_eq!(hull_bits(x), hull_bits(y));
        }
        let off = Extent2d::from_bounds(5.0, 5.0, 6.0, 6.0).unwrap_or_else(|| panic!("off"));
        assert!(s.hulls_over(&off).is_none());
    }
}
