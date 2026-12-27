// Written for solidcorex. Apache-2.0.
//! The leaves of the pin's surface tree (`SmSurface::CacheMakeOrValidate`,
//! `SurfaceCache::subdivide_to_tolerances`), which its curve-surface search pairs with the
//! leaves of its curve tree: each patch halved until it is nearly flat (row PF8448). A rule of
//! effort, not of proof: a leaf is where a local solve starts.
//!
//! - **How flat** (`cache_tolerances`): the control points within a 40th of the surface's size
//!   across the patch's own plane, and their polygons turning at most 20 degrees; a 15th and 40
//!   degrees on a surface of degree at most 2 both ways.
//! - **Which way it is halved** (`test_against_tolerances`): the direction whose polygons stand
//!   off their chords more, or, where only the patch's diagonals do, the longer; once the height
//!   is met, the direction that turns more. A side is not halved below a thousandth of the
//!   surface's, the other instead while it is more than a hundredth.

use std::sync::{Arc, OnceLock};

use scx_algo::pseudo_box::{BoxBasis, PseudoBox};
use scx_num::budget::Stop;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::constants::ConstantsRequest;
use scx_nurbs_surface::hull::Hulls;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::Halt;

/// The smallest side of a leaf, as a part of the surface's (`min_side_length_ratio_uv`).
const LEAST_SIDE: f64 = 0.001;

/// The part of the surface's side above which a leaf's other side is halved in its place.
const OTHER_SIDE: f64 = 0.01;

/// The key the leaves are kept under ([`Hulls::index`]): no search's, whose words are finite.
const KEY: [u64; 5] = [u64::MAX; 5];

/// A leaf: its uv box, the box of its control points along the axes, and the one along its own
/// plane (`BezierPatch::pseudo_box`), `None` where they have none.
#[derive(Debug, Clone, Copy)]
pub(super) struct Leaf {
    pub(super) uv: Extent2d,
    pub(super) bbox: Extent3d,
    pub(super) turned: Option<PseudoBox>,
}

/// The leaves of each patch of a surface, made on the first ask for the patch.
pub(super) struct Leaves {
    /// The most a leaf's control points stand across its plane, and its polygons turn.
    height: f64,
    turn_deg: f64,
    patches: Vec<OnceLock<Vec<Leaf>>>,
}

impl Leaves {
    /// The leaves of `n`, kept with its `hulls` as the pin keeps one tree a surface.
    pub(super) fn of(n: &NurbsSurface<3>, hulls: &Hulls) -> Arc<Self> {
        hulls.index(KEY, || {
            let d = n.domain();
            let at = |x: f64, y: f64| {
                let uv = d.evaluate(x, y).to_array();
                Some(Point3::from(n.point(uv, [Approach::Above; 2]).ok()?))
            };
            // the pin's idea of the surface's size: half the sum of four spreads from its middle
            let size = at(0.5, 0.5).map_or(0.0, |mid| {
                [(0.0, 0.0), (1.0, 1.0), (0.9, 0.1), (0.1, 0.9)]
                    .into_iter()
                    .filter_map(|(x, y)| Some((at(x, y)? - mid).length()))
                    .sum::<f64>()
                    / 2.0
            });
            let low = n.degree(ParamAxis::U) <= 2 && n.degree(ParamAxis::V) <= 2;
            let (part, turn_deg) = if low { (15.0, 40.0) } else { (40.0, 20.0) };
            let mut patches = Vec::new();
            while hulls.get(patches.len()).is_some() {
                patches.push(OnceLock::new());
            }
            Self {
                height: size / part,
                turn_deg,
                patches,
            }
        })
    }

    /// The leaves of patch `k` of `n`, whose hull is `hulls`' `k`-th. `None` where the patch has
    /// no box. A patch whose net cannot be cut out is one leaf, in its hull's box. A stopped call
    /// keeps nothing. (The pieces made are charged to no budget: what a search is charged must
    /// not depend on whether another made them before it.)
    pub(super) fn patch(
        &self,
        n: &NurbsSurface<3>,
        hulls: &Hulls,
        k: usize,
        stop: &Stop,
    ) -> Result<Option<&[Leaf]>, Halt> {
        let Some(kept) = self.patches.get(k) else {
            return Ok(None);
        };
        if let Some(leaves) = kept.get() {
            return Ok(Some(leaves));
        }
        let Some((uv, bbox)) = hulls.get(k).and_then(|h| Some((h.uv(), h.bbox()?))) else {
            return Ok(None);
        };
        let made = self.cut(n.restrict(&uv).ok(), n.domain(), (uv, bbox), stop)?;
        // (another thread's, made meanwhile, are the same)
        Ok(Some(kept.get_or_init(|| made)))
    }

    /// The leaves of `patch`, a patch over `(uv, bbox)` of a surface over `whole`; `(uv, bbox)`
    /// itself where there is no patch. A piece whose own points have no box takes `bbox`.
    fn cut(
        &self,
        patch: Option<NurbsSurface<3>>,
        whole: Extent2d,
        (uv, bbox): (Extent2d, Extent3d),
        stop: &Stop,
    ) -> Result<Vec<Leaf>, Halt> {
        let Some(patch) = patch else {
            return Ok(vec![Leaf {
                uv,
                bbox,
                turned: None,
            }]);
        };
        let (mut out, mut todo) = (Vec::new(), vec![patch]);
        while let Some(s) = todo.pop() {
            stop.check().map_err(|_| Halt::Stopped)?;
            // the least side is of the whole surface's
            if let Some(axis) = self.halved(&s, whole) {
                let d = s.domain();
                let t = match axis {
                    ParamAxis::U => d.mid().x,
                    ParamAxis::V => d.mid().y,
                };
                if let Ok((below, above)) = s.split(axis, t) {
                    todo.extend([above, below]);
                    continue;
                }
            }
            out.push(Leaf {
                uv: s.domain(),
                bbox: Extent3d::hull(net_points(&s)).unwrap_or(bbox),
                turned: turned(&s),
            });
        }
        Ok(out)
    }

    /// The direction the piece `s` of a surface over `whole` is halved in; `None` for a leaf.
    fn halved(&self, s: &NurbsSurface<3>, whole: Extent2d) -> Option<ParamAxis> {
        let read = s.net_constants(EFF_ZERO, ConstantsRequest::ALL);
        let (cu, cv) = (read.u_chord_height?, read.v_chord_height?);
        let (au, av) = (read.u_angle_deg?, read.v_angle_deg?);
        let d = s.domain();
        let v = if self.height * self.height >= EFF_ZERO
            && turned(s)?.intervals()[2].length() > self.height
        {
            if cu <= self.height && cv <= self.height && read.uv_chord_height? > self.height {
                let m = s.jet::<1>(d.mid().to_array(), [Approach::Below; 2]).ok()?;
                let size = |i, k| {
                    let [x, y, z]: [f64; 3] = m.get(i, k)?;
                    Some(Vec3::new(x, y, z).length_squared())
                };
                size(1, 0)? * d.size().x < size(0, 1)? * d.size().y
            } else {
                cv > cu
            }
        } else if au > self.turn_deg || av > self.turn_deg {
            av > au
        } else {
            return None;
        };
        let (own, all) = (d.size(), whole.size());
        let thin = [own.x < all.x * LEAST_SIDE, own.y < all.y * LEAST_SIDE];
        let wide = [own.x > all.x * OTHER_SIDE, own.y > all.y * OTHER_SIDE];
        match (v, thin, wide) {
            (false, [true, _], [_, true]) | (true, [_, false], _) => Some(ParamAxis::V),
            (true, [_, true], [true, _]) | (false, [false, _], _) => Some(ParamAxis::U),
            _ => None,
        }
    }
}

/// The control points of `s`, u outer.
fn net_points(s: &NurbsSurface<3>) -> impl Iterator<Item = Point3> {
    s.points().points().iter().map(|&p| Point3::from(p))
}

/// The box of the control points of `s` along its plane, that of the sums of its net's opposite
/// sides, and across it, its third axis (the pin's pseudo box).
fn turned(s: &NurbsSurface<3>) -> Option<PseudoBox> {
    let points: Vec<Point3> = net_points(s).collect();
    let (rows, cols) = (s.points().nrows(), s.points().ncols());
    let corner = |i: usize, j: usize| points.get(i * cols + j).copied();
    let (p00, p10) = (corner(0, 0)?, corner(rows - 1, 0)?);
    let (p01, p11) = (corner(0, cols - 1)?, corner(rows - 1, cols - 1)?);
    let (x, y) = ((p00 - p10) + (p01 - p11), (p00 - p01) + (p10 - p11));
    let basis = if x.length_squared() > EFF_ZERO_SQ {
        let [x, y, z] = x.make_unit_ortho_vectors(Some(y)).ok()?;
        BoxBasis::new(*x, *y, *z)?
    } else {
        BoxBasis::AXES
    };
    PseudoBox::bounding(basis, points)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::FRAC_1_SQRT_2;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// One patch, `rows` control points round by 2 along; the middle row of three weighs
    /// `cos 45`.
    fn patch(rows: &[[f64; 2]]) -> NurbsSurface<3> {
        let bezier =
            |n: usize| KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap();
        let points = rows
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 6.0]])
            .collect();
        let weights = (rows.len() == 3).then(|| {
            let w = FRAC_1_SQRT_2;
            Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()
        });
        let net = Net::new(rows.len(), 2, points).unwrap();
        NurbsSurface::new(bezier(rows.len()), bezier(2), net, weights).unwrap()
    }

    fn leaves(n: &NurbsSurface<3>) -> Vec<Leaf> {
        let hulls = Hulls::of_net(n, 0.0).unwrap();
        let of = Leaves::of(n, &hulls);
        let got = of.patch(n, &hulls, 0, &Stop::new());
        got.ok().flatten().unwrap().to_vec()
    }

    /// Review 1269G: a patch whose net cannot be cut out is searched as one leaf in its hull's
    /// box, not left out.
    #[test]
    fn a_patch_that_cannot_be_cut_out_is_one_leaf() {
        let n = patch(&[[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]]);
        let hulls = Hulls::of_net(&n, 0.0).unwrap();
        let hull = hulls.get(0).unwrap();
        let own = (hull.uv(), hull.bbox().unwrap());
        let got = Leaves::of(&n, &hulls).cut(None, n.domain(), own, &Stop::new());
        let got = got.ok().unwrap();
        assert_eq!(got.len(), 1);
        assert_eq!((got[0].uv, got[0].bbox), own);
    }

    /// A stopped call ends inside the halving and keeps nothing: the next call has all leaves.
    #[test]
    fn a_stopped_call_keeps_no_leaves() {
        let n = patch(&[[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]]);
        let hulls = Hulls::of_net(&n, 0.0).unwrap();
        let (of, stop) = (Leaves::of(&n, &hulls), Stop::new());
        stop.set();
        let got = of.patch(&n, &hulls, 0, &stop);
        assert!(matches!(got, Err(Halt::Stopped)));
        let got = of.patch(&n, &hulls, 0, &Stop::new()).ok().flatten();
        assert_eq!(got.unwrap().len(), 4);
    }

    #[test]
    fn a_flat_patch_is_one_leaf() {
        let n = patch(&[[0.0, 0.0], [5.0, 0.0]]);
        let got = leaves(&n);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].uv, n.domain());
    }

    /// A quarter of a tube turns 90 degrees round and none along: halved twice round, to
    /// leaves of under 40 degrees, never along, and the leaves tile it in order.
    #[test]
    fn a_quarter_tube_is_halved_round_and_never_along() {
        let got = leaves(&patch(&[[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]]));
        assert_eq!(got.len(), 4);
        let mut from = 0.0;
        for leaf in &got {
            assert_eq!(leaf.uv.x_min(), from);
            assert_eq!([leaf.uv.y_min(), leaf.uv.y_max()], [0.0, 1.0]);
            from = leaf.uv.x_max();
        }
        assert_eq!(from, 1.0);
    }
}
