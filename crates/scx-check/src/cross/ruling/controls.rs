// Written for solidcorex. Apache-2.0.
//! Control points in interval arithmetic.
use scx_num::{interval::Ivl as I, vector3d::Vec3};
pub(super) type X = Vec3<I>;
pub(super) fn iv(t: f64) -> I {
    I::from(t)
}
pub(super) fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
/// Enclose the homogeneous control relative to an origin. Subtract
/// before rounding the product, or the enclosure of a tiny displacement
/// would scale with its distance to the world origin.
pub(super) fn relative(p: [f64; 3], o: X, w: I) -> X {
    if w.lo != w.hi || !w.is_finite() {
        return vec(p) - o * w;
    }
    let one = |v: f64, a: I| {
        if a.lo == a.hi && a.is_finite() && v.is_finite() {
            let t = scx_num::eft::fma(-a.lo, w.lo, v);
            if t.is_finite() {
                return I::new(t.next_down(), t.next_up());
            }
        }
        iv(v) - a * w
    };
    Vec3::new(one(p[0], o.x), one(p[1], o.y), one(p[2], o.z))
}
