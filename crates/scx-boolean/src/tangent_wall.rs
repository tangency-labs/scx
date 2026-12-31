// Written for solidcorex. Apache-2.0.
//! A round against the cylinder, cone, sphere or torus its contact line lies on, held by the other
//! body's face (rows PF8516, PF12602): a boss with its foot rounded, and the same boss drawn longer;
//! a body, and a tool that parts of the body were cut from. The two are tangent along the round's rim and meet nowhere else, so stage 2's edge-face tests answer the
//! pair and nothing is left to trace. [`crate::tangent_along`] is the same proof against a plane,
//! which reads the net's own rows; a curved wall has no control row on it.
//!
//! # The proof
//!
//! In the wall's frame write `rho` for a point's distance from the axis and `R` for the wall's
//! radius at the point's height (`r + s z`, `s` the slope, 0 for a cylinder). A point of the net is
//! `X / w`, so `N = w² (rho² - R²)` is a polynomial of twice the net's degrees over each Bézier
//! patch, whose Bernstein coefficients are sums of products of the net's own ([`heights`]).
//!
//! For a wall of another form `N` is `w^k` times its own polynomial, of the wall's sign, and
//! `|N| = w^k F dist`, `dist` the distance from the wall and `F` positive:
//!
//! - a cylinder or cone: `k = 2` and `F = (rho + R) / cos a`, `a` the half-angle, as
//!   `dist = |rho - R| cos a`;
//! - a sphere of radius `r`, `D` the distance from its centre: `N = w² (D² - r²)`, `k = 2`,
//!   `F = D + r`;
//! - a torus of radii `R > r`, `D` the distance from its spine:
//!   `N = w⁴ ((rho² + z² + R² - r²)² - 4 R² rho²)`, which is
//!   `w⁴ (D² - r²) ((rho + R)² + z² - r²)`, so `k = 4` and `F = (D + r) (4 R rho + D² - r²)`. The
//!   last factor is at least `R² - r²`: the tube stays off the axis. A torus that reaches its axis
//!   is not read.
//!
//! The steps below are written for the first; with `w^k F` for `w² (rho + R) / cos a` they hold for
//! each.
//!
//! - On the patches away from the rim every coefficient `c` has one sign, `s`, and `s c` is above the
//!   most `|N|` of a point within `g` of the wall (`g` and that bound: below), so no point of the face
//!   that a point of such a patch stands for is on the wall. A sign alone would not do: the face may
//!   cross the wall where its net comes within `g` of it. The patches at the rim are read in pieces along it, each by itself. On a piece let
//!   the rows from the `k`th on have `s c >= m > 0` and the rows before it `s c >= -e`.
//! - With `x` the parameter across from the rim, 0 to 1 over the piece, and `d` the degree across,
//!   the shares of the rows from `k` on add to `P(X >= k)`, `X ~ Bin(d, x)`, so `s N >= -e + m P`.
//!   `P` rises with `x` and is at least `C(d, k) x^k (1 - x)^(d - k)`.
//! - A point the two faces share is within `g` of a point of the net (what [`NetRead::strayed`]
//!   gives, and how far the wall's own points stand off it), where the wall is at most `g` away:
//!   `|rho - R| cos a <= g`, `a` the half-angle, so `|N| <= n = w² (rho + R) g / cos a`. So `m P <= e + n`
//!   there, which puts it at `x <= x0`, any `x0` with `m C(d, k) x0^k (1 - x0)^(d - k) > e + n`.
//! - From the rim to `x0` the net lies along the wall: `s N` is at least `-e` and at most the sum over
//!   the rows of their greatest coefficient, where above 0, times `C(d, j) x0^j`, and the distance
//!   from the wall is `|N| cos a / (w² (rho + R))`, `w` at least `(1 - x0)^p` of the least weight
//!   on the rim, `p` the net's degree across. Where that and `g` are within the pair's coincidence,
//!   the two are one place from the rim to wherever they may meet, by the pair's own reading, as
//!   [`crate::tangent_ball`] has it: the rim is the one place they meet.
//!
//! - The net leaves the wall: where the face's box ends across from the rim, all of the net stands off
//!   the wall by more than the coincidence and `g`. There `|N| >= m'`, the least
//!   coefficient of the last row, so the distance is at least `m' cos a / (w² (rho + R))`. A film,
//!   which lies along the wall all over, is one place with it and no contact along a rim.
//! - Only the part of the net in the face's box is read: `N` is taken over that part of each patch,
//!   and what is said of a patch above is said of the part (row PF12602: a piece of a round that ends
//!   short of the round's other rim). `x` then runs from 0 to 1 over the part, so the net's own
//!   parameter is no more than `x`, and the bound on `w` holds as it stands.
//!   The part is widened by its rounding, so where it is said to leave the wall can lie a rounding past
//!   the face's true end; no place of the part in between is left out of the test.
//!
//! The coefficients are enclosed (the extraction's error bounds carried, the products in `Ivl`).
//! A net whose distance from its definition is an estimate is not read here
//! ([`NetRead::of`]), so nothing is owed.
//!
//! # A wall held as a net
//!
//! The wall may be a net itself (row PF8611). The proof then stands on the cylinder or cone that the
//! net is proved to keep within `off` of, a bound taken from the net's own points
//! ([`crate::reading::Readings::wall`]): a point the two faces share is within `off` of that surface,
//! so `off` is added to `g` and nothing else changes. The bound is over the whole face: over all of a
//! period where the face runs on past the net's cut, with what the face's loops run past an end that
//! has no period. The surface serves the proof alone. The faces keep their nets, and a pair not proved
//! goes to the intersector as nets.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::bezier::{Patch, patches};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::tangent_along::NetRead;
use crate::tangent_ball::leaning;

/// The most times a patch at the rim is halved along it.
const HALVINGS: usize = 6;

/// The form of a wall.
#[derive(Clone, Copy)]
enum Form {
    /// A cylinder or cone about `z`: its radius at the frame's origin, its slope and the cosine of
    /// its half-angle.
    Turned { r: Ivl, slope: Ivl, cos: Ivl },
    /// A sphere of this radius.
    Ball { r: Ivl },
    /// A torus about `z` whose tube, of radius `minor`, stays off the axis.
    Ring { major: Ivl, minor: Ivl },
}

/// The wall as the proof reads it: its frame and its form.
struct Wall {
    /// How far at most a point of the wall's face is from the surface: 0 for its own.
    off: f64,
    o: Point3,
    axes: [Vec3; 3],
    form: Form,
    /// How far a point of the face may stand off the wall as [`Wall::local`] reads it, for each unit
    /// of its distance from the origin of the frame. The point is `o + rho (X cos u + Y sin u) + v Z`,
    /// `rho` and `|v|` under twice that distance, and `local` takes its products with `X`, `Y` and `Z`:
    /// they are off by at most `rho (||X|² - 1| + ||Y|² - 1| + 2 |X.Y| + |X.Z| + |Y.Z|)` and
    /// `|v| (|X.Z| + |Y.Z| + ||Z|² - 1|)`, no more than twice [`leaning`].
    lean: Ivl,
}

/// The size of `v`, as a point's own.
fn size(v: Ivl) -> Ivl {
    Ivl::from(v.mag())
}

impl Wall {
    fn of(s: &Surface, off: f64) -> Option<Self> {
        let one = Ivl::from(1.0);
        let turned = |r: f64, slope: f64| Form::Turned {
            r: Ivl::from(r),
            slope: Ivl::from(slope),
            cos: one / (one + Ivl::from(slope).square()).sqrt(),
        };
        let (frame, form) = match s {
            Surface::Cylinder(c) => (c.frame(), turned(c.radius().mm(), 0.0)),
            Surface::Cone(c) => (c.frame(), turned(c.radius().mm(), c.slope())),
            Surface::Sphere(b) => (
                b.frame(),
                Form::Ball {
                    r: Ivl::from(b.radius().mm()),
                },
            ),
            Surface::Torus(t) if t.minor() < t.major() => (
                t.frame(),
                Form::Ring {
                    major: Ivl::from(t.major().mm()),
                    minor: Ivl::from(t.minor().mm()),
                },
            ),
            _ => return None,
        };
        Some(Self {
            off,
            o: frame.origin(),
            axes: [*frame.x(), *frame.y(), *frame.z()],
            form,
            lean: Ivl::from(2.0) * leaning(frame),
        })
    }

    /// `(x, y, z, w)` of a homogeneous point in the wall's frame, each times the weight.
    fn local(&self, [x, y, z, w]: [Ivl; 4]) -> [Ivl; 4] {
        let d = [
            x - w * Ivl::from(self.o.x),
            y - w * Ivl::from(self.o.y),
            z - w * Ivl::from(self.o.z),
        ];
        let [x, y, z] = self
            .axes
            .map(|a| d[0] * Ivl::from(a.x) + d[1] * Ivl::from(a.y) + d[2] * Ivl::from(a.z));
        [x, y, z, w]
    }

    /// At least the distance of the point `(x, y, z, w)`, `w` positive, from the frame's origin, along
    /// the world's axes: the frame's own are square only within a tolerance.
    fn off_origin(&self, [x, y, z, w]: [Ivl; 4]) -> Ivl {
        [(x, self.o.x), (y, self.o.y), (z, self.o.z)]
            .into_iter()
            .fold(Ivl::from(0.0), |s, (c, o)| {
                s + Ivl::from((c / w - Ivl::from(o)).mag())
            })
    }

    /// Whether `p` is within `reach` of the wall, as computed: which rims are worth the proof.
    fn near(&self, p: Point3, reach: f64) -> bool {
        let [x, y, z, _] = self.local([p.x, p.y, p.z, 1.0].map(Ivl::from));
        let rho = (x.square() + y.square()).sqrt();
        let off = match self.form {
            Form::Turned { r, slope, cos } => (rho - r - slope * z) * cos,
            Form::Ball { r } => (rho.square() + z.square()).sqrt() - r,
            Form::Ring { major, minor } => ((rho - major).square() + z.square()).sqrt() - minor,
        };
        off.mig() <= reach
    }

    /// The power of the weight that `N` holds.
    const fn weights(&self) -> usize {
        match self.form {
            Form::Turned { .. } | Form::Ball { .. } => 2,
            Form::Ring { .. } => 4,
        }
    }

    /// The Bernstein coefficients of `N` (module docs) over a patch of the local points `net`.
    fn height(&self, net: &[Vec<[Ivl; 4]>]) -> Option<Vec<Vec<Ivl>>> {
        let of = |f: &dyn Fn(&[Ivl; 4]) -> Ivl| -> Vec<Vec<Ivl>> {
            net.iter().map(|row| row.iter().map(f).collect()).collect()
        };
        let squared = |f: &dyn Fn(&[Ivl; 4]) -> Ivl| {
            let part = of(f);
            product(&part, &part)
        };
        let level = squared(&|[x, ..]| *x)?;
        let level = sum(level, squared(&|[_, y, ..]| *y)?, Ivl::from(1.0))?;
        match self.form {
            Form::Turned { r, slope, .. } => {
                let wall = squared(&|[_, _, z, w]| *w * r + *z * slope)?;
                sum(level, wall, Ivl::from(-1.0))
            }
            Form::Ball { r } => {
                let from = sum(level, squared(&|[_, _, z, _]| *z)?, Ivl::from(1.0))?;
                sum(from, squared(&|[.., w]| *w * r)?, Ivl::from(-1.0))
            }
            Form::Ring { major, minor } => {
                let weights = squared(&|[.., w]| *w)?;
                let from = sum(level.clone(), squared(&|[_, _, z, _]| *z)?, Ivl::from(1.0))?;
                let from = sum(from, weights.clone(), major.square() - minor.square())?;
                let turned = product(&weights, &level)?;
                let four = Ivl::from(-4.0) * major.square();
                sum(product(&from, &from)?, turned, four)
            }
        }
    }

    /// At least `F` (module docs) at every point of a patch whose points are the hull of the local
    /// `at`, each `(x, y, z)`.
    fn factor_most(&self, at: &[[Ivl; 3]]) -> f64 {
        // `rho` and `|z|` are convex in the point, so their most is at a point of the net
        let (rho, up) = at.iter().fold((0.0_f64, 0.0_f64), |(rho, up), [x, y, z]| {
            (rho.max((size(*x) + size(*y)).hi), up.max(z.mag()))
        });
        let (rho, up) = (Ivl::from(rho), Ivl::from(up));
        match self.form {
            Form::Turned { r, slope, cos } => ((rho + r + size(slope) * up) / cos).hi,
            Form::Ball { r } => (rho + up + r).hi,
            Form::Ring { major, minor } => {
                let far = (rho + major).square() + up.square();
                ((far.sqrt() + minor) * far).hi
            }
        }
    }

    /// `F` at the points of such a patch that are within `reach` of the wall.
    fn factor_near(&self, at: &[[Ivl; 3]], reach: f64) -> Ivl {
        let about = Ivl::new(-reach, reach);
        let two = Ivl::from(2.0);
        match self.form {
            Form::Turned { r, slope, cos } => {
                let radius = at
                    .iter()
                    .map(|[_, _, z]| r + slope * *z)
                    .reduce(Ivl::hull)
                    .unwrap_or(r);
                (two * radius + about / cos) / cos
            }
            Form::Ball { r } => two * r + about,
            Form::Ring { major, minor } => {
                // how far from the axis: on the tube, and no nearer than the net's points are along
                // the way to their middle, nor farther than the farthest
                let on = major + (minor + Ivl::from(reach)) * Ivl::new(-1.0, 1.0);
                let mid = at
                    .iter()
                    .fold([0.0; 2], |[a, b], [x, y, _]| [a + x.mid(), b + y.mid()]);
                let len = scx_num::fmath::hypot(mid[0], mid[1]);
                // at most a unit long, whatever the rounding
                let way = mid.map(|m| Ivl::from(m / len * (1.0 - 1e-12)));
                let (least, most) =
                    at.iter()
                        .fold((f64::INFINITY, 0.0_f64), |(least, most), [x, y, _]| {
                            (
                                least.min((*x * way[0] + *y * way[1]).lo),
                                most.max((x.square() + y.square()).sqrt().hi),
                            )
                        });
                // NaN keeps the tube's own
                let least = if least > on.lo { least } else { on.lo };
                let most = if most < on.hi { most } else { on.hi };
                let tube = two * minor + about;
                // `4 R rho + D² - r²`
                tube * (Ivl::from(4.0) * major * Ivl::new(least, most.max(least)) + about * tube)
            }
        }
    }
}

/// The Bernstein coefficients of the product of two of these, over one patch.
fn product(a: &[Vec<Ivl>], b: &[Vec<Ivl>]) -> Option<Vec<Vec<Ivl>>> {
    let degree = |m: &[Vec<Ivl>]| Some((m.len().checked_sub(1)?, m.first()?.len().checked_sub(1)?));
    let ((da, db), (ea, eb)) = (degree(a)?, degree(b)?);
    let mut out = vec![vec![Ivl::from(0.0); db + eb + 1]; da + ea + 1];
    for (i, a_row) in a.iter().enumerate() {
        for (k, b_row) in b.iter().enumerate() {
            let across = choose(da, i) * choose(ea, k) / choose(da + ea, i + k);
            let to = out.get_mut(i + k)?;
            for (j, x) in a_row.iter().enumerate() {
                for (l, y) in b_row.iter().enumerate() {
                    let along = choose(db, j) * choose(eb, l) / choose(db + eb, j + l);
                    let slot = to.get_mut(j + l)?;
                    *slot = *slot + across * along * (*x * *y);
                }
            }
        }
    }
    Some(out)
}

/// `a + by b`, of one pair of degrees.
fn sum(mut a: Vec<Vec<Ivl>>, b: Vec<Vec<Ivl>>, by: Ivl) -> Option<Vec<Vec<Ivl>>> {
    if a.len() != b.len() {
        return None;
    }
    for (x, y) in a.iter_mut().zip(b) {
        if x.len() != y.len() {
            return None;
        }
        for (x, y) in x.iter_mut().zip(y) {
            *x = *x + by * y;
        }
    }
    Some(a)
}

/// `C(n, k)`, enclosed: past degree 27 across the products are rounded.
fn choose(n: usize, k: usize) -> Ivl {
    (0..k).fold(Ivl::from(1.0), |c, i| {
        #[allow(clippy::cast_precision_loss)] // degrees
        let (a, b) = ((n - i) as f64, (i + 1) as f64);
        c * Ivl::from(a) / Ivl::from(b)
    })
}

/// `x` to the power `k`.
fn power(x: Ivl, k: usize) -> Ivl {
    (0..k).fold(Ivl::from(1.0), |p, _| p * x)
}

/// A patch as the proof reads it: the coefficients of `N`, `rows[j]` the `j`th row from the side the
/// patch is read from, each along that side, and what the net's own points give over it.
struct Heights {
    rows: Vec<Vec<Ivl>>,
    /// The weights.
    w: Ivl,
    /// The least of the weights along the side.
    rim: f64,
    /// The net's degree across from the side.
    across: usize,
    /// The most `F` of a point of it.
    most: f64,
    /// `F` at a point of it within the coincidence of the wall.
    near: Ivl,
    /// The most distance of a point of it from the frame's origin.
    far: f64,
}

/// [`Heights`] of `patch` read from its side at the least or greatest (`high`) `u` (`along_v`: the
/// side runs along `v`) or `v`, `reach` the pair's coincidence. `None` where a weight, or `F` near
/// the wall, is not proved positive.
fn heights(patch: &Patch, wall: &Wall, along_v: bool, high: bool, reach: f64) -> Option<Heights> {
    let (p, q) = patch.degrees;
    // the degrees across from the side and along it
    let (da, db) = if along_v { (p, q) } else { (q, p) };
    let mut w = None::<Ivl>;
    let mut far = 0.0_f64;
    let mut rim = f64::INFINITY;
    let mut net = Vec::with_capacity(da + 1);
    let mut at = Vec::with_capacity((da + 1) * (db + 1));
    for from_side in 0..=da {
        let i = if high { da - from_side } else { from_side };
        let mut row = Vec::with_capacity(db + 1);
        for j in 0..=db {
            let (h, e) = patch.net.get(if along_v {
                i * (q + 1) + j
            } else {
                j * (q + 1) + i
            })?;
            let [h0, h1, h2, h3] = *h;
            let [e0, e1, e2, e3] = *e;
            let own = [(h0, e0), (h1, e1), (h2, e2), (h3, e3)]
                .map(|(h, e)| Ivl::from(h) + Ivl::new(-e, e));
            let c = wall.local(own);
            let [x, y, z, weight] = c;
            if !weight.is_positive() {
                return None;
            }
            if from_side == 0 {
                rim = rim.min(weight.lo);
            }
            w = Some(w.map_or(weight, |o| o.hull(weight)));
            at.push([x / weight, y / weight, z / weight]);
            far = far.max(wall.off_origin(own).hi);
            row.push(c);
        }
        net.push(row);
    }
    // a cone's radius at each of the points, so all over: one nappe
    if let Form::Turned { r, slope, .. } = wall.form
        && !at.iter().all(|[_, _, z]| (r + slope * *z).is_positive())
    {
        return None;
    }
    let near = wall.factor_near(&at, reach);
    near.is_positive().then_some(())?;
    Some(Heights {
        rows: wall.height(&net)?,
        w: w?,
        rim,
        across: da,
        most: wall.factor_most(&at),
        near,
        far,
    })
}

/// The two halves of a row along the rim (de Casteljau at the middle).
fn halved(row: &[Ivl]) -> [Vec<Ivl>; 2] {
    let half = Ivl::from(0.5);
    let mut c = row.to_vec();
    let (mut low, mut high) = (Vec::new(), Vec::new());
    while let (Some(a), Some(b)) = (c.first(), c.last()) {
        low.push(*a);
        high.push(*b);
        c = c
            .windows(2)
            .map(|w| w.iter().fold(Ivl::from(0.0), |s, x| s + *x) * half)
            .collect();
    }
    high.reverse();
    [low, high]
}

/// `row` over the part `[lo, hi]` of its interval, `0 <= lo < hi <= 1` (de Casteljau at each).
fn over(row: &[Ivl], [lo, hi]: [f64; 2]) -> Vec<Ivl> {
    // the coefficients of the part from 0 to `x`, and, reversed, of the part from `x` on
    let to = |row: &[Ivl], x: Ivl, last: bool| -> Vec<Ivl> {
        let mut c = row.to_vec();
        let mut out = Vec::with_capacity(c.len());
        while let Some(e) = if last { c.last() } else { c.first() } {
            out.push(*e);
            c = c
                .windows(2)
                .filter_map(|w| Some(*w.first()? * (Ivl::from(1.0) - x) + *w.last()? * x))
                .collect();
        }
        out
    };
    let mut row = row.to_vec();
    if hi < 1.0 {
        row = to(&row, Ivl::from(hi), false);
    }
    if lo > 0.0 {
        row = to(&row, Ivl::from(lo) / Ivl::from(hi), true);
        row.reverse();
    }
    row
}

/// `rows` over the part `across` of the way from the rim and `along` of the way along it.
fn restricted(rows: &[Vec<Ivl>], across: [f64; 2], along: [f64; 2]) -> Option<Vec<Vec<Ivl>>> {
    let part: Vec<Vec<Ivl>> = rows.iter().map(|r| over(r, along)).collect();
    if across == [0.0, 1.0] {
        return Some(part);
    }
    let count = part.first()?.len();
    let columns = (0..count)
        .map(|j| {
            let c: Option<Vec<Ivl>> = part.iter().map(|r| r.get(j).copied()).collect();
            Some(over(&c?, across))
        })
        .collect::<Option<Vec<_>>>()?;
    (0..rows.len())
        .map(|i| columns.iter().map(|c| c.get(i).copied()).collect())
        .collect()
}

/// The part of `[lo, hi]` that `[from, to]` takes, as a share of it, widened by its rounding; `None`
/// where the two have at most an end in common.
fn share([lo, hi]: [f64; 2], [from, to]: [f64; 2]) -> Option<[f64; 2]> {
    if !(from < hi && to > lo) {
        return None;
    }
    let at = |x: f64| (Ivl::from(x) - Ivl::from(lo)) / (Ivl::from(hi) - Ivl::from(lo));
    let low = if from <= lo {
        0.0
    } else {
        at(from).lo.max(0.0)
    };
    let high = if to >= hi { 1.0 } else { at(to).hi.min(1.0) };
    (low < high).then_some([low, high])
}

/// Whether a piece at the rim lies along the wall from the rim to wherever `|N| <= n` may hold on it
/// (module docs), its `rows` times the sign the net leaves the wall to: `|N|` is there at most what
/// `room` allows up to that `x0`. `false` where no count of rows proves it.
fn along_the_wall(rows: &[Vec<Ivl>], n: f64, room: &dyn Fn(Ivl) -> f64) -> bool {
    let d = rows.len().saturating_sub(1);
    let ends: Vec<(f64, f64)> = rows
        .iter()
        .map(|r| {
            r.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                    (lo.min(c.lo), hi.max(c.hi))
                })
        })
        .collect();
    (1..=d).any(|k| {
        let (rim, rest) = ends.split_at(k);
        let m = rest.iter().fold(f64::INFINITY, |m, e| m.min(e.0));
        if !(m > 0.0 && m.is_finite()) {
            return false;
        }
        let e = rim.iter().fold(0.0_f64, |e, r| e.max(-r.0));
        let need = Ivl::from(e) + Ivl::from(n);
        let share = |x: f64| {
            let x = Ivl::from(x);
            choose(d, k) * power(x, k) * power(Ivl::from(1.0) - x, d - k)
        };
        // the least `x0` tried is where the first term alone would do; the last is a half
        #[allow(clippy::cast_precision_loss)] // a degree
        let first = scx_num::fmath::powf((need / (Ivl::from(m) * choose(d, k))).hi, 1.0 / k as f64)
            .max(1e-9);
        let Some(x0) = (0..64)
            .scan(first, |x, _| {
                *x *= 1.05;
                Some(*x)
            })
            .take_while(|x| *x <= 0.5)
            .find(|x| (Ivl::from(m) * share(*x)).lo > need.hi)
        else {
            return false;
        };
        let most = ends.iter().enumerate().fold(Ivl::from(0.0), |s, (j, r)| {
            s + Ivl::from(r.1.max(0.0)) * choose(d, j) * power(Ivl::from(x0), j)
        });
        most.hi.max(e) <= room(Ivl::from(x0))
    })
}

/// Whether the round read as `read` is proved to meet a face within `off` of `wall` (a
/// cylinder, cone, sphere or ring torus) only along one of its rims, an edge of its face, to within `reach` (module docs).
///
/// Against a sphere or a torus a patch is paid by `pay` before the net is cut into them, and each
/// half of one before it is read.
///
/// # Errors
///
/// `pay`'s: the budget spent or a stop asked.
// perf: a cylinder's and a cone's polynomials are of twice the net's degrees and are not metered, as
// before; a torus' are of four times.
pub(crate) fn stands_clear<E>(
    read: &NetRead<'_>,
    (wall, off): (&Surface, f64),
    reach: f64,
    pay: &mut dyn FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let (Some(wall), Surface::Nurbs(net)) = (Wall::of(wall, off), read.net()) else {
        return Ok(false);
    };
    let Some(gap) = read.strayed() else {
        return Ok(false);
    };
    let (d, uv) = (net.domain(), read.uv());
    let mid = d.min().lerp(d.max(), 0.5);
    let sides = [
        (
            true,
            false,
            uv.x_min() <= d.x_min(),
            Point2::new(d.x_min(), mid.y),
        ),
        (
            true,
            true,
            uv.x_max() >= d.x_max(),
            Point2::new(d.x_max(), mid.y),
        ),
        (
            false,
            false,
            uv.y_min() <= d.y_min(),
            Point2::new(mid.x, d.y_min()),
        ),
        (
            false,
            true,
            uv.y_max() >= d.y_max(),
            Point2::new(mid.x, d.y_max()),
        ),
    ];
    // perf: a point of each rim the face ends at, for a round beside such a wall; then, for a
    // rim that starts on the wall, the net's Bézier patches, which the general intersector
    // would otherwise build to trace the pair
    let metered = !matches!(wall.form, Form::Turned { .. });
    let mut pay = |n: u64| if metered { pay(n) } else { Ok(()) };
    let spans = |axis| {
        let k = net.knot_vector(axis);
        k.point_count().saturating_sub(k.degree()) as u64
    };
    let mut pieces = None;
    for (along_v, high, reaches, at) in sides {
        if !(reaches && wall.near(read.net().point(at), reach)) {
            continue;
        }
        pay(spans(ParamAxis::U).saturating_mul(spans(ParamAxis::V)))?;
        if clear_from(
            net,
            pieces.get_or_insert_with(|| patches(net)),
            &wall,
            (along_v, high),
            uv,
            (gap, reach),
            &mut pay,
        )? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`stands_clear`] from the one rim: the one at the least or greatest (`high`) `u` (`along_v`) or `v`,
/// the face's box `uv`.
fn clear_from<E>(
    net: &NurbsSurface<3>,
    pieces: &[Patch],
    wall: &Wall,
    (along_v, high): (bool, bool),
    uv: &Extent2d,
    (gap, reach): (f64, f64),
    pay: &mut dyn FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    // A net closed across from the rim has that rim at both its ends, and leaves no wall there.
    let axis = if along_v { ParamAxis::U } else { ParamAxis::V };
    if net.period(axis).is_some() {
        return Ok(false);
    }
    let d = net.domain();
    // The part of the net the face is on, across from the rim and along it. A box that runs past the
    // net's end along the rim is on another turn of it: all of the net then.
    let (us, vs) = (
        ([uv.x_min(), uv.x_max()], [d.x_min(), d.x_max()]),
        ([uv.y_min(), uv.y_max()], [d.y_min(), d.y_max()]),
    );
    let ((across, ends), (along, turn)) = if along_v { (us, vs) } else { (vs, us) };
    let whole = [f64::NEG_INFINITY, f64::INFINITY];
    let along = if turn[0] <= along[0] && along[1] <= turn[1] {
        along
    } else {
        whole
    };
    // where the face ends across from the rim
    let end = if high {
        across[0].max(ends[0])
    } else {
        across[1].min(ends[1])
    };
    let mut sign = None::<f64>;
    // whether the net was read where the face ends
    let mut left = false;
    for p in pieces {
        let at_rim = match (along_v, high) {
            (true, false) => p.lo.x <= d.x_min(),
            (true, true) => p.hi.x >= d.x_max(),
            (false, false) => p.lo.y <= d.y_min(),
            (false, true) => p.hi.y >= d.y_max(),
        };
        let (xs, ys) = ([p.lo.x, p.hi.x], [p.lo.y, p.hi.y]);
        let (xs, ys) = if along_v { (xs, ys) } else { (ys, xs) };
        let (Some([lo, hi]), Some(part)) = (share(xs, across), share(ys, along)) else {
            continue; // none of the face
        };
        let at_far = if high { xs[0] <= end } else { xs[1] >= end };
        // from the rim on
        let past = |x: f64| Ivl::from(1.0) - Ivl::from(x);
        let taken = if high {
            [past(hi).lo.max(0.0), past(lo).hi.min(1.0)]
        } else {
            [lo, hi]
        };
        let Some(h) = heights(p, wall, along_v, high, reach) else {
            return Ok(false);
        };
        let Some(rows) = restricted(&h.rows, taken, part) else {
            return Ok(false);
        };
        // the side the net leaves the wall to, read where it is farthest from the rim
        let Some(c) = rows.last().and_then(|r| r.first()) else {
            return Ok(false);
        };
        let s = *sign.get_or_insert(if c.lo > 0.0 { 1.0 } else { -1.0 });
        let rows: Vec<Vec<Ivl>> = rows
            .iter()
            .map(|r| r.iter().map(|c| *c * Ivl::from(s)).collect())
            .collect();
        let g = Ivl::from(gap) + Ivl::from(wall.off) + wall.lean * Ivl::from(h.far);
        // The most of `|N|` at a point of the patch within `by` of the wall.
        let k = wall.weights();
        let within = |by: Ivl| (by * power(h.w, k) * Ivl::from(h.most)).hi;
        if at_far {
            let off = within(Ivl::from(reach) + g);
            if !rows.last().is_some_and(|r| r.iter().all(|c| c.lo > off)) {
                return Ok(false);
            }
            left = true;
        }
        if !at_rim {
            let off = within(g);
            if rows.iter().flatten().all(|c| c.lo > off) {
                continue;
            }
            return Ok(false);
        }
        let scale = power(h.w, k) * h.near;
        let n = (scale * g).hi;
        if !(scale.is_positive() && n.is_finite()) {
            return Ok(false);
        }
        // The most of `|N|` that is within the coincidence, less the gap, up to `x0`: the weight there
        // is at least the rim row's share of it (a round's weights fall steeply to its middle).
        let room = |x0: Ivl| {
            let w = Ivl::from(h.rim) * power(Ivl::from(1.0) - x0, h.across);
            ((Ivl::from(reach) - g) * Ivl::from((power(w, k) * h.near).lo)).lo
        };
        let mut open = vec![(rows, 0)];
        while let Some((rows, depth)) = open.pop() {
            if along_the_wall(&rows, n, &room) {
                continue;
            }
            if depth == HALVINGS {
                return Ok(false);
            }
            pay(2)?;
            let (low, up) = rows
                .iter()
                .map(|r| {
                    let [a, b] = halved(r);
                    (a, b)
                })
                .unzip();
            open.push((low, depth + 1));
            open.push((up, depth + 1));
        }
    }
    Ok(left)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::{Cylinder, Sphere, Torus};

    const REACH: f64 = 1e-5;

    /// [`super::stands_clear`], nothing metered.
    fn stands_clear(read: &NetRead<'_>, wall: (&Surface, f64), reach: f64) -> bool {
        let done: Result<bool, ()> = super::stands_clear(read, wall, reach, &mut |_| Ok(()));
        done.unwrap()
    }

    /// The cylinder about z of this radius.
    fn cylinder(r: f64) -> Surface {
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// A net whose rim (`v` 0) is the ruling through (10, 0), 5 long, and whose sections are the
    /// Bézier curves of these points in the plane across the axis.
    fn sheet(section: &[[f64; 2]]) -> Surface {
        let p = section.len() - 1;
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap();
        let points = [0.0, 5.0]
            .iter()
            .flat_map(|z| section.iter().map(move |[x, y]| [*x, *y, *z]))
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, p + 1, points).unwrap(), None).unwrap(),
        ))
    }

    fn clear(section: &[[f64; 2]], r: f64) -> bool {
        let s = sheet(section);
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        stands_clear(&read, (&cylinder(r), 0.0), REACH)
    }

    /// A wall that is a net, its points within `off` of the cylinder (row PF8611): `off` counts as the
    /// gap does. At a hundredth of the coincidence the contact is proved. At a whole one it is not,
    /// nor where the sheet comes back to within `off` of the cylinder away from its rim.
    #[test]
    fn how_far_a_net_wall_may_be_off_the_cylinder_is_counted() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let s = sheet(&[[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]]);
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        assert!(stands_clear(&read, (&cylinder(10.0), 0.01 * REACH), REACH));
        assert!(!stands_clear(&read, (&cylinder(10.0), REACH), REACH));
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 3.0).unwrap();
        let s = dipping([10.000_000_1, 10.000_000_1]);
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        assert!(stands_clear(&read, (&cylinder(10.0), 0.0), REACH));
        // the third row, (10 + 1e-7, 0.002), is 3e-7 off the cylinder
        assert!(stands_clear(&read, (&cylinder(10.0), 2e-7), REACH));
        assert!(!stands_clear(&read, (&cylinder(10.0), 4e-7), REACH));
    }

    /// `x² + y² - 100` along the section (10, 0), (10, 5), (12, 10) is
    /// `140 x² + 4 x⁴ > 0` past the rim; with a third point at (8, 10) too, `60 x² + 4 x⁴`; and
    /// inside the wall, straight in from the rim, below 0.
    #[test]
    fn a_sheet_leaving_the_wall_to_one_side_meets_it_only_along_its_rim() {
        assert!(clear(&[[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]], 10.0));
        assert!(clear(&[[10.0, 0.0], [10.0, 5.0], [8.0, 10.0]], 10.0));
        assert!(clear(&[[10.0, 0.0], [7.0, 0.0]], 10.0));
    }

    /// Third point (6, 6): the sheet starts outside and ends inside, `-28` at its end; third point
    /// (2, 9.8): it ends 0.002 outside after a stretch inside (`-15.4` at the parameter 0.71).
    #[test]
    fn a_sheet_that_meets_the_wall_again_is_not_clear() {
        assert!(!clear(&[[10.0, 0.0], [10.0, 5.0], [6.0, 6.0]], 10.0));
        assert!(!clear(&[[10.0, 0.0], [10.0, 5.0], [2.0, 9.8]], 10.0));
    }

    /// A wall a hundredth inside the rim is met nowhere, and one a hundredth outside is crossed
    /// 0.038 of the way over: neither is this contact.
    #[test]
    fn a_rim_off_the_wall_is_not_this_contact() {
        let s = [[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]];
        assert!(!clear(&s, 9.99));
        assert!(!clear(&s, 10.01));
    }

    /// `x² + y² - 100` along the section (10, 0), (10, 0.1), (9.998, 0.2) is `y⁴ / 400`, 4e-6 at most:
    /// to one side of the wall, but within 2e-7 of it all over. The two are one place.
    #[test]
    fn a_film_along_the_wall_does_not_leave_it() {
        assert!(!clear(&[[10.0, 0.0], [10.0, 0.1], [9.998, 0.2]], 10.0));
    }

    /// Straight in both directions, `v` in three spans: the rim (10, 0), then out to (11, 0.001), back
    /// to `dip` (1 at one end, 0 at the other, in the first coordinate) and out again.
    fn dipping(dip: [f64; 2]) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let points = [0.0, 1.0]
            .into_iter()
            .zip(dip)
            .flat_map(|(z, x)| {
                [
                    [10.0, 0.0, z],
                    [11.0, 0.001, z],
                    [x, 0.002, z],
                    [11.0, 0.003, z],
                ]
            })
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, 4, points).unwrap(), None).unwrap(),
        ))
    }

    /// The net keeps one side of the wall over its domain, and the face, whose box runs a millionth
    /// past it, crosses the wall again on that run, far from the rim (review 1277D). With the third
    /// row well away from the wall the same box is clear.
    #[test]
    fn a_net_that_comes_within_the_gap_of_the_wall_away_from_its_rim_is_not_clear() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0 + 1e-6, 3.0).unwrap();
        let tried = |dip: [f64; 2]| {
            let s = dipping(dip);
            let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
            // the run past the domain, the third row's 1e-7 well under it
            assert!(read.strayed().unwrap() > 0.9e-6);
            stands_clear(&read, (&cylinder(10.0), 0.0), REACH)
        };
        assert!(!tried([11.000_000_1, 10.000_000_1]));
        assert!(!tried([10.000_000_1, 10.000_000_1]));
        assert!(tried([11.1, 10.1]));
    }

    /// An axis that leans by `2^-50`: `2^35` along it the wall read about the stored axes is `3e-5` off
    /// the face's own points (review 1277D). Near the origin the same sheet, on the wall, is clear.
    #[test]
    fn a_leaning_axis_is_counted_along_the_wall() {
        let x = Vec3::new(1.0, 0.0, 8.881_784_197_001_252e-16);
        let frame = Frame::from_axes(Point3::ORIGIN, x, Vec3::Z).unwrap();
        let wall =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
        let tried = |x: f64, z: f64| {
            let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [x, 0.0, z],
                [11.0, 0.0, z],
                [x, 0.0, z + 1.0],
                [11.0, 0.0, z + 1.0],
            ];
            let net = Net::new(2, 2, points).unwrap();
            let s = Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(along.clone(), along, net, None).unwrap(),
            ));
            let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
            stands_clear(&read, (&wall, 0.0), REACH)
        };
        assert!(tried(10.0, 0.0));
        assert!(!tried(10.0 - 3.051_757_812_5e-5, 34_359_738_368.0));
    }

    /// `C(56, 24)`, of a net of degree 28, by the products of doubles comes out one too many.
    #[test]
    fn a_binomial_of_a_high_degree_is_enclosed() {
        let (c, exact) = (choose(56, 24), 4_355_031_703_297_275.0);
        assert!(c.lo <= exact && exact <= c.hi, "{c:?}");
        assert!(c.hi - c.lo < 1e3, "{c:?}");
    }

    /// A rim within the coincidence of the wall is on it, by the pair's own reading; past it is not.
    #[test]
    fn a_rim_within_the_coincidence_is_on_the_wall() {
        let s = [[10.0, 0.0], [10.0, 5.0], [12.0, 10.0]];
        assert!(clear(&s, 10.0 + 0.2 * REACH));
        assert!(!clear(&s, 10.0 + 3.0 * REACH));
    }

    /// The Bézier curve of these points in the half-plane of `(rho, z)`, turned a quarter about z.
    fn turned(section: &[[f64; 2]]) -> Surface {
        let p = section.len() - 1;
        let ends = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat());
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let quarter = [[1.0, 0.0, 1.0], [1.0, 1.0, half], [0.0, 1.0, 1.0]];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for [x, y, w] in quarter {
            for [rho, z] in section {
                points.push([rho * x, rho * y, *z]);
                weights.push(w);
            }
        }
        let net = Net::new(3, p + 1, points).unwrap();
        let weights = Net::new(3, p + 1, weights).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(ends(2).unwrap(), ends(p).unwrap(), net, Some(weights)).unwrap(),
        ))
    }

    /// The ring of radii 24 and 8 and the ball of radius 12, each about z.
    fn round_walls() -> [Surface; 2] {
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
        let mm = Length::from_mm;
        [
            Surface::Torus(Torus::new(f, mm(24.0), mm(8.0), Sense::Forward).unwrap()),
            Surface::Sphere(Sphere::new(f, mm(12.0), Sense::Forward).unwrap()),
        ]
    }

    /// Whether the turned section is clear of `wall`, its face ending at the section's `end`.
    fn clear_to(section: &[[f64; 2]], wall: &Surface, end: f64) -> bool {
        let s = turned(section);
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, end).unwrap();
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        stands_clear(&read, (wall, 0.0), REACH)
    }

    /// Sections from the ring's outer equator and the ball's (row PF12602), tangent to them, that end
    /// outside or inside the wall.
    #[test]
    fn a_sheet_leaving_a_ring_or_a_ball_meets_it_only_along_its_rim() {
        let [ring, ball] = round_walls();
        assert!(clear_to(
            &[[32.0, 0.0], [32.0, 3.0], [35.0, 5.0]],
            &ring,
            1.0
        ));
        assert!(clear_to(
            &[[32.0, 0.0], [32.0, 3.0], [28.0, 6.0]],
            &ring,
            1.0
        ));
        assert!(clear_to(
            &[[12.0, 0.0], [12.0, 4.0], [14.0, 7.0]],
            &ball,
            1.0
        ));
        assert!(clear_to(
            &[[12.0, 0.0], [12.0, 4.0], [6.0, 6.0]],
            &ball,
            1.0
        ));
    }

    /// Sections that start outward and end inside: at the parameter 0.2 the first is 8.41 from the
    /// ring's spine, at a half 7.72; the second is 12.40 from the ball's centre at 0.2 and 8.49 at its
    /// end. A face that ends at 0.2 is clear, one that runs on is not.
    #[test]
    fn a_face_is_read_as_far_as_it_goes() {
        let [ring, ball] = round_walls();
        let from_ring = [[32.0, 0.0], [34.0, 3.0], [24.0, 7.0]];
        let from_ball = [[12.0, 0.0], [14.0, 3.0], [6.0, 6.0]];
        for (section, wall) in [(from_ring, ring), (from_ball, ball)] {
            assert!(clear_to(&section, &wall, 0.2));
            assert!(!clear_to(&section, &wall, 1.0));
        }
    }

    /// A tangent face that ends before it is off the wall by more than the coincidence is a film
    /// along it, no contact along a rim.
    #[test]
    fn a_narrow_piece_beside_the_rim_is_a_film() {
        let [ring, ball] = round_walls();
        let from_ring = [[32.0, 0.0], [32.0, 3.0], [35.0, 5.0]];
        let from_ball = [[12.0, 0.0], [12.0, 4.0], [14.0, 7.0]];
        for (section, wall) in [(from_ring, ring), (from_ball, ball)] {
            assert!(!clear_to(&section, &wall, 1e-4));
            assert!(clear_to(&section, &wall, 0.3));
        }
    }

    /// A box that holds nothing of the net past the rim shows nothing of the net leaving the wall.
    #[test]
    fn a_box_at_the_rim_alone_is_not_clear() {
        let [ring, _] = round_walls();
        let s = turned(&[[32.0, 0.0], [32.0, 3.0], [35.0, 5.0]]);
        let uv = Extent2d::from_bounds(0.0, -1e-7, 1.0, 0.0).unwrap();
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        assert!(!stands_clear(&read, (&ring, 0.0), REACH));
    }

    /// A ring's one patch is paid before it is read: with nothing granted the proof ends there.
    /// A cylinder's asks for nothing.
    #[test]
    fn a_rings_patches_are_paid_first() {
        let [ring, _] = round_walls();
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let s = turned(&[[32.0, 0.0], [32.0, 3.0], [35.0, 5.0]]);
        let read = NetRead::of(&s, &uv, (&s, 0.0), false).unwrap();
        let mut asked = Vec::new();
        let mut none = |n: u64| {
            asked.push(n);
            Err(())
        };
        assert_eq!(
            super::stands_clear(&read, (&ring, 0.0), REACH, &mut none),
            Err(())
        );
        assert_eq!(asked, [1]);
        let wall = cylinder(32.0);
        let mut none = |_: u64| Err(());
        assert!(super::stands_clear(&read, (&wall, 0.0), REACH, &mut none).is_ok());
    }

    /// The part `[0.25, 0.5]` of `x²`, whose coefficients are 0, 0, 1: 1/16, 1/8 and 1/4.
    #[test]
    fn a_part_of_a_row_is_the_same_polynomial() {
        let row = [0.0, 0.0, 1.0].map(Ivl::from);
        let part = over(&row, [0.25, 0.5]);
        for (c, x) in part.iter().zip([0.0625, 0.125, 0.25]) {
            assert!(c.lo <= x && x <= c.hi && c.hi - c.lo < 1e-14, "{part:?}");
        }
    }
}
