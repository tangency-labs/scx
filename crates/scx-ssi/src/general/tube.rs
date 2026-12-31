// Written for solidcorex. Apache-2.0.
//! A ring torus and a cylinder on parallel axes, off the torus's axis (research 80 `BL15s`),
//! or with the cylinder's axis square to the torus's and in its plane, of the tube's radius
//! (PF1723): the curves in closed form, split at their tangent nodes.
//!
//! # The closed form, square axes
//!
//! In the torus's axes, with `X` along the cylinder's axis and `Y` square to it in the torus's
//! plane, the cylinder is `(Y - c)^2 + Z^2 = r_k^2` and the torus
//! `(rho - R)^2 + Z^2 = r^2`, `rho^2 = X^2 + Y^2`. At the cylinder's angle `t`
//! (`Y = c + r_k cos tau`, `Z = r_k sin tau`, `tau = t - beta`) a point is on the torus where
//! `rho = R +- sqrt(r^2 - Z^2)` and `X = +- sqrt(rho^2 - Y^2)`. With `r = r_k` the root is
//! `r |cos tau|`, so the curves are the cylinder against `rho - R = +-(Y - c)` (two parabolic
//! cylinders), and the two signs meet where `cos tau = 0`: at `Y = c`, `Z = +-r`, on the
//! torus's top and bottom circles, where both normals are along the torus's axis. Those are
//! the tangent nodes, four (`X = +- sqrt(R^2 - c^2)`); elsewhere the torus's normal has a
//! part along `X` (it has one wherever `X != 0` and `rho != R`) and the cylinder's has none.
//! Each piece runs node to node over a half turn of `tau` on one sign of `rho - R` and of
//! `X`. Where `R - |c| > 2 r_k`, `rho^2 - Y^2 = (R - c - 2 a)(R + c)` or
//! `(R - c)(R + c + 2 a)` (`a = r_k cos tau`) stays positive, so `X` keeps its sign along a
//! piece; other pairs, and radii further apart than the node gap, are the general method's.
//!
//! # Touching
//!
//! With `|c| = R` and `r_k = r` (the cylinder's axis on a tangent of the centre circle, a
//! straight leg on a bend of one tube), `rho - Y` is `r |cos tau| - r cos tau` on one sign
//! of `rho - R` (taking `c = R`; `c = -R` mirrors `tau`): zero over the half turn where
//! `cos tau > 0` and on the other sign where `cos tau < 0`, so `X = 0` there, and the
//! tubes touch along the whole meridian circle at the touch point (both normals radial in
//! its plane). Elsewhere `X^2 = (rho - Y)(rho + Y) = 4 R r |cos tau|` where
//! `c cos tau < 0`: one crossing loop through the circle's two nodes `tau = +- pi / 2`
//! (`Y = c`, `Z = +- r`), leaving each along the cylinder's axis. The loop is smooth in its
//! angle `phi`: `X = 2 sqrt(R r) sin phi`, `cos tau = -sign(c) sin^2 phi`,
//! `sin tau = cos phi sqrt(1 + sin^2 phi)`, so its chord over `dphi` leaves it by at most
//! `|p''| dphi^2 / 8`, `|p''| <= 2 sqrt(R r) + 6 r` (`Pair::touching_curvature`); the
//! circle's is `r dt^2 / 8`. The circle is a contact (`CurveBound::ToSurfaces`), the loop
//! a crossing, and the nodes `Crossing` nodes (two circle arcs and two loop arcs leave
//! each). The form is taken where the equalities hold exactly in the frames' numbers (the
//! sweeps that make this pair build it so), proved in exact arithmetic (`Proved`: a turned
//! frame's rounded height and tilt can read zero where the true ones are not, PF2817), or
//! where the numbers stand within the gap `closed` takes a node within of its level
//! (`min(tol, bar^2 / 32 r)`): the radii's difference, the axis's height off the torus's
//! plane and its tilt over the reach, and `| R - |c| |` together, each with its rounding
//! (PF2676: a weld's cap turned and moved, each a rounding off). A gap
//! `g` parts the circle into curves within `sqrt((2 r + g) g)` of it, under a quarter of the
//! bar, which each point's error then carries, as a node within the gap of its level does.
//! There the true curves are two loops that avoid the nodes, which neither the circle nor
//! the crossing loop follows beside them: every curve of such a pair is a contact
//! (`CurveBound::ToSurfaces`), within its bound of both surfaces, and none a crossing. A
//! wider gap is the general method's (or "Secant" below). `analytic::bend` answers the pair
//! first where the extents keep the loop out exactly; a face's uv box that reaches past the
//! meridian (a pcurve's hull) lets short stretches of the loop in beside the nodes, and this
//! form answers that.
//!
//! # Numbers that are rounded
//!
//! A pair made to touch, or to stand a hair off it, holds its equalities only to the rounding
//! of its numbers: turned 0.7 rad, a pipe's line stood 1.5e-13 off its bend's plane and 1.3e-15
//! out of square, and a bend 1000 mm along `x` 2e-13 off the line after it (PF7390). Such a gap
//! parts the true curves at a node by its root, `sqrt(r g / a)` where they cross there at the
//! angle `a`: 3e-4 mm, past any bar, though the two surfaces are within `g` of each other all
//! over that stretch. Where the numbers stand within their own rounding (`stored`, and the
//! forward errors here) of a form's equalities, they do not tell the pair from the form's, and
//! the form's curves are the answer. The claims below are proved whatever the rounding's bound
//! is; the bound says only which pairs are read so, and a pair further off is the general
//! method's, as before.
//!
//! **Crossings of a pair so read.** Away from its nodes such a pair crosses as any other does. A
//! point of the form's curve stands within the charge `d` of both surfaces, so where the normals'
//! sine is at least `m` about it their crossing is within `2 d / m` of it, and the chord within that
//! and its bound of the form's curve. The walk leaves `2 d / m` a quarter of the bar
//! (`closed_walk::Walk::ok`). The spans that prove it within the bar are a crossing
//! (`CurveBound::ToIntersection`); those beside a node, where the sine falls to nothing, are
//! claimed of the surfaces alone (`CurveBound::ToSurfaces`: within the gap and the chords of both),
//! as spans the crossing's curve goes on through (`Certificate::walls`), and the two are split at a
//! seam node, one curve in space (`closed_walk::branches`). `walls` there says which curve goes on,
//! the crossing the form selected, and proves no crossing of its own: where no span of a clipped
//! run proves one, or a closed run proves only some, the whole run is so marked. So a window
//! without the nodes holds a plain crossing only as far as its spans prove it.
//!
//! **Read at the nodes.** What tells a crossing from a miss is how far the two spines (the
//! cylinder's axis, the torus's centre circle) pass each other **where they cross**: two tubes of
//! one radius touch just where their spines meet. Elsewhere the tubes cross at an angle, and a
//! tilt only moves the curve they cross in. A direction's rounding is that of its places over the
//! length it was drawn over, which the pair does not know: the last bend of PF7390's path, 0.8 mm
//! of rise on a radius of 1046, stood 2e-13 out of square 11000 mm out, which is 2e-10 over its
//! reach and 1e-14 where the line meets it. So the tilt over the curves' travel along the cylinder
//! is not asked of the rounding. It is asked to keep within a quarter of the bar, and every point is
//! charged it.
//!
//! The spines cross at two places, `X` of either sign, and each is asked for itself: a rod that meets
//! a ring's centre circle at one side with a tilt of 1e-9 passes it 2e-8 off at the other, where its
//! numbers tell the tubes miss. The form is that pair's about the first place only, so the extents
//! are asked too: where they may hold some of the curves about a place that is told
//! (`Pair::misses_within`), the pair is the general method's: by the cylinder's length, and by the
//! torus's turn unless the curves come within the bar of the plane between the two places. A bend is a short arc and its line
//! ends beside it, so their extents hold one place. Near a touch both places are on one loop, and
//! both must be open. With parallel axes each node is asked for itself already, and a tilt that may
//! take the other extreme across its level leaves the pair to the general method.
//!
//! # Secant
//!
//! With `R - 2 r < |c| < R` and `r_k = r` exactly (the axis a secant of the centre circle, a
//! hair inside the tangent where a straight leg meets a bend of one tube a hair off
//! tangent: row PF2620, SolidCraft's handle at `R - |c| = 8e-9`), take `c > 0` (`c < 0`
//! mirrors `tau`) and `delta = (R - c) / 2 r`. On the sheet `rho = R + r cos tau`,
//! `rho - Y = R - c` all round, so `X^2 = (R - c)(R + c + 2 r cos tau)`: two near loops,
//! `X` of one sign each, which the touching pair's meridian circle parts into; they keep
//! off `X = 0` while `R + c > 2 r`. On the sheet `rho = R - r cos tau`, `X^2 = 2 r (delta -
//! cos tau)(R + c)`, real where `cos tau <= delta`: one crossing loop, through `X = 0`
//! beside `tau = +- pi / 2`, smooth in its angle `phi`: `cos tau = delta - (1 + delta)
//! sin^2 phi`, `sin tau = cos phi sqrt((1 + delta)(1 - delta + (1 + delta) sin^2 phi))`,
//! `X = sqrt(2 r (1 + delta)(R + c)) sin phi` (the touching loop at `delta = 0`). The sheets
//! meet where `cos tau = 0`: four nodes, `tau = +- pi / 2`, `X = +- sqrt((R - c)(R + c))`,
//! at `tan phi = +- sqrt delta` and `pi -+` that on the loop, where the normals are both
//! along the torus's axis. Each near loop runs node to node over a half turn of `tau`, and
//! the crossing loop node to node in `phi`: two long pieces (`X` of one sign) and two
//! short ones through `X = 0`. The second derivatives in each piece's parameter are
//! bounded in closed form (`Pair::touching_curvature`), so the chords hold beside the nodes
//! as the touching pair's do. A node's `t` is its cylinder's angle, so on a crossing-loop
//! span the walk reads it at its place on the loop instead (`Pair::on_way`, the walk's
//! `place`): in the span's chord bound and in the bisections that cut a span at an
//! extent's rim or a periodic seam (a node can sit on the cylinder's seam; read at its
//! cylinder's angle the bisection ran over the wrong stretch of the loop). Taken only where
//! the equalities other than `|c| = R` are proved exact and `R - |c|` is off `0` and `2 r` by
//! more than the numbers' rounding; `c`'s own error is in every point's forward error.
//!
//! # Beside a node
//!
//! The normals' sine falls to zero at a node, so the sine's bound (below, "The branches")
//! needs spans ever shorter toward it, and the node's reach takes over only within the bar
//! of it; for a bar under the vertices' own residual over the sine there is a stretch
//! beside the node neither covers. With square axes and equal radii each piece is smooth in
//! the cylinder's angle `t` through its nodes: `p(t) = o_k + r_k e(t) + X(t) z_k`, with
//! `X^2 = F = (R - c)(R + c + 2 a)` or `(R - c - 2 a)(R + c)`. So the chord of a span
//! `dt` long leaves the curve by at most `|p''| dt^2 / 8`, `|p''| <= r_k + |X''|`, and
//! `|X''|` is bounded from `F`'s least value and its derivatives' largest
//! (`square_curvature`), over the span's own angles (`Pair::bend_over`): the curve's largest
//! curvature is at its neck, and would cut the straight run beside a node thousands of times finer
//! than it needs. The exact points at the span's ends are within their forward errors of the
//! vertices.
//!
//! Radii a rounding apart, or an axis a rounding off the torus's plane, are walked on that
//! curve too, as the node is on it: the section turns aside from the node there, by the root of
//! what parts the squares of the radii, and each span is charged that, soon far less away from
//! the node ([`Pair::off_equal`]). A blend 300 mm out rolls a bore's round and the next side's
//! so: radii 0.49999999999999977 and 0.5, and a height of 1e-13, `sqrt(2 r h)` 3e-7 beside a
//! first span of 1.5e-5 (PF12570).
//!
//! **`c` is read from the exact numbers** (PF12570, `axis_offset`), and so is the axis's place on the
//! torus's plane for parallel axes (`Apart`). A cylinder's frame may stand 1e8 down its line from
//! where it meets the torus, and `o . u` is then out by 1.5e-8; the root magnifies that by `|Y| /
//! |X|`, past the bar where the neck brings `X` to 1.5e-3. Points are placed from beside the torus
//! then, too (`Seat`). What is left, a few units of `c`, is in the root's enclosure, in its bend and in
//! each point's error, so a pair whose certificate cannot meet the bar is left to the general method.
//!
//! With parallel axes the levels' factors of `Q` read `R + r - rho = (g_t + 2 B sin^2(th/2))
//! / (R + r + rho)` and `rho - (R - r) = (g_b + 2 B cos^2(th/2)) / (rho + R - r)`
//! (`th = t - beta`, `g_t = (R + r)^2 - (d + r_k)^2`, `g_b = (d - r_k)^2 - (R - r)^2`). Where
//! an extreme touches its level its gap is within the bar's share, and with it set to zero
//! the signed root is `w = sqrt(2 B) sin(th/2) sqrt(G)` at the top (`cos(th/2)` at the
//! bottom), `G` the other factor over the denominators, smooth through the node while the
//! other factor stays off zero. Within a quarter turn of a touched node the points come from
//! this factored form (its root keeps its relative accuracy where `Q` falls to zero, where
//! `sqrt(Q)` loses half the digits), and a span's chord leaves this ideal curve by at most
//! `(r_k + |w''|) dt^2 / 8`, `|w''|` enclosed over the span in intervals (`jet_beside`). The
//! true curve, at the height `h` with `h^2 = w^2 + g G`, stands from the ideal one by
//! `|g| G / (|w| + h)`: at most `sqrt(|g| G)`, and off the node `|g| G / (2 |w|)` where the gap is
//! above zero (`h >= |w|`) but `|g| G / (|w| + sqrt(w^2 - |g| G))` where it may be below, up to
//! twice as much ([`height_apart`]): a few tenths of a micron here, which the node's reach adds
//! too.
//!
//! **The vertices beside a node are the ideal curve's**, as the node is (PF6806). The true
//! curve parts there into two that turn aside from the node, within that height of it. Vertices
//! on the true curve and an end on the node were a branch of both: a step from one to the
//! other within the bound, but over the last span's length (2e-7 over 2e-6 mm on a pipe of
//! 80), so the branch came to its node 0.1 rad off its own direction, at a radius far below
//! the curve's. A node is a gap read as none; so is the curve through it.
//!
//! **The gaps are read from the exact numbers** (PF5102, [`Gaps`]). `d` carries a rounding
//! of the axes' offset, and `d + r_k` and `R + r` one each of their sum, together as large as
//! the gap of a pair made to touch: a swept bend and the next line, their arc through points
//! rounded to 1e-3, truly 1.8e-14 apart, read as 1.4e-14 or 2.8e-14 by the size of the tube.
//! With `K = z_t . z_k`, `o` the axes' offset and `N = K o - (o . z_t) z_k` (the cylinder's
//! axis where it crosses the torus's plane, times `K`), `d^2 - S^2 = (N . N - S^2 K^2) / K^2`
//! is one quotient of exact numbers for any sum `S` of the radii, and
//!
//! `(d + r_k) - (R + r) = d - (R + r - r_k)`, `g_b = (d - (r_k + R - r)) (d - (r_k - R + r))`,
//!
//! each keeping its relative accuracy whatever the radii.
//!
//! **Past the level** (t2, 12-22). Where the extreme overruns its level (`g_t` or `g_b` below
//! zero) the cylinder has no point of the section at the angles within `t*` of the node,
//! `B (1 - cos t*) = |g|`: the ideal curve goes on through them, and what is nearest to it
//! there is the section's point at `t*`, as far round the cylinder as
//! `2 r_k sin(t*/2) = sqrt(r_k |g| / d)`, however small the height. That travel grows as the
//! axes near each other (a post of radius 10.99 a hundredth off the axis: 3.5e-4 for a gap of
//! 5e-12), so it is charged with the height to the node and to each span within `t*` of it
//! ([`Pair::overrun`]).
//!
//! **How wide a gap is a node.** The span at the node leaves the section by its chord and the
//! section's reach from the ideal curve, travel included, so a gap is a node where that reach
//! and the height it holds are within three quarters of the bar ([`Pair::is_node`]): the share is
//! a choice that leaves the chord a quarter or more, not a proof, and each span's own bound is
//! what certifies it. A wider gap is walked as the crossing or the two curves it is.
//!
//! # The closed form, parallel axes
//!
//! In the torus's own axes (centre at the origin, `Z` its axis times its sense) the
//! cylinder's points at its angle `t` stand over the circle `q(t) = c + r_k e(t)`, at the
//! distance `rho(t) = |q(t)|` from the torus's axis, with `rho^2 = A + B cos(t - beta)`
//! (`A = d^2 + r_k^2`, `B = 2 d r_k`, `d = |c|`). A point of the circle at height `w` is on
//! the torus where `(rho - R)^2 + w^2 = r^2`, so the curves are
//!
//! `w = +- sqrt(Q(t))`, `Q = r^2 - (rho - R)^2 = (r - rho + R)(r + rho - R)`,
//!
//! over the angles where `R - r <= rho <= R + r`. `rho` falls from `d + r_k` at `t = beta` to
//! `|d - r_k|` at `t = beta + pi`, symmetric about `beta`, so each level `rho = R +- r` is
//! crossed at `t = beta +- delta` (`cos delta = ((R +- r)^2 - A) / B`) or touched at an
//! extreme. Where the circle crosses a level the two signs of `w` join smoothly (the curve
//! turns along the axis); where it touches one (its extreme within the tolerance of it), the
//! surfaces are tangent there and the curve crosses itself: a node, on the torus's inner
//! (or outer) equator at the cylinder's ruling of tangency. The signed root `w` is smooth
//! through a node, so each branch passes it with a tangent of its own.
//!
//! Off the axis the surfaces are tangent nowhere else: the torus's normal is square to the
//! axis only on its equators, and the cylinder's circle meets an equator at isolated points.
//! (Coaxial, the tangency along a circle is the closed forms' coaxial section.)
//!
//! # Where a curve runs
//!
//! The clip asks where the form's own curve is between two of its points, which a chord's distance
//! to some crossing does not say (`closed_walk::shown`). With square axes and on the touching pair's
//! curves the second derivative in the walk's angle bounds it (above). The touching pair's
//! meridian circle keeps its turn on the torus and its height on the cylinder all along: a leg
//! that ends where its bend begins has the circle along a side of each window, and neither
//! hides any of it. With parallel axes the point goes round the cylinder at an even rate, `r_k
//! dt^2 / 8` off its chord, and its height `w` is within `|w''| dt^2 / 8` of an even rise,
//! `|w''|` enclosed over the span ([`Pair::height_bend`], [`Pair::jet_beside`]). Where `w`
//! falls to nothing across the axis it has no second derivative. But over a stretch on one side
//! of `rho = R` it only rises or only falls, so it is within its own change of an even rise,
//! and passes a side of the cylinder's height, or of the torus's tube angle, which goes with
//! `rho`, once at most. (The ideal curve beside a node turns back at `rho = R` but for the gap,
//! and by the gap's square over `r`: under the points' rounding.) Where it falls to nothing the
//! points' own error is of their place along the curve, up to the root of the angle's rounding;
//! from the section's point at the same height they stand a rounding ([`Pair::off_level`]), so
//! a stretch there goes no farther than its ends do.
//!
//! # The branches
//!
//! Each branch is a C1 cubic through points of the closed form (`closed_walk::branches`, each
//! span within its bulge of the chord), with pcurves through their uv on both surfaces, on
//! one chord-length parameter. Its certificate is proved span by span, each bound below
//! grown by the bulge: each pcurve's chord on its surface leaves the 3D chord by at most an eighth of the
//! surface's second-partial bound along the uv step, plus the vertices' own residuals (the
//! exact distances to each surface, from the closed forms); the distance to the
//! intersection is that over the sine of the normals' angle, bounded below over the span by
//! the surfaces' curvatures, or, beside a node, the span's reach from the node (an exact
//! point of the intersection), the looser bound the traced path keeps beside a node too.
//! A span is halved until both meet the bar; the vertices are spaced by the geometry, not
//! by the parameter, so the turning points (where `w`'s root is a square root of the
//! angle) need no other chart.

use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{Expansion, cross3, difference3, dot3, scale3, sub3, vec3};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig as _;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface, Torus};

use super::Traced;
use super::closed_walk::{Bounds, Course, Pt, RunPt, Seg, Walk, Way, traced, wrap, zip2, zip3};
use super::net::up;
use crate::SsiError;

use core::f64::consts::{PI, TAU};

/// The pair, in the torus's axes.
struct Pair<'s> {
    torus: &'s Torus,
    cyl: &'s Cylinder,
    /// Which operand is the torus.
    ti: usize,
    // the torus's axes
    ot: Point3,
    xt: Vec3,
    yt: Vec3,
    zt: Vec3,
    big: f64,
    small: f64,
    // the cylinder's, in 3D
    ok: Point3,
    xk: Vec3,
    yk: Vec3,
    zk: Vec3,
    rk: f64,
    /// The cylinder's axis in the torus's plane: `c`, its length `d`, and its angle `beta`
    /// in the cylinder's own angle.
    beta: f64,
    a2: f64,
    b2: f64,
    /// Where its points are placed from, and `Z_k . Z_t` (+-1).
    seat: Seat,
    s: f64,
    /// The cylinder's direction `e(t)` in the torus's plane: `ex`, `ey`.
    ex: [f64; 2],
    ey: [f64; 2],
    c: [f64; 2],
    /// The torus's curvature bound and the cylinder's (normals turn no faster).
    kappa: f64,
    /// Which closed form.
    form: Form,
    /// For parallel axes: whether `rho`'s greatest (at `t = beta`) and least (at
    /// `beta + pi`) touch the outer and inner levels (nodes there, set from the walks), and
    /// how far each stands from its level.
    touched: [bool; 2],
    gaps: Gaps,
    /// What the ideal curve through each touched node misses of the section
    /// ([`Pair::overrun`]).
    missed: [Missed; 2],
    /// Parallel axes: a node read within the numbers' own rounding though the section may
    /// stand past the bar from it (module docs, "Numbers that are rounded").
    rounded: bool,
    /// Parallel axes: how far the tilt between them takes one off the other's direction over the
    /// pair's reach (at most a quarter of the bar), where it is more than the forward errors
    /// hold; else zero. The pair is then
    /// this module's only at a node, and `rounded`.
    lean: f64,
    /// Square axes: whether the numbers leave open that the spines meet where they cross at
    /// `X > 0`, and at `X < 0` (module docs, "Read at the nodes"); true for a pair whose
    /// numbers tell it.
    meets: [bool; 2],
}

/// Beside a node whose extreme overruns its level: the angle from the node within which the
/// cylinder holds no point of the section, and how far the ideal curve there stands from the
/// section at most (module docs, "Past the level"); zeros where it does not overrun.
#[derive(Clone, Copy, Debug, Default)]
struct Missed {
    angle: f64,
    reach: f64,
}

/// The distance `d` of two axes parallel to rounding, held as the quotient `N . N / K^2` of exact
/// numbers (`K = z_t . z_k`, `o` the axes' offset, `N = K o - (o . z_t) z_k`), so that `d` less
/// any sum of the radii keeps its relative accuracy where the two nearly cancel.
struct Apart {
    k2: Expansion,
    n2: Expansion,
    d: f64,
    /// The offset's parts summed: `d` is within a few units of it.
    far: f64,
    /// The cylinder's axis where it passes the torus's plane, along the torus's axes: each part the
    /// nearest double to a few units of its own.
    c: [f64; 2],
}

impl Apart {
    /// The axes through `at` along `along` (the torus's, the cylinder's; any lengths), the torus's
    /// plane along `across`. The place is read once from exact numbers, `(o (z_t . z_k) - z_k (o . z_t)) /
    /// (z_t . z_k)`: the offset `o` of a frame far down its line is long, and its rounding, or a lean's
    /// over that length, would stand in a `d` it is no part of.
    fn of([ot, ok]: [Point3; 2], [zt, zk]: [Vec3; 2], across: [Vec3; 2]) -> Self {
        let (zt, zk, o) = (vec3(zt), vec3(zk), difference3(ok, ot));
        let (k, h) = (dot3(&zt, &zk), dot3(&o, &zt));
        let n = sub3(&scale3(&o, &k), &scale3(&zk, &h));
        let c = across.map(|x| dot3(&n, &vec3(x)).quotient(&k));
        Self {
            k2: k.mul(&k),
            n2: dot3(&n, &n),
            d: fmath::hypot(c[0], c[1]),
            far: o.iter().map(|x| x.enclosure().mag()).sum::<f64>(),
            c,
        }
    }

    /// `d - s` and a bound on its error, `s` an exact sum of the radii: one quotient where the
    /// two could cancel.
    fn less(&self, s: &Expansion) -> (f64, f64) {
        let (eps, near) = (f64::EPSILON, s.enclosure().mid());
        if near > 0.0 {
            let sum = self.d + near;
            let past = self.n2.sub(&s.mul(s).mul(&self.k2)).quotient(&self.k2) / sum;
            (past, up(8.0 * eps * past.abs() * (1.0 + self.far / sum)))
        } else {
            (self.d - near, up(4.0 * eps * (self.far + self.d - near)))
        }
    }
}

/// For parallel axes, how far `rho`'s greatest stands past the outer level (`over[0]`,
/// `d + r_k - (R + r)`) and its least past the inner (`over[1]`, `|d - r_k| - (R - r)`), the
/// gaps `outer^2 - hi^2` and `lo^2 - inner^2`, and a bound on each gap's error (module docs,
/// "Beside a node"): `d` less each sum of radii is one quotient of exact numbers.
#[derive(Clone, Copy, Debug, Default)]
struct Gaps {
    over: [f64; 2],
    gap: [f64; 2],
    err: [f64; 2],
}

impl Gaps {
    /// The gaps of the axes `apart` and the radii `[big, small]` and `rk`.
    fn of(apart: &Apart, [big, small, rk]: [f64; 3]) -> Self {
        let (eps, d, far) = (f64::EPSILON, apart.d, apart.far);
        let from = |s: &Expansion| apart.less(s);
        let [r_big, r_small, r_k] = [big, small, rk].map(Expansion::of);
        let (top, e_top) = from(&r_big.add(&r_small).sub(&r_k));
        // `lo^2 - inner^2 = (d - (r_k + R - r)) (d - (r_k - R + r))`
        let (a, e_a) = from(&r_k.add(&r_big).sub(&r_small));
        let (b, e_b) = from(&r_k.sub(&r_big).add(&r_small));
        let (outer, inner) = (big + small, big - small);
        let (hi, lo) = (d + rk, (d - rk).abs());
        let gap = [-top * (hi + outer), a * b];
        Self {
            over: [top, gap[1] / (lo + inner)],
            gap,
            err: [
                up(e_top * (hi + outer) + (top.abs() * 4.0 * eps) * (far + hi + outer)),
                up(e_a * (b.abs() + e_b) + a.abs() * e_b + 4.0 * eps * gap[1].abs()),
            ],
        }
    }
}

/// The two pairs this module answers (module docs).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Form {
    /// The axes parallel.
    Parallel,
    /// The cylinder's axis square to the torus's, in its plane: `u` the torus-plane direction
    /// square to the cylinder's axis, `cu` the axis's offset along it from the torus's centre,
    /// `g0` the torus's centre along the cylinder's axis from its origin, and `ku` the parts of
    /// the cylinder's directions `x_k`, `y_k` along `u`. `h` is how far off the torus's plane the axis
    /// stands at most anywhere the curves go, from exact arithmetic ([`Proved`]; infinite for radii too
    /// far apart to ask).
    Square {
        cu: f64,
        /// A bound on `cu`'s error ([`axis_offset`]).
        cu_err: f64,
        g0: f64,
        h: f64,
        ku: [f64; 2],
        /// How far the numbers stand from the square pair these curves are of, where they tell
        /// it only to their own rounding (module docs, "Numbers that are rounded"; `h` zero
        /// then, and the curves claimed of the surfaces alone); else zero.
        charge: f64,
    },
    /// The axes square, the radii equal exactly, the axis on the torus's plane and square to
    /// its axis exactly, and the cylinder's axis tangent to the torus's centre circle
    /// (`|c| = R` exactly, `delta` zero: module docs, "Touching") or a secant of it
    /// (`R - 2 r < |c| < R`, `delta = (R - |c|) / 2 r` above zero: "Secant"): the meridian
    /// circle where the tubes touch, or the two near loops it parts into, and the crossing
    /// loop through the nodes. `u`, `cu`, `g0`, `ku` as in [`Form::Square`]; `cu_err` bounds
    /// `cu`'s rounding (zero where `delta` is). `ideal` is how far the pair's numbers stand
    /// from the exact equalities of a touching pair (module docs, "Touching"): zero where they
    /// hold exactly, else within the gap [`closed`] takes as a touch.
    Touching {
        cu: f64,
        g0: f64,
        ku: [f64; 2],
        delta: f64,
        cu_err: f64,
        ideal: f64,
        /// What each point's error is grown by for `ideal`: how far the true curves may stand
        /// ([`touch_reach`]) within that gap, and within the numbers' rounding only, where the
        /// curves are claimed of the surfaces alone, how far those may.
        charge: f64,
        /// Whether the pair is this one only to its numbers' own rounding (module docs, "Numbers
        /// that are rounded").
        read: bool,
    },
}

/// A square pair's departures from the touching pair, in the frames' own numbers (each axis
/// a direction of any length, each origin a point), from exact arithmetic ([`Expansion`])
/// (PF2817): a rounding that happens to read zero proves nothing here. `on_plane`: the
/// cylinder's axis on the torus's plane and square to its axis (`z_t . z_k = 0` and
/// `o . z_t = 0`, `o = o_k - o_t`) exactly; `tangent`: the axis exactly at `R` from the
/// centre (`c = o . (z_t x z_k) / |z_t x z_k|`, so `T^2 = R^2 N^2` with `T` the triple
/// product and `N^2 = |z_t x z_k|^2`). `h`, `tilt` and `dd` bound the true `|h|`, the
/// sine of the axes' angle off square and `| |c| - R |` (`|T^2 - R^2 N^2| / (R N^2)`, as
/// `|c| + R >= R`), each read once from its exact value and rounded up.
#[derive(Clone, Copy, Debug)]
struct Proved {
    on_plane: bool,
    tangent: bool,
    h: f64,
    tilt: f64,
    dd: f64,
}

impl Proved {
    fn of(ot: Point3, ok: Point3, zt: Vec3, zk: Vec3, big: f64) -> Self {
        let exact = |v: Vec3| [Expansion::of(v.x), Expansion::of(v.y), Expansion::of(v.z)];
        let dot = |a: &[Expansion; 3], b: &[Expansion; 3]| {
            a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
        };
        let cross = |a: &[Expansion; 3], b: &[Expansion; 3]| {
            [
                a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
                a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
                a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
            ]
        };
        let (zt, zk) = (exact(zt), exact(zk));
        let o = [
            Expansion::difference(ok.x, ot.x),
            Expansion::difference(ok.y, ot.y),
            Expansion::difference(ok.z, ot.z),
        ];
        let (tilt, h) = (dot(&zt, &zk), dot(&o, &zt));
        let n = cross(&zt, &zk);
        let (t, n2) = (dot(&o, &n), dot(&n, &n));
        let r = Expansion::of(big);
        let d = t.mul(&t).sub(&r.mul(&r).mul(&n2));
        // `x / y` for an exact `x` over a positive exact `y`, rounded up
        let over = |x: &Expansion, y: f64| {
            if x.sign() == 0 {
                0.0
            } else if y > 0.0 {
                up(x.enclosure().mag() / y * (1.0 + 4.0 * f64::EPSILON))
            } else {
                f64::INFINITY
            }
        };
        let (zt2, zk2) = (
            dot(&zt, &zt).enclosure().mig(),
            dot(&zk, &zk).enclosure().mig(),
        );
        Self {
            on_plane: tilt.sign() == 0 && h.sign() == 0,
            tangent: d.sign() == 0,
            h: over(&h, zt2.sqrt()),
            tilt: over(&tilt, (zt2 * zk2).sqrt()),
            dd: over(&d, big * n2.enclosure().mig()),
        }
    }
}

/// The most the section's height can stand from the ideal curve's beside a node whose gap is
/// `gap` to `err`: with `g` the most of `G` and `least` the least of the ideal height `H`, the
/// section's `h` has `h^2 = H^2 + gap G`, so the two part by `e / (H + h)`, `e = |gap| G`
/// (module docs, "Beside a node"). That falls as `H` grows, and is at most `sqrt(e)`.
/// - A gap proved not negative has `h >= H`: `e / (2 least)`.
/// - Any other may have `h = sqrt(H^2 - e)`, under `H`: `e / (least + sqrt(least^2 - e))`, the
///   root none where `e` is the greater. (Where `H^2 < e` the section has no point at the angle;
///   that is [`Pair::missed_over`]'s.)
fn height_apart((gap, err): (f64, f64), g: f64, least: f64) -> f64 {
    let e = up((gap.abs() + err) * g);
    let height = up(e.sqrt());
    if least.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return height;
    }
    // both rounded down
    let under = 1.0 - 8.0 * f64::EPSILON;
    let low = if gap >= err {
        least
    } else {
        (least * least * under - e).max(0.0).sqrt()
    };
    height.min(up(e / ((least + low) * under)))
}

/// The offset of a cylinder's axis from a torus's centre along the unit square to both axes, `o . (z_t x
/// z_k) / |z_t x z_k|`, and a bound on its error: both read once from exact numbers, so it is a few units of
/// the offset itself. Rounded as it is summed it is out by units of `o`, which is as long as the cylinder's
/// frame is far down its line, and a curve near `X = 0` by that over `|X|` (PF12570).
fn axis_offset([ot, ok]: [Point3; 2], [zt, zk]: [Vec3; 2]) -> [f64; 2] {
    let n = cross3(&vec3(zt), &vec3(zk));
    let along = dot3(&difference3(ok, ot), &n).enclosure().mid();
    let cu = along / dot3(&n, &n).enclosure().mid().sqrt();
    [cu, up(4.0 * f64::EPSILON * cu.abs())]
}

/// Where on the cylinder's axis its points are placed from. That is the frame's origin, unless it stands more
/// than 16 of the pair's own sizes down the axis, whose rounding is past what each point's error and
/// [`Pair::residual`] allow for: then it is the axis's point beside the torus, read once from exact numbers
/// (PF12570: from a frame 1e8 off, points were 1.5e-8 out, across the axis too).
#[derive(Clone, Copy, Debug)]
struct Seat {
    foot: Point3,
    /// The torus's own place along the axis from `foot`: 0 but for the origin.
    lift: f64,
    /// `foot`'s height on the cylinder: 0 for the origin.
    down: f64,
}

impl Seat {
    /// `lift` is the torus's place along the axis from `ok` as summed, `size` the largest number about the
    /// ring, `normal` a direction whose plane through `ot` cuts the axis at the foot.
    fn of([ot, ok]: [Point3; 2], zk: Vec3, normal: Vec3, lift: f64, size: f64) -> Self {
        let here = Self {
            foot: ok,
            lift,
            down: 0.0,
        };
        if lift.abs() <= 16.0 * size {
            return here;
        }
        let (o, zk, normal) = (difference3(ok, ot), vec3(zk), vec3(normal));
        let (k, h) = (dot3(&zk, &normal), dot3(&o, &normal));
        let n = sub3(&scale3(&o, &k), &scale3(&zk, &h));
        let [x, y, z] = [&n[0], &n[1], &n[2]].map(|e| e.quotient(&k));
        Self {
            foot: ot + Vec3::new(x, y, z),
            lift: 0.0,
            down: -h.quotient(&k),
        }
    }
}

/// How far the numbers may stand from the offset the pair was drawn with: `o`'s parts, `u`'s and a dot
/// product's rounding. It tells which form a pair is read as; what [`axis_offset`]'s own error is, is not
/// this. `radii` is the sum of the pair's.
fn cu_rounding(o: Vec3, radii: f64) -> f64 {
    up(8.0 * f64::EPSILON * (o.x.abs() + o.y.abs() + o.z.abs() + radii))
}

/// A curve that is a root of the cylinder's angle, over a span ([`Pair::root_over`]).
struct Root {
    /// The most of `|p''|`, and the least of `|X|`.
    bend: f64,
    x: f64,
    /// The least of `r_k |cos tau|`.
    off: f64,
}

/// [`Pair::jet_beside`]'s enclosures over a span.
#[derive(Clone, Copy, Debug)]
struct Beside {
    w1: f64,
    w2: f64,
    g: f64,
    least: f64,
}

impl<'s> Pair<'s> {
    /// The pair as one of this module's forms; `gap` is how far from the exact equalities of
    /// a touching pair its numbers may stand and still be read as one (module docs,
    /// "Touching"), and `stored` how far the numbers the two were given in may be rounded
    /// ([`stored`]), with the bar the curves are to meet (module docs, "Numbers that are
    /// rounded"): zero and `None` for the exact form alone.
    fn of(a: &'s Surface, b: &'s Surface, gap: f64, stored: Option<[f64; 2]>) -> Option<Self> {
        let (torus, cyl, ti) = match (a, b) {
            (Surface::Torus(t), Surface::Cylinder(k)) => (t, k, 0),
            (Surface::Cylinder(k), Surface::Torus(t)) => (t, k, 1),
            _ => return None,
        };
        let (big, small) = (torus.major().mm(), torus.minor().mm());
        if small >= big || small.is_nan() || big.is_nan() {
            return None;
        }
        let ft = torus.frame();
        let fk = cyl.frame();
        let (xt, yt) = (*ft.x(), *ft.y());
        let zt = *ft.z() * torus.sense().sign();
        let (xk, yk) = (*fk.x(), *fk.y());
        let zk = *fk.z() * cyl.sense().sign();
        let (ot, ok) = (ft.origin(), fk.origin());
        let o = ok - ot;
        let rk = cyl.radius().mm();
        let kappa = (1.0 / small).max(1.0 / (big - small)) + 1.0 / rk;
        // Parallel or square to rounding: a tilt would move the curve off the closed form.
        // A direction drawn between rounded places leans by their rounding over the length between
        // them, which the pair does not know: such a tilt may take the axis over the pair's reach
        // as far as the curves can be charged, and the pair is then read at its nodes alone
        // (module docs, "Numbers that are rounded").
        let tilt = 8.0 * f64::EPSILON;
        let reach = [o.x, o.y, o.z, big + small, rk]
            .iter()
            .fold(1.0_f64, |m, x| m.max(x.abs()));
        // how far along the cylinder's axis from its origin the curves go, which a tilt acts over
        let travel = reach.max(up(o.dot(zk).abs() + big + small));
        let drawn = cu_rounding(o, big + small + rk);
        // what the numbers may stand from the pair they were made to be
        let (rounding, most) = stored.map_or((0.0, 0.0), |[s, bar]| (up(drawn + s), 0.25 * bar));
        let square = |sine: f64| sine <= tilt || up(sine * travel) <= most;
        let leans = zt.cross(zk).length();
        let mut sides = [true; 2];
        let form = if square(leans) {
            Form::Parallel
        } else if square(zt.dot(zk).abs()) {
            let (h, lean) = (o.dot(zt), zk.dot(zt));
            let u = zt.cross(zk).normalized()?.as_vec();
            let [mut cu, cu_err] = axis_offset([ot, ok], [zt, zk]);
            // The cylinder's axis on a tangent of the centre circle, the radii equal: the
            // tubes touch along a meridian (module docs, "Touching"). Exact only: the curves
            // are the ideal pair's, and a gap would part the circle. The rounded `h` and tilt
            // reading zero proves nothing (PF2817: a pair turned 0.7 rad reads both zero
            // with a true height of -1.4e-16), so [`Proved`] decides in exact arithmetic.
            // Only where the radii alone keep within the gap: no other pair is either.
            let proved =
                ((small - rk).abs() <= gap.max(rounding)).then(|| Proved::of(ot, ok, zt, zk, big));
            let exact = small == rk && proved.is_some_and(|p| p.on_plane);
            if proved.is_some_and(|p| p.tangent) {
                cu = big.copysign(cu);
            }
            // The axis a secant of the centre circle (module docs, "Secant"), off both ends
            // of its range by more than the numbers' rounding: `R - |c|` above zero and under
            // `2 r`, and `R + |c|` above `2 r`, so the near loops keep off `X = 0`.
            let dd = big - cu.abs();
            let secant = dd > drawn && dd < 2.0 * rk - drawn && big + cu.abs() > 2.0 * rk + drawn;
            // How far the numbers stand from those equalities: the radii's difference, the
            // axis's height off the torus's plane, its tilt out of it over the travel, and
            // `R - |c|` (PF2676: a pair made turned, each a rounding off).
            // Each read from its exact value (PF2817): a pair not proved touching stands
            // off by at least the roundings that read zero, so it is never the exact pair.
            let off = proved.map_or(f64::INFINITY, |p| {
                up((small - rk).abs() + p.h + p.tilt * travel)
            });
            let ideal = proved.map_or(f64::INFINITY, |p| up(off + p.dd));
            // How near the spines pass where they cross, `X = +- sqrt(R^2 - c^2)` along the
            // cylinder's axis from the torus's centre: what the numbers must leave open for the
            // pair to be read as the form's (module docs, "Read at the nodes").
            let along = (dd * (big + cu.abs())).max(0.0).sqrt();
            let open = [along, -along].map(|x| {
                let pass = (h + (x - o.dot(zk)) * lean).abs();
                off <= most && up((small - rk).abs() + pass) <= rounding
            });
            // A pair near touching has its two crossings on one loop: both are asked.
            let meets = open == [true; 2];
            if exact && proved.is_some_and(|p| p.tangent) && cu.abs() == big {
                Form::Touching {
                    cu,
                    g0: -o.dot(zk),
                    ku: [xk.dot(u), yk.dot(u)],
                    delta: 0.0,
                    cu_err: 0.0,
                    ideal: 0.0,
                    charge: 0.0,
                    read: false,
                }
            } else if exact && secant {
                Form::Touching {
                    cu,
                    g0: -o.dot(zk),
                    ku: [xk.dot(u), yk.dot(u)],
                    delta: dd / (2.0 * rk),
                    cu_err,
                    ideal: 0.0,
                    charge: 0.0,
                    read: false,
                }
            } else if ideal <= gap {
                // Within the gap of a touch: the touching pair's curves, each point's error
                // grown by how far the true curves may stand from them (module docs,
                // "Touching"), as a node within the gap of its level is taken (`closed`).
                Form::Touching {
                    cu,
                    g0: -o.dot(zk),
                    ku: [xk.dot(u), yk.dot(u)],
                    delta: 0.0,
                    cu_err: 0.0,
                    ideal,
                    charge: touch_reach(small, ideal),
                    read: false,
                }
            } else if meets && dd.abs() <= rounding {
                // A touch as far as the numbers tell (module docs, "Numbers that are rounded").
                let ideal = up(off + dd.abs() + cu_err);
                Form::Touching {
                    cu,
                    g0: -o.dot(zk),
                    ku: [xk.dot(u), yk.dot(u)],
                    delta: 0.0,
                    cu_err: 0.0,
                    ideal,
                    charge: ideal,
                    read: true,
                }
            } else if meets && secant {
                // A secant pair as far as the numbers tell: PF7390, a bend and the line
                // before it 1.3e-8 inside its tangent, turned.
                Form::Touching {
                    cu,
                    g0: -o.dot(zk),
                    ku: [xk.dot(u), yk.dot(u)],
                    delta: dd / (2.0 * rk),
                    cu_err,
                    ideal: off,
                    charge: off,
                    read: true,
                }
            } else {
                // Off square by more than the forward errors hold, the pair is this form's only
                // where its radii are one, so it has nodes, and only where the numbers do not tell
                // that it misses them: read as square, each point is charged what they stand off.
                let square = h.abs() <= tilt * reach && lean.abs() <= tilt;
                let rounded = !square && small == rk && open.contains(&true);
                if rounded {
                    sides = open;
                }
                // `X` keeps its sign along each piece, and the nodes are real (module docs).
                // Within the numbers' rounding of the equality `R - |c| = 2 r_k` the pair is
                // that equality's, where `X` falls to zero on a piece: its curvature bound
                // there is unbounded and the steps fall to rounding (row PF2363: 20516's
                // cylinder with a flat, `R - |c| - 2 r_k` a rounding of `3e-15`, crawled at
                // steps of `2e-15`)
                if !(square || rounded)
                    || cu.is_nan()
                    || big - cu.abs() <= 2.0 * rk.max(small) + drawn
                {
                    return None;
                }
                Form::Square {
                    cu,
                    cu_err,
                    g0: -o.dot(zk),
                    h: if rounded {
                        0.0
                    } else {
                        proved.map_or(f64::INFINITY, |p| up(p.h + p.tilt * travel))
                    },
                    ku: [xk.dot(u), yk.dot(u)],
                    charge: if rounded { off } else { 0.0 },
                }
            }
        } else {
            return None;
        };
        // the largest number about the ring
        let size = [ot.x, ot.y, ot.z, big + small, rk]
            .iter()
            .fold(1.0_f64, |m, x| m.max(x.abs()));
        let at = [ot, ok];
        if let Form::Square { ku, .. } | Form::Touching { ku, .. } = form {
            return Some(Self {
                torus,
                cyl,
                ti,
                ot,
                xt,
                yt,
                zt,
                big,
                small,
                ok,
                xk,
                yk,
                zk,
                rk,
                beta: fmath::atan2(ku[1], ku[0]),
                a2: 0.0,
                b2: 0.0,
                seat: Seat::of(at, zk, zk, -o.dot(zk), size),
                s: 1.0,
                ex: [0.0; 2],
                ey: [0.0; 2],
                c: [0.0; 2],
                kappa,
                form,
                touched: [false; 2],
                gaps: Gaps::default(),
                missed: [Missed::default(); 2],
                rounded: false,
                lean: 0.0,
                meets: sides,
            });
        }
        let apart = Apart::of([ot, ok], [zt, zk], [xt, yt]);
        let (c, d) = (apart.c, apart.d);
        let ex = [xk.dot(xt), xk.dot(yt)];
        let ey = [yk.dot(xt), yk.dot(yt)];
        let beta = fmath::atan2(c[0] * ey[0] + c[1] * ey[1], c[0] * ex[0] + c[1] * ex[1]);
        let gaps = Gaps::of(&apart, [big, small, rk]);
        Some(Self {
            torus,
            cyl,
            ti,
            ot,
            xt,
            yt,
            zt,
            big,
            small,
            ok,
            xk,
            yk,
            zk,
            rk,
            beta,
            a2: d * d + rk * rk,
            b2: 2.0 * d * rk,
            seat: Seat::of(at, zk, zt, -o.dot(zt), size),
            s: zk.dot(zt).signum(),
            ex,
            ey,
            c,
            kappa,
            form,
            touched: [false; 2],
            gaps,
            missed: [Missed::default(); 2],
            rounded: false,
            lean: if leans <= tilt {
                0.0
            } else {
                up(leans * travel)
            },
            meets: sides,
        })
    }

    /// [`Pair::of`] with the gap `gap` gives for the torus's tube radius.
    fn of_within(
        a: &'s Surface,
        b: &'s Surface,
        gap: impl Fn(f64) -> f64,
        stored: [f64; 2],
    ) -> Option<Self> {
        let small = match (a, b) {
            (Surface::Torus(t), _) | (_, Surface::Torus(t)) => t.minor().mm(),
            _ => return None,
        };
        Self::of(a, b, gap(small), Some(stored))
    }

    fn d(&self) -> f64 {
        fmath::hypot(self.c[0], self.c[1])
    }

    /// Whether the pair is its form's only to its numbers' own rounding (module docs, "Numbers
    /// that are rounded").
    fn is_read(&self) -> bool {
        match self.form {
            Form::Parallel => self.rounded,
            Form::Square { charge, .. } => charge > 0.0,
            Form::Touching { read, .. } => read,
        }
    }

    /// How far the form's curve between two points of a pair so read stands from either surface
    /// at most.
    fn stands_off(&self, a: &Pt, b: &Pt) -> f64 {
        match self.form {
            // it is monotone with `rho`: its most is at an end
            Form::Parallel => self.off_torus_at(a).max(self.off_torus_at(b)),
            Form::Square { charge, .. } | Form::Touching { charge, .. } => charge,
        }
    }

    /// Whether the extents (the torus's, the cylinder's) may hold some of the curves about a
    /// crossing of the spines that the numbers tell the tubes miss each other at (module docs,
    /// "Read at the nodes"): the form is not the pair's there. Those curves keep to `X` of that
    /// crossing's sign, from `sqrt((R - |c|)(R - |c| - 2 r))` to `R + r`, and to `Y` within `r` of
    /// `c`; the box of that, `pad` wider, is asked of the cylinder's length and of the torus's turn.
    ///
    /// Where the box reaches `X = 0` (`R - |c|` a hair over `2 r`) the curves about it may turn to
    /// either side of the torus, so its turn keeps nothing out and the length alone is asked.
    fn misses_within(&self, ext: [&Extent2d; 2], pad: f64) -> bool {
        let Form::Square { cu, g0, .. } = self.form else {
            return false;
        };
        // the least the numbers leave `R - |c|`
        let least = self.big - cu.abs() - self.cu_rounding();
        let near = (least * (least - 2.0 * self.rk)).max(0.0).sqrt() - pad;
        let far = self.big + self.small + pad;
        let wide = self.rk + pad;
        let Some(u) = self.zt.cross(self.zk).normalized() else {
            return true;
        };
        let u = u.as_vec();
        let [turn, long] = ext;
        [1.0, -1.0]
            .into_iter()
            .zip(self.meets)
            .filter(|&(_, open)| !open)
            .any(|(sign, _)| {
                let v = [near, far].map(|x| self.cyl.from_step(Point2::new(0.0, sign * x + g0)).y);
                if v[0].min(v[1]) > long.y_max() || v[0].max(v[1]) < long.y_min() {
                    return false;
                }
                if near.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                    return true;
                }
                // The torus's `u` of a direction from its centre: no centre is added, whose
                // rounding a small `X` would magnify.
                let turn_of = |l: Vec3| {
                    let t = fmath::atan2(l.dot(self.yt), l.dot(self.xt));
                    self.torus.from_step(Point2::new(t, 0.0)).x
                };
                // The angle about the torus's axis is monotone in `Y`, and in `X` on each side of
                // `Y = 0`, so the box's ends of it are at its corners. Each is within a quarter
                // turn of the spine's own direction, and is unwrapped about that.
                let mid = turn_of(self.zk * sign);
                let ends = [(cu - wide, true), (cu + wide, false)].map(|(y, low)| {
                    let x = if (y < 0.0) == low { near } else { far };
                    mid + wrap(turn_of(u * y + self.zk * (sign * x)) - mid, 1.0)
                });
                // a few units of each angle, each axis's products and the extent's own turns
                let room = 32.0 * f64::EPSILON * (1.0 + turn.x_min().abs().max(turn.x_max().abs()));
                let lo = ends[0].min(ends[1]) - room;
                let hi = ends[0].max(ends[1]) + room;
                let turns = (turn.x_max() - lo).floor();
                hi + turns >= turn.x_min()
            })
    }

    /// How far the numbers may stand from the offset drawn ([`cu_rounding`]).
    fn cu_rounding(&self) -> f64 {
        cu_rounding(self.ok - self.ot, self.big + self.small + self.rk)
    }

    /// Parallel axes: whether the numbers tell on which side of its level each extreme stands
    /// that is no node (`touched`): a tilt may take it across one no further off than that.
    fn sides_told(&self, touched: [bool; 2]) -> bool {
        self.gaps
            .over
            .into_iter()
            .zip(touched)
            .all(|(past, touched)| touched || self.lean == 0.0 || past.abs() > self.lean)
    }

    /// The closed form at the cylinder's angle `t`, on the curve `way`.
    fn at(&self, t: f64, way: Way) -> Pt {
        if let Form::Square {
            cu,
            cu_err,
            ku,
            charge,
            ..
        } = self.form
        {
            let mut q = self.at_square(t, way, [cu, cu_err], ku);
            if charge > 0.0 {
                q.fe = up(q.fe + charge);
            }
            return q;
        }
        if let Form::Touching {
            cu,
            delta,
            cu_err,
            charge,
            ..
        } = self.form
        {
            let mut q = self.at_touching(t, way, cu, [delta, cu_err]);
            if charge > 0.0 {
                q.fe = up(q.fe + charge);
            }
            return q;
        }
        let sigma = way.sigma;
        let (st, ct) = fmath::sin_cos(t);
        let q = [
            self.c[0] + self.rk * (ct * self.ex[0] + st * self.ey[0]),
            self.c[1] + self.rk * (ct * self.ex[1] + st * self.ey[1]),
        ];
        let rho = fmath::hypot(q[0], q[1]);
        let (big, small) = (self.big, self.small);
        if let Some(top) = self.beside(t) {
            return self.at_beside(t, way, rho, top);
        }
        let qq = (small - rho + big) * (small + rho - big);
        let w = sigma * qq.max(0.0).sqrt();
        // the cylinder's height of the torus's height `w`
        let v = (w + self.seat.lift) * self.s;
        let p = self.placed([ct, st], v);
        // its exact distances, from where it was placed
        let reach = self.reach(&p);
        let res = self.residual(&p);
        // The forward error of `w`: `rho` to a few units in its terms, each factor of `Q` to
        // that and its own sums, `Q` to their cross terms, and the root to `dq / |w|` or, at
        // a root near zero, `sqrt(dq)`; the placement adds its own rounding.
        let eps = f64::EPSILON;
        let e_rho = 4.0 * eps * (self.d() + 3.0 * self.rk) + 2.0 * eps * rho;
        let e_f = e_rho + 2.0 * eps * (small + rho + big);
        let (f1, f2) = (small - rho + big, small + rho - big);
        let dq = up(f1.abs() * e_f + f2.abs() * e_f + e_f * e_f + 2.0 * eps * qq.abs());
        let root = if w == 0.0 {
            dq.sqrt()
        } else {
            dq.sqrt().min(dq / w.abs())
        };
        let fe =
            up(root * (1.0 + 4.0 * eps) + 8.0 * eps * (w.abs() + self.seat.lift.abs() + reach));
        let (st, _) = self.steps(&p);
        Pt {
            t,
            way,
            w,
            p,
            st,
            sk: [t, v + self.seat.down],
            res,
            off: rho - big,
            fe,
        }
    }

    /// The gap of the node at the top (`top`) or the bottom, as computed, and its error.
    fn gap(&self, top: bool) -> (f64, f64) {
        let ([gt, gb], [et, eb]) = (self.gaps.gap, self.gaps.err);
        if top { (gt, et) } else { (gb, eb) }
    }

    /// What the ideal curve misses beside the node `top` (module docs, "Past the level");
    /// `None` where it cannot be bounded.
    fn overrun(&self, top: bool) -> Option<Missed> {
        let (gap, err) = self.gap(top);
        let over = up(err - gap);
        if over <= 0.0 {
            return Some(Missed::default());
        }
        // `sin(t* / 2)`, and `t* <= pi sin(t* / 2)`
        let half = up((over / (2.0 * self.b2)).sqrt() * (1.0 + 4.0 * f64::EPSILON));
        let angle = up(PI * half);
        if angle.partial_cmp(&0.5) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        let at = if top { 0.0 } else { PI };
        let j = self.jet_beside(Ivl::new(at - angle, at + angle), top)?;
        let round = 2.0 * self.rk * half;
        let reach = up((round * round + over * j.g).sqrt() * (1.0 + 4.0 * f64::EPSILON));
        Some(Missed { angle, reach })
    }

    /// How far the section stands from the touched node `top` at most: the height the gap
    /// parts it by, or what it misses past the level; infinite where that is not bounded.
    fn node_reach(&self, top: bool) -> f64 {
        self.overrun(top)
            .map_or(f64::INFINITY, |m| m.reach.max(self.node_height(top)))
    }

    /// The most the gap at the touched node `top` parts the section's height from the ideal
    /// curve's there; infinite where that is not bounded.
    fn node_height(&self, top: bool) -> f64 {
        let (gap, err) = self.gap(top);
        self.jet_beside(Ivl::from(if top { 0.0 } else { PI }), top)
            .map_or(f64::INFINITY, |j| up(((gap.abs() + err) * j.g).sqrt()))
    }

    /// Whether the extreme `top` is a node (module docs, "How wide a gap is a node"): its
    /// level within `tol`, and the height and the section's reach within three quarters of
    /// the `bar`.
    fn is_node(&self, top: bool, tol: f64, bar: f64) -> bool {
        let [outer, inner] = self.gaps.over;
        let past = if top { outer } else { inner };
        past.abs() <= tol && up(self.node_height(top) + self.node_reach(top)) <= 0.75 * bar
    }

    /// Whether the extreme `top` stands from its level by no more than the numbers' own
    /// rounding, `stored` that of the numbers the pair was given in: a node as far as they
    /// tell (module docs, "Numbers that are rounded").
    fn is_rounded_node(&self, top: bool, stored: f64) -> bool {
        let [outer, inner] = self.gaps.over;
        let past = if top { outer } else { inner };
        let far = self.d() + self.big + self.small + self.rk;
        past.abs() <= up(8.0 * f64::EPSILON * far + stored)
    }

    /// How far the ideal curve beside the touched node `top` stands from the torus at most
    /// where it is `j` (it lies on the cylinder): `(rho - R)^2 + w^2` is `r^2` but for the
    /// gap's `|g| G`, so the distance is within `|g| G / r`.
    fn off_torus(&self, j: &Beside, top: bool) -> f64 {
        let (gap, err) = self.gap(top);
        up((gap.abs() + err) * j.g / self.small * (1.0 + 4.0 * f64::EPSILON) + self.lean)
    }

    /// [`Pair::off_torus`] at the vertex `a`: its tilt alone where it is not beside a node.
    fn off_torus_at(&self, a: &Pt) -> f64 {
        self.beside(a.t).map_or(self.lean, |top| {
            self.jet_beside(Ivl::from(wrap(a.t - self.beta, TAU)), top)
                .map_or(f64::INFINITY, |j| self.off_torus(&j, top))
        })
    }

    /// The most the ideal curve over the span from `a` to `b` misses of the section past a
    /// touched node's level.
    fn missed_over(&self, a: f64, b: f64) -> f64 {
        [0.0, PI]
            .iter()
            .zip(self.missed)
            .filter(|&(&at, m)| {
                let [x, y] = [a, b].map(|t| wrap(t - self.beta - at, TAU));
                m.reach > 0.0
                    && (x.abs().min(y.abs()) <= m.angle || (x * y < 0.0 && (x - y).abs() < PI))
            })
            .fold(0.0, |most, (_, m)| m.reach.max(most))
    }

    /// For parallel axes, the touched node whose quarter turn holds the cylinder's angle `t`:
    /// `Some(true)` at `t = beta`, `Some(false)` at `beta + pi`.
    fn beside(&self, t: f64) -> Option<bool> {
        if self.form != Form::Parallel {
            return None;
        }
        let th = wrap(t - self.beta, TAU).abs();
        if self.touched[0] && th <= 0.5 * PI {
            Some(true)
        } else if self.touched[1] && th >= 0.5 * PI {
            Some(false)
        } else {
            None
        }
    }

    /// [`Pair::at`] beside a touched node (`top` as [`Pair::beside`]), from the factored
    /// form `Q = (g_t + 2 B sin^2(th / 2)) (g_b + 2 B cos^2(th / 2)) / D` (module docs,
    /// "Beside a node"), whose root keeps its relative accuracy where `Q` falls to zero, the
    /// node's own gap read as none: the ideal curve's point, `fe` its error against that curve
    /// ([`Pair::parted`] is that curve's from the section).
    fn at_beside(&self, t: f64, way: Way, rho: f64, top: bool) -> Pt {
        let eps = f64::EPSILON;
        let (big, small) = (self.big, self.small);
        let th = wrap(t - self.beta, TAU);
        let (sh, ch) = fmath::sin_cos(0.5 * th);
        let [gt, gb] = self.gaps.gap;
        let ft = if top { 0.0 } else { gt } + self.b2 * (2.0 * sh * sh);
        let fb = if top { gb } else { 0.0 } + self.b2 * (2.0 * ch * ch);
        let dd = (big + small + rho) * (rho + big - small);
        let qq = ft * fb / dd;
        let w = way.sigma * qq.max(0.0).sqrt();
        let (st, ct) = fmath::sin_cos(t);
        let v = (w + self.seat.lift) * self.s;
        let p = self.placed([ct, st], v);
        let reach = self.reach(&p);
        let res = self.residual(&p);
        // The root to 16 units of its own, and `th`'s rounding (`t - beta` and the half)
        // times the most `|w'|` about it; the placement adds its own rounding. Where the curve
        // turns back at `rho = R +- r` away from the node, `w'` has no bound; but two roots are no
        // farther apart than the root of what parts their squares: `Q`'s own change over the
        // rounding, `|Q'| <= B (|f_t| + |f_b| + Q (rho + R) / rho) / D`, twice that for all of
        // the stretch, and its factors' rounding.
        let e_th = up(2.0 * eps * (t.abs() + self.beta.abs() + TAU));
        let slope = self
            .jet_beside(Ivl::new(th - e_th, th + e_th), top)
            .map_or(f64::INFINITY, |j| j.w1);
        let b2 = self.b2.abs();
        let (sum, over) = (ft.abs() + fb.abs(), qq.abs() * (rho + big) / rho);
        let own = 4.0 * eps * (gt.abs() + gb.abs() + 2.0 * b2) * sum + 8.0 * eps * qq.abs() * dd;
        let root = (up(2.0 * b2 * (sum + over) * e_th + own) / dd).sqrt();
        let e_w = (16.0 * eps * w.abs() + slope * e_th).min(up(root));
        let fe = up(e_w + 8.0 * eps * (w.abs() + self.seat.lift.abs() + reach));
        let (stt, _) = self.steps(&p);
        Pt {
            t,
            way,
            w,
            p,
            st: stt,
            sk: [t, v + self.seat.down],
            res,
            off: rho - big,
            fe,
        }
    }

    /// How far the gap at the touched node `top` parts the section from the ideal curve where
    /// that is `j` (module docs, "Beside a node"); what it misses past the level is
    /// [`Pair::missed_over`]'s.
    fn parted(&self, j: &Beside, top: bool) -> f64 {
        height_apart(self.gap(top), j.g, j.least)
    }

    /// [`Pair::parted`] at the vertex `a`: none where it is not beside a touched node.
    fn parted_at(&self, a: &Pt) -> f64 {
        self.beside(a.t).map_or(0.0, |top| {
            self.jet_beside(Ivl::from(wrap(a.t - self.beta, TAU)), top)
                .map_or(f64::INFINITY, |j| self.parted(&j, top))
        })
    }

    /// Over the cylinder's angles `th` from `beta`, beside the node at `th = 0` (`top`) or
    /// at `pi`, enclosures of the ideal curve's (its touch exact) `|w'|` and `|w''|`, the
    /// most of `G` and the least of the ideal `|w|` (module docs, "Beside a node"); `None`
    /// where an enclosure is not finite or the other factor reaches zero.
    fn jet_beside(&self, th: Ivl, top: bool) -> Option<Beside> {
        let f = Ivl::from;
        let (one, two) = (f(1.0), f(2.0));
        let (s, c) = th.sin_cos();
        let (sh, ch) = (th * f(0.5)).sin_cos();
        let (a2, b2) = (f(self.a2), f(self.b2));
        let big = f(self.big);
        let (outer, inner) = (big + f(self.small), big - f(self.small));
        let rho2 = a2 + b2 * c;
        if !rho2.is_positive() {
            return None;
        }
        let rho = rho2.sqrt();
        // `w = sqrt(2 B) k sqrt(G)`, `G = n / D`: `k` the half angle's sine at the top, its
        // cosine at the bottom, `n` the other factor
        let (n, n1, n2, k, k1, k2) = if top {
            let n = f(self.gaps.gap[1]) + b2 * (one + c);
            (n, -(b2 * s), -(b2 * c), sh, ch * f(0.5), -(sh * f(0.25)))
        } else {
            let n = f(self.gaps.gap[0]) + b2 * (one - c);
            (n, b2 * s, b2 * c, ch, -(sh * f(0.5)), -(ch * f(0.25)))
        };
        let d = (outer + rho) * (rho + inner);
        let r1 = -(b2 * s) / (two * rho);
        let r2 = (-(b2 * c) - two * r1 * r1) / (two * rho);
        let rr = two * rho + two * big;
        let d1 = rr * r1;
        let d2 = two * r1 * r1 + rr * r2;
        let g = n / d;
        if !g.is_positive() {
            return None;
        }
        let g1 = (n1 - g * d1) / d;
        let g2 = (n2 - two * g1 * d1 - g * d2) / d;
        let q = g.sqrt();
        let q1 = g1 / (two * q);
        let q2 = (g2 - two * q1 * q1) / (two * q);
        let sb = (two * b2).sqrt();
        let w1 = sb * (k1 * q + k * q1);
        let w2 = sb * (k2 * q + two * k1 * q1 + k * q2);
        let least = (sb * k * q).mig();
        let j = Beside {
            w1: w1.mag(),
            w2: w2.mag(),
            g: g.hi,
            least,
        };
        (j.w1.is_finite() && j.w2.is_finite() && j.g.is_finite()).then_some(j)
    }

    /// How far `q` stands at most from the section's own point at its height, on its side of
    /// `rho = R` (parallel axes). [`Pt::fe`] is from the point at its angle, and where the curve
    /// turns back at `rho = R +- r` the angle's rounding moves that a long way along the curve;
    /// there the height tells the place. The section's `rho` at the height is within
    /// `e = res (2 r + res) / |rho - R|` of the point's, so the cosine of its angle on the cylinder
    /// within `c = e (2 rho + e) / B` (`rho^2 = A + B cos th`), and where `4 c <= sin^2 th` the angle
    /// within `2 c / |sin th|`: the sine keeps half of itself over it. Infinite otherwise.
    fn off_level(&self, q: &Pt) -> f64 {
        let eps = f64::EPSILON;
        let (rho, res) = (q.off + self.big, q.res);
        let e = res * (2.0 * self.small + res) / q.off.abs() + res + 8.0 * eps * (rho + self.big);
        let wide = self.d() + self.rk;
        let c = up((e * (2.0 * rho + e) + 32.0 * eps * wide * wide) / self.b2.abs());
        let sin = fmath::sin(wrap(q.t - self.beta, TAU)).abs()
            - 8.0 * eps * (q.t.abs() + self.beta.abs() + TAU);
        if self.lean > 0.0 || sin <= 0.0 || !c.is_finite() || 4.0 * c > sin * sin {
            return f64::INFINITY;
        }
        let placed = 8.0 * eps * (q.w.abs() + self.seat.lift.abs() + self.reach(&q.p));
        up((res + 2.0 * self.rk * c / sin + placed) * (1.0 + 16.0 * eps))
    }

    /// A bound on `|w''|` of the section over the cylinder's angles `th` from `beta` (parallel
    /// axes), from `w^2 = r^2 - (rho - R)^2`: infinite where `w` may fall to nothing.
    fn height_bend(&self, th: Ivl) -> f64 {
        let f = Ivl::from;
        let two = f(2.0);
        let (s, c) = th.sin_cos();
        let (b2, small) = (f(self.b2), f(self.small));
        let rho2 = f(self.a2) + b2 * c;
        if !rho2.is_positive() {
            return f64::INFINITY;
        }
        let rho = rho2.sqrt();
        let r1 = -(b2 * s) / (two * rho);
        let r2 = (-(b2 * c) - two * r1.square()) / (two * rho);
        let off = rho - f(self.big);
        let q = (small - off) * (small + off);
        if !q.is_positive() {
            return f64::INFINITY;
        }
        let w = q.sqrt();
        let w1 = off * r1 / w;
        let w2 = (r1.square() + off * r2 + w1.square()) / w;
        if w2.is_finite() {
            w2.mag()
        } else {
            f64::INFINITY
        }
    }

    /// A bound on `|p''|` in the walk's parameter from `a` to `b`, for square axes and equal radii (of
    /// a pair whose radii differ within the gap, the curve of the cylinder's radius on both): that of
    /// the whole curve ([`square_curvature`], [`Pair::touching_curvature`]), or of the span alone
    /// where the curve is a root of the cylinder's angle ([`Pair::root_over`]) and that is less.
    ///
    /// Beside a node a curve runs nearly straight, however sharply it turns at its neck, where the
    /// tubes all but touch; and there the normals' sine bounds no span. Held to the neck's curvature
    /// the spans beside the nodes were `5e-7` long, thousands of them, where the two stood `2e-6`
    /// apart (PF12570).
    fn bend_over(&self, a: &Pt, b: &Pt) -> f64 {
        let whole = match self.form {
            Form::Square { cu, cu_err, .. } => {
                square_curvature(self.big, up(cu.abs() + cu_err), self.rk)
            }
            Form::Touching { .. } => self.touching_curvature(self.way(a, b)),
            Form::Parallel => f64::INFINITY,
        };
        self.root_over(a, b).map_or(whole, |r| r.bend.min(whole))
    }

    /// The curve from `a` to `b` where it is a root `X^2 = F` of the cylinder's angle with `F =
    /// scale (rest + 2 r cos tau)`, enclosed in intervals: a square pair's, where `rho - R` is `r_k
    /// cos tau` or its negative over a whole piece and so `F = (R - c)(R + c + 2 r_k cos tau)` or `(R +
    /// c)(R - c - 2 r_k cos tau)`, and a secant's near loop, `F = (R - |c|)(R + |c| + 2 r_k sign(c)
    /// cos tau)`. `X'' = (F'' - F'^2 / (2 F)) / (2 X)`. `None` for any other curve, where `F` may fall to
    /// nothing, and between two nodes.
    fn root_over(&self, a: &Pt, b: &Pt) -> Option<Root> {
        let f = Ivl::from;
        let way = self.way(a, b);
        if way.s == 0.0 && matches!(self.form, Form::Square { .. }) {
            // from a node to a node: neither says which piece
            return None;
        }
        let from = wrap(a.t - self.beta, TAU);
        let to = from + wrap(b.t - a.t, TAU);
        let (scale, rest, r) = match self.form {
            Form::Square { cu, cu_err, .. } => {
                let c = Ivl::new(cu - cu_err, cu + cu_err);
                let (sum, less) = (f(self.big) + c, f(self.big) - c);
                if way.s * fmath::cos(0.5 * (from + to)) > 0.0 {
                    (less, sum, self.rk)
                } else {
                    (sum, less, -self.rk)
                }
            }
            Form::Touching {
                cu, delta, cu_err, ..
            } if delta != 0.0 && way.s == 0.0 => {
                let c = Ivl::new(cu.abs() - cu_err, cu.abs() + cu_err);
                let (sum, less) = (f(self.big) + c, f(self.big) - c);
                (less, sum, self.rk.copysign(cu))
            }
            Form::Touching { .. } | Form::Parallel => return None,
        };
        let pad = 8.0 * f64::EPSILON * (a.t.abs() + b.t.abs() + self.beta.abs() + TAU);
        let (s, c) = Ivl::new(from.min(to) - pad, from.max(to) + pad).sin_cos();
        let twice = f(2.0) * f(r);
        let slope = scale * twice;
        let square = scale * (rest + twice * c);
        if !square.is_positive() {
            return None;
        }
        let x = square.sqrt();
        let first = slope * s;
        let bend = (slope * c + first.square() / (f(2.0) * square)) / (f(2.0) * x);
        bend.is_finite().then(|| Root {
            bend: up(self.rk + bend.mag()),
            x: x.lo,
            off: (f(self.rk) * c).mig(),
        })
    }

    /// How far the section of a square pair whose radii differ within the gap, or whose cylinder's axis
    /// stands up to `h` off the torus's plane, is at most from the form's curve from `a` to `b`, that of the
    /// cylinder's radius on both and no height: nothing where the pair is that one.
    ///
    /// With `e = |r^2 - r_k^2| + |h| (2 r_k + |h|)`, `r^2 - Z^2` is within `e` of `(r_k cos tau)^2`.
    /// Where that square is more than `e` all over the span the section has a point at each angle,
    /// its `rho` within `g = e / (r_k |cos tau|)`, and `rho^2 - Y^2` within `d = g (2 (R + r_k) + g)`,
    /// of the curve's, so `X` within `d / X`.
    ///
    /// Else `g = sqrt(e)`, and where the section has no point at an angle it has one, on `rho = R`,
    /// no farther on than where `r_k |cos tau| = g`: `pi g / 2` round the cylinder at most, with `Y`
    /// and `rho` each within `g`, so `rho^2 - Y^2` within `2 d`. Infinite where `4 d` is not less than
    /// `X^2`, or `g` not less than half of `r_k`.
    fn off_equal(&self, h: f64, a: &Pt, b: &Pt) -> f64 {
        let (small, rk) = (self.small, self.rk);
        let e = (small + rk) * (small - rk).abs() + h.abs() * (2.0 * rk + h.abs());
        if e == 0.0 {
            return 0.0;
        }
        let Some(root) = self.root_over(a, b) else {
            return f64::INFINITY;
        };
        let e = up(e);
        let whole = root.off * root.off > 2.0 * e;
        let g = up(if whole { e / root.off } else { e.sqrt() });
        let d = up(g * (2.0 * (self.big + rk) + g));
        // the negation holds for NaN too
        if !(4.0 * d < root.x * root.x && g < 0.5 * rk) {
            return f64::INFINITY;
        }
        let apart = up(d / root.x);
        let section = if whole { apart } else { 1.6 * g + 2.0 * apart };
        up(section * (1.0 + 16.0 * f64::EPSILON))
    }

    /// The cylinder's point at the cosine and sine `[ct, st]` of its angle, `v` up its axis from the seat.
    fn placed(&self, [ct, st]: [f64; 2], v: f64) -> Point3 {
        self.seat.foot + (self.xk * ct + self.yk * st) * self.rk + self.zk * v
    }

    /// `p`'s exact distances to the torus and to the cylinder (rounding included).
    fn residual(&self, p: &Point3) -> f64 {
        let (big, small) = (self.big, self.small);
        let l = *p - self.ot;
        let (x, y, h) = (l.dot(self.xt), l.dot(self.yt), l.dot(self.zt));
        let rp = fmath::hypot(x, y);
        let dt = (fmath::hypot(rp - big, h) - small).abs();
        let m = *p - self.seat.foot;
        let radial = m - self.zk * m.dot(self.zk);
        let dk = (radial.length() - self.rk).abs();
        up(dt.max(dk) + 64.0 * f64::EPSILON * self.reach(p))
    }

    /// The largest magnitude among `p`'s coordinates, the radii and 1.
    fn reach(&self, p: &Point3) -> f64 {
        [p.x, p.y, p.z, self.big + self.small, self.rk]
            .iter()
            .fold(1.0_f64, |m, x| m.max(x.abs()))
    }

    /// `p`'s STEP angles on the torus, and its distance from the torus's axis.
    fn steps(&self, p: &Point3) -> ([f64; 2], f64) {
        let l = *p - self.ot;
        let (x, y, h) = (l.dot(self.xt), l.dot(self.yt), l.dot(self.zt));
        let rp = fmath::hypot(x, y);
        ([fmath::atan2(y, x), fmath::atan2(h, rp - self.big)], rp)
    }

    /// [`Pair::at`] with the axes square (module docs): `o` is `[cu, cu_err]` of [`Form::Square`]. The
    /// point is of the pair of the cylinder's radius on both, in one plane, so `rho - R` is
    /// `+- r cos tau` itself, which keeps its digits at a node. What parts the two is each span's to
    /// charge ([`Pair::off_equal`]).
    ///
    /// Of the pair's own numbers it is a root of `r^2` less `Z^2`, which loses half of its digits there:
    /// `X` is bounded to 5.7e-6 for a tube of 31 on a bend of 1046, past the bar (PF7390). Its curves
    /// turn aside from the node besides, by `sqrt(2 r h)` for a height `h`, and the first span took a
    /// bend from that which the curve through the node has not (PF12570).
    fn at_square(&self, t: f64, way: Way, o: [f64; 2], ku: [f64; 2]) -> Pt {
        let [cu, cu_err] = o;
        let (big, rk) = (self.big, self.rk);
        let (st, ct) = fmath::sin_cos(t);
        let eu = ct * ku[0] + st * ku[1];
        let y = cu + rk * eu;
        // `rho - R`: the root on its piece's sign, nothing at a node
        let rr = rk * eu.abs();
        let off = way.s * rr;
        let rho = big + off;
        let ff = (rho - y) * (rho + y);
        let x = way.sigma * ff.max(0.0).sqrt();
        let v = x + self.seat.lift;
        let p = self.placed([ct, st], v);
        let res = self.residual(&p);
        let reach = self.reach(&p);
        // The forward error of `X`: `Y` to `cu`'s own error, it and `rho` to a few units in their
        // terms, `F = (rho - Y)(rho + Y)` to its factors' errors and cross term, and the root to
        // `dF / |X|` or `sqrt(dF)`; the placement adds its own rounding.
        let eps = f64::EPSILON;
        let e_y = up(cu_err + 4.0 * eps * (cu.abs() + rk));
        let e_rr = 4.0 * eps * rk;
        let e_rho = if way.s == 0.0 {
            0.0
        } else {
            up(e_rr * (1.0 + 4.0 * eps) + 2.0 * eps * rho)
        };
        let e_f = e_rho + e_y + 2.0 * eps * (rho + y.abs());
        let df =
            up((rho - y).abs() * e_f + (rho + y).abs() * e_f + e_f * e_f + 2.0 * eps * ff.abs());
        let root = if x == 0.0 {
            df.sqrt()
        } else {
            df.sqrt().min(df / x.abs())
        };
        let fe =
            up(root * (1.0 + 4.0 * eps) + 8.0 * eps * (x.abs() + self.seat.lift.abs() + reach));
        let (stt, _) = self.steps(&p);
        Pt {
            t,
            way,
            w: x,
            p,
            st: stt,
            sk: [t, v + self.seat.down],
            res,
            off,
            fe,
        }
    }

    /// [`Pair::at`] for [`Form::Touching`] (module docs, "Touching", "Secant"): on the meridian
    /// circle or a near loop (`way.s` zero, `way.sigma` the sign of `X`) `t` is the cylinder's
    /// angle; on the crossing loop it is `beta + pi / 2 + phi`, the loop's angle `phi` from
    /// `X = 0` beside `tau = pi / 2`. `d` is `[delta, cu_err]`.
    fn at_touching(&self, t: f64, way: Way, cu: f64, d: [f64; 2]) -> Pt {
        let eps = f64::EPSILON;
        let (big, rk) = (self.big, self.rk);
        let [delta, cu_err] = d;
        let (tc, x, e_t) = if way.s == 0.0 && delta == 0.0 {
            (t, 0.0, 0.0)
        } else if way.s == 0.0 {
            // a near loop: `X^2 = (R - |c|)(R + |c| + 2 r sign(c) cos tau)`, `R - |c|` exact
            // (Sterbenz) against `cu` as computed
            let (st, ct) = fmath::sin_cos(t);
            let [ku0, ku1] = self.ku();
            let cos_tau = ct * ku0 + st * ku1;
            let dd = big - cu.abs();
            let k = big + cu.abs();
            let ff = dd * (k + 2.0 * rk * cu.signum() * cos_tau);
            let x = way.sigma * ff.max(0.0).sqrt();
            // `F`'s forward error: `cos tau` to a few units, `R + |c|` to its rounding and
            // `cu`'s, the sum and product their own; `R - |c|` stands `cu_err` from the
            // surfaces' own, which moves `F` by that times the other factor
            let e_in = cu_err + 2.0 * eps * k + 8.0 * eps * rk + 2.0 * eps * (k + 2.0 * rk);
            let df = up(dd * e_in + cu_err * (k + 2.0 * rk) + 2.0 * eps * ff.abs());
            let root = if x == 0.0 {
                df.sqrt()
            } else {
                df.sqrt().min(df / x.abs())
            };
            (t, x, up(root * (1.0 + 4.0 * eps)))
        } else {
            let phi = t - self.beta - 0.5 * PI;
            let (sp, cp) = fmath::sin_cos(phi);
            // `cos tau = sign(c) (delta - (1 + delta) sin^2 phi)`, `sin tau = cos phi
            // sqrt((1 + delta)(1 - delta + (1 + delta) sin^2 phi))`: at `delta = 0` the
            // touching loop's `-sign(c) sin^2 phi` and `cos phi sqrt(1 + sin^2 phi)` to the bit
            let one = 1.0 + delta;
            let cos_tau = cu.signum() * (delta - one * (sp * sp));
            let sin_tau = cp * (one * (1.0 - delta + one * (sp * sp))).sqrt();
            let tau = fmath::atan2(sin_tau, cos_tau);
            // `X = sqrt(2 r (1 + delta)(R + |c|)) sin phi`, `2 sqrt(R r)` touching
            let lobe = if delta == 0.0 {
                2.0 * (big * rk).sqrt()
            } else {
                (2.0 * rk * one * (big + cu.abs())).sqrt()
            };
            // `cu`'s error at the same `phi`: `delta`'s is `e / 2 r`, the lobe's `lobe (e / (4 r (1 +
            // delta)) + e / (2 (R + |c|)))`, many times `e` for a slim tube, and `cos tau`'s `cos^2 phi e / 2 r`, so
            // `r tau`'s at most `e / (2 sqrt((1 + delta)(1 - delta + (1 + delta) sin^2 phi)))`; a hundredth over
            // for the change of these over `e`
            let under = one * (1.0 - delta + one * (sp * sp)) - 4.0 * cu_err / rk;
            let moved = if cu_err == 0.0 {
                0.0
            } else if under > 0.0 {
                let far = lobe * (0.25 / (rk * one) + 0.5 / (big + cu.abs()));
                1.01 * cu_err * (far + 0.5 / under.sqrt())
            } else {
                f64::INFINITY
            };
            // `phi`'s rounding times the loop's speed (`|X'| <= lobe`, `|tau'| <=
            // sqrt(2 (1 + delta)) <= 1.5 + delta`), `tau`'s own few units, and `delta`'s rounding,
            // which moves the loop by about `r` times its own
            let e_phi = up(2.0 * eps * (t.abs() + self.beta.abs() + PI));
            let e = up(e_phi * (lobe + (1.5 + delta) * rk)
                + 8.0 * eps * rk * (1.0 + tau.abs())
                + if delta == 0.0 {
                    0.0
                } else {
                    4.0 * eps * rk + moved + 2.0 * eps * lobe
                });
            (self.beta + tau, lobe * sp, e)
        };
        let (st, ct) = fmath::sin_cos(tc);
        let v = x + self.seat.lift;
        let p = self.placed([ct, st], v);
        let res = self.residual(&p);
        let reach = self.reach(&p);
        let fe = up(e_t + 8.0 * eps * (rk + x.abs() + self.seat.lift.abs() + reach));
        let (stt, _) = self.steps(&p);
        Pt {
            t,
            way,
            w: x,
            p,
            st: stt,
            sk: [tc, v + self.seat.down],
            res,
            off: 0.0,
            fe,
        }
    }

    /// `a`'s parameter on the walk's curve between `a` and `b`: its `t`, but for a secant
    /// pair's node (module docs, "Secant") on a crossing loop span, the node's place on the
    /// loop, `beta + pi / 2 + phi` with `phi` the node's `+- atan(sqrt delta)` or `pi -+`
    /// that (a node's `t` is its cylinder's angle, `tau = +- pi / 2`, the loop's `phi = 0`
    /// or `pi` only where the pair touches).
    fn on_way(&self, a: &Pt, b: &Pt) -> f64 {
        let Form::Touching { delta, .. } = self.form else {
            return a.t;
        };
        if delta == 0.0 || a.way.s != 0.0 || self.way(a, b).s == 0.0 {
            return a.t;
        }
        let n = fmath::atan(delta.sqrt());
        let up_node = wrap(a.t - self.beta, TAU) > 0.0;
        let phi = match (up_node, a.way.sigma > 0.0) {
            (true, true) => n,
            (false, true) => PI - n,
            (false, false) => PI + n,
            (true, false) => TAU - n,
        };
        self.beta + 0.5 * PI + phi
    }

    /// The cylinder's `x_k`, `y_k` along `u`, for square axes (else nothing).
    fn ku(&self) -> [f64; 2] {
        match self.form {
            Form::Square { ku, .. } | Form::Touching { ku, .. } => ku,
            Form::Parallel => [0.0; 2],
        }
    }

    /// For [`Form::Touching`], a bound on `|p''|` in the walk's parameter along `way`.
    ///
    /// Touching (`delta` zero): `r` on the meridian circle; on the crossing loop
    /// `|X''| <= 2 sqrt(R r)` and the circle's part `r e(tau(phi))`, whose
    /// `Y = -r sin^2 phi` and `Z = r cos phi sqrt(1 + sin^2 phi)` have second derivatives
    /// within `2 r` and `3.5 r` (module docs, "Touching"), rounded up.
    ///
    /// Secant (module docs, "Secant"): on a near loop `r + |X''|`, `X^2 = F = (R - |c|)(K +
    /// 2 r sign(c) cos tau)`, `K = R + |c|`, with `|F'|, |F''| <= m = 2 r (R - |c|)` and
    /// `F >= (R - |c|)(K - 2 r)`, so `|X''| <= m / (2 X) + m^2 / (4 X^3)`. On the crossing
    /// loop `|X''| <= L = sqrt(2 r (1 + delta) K)`, `Y`'s part `r (1 + delta) 2 |cos 2 phi|`,
    /// and `Z = r cos phi h`, `h = sqrt(A + B sin^2 phi)`, `A = (1 + delta)(1 - delta)`, `B =
    /// (1 + delta)^2`: `|Z''| <= r (h + 2 |h'| + |h''|)` with `h <= sqrt(2 (1 + delta))`,
    /// `|h'| <= sqrt B` and `|h''| <= 2 B / sqrt A`.
    fn touching_curvature(&self, way: Way) -> f64 {
        let rk = self.rk;
        let eps = f64::EPSILON;
        let (cu, cu_err, delta) = match self.form {
            Form::Touching {
                cu, cu_err, delta, ..
            } => (cu, cu_err, delta),
            Form::Square { .. } | Form::Parallel => (0.0, 0.0, 0.0),
        };
        if delta == 0.0 {
            return if way.s == 0.0 {
                up(rk)
            } else {
                up(2.0 * (self.big * rk).sqrt() * (1.0 + 4.0 * eps) + 6.0 * rk)
            };
        }
        let pad = 1.0 + 16.0 * eps;
        let dd = self.big - cu.abs();
        let k = self.big + cu.abs();
        if way.s == 0.0 {
            let m = 2.0 * rk * (dd + cu_err) * pad;
            let fmin = (dd - cu_err) * (k - cu_err - 2.0 * rk) * (1.0 - 8.0 * eps);
            if fmin.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return f64::INFINITY;
            }
            let x = fmin.sqrt() * (1.0 - 2.0 * eps);
            up((rk + m / (2.0 * x) + m * m / (4.0 * x * x * x)) * pad)
        } else {
            // the most of `delta`
            let most = delta + 0.5 * cu_err / rk;
            let one = 1.0 + most;
            let lobe = (2.0 * rk * one * (k + cu_err)).sqrt();
            let a = one * (1.0 - most) * (1.0 - 4.0 * eps);
            if a.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return f64::INFINITY;
            }
            let z2 = (2.0 * one).sqrt() + 2.0 * one + 2.0 * one * one / a.sqrt();
            up((lobe + 2.0 * rk * one + rk * z2) * pad)
        }
    }

    /// The curve between two points of one piece: for parallel axes the side of the torus's
    /// plane their heights' sum is on (one of them may be on the plane), for square axes the
    /// first one's (a node's way is not its piece's, so the other's where it is a node).
    fn way(&self, a: &Pt, b: &Pt) -> Way {
        match self.form {
            Form::Parallel => Way::side(if a.w + b.w >= 0.0 { 1.0 } else { -1.0 }),
            Form::Square { .. } | Form::Touching { .. } => {
                if a.way.s == 0.0 {
                    b.way
                } else {
                    a.way
                }
            }
        }
    }

    /// The torus's normal and the cylinder's at `p` (each its length from the axis's circle or
    /// line, sign free); the torus's is zero on its axis.
    fn normals(&self, p: &Pt) -> [Vec3; 2] {
        let l = p.p - self.ot;
        let (x, y, h) = (l.dot(self.xt), l.dot(self.yt), l.dot(self.zt));
        let rp = fmath::hypot(x, y);
        let m = p.p - self.seat.foot;
        let nk = m - self.zk * m.dot(self.zk);
        if rp == 0.0 {
            return [Vec3::new(0.0, 0.0, 0.0), nk];
        }
        let radial = (self.xt * x + self.yt * y) / rp;
        [radial * (rp - self.big) + self.zt * h, nk]
    }

    /// The unit normals' sine at `p` (sign free).
    fn sine(&self, p: &Pt) -> f64 {
        let [nt, nk] = self.normals(p);
        let (lt, lk) = (nt.length(), nk.length());
        if lt == 0.0 || lk == 0.0 {
            return 0.0;
        }
        (nt.cross(nk).length() / (lt * lk)).min(1.0)
    }
}

/// A level against an extreme of `rho`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Level {
    /// The extreme passes it: crossed at an angle.
    Over,
    /// Within the tolerance: touched, a node.
    Touch,
    /// It does not reach it.
    Under,
}

/// The walks' loops, their nodes' `delta`s and the touches' (each with its extreme's gap to
/// its level).
type Walks = (Vec<Vec<Seg>>, Vec<(f64, f64)>, Vec<(f64, f64)>);

/// The walks of the closed form (module docs): each a closed loop of stretches, with the
/// `delta`s of the nodes on it: `tol` the gap of a touch that no curve passes, `node` whether
/// the greatest (`true`) or the least is a node ([`Pair::is_node`]).
fn walks(p: &Pair<'_>, tol: f64, node: impl Fn(bool) -> bool) -> Result<Walks, ()> {
    let d = p.d();
    let (hi, lo) = (d + p.rk, (d - p.rk).abs());
    let (inner, outer) = (p.big - p.small, p.big + p.small);
    // Wholly in the hole or wholly outside: empty, or a touch at the extreme.
    if hi < inner - tol || lo > outer + tol {
        return Ok((Vec::new(), Vec::new(), Vec::new()));
    }
    if hi <= inner + tol {
        return Ok((Vec::new(), Vec::new(), vec![(0.0, (hi - inner).abs())]));
    }
    if lo >= outer - tol {
        return Ok((Vec::new(), Vec::new(), vec![(PI, (lo - outer).abs())]));
    }
    let level = |past: f64, top: bool| {
        if node(top) {
            Level::Touch
        } else if (past > 0.0) == top {
            Level::Over
        } else {
            Level::Under
        }
    };
    let [past_outer, past_inner] = p.gaps.over;
    let top = level(past_outer, true);
    let bottom = level(past_inner, false);
    let cross = |l: f64| {
        let k = (l * l - p.a2) / p.b2;
        if k.abs() > 1.0 {
            Err(())
        } else {
            Ok(fmath::acos(k))
        }
    };
    let dp = if top == Level::Over {
        cross(outer)?
    } else {
        0.0
    };
    let dm = if bottom == Level::Over {
        cross(inner)?
    } else {
        PI
    };
    let seg = |side: f64, sigma: f64, d0: f64, d1: f64| Seg {
        side,
        way: Way::side(sigma),
        d0,
        d1,
    };
    let loops = match (top == Level::Over, bottom == Level::Over) {
        (false, false) => [1.0, -1.0]
            .iter()
            .map(|&s| vec![seg(-1.0, s, PI, 0.0), seg(1.0, s, 0.0, PI)])
            .collect(),
        (true, true) => [1.0, -1.0]
            .iter()
            .map(|&side| vec![seg(side, 1.0, dp, dm), seg(side, -1.0, dm, dp)])
            .collect(),
        (true, false) => vec![vec![
            seg(1.0, 1.0, dp, PI),
            seg(-1.0, 1.0, PI, dp),
            seg(-1.0, -1.0, dp, PI),
            seg(1.0, -1.0, PI, dp),
        ]],
        (false, true) => vec![vec![
            seg(1.0, 1.0, 0.0, dm),
            seg(1.0, -1.0, dm, 0.0),
            seg(-1.0, -1.0, 0.0, dm),
            seg(-1.0, 1.0, dm, 0.0),
        ]],
    };
    let mut nodes = Vec::new();
    if top == Level::Touch {
        nodes.push((0.0, past_outer.abs()));
    }
    if bottom == Level::Touch {
        nodes.push((PI, past_inner.abs()));
    }
    Ok((loops, nodes, Vec::new()))
}

/// Cuts each loop at its nodes: the stretch boundaries where `delta` is a node's.
fn pieces(loops: &[Vec<Seg>], nodes: &[f64]) -> Vec<(Vec<Seg>, Option<[usize; 2]>)> {
    let at_node = |x: f64| nodes.iter().position(|n| *n == x);
    let mut out = Vec::new();
    for lp in loops {
        let n = lp.len();
        let cuts: Vec<usize> = (0..n)
            .filter(|&i| lp.get(i).is_some_and(|s| at_node(s.d0).is_some()))
            .collect();
        let Some(&first) = cuts.first() else {
            out.push((lp.clone(), None));
            continue;
        };
        let mut cur: Vec<Seg> = Vec::new();
        let mut start = 0;
        for k in 0..n {
            let i = (first + k) % n;
            let Some(s) = lp.get(i) else { continue };
            if k > 0 && cuts.contains(&i) {
                let end = at_node(s.d0).unwrap_or(0);
                out.push((core::mem::take(&mut cur), Some([start, end])));
            }
            if cur.is_empty() {
                start = at_node(s.d0).unwrap_or(0);
            }
            cur.push(*s);
        }
        let end = lp.get(first).and_then(|s| at_node(s.d0)).unwrap_or(start);
        out.push((cur, Some([start, end])));
    }
    out
}

struct Ctx<'a> {
    p: &'a Pair<'a>,
    /// Bounds of `|S_uu|`, `|S_uv|`, `|S_vv|` of the torus's and the cylinder's uv, at every
    /// uv.
    d2: [[f64; 3]; 2],
    bar: f64,
    /// The nodes' points, and how far the true curves may stand from each beyond its own
    /// error (a touched node's gap read to rounding).
    nodes: Vec<Pt>,
    node_reach: Vec<f64>,
}

impl Walk for Ctx<'_> {
    fn at(&self, t: f64, way: Way) -> Pt {
        self.p.at(t, way)
    }

    fn way(&self, a: &Pt, b: &Pt) -> Way {
        self.p.way(a, b)
    }

    fn bar(&self) -> f64 {
        self.bar
    }

    fn normals(&self, a: &Pt) -> [Vec3; 2] {
        self.p.normals(a)
    }

    fn base(&self) -> f64 {
        self.p.beta
    }

    fn swapped(&self) -> bool {
        self.p.ti == 1
    }

    fn place(&self, a: &Pt, b: &Pt) -> f64 {
        self.p.on_way(a, b)
    }

    // The touching pair's meridian circle: the surfaces touch all along it (module docs,
    // "Touching"). A pair read as touching within its gap (`ideal` above zero) is a contact
    // on every curve: its true curves are two loops that avoid the nodes, which the circle
    // and the crossing loop only stand within the reach of, so no point of either is a
    // crossing (wt-review-1: points beside the nodes with no intersection within their
    // bound); each is within its bound of both surfaces. A pair read so to its numbers' own
    // rounding is a crossing wherever its spans prove one ([`Walk::told`]).
    fn contact(&self, vs: &[RunPt]) -> bool {
        match self.p.form {
            Form::Touching { ideal, read, .. } if ideal > 0.0 && !read => true,
            Form::Touching { delta, .. } => delta == 0.0 && vs.iter().all(|v| v.pt.way.s == 0.0),
            Form::Parallel | Form::Square { .. } => false,
        }
    }

    fn told(&self) -> bool {
        !self.p.is_read()
    }

    fn read_across(&self) -> f64 {
        match self.p.form {
            Form::Parallel => self.p.lean,
            Form::Square { charge, .. } => charge,
            Form::Touching { ideal, .. } => ideal,
        }
    }

    fn uvs(&self, a: &Pt) -> [Point2; 2] {
        [
            self.p.torus.from_step(Point2::new(a.st[0], a.st[1])),
            self.p.cyl.from_step(Point2::new(a.sk[0], a.sk[1])),
        ]
    }

    /// The periods of the torus's uv and the cylinder's.
    fn periods(&self) -> [[f64; 2]; 2] {
        [[1.0, 1.0], [TAU * self.p.rk, f64::INFINITY]]
    }

    fn span(&self, a: &Pt, b: &Pt) -> Bounds {
        let (ua, ub) = (self.uvs(a), self.uvs(b));
        let on = zip3(
            ua,
            ub,
            zip2(self.periods(), self.d2, |q, d| (q, d)),
            |x, y, (q, [muu, muv, mvv])| {
                let (du, dv) = (wrap(y.x - x.x, q[0]).abs(), wrap(y.y - x.y, q[1]).abs());
                let bend = up(muu * du * du + 2.0 * muv * du * dv + mvv * dv * dv);
                up(0.125 * bend + a.res.max(b.res))
            },
        );
        let eps = up(on[0] + on[1]);
        // a height so far up the cylinder is itself rounded: of the pcurve alone, no distance to the wall
        let slip = 4.0 * f64::EPSILON * self.p.seat.down.abs();
        let len = (b.p - a.p).length();
        let s0 = self.p.sine(a).min(self.p.sine(b));
        let mut to = f64::INFINITY;
        if s0 > 0.0 {
            let reach = 2.0 * eps / s0;
            let m = s0 - self.p.kappa * (len + reach);
            if m >= 0.5 * s0 {
                to = up(on[1] + eps / m);
            }
        }
        let mut cross = to;
        for (n, reach) in self.nodes.iter().zip(&self.node_reach) {
            let r = (a.p - n.p).length().max((b.p - n.p).length());
            to = to.min(up(2.0 * on[1] + r + n.fe + reach));
        }
        // Square axes with equal radii: each curve is smooth in the cylinder's angle, so
        // the chord leaves it by at most `curv dt^2 / 8`, the ends' own errors added (module
        // docs, "Beside a node"); this holds through a node, where the normals' sine does not.
        let curv = match self.p.form {
            Form::Square { .. } | Form::Touching { .. } => self.p.bend_over(a, b),
            Form::Parallel => f64::INFINITY,
        };
        if curv.is_finite() {
            let equal = match self.p.form {
                Form::Square { h, .. } => self.p.off_equal(h, a, b),
                Form::Touching { .. } | Form::Parallel => 0.0,
            };
            let dt = wrap(self.place(b, a) - self.place(a, b), TAU).abs();
            to = to.min(up(on[1] + 0.125 * curv * dt * dt + a.fe.max(b.fe) + equal));
        }
        // Parallel axes within a quarter turn of a touched node: the ideal curve's signed
        // root is smooth through it (module docs, "Beside a node"), so the chord leaves it by
        // at most `(r_k + |w''|) dt^2 / 8`; the vertices stand within their errors of it, and
        // the section within the gap's reach.
        if let (Some(top), Some(_)) = (self.p.beside(a.t), self.p.beside(b.t))
            && self.p.beside(a.t) == self.p.beside(b.t)
            && let Some(j) = self.beside_span(a, b, top)
        {
            let dt = wrap(b.t - a.t, TAU).abs();
            let chord = 0.125 * (self.p.rk + j.w2) * dt * dt;
            let truth = if self.p.rounded {
                self.p.off_torus(&j, top)
            } else {
                self.p.parted(&j, top).max(self.p.missed_over(a.t, b.t))
            };
            to = to.min(up(on[1] + chord + a.fe.max(b.fe) + truth));
        }
        // On one stretch `rho` is monotone, so where it stays on one side of `R` the height
        // is monotone too: the curve over the span lies between the ends' heights on the
        // cylinder, within their spread of the chord's helix (module docs).
        if self.p.form == Form::Parallel && a.off * b.off > 0.0 && a.w * b.w >= 0.0 {
            // The section's own heights are the vertices' to their errors and, beside a node,
            // what parts it from the ideal curve there.
            let missed = self.p.missed_over(a.t, b.t);
            let least = up(on[1] + (b.w - a.w).abs() + a.fe + b.fe + missed);
            if least < to {
                let apart = if self.p.rounded {
                    // `G` is monotone with `rho`: its most is at an end
                    self.p.off_torus_at(a).max(self.p.off_torus_at(b))
                } else {
                    self.p.parted_at(a) + self.p.parted_at(b)
                };
                to = to.min(up(least + apart));
            }
        }
        // Of a pair read as its form's to rounding, the bounds above but the sine's are to the
        // form's curve, whose points stand within `d` of both surfaces: a crossing of the two is
        // within `2 d / m` of each, `m` the least sine about it (module docs, "Crossings of a pair
        // so read").
        if self.p.is_read() {
            let d = self.p.stands_off(a, b);
            if s0 > 0.0 {
                let m = s0 - self.p.kappa * (len + to + 4.0 * d / s0);
                if m >= 0.5 * s0 {
                    cross = cross.min(up(to + 2.0 * d / m));
                }
            }
        } else {
            cross = to;
        }
        let on = [on[0], up(on[1] + slip)];
        Bounds { on, to, cross }
    }

    // Of the form's curve itself (module docs, "Where a curve runs"): a point's error is its own
    // rounding, without what parts the form's curve from the section of a pair read as the form's.
    fn course(&self, a: &Pt, b: &Pt, fine: bool) -> Course {
        let p = self.p;
        let own = |q: &Pt| {
            let node = self.nodes.iter().any(|n| n.t == q.t && n.p == q.p);
            if node { p.at(q.t, q.way).fe } else { q.fe }
        };
        let fe = own(a).max(own(b));
        let dt = wrap(self.place(b, a) - self.place(a, b), TAU).abs();
        let arc = 0.125 * dt * dt;
        let (mut long, mut ends) = (f64::INFINITY, f64::INFINITY);
        let (mut round, mut up_or_down) = (false, false);
        let (off, touch) = match p.form {
            Form::Touching { delta, charge, .. } => {
                let way = p.way(a, b);
                let bend = arc * p.bend_over(a, b);
                let touch = way.s == 0.0 && delta == 0.0;
                (bend + (fe - charge).max(0.0), touch)
            }
            Form::Square { charge, .. } => {
                (arc * p.bend_over(a, b) + (fe - charge).max(0.0), false)
            }
            Form::Parallel => {
                // the height over the span, from its change where it only rises or only falls
                // (the place where it falls to nothing is of either sign, to its rounding)
                let level = a.w.abs() <= own(a) || b.w.abs() <= own(b);
                let steady = a.off * b.off > 0.0 && (a.w * b.w >= 0.0 || level);
                let mut rise = if steady {
                    (b.w - a.w).abs()
                } else {
                    f64::INFINITY
                };
                // the cylinder's angle goes on evenly; its height, and with `rho` the angle round
                // the torus's tube, one way
                (round, up_or_down) = (true, steady);
                // no two points farther apart than all the way round and all the way up
                long = up(rise + p.rk * dt + 2.0 * fe);
                let (near, other) = (p.beside(a.t), p.beside(b.t));
                if fine || !steady {
                    let bend = match near {
                        Some(top) if near == other => {
                            self.beside_span(a, b, top).map_or(f64::INFINITY, |j| j.w2)
                        }
                        _ => {
                            let th = wrap(a.t - p.beta, TAU);
                            let to = th + wrap(b.t - a.t, TAU);
                            p.height_bend(Ivl::new(th.min(to), th.max(to)))
                        }
                    };
                    rise = rise.min(arc * bend);
                }
                // where the ideal curve beside a node gives way to the section
                let step = if near == other {
                    0.0
                } else {
                    p.parted_at(a) + p.parted_at(b)
                };
                if fine && steady {
                    ends = p.off_level(a).max(p.off_level(b));
                }
                (arc * p.rk + rise + step + fe, false)
            }
        };
        Course {
            off: up(off * (1.0 + 16.0 * f64::EPSILON)),
            long,
            still: [[touch, false], [false, touch]],
            steady: [[false, up_or_down], [round, up_or_down]],
            ends,
        }
    }
}

impl Ctx<'_> {
    /// [`Pair::jet_beside`] over the span from `a` to `b` beside the node `top`.
    fn beside_span(&self, a: &Pt, b: &Pt, top: bool) -> Option<Beside> {
        let p = self.p;
        let th0 = wrap(a.t - p.beta, TAU);
        let th1 = th0 + wrap(b.t - a.t, TAU);
        let (lo, hi) = (th0.min(th1), th0.max(th1));
        if top {
            return p.jet_beside(Ivl::new(lo, hi), true);
        }
        // about `pi`: the span read in `[0, 2 pi)`
        let (lo, hi) = (wrap(lo - PI, TAU) + PI, wrap(hi - PI, TAU) + PI);
        (lo <= hi).then(|| p.jet_beside(Ivl::new(lo, hi), false))?
    }
}

/// Where a ring torus and a cylinder on parallel or square axes meet within the extents (module
/// docs); `None` for any other pair, or where the closed form cannot meet `bar` (the
/// general method answers then). `stored` is the rounding of the numbers the pair was given
/// in ([`stored`]), before any move into a frame of its own.
pub(super) fn closed(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    (tol, stored): (f64, f64),
    bar: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    // A touch within this gap of its level (a node of parallel axes: [`Pair::is_node`]) puts
    // the curve within a quarter of the bar of the node (`sqrt((2 r + gap) gap)`); a wider one
    // is two curves the steps resolve.
    let gap = |small: f64| tol.min(bar * bar / (32.0 * small));
    let Some(mut p) = Pair::of_within(a, b, gap, [stored, bar]) else {
        return Ok(None);
    };
    if p.form == Form::Parallel && p.d() <= tol {
        return Ok(None);
    }
    let ext = if p.ti == 0 { [ae, be] } else { [be, ae] };
    if p.misses_within(ext, bar) {
        return Ok(None);
    }
    let gap = gap(p.small);
    let (cuts, node_specs, touch_gaps) = match p.form {
        Form::Parallel => {
            let node = |top| p.is_node(top, tol, bar) || p.is_rounded_node(top, stored);
            let Ok((loops, node_gaps, touch_gaps)) = walks(&p, gap, node) else {
                return Ok(None);
            };
            let node_ds: Vec<f64> = node_gaps.iter().map(|n| n.0).collect();
            let specs: Vec<(f64, Way, f64)> = node_gaps
                .iter()
                .map(|&(dl, g)| (p.beta + dl, Way::side(0.0), g))
                .collect();
            (pieces(&loops, &node_ds), specs, touch_gaps)
        }
        Form::Square { .. } => {
            let Some((cuts, specs)) = square_pieces(&p, gap) else {
                return Ok(None);
            };
            (cuts, specs, Vec::new())
        }
        Form::Touching { .. } => {
            let (cuts, specs) = touching_pieces(&p);
            (cuts, specs, Vec::new())
        }
    };
    if p.form == Form::Parallel {
        p.touched = [0.0, PI].map(|e| node_specs.iter().any(|n| n.0 == p.beta + e));
        let [top, bottom] = p.touched;
        if (p.lean > 0.0 && !(top || bottom)) || !p.sides_told(p.touched) {
            return Ok(None);
        }
        p.rounded = p.lean > 0.0
            || (top && !p.is_node(true, tol, bar))
            || (bottom && !p.is_node(false, tol, bar));
        let missed = |touched: bool, top: bool| {
            if touched && !p.rounded {
                p.overrun(top)
            } else {
                Some(Missed::default())
            }
        };
        let (Some(top), Some(bottom)) = (missed(top, true), missed(bottom, false)) else {
            return Ok(None);
        };
        p.missed = [top, bottom];
    }
    // The quadrics' own second-partial bounds, which hold at every uv (PF1723: the NURBS
    // forms' hulls gave a whole-turn cylinder 6412 where its own is about `1.11 / r_k`).
    let d2 = [p.torus.second_partials_most(), p.cyl.second_partials_most()];
    // the nodes: for parallel axes the extreme's angle, on the torus's plane
    let node_pts: Vec<Pt> = node_specs
        .iter()
        .map(|&(t, way, g)| {
            let mut q = p.at(t, way);
            q.fe = if p.rounded {
                up(q.fe + g + p.lean)
            } else {
                let reach = p.beside(t).map_or(0.0, |top| p.node_reach(top));
                up(q.fe + touch_reach(p.small, g).max(reach))
            };
            q
        })
        .collect();
    // beside a touched node, how far the true curves may stand from the node (module docs,
    // "Beside a node")
    let node_reach: Vec<f64> = node_specs
        .iter()
        .map(|&(t, _, _)| match p.beside(t) {
            Some(top) if !p.rounded => p.node_reach(top),
            _ => 0.0,
        })
        .collect();
    let cx = Ctx {
        p: &p,
        d2,
        bar,
        nodes: node_pts.clone(),
        node_reach,
    };
    let touches: Vec<Pt> = touch_gaps
        .iter()
        .map(|&(dl, _)| p.at(p.beta + dl, Way::side(0.0)))
        .collect();
    traced(&cx, cuts, &node_pts, &touches, ext, [a, b], budget, stop)
}

/// The refusal of a pair the general method spent its own most on and [`closed`] declined: the ring
/// whole, middle and breadth.
pub(super) fn ceiling(a: &Surface, b: &Surface) -> SsiError {
    let (at, size) = [a, b]
        .iter()
        .find_map(|s| match s {
            Surface::Torus(t) => {
                let breadth = 2.0 * (t.major().mm() + t.minor().mm());
                Some((t.frame().origin(), breadth))
            }
            _ => None,
        })
        .unwrap_or((Point3::ORIGIN, f64::INFINITY));
    SsiError::Ceiling {
        at,
        size: Length::from_mm(size),
    }
}

/// How far the places of `a` and `b` may be rounded in the numbers they are given in: a place
/// drawn, turned and moved is a few sums of numbers its own size, each a half unit in the last
/// place of it (four units taken for the two places together). Asked of the surfaces as given:
/// a move into a frame of the pair's own is exact, and leaves the rounding in while the
/// numbers that show it go.
pub(super) fn stored(a: &Surface, b: &Surface) -> f64 {
    let size = |s: &Surface| match s {
        Surface::Torus(t) => t.frame().origin().to_vec().length(),
        Surface::Cylinder(c) => c.frame().origin().to_vec().length(),
        _ => 0.0,
    };
    up(4.0 * f64::EPSILON * (size(a) + size(b)))
}

/// How far a curve within `g` of a touch of tubes of radius `r` stands from the node or the
/// touching curve (`sqrt((2 r + g) g)`, rounded up): the reach [`closed`] grows a node's error
/// by, and a touching pair read within its gap each point's.
fn touch_reach(r: f64, g: f64) -> f64 {
    ((2.0 * r + g) * g).sqrt() * (1.0 + 4.0 * f64::EPSILON)
}

/// A bound on `|p''(t)|` along every curve of a square pair with equal radii `r_k` (module
/// docs, "Beside a node"): `r_k` for the circle plus `|X''|`, from `X^2 = F`,
/// `|X''| <= |F''| / (2 X) + F'^2 / (4 X^3)`, with `F >= (R - |c|)(R - |c| - 2 r_k)` and
/// `|F'|, |F''| <= 2 r_k (R + |c|)`, each rounded up.
fn square_curvature(big: f64, cu: f64, rk: f64) -> f64 {
    let lo = (big - cu.abs()) * (big - cu.abs() - 2.0 * rk) * (1.0 - 8.0 * f64::EPSILON);
    if lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return f64::INFINITY;
    }
    let x = lo.sqrt() * (1.0 - 2.0 * f64::EPSILON);
    let df = up(2.0 * rk * (big + cu.abs()));
    up(rk + df / (2.0 * x) + df * df / (4.0 * x * x * x))
}

/// The pieces of a square pair (module docs), node to node, and its four nodes' angles,
/// curves and gaps: `None` where the radii are further apart than `gap` (no node; the general
/// method answers).
type SquarePieces = (Vec<(Vec<Seg>, Option<[usize; 2]>)>, Vec<(f64, Way, f64)>);

/// [`SquarePieces`] of `p`, nodes within `gap` of a touch.
fn square_pieces(p: &Pair<'_>, gap: f64) -> Option<SquarePieces> {
    let g = (p.small - p.rk).abs();
    if g > gap {
        return None;
    }
    let half = 0.5 * PI;
    let mut cuts = Vec::new();
    let mut specs = Vec::new();
    for sigma in [1.0, -1.0] {
        // the nodes at `tau = pi/2` and `-pi/2` on this side
        let up_ix = specs.len();
        specs.push((p.beta + half, Way { sigma, s: 0.0 }, g));
        specs.push((p.beta - half, Way { sigma, s: 0.0 }, g));
        for s in [1.0, -1.0] {
            let way = Way { sigma, s };
            let seg = |d0: f64, d1: f64| Seg {
                side: 1.0,
                way,
                d0,
                d1,
            };
            cuts.push((vec![seg(-half, half)], Some([up_ix + 1, up_ix])));
            cuts.push((vec![seg(half, PI + half)], Some([up_ix, up_ix + 1])));
        }
    }
    Some((cuts, specs))
}

/// The pieces of a touching pair (module docs, "Touching"), node to node, and its two nodes
/// (`tau = +- pi / 2`, on the meridian circle's way): the circle's two halves, and the
/// crossing loop's two halves (`X` of one sign each), each on the loop's angle.
///
/// For a secant pair (`delta` above zero, module docs "Secant") its four nodes (`tau = +-
/// pi / 2` on each near loop, `X` of either sign): each near loop's two halves on the
/// cylinder's angle, and the crossing loop's four pieces on its angle, cut at the nodes'
/// `phi = +- atan(sqrt delta)` and `pi -+` that: the two long ones (`X` of one sign each)
/// and the two short ones through `X = 0`.
fn touching_pieces(p: &Pair<'_>) -> SquarePieces {
    let half = 0.5 * PI;
    let delta = match p.form {
        Form::Touching { delta, .. } => delta,
        Form::Square { .. } | Form::Parallel => 0.0,
    };
    let circle = Way { sigma: 1.0, s: 0.0 };
    let lobe = Way { sigma: 1.0, s: 1.0 };
    let seg = |way: Way, d0: f64, d1: f64| Seg {
        side: 1.0,
        way,
        d0,
        d1,
    };
    if delta == 0.0 {
        let specs = vec![(p.beta + half, circle, 0.0), (p.beta - half, circle, 0.0)];
        let cuts = vec![
            (vec![seg(circle, -half, half)], Some([1, 0])),
            (vec![seg(circle, half, PI + half)], Some([0, 1])),
            (vec![seg(lobe, half, PI + half)], Some([0, 1])),
            (vec![seg(lobe, PI + half, TAU + half)], Some([1, 0])),
        ];
        return (cuts, specs);
    }
    let below = Way {
        sigma: -1.0,
        s: 0.0,
    };
    // nodes 0, 1 on the near loop with `X > 0` at `tau = pi/2`, `-pi/2`; 2, 3 with `X < 0`
    let specs = vec![
        (p.beta + half, circle, 0.0),
        (p.beta - half, circle, 0.0),
        (p.beta + half, below, 0.0),
        (p.beta - half, below, 0.0),
    ];
    let n = fmath::atan(delta.sqrt());
    let cuts = vec![
        (vec![seg(circle, -half, half)], Some([1, 0])),
        (vec![seg(circle, half, PI + half)], Some([0, 1])),
        (vec![seg(below, -half, half)], Some([3, 2])),
        (vec![seg(below, half, PI + half)], Some([2, 3])),
        (vec![seg(lobe, half + n, PI + half - n)], Some([0, 1])),
        (vec![seg(lobe, PI + half - n, PI + half + n)], Some([1, 3])),
        (vec![seg(lobe, PI + half + n, TAU + half - n)], Some([3, 2])),
        (
            vec![seg(lobe, TAU + half - n, TAU + half + n)],
            Some([2, 0]),
        ),
    ];
    (cuts, specs)
}

/// A touching pair's crossing loop (module docs, "Touching") as its nodes see it: through
/// both nodes, leaving each along the cylinder's axis, and in the plane square to the torus's
/// axis it stands towards the torus's axis by exactly `coefficient X^2` at `X` along `axis`
/// from the node (`Y - c = -sign(c) r sin^2 phi`, `X = 2 sqrt(R r) sin phi`). Read by the
/// checker's fan holds (row PF2206).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TouchingLoop {
    /// The nodes, on the torus's top and bottom circles.
    pub nodes: [Point3; 2],
    /// The cylinder's axis, unit.
    pub axis: Vec3,
    /// The unit direction from the torus's axis through the nodes, square to both axes.
    pub out: Vec3,
    /// `1 / (4 R)`.
    pub coefficient: f64,
}

/// The crossing loop of a torus and a cylinder that touch along a meridian (module docs,
/// "Touching": the equalities exact); `None` for any other pair.
#[must_use]
pub fn touching_loop(a: &Surface, b: &Surface) -> Option<TouchingLoop> {
    let p = Pair::of(a, b, 0.0, None)?;
    let Form::Touching { cu, delta, .. } = p.form else {
        return None;
    };
    if delta != 0.0 {
        return None;
    }
    let u = p.zt.cross(p.zk).normalized()?.as_vec();
    let c = p.ot + u * cu;
    Some(TouchingLoop {
        nodes: [c + p.zt * p.small, c - p.zt * p.small],
        axis: p.zk,
        out: u * cu.signum(),
        coefficient: 0.25 / p.big,
    })
}

/// Whether the pair is this module's and its curves meet a tangency (a node, or a touch
/// within the gap of its level): `None` for any other pair. A pair without one is
/// transversal everywhere, which the general method traces with far fewer vertices, so it
/// answers first there and the closed form only where it refuses (80 BL15s-perf as built).
///
/// Parallel axes whose circle comes within `tol`, how far a fitted curve may stand from the
/// true one, of a level without touching it are the closed form's too ([`near_level`], row PF7795).
///
/// The extents are asked only of a pair read as the form's at one of its crossings and not at the
/// other ([`Pair::misses_within`]): the form answers what lies about the first.
pub(super) fn tangent(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    (tol, stored): (f64, f64),
    bar: f64,
) -> Option<bool> {
    let p = Pair::of_within(
        a,
        b,
        |small| tol.min(bar * bar / (32.0 * small)),
        [stored, bar],
    )?;
    if p.misses_within(if p.ti == 0 { [ae, be] } else { [be, ae] }, bar) {
        return None;
    }
    let gap = tol.min(bar * bar / (32.0 * p.small));
    match p.form {
        // square axes: the closed form only where the radii meet in nodes
        Form::Square { .. } => return square_pieces(&p, gap).map(|_| true),
        // the tubes touch along the meridian, nodes on it
        Form::Touching { .. } => return Some(true),
        Form::Parallel => {}
    }
    if p.d() <= tol {
        return None;
    }
    let (_, nodes, touches) = {
        let node = |top| p.is_node(top, tol, bar) || p.is_rounded_node(top, stored);
        walks(&p, gap, node).ok()?
    };
    let touched = [0.0, PI].map(|e| nodes.iter().any(|n| n.0 == e));
    if (p.lean > 0.0 && nodes.is_empty()) || !p.sides_told(touched) {
        return None;
    }
    Some(!nodes.is_empty() || !touches.is_empty() || near_level(&p, tol))
}

/// Whether an extreme of the cylinder's circle, `d + r_k` or `|d - r_k|`, stands within `tol`
/// of a level `R -+ r` (parallel axes). The curves turn there in a knee, whose radius falls to
/// zero with the miss, and the general method cannot tell the point from a node: it cut its
/// curves there or marched through by whether a square about it was resolved, which the
/// extents' last digits decided. A round of 0.6 ended `4e-8` off tangent of a cylinder of 42
/// (`round_end_near_tangent`), its extents `4e-10` apart, was cut in one and marched in the
/// other, a tenth off the knee's radius. The closed form's points are the knee's own.
///
/// perf: under Sample the closed form's curves hold some fifteen times the sampled march's knots
/// there (1,934 for 122 to 142), about half the proved march's (PF7795).
fn near_level(p: &Pair<'_>, tol: f64) -> bool {
    let d = p.d();
    [d + p.rk, (d - p.rk).abs()].into_iter().any(|extreme| {
        [p.big - p.small, p.big + p.small]
            .into_iter()
            .any(|level| (extreme - level).abs() <= tol)
    })
}

#[cfg(test)]
mod tests {
    //! The bound on what parts the section from the ideal curve beside a node, itself
    //! ([`Pair::parted`]).

    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    /// The review's 1222xL: a torus of 10 and 1 and a post of radius 10.875 on an axis 0.125
    /// from its own, the post's farthest line 2^-46 past the torus's equator, or as far short.
    /// At the angle `4 s` from the node (`s = sqrt(|g| / 2B)`, the section starting near `2 s`)
    /// the ideal height is `2 sqrt(e)` and the section's `sqrt(3 e)` past the equator and
    /// `sqrt(5 e)` short of it: 4.517e-8 apart past it, where `e / 2H` says 4.215e-8. Heights
    /// from the factored form, `H^2 = 2B sin^2(th / 2) G` and `h^2 = H^2 + g G`.
    #[test]
    fn a_section_under_the_ideal_curve_is_within_what_parts_them() {
        let (big, small, d) = (10.0, 1.0, 0.125);
        let torus = Torus::new(
            Frame::WORLD,
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap();
        for past in [1.0, -1.0] {
            let rk = 10.875 + past * fmath::powi(2.0, -46);
            let frame = Frame::new(
                Point3::new(d, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let post = Cylinder::new(frame, Length::from_mm(rk), Sense::Forward).unwrap();
            let (a, b) = (Surface::Torus(torus), Surface::Cylinder(post));
            let pair = Pair::of(&a, &b, 0.0, None).unwrap();
            // the exact gap, `(R + r)^2 - (d + rk)^2` with the sum's excess `2^-46`
            let excess = past * fmath::powi(2.0, -46);
            let gap = -excess * (22.0 + excess);
            assert!((pair.gap(true).0 - gap).abs() <= 1e-12 * gap.abs());
            // `(H - h, H)` at `th`
            let truth = |th: f64| {
                let (half, _) = fmath::sin_cos(0.5 * th);
                let fall = 2.0 * pair.b2 * half * half;
                let (outer, inner) = (big + small, big - small);
                let rho = ((d + rk) * (d + rk) - fall).sqrt();
                let g = (rho * rho - inner * inner) / ((outer + rho) * (rho + inner));
                let (ideal, e) = ((fall * g).sqrt(), gap * g);
                let section = (fall * g + e).max(0.0).sqrt();
                (e.abs() / (ideal + section), ideal)
            };
            let s = (gap.abs() / (2.0 * pair.b2)).sqrt();
            let at = 4.0 * s;
            let bound = |lo: f64, hi: f64| {
                pair.parted(&pair.jet_beside(Ivl::new(lo, hi), true).unwrap(), true)
            };
            let (off, ideal) = truth(at);
            let e = off * (ideal + (ideal - past * off));
            assert!((at - 9.59e-7).abs() < 1e-9 && (ideal / e.sqrt() - 2.0).abs() < 1e-3);
            if past > 0.0 {
                assert!((off - 4.517e-8).abs() < 1e-11, "{off}");
                assert!((e / (2.0 * ideal) - 4.215e-8).abs() < 1e-11);
            }
            // exact where the section is under the ideal curve; over it `h >= H` is all that is
            // used, `(1 + sqrt 2) / 2` loose at the most, at `2 s`
            let loose = if past > 0.0 { 1.001 } else { 1.21 };
            let said = bound(at, at);
            assert!(off <= said && said <= loose * off, "{past}: {off}, {said}");
            // short spans on either side of it, and from it out to where the gap is nothing
            for (lo, hi) in [
                (3.0 * s, at),
                (at, 5.0 * s),
                (0.99 * at, at),
                (at, 1.01 * at),
                (2.01 * s, 2.2 * s),
                (at, 1e3 * s),
            ] {
                let said = bound(lo, hi);
                for i in 0..=64 {
                    let th = lo + (hi - lo) * f64::from(i) / 64.0;
                    let (off, _) = truth(th);
                    assert!(off <= said, "{past}: {lo} to {hi} at {th}: {off}, {said}");
                }
                // the bound is the near end's: no looser than that
                assert!(said <= loose * truth(lo).0, "{past}: {lo} to {hi}: {said}");
            }
            // through the node and over it: the root of `e` alone
            assert!(bound(0.0, at) >= e.sqrt() * (1.0 - 1e-12));
        }
    }

    /// A rod that stands `2e-6` off the inside of a ring's hole, up it or through it (a secant of its
    /// centre circle): over every span the bound holds against the curve's second differences, on
    /// each side of the tube, and beside a node, where the curve runs nearly straight, it does not know
    /// of the neck's (PF12570).
    #[test]
    fn a_square_pairs_bend_is_that_of_the_span() {
        for (big, rk, cu) in [
            (2.0, 0.5, 0.999_998),
            (2.0, 0.5, -0.999_998),
            (2.0, 0.5, 0.25),
            (3.5, 2.0, 0.500_002),
            (3.5, 2.0, -0.500_002),
        ] {
            let (big_mm, rk_mm) = (Length::from_mm(big), Length::from_mm(rk));
            let ring = Torus::new(Frame::WORLD, big_mm, rk_mm, Sense::Forward).unwrap();
            let axis = Frame::new(Point3::new(0.0, cu, 0.0), Vec3::X, Vec3::Y).unwrap();
            let rod = Cylinder::new(axis, rk_mm, Sense::Forward).unwrap();
            let (a, b) = (Surface::Torus(ring), Surface::Cylinder(rod));
            let pair = Pair::of(&a, &b, 0.0, None).unwrap();
            let (sides, most) = match pair.form {
                Form::Square { cu, .. } => (vec![1.0, -1.0], square_curvature(big, cu, rk)),
                Form::Touching { .. } => {
                    let near = Way { sigma: 1.0, s: 0.0 };
                    (vec![0.0], pair.touching_curvature(near))
                }
                Form::Parallel => panic!("{cu}: parallel"),
            };
            assert!(cu.abs() == 0.25 || most > 1e6, "{cu}: {most:e}");
            for (from, s) in [-0.5, 0.5]
                .into_iter()
                .flat_map(|x| sides.iter().map(move |s| (x, *s)))
            {
                let way = Way { sigma: 1.0, s };
                let over = |lo: f64, hi: f64| pair.bend_over(&pair.at(lo, way), &pair.at(hi, way));
                for (lo, hi) in [
                    (0.0, 1e-3),
                    (0.0, 0.1),
                    (0.3, 0.5),
                    (0.49, 0.51),
                    (0.9, 1.0),
                ] {
                    let [lo, hi] = [lo, hi].map(|x| pair.beta + PI * (from + x));
                    let said = over(lo, hi);
                    let h = (0.01 * (hi - lo)).min(1e-5);
                    for i in 1..100 {
                        let t = lo + (hi - lo) * f64::from(i) / 100.0;
                        let x = |t: f64| pair.at(t, way).w;
                        let bend = (x(t - h) - 2.0 * x(t) + x(t + h)) / (h * h);
                        assert!(
                            bend.abs() <= said * (1.0 + 1e-6) + 1e-3,
                            "{cu} {s} at {t}: {bend:e}, {said:e}"
                        );
                    }
                }
                let end = pair.beta + PI * from;
                let beside = over(end, end + 1e-3);
                assert!(beside < 20.0, "{cu} {s}: {beside:e}");
            }
        }
    }

    /// Radii a rounding or a few hundred of them apart, either way, and an axis as little off the ring's
    /// plane: from each angle of the walk's curve the section's own nearest point by hand, at the angle or on
    /// `rho = R` where it starts, is no farther than the bound says; and the bound is no looser than the root
    /// of what parts the squares asks for.
    #[test]
    fn a_pair_a_rounding_off_equal_radii_stands_off_their_curve_by_the_bound() {
        let (big, rk, cu) = (2.0, 0.5, 0.999_998);
        let mm = Length::from_mm;
        let axis = Frame::new(Point3::new(0.0, cu, 0.0), Vec3::X, Vec3::Y).unwrap();
        let b = Surface::Cylinder(Cylinder::new(axis, mm(rk), Sense::Forward).unwrap());
        for (apart, h) in [
            (-1.7e-16, 0.0),
            (2.3e-16, 0.0),
            (-2e-13, 0.0),
            (2e-13, 0.0),
            (0.0, 1e-13),
            (0.0, -1e-13),
            (1e-15, 1e-13),
        ] {
            let small = rk + apart;
            let ring = Torus::new(Frame::WORLD, mm(big), mm(small), Sense::Forward).unwrap();
            let a = Surface::Torus(ring);
            let pair = Pair::of(&a, &b, 1e-12, None).unwrap();
            assert!(matches!(pair.form, Form::Square { .. }), "{apart:e}");
            // `r^2 - Z^2`, by its factors
            let square = |t: f64| {
                let (sin, cos) = fmath::sin_cos(t);
                let own = rk * cos;
                own * own + (small - rk) * (small + rk) - h * (2.0 * rk * sin + h)
            };
            // the place at `tau` round the cylinder and along it, `rho - R` as given
            let place = |tau: f64, rr: f64| {
                let (y, rho) = (cu + rk * fmath::cos(tau), big + rr);
                (tau, ((rho - y) * (rho + y)).sqrt())
            };
            for (node, s) in [
                (-0.5 * PI, 1.0),
                (-0.5 * PI, -1.0),
                (0.5 * PI, 1.0),
                (0.5 * PI, -1.0),
            ] {
                let way = Way { sigma: 1.0, s };
                for (lo, hi) in [
                    (0.0, 2e-6),
                    (0.0, 0.01),
                    (1e-5, 1e-3),
                    (0.1, 0.5),
                    (1.0, 1.2),
                ] {
                    let at = |t: f64| pair.at(pair.beta + node + t, way);
                    let said = pair.off_equal(h, &at(lo), &at(hi));
                    for i in 0..=100 {
                        let t = lo + (hi - lo) * f64::from(i) / 100.0;
                        let mut to = node + t;
                        // on from the node to where the section starts
                        let mut step = 1e-9;
                        while square(to) < 0.0 {
                            to += step;
                            step *= 1.01;
                        }
                        let own = place(to, s * square(to).max(0.0).sqrt());
                        let ideal = place(node + t, s * rk * fmath::cos(node + t).abs());
                        assert!((ideal.1 - at(t).w).abs() <= 1e-14, "{apart:e} {h:e} {t:e}");
                        let off = fmath::hypot(rk * (own.0 - ideal.0), own.1 - ideal.1);
                        assert!(
                            off <= said + 1e-8 * f64::from(to > node + t) + 4e-15,
                            "{apart:e} {h:e} {s} {t:e}: {off:e}, {said:e}"
                        );
                    }
                    let most = 20.0 * (2.0 * rk * (apart.abs() + h.abs())).sqrt();
                    assert!(
                        said <= most,
                        "{apart:e} {h:e} {s} {lo:e}: {said:e}, {most:e}"
                    );
                }
            }
        }
    }

    /// The denominator doubles only for a gap proved not negative.
    #[test]
    fn twice_the_least_height_needs_a_gap_proved_not_negative() {
        let near = |x: f64, y: f64| (x - y).abs() <= 1e-12 * y;
        // e = 3, least = 2: 3 / 4 above zero; 3 / (2 + 1) below it
        assert!(near(height_apart((3.0, 0.0), 1.0, 2.0), 0.75));
        assert!(near(height_apart((-3.0, 0.0), 1.0, 2.0), 1.0));
        // within its error of zero it may be either: e = 1 + 2
        assert!(near(height_apart((1.0, 2.0), 1.0, 2.0), 1.0));
        // no least height, or one under the root: the root
        for least in [0.0, 1.0] {
            assert!(near(height_apart((-4.0, 0.0), 1.0, least), 2.0));
        }
    }
}
