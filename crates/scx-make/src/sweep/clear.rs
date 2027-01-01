// Written for solidcorex. Apache-2.0.
//! Whether a profile carried rigidly along a path keeps clear of itself where the path comes
//! back near itself (PF2805): the guard of the oblique plain sweep, along lines and arcs
//! (`along`, PF1046) and along a free-form path (`scx_paths::sweep_point_path`, PF2693); and
//! of the square plain sweep (`ends::plain`, PF4127), where a verdict of "not proved apart"
//! sweeps the path in halves and unites them instead of refusing. There `a = 1` (the section
//! square to the path) and the walls' axis rules (`TightArc`, module `bent`) hold each piece
//! unfolded, as the fold rules do for an oblique one.
//!
//! The fold rules (`along`'s `crosses_one_way`, `scx_paths`' bend rule read through the
//! lean) prove each wall crosses its carried plane one way: locally the sections stack and do
//! not fold. They say nothing of a path that leaves and comes back: an oblique profile
//! sticks out along the path by up to `r sin(theta)` past its section, so its start cap can
//! run into the tube coming back (cs-review-1's back-loop, Full's `FacesCross`). The pin
//! skins such a path unchecked.
//!
//! **The sections.** The profile moves rigidly: the rotation-minimising frame `M(s)` carries
//! its point `q` to `p(s) + M(s) (q - p0)`, `p0` the path's start. So every section lies in
//! the ball of radius `R` (the profile's farthest point from `p0`) about `p(s)`, in the
//! carried plane of unit normal `n(s) = M(s) n0`, and `n . t = a` stays the start's
//! (`a = |n0 . t0|`, the lean's inverse) since both turn together.
//!
//! **Pairs of stretches.** The path is cut into stretches (lines, arcs of at most a quarter
//! turn, free-form spans between the skin's stations), held in a tree; pairs of parts of it
//! are proved apart by the first of these that holds, else split (the larger part first) and
//! tried again:
//!
//! - **One exact piece.** Two parts of one line or arc piece: a line translates a planar
//!   section it crosses one way, and an arc of under a whole turn turns it about an axis whose
//!   circles each cross the section's plane once only where every section point crosses it
//!   the same way (which the fold rule proved): no two sections of one piece meet.
//! - **Local** (the fold rule's reach). Fix a point `X` and let `h(s) = n(s) . (X - c(s))`,
//!   `c(s)` the carried plane's origin: `X` lies on section `s` only where `h(s) = 0`.
//!   Differentiating, `h' = kappa (B x n) . (X - p(s)) - n . t`, so `|h'| >= a - kappa |X -
//!   p(s)|`. Over a stretch of the path (the whole of it from the first part's start to the
//!   second's end) within a box of diameter `D` and curvature at most `kappa`, a point of a
//!   section there is within `R + D` of every point of it, so `h` is strictly monotone and has
//!   one zero while `kappa (R + D) < a`: sections there do not meet. This covers the part of the path the fold rule already holds together.
//!   Tighter (PF3443): with `X = p(s1) + M(s1) w + o' n(s1)` on section `s1` (`w` the profile
//!   point's offset in its plane from the foot of `p0`, at most `W`, the section's width;
//!   `|o'| = o` the start's distance from the plane), `(B x n(s)) . n(s1)` is at most the
//!   normals' turn between `s` and `s1`, at most `kappa L`, so `|(B x n) . (X - p(s))| <= W +
//!   o min(kappa L, 1) + D`, and `R` there may be read as `W + o min(kappa L, 1)`. A profile
//!   drawn ahead of the path (carried back from beside it) has `R` past the arc's radius but
//!   `W` within it.
//! - **Bent window** (PF2825; the whole path in one plane of unit normal `B`). The local
//!   rule's `R + D` lets through only a sliver of path near the fold limit. In a plane the
//!   frame turns about `B` with the tangent (`n' = kappa B x n`, `kappa` signed), so `c = B .
//!   n`, a point's height `z = B . (X - p)`, `o = n . (c - p)` and `beta = (B x n) . t` stay
//!   put, and `f(s) = (B x n) . (X - p(s))` has `f' = kappa (c z - o - h) - beta`: `f` is
//!   linear in `s` but for `e Phi` (`e = c z - o`, `Phi` the tangent's turn) and the integral
//!   of `kappa h`. Should `X` lie on the sections at `s1 < s2`, `h(s1) = h(s2) = 0`, `|f| <= R`
//!   at both, and `h' = kappa f - n . t` must vanish or change sign between them. Between,
//!   `f` is within `|e| kappa L / 2 + kappa H L / 2` of the chord of its end values, with `|h|
//!   <= H = (kappa (R + L) + a) L / 2`, `L` the stretch's length. So no two sections of a
//!   stretch meet while `kappa (R + |e| kappa L / 2 + kappa (kappa (R + L) + a) L^2 / 4) <
//!   a`: the window grows as the square root of the margin `1 - kappa R / a`, not as the
//!   margin. Read where every hull point lies within rounding of one plane; a span's pieces
//!   there read their normal in closed form (its start's turned as far as the tangent turns,
//!   off the skin's own end frame by its `slack`) and turn at most `kappa` times their
//!   control polygon's length, where the planes rule then holds them apart. Along lines and
//!   arcs alone the frame turns exactly about `B`, so at a section `f = (B x n0) . w` (`w` as
//!   in "Local"), and the leading `R` (not the one in `H`) may be read as the most of that
//!   over the caller's [`Spread`] of `w` (PF3443). Along spans the stations' frames sit off
//!   the frame turning with the tangent by at most the spans' `slack`, which moves `f` by at
//!   most `R` times it: with a [`Spread`] given, the leading `R` (and the quarter turn's) is
//!   read as that most plus `R` times the most `slack` (PF4865).
//! - **Quarter turn** (PF4864; the whole path in one plane, as for the bent window). The
//!   bent window still needs a stretch short against the margin `1 - kappa R / a`; over a
//!   stretch whose tangent turns little the sections stay apart whatever its length, right up
//!   to the fold limit. Write the frame at `s` as `(t, N = B x t, B)`, the profile plane's
//!   normal there `n = a t + beta N + c B` (the same `a`, `beta`, `c` all along, as the frame
//!   turns about `B` with the tangent; `a > 0` taking `n`'s sense), `A = sqrt(a^2 + beta^2)`,
//!   `gamma = atan2(beta, a)` the angle from `t` to `n`'s part in the plane, `u = (a, beta) /
//!   A` and `l = (-beta, a) / A` (unit, in the frame's `(t, N)`). A point `X` of section `s`
//!   at height `z = B . (X - p(s))` has its part in the plane off `p(s)` equal to `w = d u + lam
//!   l` in the frame, where `d` depends on `z` alone (the plane's equation `n . (X - p) = n0 .
//!   (origin - p0)`) and `A lam = (B x n) . (X - p(s)) = f`, so `|lam| <= R' / A`, `R'` the
//!   bent window's most `|f|`. Should `X` lie on sections `s1 < s2` (the same `z`: the path
//!   lies in the plane), with the tangent's angle `phi` (from `s1`'s) reaching `Delta` at `s2`,
//!   the chord is `p2 - p1 = w1 - e^{i Delta} w2` in `s1`'s frame, and reading it along `e^{i
//!   Delta / 2} u` the `d` terms cancel: `(lam1 + lam2) sin(Delta / 2) = integral of cos(phi -
//!   Delta / 2 - gamma) ds` over the path between. Where every `phi` there lies within a quarter
//!   turn of `Delta / 2 + gamma`, the integrand is positive, and the tangent, turning at most
//!   `kappa` a unit length, spends at least `dphi / kappa` of length on each angle between `0`
//!   and `Delta`: the integral is at least `2 sin(|Delta| / 2) cos(gamma) / kappa`, so `|lam1 +
//!   lam2| >= 2 a / (kappa A)`, past `2 R' / A` while `kappa R' < a`. (At `Delta = 0` the two
//!   planes are parallel, `u . (p2 - p1) > 0` apart.) Every `phi` and `Delta` lies within the
//!   stretch's turn `T` of the others, so the rule reads: `kappa R' < a` and `T + |gamma| <
//!   pi / 2`, `|gamma|` from `tan |gamma| = |beta| / a`, `beta^2 = 1 - a^2 - c^2`. Held by
//!   the stretch's curvature bound and its normals' turn bound (the tangent's in the plane),
//!   no cut finer; a profile square to the path in its plane (`beta = 0`) reads up to a quarter
//!   turn, a leaning one less by its lean in the plane. As for the local rule and the bent
//!   window, it proves the sections do not meet (not a zone apart), for the frame turning
//!   exactly with the tangent; the stations' frames, off it by at most the spans' `slack` `S`,
//!   are read by taking `a - S` for `a` and `|gamma| + S` for `|gamma|`, and a smooth joint's
//!   tangent jump (within the zone over the reach) is held, as by those rules, only within the
//!   skin's own Sampled accuracy (`Owed::PathSkin`).
//! - **Apart** (the balls). Sections in the balls of radius `R` about points of two boxes more
//!   than `2 R` (and the zone) apart do not meet.
//! - **Feet apart** (PF3443). Writing `q - p0 = w + o' n0` (`o' n0` the foot of `p0` on
//!   the profile's plane, `|w| <= W` the section's width), section `s` lies in the ball of
//!   radius `W` about its foot `p(s) + o' n(s)`. Over a part whose normals lie within `turn`
//!   of `n`, the feet lie in its box moved by `o' n` and widened by `|o'| min(turn, 2)`; two
//!   parts whose feet boxes are more than `2 W` apart do not meet. Along lines and arcs in one
//!   plane of normal `B`, every foot has the same height along `B` and the frame turns about
//!   `B`, so `W` there may be read as `w`'s most square to `B`. A profile drawn ahead of
//!   the path (carried back from beside it, `W` well within `R`) settles here where the balls
//!   about the path do not.
//! - **Planes apart.** A section of the second part misses the plane of every section of the
//!   first, so the two cannot meet: writing `X2 = p2 + M2 (q - p0)`,
//!   `n1 . (X2 - c1) = n1 . (p2 - p1) + (M2^T n1) . w + o (n1 . n2 - 1)`, `w` the profile
//!   point's offset in its plane from the foot of `p0` (at most `W`, within `R`) and `o` the
//!   start's distance from the plane: past `W sin(psi) + |o| (1 - cos psi)` in one sign, `psi` the
//!   angle between the normals, the section lies on one side. Along lines and arcs in one
//!   plane of normal `B` the frame turns about `B`, so `M2^T n1 = n0 cos + (B x n0) sin + B
//!   (B . n0)(1 - cos)` of the turn `theta` about `B` (up to its sense), and `W sin(psi)` may
//!   be read as `|(B x n0) . w| sin(theta) + |B . n0| W (1 - cos(theta))`, where
//!   `sin(theta / 2) = sin(psi / 2) / sqrt(1 - (B . n0)^2)` (PF3443). The normals over a stretch are
//!   its start's within the stretch's turn (a line's none, an arc's its angle, a free-form
//!   span's its curvature bound times its length, or its stations' frames), which bounds
//!   `n1` and `psi`. Either way round. A part of many stretches is read by the cone of its
//!   stretches' normals (about its first one's, out to the farthest one's plus its own turn)
//!   and its box, so a pair of long parts whose planes stay apart settles whole, however
//!   finely the skin's stations cut the path (PF3664).
//!   A piece cut from a span reads its own normal, or no cut would narrow the cone (PF6371): the
//!   start's, turned by the least rotation taking the span's start tangent to the piece's. The
//!   frame `M' = kappa B x M` carries the tangent too, so it differs from that rotation only by
//!   a turn `h` about the tangent. With the tangent at `rho` from the start's on the sphere,
//!   going round it by `dphi`, `dh = (1 - cos rho) dphi` and `sin rho |dphi| <= ds`, so `|dh| <=
//!   tan(rho / 2) ds <= s ds` for `rho <= s <= 2`: `|h| <= L^2 / 2` over a span turning at most
//!   `L = kappa` times its length. The stations' frames, off it by what the next one's normal
//!   is off the span's end so turned, are read by adding that, as in the bent window.
//!
//! - **Runs on** (PF4127; the square plain sweep only,
//!   [`Stretches::clear_where_it_comes_back`]). Two parts joined by a stretch of path whose
//!   normals (there the tangents) turn at most half a turn are left out: there the tangents
//!   lie in an open hemisphere, the stretch runs on along its middle direction and does not
//!   come back into the tube it swept; what its sections may share is the walls' own fold at
//!   an axis, which the walls' axis rules (`TightArc`, module `bent`) hold, as for a whole
//!   path turning that little (`ends::plain`). The guard reads only where the path comes back.
//! - **Sections across** (PF4127; the square plain sweep only). The rules above read a
//!   section by its reach about the path, which along a bend reaching far to its outside
//!   cannot part two sections that do not meet. Where the caller gives each line's and arc's
//!   frame `M` at its start (the frame turns with an arc about its axis and stays along a
//!   line), a section of the second part is read by its points: `n1 . (X2 - c1) = n1 . (p2 +
//!   M2 (q - p0) - p1) + o`, `o` the start's height over the profile's plane, is read at the
//!   two parts' starts for each corner `q` of the profile's hull (linear in `q`), and moves at
//!   most `m + turn1 (F + m)`, `m = D1 + D2 + turn2 W`, over the parts (`F` the most `|X2 -
//!   p1|` there, `D` the parts' boxes' diameters, `turn` their normals' turns, which bound
//!   their frames' along lines and arcs, `W` the most `|q - p0|`). Past that in one sign, the
//!   second part's sections miss every plane of the first's. Either way round.
//!
//! - **Outlines apart** (PF14078; where the caller gives the profile's [`Outline`] and each
//!   stretch's frame, [`Stretches::clear_of_itself_on`]). The rules above read a section by its
//!   farthest reach, whichever way it points, or by its plane, so the turns of a coil of a tall
//!   section were told apart only from a pitch of about twice that reach on. Here two stretches are
//!   read by where their sections lie: a direction along which every section of one lies before
//!   every section of the other, bounded over the two stretches by their control points and their
//!   frames' turns (module `outline`). A span's frame is its start station's, turned by the least
//!   turn from tangent to tangent; the twist left about the tangent is the area on the sphere
//!   between the tangents' curve and the arc from its start to its end ([`twist`]), and the next
//!   station's frame is read as in "Planes apart". A run of whole stretches is read from the start
//!   of its middle one, both ways, its tangents' and its frames' turns added up, so the pairs do not
//!   grow with the stations' density here either.
//!
//! A pair still undecided when both parts are smaller than the reach over [`LEAST`], or
//! after [`MOST_PAIRS`] pairs (more where the outlines are read, by the path's turning), is refused: [`Refusal::MeetsItself`], at the two parts'
//! fractions of the path. No sample decides; along lines and arcs every bound is exact up to
//! rounding (the boxes widened by it). Along a free-form path the normals between stations
//! are the skin's own frames bounded as above, as the skin between stations is Sampled
//! (`Owed::PathSkin`) already.
//!
//! Cost: the parts are pruned by box first, so a path that never comes back within `2 R` of
//! itself settles in a few pairs per tree level.

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::outline::{ASKED, Carried, Outline};
use crate::error::Refusal;
use crate::frames::Rotation;

/// The most pairs of parts tried before the guard refuses. A skin path (cubic spans) whose
/// sections stack within a thousandth of the fold limit (cs-review-2's hairpins and rings at
/// `kappa R / a` 0.99 to 0.9915 by the arc, 0.998 to 0.9995 by the cubic's own curvature)
/// settles in 606 to 1,750 pairs by the quarter-turn rule (PF4864; 79K to 358K without it,
/// PF2848). A path that runs into itself refuses at [`LEAST`] or here.
pub const MOST_PAIRS: usize = 1 << 15;

/// Where the outlines are read, on the caller's budget ([`Stretches::clear_of_itself_on`]), the most
/// pairs grow with how far the path turns, as those a coil takes do: this many for every whole turn,
/// and never fewer than [`MOST_PAIRS`]. A spring of a tall section takes about 1,500 a turn.
const PAIRS_A_TURN: f64 = 16384.0;

/// A path goes on between two of its parts while they lie farther apart than this share of its length
/// between them: round a quarter turn it is 0.90.
const RUNS_ON: f64 = 0.9;

/// How many pairs are tried between two asks of a caller that meters the walk
/// ([`Stretches::clear_where_it_comes_back_on`]).
pub const PAIRS_AT_ONCE: usize = 64;

/// What a caller that does not meter it spends.
#[allow(clippy::unnecessary_wraps)]
const fn free(_: usize) -> Result<(), core::convert::Infallible> {
    Ok(())
}

/// Parts finer than the reach over this are not cut again: a pair of them not proved apart
/// is refused.
pub const LEAST: f64 = 1024.0;

/// The most control points a free-form stretch holds (degree 9, `scx_paths`'
/// `MAX_BEZIER_DEGREE`).
pub const MOST_CTRL: usize = 10;

/// A homogeneous control point `[x w, y w, z w, w]`.
type H = [f64; 4];

/// The course of one stretch of the path.
// perf: held inline (copied on every cut), not boxed per span
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
enum Course {
    /// A straight line.
    Line { a: Point3, b: Point3 },
    /// An arc of at most a quarter turn: `from` turned `angle` about `axis` through `centre`
    /// (the foot of `from` on the axis).
    Arc {
        centre: Point3,
        axis: UnitVec3,
        from: Point3,
        angle: f64,
    },
    /// A rational Bezier span (positive weights), `n + 1` homogeneous points.
    Span { n: usize, h: [H; MOST_CTRL] },
}

/// One stretch of the path, with what the guard reads of the sections along it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    course: Course,
    /// The fractions of the path at its ends (for the refusal only).
    at: [f64; 2],
    /// The carried plane's unit normal at its start.
    normal: Vec3,
    /// The most the normal turns from `normal` over the stretch (radians).
    turn: f64,
    /// The most curvature over it (1/mm).
    kappa: f64,
    /// The path piece it lies on, where that piece is a line or an arc of under a whole turn
    /// (module docs, "One exact piece").
    exact: Option<usize>,
    /// The most its length can be (mm): a line's and an arc's own, a span's control polygon's.
    length: f64,
    /// A span's normal at its end (its next station's), for the planar turn's slack.
    to: Option<Vec3>,
    /// The frame carrying the path's start's section to the stretch's start, where the caller
    /// gives it (lines and arcs, module docs "Sections across"): along an arc it turns with
    /// the arc, along a line it stays. A span's too ("Outlines apart").
    frame: Option<Rotation>,
    /// The most the frames along it turn besides the least turn from its start's tangent to the
    /// one there (radians; module docs, "Outlines apart"): a line's and an arc's slack. Infinite
    /// where it has no frame or no bound is known.
    spin: f64,
    /// Where the whole path lies in one plane: its unit normal, about which the frame turns
    /// with the tangent (module docs, "Bent window"); a span's pieces read their normal there
    /// in closed form, within `slack` radians.
    bend: Option<UnitVec3>,
    /// How far the span's end station's normal lies from its start's turned with the tangent
    /// in the plane `bend` (radians; the skin's frames against the closed form).
    slack: f64,
}

/// The sections a profile sweeps, for [`Stretches::clear_of_itself`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sections {
    /// The profile's farthest point from the path's start (mm).
    pub reach: f64,
    /// The profile's farthest point from the foot of the path's start on its plane (mm), at
    /// most `reach` (`sqrt(reach^2 - off^2)`; PF3443): the in-plane offset `w` of the module
    /// docs' "Local" and "Planes apart" rules. A caller with no tighter reading gives `reach`.
    pub width: f64,
    /// The path's start's height over the profile's plane along its unit normal `n0` (mm,
    /// signed: `n0 . (p0 - origin)`); the rules read its size, the feet its sign.
    pub off: f64,
    /// `|n0 . t0|`: the profile's plane's unit normal against the start's unit tangent.
    pub lean: f64,
    /// Where the in-plane offsets `w` lie, when the caller reads them (PF3443): the bent
    /// window's `|f|` at a section is `|(B x n0) . w|` along an exact path in one plane.
    pub spread: Option<Spread>,
}

/// A box holding the profile's in-plane offsets `w` from the foot of the path's start on its
/// plane: `w = a x + b y` with `a` in `lo[0]..hi[0]`, `b` in `lo[1]..hi[1]`, `x` and `y` the
/// plane's unit axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spread {
    /// The plane's unit `x`.
    pub x: Vec3,
    /// The plane's unit `y`.
    pub y: Vec3,
    /// The least offsets along `x` and `y`.
    pub lo: [f64; 2],
    /// The most offsets along `x` and `y`.
    pub hi: [f64; 2],
}

impl Spread {
    /// The most `|w - b (b . w)|` over the box (at a corner; `b` a unit vector), rounded up:
    /// the offsets' reach square to `b`.
    fn most_off(&self, b: Vec3) -> f64 {
        let [a0, b0] = self.lo;
        let [a1, b1] = self.hi;
        [(a0, b0), (a0, b1), (a1, b0), (a1, b1)]
            .into_iter()
            .map(|(a, c)| {
                let w = self.x * a + self.y * c;
                (w - b * b.dot(w)).length()
            })
            .fold(0.0_f64, f64::max)
            * (1.0 + gamma(8))
    }

    /// The most `|u . w|` over the box (at a corner), rounded up.
    fn most_along(&self, u: Vec3) -> f64 {
        let (ux, uy) = (u.dot(self.x), u.dot(self.y));
        let [a0, b0] = self.lo;
        let [a1, b1] = self.hi;
        [(a0, b0), (a0, b1), (a1, b0), (a1, b1)]
            .into_iter()
            .map(|(a, b)| (ux * a + uy * b).abs())
            .fold(0.0_f64, f64::max)
            * (1.0 + gamma(8))
    }
}

/// The path cut into stretches for the guard (module docs), in path order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stretches {
    list: Vec<Stretch>,
}

impl Stretches {
    /// No stretches yet.
    #[must_use]
    pub const fn new() -> Self {
        Self { list: Vec::new() }
    }

    /// A line from `a` to `b`, the carried plane's unit normal `normal` along it (within
    /// `slack` radians), between the fractions `at` of the path, on path piece `piece`.
    pub fn line(
        &mut self,
        line: (Point3, Point3),
        normal: Vec3,
        slack: f64,
        at: [f64; 2],
        piece: usize,
    ) {
        self.line_framed(line, normal, slack, at, (piece, None));
    }

    /// [`Stretches::line`] with the frame carrying the path's start's section to the line's
    /// start, `frame` (module docs, "Sections across").
    pub fn line_framed(
        &mut self,
        (a, b): (Point3, Point3),
        normal: Vec3,
        slack: f64,
        at: [f64; 2],
        (piece, frame): (usize, Option<Rotation>),
    ) {
        self.list.push(Stretch {
            course: Course::Line { a, b },
            at,
            normal,
            turn: slack,
            kappa: 0.0,
            exact: Some(piece),
            length: (b - a).length() * (1.0 + gamma(4)),
            to: None,
            frame,
            spin: slack,
            bend: None,
            slack: 0.0,
        });
    }

    /// An arc: `from` turned `angle` (signed) about the unit `axis` through `centre`, the
    /// normal `normal` at its start (within `slack` radians), cut into quarter turns whose
    /// normals turn with it. `whole` arcs of a whole turn or more are held only by the other
    /// rules.
    pub fn arc(
        &mut self,
        arc: (Point3, UnitVec3, Point3, f64),
        normal: Vec3,
        slack: f64,
        at: [f64; 2],
        piece: usize,
    ) {
        self.arc_framed(arc, normal, slack, at, (piece, None));
    }

    /// [`Stretches::arc`] with the frame carrying the path's start's section to the arc's
    /// start, `frame` (module docs, "Sections across"); each quarter turn's is it turned with
    /// the arc.
    pub fn arc_framed(
        &mut self,
        (centre, axis, from, angle): (Point3, UnitVec3, Point3, f64),
        normal: Vec3,
        slack: f64,
        at: [f64; 2],
        (piece, frame): (usize, Option<Rotation>),
    ) {
        let k = axis.as_vec();
        let foot = centre + k * k.dot(from - centre);
        let radius = (from - foot).length();
        let kappa = if radius > 0.0 {
            1.0 / radius
        } else {
            f64::INFINITY
        };
        let parts = (angle.abs() / core::f64::consts::FRAC_PI_2).ceil().max(1.0);
        let exact = (angle.abs() < core::f64::consts::TAU).then_some(piece);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = parts as usize;
        let step = angle / parts;
        for i in 0..count {
            #[allow(clippy::cast_precision_loss)]
            let turned = Rotation::about(axis, step * i as f64);
            #[allow(clippy::cast_precision_loss)]
            let f = |j: usize| at[0] + (at[1] - at[0]) * (j as f64 / parts);
            self.list.push(Stretch {
                course: Course::Arc {
                    centre: foot,
                    axis,
                    from: foot + turned.apply(from - foot),
                    angle: step,
                },
                at: [f(i), f(i + 1)],
                normal: turned.apply(normal),
                turn: step.abs() + slack,
                kappa,
                exact,
                length: radius * step.abs() * (1.0 + gamma(8)),
                to: None,
                frame: frame.map(|f| turned.after(&f)),
                spin: slack,
                bend: None,
                slack: 0.0,
            });
        }
    }

    /// A rational Bezier span by its homogeneous control points (2 to [`MOST_CTRL`], positive
    /// weights), the carried plane's unit normal `from` at its start and `to` at its end (its
    /// stations' frames), its curvature at most `kappa`. The normal turns over it at most
    /// `kappa` times its length, or as far as `to` where that is farther. `None` (nothing
    /// pushed) for a span out of that range.
    pub fn span(
        &mut self,
        ctrl: &[H],
        normals: (Vec3, Vec3),
        kappa: f64,
        at: [f64; 2],
    ) -> Option<()> {
        self.span_framed(ctrl, normals, None, kappa, at)
    }

    /// [`Stretches::span`] with the frames carrying the path's start's section to its start and its
    /// end (module docs, "Outlines apart").
    pub fn span_framed(
        &mut self,
        ctrl: &[H],
        (from, to): (Vec3, Vec3),
        frames: Option<(Rotation, Rotation)>,
        kappa: f64,
        at: [f64; 2],
    ) -> Option<()> {
        if !(2..=MOST_CTRL).contains(&ctrl.len())
            || ctrl.iter().any(|&[.., w]| w.is_nan() || w <= 0.0)
        {
            return None;
        }
        let mut h = [[0.0; 4]; MOST_CTRL];
        h.get_mut(..ctrl.len())?.copy_from_slice(ctrl);
        let n = ctrl.len() - 1;
        let length = polygon(n, &h);
        let (frame, spin) = frames
            .and_then(|(a, b)| Some((a, spin_over(n, &h, kappa * length, (&a, &b))?)))
            .map_or((None, f64::INFINITY), |(a, spin)| (Some(a), spin));
        self.list.push(Stretch {
            course: Course::Span { n, h },
            at,
            normal: from,
            turn: (kappa * length).max(angle(from, to)),
            kappa,
            exact: None,
            length,
            to: Some(to),
            frame,
            spin,
            bend: None,
            slack: 0.0,
        });
        Some(())
    }

    /// Whether the sections `sections` swept along these stretches keep clear of each other
    /// by more than `zone` (module docs).
    ///
    /// # Errors
    ///
    /// [`Refusal::MeetsItself`] for two parts of the path not proved apart.
    pub fn clear_of_itself(&self, sections: &Sections, zone: f64) -> Result<(), Refusal> {
        let Ok(clear) = self.guard(sections, zone, (None, None), &mut free);
        clear
    }

    /// [`Stretches::clear_of_itself`] with the sections read where they lie too (module docs,
    /// "Outlines apart"), by the profile's `outline` and the stretches' frames, on a caller's budget
    /// or stop, asked as in [`Stretches::clear_where_it_comes_back_on`] and before every pair's
    /// outlines are read. Inside it is the verdict.
    ///
    /// # Errors
    ///
    /// What `spend` gives, which ends the walk: that is no verdict on the path.
    pub fn clear_of_itself_on<E>(
        &self,
        sections: &Sections,
        zone: f64,
        outline: Option<&Outline>,
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<(), Refusal>, E> {
        spend(self.list.len())?;
        self.guard(sections, zone, (None, outline), spend)
    }

    /// [`Stretches::clear_of_itself`] for a section square to the path (PF4127, the square
    /// plain sweep): two parts joined by a stretch turning at most half a turn are left out
    /// (module docs, "Runs on"), and two framed stretches are also read by their sections'
    /// points (module docs, "Sections across"), `offsets` the profile's points' offsets from
    /// the path's start (its hull's corners: the reading is linear in them).
    ///
    /// # Errors
    ///
    /// [`Refusal::MeetsItself`] for two parts of the path, joined by a stretch turning past
    /// half a turn, not proved apart.
    pub fn clear_where_it_comes_back(
        &self,
        sections: &Sections,
        zone: f64,
        offsets: &[Vec3],
    ) -> Result<(), Refusal> {
        let Ok(clear) = self.guard(sections, zone, (Some(offsets), None), &mut free);
        clear
    }

    /// [`Stretches::clear_where_it_comes_back`] on a caller's budget or stop: `spend` is asked before
    /// the stretches are laid out, with how many there are, and then before every [`PAIRS_AT_ONCE`]
    /// pairs of parts of the path. Inside it is the verdict.
    ///
    /// # Errors
    ///
    /// What `spend` gives, which ends the walk: that is no verdict on the path.
    pub fn clear_where_it_comes_back_on<E>(
        &self,
        sections: &Sections,
        zone: f64,
        offsets: &[Vec3],
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<(), Refusal>, E> {
        spend(self.list.len())?;
        self.guard(sections, zone, (Some(offsets), None), spend)
    }

    /// The guard (module docs); `square` the square plain sweep's reading
    /// ([`Stretches::clear_where_it_comes_back`]), `outline` the profile's for "Outlines apart".
    fn guard<E>(
        &self,
        sections: &Sections,
        zone: f64,
        (square, outline): (Option<&[Vec3]>, Option<&Outline>),
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<(), Refusal>, E> {
        let Some(first) = self.list.first() else {
            return Ok(Ok(()));
        };
        // perf: the plane test and the bent window's reads cost an exact back-loop's refusal
        // 11.4K instructions over 1.24M (0.9%; PF2825, research 88)
        let bend = self.plane();
        let mut list = self.list.clone();
        if let Some(axis) = bend {
            for s in &mut list {
                s.bend_in(axis);
            }
        }
        // the bent window's `|f|` at a section (module docs): `(B x n0) . w` where the frame
        // turns exactly about `B` (lines and arcs only), else the reach
        let width = sections.width.min(sections.reach);
        let exact = match (bend, sections.spread) {
            (Some(axis), Some(spread))
                if list
                    .iter()
                    .all(|s| matches!(s.course, Course::Line { .. } | Course::Arc { .. })) =>
            {
                let b = axis.as_vec();
                Some((
                    spread.most_along(b.cross(first.normal)).min(width),
                    b.dot(first.normal).abs() * (1.0 + gamma(4)),
                    spread.most_off(b).min(width),
                ))
            }
            _ => None,
        };
        let across = exact.map_or_else(|| spans_across(&list, bend, sections), |(a, ..)| a);
        // "Planes apart": `(M2^T n1) . w` turned about `B`; "Feet apart": `w` square to `B`
        let swung = exact.map(|(a, c, _)| (a, c));
        let feet = exact.map_or(width, |(.., f)| f);
        let tree = Tree::new(&list);
        let guard = Guard {
            tree: &tree,
            leaves: &list,
            reach: sections.reach,
            width,
            swung,
            feet,
            off: sections.off.abs(),
            lead: -sections.off,
            across,
            lean: sections.lean,
            zone,
            least: sections.reach / LEAST,
            bend: bend.is_some(),
            square,
            outline,
            // the carried point's height off the plane and the plane's offset (module docs,
            // "Bent window"): `B . n` is the start's all along
            drift: bend.map_or(0.0, |axis| {
                (axis.as_vec().dot(first.normal).abs() * sections.reach + sections.off.abs())
                    * (1.0 + gamma(8))
            }),
            // `pi / 2 - |gamma|`, `tan |gamma| = |beta| / a` with `beta` the normal's part
            // across the tangent in the plane: `beta^2 = 1 - a^2 - c^2`, `c = |B . n0|`
            // (module docs, "Quarter turn"); `|beta|` rounded up, the angle down
            // the stations' frames off the closed form (the spans' `slack`, at most `S`) move
            // `a` and the angle `gamma` by at most `S`: `a` read as `a - S`, `gamma` as `|gamma|
            // + S`
            quarter: bend.map(|axis| {
                let slack = list.iter().map(|s| s.slack).fold(0.0_f64, f64::max);
                let (a, c) = (sections.lean, axis.as_vec().dot(first.normal).abs());
                let beta = ((1.0 - a * a - c * c).max(0.0) + gamma(16)).sqrt();
                let most = fmath::atan2(a * (1.0 - gamma(8)), beta) * (1.0 - gamma(8))
                    - slack * (1.0 + gamma(4))
                    - gamma(8);
                (most, a * (1.0 - gamma(4)) - slack * (1.0 + gamma(4)))
            }),
        };
        let turned = tree.turn(0, list.len());
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let most = if outline.is_some() && turned.is_finite() {
            MOST_PAIRS.max((turned / core::f64::consts::TAU * PAIRS_A_TURN) as usize)
        } else {
            MOST_PAIRS
        };
        guard.settle(most, spend)
    }

    /// The unit normal of the plane the whole path lies in (within rounding), where it does
    /// and bends somewhere; `None` otherwise (module docs, "Bent window").
    fn plane(&self) -> Option<UnitVec3> {
        let mut axis = None;
        let mut scale = 0.0_f64;
        let mut origin = None;
        for s in &self.list {
            let (pts, count) = s.hull();
            for p in pts.iter().take(count) {
                scale = scale.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
                origin.get_or_insert(*p);
            }
            if axis.is_some() {
                continue;
            }
            axis = match s.course {
                Course::Line { .. } => None,
                Course::Arc { axis, .. } => Some(axis),
                Course::Span { n, h } => {
                    // the widest cross of two chords from the first point
                    let pts: Vec<Point3> = points(n, &h).collect();
                    let base = *pts.first()?;
                    let mut best = Vec3::ZERO;
                    for (i, &p) in pts.iter().enumerate() {
                        for &q in pts.iter().skip(i + 1) {
                            let c = (p - base).cross(q - base);
                            if c.length_squared() > best.length_squared() {
                                best = c;
                            }
                        }
                    }
                    best.normalized()
                }
            };
        }
        let (axis, origin) = (axis?, origin?);
        let k = axis.as_vec();
        let flat = gamma(64) * scale;
        let lies = self.list.iter().all(|s| {
            let (pts, count) = s.hull();
            let on = pts
                .iter()
                .take(count)
                .all(|p| k.dot(*p - origin).abs() <= flat);
            on && match s.course {
                Course::Arc { axis: a, .. } => a.as_vec().cross(k).length() <= gamma(64),
                _ => true,
            }
        });
        lies.then_some(axis)
    }
}

/// The bent window's and the quarter turn's most `|f|` at a section along a path in one plane
/// that has free-form spans (PF4865): `(B x n0) . w` over the caller's [`Spread`] of `w`, as
/// along lines and arcs (module docs, "Bent window"), widened by the reach times the spans'
/// most `slack` (the stations' frames off the frame turning with the tangent, as the quarter
/// turn reads them); the reach where the path is not in one plane or no spread is given.
fn spans_across(list: &[Stretch], bend: Option<UnitVec3>, sections: &Sections) -> f64 {
    let (Some(axis), Some(spread), Some(first)) = (bend, sections.spread, list.first()) else {
        return sections.reach;
    };
    let slack = list.iter().map(|s| s.slack).fold(0.0_f64, f64::max);
    let most = spread.most_along(axis.as_vec().cross(first.normal))
        + sections.reach * slack * (1.0 + gamma(4));
    (most * (1.0 + gamma(4))).min(sections.reach)
}

/// An axis-aligned box.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Aabb {
    lo: [f64; 3],
    hi: [f64; 3],
}

impl Aabb {
    const EMPTY: Self = Self {
        lo: [f64::INFINITY; 3],
        hi: [f64::NEG_INFINITY; 3],
    };
    const ALL: Self = Self {
        lo: [f64::NEG_INFINITY; 3],
        hi: [f64::INFINITY; 3],
    };

    fn add(&mut self, p: Point3) {
        for (k, v) in [p.x, p.y, p.z].into_iter().enumerate() {
            if let (Some(lo), Some(hi)) = (self.lo.get_mut(k), self.hi.get_mut(k)) {
                *lo = lo.min(v);
                *hi = hi.max(v);
            }
        }
    }

    fn join(&self, o: &Self) -> Self {
        let mut out = *self;
        for k in 0..3 {
            if let (Some(lo), Some(hi), Some(a), Some(b)) = (
                out.lo.get_mut(k),
                out.hi.get_mut(k),
                o.lo.get(k),
                o.hi.get(k),
            ) {
                *lo = lo.min(*a);
                *hi = hi.max(*b);
            }
        }
        out
    }

    /// Moved by `v`.
    fn shifted(&self, v: Vec3) -> Self {
        let mut out = *self;
        for (k, c) in [v.x, v.y, v.z].into_iter().enumerate() {
            if let (Some(lo), Some(hi)) = (out.lo.get_mut(k), out.hi.get_mut(k)) {
                *lo += c;
                *hi += c;
            }
        }
        out
    }

    /// Widened by `by` each way.
    fn widened(&self, by: f64) -> Self {
        Self {
            lo: self.lo.map(|v| v - by),
            hi: self.hi.map(|v| v + by),
        }
    }

    /// The box's diameter (an upper bound: rounded up).
    fn diameter(&self) -> f64 {
        let s: f64 = (0..3)
            .map(|k| {
                let d =
                    self.hi.get(k).copied().unwrap_or(0.0) - self.lo.get(k).copied().unwrap_or(0.0);
                d * d
            })
            .sum();
        s.sqrt() * (1.0 + gamma(8))
    }

    /// The least distance between the two boxes (a lower bound: rounded down).
    fn gap(&self, o: &Self) -> f64 {
        let s: f64 = (0..3)
            .map(|k| {
                let (a0, a1, b0, b1) = (
                    self.lo.get(k).copied().unwrap_or(0.0),
                    self.hi.get(k).copied().unwrap_or(0.0),
                    o.lo.get(k).copied().unwrap_or(0.0),
                    o.hi.get(k).copied().unwrap_or(0.0),
                );
                let g = (b0 - a1).max(a0 - b1).max(0.0);
                g * g
            })
            .sum();
        s.sqrt() * (1.0 - gamma(8))
    }

    /// The interval of `n . (q - p)` over `p` in `self`, `q` in `o`, and the most `|q - p|`.
    fn across(&self, o: &Self, n: Vec3) -> (f64, f64, f64) {
        let (mut lo, mut hi, mut far) = (0.0, 0.0, 0.0);
        for (k, c) in [n.x, n.y, n.z].into_iter().enumerate() {
            let (a0, a1, b0, b1) = (
                self.lo.get(k).copied().unwrap_or(0.0),
                self.hi.get(k).copied().unwrap_or(0.0),
                o.lo.get(k).copied().unwrap_or(0.0),
                o.hi.get(k).copied().unwrap_or(0.0),
            );
            let (d0, d1) = (b0 - a1, b1 - a0);
            let (x, y) = (c * d0, c * d1);
            lo += x.min(y);
            hi += x.max(y);
            let m = d0.abs().max(d1.abs());
            far += m * m;
        }
        let far = far.sqrt();
        // the sums' rounding: three products and adds of terms at most |n| far
        let err = gamma(8) * (n.length() + 1.0) * far;
        (lo - err, hi + err, far * (1.0 + gamma(8)))
    }
}

impl Stretch {
    /// The stretch read in the path's plane of unit normal `axis` (module docs, "Bent
    /// window"): a span's frame then turns with its tangent, off the closed form by its end
    /// station's normal against its start's turned as far as the tangent. Left as it is where
    /// the tangent may turn a quarter turn or more over it, or does not show.
    fn bend_in(&mut self, axis: UnitVec3) {
        let (Course::Span { n, h }, Some(to)) = (self.course, self.to) else {
            return;
        };
        if self.kappa * self.length >= core::f64::consts::FRAC_PI_2 {
            return;
        }
        let (Some((t0, e0)), Some((t1, e1))) = (start_tangent(n, &h), end_tangent(n, &h)) else {
            return;
        };
        let turned = Rotation::about(axis, signed(axis, t0, t1)).apply(self.normal);
        self.bend = Some(axis);
        self.slack = angle(turned, to) + e0 + e1 + gamma(16);
    }

    /// Points whose convex hull holds the stretch.
    fn hull(&self) -> ([Point3; MOST_CTRL], usize) {
        let mut out = [Point3::ORIGIN; MOST_CTRL];
        let count = match self.course {
            Course::Line { a, b } => {
                out[0] = a;
                out[1] = b;
                2
            }
            Course::Arc {
                centre,
                axis,
                from,
                angle,
            } => {
                // the ends and where their tangents meet (a quarter turn at most)
                let to = centre + Rotation::about(axis, angle).apply(from - centre);
                let mid = from.lerp(to, 0.5);
                let half = 0.5 * angle;
                let c = fmath::cos(half);
                out[0] = from;
                out[1] = centre + (mid - centre) * (1.0 / (c * c));
                out[2] = to;
                3
            }
            Course::Span { n, h } => {
                for (o, q) in out.iter_mut().zip(h.iter().take(n + 1)) {
                    *o = Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]);
                }
                n + 1
            }
        };
        (out, count)
    }

    /// The interval of `n . (q - p)` over `p` on this stretch and `q` on `other`, by their
    /// hulls' points (rounded outward).
    fn across(&self, other: &Self, n: Vec3) -> (f64, f64) {
        let span = |s: &Self| {
            let (pts, count) = s.hull();
            let (mut lo, mut hi, mut size) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
            for p in pts.iter().take(count) {
                let v = n.dot(p.to_vec());
                lo = lo.min(v);
                hi = hi.max(v);
                size = size.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
            }
            (lo, hi, size)
        };
        let (plo, phi, ps) = span(self);
        let (qlo, qhi, qs) = span(other);
        // the hulls' own rounding (as `bbox`), the dot products' and the difference's
        let err = gamma(48) * (n.x.abs() + n.y.abs() + n.z.abs()) * (ps + qs);
        (qlo - phi - err, qhi - plo + err)
    }

    fn bbox(&self) -> Aabb {
        let (pts, n) = self.hull();
        let mut b = Aabb::EMPTY;
        let mut size = 0.0_f64;
        for &p in pts.iter().take(n) {
            b.add(p);
            size = size.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        }
        // the hull's own rounding (a turned point, an apex, a quotient)
        b.widened(gamma(32) * size)
    }

    /// The point a line or an arc starts at, with the frame there (module docs, "Sections
    /// across"); `None` for a span or where the caller gave no frame.
    fn framed_start(&self) -> Option<(Point3, Rotation)> {
        let at = match self.course {
            Course::Line { a, .. } => a,
            Course::Arc { from, .. } => from,
            Course::Span { .. } => return None,
        };
        self.frame.map(|f| (at, f))
    }

    /// The turn of the tangent from this stretch's end to the start of `next`, and the angle from
    /// its frame there, its start's turned as the tangent, to that of `next`. `None` where either
    /// does not show.
    fn meets(&self, next: &Self) -> Option<(f64, f64)> {
        let (from, to) = (self.frame?, next.frame?);
        let ends = |s: &Self| match s.course {
            Course::Line { a, b } => Some(((b - a, 0.0), (b - a, 0.0))),
            Course::Arc {
                centre,
                axis,
                from,
                angle,
            } => {
                let way = axis.as_vec().cross(from - centre) * angle.signum();
                Some(((way, 0.0), (Rotation::about(axis, angle).apply(way), 0.0)))
            }
            Course::Span { n, h } => Some((start_tangent(n, &h)?, end_tangent(n, &h)?)),
        };
        let ((a, e0), (b, e1)) = ends(self)?;
        let ((c, e2), _) = ends(next)?;
        let (turn, off) = match self.course {
            // the least turn would lose which way round a half turn goes
            Course::Arc { axis, angle, .. } => (Rotation::about(axis, angle), gamma(32)),
            _ => least((a, e0), (b, e1))?,
        };
        Some((
            angle(b, c) + e1 + e2 + gamma(32),
            turn.after(&from).angle_to(&to) + off,
        ))
    }

    /// The stretch as "Outlines apart" reads it, `hull` its own hull's points; `None` where the
    /// caller gave no frame.
    fn carried<'a>(&self, hull: &'a [Point3]) -> Option<Carried<'a>> {
        let frame = self.frame?;
        let (from, way, off, turn) = match self.course {
            Course::Line { a, b } => (a, b - a, 0.0, 0.0),
            Course::Arc {
                centre,
                axis,
                from,
                angle,
            } => {
                let way = axis.as_vec().cross(from - centre);
                (from, way * angle.signum(), 0.0, angle.abs())
            }
            Course::Span { n, h } => {
                let (way, off) = start_tangent(n, &h)?;
                let from = points(n, &h).next()?;
                (from, way, off, self.kappa * self.length)
            }
        };
        Some(Carried {
            from,
            tangent: (way.normalized()?.as_vec(), off + gamma(16)),
            hull,
            frame,
            turn: turn * (1.0 + gamma(8)),
            spin: self.spin,
            long: 0.0,
            strays: 0.0,
        })
    }

    /// The stretch's piece between its own parameters `t0 < t1` (in `[0, 1]`: a line's and
    /// a span's own, an arc's share of its angle), its normal turned to the piece's start
    /// where that is known in closed form (an arc's).
    fn sub(&self, t0: f64, t1: f64) -> Self {
        let share = t1 - t0;
        // the frame at the piece's start: an arc's turned with it, a line's the same, a span's
        // below
        let (mut frame, mut spin) = match self.course {
            Course::Arc { axis, angle, .. } => (
                self.frame
                    .map(|f| Rotation::about(axis, angle * t0).after(&f)),
                self.spin,
            ),
            Course::Line { .. } => (self.frame, self.spin),
            Course::Span { .. } => (None, f64::INFINITY),
        };
        let (course, normal, turn, length) = match self.course {
            Course::Line { a, b } => (
                Course::Line {
                    a: a.lerp(b, t0),
                    b: a.lerp(b, t1),
                },
                self.normal,
                self.turn,
                self.length * share * (1.0 + gamma(4)),
            ),
            Course::Arc {
                centre,
                axis,
                from,
                angle,
            } => {
                let turned = Rotation::about(axis, angle * t0);
                (
                    Course::Arc {
                        centre,
                        axis,
                        from: centre + turned.apply(from - centre),
                        angle: angle * share,
                    },
                    turned.apply(self.normal),
                    // the slack past the arc's own angle stays; its angle shrinks
                    (self.turn - angle.abs() * (1.0 - share)).max(0.0),
                    self.length * share * (1.0 + gamma(4)),
                )
            }
            Course::Span { n, h } => {
                // the part before `t1`, then its part after `t0 / t1`
                let (head, _) = split(n, &h, t1);
                let (_, tail) = split(n, &head, if t1 > 0.0 { t0 / t1 } else { 0.0 });
                let length = polygon(n, &tail);
                // the start's frame turned as the tangent, the twist up to here and over the piece
                // in its spin; none where that turn does not show
                if let Some(f) = self.frame
                    && let Some(a) = start_tangent(n, &h)
                    && let Some(b) = start_tangent(n, &tail)
                    && let Some((turn, off)) = least(a, b)
                    && let Some(more) = twist(n, &tail, self.kappa * length)
                {
                    frame = Some(turn.after(&f));
                    spin = self.spin + more + off;
                }
                // the frame turns with the tangent: in a plane about its normal (module docs,
                // "Bent window"), in space by the least turn within a bound (module docs,
                // "Planes apart"). The piece's normal is the start's turned as far as the
                // tangent, and it turns over the piece at most its curvature times its length
                let with_tangent = start_tangent(n, &h).and_then(|(t_start, e0)| {
                    let (t_here, e1) = start_tangent(n, &tail)?;
                    let (normal, slack) = if let Some(axis) = self.bend {
                        let phi = signed(axis, t_start, t_here);
                        let normal = Rotation::about(axis, phi).apply(self.normal);
                        (normal, self.slack)
                    } else {
                        // perf: two least turns a cut of a span of a path in space
                        let t_end = end_tangent(n, &h)?;
                        let whole = self.kappa * self.length * (1.0 + gamma(8));
                        if whole.is_nan() || whole > 2.0 {
                            return None;
                        }
                        let (to_end, e_end) = least((t_start, e0), t_end)?;
                        let (to_here, e_here) = least((t_start, e0), (t_here, e1))?;
                        let off = angle(to_end.apply(self.normal), self.to?) + e_end + e_here;
                        let twist = 0.5 * whole * whole;
                        (to_here.apply(self.normal), off + twist)
                    };
                    let turn = self.kappa * length * (1.0 + gamma(8)) + slack + e0 + e1 + gamma(16);
                    Some((normal, turn))
                });
                match with_tangent {
                    Some((normal, turn)) if turn < self.turn => {
                        (Course::Span { n, h: tail }, normal, turn, length)
                    }
                    _ => (Course::Span { n, h: tail }, self.normal, self.turn, length),
                }
            }
        };
        let at = |t: f64| self.at[0] + (self.at[1] - self.at[0]) * t;
        Self {
            course,
            at: [at(t0), at(t1)],
            normal,
            turn,
            length,
            to: None,
            frame,
            spin,
            ..*self
        }
    }
}

/// The span's control points `h` (degree `n`) as points.
fn points(n: usize, h: &[H; MOST_CTRL]) -> impl Iterator<Item = Point3> + '_ {
    h.iter()
        .take(n + 1)
        .map(|q| Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]))
}

/// The length of the span's control polygon, rounded up: at least the span's length (de
/// Casteljau's points cut its corners, positive weights or not).
fn polygon(n: usize, h: &[H; MOST_CTRL]) -> f64 {
    let pts: Vec<Point3> = points(n, h).collect();
    let sum: f64 = pts
        .windows(2)
        .map(|w| match w {
            [a, b] => a.distance(*b),
            _ => 0.0,
        })
        .sum();
    sum * (1.0 + gamma(n + 8))
}

/// The span's unit tangent at its start (towards the first control point apart from the first), and
/// how far it may be off by rounding (radians). `None` for a span of one point.
fn start_tangent(n: usize, h: &[H; MOST_CTRL]) -> Option<(Vec3, f64)> {
    let mut pts = points(n, h);
    let first = pts.next()?;
    let mut scale = first.x.abs().max(first.y.abs()).max(first.z.abs());
    for q in pts {
        scale = scale.max(q.x.abs()).max(q.y.abs()).max(q.z.abs());
        let d = q - first;
        if d != Vec3::ZERO {
            // of any length: a piece cut short has its direction still
            let (len, way) = d.length_and_unit()?;
            // the split points' and the quotients' rounding, against the chord's length
            return Some((way.as_vec(), gamma(64) * scale / len + gamma(16)));
        }
    }
    None
}

/// The span's tangent direction at its end, as [`start_tangent`].
fn end_tangent(n: usize, h: &[H; MOST_CTRL]) -> Option<(Vec3, f64)> {
    let mut back = [[0.0; 4]; MOST_CTRL];
    for (o, q) in back.iter_mut().zip(h.iter().take(n + 1).rev()) {
        *o = *q;
    }
    start_tangent(n, &back).map(|(d, e)| (-d, e))
}

/// The angle between two vectors (radians, `0` to `pi`).
fn angle(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// The most two directions may be off by rounding, each, for the turn between them to be read.
const SHOWN: f64 = 1e-3;

/// The least rotation taking the direction `a` to `b`, each with how far it may be off (radians),
/// and how far the rotation may be off by that and by rounding. The identity only for two that run
/// one way to the last bit; `None` where the turn does not show: no direction, one too far off, or
/// two that run opposite ways.
fn least((a, e0): (Vec3, f64), (b, e1): (Vec3, f64)) -> Option<(Rotation, f64)> {
    if !(e0 <= SHOWN && e1 <= SHOWN) {
        return None;
    }
    // made unit first: the product of two short vectors says nothing of the angle between them
    let [(_, a), (_, b)] = [a.length_and_unit()?, b.length_and_unit()?];
    let (a, b) = (a.as_vec(), b.as_vec());
    // an end off by `e` moves the rotation by `e` over the cosine of half its angle
    let half = 0.5 * (a + b).length();
    if half <= SHOWN {
        return None;
    }
    let off = (1.01 * (e0 + e1) + gamma(32)) / half;
    let turn = (a.cross(b).length_and_unit()).map_or(Rotation::IDENTITY, |(_, axis)| {
        Rotation::about(axis, angle(a, b))
    });
    Some((turn, off))
}

/// The most the frames along the span `h` (degree `n`), its tangent turning at most `whole`, turn
/// besides the least turn from its start's tangent (radians): its own [`twist`], and how far the
/// frame at its end, the second of `frames`, lies from the first so turned. `None` where no bound is
/// known.
fn spin_over(
    n: usize,
    h: &[H; MOST_CTRL],
    whole: f64,
    (from, to): (&Rotation, &Rotation),
) -> Option<f64> {
    let twist = twist(n, h, whole)?;
    let (turn, off) = least(start_tangent(n, h)?, end_tangent(n, h)?)?;
    Some(turn.after(from).angle_to(to) + twist + off)
}

/// The most the rotation-minimising frame turns about the tangent besides the least turn from the
/// start's tangent, anywhere along the span `h` (degree `n`) whose tangent turns at most `whole`
/// (radians). `None` past 2.
///
/// It is the area on the unit sphere between the tangents' curve and the great arc back to its
/// start: at most `whole^2 / 2` (module `clear`, "Planes apart"). Read by heights over the great
/// circle through the start's and the end's tangents it is the integral of `sin(height)` over the
/// longitude run, so at most `tan(e) whole` along the curve and as much along the arc back, `e` the
/// most height. Every tangent is a sum of the control polygon's sides with weights of one sign, so
/// its height is at most the sides' greatest over the cosine of their greatest angle from the
/// start's.
fn twist(n: usize, h: &[H; MOST_CTRL], whole: f64) -> Option<f64> {
    let whole = whole * (1.0 + gamma(8));
    if whole.is_nan() || whole > 2.0 {
        return None;
    }
    let plain = 0.5 * whole * whole;
    let flat = || {
        let ((a, e0), (b, e1)) = (start_tangent(n, h)?, end_tangent(n, h)?);
        let up = a.cross(b).normalized()?.as_vec();
        // the circle is off by the ends' own rounding over the angle between them
        let between = angle(a, b);
        let (mut height, mut least) = ((e0 + e1) / between, 1.0_f64);
        let scale = points(n, h).fold(0.0_f64, |s, p| s.max(p.to_vec().length()));
        let mut ends = points(n, h);
        let mut last = ends.next()?;
        for p in ends {
            let side = p - last;
            last = p;
            // a side of any length counts: near where the others' weights vanish it turns the
            // tangent alone. One of no length shows no direction: the plain bound
            let (len, way) = side.length_and_unit()?;
            let way = way.as_vec();
            let off = gamma(64) * scale / len;
            height = height.max((e0 + e1) / between + way.dot(up).abs() + off);
            least = least.min(way.dot(a) - off - e0);
        }
        // perf: a quarter turn and sides within 60 degrees of the start's, else the plain bound
        if whole > core::f64::consts::FRAC_PI_2 || least < 0.5 {
            return None;
        }
        let sin = height / least;
        (sin < 0.5).then(|| 2.0 * whole * sin / (1.0 - sin * sin).sqrt() * (1.0 + gamma(8)))
    };
    Some(flat().map_or(plain, |t| t.min(plain)))
}

/// The signed angle (right-handed about the unit `axis`) from `a` to `b`, both square to it.
fn signed(axis: UnitVec3, a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(axis.as_vec().dot(a.cross(b)), a.dot(b))
}

/// The span `h` (degree `n`) split at the parameter `x`: the part before and the part after
/// (homogeneous de Casteljau; positive weights stay positive). Not
/// [`scx_nurbs::bezier::split`]: in arrays, so no cut allocates, and a coordinate that two
/// neighbours share stays as it is to the bit.
fn split(n: usize, h: &[H; MOST_CTRL], x: f64) -> ([H; MOST_CTRL], [H; MOST_CTRL]) {
    let (mut l, mut r) = ([[0.0; 4]; MOST_CTRL], [[0.0; 4]; MOST_CTRL]);
    let mut w = *h;
    if let (Some(a), Some(b)) = (l.get_mut(0), w.first()) {
        *a = *b;
    }
    if let (Some(a), Some(b)) = (r.get_mut(n), w.get(n)) {
        *a = *b;
    }
    for k in 1..=n {
        for i in 0..=(n - k) {
            if let (Some(&u), Some(&v)) = (w.get(i), w.get(i + 1))
                && let Some(t) = w.get_mut(i)
            {
                *t = [
                    u[0] + (v[0] - u[0]) * x,
                    u[1] + (v[1] - u[1]) * x,
                    u[2] + (v[2] - u[2]) * x,
                    u[3] + (v[3] - u[3]) * x,
                ];
            }
        }
        if let (Some(a), Some(b)) = (l.get_mut(k), w.first()) {
            *a = *b;
        }
        if let (Some(a), Some(b)) = (r.get_mut(n - k), w.get(n - k)) {
            *a = *b;
        }
    }
    (l, r)
}

/// A node of the tree over the stretches: the leaves `lo..hi`, their box, their normals'
/// cone, and its halves.
#[derive(Debug, Clone, Copy)]
struct Node {
    lo: usize,
    hi: usize,
    bbox: Aabb,
    cone: Cone,
    kids: Option<(usize, usize)>,
}

/// Where the carried plane's unit normal lies over a part of the path: within `turn` radians
/// of `normal` (module docs, "Planes apart").
#[derive(Debug, Clone, Copy, PartialEq)]
struct Cone {
    normal: Vec3,
    turn: f64,
}

impl Cone {
    /// The cone of the stretches `leaves` (at least one): about the first one's normal, out
    /// to the farthest leaf's normal and that leaf's own turn. `None` for no leaves.
    fn over(leaves: &[Stretch]) -> Option<Self> {
        let first = leaves.first()?;
        if leaves.len() == 1 {
            return Some(Self {
                normal: first.normal,
                turn: first.turn,
            });
        }
        let normal = first.normal;
        let turn = leaves
            .iter()
            .map(|s| angle(normal, s.normal) + s.turn)
            .fold(0.0_f64, f64::max);
        // the angles' own rounding (each an atan2 of a cross and a dot of unit vectors)
        Some(Self {
            normal,
            turn: turn * (1.0 + gamma(8)) + gamma(16),
        })
    }
}

/// The stretches' tree, with range tables of the boxes and curvatures for the local rule.
struct Tree {
    nodes: Vec<Node>,
    /// `boxes[j][i]`, `kappas[j][i]`: over leaves `i .. i + 2^j`.
    boxes: Vec<Vec<Aabb>>,
    kappas: Vec<Vec<f64>>,
    /// `before[i]`: the most the leaves before leaf `i` are long, together.
    before: Vec<f64>,
    /// `turned[i]`: the most the normals of the leaves before leaf `i` turn, together.
    turned: Vec<f64>,
}

impl Tree {
    fn new(leaves: &[Stretch]) -> Self {
        let base: Vec<Aabb> = leaves.iter().map(Stretch::bbox).collect();
        let mut nodes = Vec::with_capacity(2 * leaves.len());
        build((&base, leaves), 0, leaves.len(), &mut nodes);
        let mut boxes = vec![base];
        let mut kappas = vec![leaves.iter().map(|s| s.kappa).collect::<Vec<f64>>()];
        let mut width = 1;
        while 2 * width <= leaves.len() {
            let (Some(pb), Some(pk)) = (boxes.last(), kappas.last()) else {
                break;
            };
            let nb: Vec<Aabb> = (0..=(leaves.len() - 2 * width))
                .map(|i| match (pb.get(i), pb.get(i + width)) {
                    (Some(a), Some(b)) => a.join(b),
                    _ => Aabb::EMPTY,
                })
                .collect();
            let nk: Vec<f64> = (0..=(leaves.len() - 2 * width))
                .map(|i| {
                    pk.get(i)
                        .copied()
                        .unwrap_or(f64::INFINITY)
                        .max(pk.get(i + width).copied().unwrap_or(f64::INFINITY))
                })
                .collect();
            boxes.push(nb);
            kappas.push(nk);
            width *= 2;
        }
        let mut turned = Vec::with_capacity(leaves.len() + 1);
        let mut sum = 0.0_f64;
        turned.push(sum);
        for s in leaves {
            sum += s.turn;
            turned.push(sum);
        }
        let mut before = Vec::with_capacity(leaves.len() + 1);
        let mut sum = 0.0_f64;
        before.push(sum);
        for s in leaves {
            sum += s.length;
            before.push(sum);
        }
        Self {
            nodes,
            boxes,
            kappas,
            before,
            turned,
        }
    }

    /// The most the normals of leaves `lo..hi` turn, together (rounded up).
    fn turn(&self, lo: usize, hi: usize) -> f64 {
        let k = self.turned.len() + 4;
        match (self.turned.get(lo), self.turned.get(hi)) {
            (Some(a), Some(b)) if hi > lo => ((b - a) + 2.0 * gamma(k) * b) * (1.0 + gamma(2)),
            (Some(_), Some(_)) => 0.0,
            _ => f64::INFINITY,
        }
    }

    /// The most leaves `lo..hi` are long, together.
    fn length(&self, lo: usize, hi: usize) -> f64 {
        let k = self.before.len() + 4;
        match (self.before.get(lo), self.before.get(hi)) {
            // each sum is off by at most gamma(count) of itself, and `a <= b`
            (Some(a), Some(b)) if hi > lo => ((b - a) + 2.0 * gamma(k) * b) * (1.0 + gamma(2)),
            (Some(_), Some(_)) => 0.0,
            _ => f64::INFINITY,
        }
    }

    /// The box and the most curvature of leaves `lo..hi` (`lo < hi`).
    fn range(&self, lo: usize, hi: usize) -> (Aabb, f64) {
        let len = hi.saturating_sub(lo).max(1);
        let j = usize::BITS - 1 - len.leading_zeros();
        let w = 1_usize << j;
        let at = |i: usize| -> (Aabb, f64) {
            match (
                self.boxes.get(j as usize).and_then(|b| b.get(i)),
                self.kappas.get(j as usize).and_then(|k| k.get(i)),
            ) {
                (Some(b), Some(k)) => (*b, *k),
                _ => (Aabb::ALL, f64::INFINITY),
            }
        };
        let (b0, k0) = at(lo);
        let (b1, k1) = at(hi.saturating_sub(w));
        (b0.join(&b1), k0.max(k1))
    }
}

/// What "Outlines apart" reads of a run of whole stretches, added up before each.
struct Turns {
    /// The most the tangent turns, the joints' own turns with it.
    tangent: Vec<f64>,
    /// The joints' turns alone.
    joint: Vec<f64>,
    /// The most the frames turn besides ([`Stretch::spin`]), and from each stretch's end to the
    /// next one's start.
    spin: Vec<f64>,
}

impl Turns {
    fn over(leaves: &[Stretch]) -> Self {
        let mut out = Self {
            tangent: vec![0.0],
            joint: vec![0.0],
            spin: vec![0.0],
        };
        let (mut tangent, mut joint, mut spin) = (0.0, 0.0, 0.0);
        for (i, s) in leaves.iter().enumerate() {
            let met = leaves.get(i + 1).map_or(Some((0.0, 0.0)), |n| s.meets(n));
            let (bend, off) = met.unwrap_or((f64::INFINITY, f64::INFINITY));
            tangent += s.kappa * s.length + bend;
            joint += bend;
            spin += s.spin + off;
            out.tangent.push(tangent);
            out.joint.push(joint);
            out.spin.push(spin);
        }
        out
    }

    /// The sum over the leaves `lo..hi` of one of the lists, rounded up; infinite past a stretch
    /// no bound is known for.
    fn between(list: &[f64], lo: usize, hi: usize) -> f64 {
        match (list.get(lo), list.get(hi)) {
            (Some(a), Some(b)) if b.is_finite() => (b - a) + 2.0 * gamma(list.len() + 4) * b,
            _ => f64::INFINITY,
        }
    }

    /// The leaves `lo..hi` as "Outlines apart" reads them, from the start of their middle one both
    /// ways. `None` where a frame or a bound is missing, or they turn too far for the bound to show
    /// anything.
    fn run<'h>(
        &self,
        leaves: &[Stretch],
        tree: &Tree,
        lo: usize,
        hi: usize,
    ) -> Option<Carried<'h>> {
        let mid = lo + (hi - lo) / 2;
        let from = leaves.get(mid)?.carried(&[])?;
        let most = |list: &[f64]| Self::between(list, lo, mid).max(Self::between(list, mid, hi));
        let (turn, joint) = (most(&self.tangent), most(&self.joint));
        if turn > 1.0 {
            return None;
        }
        let long = tree.length(lo, mid).max(tree.length(mid, hi));
        let (_, kappa) = tree.range(lo, hi);
        Some(Carried {
            turn,
            // the least turn from the middle and the stretches' frames between them
            spin: most(&self.spin) + 0.5 * turn * turn,
            long,
            strays: (0.5 * kappa * long + joint) * long * (1.0 + gamma(8)),
            ..from
        })
    }
}

fn build(
    (base, leaves): (&[Aabb], &[Stretch]),
    lo: usize,
    hi: usize,
    nodes: &mut Vec<Node>,
) -> usize {
    let me = nodes.len();
    // a node's cone is read over its leaves once (O(n log n) in all), so that pairs of whole
    // nodes are proved apart by their planes without cutting them down to single stretches
    // (PF3664: the guard's pairs do not grow with the stations' density)
    let cone = leaves.get(lo..hi).and_then(Cone::over).unwrap_or(Cone {
        normal: Vec3::ZERO,
        turn: f64::INFINITY,
    });
    nodes.push(Node {
        lo,
        hi,
        bbox: Aabb::EMPTY,
        cone,
        kids: None,
    });
    let bbox = if hi - lo == 1 {
        base.get(lo).copied().unwrap_or(Aabb::EMPTY)
    } else {
        let mid = lo + (hi - lo) / 2;
        let a = build((base, leaves), lo, mid, nodes);
        let b = build((base, leaves), mid, hi, nodes);
        if let Some(n) = nodes.get_mut(me) {
            n.kids = Some((a, b));
        }
        match (nodes.get(a), nodes.get(b)) {
            (Some(x), Some(y)) => x.bbox.join(&y.bbox),
            _ => Aabb::EMPTY,
        }
    };
    if let Some(n) = nodes.get_mut(me) {
        n.bbox = bbox;
    }
    me
}

/// A part of the path: a node of the tree, or a piece (its own parameters `t`) of one leaf
/// cut finer.
// perf: held inline on the pair stack, not boxed per cut
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy)]
enum Part {
    Node(usize),
    Cut {
        leaf: usize,
        t: [f64; 2],
        stretch: Stretch,
        bbox: Aabb,
    },
}

/// What the guard reads of a part: its leaves `lo..hi`, its box, its normals' cone, its one
/// stretch where it is one, and its parameters in its leaf where it is a cut.
struct Read {
    lo: usize,
    hi: usize,
    bbox: Aabb,
    cone: Cone,
    one: Option<Stretch>,
    t: Option<[f64; 2]>,
}

struct Guard<'a> {
    tree: &'a Tree,
    /// The square plain sweep's reading (module docs, "Runs on", "Sections across"): the
    /// profile's points' offsets from the path's start.
    square: Option<&'a [Vec3]>,
    /// The profile's outline, for "Outlines apart".
    outline: Option<&'a Outline>,
    leaves: &'a [Stretch],
    reach: f64,
    /// [`Sections::width`].
    width: f64,
    /// Along an exact path in one plane ("Planes apart"): the most `|(B x n0) . w|` and
    /// `|B . n0|` (rounded up).
    swung: Option<(f64, f64)>,
    /// The balls' radius about the feet ("Feet apart"): the width, or along an exact path in
    /// one plane the offsets' most square to `B`.
    feet: f64,
    off: f64,
    /// The foot of the path's start on the profile's plane, along the start's normal:
    /// `n0 . (foot - p0)` (module docs, "Feet apart").
    lead: f64,
    /// The bent window's most `|f|` at a section (module docs, "Bent window").
    across: f64,
    lean: f64,
    zone: f64,
    least: f64,
    /// Whether the whole path lies in one plane (module docs, "Bent window").
    bend: bool,
    /// The most `|e|` there: the carried point's height off the plane times `|B . n|`, plus
    /// the profile plane's offset from the path's start.
    drift: f64,
    /// Where the whole path lies in one plane: the most its tangent may turn over a stretch
    /// for the quarter-turn rule (module docs, "Quarter turn"), `pi / 2` less the angle in
    /// the plane between the tangent and the profile plane's normal, and the lean `a` there,
    /// both less the stations' slack (rounded down).
    quarter: Option<(f64, f64)>,
}

impl Guard<'_> {
    fn read(&self, p: &Part) -> Read {
        match *p {
            Part::Node(i) => match self.tree.nodes.get(i) {
                Some(n) => Read {
                    lo: n.lo,
                    hi: n.hi,
                    bbox: n.bbox,
                    cone: n.cone,
                    one: (n.hi - n.lo == 1)
                        .then(|| self.leaves.get(n.lo).copied())
                        .flatten(),
                    t: None,
                },
                None => Read {
                    lo: 0,
                    hi: 0,
                    bbox: Aabb::ALL,
                    cone: Cone {
                        normal: Vec3::ZERO,
                        turn: f64::INFINITY,
                    },
                    one: None,
                    t: None,
                },
            },
            Part::Cut {
                leaf,
                t,
                stretch,
                bbox,
            } => Read {
                lo: leaf,
                hi: leaf + 1,
                bbox,
                cone: Cone {
                    normal: stretch.normal,
                    turn: stretch.turn,
                },
                one: Some(stretch),
                t: Some(t),
            },
        }
    }

    fn split(&self, p: &Part) -> Option<(Part, Part)> {
        match *p {
            Part::Node(i) => {
                let n = self.tree.nodes.get(i)?;
                match n.kids {
                    Some((a, b)) => Some((Part::Node(a), Part::Node(b))),
                    None => Some(self.cut(n.lo, [0.0, 1.0])),
                }
            }
            Part::Cut { leaf, t, .. } => Some(self.cut(leaf, t)),
        }
    }

    /// Leaf `leaf`'s piece `t` cut in halves.
    fn cut(&self, leaf: usize, [t0, t1]: [f64; 2]) -> (Part, Part) {
        let mid = 0.5 * (t0 + t1);
        let piece = |t: [f64; 2]| {
            let stretch = self.leaves.get(leaf).map(|s| s.sub(t[0], t[1]));
            match stretch {
                Some(stretch) => Part::Cut {
                    leaf,
                    t,
                    stretch,
                    bbox: stretch.bbox(),
                },
                None => Part::Node(usize::MAX),
            }
        };
        (piece([t0, mid]), piece([mid, t1]))
    }

    /// Whether the fold rule's reach holds the path from the start of `p` to the end of `q`
    /// together (module docs, "Local"; `q` after `p`, or `p` itself): the box of that whole
    /// stretch of path and its most curvature.
    fn local(&self, p: &Read, q: &Read) -> bool {
        let (_, kappa) = self.tree.range(p.lo, q.hi);
        if kappa == 0.0 {
            return true;
        }
        let leaf = |i: usize, t0: f64, t1: f64| {
            self.leaves
                .get(i)
                .map_or(Aabb::ALL, |s| s.sub(t0, t1).bbox())
        };
        let bbox = if core::ptr::eq(p, q) {
            p.bbox
        } else if let (Some(tp), Some(tq)) = (p.t, q.t)
            && p.lo == q.lo
        {
            leaf(p.lo, tp[0], tq[1])
        } else {
            let mut b = Aabb::EMPTY;
            let (mut lo, mut hi) = (p.lo, q.hi);
            if let Some(tp) = p.t {
                b = b.join(&leaf(p.lo, tp[0], 1.0));
                lo += 1;
            }
            if let Some(tq) = q.t {
                b = b.join(&leaf(q.lo, 0.0, tq[1]));
                hi -= 1;
            }
            if lo < hi {
                b = b.join(&self.tree.range(lo, hi).0);
            }
            b
        };
        if kappa * (self.reach + bbox.diameter()) * (1.0 + gamma(8)) < self.lean {
            return true;
        }
        // the section's point `X` off `p(s)` across `B x n`: its in-plane offset, the path's
        // run and the offset's part along the normals' turn over the stretch (module docs)
        let len = self.length(p, q);
        let turned = (self.width + self.off * (kappa * len).min(1.0)) * (1.0 + gamma(4));
        if turned < self.reach && kappa * (turned + bbox.diameter()) * (1.0 + gamma(8)) < self.lean
        {
            return true;
        }
        self.bend && (self.bent(kappa, len) || self.quarter_turn(kappa, self.turn(p, q)))
    }

    /// The most the normals over the path from the start of `p` to the end of `q` turn
    /// together (as [`Guard::length`] reads its length).
    fn turn(&self, p: &Read, q: &Read) -> f64 {
        let leaf = |i: usize, t0: f64, t1: f64| {
            self.leaves
                .get(i)
                .map_or(f64::INFINITY, |s| s.sub(t0, t1).turn)
        };
        if core::ptr::eq(p, q) {
            return match p.t {
                Some(t) => leaf(p.lo, t[0], t[1]),
                None => self.tree.turn(p.lo, p.hi),
            };
        }
        if let (Some(tp), Some(tq)) = (p.t, q.t)
            && p.lo == q.lo
        {
            return leaf(p.lo, tp[0], tq[1]);
        }
        let (mut lo, mut hi, mut sum) = (p.lo, q.hi, 0.0);
        if let Some(tp) = p.t {
            sum += leaf(p.lo, tp[0], 1.0);
            lo += 1;
        }
        if let Some(tq) = q.t {
            sum += leaf(q.lo, 0.0, tq[1]);
            hi -= 1;
        }
        if lo < hi {
            sum += self.tree.turn(lo, hi);
        }
        sum * (1.0 + gamma(2))
    }

    /// Whether, the whole path lying in one plane, sections over a stretch of it whose
    /// curvature is at most `kappa` and whose tangent turns at most `turn` cannot meet (module
    /// docs, "Quarter turn").
    fn quarter_turn(&self, kappa: f64, turn: f64) -> bool {
        self.quarter.is_some_and(|(most, lean)| {
            kappa * self.across * (1.0 + gamma(8)) < lean && turn < most
        })
    }

    /// The most the path from the start of `p` to the end of `q` is long (as [`Guard::local`]
    /// reads its box).
    fn length(&self, p: &Read, q: &Read) -> f64 {
        let leaf = |i: usize, t0: f64, t1: f64| {
            self.leaves
                .get(i)
                .map_or(f64::INFINITY, |s| s.sub(t0, t1).length)
        };
        if core::ptr::eq(p, q) {
            return match p.t {
                Some(t) => leaf(p.lo, t[0], t[1]),
                None => self.tree.length(p.lo, p.hi),
            };
        }
        if let (Some(tp), Some(tq)) = (p.t, q.t)
            && p.lo == q.lo
        {
            return leaf(p.lo, tp[0], tq[1]);
        }
        let (mut lo, mut hi, mut sum) = (p.lo, q.hi, 0.0);
        if let Some(tp) = p.t {
            sum += leaf(p.lo, tp[0], 1.0);
            lo += 1;
        }
        if let Some(tq) = q.t {
            sum += leaf(q.lo, 0.0, tq[1]);
            hi -= 1;
        }
        if lo < hi {
            sum += self.tree.length(lo, hi);
        }
        sum * (1.0 + gamma(2))
    }

    /// Whether, the whole path lying in one plane, sections over a stretch of it `len` long
    /// at most, its curvature at most `kappa`, cannot meet (module docs, "Bent window").
    fn bent(&self, kappa: f64, len: f64) -> bool {
        let (k, l, a, r) = (kappa, len, self.lean, self.reach);
        let most = self.across + self.drift * k * l * 0.5 + k * (k * (r + l) + a) * l * l * 0.25;
        k * most * (1.0 + gamma(16)) < a
    }

    /// Whether the sections over `a` and over `b` lie in balls of the width about their feet
    /// whose boxes are more than twice the width (and the zone) apart (module docs, "Feet
    /// apart"). Read only where the width is less than the reach.
    fn feet_apart(&self, a: &Read, b: &Read) -> bool {
        if self.feet >= self.reach {
            return false;
        }
        let feet = |r: &Read| {
            let c = r.cone;
            c.turn.is_finite().then(|| {
                let swing = self.lead.abs() * (c.turn.min(2.0) + gamma(8)) * (1.0 + gamma(8));
                r.bbox.shifted(c.normal * self.lead).widened(swing)
            })
        };
        match (feet(a), feet(b)) {
            (Some(fa), Some(fb)) => fa.gap(&fb) > 2.0 * self.feet * (1.0 + gamma(8)) + self.zone,
            _ => false,
        }
    }

    /// Whether every section over `a` misses the plane of every section over `b`, or the
    /// other way round (module docs, "Planes apart"): two parts, each a stretch or a whole
    /// node read by its normals' cone and box (the hulls' tighter reading where both are
    /// single stretches).
    fn planes_apart(&self, a: &Read, b: &Read) -> bool {
        let (ca, cb) = (a.cone, b.cone);
        if !(ca.turn.is_finite() && cb.turn.is_finite()) {
            return false;
        }
        let between = fmath::atan2(
            ca.normal.cross(cb.normal).length(),
            ca.normal.dot(cb.normal),
        );
        let psi = (between + ca.turn + cb.turn) * (1.0 + gamma(8)) + gamma(8);
        let sin = if psi >= core::f64::consts::FRAC_PI_2 {
            1.0
        } else {
            fmath::sin(psi)
        };
        let omc = if psi >= core::f64::consts::PI {
            2.0
        } else {
            1.0 - fmath::cos(psi)
        };
        let mut slack = (self.width * sin + self.off * omc) * (1.0 + gamma(8)) + self.zone;
        // along an exact path in one plane: the turn `theta` about `B` between the normals has
        // `sin(theta / 2) = sin(psi / 2) / sqrt(1 - c^2)`, `c = |B . n0|` (module docs)
        if let Some((across, c)) = self.swung
            && c < 1.0
        {
            let x = fmath::sin(0.5 * psi.min(core::f64::consts::PI)) / (1.0 - c * c).sqrt()
                * (1.0 + gamma(8));
            if x < 1.0 {
                let x2 = x * x;
                let sin_t = if x2 >= 0.5 {
                    1.0
                } else {
                    2.0 * x * (1.0 - x2).sqrt()
                };
                let turned = (across * sin_t + c * self.width * 2.0 * x2 + self.off * omc)
                    * (1.0 + gamma(8))
                    + self.zone;
                slack = slack.min(turned);
            }
        }
        let side = |from: &Read, to: &Read| {
            let c = from.cone;
            let (lo, hi, far) = from.bbox.across(&to.bbox, c.normal);
            // the hulls' points read along the normal are tighter than the boxes'
            let (lo, hi) = match (from.one.as_ref(), to.one.as_ref()) {
                (Some(s), Some(other)) => {
                    let (hlo, hhi) = s.across(other, c.normal);
                    (lo.max(hlo), hi.min(hhi))
                }
                _ => (lo, hi),
            };
            let wobble =
                far * 2.0 * fmath::sin(0.5 * c.turn.min(core::f64::consts::PI)) * (1.0 + gamma(8));
            lo - wobble > slack || hi + wobble < -slack
        };
        side(a, b) || side(b, a)
    }

    /// Whether parts `p` and `q` are left out as joined by a stretch whose normals turn at
    /// most half a turn (module docs, "Runs on"; the square plain sweep only): the leaves they
    /// touch, whole, bound that turn.
    fn runs_on(&self, p: &Read, q: &Read) -> bool {
        self.square.is_some()
            && self.tree.turn(p.lo.min(q.lo), p.hi.max(q.hi))
                <= core::f64::consts::PI * (1.0 + gamma(4))
    }

    /// Whether every section of one framed stretch lies on one side of the plane of every
    /// section of the other, read by the sections' points (module docs, "Sections across";
    /// the square plain sweep only).
    fn sections_across(&self, a: &Read, b: &Read) -> bool {
        let (Some(offsets), Some(sa), Some(sb)) = (self.square, a.one, b.one) else {
            return false;
        };
        let (Some((pa, ma)), Some((pb, mb))) = (sa.framed_start(), sb.framed_start()) else {
            return false;
        };
        let side = |(from, p1): (&Stretch, Point3), (to, p2, m2): (&Stretch, Point3, Rotation)| {
            let n1 = from.normal;
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut size, mut wide) = (0.0_f64, 0.0_f64);
            for &w in offsets {
                let x = p2 + m2.apply(w) - p1;
                let v = n1.dot(x);
                lo = lo.min(v);
                hi = hi.max(v);
                size = size.max(x.length());
                wide = wide.max(w.length());
            }
            let (da, db) = (from.bbox().diameter(), to.bbox().diameter());
            // the second's sections moved by its run and turned by its turn; the first's
            // points within its box, its normals within its turn of its start's
            let moved = da + db + to.turn.min(2.0) * wide;
            let far = size + moved;
            let slack =
                (from.turn.min(2.0) * far + moved) * (1.0 + gamma(8)) + far * gamma(16) + self.zone;
            lo - self.lead - slack > 0.0 || hi - self.lead + slack < 0.0
        };
        side((&sa, pa), (&sb, pb, mb)) || side((&sb, pb), (&sa, pa, ma))
    }

    /// Whether the sections along one framed stretch lie apart from those along the other where they
    /// really lie (module docs, "Outlines apart").
    fn outlines_apart(&self, outline: &Outline, turns: &Turns, a: &Read, b: &Read) -> bool {
        let (mut ha, mut hb) = ([Point3::ORIGIN; MOST_CTRL], [Point3::ORIGIN; MOST_CTRL]);
        match (
            self.carried(turns, a, &mut ha),
            self.carried(turns, b, &mut hb),
        ) {
            (Some(a), Some(b)) => outline.apart(&a, &b, self.zone),
            _ => false,
        }
    }

    /// The part `r` as "Outlines apart" reads it: a stretch by its own hull, written to `hull`, a run
    /// of them from the start of its middle one both ways. `None` where a frame or a bound is
    /// missing, or a run turns too far for the bound to show anything.
    fn carried<'h>(
        &self,
        turns: &Turns,
        r: &Read,
        hull: &'h mut [Point3; MOST_CTRL],
    ) -> Option<Carried<'h>> {
        if let Some(s) = r.one {
            let n;
            (*hull, n) = s.hull();
            return s.carried(hull.get(..n)?);
        }
        turns.run(self.leaves, self.tree, r.lo, r.hi)
    }

    /// Whether the path has come back between `p` and `q`: their boxes lie nearer than most of its
    /// length between them. Sections next to each other along a path that runs on are one behind
    /// the other, which no direction square to it shows: their outlines are not asked for.
    fn comes_back(&self, p: &Read, q: &Read) -> bool {
        p.bbox.gap(&q.bbox) < RUNS_ON * self.tree.length(p.hi, q.lo)
    }

    fn refuse(&self, p: &Read, q: &Read) -> Refusal {
        let at = |r: &Read| {
            r.one.map_or_else(
                || self.leaves.get(r.lo).map_or(0.0, |s| s.at[0]),
                |s| s.at[0],
            )
        };
        Refusal::MeetsItself {
            first: at(p),
            second: at(q),
        }
    }

    /// Reads the pairs, `most` of them at most.
    fn settle<E>(
        &self,
        most: usize,
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<(), Refusal>, E> {
        let root = Part::Node(0);
        let mut stack: Vec<(Part, Part, bool)> = vec![(root, root, true)];
        let mut tried = 0_usize;
        let mut turns = None;
        while let Some((p, q, same)) = stack.pop() {
            if tried.is_multiple_of(PAIRS_AT_ONCE) {
                spend(PAIRS_AT_ONCE)?;
            }
            tried += 1;
            let pr = self.read(&p);
            if same {
                if pr.one.is_some_and(|s| s.exact.is_some())
                    || self.runs_on(&pr, &pr)
                    || self.local(&pr, &pr)
                {
                    continue;
                }
                if tried > most || pr.bbox.diameter() <= self.least {
                    return Ok(Err(self.refuse(&pr, &pr)));
                }
                let Some((a, b)) = self.split(&p) else {
                    return Ok(Err(self.refuse(&pr, &pr)));
                };
                stack.push((a, b, false));
                stack.push((b, b, true));
                stack.push((a, a, true));
                continue;
            }
            let qr = self.read(&q);
            // one exact piece, the fold rule's reach, the balls, the planes
            if let (Some(a), Some(b)) = (pr.one, qr.one)
                && a.exact.is_some()
                && a.exact == b.exact
            {
                continue;
            }
            if self.runs_on(&pr, &qr) {
                continue;
            }
            if pr.bbox.gap(&qr.bbox) > 2.0 * self.reach * (1.0 + gamma(8)) + self.zone {
                continue;
            }
            if self.planes_apart(&pr, &qr)
                || self.feet_apart(&pr, &qr)
                || self.sections_across(&pr, &qr)
            {
                continue;
            }
            if self.local(&pr, &qr) {
                continue;
            }
            if let Some(outline) = self.outline
                && self.comes_back(&pr, &qr)
            {
                // perf: the turns are added up once, and only where a pair comes to this
                let turns = match &mut turns {
                    Some(turns) => turns,
                    none => {
                        spend(self.leaves.len())?;
                        none.insert(Turns::over(self.leaves))
                    }
                };
                spend(ASKED)?;
                if self.outlines_apart(outline, turns, &pr, &qr) {
                    continue;
                }
            }
            let (dp, dq) = (pr.bbox.diameter(), qr.bbox.diameter());
            if tried > most || (dp <= self.least && dq <= self.least) {
                return Ok(Err(self.refuse(&pr, &qr)));
            }
            // the larger part first
            let (Some((a, b)), larger) = (
                if dp >= dq {
                    self.split(&p)
                } else {
                    self.split(&q)
                },
                dp >= dq,
            ) else {
                return Ok(Err(self.refuse(&pr, &qr)));
            };
            if larger {
                stack.push((b, q, false));
                stack.push((a, q, false));
            } else {
                stack.push((p, b, false));
                stack.push((p, a, false));
            }
        }
        Ok(Ok(()))
    }
}

#[cfg(test)]
mod tests;
