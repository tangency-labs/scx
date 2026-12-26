// Written for solidcorex. Apache-2.0.
//! Whether a flat bead's face, the chord between the toes at each station, stays clear of
//! the two faces it welds. The pin does not ask: its check reads a curved face's sagitta
//! only, so a short leg beside a rod is built with its face through the rod.
//!
//! In a station's plane each support's section leaves the root and ends at its toe, and the
//! chord starts at that toe. What is asked depends on the support ([`Shape`]):
//!
//! - a plane, or the outside of a cylinder, a cone or a sphere: the section bounds a convex
//!   region on one side of its tangent at the toe, so the chord is clear of it exactly where
//!   the other toe is on the bead's side of that tangent;
//! - the inside of one: the bead is in the convex region, so the chord is clear exactly where
//!   the other toe is inside too;
//! - any other surface: the section is read in the boxes that chain the toe to the root
//!   ([`Joint::prove_chain`]). Where it bends away from the bead in all of them, it is the
//!   first case. Else it is followed from the toe back to the root: while it heads away from
//!   the chord's line it is on the root's side of it; past those boxes each box itself has
//!   to lie on that side.
//!
//! A chord that dips no deeper than the resolution's zone touches: legs of a rod's own radius
//! are such a weld, their chord the tangent at the toe. In a quadric the depth is square to
//! the surface and read in closed form, the radius taken where the chord is ([`Dip`]); on any
//! other surface it is read in the station's plane, never less than the depth square to it.
//! Only a point of the chord or of the section shown past the zone refuses a weld as cut; a
//! test that shows neither leaves it open ([`BeadUnsupported::ChordNotProved`]).
//!
//! The check stations are read first ([`Joint::cut_at`]), which can only refuse: on a surface
//! that is not a plane or a quadric they screen the way the section comes to the toe. A bead
//! is taken as clear on enclosures over every piece of the joint ([`Joint::clear_over`]), a
//! piece not decided halved. In a shaped end's zone, whose net is sampled
//! ([`Owed::FootRamp`](scx_num::cert::Owed)), the shrunk sections are read or screened at the
//! check stations only, nothing between them.

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::ring::{Ring, TayScalar};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::bound::{self, Model, Part};
use super::proof::{LegLaw, PROOF_HALVINGS, StripCover};
use super::{Joint, Piece, Plan, Station, Support, normal_at};
use crate::error::{BeadError, BeadRefusal, BeadUnsupported};

/// The most times a piece is halved for a section read in the chain's boxes, the boxes' steps
/// halved with it: eight times as fine, along the joint and up the leg.
const BRANCH_HALVINGS: usize = 3;
/// The halvings of the search for the leg a refusal names.
const FIT_STEPS: usize = 64;
/// The search stops once its bracket is this share of its upper end.
const FIT_BRACKET: f64 = 1e-7;
/// The shares the leg found at the stations is taken down by until the bead is proved at it:
/// the enclosures need some room at the limit.
const FIT_SHARES: [f64; 4] = [1e-7, 1e-5, 1e-3, 1e-2];

/// The steps of the search for the section's deepest point under the chord ([`Joint::dips_at`]),
/// each leaving 0.62 of the leg's stretch it is looked for in.
const DEEPEST_STEPS: usize = 24;

/// How a support's section lies to the bead.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Shape {
    /// A plane.
    Flat,
    /// The outside of a quadric: on one side of each of its tangents.
    Outside,
    /// The inside of a quadric: the bead is in the convex region.
    Hollow,
    /// Any other surface.
    Any,
}

/// A support as the test reads it: its shape, and the sign that turns its natural normal to
/// the bead's side.
#[derive(Clone, Copy)]
struct Seen {
    shape: Shape,
    towards: f64,
}

/// What is known of the chord over a piece, or over the whole joint.
#[derive(Clone, Copy)]
pub(super) enum Chord {
    Clear,
    /// It enters support `.0`, near the toe `.1`.
    Cuts(usize, Point3),
    /// Not decided for support `.0`, near the toe `.1`.
    Open(usize, Point3),
    /// A toe is not made, or the feet are not proved.
    NoFeet,
}

/// What is known of one support over a piece.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Sees {
    Clear,
    Cuts,
    Open,
}

/// A number of the closed forms: a station's, or a model over a piece.
trait Read: Ring {
    /// The range it stands for.
    fn read(self) -> Ivl;
}

impl Read for f64 {
    fn read(self) -> Ivl {
        Ivl::from(self)
    }
}

impl Read for Model {
    fn read(self) -> Ivl {
        self.range()
    }
}

fn lifted<T: Ring>(v: Vec3) -> Vec3<T> {
    Vec3::new(T::lift(v.x), T::lift(v.y), T::lift(v.z))
}

/// A cylinder's, a cone's or a sphere's own numbers: a point on its axis, the axis (`None`:
/// a sphere's centre), the radius there and the cone's slope.
fn round_of(surface: &Surface) -> Option<(Point3, Option<Vec3>, f64, f64)> {
    let axis = |f: &scx_num::frame::Frame| Some(f.z().as_vec());
    match surface {
        Surface::Sphere(s) => Some((s.frame().origin(), None, s.radius().mm(), 0.0)),
        Surface::Cylinder(c) => {
            let f = c.frame();
            Some((f.origin(), axis(f), c.radius().mm(), 0.0))
        }
        Surface::Cone(c) => {
            let f = c.frame();
            Some((f.origin(), axis(f), c.radius().mm(), c.slope()))
        }
        _ => None,
    }
}

/// A distance `within` square to a cone of slope `slope`, measured from the axis: it is
/// `sqrt(1 + slope²)` times as long there.
fn across_axis(within: f64, slope: f64) -> Ivl {
    Ivl::from(within) * (Ivl::from(1.0) + Ivl::from(slope).square()).sqrt()
}

/// Whether `p` is inside the quadric `surface`, or outside it by at most `within`, square to
/// it. `None` for another surface.
fn inside<T: Read>(surface: &Surface, p: Vec3<T>, within: f64) -> Option<Sees> {
    let (origin, axis, radius, slope) = round_of(surface)?;
    let w = p - lifted(origin.to_vec());
    let (mut here, mut far) = (T::lift(radius), w.dot(w));
    if let Some(axis) = axis {
        let along = w.dot(lifted(axis));
        here = here + T::lift(slope) * along;
        far = far - along * along;
    }
    let within = across_axis(within, slope);
    // the squared room to the surface moved out by `by`, and its radius
    let room = |by: f64| {
        let reach = here + T::lift(by);
        ((reach * reach - far).read(), reach.read())
    };
    let ((least, _), (most, reach)) = (room(within.lo), room(within.hi));
    Some(if least.lo >= 0.0 && here.read().lo > 0.0 {
        Sees::Clear
    } else if most.hi < 0.0 || reach.hi < 0.0 {
        Sees::Cuts
    } else {
        Sees::Open
    })
}

/// How a chord from a toe, a point of a convex quadric, runs beside it. `s` from 0 to 1 along
/// the chord, the surface's radius there is `r + g s`, and its square less the distance from
/// the axis squared is `b s - a s²`.
#[derive(Clone, Copy)]
struct Dip<T> {
    b: T,
    a: T,
    r: T,
    g: T,
    slope: f64,
}

impl<T: Read> Dip<T> {
    /// The chord `chord` from `toe` beside `surface`; `None` for another surface.
    fn new(surface: &Surface, toe: Vec3<T>, chord: Vec3<T>) -> Option<Self> {
        let (origin, axis, radius, slope) = round_of(surface)?;
        let w = toe - lifted(origin.to_vec());
        let (mut across, mut a) = (w.dot(chord), chord.dot(chord));
        let (mut r, mut g) = (T::lift(radius), T::lift(0.0));
        if let Some(axis) = axis {
            let axis = lifted(axis);
            let (up, run) = (w.dot(axis), chord.dot(axis));
            g = T::lift(slope) * run;
            r = r + T::lift(slope) * up;
            across = across - up * run - r * g;
            a = a - run * run - g * g;
        }
        let b = T::lift(-2.0) * across;
        Some(Self { b, a, r, g, slope })
    }

    /// Whether the chord is nowhere deeper than `within`, square to the surface.
    ///
    /// With `b <= 0` it leaves on the outer side of the tangent plane at the toe, so of the
    /// whole solid. Else, `w` being `within` from the axis, a depth of at most `w` is
    /// `b s - a s² <= w (2 (r + g s) - w)`; where the radius is under `w` the depth is too.
    /// That is `h = B s - a s² - q <= 0` with `B = b - 2 w g` and `q = w (2r - w)`. On
    /// `[0, 1]` it holds where `h`'s Bézier values `-q`, `B/2 - q` and `B - a - q` are not
    /// above 0, or where `a > 0` and the top `B² / 4a - q` is not; and nowhere else.
    ///
    /// The chord cuts where it is deeper at one `s` of `[0, 1]`, the same one for the whole
    /// range the numbers stand for.
    fn sees(self, within: f64) -> Sees {
        let Self { b, a, r, g, slope } = self;
        if r.read().lo <= 0.0 {
            return Sees::Open;
        }
        if b.read().hi <= 0.0 {
            return Sees::Clear;
        }
        let (two, within) = (T::lift(2.0), across_axis(within, slope));
        let w = T::lift(within.lo);
        let (rise, q) = (b - two * w * g, w * (two * r - w));
        let not_above = |v: T| v.read().hi <= 0.0;
        if q.read().lo >= 0.0
            && ((not_above(rise - two * q) && not_above(rise - a - q))
                || (a.read().lo > 0.0 && not_above(rise * rise - T::lift(4.0) * a * q)))
        {
            return Sees::Clear;
        }
        let w = T::lift(within.hi);
        let top = 0.5 * (b - two * w * g).read().mid() / a.read().mid();
        let s = if a.read().mid() > 0.0 && top.is_finite() {
            T::lift(top.clamp(0.0, 1.0))
        } else {
            T::lift(1.0)
        };
        let here = r + g * s;
        let deeper = s * (b - a * s) - w * (two * here - w);
        if deeper.read().lo > 0.0 && (here - w).read().lo > 0.0 {
            Sees::Cuts
        } else {
            Sees::Open
        }
    }
}

/// Whether the other toe is on the bead's side of a plane, or behind it by at most `within`:
/// `over` its height, positive on the bead's side.
fn over_plane(over: Ivl, within: f64) -> Sees {
    if over.lo >= -within {
        Sees::Clear
    } else if over.hi < -within {
        Sees::Cuts
    } else {
        Sees::Open
    }
}

/// The height of the end of `chord`, a vector of the station's plane, over the tangent at the
/// toe of the section by that plane. `n` is the surface's normal there and `e` the plane's, of
/// any lengths, and `out` is `n × e`: the section's own normal is `n`'s part square to `e`, so
/// with both of unit length it is `n · chord / |n × e|`.
fn over_section<T: TayScalar>(n: Vec3<T>, e: Vec3<T>, out: Vec3<T>, chord: Vec3<T>) -> T {
    n.dot(chord) * (e.dot(e) / out.dot(out)).sqrt_s()
}

/// Whether a chord whose end is `over` the tangent at the toe (below 0: under it), `square`
/// its length squared, heads back towards the root (`back`) so little under it that it dips
/// at most `within` into a section that bends away by at least `bend`. At the slope `θ` it
/// dips at most `(1 - cos θ) / bend`, so `sin² θ` may be `v (2 - v)`, `v = bend within`.
fn dips_little(over: Ivl, square: Ivl, back: bool, bend: f64, within: f64) -> bool {
    let v = (Ivl::from(bend) * Ivl::from(within)).lo.clamp(0.0, 1.0);
    let sine = Ivl::from(v) * (Ivl::from(2.0) - Ivl::from(v));
    over.lo >= -within || (back && (square * Ivl::from(sine.lo) - over * over).lo > 0.0)
}

/// The curvature at `uv` of the section of `surface` by the plane square to the unit vector
/// `e`, positive where it bends towards the natural normal; as `Ray::over` encloses it.
fn bend_at(surface: &Surface, uv: Point2, e: Vec3) -> Option<f64> {
    let j = surface.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let n = su.cross(sv);
    let (a, b) = (-sv.dot(e), su.dot(e));
    let form = a * a * j.get(2, 0)?.dot(n)
        + 2.0 * a * b * j.get(1, 1)?.dot(n)
        + b * b * j.get(0, 2)?.dot(n);
    let out = n.cross(e).length();
    Some(form / (out * out * out)).filter(|k| k.is_finite())
}

/// The direction out of the quadric `surface` at its point `p`, not a unit vector; `None` for
/// another surface.
fn out_of(surface: &Surface, p: Point3) -> Option<Vec3> {
    let (frame, axis) = match surface {
        Surface::Sphere(s) => return Some(p - s.frame().origin()),
        Surface::Cylinder(c) => (c.frame(), c.frame().z().as_vec()),
        Surface::Cone(c) => (c.frame(), c.frame().z().as_vec()),
        _ => return None,
    };
    let w = p - frame.origin();
    Some(w - axis * w.dot(axis))
}

impl Joint<'_> {
    /// Whether a flat bead's chord has to be read: not between two planes, where it is the
    /// third side of a triangle.
    pub(super) fn chord_read(&self) -> bool {
        !self
            .supports
            .iter()
            .all(|s| matches!(s.surface, Surface::Plane(_)))
    }

    /// Each support as it lies at the station `s`: the bead is on the side of its tangent
    /// plane at the root that the other face leaves to (one side all along the joint, as the
    /// corner's rise is proved to keep its sign, [`Joint::prove_rise`]).
    fn seen(&self, s: &Station) -> Option<[Seen; 2]> {
        let [s1, s2] = &self.supports;
        let [u1, u2] = s.root_uv;
        let (n1, n2) = (normal_at(s1.surface, u1)?, normal_at(s2.surface, u2)?);
        let into = |n: Vec3, side: f64| n.cross(s.tangent) * side;
        let one = |surface: &Surface, n: Vec3, other: Vec3| {
            let towards = n.dot(other).signum();
            let shape = match (surface, out_of(surface, s.root)) {
                (Surface::Plane(_), _) => Shape::Flat,
                (_, Some(out)) if out.dot(n) * towards > 0.0 => Shape::Outside,
                (_, Some(_)) => Shape::Hollow,
                _ => Shape::Any,
            };
            Seen { shape, towards }
        };
        Some([
            one(s1.surface, n1, into(n2, s2.side)),
            one(s2.surface, n2, into(n1, s1.side)),
        ])
    }

    /// What the chord of the station `s` does by each support, `within` allowed. On a surface
    /// that is not a plane or a quadric only the way the section comes to the toe is read:
    /// [`Sees::Clear`] is no proof there, and a chord under it is [`Sees::Open`].
    fn sees_at(&self, s: &Station, within: f64) -> Option<[Sees; 2]> {
        let [seen1, seen2] = self.seen(s)?;
        let ([s1, s2], [f1, f2], [u1, u2]) = (&self.supports, s.feet, s.uv);
        let one = |sup: &Support<'_>, seen: Seen, foot: Point3, other: Point3, uv: Point2| {
            let chord = other - foot;
            match seen.shape {
                Shape::Outside => Some(Dip::new(sup.surface, foot.to_vec(), chord)?.sees(within)),
                Shape::Hollow => inside(sup.surface, other.to_vec(), within),
                Shape::Flat => {
                    let n = normal_at(sup.surface, uv)?;
                    Some(over_plane(Ivl::from(n.dot(chord) * seen.towards), within))
                }
                Shape::Any => {
                    let n = normal_at(sup.surface, uv)?;
                    let out = n.cross(s.tangent);
                    let over = over_section(n, s.tangent, out, chord) * seen.towards;
                    let back = out.dot(chord) * sup.side < 0.0;
                    let bend =
                        bend_at(sup.surface, uv, s.tangent).map_or(0.0, |k| -k * seen.towards);
                    let square = Ivl::from(chord.dot(chord));
                    let little = dips_little(Ivl::from(over), square, back, bend, within);
                    Some(if little { Sees::Clear } else { Sees::Open })
                }
            }
        };
        Some([one(s1, seen1, f1, f2, u1)?, one(s2, seen2, f2, f1, u2)?])
    }

    /// The first support the chord of the station `s` enters by more than `within`, shown at a
    /// point: of the chord in a plane or a quadric, else of the section ([`Joint::dips_at`]).
    /// `None` is no proof.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn cut_at(
        &self,
        s: &Station,
        within: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<usize>, BeadError> {
        for (i, sees) in self.sees_at(s, within).into_iter().flatten().enumerate() {
            if sees == Sees::Cuts
                || (sees == Sees::Open && self.dips_at(i, s, within, budget, cx)?)
            {
                return Ok(Some(i));
            }
        }
        Ok(None)
    }

    /// Whether a point of support `i`'s section at the station `s`, between its root and its
    /// toe, is found past the chord by more than `within`: the deepest is looked for by the
    /// golden section. Its depth in the station's plane is taken times the sine between that
    /// plane's normal and the surface's, to first order the depth square to the surface.
    fn dips_at(
        &self,
        i: usize,
        s: &Station,
        within: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let (Some(sup), Some(&foot), Some(&other), Some(&uv), Some(&root_uv)) = (
            self.supports.get(i),
            s.feet.get(i),
            s.feet.get(1 - i.min(1)),
            s.uv.get(i),
            s.root_uv.get(i),
        ) else {
            return Ok(false);
        };
        let (chord, home) = (other - foot, s.root - foot);
        let line = chord.cross(s.tangent);
        let Some(line) = (line * line.dot(home).signum()).normalized() else {
            return Ok(false);
        };
        let line = line.as_vec();
        // the depth at `rho` from the root; none beside the chord's ends
        let mut depth = |rho: f64| -> Result<f64, BeadError> {
            cx.stop.check()?;
            let near = Some((root_uv, uv));
            let found = self.foot(i, s.root, s.tangent, rho, near, budget, cx)?;
            let Ok((p, at, _)) = found else {
                return Ok(f64::NEG_INFINITY);
            };
            let (w, square) = (p - foot, chord.dot(chord));
            let beside = (0.0..=square).contains(&w.dot(chord));
            let lean = normal_at(sup.surface, at).map(|n| n.cross(s.tangent).length());
            Ok(match lean {
                Some(lean) if beside => -w.dot(line) * lean,
                _ => f64::NEG_INFINITY,
            })
        };
        let golden = 0.5 * (scx_num::vector3d::sqrt(5.0) - 1.0);
        let (mut lo, mut hi) = (0.0, home.length());
        let (mut x, mut y) = (hi - golden * (hi - lo), lo + golden * (hi - lo));
        let (mut at_x, mut at_y) = (depth(x)?, depth(y)?);
        for _ in 0..DEEPEST_STEPS {
            if at_x.max(at_y) > within {
                return Ok(true);
            }
            // (level: towards the toe, where the section comes to the chord)
            if at_x > at_y {
                (hi, y, at_y) = (y, x, at_x);
                x = hi - golden * (hi - lo);
                at_x = depth(x)?;
            } else {
                (lo, x, at_x) = (x, y, at_y);
                y = lo + golden * (hi - lo);
                at_y = depth(y)?;
            }
        }
        Ok(at_x.max(at_y) > within)
    }

    /// Whether the chord is clear of both supports at every parameter of `span`, at the
    /// joint's legs, `within` allowed.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn clear_over(
        &self,
        span: [f64; 2],
        within: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Chord, BeadError> {
        let legs = self.legs();
        let [a, b] = span;
        let middle = self.try_station(0.5 * (a + b), legs, None, None, budget, cx)?;
        let Some(seen) = middle.ok().and_then(|s| self.seen(&s)) else {
            return Ok(Chord::NoFeet);
        };
        let law = LegLaw::whole(legs);
        let Some(paired) = self.paired_pieces(law, a, b, budget, cx)? else {
            return Ok(Chord::NoFeet);
        };
        // (ends, halvings for the feet's proof, halvings for the test)
        let mut work: Vec<_> = paired.into_iter().map(|ends| (ends, 0, 0)).collect();
        while let Some((ends, proving, deciding)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let (proving, deciding) = match self.prove_part(&ends, legs) {
                None if proving >= PROOF_HALVINGS => return Ok(Chord::NoFeet),
                None => (proving + 1, deciding),
                Some(part) => match self.part_clear(&part, seen, (deciding, within), budget, cx)? {
                    Chord::Clear => continue,
                    Chord::Open(i, _)
                        if deciding
                            < match seen.get(i).map(|s| s.shape) {
                                Some(Shape::Any) => BRANCH_HALVINGS,
                                _ => bound::BOUND_HALVINGS,
                            } =>
                    {
                        (proving, deciding + 1)
                    }
                    Chord::Open(i, at) => {
                        // not decided: cut only where a station shows it
                        let (from, to) = part.span();
                        let t = 0.5 * (from + to);
                        let Ok(s) = self.try_station(t, legs, None, None, budget, cx)? else {
                            return Ok(Chord::Open(i, at));
                        };
                        let cut = self.cut_at(&s, within, budget, cx)?;
                        let cut = cut.and_then(|i| Some((i, s.feet.get(i).copied()?)));
                        return Ok(cut.map_or(Chord::Open(i, at), |(i, at)| Chord::Cuts(i, at)));
                    }
                    decided => return Ok(decided),
                },
            };
            let Some(mid) = self.middle_toes(&ends, legs, budget, cx)? else {
                return Ok(Chord::NoFeet);
            };
            let [from, to] = ends;
            work.push(([mid, to], proving, deciding));
            work.push(([from, mid], proving, deciding));
        }
        Ok(Chord::Clear)
    }

    /// The module's test over one part, halved `halved` times, `within` allowed.
    fn part_clear(
        &self,
        part: &Part,
        seen: [Seen; 2],
        (halved, within): (usize, f64),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Chord, BeadError> {
        let [from, _] = &part.ends;
        let Some((root, tangent, feet)) = self.feet_models(part) else {
            let at = from.first().map_or(Point3::ORIGIN, |t| t.foot);
            return Ok(Chord::Open(0, at));
        };
        let [(f1, n1), (f2, n2)] = feet;
        for (i, ((foot, other, n), seen)) in [(f1, f2, n1), (f2, f1, n2)]
            .into_iter()
            .zip(seen)
            .enumerate()
        {
            let (Some(sup), Some(toe)) = (self.supports.get(i), from.get(i)) else {
                continue;
            };
            let sees = match seen.shape {
                Shape::Outside => {
                    Dip::new(sup.surface, foot, other - foot).map_or(Sees::Open, |d| d.sees(within))
                }
                Shape::Flat => {
                    let over = n.dot(other - foot) / n.dot(n).sqrt_tm();
                    over_plane(over.range() * Ivl::from(seen.towards), within)
                }
                Shape::Hollow => inside(sup.surface, other, within).unwrap_or(Sees::Open),
                Shape::Any => {
                    let models = [root, tangent, foot, other, n];
                    let part = (part, halved, within);
                    if self.branch_clear(i, part, &models, seen.towards, budget, cx)? {
                        Sees::Clear
                    } else {
                        Sees::Open
                    }
                }
            };
            match sees {
                Sees::Clear => {}
                Sees::Cuts => return Ok(Chord::Cuts(i, toe.foot)),
                Sees::Open => return Ok(Chord::Open(i, toe.foot)),
            }
        }
        Ok(Chord::Clear)
    }

    /// Whether support `i`'s section from the root to its toe is shown on the root's side of the
    /// chord's line, or past it by at most `within`, over `part`, for any surface, the leg's steps as fine as the part is
    /// `halved`: `models` are the root, the joint's derivative, the toe, the other toe and the
    /// support's normal at the toe, which `towards` turns to the bead.
    fn branch_clear(
        &self,
        i: usize,
        (part, halved, within): (&Part, usize, f64),
        models: &[Vec3<Model>; 5],
        towards: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let [root, tangent, foot, other, n] = *models;
        let [from, to] = &part.ends;
        let (Some(sup), Some(path), Some(a), Some(b)) = (
            self.supports.get(i),
            part.paths.get(i),
            from.get(i),
            to.get(i),
        ) else {
            return Ok(false);
        };
        let range = |v: Vec3<Model>| Vec3::new(v.x.range(), v.y.range(), v.z.range());
        // the unit vector square to the chord in the station's plane, towards the root
        let line = (other - foot).cross(tangent);
        let line = line * line.dot(line).sqrt_tm().recip();
        let side = line.dot(root - foot).range();
        let rootward = if side.lo > 0.0 {
            range(line)
        } else if side.hi < 0.0 {
            range(line) * Ivl::from(-1.0)
        } else {
            return Ok(false);
        };
        let mut cover = StripCover::with_rays(halved);
        if self
            .prove_chain(i, a, b, sup.leg, path, Some(&mut cover), budget, cx)?
            .is_none()
        {
            return Ok(false);
        }
        let toe = range(foot - root);
        if let Some(bend) = cover.bends_away(towards) {
            // the other toe over the tangent at the toe, or so little under it that the chord
            // dips at most `within`, by the least curvature
            let (chord, out) = (other - foot, n.cross(tangent));
            let over = over_section(n, tangent, out, chord).range() * Ivl::from(towards);
            let back = (out.dot(chord).range() * Ivl::from(sup.side)).hi < 0.0;
            let square = chord.dot(chord).range();
            return Ok(dips_little(over, square, back, bend, within));
        }
        // from the toe's box down: how far under the chord's line the section can have got,
        // each box adding its rate towards the root times its share of the leg. Once that is
        // past `within`, each box itself has to be over the line
        let mut under = Some(0.0_f64);
        for ray in cover.rays.iter().flatten().rev() {
            let [r0, r1] = ray.rho;
            // the section's direction, and its rate over the line as its distance from the
            // root grows: `P' = d ρ / (w · d)`
            let forth = ray.w.dot(ray.out);
            let rate = ray.out.dot(rootward) * Ivl::new(r0, r1);
            let step = Ivl::from(r1) - Ivl::from(r0);
            under = under
                .filter(|_| forth.lo > 0.0)
                .map(|u| (Ivl::from(u) + rate / forth * step).hi.max(u))
                .filter(|&u| u <= within);
            let over = (ray.w - toe).dot(rootward).lo >= -within;
            if under.is_none() && !over {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The spans of `plan` outside the shaped ends' zones `laws` ([`Joint::toe_laws`]).
    fn whole_spans(plan: &Plan, laws: &[Piece]) -> Vec<[f64; 2]> {
        let cut = |&[mut lo, mut hi]: &[f64; 2]| {
            for zone in laws {
                let (a, b) = (zone.a.min(zone.b), zone.a.max(zone.b));
                if a <= lo && b < hi {
                    lo = lo.max(b);
                } else if b >= hi && a > lo {
                    hi = hi.min(a);
                } else if a <= lo && b >= hi {
                    return None;
                }
            }
            (lo < hi).then_some([lo, hi])
        };
        plan.within.iter().filter_map(cut).collect()
    }

    /// Refuses a flat bead whose chord enters a support: `cut` is what the check stations
    /// found ([`Joint::cut_at`]: the support, its toe there), else the chord is proved clear
    /// over the spans of `plan` outside the zones `laws`. A dip within the resolution's zone
    /// touches and passes.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::ChordCutsFace`]; the feet's own refusal where they are not proved, and
    /// [`BeadUnsupported::ChordNotProved`] where the chord is not decided; budget and stop.
    pub(super) fn chord_clears(
        &self,
        cut: Option<(usize, Point3)>,
        plan: &Plan,
        laws: &[Piece],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        if let Some((i, at)) = cut {
            return Err(self.chord_cuts(i, at, plan, budget, cx)?);
        }
        let zone = cx.doc.resolution().zone().mm();
        for span in Self::whole_spans(plan, laws) {
            let (i, at) = match self.clear_over(span, zone, budget, cx)? {
                Chord::Clear => continue,
                Chord::Cuts(i, at) => return Err(self.chord_cuts(i, at, plan, budget, cx)?),
                Chord::Open(i, at) => (i, at),
                Chord::NoFeet => {
                    let [a, b] = span;
                    self.prove_law(LegLaw::whole(self.legs()), a, b, budget, cx)?;
                    (0, self.curve.point(0.5 * (a + b)))
                }
            };
            let face = self.supports.get(i).map(|s| s.face);
            return Err(face.map_or(
                BeadError::Defect(crate::error::BeadDefect::Station),
                |face| BeadError::Unsupported(BeadUnsupported::ChordNotProved { face, at }),
            ));
        }
        Ok(())
    }

    /// The refusal of a chord that enters support `i` near its toe `at`, naming a leg found
    /// that clears both supports with the other kept ([`Joint::leg_clear`]): the leg on `i` where its section
    /// curves out to the chord, the other face's where the other toe is behind a plane or
    /// outside a bore.
    fn chord_cuts(
        &self,
        i: usize,
        at: Point3,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        let defect = || BeadError::Defect(crate::error::BeadDefect::Station);
        let cuts = self.supports.get(i).ok_or_else(defect)?;
        let own = match (cuts.surface, self.seen_at(plan, budget, cx)?) {
            (Surface::Plane(_), _) => false,
            (_, Some(seen)) => seen.get(i).is_none_or(|s| s.shape != Shape::Hollow),
            _ => true,
        };
        let on = if own { i } else { 1 - i };
        let shrunk = self.supports.get(on).ok_or_else(defect)?;
        let fit = self.leg_clear(on, plan, budget, cx)?;
        Ok(BeadError::Refused(BeadRefusal::ChordCutsFace {
            cuts: cuts.face,
            at,
            face: shrunk.face,
            leg: Length::from_mm(shrunk.leg),
            fit: fit.map(Length::from_mm),
        }))
    }

    /// `refused` (side `i`'s refusal at a check station) with the leg a "no toe" names taken
    /// down, where the bead is `flat`, until its chord is proved clear too: a leg a retry
    /// passes. Any other refusal is as it is.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn no_toe_chord(
        &self,
        i: usize,
        flat: bool,
        mut refused: BeadError,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        if let BeadError::Refused(BeadRefusal::NoToe { fit, .. }) = &mut refused
            && let Some(leg) = fit.map(Length::mm).filter(|_| flat)
        {
            let trial = self.with_leg(i, leg);
            if !trial.chord_proved(budget, cx)? {
                *fit = trial.leg_clear(i, plan, budget, cx)?.map(Length::from_mm);
            }
        }
        Ok(refused)
    }

    /// [`Joint::seen`] at the middle of `plan`'s first span.
    fn seen_at(
        &self,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[Seen; 2]>, BeadError> {
        let Some(&[a, b]) = plan.within.first() else {
            return Ok(None);
        };
        let s = self.try_station(0.5 * (a + b), self.legs(), None, None, budget, cx)?;
        Ok(s.ok().and_then(|s| self.seen(&s)))
    }

    /// A leg on support `on`, no longer than its own, that serves: halved down to where the
    /// chords pass by both supports at the check stations, then taken down until the bead's
    /// feet and chord are proved at it over every span, with nothing allowed for a dip. `None`
    /// where none was found so, which does not show that there is none.
    fn leg_clear(
        &self,
        on: usize,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<f64>, BeadError> {
        let Some(asked) = self.supports.get(on).map(|s| s.leg) else {
            return Ok(None);
        };
        let ts = self.check_stations(&plan.within);
        let clear = |leg: f64, budget: &mut Budget| -> Result<bool, BeadError> {
            let trial = self.with_leg(on, leg);
            let mut near: Option<Station> = None;
            for &t in &ts {
                cx.stop.check()?;
                match trial.try_station(t, trial.legs(), near.as_ref(), None, budget, cx)? {
                    Ok(s) if trial.sees_at(&s, 0.0) == Some([Sees::Clear; 2]) => near = Some(s),
                    _ => return Ok(false),
                }
            }
            Ok(true)
        };
        let (mut lo, mut hi) = (0.0_f64, asked);
        for _ in 0..FIT_STEPS {
            if hi - lo <= FIT_BRACKET * hi {
                break;
            }
            let mid = 0.5 * (lo + hi);
            if clear(mid, budget)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let zone = cx.doc.resolution().zone().mm();
        for share in FIT_SHARES {
            let leg = lo * (1.0 - share);
            if leg <= zone {
                return Ok(None);
            }
            if self.with_leg(on, leg).chord_proved(budget, cx)? {
                return Ok(Some(leg));
            }
        }
        Ok(None)
    }

    /// Whether the feet and the chord are proved over every segment at the joint's legs, the
    /// chord with nothing allowed for a dip.
    fn chord_proved(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, BeadError> {
        for span in self.segments() {
            let [a, b] = span;
            match self.prove_law(LegLaw::whole(self.legs()), a, b, budget, cx) {
                Ok(_) => {}
                Err(BeadError::Refused(_) | BeadError::Unsupported(_)) => return Ok(false),
                Err(e) => return Err(e),
            }
            if !matches!(self.clear_over(span, 0.0, budget, cx)?, Chord::Clear) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_curve::{Curve, Line};
    use scx_num::budget::Stop;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cone, Plane};

    use super::super::proof::tests::{body, joint};
    use super::*;

    /// The zone the chords are allowed.
    const W: f64 = 1e-5;

    /// The cone of radius 1 at the origin, opening along z by `slope`, as a chord from the
    /// toe (1, 0, 0) is judged by it, in numbers and in models.
    fn by_cone(slope: f64, chord: Vec3) -> Sees {
        let radius = Length::from_mm(1.0);
        let turned = Cone::new(Frame::WORLD, radius, fmath::atan(slope), Sense::Forward).unwrap();
        let surface = Surface::Cone(turned);
        let sees = Dip::new(&surface, Vec3::X, chord).unwrap().sees(W);
        let model = |v: Vec3| lifted::<Model>(v);
        let models = Dip::new(&surface, model(Vec3::X), model(chord)).unwrap();
        // (the models' rounding may leave a chord at the limit open)
        assert!(
            [sees, Sees::Open].contains(&models.sees(W)),
            "{slope} {chord:?}"
        );
        sees
    }

    /// The deepest the chord gets under that cone, square to it, on a grid closed in on.
    fn depth(slope: f64, c: Vec3) -> f64 {
        let at = |s: f64| 1.0 + slope * c.z * s - fmath::hypot(1.0 + c.x * s, c.y * s);
        let best = |points: &mut dyn Iterator<Item = f64>| {
            points.fold(0.0, |b, s| if at(s) > at(b) { s } else { b })
        };
        let (mut s, mut step) = (
            best(&mut (0..=400).map(|i| f64::from(i) / 400.0)),
            1.0 / 400.0,
        );
        for _ in 0..40 {
            s = best(
                &mut [-1.0, -0.5, 0.0, 0.5, 1.0]
                    .map(|k| (s + k * step).clamp(0.0, 1.0))
                    .into_iter(),
            );
            step *= 0.6;
        }
        at(s) / (1.0 + slope * slope).sqrt()
    }

    /// A chord that runs along a cone is judged by the radius where it is, not at its toe.
    /// Down a narrowing one it is 1.35e-5 deep half way (the zone 1e-5) where the toe's
    /// radius would clear it; up a widening one it is 0.9e-5 deep where that would cut it.
    #[test]
    fn a_chord_along_a_cone_is_judged_by_the_radius_where_it_is() {
        let down = Vec3::new(-0.60004, 0.006, -6.0);
        let half = (0.7 - fmath::hypot(0.69998, 0.003)) / 1.01_f64.sqrt();
        assert!((half - 1.350_392_28e-5).abs() < 1e-12);
        assert!(depth(0.1, down) >= half);
        assert!(by_cone(0.1, down) == Sees::Cuts);
        let up = Vec3::new(0.6 - 2.03e-5, 0.006, 6.0);
        let deep = depth(0.1, up);
        assert!(0.8e-5 < deep && deep < W, "{deep}");
        assert!(by_cone(0.1, up) == Sees::Clear);
    }

    /// Cones and chords of many slopes, both ways along them: clear exactly where the deepest
    /// point is no deeper than the zone, else cut.
    #[test]
    fn chords_beside_cones_are_clear_exactly_where_they_dip_no_deeper_than_the_zone() {
        let mut counts = [0; 2];
        for slope in [0.01, 0.1, 0.5, 1.5] {
            for run in [-0.95, -0.5, -0.1, -0.003, 0.003, 0.1, 0.9] {
                for across in [3e-4, 3e-3, 0.03, 0.3, 1.5] {
                    for under in [-1e-3, 1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3, 1e-2] {
                        let c = Vec3::new(run - under, across, run / slope);
                        let deep = depth(slope, c);
                        if (deep - W).abs() < 1e-6 * W {
                            continue;
                        }
                        let clear = deep < W;
                        counts[usize::from(clear)] += 1;
                        let want = if clear { Sees::Clear } else { Sees::Cuts };
                        assert!(by_cone(slope, c) == want, "{slope} {c:?}: {deep}");
                    }
                }
            }
        }
        assert!(counts.iter().all(|&n| n > 200), "{counts:?}");
    }

    /// `y = -x²/2 + sqrt(6) x z` over x from 0 to 2 (along v) and z from -1 to 1 (along u).
    fn slanting() -> Surface {
        let k = |p: usize, a: f64, b: f64| {
            KnotVector::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
        };
        let g = 6.0_f64.sqrt();
        // (the corners, and at x = 1 the blossom)
        let points = [-1.0, 1.0]
            .iter()
            .flat_map(|&z| [[0.0, 0.0, z], [1.0, g * z, z], [2.0, -2.0 + 2.0 * g * z, z]]);
        let net = Net::new(2, 3, points.collect()).unwrap();
        let image = NurbsSurface::new(k(1, -1.0, 1.0), k(2, 0.0, 2.0), net, None).unwrap();
        Surface::Nurbs(Arc::new(image))
    }

    /// A face that leans to the station's plane: the section by z = 0 is `y = -x²/2`, and at
    /// the toe (1, -1/2) the surface's normal is square to the plane but for a sine of 1/2.
    /// The straight face from there to `(0, h)` is the section's tangent at `h = 1/2`; under
    /// that by `d` it dips by `d²/2` along y. Read with the surface's normal curvature and
    /// normal as they are, the dip would come out half as deep.
    #[test]
    fn a_leaning_face_is_judged_by_its_section() {
        let face = slanting();
        let toe = Point2::new(0.0, 1.0);
        let n = normal_at(&face, toe).unwrap();
        assert!((n.cross(Vec3::Z).length() - 0.5).abs() < 1e-12);
        let bend = bend_at(&face, toe, Vec3::Z).unwrap();
        assert!(
            (bend + fmath::powi(2.0_f64.sqrt(), -3)).abs() < 1e-12,
            "{bend}"
        );

        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let wall = Frame::new(Point3::ORIGIN, Vec3::new(-1.0, 0.0, 0.0), Vec3::Z).unwrap();
        let wall = Surface::Plane(Plane::new(wall));
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let cube = body(Document::default());
        let mut j = joint(&cube, &line, &face, &wall);
        j.supports[0].leg = 1.25_f64.sqrt();
        let mut judge = |dip: f64| {
            // the depth square to the chord is `d²/2` times the tangent's cosine
            let under = (2.0 * dip * 2.0_f64.sqrt()).sqrt();
            let j = j.with_leg(1, 0.5 - under);
            let over = j.clear_over([-1e-4, 1e-4], W, &mut budget, &cx).unwrap();
            let s = j.try_station(0.0, j.legs(), None, None, &mut budget, &cx);
            let cut = j.cut_at(&s.unwrap().unwrap(), W, &mut budget, &cx).unwrap();
            (over, cut)
        };
        assert!(matches!(judge(0.7e-5), (Chord::Clear, None)));
        // not clear, nor deep enough square to the face to be shown cut
        assert!(matches!(judge(1.5e-5), (Chord::Open(0, _), None)));
        assert!(matches!(judge(5e-5), (Chord::Cuts(0, _), Some(0))));
    }
}
