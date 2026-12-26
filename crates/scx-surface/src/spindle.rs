// Written for solidcorex. Apache-2.0.
//! One part of a spindle torus: the apple or the lemon, each a [`Revolution`] of an arc of
//! its tube (PF1067).
//!
//! A torus `O + (R + r cos v) (cos u X + sin u Y) + r sin v Z` whose minor radius `r` is
//! above `|R|` (a spindle torus; STEP's `TOROIDAL_SURFACE` written so, or a
//! `DEGENERATE_TOROIDAL_SURFACE`) passes through its own axis twice. Its tube splits there
//! into two closed surfaces with the same two apexes on the axis: the **apple**, the outer
//! part, and the **lemon**, the inner part. [`Torus`](crate::Torus) holds neither (it refuses
//! `r >= R`); each part is a whole turn of one arc of a tube circle: the arc of the circle
//! centred `|R|` from the axis that lies on its side of the axis for the apple, the arc of the
//! circle centred `|R|` the other way, also on the near side, for the lemon. `R` may be
//! negative (some writers use that for a spindle torus): the formula is the same, with the
//! two circles swapped.
//!
//! Each part is built as the torus formula takes it, normal and all: on the part whose tube
//! centre is at `R` the generator is the torus's own `u = 0` meridian (`b = r Z`); on the
//! other it is the meridian at `u = 1/2` turned back by half a turn (`b = -r Z`), so the
//! surface normal is the torus formula's `S_u x S_v` on both. The torus's own normal points
//! out of the region the spindle torus encloses past the lemon, so with `R > 0` it points out
//! of the apple and into the lemon, and with `R < 0` the other way.
//!
//! The surface's `u` is the torus's (a turn over `[0, 1]` from `X` on the generator's side);
//! its `v` is the arc's angle `t` in quarter arcs ([`Arcs::turn`]`(1)`), `t = 0` on the
//! circle's point furthest from the axis on that side. [`SpindlePart::over`] is the face box:
//! `u` the whole turn, `v` from apex to apex.

use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use std::f64::consts::FRAC_PI_2;

use crate::error::{Size, SurfaceError, positive};
use crate::{Procedural, ProceduralError, Revolution};

/// A side point closer than this share of the torus's size to telling the parts apart picks
/// neither: it lies on both (an apex) or on neither nearer.
const SIDE_TIE: f64 = 1e-9;

/// Which closed part of a spindle torus.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TorusPart {
    /// The outer part, round the lemon: STEP's `select_outer` true.
    Apple,
    /// The inner part, inside the apple: STEP's `select_outer` false.
    Lemon,
}

/// The apple or the lemon of a spindle torus as a revolution of its tube arc, with its face
/// box. See the [module](self).
#[derive(Clone, Debug)]
pub struct SpindlePart {
    part: TorusPart,
    surface: Procedural,
    over: Extent2d,
}

impl SpindlePart {
    /// The `part` of the torus `frame.origin + (major + minor cos v) (cos u X + sin u Y) +
    /// minor sin v Z` whose tube reaches its axis (`minor >= |major|`). `major` may be
    /// negative or zero (a zero major radius gives the sphere twice over: the apple with the
    /// torus's normal on `v` in `[-1/4, 1/4]`, outward, and the lemon with it inward).
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::NotFinite`] for either radius,
    /// [`SurfaceError::Negative`] or [`SurfaceError::Degenerate`] for the minor radius;
    /// [`SurfaceError::Degenerate`] ([`Size::Minor`]) when the tube does not reach the axis
    /// (`minor < |major|`, a ring torus: [`Torus::new`](crate::Torus::new)), and for the lemon
    /// of a horn torus (`minor == |major|`), which is a point.
    pub fn new(
        frame: &Frame,
        major: Length,
        minor: Length,
        part: TorusPart,
    ) -> Result<Self, SurfaceError> {
        let (major, minor) = sizes(major, minor)?;
        // The part whose tube centre lies at `+|R|` along X from the axis is the apple; the
        // torus formula's own meridian (`u = 0`) has its centre at `R`.
        let own = (part == TorusPart::Apple) == (major >= 0.0);
        Self::built(frame, major, minor, own, part)
    }

    /// The part of the torus ([`SpindlePart::new`]'s) that `side` lies on: the one whose
    /// tube circle passes nearer `side`.
    ///
    /// # Errors
    ///
    /// [`SpindlePart::new`]'s, and `Refused` [`SurfaceError::SideAmbiguous`] for a side point
    /// that is not finite or is as near one part as the other (an apex, or any point of a
    /// torus with zero major radius, whose two parts are one sphere).
    pub fn at(
        frame: &Frame,
        major: Length,
        minor: Length,
        side: Point3,
    ) -> Result<Self, SurfaceError> {
        let (major, minor) = sizes(major, minor)?;
        let w = side - frame.origin();
        let (x, y, h) = (
            w.dot(frame.x().as_vec()),
            w.dot(frame.y().as_vec()),
            w.dot(frame.z().as_vec()),
        );
        let rho = fmath::hypot(x, y);
        let own = (fmath::hypot(rho - major, h) - minor).abs();
        let other = (fmath::hypot(rho + major, h) - minor).abs();
        let tie = SIDE_TIE * (major.abs() + minor + w.length());
        // (A side point not finite makes the gap NaN, refused with the tie.)
        if (own - other).abs().partial_cmp(&tie) != Some(core::cmp::Ordering::Greater) {
            return Err(SurfaceError::SideAmbiguous { own, other });
        }
        let own = own < other;
        let apple = own == (major >= 0.0);
        let part = if apple {
            TorusPart::Apple
        } else {
            TorusPart::Lemon
        };
        Self::built(frame, major, minor, own, part)
    }

    /// The part on the torus's own meridian (`own`) or on the one across the axis.
    fn built(
        frame: &Frame,
        major: f64,
        minor: f64,
        own: bool,
        part: TorusPart,
    ) -> Result<Self, SurfaceError> {
        let (x, z) = (frame.x().as_vec(), frame.z().as_vec());
        // The tube centre's signed distance from the axis along X, and the meridian plane's
        // normal: `-Y` makes the circle's own y `Z`, `Y` makes it `-Z`.
        let (centre, normal) = if own {
            (major, -frame.y().as_vec())
        } else {
            (-major, frame.y().as_vec())
        };
        let cos = -centre / minor;
        if !(-1.0..1.0).contains(&cos) {
            return Err(SurfaceError::Degenerate {
                size: Size::Minor,
                value: minor,
            });
        }
        let theta = fmath::acos(cos);
        let at = frame.origin() + x * centre;
        let circle_frame =
            Frame::from_axes(at, x, normal).map_err(|_| SurfaceError::NotFinite {
                size: Size::Major,
                value: major,
            })?;
        let circle =
            Circle::new(circle_frame, Length::from_mm(minor), Sense::Forward).map_err(|_| {
                SurfaceError::Degenerate {
                    size: Size::Minor,
                    value: minor,
                }
            })?;
        let k = (theta / FRAC_PI_2).ceil();
        let range = Extent1d::new(-k * FRAC_PI_2, k * FRAC_PI_2)
            .ok_or(SurfaceError::Procedural(ProceduralError::NotFinite))?;
        let rev = Revolution::new(&Curve::Circle(circle), range, frame.origin(), z)
            .map_err(SurfaceError::Procedural)?;
        let surface = Procedural::new(rev).map_err(SurfaceError::Procedural)?;
        let turn = Arcs::turn(1.0);
        let over = Extent2d::from_bounds(0.0, turn.parameter(-theta), 1.0, turn.parameter(theta))
            .ok_or(SurfaceError::Degenerate {
            size: Size::Minor,
            value: minor,
        })?;
        Ok(Self {
            part,
            surface,
            over,
        })
    }

    /// Which part.
    #[must_use]
    pub const fn part(&self) -> TorusPart {
        self.part
    }

    /// The revolution: `u` the torus's turn, `v` the arc's angle in quarter arcs.
    #[must_use]
    pub const fn surface(&self) -> &Procedural {
        &self.surface
    }

    /// The part's face box: `u` over `[0, 1]`, `v` from apex to apex.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The part's exact NURBS form over [`SpindlePart::over`], in the same uv.
    ///
    /// # Errors
    ///
    /// [`Procedural::to_nurbs`]'s, on overflow only.
    pub fn to_nurbs(&self) -> Result<NurbsSurface<3>, SurfaceError> {
        self.surface.to_nurbs(&self.over)
    }
}

/// A revolution read as a spindle torus (row `PF1080a`, the pin's `Torus` with its tube past its
/// axis): the torus `O + (R + r cos v) (cos u X + sin u Y) + r sin v Z` about the
/// revolution's axis whose meridian circle is the generator's. Proved from the definition: the
/// generator is a circle arc (a conic whose semi-diameters are square and of one length, or a
/// rational quadratic NURBS curve each of whose pieces is an exact arc of one circle, as
/// `scx_make::revolve` writes a spindle's arc), its plane holds the axis, and its centre lies
/// off the axis by less than its radius. `R` is that distance (`> 0`), `X` points from the axis
/// to the circle's centre and `O` is the centre's foot on the axis.
///
/// The view is the surface's closed form; it adds no representation (a spindle face stays a
/// [`Revolution`]). Its consumers (the STEP writer, closed-form rounds) read the numbers here.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpindleView {
    frame: Frame,
    major: f64,
    minor: f64,
    /// The generator circle's radii to its angle 0 and a quarter turn on, parts along `x`:
    /// the circle's point at its angle `t` is `R + ax cos t + bx sin t` from the axis along
    /// `x` (for a conic generator its own angle; for a NURBS one, from its first point).
    ax: f64,
    bx: f64,
    /// How far the revolution may stand from the torus ([`SpindleView::miss`]).
    miss: f64,
    /// The part the whole generator lies on, `None` where it reaches across the axis.
    generator: Option<TorusPart>,
}

/// A generator's circle: centre, the radii to its angle 0 and a quarter turn on (square and of
/// one length), and the points whose hull holds the generator over its range (`None` for a
/// conic, whose range is read by angle).
struct GeneratorCircle {
    centre: Point3,
    a: Vec3,
    b: Vec3,
    hull: Option<Vec<Point3>>,
    /// The farthest the generator may stand from the circle but for the flat tolerance: nothing
    /// for a conic, [`arc_off`] for a NURBS curve, infinite where that proves nothing.
    off: f64,
}

impl Revolution {
    /// The spindle torus this revolution is, if it is one ([`SpindleView`]). `None` for any
    /// other generator, a circle whose plane misses the axis (by more than its roundings,
    /// the definition's flat tolerance), a circle centred on the axis (a sphere) or one that
    /// does not reach the axis (a ring torus, whose kind is [`Torus`](crate::Torus)).
    #[must_use]
    pub fn spindle(&self) -> Option<SpindleView> {
        self.spindle_within(0.0)
    }

    /// [`Revolution::spindle`], the circle's plane allowed to miss the axis by `tol` too (a
    /// revolve whose profile the pin snaps to its `Torus` within its tolerance): its tilt
    /// carried over the circle's reach, and its offset from the axis's point. The view is
    /// built as for an exact one, about the axis and the circle centre's foot on it.
    #[must_use]
    pub fn spindle_within(&self, tol: f64) -> Option<SpindleView> {
        use crate::procedural::{FLAT, Generator};
        let g = match self.generator() {
            Generator::Conic { origin, a, b } => {
                let (aa, bb) = (a.length_squared(), b.length_squared());
                let size = aa.max(bb);
                // A circle: semi-diameters square and of one length, within their roundings.
                if (aa - bb).abs() > FLAT * size || a.dot(b).abs() > FLAT * size {
                    return None;
                }
                GeneratorCircle {
                    centre: origin,
                    a,
                    b,
                    hull: None,
                    off: 0.0,
                }
            }
            Generator::Nurbs(n) => nurbs_circle(&n)?,
            Generator::Line { .. } | Generator::Meridian { .. } => return None,
        };
        let (c, a, b) = (g.centre, g.a, g.b);
        let minor = (0.5 * (a.length_squared() + b.length_squared())).sqrt();
        let z = self.axis().as_vec();
        let n = a.cross(b);
        let w = c - self.origin();
        // The circle's plane holds the axis: square to it, and through the axis's point.
        let reach = w.length() + minor;
        if n.dot(z).abs() * reach > (FLAT * reach + tol) * n.length()
            || n.dot(w).abs() > (FLAT * reach + tol) * n.length()
        {
            return None;
        }
        let h = w.dot(z);
        let radial = w - z * h;
        let major = radial.length();
        if !(major > FLAT * (w.length() + minor) && major < minor) {
            return None;
        }
        let x = radial / major;
        let frame = Frame::from_axes(self.origin() + z * h, x, z).ok()?;
        // The circle's plane turned about its centre into the plane of `x` and `z`, which holds
        // the centre: by the angle whose sine is `n`'s part in that plane, moving no point of
        // the circle by more than the chord, `2 r sin(angle / 2) <= sqrt 2 r sin(angle)`. The
        // circle itself was read within the flat tolerance, its radius and plane, and its arcs
        // stand off it by what their own weights and poles say (`g.off`).
        let lean = fmath::hypot(n.dot(z), n.dot(x)) / n.length();
        let size = reach + (c - Point3::ORIGIN).length();
        let miss = core::f64::consts::SQRT_2 * minor * lean + 8.0 * FLAT * size + g.off;
        let miss = if miss.is_finite() {
            miss
        } else {
            f64::INFINITY
        };
        let mut view = SpindleView {
            frame,
            major,
            minor,
            ax: a.dot(x),
            bx: b.dot(x),
            miss,
            generator: None,
        };
        view.generator = match g.hull {
            None => {
                let r = self.range();
                let turn = Arcs::turn(1.0);
                view.part(Extent1d::new(turn.angle(r.min()), turn.angle(r.max()))?)
            }
            Some(hull) => {
                let o = frame.origin();
                let tie = FLAT_PART * (major + minor);
                let along: Vec<f64> = hull.iter().map(|&p| (p - o).dot(x)).collect();
                if along.iter().all(|&d| d >= -tie) {
                    Some(TorusPart::Apple)
                } else if along.iter().all(|&d| d <= tie) {
                    Some(TorusPart::Lemon)
                } else {
                    None
                }
            }
        };
        Some(view)
    }
}

/// The torus a spindle part's face is recorded on, `(rho -+ R)^2 + h^2 = r^2` about the axis
/// through `origin` (`-` the apple, `+` the lemon), with the distance the recorded surface may
/// lie from it (rows PF7135, PF7136). It is read once from the definition, so every face cut
/// from one support, whatever its trim or seam, has the same bits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpindleTorus {
    /// The centre, on the axis.
    pub origin: Point3,
    /// The axis: unit to rounding, and not taken as exactly unit by a reader.
    pub axis: Vec3,
    /// `R`, positive.
    pub major: f64,
    /// `r`, above `R`.
    pub minor: f64,
    /// The part the surface is.
    pub part: TorusPart,
    /// An upper bound of the distance from a point of the revolution to this part, in mm.
    pub within: f64,
}

impl Revolution {
    /// The spindle torus this revolution lies on over `over`, with the proved distance between
    /// the two; `None` where [`Revolution::spindle`] gives none or the generator over it reaches
    /// across the axis. Only the part is read from `over`: the numbers are the definition's.
    ///
    /// The distance is measured on the generator, not taken from the recovery's tolerances.
    /// With `s` a point's distance from the axis along `X`, `q` across and `h` up, its distance
    /// from the meridian circle in the plane `q = 0` is `|(s - R)^2 + h^2 - r^2| / r` at most.
    /// The numerator is enclosed over the whole generator: by its Bernstein coefficients for a
    /// NURBS one, by the two semi-diameters for a conic. To it are added `|q|`, twice what `s`
    /// reaches past the axis on the other part's side, and what turning about the recorded axis
    /// instead of the view's can move a point.
    #[must_use]
    pub fn spindle_torus(&self, over: &Extent2d) -> Option<SpindleTorus> {
        use crate::procedural::Generator;
        let view = self.spindle()?;
        let part = match (view.generator, self.generator()) {
            (Some(part), _) => part,
            (None, Generator::Conic { .. }) => {
                let turn = Arcs::turn(1.0);
                view.part(Extent1d::new(
                    turn.angle(over.y_min()),
                    turn.angle(over.y_max()),
                )?)?
            }
            (None, _) => return None,
        };
        let f = view.frame;
        let (o, x, y, z) = (f.origin(), f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let (big, small) = (Ivl::from(view.major), Ivl::from(view.minor));
        let wide = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let from = |p: Point3, q: Point3| {
            Vec3::new(
                Ivl::from(p.x) - Ivl::from(q.x),
                Ivl::from(p.y) - Ivl::from(q.y),
                Ivl::from(p.z) - Ivl::from(q.z),
            )
        };
        let along = |v: Vec3<Ivl>| [v.dot(wide(x)), v.dot(wide(y)), v.dot(wide(z))];
        // What `s` reaches past the axis, away from the part's own side.
        let past = |s: Ivl| match part {
            TorusPart::Apple => (-s.lo).max(0.0),
            TorusPart::Lemon => s.hi.max(0.0),
        };
        // The numerator over `r`, the reach across and past, and the generator's reach.
        let (off, reach) = match self.generator() {
            Generator::Conic { origin, a, b } => {
                let [s, q, h] = along(from(origin, o));
                let centre = (s - big) * (s - big) + h * h;
                let (a, b) = (wide(a), wide(b));
                let round = [a.dot(a), b.dot(b)]
                    .iter()
                    .fold(0.0_f64, |m, d| m.max((*d - small * small).mag()));
                let across = q.mag() + a.dot(wide(y)).mag() + b.dot(wide(y)).mag();
                let r = Ivl::from(round) + Ivl::from(a.dot(b).mag());
                // The part's own range ends on the axis to the roundings `part` allows.
                let tie = FLAT_PART * (view.major + view.minor);
                let off = centre.sqrt() + r / small + Ivl::from(across) + Ivl::from(2.0 * tie);
                (off.hi, (big + small + off).hi)
            }
            Generator::Nurbs(n) => {
                let ws = |i: usize| n.weights().map_or(Some(1.0), |w| w.get(i).copied());
                let mut most = (0.0_f64, 0.0_f64, 0.0_f64);
                let mut least_w = f64::INFINITY;
                let count = n.points().len();
                for k in (0..count.checked_sub(2)?).step_by(2) {
                    let mut c = [[Ivl::from(0.0); 3]; 3];
                    for (i, c) in c.iter_mut().enumerate() {
                        let w = ws(k + i)?;
                        least_w = least_w.min(w);
                        let p = Point3::from_array(*n.points().get(k + i)?);
                        let [s, q, h] = along(from(p, o));
                        most.1 = most.1.max(q.mag());
                        most.2 = most.2.max(past(s));
                        let w = Ivl::from(w);
                        *c = [(s - big) * w, h * w, small * w];
                    }
                    let [c0, c1, c2] = c;
                    // The Bernstein coefficients of `((s - R) w)^2 + (h w)^2 - (r w)^2`.
                    let third = |x: Ivl| x / Ivl::from(3.0);
                    let sum = |f: &dyn Fn(usize) -> Ivl| f(0) + f(1) - f(2);
                    let at = |c: &[Ivl; 3], i: usize| c.get(i).copied().unwrap_or(Ivl::whole());
                    let coefs = [
                        sum(&|i| at(&c0, i) * at(&c0, i)),
                        sum(&|i| at(&c0, i) * at(&c1, i)),
                        sum(&|i| {
                            third(
                                at(&c0, i) * at(&c2, i) + Ivl::from(2.0) * at(&c1, i) * at(&c1, i),
                            )
                        }),
                        sum(&|i| at(&c1, i) * at(&c2, i)),
                        sum(&|i| at(&c2, i) * at(&c2, i)),
                    ];
                    most.0 = coefs.iter().fold(most.0, |m, c| m.max(c.mag()));
                }
                let w = Ivl::from(least_w);
                let off = Ivl::from(most.0) / (w * w * small)
                    + Ivl::from(most.1)
                    + Ivl::from(2.0) * Ivl::from(most.2);
                (off.hi, (big + small + off).hi)
            }
            Generator::Line { .. } | Generator::Meridian { .. } => return None,
        };
        // Turned about the recorded axis, not the view's: the lines' distance at the centre and
        // their directions' over the reach, each met twice (to the axis and back).
        let own = self.axis().as_vec();
        let w = from(o, self.origin());
        let up = w.dot(wide(own));
        let aside = Vec3::new(
            w.x - up * Ivl::from(own.x),
            w.y - up * Ivl::from(own.y),
            w.z - up * Ivl::from(own.z),
        )
        .norm();
        let lean = Vec3::new(
            Ivl::from(z.x) - Ivl::from(own.x),
            Ivl::from(z.y) - Ivl::from(own.y),
            Ivl::from(z.z) - Ivl::from(own.z),
        )
        .norm();
        // The frame's axes and the recorded one are unit and square to a few roundings, which
        // the coordinates `s`, `q` and `h` carry at the reach.
        let frame = Ivl::from(16.0 * f64::EPSILON) * Ivl::from(reach);
        let within =
            (Ivl::from(off) + Ivl::from(2.0) * (aside + lean * Ivl::from(reach)) + frame).hi;
        within.is_finite().then_some(SpindleTorus {
            origin: o,
            axis: z,
            major: view.major,
            minor: view.minor,
            part,
            within,
        })
    }
}

/// The circle of a rational quadratic NURBS curve each of whose pieces is an exact arc of it
/// (`None` otherwise): every interior knot and the domain's ends doubled (so each piece is the Bezier arc of three
/// control points `P0, P1, P2`), each piece's ends on the circle, its middle point where the
/// tangents at both ends meet, in the circle's plane, and its weight, against its ends'
/// (`w1 / sqrt(w0 w2)`), the cosine of half the piece's angle (`r / |P1 - C|`), each within the
/// definition's flat tolerance. The circle is the first piece's. The control points are the
/// hull the curve lies in (positive weights).
fn nurbs_circle(n: &scx_nurbs::NurbsCurve<3>) -> Option<GeneratorCircle> {
    use crate::procedural::FLAT;
    if n.degree() != 2 {
        return None;
    }
    let pts: Vec<Point3> = n.points().iter().map(|&p| Point3::from_array(p)).collect();
    let ws: Vec<f64> = n
        .weights()
        .map_or_else(|| vec![1.0; pts.len()], <[f64]>::to_vec);
    if pts.len() < 3
        || pts.len() % 2 == 0
        || ws
            .iter()
            .any(|&w| w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater))
    {
        return None;
    }
    // Interior knots doubled, and the knot at each end of the domain too (the first and the
    // last knot of all carry nothing). With an end's knots spread out the triple there is not its
    // piece's Bezier polygon: the piece can leave its first point along the circle's tangent
    // and still not be on the circle.
    let knots = n.knots();
    let inner = knots.get(3..knots.len().checked_sub(3)?)?;
    if inner.len() != pts.len() - 3
        || inner.chunks(2).any(|p| p.first() != p.last())
        || knots.get(1) != knots.get(2)
        || knots.iter().rev().nth(1) != knots.iter().rev().nth(2)
    {
        return None;
    }
    let (p0, p1, p2) = (*pts.first()?, *pts.get(1)?, *pts.get(2)?);
    let m = p0 + (p2 - p0) * 0.5;
    let to_m = m - p1;
    let mm = to_m.length_squared();
    if mm.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let centre = p1 + to_m * ((p0 - p1).length_squared() / mm);
    let a = p0 - centre;
    let r = a.length();
    let normal = (p0 - p1).cross(p2 - p1);
    let unit = normal.normalized()?;
    let size = r + (centre - Point3::ORIGIN).length();
    let tol = FLAT * size;
    let mut off = 0.0_f64;
    for (k, piece) in pts.windows(3).enumerate().step_by(2) {
        let (q0, q1, q2) = (*piece.first()?, *piece.get(1)?, *piece.get(2)?);
        let (w0, w1, w2) = (*ws.get(k)?, *ws.get(k + 1)?, *ws.get(k + 2)?);
        let on = |q: Point3| ((q - centre).length() - r).abs() <= tol;
        let flat = |q: Point3| (q - centre).dot(unit.as_vec()).abs() <= tol;
        // each leg is known to `tol`, whatever the distance from the origin: the product to that
        // over the legs' own lengths
        let tangent = |end: Point3| {
            let (leg, out) = (q1 - end, end - centre);
            leg.dot(out).abs() <= tol * (leg.length() + out.length())
        };
        let reach = (q1 - centre).length();
        // The weight's rounding is the geometry's, relative to the radius.
        let cos = r / reach;
        let w = w1 / (w0 * w2).sqrt();
        if !(on(q0) && on(q2) && flat(q0) && flat(q1) && flat(q2) && tangent(q0) && tangent(q2))
            || (w - cos).abs() > FLAT * size / r
        {
            return None;
        }
        let piece_off = arc_off([q0, q1, q2].map(|q| q - centre), [w0, w1, w2], r);
        off = if piece_off.is_finite() {
            off.max(piece_off)
        } else {
            f64::INFINITY
        };
    }
    let b = unit.as_vec().cross(a);
    Some(GeneratorCircle {
        centre,
        a,
        b,
        hull: Some(pts),
        off,
    })
}

/// A bound on `| |C(t)| - r |` over the rational quadratic of the poles `q` (from the circle's
/// centre) and the positive weights `w`, `0 <= t <= 1`. The weight at a pole is held to the
/// circle's within the flat tolerance, but its error is multiplied by the pole's reach, which
/// for nearly half a turn is as long as it likes (PF8463).
///
/// With `N = sum w_i B_i q_i` and `W = sum w_i B_i`, `|N|^2 - r^2 W^2` is a quartic, no larger
/// than its largest Bernstein coefficient. `W` is at least the smallest weight, and at least half
/// the smaller end's, as `B_0 + B_2 >= 1/2`. Then `| |C| - r | <= | |C|^2 - r^2 | / r`.
///
/// The roundings are counted relative to each term, which holds only where no product underflows:
/// infinite unless the weights, the poles' distances and `r` are all within `2^-200` and `2^200`.
/// There the least term, `(r w)^2`, is `2^-800` or more, whose allowance is far over any
/// underflow in a component's product; an overflowing quotient is infinite, as it should be. Weights all scaled by `2^-536`,
/// the same arc, once had residual and allowance both vanish.
fn arc_off(q: [Vec3; 3], w: [f64; 3], r: f64) -> f64 {
    // 2^-200 and 2^200
    const LOW: f64 = f64::from_bits((1023 - 200) << 52);
    const HIGH: f64 = f64::from_bits((1023 + 200) << 52);
    let mut sizes = q.iter().map(|q| q.length()).chain(w).chain([r]);
    if !sizes.all(|x| (LOW..=HIGH).contains(&x)) {
        return f64::INFINITY;
    }
    let [a, b, c] = [q[0] * w[0], q[1] * w[1], q[2] * w[2]];
    let rr = r * r;
    // one product of the quartic, and its rounding: two subtractions, two scalings, a dot
    // product, the square and the sums after it
    let of = |x: Vec3, y: Vec3, ww: f64| {
        (
            x.dot(y) - rr * ww,
            gamma(16) * (x.length() * y.length() + rr * ww),
        )
    };
    let (ab, bb, ac) = (
        of(a, b, w[0] * w[1]),
        of(b, b, w[1] * w[1]),
        of(a, c, w[0] * w[2]),
    );
    let middle = ((2.0 * bb.0 + ac.0) / 3.0, (2.0 * bb.1 + ac.1) / 3.0);
    let top = [
        of(a, a, w[0] * w[0]),
        ab,
        middle,
        of(b, c, w[1] * w[2]),
        of(c, c, w[2] * w[2]),
    ]
    .into_iter()
    .map(|(v, round)| v.abs() + round)
    .fold(0.0, f64::max);
    let ends = w[0].min(w[2]);
    let least = ends.min(w[1]).max(0.5 * ends);
    top / (least * least * r) * (1.0 + gamma(16))
}

impl SpindleView {
    /// The torus's frame: the origin on the axis level with the generator's centre, `x`
    /// towards that centre, `z` the revolution's axis.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The major radius `R`, the generator centre's distance from the axis (`0 < R < r`).
    #[must_use]
    pub const fn major(&self) -> Length {
        Length::from_mm(self.major)
    }

    /// The minor radius `r`, the generator's.
    #[must_use]
    pub const fn minor(&self) -> Length {
        Length::from_mm(self.minor)
    }

    /// How far a point of the revolution may stand from the torus, over the generator's whole
    /// circle: the turn of its plane onto the axis ([`Revolution::spindle_within`]), how far a
    /// NURBS generator's arcs stand off the circle, and the roundings it was read within;
    /// infinite where no bound is proved. A plane that passes the axis at `e` leans by `e / R`, so
    /// this may be many times the tolerance it was accepted at.
    #[must_use]
    pub const fn miss(&self) -> Length {
        Length::from_mm(self.miss)
    }

    /// The torus's meridian circle at the turn `u` (in turns, `u = 0` on `x`): centred `R`
    /// from the axis towards `cos u X + sin u Y`, of radius `r`, in the plane through the
    /// axis, `t = 0` furthest from the axis and running up `z` (the torus formula's `v`).
    ///
    /// # Errors
    ///
    /// `Refused` for a `u` not finite.
    pub fn meridian(&self, u: f64) -> Result<Circle, SurfaceError> {
        let not_finite = SurfaceError::NotFinite {
            size: Size::Major,
            value: u,
        };
        if !u.is_finite() {
            return Err(not_finite);
        }
        let angle = u * core::f64::consts::TAU;
        let (x, y, z) = (
            self.frame.x().as_vec(),
            self.frame.y().as_vec(),
            self.frame.z().as_vec(),
        );
        let d = x * fmath::cos(angle) + y * fmath::sin(angle);
        let at = self.frame.origin() + d * self.major;
        // The circle's x is `d`, its y `z`: its z is `d x z`.
        let f = Frame::from_axes(at, d, d.cross(z)).map_err(|_| not_finite)?;
        Circle::new(f, Length::from_mm(self.minor), Sense::Forward).map_err(|_| {
            SurfaceError::Degenerate {
                size: Size::Minor,
                value: self.minor,
            }
        })
    }

    /// The part the whole generator lies on (the apple, the lemon, or `None` for one that
    /// reaches across the axis): a conic's range read by [`SpindleView::part`], a NURBS
    /// generator's by its control points' hull.
    #[must_use]
    pub const fn generator_part(&self) -> Option<TorusPart> {
        self.generator
    }

    /// The part of the torus the generator circle over `t` (its angle in radians: a conic
    /// generator's own, a NURBS one's from its first point) lies on: the apple where every point is on the
    /// centre's side of the axis, the lemon where every point is past it. `None` for an arc
    /// that crosses the axis, or a range not finite.
    #[must_use]
    pub fn part(&self, t: Extent1d) -> Option<TorusPart> {
        let (t0, t1) = (t.min(), t.max());
        if !(t0.is_finite() && t1.is_finite()) {
            return None;
        }
        // The distance from the axis along `x`: `R + r cos(t - phi)`.
        let s = |t: f64| self.major + self.ax * fmath::cos(t) + self.bx * fmath::sin(t);
        let phi = fmath::atan2(self.bx, self.ax);
        let pi = core::f64::consts::PI;
        let (mut lo, mut hi) = (s(t0).min(s(t1)), s(t0).max(s(t1)));
        // Its extremes inside the range, at `phi + k pi`.
        let mut k = ((t0 - phi) / pi).ceil();
        while phi + k * pi < t1 {
            let v = s(phi + k * pi);
            lo = lo.min(v);
            hi = hi.max(v);
            k += 1.0;
        }
        // An end on the axis is within the roundings of `s`.
        let tie = FLAT_PART * (self.major + self.minor);
        if lo >= -tie {
            Some(TorusPart::Apple)
        } else if hi <= tie {
            Some(TorusPart::Lemon)
        } else {
            None
        }
    }
}

impl SpindleView {
    /// The direction of the torus formula's normal `S_u x S_v` at `p`, a point of `part`
    /// (the normal a reader of the spindle torus's `part` gives it, [`SpindlePart`]): away
    /// from the apple's tube centre on the apple, towards the lemon's on the lemon, the centre
    /// being the meridian circle's on `p`'s side of the axis for the apple and across it for
    /// the lemon. Not unit. `None` for a point within the roundings of the axis, where the
    /// side is not told, or not finite.
    #[must_use]
    pub fn formula_normal(&self, part: TorusPart, p: Point3) -> Option<Vec3> {
        let (o, z) = (self.frame.origin(), self.frame.z().as_vec());
        let w = p - o;
        let radial = w - z * w.dot(z);
        let rho = radial.length();
        if rho.partial_cmp(&(FLAT_PART * (w.length() + self.minor)))
            != Some(core::cmp::Ordering::Greater)
        {
            return None;
        }
        let d = radial / rho;
        Some(match part {
            TorusPart::Apple => p - (o + d * self.major),
            TorusPart::Lemon => (o - d * self.major) - p,
        })
    }
}

/// The roundings of `R + r cos t` at an apex ([`SpindleView::part`]): the definition's flat
/// tolerance.
const FLAT_PART: f64 = crate::procedural::FLAT;

/// The finite major radius and the finite positive minor radius.
fn sizes(major: Length, minor: Length) -> Result<(f64, f64), SurfaceError> {
    let major = major.mm();
    if !major.is_finite() {
        return Err(SurfaceError::NotFinite {
            size: Size::Major,
            value: major,
        });
    }
    Ok((major, positive(Size::Minor, minor.mm())?))
}

#[cfg(test)]
#[path = "spindle_tests.rs"]
mod tests;
