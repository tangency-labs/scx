// Written for solidcorex. Apache-2.0.
//! Curved faces (research 72 TS3): a cylinder, cone, sphere or torus face triangulated in
//! its own `uv`, every triangle then checked against its proved chord bound.
//!
//! **Boundary.** Each use's points come from the wireframe's polyline of its edge: the mesh
//! indices are the polyline's, and the `uv` is the use's pcurve at the edge's own sample
//! parameters, never a projection (a seam's two uses are its two pcurves, a period apart).
//! A ring position, not a mesh index, is a triangulation point, so a seam vertex is two
//! points. A pole's (or an apex's) collapsed edge is its pcurve, the segment along `u` at the
//! pole's `v`, cut into steps of the face's pole step, every point the pole's vertex; a
//! triangle with two corners on one pole is the pole itself and is dropped, which leaves the
//! fan of triangles round the pole closed.
//!
//! **Interior points.** A cylinder needs none for the chord: a triangle's sag is bounded by
//! its angle span alone, `2 rho sin²(span/4)`, so the edge samples hold it already. A cone
//! face whose rims' radii differ by more than [`RATIO`] gets rows at radii in even ratio
//! between them, each spaced at the step of the next wider row; a cone to an apex is the
//! fan of its rulings and gets none. Either gets rows for an edge-length bound. A sphere or torus
//! face gets rows of points in latitude (or tube angle), each row's points evenly spaced in
//! longitude at its own circumference, about equilateral in space at a side of `0.8 sqrt(3)`
//! times the enclosing radius the chord allows, and clear of the boundary by `0.4` of a
//! step. A row's step is also at most [`WIDE`] row spacings in the scaled `uv` the face is
//! triangulated in, so near a pole (or a torus's inner equator), where the circumference is
//! small against the scale's, the Delaunay triangles still join adjacent rows rather than
//! spanning several and failing.
//!
//! **The check.** Every triangle is tested on its corners: its normal within 90° of the
//! surface normal at its centroid, its area not only rounding where it has a corner on a pole
//! ([`along_ruling`]), its sides within the edge-length bound, and its sag within the chord:
//! for a cylinder or cone the largest `2 rho_i sin²((phi_i - mid)/2)` over its corners,
//! `mid` the middle of its angle span (the radial deficit `sum w_i rho_i -
//! |sum w_i b_i|` of a point at weights `w` is at most `max_i (rho_i - d . b_i)` for any unit
//! `d`, here the one at `mid`), for a sphere or torus `rho - sqrt(rho² - R²)` with `R` its
//! smallest enclosing circle and `rho` the least radius of curvature (exact for a sphere: the
//! triangle lies in the convex hull of the cap the circle cuts). A triangle that fails gets
//! its centroid as a new point and the face is triangulated again, at most [`ROUNDS`] times.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::collections::HashMap;
use std::hash::BuildHasherDefault;

use scx_brep::{EdgeShape, Face, FaceId, UseGeom};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath::{acos, cos, ln, powf, sin, tan};
use scx_num::frame::Sense;
use scx_num::polygon;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Alignment, Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::Surface;

use crate::cdt::{CdtError, Lenient, Triangulation};
use crate::error::{TessDefect, TessError, TessRefusal};
use crate::ids::{edge_index, face_index};
use crate::mesh::Mesh;
use crate::spec::{Ask, SpecAsk as _, TessSpec};

/// How many points of a lattice row the size field is read at ([`Rules::narrowed`]).
const FIELD_SAMPLES: u32 = 8;

/// How many times a face is triangulated again with the centroids of its failing triangles
/// before the failure is a defect (once shaping has begun, the face ends at its last
/// triangulation held to the chord, named unshaped).
const ROUNDS: usize = 32;

/// The relative room a triangle's bound has over the chord: the rounding of the bound's own
/// arithmetic, so a triangle on an edge sampled exactly at the chord passes.
pub(crate) const SLACK: f64 = 1e-12;

/// A lattice side as a share of the largest the chord allows for an equilateral triangle.
pub(crate) const SIDE: f64 = 0.8;

/// A lattice point's least distance from the boundary, as a share of its row's step.
pub(crate) const CLEAR: f64 = 0.4;

/// The largest ratio of radii between a cone face's rows (or its rims) with none between.
const RATIO: f64 = 1.25;

/// The widest a row's step may be in the triangulation's scaled `uv`, per row spacing:
/// under 2, the Delaunay triangles of staggered rows join adjacent rows.
const WIDE: f64 = 1.5;

/// `sqrt(3) / 2`: an equilateral lattice's row spacing per side.
pub(crate) const ROW: f64 = 0.866_025_403_784_438_6;

/// How a face's sag is bounded and its rows laid.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// A cylinder (`slope` 0) or cone: radius `r0 + slope v`, `slant` the length per unit
    /// of `v`.
    Ruled { r0: f64, slope: f64, slant: f64 },
    /// A sphere (`centre` 0) or torus: circumference radius `centre + tube cos(psi)` at the
    /// `v` angle `psi`, `rho` the least radius of curvature, `v` the arcs of `v`. A horn
    /// torus (`pinch`) has no least radius: its parallels' radius of curvature, `(centre +
    /// tube cos psi) / -cos psi` inside the tube, falls to 0 at the pole, so `rho` is the
    /// tube's and a triangle's own bound reads its corners' `psi` (see `Rules::bound`).
    Round {
        rho: f64,
        centre: f64,
        tube: f64,
        v: Arcs,
        pinch: bool,
    },
}

/// One curved face's rules: its kind, `u`'s arcs, and the spec's bounds.
#[derive(Clone, Debug)]
pub(crate) struct Rules {
    kind: Kind,
    u: Arcs,
    chord: f64,
    /// The resolution's zone: points closer are one.
    pub(crate) zone: f64,
    angle: Option<f64>,
    /// The sag below which `angle` does not bind ([`TessSpec::angle_floor`]); `0.0` for none.
    floor: f64,
    edge: Option<f64>,
    /// The spec's size field ([`TessSpec::size_field`]).
    ask: Ask,
    /// The body's longest lattice side for a display mesh ([`crate::sampled::longest`]),
    /// infinite for the proved mesh: the face's lattice is spaced at most
    /// [`crate::sampled::cap_at`] of its sharpest bend ([`Rules::spacing`]), as the pin's
    /// `mesher::size::face_size` sizes every curved face. No triangle is held to it.
    most: f64,
}

impl Rules {
    /// The rules of `surface` under `spec`, or `None` for a kind that is not curved here.
    pub(crate) fn of(surface: &Surface, spec: &TessSpec) -> Option<Self> {
        let (kind, u) = match surface {
            Surface::Cylinder(c) => {
                let r = c.radius().mm();
                (
                    Kind::Ruled {
                        r0: r,
                        slope: 0.0,
                        slant: 1.0,
                    },
                    Arcs::turn(2.0 * PI * r),
                )
            }
            Surface::Cone(c) => {
                let slope = tan(c.half_angle());
                (
                    Kind::Ruled {
                        r0: c.radius().mm(),
                        slope,
                        slant: sqrt(1.0 + slope * slope),
                    },
                    Arcs::turn(1.0),
                )
            }
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                (
                    Kind::Round {
                        rho: r,
                        centre: 0.0,
                        tube: r,
                        v: Arcs::half(),
                        pinch: false,
                    },
                    Arcs::turn(1.0),
                )
            }
            Surface::Torus(t) => {
                let (big, r) = (t.major().mm(), t.minor().mm());
                (
                    Kind::Round {
                        rho: if t.pole().is_some() {
                            r
                        } else {
                            r.min(big - r)
                        },
                        centre: big,
                        tube: r,
                        v: Arcs::turn(1.0),
                        pinch: t.pole().is_some(),
                    },
                    Arcs::turn(1.0),
                )
            }
            _ => return None,
        };
        Some(Self {
            kind,
            u,
            chord: spec.chord().mm(),
            zone: spec.resolution().zone().mm(),
            angle: spec.angle(),
            floor: spec.angle_floor().map_or(0.0, Length::mm),
            edge: spec.edge_length().map(Length::mm),
            ask: spec.ask(),
            most: f64::INFINITY,
        })
    }

    /// These rules for a display mesh of a body whose longest lattice side is `most`
    /// ([`crate::sampled::longest`]).
    pub(crate) const fn with_most(mut self, most: f64) -> Self {
        self.most = most;
        self
    }

    /// The longest side of the lattice of a face over `v` in `ys`: the edge length, and for a
    /// display mesh the pin's size of the face's sharpest bend ([`crate::sampled::cap_at`]):
    /// a cylinder's, sphere's or torus's tightest radius, a cone's smallest circle over `ys`
    /// (its normal turning `1 / (rho slant)` per mm there, an apex none). Spaces the lattice
    /// only; triangles are held to the edge length alone ([`Rules::bound`]).
    fn spacing(&self, ys: [f64; 2]) -> Option<f64> {
        let cap = self.display_cap(ys);
        match (self.edge, cap) {
            (Some(e), Some(c)) => Some(e.min(c)),
            (e, c) => e.or(c),
        }
    }

    /// For a display mesh, the pin's size of a face over `v` in `ys` (its sharpest bend's
    /// [`crate::sampled::cap_at`], as [`Rules::spacing`] reads it); `None` for the proved
    /// mesh. Also the longest segment of the face's edges (the pin's `edge_h`, the smaller
    /// size of an edge's two faces): [`crate::edge`].
    pub(crate) fn display_cap(&self, ys: [f64; 2]) -> Option<f64> {
        self.most.is_finite().then(|| {
            let k = match self.kind {
                Kind::Ruled { r0, slope, slant } => {
                    let [a, b] = ys.map(|y| r0 + slope * y);
                    let least = if a * b <= 0.0 {
                        0.0
                    } else {
                        a.abs().min(b.abs())
                    };
                    1.0 / (least * slant)
                }
                Kind::Round { rho, .. } => 1.0 / rho,
            };
            crate::sampled::cap_at(k, self.chord, |r| self.angle_at(r), self.most)
        })
    }

    /// The angle step `dphi` of the row at `y` over `phi0..phi1` (called with a size field
    /// set), cut to where the field asks for less: the row's points, spaced `dphi` apart,
    /// are [`SIDE`] of the side asked at its sampled points. The row's spatial speed per
    /// radian is read from those samples (a row is a circle).
    fn narrowed(&self, surface: &Surface, y: f64, phi0: f64, phi1: f64, dphi: f64) -> f64 {
        let step = (phi1 - phi0) / f64::from(FIELD_SAMPLES);
        let at =
            |k: u32| surface.point(Point2::new(self.u.parameter(phi0 + f64::from(k) * step), y));
        let mut out = dphi;
        let mut prev = at(0);
        for k in 1..=FIELD_SAMPLES {
            let next = at(k);
            let speed = (next - prev).length() / step.abs();
            let mid = prev + (next - prev) * 0.5;
            if let Some(a) = self.ask.at(mid).or_else(|| self.ask.at(prev))
                && speed > 0.0
                && speed.is_finite()
            {
                out = out.min(SIDE * a / speed);
            }
            prev = next;
        }
        out
    }

    /// The largest angle step a ruled surface's sag allows at radius `rho`: a quarter turn
    /// at most, as an edge's.
    fn ruled_step(&self, rho: f64) -> f64 {
        let c = self.chord / rho;
        let step = if c < 1.0 {
            2.0 * acos(1.0 - c)
        } else {
            FRAC_PI_2
        };
        let step = step.min(FRAC_PI_2);
        self.angle_at(rho).map_or(step, |a| step.min(a))
    }

    /// The turning bound at radius `rho`: none where a turn sags no more than the floor.
    fn angle_at(&self, rho: f64) -> Option<f64> {
        crate::spec::turn_at(self.angle, self.floor, rho)
    }

    /// The most a ring torus's normal turns between the points `a` and `b` of its `uv`
    /// (PF1697), along the path between them straight in its angles (`u`'s `phi`, `v`'s `psi`,
    /// both in the side's box): `None` on any other face.
    ///
    /// Why it is a bound: a ring torus's unit normal at `(phi, psi)` is `(cos psi cos phi,
    /// cos psi sin phi, sin psi)` in its frame (the sphere's map of longitude and latitude,
    /// whatever its radii), which moves on the unit sphere at the speed `sqrt(psi'² + cos²
    /// psi phi'²)`. Along the straight path that is at most `sqrt(dpsi² + c² dphi²)` per unit,
    /// `c` the largest `|cos psi|` over the path's `psi`: 1 where the range holds a whole
    /// number of half turns, else at one of its ends (`|cos|` falls from each such angle to
    /// the next quarter turn and rises after). The angle between two normals is at most the
    /// length of a path joining them.
    ///
    /// The tube's own radius is not the only one that bounds a torus's turn: along a parallel
    /// the normal turns `|cos psi|` per radian of `phi`, over `centre + tube cos psi` of
    /// length (on the outer equator of a torus of radii 6 and 2, a quarter of the turn per
    /// length the tube's radius gives), which the spatial rule `a rho` ignores.
    fn torus_turn(&self, a: Point2, b: Point2) -> Option<f64> {
        let Kind::Round {
            centre,
            v,
            pinch: false,
            ..
        } = self.kind
        else {
            return None;
        };
        if centre <= 0.0 {
            return None;
        }
        let dphi = self.u.angle(b.x) - self.u.angle(a.x);
        let (pa, pb) = (v.angle(a.y), v.angle(b.y));
        let c = most_abs_cos(pa, pb);
        let dpsi = pb - pa;
        let turn = sqrt(dpsi * dpsi + c * c * dphi * dphi);
        turn.is_finite().then_some(turn)
    }

    /// Whether the side from corner `i` to corner `j` of `c`, on a sphere or torus, holds the
    /// turning bound `a`: no longer than the length over which the face's tightest radius turns
    /// by `a`, or, on a ring torus, its normal turning by no more along it ([`Rules::torus_turn`]).
    fn side_turns_within(&self, c: &Corners, i: usize, j: usize, a: f64) -> bool {
        let Kind::Round { rho, .. } = self.kind else {
            return true;
        };
        let (Some(p), Some(q), Some(pu), Some(qu)) =
            (c.at.get(i), c.at.get(j), c.uv.get(i), c.uv.get(j))
        else {
            return true;
        };
        (*q - *p).length_squared() <= (a * rho) * (a * rho) * (1.0 + SLACK)
            || self
                .torus_turn(*pu, *qu)
                .is_some_and(|t| t <= a * (1.0 + SLACK))
    }

    /// A ring torus's lattice side on the unit sphere of its normals ([`Rules::torus_turn`]):
    /// [`SIDE`] of the turning bound, where one binds; `None` on any other face.
    fn torus_side(&self) -> Option<f64> {
        let Kind::Round {
            rho,
            centre,
            pinch: false,
            ..
        } = self.kind
        else {
            return None;
        };
        if centre <= 0.0 {
            return None;
        }
        self.angle_at(rho).map(|a| SIDE * a)
    }

    /// A round surface's lattice side: [`SIDE`] of the equilateral side whose enclosing
    /// radius the chord allows, within the angle and edge-length bounds.
    fn round_side(&self, rho: f64) -> f64 {
        let s = self.round_spatial(rho);
        match self.angle_at(rho) {
            Some(a) => s.min(SIDE * a * rho),
            None => s,
        }
    }

    /// [`Rules::round_side`] without the angle bound: the chord's, a quarter turn and the edge
    /// length's.
    fn round_spatial(&self, rho: f64) -> f64 {
        let c = self.chord.min(rho);
        let enclosing = sqrt(c * (2.0 * rho - c));
        let mut s = SIDE * 3f64.sqrt() * enclosing;
        s = s.min(rho * FRAC_PI_4);
        if let Some(e) = self.spacing([0.0; 2]) {
            s = s.min(SIDE * e);
        }
        s
    }

    /// The angle step along a pole's line: a row's step at the face's widest circumference.
    fn pole_step(&self, rho_max: f64) -> f64 {
        match self.kind {
            Kind::Ruled { .. } => self.ruled_step(rho_max),
            Kind::Round { rho, .. } => (self.round_side(rho) / rho_max).min(FRAC_PI_4),
        }
    }

    /// The bound on triangle `t`'s distance from the surface, or `None` when it fails a
    /// test and needs a point inside.
    fn bound(&self, surface: &Surface, t: &Corners) -> Option<Held> {
        let [a, b, c] = t.at;
        let n = (b - a).cross(c - a);
        let g = middle(t.uv, t.pole);
        let ns = surface.normal(g, [Approach::Above; 2])?.as_vec();
        let up = n.dot(ns);
        if up <= 0.0 {
            return None;
        }
        let held = |sag| Held {
            sag,
            leans: leans(up, n),
        };
        let sides = [
            (b - a).length_squared(),
            (c - b).length_squared(),
            (a - c).length_squared(),
        ];
        let longest = sides.iter().copied().fold(0.0, f64::max);
        if let Some(e) = self.edge
            && longest > e * e * (1.0 + SLACK)
        {
            return None;
        }
        let sag = match self.kind {
            Kind::Ruled { r0, slope, slant } => {
                // Each corner off the apex: its angle and radius. An apex has no angle,
                // and its radius is 0, so it adds nothing to the bound below.
                let mut at = [(0.0, 0.0); 3];
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for ((uv, pole), slot) in t.uv.iter().zip(t.pole).zip(at.iter_mut()) {
                    if pole {
                        continue;
                    }
                    let phi = self.u.angle(uv.x);
                    lo = lo.min(phi);
                    hi = hi.max(phi);
                    *slot = (phi, (r0 + slope * uv.y).abs());
                }
                let span = hi - lo;
                if span.is_nan() || span >= PI {
                    return None;
                }
                // The widest corner's radius sags the most over the span (no floor: unread).
                let widest = if self.floor > 0.0 {
                    at.iter().map(|&(_, rho)| rho).fold(0.0, f64::max)
                } else {
                    0.0
                };
                if let Some(a) = self.angle_at(widest)
                    && span > a * (1.0 + SLACK)
                {
                    return None;
                }
                // A point of the triangle at weights `w` lies `sum w_i rho_i - |sum w_i b_i|`
                // inside the surface along its radius (`b_i` a corner's offset from the
                // axis): concave in `w`, and at most `max_i (rho_i - d . b_i)` for every unit
                // `d`. With `d` at angle `theta` that is the largest
                // `2 rho_i sin²((phi_i - theta) / 2)`: a bound at every `theta`, so the least of
                // it at the middle of the span and where two corners' terms meet ([`meets`]:
                // corners at unequal radii, a cone's two rims, meet off the middle). That depth
                // is along the radius: the point is nearer the surface's line through its height
                // in their meridian plane, by the cosine of the line's slant ([`slanted`]).
                let worst = |theta: f64| {
                    at.iter()
                        .map(|&(phi, rho)| {
                            let s = sin(0.5 * (phi - theta));
                            2.0 * rho * s * s
                        })
                        .fold(0.0, f64::max)
                };
                let mid = 0.5 * (lo + hi);
                // On a cylinder every corner is at one radius: the middle is the least. Elsewhere
                // the meets are read only for a triangle the middle does not hold.
                let at_mid = slanted(worst(mid), slant);
                if slope == 0.0 || at_mid <= self.chord * (1.0 + SLACK) {
                    at_mid
                } else {
                    slanted(
                        meets(&at).fold(worst(mid), |b, theta| b.min(worst(theta))),
                        slant,
                    )
                }
            }
            Kind::Round {
                rho,
                centre,
                tube,
                v,
                pinch,
            } => {
                if let Some(a) = self.angle_at(rho)
                    && longest > (a * rho) * (a * rho) * (1.0 + SLACK)
                    && [(0, 1), (1, 2), (2, 0)]
                        .into_iter()
                        .any(|(i, j)| !self.side_turns_within(t, i, j, a))
                {
                    return None;
                }
                if pinch {
                    // A horn torus: no one radius of curvature bounds it.
                    let r2 = enclosing_squared(sides, n.length_squared());
                    let sag = pinched_sag(self, t, [centre, tube, rho], v, r2)?;
                    return (sag <= self.chord * (1.0 + SLACK)).then(|| held(sag));
                }
                let r2 = enclosing_squared(sides, n.length_squared());
                if r2.is_nan() || r2 >= rho * rho {
                    return None;
                }
                r2 / (rho + sqrt(rho * rho - r2))
            }
        };
        (sag <= self.chord * (1.0 + SLACK)).then(|| held(sag))
    }

    /// Whether the side from corner `i` to corner `j` of the triangle `c` alone breaks a bound
    /// of [`Rules::bound`] that every triangle on it is held to, read so that a third corner
    /// can only add to it: longer than the edge length asked, or past the chord by its own sag
    /// (on a round surface over half its length, within a triangle's enclosing radius; on a
    /// ruled one over its own angle span, which a triangle's span holds, at the larger of its
    /// corners' radii where the third corner lies within that span, as every point refining
    /// puts inside then does, else at the smaller). No point inside a triangle on such a side
    /// brings the triangle within its bounds: a boundary side is cut instead (PF713, a curved
    /// edge sampled within the chord by its own bound and past it by the face's).
    ///
    /// A side off the poles spanning half a turn of `u` or more fails on a round surface too, as
    /// on a ruled one. Near a sphere's pole an edge's `u` sweeps round
    /// quickly, so a side short in space can run half round the pole in `uv`: its middle in
    /// `uv` is then a point across the pole from the chord, every point refining puts beside it
    /// lies on that far side, and the triangles on the side fold however many are added (PF1558,
    /// a ball dimpled a hair from its cutter's pole, whose rim passes about 0.1 um from the pole).
    /// Cut, the side's halves run the edge's own `uv`, each less than half round. So is a side
    /// whose middle in `uv` is a point of `surface` farther than the chord from its chord's
    /// middle (the lens of two balls, its rim from a hair off a pole). On a ring torus under a
    /// turning bound, so is a side its normal turns past the bound along
    /// ([`Rules::side_turns_within`], PF1697).
    fn side_fails(&self, surface: &Surface, c: &Corners, i: usize, j: usize) -> bool {
        let at = |k: usize| Some((*c.uv.get(k)?, *c.at.get(k)?, *c.pole.get(k)?));
        let (Some(a), Some(b), Some(third)) = (at(i), at(j), at(3 - i - j)) else {
            return false;
        };
        let long = (b.1 - a.1).length_squared();
        if let Some(e) = self.edge
            && long > e * e * (1.0 + SLACK)
        {
            return true;
        }
        let sag = match self.kind {
            Kind::Ruled { r0, slope, slant } => {
                if a.2 || b.2 {
                    return false;
                }
                let (pa, pb) = (self.u.angle(a.0.x), self.u.angle(b.0.x));
                let span = (pb - pa).abs();
                if span.is_nan() {
                    return false;
                }
                if span >= PI {
                    return true;
                }
                let (ra, rb) = ((r0 + slope * a.0.y).abs(), (r0 + slope * b.0.y).abs());
                let within = !third.2 && {
                    let pk = self.u.angle(third.0.x);
                    pa.min(pb) <= pk && pk <= pa.max(pb)
                };
                // Along a rim: both ends at one `v`, to within the zone along the surface (a
                // rim met by an edge that runs on along it, a hair off).
                if within && (a.0.y - b.0.y).abs() * slant <= self.zone {
                    let v = 0.5 * (a.0.y + b.0.y);
                    let rho = (r0 + slope * v).abs();
                    let off = self.u.angle(third.0.x) - 0.5 * (pa + pb);
                    let dv = third.0.y - v;
                    let dr = (r0 + slope * third.0.y).abs() - rho;
                    if rim_folds(rho, span, off, dv, dr) {
                        return true;
                    }
                }
                let rho = if within { ra.max(rb) } else { ra.min(rb) };
                let s = sin(0.25 * span);
                slanted(2.0 * rho * s * s, slant)
            }
            Kind::Round { rho, pinch, .. } => {
                if !(a.2 || b.2) && (self.u.angle(b.0.x) - self.u.angle(a.0.x)).abs() >= PI {
                    return true;
                }
                // Nor where the side does not follow the surface in `uv`: its middle there is a
                // point of the surface farther than the chord from its chord's middle (the pin's
                // `fine_between` middle test, which the pin asks of its grid's lines, not of an
                // edge). A side from a hair off a pole, where `u` sweeps round, strays so.
                if !(a.2 || b.2)
                    && (surface.point(a.0.midpoint(b.0)) - a.1.midpoint(b.1)).length()
                        > self.chord * (1.0 + SLACK)
                {
                    return true;
                }
                // Nor where its normal turns past the bound on a ring torus (PF1697): its edge
                // was sampled for the turn along it, a triangle's side holds it the same way.
                if !(a.2 || b.2)
                    && let Some(turn) = self.torus_side().and_then(|_| self.angle_at(rho))
                    && !self.side_turns_within(c, i, j, turn)
                {
                    return true;
                }
                let r2 = long / 4.0;
                if pinch || r2.is_nan() {
                    return false;
                }
                if r2 >= rho * rho {
                    return true;
                }
                r2 / (rho + sqrt(rho * rho - r2))
            }
        };
        sag > self.chord * (1.0 + SLACK)
    }
}

/// Whether the boundary side `i`-`j` of a triangle that folds against the surface folds
/// whatever point is put inside: the triangle on the side and the surface's point a third of
/// the way from the side's middle to the third corner in `uv` faces against the surface there.
/// Then no point added mends it, and the side is cut instead. Only the triangle's longest side
/// is asked: a triangle held out by its sag or its shape, or a sliver folded by a far corner
/// across a short side, is refined as before (a round's sharp tip, PF1817, takes its points). On a grid face (PF2318): a chamfer strip 0.28
/// wide along a rim whose edge's chords sag over a millimetre at a coarse chord, each chord off
/// the strip. On a ball (PF2317): a side from a point near the pole to the seam, whose straight
/// line in `uv` bows toward the pole on the ball, so every point refining puts beside it lies
/// across its chord. A triangle at a pole is left to the rounds.
pub(crate) fn side_folds(surface: &Surface, c: &Corners, i: usize, j: usize) -> bool {
    let k = 3 - i - j;
    let (Some(&a), Some(&b), Some(&w)) = (c.at.get(i), c.at.get(j), c.uv.get(k)) else {
        return false;
    };
    if c.pole.contains(&true) {
        return false;
    }
    let (Some(&ua), Some(&ub), Some(&far)) = (c.uv.get(i), c.uv.get(j), c.at.get(k)) else {
        return false;
    };
    // Only the longest side of a triangle that folds itself: a triangle held out by its sag
    // or its shape, or folded by a far corner across a short side, is refined.
    let side = (b - a).length_squared();
    if side < (far - a).length_squared() || side < (far - b).length_squared() {
        return false;
    }
    let Some(nt) = surface.normal(middle(c.uv, c.pole), [Approach::Above; 2]) else {
        return false;
    };
    if (b - a).cross(far - a).dot(nt.as_vec()) > 0.0 {
        return false;
    }
    let mid = ua.midpoint(ub);
    let toward = mid + (w - mid) / 3.0;
    let Some(ns) = surface.normal(toward, [Approach::Above; 2]) else {
        return false;
    };
    let q = surface.point(toward);
    (b - a).cross(q - a).dot(ns.as_vec()) <= 0.0
}

/// The longest an edge's segment may be on a ring torus face for the spec's turning bound
/// (PF1697), where the use's pcurve `curve` is a parallel (one `v`) or a meridian (one `u`),
/// both of which the torus's own seams and its cuts square to its axis are: along a parallel
/// at `psi` the normal turns `|cos psi|` per radian of `phi`, over `centre + tube cos psi` of
/// length, along a meridian one per radian, over `tube` of length ([`Rules::torus_turn`] of a
/// segment so long is at most the bound, its `dpsi` or its `dphi` zero). `None` on any other
/// face or pcurve, or where no bound binds: the face's tightest radius bounds the edge.
pub(crate) fn torus_turn_length(surface: &Surface, spec: &TessSpec, curve: &Curve2) -> Option<f64> {
    let rules = Rules::of(surface, spec)?;
    rules.torus_side()?;
    let Kind::Round {
        rho,
        centre,
        tube,
        v,
        ..
    } = rules.kind
    else {
        return None;
    };
    let a = rules.angle_at(rho)?;
    let parallel = match curve {
        Curve2::Line(l) if l.direction().y == 0.0 => Some(l.origin().y),
        Curve2::Line(l) if l.direction().x == 0.0 => None,
        Curve2::AngleLine(l) if l.rate() == 0.0 => match l.axis() {
            AngleAxis::U => Some(l.other()),
            AngleAxis::V => None,
        },
        _ => return None,
    };
    let Some(y) = parallel else {
        return Some(a * tube);
    };
    let psi = v.angle(y);
    let c = cos(psi).abs();
    let circ = centre + tube * cos(psi);
    Some(if c > 0.0 { a * circ / c } else { f64::INFINITY })
}

/// The largest `|cos psi|` for `psi` between `a` and `b`: 1 where they span a whole number of
/// half turns, else at one of them ([`Rules::torus_turn`]).
fn most_abs_cos(a: f64, b: f64) -> f64 {
    let (lo, hi) = (a.min(b), a.max(b));
    if (lo / PI).ceil() * PI <= hi {
        1.0
    } else {
        cos(lo).abs().max(cos(hi).abs())
    }
}

/// The angles between each two of a ruled triangle's corners `(phi, rho)` where their terms
/// `2 rho sin²((phi - theta) / 2)` of [`Rules::bound`] meet, to second order in the angles
/// (weighted by `sqrt(rho)`). Every angle gives a bound; the least is near these.
fn meets(at: &[(f64, f64); 3]) -> impl Iterator<Item = f64> + '_ {
    [(0, 1), (1, 2), (0, 2)].into_iter().filter_map(|(i, j)| {
        let (&(pi, ri), &(pj, rj)) = (at.get(i)?, at.get(j)?);
        let (wi, wj) = (sqrt(ri), sqrt(rj));
        let theta = (wi * pi + wj * pj) / (wi + wj);
        theta.is_finite().then_some(theta)
    })
}

/// Whether every triangle on a ruled face's side along a rim, at radius `rho` over the angle
/// `span`, is turned over, its third corner `off` the span's middle in angle (within the span),
/// `dv` along the axis and `dr` in radius: the band between the rim and the third corner is
/// narrower than the side's chord dips inside the rim (PF1714, a 0.01 chamfer's cone under a
/// 0.07 chord). Read in the meridian plane at the third corner's angle, the chord's foot taken
/// there: a side it misjudges is cut once more or refined as before.
///
/// In the meridian plane at a corner's angle `phi`, the chord lies `s(phi) = rho - rho cos(span
/// / 2) / cos(phi - mid)` inside the rim, and a corner off it by `dv` along the axis and `dr`
/// in radius (`dr = slope dv` on the surface) makes a triangle whose normal there agrees with
/// the surface's just when `dv² + dr² + dr s(phi) > 0`. Turned over at the third corner, with
/// `dr < 0`, so is every triangle refining puts on the side: a point inside is at weights
/// `w` of the corners, its `dv` and `dr` the third's times `w_k`, and `s` concave and 0 at the
/// side's ends, so `s` there is at least `w_k s(phi_k)`: the inequality scales by `w_k²` on the
/// left and by at least that on the right. No point inside mends it; the side is cut.
fn rim_folds(rho: f64, span: f64, off: f64, dv: f64, dr: f64) -> bool {
    let dip = rho - rho * cos(0.5 * span) / cos(off);
    dr < 0.0 && dip > 0.0 && dv * dv + dr * dr + dr * dip <= 0.0
}

/// A ruled surface's distance bound from a point `depth` inside it along its radius.
///
/// Why it is an upper bound: the radius `rho(z) = r0 + slope z` is affine in the height, so a
/// point of a triangle at weights `w` has `sum w_i rho_i = rho(z)` at its own height `z`, and
/// [`Rules::bound`]'s depth is at least `rho(z) - r`, `r` its distance from the axis. In the
/// point's meridian plane the surface holds the straight line `r = rho(z)` (a generator), at
/// angle `a` to the axis with `cos a = 1 / slant` (`slant = sqrt(1 + slope²)`, 1 on a
/// cylinder). A point at horizontal distance `rho(z) - r` from a line at angle `a` to the
/// vertical is `(rho(z) - r) cos a` from it, and the foot lies on the surface (its radius is
/// `r + (rho(z) - r) cos² a >= 0`, the same nappe), so the distance to the surface is at most
/// `depth / slant`.
fn slanted(depth: f64, slant: f64) -> f64 {
    depth / slant
}

/// A triangle within its bounds.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Held {
    /// Its bound on the distance from the surface.
    pub(crate) sag: f64,
    /// It [`leans`] off the surface.
    pub(crate) leans: bool,
}

/// What a triangle's reading against the face's chord says of it ([`Reader::read`]).
#[derive(Clone, Debug)]
pub(crate) enum Read {
    /// It holds, with its bound.
    Holds(Held),
    /// It fails on these boundary segments alone (each as its edge points' mesh indices, the
    /// lower first, [`crate::shape::cuttable`]): they are cut instead of a point added.
    Cut(Vec<[u32; 2]>),
    /// It fails: a point is added in it.
    Fails,
}

/// How a face's triangles are read against its chord, by [`refine`] and by the shaping it
/// runs ([`crate::shape`]): the face's bound, its boundary sides' own failing, whether the
/// bound reads which sides are the boundary's ([`Corners::rim`]), the resolution zone, the
/// face's size (for [`along_ruling`]) and its surface.
pub(crate) struct Reader<'a> {
    pub(crate) bound: &'a dyn Fn(&Corners) -> Option<Held>,
    pub(crate) side: &'a SideFails<'a>,
    pub(crate) rims: bool,
    pub(crate) zone: f64,
    pub(crate) size: f64,
    pub(crate) surface: &'a Surface,
}

impl Reader<'_> {
    /// The reading of triangle `t` of `s`; `boundary` is the face's boundary sides
    /// ([`boundary_sides`]), read when first needed. `None` for an index out of range.
    pub(crate) fn read(
        &self,
        s: &Points,
        t: [u32; 3],
        boundary: &mut Option<Vec<[u32; 2]>>,
    ) -> Option<Read> {
        let [t0, t1, t2] = t;
        let mut c = corners(s, t)?;
        if self.rims {
            let on = boundary.get_or_insert_with(|| boundary_sides(s));
            for (r, (p, q)) in c.rim.iter_mut().zip([(t0, t1), (t1, t2), (t2, t0)]) {
                *r = on.binary_search(&[p.min(q), p.max(q)]).is_ok();
            }
        }
        // A triangle whose sides are all within the resolution is a point to the body: it
        // lies within its longest side of its corners, which are on the surface, and its normal
        // says nothing (slivers where edges meet closer than the zone).
        let [a, b, cc] = c.at;
        let longest = (b - a)
            .length()
            .max((cc - b).length())
            .max((a - cc).length());
        if longest <= self.zone {
            return Some(Read::Holds(Held {
                sag: longest,
                leans: false,
            }));
        }
        match (self.bound)(&c) {
            Some(h) if !along_ruling(&c, longest, self.size, self.surface) => Some(Read::Holds(h)),
            _ => {
                // A boundary side that fails alone holds the triangle out whatever is put
                // inside: it is cut instead of a point added.
                let on = boundary.get_or_insert_with(|| boundary_sides(s));
                let mut cuts = Vec::new();
                for (i, j, p, q) in [(0, 1, t0, t1), (1, 2, t1, t2), (2, 0, t2, t0)] {
                    if on.binary_search(&[p.min(q), p.max(q)]).is_ok()
                        && (self.side)(&c, i, j)
                        && let Some(k) = crate::shape::cuttable(s, p, q, self.zone)
                    {
                        cuts.push(k);
                    }
                }
                Some(if cuts.is_empty() {
                    Read::Fails
                } else {
                    Read::Cut(cuts)
                })
            }
        }
    }
}

impl Held {
    /// A plane's triangle.
    pub(crate) const FLAT: Self = Self {
        sag: 0.0,
        leans: false,
    };
}

/// Whether the triangle of normal `n` (any length), `up` along the surface's, leans more than
/// 30 degrees off the surface: its corners run along a strip far thinner than its bend between
/// them. Only there can two neighbours fold back on each other ([`folds`]) where their surfaces
/// do not: two of one face's both lean over 81 degrees, and across an edge where neither leans
/// the two faces themselves meet at a knife edge. Across an edge it is asked at every corner, not
/// only at the middle: a surface that bends away from a knife edge can be near the triangle at
/// its middle and far off it at a corner.
#[inline]
pub(crate) fn leans(up: f64, n: Vec3) -> bool {
    up * up <= 0.75 * n.length_squared()
}

/// Whether a triangle of normal `n` (of any length) [`leans`] at one of its corners, where its
/// surface's unit normals are `normals`.
fn leans_at_a_corner(n: Vec3, normals: &[Vec3; 3]) -> bool {
    normals.iter().any(|m| leans(n.dot(*m), n))
}

/// Whether two neighbours of these normals (any length) fold back on each other: over 171.9
/// degrees apart.
pub(crate) fn folds(n: Vec3, m: Vec3) -> bool {
    const LEAST: f64 = -0.99;
    n.dot(m) < LEAST * n.length() * m.length()
}

/// The most that twice a triangle's area can be where its corners are evaluated points of one
/// straight line, per its longest side `L` and the largest coordinate `M` of its face's points.
///
/// A point of a rational bicubic net is six rounds of `a (1 - t) + b t`, three each way, each
/// within `1.5 eps` of its terms' sizes, on the coordinates and on the weight, then a division:
/// with the net's own rounding within `19 eps M` a coordinate (the weights are positive, so the
/// sizes sum to `M` times the weight) and `33 eps M` in length. Three corners within `e` of a
/// line make a triangle no higher than `2 e` over its longest side: `66 eps M L`. The cross
/// product of two sides is rounded by under `3.5 eps L^2`, with `L <= 2 sqrt(3) M` under
/// `13 eps M L`.
const ON_LINE: f64 = 80.0 * f64::EPSILON;

/// The most times [`refine`] mends a face's folds before it gives up.
const UNFOLDS: usize = 16;

/// A horn torus triangle's bound on its distance from the surface, or `None` when it has none.
///
/// A horn torus has no least radius of curvature: its parallels' radius, `(centre + tube cos
/// psi) / -cos psi` inside the tube, falls to 0 at the pole, and a triangle along the
/// meridian near it is no less flat for that. The two directions are bounded apart and
/// added: the sphere bound at the tube's own radius over the triangle's enclosing circle
/// (the meridian's bend), and across the angle the corners span the radial deficit of a
/// chord inside the largest circumference radius `d` among them, `2 d sin²(span / 4)` (the
/// cone's bound, by the same argument). A corner on the pole has circumference radius 0
/// and no angle.
fn pinched_sag(
    rules: &Rules,
    t: &Corners,
    [centre, tube, rho]: [f64; 3],
    v: Arcs,
    r2: f64,
) -> Option<f64> {
    let mut ring = 0.0_f64;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (uv, on) in t.uv.iter().zip(t.pole) {
        if on {
            continue;
        }
        ring = ring.max((centre + tube * cos(v.angle(uv.y))).abs());
        let phi = rules.u.angle(uv.x);
        lo = lo.min(phi);
        hi = hi.max(phi);
    }
    let span = if lo <= hi { hi - lo } else { 0.0 };
    if span.is_nan() || span >= PI || r2.is_nan() || r2 >= rho * rho {
        return None;
    }
    let s = sin(0.25 * span);
    Some(r2 / (rho + sqrt(rho * rho - r2)) + 2.0 * ring * s * s)
}

/// The squared radius of the smallest circle enclosing a triangle of squared sides `sides`
/// and squared doubled area `area2`: half the longest side for a right or obtuse triangle,
/// the circumradius `abc / (2 |n|)` otherwise.
pub(crate) fn enclosing_squared(sides: [f64; 3], area2: f64) -> f64 {
    let [a, b, c] = sides;
    let longest = a.max(b).max(c);
    if 2.0 * longest >= a + b + c || area2 <= 0.0 {
        return longest / 4.0;
    }
    a * b * c / (4.0 * area2)
}

/// Where a triangle's surface normal is read: its centroid, but in `u` the mean of its
/// corners off a pole, since a pole corner's `u` says nothing of where it is.
#[allow(
    clippy::inline_always,
    reason = "measured: a mesh's triangles lose up to 2% out of line"
)]
#[inline(always)]
pub(crate) fn middle(uv: [Point2; 3], pole: [bool; 3]) -> Point2 {
    let (mut u, mut n) = (0.0, 0.0);
    for (p, on) in uv.iter().zip(pole) {
        if !on {
            u += p.x;
            n += 1.0;
        }
    }
    let g = centroid(uv);
    if n > 0.0 { Point2::new(u / n, g.y) } else { g }
}

/// Whether the triangle `c` faces away from its surface at its [`middle`] (the bound's
/// first test, [`crate::grid::OnFace::bound`]).
fn faces_away(c: &Corners, surface: &Surface) -> bool {
    let [a, b, cc] = c.at;
    surface
        .normal(middle(c.uv, c.pole), [Approach::Above; 2])
        .is_some_and(|ns| (b - a).cross(cc - a).dot(ns.as_vec()) <= 0.0)
}

/// The mean of a triangle's corners off a pole, `None` when all are on one.
#[allow(
    clippy::inline_always,
    reason = "measured: a mesh's triangles lose up to 2% out of line"
)]
#[inline(always)]
fn off_pole(uv: [Point2; 3], pole: [bool; 3]) -> Option<Point2> {
    let (mut x, mut y, mut n) = (0.0, 0.0, 0.0);
    for (p, on) in uv.iter().zip(pole) {
        if !on {
            x += p.x;
            y += p.y;
            n += 1.0;
        }
    }
    (n > 0.0).then(|| Point2::new(x / n, y / n))
}

/// The normal a triangle's corner on a pole gets ([`pole_normal`]).
enum AtPole {
    /// The surface's limit normal along the triangle's way in, at the triangle's own point
    /// of the pole (`foot`), and the pole's order there (an analytic pole's is one).
    Limit {
        normal: Vec3,
        foot: Point2,
        order: usize,
    },
    /// The net's limit was refused (a pole of order above three, or one its enclosure cannot
    /// read): the corner takes the mean of the face's triangles' normals there
    /// ([`average_poles`]), and the face is named in [`crate::PlanStats::averaged_poles`].
    Refused(NurbsSurfaceError),
    /// An analytic surface's first-order limit does not point: the normal at the middle.
    None,
}

/// The net whose points are `surface`'s exactly: a NURBS surface's own, a blend's placed net.
fn net_of(surface: &Surface) -> Option<&NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => p.exact_net(),
        // The analytic kinds (and any later one) have no net of their own here.
        _ => None,
    }
}

/// The surface's limit normal at the pole corner `uv`, along the way a triangle whose corners
/// off the pole average `off` comes in (the pin's `PoleRule::Limit`), `reach` how near a pole
/// a side is taken as one (the face's zone).
///
/// On a net it is the pin's `limit_normal`: the triangle's own point of the pole (its foot:
/// `uv` with the collapsed parameter moved to `off`'s) and the first term of `S_u × S_v`'s
/// expansion from there toward `off` that is certified not to vanish, to order three
/// ([`NurbsSurface::pole_normal`]). The net's refusal is [`AtPole::Refused`].
///
/// On an analytic surface the pole is of first order (a sphere's, an apex's). Along the
/// pole's line one first partial is zero, say `s_u` at `v = v0`, so
/// `s_u × s_v = (v - v0) (s_uv × s_v + ...)`: the limit is `s_uv × s_v` at the foot, the
/// pole's point at the triangle's `u`, its sign that of the normal at the middle `g`.
fn pole_normal(surface: &Surface, uv: Point2, off: Point2, g: Point2, reach: f64) -> AtPole {
    if let Some(net) = net_of(surface) {
        return match net_limit(net, uv, off, reach) {
            Ok((normal, foot, order)) => AtPole::Limit {
                normal,
                foot,
                order,
            },
            Err(e) => AtPole::Refused(e),
        };
    }
    let side = |from: f64, to: f64| {
        if to >= from {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let here = surface.jet::<1>(uv, [side(uv.x, off.x), side(uv.y, off.y)]);
    let (Some(su), Some(sv)) = (here.get(1, 0), here.get(0, 1)) else {
        return AtPole::None;
    };
    // The pole's line runs along the parameter whose partial vanishes on it.
    let along_u = su.length_squared() <= sv.length_squared();
    let foot = if along_u {
        Point2::new(off.x, uv.y)
    } else {
        Point2::new(uv.x, off.y)
    };
    let j = surface.jet::<2>(foot, [side(foot.x, off.x), side(foot.y, off.y)]);
    let limit = || {
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let d = if along_u {
            suv.cross(sv) + su.cross(svv)
        } else {
            suu.cross(sv) + su.cross(suv)
        };
        let n = d.normalized()?.as_vec();
        let mid = surface.normal(g, [Approach::Above; 2])?.as_vec();
        Some(if n.dot(mid) < 0.0 { -n } else { n })
    };
    limit().map_or(AtPole::None, |normal| AtPole::Limit {
        normal,
        foot,
        order: 1,
    })
}

/// [`pole_normal`] on a net: the foot is `uv` with the parameter the net is collapsed along
/// there (u first, as the pin's `pole_dir`) moved to `off`'s, and the way in runs from it to
/// `off`. Oriented along `S_u × S_v`, as [`Surface::normal`].
fn net_limit(
    net: &NurbsSurface<3>,
    uv: Point2,
    off: Point2,
    reach: f64,
) -> Result<(Vec3, Point2, usize), NurbsSurfaceError> {
    let collapse = net.collapse(on_net(net, uv, [off.x - uv.x, off.y - uv.y]), reach)?;
    let foot = if collapse.along(ParamAxis::U) {
        Point2::new(off.x, uv.y)
    } else if collapse.along(ParamAxis::V) {
        Point2::new(uv.x, off.y)
    } else {
        uv
    };
    let dir = [off.x - foot.x, off.y - foot.y];
    let n = net.pole_normal(on_net(net, foot, dir), dir, reach)?;
    let [x, y, z] = n.normal;
    Ok((Vec3::new(x, y, z), foot, n.order))
}

/// `p`, a point of a face's own chart, as the net's parameters: a parameter along a direction
/// the net repeats in ([`NurbsSurface::period`]) that lies past the knots' range (a face across
/// a closed net's end runs on past it) is moved by whole periods onto the range, to the end the
/// way in `dir` leaves from where it lands on one. A parameter on the range is kept as it is.
/// The pin's `limit_normal` asks its evaluator at the same point of the net.
fn on_net(net: &NurbsSurface<3>, p: Point2, dir: [f64; 2]) -> [f64; 2] {
    let (lo, hi) = (net.domain().min(), net.domain().max());
    let wrap = |x: f64, d: f64, (a, b): (f64, f64), axis: ParamAxis| {
        let Some(period) = net.period(axis) else {
            return x;
        };
        if (a..=b).contains(&x) || !(period > 0.0 && x.is_finite()) {
            return x;
        }
        let y = (x - ((x - a) / period).floor() * period).clamp(a, b);
        if y == a && d < 0.0 {
            b
        } else if y == b && d > 0.0 {
            a
        } else {
            y
        }
    };
    [
        wrap(p.x, dir[0], (lo.x, hi.x), ParamAxis::U),
        wrap(p.y, dir[1], (lo.y, hi.y), ParamAxis::V),
    ]
}

/// Gives each corner of `averaged` (a triangle's index in `mesh`, the mesh index of its pole
/// corner) the area-weighted mean of the normals of the face's triangles (those from
/// `from` on, as the mesh holds them) with a corner at that pole's point: the pin's
/// `averaged_normal`. `None` where they have no area to average a normal from.
fn average_poles(mesh: &mut Mesh, from: usize, averaged: &[(usize, u32)]) -> Option<()> {
    for &(t, at) in averaged {
        let p = *mesh.positions.get(at as usize)?;
        let mut sum = Vec3::ZERO;
        for tri in mesh.triangles.get(from..)? {
            let q = tri.map(|i| mesh.positions.get(i as usize).copied());
            let [Some(a), Some(b), Some(c)] = q else {
                return None;
            };
            if [a, b, c].contains(&p) {
                sum += (b - a).cross(c - a);
            }
        }
        let n = sum.normalized()?.as_vec();
        let corners = *mesh.triangles.get(t)?;
        let normals = mesh.normals.get_mut(t)?;
        for (m, i) in normals.iter_mut().zip(corners) {
            if i == at {
                *m = n;
            }
        }
    }
    Some(())
}

fn centroid(uv: [Point2; 3]) -> Point2 {
    let [a, b, c] = uv;
    Point2::new((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0)
}

/// A pole point of a face whose net refused its limit normal ([`Points::averaged`]).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct AveragedPoint {
    pub(crate) point: Point3,
    pub(crate) uv: Vec<Point2>,
    pub(crate) reason: NurbsSurfaceError,
}

/// One triangle's corners.
pub(crate) struct Corners {
    pub(crate) uv: [Point2; 3],
    pub(crate) at: [Point3; 3],
    pub(crate) pole: [bool; 3],
    /// Whether the side from corner `i` to corner `i + 1` lies on the face's boundary (an
    /// edge's segment): read only where [`refine`] is asked to mark them (a sampled grid's
    /// faces, [`crate::sampled::sag`]), false elsewhere.
    pub(crate) rim: [bool; 3],
}

/// A side, its lower mesh index first, of a triangle that [`leans`] at its middle or at a corner,
/// with the triangle's normal (of any length) in the mesh.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Beside {
    pub(crate) side: [u32; 2],
    pub(crate) normal: Vec3,
    pub(crate) face: FaceId,
}

/// A boundary segment asked to be cut: its edge's points as mesh indices `from, to`, cut at the
/// fraction `at` of its parameters from `from`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Split {
    pub(crate) ends: [u32; 2],
    pub(crate) at: f64,
}

/// One face's points, kept from face to face.
#[derive(Default)]
pub(crate) struct Points {
    /// Each point's `uv`.
    pub(crate) uv: Vec<Point2>,
    /// Its place in space: the mesh's own for a boundary point.
    pub(crate) at: Vec<Point3>,
    /// Its mesh index: a boundary point's from the start, an inner one's once a triangle
    /// uses it.
    pub(crate) mesh: Vec<Option<u32>>,
    /// On a pole's line.
    pub(crate) pole: Vec<bool>,
    pub(crate) segments: Vec<[u32; 2]>,
    /// The face has crease lines among its segments: a corner's normal is the surface's
    /// limit from the triangle's side ([`crate::grid`]).
    pub(crate) sided: bool,
    /// The points in the scaled `uv` the triangulation runs in.
    pub(crate) xy: Vec<Point2>,
    /// Each loop's points in loop order, `[from, to)` of [`Points::order`] per loop.
    rings: Vec<(usize, usize)>,
    /// The loops' points in loop order: a point two loops touch at, or one a loop passes twice
    /// (a slit's), is one point named in each place ([`Points::weld`]).
    order: Vec<u32>,
    /// Scratch for [`Points::weld`]: each boundary point's mesh index and `uv` bits.
    keys: Vec<(u32, [u64; 2], u32)>,
    /// One row's crossings.
    pub(crate) cross: [Vec<f64>; 3],
    /// The smallest angle to shape the face to ([`crate::shape`]), none to leave it.
    pub(crate) shape: Option<f64>,
    /// The spec's chord, in mm: the shaping's narrow rule holds a sliver against it (the pin's
    /// `rules.tol`), not against the chord the face's edges reached, which is none on a face of
    /// straight edges.
    pub(crate) tol: f64,
    /// The boundary segments shaping, the pole caps and folds against the boundary asked to
    /// cut, kept across faces until the edges are cut.
    pub(crate) splits: Vec<Split>,
    /// The cusp strips' stations asked ([`stations`]), kept across faces as `splits` are: a
    /// segment is cut at every station asked of it, where of `splits` it takes one fraction.
    pub(crate) stations: Vec<Split>,
    /// The edge segments of the cusp strips' parts narrower than the resolution zone
    /// ([`unresolved`]), by their ends in space ([`side_key`]), sorted: no cut is asked of one
    /// ([`crate::shape::cuttable`], [`stations`]). Kept across faces and rounds, as an edge's
    /// segment keeps its ends until it is cut, which these never are.
    pub(crate) unresolved: Vec<[[u64; 3]; 2]>,
    /// Whether the edges may still be cut ([`crate::face::CUT_ROUNDS`] not reached): a fold
    /// [`unfold`] cannot mend then asks the edge segments it leans on halved
    /// ([`Points::leaned`]); past it, it is refused.
    pub(crate) cut_folds: bool,
    /// The boundary segments, by their edge points' mesh indices, that the folded triangles of
    /// the last [`unfold`] lean on.
    pub(crate) leaned: Vec<Split>,
    /// The cusp strips of the face's loops ([`strips`]): their edges are cut so that their
    /// points face each other before the face is meshed ([`stations`]).
    pub(crate) strips: Vec<Strip>,
    /// The triangles of the face's pole caps ([`crate::cap`]), kept as they are: each round's
    /// triangulation leaves them out (they lie beyond the caps' rings) and takes them in.
    pub(crate) fans: Vec<[u32; 3]>,
    /// The sides of the pole caps' rings, each with how often it was halved from a side of the
    /// ring as made ([`crate::shape`] halves one at most [`crate::shape::MOST_RING_SPLITS`]
    /// times).
    pub(crate) ring: Vec<([u32; 2], u8)>,
    /// Chords to split at their middle, as mesh index pairs, the lower first: sides of this
    /// face's triangles that another face's are too. Set for one face meshed again.
    pub(crate) apart: Vec<[u32; 2]>,
    /// The body's count of vertices, the mesh's first points.
    pub(crate) vertices: usize,
    /// The planar faces with a flat triangle in the last round of the faces, shaped: a later
    /// round may be rid of it.
    pub(crate) flat: Vec<FaceId>,
    /// The faces whose mend ([`crate::face`]'s `mend`) refused, with why: taken out of the
    /// round's mesh, to be named in its unmeshed faces as a face refused in its round is.
    pub(crate) refused: Vec<crate::stats::RefusedFace>,
    /// The leaning triangles' sides on an edge, of every face meshed.
    pub(crate) beside: Vec<Beside>,
    /// Sides of this face's triangles, each with the normal across it of the neighbour one
    /// folds back on, seen the way round the face is. Set for one face meshed again.
    pub(crate) across: Vec<([u32; 2], Vec3)>,
    /// The face's sharpest triangle where it is left sharper than [`Points::shape`].
    pub(crate) unshaped: Option<f64>,
    /// What limited the face's shaping, each once, in the order met ([`crate::ShapeLimit`]).
    pub(crate) limits: Vec<crate::ShapeLimit>,
    /// The pole points of the face [`refine`] last meshed whose net refused its limit normal,
    /// each with the `uv` of its corners there and the net's reason (the pin's
    /// `averaged_poles`).
    pub(crate) averaged: Vec<AveragedPoint>,
    /// The face's display guides as chains of point indices ([`crate::guided`]), each two in
    /// a row a segment: renumbered when points are taken out ([`Points::drop`]) and given the
    /// middle where a side on one is cut ([`split`]), so they stay the triangles' sides.
    pub(crate) guides: Vec<Vec<u32>>,
    /// The sides of the crease lines laid in the face ([`crate::grid`]), each as its segments
    /// name it: no edge's, so a point that would cut one has it halved in the face ([`split`]),
    /// not asked of the edges.
    pub(crate) creases: Vec<[u32; 2]>,
    /// Each triangle the faces' meshing wrote, with its corners' `uv`, when asked for
    /// (the display isoparm lines, [`crate::isoparms`]).
    pub(crate) written: Option<Vec<Written>>,
    /// Each mesh triangle's corners ([`TriCorners`]), when a display plan asks: one per
    /// triangle of the mesh being made, always.
    pub(crate) corners: Option<Vec<TriCorners>>,
    /// Whether the face is filled leniently ([`Lenient::Yes`]): set by a display plan for
    /// one face meshed again after its boundary was refused for crossing itself
    /// ([`crate::face::plan`]).
    pub(crate) lenient: Lenient,
}

/// A mesh triangle's corners in its face's own `uv`, in the mesh's order of corners, and
/// which are on a pole: kept, when a display plan asks, beside `Mesh::normals` and changed at
/// the same places, so the `n`th is always the mesh's `n`th triangle's (research 94 §4).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct TriCorners {
    pub(crate) uv: [Point2; 3],
    pub(crate) pole: [CornerPole; 3],
}

/// How a mesh triangle's corner came by its normal at a pole: the mesher's own answer, kept
/// for a display plan so it asks nothing of the surface again (research 94 §8).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum CornerPole {
    /// Not on a pole.
    Off,
    /// The surface's limit along the triangle's way in ([`AtPole::Limit`]), at its foot.
    Limit { foot: Point2, order: usize },
    /// The net refused the limit: the mean of the face's normals there ([`AtPole::Refused`]).
    Averaged,
    /// No limit points: the normal at the triangle's middle ([`AtPole::None`]).
    Middle,
}

/// A triangle written to the mesh for `face`, as the mesh has it (in its order of corners): its
/// corners' places, `uv` and whether each is a pole, so a line of constant parameter can be cut
/// by it. Found again in the finished mesh by its face and places, which no renumbering of the
/// points changes.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Written {
    pub(crate) face: FaceId,
    pub(crate) at: [Point3; 3],
    pub(crate) uv: [Point2; 3],
    pub(crate) pole: [bool; 3],
}

impl Written {
    pub(crate) const fn new(
        face: FaceId,
        at: [Point3; 3],
        uv: [Point2; 3],
        pole: [bool; 3],
    ) -> Self {
        Self { face, at, uv, pole }
    }
}

impl Points {
    /// The sample the side `[p, q]`, the lower mesh index first, is kept by if it may be a
    /// segment of an edge's polyline: one end is a vertex, or the other is the next sample of
    /// the same edge (the mesh has the vertices, then each edge's samples in order).
    pub(crate) fn sample(&self, [p, q]: [u32; 2]) -> Option<usize> {
        if (p as usize) < self.vertices {
            Some(q as usize)
        } else {
            (q == p + 1).then_some(p as usize)
        }
    }

    /// Each loop's points, in loop order.
    pub(crate) fn loops(&self) -> impl Iterator<Item = &[u32]> {
        self.rings
            .iter()
            .map(|&(from, to)| self.order.get(from..to).unwrap_or_default())
    }

    /// Sets the loops to the runs `[from, to)` of the points.
    #[cfg(test)]
    pub(crate) fn set_rings(&mut self, rings: &[(usize, usize)]) {
        self.rings = rings.to_vec();
        self.order = (0..).take(self.uv.len()).collect();
    }

    /// Moves every loop but the outer one (the loop of largest area in `uv`) by whole periods,
    /// along each closed direction, to the copy whose middle is nearest the outer loop's (the
    /// pin's `holes_beside_outer`). Each trim's pcurve may lie in any copy of the surface's
    /// period: a Boolean can write a hole's a period past the outer loop's, outside it in `uv`,
    /// where the triangulation would fill the hole and leave the face round it open. A face
    /// that does not wind lies within one period, so the nearest copy is the one inside it.
    ///
    /// An outer loop wider than one period (a helical strip whose pcurves run on round the
    /// surface, a thread's crest: PF2690) holds several copies' worth of `uv`, and the copy
    /// nearest its middle may lie outside it, beside the strip; there the hole goes to the
    /// copy with the most of its points inside the outer loop ([`copy_inside`]), the pin's
    /// own reason for its rule (the copy inside the face). Decided once, from the loops; a
    /// hole with no copy inside keeps the nearest one.
    /// Called once the loops are gathered, before [`Points::weld`].
    fn holes_beside_outer(&mut self, periods: [Option<f64>; 2]) {
        if self.rings.len() < 2 {
            return;
        }
        // Each loop's points: a run of them, as gathered (before any weld).
        let spans: Vec<(usize, usize)> = self
            .rings
            .iter()
            .map(|&(from, to)| {
                let lo = self.order.get(from).map_or(0, |&i| i as usize);
                let hi = to
                    .checked_sub(1)
                    .and_then(|l| self.order.get(l))
                    .map_or(lo, |&i| i as usize + 1);
                (lo, hi.max(lo))
            })
            .collect();
        let uv = &self.uv;
        let ring = |&(lo, hi): &(usize, usize)| uv.get(lo..hi).unwrap_or_default();
        let area = |q: &[Point2]| {
            let n = q.len();
            (0..n)
                .filter_map(|k| {
                    let (a, b) = (q.get(k)?, q.get((k + 1) % n)?);
                    Some(a.x * b.y - b.x * a.y)
                })
                .sum::<f64>()
                .abs()
        };
        let middle = |q: &[Point2], d: usize| {
            let (lo, hi) = q
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    let x = if d == 0 { p.x } else { p.y };
                    (a.min(x), b.max(x))
                });
            0.5 * (lo + hi)
        };
        let Some(outer) = spans
            .iter()
            .map(|r| area(ring(r)))
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(i, _)| i)
        else {
            return;
        };
        let Some(outer_ring) = spans.get(outer).map(ring) else {
            return;
        };
        let mut shifts: Vec<(usize, usize, f64)> = Vec::new();
        for (d, per) in periods.into_iter().enumerate() {
            let Some(per) = per.filter(|p| p.is_finite() && *p > 0.0) else {
                continue;
            };
            let (lo, hi) = reach(outer_ring, d);
            let centre = 0.5 * (lo + hi);
            // perf: only an outer loop wider than a period tests its holes' copies (a point
            // in polygon test per hole point and copy); every other face as before.
            let wide = hi - lo > per;
            for (i, r) in spans.iter().enumerate() {
                if i == outer {
                    continue;
                }
                let nearest = ((middle(ring(r), d) - centre) / per).round();
                let k = if wide {
                    copy_inside(outer_ring, ring(r), d, per, (lo, hi)).unwrap_or(nearest)
                } else {
                    nearest
                };
                if k.is_finite() && k != 0.0 {
                    shifts.push((i, d, k * per));
                }
            }
        }
        for (i, d, by) in shifts {
            let Some(&(lo, hi)) = spans.get(i) else {
                continue;
            };
            for q in self.uv.get_mut(lo..hi).unwrap_or_default() {
                if d == 0 {
                    q.x -= by;
                } else {
                    q.y -= by;
                }
            }
        }
    }

    /// Makes each boundary point repeated at another place of the loops (the same mesh index at
    /// the same `uv`: two loops touching at a vertex they share, or a slit a loop runs out along
    /// and back) one point, which the segments and loops name in each place: the triangulation
    /// takes two points at one place as one (the pin's `closed_boundary` welding, which joins
    /// nodes at one `(u, v)`). A seam's two uses, a period apart in `uv`, and a pole's copies
    /// along its line stay apart. Only points of one mesh index are compared, so a repeat
    /// costs one sort of the boundary.
    fn weld(&mut self) -> Option<()> {
        let key = |q: &Point2| [(q.x + 0.0).to_bits(), (q.y + 0.0).to_bits()];
        self.keys.clear();
        for ((k, m), q) in (0u32..).zip(&self.mesh).zip(&self.uv) {
            if let Some(m) = m {
                self.keys.push((*m, key(q), k));
            }
        }
        self.keys.sort_unstable();
        let mut alias: Option<Vec<u32>> = None;
        for w in self.keys.windows(2) {
            if let [(ma, qa, ka), (mb, qb, kb)] = *w
                && ma == mb
                && qa == qb
            {
                let a = alias.get_or_insert_with(|| (0..).take(self.uv.len()).collect());
                // The first of a run of repeats is kept, every later one named by it.
                let first = *a.get(ka as usize)?;
                *a.get_mut(kb as usize)? = first;
            }
        }
        let Some(alias) = alias else {
            return Some(());
        };
        for i in self
            .segments
            .iter_mut()
            .flatten()
            .chain(self.order.iter_mut())
        {
            *i = *alias.get(*i as usize)?;
        }
        let gone: Vec<bool> = (0u32..).zip(&alias).map(|(k, &a)| a != k).collect();
        self.drop(&gone)
    }

    fn clear(&mut self) {
        self.uv.clear();
        self.at.clear();
        self.mesh.clear();
        self.pole.clear();
        self.segments.clear();
        self.rings.clear();
        self.order.clear();
        self.fans.clear();
        self.ring.clear();
        self.guides.clear();
        self.creases.clear();
        self.sided = false;
        self.unshaped = None;
        self.limits.clear();
        self.averaged.clear();
        self.strips.clear();
    }

    /// What shaping changes of the points ([`crate::shape`]), as it was before, to be put back
    /// where shaping falls short ([`Points::restore`]).
    fn mark(&self) -> Mark {
        Mark {
            points: self.uv.len(),
            xy: self.xy.len(),
            segments: self.segments.clone(),
            creases: self.creases.clone(),
            fans: self.fans.clone(),
            ring: self.ring.clone(),
            guides: self.guides.clone(),
        }
    }

    /// The points as they were at `m`: those added since taken out, the sides halved since
    /// whole again.
    fn restore(&mut self, m: Mark) {
        self.uv.truncate(m.points);
        self.at.truncate(m.points);
        self.mesh.truncate(m.points);
        self.pole.truncate(m.points);
        self.xy.truncate(m.xy);
        self.segments = m.segments;
        self.creases = m.creases;
        self.fans = m.fans;
        self.ring = m.ring;
        self.guides = m.guides;
    }

    /// Notes `why` as a limit of the face's shaping, once.
    pub(crate) fn limit(&mut self, why: crate::ShapeLimit) {
        crate::stats::note(&mut self.limits, why);
    }

    /// Names the pole point `at` (a corner at `uv`) as one whose net refused its limit normal.
    fn refuse_pole(&mut self, at: Point3, uv: Point2, reason: NurbsSurfaceError) {
        match self.averaged.iter_mut().find(|a| a.point == at) {
            Some(a) => {
                if !a.uv.contains(&uv) {
                    a.uv.push(uv);
                }
            }
            None => self.averaged.push(AveragedPoint {
                point: at,
                uv: vec![uv],
                reason,
            }),
        }
    }

    /// Loads a planar face's points (`uv`, places and mesh indices), boundary segments and
    /// loops (each its points in order), for [`refine`] when the face is shaped. The loops are
    /// what the shaping's narrow rule reads as the edges' points ([`Points::loops`]).
    pub(crate) fn load<'a>(
        &mut self,
        uv: &[Point2],
        at: &[Point3],
        mesh: &[u32],
        segments: &[[u32; 2]],
        loops: impl Iterator<Item = &'a [u32]>,
    ) {
        self.clear();
        for ((p, a), m) in uv.iter().zip(at).zip(mesh) {
            self.push(*p, *a, Some(*m), false);
        }
        self.segments.extend_from_slice(segments);
        for l in loops {
            let from = self.order.len();
            self.order.extend_from_slice(l);
            self.rings.push((from, self.order.len()));
        }
    }

    pub(crate) fn push(&mut self, uv: Point2, at: Point3, mesh: Option<u32>, pole: bool) {
        self.uv.push(uv);
        self.at.push(at);
        self.mesh.push(mesh);
        self.pole.push(pole);
    }

    fn pop(&mut self) {
        self.uv.pop();
        self.at.pop();
        self.mesh.pop();
        self.pole.pop();
    }

    /// Takes out the points marked in `gone`, none of them a segment's or a fan's corner.
    pub(crate) fn drop(&mut self, gone: &[bool]) -> Option<()> {
        fn keep<T>(v: &mut Vec<T>, gone: &[bool]) {
            let mut g = gone.iter();
            v.retain(|_| !g.next().copied().unwrap_or(false));
        }
        let mut at = Vec::with_capacity(gone.len());
        let mut kept = 0u32;
        for &g in gone {
            at.push(kept);
            kept += u32::from(!g);
        }
        for i in self.segments.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.guides.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.creases.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.fans.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.ring.iter_mut().flat_map(|r| r.0.iter_mut()) {
            *i = *at.get(*i as usize)?;
        }
        for i in &mut self.order {
            *i = *at.get(*i as usize)?;
        }
        keep(&mut self.uv, gone);
        keep(&mut self.at, gone);
        keep(&mut self.mesh, gone);
        keep(&mut self.pole, gone);
        Some(())
    }

    /// Whether point `i` repeats point `j`: the same mesh index at the same `uv`.
    fn same(&self, i: usize, j: usize) -> bool {
        let m = (self.mesh.get(i), self.mesh.get(j));
        let p = (self.uv.get(i), self.uv.get(j));
        matches!((m, p), ((Some(a), Some(b)), (Some(p), Some(q))) if a == b && p == q)
    }
}

/// The edge polylines and their parameters, as the wireframe made them.
pub(crate) struct Lines<'m> {
    /// `line_of[edge index]` is the edge's place in `mesh.edges`.
    pub(crate) line_of: &'m [usize],
    pub(crate) params: &'m [Vec<f64>],
}

/// The `v` range of `face`'s pcurves' ends: where its circumference radii are read.
/// How many of a hole's points [`copy_inside`] tests per copy: enough that the few a hole
/// touching the outer loop has on it do not decide.
const SAMPLES: usize = 16;

/// The least and the most of `q`'s coordinate `d` (0: `u`, 1: `v`).
fn reach(q: &[Point2], d: usize) -> (f64, f64) {
    q.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
            let x = if d == 0 { p.x } else { p.y };
            (a.min(x), b.max(x))
        })
}

/// The whole number of periods `per` the hole `hole` is moved back along `d` to lie inside
/// `outer` (whose coordinate `d` spans `span`): of the copies that meet `span`, the one with
/// the most of its points inside `outer` (even-odd, [`polygon::contains`]), counted over up to
/// [`SAMPLES`] of them spread round the hole; a point on the outer loop (a hole touching it)
/// may fall either way, so the count decides. `None` where no copy has a point inside.
fn copy_inside(
    outer: &[Point2],
    hole: &[Point2],
    d: usize,
    per: f64,
    span: (f64, f64),
) -> Option<f64> {
    let (lo, hi) = reach(hole, d);
    // The copies `hole - k per` that meet `span`.
    let first = ((lo - span.1) / per).ceil();
    let last = ((hi - span.0) / per).floor();
    if !(first.is_finite() && last.is_finite()) || last < first {
        return None;
    }
    // perf: up to `SAMPLES` of the hole's points per copy, each a pass over the outer loop
    // (all of them took 2% of the PF2690 body's display plan, its strip's loop long).
    let step = hole.len().div_ceil(SAMPLES).max(1);
    let mut best: Option<(usize, f64)> = None;
    let mut k = first;
    while k <= last {
        let by = k * per;
        let inside = hole
            .iter()
            .step_by(step)
            .filter(|p| {
                let q = if d == 0 {
                    Point2::new(p.x - by, p.y)
                } else {
                    Point2::new(p.x, p.y - by)
                };
                polygon::contains(outer, q)
            })
            .count();
        if inside > 0 && best.is_none_or(|(n, _)| inside > n) {
            best = Some((inside, k));
        }
        k += 1.0;
    }
    best.map(|(_, k)| k)
}

pub(crate) fn v_range(face: Face<'_>) -> (f64, f64) {
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    for u in face.uses() {
        if let UseGeom::Pcurve { curve, interval } = u.geom() {
            for t in [interval.min(), interval.max()] {
                let y = curve.point(t).y;
                range = (range.0.min(y), range.1.max(y));
            }
        }
    }
    range
}

/// Triangulates the curved `face` onto `mesh` under `rules`.
pub(crate) fn curved_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    rules: &Rules,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(id),
        })
    };
    let surface = face.surface();

    // The face's widest circumference radius, from its pcurves' `v` range, for the pole
    // step: read from the loops' sample points before the poles are cut.
    let rho_max = widest(rules, v_range(face));
    let pole_step = rules.pole_step(rho_max);
    let pole_steps =
        |a: Point2, b: Point2| (rules.u.angle(b.x) - rules.u.angle(a.x)).abs() / pole_step;
    let chord = gather(mesh, lines, face, s, &pole_steps)?;

    // The box, and the scale that makes `uv` about isometric at its centre.
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in &s.uv {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let scale = scale(rules, lo, hi).ok_or_else(lost)?;

    lattice(rules, surface, lo, hi, scale, s);
    // A cylinder needs no inner points where its boundary bounds its triangles' angle spans
    // (a strip between two rims): elsewhere (a slanted rim, a cut) its rows, if the first
    // triangulation fails.
    let rows = |s: &mut Points| cylinder_rows(rules, surface, lo, hi, scale, s);
    let fallback: Option<&dyn Fn(&mut Points)> = match rules.kind {
        Kind::Ruled { r0, slope, .. }
            if rules.spacing([lo.y, hi.y]).is_none()
                && no_cone_rows(rules, r0, slope, lo.y, hi.y) =>
        {
            Some(&rows)
        }
        _ => None,
    };
    let plain = |c: &Corners| rules.bound(surface, c);
    let sized = |c: &Corners| {
        if rules.ask.long_corners(c.at, SLACK) {
            None
        } else {
            rules.bound(surface, c)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<Held> = if rules.ask.is_set() { &sized } else { &plain };
    let side = |c: &Corners, i: usize, j: usize| {
        rules.side_fails(surface, c, i, j) || side_folds(surface, c, i, j)
    };
    refine(
        mesh, face, s, scale, chord, bound, &side, false, rules.zone, fallback, budget, stop,
    )
}

/// The place on the face of a loop's corner at the vertex `at`, where the use `prev` ends and
/// the curved use `this` starts at `here` in the plane, its next point `ahead`; `None` keeps
/// `here`, the start of `this`'s pcurve (the pin's `boundary`, which places each node from the
/// pcurve of the use that starts there). Two pcurves meeting at a vertex end where each is
/// recorded to: one with a recorded bound may start off the vertex by up to it, an exact one
/// does not. Where `this` has a bound and `prev` a tighter one (or none), and `prev`'s end lies
/// nearer the vertex on the surface, the corner is that end: at a tangent cusp (PF1542, 16654
/// call 12's boss wall) a traced end curve's pcurve starting a hair across the exact rim it is
/// tangent to put the corner outside the face, and the sliver between the rim's chord and the
/// corner was refined without end. Only an end nearer `here` than `ahead` is taken, so a
/// pcurve a period along (a seam) keeps its own.
fn corner(
    prev: scx_brep::Use<'_>,
    this: scx_brep::Use<'_>,
    here: Point2,
    ahead: Point2,
    at: Point3,
    surface: &Surface,
) -> Option<Point2> {
    let mine = this.bound()?.acc.length().mm();
    if prev.bound().is_some_and(|b| b.acc.length().mm() >= mine) {
        return None;
    }
    let UseGeom::Pcurve { curve, interval } = prev.geom() else {
        return None;
    };
    if matches!(prev.edge().shape(), EdgeShape::Collapsed) {
        return None;
    }
    let q = curve.point(match prev.sense() {
        Sense::Forward => interval.max(),
        Sense::Reversed => interval.min(),
    });
    let nearer = (surface.point(q) - at).length() < (surface.point(here) - at).length();
    (nearer && (q - here).length() < (ahead - here).length()).then_some(q)
}

/// Gathers `face`'s boundary into `s`: each loop's ring of points (a pole's line cut into
/// `pole_steps(from, to)` steps, rounded up), its segments, and the poles marked. Returns the
/// largest chord of the edges' polylines.
pub(crate) fn gather(
    mesh: &Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    s: &mut Points,
    pole_steps: &dyn Fn(Point2, Point2) -> f64,
) -> Result<Length, TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    let lost = || {
        defect(TessDefect::Triangulation {
            face: face_index(id),
        })
    };
    s.clear();
    let mut chord = Length::ZERO;

    for lp in face.loops() {
        let from = s.uv.len();
        // Where each curved use's first point went, for its corner (`corner`).
        let mut starts = Vec::new();
        // Each curved use's edge parameters, in the loop's sense, from its first point.
        let mut chains: Vec<(Along<'_>, usize, Vec<f64>)> = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let eid = edge.id();
            let li = lines.line_of.get(eid.index()).copied().ok_or_else(|| {
                defect(TessDefect::Unindexed {
                    edge: edge_index(eid),
                })
            })?;
            let (line, inner) = mesh
                .edges
                .get(li)
                .zip(lines.params.get(li))
                .ok_or_else(|| {
                    defect(TessDefect::Unindexed {
                        edge: edge_index(eid),
                    })
                })?;
            chord = chord.max(line.chord);
            let first = *line.points.first().ok_or_else(lost)?;
            let at_of = |i: u32| mesh.positions.get(i as usize).copied();
            match u.geom() {
                UseGeom::Point(p) => {
                    s.push(*p, at_of(first).ok_or_else(lost)?, Some(first), false);
                }
                UseGeom::Pcurve { curve, interval } => {
                    let (lo, hi) = (interval.min(), interval.max());
                    if matches!(edge.shape(), EdgeShape::Collapsed) {
                        // A pole's line: every point the pole's vertex.
                        let n = steps(pole_steps(curve.point(lo), curve.point(hi)), id)?;
                        let at = at_of(first).ok_or_else(lost)?;
                        for k in 0..n {
                            let f = f64::from(k) / f64::from(n);
                            let t = match u.sense() {
                                Sense::Forward => lo + (hi - lo) * f,
                                Sense::Reversed => hi - (hi - lo) * f,
                            };
                            s.push(curve.point(t), at, Some(first), true);
                        }
                    } else {
                        if line.points.len() != inner.len() + 2 {
                            return Err(lost());
                        }
                        starts.push((u, s.uv.len()));
                        let ts = core::iter::once(lo)
                            .chain(inner.iter().copied())
                            .chain(core::iter::once(hi));
                        if let EdgeShape::Curve {
                            curve: edge_curve, ..
                        } = edge.shape()
                        {
                            let mut along: Vec<f64> = ts.clone().collect();
                            if matches!(u.sense(), Sense::Reversed) {
                                along.reverse();
                            }
                            chains.push(((edge_curve, curve), s.uv.len(), along));
                        }
                        let pts = ts.zip(line.points.iter().copied());
                        // Each use's points but its last, which is the next use's first.
                        let n = line.points.len() - 1;
                        let mut push = |(t, i): (f64, u32)| -> Result<(), TessError> {
                            s.push(curve.point(t), at_of(i).ok_or_else(lost)?, Some(i), false);
                            Ok(())
                        };
                        match u.sense() {
                            Sense::Forward => pts.take(n).try_for_each(&mut push)?,
                            Sense::Reversed => {
                                let all: Vec<(f64, u32)> = pts.collect();
                                all.into_iter().rev().take(n).try_for_each(&mut push)?;
                            }
                        }
                    }
                }
            }
        }
        let to = s.uv.len();
        strips(s, from, to, &chains, face.surface());
        let uses: Vec<_> = lp.uses().collect();
        for &(u, k) in &starts {
            let Some(prev) = uses
                .iter()
                .position(|w| w.position() == u.position())
                .and_then(|i| uses.get((i + uses.len() - 1) % uses.len()))
            else {
                continue;
            };
            let next = if k + 1 < to { k + 1 } else { from };
            if let (Some(&here), Some(&ahead), Some(&at)) =
                (s.uv.get(k), s.uv.get(next), s.at.get(k))
                && let Some(q) = corner(*prev, u, here, ahead, at, face.surface())
                && let Some(p) = s.uv.get_mut(k)
            {
                *p = q;
            }
        }
        // A point repeated in place (a collapsed use beside its neighbour) is one point.
        let mut k = from + 1;
        while k < s.uv.len() {
            if s.same(k, k - 1) {
                s.uv.remove(k);
                s.at.remove(k);
                s.mesh.remove(k);
                s.pole.remove(k);
            } else {
                k += 1;
            }
        }
        if s.uv.len() > from + 1 && s.same(s.uv.len() - 1, from) {
            s.pop();
        }
        let to = s.uv.len();
        match to - from {
            0 | 1 => {}
            2 => return Err(lost()),
            _ => {
                for k in from..to {
                    let next = if k + 1 == to { from } else { k + 1 };
                    s.segments.push([k as u32, next as u32]);
                }
                let at = s.order.len();
                s.order.extend((from as u32)..(to as u32));
                s.rings.push((at, s.order.len()));
            }
        }
    }

    let domain = face.surface().domain();
    s.holes_beside_outer([domain.u.period(), domain.v.period()]);

    // A pole's vertex is a pole wherever it is: the end of a seam at it too.
    let poles: Vec<u32> = s
        .mesh
        .iter()
        .zip(&s.pole)
        .filter_map(|(m, &p)| m.filter(|_| p))
        .collect();
    for (m, p) in s.mesh.iter().zip(s.pole.iter_mut()) {
        if m.is_some_and(|m| poles.contains(&m)) {
            *p = true;
        }
    }
    s.weld().ok_or_else(lost)?;

    Ok(chord)
}

/// The points' state before shaping ([`Points::mark`]).
struct Mark {
    points: usize,
    xy: usize,
    segments: Vec<[u32; 2]>,
    creases: Vec<[u32; 2]>,
    fans: Vec<[u32; 3]>,
    ring: Vec<([u32; 2], u8)>,
    guides: Vec<Vec<u32>>,
}

/// The triangles read that passed, each keyed by its corners turned to start at the least
/// ([`turned`]), with its reading.
type Passed = HashMap<(u32, u32, u32), Held, BuildHasherDefault<crate::shape::SideHasher>>;

/// A triangle's corners turned, keeping their order round it, to start at the least: one key
/// whichever corner a triangulation lists first.
fn turned([a, b, c]: [u32; 3]) -> (u32, u32, u32) {
    if a <= b && a <= c {
        (a, b, c)
    } else if b <= c {
        (b, c, a)
    } else {
        (c, a, b)
    }
}

/// A face's triangulation kept from round to round of [`refine`] while a round only adds its
/// centroids (row PF2823) or halves crease sides (PF2902): the triangulation itself, the
/// triangles read so far that passed with their readings, and the points placed.
struct Live {
    cdt: Triangulation,
    /// Triangles that passed the bound, each turned to start at its least corner ([`turned`]),
    /// with its reading.
    passed: Passed,
    /// The points placed, made the first round that adds any.
    placed: Option<Placed>,
    /// This round's triangles that passed, taken into `passed` once the round adds points (a
    /// face done in one round keeps no map).
    fresh: Vec<((u32, u32, u32), Held)>,
    /// The boundary's sides ([`boundary_sides`]), read once: a round adds no segment.
    boundary: Option<Vec<[u32; 2]>>,
}

/// Triangulates the gathered points `s` in the `uv` scaled by `scale`, adding the centroid
/// of every triangle `bound` fails until all pass (each triangle's [`Corners::rim`] marked
/// where `rims`), then, when `s` is shaped, the points of
/// [`crate::shape`] until every triangle holds the angle or its rounds end, and writes the
/// triangles onto `mesh`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn refine(
    mesh: &mut Mesh,
    face: Face<'_>,
    s: &mut Points,
    scale: (f64, f64),
    chord: Length,
    bound: &dyn Fn(&Corners) -> Option<Held>,
    side: &SideFails<'_>,
    rims: bool,
    zone: f64,
    fallback: Option<&dyn Fn(&mut Points)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let mut fallback = fallback;
    let defect = |d: TessDefect| TessError::Defect(d);
    let lost = || {
        defect(TessDefect::Triangulation {
            face: face_index(id),
        })
    };
    let failed = |f: CdtError| match f {
        CdtError::Duplicate { .. } => defect(TessDefect::Duplicate {
            face: face_index(id),
        }),
        CdtError::Crossing => defect(TessDefect::Crossing {
            face: face_index(id),
        }),
        CdtError::Exhausted(e) => e.into(),
        // The mesher's own points and segments are finite and in range: as before the
        // entry was public, any other cause (`Lost`, `Parity`, `NotFinite`, `TooLarge`,
        // `NoSuchPoint`) is the triangulation's fault.
        _ => lost(),
    };
    let surface = face.surface();
    let mut tris;
    let mut worst: f64;
    let mut round = 0;
    let mut unfolds = 0;
    let mut leaning: Vec<[u32; 3]> = Vec::new();
    let mut cuts: Vec<[u32; 2]> = Vec::new();
    // The crease sides folded triangles stand on, to halve ([`faces_away`]).
    let mut halve: Vec<[u32; 2]> = Vec::new();
    // Read only of a face with a pole ([`along_ruling`]).
    let size = if s.pole.contains(&true) {
        s.at.iter().fold(0.0, |m: f64, p| {
            m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
        })
    } else {
        0.0
    };
    // A shaped face's poles are capped by fans its rounds keep ([`crate::cap`]): a triangle
    // of one passes as every other must. A face with a cap not made yet is not shaped this time:
    // it is meshed again once its edges are cut, and shaping toward an uncapped pole, where
    // `uv` crowds, only adds points.
    let mut shaping = s.shape;
    if let Some(min) = s.shape
        && s.fans.is_empty()
        && s.pole.contains(&true)
    {
        let holds = |c: &Corners| {
            let [a, b, cc] = c.at;
            let longest = (b - a)
                .length()
                .max((cc - b).length())
                .max((a - cc).length());
            longest <= zone || (bound(c).is_some() && !along_ruling(c, longest, size, surface))
        };
        if !crate::cap::fan_poles(s, surface, min, chord.mm(), &holds).ok_or_else(lost)? {
            shaping = None;
        }
    }
    // A cusp strip whose edges' points do not yet face each other is meshed once they do
    // ([`Strip`]): its cuts are asked, and the face is meshed again from the edges cut. Past the
    // cut rounds it is meshed as it is.
    // The cusp strips' parts narrower than the zone are never cut, from this face or any other.
    let found = unresolved(s, zone);
    if !found.is_empty() {
        s.unresolved.extend(found);
        s.unresolved.sort_unstable();
        s.unresolved.dedup();
    }
    if s.cut_folds {
        let asked = stations(s, zone);
        if !asked.is_empty() {
            s.stations.extend(asked);
            return Ok(());
        }
    }
    // Every triangle held to the chord in `uv`, then, when shaped, shaped in place
    // ([`crate::shape`]). Then the folds, and all of it again for the points mending them
    // moved.
    // The triangulation of the points so far and what is known of its triangles, kept while
    // a round only adds its centroids (row PF2823): a round then inserts its new points and
    // reads only the triangles not read before. Anything else that changes the points (a
    // lattice laid, a fold mended) starts it again. A crease's side halved is split in the
    // triangulation held (PF2902).
    let mut live: Option<Live>;
    let reader = Reader {
        bound,
        side,
        rims,
        zone,
        size,
        surface,
    };
    'mesh: loop {
        live = None;
        loop {
            stop.check()?;
            let held = live.as_ref().map_or(0, |l| l.cdt.len());
            if live.is_none() {
                s.xy.clear();
            }
            s.xy.extend(
                s.uv.get(held..)
                    .unwrap_or_default()
                    .iter()
                    .map(|p| Point2::new(p.x * scale.0, p.y * scale.1)),
            );
            if u32::try_from(s.xy.len()).is_err() {
                return Err(TessError::Refused(TessRefusal::FaceTooFine {
                    face: face_index(id),
                    needed: s.xy.len() as f64,
                }));
            }
            let l = match live.as_mut() {
                Some(l) => {
                    l.cdt
                        .insert(s.xy.get(held..).unwrap_or_default(), budget)
                        .map_err(failed)?;
                    l
                }
                None => live.insert(Live {
                    cdt: Triangulation::new(&s.xy, &s.segments, s.lenient, budget)
                        .map_err(failed)?,
                    passed: Passed::default(),
                    placed: None,
                    fresh: Vec::new(),
                    boundary: None,
                }),
            };
            tris = l.cdt.triangles().map_err(failed)?;
            let mut added = Vec::new();
            worst = 0.0;
            leaning.clear();
            tris.retain(|t| !pole_pair(s, *t));
            tris.extend_from_slice(&s.fans);
            for t in &tris {
                // A triangle read in an earlier round of this triangulation passed then, and
                // its reading is a function of its corners (and of the boundary's sides,
                // which a round does not change).
                let [t0, t1, t2] = *t;
                let key = turned(*t);
                if let Some(h) = l.passed.get(&key) {
                    worst = worst.max(h.sag);
                    if h.leans {
                        leaning.push(*t);
                    }
                    continue;
                }
                match reader.read(s, *t, &mut l.boundary).ok_or_else(lost)? {
                    Read::Holds(h) => {
                        l.fresh.push((key, h));
                        worst = worst.max(h.sag);
                        if h.leans {
                            leaning.push(*t);
                        }
                    }
                    Read::Cut(k) => cuts.extend(k),
                    Read::Fails => {
                        let c = corners(s, *t).ok_or_else(lost)?;
                        // A triangle folded over a crease's side that stands on a chord
                        // sagging more than its third corner is from the chord: its centroid
                        // would only close in on the chord, so the side is halved (PF2880).
                        // Only then: a fold whose third corner is farther (a triangle too big
                        // for its bend, PF2901) is not mended by halving, which only fans it
                        // into folded halves, twice as many each round; it takes its centroid.
                        let mut held = false;
                        if !s.creases.is_empty() && faces_away(&c, surface) {
                            for ((p, q), r) in [((t0, t1), 2), ((t1, t2), 0), ((t2, t0), 1)] {
                                if s.creases.iter().any(|k| *k == [p, q] || *k == [q, p])
                                    && sags_past(s, surface, [p, q], c.at.get(r).copied())
                                        .ok_or_else(lost)?
                                {
                                    halve.push([p.min(q), p.max(q)]);
                                    held = true;
                                }
                            }
                        }
                        if !held {
                            added.push(centroid(c.uv));
                        }
                    }
                }
            }
            // While the edges may be cut, the run is made again on those sides halved, this
            // face meshed as it is till then, as for a fold against the boundary.
            if !cuts.is_empty() {
                if !s.cut_folds {
                    return Err(defect(TessDefect::Refinement {
                        face: face_index(id),
                    }));
                }
                cuts.sort_unstable();
                cuts.dedup();
                s.splits
                    .extend(cuts.drain(..).map(|ends| Split { ends, at: 0.5 }));
                break 'mesh;
            }
            if !halve.is_empty() {
                halve.sort_unstable();
                halve.dedup();
                let first = s.uv.len();
                if l.cdt.len() != first {
                    return Err(lost());
                }
                split(s, &halve, surface).ok_or_else(lost)?;
                // Each middle goes into the triangulation held, its side's segment made two
                // there (PF2902). A halved side is a segment no more, its halves are new, and
                // no other side stops or starts being one: a triangle still there has the
                // same corners and boundary sides, so the same reading, kept.
                for (&side, at) in halve.iter().zip(s.uv.get(first..).unwrap_or_default()) {
                    let xy = Point2::new(at.x * scale.0, at.y * scale.1);
                    s.xy.push(xy);
                    l.cdt.split(side, xy, budget).map_err(failed)?;
                }
                halve.clear();
                l.passed.extend(l.fresh.drain(..));
                l.boundary = None;
                // The other failing triangles' centroids go in with the halves, as they would
                // the round after; where one repeats a point, they are all left to that round.
                let mut placed = match l.placed.take() {
                    Some(mut p) => {
                        for at in s.uv.get(first..).unwrap_or_default() {
                            p.add(*at);
                        }
                        p
                    }
                    None => Placed::of(s, scale),
                };
                if added.iter().all(|g| placed.add(*g)) {
                    for g in added {
                        s.push(g, surface.point(g), None, false);
                    }
                    l.placed = Some(placed);
                }
                round += 1;
                if round > ROUNDS {
                    return Err(defect(TessDefect::Refinement {
                        face: face_index(id),
                    }));
                }
                continue;
            }
            if added.is_empty() {
                if s.apart.is_empty() || !split_apart(s, &tris, surface).ok_or_else(lost)? {
                    break;
                }
                live = None;
                round += 1;
                if round > ROUNDS {
                    return Err(defect(TessDefect::Refinement {
                        face: face_index(id),
                    }));
                }
                continue;
            }
            // The first triangulation failing where a lattice was left out: lay it, once,
            // in place of the centroids.
            if let Some(lay) = fallback.take() {
                lay(s);
                live = None;
                round += 1;
                continue;
            }
            round += 1;
            if round > ROUNDS {
                return Err(defect(TessDefect::Refinement {
                    face: face_index(id),
                }));
            }
            // A failing triangle flat in `uv` with a point at the middle of its long side (a
            // sliver beside a tangent cusp, the side halved before) has that point for its
            // centroid: added again it would repeat it, and no point added mends the face, folded
            // against its boundary (the TESS TANGENT CUSP ruling, PF727). Decided where the
            // triangulation would have refused the repeated point.
            l.passed.extend(l.fresh.drain(..));
            let placed = l.placed.get_or_insert_with(|| Placed::of(s, scale));
            if !added.iter().all(|g| placed.add(*g)) {
                return Err(defect(TessDefect::Folded {
                    face: face_index(id),
                }));
            }
            for g in added {
                s.push(g, surface.point(g), None, false);
            }
        }
        if let Some(min) = shaping {
            // Shaped in place from the triangulation held to the chord in `uv` (the pin's
            // order: its shaping starts from the face's triangulation held to the sag). Where
            // shaping leaves a triangle off the chord, the face keeps that triangulation,
            // named unshaped (PF2851).
            let sh = crate::shape::Shaping {
                min,
                scale,
                zone,
                chord: s.tol,
                surface,
            };
            // perf: a copy of the face's sides and fans once a shaped face, to put back
            // where shaping falls short.
            let mark = s.mark();
            match crate::shape::shape(s, &tris, &sh, &reader, budget, stop) {
                Ok(crate::shape::Shaped::Done {
                    tris: t,
                    worst: w,
                    leaning: l,
                }) => (tris, worst, leaning) = (t, w, l),
                Ok(crate::shape::Shaped::Short) => {
                    s.restore(mark);
                    if s.limits.is_empty() {
                        s.limit(crate::ShapeLimit::Points);
                    }
                }
                Err(crate::shape::Halt::Cdt(e)) => return Err(failed(e)),
                Err(crate::shape::Halt::Stopped) => return Err(TessError::Cancelled),
            }
        }
        // A triangle that folds back on another face's may lean at a corner alone.
        if !s.across.is_empty() {
            across(s, &tris, &mut leaning).ok_or_else(lost)?;
        }
        // Only a mesh done but for its folds is mended: one without any is as it was.
        if leaning.is_empty() {
            break;
        }
        match unfold(s, &leaning, unfolds == 0, zone, scale, surface).ok_or_else(lost)? {
            Unfold::None => break,
            Unfold::Repeats => {
                return Err(defect(TessDefect::Folded {
                    face: face_index(id),
                }));
            }
            Unfold::Moved if unfolds < UNFOLDS => unfolds += 1,
            Unfold::Moved | Unfold::Stuck => {
                // Folded against the boundary: while the edges may be cut, the run is made
                // again on them halved, this face meshed as it is till then.
                if !s.cut_folds || s.leaned.is_empty() {
                    return Err(defect(TessDefect::Folded {
                        face: face_index(id),
                    }));
                }
                let asked = s.leaned.drain(..);
                s.splits.extend(asked);
                break;
            }
        }
    }

    if let Some(min) = s.shape {
        unshaped(s, &tris, min, zone).ok_or_else(lost)?;
    }
    let flip = crate::face::flipped(face);
    // The points before are the boundary's, those from here on the face's own.
    let inner = mesh.positions.len();
    let from = mesh.triangles.len();
    // Pole corners whose limit the net refused: (triangle, mesh index), averaged at the end.
    let mut averaged: Vec<(usize, u32)> = Vec::new();
    s.averaged.clear();
    let mut leaning = leaning.into_iter().peekable();
    mesh.triangles.reserve(tris.len());
    // perf: each point's normal read from both sides above, once (row PF2729): a point is
    // the corner of about six triangles, and on a procedural face each read is the
    // definition's jet. One slot a point (40 bytes), for this face's run.
    let mut above: Vec<Option<Option<Vec3>>> = vec![None; s.uv.len()];
    for t in tris {
        let mut ids = [0u32; 3];
        let mut normals = [Vec3::ZERO; 3];
        let mut kinds = [CornerPole::Off; 3];
        let c = corners(s, t).ok_or_else(lost)?;
        let g = middle(c.uv, c.pole);
        let off = off_pole(c.uv, c.pole);
        for (((m, n), kind), l) in ids
            .iter_mut()
            .zip(normals.iter_mut())
            .zip(kinds.iter_mut())
            .zip(t)
        {
            let l = l as usize;
            let slot = s.mesh.get_mut(l).ok_or_else(lost)?;
            *m = if let Some(i) = *slot {
                i
            } else {
                let i = u32::try_from(mesh.positions.len()).map_err(|_| {
                    TessError::Refused(TessRefusal::FaceTooFine {
                        face: face_index(id),
                        needed: mesh.positions.len() as f64,
                    })
                })?;
                mesh.positions.push(*s.at.get(l).ok_or_else(lost)?);
                *slot = Some(i);
                i
            };
            let uv = *s.uv.get(l).ok_or_else(lost)?;
            // A pole's normal depends on the way it is approached (an apex has none, and a
            // `v` a rounding past it is the other nappe's): there it is the surface's limit
            // along the triangle's way in, else the surface's at the triangle's middle.
            let on_pole = s.pole.get(l).copied().unwrap_or(false);
            let normal = if on_pole {
                match off.map(|o| pole_normal(surface, uv, o, g, zone)) {
                    Some(AtPole::Limit {
                        normal,
                        foot,
                        order,
                    }) => {
                        *kind = CornerPole::Limit { foot, order };
                        Some(normal)
                    }
                    Some(AtPole::Refused(reason)) => {
                        *kind = CornerPole::Averaged;
                        // Its place in the mesh: the triangles pushed so far.
                        averaged.push((mesh.triangles.len(), *m));
                        let at = *s.at.get(l).ok_or_else(lost)?;
                        s.refuse_pole(at, uv, reason);
                        // Any normal: the mean replaces it.
                        Some(Vec3::ZERO)
                    }
                    Some(AtPole::None) | None => {
                        *kind = CornerPole::Middle;
                        None
                    }
                }
            } else {
                // On a crease the normal is the side's the triangle is on.
                let side = |p: f64, q: f64| {
                    if s.sided && q < p {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let sides = [side(uv.x, g.x), side(uv.y, g.y)];
                let read = || {
                    surface
                        .normal(uv, sides)
                        .map(scx_num::vector3d::UnitVec3::as_vec)
                };
                // The same arguments give the same bits: the point's own `uv`, both sides
                // above, read the first time a triangle asks.
                let slot = above.get_mut(l).filter(|_| sides == [Approach::Above; 2]);
                read_once(slot, read)
            }
            .or_else(|| {
                surface
                    .normal(g, [Approach::Above; 2])
                    .map(scx_num::vector3d::UnitVec3::as_vec)
            })
            .ok_or_else(lost)?;
            *n = if flip { -normal } else { normal };
        }
        let leant = leaning.next_if_eq(&t).is_some();
        if ids.iter().filter(|i| (**i as usize) < inner).count() > 1 {
            let [a, b, c] = c.at;
            let n = (b - a).cross(c - a);
            let normal = if flip { -n } else { n };
            if leant || leans_at_a_corner(normal, &normals) {
                for [p, q] in sides(ids) {
                    let side = [p.min(q), p.max(q)];
                    if (side[1] as usize) < inner && s.sample(side).is_some() {
                        s.beside.push(Beside {
                            side,
                            normal,
                            face: id,
                        });
                    }
                }
            }
        }
        if let Some(w) = s.written.as_mut() {
            let ([p, q, r], [x, y, z], [i, j, k]) = (c.at, c.uv, c.pole);
            w.push(if flip {
                Written::new(id, [p, r, q], [x, z, y], [i, k, j])
            } else {
                Written::new(id, [p, q, r], [x, y, z], [i, j, k])
            });
        }
        if let Some(k) = s.corners.as_mut() {
            let ([x, y, z], [i, j, l]) = (c.uv, kinds);
            k.push(if flip {
                TriCorners {
                    uv: [x, z, y],
                    pole: [i, l, j],
                }
            } else {
                TriCorners {
                    uv: [x, y, z],
                    pole: [i, j, l],
                }
            });
        }
        let [a, b, c] = ids;
        let [na, nb, nc] = normals;
        if flip {
            mesh.triangles.push([a, c, b]);
            mesh.normals.push([na, nc, nb]);
        } else {
            mesh.triangles.push([a, b, c]);
            mesh.normals.push([na, nb, nc]);
        }
        mesh.face_of.push(face_index(id));
    }
    average_poles(mesh, from, &averaged).ok_or_else(lost)?;
    mesh.chord_bound
        .push((face_index(id), chord.max(Length::from_mm(worst))));
    Ok(())
}

/// Whether the side from corner `i` to corner `j` of a triangle holds it out of its face's
/// bounds whatever point is put inside it, so that a boundary side there is cut instead.
pub(crate) type SideFails<'a> = dyn Fn(&Corners, usize, usize) -> bool + 'a;

/// The boundary segments `s` gives once (a crease's are given twice), sorted, each lower
/// index first.
fn boundary_sides(s: &Points) -> Vec<[u32; 2]> {
    let mut segments: Vec<[u32; 2]> = s
        .segments
        .iter()
        .map(|&[a, b]| [a.min(b), a.max(b)])
        .collect();
    segments.sort_unstable();
    let mut once = Vec::with_capacity(segments.len());
    for g in segments.chunk_by(|a, b| a == b) {
        if let [one] = g {
            once.push(*one);
        }
    }
    once
}

/// Whether the triangle `c`, its longest side `longest`, joins a pole to two points of one
/// straight line of `surface` through it (a cone's ruling, the rail of a round that closes to a
/// point), `size` the largest coordinate of the face's points. It has area in `uv`, where the
/// pole is a line, and none in space: its normal, and so its bound, is rounding ([`ON_LINE`]).
/// False where its centroid's point is on that line too, as no point added would part it.
fn along_ruling(c: &Corners, longest: f64, size: f64, surface: &Surface) -> bool {
    c.pole.contains(&true) && {
        let [p, q, r] = c.at;
        let off = |a: Point3, b: Point3, c: Point3| (b - a).cross(c - a).length();
        let most = ON_LINE * size * longest;
        off(p, q, r) <= most && {
            let g = surface.point(centroid(c.uv));
            off(p, q, g).max(off(q, r, g)).max(off(r, p, g)) > most
        }
    }
}

/// The normal of `t`'s triangle, the way round it is, of any length.
fn normal_of(s: &Points, t: [u32; 3]) -> Option<Vec3> {
    let at = |i: u32| s.at.get(i as usize).copied();
    let [a, b, c] = t;
    let (a, b, c) = (at(a)?, at(b)?, at(c)?);
    Some((b - a).cross(c - a))
}

/// The sides of `t`.
fn sides([a, b, c]: [u32; 3]) -> [[u32; 2]; 3] {
    [[a, b], [b, c], [c, a]]
}

/// What [`unfold`] did.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Unfold {
    /// No triangle folds back on another.
    None,
    /// Some did, and the face's points are others now: to triangulate and bound again.
    Moved,
    /// Some do, with every side the boundary's and no point to take out.
    Stuck,
    /// Some do, and a side to halve has its middle already: a sliver the triangulation keeps
    /// across it, which no point added or edge cut mends.
    Repeats,
}

/// Mends the folds among a face's `leaning` triangles and over `s.across`. Two of one face
/// fold where a strip of it is thin against its bend between their corners (a cell between two
/// close creases, a sliver between two edges) and a point inside is out of step with the
/// points beside it. The first time, the folded triangles' inner points are taken out; what is
/// folded with none gets a point of the surface at the middle of its longest side that is no
/// boundary's. The folded triangles' boundary segments that may be cut (longer than the `zone`
/// allows, [`crate::shape::cuttable`]) are kept in [`Points::leaned`], for the edges to be cut
/// where the folds are not mended: a long segment of a curved edge leaves the triangle on its
/// chord nearly flat where the face narrows to a wedge against the next one, and a shorter one
/// sags less than the wedge is wide. A folded sliver across a strip between two edges
/// narrower than the chord (beside a tangent cusp) gets no point inside, which the strip
/// narrows away from as fast as the chords sag: its edge segments are kept to be cut facing
/// its third corner instead ([`strip_cuts`]). `None` for an index out of range.
#[inline(never)]
fn unfold(
    s: &mut Points,
    leaning: &[[u32; 3]],
    first: bool,
    zone: f64,
    scale: (f64, f64),
    surface: &Surface,
) -> Option<Unfold> {
    // A seam's or a pole's points are two in `uv` and one in the mesh.
    let key = |i: u32| {
        let m = s.mesh.get(i as usize).copied().flatten();
        m.map_or((1, i), |m| (0, m))
    };
    let normals = leaning.iter().map(|t| normal_of(s, *t));
    let normals = normals.collect::<Option<Vec<_>>>()?;
    if s.across.is_empty() && !opposed(&normals) {
        return Some(Unfold::None);
    }
    let mut beside = Vec::with_capacity(3 * leaning.len());
    let mut folded = Vec::new();
    for (k, (t, n)) in leaning.iter().zip(&normals).enumerate() {
        for [p, q] in sides(*t) {
            let (p, q) = (key(p), key(q));
            beside.push(((p.min(q), p.max(q)), k));
            if let ((0, p), (0, q)) = (p, q) {
                let side = [p.min(q), p.max(q)];
                for (_, m) in s.across.iter().filter(|a| a.0 == side) {
                    if folds(*n, *m) {
                        folded.push(k);
                    }
                }
            }
        }
    }
    beside.sort_unstable();
    for w in beside.windows(2) {
        if let [(p, i), (q, j)] = *w
            && p == q
            && folds(*normals.get(i)?, *normals.get(j)?)
        {
            folded.extend([i, j]);
        }
    }
    if folded.is_empty() {
        return Some(Unfold::None);
    }
    folded.sort_unstable();
    folded.dedup();
    if first && drop_inner(s, leaning, &folded)? {
        return Some(Unfold::Moved);
    }
    // A boundary segment is given once, a crease's twice.
    let mut segments: Vec<[u32; 2]> = s
        .segments
        .iter()
        .map(|&[a, b]| [a.min(b), a.max(b)])
        .collect();
    segments.sort_unstable();
    let mut cut = Vec::with_capacity(folded.len());
    s.leaned.clear();
    for &k in &folded {
        let t = *leaning.get(k)?;
        let matched = strip_cuts(s, t, &segments, zone, scale)?;
        if !matched.is_empty() {
            s.leaned.extend(matched);
            continue;
        }
        let mut longest = (0.0, None);
        for [p, q] in sides(t) {
            let side = [p.min(q), p.max(q)];
            let from = segments.partition_point(|g| *g < side);
            if segments
                .iter()
                .skip(from)
                .take_while(|g| **g == side)
                .count()
                == 1
            {
                let leaned = crate::shape::cuttable(s, p, q, zone);
                s.leaned.extend(leaned.map(|ends| Split { ends, at: 0.5 }));
                continue;
            }
            let long = (*s.at.get(p as usize)? - *s.at.get(q as usize)?).length_squared();
            if long > longest.0 {
                longest = (long, Some(side));
            }
        }
        cut.extend(longest.1);
    }
    cut.sort_unstable();
    cut.dedup();
    if cut.is_empty() {
        return Some(Unfold::Stuck);
    }
    // A side whose middle is a point already was halved before and kept by the triangulation
    // (a sliver narrower than rounding, beside a tangent cusp): halving it again repeats that
    // point, and cutting the edges does not part the sliver either, as the cusp narrows as fast
    // as their chords' sag. Decided here, where the triangulation would refuse the repeated
    // point (the TESS TANGENT CUSP ruling, PF727).
    let mut placed = Placed::of(s, scale);
    for &side in &cut {
        if !placed.add(side_middle(s, side)?) {
            return Some(Unfold::Repeats);
        }
    }
    split(s, &cut, surface)?;
    Some(Unfold::Moved)
}

/// The edge cuts that mend the folded triangle `t` of `s` where it is a sliver across a strip
/// between two edges (PF1587): its three corners are the loops' points and it is lower than the
/// chord over its longest side ([`crate::shape::narrower_than`]), so the two edges run within
/// the chord of each other there (beside a tangent cusp, 16654). Each chord of one edge sags
/// its own way across such a strip, and a strip triangle standing on one chord with its third
/// corner on the other edge folds where the sag passes the strip's width; a point inside is no
/// help, the strip narrowing as fast as the chords sag. Each of its boundary segments
/// (`segments`, sorted, a boundary's given once) that may be cut ([`crate::shape::cuttable`])
/// is asked cut at the station facing the third corner, read in the scaled `uv` along the
/// segment, where that station is no nearer an end than the pin's `CROWDED` share of the
/// segment ([`crate::shape::CROWDED`]): nearer, that end faces the corner already. The two
/// edges' samples then face each other across the strip, which is meshed as rungs between
/// them, as the edges' natural points beside an edge's vertex are. Empty for any other
/// triangle, or where no segment is to be cut so: the fold is mended as before. Decided from
/// the triangle's corners alone; `None` for an index out of range.
fn strip_cuts(
    s: &Points,
    t: [u32; 3],
    segments: &[[u32; 2]],
    zone: f64,
    scale: (f64, f64),
) -> Option<Vec<Split>> {
    let mut asked = Vec::new();
    let at = |i: u32| s.at.get(i as usize).copied();
    let looped = t
        .iter()
        .all(|&i| s.mesh.get(i as usize).is_some_and(Option::is_some));
    if !looped || !crate::shape::narrower_than([at(t[0])?, at(t[1])?, at(t[2])?], s.tol) {
        return Some(asked);
    }
    let xy = |i: u32| {
        s.uv.get(i as usize)
            .map(|p| Point2::new(p.x * scale.0, p.y * scale.1))
    };
    let [ta, tb, tc] = t;
    for (p, q, r) in [(ta, tb, tc), (tb, tc, ta), (tc, ta, tb)] {
        let side = [p.min(q), p.max(q)];
        let from = segments.partition_point(|g| *g < side);
        let once = segments
            .iter()
            .skip(from)
            .take_while(|g| **g == side)
            .count()
            == 1;
        if !once {
            continue;
        }
        let Some(ends) = crate::shape::cuttable(s, p, q, zone) else {
            continue;
        };
        let (a, b, c) = (xy(p)?, xy(q)?, xy(r)?);
        let d = Point2::new(b.x - a.x, b.y - a.y);
        let f = ((c.x - a.x) * d.x + (c.y - a.y) * d.y) / (d.x * d.x + d.y * d.y);
        let crowded = crate::shape::CROWDED;
        if !(f >= crowded && f <= 1.0 - crowded) {
            continue;
        }
        // The fraction is read from the smaller mesh index, as [`Split::at`] is.
        let first = s.mesh.get(p as usize).copied().flatten()? == ends[0];
        asked.push(Split {
            ends,
            at: if first { f } else { 1.0 - f },
        });
    }
    Some(asked)
}

/// A strip between two edges of a loop leaving a vertex together (a tangent cusp, PF1625),
/// over its part narrower than the chord, and the cuts that make the two edges' points face
/// each other across it.
///
/// Across such a strip each edge's chords sag their own way, further than the strip is wide,
/// so a triangle standing on one edge's chord with its third corner on the other edge, anywhere
/// but facing one of that chord's ends, leans over (its normal along the chord's sag, not the
/// surface's) and folds against its neighbours. A triangle whose lone corner faces an end of
/// the chord it stands on does not: its normal is the chord's cross with the rung, along the
/// surface's. So the strip is meshed as a ladder: each point of either edge gets a point of the
/// other edge facing it (its station: where that edge's curve is square in space to the facing
/// chord, through the point), and the triangulation, the two rows matched, joins them by rungs.
/// No point inside helps, the strip narrowing to the cusp as fast as the chords sag; and a fan
/// from the cusp's vertex lies along one edge, flat across the surface.
///
/// Near the vertex the strip narrows below the resolution zone (as the fourth power of the
/// distance at 16654 call 12's cusp), where its two edges are one line to the body: there each
/// edge's points stand off the face by more than the strip is wide (a marched rib by its
/// recorded bound, any curve by rounding), so a triangle across it leans on that error and
/// folds whichever way its points are put. No point is put there ([`unresolved`]); the strip's
/// first triangles span that part from the vertex to points where it is resolved.
#[derive(Clone, Debug, Default)]
pub(crate) struct Strip {
    /// The cuts that put a station on its facing chord, each with the lengths in space of the
    /// two pieces it makes and the facing chord's [`side_key`].
    cuts: Vec<(Split, [f64; 2], [[u64; 3]; 2])>,
    /// The vertex the strip leaves, in space.
    vertex: Option<Point3>,
    /// Each point walked out along the strip from the vertex, in order: whether it is of the
    /// second chain, its place in space and the strip's width there (across the strip on the
    /// surface, to the facing chord).
    walked: Vec<(bool, Point3, f64)>,
}

/// Finds the cusp strips of the loop of `s` gathered at `[from, to)` ([`Strip`]), into
/// `s.strips`. `chains` holds each curved use's curve, the place of its first point and its
/// edge parameters along the loop; a use's last point is the next one's first. Two uses one
/// after the other leave their shared vertex as a strip where the first point taken along
/// them (the nearer, by its fraction along the other's chord facing it) is lower than the
/// chord above that chord ([`crate::shape::narrower_than`], the pin's narrow rule); the strip
/// runs while each next point is. A vertex where the two edges part at an angle stops at once,
/// and one edge used twice (a seam, its two uses one curve in space) is no strip.
fn strips(
    s: &mut Points,
    from: usize,
    to: usize,
    chains: &[(Along<'_>, usize, Vec<f64>)],
    surface: &Surface,
) {
    let n = chains.len();
    for (k, (curve_b, start_b, ts_b)) in chains.iter().enumerate() {
        let Some((curve_a, start_a, ts_a)) = chains.get((k + n - 1) % n).filter(|_| n > 1) else {
            continue;
        };
        // The place of a chain's `j`th point: the last is the next use's first.
        let place = |start: usize, len: usize, j: usize| {
            let p = start + j;
            if j + 1 == len && p >= to { from } else { p }
        };
        let (la, lb) = (ts_a.len(), ts_b.len());
        if la < 2
            || lb < 2
            || place(*start_a, la, la - 1) != *start_b
            || core::ptr::eq(curve_a.0, curve_b.0)
        {
            continue;
        }
        // From the vertex along each: `a` backwards over the first use, `b` forwards.
        let a: Vec<(f64, usize)> = (0..la)
            .rev()
            .map(|j| {
                (
                    ts_a.get(j).copied().unwrap_or(f64::NAN),
                    place(*start_a, la, j),
                )
            })
            .collect();
        let b: Vec<(f64, usize)> = (0..lb)
            .map(|j| {
                (
                    ts_b.get(j).copied().unwrap_or(f64::NAN),
                    place(*start_b, lb, j),
                )
            })
            .collect();
        if let Some(strip) = strip(s, (*curve_a, &a), (*curve_b, &b), surface) {
            s.strips.push(strip);
        }
    }
}

/// The strip leaving the vertex the chains `a` and `b` (each its curve and its points'
/// parameters and places in `s`, from the vertex) share, `None` where they leave it at an
/// angle (more than [`PARALLEL_ANGLE_RAD`] apart) or no point of the strip needs a cut.
fn strip(
    s: &Points,
    a: (Along<'_>, &[(f64, usize)]),
    b: (Along<'_>, &[(f64, usize)]),
    surface: &Surface,
) -> Option<Strip> {
    // Only a tangency pinches: chains leaving the vertex at an angle part at once.
    let out = |(c, ch): (Along<'_>, &[(f64, usize)])| {
        let (t0, t1) = (ch.first()?.0, ch.get(1)?.0);
        let up = t1 > t0;
        let d =
            c.0.jet::<1>(t0, if up { Approach::Above } else { Approach::Below })
                .d[0];
        Some(if up { d } else { -d })
    };
    let (da, db) = (out(a)?, out(b)?);
    if da.alignment(db, PARALLEL_ANGLE_RAD) != Alignment::Same {
        return None;
    }
    let at = |p: usize| s.at.get(p).copied();
    let mesh = |p: usize| s.mesh.get(p).copied().flatten();
    // The fraction along the chord `[p, q]` facing `x`.
    let along = |x: Point3, p: Point3, q: Point3| {
        let d = q - p;
        (x - p).dot(d) / d.length_squared()
    };
    let mut strip = Strip {
        vertex: at(a.1.first()?.1),
        ..Strip::default()
    };
    let (mut i, mut j) = (0, 0);
    while let (Some(&a1), Some(&b1)) = (a.1.get(i + 1), b.1.get(j + 1)) {
        let (a0, b0) = (*a.1.get(i)?, *b.1.get(j)?);
        let fa = along(at(a1.1)?, at(b0.1)?, at(b1.1)?);
        // The next point along the strip, the chord facing it and the fraction there.
        let second = fa >= 1.0;
        let (x, mine, (curve, y0, y1), f) = if fa < 1.0 {
            i += 1;
            (a1, (a.1, i), (b.0, b0, b1), fa)
        } else {
            j += 1;
            (
                b1,
                (b.1, j),
                (a.0, a0, a1),
                along(at(b1.1)?, at(a0.1)?, at(a1.1)?),
            )
        };
        let (px, p0, p1) = (at(x.1)?, at(y0.1)?, at(y1.1)?);
        // The nearer of two points facing each other reads a hair past the other's chord end.
        let f = f.clamp(0.0, 1.0);
        if f.is_nan() || !crate::shape::narrower_than([p0, p1, px], s.tol) {
            break;
        }
        // A triangle on the chord with its corner at `x` that does not lean ([`leans`]) needs
        // no cut: `x` faces the chord's end near enough (a station of the other edge's chord
        // is not quite one of this chord's back, the two chords not parallel).
        let normal =
            s.uv.get(x.1)
                .and_then(|&g| surface.normal(g, [Approach::Above; 2]))?
                .as_vec();
        // The strip's width at `x`: its height over the facing chord across the strip, square
        // to the chord and to the surface's normal.
        if let Some(d) = (p1 - p0).normalized()
            && let Some(across) = normal.cross(d.as_vec()).normalized()
        {
            let width = (px - p0).dot(across.as_vec()).abs();
            strip.walked.push((second, px, width));
        }
        let leaning = |p: Point3, q: Point3| {
            let n = (q - p).cross(px - p);
            leans(n.dot(normal).abs(), n)
        };
        if f > 0.0 && f < 1.0 && leaning(p0, p1) {
            let t = station(curve.0, y0.0, y1.0, px, p1 - p0);
            let q = curve.0.point(t);
            // Where the edges stand off the surface by more than the strip is wide, the rung
            // to the station leans too: the cut would not mend it, and is not asked.
            if leaning(p0, q) || leaning(q, p1) {
                continue;
            }
            // Where the strip is narrower in the plane than the pcurves are true, the station's
            // place in the plane may fall across `x`'s own edge: the cut would cross it, and
            // is not asked.
            if crosses_own(s, mine, curve.1.point(t), [y0.1, y1.1]) {
                continue;
            }
            let (m0, m1) = (mesh(y0.1)?, mesh(y1.1)?);
            // The fraction is read from the smaller mesh index, as [`Split::at`] is.
            let (t0, t1) = if m0 < m1 { (y0.0, y1.0) } else { (y1.0, y0.0) };
            let cut = Split {
                ends: [m0.min(m1), m0.max(m1)],
                at: (t - t0) / (t1 - t0),
            };
            strip.cuts.push((
                cut,
                [(q - p0).length(), (p1 - q).length()],
                side_key(p0, p1),
            ));
        }
    }
    (!strip.cuts.is_empty() || !strip.walked.is_empty()).then_some(strip)
}

/// The key of the segment between `p` and `q` in space: their coordinates' bits, the smaller
/// first. An edge's segment keeps its ends, and so its key, across rounds until it is cut.
pub(crate) fn side_key(p: Point3, q: Point3) -> [[u64; 3]; 2] {
    let bits = |r: Point3| [r.x.to_bits(), r.y.to_bits(), r.z.to_bits()];
    let (a, b) = (bits(p), bits(q));
    if a <= b { [a, b] } else { [b, a] }
}

/// Whether the side between `p` and `q` in space is a segment of a cusp strip's part narrower
/// than the resolution zone ([`Points::unresolved`]).
pub(crate) fn is_unresolved(s: &Points, p: Point3, q: Point3) -> bool {
    s.unresolved.binary_search(&side_key(p, q)).is_ok()
}

/// The edge segments of the cusp strips of `s` ([`Strip`]) that lie in a strip's part narrower
/// than `zone` (the resolution): along each of its two edges, from its vertex to the first point
/// walked out where the strip is at least `zone` wide. A point put on one would stand nearer
/// the other edge than the body tells apart; the segment reaching the first resolved point is
/// kept whole too, so the strip's triangles from the vertex end on resolved points.
fn unresolved(s: &Points, zone: f64) -> Vec<[[u64; 3]; 2]> {
    let mut out = Vec::new();
    for st in &s.strips {
        let Some(vertex) = st.vertex else { continue };
        for second in [false, true] {
            let mut from = vertex;
            for &(_, p, width) in st.walked.iter().filter(|w| w.0 == second) {
                out.push(side_key(from, p));
                if width >= zone {
                    break;
                }
                from = p;
            }
        }
    }
    out
}

/// A curved use's curve in space and its pcurve, which share their parameter.
type Along<'a> = (&'a Curve, &'a Curve2);

/// Whether the point `g` of the plane lies across the chain `mine` (its points' parameters and
/// places in `s`, at its `k`th point) from the chord `ends` of the other edge it would be put
/// on: on the other side of a segment beside its `k`th point that it faces.
fn crosses_own(
    s: &Points,
    (chain, k): (&[(f64, usize)], usize),
    g: Point2,
    ends: [usize; 2],
) -> bool {
    let uv = |p: usize| s.uv.get(p).copied();
    let side =
        |p: Point2, q: Point2, r: Point2| (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
    let Some(x) = chain.get(k).and_then(|c| uv(c.1)) else {
        return true;
    };
    for n in [k.checked_sub(1), Some(k + 1)].into_iter().flatten() {
        let Some(m) = chain.get(n).and_then(|c| uv(c.1)) else {
            continue;
        };
        let d = Point2::new(m.x - x.x, m.y - x.y);
        let f = ((g.x - x.x) * d.x + (g.y - x.y) * d.y) / (d.x * d.x + d.y * d.y);
        if !(0.0..=1.0).contains(&f) {
            continue;
        }
        // The chord's end off this segment's line tells the side the station must keep.
        let Some(want) = ends
            .iter()
            .filter_map(|&e| uv(e))
            .map(|e| side(x, m, e))
            .find(|v| *v != 0.0)
        else {
            continue;
        };
        if side(x, m, g) * want <= 0.0 {
            return true;
        }
    }
    false
}

/// The parameter between `t0` and `t1` where `curve` is square in space to the chord direction
/// `d` through `x` (`x` facing the chord between them): found by halving, to the last bit, as
/// the curve's place along a chord of its own runs one way over it.
fn station(curve: &Curve, t0: f64, t1: f64, x: Point3, d: Vec3) -> f64 {
    let g = |t: f64| (curve.point(t) - x).dot(d);
    let (mut lo, mut hi) = (t0, t1);
    let below = g(lo) <= 0.0;
    loop {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        if (g(mid) <= 0.0) == below {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    if g(lo).abs() <= g(hi).abs() { lo } else { hi }
}

/// The cuts still to make on the cusp strips of `s` ([`Strip`]): those whose two pieces are
/// each longer than [`crate::shape::cuttable`] lets a segment be, the rest already facing a
/// point within that, and none on a segment of a strip's unresolved part ([`unresolved`]).
fn stations(s: &Points, zone: f64) -> Vec<Split> {
    let shortest = crate::shape::SHORTEST * zone;
    s.strips
        .iter()
        .flat_map(|st| st.cuts.iter())
        .filter(|(_, [p, q], key)| {
            *p > shortest && *q > shortest && s.unresolved.binary_search(key).is_err()
        })
        .map(|(c, _, _)| *c)
        .collect()
}

/// The `uv` middle of the side `[p, q]` of `s`, where [`split`] puts its point. `None` for an
/// index out of range.
fn side_middle(s: &Points, [p, q]: [u32; 2]) -> Option<Point2> {
    let (a, b) = (*s.uv.get(p as usize)?, *s.uv.get(q as usize)?);
    Some(Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y)))
}

/// A face's points where the triangulation sees them, in its scaled `uv` (as `Points::xy` is
/// made), to tell a point to be added that repeats one, which the triangulation refuses
/// ([`CdtError::Duplicate`], which compares them exactly).
struct Placed {
    /// The points' scaled coordinates' bits (`-0` as `0`).
    bits: std::collections::HashSet<[u64; 2]>,
    scale: (f64, f64),
}

impl Placed {
    fn of(s: &Points, scale: (f64, f64)) -> Self {
        let bits = s.uv.iter().map(|p| Self::key(*p, scale)).collect();
        Self { bits, scale }
    }

    fn key(p: Point2, (x, y): (f64, f64)) -> [u64; 2] {
        [(p.x * x + 0.0).to_bits(), (p.y * y + 0.0).to_bits()]
    }

    /// Takes in `uv`: false, and nothing taken, where it repeats a point.
    fn add(&mut self, uv: Point2) -> bool {
        self.bits.insert(Self::key(uv, self.scale))
    }
}

/// Whether two of `normals` (any length) may fold back on each other ([`folds`]), the sides they
/// share not looked at. Of two that do, one has a component of at least `1/sqrt(3)` of its
/// length, and they differ from opposite by at most `2 sin(4.06 deg)`, so the other's is under
/// `-0.43` of its own.
fn opposed(normals: &[Vec3]) -> bool {
    const ONE: f64 = 0.57;
    const OTHER: f64 = 0.43;
    let (mut lo, mut hi) = ([0.0f64; 3], [0.0f64; 3]);
    for n in normals {
        let l = n.length();
        for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip([n.x, n.y, n.z]) {
            *lo = lo.min(x / l);
            *hi = hi.max(x / l);
        }
    }
    let mut ends = lo.iter().zip(&hi);
    ends.any(|(lo, hi)| (*hi >= ONE && *lo <= -OTHER) || (*lo <= -ONE && *hi >= OTHER))
}

/// Takes the corners of the `folded` of `leaning` that are on no segment out of `s`. Returns
/// whether there were any; `None` for an index out of range.
fn drop_inner(s: &mut Points, leaning: &[[u32; 3]], folded: &[usize]) -> Option<bool> {
    let mut gone = vec![false; s.uv.len()];
    for &k in folded {
        for i in *leaning.get(k)? {
            *gone.get_mut(i as usize)? = true;
        }
    }
    for &i in s.segments.iter().flatten().chain(s.fans.iter().flatten()) {
        *gone.get_mut(i as usize)? = false;
    }
    if !gone.contains(&true) {
        return Some(false);
    }
    s.drop(&gone)?;
    Some(true)
}

/// Adds to `leaning` the rest of `tris` with a side of `s.across`, in `tris`'s order. `None` for
/// an index out of range.
#[cold]
#[inline(never)]
fn across(s: &Points, tris: &[[u32; 3]], leaning: &mut Vec<[u32; 3]>) -> Option<()> {
    let mut had = core::mem::take(leaning).into_iter().peekable();
    for &t in tris {
        let mut kept = had.next_if_eq(&t).is_some();
        for [p, q] in sides(t) {
            if let (Some(p), Some(q)) = (*s.mesh.get(p as usize)?, *s.mesh.get(q as usize)?) {
                let side = [p.min(q), p.max(q)];
                kept |= s.across.iter().any(|a| a.0 == side);
            }
        }
        if kept {
            leaning.push(t);
        }
    }
    Some(())
}

/// Adds to `s` the surface's point at the `uv` middle of every side of `tris` that is one of
/// `s.apart`'s chords, cutting a crease's segment on it there. Returns whether it added any;
/// `None` for an index out of range.
#[cold]
#[inline(never)]
fn split_apart(s: &mut Points, tris: &[[u32; 3]], surface: &Surface) -> Option<bool> {
    let mut sides: Vec<[u32; 2]> = Vec::new();
    for &[a, b, c] in tris {
        for [p, q] in [[a, b], [b, c], [c, a]] {
            if let (Some(m), Some(n)) = (*s.mesh.get(p as usize)?, *s.mesh.get(q as usize)?)
                && s.apart.contains(&[m.min(n), m.max(n)])
            {
                sides.push([p.min(q), p.max(q)]);
            }
        }
    }
    sides.sort_unstable();
    sides.dedup();
    split(s, &sides, surface)?;
    Some(!sides.is_empty())
}

/// Whether the chord of side `[p, q]` sags from the surface's point at its `uv` middle by more
/// than the third corner `far` of a triangle on it lies from the chord's line: that triangle's
/// fold is the chord's, which halving the side mends (PF2880), the sag going as the square of
/// the side. `None` for an index out of range.
fn sags_past(s: &Points, surface: &Surface, [p, q]: [u32; 2], far: Option<Point3>) -> Option<bool> {
    let (a, b, far) = (*s.at.get(p as usize)?, *s.at.get(q as usize)?, far?);
    let mid = surface.point(side_middle(s, [p, q])?);
    let sag = (mid - a.midpoint(b)).length();
    let ab = b - a;
    let off = (far - a).cross(ab).length();
    // `off / |ab|` is the corner's distance from the chord's line; compared unscaled.
    Some(sag * ab.length() > off)
}

/// Adds to `s` the surface's point at the `uv` middle of each of `sides`, cutting a crease's
/// segment on it there. `None` for an index out of range.
pub(crate) fn split(s: &mut Points, sides: &[[u32; 2]], surface: &Surface) -> Option<()> {
    for &[p, q] in sides {
        let uv = side_middle(s, [p, q])?;
        let m = u32::try_from(s.uv.len()).ok()?;
        s.push(uv, surface.point(uv), None, false);
        for k in 0..s.segments.len() {
            if let Some(seg) = s.segments.get_mut(k)
                && (*seg == [p, q] || *seg == [q, p])
            {
                let end = seg[1];
                seg[1] = m;
                s.segments.push([m, end]);
            }
        }
        split_chains(&mut s.guides, [p, q], m);
        if let Some(k) = s.creases.iter().position(|c| *c == [p, q] || *c == [q, p]) {
            let [a, b] = s.creases.swap_remove(k);
            s.creases.extend([[a, m], [m, b]]);
        }
        split_fans(&mut s.fans, [p, q], m);
        if let Some(k) = s.ring.iter().position(|r| r.0 == [p, q] || r.0 == [q, p]) {
            let ([a, b], depth) = s.ring.swap_remove(k);
            let depth = depth.saturating_add(1);
            s.ring.push(([a, m], depth));
            s.ring.push(([m, b], depth));
        }
    }
    Some(())
}

/// Splits each of `fans` with the side `[x, y]` (either way round) in two at `m`, keeping its
/// turn.
pub(crate) fn split_fans(fans: &mut Vec<[u32; 3]>, [x, y]: [u32; 2], m: u32) {
    let mut k = 0;
    while k < fans.len() {
        let Some(&[p, q, r]) = fans.get(k) else { break };
        let turned = [[p, q, r], [q, r, p], [r, p, q]]
            .into_iter()
            .find(|&[a, b, _]| (a, b) == (x, y) || (a, b) == (y, x));
        if let Some([a, b, c]) = turned {
            if let Some(f) = fans.get_mut(k) {
                *f = [a, m, c];
            }
            fans.push([m, b, c]);
        }
        k += 1;
    }
}

/// Puts point `m` between `x` and `y` wherever they are next to each other in one of `chains`
/// (either way round): the side between them cut at `m`.
pub(crate) fn split_chains(chains: &mut [Vec<u32>], [x, y]: [u32; 2], m: u32) {
    for chain in chains {
        let mut k = 1;
        while k < chain.len() {
            let pair = (chain.get(k - 1).copied(), chain.get(k).copied());
            if pair == (Some(x), Some(y)) || pair == (Some(y), Some(x)) {
                chain.insert(k, m);
                k += 1;
            }
            k += 1;
        }
    }
}

/// Names in `s.unshaped` the sharpest triangle of `tris` where it is sharper than `min`.
#[cold]
#[inline(never)]
fn unshaped(s: &mut Points, tris: &[[u32; 3]], min: f64, zone: f64) -> Option<()> {
    let (sharpest, corner) = crate::shape::sharpest_named(s, tris, min, zone)?;
    if corner {
        s.limit(crate::ShapeLimit::Corner);
    }
    s.unshaped = (sharpest < min).then_some(sharpest);
    Some(())
}

/// Whether two of `t`'s corners are on one pole's line: the pole itself, no triangle.
fn pole_pair(s: &Points, t: [u32; 3]) -> bool {
    let at = |k: u32| {
        let k = k as usize;
        match (s.pole.get(k), s.mesh.get(k)) {
            (Some(true), Some(Some(m))) => Some(*m),
            _ => None,
        }
    };
    let [a, b, c] = t.map(at);
    let same = |x: Option<u32>, y: Option<u32>| x.is_some() && x == y;
    same(a, b) || same(b, c) || same(c, a)
}

#[allow(
    clippy::inline_always,
    reason = "measured: a mesh's triangles lose up to 2% out of line"
)]
#[inline(always)]
pub(crate) fn corners(s: &Points, t: [u32; 3]) -> Option<Corners> {
    let [a, b, c] = t.map(|k| k as usize);
    Some(Corners {
        uv: [*s.uv.get(a)?, *s.uv.get(b)?, *s.uv.get(c)?],
        at: [*s.at.get(a)?, *s.at.get(b)?, *s.at.get(c)?],
        pole: [*s.pole.get(a)?, *s.pole.get(b)?, *s.pole.get(c)?],
        rim: [false; 3],
    })
}

/// `x` steps rounded up, at least one, refused past what a mesh indexes.
fn steps(x: f64, face: FaceId) -> Result<u32, TessError> {
    if x.is_finite() && x < f64::from(u32::MAX / 4) {
        Ok(x.ceil().max(1.0) as u32)
    } else {
        Err(TessError::Refused(TessRefusal::FaceTooFine {
            face: face_index(face),
            needed: x,
        }))
    }
}

/// The largest circumference radius over the `v` range.
fn widest(rules: &Rules, (v0, v1): (f64, f64)) -> f64 {
    match rules.kind {
        Kind::Ruled { r0, slope, .. } => (r0 + slope * v0).abs().max((r0 + slope * v1).abs()),
        Kind::Round {
            centre, tube, v, ..
        } => {
            let (a, b) = (v.angle(v0), v.angle(v1));
            // `cos` is largest at the angle nearest a whole turn.
            let near = (a / TAU).ceil() * TAU;
            let c = if near <= b { 1.0 } else { cos(a).max(cos(b)) };
            centre + tube * c
        }
    }
}

/// The per-axis scale of `uv` that makes it about isometric at the box's centre.
fn scale(rules: &Rules, lo: Point2, hi: Point2) -> Option<(f64, f64)> {
    let du = hi.x - lo.x;
    let dv = hi.y - lo.y;
    let dphi = rules.u.angle(hi.x) - rules.u.angle(lo.x);
    let mid = 0.5 * (lo.y + hi.y);
    let (rho, sv) = match rules.kind {
        Kind::Ruled { r0, slope, slant } => {
            let r = (r0 + slope * mid)
                .abs()
                .max((r0 + slope * lo.y).abs())
                .max((r0 + slope * hi.y).abs());
            (r, slant)
        }
        Kind::Round {
            rho: least,
            centre,
            tube,
            v,
            ..
        } => {
            let (psi0, psi1) = (v.angle(lo.y), v.angle(hi.y));
            let circ = centre + tube * cos(v.angle(mid));
            // A ring torus under a turning bound: the scale is stretched in `u` as far as the
            // bound stretches its lattice (PF1697), the row step in `u` against the row
            // spacing, over the same without the bound (1 where it does not bind, so the
            // scale is the isometric one). Read where the normal turns fastest along `u` (the
            // largest `|cos psi|` of the box), where the rows are tightest in `u`: read where
            // they are loose (a face about the tube's top), it stretches them past what the
            // triangulation joins.
            let ratio = rules.torus_side().map_or(1.0, |g| {
                let k = (psi0.min(psi1) / PI).ceil() * PI;
                let psi = if k <= psi0.max(psi1) {
                    k
                } else if cos(psi0).abs() >= cos(psi1).abs() {
                    psi0
                } else {
                    psi1
                };
                let side = rules.round_spatial(least);
                let bound =
                    g.min(side / tube) * tube / round_row_step(side, Some(g), centre, tube, psi);
                let free = side / round_row_step(side, None, centre, tube, psi);
                bound / free
            });
            (circ * ratio, tube * (psi1 - psi0) / dv)
        }
    };
    let su = rho * dphi / du;
    (su.is_finite() && sv.is_finite() && su > 0.0 && sv > 0.0).then_some((su, sv))
}

/// The face's inner points: rows over the box, each kept clear of the boundary.
fn lattice(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    s: &mut Points,
) {
    let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
    let span_u = phi1 - phi0;
    if span_u.is_nan() || span_u <= 0.0 {
        return;
    }
    let du_per_rad = (hi.x - lo.x) / span_u;
    // A step in `u` at most `WIDE` row spacings, both in the triangulation's `uv`.
    let wide = |dphi: f64, dy: f64| dphi.min(WIDE * dy.abs() * scale.1 / (du_per_rad * scale.0));
    // Each row's `v`, its parameter step to the next, and its angle step in `u`.
    let mut rows: Vec<(f64, f64, f64)> = Vec::new();
    match rules.kind {
        Kind::Ruled { r0, slope, slant } => {
            let Some(e) = rules.spacing([lo.y, hi.y]) else {
                cone_rows(rules, r0, slope, lo.y, hi.y, &mut rows);
                // A cone with rows of its own, shaped to a smallest angle: rows about
                // isometric instead ([`cylinder_rows`], at its wider rim), the triangulation
                // shaping ends near. The cone's rows are far apart (a radius ratio between
                // them), right for the chord alone, but a node shaping asks on its seam then
                // lies between two of them and is fanned to many points of each by triangles
                // over several steps in `u`, past the chord; each round's centroids run a front
                // round the face, past its rounds (PF3167). Between rows a step apart a node
                // is joined to its neighbours only.
                if s.shape.is_some() && !rows.is_empty() {
                    return cylinder_rows(rules, surface, lo, hi, scale, s);
                }
                for row in &mut rows {
                    row.2 = wide(row.2, row.1);
                }
                return place(rules, surface, &rows, phi0, phi1, du_per_rad, s);
            };
            let dv = SIDE * ROW * e / slant;
            let n = ((hi.y - lo.y) / dv).ceil();
            if !(n.is_finite() && n >= 2.0) {
                return;
            }
            let rho_max = (r0 + slope * lo.y).abs().max((r0 + slope * hi.y).abs());
            let dphi_at = |v: f64| {
                let rho = (r0 + slope * v).abs();
                rules
                    .ruled_step(rho_max)
                    .min(SIDE * e / rho.max(f64::MIN_POSITIVE))
            };
            // Rows from `a` to `b` (neither one), evenly, at most `gap` apart; the step.
            let even = |a: f64, b: f64, gap: f64, rows: &mut Vec<(f64, f64, f64)>| {
                let n = ((b - a) / gap).ceil().max(1.0);
                let step = (b - a) / n;
                let mut k = 1.0;
                while k < n {
                    let v = a + k * step;
                    rows.push((v, step, wide(dphi_at(v), step)));
                    k += 1.0;
                }
                step
            };
            // A display mesh: a row through each boundary node on the rulings at the box's
            // sides in `u` (its edges sampled at the face's size, [`Rules::display_cap`]), and
            // between them only as many as the face's size asks: the pin's grid on its
            // boundary's own lines (`mesher::grid::aligned_lines`). A node between two rows
            // is joined across to the farther row's points by triangles over two steps in
            // `u`, past the chord the edges reached, and the rounds refine them by the
            // thousand (PF2633: 3077 triangles on a quarter cylinder that takes 164 so). Where
            // the two sides' nodes differ, as a run mended onto one of them leaves them, the
            // rows are both sides' nodes.
            let nodes = if rules.most.is_finite() {
                ruling_nodes(s, lo, hi)
            } else {
                Vec::new()
            };
            if nodes.is_empty() {
                even(lo.y, hi.y, dv, &mut rows);
            } else {
                let mut from = lo.y;
                for v in nodes.into_iter().chain(core::iter::once(hi.y)) {
                    let step = even(from, v, e / slant, &mut rows);
                    if v < hi.y {
                        rows.push((v, step, 0.0));
                    }
                    from = v;
                }
                // perf: PF2633, the notched block's display mesh takes 58.0M instructions (34.0M
                // before, the pin 28.4M) for its capped edges and the rows through both rails'
                // nodes; the full round's 10.4M (16.1M before).
                // Each row's step in `u` by the wider of its gaps to the rows either side:
                // two nodes close together, one from each side, would else crowd their
                // rows with points `WIDE` of the narrow gap apart.
                let gaps: Vec<f64> = rows.iter().map(|r| r.1).collect();
                let last = hi.y - rows.last().map_or(lo.y, |r| r.0);
                for (i, row) in rows.iter_mut().enumerate() {
                    let next = gaps.get(i + 1).copied().unwrap_or(last);
                    row.2 = wide(dphi_at(row.0), row.1.max(next));
                }
            }
        }
        Kind::Round {
            rho,
            centre,
            tube,
            v,
            ..
        } => {
            let (psi0, psi1) = (v.angle(lo.y), v.angle(hi.y));
            let torus = rules.torus_side();
            // A ring torus under a turning bound: the side in space without it, and the
            // angle's side on the unit sphere of normals (PF1697): rows at most `ROW` of it
            // apart in `psi`, each row's points at most it apart in `|cos psi| phi`, so the
            // lattice is about equilateral in the turn of the normal, not in the tube's.
            let side = if torus.is_some() {
                rules.round_spatial(rho)
            } else {
                rules.round_side(rho)
            };
            let n = match torus {
                Some(g) => ((psi1 - psi0) / (ROW * g).min(ROW * side / tube)).ceil(),
                None => ((psi1 - psi0) * tube / (ROW * side)).ceil(),
            };
            if !(n.is_finite() && n >= 2.0) {
                return;
            }
            let step = (psi1 - psi0) / n;
            let mut k = 1.0;
            while k < n {
                let psi = psi0 + k * step;
                let y = v.parameter(psi);
                let dy = v.parameter(psi + step) - y;
                rows.push((
                    y,
                    dy,
                    wide(round_row_step(side, torus, centre, tube, psi), dy),
                ));
                k += 1.0;
            }
        }
    }
    place(rules, surface, &rows, phi0, phi1, du_per_rad, s);
}

/// The `v` of each boundary node of `s` on the box's sides in `u` (`u` exactly `lo.x` or
/// `hi.x`: a ruling's pcurve is constant there) strictly inside the box in `v` (by a billionth
/// of its height), ascending, each once.
fn ruling_nodes(s: &Points, lo: Point2, hi: Point2) -> Vec<f64> {
    let eps = (hi.y - lo.y) * 1e-9;
    let mut out: Vec<f64> =
        s.uv.iter()
            .filter(|p| (p.x == lo.x || p.x == hi.x) && lo.y + eps < p.y && p.y < hi.y - eps)
            .map(|p| p.y)
            .collect();
    out.sort_unstable_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() <= eps);
    out
}

/// The angle step in `u` of a sphere's or torus's lattice row at `psi`: `side` over its
/// circumference radius, a quarter turn at most, and on a ring torus under a turning bound its
/// side `torus` on the unit sphere of normals over `|cos psi|` ([`Rules::torus_turn`]).
fn round_row_step(side: f64, torus: Option<f64>, centre: f64, tube: f64, psi: f64) -> f64 {
    let circ = centre + tube * cos(psi);
    let dphi = if circ > 0.0 {
        (side / circ).min(FRAC_PI_4)
    } else {
        FRAC_PI_4
    };
    match torus {
        Some(g) if cos(psi) != 0.0 => dphi.min(g / cos(psi).abs()),
        _ => dphi,
    }
}

/// A cylinder face's rows: about isometric, each row's step the angle the chord allows (a
/// triangle between staggered rows spans at most that), one row spacing the same length.
fn cylinder_rows(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    s: &mut Points,
) {
    let Kind::Ruled { r0, slope, slant } = rules.kind else {
        return;
    };
    let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
    let span_u = phi1 - phi0;
    if span_u.is_nan() || span_u <= 0.0 {
        return;
    }
    let du_per_rad = (hi.x - lo.x) / span_u;
    // A cone's at its wider rim, so a triangle between two rows passes at its larger radius.
    let rho = (r0 + slope * lo.y).abs().max((r0 + slope * hi.y).abs());
    let dphi = SIDE * rules.ruled_step(rho);
    let dv = ROW * dphi * rho / slant;
    let n = ((hi.y - lo.y) / dv).ceil();
    if !(n.is_finite() && n >= 2.0 && n < f64::from(u32::MAX / 4)) {
        return;
    }
    let step = (hi.y - lo.y) / n;
    let wide = dphi.min(WIDE * step * scale.1 / (du_per_rad * scale.0));
    let mut rows = Vec::new();
    let mut k = 1.0;
    while k < n {
        rows.push((lo.y + k * step, step, wide));
        k += 1.0;
    }
    place(rules, surface, &rows, phi0, phi1, du_per_rad, s);
}

/// Whether a ruled face asked no edge length has no rows of its own: a cylinder, or a cone
/// between rims within [`RATIO`] of each other, neither at its apex ([`cone_rows`] lays
/// none), whose first triangulation failing gets [`cylinder_rows`] at its wider rim.
fn no_cone_rows(rules: &Rules, r0: f64, slope: f64, y0: f64, y1: f64) -> bool {
    let (a, b) = ((r0 + slope * y0).abs(), (r0 + slope * y1).abs());
    let (small, wide) = (a.min(b), a.max(b));
    slope == 0.0 || (small > rules.chord && wide / small <= RATIO)
}

/// A cone face's rows when no edge length is asked: between rims whose radii differ by more
/// than [`RATIO`], rows at radii in even ratio between them, each spaced at the step its
/// next wider row allows, so a triangle between two rows passes at its larger radius. A
/// cylinder, or a cone to an apex (whose fan of rulings is within the chord already), has
/// none.
fn cone_rows(
    rules: &Rules,
    r0: f64,
    slope: f64,
    y0: f64,
    y1: f64,
    rows: &mut Vec<(f64, f64, f64)>,
) {
    let (a, b) = ((r0 + slope * y0).abs(), (r0 + slope * y1).abs());
    let (small, wide) = (a.min(b), a.max(b));
    if !(small > rules.chord && wide / small > RATIO) {
        return;
    }
    let n = (ln(wide / small) / ln(RATIO)).ceil();
    if !(n.is_finite() && n >= 2.0) {
        return;
    }
    let q = powf(wide / small, 1.0 / n);
    let mut k = 1.0;
    let mut rho = small;
    while k < n {
        rho *= q;
        let next = rho * q;
        // `v` where the radius is `rho`, linear between the rims.
        let at = |r: f64| y0 + (r - a) / (b - a) * (y1 - y0);
        let y = at(rho);
        rows.push((y, (at(next) - y).abs(), SIDE * rules.ruled_step(next)));
        k += 1.0;
    }
}

/// The rows' points, each row's spaced evenly over the face's angle span (every other row
/// half a step on), kept where they are clear of the boundary.
fn place(
    rules: &Rules,
    surface: &Surface,
    rows: &[(f64, f64, f64)],
    phi0: f64,
    phi1: f64,
    du_per_rad: f64,
    s: &mut Points,
) {
    let span_u = phi1 - phi0;
    for (r, &(y, dy, dphi)) in rows.iter().enumerate() {
        let dphi = if rules.ask.is_set() {
            rules.narrowed(surface, y, phi0, phi1, dphi)
        } else {
            dphi
        };
        let n = (span_u / dphi).ceil();
        if !n.is_finite() || n < 1.0 {
            continue;
        }
        let dphi = span_u / n;
        let cu = CLEAR * dphi * du_per_rad;
        let cv = CLEAR * dy.abs();
        for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
            if let Some(buf) = s.cross.get_mut(c) {
                buf.clear();
            }
            crossings(s, yy, c);
        }
        let shift = if r % 2 == 0 { 0.5 } else { 0.0 };
        let mut j = 0.0;
        while j <= n {
            let phi = phi0 + (j + shift) * dphi;
            j += 1.0;
            if phi >= phi1 {
                break;
            }
            let x = rules.u.parameter(phi);
            if s.cross.iter().all(|xs| inside(xs, x, cu)) {
                let uv = Point2::new(x, y);
                s.push(uv, surface.point(uv), None, false);
            }
        }
    }
}

/// The `x` where the rings cross the line at `y`, ascending, into `s.cross[c]`.
pub(crate) fn crossings(s: &mut Points, y: f64, c: usize) {
    let Some(buf) = s.cross.get_mut(c) else {
        return;
    };
    for &[a, b] in &s.segments {
        let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
            continue;
        };
        if (p.y > y) != (q.y > y) {
            buf.push(p.x + (y - p.y) * (q.x - p.x) / (q.y - p.y));
        }
    }
    buf.sort_unstable_by(f64::total_cmp);
}

/// Whether `x` lies inside the crossings' intervals by at least `clear`.
pub(crate) fn inside(xs: &[f64], x: f64, clear: f64) -> bool {
    xs.as_chunks::<2>()
        .0
        .iter()
        .any(|&[a, b]| a + clear <= x && x <= b - clear)
}

/// `read()` kept in `slot` the first time and its copy after; read every time with no slot.
fn read_once<T: Copy>(slot: Option<&mut Option<T>>, read: impl FnOnce() -> T) -> T {
    match slot {
        Some(kept) => *kept.get_or_insert_with(read),
        None => read(),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use crate::cdt::triangulate;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Cylinder;

    use super::*;

    /// The corner normals' memo (row PF2729): a kept read is read once and given back the
    /// same; a read with no slot is read each time.
    #[test]
    fn a_kept_read_is_read_once() {
        let mut calls = 0;
        let mut slot = None;
        for _ in 0..3 {
            let got = read_once(Some(&mut slot), || {
                calls += 1;
                Some(Vec3::new(0.0, 0.6, 0.8))
            });
            assert_eq!(got, Some(Vec3::new(0.0, 0.6, 0.8)));
        }
        assert_eq!(calls, 1);
        for _ in 0..3 {
            read_once(None, || {
                calls += 1;
                1.0
            });
        }
        assert_eq!(calls, 4);
    }

    /// PF2902: the readings kept over a crease's side halved are found again whichever
    /// corner the new triangulation lists a triangle from.
    #[test]
    fn a_triangle_has_one_key_whichever_corner_comes_first() {
        let key = turned([4, 1, 7]);
        assert_eq!(key, (1, 7, 4));
        assert_eq!(turned([1, 7, 4]), key);
        assert_eq!(turned([7, 4, 1]), key);
        // The other way round is another triangle.
        assert_ne!(turned([4, 7, 1]), key);
    }

    /// PF2901: a side's halving is asked only where its chord sags past the third corner. On
    /// a unit cylinder a side one radian round sags `1 - cos(1/2)`, about 0.122: a corner
    /// 0.045 from its chord is nearer (halving mends that fold, PF2880), one a unit along the
    /// axis is not (a triangle too big for its bend, which takes its centroid).
    #[test]
    fn a_side_is_halved_only_where_its_chord_sags_past_the_far_corner() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let mut s = Points::default();
        for [u, v] in [[0.0, 0.0], [1.0, 0.0], [0.9, 0.01], [0.5, 1.0]] {
            let uv = Point2::new(u, v);
            s.push(uv, surface.point(uv), None, false);
        }
        let near = s.at.get(2).copied();
        let far = s.at.get(3).copied();
        assert_eq!(sags_past(&s, &surface, [0, 1], near), Some(true));
        assert_eq!(sags_past(&s, &surface, [0, 1], far), Some(false));
        assert_eq!(sags_past(&s, &surface, [0, 9], far), None);
    }

    /// A sliver of a cylinder, on three points or four, whose neighbour across side 0-1 lies
    /// back on it.
    fn sliver(inner: bool) -> (Points, Surface) {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let mut s = Points::default();
        let mut uv = vec![[0.0, 0.0], [0.4, 0.0], [0.2, 1e-4]];
        uv.extend(inner.then_some([0.2, 5e-5]));
        for (i, [u, v]) in (0u32..).zip(uv) {
            let uv = Point2::new(u, v);
            s.push(uv, surface.point(uv), (i < 3).then_some(i), false);
        }
        s.segments = vec![[0, 1], [1, 2], [2, 0]];
        (s, surface)
    }

    /// A cusp strip's part narrower than the resolution zone is left whole along both its edges,
    /// from the vertex to the first point walked out where the strip is resolved (that segment
    /// too), and no cut is asked of it: not a station, not by shaping or a fold's mend through
    /// `cuttable`. Beyond it the edges are cut as before (PF1655).
    #[test]
    fn a_cusp_strip_is_not_cut_where_narrower_than_the_zone() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let mut s = Points::default();
        // The vertex, one edge along v = 0 (1-4) and the other below it (5, 6).
        let uv = [
            [0.0, 0.0],
            [0.01, 0.0],
            [0.02, 0.0],
            [0.04, 0.0],
            [0.08, 0.0],
            [0.015, -1e-7],
            [0.05, -2e-5],
        ];
        for (i, [u, v]) in (0u32..).zip(uv) {
            let uv = Point2::new(u, v);
            s.push(uv, surface.point(uv), Some(i), false);
        }
        let at = |i: usize| s.at[i];
        let zone = 1e-5;
        let station = |i: usize, j: usize| {
            let cut = Split {
                ends: [i as u32, j as u32],
                at: 0.5,
            };
            (cut, [0.01, 0.01], side_key(at(i), at(j)))
        };
        s.strips.push(Strip {
            cuts: vec![station(2, 3), station(3, 4)],
            vertex: Some(at(0)),
            walked: vec![
                (false, at(1), 1e-9),
                (true, at(5), 1e-7),
                (false, at(2), 1e-7),
                (false, at(3), 2e-5),
                (true, at(6), 3e-5),
                (false, at(4), 1e-3),
            ],
        });
        let whole = [[0, 1], [1, 2], [2, 3], [0, 5], [5, 6]];
        let mut want: Vec<_> = whole.iter().map(|&[i, j]| side_key(at(i), at(j))).collect();
        want.sort_unstable();
        let mut found = unresolved(&s, zone);
        found.sort_unstable();
        assert_eq!(found, want);
        s.unresolved = found;
        for [i, j] in whole {
            assert!(is_unresolved(&s, at(i), at(j)), "{i}-{j}");
            assert_eq!(
                crate::shape::cuttable(&s, i as u32, j as u32, zone),
                None,
                "{i}-{j}"
            );
        }
        assert_eq!(crate::shape::cuttable(&s, 3, 4, zone), Some([3, 4]));
        let asked: Vec<[u32; 2]> = stations(&s, zone).iter().map(|c| c.ends).collect();
        assert_eq!(asked, vec![[3, 4]]);
    }

    /// A folded sliver of the loops' points across a strip narrower than the chord asks its edge
    /// segment cut facing its third corner, read from the smaller mesh index whichever way the
    /// triangle runs; a segment whose station falls past an end, or within the pin's `CROWDED`
    /// of one, is not cut so; and a strip as wide as the chord asks nothing (PF1587).
    #[test]
    fn a_strip_sliver_is_cut_facing_its_third_corner() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let strip = |third: [f64; 2], tol: f64| {
            let mut s = Points::default();
            for (i, [u, v]) in (0u32..).zip([[0.0, 0.0], [0.4, 0.0], third]) {
                let uv = Point2::new(u, v);
                s.push(uv, surface.point(uv), Some(i), false);
            }
            s.segments = vec![[0, 1], [1, 2], [2, 0]];
            s.tol = tol;
            s
        };
        let segments = [[0, 1], [0, 2], [1, 2]];
        let s = strip([0.24, 1e-4], 0.1);
        for t in [[0, 1, 2], [1, 0, 2]] {
            let asked = strip_cuts(&s, t, &segments, 0.0, (1.0, 1.0)).unwrap();
            let asked: Vec<([u32; 2], f64)> = asked.iter().map(|c| (c.ends, c.at)).collect();
            assert_eq!(asked.len(), 1, "{t:?}");
            assert_eq!(asked[0].0, [0, 1]);
            assert!((asked[0].1 - 0.6).abs() < 1e-12, "{t:?}: {asked:?}");
        }
        // Facing a corner within a quarter of the segment of an end: that end faces it already.
        let s = strip([0.05, 1e-4], 0.1);
        assert!(
            strip_cuts(&s, [0, 1, 2], &segments, 0.0, (1.0, 1.0))
                .unwrap()
                .is_empty()
        );
        // As wide as the chord: no strip, the fold is mended as before.
        let s = strip([0.24, 1e-4], 1e-3);
        assert!(
            strip_cuts(&s, [0, 1, 2], &segments, 0.0, (1.0, 1.0))
                .unwrap()
                .is_empty()
        );
    }

    /// A triangle from a cone's apex, a pole, to a point 4 down one ruling and one 2 down it,
    /// `off` from it in space, its `uv` centroid at longitude `turn` from the ruling.
    fn from_apex(off: f64, turn: f64) -> (Corners, Surface) {
        let surface: Surface = scx_surface::Cone::new(
            Frame::WORLD,
            Length::from_mm(0.0),
            FRAC_PI_4,
            Sense::Forward,
        )
        .unwrap()
        .into();
        let c = Corners {
            uv: [[3.0 * turn, 0.0], [0.0, 4.0], [0.0, 2.0]].map(|[u, v]| Point2::new(u, v)),
            at: [[0.0; 3], [4.0, 0.0, 4.0], [2.0, off, 2.0]].map(|[x, y, z]| Point3::new(x, y, z)),
            pole: [true, false, false],
            rim: [false; 3],
        };
        (c, surface)
    }

    /// A ball of radius 0.8, its rules at a chord of 0.1, and the triangle `uv` on it, the third
    /// corner on the pole.
    fn on_ball(uv: [[f64; 2]; 3]) -> (Rules, Corners, Surface) {
        let surface: Surface =
            scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(0.8), Sense::Forward)
                .unwrap()
                .into();
        let spec =
            TessSpec::new(Length::from_mm(0.1), scx_num::units::Resolution::DEFAULT).unwrap();
        let uv = uv.map(|[u, v]| Point2::new(u, v));
        let c = Corners {
            uv,
            at: uv.map(|q| surface.point(q)),
            pole: [false, false, true],
            rim: [false; 3],
        };
        (Rules::of(&surface, &spec).unwrap(), c, surface)
    }

    /// PF1558: a ball's side half round its pole in `uv` fails alone though it is short in
    /// space (no point beside it keeps its triangles from folding), and one less than half round
    /// does not; a side from the pole is never cut so. The sides run along the row `v` 0.03,
    /// 0.075 mm round the pole, from `u` 0.08.
    #[test]
    fn a_round_side_half_round_its_pole_fails_alone() {
        let side = |to: f64| on_ball([[0.08, 0.03], [to, 0.03], [0.0, 0.0]]);
        let (rules, c, s) = side(0.59);
        assert!((c.at[1] - c.at[0]).length() < 0.16);
        assert!(rules.side_fails(&s, &c, 0, 1));
        assert!(!rules.side_fails(&s, &c, 0, 2) && !rules.side_fails(&s, &c, 1, 2));
        let (rules, c, s) = side(0.5);
        assert!(!rules.side_fails(&s, &c, 0, 1));
    }

    /// A ball's side whose middle in `uv` lies farther than the chord from its chord's middle
    /// fails alone (the lens's rim from a hair off the pole, `v` 1e-4, out to `v` 0.3 a
    /// third of a turn round); the same side moved off the pole, where its `uv` follows the
    /// surface, does not.
    #[test]
    fn a_round_side_whose_uv_strays_from_its_chord_fails_alone() {
        let (rules, c, s) = on_ball([[0.0, 1e-4], [0.4, 0.3], [0.0, 0.0]]);
        let mid = s.point(c.uv[0].midpoint(c.uv[1]));
        assert!((mid - c.at[0].midpoint(c.at[1])).length() > 0.1);
        assert!(rules.side_fails(&s, &c, 0, 1));
        let (rules, c, s) = on_ball([[0.0, 0.45], [0.04, 0.5], [0.0, 0.0]]);
        assert!(!rules.side_fails(&s, &c, 0, 1));
    }

    #[test]
    fn a_pole_triangle_is_along_a_ruling_up_to_its_points_rounding() {
        // `off` is the triangle's height over its longest side, the apex to the far point.
        let longest = 32.0_f64.sqrt();
        for size in [4.0, 1e3] {
            let most = ON_LINE * size;
            let along = |off, turn| {
                let (c, surface) = from_apex(off, turn);
                along_ruling(&c, longest, size, &surface)
            };
            for off in [0.0, 0.5 * most, 0.999 * most] {
                assert!(along(off, 0.1) && along(-off, 0.1), "{size}: {off}");
                // No point off the ruling to part it with.
                assert!(!along(off, 0.0), "{size}: {off}");
            }
            for off in [1.001 * most, 2.0 * most, 1e-3] {
                assert!(!along(off, 0.1) && !along(-off, 0.1), "{size}: {off}");
            }
            let (mut c, surface) = from_apex(0.0, 0.1);
            c.pole = [false; 3];
            assert!(!along_ruling(&c, longest, size, &surface));
        }
    }

    #[test]
    fn three_points_evaluated_on_a_straight_line_are_within_the_rounding() {
        // Rational cubics along lines through points near and far from the origin.
        let knots =
            || scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut worst = 0.0_f64;
        for k in 0..200_u32 {
            let f = |m: u32| f64::from(k * m % 101) / 101.0 - 0.5;
            let far = if k % 2 == 0 { 1.0 } else { 1e3 };
            let (o, d) = (
                [f(7) * far, f(11) * far, f(13) * far],
                [f(17), f(19), f(23)],
            );
            let at = |i: f64| [0, 1, 2].map(|j: usize| o[j] + d[j] * i / 3.0);
            let w = vec![1.0, 0.6 + f(29), 0.6 + f(31), 1.0];
            let curve =
                scx_nurbs::NurbsCurve::new(knots(), [0.0, 1.0, 2.0, 3.0].map(at).to_vec(), Some(w))
                    .unwrap();
            let point = |t| {
                let [x, y, z] = curve.point(t, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            let size = [0.0, 3.0]
                .map(at)
                .iter()
                .flatten()
                .fold(0.0, |m: f64, x| m.max(x.abs()));
            for i in 1..40 {
                let t = f64::from(i) / 80.0;
                let [p, q, r] = [point(0.0), point(t), point(2.0 * t)];
                let off = (q - p).cross(r - p).length();
                let longest = (r - p).length().max((q - p).length()).max((r - q).length());
                worst = worst.max(off / (longest * size));
            }
        }
        assert!(worst <= ON_LINE, "{:.1} eps", worst / f64::EPSILON);
        // Not so wide as to say nothing: rounding is there to bound.
        assert!(
            worst > 0.25 * f64::EPSILON,
            "{:.1} eps",
            worst / f64::EPSILON
        );
    }

    /// 30 degrees off at any one corner is enough, whatever the length of the triangle's normal.
    #[test]
    fn a_triangle_leans_at_a_corner_from_thirty_degrees_off() {
        let off = |degrees: f64| {
            let a = degrees.to_radians();
            Vec3::new(sin(a), 0.0, cos(a))
        };
        for length in [1e-9, 1.0, 1e9] {
            let n = Vec3::new(0.0, 0.0, length);
            for k in 0..3 {
                let mut normals = [off(5.0), off(-5.0), off(0.0)];
                assert!(!leans_at_a_corner(n, &normals));
                normals[k] = off(29.999);
                assert!(!leans_at_a_corner(n, &normals));
                normals[k] = off(30.001);
                assert!(leans_at_a_corner(n, &normals));
                normals[k] = off(-30.001);
                assert!(leans_at_a_corner(n, &normals));
            }
        }
    }

    #[test]
    fn a_fold_is_mended_by_its_inner_point_and_is_stuck_without_one() {
        let (mut s, surface) = sliver(true);
        let tris = [[0, 1, 3], [1, 2, 3], [2, 0, 3]];
        assert_eq!(
            unfold(&mut s, &tris, true, 0.0, (1.0, 1.0), &surface),
            Some(Unfold::None)
        );
        let back = |s: &Points, t| -normal_of(s, t).unwrap();
        s.across = vec![([0, 1], back(&s, [0, 1, 3]))];
        let (points, _) = sliver(true);
        assert_eq!(
            unfold(&mut s, &tris, true, 0.0, (1.0, 1.0), &surface),
            Some(Unfold::Moved)
        );
        assert_eq!(s.uv, points.uv.get(..3).unwrap());
        assert_eq!(s.segments, points.segments);

        // Its inner point kept, its longest side inside is split on the surface.
        let (mut s, _) = sliver(true);
        s.across = vec![([0, 1], back(&s, [0, 1, 3]))];
        assert_eq!(
            unfold(&mut s, &tris, false, 0.0, (1.0, 1.0), &surface),
            Some(Unfold::Moved)
        );
        assert_eq!(s.uv.len(), 5);
        // The same fold again, its side's middle a point now (a sliver the triangulation kept
        // across it): halving it once more would repeat that point (PF727).
        assert_eq!(
            unfold(&mut s, &tris, false, 0.0, (1.0, 1.0), &surface),
            Some(Unfold::Repeats)
        );
        assert_eq!(s.uv.len(), 5);

        // Three boundary sides and no inner point: nothing to mend it with.
        let (mut s, _) = sliver(false);
        s.across = vec![([0, 1], back(&s, [0, 1, 2]))];
        assert_eq!(
            unfold(&mut s, &[[0, 1, 2]], true, 0.0, (1.0, 1.0), &surface),
            Some(Unfold::Stuck)
        );
        assert_eq!(s.uv.len(), 3);
        // Its boundary segments are kept for the edges to be cut where they may be: past the
        // shortest a zone allows, none.
        let ends: Vec<[u32; 2]> = s.leaned.iter().map(|l| l.ends).collect();
        assert_eq!(ends, vec![[0, 1], [1, 2], [0, 2]]);
        let (mut s, _) = sliver(false);
        s.across = vec![([0, 1], back(&s, [0, 1, 2]))];
        assert_eq!(
            unfold(&mut s, &[[0, 1, 2]], true, 1.0, (1.0, 1.0), &surface),
            Some(Unfold::Stuck)
        );
        assert!(s.leaned.is_empty());
    }

    /// A display guide's chain follows its points through mending: a point taken out before
    /// it renumbers it, and its piece cut at a middle takes the middle. Before, the chains
    /// were held apart from the points, so either left the guide on points it does not run
    /// through, and reading it back off the triangles failed as `GuideLost`.
    #[test]
    fn guides_follow_points_taken_out_and_sides_cut() {
        let (mut s, surface) = sliver(true);
        // a guide from the inner point (3) to a fifth point (4), given twice as a slit
        let uv = Point2::new(0.3, 5e-5);
        s.push(uv, surface.point(uv), None, false);
        s.segments.extend([[3, 4], [3, 4]]);
        s.guides = vec![vec![3, 4]];
        // a sixth point, before none of the guide's, taken out
        let uv = Point2::new(0.1, 2e-5);
        s.push(uv, surface.point(uv), None, false);
        s.drop(&[false, false, false, false, false, true]).unwrap();
        assert_eq!(s.guides, vec![vec![3, 4]]);
        // the guide's side cut at its middle, point 5
        split(&mut s, &[[3, 4]], &surface).unwrap();
        assert_eq!(s.guides, vec![vec![3, 5, 4]]);
        assert_eq!(s.uv[5], Point2::new(0.25, 5e-5));
        // a point before the guide's taken out renumbers it
        let mut gone = vec![false; s.uv.len()];
        gone[0] = true;
        s.segments.retain(|seg| !seg.contains(&0));
        s.drop(&gone).unwrap();
        assert_eq!(s.guides, vec![vec![2, 4, 3]]);
    }

    /// The loops `loops` of points in `uv` gathered as [`gather`] leaves them: one mesh index
    /// for each distinct place, each loop its run of points and segments.
    fn gathered(loops: &[Vec<[f64; 2]>]) -> Points {
        let mut s = Points::default();
        let mut index: Vec<[f64; 2]> = Vec::new();
        for lp in loops {
            let from = s.uv.len();
            for &q in lp {
                let m = index.iter().position(|x| *x == q).unwrap_or_else(|| {
                    index.push(q);
                    index.len() - 1
                });
                s.push(
                    Point2::new(q[0], q[1]),
                    Point3::new(q[0], q[1], 0.0),
                    Some(m as u32),
                    false,
                );
            }
            let to = s.uv.len();
            for k in from..to {
                let next = if k + 1 == to { from } else { k + 1 };
                s.segments.push([k as u32, next as u32]);
            }
            let at = s.order.len();
            s.order.extend((from as u32)..(to as u32));
            s.rings.push((at, s.order.len()));
        }
        s
    }

    /// The pin's `closed_boundary`: every boundary segment the side of one triangle for each
    /// time the loops run along it, and the triangles' area in `uv`.
    fn closed(s: &Points, tris: &[[u32; 3]]) -> (bool, f64) {
        let key = |a: u32, b: u32| (a.min(b), a.max(b));
        let mut sides: HashMap<(u32, u32), u32> = HashMap::default();
        let mut area = 0.0;
        for &[a, b, c] in tris {
            for (p, q) in [(a, b), (b, c), (c, a)] {
                *sides.entry(key(p, q)).or_default() += 1;
            }
            let [pa, pb, pc] = [a, b, c].map(|i| s.uv[i as usize]);
            area += 0.5 * ((pb.x - pa.x) * (pc.y - pa.y) - (pb.y - pa.y) * (pc.x - pa.x));
        }
        let mut runs: HashMap<(u32, u32), u32> = HashMap::default();
        for &[a, b] in &s.segments {
            *runs.entry(key(a, b)).or_default() += 1;
        }
        (runs.iter().all(|(k, n)| sides.get(k) == Some(n)), area)
    }

    /// The pin's `loops_touching_at_a_shared_vertex_bound_the_face`: two holes touching at a
    /// vertex they share (a ring standing on a perforated plate, tangent to the holes beside it)
    /// each have their copy of the node; welded, the triangulation follows both holes through it.
    #[test]
    fn loops_touching_at_a_shared_vertex_bound_the_face() {
        let outer = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let left = vec![[1.0, 1.0], [1.0, 3.0], [2.0, 2.0]];
        let right = vec![[2.0, 2.0], [3.0, 3.0], [3.0, 1.0]];
        let mut s = gathered(&[outer, left, right]);
        assert_eq!(
            triangulate(&s.uv, &s.segments, &mut Budget::unlimited()),
            Err(CdtError::Duplicate {
                first: 6,
                second: 7
            })
        );
        s.weld().unwrap();
        assert_eq!(s.uv.len(), 9);
        let rings: Vec<Vec<u32>> = s.loops().map(<[u32]>::to_vec).collect();
        assert_eq!(rings, vec![vec![0, 1, 2, 3], vec![4, 5, 6], vec![6, 7, 8]]);
        let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
        let (ok, area) = closed(&s, &tris);
        assert!(
            ok,
            "the triangles follow both holes through their shared vertex"
        );
        assert!((area - 14.0).abs() < 1e-12, "area {area}");
    }

    /// The pin's `a_slit_in_a_trimmed_face_has_the_face_on_both_sides`: a loop runs up a slit
    /// and back down it (a hole's wall tangent inside the wall round it), the face on both
    /// sides. Welded, the triangles follow the slit both ways and cover the whole square.
    #[test]
    fn a_slit_in_a_face_has_the_face_on_both_sides() {
        // The square [0, 8] x [0, 4], its loop from the slit's tip (3, 1) up to the top, round
        // the square and back down the slit.
        let mut lp: Vec<[f64; 2]> = (1..=4).map(|k| [3.0, f64::from(k)]).collect();
        lp.extend((0..3).rev().map(|k| [f64::from(k), 4.0]));
        lp.extend((0..4).rev().map(|k| [0.0, f64::from(k)]));
        lp.extend((1..=8).map(|k| [f64::from(k), 0.0]));
        lp.extend((1..=4).map(|k| [8.0, f64::from(k)]));
        lp.extend((3..8).rev().map(|k| [f64::from(k), 4.0]));
        lp.extend((2..4).rev().map(|k| [3.0, f64::from(k)]));
        let n = lp.len();
        let mut s = gathered(&[lp]);
        s.weld().unwrap();
        // The slit's three points below the top, and the top's, are each one point.
        assert_eq!(s.uv.len(), n - 3);
        assert_eq!(s.loops().next().map(<[u32]>::len), Some(n));
        let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
        let (ok, area) = closed(&s, &tris);
        assert!(ok, "the triangles follow the slit both ways");
        assert!((area - 32.0).abs() < 1e-12, "area {area}");
    }

    /// A seam's two uses and a pole's copies are one mesh index at places apart in `uv`: they
    /// are not welded.
    #[test]
    fn a_seams_two_uses_stay_apart() {
        let mut s = gathered(&[vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]]);
        // The right side is the left's seam copy: the same mesh indices.
        s.mesh[1] = s.mesh[0];
        s.mesh[2] = s.mesh[3];
        let before = (s.uv.clone(), s.segments.clone());
        s.weld().unwrap();
        assert_eq!((s.uv.clone(), s.segments.clone()), before);
    }

    /// The pin's `holes_beside_outer` (its #433): a hole whose pcurves lie a period past the
    /// outer loop's (a Boolean wrote a knurled cap's rim holes so) is outside it in `uv`, where
    /// the triangulation fills the hole and the face round it is left open along the hole's
    /// edges. Moved by the period to the copy nearest the outer loop, it is a hole again.
    #[test]
    fn a_hole_a_period_past_the_outer_loop_is_moved_beside_it() {
        // The outer loop over one period of a cylinder's u, [10, 20] x [0, 4], opened at its
        // seam; the hole [2, 3] x [1, 3] written a period on, at u in [22, 23].
        let outer = vec![[10.0, 0.0], [20.0, 0.0], [20.0, 4.0], [10.0, 4.0]];
        let hole = vec![[22.0, 1.0], [22.0, 3.0], [23.0, 3.0], [23.0, 1.0]];
        let area = |s: &Points| {
            let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
            closed(s, &tris)
        };
        let s = gathered(&[outer.clone(), hole.clone()]);
        let (_, filled) = area(&s);
        assert!((filled - 42.0).abs() < 1e-12, "the hole filled: {filled}");
        let mut s = gathered(&[outer, hole]);
        s.holes_beside_outer([Some(10.0), None]);
        assert_eq!(s.uv[4], Point2::new(12.0, 1.0));
        let (ok, holed) = area(&s);
        assert!(ok);
        assert!((holed - 38.0).abs() < 1e-12, "area {holed}");
        // A face within one period is left as it is, whichever loop is listed first.
        let mut s = gathered(&[
            vec![[2.0, 1.0], [2.0, 3.0], [3.0, 3.0], [3.0, 1.0]],
            vec![[0.0, 0.0], [10.0, 0.0], [10.0, 4.0], [0.0, 4.0]],
        ]);
        let before = s.uv.clone();
        s.holes_beside_outer([Some(10.0), None]);
        assert_eq!(s.uv, before);
    }

    /// PF2690: an outer loop wider than a period (a thread's crest strip, its pcurves running on
    /// round the cylinder: here a band over u in [0, 10] from v = 0 up to the helix
    /// v = 3 + 0.4 u, which runs on to u = 40 above the strip's lower helix v = 0.4 u, so no
    /// two copies overlap) holds the hole in its band, at u in [2, 3]. The copy nearest the
    /// loop's middle (u = 20) is two periods on, beside the strip and outside the face, where
    /// the hole was filled and the band meshed across it; the hole stays in the copy inside
    /// the loop.
    #[test]
    fn a_hole_below_a_strip_wider_than_a_period_stays_inside_it() {
        let outer = vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [40.0, 16.0],
            [40.0, 19.0],
            [0.0, 3.0],
        ];
        let hole = vec![[2.0, 1.0], [2.0, 2.5], [3.0, 2.5], [3.0, 1.0]];
        let mut s = gathered(&[outer.clone(), hole]);
        s.holes_beside_outer([Some(10.0), None]);
        assert_eq!(
            s.uv[6],
            Point2::new(2.0, 1.0),
            "the hole moved: {:?}",
            &s.uv[6..]
        );
        let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
        let (ok, holed) = closed(&s, &tris);
        let whole = polygon::signed_area(
            &outer
                .iter()
                .map(|q| Point2::new(q[0], q[1]))
                .collect::<Vec<_>>(),
        );
        assert!(ok);
        assert!(
            (holed - (whole - 1.5)).abs() < 1e-9,
            "area {holed} of {whole}"
        );
    }

    /// PF1697: [`Rules::torus_turn`] bounds the angle between a ring torus's normals at any two
    /// points of the path straight in angle between two points, at pairs spread over the whole
    /// torus (the inner equator, the top, across the seam's angles), and binds: along a
    /// parallel it is the turn itself. `most_abs_cos` is 1 over a whole half turn.
    #[test]
    fn a_torus_turn_bounds_its_normals_between_two_points() {
        let surface: Surface = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(6.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let spec = TessSpec::new(Length::from_mm(0.1), scx_num::units::Resolution::DEFAULT)
            .unwrap()
            .with_angle(0.3)
            .unwrap();
        let rules = Rules::of(&surface, &spec).unwrap();
        let Kind::Round { v, .. } = rules.kind else {
            panic!("a torus is round");
        };
        let at = |phi: f64, psi: f64| Point2::new(rules.u.parameter(phi), v.parameter(psi));
        let normal = |q: Point2| surface.normal(q, [Approach::Above; 2]).unwrap().as_vec();
        let apart = |n: Vec3, m: Vec3| scx_num::fmath::atan2(n.cross(m).length(), n.dot(m));
        let mut seed = 7_u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1_u64 << 53) as f64
        };
        for _ in 0..2000 {
            let (p0, q0) = ((TAU - 1e-3) * next(), (TAU - 1e-3) * next());
            let (p1, q1) = (p0 + 1.5 * (next() - 0.5), q0 + 1.5 * (next() - 0.5));
            let (p1, q1) = (p1.clamp(0.0, TAU - 1e-3), q1.clamp(0.0, TAU - 1e-3));
            let bound = rules.torus_turn(at(p0, q0), at(p1, q1)).unwrap();
            let ends = [normal(at(p0, q0)), normal(at(p1, q1))];
            for k in 0..=8 {
                let w = f64::from(k) / 8.0;
                let n = normal(at(p0 + w * (p1 - p0), q0 + w * (q1 - q0)));
                for m in ends {
                    assert!(apart(n, m) <= bound * (1.0 + 1e-9), "{p0} {q0} {p1} {q1}");
                }
            }
        }
        // Along a parallel the bound is the turn: `|cos psi|` per radian of `phi`.
        let (a, b) = (at(0.5, 1.0), at(0.9, 1.0));
        let t = rules.torus_turn(a, b).unwrap();
        assert!((t - 0.4 * cos(1.0)).abs() < 1e-12, "{t}");
        assert_eq!(most_abs_cos(-0.1, 0.2), 1.0);
        assert_eq!(most_abs_cos(3.0, 3.3), 1.0);
        assert!((most_abs_cos(1.0, 1.2) - cos(1.0)).abs() < 1e-15);
        assert!((most_abs_cos(2.0, 1.8) - cos(2.0).abs()).abs() < 1e-15);
    }
}
