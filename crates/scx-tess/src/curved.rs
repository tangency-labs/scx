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
//! triangle lies in the convex hull of the cap the circle cuts), or, on a torus tighter round its
//! axis than round its tube or on a whole thin ring, the two bends bounded apart and added
//! ([`apart_sag`]), its normal then asked at each corner too. A triangle that fails gets
//! its centroid as a new point and the face is triangulated again, at most [`ROUNDS`] times.

mod history;
mod sections;
mod walk;
pub(crate) use history::{Bounds as TriangleBounds, Checks, Samples};
pub(crate) use sections::{Poll, Sections, Share};

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::collections::{BTreeSet, HashMap, VecDeque};
use std::hash::BuildHasherDefault;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

use scx_base::hash::FixedState;
use scx_brep::{EdgeShape, Face, FaceId, UseGeom};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::Basis;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::eft::{fma, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{acos, asin, cos, ln, powf, sin, tan};
use scx_num::frame::Sense;
use scx_num::polygon;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Alignment, Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::Surface;
use scx_tess_model::FaceIndex;

use crate::cdt::{CdtError, Lenient, Triangulation};
use crate::chart::{Chart, Warp};
use crate::error::{
    RefinementCell, RefinementCheck as Check, TessDefect, TessError, TessRefusal, TessUnsupported,
};
use crate::ids::{edge_index, face_index};
use crate::mesh::Mesh;
use crate::spec::{Ask, SpecAsk as _, TessSpec};

/// How many points of a lattice row the size field is read at ([`Rules::narrowed`]).
const FIELD_SAMPLES: u32 = 8;

/// How many times a face is triangulated again with the centroids of its failing triangles
/// before the failure is a defect (once shaping has begun, the face ends at its last
/// triangulation held to the chord, named unshaped).
const ROUNDS: usize = 32;

/// Extra rounds for folds alone on a torus bounded apart or a varying round ([`refine`]).
/// Mending one cell may turn the next one around the hole or along the small end.
const TURNS: usize = 8 * ROUNDS;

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
    /// `v` angle `psi`, `v` the arcs of `v`, `least` its least radius of curvature (a horn
    /// torus, which has none: its tube's). A torus's parallels' radius of curvature, `(centre +
    /// tube cos psi) / -cos psi` inside the tube, is `centre - tube` at the inner equator: on a
    /// ring torus with a hole narrower than its tube (`apart`) tighter than the tube's, on a
    /// horn torus (`pinch`, `apart` too) 0 at the pole. There a triangle's own bound reads its
    /// corners' `psi` ([`apart_sag`]). A whole thin ring also uses separate bounds.
    Round {
        least: f64,
        centre: f64,
        tube: f64,
        v: Arcs,
        pinch: bool,
        apart: bool,
    },
}

/// One curved face's rules: its kind, `u`'s arcs, and the spec's bounds.
#[derive(Clone, Debug)]
pub(crate) struct Rules {
    kind: Kind,
    /// A closed thin ring whose two circular seams set the grid in both directions.
    ring_grid: bool,
    u: Arcs,
    chord: f64,
    /// The resolution's zone: points closer are one.
    pub(crate) zone: f64,
    angle: Option<f64>,
    /// The sag that widens `angle` at a small radius ([`TessSpec::angle_floor`]); `0.0` for none.
    floor: f64,
    edge: Option<f64>,
    /// The spec's size field ([`TessSpec::size_field`]).
    ask: Ask,
    /// The body's longest lattice side for a display mesh ([`crate::sampled::longest`]),
    /// infinite for the proved mesh: the face's lattice is spaced at most
    /// [`crate::sampled::cap_at`] of its sharpest bend ([`Rules::spacing`]), as the pin's
    /// `mesher::size::face_size` sizes every curved face. No triangle is held to it.
    most: f64,
    /// Whether the mesh asks a smallest angle ([`TessSpec::with_min_angle`]), this face shaped to
    /// it or held to the chord alone ([`crate::CurvedFaces::Chord`]): the pin seeds both alike. Shaping
    /// flips and places points by their angles in space, so a display mesh's ruled
    /// chart stays isometric ([`scale`]) and its rows are a chord step apart ([`lattice`],
    /// PF4207). A face to the chord alone may have edges a shaped neighbour cut finely: the
    /// display's grid on the boundary's own lines ([`structured`]) would carry each cut across
    /// the whole face.
    shaped: bool,
    /// The most points a display mesh's refinement adds to the face, by the refinement cap's
    /// bound site ([`crate::grid::refine_cap`], PF4476): `None` for the proved mesh.
    cap: Option<usize>,
    /// That site's mark, where it set a cap (boxed: [`Rules`] rides in every job).
    cap_basis: Option<Box<Basis>>,
    /// Whether the display fold's decision site took its Sample arm (PF4501,
    /// [`crate::grid::Grids::folds`], which keeps the mark): a sampled triangle facing away
    /// from the surface is then held by its sag alone ([`sampled_bound`]). `false` (always so on
    /// a torus bounded apart, [`Rules::with_most`]): it fails,
    /// as every proved one.
    pub(crate) folds: bool,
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
                        least: r,
                        centre: 0.0,
                        tube: r,
                        v: Arcs::half(),
                        pinch: false,
                        apart: false,
                    },
                    Arcs::turn(1.0),
                )
            }
            Surface::Torus(t) => {
                let (big, r) = (t.major().mm(), t.minor().mm());
                (
                    Kind::Round {
                        least: if t.pole().is_some() {
                            r
                        } else {
                            r.min(big - r)
                        },
                        centre: big,
                        tube: r,
                        v: Arcs::turn(1.0),
                        pinch: t.pole().is_some(),
                        apart: tighter_round_axis(t),
                    },
                    Arcs::turn(1.0),
                )
            }
            _ => return None,
        };
        Some(Self {
            kind,
            ring_grid: false,
            u,
            chord: spec.chord().mm(),
            zone: spec.resolution().zone().mm(),
            angle: spec.angle(),
            floor: spec.angle_floor().map_or(0.0, Length::mm),
            edge: spec.edge_length().map(Length::mm),
            ask: spec.ask(),
            most: f64::INFINITY,
            shaped: spec.min_angle().is_some(),
            cap: None,
            cap_basis: None,
            folds: false,
        })
    }

    /// The rules of `face` in a proved mesh: on a whole thin ring ([`RingGrid`]) the two bends
    /// are bounded apart. A display's face takes [`Rules::of`]: its grid has the pin's size.
    pub(crate) fn for_face(face: Face<'_>, spec: &TessSpec) -> Option<Self> {
        let mut rules = Self::of(face.surface(), spec)?;
        if let Kind::Round { apart, .. } = &mut rules.kind
            && (RingGrid::of(face, spec).is_some() || RingGrid::strip(face, spec).is_some())
        {
            *apart = true;
            rules.ring_grid = true;
        }
        Some(rules)
    }

    pub(crate) fn for_display(face: Face<'_>, spec: &TessSpec) -> Option<Self> {
        let mut rules = Self::of(face.surface(), spec)?;
        if let Kind::Round { apart, .. } = &mut rules.kind
            && RingGrid::strip(face, spec).is_some()
        {
            *apart = true;
            rules.ring_grid = true;
        }
        Some(rules)
    }

    /// These rules with the display fold's decision site's mark `folds`
    /// ([`crate::grid::Grids::folds`]); no mark on a torus bounded apart ([`Rules::with_most`]).
    pub(crate) const fn with_folds(mut self, folds: bool) -> Self {
        self.folds = folds && !self.is_apart();
        self
    }

    /// These rules for a display mesh of a body whose longest lattice side is `most`
    /// ([`crate::sampled::longest`]); the proved mesh's, unchanged, on a torus bounded apart
    /// (PF8585). A display's sag, read at a few points of a triangle, does not show that one
    /// reaching round a narrow hole faces away at a corner, nor its sag between them, and its
    /// side on an edge must be cut where it crosses the hole ([`side_faces_away`]). Held to the
    /// proved bound, the face is laid out as that bound asks: on the display's own grid, too
    /// coarse for it, the first triangles nearly all failed.
    pub(crate) fn with_most(mut self, most: f64) -> Self {
        if !self.is_apart() {
            self.most = most;
        }
        self
    }

    /// These rules with the refinement cap `cap` ([`crate::grid::refine_cap`]); none on a torus
    /// bounded apart ([`Rules::with_most`]).
    pub(crate) fn with_cap(mut self, (cap, basis): (Option<usize>, Option<Basis>)) -> Self {
        if !self.is_apart() {
            self.cap = cap;
            self.cap_basis = basis.map(Box::new);
        }
        self
    }

    /// Whether these are a torus's whose hole is narrower than its tube, or a whole thin ring's
    /// in a proved mesh ([`RingGrid`]): its two bends are bounded apart ([`apart_sag`]).
    pub(crate) const fn is_apart(&self) -> bool {
        matches!(self.kind, Kind::Round { apart: true, .. })
    }

    /// Whether the face's triangles are held by their sag read at sample points
    /// ([`sampled_bound`]): a display's, but on a torus bounded apart ([`Rules::with_most`]).
    const fn reads_sag(&self) -> bool {
        self.most.is_finite()
    }

    /// The longest side of the lattice of a face over `v` in `ys`: the edge length, and for a
    /// display mesh the pin's size of the face's sharpest bend ([`crate::sampled::cap_at`]):
    /// a cylinder's or sphere's radius, a torus's tube, a cone's smallest circle over `ys`
    /// (its normal turning `1 / (rho slant)` per mm there, an apex none). Spaces the lattice
    /// only; triangles are held to the edge length alone ([`Rules::bound_at`]).
    pub(crate) fn spacing(&self, ys: [f64; 2]) -> Option<f64> {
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
            crate::sampled::cap_at(self.bend(ys), self.chord, |r| self.angle_at(r), self.most)
        })
    }

    /// The side across the face's sharpest bend over `v` in `ys` ([`crate::sampled::bend_side`],
    /// at least the chord): [`Rules::display_cap`]'s before its stretch along a straight
    /// direction and its floor from the body's size. The longest a sampled NURBS edge's
    /// segment on the face may be, as it may run across the bend
    /// ([`crate::edge`], PF3519). `None` for a face that does not bend, or at an apex (no
    /// one radius: the display cap's floor holds there).
    pub(crate) fn bend_side(&self, ys: [f64; 2]) -> Option<f64> {
        crate::sampled::bend_side(self.bend(ys), self.chord, |r| self.angle_at(r))
            .filter(|side| *side > 0.0)
            .map(|side| side.max(self.chord))
    }

    /// How fast the face's normal turns per mm at its sharpest over `v` in `ys`: a cylinder's,
    /// sphere's or torus's tightest radius, a cone's smallest circle over `ys` (`1 / (rho
    /// slant)`, infinite at an apex).
    fn bend(&self, ys: [f64; 2]) -> f64 {
        match self.kind {
            Kind::Ruled { r0, slope, slant } => {
                let [a, b] = ys.map(|y| r0 + slope * y);
                let least = if a * b <= 0.0 {
                    0.0
                } else {
                    a.abs().min(b.abs())
                };
                1.0 / (least * slant)
            }
            Kind::Round { least, .. } => 1.0 / least,
        }
    }

    /// The sag a lattice step or an edge's segment round the axis may take on a torus bounded
    /// apart: what a triangle of side [`SIDE`] of the chord's leaves of it (its enclosing circle
    /// takes `SIDE^2`, [`Rules::round_spatial`]). `None` elsewhere.
    fn axis_sag(&self) -> Option<f64> {
        self.is_apart().then_some((1.0 - SIDE * SIDE) * self.chord)
    }

    /// The rows a sphere's or torus's lattice is laid in; `None` on a ruled face.
    fn round_rows(&self) -> Option<RoundRows> {
        let Kind::Round { centre, tube, .. } = self.kind else {
            return None;
        };
        let turn = self.torus_side();
        // A ring torus under a turning bound: the side in space without it, and the
        // angle's side on the unit sphere of normals (PF1697): rows at most `ROW` of it
        // apart in `psi`, each row's points at most it apart in `|cos psi| phi`, so the
        // lattice is about equilateral in the turn of the normal, not in the tube's.
        let side = if turn.is_some() {
            self.round_spatial(tube)
        } else {
            self.round_side(tube)
        };
        Some(RoundRows {
            side,
            turn,
            sag: self.axis_sag(),
            centre,
            tube,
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

    /// The turning bound at radius `rho`, no narrower than the turn that sags the floor.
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
        let Kind::Round { least: rho, .. } = self.kind else {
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
            centre,
            tube,
            pinch: false,
            ..
        } = self.kind
        else {
            return None;
        };
        if centre <= 0.0 {
            return None;
        }
        self.angle_at(tube).map(|a| SIDE * a)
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
            Kind::Round { tube, .. } => (self.round_side(tube) / rho_max).min(FRAC_PI_4),
        }
    }

    /// The bound on triangle `t`'s distance from the surface, or `None` when it fails a
    /// test and needs a point inside.
    #[cfg(test)]
    fn bound(&self, surface: &Surface, t: &Corners) -> Option<Held> {
        self.bound_at(surface, t, &|sag| sag <= self.chord * (1.0 + SLACK))
            .ok()
    }
    fn bound_at(
        &self,
        surface: &Surface,
        t: &Corners,
        holds: &impl Fn(f64) -> bool,
    ) -> Result<Held, Miss> {
        let [a, b, c] = t.at;
        let n = (b - a).cross(c - a);
        let g = middle(t.uv, t.pole);
        let ns = surface
            .normal(g, [Approach::Above; 2])
            .ok_or(Miss::new(Check::Unresolved))?
            .as_vec();
        let up = n.dot(ns);
        if up <= 0.0 {
            return Err(Miss::new(Check::Fold));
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
            return Err(Miss::over(Check::Edge, sqrt(longest), e));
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
                    return Err(Miss::over(Check::HalfTurn, span, PI));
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
                    return Err(Miss::over(Check::Turn, span, a));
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
                if slope == 0.0 || holds(at_mid) {
                    at_mid
                } else {
                    slanted(
                        meets(&at).fold(worst(mid), |b, theta| b.min(worst(theta))),
                        slant,
                    )
                }
            }
            Kind::Round {
                least, tube, apart, ..
            } => {
                if let Some(a) = self.angle_at(tube)
                    && longest > (a * least) * (a * least) * (1.0 + SLACK)
                    && let Some(turn) = [(0, 1), (1, 2), (2, 0)]
                        .into_iter()
                        .zip(sides)
                        .filter(|&((i, j), _)| !self.side_turns_within(t, i, j, a))
                        .map(|((i, j), length2)| {
                            let spatial = sqrt(length2) / least;
                            t.uv.get(i)
                                .zip(t.uv.get(j))
                                .and_then(|(&p, &q)| self.torus_turn(p, q))
                                .map_or(spatial, |turn| spatial.min(turn))
                        })
                        .reduce(f64::max)
                {
                    return Err(Miss::over(Check::Turn, turn, a));
                }
                // The bounds below are of the triangle through the surface's own points. The
                // mesh's differ at an edge by its gap ([`Corners::gap`]), added once by the
                // reader: its circle can be the smaller one.
                let r2 = match t.on {
                    None => enclosing_squared(sides, n.length_squared()),
                    Some([a, b, c]) => {
                        let sides = [b - a, c - b, a - c].map(Vec3::length_squared);
                        enclosing_squared(sides, (b - a).cross(c - a).length_squared())
                    }
                };
                if apart {
                    // A hole far under the chord lets a triangle reach far round it: one that
                    // faces the surface at its middle may face away from it at a corner.
                    if !faces_at_corners(surface, t, n) {
                        return Err(Miss::new(Check::Fold));
                    }
                    apart_sag(self, t.uv.into_iter().zip(t.pole), r2)
                        .ok_or(Miss::new(Check::Unresolved))?
                } else {
                    tube_sag(tube, r2).ok_or(Miss::new(Check::Unresolved))?
                }
            }
        };
        if holds(sag) {
            Ok(held(sag))
        } else {
            Err(Miss::over(Check::Chord, sag, self.chord))
        }
    }

    /// Whether the side from corner `i` to corner `j` of the triangle `c`, which failed, is to be
    /// cut rather than a point put inside: it breaks a bound of [`Rules::bound`] that every
    /// triangle on it is held to, read so that a third corner can only add to it (but for
    /// [`side_faces_away`], where another third corner might pass): longer than the edge length asked, or past the chord by its own sag
    /// (on a round surface over half its length, within a triangle's enclosing radius, and on a
    /// torus bounded apart over its own angle round the axis at the wider of its ends; on a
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
    /// ([`Rules::side_turns_within`], PF1697). On a ruled surface under a turning bound, so is
    /// a side spanning more angle than the bound at the wider of its corners' radii: a triangle
    /// on it spans at least that angle, at a widest radius at least that wide (PF3934, Z Chain
    /// Lower Mount's face 99, whose rim edge was sampled at the 3 degree bound in its own
    /// reading and the side at the corner read 1.5e-12 of the bound past it in the face's).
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
                // The turn as [`Rules::bound`] reads it, at the widest corner's radius.
                let widest = if self.floor > 0.0 { ra.max(rb) } else { 0.0 };
                if let Some(turn) = self.angle_at(widest)
                    && span > turn * (1.0 + SLACK)
                {
                    return true;
                }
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
            Kind::Round { tube, apart, .. } => {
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
                    && let Some(turn) = self.torus_side().and_then(|_| self.angle_at(tube))
                    && !self.side_turns_within(c, i, j, turn)
                {
                    return true;
                }
                // Nor where the triangle faces away from the surface at an end of the side, its
                // longest ([`side_faces_away`]).
                if apart && side_faces_away(surface, c, i, j) {
                    return true;
                }
                // Between the surface's own points, as the triangle's circle.
                let r2 =
                    c.on.and_then(|on| Some((*on.get(j)? - *on.get(i)?).length_squared()))
                        .unwrap_or(long)
                        / 4.0;
                if r2.is_nan() {
                    return false;
                }
                let sag = if apart {
                    apart_sag(self, [(a.0, a.2), (b.0, b.2)].into_iter(), r2)
                } else {
                    tube_sag(tube, r2)
                };
                let Some(sag) = sag else {
                    return true;
                };
                sag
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
/// across its chord. At a pole (PF6108): a side along an edge from the pole's vertex is asked
/// as any other, as where a round vanishes between its two rails (equal crossed bores, rounded:
/// the rail's chord from the point sags more than the face is wide beside it, so every
/// centroid lands ever nearer the chord, folded, till the rounds run out); a side along the
/// pole's line, or a triangle whose third corner is on the pole (its `uv` there names no point
/// of its own), is left to the rounds.
pub(crate) fn side_folds(surface: &Surface, c: &Corners, i: usize, j: usize) -> bool {
    let k = 3 - i - j;
    let (Some(&a), Some(&b), Some(&w)) = (c.at.get(i), c.at.get(j), c.uv.get(k)) else {
        return false;
    };
    if c.pole.get(k).copied().unwrap_or(true)
        || (c.pole.get(i).copied().unwrap_or(true) && c.pole.get(j).copied().unwrap_or(true))
    {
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

/// Whether the triangle `c` faces away from `surface` at an end of its side `i`-`j`, where that
/// is its longest: asked of a boundary side of a torus bounded apart, whose triangles must face
/// it at every corner ([`faces_at_corners`]). A boundary side far round a narrow hole may hold
/// the chord asked, but it crosses the hole, and the normals at its ends
/// stand far apart. Every point put inside lies nearer the side's middle in `uv`, off the chord
/// by the side's own bend: the triangle on the side only turns edge on to the surface, until a
/// centroid repeats. Halved, the side's ends turn half as far. Only the longest side, as in
/// [`side_folds`]: a triangle turned by a far corner takes a point first.
fn side_faces_away(surface: &Surface, c: &Corners, i: usize, j: usize) -> bool {
    let k = 3 - i - j;
    let (Some(&a), Some(&b), Some(&far)) = (c.at.get(i), c.at.get(j), c.at.get(k)) else {
        return false;
    };
    let side = (b - a).length_squared();
    if side < (far - a).length_squared() || side < (far - b).length_squared() {
        return false;
    }
    let [p, q, r] = c.at;
    let n = (q - p).cross(r - p);
    [i, j].into_iter().any(|e| {
        let (Some(&uv), Some(false)) = (c.uv.get(e), c.pole.get(e)) else {
            return false;
        };
        surface
            .normal(uv, [Approach::Above; 2])
            .is_some_and(|m| n.dot(m.as_vec()) <= 0.0)
    })
}

/// The longest an edge's segment may be on a ring torus face for the spec's turning bound
/// (PF1697), where the use's pcurve `curve` is a parallel (one `v`) or a meridian (one `u`),
/// both of which the torus's own seams and its cuts square to its axis are: along a parallel
/// at `psi` the normal turns `|cos psi|` per radian of `phi`, over `centre + tube cos psi` of
/// length, along a meridian one per radian, over `tube` of length ([`Rules::torus_turn`] of a
/// segment so long is at most the bound, its `dpsi` or its `dphi` zero). Along a parallel of a
/// torus bounded apart, no longer than leaves a triangle on it the tube's share of the chord
/// either ([`Rules::axis_sag`]). `None` on any other face or pcurve, or where neither binds: the
/// face's own need bounds the edge.
pub(crate) fn torus_line_length(surface: &Surface, spec: &TessSpec, curve: &Curve2) -> Option<f64> {
    let rules = Rules::of(surface, spec)?;
    let Kind::Round {
        centre, tube, v, ..
    } = rules.kind
    else {
        return None;
    };
    let turn = rules.torus_side().and_then(|_| rules.angle_at(tube));
    let sag = rules.axis_sag();
    if turn.is_none() && sag.is_none() {
        return None;
    }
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
        return turn.map(|a| a * tube);
    };
    let psi = v.angle(y);
    let c = cos(psi).abs();
    let circ = centre + tube * cos(psi);
    let turned = turn
        .filter(|_| c > 0.0)
        .map_or(f64::INFINITY, |a| a * circ / c);
    Some(sag.map_or(turned, |sag| turned.min(circ * ring_step(circ, sag))))
}

/// Whether a torus bends tighter round its axis, at its inner equator, than round its tube: its
/// sag is then bounded apart in the two directions ([`apart_sag`]).
pub(crate) fn tighter_round_axis(t: &scx_surface::Torus) -> bool {
    t.pole().is_some() || t.major().mm() - t.minor().mm() < t.minor().mm()
}

/// The widest angle a chord of a circle of radius `ring` spans within `sag` of it, at most half
/// a turn.
fn ring_step(ring: f64, sag: f64) -> f64 {
    let share = sag / (2.0 * ring);
    if share < 0.5 {
        4.0 * asin(sqrt(share))
    } else {
        PI
    }
}

/// Angular steps around a whole ring and across its tube (#657). The two seam circles
/// are shared by opposite sides of the chart. Their cuts give a grid with no hanging
/// nodes, even when a cell is many times longer than it is wide in space.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RingGrid {
    along: f64,
    across: f64,
}

impl RingGrid {
    /// On a trimmed ring, sample the long parallel in its own angular
    /// direction. Apply the full two-direction proof to every triangle,
    /// including triangles at the ends of the strip.
    pub(crate) fn strip(face: Face<'_>, spec: &TessSpec) -> Option<Self> {
        let Surface::Torus(t) = face.surface() else {
            return None;
        };
        let tube = t.minor().mm();
        let outer = t.major().mm() + tube;
        if outer < 9.0 * tube
            || spec.angle().is_some()
            || spec.edge_length().is_some()
            || spec.min_angle().is_some()
            || spec.size_field().is_some()
            || face.loops().len() != 1
        {
            return None;
        }
        let mut first_parallel = None;
        let mut closed = false;
        let mut count = 0;
        for u in face.uses() {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            match curve {
                Curve2::AngleLine(l) if l.rate() == 0.0 => {
                    if l.axis() == AngleAxis::U {
                        if !matches!(
                            u.edge().shape(),
                            EdgeShape::Curve {
                                curve: Curve::Circle(_),
                                ..
                            }
                        ) || first_parallel == Some(u.edge().id())
                        {
                            return None;
                        }
                        first_parallel = Some(u.edge().id());
                        closed |= u.edge().ends()[0] == u.edge().ends()[1];
                        count += 1;
                    }
                }
                Curve2::Line(l) if l.direction().x == 0.0 => {}
                Curve2::Nurbs(n)
                    if n.points()
                        .first()
                        .is_some_and(|x| n.points().iter().all(|p| p[0] == x[0])) => {}
                _ => return None,
            }
        }
        if count != 2 {
            return None;
        }
        // Split the chord budget evenly. At coarse chords the long
        // direction may otherwise leave the tube entirely. Keep its sag
        // within that of a 22.5-degree arc on the tube as well.
        let half = 0.5 * spec.chord().mm();
        let limit = half.min(tube * (1.0 - cos(PI / 16.0)));
        let along = ring_step(outer, limit).min(FRAC_PI_2);
        // Long, closed rows need two fewer bisections to repay checking
        // every stored corner and both angular spans. The least parallel
        // gives a conservative estimate. This only selects the lattice.
        if closed && (t.major().mm() - tube) * along < 4.0 * crate::edge::chord_side(tube, spec) {
            return None;
        }
        Some(Self {
            along,
            across: ring_step(tube, half).min(FRAC_PI_2),
        })
    }

    /// The steps of a complete ring at chord alone; `None` for any other face or ask, which
    /// keeps the lattice of equilateral triangles. Only where the outer radius is nine times
    /// the tube's or more (a circle's steps go with the root of its radius: three times as many
    /// round the axis as round the tube). Both ways are proved triangle by triangle, on either
    /// side of the nine: it says which grid is laid, never what a triangle may stand off.
    pub(crate) fn of(face: Face<'_>, spec: &TessSpec) -> Option<Self> {
        let Surface::Torus(t) = face.surface() else {
            return None;
        };
        let tube = t.minor().mm();
        let outer = t.major().mm() + tube;
        if outer < 9.0 * tube
            || spec.angle().is_some()
            || spec.edge_length().is_some()
            || spec.min_angle().is_some()
            || spec.size_field().is_some()
            || face.loops().len() != 1
        {
            return None;
        }
        let mut uses = face.uses();
        let mut seam = || {
            let u = uses.next()?;
            let edge = u.edge();
            let [a, b] = edge.ends();
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(line),
                ..
            } = u.geom()
            else {
                return None;
            };
            (a == b
                && line.rate() == 0.0
                && matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                ))
            .then_some((edge.id(), line.axis()))
        };
        let (a, b) = (seam()?, seam()?);
        if a.1 == b.1 || seam()? != a || seam()? != b || uses.next().is_some() {
            return None;
        }
        // The proved sampler halves a circle's quarters ([`crate::edge`]), so the step round
        // the axis is a quarter turn halved until the widest parallel sags two thirds of the
        // chord at most, whichever parallel the seam is. The tube has all that this leaves.
        // What a corner's rounding takes of the chord ([`Stored`]) is left out of both: about
        // six roundings a coordinate (the seam's own centre, the point on it) of its largest
        // size. That is an estimate, for the spacing; each corner is measured after.
        let o = t.frame().origin().to_vec();
        let far = Vec3::new(o.x.abs() + outer, o.y.abs() + outer, o.z.abs() + outer);
        let chord = spec.chord().mm();
        let chord = chord - (3.0 * f64::EPSILON * far.length()).min(0.5 * chord);
        let limit = ring_step(outer, chord * (2.0 / 3.0));
        let mut along = FRAC_PI_2;
        while along > limit {
            along *= 0.5;
        }
        let s = sin(0.25 * along);
        let left = chord - 2.0 * outer * s * s;
        Some(Self {
            along,
            across: ring_step(tube, left).min(FRAC_PI_2),
        })
    }

    /// The longest arc of a segment of the seam `curve`, by the direction its pcurve runs in.
    pub(crate) fn length(self, curve: &Curve, trim: &UseGeom) -> Option<f64> {
        let Curve::Circle(c) = curve else { return None };
        let UseGeom::Pcurve {
            curve: Curve2::AngleLine(line),
            ..
        } = trim
        else {
            return None;
        };
        let step = match line.axis() {
            AngleAxis::U => self.along,
            AngleAxis::V => self.across,
        };
        // A step of exactly a halved quarter must not round to one segment more, which the
        // sampler would double: a billionth of room, no segment longer by it (they are whole
        // parts of a turn), and every triangle is checked after.
        Some(c.radius().mm() * step * (1.0 + 1e-9))
    }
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

/// Why the bound rejected a triangle. Only the diagnostic path needs the numbers.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Miss {
    pub(crate) check: Check,
    pub(crate) reading: Option<(f64, f64)>,
}

impl Miss {
    pub(crate) const fn new(check: Check) -> Self {
        Self {
            check,
            reading: None,
        }
    }

    pub(crate) fn over(check: Check, bound: f64, limit: f64) -> Self {
        if bound.is_finite()
            && limit.is_finite()
            && limit > 0.0
            && (bound > limit || (check == Check::HalfTurn && bound == limit))
        {
            Self {
                check,
                reading: Some((bound, limit)),
            }
        } else {
            Self::new(Check::Unresolved)
        }
    }

    /// The bound over its limit. Where the surface gives no bound the miss may be any size, and
    /// no point added mends it, so it comes first; the other failures without a number last.
    fn rank(self) -> f64 {
        match (self.reading, self.check) {
            (Some((bound, limit)), _) => bound / limit,
            (None, Check::Unresolved) => f64::INFINITY,
            (None, _) => 0.0,
        }
    }

    pub(crate) fn field((length, limit): (f64, f64)) -> Self {
        Self::over(Check::SizeField, length, limit)
    }
}

/// Read only the triangles that failed the last pass. In particular, a
/// successful triangle's reported sag can include a boundary gap and is
/// neither the failed test nor its residual. Keep the original uv corners.
#[cold]
fn refinement_error(
    id: FaceId,
    s: &Points,
    reader: &Reader<'_>,
    failed: &[[u32; 3]],
    bound: &dyn Fn(&Corners) -> Result<Held, Miss>,
    shared: bool,
) -> TessError {
    let face = face_index(id);
    let mut boundary = None;
    let worst = failed
        .iter()
        .filter_map(|&t| {
            if shared
                && !sides(t).into_iter().any(|[a, b]| {
                    let point = |k: u32| s.at.get(k as usize).copied();
                    point(a)
                        .zip(point(b))
                        .is_some_and(|(p, q)| s.apart.contains(&side_key(p, q)))
                })
            {
                return None;
            }
            let (c, gap) = reader.corners_of(s, t, &mut boundary)?;
            let miss = if shared {
                Miss::new(Check::SharedSide)
            } else if gap.is_none() {
                Miss::new(Check::Unresolved)
            } else {
                // A held bound on a rejected triangle means along_ruling rejected it.
                bound(&c).err().unwrap_or(Miss::new(Check::Ruling))
            };
            let mut key = t;
            key.sort_unstable();
            Some((miss, key, c.uv))
        })
        .max_by(|(a, ka, _), (b, kb, _)| a.rank().total_cmp(&b.rank()).then_with(|| kb.cmp(ka)));
    let Some((miss, _, uv)) = worst else {
        return TessError::Defect(TessDefect::Triangulation { face });
    };
    TessError::Defect(TessDefect::Refinement {
        face,
        cell: RefinementCell {
            uv: uv.map(|p| [p.x, p.y]),
            check: miss.check,
            reading: miss.reading,
        },
    })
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
    /// A whole thin ring's stored corners, read with every triangle's bound ([`Stored`]).
    pub(crate) stored: Option<&'a Stored<'a>>,
}

/// A whole thin ring ([`RingGrid`]) and how far its mesh's corners, as stored, lie from it.
/// [`apart_sag`] bounds the triangle through the ring's own points at the corners' angles. The
/// mesh's corners are those points rounded (the evaluation, the frame, and above all the
/// addition of the origin: 1.5e-8 a coordinate at 2^27), a boundary corner its edge's point. By
/// the weights of a point of the triangle, the mesh's triangle lies within the farthest corner's
/// distance of the ideal one, so the two are added, and the sum is held to the chord asked.
pub(crate) struct Stored<'a> {
    rules: &'a Rules,
    torus: &'a scx_surface::Torus,
}

impl Stored<'_> {
    /// The farthest one of `at` lies from the ring's point at its `uv`, at most. NaN where one
    /// is not finite: no test against a chord then holds.
    fn off<'c>(&self, corners: impl Iterator<Item = (&'c Point2, &'c Point3)>) -> f64 {
        let Kind::Round { v, .. } = self.rules.kind else {
            return f64::NAN;
        };
        let frame = self.torus.frame();
        let (major, tube) = (self.torus.major().mm(), self.torus.minor().mm());
        // The torus's own axis: the frame's z or, on a mirrored ring, its opposite.
        let up = tube * self.torus.sense().sign();
        let o = frame.origin();
        // A corner's angles are the doubles the bound reads, so only this arithmetic is left:
        // at most 10 roundings a term, 15 epsilon of the outer radius over the three
        // coordinates, and axes within 8 epsilon of unit and of square (`AXIS_TOLERANCE`).
        let own = 32.0 * f64::EPSILON * (major + tube);
        let mut most = 0.0_f64;
        for (uv, p) in corners {
            let (phi, psi) = (self.rules.u.angle(uv.x), v.angle(uv.y));
            let d = major + tube * cos(psi);
            let q = frame.dir_to_world(Vec3::new(d * cos(phi), d * sin(phi), up * sin(psi)));
            // The origin is taken off without rounding, so the size of the coordinates does not
            // come in again.
            let part = |p: f64, o: f64, q: f64| {
                let (s, e) = two_sum(p, -o);
                (s - q) + e
            };
            let apart = Vec3::new(
                part(p.x, o.x, q.x),
                part(p.y, o.y, q.y),
                part(p.z, o.z, q.z),
            );
            let off = apart.length() + own;
            if off.is_nan() {
                return off;
            }
            most = most.max(off);
        }
        most
    }

    /// The whole bound of a triangle or side of sag `sag` whose corners are `off` the ring's:
    /// the two added, with the rounding of the sum and of the sag's few products.
    fn whole(sag: f64, off: f64) -> f64 {
        (sag + off) * (1.0 + 16.0 * f64::EPSILON)
    }

    /// Whether the side `i`-`j` of `c` passes the chord by itself, its ends as stored. A
    /// triangle on it has at least its sag and its ends.
    fn side_fails(&self, c: &Corners, i: usize, j: usize) -> bool {
        let at = |k: usize| Some((c.uv.get(k)?, c.at.get(k)?, *c.pole.get(k)?));
        let (Some(a), Some(b)) = (at(i), at(j)) else {
            return false;
        };
        let ends = [(*a.0, a.2), (*b.0, b.2)].into_iter();
        apart_sag(self.rules, ends, 0.0).is_none_or(|sag| {
            let off = self.off([(a.0, a.1), (b.0, b.1)].into_iter());
            Self::whole(sag, off) > self.rules.chord
        })
    }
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
        let (c, mut gap) = self.corners_of(s, t, boundary)?;
        if let Some(stored) = self.stored {
            // The surface's points are rounded too: each corner's whole distance from the ring
            // takes the place of a boundary corner's from the surface's point.
            gap = gap.map(|_| stored.off(c.uv.iter().zip(&c.at)));
        }
        let holds = |h: Held| {
            self.stored
                .is_none_or(|stored| h.sag <= stored.rules.chord)
                .then_some(h)
        };
        // A triangle whose sides are all within the resolution is a point to the body: it
        // lies within its longest side of its corners, which are within their gap of the
        // surface, and its normal says nothing (slivers where edges meet closer than the zone).
        let [a, b, cc] = c.at;
        let longest = (b - a)
            .length()
            .max((cc - b).length())
            .max((a - cc).length());
        if longest <= self.zone
            && let Some(gap) = gap
            && let Some(h) = holds(Held {
                sag: longest + gap,
                leans: false,
            })
        {
            return Some(Read::Holds(h));
        }
        // With no point of the surface at a corner nothing bounds the triangle's distance.
        let read = gap.and_then(|gap| {
            let h = (self.bound)(&c)?;
            let sag = if self.stored.is_some() {
                Stored::whole(h.sag, gap)
            } else {
                h.sag + gap
            };
            holds(Held { sag, ..h })
        });
        match read {
            Some(h) if !along_ruling(&c, longest, self.size, self.surface) => Some(Read::Holds(h)),
            _ => {
                // A boundary side that fails alone holds the triangle out whatever is put
                // inside: it is cut instead of a point added.
                // Not where two corners are one point, a seam's two copies joined across the
                // face: the triangle has no area, so any side of it seems to fold, and the
                // halves of one cut are joined so again, without end. A point inside parts
                // them (PF11286).
                let [p0, p1, p2] = c.pole;
                let joined = [(a, b, p0 && p1), (b, cc, p1 && p2), (cc, a, p2 && p0)]
                    .into_iter()
                    .any(|(x, y, pole)| x == y && !pole);
                let on = boundary.get_or_insert_with(|| boundary_sides(s));
                let mut cuts = Vec::new();
                for (i, j, p, q) in [(0, 1, t0, t1), (1, 2, t1, t2), (2, 0, t2, t0)] {
                    if !joined
                        && on.binary_search(&[p.min(q), p.max(q)]).is_ok()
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

    /// Triangle `t`'s corners as its bound reads them (their boundary sides marked, the
    /// surface's points at the boundary corners), and the farthest a boundary corner's edge
    /// point lies off the surface where the bound does not read it itself, `None` where a
    /// proved bound has no finite point of the surface at a corner. `None` for an index out of
    /// range.
    fn corners_of(
        &self,
        s: &Points,
        t: [u32; 3],
        boundary: &mut Option<Vec<[u32; 2]>>,
    ) -> Option<(Corners, Option<f64>)> {
        let [t0, t1, t2] = t;
        let mut c = corners(s, t)?;
        // A short collapsed trim can repeat a mesh index even when
        // the support has no pole. Keep pole_pair for zero-area topology;
        // every distinct corner still contributes to the geometric bound.
        if c.pole.contains(&true) && regular_round(self.surface) {
            c.pole = [false; 3];
        }
        if self.rims {
            let on = boundary.get_or_insert_with(|| boundary_sides(s));
            // Boundary pairs are sorted with the smaller index first.
            // Lattice points usually follow the entire wire. A triangle
            // past the last possible first endpoint has no boundary side.
            if let Some(&[last, _]) = on.last()
                && t0.min(t1).min(t2) <= last
            {
                for (r, (p, q)) in c.rim.iter_mut().zip([(t0, t1), (t1, t2), (t2, t0)]) {
                    let key = [p.min(q), p.max(q)];
                    // A ring laid in contour order usually has its side
                    // starting at k in sorted slot k+1. A local lookup
                    // may also prove a miss between two adjacent keys.
                    // On any other layout use the ordinary binary search.
                    let hint = (key[0] as usize).saturating_add(1);
                    *r = if let Some([a, b]) = on.get(hint..).and_then(|v| v.first_chunk::<2>())
                        && a <= &key
                        && &key <= b
                    {
                        *a == key || *b == key
                    } else {
                        on.binary_search(&key).is_ok()
                    };
                }
            }
        }
        // A boundary point has its mesh index from the start; an inner one is the surface's
        // point at its `uv` ([`Points::mesh`]).
        let held = t.map(|k| s.mesh.get(k as usize).copied().flatten().is_some());
        let mut known = true;
        if held.iter().any(|&h| h) {
            let mut at = c.at;
            for ((p, k), h) in at.iter_mut().zip(t).zip(held) {
                if h {
                    match s.surface_point(k as usize, self.surface) {
                        Some(q) => *p = q,
                        None => known = false,
                    }
                }
            }
            c.on = Some(at);
        }
        // A sampled bound reads the bend from the surface's points and shows the edge points'
        // gaps itself ([`crate::sampled::sag`]); a proved one bounds the surface's distance
        // from the triangle through the surface's points, so the mesh, whose boundary corners
        // are the edge points, lies within that bound plus the farthest corner's gap (PF4016):
        // the most the shown mesh is off the surface, as under the sampled bound.
        let gap = if self.rims {
            Some(0.0)
        } else {
            known.then(|| c.gap())
        };
        Some((c, gap))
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

/// How far apart two pcurves may read one point of a cylinder, as a share of the lengths they
/// are read at ([`Near`]): 32 units of roundoff, as [`paired_rims`] reads two rims' pcurves at
/// the seam.
const WELD_NOISE: f64 = 32.0 * f64::EPSILON;

/// When two readings of one mesh index are one place of the face's chart though their last bits
/// differ ([`Points::weld`]). One index says one point in space, not one place in `uv`: a cut's
/// two sides and a pole's line share theirs. A cylinder's chart gives each point once a turn, a
/// length as `v` is, so its readings are told apart by their distance on the chart. A net's
/// parameters are no lengths and it need not state a period, so there the surface is enclosed
/// over the box between two readings: all of it within the zone, the two are one place, where the
/// box between a cut's two sides holds the whole turn (row `PF6060`). Any other surface joins
/// equal readings only.
#[derive(Clone, Copy)]
enum Near<'a> {
    Cylinder {
        /// A turn of `u`, a length as `v` is.
        turn: f64,
        /// The resolution's zone.
        zone: f64,
    },
    Net {
        net: &'a Surface,
        /// How long its knots run along `u` and `v`.
        spans: [f64; 2],
        zone: f64,
    },
}

impl<'a> Near<'a> {
    fn of(surface: &'a Surface, zone: f64) -> Option<Self> {
        if !zone.is_finite() || zone <= 0.0 {
            return None;
        }
        match surface {
            Surface::Cylinder(_) => {
                let turn = surface.domain().u.period()?;
                (turn > 0.0 && WELD_NOISE * turn <= zone).then_some(Self::Cylinder { turn, zone })
            }
            Surface::Nurbs(n) => {
                let spans = [ParamAxis::U, ParamAxis::V].map(|a| {
                    let (lo, hi) = n.knot_vector(a).ends();
                    hi - lo
                });
                Some(Self::Net {
                    net: surface,
                    spans,
                    zone,
                })
            }
            _ => None,
        }
    }

    /// Whether `p` and `q`, readings of one mesh index, are one place. On a cylinder: in `u` they may differ by
    /// the rounding of one turn, whatever turn they are on, so readings on two turns (a seam's)
    /// never join, wherever the chart starts; in `v`, which does not repeat, by the rounding of
    /// their own heights. Readings whose rounding passes the resolution's zone, or is not
    /// finite, join only when equal. On a net: along each direction they may differ by the
    /// rounding of its knots' length or of their own size, and the surface over the box between
    /// them is proved within the zone.
    // perf: a net's box is enclosed only for two readings of one vertex a rounding apart.
    fn joins(self, p: Point2, q: Point2) -> bool {
        match self {
            Self::Cylinder { turn, zone } => {
                let rise = WELD_NOISE * p.y.abs().max(q.y.abs()).max(turn);
                rise <= zone && (p.x - q.x).abs() <= WELD_NOISE * turn && (p.y - q.y).abs() <= rise
            }
            Self::Net { net, spans, zone } => {
                let near = |a: f64, b: f64, span: f64| {
                    (a - b).abs() <= WELD_NOISE * a.abs().max(b.abs()).max(span)
                };
                near(p.x, q.x, spans[0])
                    && near(p.y, q.y, spans[1])
                    && Extent2d::from_bounds(p.x.min(q.x), p.y.min(q.y), p.x.max(q.x), p.y.max(q.y))
                        .and_then(|b| net.box_over(b))
                        .is_some_and(|b| (b.max() - b.min()).length() <= zone)
            }
        }
    }
}

/// The most times [`refine`] mends a face's folds before it gives up.
const UNFOLDS: usize = 16;

/// Whether a triangle of normal `n` faces with `surface` at every corner off a pole.
fn faces_at_corners(surface: &Surface, t: &Corners, n: Vec3) -> bool {
    t.uv.iter().zip(t.pole).all(|(uv, on)| {
        on || surface
            .normal(*uv, [Approach::Above; 2])
            .is_some_and(|m| n.dot(m.as_vec()) > 0.0)
    })
}

/// The most a triangle whose smallest enclosing circle has the squared radius `r2` stands off a
/// surface of least radius of curvature `rho`; `None` where the circle is as wide as the ball.
fn tube_sag(rho: f64, r2: f64) -> Option<f64> {
    (r2 < rho * rho).then(|| r2 / (rho + sqrt(rho * rho - r2)))
}

/// The bound on the distance from a torus of a triangle with the corners `at` (each its `uv` and
/// whether it is a pole) within a circle of squared radius `r2`, or of a side with those ends;
/// `None` when it has none. For a torus whose least radius, at the inner equator, is not the
/// tube's: a triangle along the tube there is no less flat for a narrow hole.
///
/// Why it is a bound: turn each corner about the axis into the meridian half plane at the middle
/// of the corners' angle span. The triangle's point at weights `w` keeps its height and comes
/// `sum w_i d_i - |sum w_i b_i|` nearer the axis than the turned triangle's (`d_i` a corner's
/// distance from the axis, `b_i` its offset), at most `2 d sin²(span / 4)` with `d` the largest
/// `d_i` (the cone's bound, by the same argument). The turned corners are no farther apart than
/// the corners, so a circle of the same radius encloses them (Kirszbraun), and they lie on the
/// tube's circle: the turned point is within [`tube_sag`] of it. Nothing here asks how wide the
/// torus's hole is. A corner on the pole is on the axis and has no angle.
///
/// On a whole thin ring ([`RingGrid`]) that circle is far wider than the tube, as the triangle is
/// long round the axis. There the turned corners are read on the tube's circle itself: they lie
/// on one arc of less than half a turn, so their hull lies between the arc and its chord, no
/// farther from the arc than its sag, `2 tube sin²(arc / 4)`.
fn apart_sag(rules: &Rules, at: impl Iterator<Item = (Point2, bool)>, r2: f64) -> Option<f64> {
    let Kind::Round {
        centre, tube, v, ..
    } = rules.kind
    else {
        return None;
    };
    let mut ring = 0.0_f64;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut bottom, mut top) = (f64::INFINITY, f64::NEG_INFINITY);
    for (uv, on) in at {
        if on {
            continue;
        }
        let psi = v.angle(uv.y);
        ring = ring.max((centre + tube * cos(psi)).abs());
        bottom = bottom.min(psi);
        top = top.max(psi);
        let phi = rules.u.angle(uv.x);
        lo = lo.min(phi);
        hi = hi.max(phi);
    }
    let span = if lo <= hi { hi - lo } else { 0.0 };
    if span.is_nan() || span >= PI {
        return None;
    }
    let s = sin(0.25 * span);
    let across = if rules.ring_grid {
        let span = top - bottom;
        if !(0.0..PI).contains(&span) {
            return None;
        }
        let t = sin(0.25 * span);
        2.0 * tube * t * t
    } else {
        tube_sag(tube, r2)?
    };
    Some(across + 2.0 * ring * s * s)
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

/// The Bernstein radii of a varying circular cross section, in spine order.
fn round_radii(surface: &Surface) -> Option<&[f64]> {
    use scx_surface::blend::{LawRound, Measure, Section, Size};
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let scx_surface::Definition::Blend(b) = p.definition() else {
        return None;
    };
    let blend = b.base().blend();
    let Size::Law(law) = blend.size() else {
        return None;
    };
    (blend.section() == Section::Circle
        && law.measure() == Measure::Radius
        && law.round() == LawRound::CrossSection
        && law.varies())
    .then(|| law.values())
}

/// Only a positive section has an end arc on which to keep the interior samples.
pub(crate) fn positive_round(surface: &Surface) -> bool {
    round_radii(surface).is_some_and(|r| r.iter().all(|&v| v > 0.0))
}

/// A circular section closing quadratically at one end. The other two Bernstein
/// coefficients must be positive, so there is no second zero inside the span.
pub(crate) fn flat_tip(surface: &Surface) -> bool {
    matches!(round_radii(surface), Some([0.0, 0.0, p, q] | [p, q, 0.0, 0.0]) if *p > 0.0 && *q > 0.0)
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

fn regular_round(surface: &Surface) -> bool {
    matches!(surface, Surface::Cylinder(_))
        || matches!(surface, Surface::Torus(t) if t.pole().is_none())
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
    if let Some(net) = surface.exact_net() {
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
    let collapse = net.collapse(
        net.on_range(uv.to_array(), [off.x - uv.x, off.y - uv.y]),
        reach,
    )?;
    let foot = if collapse.along(ParamAxis::U) {
        Point2::new(off.x, uv.y)
    } else if collapse.along(ParamAxis::V) {
        Point2::new(uv.x, off.y)
    } else {
        uv
    };
    let dir = [off.x - foot.x, off.y - foot.y];
    let n = net.pole_normal(net.on_range(foot.to_array(), dir), dir, reach)?;
    let [x, y, z] = n.normal;
    Ok((Vec3::new(x, y, z), foot, n.order))
}

/// A corner can lose a partial without an entire edge collapsing.
/// Evaluate the directional limit at the corner itself. This choice
/// depends on the triangle and cannot be cached by corner alone.
fn corner_limit(surface: &Surface, uv: Point2, g: Point2) -> Option<Vec3> {
    let net = surface.exact_net()?;
    let dir = [g.x - uv.x, g.y - uv.y];
    let n = net.pole_normal(uv.to_array(), dir, 0.).ok()?;
    let [x, y, z] = n.normal;
    Some(Vec3::new(x, y, z))
}

// A rounded derivative of a homogeneous point can have an
// unreliable direction while still exceeding the normalisation floor.
// A poor condition here requests an interval limit for shading. Neither
// topology nor the orientation and refinement checks read this branch.
fn ill_conditioned_corner(surface: &Surface, uv: Point2, g: Point2) -> bool {
    let Surface::Nurbs(net) = surface else {
        return false;
    };
    let d = net.domain();
    if (uv.x != d.x_min() && uv.x != d.x_max()) || (uv.y != d.y_min() && uv.y != d.y_max()) {
        return false;
    }
    ill_conditioned_jet(surface, uv, g)
}

// A trimmed side can also end at an interpolating interior knot.
fn ill_conditioned_jet(surface: &Surface, uv: Point2, g: Point2) -> bool {
    let Surface::Nurbs(net) = surface else {
        return false;
    };
    let d = net.domain();
    let sign = |x, y| {
        if x < y {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let j = surface.jet::<1>(uv, [sign(uv.x, g.x), sign(uv.y, g.y)]);
    let (Some(a), Some(b)) = (j.get(1, 0), j.get(0, 1)) else {
        return true;
    };
    let a = a * (d.x_max() - d.x_min());
    let b = b * (d.y_max() - d.y_min());
    let speed = a.length_squared().max(b.length_squared());
    let scale = speed.max(j.point().length_squared());
    a.cross(b).length_squared() <= f64::EPSILON * speed * scale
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

/// The point meant to split a triangle of `chart`: its [`centroid`], where the frame has it
/// inside the triangle too; else the frame's own. A side across a line of a [`Warp`] is not
/// straight in `uv`, and a point put in outside its triangle leaves it to ask for that point again
/// ([`turn_right`]).
///
/// The frame's own is not looked at again: in a triangle as flat as rounding no point between its
/// sides may exist, and [`turn_right`] may have joined the triangles otherwise than the
/// triangulation the point goes into. A point that then repeats one, or splits nothing, is
/// refused as before, by [`Placed`] and by the rounds a face has.
fn centroid_in(chart: &Chart, uv: [Point2; 3]) -> Point2 {
    let g = centroid(uv);
    if matches!(chart, Chart::Scaled(..)) {
        return g;
    }
    let [a, b, c] = uv.map(|p| chart.xy(p));
    let at = chart.xy(g);
    if [[a, b, at], [b, c, at], [c, a, at]]
        .into_iter()
        .all(turns_left)
    {
        g
    } else {
        chart.uv(centroid([a, b, c]))
    }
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
    /// The surface's own points at the corners' `uv` where some corner is a boundary point,
    /// which sits where its edge puts it (`at`), within the edge's gap of the surface, not on
    /// it ([`Points::surface_point`]); the other corners' `at`. `None` where every corner is its
    /// `at`.
    pub(crate) on: Option<[Point3; 3]>,
}

impl Corners {
    /// The farthest a corner lies from the surface's point there: by it at most the triangle's
    /// points move off those, at the same weights, of the triangle through the surface's.
    fn gap(&self) -> f64 {
        self.on.map_or(0.0, |on| {
            let apart = self.at.iter().zip(on).map(|(a, o)| a.distance(o));
            apart.fold(0.0, f64::max)
        })
    }
}

/// Whether every side of `c` inside the face (not on its boundary, [`Corners::rim`]) is no
/// longer than the pin's shortest split, a thousandth of `chord` (`mesher::sag::refine`'s
/// `shortest = tol * 1e-3`: "a surface whose parameters bend sharply is not chased to the
/// last bit").
fn inner_sides_short(c: &Corners, chord: f64) -> bool {
    let shortest = chord * crate::sampled::SHORTEST;
    let [a, b, d] = c.at;
    [(a, b), (b, d), (d, a)]
        .into_iter()
        .zip(c.rim)
        .all(|((p, q), rim)| rim || (q - p).length() <= shortest)
}

/// The longest side of `c` inside the face (not on its boundary, [`Corners::rim`]), by its
/// corner `i` (the side from `i` to `i + 1`); `None` where every side is on the boundary or a
/// corner is a pole. Under the cap a failing triangle has that side's middle, not its centroid,
/// as the pin's `mesher::sag::refine` splits a side inside the face (Rivara's longest side): a
/// centroid keeps every side, and a lattice too coarse across its bend (a round's, its long
/// sides across it) keeps its long sides failing, a centroid each round to the cap (PF4476).
/// Only where the face's sides are not split in place ([`split_sides`]: a face with a pole or
/// one shaped).
fn longest_inner(c: &Corners) -> Option<usize> {
    if c.pole.iter().any(|&p| p) {
        return None;
    }
    let [a, b, d] = c.at;
    [(a, b), (b, d), (d, a)]
        .into_iter()
        .zip(c.rim)
        .enumerate()
        .filter(|(_, (_, rim))| !rim)
        .map(|(i, ((p, q), _))| (i, (q - p).length()))
        .max_by(|x, y| x.1.total_cmp(&y.1))
        .map(|(i, _)| i)
}

/// A side, its lower mesh index first, of a triangle that [`leans`] at its middle or at a corner,
/// with the triangle's normal (of any length) in the mesh.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Beside {
    pub(crate) side: [u32; 2],
    pub(crate) normal: Vec3,
    pub(crate) face: FaceId,
    /// Whether the triangle runs the side from its lower index to its higher in the mesh (its
    /// corners as the mesh holds them, turned over on a flipped face).
    pub(crate) up: bool,
    /// The face's own surface normal (unit, outward as `normal`) at the triangle's middle in
    /// `uv`; `None` where it does not evaluate. A neighbour that folds against it folds against
    /// the surface itself there, not only against the triangle (`face::folded`).
    pub(crate) surface: Option<Vec3>,
}

/// A boundary segment asked to be cut: its edge's points as mesh indices `from, to`, cut at the
/// fraction `at` of its parameters from `from`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Split {
    pub(crate) ends: [u32; 2],
    pub(crate) at: f64,
}

/// A single chart, with a bounded prefix of its insertion rounds. The
/// triangulation only depends on the ordered chart inputs. The surface,
/// boundary samples, sag decisions and emitted triangles stay face-local.
#[derive(Default)]
struct Seed {
    xy: Vec<Point2>,
    segments: Vec<[u32; 2]>,
    lenient: Lenient,
    rounds: Vec<Stage>,
}

struct Stage {
    work: u64,
    added: Vec<Point2>,
    cdt: Arc<Triangulation>,
    triangles: Option<Vec<[u32; 3]>>,
}

impl Seed {
    fn remember(&mut self, cdt: &Arc<Triangulation>, added: &[Point2], work: u64) {
        self.rounds.push(Stage {
            work,
            added: added.to_vec(),
            cdt: Arc::clone(cdt),
            triangles: None,
        });
    }
}

// A bound can compare several sags with the chord before it returns.
// The shared bound callback is read synchronously by the refinement walk.
pub(crate) struct Comparisons {
    passed: AtomicU64,
    failed: AtomicU64,
}

impl Comparisons {
    pub(crate) fn new() -> Self {
        Self {
            passed: AtomicU64::new(0),
            failed: AtomicU64::new(f64::INFINITY.to_bits()),
        }
    }

    fn reset(&self) {
        self.passed.store(0, Ordering::Relaxed);
        self.failed
            .store(f64::INFINITY.to_bits(), Ordering::Relaxed);
    }

    fn limits(&self) -> crate::sampled::Limits {
        crate::sampled::Limits {
            passed: f64::from_bits(self.passed.load(Ordering::Relaxed)),
            failed: f64::from_bits(self.failed.load(Ordering::Relaxed)),
        }
    }

    pub(crate) fn include(&self, sag: f64, held: bool) {
        if held && sag.to_bits() > self.passed.load(Ordering::Relaxed) {
            self.passed.store(sag.to_bits(), Ordering::Relaxed);
        } else if !held && sag.to_bits() < self.failed.load(Ordering::Relaxed) {
            self.failed.store(sag.to_bits(), Ordering::Relaxed);
        }
    }
}

/// With an unchanged boundary, these are the remaining decisions of
/// a structured display. Record both accepted and rejected refinements.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Structured {
    lo: Point2,
    hi: Point2,
    rho: f64,
    chart: (f64, f64),
    spacing: crate::sampled::Spacing,
    tests: crate::sampled::Limits,
}

impl Structured {
    pub(crate) fn accepts(&self, surface: &Surface, spec: &TessSpec, most: f64) -> bool {
        let Some(rules) = Rules::of(surface, spec) else {
            return false;
        };
        let rules = rules.with_most(most);
        let Some(step) = rules.spacing([self.lo.y, self.hi.y]) else {
            return false;
        };
        self.spacing.accepts(step)
            && self.spacing.accepts_chord(rules.chord)
            && self.tests.accepts(rules.chord * (1.0 + SLACK))
            && scale(&rules, self.lo, self.hi).is_some_and(|chart| {
                display_scale(&rules, chart, self.rho, Some(self.spacing)) == self.chart
            })
    }
}

fn display_scale(
    rules: &Rules,
    chart: (f64, f64),
    rho: f64,
    spacing: Option<crate::sampled::Spacing>,
) -> (f64, f64) {
    if let Kind::Ruled { slope: 0.0, .. } = rules.kind
        && let Some(spacing) = spacing
    {
        // Use the step of a whole number of columns around the cylinder.
        // The chord still governs every cut and triangle test. A tiny
        // change within one column count must not continuously shear the
        // chart and flip diagonals of otherwise identical rectangles.
        let columns = (TAU / rules.ruled_step(rho)).ceil();
        let step = (TAU / columns) * rho;
        let ratio = (SIDE * spacing.longest() / step).max(1.0);
        (chart.0, 1.0 / ratio)
    } else {
        chart
    }
}

/// How many times as far round a torus face may be at its widest as at its box's centre, where
/// [`scale`] makes its chart isometric, for the chart to stay one scale ([`chart_of`]): twice,
/// measured. Elbows of tube 10 about 20 to 36 were all meshed on one scale up to there, and to
/// 2.5; past it they take up to three times the triangles, then are refused.
const SQUEEZED: f64 = 2.0;

/// The lines a torus's chart is mapped through ([`chart_of`]). Between two of them the chart is
/// linear, so more only follow the tube closer; a triangulation's points are held to the chord
/// in space whatever their number.
const TUBE_LINES: u32 = 32;

/// The chart a face is triangulated in: its `uv` by the one `scale`, or, on a torus much wider
/// at its outside than at its box's centre ([`SQUEEZED`]), its `v` mapped so that everywhere
/// along the tube a step of the lattice across is as long there as a step along
/// ([`RoundRows::step`]): about isometric in space, or, under a turning bound, in the turn of
/// the normal. `u` keeps its scale.
///
/// One scale shows points along the outside of a tight elbow several times nearer each other
/// than they stand in space, against their distance across. A point put into a triangle there
/// is joined to its neighbours along the bend, in triangles too long for the chord, and each
/// round's centroids ran such fronts across the lattice: 32 rounds and `Defect(Refinement)`
/// (PF7259, a bend of radius 50 on a tube of 31 at chord 0.05). The other way round, the centre
/// at the outside, the lattice's own steps are held to the chart ([`WIDE`]).
///
/// A display face held by its sag keeps the one scale: its triangles are split in place, with no
/// point put into the triangulation, and mapped so some coarse rings with a hole as wide as their
/// tube, less a rod, came out folded.
fn chart_of(rules: &Rules, lo: Point2, hi: Point2, (su, sv): (f64, f64)) -> Chart {
    let scaled = Chart::Scaled(su, sv);
    let (
        Kind::Round {
            centre,
            tube,
            v,
            pinch: false,
            ..
        },
        Some(rows),
    ) = (rules.kind, rules.round_rows())
    else {
        return scaled;
    };
    let middle = centre + tube * cos(v.angle(0.5 * (lo.y + hi.y)));
    if rules.reads_sag() || centre <= 0.0 || widest(rules, (lo.y, hi.y)) <= SQUEEZED * middle {
        return scaled;
    }
    // The lattice's steps, as [`lattice`] lays them: across the tube one angle everywhere.
    let across = rows.across();
    let per_u = su * (hi.x - lo.x) / (rules.u.angle(hi.x) - rules.u.angle(lo.x));
    let step = (hi.y - lo.y) / f64::from(TUBE_LINES);
    let mut at: Vec<f64> = (0..TUBE_LINES)
        .map(|i| lo.y + step * f64::from(i))
        .collect();
    at.push(hi.y);
    let lengths: Vec<f64> = at
        .windows(2)
        .filter_map(|w| match *w {
            [a, b] => {
                let psi = v.angle(0.5 * (a + b));
                let along = rows.step(psi);
                Some(per_u * along * (v.angle(b) - v.angle(a)) / across)
            }
            _ => None,
        })
        .collect();
    let along = Warp::of(vec![lo.x, hi.x], &[(hi.x - lo.x) * su], su);
    match (along, Warp::of(at, &lengths, sv)) {
        (Some(u), Some(v)) => Chart::Warped(Box::new([u, v])),
        _ => scaled,
    }
}

/// A display's partial triangulation cache, independent of surface kind.
/// The inputs here are the actual chart points, after scaling and warping.
#[derive(Default)]
pub(crate) struct Interior {
    division: Option<Arc<Division>>,
    pub(crate) samples: usize,
    indices: Vec<u16>,
    pub(crate) previous: Option<Arc<Checks>>,
    pub(crate) checks: Option<Arc<Checks>>,
    pub(crate) allowance: usize,
    pub(crate) prior: Option<Arc<crate::cdt::InsertionCache>>,
    pub(crate) made: Option<Arc<crate::cdt::InsertionCache>>,
}

impl Interior {
    pub(crate) fn initial_flat(
        &mut self,
        xy: &[Point2],
        segments: &[[u32; 2]],
        lenient: Lenient,
        budget: &mut Budget,
    ) -> Result<Triangulation, CdtError> {
        // perf: the cached build gives the triangulation `Triangulation::new` gives, bit
        // for bit. Small repeated patches have their own single-seed shortcut.
        if !(513..=self.allowance).contains(&xy.len()) || lenient == Lenient::Yes {
            return Triangulation::new(xy, segments, lenient, budget);
        }
        let mut data = self.prior.take().unwrap_or_default();
        let built =
            Triangulation::new_cached(xy, segments, lenient, budget, Arc::make_mut(&mut data))?;
        self.made = Some(data);
        Ok(built)
    }
}

/// One face's points, kept from face to face.
#[derive(Default)]
pub(crate) struct Points {
    /// Local to a single display request, never stored in a part.
    pub(crate) walk: Option<Arc<walk::Walk>>,
    pub(crate) assist: Option<Arc<Assist>>,
    pub(crate) interior: Interior,
    /// Area thresholds that reproduce a flat display's refinement walk.
    pub(crate) flat_areas: Option<crate::face::FlatAreas>,
    pub(crate) structured: Option<Structured>,
    /// A proved round to a point, available only before the first triangulation.
    pub(crate) sections: Option<Box<Sections>>,
    /// The units each round to a point has taken in its sections, over every round of the
    /// body's cuts ([`Share`]). Not cleared with the face.
    pub(crate) section_work: HashMap<FaceId, u64>,
    /// Size decisions of the structured lattice.
    pub(crate) spacing: Option<crate::sampled::Spacing>,
    /// One repeated chart and its first insertion rounds.
    seed: Option<Box<Seed>>,
    /// Each point's `uv`.
    pub(crate) uv: Vec<Point2>,
    /// Its place in space: the mesh's own for a boundary point.
    pub(crate) at: Vec<Point3>,
    /// Its mesh index: a boundary point's from the start, an inner one's once a triangle
    /// uses it.
    pub(crate) mesh: Vec<Option<u32>>,
    /// A boundary point's surface point at its `uv`, read once ([`Points::surface_point`]),
    /// with the `uv` it was read at: a point since moved is read anew each time.
    surface: Vec<OnceLock<(Point2, Option<Point3>)>>,
    /// On a pole's line.
    pub(crate) pole: Vec<bool>,
    pub(crate) segments: Vec<[u32; 2]>,
    /// The face has crease lines among its segments: a corner's normal is the surface's
    /// limit from the triangle's side ([`crate::grid`]).
    pub(crate) sided: bool,
    /// The points in the scaled `uv` the triangulation runs in.
    pub(crate) xy: Vec<Point2>,
    /// Each loop's points in loop order, `[from, to)` of [`Points::order`] per loop.
    pub(super) rings: Vec<(usize, usize)>,
    /// The point of each loop of one point (a body touching another at a vertex): it has no
    /// side, so what reads the boundary's sides to keep clear of it reads these too
    /// ([`Contacts`]).
    pub(crate) point_loops: Vec<u32>,
    /// The loops' points in loop order: a point two loops touch at, or one a loop passes twice
    /// (a slit's), is one point named in each place ([`Points::weld`]).
    order: Vec<u32>,
    /// Scratch for [`Points::weld`]: each boundary point's mesh index and `uv` bits.
    keys: Vec<(u32, [u64; 2], u32)>,
    /// One row's crossings.
    pub(crate) cross: [Vec<f64>; 3],
    /// The smallest angle to shape the face to ([`crate::shape`]), none to leave it.
    pub(crate) shape: Option<f64>,
    /// The angle to fan the face's poles at ([`crate::cap`], [`TessSpec::pole_angle`]), none to
    /// leave them.
    pub(crate) fan: Option<f64>,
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
    /// The edge segments of the cusp strips' parts narrower than their edges stand off the face
    /// ([`unresolved`]), by their ends in space ([`side_key`]), sorted: no cut is asked of one
    /// ([`crate::shape::cuttable`], [`stations`]). Kept across faces and rounds, as an edge's
    /// segment keeps its ends until it is cut, which these never are.
    pub(crate) unresolved: Vec<[[u64; 3]; 2]>,
    /// Whether the edges may still be cut ([`crate::face::CUT_ROUNDS`] not reached): a fold
    /// [`unfold`] cannot mend then asks the edge segments it leans on halved
    /// ([`Points::leaned`]); past it, it is refused.
    pub(crate) cut_folds: bool,
    /// The faces whose shaping joined two sheets of theirs ([`crate::shape::Shaped::Joins`]):
    /// shaped held to the chord from the start in every later round, as they would join them
    /// again (PF11286). Kept across the mesh's faces and rounds.
    pub(crate) joins: BTreeSet<FaceId>,
    /// The boundary segments, by their edge points' mesh indices, that the folded triangles of
    /// the last [`unfold`] lean on.
    pub(crate) leaned: Vec<Split>,
    /// The faces of this round left unfinished for a cut they asked: no mesh of theirs, or one
    /// with triangles past the chord or folded, which its bound does not tell. None is given
    /// out: each is meshed again, whether the cut is made or not ([`crate::face`]'s `rounds`).
    pub(crate) awaiting: Vec<FaceId>,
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
    /// Chords to split at their middle, by their ends' places ([`side_key`]): sides of this
    /// face's triangles that another face's are too, or this face's own across a thin part of
    /// it, whose ends may be points inside the face, with no index before it is meshed again
    /// (PF11286). Set for one face meshed again.
    pub(crate) apart: Vec<[[u64; 3]; 2]>,
    /// The body's count of vertices, the mesh's first points.
    pub(crate) vertices: usize,
    /// The planar faces with a flat triangle in the last round of the faces, shaped: a later
    /// round may be rid of it.
    pub(crate) flat: Vec<FaceId>,
    /// The faces whose mend ([`crate::face`]'s `mend`) refused, with why: taken out of the
    /// round's mesh, to be named in its unmeshed faces as a face refused in its round is.
    pub(crate) refused: Vec<crate::stats::RefusedFace>,
    /// What a plan names of each face `mend` meshed again, its last meshing's: in the place of
    /// what the round named of the meshing it replaced.
    pub(crate) replaced: Vec<crate::face::FaceRecord>,
    /// The leaning triangles' sides on an edge, of every face meshed.
    pub(crate) beside: Vec<Beside>,
    /// Sides of this face's triangles, each with the normal across it of the neighbour one
    /// folds back on, seen the way round the face is. Set for one face meshed again.
    pub(crate) across: Vec<([u32; 2], Vec3)>,
    /// The face's sharpest triangle where it is left sharper than [`Points::shape`].
    pub(crate) unshaped: Option<f64>,
    /// Each face whose shaping searched a grid of starts for a point it adds
    /// ([`crate::shape`]'s `foot`, [`scx_num::cert::Owed::UvGridStart`], a sampled search),
    /// in any round of the run or meshing again, each as often as it did: kept across faces
    /// and rounds (not cleared with a face's points), as a point so found may have asked an
    /// edge cut the final mesh is made on.
    pub(crate) searched: Vec<FaceIndex>,
    /// What limited the face's shaping, each once, in the order met ([`crate::ShapeLimit`]).
    pub(crate) limits: Vec<crate::ShapeLimit>,
    /// Where the face [`refine`] last meshed was under a cap ([`Capping`]): how it ended.
    pub(crate) over: Option<Over>,
    /// Whether the face last meshed held a triangle facing away by its sag ([`sampled_bound`]
    /// under the display fold's Sample arm, PF4501).
    pub(crate) folded: bool,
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
    /// The same ordered inputs give the same CDT, including ties. Charge
    /// the same work. If it might run out, let the original charges locate
    /// the exact failure.
    pub(crate) fn initial(&mut self, budget: &mut Budget) -> Result<Arc<Triangulation>, CdtError> {
        if let Some(walk) = self.walk.clone() {
            return walk.initial(self, budget);
        }
        self.initial_local(budget)
    }

    fn initial_local(&mut self, budget: &mut Budget) -> Result<Arc<Triangulation>, CdtError> {
        // Keep only the inputs until they repeat. Unrelated faces need
        // no copy of the triangulation.
        const MAX_SEED: usize = 2048;
        if self.xy.len() > MAX_SEED || self.segments.len() > MAX_SEED {
            return Triangulation::new(&self.xy, &self.segments, self.lenient, budget)
                .map(Arc::new);
        }
        let seed = self.seed.get_or_insert_default();
        let same =
            seed.lenient == self.lenient && seed.xy == self.xy && seed.segments == self.segments;
        if same
            && let Some(step) = seed.rounds.first()
            && step.work <= budget.remaining()
        {
            budget.charge(step.work)?;
            return Ok(Arc::clone(&step.cdt));
        }
        let start = budget.used();
        let cdt = Arc::new(Triangulation::new(
            &self.xy,
            &self.segments,
            self.lenient,
            budget,
        )?);
        if !same {
            seed.xy.clone_from(&self.xy);
            seed.segments.clone_from(&self.segments);
            seed.lenient = self.lenient;
            seed.rounds.clear();
        } else if budget.used() < u64::MAX {
            seed.rounds.clear();
            seed.remember(&cdt, &[], budget.used() - start);
        }
        Ok(cdt)
    }

    /// The prefix has to be the very same state. A crease split detaches
    /// the live triangulation, so even identical later insertions miss.
    fn advance(
        &mut self,
        cdt: &mut Arc<Triangulation>,
        budget: &mut Budget,
    ) -> Result<(), CdtError> {
        let added = self.xy.get(cdt.len()..).unwrap_or_default();
        if let Some(seed) = self.seed.as_mut()
            && let Some(n) = seed.rounds.iter().position(|r| Arc::ptr_eq(&r.cdt, cdt))
        {
            let next = n + 1;
            if let Some(step) = seed.rounds.get(next)
                && step.added == added
                && step.work <= budget.remaining()
            {
                budget.charge(step.work)?;
                *cdt = Arc::clone(&step.cdt);
                return Ok(());
            }
            // Bound the total number of retained vertices across all
            // snapshots, even when rounds add just one point each.
            let used: usize = seed.rounds.iter().take(next).map(|r| r.cdt.len()).sum();
            if next < 4 && self.xy.len() <= 4096 - used {
                let start = budget.used();
                Arc::make_mut(cdt).insert(added, budget)?;
                if budget.used() < u64::MAX {
                    // A failed or saturated retry must not evict an exact prefix.
                    seed.rounds.truncate(next);
                    seed.remember(cdt, added, budget.used() - start);
                }
                return Ok(());
            }
        }
        Arc::make_mut(cdt).insert(added, budget)
    }

    pub(crate) fn chart_triangles(
        &mut self,
        cdt: &Arc<Triangulation>,
    ) -> Result<Vec<[u32; 3]>, CdtError> {
        if let Some(seed) = self.seed.as_mut()
            && let Some(step) = seed.rounds.iter_mut().find(|r| Arc::ptr_eq(&r.cdt, cdt))
        {
            if let Some(tris) = &step.triangles {
                return Ok(tris.clone());
            }
            let tris = cdt.triangles()?;
            step.triangles = Some(tris.clone());
            return Ok(tris);
        }
        cdt.triangles()
    }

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
    /// copy with the most of its points inside the outer loop ([`placed`]), the pin's
    /// own reason for its rule (the copy inside the face). Decided once, from the loops; a
    /// hole with no copy inside keeps the nearest one.
    ///
    /// A loop of one point (a contact) is moved as a hole is, unless it lies in the outer
    /// loop's box already: on a seam both copies are half a period from the middle.
    /// Called once the loops are gathered, before [`Points::weld`].
    ///
    /// # Errors
    ///
    /// As [`placed`]: nothing has moved then.
    fn holes_beside_outer(
        &mut self,
        periods: [Option<f64>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), NotPlaced> {
        if self.rings.len() < 2 && self.point_loops.is_empty() {
            return Ok(());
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
            return Ok(());
        };
        let Some(outer_ring) = spans.get(outer).map(ring) else {
            return Ok(());
        };
        let window = |d: usize, per: Option<f64>| {
            let per = per.filter(|p| p.is_finite() && *p > 0.0)?;
            let (lo, hi) = reach(outer_ring, d);
            (lo.is_finite() && hi.is_finite()).then_some(Window { per, lo, hi })
        };
        let [pu, pv] = periods;
        let windows = [window(0, pu), window(1, pv)];
        let mut shifts: Vec<((usize, usize), [f64; 2])> = Vec::new();
        for (i, span) in spans.iter().enumerate() {
            if i == outer {
                continue;
            }
            let hole = ring(span);
            let nearest = [0, 1].map(|d| {
                let w = windows.get(d).copied().flatten();
                w.map_or(0.0, |w| w.nearest(middle(hole, d)))
            });
            shifts.push((
                *span,
                placed(outer_ring, hole, windows, nearest, budget, stop)?,
            ));
        }
        for &i in &self.point_loops {
            let i = i as usize;
            let at = uv.get(i..=i).unwrap_or_default();
            let nearest = [0, 1].map(|d| {
                let (x, _) = reach(at, d);
                let w = windows.get(d).copied().flatten();
                w.map_or(0.0, |w| w.home(x))
            });
            shifts.push((
                (i, i + 1),
                placed(outer_ring, at, windows, nearest, budget, stop)?,
            ));
        }
        for ((lo, hi), k) in shifts {
            for q in self.uv.get_mut(lo..hi).unwrap_or_default() {
                *q = moved(windows, k, *q);
            }
        }
        Ok(())
    }

    /// Makes each boundary point repeated at another place of the loops (the same mesh index at
    /// the same `uv`: two loops touching at a vertex they share, a loop passing a vertex twice,
    /// or a slit a loop runs out along and back) one point, which the segments and loops name in
    /// each place: the triangulation takes two points at one place as one (the pin's
    /// `closed_boundary` welding, which joins nodes at one `(u, v)`). A seam's two uses, a
    /// period apart in `uv`, and a pole's copies along its line stay apart.
    ///
    /// Where `near` is given, readings it joins are one place too: a loop passing a vertex twice
    /// on the same side of a cylinder's seam reads it off two pcurves, whose ends can differ in
    /// their last bits (row PF6325: the lower cylinder of two with tangent walls, its loop
    /// leaving and meeting its seam at the tangent point; read apart, the loop crossed itself
    /// and the face was not drawn). Each reading is held against the one kept, never against
    /// one already joined to it, so a chain of near readings does not carry a join past the
    /// bound. One turn of a cylinder holds a point once, so a run's readings in order need only
    /// the last one kept: a repeat costs one sort of the boundary, however many there are. On a
    /// net closed along both directions a reading of the cut's other side can stand between two
    /// near ones, which then stay two.
    fn weld(&mut self, near: Option<Near<'_>>) -> Option<()> {
        // The order of the numbers, equal only for equal ones (-0 is 0).
        let ordered = |x: f64| {
            let b = (x + 0.0).to_bits();
            if b >> 63 == 0 { b | 1 << 63 } else { !b }
        };
        self.keys.clear();
        for ((k, m), q) in (0u32..).zip(&self.mesh).zip(&self.uv) {
            if let Some(m) = m {
                self.keys.push((*m, [ordered(q.x), ordered(q.y)], k));
            }
        }
        self.keys.sort_unstable();
        let mut alias: Option<Vec<u32>> = None;
        // The indices both ends of one side have, read once a join is found: joined, the side
        // would have no length.
        let mut sides: Option<Vec<u32>> = None;
        for run in self.keys.chunk_by(|a, b| a.0 == b.0) {
            let mut kept: Option<(u32, Point2)> = None;
            for place in run.chunk_by(|a, b| a.1 == b.1) {
                let &(m, _, first) = place.first()?;
                let q = *self.uv.get(first as usize)?;
                let pole = self.pole.get(first as usize).copied().unwrap_or(false);
                let joined = near.zip(kept).and_then(|(near, (k, p))| {
                    let shared = || {
                        let of = |i: u32| self.mesh.get(i as usize).copied().flatten();
                        self.segments
                            .iter()
                            .filter_map(|&[a, b]| of(a).filter(|_| of(a) == of(b)))
                            .collect()
                    };
                    (!pole && near.joins(p, q) && !sides.get_or_insert_with(shared).contains(&m))
                        .then_some(k)
                });
                // The first reading of a place is kept, or the one it joins.
                let to = joined.unwrap_or(first);
                for &(_, _, k) in place.iter().filter(|p| p.2 != to) {
                    let a = alias.get_or_insert_with(|| (0..).take(self.uv.len()).collect());
                    *a.get_mut(k as usize)? = to;
                }
                if joined.is_none() && !pole {
                    kept = Some((first, q));
                }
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
            .chain(self.point_loops.iter_mut())
        {
            *i = *alias.get(*i as usize)?;
        }
        let gone: Vec<bool> = (0u32..).zip(&alias).map(|(k, &a)| a != k).collect();
        self.drop(&gone)
    }

    fn clear(&mut self) {
        self.spacing = None;
        self.sections = None;
        self.uv.clear();
        self.at.clear();
        self.mesh.clear();
        self.surface.clear();
        self.pole.clear();
        self.segments.clear();
        self.rings.clear();
        self.point_loops.clear();
        self.order.clear();
        self.fans.clear();
        self.ring.clear();
        self.guides.clear();
        self.creases.clear();
        self.sided = false;
        self.unshaped = None;
        self.over = None;
        self.folded = false;
        self.limits.clear();
        self.averaged.clear();
        self.strips.clear();
    }

    /// Runs `f` on what `face` has left of its sections' own share of `budget`, and keeps what
    /// it took however it ends.
    pub(crate) fn on_share<T>(
        &mut self,
        face: Face<'_>,
        budget: &mut Budget,
        f: impl FnOnce(&mut Self, &mut Share<'_>) -> Result<T, TessError>,
    ) -> Result<T, TessError> {
        let took = self.section_work.get(&face.id()).copied().unwrap_or(0);
        let over = TessUnsupported::FaceKind {
            face: face_index(face.id()),
            kind: scx_surface::SurfaceKind::of(face.surface()),
        };
        let mut share = Share::new(budget, took, over);
        let out = f(self, &mut share);
        self.section_work.insert(face.id(), share.took());
        out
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
        self.surface.truncate(m.points);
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

    /// Makes room to keep each point's [`Points::surface_point`], read at a triangle's boundary
    /// corners ([`Corners::on`], and a proved bound's corner gaps, PF4016), once per round of
    /// [`refine`].
    fn keep_surface_points(&mut self) {
        self.surface.resize_with(self.uv.len(), OnceLock::new);
    }

    /// On a sampled spline the first check needs the surface point at
    /// every retained wire node. Use one exact tensor reader for those
    /// points rather than starting a fresh basis calculation per node.
    /// New nodes and moved UVs still take the ordinary lazy path.
    fn prime_wire(&self, surface: &Surface) {
        if self.uv.len() < 32 || !matches!(surface, Surface::Nurbs(_)) {
            return;
        }
        let mut reader = crate::fast_jet::Reader::new(surface);
        for ((&uv, index), slot) in self.uv.iter().zip(&self.mesh).zip(&self.surface) {
            if index.is_some() {
                slot.get_or_init(|| {
                    let p = reader.point(uv);
                    (uv, p.is_finite().then_some(p))
                });
            }
        }
    }

    /// The surface's point at point `k`'s `uv`, read once while the point stays there (where
    /// [`Points::keep_surface_points`] made room for it); `None` where it is not finite or
    /// there is no point `k`.
    pub(crate) fn surface_point(&self, k: usize, surface: &Surface) -> Option<Point3> {
        let uv = *self.uv.get(k)?;
        let read = || {
            let p = surface.point(uv);
            p.is_finite().then_some(p)
        };
        match self.surface.get(k).map(|c| c.get_or_init(|| (uv, read()))) {
            Some(&(q, p)) if q == uv => p,
            _ => read(),
        }
    }

    pub(crate) fn pop(&mut self) {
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
        for i in self.order.iter_mut().chain(&mut self.point_loops) {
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
/// How many of a hole's points [`placed`] tests per copy: enough that the few a hole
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

/// The outer loop's reach `[lo, hi]` along a closed direction, and that direction's period.
#[derive(Clone, Copy)]
struct Window {
    per: f64,
    lo: f64,
    hi: f64,
}

/// The most periods off a loop is moved: far past any pcurve's, and few enough that a count
/// and the next one are apart ([`moved`] gives the copy's coordinate rounded once at any
/// count).
const FARTHEST: f64 = (1_u64 << 32) as f64;

/// The most copies of a loop [`placed`] tests: far past the turns of any thread, and few
/// enough to count one by one.
const MOST_COPIES: u64 = 1 << 20;

/// The sides of the outer loop [`placed`] reads for one unit of work (some nanoseconds each).
const SIDES_A_UNIT: usize = 256;

/// Why a loop was not placed ([`placed`]).
#[derive(Debug, PartialEq)]
enum NotPlaced {
    /// It lies too many periods off for its place to be known, or has too many copies.
    Unresolved,
    Exhausted(Exhausted),
    Stopped(Stopped),
}

impl From<Exhausted> for NotPlaced {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for NotPlaced {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl NotPlaced {
    fn on(self, face: FaceIndex) -> TessError {
        match self {
            Self::Unresolved => TessError::Unsupported(TessUnsupported::PeriodCopy { face }),
            Self::Exhausted(e) => e.into(),
            Self::Stopped(e) => e.into(),
        }
    }
}

impl Window {
    /// The whole number of periods from the window's middle to `x`.
    fn nearest(self, x: f64) -> f64 {
        ((x - 0.5 * (self.lo + self.hi)) / self.per).round()
    }

    /// `x` moved back by `k` periods, rounded once: `k per` rounded before it is taken off is
    /// wrong by up to half a last place of `x`, more than a narrow face is wide.
    fn moved(self, k: f64, x: f64) -> f64 {
        if k == 0.0 { x } else { fma(-k, self.per, x) }
    }

    /// The periods a point at `x` is moved back to lie in the window: none where it does
    /// already, else [`Window::nearest`], or the count beside it where rounding took the
    /// quotient past a half.
    fn home(self, x: f64) -> f64 {
        let k = self.nearest(x);
        [0.0, k, k - 1.0, k + 1.0]
            .into_iter()
            .find(|&k| (self.lo..=self.hi).contains(&self.moved(k, x)))
            .unwrap_or(k)
    }

    /// The copies `[lo, hi] - k per` that meet the window, first and last, where it is wider
    /// than a period: a narrower one holds a loop inside it in one copy, the nearest. The
    /// quotients' rounding (two halves of a last place) is given to the window, so no copy
    /// that meets it is left out.
    /// None of a loop that is not finite.
    fn copies(self, (lo, hi): (f64, f64)) -> Option<(f64, f64)> {
        let (a, b) = ((lo - self.hi) / self.per, (hi - self.lo) / self.per);
        let slack = |q: f64| 2.0 * f64::EPSILON * q.abs();
        let (first, last) = ((a - slack(a)).ceil(), (b + slack(b)).floor());
        let wide = lo.is_finite() && hi.is_finite() && self.hi - self.lo > self.per;
        (wide && first <= last).then_some((first, last))
    }
}

/// `q` moved back by `k` periods of `windows` along `u` and `v` ([`Window::moved`]).
fn moved([wu, wv]: [Option<Window>; 2], [ku, kv]: [f64; 2], q: Point2) -> Point2 {
    let of = |w: Option<Window>, k: f64, x: f64| w.map_or(x, |w| w.moved(k, x));
    Point2::new(of(wu, ku, q.x), of(wv, kv, q.y))
}

/// How many periods of `windows` the loop `hole` is moved back, along `u` and `v`, to lie
/// inside `outer` (none along an open direction): the counts [`moved`] takes, here and where the
/// loop is moved, so the point tested is the point kept.
///
/// A direction the outer loop runs along for a period at most has one copy to take, `nearest`.
/// Along a wider one every copy that meets the window is tested **with the other direction's**:
/// a point a period off along both is inside for the pair alone. The pair with the most of the
/// loop's points inside `outer` is taken (even-odd, [`polygon::contains`]), counted over up to
/// [`SAMPLES`] of them spread round it; a point on the outer loop (a hole touching it) may
/// fall either way, so the count decides. The loop stays where it is if no other copy has
/// more, and goes to `nearest` where no copy has a point inside.
///
/// # Errors
///
/// [`NotPlaced::Unresolved`] past [`FARTHEST`] (a count that is not finite too, of a loop that is)
/// or [`MOST_COPIES`], and the budget's or the
/// stop's end: each copy is charged by the sides it reads.
fn placed(
    outer: &[Point2],
    hole: &[Point2],
    windows: [Option<Window>; 2],
    nearest: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[f64; 2], NotPlaced> {
    let [wu, wv] = windows;
    // A loop that is not finite has no copy: it stays for the checks that name it.
    if !hole.iter().all(|q| q.is_finite()) {
        return Ok([0.0; 2]);
    }
    let far = |k: f64| !k.is_finite() || k.abs() > FARTHEST;
    if nearest.into_iter().any(far) {
        return Err(NotPlaced::Unresolved);
    }
    let [along_u, along_v] = [(0, wu), (1, wv)].map(|(d, w)| w?.copies(reach(hole, d)));
    if along_u.is_none() && along_v.is_none() {
        return Ok(nearest);
    }
    let [nu, nv] = nearest;
    let ((u0, u1), (v0, v1)) = (along_u.unwrap_or((nu, nu)), along_v.unwrap_or((nv, nv)));
    if [u0, u1, v0, v1].into_iter().any(far) {
        return Err(NotPlaced::Unresolved);
    }
    // Whole numbers up to `2^32`: exact as integers and in every sum below.
    let (across, up) = ((u1 - u0) as u64 + 1, (v1 - v0) as u64 + 1);
    let copies = (across.checked_mul(up)).filter(|&n| n <= MOST_COPIES);
    let copies = copies.ok_or(NotPlaced::Unresolved)?;
    // perf: up to `SAMPLES` of the hole's points per copy, each a pass over the outer loop
    // (all of them took 2% of the PF2690 body's display plan, its strip's loop long).
    let step = hole.len().div_ceil(SAMPLES).max(1);
    let samples = hole.len().div_ceil(step);
    let units = 1 + (samples * outer.len() / SIDES_A_UNIT) as u64;
    let here = [0.0, 0.0];
    let stays = (u0..=u1).contains(&0.0) && (v0..=v1).contains(&0.0);
    let others = (0..copies)
        .map(|n| [u0 + (n / up) as f64, v0 + (n % up) as f64])
        .filter(|&k| k != here);
    let mut best: Option<(usize, [f64; 2])> = None;
    for k in stays.then_some(here).into_iter().chain(others) {
        stop.check()?;
        budget.charge(units)?;
        let inside = hole
            .iter()
            .step_by(step)
            .filter(|p| polygon::contains(outer, moved(windows, k, **p)))
            .count();
        if inside > 0 && best.is_none_or(|(n, _)| inside > n) {
            best = Some((inside, k));
            if inside == samples {
                break;
            }
        }
    }
    Ok(best.map_or(nearest, |(_, k)| k))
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

/// A union may erase the meridian of a spherical face, leaving a
/// separate point loop at each pole. Its other loops then trim holes
/// out of a whole sphere. Supply a rectangular outer ring in uv only.
/// The two sides of the cut share the same position indices, so the
/// cut appears neither as a crack nor as an extra model edge.
fn close_sphere_chart(
    mesh: &mut Mesh,
    face: Face<'_>,
    rules: &Rules,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let Surface::Sphere(ball) = face.surface() else {
        return Ok(());
    };
    if face.loops().len() < 2 || s.pole.contains(&true) {
        return Ok(());
    }
    // A one-point loop has no segments. Only the two actual
    // parallels collapsed to poles can bound the chart this way.
    let (mut south, mut north) = (None, None);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (i, p) in s.uv.iter().enumerate() {
        let slot = match p.y {
            0. => &mut south,
            1. => &mut north,
            _ => {
                lo = lo.min(p.x);
                hi = hi.max(p.x);
                continue;
            }
        };
        if s.order.contains(&(i as u32)) || slot.replace(i).is_some() {
            return Ok(());
        }
    }
    let (Some(south), Some(north)) = (south, north) else {
        return Ok(());
    };
    // Place the cut in a free interval of longitudes. Leave faces
    // needing a cut through another trim to the ordinary checks.
    if hi - lo >= 1. {
        return Ok(());
    }
    let start = if lo > 0. && hi < 1. {
        0.
    } else {
        (lo + hi - 1.) * 0.5
    };
    let step = rules.pole_step(ball.radius().mm());
    let nu = steps(TAU / step, face.id())?;
    let nv = steps(PI / step, face.id())?;
    let count = 2 * (u64::from(nu) + u64::from(nv));
    let lost = || {
        TessError::Refused(TessRefusal::FaceTooFine {
            face: face_index(face.id()),
            needed: count as f64,
        })
    };
    if s.uv.len() as u64 + count > u64::from(u32::MAX)
        || mesh.positions.len() as u64 + u64::from(nv) > u64::from(u32::MAX)
    {
        return Err(lost());
    }
    budget.charge(count)?;
    let first = mesh.positions.len() as u32;
    let latitude = |k| Arcs::half().parameter(PI * (f64::from(k) / f64::from(nv) - 0.5));
    // The cut is a constrained side for the triangulator. Grade
    // it once as an edge, then use the same samples in reverse on
    // the second copy. Each inserted point needs two chart vertices.
    let point = |v| ball.point(Point2::new(start, v));
    let graded = if rules.ask.is_set() {
        let ends = (1..nv).map(|k| {
            let v = latitude(k);
            (v, point(v))
        });
        let (params, points) = crate::edge::grade(point, 0., 1., ends, &rules.ask, budget, stop)?;
        let extra = params.len() as u64 - u64::from(nv - 1);
        if s.uv.len() as u64 + count + 2 * extra > u64::from(u32::MAX)
            || mesh.positions.len() as u64 + params.len() as u64 > u64::from(u32::MAX)
        {
            return Err(lost());
        }
        budget.charge(extra)?;
        mesh.positions.extend(points);
        Some(params)
    } else {
        for k in 1..nv {
            stop.check()?;
            mesh.positions.push(point(latitude(k)));
        }
        None
    };
    let segments = graded.as_ref().map_or(nv, |v| v.len() as u32 + 1);
    // The poles now belong to the outer ring.
    s.point_loops
        .retain(|&i| i as usize != south && i as usize != north);
    let from = s.order.len();
    for (pole, v, dir) in [(south, 0., 1.), (north, 1., -1.)] {
        let u = start + v;
        let end = start + (1. - v);
        *s.pole.get_mut(pole).ok_or_else(lost)? = true;
        *s.uv.get_mut(pole).ok_or_else(lost)? = Point2::new(u, v);
        s.order.push(pole as u32);
        let at = *s.at.get(pole).ok_or_else(lost)?;
        let index = *s.mesh.get(pole).ok_or_else(lost)?;
        for k in 1..=nu {
            stop.check()?;
            let x = if k == nu {
                end
            } else {
                u + dir * (f64::from(k) / f64::from(nu))
            };
            s.order.push(s.uv.len() as u32);
            s.push(Point2::new(x, v), at, index, true);
        }
        for j in 1..segments {
            stop.check()?;
            let k = if pole == south { j } else { segments - j };
            let v = match &graded {
                Some(params) => *params.get((k - 1) as usize).ok_or_else(lost)?,
                None => latitude(k),
            };
            let ix = first + k - 1;
            let at = *mesh.positions.get(ix as usize).ok_or_else(lost)?;
            s.order.push(s.uv.len() as u32);
            s.push(Point2::new(end, v), at, Some(ix), false);
        }
    }
    let ring = s.order.get(from..).ok_or_else(lost)?;
    s.segments.extend(
        ring.iter()
            .zip(ring.iter().cycle().skip(1))
            .map(|(&a, &b)| [a, b]),
    );
    s.rings.push((from, s.order.len()));
    Ok(())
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
    let pole_read = OnceLock::new();
    let pole_steps = |a: Point2, b: Point2| {
        pole_read.get_or_init(|| ());
        (rules.u.angle(b.x) - rules.u.angle(a.x)).abs() / pole_step
    };
    let chord = gather(mesh, lines, face, s, rules.zone, &pole_steps, budget, stop)?;
    close_sphere_chart(mesh, face, rules, s, budget, stop)?;

    // The box, and the scale that makes `uv` about isometric at its centre.
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in &s.uv {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let first = s.uv.len();
    s.interior.division = None;
    let chart = if rules.ring_grid
        && let Some(chart) = ring_lattice(s, surface, lo, hi, rules)
    {
        chart
    } else {
        let chart = scale(rules, lo, hi).ok_or_else(lost)?;
        let cost = &mut Cost {
            face: face_index(id),
            budget: &mut *budget,
            stop,
        };
        lattice(rules, surface, lo, hi, chart, s, cost)?;
        chart
    };
    let stored = match surface {
        Surface::Torus(torus) if rules.ring_grid => Some(Stored { rules, torus }),
        _ => None,
    };
    // A structured cylinder already has its rows. Scale its chart by the
    // longest accepted interval, not the body's continuously moving cap.
    // Otherwise an unchanged rectangle can get a different Delaunay order.
    let scale = display_scale(rules, chart, rho_max, s.spacing);
    // A cylinder strip is split in place. Other walls with no initial
    // rows take them if the boundary triangulation fails.
    let rows = |s: &mut Points, budget: &mut Budget| {
        let cost = &mut Cost {
            face: face_index(id),
            budget,
            stop,
        };
        cylinder_rows(rules, surface, lo, hi, scale, s, cost)
    };
    let fallback: Option<&LayRows<'_>> = match rules.kind {
        Kind::Ruled { r0, slope, .. }
            if rules.spacing([lo.y, hi.y]).is_none()
                && no_cone_rows(rules, r0, slope, lo.y, hi.y) =>
        {
            Some(&rows)
        }
        _ => None,
    };
    // A display mesh under Sample or Defer (the body's longest lattice side set: the sampled
    // grids' quality) reads each triangle's sag at sample points, the pin's `mesher::sag`, and
    // never cuts a boundary side from the face (PF4407, [`sampled_bound`]); the proved mesh,
    // and a display of a torus bounded apart ([`Rules::with_most`]),
    // holds every triangle to its closed-form bound and cuts a side that fails alone.
    let sampled = rules.reads_sag();
    let sides = crate::sampled::Sides::default();
    // perf: under Sample a triangle the closed-form bound holds is held by it, read no further
    // (the bound is over the true sag, so the reading could only pass it too, but for the
    // reading's SEEN margin): the reading costs four evaluations where the bound costs one
    // normal, and most triangles pass it.
    // Whether a triangle facing away was held by its sag ([`sampled_bound`], the Sample arm of
    // the display fold's decision site), in any reading of the face.
    let folded = OnceLock::new();
    // Structured grids already keep chord thresholds across calls:
    // they need every reading, including intermediate failed sag tests.
    if sampled
        && !rules.shaped
        && !rules.ask.is_set()
        && s.spacing.is_none()
        && s.creases.is_empty()
    {
        Checks::prepare(s, surface, first, TriangleBounds::analytic(rules));
    }
    let tests = Comparisons::new();
    // A virtual meridian also depends on the pole step, even though
    // gather never asked for it. Structured spacing alone cannot certify
    // that the pole rows or meridian keep their counts at another chord.
    let track = s.spacing.is_some() && pole_read.get().is_none() && !s.pole.contains(&true);
    // Structured grids need one interval for the entire chart. Other
    // analytic charts can keep separate comparisons for each triangle.
    let per_triangle = s.interior.checks.as_ref().is_some_and(|c| c.has_patch());
    let record = track || per_triangle;
    // Whole-chart comparisons cannot be replayed per triangle.
    if record || sampled || rules.ask.is_set() || rules.shaped || stored.is_none() {
        s.assist = None;
    }
    let holds = |sag: f64| {
        let held = sag <= rules.chord * (1.0 + SLACK);
        if record && sag > 0. {
            tests.include(sag, held);
        }
        held
    };
    let held = |c: &Corners| {
        let proved = rules.bound_at(surface, c, &holds);
        if sampled && proved.is_err() {
            sampled_bound(rules, surface, c, &sides, &folded, &holds)
        } else if sampled {
            // The reader adds no gap to a sampled bound, which shows it itself.
            proved.map(|h| Held {
                sag: h.sag + c.gap(),
                ..h
            })
        } else {
            proved
        }
    };
    let plain = |c: &Corners| held(c);
    let sized = |c: &Corners| {
        if let Some(over) = rules.ask.long_corners(c.at, SLACK) {
            Err(Miss::field(over))
        } else {
            held(c)
        }
    };
    let bound: &dyn Fn(&Corners) -> Result<Held, Miss> =
        if rules.ask.is_set() { &sized } else { &plain };
    // The refinement cap's bound site (PF4476): a sampled face is refined by at most the pin's
    // `MAX_REFINE` points and then kept as it is, as a sampled grid's is.
    let measure = |c: &Corners| {
        crate::sampled::sag_read(
            surface,
            c,
            None,
            Some(&sides),
            None,
            &crate::sampled::SIDE_AT,
        )
        .map(|g| (g.shown / crate::sampled::SEEN).max(g.edge))
    };
    let cap = rules.cap.map(|most| Capping {
        most,
        measure: &measure,
    });
    let side = |c: &Corners, i: usize, j: usize| {
        !sampled
            && (rules.side_fails(surface, c, i, j)
                || side_folds(surface, c, i, j)
                || stored.as_ref().is_some_and(|w| w.side_fails(c, i, j)))
    };
    refine(
        mesh,
        face,
        s,
        &chart_of(rules, lo, hi, scale),
        chord,
        bound,
        &side,
        per_triangle.then_some(&tests),
        sampled,
        rules.zone,
        stored.as_ref(),
        fallback,
        cap.as_ref(),
        rules.folds,
        budget,
        stop,
    )?;
    if let Some(o) = s.over.as_mut() {
        o.basis = rules.cap_basis.as_deref().copied();
    }
    let tests = tests.limits();
    if track && let Some(spacing) = s.spacing {
        s.structured = Some(Structured {
            lo,
            hi,
            rho: rho_max,
            chart: scale,
            spacing,
            tests,
        });
    }
    // An accepted fold also sets a face-wide mark. Never replay it
    // without the marking side effect of sampled_bound.
    if folded.get().is_some() {
        s.interior.checks = None;
    }
    s.folded |= folded.get().is_some();
    Ok(())
}

/// The Sample arm of an analytic curved face's chord in a display mesh (PF4407,
/// [`Owed::SampledDisplayMesh`](scx_num::cert::Owed::SampledDisplayMesh), reused: the same
/// proof is owed, the same pin method): the pin's `mesher::sag::refine`, which holds every
/// face's triangles, analytic or not, to the chord by the sag measured at each one's middle and
/// its inner sides' middles ([`crate::sampled::sag_read`], over [`crate::sampled::SEEN`], as a
/// sampled NURBS grid reads it). A boundary side is never read nor cut: it is an edge's
/// segment, held by the edge's own sampling and shared with the face beside (the pin splits
/// only sides inside the face). A triangle longer than the spec's edge length fails, as a
/// sampled grid's; one folded over the surface is held by its sag (PF4501, below).
/// The proved arm is [`Rules::bound`], a display's too on a torus bounded apart
/// ([`Rules::with_most`]): on another torus it reads the tube's radius every way, so a
/// rim's chord on a wide parallel failed alone and was halved twice over the pin's
/// (`hole_round_revolved`'s round, 2048 triangles against the pin's 512).
fn sampled_bound(
    rules: &Rules,
    surface: &Surface,
    t: &Corners,
    sides: &crate::sampled::Sides,
    folded: &OnceLock<()>,
    within: &impl Fn(f64) -> bool,
) -> Result<Held, Miss> {
    let [a, b, c] = t.at;
    if let Some(e) = rules.edge {
        let longest = [(b - a), (c - b), (a - c)]
            .iter()
            .map(|v| v.length_squared())
            .fold(0.0, f64::max);
        if longest > e * e * (1.0 + SLACK) {
            return Err(Miss::over(Check::Edge, sqrt(longest), e));
        }
    }
    let n = (b - a).cross(c - a);
    let ns = surface
        .normal(middle(t.uv, t.pole), [Approach::Above; 2])
        .ok_or(Miss::new(Check::Unresolved))?
        .as_vec();
    let up = n.dot(ns);
    // A triangle facing away from the surface (its normal against the surface's at its middle)
    // fails, unless the display fold's decision site takes its Sample arm (PF4501,
    // [`Owed::SampledDisplayFold`](scx_num::cert::Owed::SampledDisplayFold), [`Rules::folds`]):
    // then it is held by its sag alone, as the pin's `mesher::sag::refine` holds every
    // triangle (the pin's display plan reads no fold). Such a triangle stands as it is, not
    // leaning: the pin mends none, so [`refine`]'s unfold is not asked of it (as a sampled
    // grid's fold under its floor, [`crate::grid`]). Over a ring chord on a thin tube
    // (SolidCraft's `issue_851`, tube 0.001 on a ring of 21) the triangles across the tube face
    // away however finely they are cut, so each one failing took a centroid every round.
    let facing_away = up <= 0.0;
    if facing_away && !rules.folds {
        return Err(Miss::new(Check::Fold));
    }
    let sag = crate::sampled::sag_read(
        surface,
        t,
        None,
        Some(sides),
        None,
        &crate::sampled::SIDE_AT,
    )
    .ok_or(Miss::new(Check::Unresolved))?;
    let seen = |x: f64| x / crate::sampled::SEEN;
    let holds = within(seen(sag.bend));
    if holds && facing_away {
        folded.get_or_init(|| ());
    }
    holds
        .then(|| Held {
            sag: seen(sag.shown).max(sag.edge),
            leans: !facing_away && leans(up, n),
        })
        .ok_or_else(|| Miss::over(Check::SampledChord, seen(sag.bend), rules.chord))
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

/// A curved use of a loop: its curves, the index of its first point, its edge's parameters in
/// the loop's sense from there, and how far the edge is recorded to stand off the face, in
/// millimetres. `None` states no length ([`scx_num::cert::Recorded::stated`], or no record,
/// which is no proof that the edge is exact there: 01 §2.1).
type Chain<'a> = (Along<'a>, usize, Vec<f64>, Option<f64>);

/// Gathers `face`'s boundary into `s`: each loop's ring of points (a pole's line cut into
/// `pole_steps(from, to)` steps, rounded up), its segments, and the poles marked; `zone` is the
/// resolution's. Returns the largest chord of the edges' polylines.
#[allow(clippy::too_many_arguments)]
pub(crate) fn gather(
    mesh: &Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    s: &mut Points,
    zone: f64,
    pole_steps: &dyn Fn(Point2, Point2) -> f64,
    budget: &mut Budget,
    stop: &Stop,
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
        let mut chains: Vec<Chain<'_>> = Vec::new();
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
                            let off = u.bound().and_then(scx_num::cert::Recorded::stated);
                            let off = off.map(|acc| acc.length().mm());
                            chains.push(((edge_curve, curve), s.uv.len(), along, off));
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
        strips(s, from, to, &chains, face.surface(), zone);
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
            0 => {}
            1 => s.point_loops.push(from as u32),
            // Two points (a loop out along a straight edge and back, as a union leaves where a
            // wall touches the other solid along a line, PF4305) are a slit: its side given
            // both ways, the face on both sides of it, as the pin's `cdt::slits` reads a side
            // a loop runs along twice.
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
    s.holes_beside_outer([domain.u.period(), domain.v.period()], budget, stop)
        .map_err(|e| e.on(face_index(id)))?;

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
    s.weld(Near::of(face.surface(), zone)).ok_or_else(lost)?;

    Ok(chord)
}

/// The points' state before shaping ([`Points::mark`]).
#[derive(Clone)]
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

/// Readings kept across a mend of folds ([`refine`]), keyed by the corners' places
/// ([`placed_key`]).
type Kept = HashMap<[u64; 6], Held, crate::memo::WordState>;

/// The `uv` of a turned triangle's corners ([`turned`]), bit for bit; `None` for an index out
/// of range.
fn placed_key(s: &Points, (a, b, c): (u32, u32, u32)) -> Option<[u64; 6]> {
    let at = |k: u32| s.uv.get(k as usize).copied();
    let (p, q, r) = (at(a)?, at(b)?, at(c)?);
    Some([p.x, p.y, q.x, q.y, r.x, r.y].map(f64::to_bits))
}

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

/// A cap on [`refine`]'s points (the thinned grid's bound site,
/// [`Owed::ThinnedGrid`](scx_num::cert::Owed::ThinnedGrid), row PF4324): it adds at most
/// `most` points to the face, in at most [`ROUNDS`] rounds, and then keeps the face's last
/// triangulation, a triangle past the chord included, instead of refusing it; each triangle
/// left failing is then read by `measure` for the sag the face shows.
pub(crate) struct Capping<'a> {
    pub(crate) most: usize,
    pub(crate) measure: &'a dyn Fn(&Corners) -> Option<f64>,
}

/// How a face [`refine`] meshed under a [`Capping`] ended.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Over {
    /// The most its triangles were read off the surface, those left failing included.
    pub(crate) sag: f64,
    /// The cap ended its rounds with a triangle still failing.
    pub(crate) capped: bool,
    /// The triangles left failing whose sag could not be read.
    pub(crate) unmeasured: usize,
    /// The mark of the bound site that capped it.
    pub(crate) basis: Option<Basis>,
}

/// A face's triangulation kept from round to round of [`refine`] while a round only adds its
/// centroids (row PF2823) or halves crease sides (PF2902): the triangulation itself, the
/// triangles read so far that passed with their readings, and the points placed.
#[derive(Default)]
struct Live {
    /// Absent for a strip, whose sides are split in place.
    cdt: Option<Arc<Triangulation>>,
    /// Triangles that passed the bound, each turned to start at its least corner ([`turned`]),
    /// with its reading.
    passed: Passed,
    /// The points placed, made the first round that adds any.
    placed: Option<Placed>,
    /// This round's triangles that passed, taken into `passed` once the round adds points (a
    /// face done in one round keeps no map). Keep the original corner order
    /// for display history and turn only when entering a refinement map.
    fresh: Vec<([u32; 3], Held)>,
    /// The boundary's sides ([`boundary_sides`]), read once: a round adds no segment.
    boundary: Option<Vec<[u32; 2]>>,
}

impl Live {
    fn accept(&mut self) {
        self.passed
            .extend(self.fresh.drain(..).map(|(t, h)| (turned(t), h)));
    }
}

/// The parameter the straight lines of `surface` run along, all of one direction: a cylinder's
/// `v`, and that of a spline swept along a line, to within `most`. `None` for any other.
fn ruled_along(surface: &Surface, most: f64) -> Option<ParamAxis> {
    match surface {
        Surface::Cylinder(_) => Some(ParamAxis::V),
        Surface::Nurbs(net) => {
            net.extrusion_within(most)?;
            // As [`NurbsSurface::ruling_pairs`] reads the net: two rows first.
            Some(
                if net.degree(ParamAxis::U) == 1 && net.points().nrows() == 2 {
                    ParamAxis::U
                } else {
                    ParamAxis::V
                },
            )
        }
        _ => None,
    }
}

/// A single unconstrained ring round a wall of parallel straight lines ([`ruled_along`]), still
/// in boundary order, and the parameter those run along.
fn wall_ring(s: &Points, surface: &Surface) -> Option<(usize, ParamAxis)> {
    let n = s.uv.len();
    if n < 4
        || s.pole.contains(&true)
        || s.rings.as_slice() != [(0, n)]
        || s.order.len() != n
        || s.segments.len() != n
        || !s.guides.is_empty()
        || !s.apart.is_empty()
        || !s.creases.is_empty()
        || !s.across.is_empty()
        || s.shape.is_some()
        || !s.fans.is_empty()
        || !s.strips.is_empty()
        || s.order.iter().enumerate().any(|(i, &k)| k as usize != i)
        || s.segments
            .iter()
            .enumerate()
            .any(|(i, &[a, b])| a as usize != i || b as usize != (i + 1) % n)
    {
        return None;
    }
    // Asked last: it reads a spline's whole net.
    Some((n, ruled_along(surface, s.tol)?))
}

/// Whether the NURBS face gathered in `s` is a wall of parallel straight lines whose two rims
/// alone make it, joined by a strip ([`ruled_strip`], the pin's `mesher::grid::strip`), every
/// triangle of it within `bound`: then it takes no lattice. Else (a side longer than asked, rims
/// sampled too unlike) it is meshed as any other.
pub(crate) fn is_strip(
    s: &mut Points,
    surface: &Surface,
    chart: &Chart,
    bound: &dyn Fn(&Corners) -> Option<Held>,
) -> bool {
    if wall_ring(s, surface).is_none() {
        return false;
    }
    s.xy.clear();
    s.xy.extend(s.uv.iter().map(|p| chart.xy(*p)));
    paired_rims(s, surface)
        .or_else(|| ruled_strip(s, surface))
        .is_some_and(|strip| {
            let holds = |t: &[u32; 3]| corners(s, *t).is_some_and(|c| bound(&c).is_some());
            strip.iter().all(holds)
        })
}

/// A closed band has one point on each rim per station. The seam
/// closes the last panel onto the first. Only these two stations
/// coincide in space, one full period apart on the chart.
fn paired_rims(s: &Points, surface: &Surface) -> Option<Vec<[u32; 3]>> {
    let (n, along) = wall_ring(s, surface)?;
    if n < 10 || !n.is_multiple_of(2) || along != ParamAxis::V {
        return None;
    }
    let count = n / 2 - 1;
    let at = |i: usize| s.uv.get(i % n).copied();
    let id = |i: usize| s.mesh.get(i % n).copied().flatten();
    let period = surface.domain().u.period()?;
    // The two rim pcurves can differ in the last bits of u.
    // The panel tests below use the original points throughout.
    let noise = 32. * f64::EPSILON * period;
    let mut start = None;
    for i in 0..n {
        let p = at(i)?;
        let q = at(i + 1)?;
        if (p.x - q.x).abs() <= noise && p.y > q.y {
            start = Some(i);
            break;
        }
    }
    let top = start?;
    let pair = |k: usize| ((top + 1 + k) % n, (top + n - k) % n);
    let (a, b) = pair(0);
    let (z, y) = pair(count);
    if id(a)? != id(z)?
        || id(b)? != id(y)?
        || (at(z)?.x - at(a)?.x - period).abs() > noise
        || (at(y)?.x - at(b)?.x - period).abs() > noise
    {
        return None;
    }
    let mut keys = Vec::with_capacity(n - 2);
    let mut tris = Vec::with_capacity(n - 2);
    for k in 0..count {
        let (i, j) = pair(k);
        let (p, q) = pair(k + 1);
        let (u, v, r, t) = (at(i)?, at(j)?, at(p)?, at(q)?);
        if (u.x - v.x).abs() > noise
            || (r.x - t.x).abs() > noise
            || u.y >= v.y
            || r.y >= t.y
            || u.x.max(v.x) >= r.x.min(t.x)
            || r.x.max(t.x) - u.x.min(v.x) >= period / 2.
        {
            return None;
        }
        keys.extend([id(i)?, id(j)?]);
        let xy = |x: usize| s.xy.get(x).copied();
        if !scx_num::predicates::orient2d(xy(i)?, xy(p)?, xy(j)?).is_gt()
            || !scx_num::predicates::orient2d(xy(j)?, xy(p)?, xy(q)?).is_gt()
        {
            return None;
        }
        tris.extend([
            [i as u32, p as u32, j as u32],
            [j as u32, p as u32, q as u32],
        ]);
    }
    keys.sort_unstable();
    if keys.windows(2).any(|p| matches!(p,[a,b] if a==b)) {
        return None;
    }
    Some(tris)
}

/// The end of a wall's ring of `n` points on its least `x` (its greatest where `greatest`) that
/// takes several segments: the ring's points within 1e-9 of its width of that `x` (the pin's
/// `grid::tie`), if they follow one another, down the left end or up the right one. The first
/// and how many segments.
fn end_run(
    n: usize,
    at: &dyn Fn(usize) -> Option<Point2>,
    greatest: bool,
) -> Option<(usize, usize)> {
    let sign = if greatest { -1.0 } else { 1.0 };
    let x = |i: usize| at(i).map(|p| sign * p.x);
    let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..n {
        let x = x(i)?;
        (least, most) = (least.min(x), most.max(x));
    }
    let tie = least + (most - least) * 1e-9;
    let on = |i: usize| x(i % n).is_some_and(|x| x <= tie);
    let mut starts = (0..n).filter(|&i| on(i) && !on(i + n - 1));
    let (start, None) = (starts.next()?, starts.next()) else {
        return None;
    };
    let count = (1..n).take_while(|&k| on(start + k)).count();
    let falls = |k: usize| Some(sign * (at(start + k)?.y - at(start + k + 1)?.y) > 0.0);
    (count > 0 && (0..count).all(|k| falls(k) == Some(true))).then_some((start, count))
}

/// Join the two runs of a wall of parallel straight lines in increasing u (or v, where the lines
/// run along u). Delaunay
/// can put all three corners on one sloping rim and span many chord
/// steps. Between the two runs a triangle need only span one step.
/// Each end joins the two extreme u values by one segment, or by several on one line
/// ([`end_run`]), whose points are fanned to the first corner past it. No chord
/// reading enters the choice of triangulation.
fn ruled_strip(s: &Points, surface: &Surface) -> Option<Vec<[u32; 3]>> {
    let (n, along) = wall_ring(s, surface)?;
    let turned = along == ParamAxis::U;
    // Lines along u: the ring is walked backwards on swapped axes, where it runs counter-clockwise
    // as it does forwards on its own.
    let place = |i: usize| if turned { (n - i % n) % n } else { i % n };
    let at = |i: usize| {
        let p = s.xy.get(place(i)).copied()?;
        Some(if turned { Point2::new(p.y, p.x) } else { p })
    };
    // Two copies of a seam may differ in u but share a mesh point.
    let mut ids = s.mesh.iter().copied().collect::<Option<Vec<_>>>()?;
    ids.sort_unstable();
    if ids.windows(2).any(|w| matches!(w, [p, q] if p == q)) {
        return None;
    }
    // An end is a single side, its two corners farther out than both
    // neighbours (separate edge samples need not give exactly the same
    // u on a ruling), or a run of them. The walks check the whole runs.
    let mut left = None;
    let mut right = None;
    for i in 0..n {
        let p = at(i)?;
        let q = at(i + 1)?;
        let before = at(i + n - 1)?.x;
        let after = at(i + 2)?.x;
        if p.y > q.y && p.x.max(q.x) < before.min(after) {
            left = Some((i, 1));
        }
        if p.y < q.y && p.x.min(q.x) > before.max(after) {
            right = Some((i, 1));
        }
    }
    let (start, over) = end_run(n, &at, false).or(left)?;
    let (right, beyond) = end_run(n, &at, true).or(right)?;
    let end = start + (right + n - start) % n;
    // The lower run is `first..=end`, the upper `last..=start + n`, walked down.
    let (first, last) = (start + over, end + beyond);
    let mut a = first;
    let mut b = start + n;
    if a >= end || b <= last {
        return None;
    }
    let mut result = Vec::with_capacity(n - 2);
    let mut push = |i: usize, k: usize, j: usize| -> Option<()> {
        if !scx_num::predicates::orient2d(at(i)?, at(k)?, at(j)?).is_gt() {
            return None;
        }
        let (i, k, j) = (place(i), place(k), place(j));
        let t = if turned { [i, j, k] } else { [i, k, j] };
        result.push(t.map(|x| x as u32));
        Some(())
    };
    while a < end || b > last {
        let (i, j) = (a, b);
        let k = if b == last || (a < end && at(a + 1)?.x <= at(b - 1)?.x) {
            a += 1;
            a
        } else {
            b -= 1;
            b
        };
        let from = if k == a { i } else { j };
        if at(k)?.x <= at(from)?.x {
            return None;
        }
        if (i, j) == (first, start + n) {
            // The left end's segments, all seen from the first corner past it.
            for x in start..first {
                push(x + 1, k, x)?;
            }
        } else if (a, b) == (end, last) {
            // The right end's, from the last corner before it.
            for x in end..last {
                push(from, x, x + 1)?;
            }
        } else {
            push(i, k, j)?;
        }
    }
    Some(result)
}

/// Triangulates the gathered points `s` in the plane `chart`, adding the centroid
/// of every triangle `bound` fails until all pass (each triangle's [`Corners::rim`] marked
/// where `rims`), then, when `s` is shaped, the points of
/// [`crate::shape`] until every triangle holds the angle or its rounds end, and writes the
/// triangles onto `mesh`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn refine(
    mesh: &mut Mesh,
    face: Face<'_>,
    s: &mut Points,
    chart: &Chart,
    chord: Length,
    bound: &dyn Fn(&Corners) -> Result<Held, Miss>,
    side: &SideFails<'_>,
    comparisons: Option<&Comparisons>,
    rims: bool,
    zone: f64,
    stored: Option<&Stored<'_>>,
    fallback: Option<&LayRows<'_>>,
    cap: Option<&Capping<'_>>,
    keep_folds: bool,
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
        // entry was public, any other cause (`Lost`, `Parity`, `NotFinite`, `TooFar`, `TooLarge`,
        // `NoSuchPoint`) is the triangulation's fault.
        _ => lost(),
    };
    let surface = face.surface();
    // A torus bounded apart ([`Rules::is_apart`]).
    let narrow = matches!(surface, Surface::Torus(t) if tighter_round_axis(t));
    let has_pole = s.pole.contains(&true);
    // A spline or procedural face that closes on a point: beside it the rows shrink with the
    // distance to the point while the wall bends as much along them, so a long triangle folds.
    // Its centroid makes others as long; its longest side halved ends it (PF11286). Not in a
    // shaped mesh, whose poles are capped by fans ([`crate::cap`]).
    let pointed = !rims
        && cap.is_none()
        && s.fan.is_none()
        && has_pole
        && matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
    let taper = pointed || !rims && cap.is_none() && positive_round(surface);
    let mut tris;
    let mut worst: f64;
    let mut round = 0;
    let mut turning = 0;
    // The points a pointed face's first turn added.
    let mut walking = None;
    // Under a cap the failing triangles' sides are split in place ([`split_sides`]), but on a
    // face with a pole (whose middles, taken off the pole, may fall on an edge through it and
    // leave the first triangulation's slivers there) or one shaped after (which reads a
    // Delaunay triangulation): those take points into the triangulation, as before.
    // So are a sampled spline face's (`rims`) without a cap (PF8206): in the Delaunay
    // triangulation a centroid turned the lattice's next cell into a triangle two columns long,
    // which failed in its turn, a column a round along a wall, past the rounds.
    let spline = rims && matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
    // A crease is a fixed segment of the chart. Retriangulate
    // around its newly placed points: blindly bisecting interior
    // diagonals can repeat the same inverted wedge on both halves.
    let in_place = (cap.is_some() || spline)
        && (!spline || s.creases.is_empty())
        && s.shape.is_none()
        && !has_pole;
    // On a sampled patch held by creases the in-place strip path is
    // unavailable. A failed chord can survive a long chain of centroid
    // insertions. Bisect the longest non-boundary side instead. Retain
    // every edge, crease and triangulation check of the regular walk.
    let bisect = spline
        && !in_place
        && cap.is_none()
        && !s.creases.is_empty()
        && s.guides.is_empty()
        && s.shape.is_none()
        && !has_pole;
    let mut unfolds = 0;
    let mut leaning: Vec<[u32; 3]> = Vec::new();
    let mut cuts: Vec<[u32; 2]> = Vec::new();
    // The crease sides folded triangles stand on, to halve ([`faces_away`]).
    let mut halve: Vec<[u32; 2]> = Vec::new();
    // Read only of a face with a pole ([`along_ruling`]).
    let size = if has_pole {
        s.at.iter().fold(0.0, |m: f64, p| {
            m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
        })
    } else {
        0.0
    };
    // The poles of a face of a shaped mesh ([`TessSpec::pole_angle`]), itself shaped or held to
    // the chord alone, are capped by fans its rounds keep ([`crate::cap`]): a triangle
    // of one passes as every other must. A face with a cap not made yet is not shaped this time:
    // it is meshed again once its edges are cut, and shaping toward an uncapped pole, where
    // `uv` crowds, only adds points.
    let mut shaping = s.shape;
    if let Some(min) = s.fan
        && s.fans.is_empty()
        && has_pole
    {
        let holds = |c: &Corners| {
            let [a, b, cc] = c.at;
            let longest = (b - a)
                .length()
                .max((cc - b).length())
                .max((a - cc).length());
            longest <= zone || (bound(c).is_ok() && !along_ruling(c, longest, size, surface))
        };
        if !crate::cap::fan_poles(s, surface, min, chord.mm(), &holds).ok_or_else(lost)? {
            shaping = None;
            // Past the cut rounds no cap comes (a tip whose fan folds however small it is, as a
            // slender horn's): the face stays unshaped, and that is what limited it (PF11286).
            if !s.cut_folds {
                s.limit(crate::ShapeLimit::Rounds);
            }
        }
    }
    // A cusp strip whose edges' points do not yet face each other is meshed once they do
    // ([`Strip`]): its cuts are asked, and the face is meshed again from the edges cut. Past the
    // cut rounds it is meshed as it is.
    // The cusp strips' unresolved parts are never cut, from this face or any other.
    let found = unresolved(s);
    if !found.is_empty() {
        s.unresolved.extend(found);
        s.unresolved.sort_unstable();
        s.unresolved.dedup();
    }
    if s.cut_folds {
        let asked = stations(s, zone);
        if !asked.is_empty() {
            s.stations.extend(asked);
            s.awaiting.push(id);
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
        bound: &|c| bound(c).ok(),
        side,
        rims,
        zone,
        size,
        surface,
        stored,
    };
    // The readings of the triangles that passed, kept across a mend of the folds by their
    // corners' places ([`placed_key`]): the mend moves or takes out a few points, and every
    // triangle not touching them reads as before. Read again, a patch's 27k triangles were read
    // over once per mend (PF4069: 190G instructions for a corner-patched body at 0.00074, 89G
    // kept).
    let mut kept = Kept::default();
    let mut crease_reuse = Passed::default();
    // Under a cap ([`Capping`], the thinned grid's bound site): the points the face had before
    // any was added, the triangles of the last round read that failed, and whether the cap
    // ended the rounds.
    let seeds = s.uv.len();
    let mut initial = s.interior.checks.take();
    let mut pass = comparisons.and_then(|_| history::Pass::take(s, &mut initial, size));
    if comparisons.is_none() && initial.as_ref().is_some_and(|x| x.has_patch()) {
        pass = history::Pass::take(s, &mut initial, size);
    }
    let mut failing: Vec<[u32; 3]> = Vec::new();
    let mut capped;
    'mesh: loop {
        live = None;
        capped = false;
        loop {
            stop.check()?;
            let sections = s.sections.take();
            let panels = sections
                .as_ref()
                .map(|r| {
                    let check = || Ok(stop.check()?);
                    s.on_share(face, budget, |s, share| {
                        r.join(s, surface, share, &mut Poll::new(&check), &lost)
                    })
                })
                .transpose()?;
            s.keep_surface_points();
            if spline && round == 0 && unfolds == 0 {
                s.prime_wire(surface);
            }
            let held = live
                .as_ref()
                .and_then(|l| l.cdt.as_ref())
                .map_or(0, |cdt| cdt.len());
            if live.is_none() {
                s.xy.clear();
            }
            s.xy.extend(
                s.uv.get(held..)
                    .unwrap_or_default()
                    .iter()
                    .map(|p| chart.xy(*p)),
            );
            if u32::try_from(s.xy.len()).is_err() {
                return Err(TessError::Refused(TessRefusal::FaceTooFine {
                    face: face_index(id),
                    needed: s.xy.len() as f64,
                }));
            }
            // perf: join a straight wall's two monotone rims before triangulating.
            // A sloping rim can give Delaunay a long chord on the rim alone.
            // Keep the strip even where a rung needs splitting.
            let l = live.get_or_insert_default();
            let tiled = if panels.is_none()
                && spline
                && in_place
                && cap.is_none()
                && round == 0
                && unfolds == 0
                && matches!(chart, Chart::Warped(_))
            {
                display_panel(s, budget)?
            } else {
                None
            };
            let panel = tiled.is_some();
            tris = if let Some(core) = panels.or(tiled) {
                core
            } else if let Some(cdt) = l.cdt.as_mut() {
                s.advance(cdt, budget).map_err(failed)?;
                s.chart_triangles(cdt).map_err(failed)?
            } else if let Some(strip) = paired_rims(s, surface).or_else(|| ruled_strip(s, surface))
            {
                fallback = None;
                budget.charge(strip.len() as u64)?;
                strip
            } else {
                let cdt = l.cdt.insert(s.initial(budget).map_err(failed)?);
                s.chart_triangles(cdt).map_err(failed)?
            };
            let strip = !panel && l.cdt.is_none();
            // A sampled grid's warped frame has [`lay_ears`] instead.
            if !strip && !rims && matches!(chart, Chart::Warped(_)) {
                let right = |c: &Corners| turns_left(c.uv) && !faces_away(c, surface);
                let wrong = |t: [u32; 3]| {
                    !pole_pair(s, t)
                        && corners(s, t).is_some_and(|c| !right(&c) && bound(&c).is_err())
                };
                let new = |t: [u32; 3]| !l.passed.contains_key(&turned(t));
                let held = turn_right(s, &mut tris, &new, &wrong, &right, budget, stop, &lost)?;
                // As for a failing triangle below, whose own side it is.
                if round > 0 && cap.is_none() && s.cut_folds {
                    for t in held {
                        stop.check()?;
                        let on = l.boundary.get_or_insert_with(|| boundary_sides(s));
                        chords_past(s, surface, on, t, zone, &mut cuts).ok_or_else(lost)?;
                    }
                }
            }
            if spline && in_place && !strip {
                lay_ears(s, &mut tris, surface, stop, &lost)?;
            }
            // A restarted walk can shift points or edit constrained sides.
            // Keep the first walk only while each round appends points.
            if held == 0
                && pass.as_ref().is_some_and(history::Pass::started)
                && let Some(v) = pass.take()
            {
                v.finish(s);
            }
            if let Some(v) = pass.as_mut()
                && v.extend(s).is_none()
            {
                pass = None;
            }
            let mut added = Vec::new();
            // A whole row can ask for the same two rail cuts at each
            // column. Keep one request per wire segment as we go.
            let mut shared = BTreeSet::new();
            let mut blocked = false;
            // Whether every failure is a fold to mend by inner bisection.
            let mut only_away = true;
            // Whether a fold's inner side was halved.
            let mut halved = false;
            let mut crease_sides = None;
            worst = 0.0;
            leaning.clear();
            failing.clear();
            tris.retain(|t| !pole_pair(s, *t));
            tris.extend_from_slice(&s.fans);
            // Match only the first triangulation, before refinement can
            // split sides, move points or change boundary membership.
            let mut record = initial.take();
            let mut writer = record.as_mut().and_then(Arc::get_mut);
            let earlier = writer
                .as_ref()
                .and_then(|w| w.match_rows(s.interior.previous.as_deref()?));
            let cached = !l.passed.is_empty() || !kept.is_empty();
            if !cached {
                l.fresh.reserve(tris.len());
            }
            let previous_crease = core::mem::take(&mut crease_reuse);
            let assist = s.assist.take().filter(|_| {
                !cached
                    && ((stored.is_some() && regular_round(surface))
                        || (rims && comparisons.is_some() && stored.is_none()))
            });
            if let Some(help) = assist.as_ref() {
                help.start(s, &tris, stored.is_some() && regular_round(surface));
            }
            for (ti, t) in tris.iter().enumerate() {
                // perf: a load per 1,024 triangles; one pass can have millions.
                if ti % sections::BLOCK == 0 {
                    stop.check()?;
                }
                // A triangle read in an earlier round of this triangulation passed then, and
                // its reading is a function of its corners (and of the boundary's sides,
                // which a round does not change).
                let [t0, t1, t2] = *t;
                if !previous_crease.is_empty()
                    && pass.is_none()
                    && writer.is_none()
                    && let Some(&h) = previous_crease.get(&(t0, t1, t2))
                {
                    l.fresh.push((*t, h));
                    worst = worst.max(h.sag);
                    if h.leans {
                        leaning.push(*t);
                    }
                    continue;
                }
                if cached {
                    let key = turned(*t);
                    let known = l.passed.get(&key).copied().or_else(|| {
                        let h = kept.get(&placed_key(s, key)?).copied()?;
                        l.fresh.push((*t, h));
                        Some(h)
                    });
                    if let Some(h) = known {
                        worst = worst.max(h.sag);
                        if h.leans {
                            leaning.push(*t);
                        }
                        continue;
                    }
                }
                let decision = if let (Some(v), Some(tests)) = (pass.as_mut(), comparisons) {
                    let (reading, interval) =
                        if let Some(hit) = v.get(*t).or_else(|| assist.as_ref()?.lookup(ti, *t)) {
                            hit
                        } else {
                            // A cone may reject a midpoint before a tighter
                            // bound passes. Keep both tests with this triangle.
                            tests.reset();
                            let read = reader.read(s, *t, &mut l.boundary).ok_or_else(lost)?;
                            (read, tests.limits())
                        };
                    v.keep(*t, &reading, interval);
                    reading
                } else if let Some(v) = pass.as_mut() {
                    let read = if let Some((hit, _)) = v.get(*t) {
                        hit
                    } else {
                        reader.read(s, *t, &mut l.boundary).ok_or_else(lost)?
                    };
                    v.keep(*t, &read, crate::sampled::Limits::default());
                    read
                } else if let (Some(old), Some(w)) = (&earlier, writer.as_mut())
                    && let Some(h) = old.lookup(w, *t)
                {
                    w.hits += 1;
                    Read::Holds(h)
                } else if let Some((hit, _)) = assist.as_ref().and_then(|h| h.lookup(ti, *t)) {
                    hit
                } else {
                    reader.read(s, *t, &mut l.boundary).ok_or_else(lost)?
                };
                match decision {
                    Read::Holds(h) => {
                        l.fresh.push((*t, h));
                        worst = worst.max(h.sag);
                        if h.leans {
                            leaning.push(*t);
                        }
                    }
                    Read::Cut(k) => {
                        if !s.cut_folds || sections.is_some() {
                            failing.push(*t);
                        }
                        cuts.extend(k);
                    }
                    Read::Fails => {
                        if let Some(r) = &sections {
                            // A centroid separates aligned stations and leaves the
                            // failing diagonal. Divide the panel at its shared edges.
                            let mut needed = r.cuts(s, ti, zone).peekable();
                            // One uncuttable panel can end this pass. Read all
                            // the misses before naming the worst one (#934).
                            blocked |= needed.peek().is_none();
                            failing.push(*t);
                            shared.extend(needed);
                            continue;
                        }
                        if strip {
                            failing.push(*t);
                            continue;
                        }
                        // Retain the rejected cells if this can be the last pass.
                        if cap.is_some() || !s.cut_folds || round >= ROUNDS {
                            failing.push(*t);
                        }
                        let mut c = corners(s, *t).ok_or_else(lost)?;
                        if cap.is_some() {
                            // Its boundary sides (an edge's or a crease's segments), which no
                            // point inside splits.
                            let on = l.boundary.get_or_insert_with(|| boundary_sides(s));
                            c.rim = [(t0, t1), (t1, t2), (t2, t0)]
                                .map(|(p, q)| on.binary_search(&[p.min(q), p.max(q)]).is_ok());
                        }
                        // Under the cap (PF4476), as the pin's `mesher::sag::refine`: a
                        // triangle whose sides inside the face are all too short to split is
                        // kept as it is, what it misses by coming from its boundary sides (an
                        // edge's sampling holds them) or from a bend no point mends.
                        if cap.is_some() && inner_sides_short(&c, chord.mm()) {
                            continue;
                        }
                        // An interior point cannot shorten a fixed chord.
                        // When a failing triangle already has an interior
                        // corner closer than the boundary side's sag,
                        // bisect that side on both incident faces.
                        // The wire shares unresolved segments across faces.
                        // Check the candidate segment in shape::cuttable,
                        // since another strip may be on a different face.
                        // perf: a face that stays refused beside such a strip runs the cut
                        // rounds before it is (up to 0.5% more instructions on three NURBS
                        // walls at a minimum angle); a mesh that was whole costs the same.
                        if round > 0 && cap.is_none() && s.cut_folds {
                            let on = l.boundary.get_or_insert_with(|| boundary_sides(s));
                            chords_past(s, surface, on, *t, zone, &mut cuts).ok_or_else(lost)?;
                        }
                        // A fold against a crease needs the chord split (PF2880). The same
                        // obstruction can persist on a forward-facing patch after a centroid
                        // round: more centroids approach the chord without changing it.
                        // Only split when the sag exceeds the opposite corner's distance
                        // from the chord. Farther away, splitting can multiply folds (PF2901).
                        let mut held = false;
                        if !s.creases.is_empty()
                            && ((round > 0 && cap.is_none()) || faces_away(&c, surface))
                        {
                            let sides = crease_sides.get_or_insert_with(|| crease_keys(s));
                            for ((p, q), r) in [((t0, t1), 2), ((t1, t2), 0), ((t2, t0), 1)] {
                                if sides.binary_search(&[p.min(q), p.max(q)]).is_ok()
                                    && sags_past(s, surface, [p, q], c.at.get(r).copied())
                                        .ok_or_else(lost)?
                                {
                                    halve.push([p.min(q), p.max(q)]);
                                    held = true;
                                }
                            }
                        }
                        if !held {
                            // Round a hole far under the chord the inner equator is nearly a
                            // pole: a triangle from a point there to two of one meridian stands
                            // edge on to the surface, and its centroid makes another. Its
                            // longest side inside the face is halved instead (PF8585: a foot of
                            // hole 0.0001 of its tube was refused past the rounds).
                            // At the small end of a varying round a fold can walk along the
                            // rim one cell per centroid. Bisect its long inner side too, only
                            // on a fold at the middle where the grid checks it (#701).
                            let away = (taper && faces_away(&c, surface))
                                || (narrow && {
                                    let [p, q, r] = c.at;
                                    !faces_at_corners(surface, &c, (q - p).cross(r - p))
                                });
                            only_away &= away;
                            halved |= away || bisect;
                            if away || bisect {
                                let on = l.boundary.get_or_insert_with(|| boundary_sides(s));
                                c.rim = [(t0, t1), (t1, t2), (t2, t0)]
                                    .map(|(p, q)| on.binary_search(&[p.min(q), p.max(q)]).is_ok());
                            }
                            let side = (away || bisect || (cap.is_some() && !in_place))
                                .then_some(())
                                .and_then(|()| longest_inner(&c))
                                .map(|i| match i {
                                    0 => [t0, t1],
                                    1 => [t1, t2],
                                    _ => [t2, t0],
                                });
                            // Split a constrained crease through the CDT, keeping
                            // the segment on both sides, never as a free point.
                            if bisect && let Some([a, b]) = side {
                                let key = [a.min(b), a.max(b)];
                                let on = crease_sides.get_or_insert_with(|| crease_keys(s));
                                if on.binary_search(&key).is_ok() {
                                    halve.push(key);
                                    continue;
                                }
                            }
                            added.push(match side {
                                Some(e) => side_middle(s, e).ok_or_else(lost)?,
                                None if rims => centroid(c.uv),
                                None => centroid_in(chart, c.uv),
                            });
                        }
                    }
                }
            }
            if let Some(h) = assist {
                h.closed.store(true, Ordering::Relaxed);
            }
            if let Some(w) = writer {
                w.record(&l.fresh);
                s.interior.checks = record;
            }
            // Two failing triangles on one side both put its middle: once.
            if cap.is_some() || narrow || halved {
                added.sort_unstable_by_key(|g| (g.x.to_bits(), g.y.to_bits()));
                added.dedup();
            }
            // While the edges may be cut, the run is made again on those sides halved, this
            // face meshed as it is till then, as for a fold against the boundary.
            cuts.extend(shared);
            if blocked || (!s.cut_folds && !cuts.is_empty()) {
                return Err(refinement_error(id, s, &reader, &failing, bound, false));
            }
            if !cuts.is_empty() {
                cuts.sort_unstable();
                cuts.dedup();
                if let Some(r) = &sections {
                    let check = || Ok(stop.check()?);
                    s.on_share(face, budget, |s, share| {
                        share.allows(r.next_pass(s, &cuts, &mut Poll::new(&check))?)
                    })?;
                }
                s.splits
                    .extend(cuts.drain(..).map(|ends| Split { ends, at: 0.5 }));
                s.awaiting.push(id);
                // A section pass with a pending wire cut cannot be reused.
                // Do not write its triangles or compute their pole normals.
                if sections.is_some() {
                    return Ok(());
                }
                break 'mesh;
            }
            // Under a cap ([`Capping`]), past its points or rounds no point is added and no side
            // halved: the face is kept as it is (the pin's `mesher::sag::refine`, which stops at
            // `MAX_REFINE` with a triangle still over; the rounds' end too, as the pin's
            // refinement, which has none, would go on), its chords along an edge still split
            // apart, as the edge's other face asks.
            let room = cap.map(|c| c.most.saturating_sub(s.uv.len().saturating_sub(seeds)));
            if room == Some(0) || (room.is_some() && round >= ROUNDS) {
                capped = true;
            }
            if capped {
                halve.clear();
                added.clear();
            }
            if !halve.is_empty() {
                if let Some(v) = pass.take() {
                    v.finish(s);
                }
                halve.sort_unstable();
                halve.dedup();
                let first = s.uv.len();
                let cdt = l.cdt.as_mut().ok_or_else(lost)?;
                if cdt.len() != first {
                    return Err(lost());
                }
                // Re-read the rejected cells with the original boundary markings.
                let last = (round >= ROUNDS)
                    .then(|| refinement_error(id, s, &reader, &failing, bound, false));
                split(s, &halve, surface).ok_or_else(lost)?;
                // Each middle goes into the triangulation held, its side's segment made two
                // there (PF2902). A halved side is a segment no more, its halves are new, and
                // no other side stops or starts being one: a triangle still there has the
                // same corners and boundary sides, so the same reading, kept.
                for (&side, at) in halve.iter().zip(s.uv.get(first..).unwrap_or_default()) {
                    let xy = chart.xy(*at);
                    s.xy.push(xy);
                    Arc::make_mut(cdt).split(side, xy, budget).map_err(failed)?;
                }
                halve.clear();
                l.accept();
                l.boundary = None;
                // The other failing triangles' centroids go in with the halves, as they would
                // the round after; where one repeats a point, they are all left to that round.
                let mut placed = match l.placed.take() {
                    Some(mut p) => {
                        for at in s.uv.get(first..).unwrap_or_default() {
                            p.add(*at, chart);
                        }
                        p
                    }
                    None => Placed::of(s, chart),
                };
                if added.iter().all(|g| placed.add(*g, chart)) {
                    for g in added {
                        s.push(g, surface.point(g), None, false);
                    }
                    l.placed = Some(placed);
                }
                round += 1;
                if let Some(error) = last {
                    return Err(error);
                }
                continue;
            }
            if added.is_empty() && (!strip || failing.is_empty() || capped) {
                if s.apart.is_empty() || !split_apart(s, &tris, surface).ok_or_else(lost)? {
                    break;
                }
                live = None;
                round += 1;
                if round > ROUNDS && !capped {
                    return Err(refinement_error(id, s, &reader, &tris, bound, true));
                }
                continue;
            }
            // The first triangulation failing where a lattice was left out: lay it, once,
            // in place of the centroids.
            if let Some(lay) = fallback.take() {
                lay(s, budget)?;
                live = None;
                round += 1;
                continue;
            }
            // Under a cap the failing triangles' sides are split as the pin's
            // `mesher::sag::refine` splits them ([`split_sides`], PF4538), up to the cap's
            // points, in this triangulation: no point goes into the Delaunay one, which would
            // turn the lattice's cells, long along the way the face hardly bends, toward square
            // and ask for points both ways (de933's lofted wall f15: 79 117 triangles to meet
            // the chord against 9 847 split so; the pin's own wall 6 488).
            // The chords another face shares ([`split_apart`], the mend asked of this face) are
            // split first: the face is kept as [`split_sides`] leaves it, and a chord left whole
            // would stay a side of both faces' triangles (PF5275: a cylinder's wall and a cross
            // cylinder's touching it, both cutting the edge's corner by one triangle).
            if in_place && !s.apart.is_empty() && split_apart(s, &tris, surface).ok_or_else(lost)? {
                live = None;
                continue;
            }
            if in_place || strip {
                // In the first round, every triangle has just been read in
                // order. No map and no repeated failed reads are needed
                // while the split queue still has that exact ordering.
                let ordered = !cached && in_place && spline;
                if !ordered {
                    l.accept();
                }
                // A strip starts with just edge samples. Their measured
                // chord can be zero even when a rung needs refinement.
                let tol = if strip { s.tol } else { chord.mm() };
                let done = split_sides(
                    s,
                    &mut tris,
                    &reader,
                    &l.passed,
                    ordered.then_some(&l.fresh),
                    comparisons,
                    if comparisons.is_none() || spline {
                        pass.as_mut()
                    } else {
                        None
                    },
                    tol,
                    SplitWork {
                        id,
                        room,
                        flips: in_place && room.is_none(),
                        budget,
                        stop,
                    },
                )?;
                // As in the rounds above: a chord of an edge that sags past the corner of a
                // triangle left failing on it is halved, for both faces.
                if in_place && room.is_none() && !done.failing.is_empty() && s.cut_folds {
                    let on = boundary_sides(s);
                    for &t in &done.failing {
                        chords_past(s, surface, &on, t, zone, &mut cuts).ok_or_else(lost)?;
                    }
                    if !cuts.is_empty() {
                        cuts.sort_unstable();
                        cuts.dedup();
                        s.splits
                            .extend(cuts.drain(..).map(|ends| Split { ends, at: 0.5 }));
                        s.awaiting.push(id);
                        break 'mesh;
                    }
                }
                if room.is_none() && !done.failing.is_empty() {
                    // A long diagonal can face away from a regular patch
                    // even though its sag already meets the chord. When
                    // no local flip lays it down, refine its interior and
                    // rebuild the connectivity, then recheck the full net.
                    if in_place
                        && spline
                        && unfolds < UNFOLDS
                        && s.cut_folds
                        && recover_orientation(s, &done.failing, surface, chart) == Some(true)
                    {
                        unfolds += 1;
                        kept.clear();
                        continue 'mesh;
                    }
                    return Err(refinement_error(
                        id,
                        s,
                        &reader,
                        &done.failing,
                        bound,
                        false,
                    ));
                }
                worst = done.worst;
                leaning = done.leaning;
                failing = done.failing;
                capped = done.capped;
                break;
            }
            if let Some(room) = room {
                added.truncate(room);
            }
            // Folds can advance along the rim a cell or two at a time. Beside a pole they can
            // also multiply, each halved into more: on a pointed face a turn is free of the
            // rounds only while it adds no more points (repeated ones taken out, centroids
            // among them) than the first turn that came here did (PF11286).
            let walks = !pointed || added.len() <= *walking.get_or_insert(added.len());
            if (narrow || taper) && walks && only_away && turning < TURNS {
                turning += 1;
            } else {
                round += 1;
            }
            if round > ROUNDS {
                return Err(refinement_error(id, s, &reader, &failing, bound, false));
            }
            // A failing triangle flat in `uv` with a point at the middle of its long side (a
            // sliver beside a tangent cusp, the side halved before) has that point for its
            // centroid: added again it would repeat it, and no point added mends the face, folded
            // against its boundary (the TESS TANGENT CUSP ruling, PF727). Decided where the
            // triangulation would have refused the repeated point.
            l.accept();
            let placed = l.placed.get_or_insert_with(|| Placed::of(s, chart));
            if !added.iter().all(|g| placed.add(*g, chart)) {
                // Under the cap (PF4476) the face is kept as it is, as the pin's
                // `mesher::sag::refine` keeps every face it refines.
                if cap.is_some() {
                    // Its shared chords split first, as above.
                    if !s.apart.is_empty() && split_apart(s, &tris, surface).ok_or_else(lost)? {
                        live = None;
                        continue;
                    }
                    capped = true;
                    break;
                }
                // The first mend can leave a repeated centroid on a
                // sliver between disjoint trims. If the fold identified
                // cuttable boundary chords, shorten those on both faces
                // before declaring a cusp. The next wire must still
                // pass the full sag and fold checks.
                if unfolds > 0 && s.cut_folds && s.unresolved.is_empty() && !s.leaned.is_empty() {
                    s.splits.append(&mut s.leaned);
                    s.awaiting.push(id);
                    break 'mesh;
                }
                return Err(defect(TessDefect::Folded {
                    face: face_index(id),
                }));
            }
            for g in added {
                let at = pass
                    .as_ref()
                    .and_then(|v| v.point(g))
                    .unwrap_or_else(|| surface.point(g));
                s.push(g, at, None, false);
            }
        }
        if let Some(min) = shaping {
            // Shaped in place from the triangulation held to the chord in `uv` (the pin's
            // order: its shaping starts from the face's triangulation held to the sag). Where
            // shaping leaves a triangle off the chord, the face keeps that triangulation,
            // named unshaped (PF2851).
            let mut sh = crate::shape::Shaping {
                min,
                chart,
                zone,
                chord: s.tol,
                surface,
                held: s.joins.contains(&id),
                starts: crate::shape::Starts::default(),
            };
            // perf: a copy of the face's sides and fans once a shaped face, to put back
            // where shaping falls short.
            let mark = s.mark();
            let asked = s.splits.len();
            let named = s.limits.clone();
            let mut shaped = crate::shape::shape(s, &tris, &sh, &reader, budget, stop);
            // The flips join two sheets of a thin face: from the start again, held to the chord.
            // perf: a second shaping, on such a face only and once a mesh (PF11286).
            if matches!(shaped, Ok(crate::shape::Shaped::Joins)) {
                s.joins.insert(id);
                s.restore(mark.clone());
                s.splits.truncate(asked);
                s.limits = named;
                sh.held = true;
                shaped = crate::shape::shape(s, &tris, &sh, &reader, budget, stop);
            }
            if sh.starts.searched() {
                // The sampled search ran (site pending: under any mode), found or not.
                s.searched.push(face_index(id));
            }
            match shaped {
                Ok(crate::shape::Shaped::Done {
                    tris: t,
                    worst: w,
                    leaning: l,
                }) => (tris, worst, leaning) = (t, w, l),
                Ok(crate::shape::Shaped::Short | crate::shape::Shaped::Joins) => {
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
        // The display fold's decision site (PF4501,
        // [`Owed::SampledDisplayFold`](scx_num::cert::Owed::SampledDisplayFold)), its Sample
        // arm (`keep_folds`, [`crate::grid::Grids::folds`]): the pin's display plan mends no
        // fold (`mesher::plan_face` refines by `mesher::sag::refine` and flips, and reads no
        // fold), so the face is kept as it is, marked where a triangle of it folds. Mended,
        // each round took the face's whole triangulation again: PF3866's corner patches at the
        // display ladder's Ultra step 4 (chord 0.000736), 11 of 13k points each (PF4723).
        if keep_folds {
            s.folded |= !folded_among(s, &leaning).ok_or_else(lost)?.is_empty();
            break;
        }
        let segments = s.segments.clone();
        let same_candidates = if kept.is_empty()
            && spline
            && !s.creases.is_empty()
            && round == 0
            && s.uv.len() <= 4096
            && cap.is_none()
            && s.shape.is_none()
            && matches!(surface, Surface::Nurbs(_))
        {
            live.as_ref()
                .filter(|l| l.passed.is_empty())
                .map(|l| (s.uv.len(), boundary_sides(s), l.fresh.clone()))
        } else {
            None
        };
        kept = live.take().map_or_else(Kept::default, |l| {
            l.passed
                .into_iter()
                .chain(l.fresh.into_iter().map(|(t, h)| (turned(t), h)))
                .filter_map(|(k, h)| Some((placed_key(s, k)?, h)))
                .collect()
        });
        match unfold(s, &leaning, unfolds == 0, zone, chart, surface).ok_or_else(lost)? {
            Unfold::None => break,
            // Under the cap (PF4476) a face whose folds no mend clears is kept, folds and all:
            // the pin's display plan reads no fold (`mesher::sag::refine` keeps every face).
            Unfold::Repeats | Unfold::Stuck if cap.is_some() => {
                capped = true;
                break;
            }
            Unfold::Moved if cap.is_some() && unfolds >= UNFOLDS => {
                capped = true;
                break;
            }
            Unfold::Repeats if unfolds == 0 => {
                return Err(defect(TessDefect::Folded {
                    face: face_index(id),
                }));
            }
            Unfold::Moved if unfolds < UNFOLDS => {
                unfolds += 1;
                // A reading is its corners' and the boundary's sides': kept only while those are.
                if s.segments != segments {
                    kept.clear();
                    // A crease appears twice. Splitting it preserves
                    // every boundary flag if the single-use sides are
                    // unchanged. A longer chart means unfold appended
                    // points with split, never removed or moved one.
                    // Keep the exact ordered indices from this round
                    // only, without even a cyclic reordering of the sum.
                    if let Some((n, on, readings)) = same_candidates
                        && n < s.uv.len()
                        && on == boundary_sides(s)
                    {
                        crease_reuse = readings
                            .into_iter()
                            .map(|([a, b, c], h)| ((a, b, c), h))
                            .collect();
                    }
                }
            }
            Unfold::Moved | Unfold::Stuck | Unfold::Repeats => {
                // A midpoint already inserted by an earlier mend can
                // recur on a sliver still leaning on a boundary chord.
                // Ask the wire to split only the sides accepted by
                // shape::cuttable. An unresolved segment elsewhere is
                // independent. Recheck all folds on the revised wire.
                // Folded against the boundary: while the edges may be cut, the run is made
                // again on them halved, this face meshed as it is till then.
                if !s.cut_folds || s.leaned.is_empty() {
                    return Err(defect(TessDefect::Folded {
                        face: face_index(id),
                    }));
                }
                let asked = s.leaned.drain(..);
                s.splits.extend(asked);
                s.awaiting.push(id);
                break;
            }
        }
    }

    if let Some(v) = pass.take() {
        v.finish(s);
    }
    if let Some(min) = s.shape {
        // A temporary facet at an angle-constrained boundary may turn
        // inside its chart even though the retained ones do not. Refining
        // the transient one can keep inserting points forever. Inspect
        // the actual triangulation before accepting any of its facets.
        if rims && matches!(surface, Surface::Nurbs(_)) {
            let ends = Ends::new(surface);
            let mut boundary = None;
            for &t in &tris {
                stop.check()?;
                let (c, _) = reader.corners_of(s, t, &mut boundary).ok_or_else(lost)?;
                let [a, b, d] = c.at;
                let n = (b - a).cross(d - a);
                let normal = surface
                    .normal(middle(c.uv, c.pole), [Approach::Above; 2])
                    .ok_or_else(lost)?;
                let up = n.dot(normal.as_vec());
                if up > 0.0 && leans(up, n) && inside_turn(&ends, &c, n) {
                    // The same fold decision as for the neighbours above (PF4501).
                    // Shaping has already checked the chord. A Sample display
                    // keeps such a face and records it in PlanStats::folds_held.
                    if keep_folds {
                        s.folded = true;
                        continue;
                    }
                    return Err(defect(TessDefect::Folded {
                        face: face_index(id),
                    }));
                }
            }
        }
        unshaped(s, &tris, min, zone).ok_or_else(lost)?;
    }
    // A capped face's sag shown is the most measured over its triangles, those left failing
    // included (the pin's `mesher::sag::worst`), each read once more.
    if let Some(c) = cap {
        // perf: one more sag reading of each triangle left failing, only on a capped face.
        let mut unmeasured = 0;
        let capped = capped && !failing.is_empty();
        if capped {
            let mut boundary = None;
            for t in &failing {
                match reader
                    .corners_of(s, *t, &mut boundary)
                    .and_then(|(k, gap)| Some((c.measure)(&k)? + gap?))
                {
                    Some(sag) => worst = worst.max(sag),
                    None => unmeasured += 1,
                }
            }
        }
        s.over = Some(Over {
            sag: worst,
            capped,
            unmeasured,
            basis: None,
        });
    }
    let flip = crate::face::flipped(face);
    // The points before are the boundary's, those from here on the face's own.
    let normals_reader = std::sync::Mutex::new(crate::fast_jet::Reader::new(surface));
    let inner = mesh.positions.len();
    let from = mesh.triangles.len();
    // Pole corners whose limit the net refused: (triangle, mesh index), averaged at the end.
    let mut averaged: Vec<(usize, u32)> = Vec::new();
    s.averaged.clear();
    let mut leaning = leaning.into_iter().peekable();
    mesh.triangles.reserve(tris.len());
    // perf: each point's normal read once from each pair of sides it is read from (row
    // PF2729): a point is the corner of about six triangles, and on a procedural face each
    // read is the definition's jet. On a face with creases (`s.sided`) a corner is read from
    // the side its triangle is on, so those reads were made per triangle, half the display
    // mesh's jets on a degree 10 corner patch (PF4133). Only creased faces need four slots per point.
    let stride = if s.sided { 4 } else { 1 };
    let mut above = vec![None; s.uv.len() * stride];
    if !s.sided
        && let (Some(new), Some(prev)) = (&s.interior.checks, &s.interior.previous)
    {
        new.restore_normals(s, prev, &mut above);
    }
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
            let on_pole = s.pole.get(l).copied().unwrap_or(false) && !regular_round(surface);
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
                    normals_reader
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .normal(uv, sides)
                        .map(scx_num::vector3d::UnitVec3::as_vec)
                };
                // The same arguments give the same bits: the point's own `uv` from these
                // sides, read the first time a triangle asks.
                let k = usize::from(sides[0] == Approach::Below) * 2
                    + usize::from(sides[1] == Approach::Below);
                let slot = above.get_mut(if s.sided { l * 4 + k } else { l });
                read_once(slot, || NormalRead(read()))
                    .0
                    .or_else(|| corner_limit(surface, uv, g))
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
                // Read once for the triangle's sides (PF4030). perf: one surface normal for each
                // leaning triangle on the boundary.
                let surface = surface
                    .normal(g, [Approach::Above; 2])
                    .map(|m| if flip { -m.as_vec() } else { m.as_vec() });
                for [p, q] in sides(ids) {
                    let side = [p.min(q), p.max(q)];
                    if (side[1] as usize) < inner && s.sample(side).is_some() {
                        s.beside.push(Beside {
                            side,
                            normal,
                            face: id,
                            // The mesh holds a flipped face's corners turned over (below).
                            up: (p < q) != flip,
                            surface,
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
        // A sampled grid only. Boundary and leaning decisions above
        // use exactly their old normals. Only the displayed vectors change.
        if rims && matches!(surface, Surface::Nurbs(_)) {
            for ((uv, pole), n) in c.uv.into_iter().zip(c.pole).zip(normals.iter_mut()) {
                if !pole
                    && ill_conditioned_corner(surface, uv, g)
                    && let Some(normal) = corner_limit(surface, uv, g).or_else(|| {
                        surface
                            .normal(g, [Approach::Above; 2])
                            .map(scx_num::math::UnitVec3::as_vec)
                    })
                {
                    *n = if flip { -normal } else { normal };
                }
            }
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
    if !s.sided
        && let Some(new) = s.interior.checks.as_mut().and_then(Arc::get_mut)
    {
        new.keep_normals(&s.uv, &above);
    }
    average_poles(mesh, from, &averaged).ok_or_else(lost)?;
    mesh.chord_bound
        .push((face_index(id), chord.max(Length::from_mm(worst))));
    Ok(())
}

/// Whether the side from corner `i` to corner `j` of a triangle holds it out of its face's
/// bounds whatever point is put inside it, so that a boundary side there is cut instead.
pub(crate) type SideFails<'a> = dyn Fn(&Corners, usize, usize) -> bool + 'a;

/// The segments constrained by a crease, sorted as undirected keys.
fn crease_keys(s: &Points) -> Vec<[u32; 2]> {
    let mut keys: Vec<_> = s
        .creases
        .iter()
        .map(|&[a, b]| [a.min(b), a.max(b)])
        .collect();
    keys.sort_unstable();
    keys
}

/// The boundary segments `s` gives once (a crease's are given twice), sorted, each lower
/// index first.
pub(crate) fn boundary_sides(s: &Points) -> Vec<[u32; 2]> {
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
    chart: &Chart,
    surface: &Surface,
) -> Option<Unfold> {
    let folded = folded_among(s, leaning)?;
    if folded.is_empty() {
        return Some(Unfold::None);
    }
    s.leaned.clear();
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
    for &k in &folded {
        let t = *leaning.get(k)?;
        let matched = strip_cuts(s, t, &segments, zone, chart)?;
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
    // point. A true tangent cusp narrows as fast as the chords sag,
    // but a sliver beside a resolvable boundary can instead request a wire
    // split after a mend. Decide here, before the CDT would refuse the repeated
    // point (the TESS TANGENT CUSP ruling, PF727).
    let mut placed = Placed::of(s, chart);
    for &side in &cut {
        if !placed.add(side_middle(s, side)?, chart) {
            return Some(Unfold::Repeats);
        }
    }
    split(s, &cut, surface)?;
    Some(Unfold::Moved)
}

/// Rehearse a small, unshaped crease chart's fold repairs. This
/// only selects potential wire splits. It cannot certify or emit a
/// triangle. The actual refinement always runs, including its own
/// fold checks and all surface bounds.
pub(crate) fn forecast_mend(
    s: &mut Points,
    mut tris: Vec<[u32; 3]>,
    chart: &Chart,
    surface: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec<[u32; 3]>> {
    if s.creases.is_empty() || !s.guides.is_empty() || s.pole.contains(&true) || s.uv.len() > 512 {
        return Some(tris);
    }
    for i in 0..4 {
        if s.uv.len() > 512 {
            return None;
        }
        stop.check().ok()?;
        // Only adjacent triangles with opposed normals can
        // initiate a mend. Read analytic normals for these alone.
        let bad = folded_among(s, &tris)?;
        if bad.is_empty() {
            break;
        }
        let mut leaning = vec![];
        for &k in &bad {
            let t = *tris.get(k)?;
            let n = normal_of(s, t)?;
            let [i, j, k] = t;
            let uv = [
                *s.uv.get(i as usize)?,
                *s.uv.get(j as usize)?,
                *s.uv.get(k as usize)?,
            ];
            let m = surface.normal(centroid(uv), [Approach::Above; 2])?.as_vec();
            if leans(n.dot(m), n) {
                leaning.push(t);
            }
        }
        if leaning.is_empty() || unfold(s, &leaning, i == 0, zone, chart, surface)? != Unfold::Moved
        {
            break;
        }
        s.xy.clear();
        s.xy.extend(s.uv.iter().map(|p| chart.xy(*p)));
        let cdt = s.initial(budget).ok()?;
        tris = s.chart_triangles(&cdt).ok()?;
    }
    Some(tris)
}

/// Which of a face's `leaning` triangles fold ([`folds`]): back on a neighbour of the face, or
/// over `s.across` onto the face beside; their indices in `leaning`, sorted, each once. Empty
/// where none does. `None` for an index out of range.
fn folded_among(s: &Points, leaning: &[[u32; 3]]) -> Option<Vec<usize>> {
    // A seam's or a pole's points are two in `uv` and one in the mesh.
    let key = |i: u32| {
        let m = s.mesh.get(i as usize).copied().flatten();
        m.map_or((1, i), |m| (0, m))
    };
    let normals = leaning.iter().map(|t| normal_of(s, *t));
    let normals = normals.collect::<Option<Vec<_>>>()?;
    if s.across.is_empty() && !opposed(&normals) {
        return Some(Vec::new());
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
    folded.sort_unstable();
    folded.dedup();
    Some(folded)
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
    chart: &Chart,
) -> Option<Vec<Split>> {
    let mut asked = Vec::new();
    let at = |i: u32| s.at.get(i as usize).copied();
    let looped = t
        .iter()
        .all(|&i| s.mesh.get(i as usize).is_some_and(Option::is_some));
    if !looped || !crate::shape::narrower_than([at(t[0])?, at(t[1])?, at(t[2])?], s.tol) {
        return Some(asked);
    }
    let xy = |i: u32| s.uv.get(i as usize).map(|p| chart.xy(*p));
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
/// Near the vertex the strip narrows (as the fourth power of the distance at 16654 call 12's
/// cusp) below what its two edges stand off the face together (a marched rib by its recorded
/// bound, any curve by rounding: [`Strip::off`]). There a triangle across it leans on that
/// error and folds whichever way its points are put. No point is put there ([`unresolved`]);
/// the strip's first triangles span that part from the vertex to points where it is resolved.
/// The body's resolution does not say where that is: a strip narrower than it between two edges
/// true to rounding is resolved, and its first points fold where none faces them.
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
    /// The width from which the strip is taken as resolved, for the display: the sum of the
    /// lengths the two uses state (one that states none: the largest gap measured at its mesh
    /// points) and the rounding of the chains' largest coordinate, at most the body's resolution.
    /// A stated length is an upper limit and the measured one is of samples, so it does not say
    /// how far the edges are off the face.
    off: f64,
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
    chains: &[Chain<'_>],
    surface: &Surface,
    zone: f64,
) {
    let n = chains.len();
    for (k, (curve_b, start_b, ts_b, off_b)) in chains.iter().enumerate() {
        let Some((curve_a, start_a, ts_a, off_a)) = chains.get((k + n - 1) % n).filter(|_| n > 1)
        else {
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
        let off = [*off_a, *off_b];
        if let Some(strip) = strip(s, (*curve_a, &a), (*curve_b, &b), surface, (zone, off)) {
            s.strips.push(strip);
        }
    }
}

/// The length read for how far the edge of the chain `ch` stands off `surface`: what its record
/// states, an upper limit, else the largest gap at its points, a sample. `None` for an index out
/// of range.
fn stands_off(
    s: &Points,
    ch: &[(f64, usize)],
    stated: Option<f64>,
    surface: &Surface,
) -> Option<f64> {
    if stated.is_some() {
        return stated;
    }
    ch.iter().try_fold(0.0_f64, |most, &(_, i)| {
        Some(most.max(s.at.get(i)?.distance(surface.point(*s.uv.get(i)?))))
    })
}

/// The strip leaving the vertex the chains `a` and `b` (each its curve and its points'
/// parameters and places in `s`, from the vertex) share, `None` where they leave it at an
/// angle (more than [`PARALLEL_ANGLE_RAD`] apart) or no point of the strip needs a cut. `off` is
/// what each chain's edge states ([`Chain`]).
fn strip(
    s: &Points,
    a: (Along<'_>, &[(f64, usize)]),
    b: (Along<'_>, &[(f64, usize)]),
    surface: &Surface,
    (zone, off): (f64, [Option<f64>; 2]),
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
    // A record is an upper limit, so one past the resolution does not say that a strip wider
    // than the resolution is not resolved.
    let mut size = 0.0_f64;
    for &(_, i) in a.1.iter().chain(b.1) {
        let p = at(i)?;
        size = size.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
    }
    let apart = stands_off(s, a.1, off[0], surface)? + stands_off(s, b.1, off[1], surface)?;
    let off = (apart + rounding_of_copies(size).mm()).min(zone);
    let mut strip = Strip {
        vertex: at(a.1.first()?.1),
        off,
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
            // The first point on one chain where the strip is resolved can
            // face the interior of the other's chord there. Keeping both
            // chords whole until their far ends can leave the first
            // triangle facing backwards. Until the other chain has a
            // resolved point of its own, walk the proposed station too, but
            // only if the actual rung across the surface resolves the strip
            // there and both pieces can be taken by stations. The part up to
            // it stays protected.
            let shortest = crate::shape::SHORTEST * zone;
            let resolved = |w: &(bool, Point3, f64)| w.0 != second && w.2 >= off;
            if !strip.walked.iter().any(resolved)
                && (q - p0).length() > shortest
                && (p1 - q).length() > shortest
                && let Some(d) = (p1 - p0).normalized()
                && let Some(across) = normal.cross(d.as_vec()).normalized()
            {
                let width = (px - q).dot(across.as_vec()).abs();
                if width >= off {
                    strip.walked.push((!second, q, width));
                }
            }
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

/// Whether the side between `p` and `q` in space is a segment of a cusp strip's unresolved part
/// ([`Points::unresolved`]).
pub(crate) fn is_unresolved(s: &Points, p: Point3, q: Point3) -> bool {
    s.unresolved.binary_search(&side_key(p, q)).is_ok()
}

/// The edge segments of the cusp strips of `s` ([`Strip`]) that lie in a strip's part narrower
/// than its edges stand off the face ([`Strip::off`]): along each of the two, from its vertex to
/// the first point walked out where the strip is at least that wide. Nothing tells which side of
/// the other edge a point put on one is; the segment reaching the first resolved point is kept
/// whole too, so the strip's triangles from the vertex end on resolved points.
pub(crate) fn unresolved(s: &Points) -> Vec<[[u64; 3]; 2]> {
    let mut out = Vec::new();
    for st in &s.strips {
        let Some(vertex) = st.vertex else { continue };
        for second in [false, true] {
            let mut from = vertex;
            for &(_, p, width) in st.walked.iter().filter(|w| w.0 == second) {
                out.push(side_key(from, p));
                if width >= st.off {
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
pub(crate) fn stations(s: &Points, zone: f64) -> Vec<Split> {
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
    bits: std::collections::HashSet<[u64; 2], crate::memo::WordState>,
}

impl Placed {
    fn of(s: &Points, chart: &Chart) -> Self {
        let bits = s.uv.iter().map(|p| Self::key(*p, chart)).collect();
        Self { bits }
    }

    fn key(p: Point2, chart: &Chart) -> [u64; 2] {
        let q = chart.xy(p);
        [(q.x + 0.0).to_bits(), (q.y + 0.0).to_bits()]
    }

    /// Takes in `uv`, where the triangulation in `chart` sees it: false, and nothing
    /// taken, where it repeats a point.
    fn add(&mut self, uv: Point2, chart: &Chart) -> bool {
        self.bits.insert(Self::key(uv, chart))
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

/// Takes the corners of the `folded` of `leaning` that are on no segment, and no loop of one
/// point, out of `s`. Returns
/// whether there were any; `None` for an index out of range.
fn drop_inner(s: &mut Points, leaning: &[[u32; 3]], folded: &[usize]) -> Option<bool> {
    let mut gone = vec![false; s.uv.len()];
    for &k in folded {
        for i in *leaning.get(k)? {
            *gone.get_mut(i as usize)? = true;
        }
    }
    let kept = s.segments.iter().flatten().chain(s.fans.iter().flatten());
    for &i in kept.chain(&s.point_loops) {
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
    let mut over: Vec<[u32; 2]> = s.across.iter().map(|a| a.0).collect();
    over.sort_unstable();
    for &t in tris {
        let mut kept = had.next_if_eq(&t).is_some();
        for [p, q] in sides(t) {
            if let (Some(p), Some(q)) = (*s.mesh.get(p as usize)?, *s.mesh.get(q as usize)?) {
                let side = [p.min(q), p.max(q)];
                kept |= over.binary_search(&side).is_ok();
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
    let mut apart = s.apart.clone();
    apart.sort_unstable();
    for &[a, b, c] in tris {
        for [p, q] in [[a, b], [b, c], [c, a]] {
            let key = side_key(*s.at.get(p as usize)?, *s.at.get(q as usize)?);
            if apart.binary_search(&key).is_ok() {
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

/// Adds to `cuts` the boundary sides (`on`, sorted) of the failing triangle `t` whose chord sags
/// past the corner facing it, that corner inside the face: no point inside mends it (PF8024).
/// `None` for an index out of range.
fn chords_past(
    s: &Points,
    surface: &Surface,
    on: &[[u32; 2]],
    [t0, t1, t2]: [u32; 3],
    zone: f64,
    cuts: &mut Vec<[u32; 2]>,
) -> Option<()> {
    for (p, q, r) in [(t0, t1, t2), (t1, t2, t0), (t2, t0, t1)] {
        if s.mesh.get(r as usize).is_some_and(Option::is_none)
            && let Some(ends) = crate::shape::cuttable(s, p, q, zone)
            && on.binary_search(&[p.min(q), p.max(q)]).is_ok()
            && sags_past(s, surface, [p, q], s.at.get(r as usize).copied())?
        {
            cuts.push(ends);
        }
    }
    Some(())
}

/// Adds to `s` the surface's point at the `uv` middle of each of `sides`, cutting a crease's
/// segment on it there. `None` for an index out of range.
pub(crate) fn split(s: &mut Points, sides: &[[u32; 2]], surface: &Surface) -> Option<()> {
    let mut places = (sides.len() >= MANY_CUTS).then(|| Places::of(s));
    for &[p, q] in sides {
        let uv = side_middle(s, [p, q])?;
        let m = u32::try_from(s.uv.len()).ok()?;
        s.push(uv, surface.point(uv), None, false);
        match &mut places {
            Some(places) => places.cut_at(s, [p, q], m),
            None => cut_at(s, [p, q], m),
        }
    }
    Some(())
}

// perf: the same cuts either way. Reading the places costs about what 60 looks through the lists
// do, on lists of 1,000 sides as on lists of 16,000.
/// The fewest sides cut at once worth reading [`Places`] for.
const MANY_CUTS: usize = 64;

/// Where the sides of a face's lists are, to cut many without a look through every list for each.
/// A side is cut at a point added for it, so none made by a cut is cut after it.
struct Places {
    /// The segments on each side, by index.
    segments: HashMap<[u32; 2], Vec<usize>, FixedState>,
    /// The sides of the guides, creases, fans and ring.
    others: std::collections::HashSet<[u32; 2], FixedState>,
}

impl Places {
    fn of(s: &Points) -> Self {
        let side = |p: u32, q: u32| [p.min(q), p.max(q)];
        let mut segments: HashMap<_, Vec<usize>, _> = HashMap::with_hasher(FixedState);
        for (k, &[p, q]) in s.segments.iter().enumerate() {
            segments.entry(side(p, q)).or_default().push(k);
        }
        let mut others = std::collections::HashSet::with_hasher(FixedState);
        for guide in &s.guides {
            others.extend(
                guide
                    .iter()
                    .zip(guide.iter().skip(1))
                    .map(|(&p, &q)| side(p, q)),
            );
        }
        others.extend(s.creases.iter().map(|&[p, q]| side(p, q)));
        others.extend(
            s.fans
                .iter()
                .flat_map(|&t| sides(t))
                .map(|[p, q]| side(p, q)),
        );
        others.extend(s.ring.iter().map(|&([p, q], _)| side(p, q)));
        Self { segments, others }
    }

    /// [`cut_at`], the same.
    fn cut_at(&mut self, s: &mut Points, [p, q]: [u32; 2], m: u32) {
        let side = [p.min(q), p.max(q)];
        for k in self.segments.remove(&side).unwrap_or_default() {
            if let Some(seg) = s.segments.get_mut(k) {
                let end = seg[1];
                seg[1] = m;
                s.segments.push([m, end]);
            }
        }
        if self.others.contains(&side) {
            cut_others_at(s, [p, q], m);
        }
    }
}

/// Cuts at the point `m` the segment, crease, guide chain, fan and ring sides of `s` that run
/// between `p` and `q` (either way round).
fn cut_at(s: &mut Points, [p, q]: [u32; 2], m: u32) {
    for k in 0..s.segments.len() {
        if let Some(seg) = s.segments.get_mut(k)
            && (*seg == [p, q] || *seg == [q, p])
        {
            let end = seg[1];
            seg[1] = m;
            s.segments.push([m, end]);
        }
    }
    cut_others_at(s, [p, q], m);
}

/// [`cut_at`] for the creases, guide chains, fans and ring.
fn cut_others_at(s: &mut Points, [p, q]: [u32; 2], m: u32) {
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
        on: None,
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
            // A lattice's rows are the edge length or the display face's size `e` apart along the
            // rulings ([`Rules::spacing`]), its steps across them at most [`SIDE`] of that, and
            // closer where the chord's step ([`Rules::ruled_step`]) is: the scale is squeezed in
            // `v` by as much, so the rows stand to the steps as they do where `e` sets both, the
            // isometric scale (1 there), as the torus's is stretched in `u` (PF1697).
            // Isometric, a fine chord on a wide face made the rows bands many steps tall, and
            // each round's centroids ran fronts along them that never closed: 32 rounds and
            // `Defect(Refinement)` (PF4069, a disc r 29.8 at chord 0.0074; PF6049, a proved bar
            // of radius 5 at chord 0.01 asked sides of 2). Squeezed, a triangle may join rows
            // across a step and a half: sides up to 1.5 `e`, which the refinement splits where
            // `e` was asked. Not a shaped mesh's: a display's rows are a step apart, and it
            // shapes in space ([`lattice`], PF4207).
            let ratio = match rules.spacing([lo.y, hi.y]) {
                Some(e) if !rules.shaped => {
                    let rho_max = (r0 + slope * lo.y).abs().max((r0 + slope * hi.y).abs());
                    (SIDE * e / (rules.ruled_step(rho_max) * rho_max)).max(1.0)
                }
                _ => 1.0,
            };
            (r, slant / ratio)
        }
        Kind::Round {
            centre, tube, v, ..
        } => {
            let (psi0, psi1) = (v.angle(lo.y), v.angle(hi.y));
            let circ = centre + tube * cos(v.angle(mid));
            // A ring torus under a turning bound, or one bounded apart: the scale is stretched
            // in `u` as far as that narrows its lattice there (PF1697), the row step in `u`
            // against the row spacing, over the same without it (1 where it does not bind, so the
            // scale is the isometric one). Read where the normal turns fastest along `u` (the
            // largest `|cos psi|` of the box), where the rows are tightest in `u`: read where
            // they are loose (a face about the tube's top), it stretches them past what the
            // triangulation joins.
            let rows = rules.round_rows()?;
            let ratio = if rows.turn.is_some() || rows.sag.is_some() {
                let k = (psi0.min(psi1) / PI).ceil() * PI;
                let psi = if k <= psi0.max(psi1) {
                    k
                } else if cos(psi0).abs() >= cos(psi1).abs() {
                    psi0
                } else {
                    psi1
                };
                let bound = rows.across() * tube / rows.step(psi);
                let free = rows.side / rows.free_step(psi);
                bound / free
            } else {
                1.0
            };
            (circ * ratio, tube * (psi1 - psi0) / dv)
        }
    };
    let su = rho * dphi / du;
    (su.is_finite() && sv.is_finite() && su > 0.0 && sv > 0.0).then_some((su, sv))
}

/// Lays a face's rows after its first triangulation failed ([`cylinder_rows`]).
type LayRows<'a> = dyn Fn(&mut Points, &mut Budget) -> Result<(), TessError> + 'a;

/// What laying a face's rows may spend, and the face a refusal names.
struct Cost<'a> {
    face: FaceIndex,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// The face's inner points: rows over the box, each kept clear of the boundary.
fn lattice(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    s: &mut Points,
    cost: &mut Cost<'_>,
) -> Result<(), TessError> {
    let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
    let span_u = phi1 - phi0;
    if span_u.is_nan() || span_u <= 0.0 {
        return Ok(());
    }
    let du_per_rad = (hi.x - lo.x) / span_u;
    // A step in `u` at most `WIDE` row spacings, both in the triangulation's `uv`.
    let wide = |dphi: f64, dy: f64| dphi.min(WIDE * dy.abs() * scale.1 / (du_per_rad * scale.0));
    // Each row's `v`, its parameter step to the next, and its angle step in `u`.
    let mut rows: Vec<(f64, f64, f64)> = Vec::new();
    // A display mesh of a face whose boundary runs round its box: the pin's structured grid
    // (`mesher::grid`), its lines the edges' own where opposite sides agree, so every triangle
    // has a side along a parameter line (a cylinder's along a ruling), as the pin's has.
    if rules.most.is_finite()
        && !rules.shaped
        && !rules.ask.is_set()
        && let Some(points) = structured(rules, surface, lo, hi, s)
    {
        for uv in points {
            s.push(uv, surface.point(uv), None, false);
        }
        return Ok(());
    }
    match rules.kind {
        Kind::Ruled { r0, slope, slant } => {
            // A display mesh shaped to a smallest angle (an export's, PF4207): rows a chord step
            // apart in an isometric chart ([`cylinder_rows`], [`scale`]), as the proved mesh
            // lays where its first triangulation fails. Shaping places its points by their angles
            // in space, so rows the face's size apart in a chart squeezed along the rulings
            // (PF4069) left it triangles many steps long to split: 846864 triangles on a cylinder
            // 40 across at chord 0.0029, 2933580 on the PF3866 body at 0.0032 (80 s). Rows the
            // face's size apart in an isometric chart are bands many steps tall, whose centroid
            // fronts never close (PF4069's `Defect(Refinement)` on that body's wall at 0.001).
            if rules.shaped && rules.most.is_finite() {
                return cylinder_rows(rules, surface, lo, hi, scale, s, cost);
            }
            let Some(e) = rules.spacing([lo.y, hi.y]) else {
                cone_rows(rules, r0, slope, lo.y, hi.y, &mut rows);
                // A cone with rows of its own, shaped to a smallest angle or with a boundary
                // across those rows ([`crosses_rows`]): rows about isometric instead
                // ([`cylinder_rows`], at its wider rim). The cone's rows are far apart (a radius
                // ratio between them), right for the chord alone, but a node shaping asks on its
                // seam, or one of a slanted rim or a hole (#740), then lies between two of them
                // and is fanned to many points of each by triangles over several steps in `u`,
                // past the chord; each round's centroids run a front round the face, past its
                // rounds (PF3167). Between rows a step apart a node is joined to its neighbours
                // only.
                if !rows.is_empty()
                    && (s.shape.is_some() || crosses_rows(rules, s, scale, lo.y, hi.y))
                {
                    return cylinder_rows(rules, surface, lo, hi, scale, s, cost);
                }
                for row in &mut rows {
                    row.2 = wide(row.2, row.1);
                }
                return place(
                    rules,
                    surface,
                    rows,
                    (phi0, phi1),
                    du_per_rad,
                    s,
                    cost,
                    false,
                );
            };
            let dv = SIDE * ROW * e / slant;
            let n = ((hi.y - lo.y) / dv).ceil();
            if !(n.is_finite() && n >= 2.0) {
                return Ok(());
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
                // Each row's step in `u` by the widest gap about it: two nodes close
                // together, one from each side, would else crowd their rows with points
                // `WIDE` of the narrow gap apart. Node rows with no row between them (laid with
                // no step yet) share the widest gap of their run, the gaps on either side of it
                // included: three or more nodes close together crowd their middle rows as
                // well. Z Chain Lower Mount's face 99, a rim a hair off a parameter line, puts
                // both rulings' ends within 1.7e-7 of the box's low edge, and the row between
                // them, its gaps 1.5e-8 and 1.5e-7, laid over a million points (PF3880).
                let gaps: Vec<f64> = rows
                    .iter()
                    .map(|r| r.1)
                    .chain(core::iter::once(hi.y - rows.last().map_or(lo.y, |r| r.0)))
                    .collect();
                let node: Vec<bool> = rows.iter().map(|r| r.2 == 0.0).collect();
                let mut i = 0;
                while i < rows.len() {
                    // The run of node rows from `i` (or `i` alone), and its widest gap.
                    let mut end = i + 1;
                    if node.get(i) == Some(&true) {
                        while node.get(end) == Some(&true) {
                            end += 1;
                        }
                    }
                    let gap = gaps
                        .get(i..=end)
                        .map_or(0.0, |g| g.iter().copied().fold(0.0, f64::max));
                    for row in rows.get_mut(i..end).into_iter().flatten() {
                        row.2 = wide(dphi_at(row.0), gap);
                    }
                    i = end;
                }
            }
        }
        // A display mesh of a sphere or torus whose boundary is not its box's four sides: the
        // pin's division lines (`mesher::division::Division::lines`, `mesher::uv::split`) and
        // their crossings inside the face (its trimmed grid, `mesher::cutgrid::cut_grid`, here
        // seeds of the triangulation), not rows spaced by the tube's own side. A tube far
        // narrower than the chord asks no line across it, and along it lines the face's size
        // apart; its triangles are then refined where the surface leaves them, as the pin's
        // (PF4487: a 0.001 tube at chord 0.67 seeded 85 735 rows' points, the pin none). The
        // proved mesh of a sphere is seeded so too (PF4684): its middle lines put a node on a
        // sphere cap's tip (a drawing view centres the cap's outline on the mesh), where the
        // staggered rows below missed it by half a row. A proved torus keeps the rows: on its
        // lines a horn torus failed refinement, a ring torus took the pin's 2,048 triangles
        // for 1,600, and a placed torus no longer meshed like the original.
        // perf: PF4684, the proved mesh of a sphere cap (r 10, chord 0.0285) takes 21.6M
        // instructions (9.3M on staggered rows; the pin 123M).
        Kind::Round { centre, .. }
            if !rules.shaped
                && !rules.ask.is_set()
                && (rules.most.is_finite() || centre == 0.0) =>
        {
            division_grid(rules, surface, lo, hi, s);
            return Ok(());
        }
        Kind::Round { tube, v, .. } => {
            let Some(row) = rules.round_rows() else {
                return Ok(());
            };
            let (psi0, psi1) = (v.angle(lo.y), v.angle(hi.y));
            let n = match row.turn {
                Some(g) => ((psi1 - psi0) / (ROW * g).min(ROW * row.side / tube)).ceil(),
                None => ((psi1 - psi0) * tube / (ROW * row.side)).ceil(),
            };
            if !(n.is_finite() && n >= 2.0) {
                return Ok(());
            }
            let step = (psi1 - psi0) / n;
            let mut k = 1.0;
            while k < n {
                let psi = psi0 + k * step;
                let y = v.parameter(psi);
                let dy = v.parameter(psi + step) - y;
                rows.push((y, dy, wide(row.step(psi), dy)));
                k += 1.0;
            }
        }
    }
    place(
        rules,
        surface,
        rows,
        (phi0, phi1),
        du_per_rad,
        s,
        cost,
        false,
    )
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

/// The four sides of a `uv` box, counter-clockwise from the low `v` side (the pin's
/// `mesher::grid::Side`), each as its bit in a point's side mask.
const SIDES: [u8; 4] = [1, 2, 4, 8];

/// The parameter that runs along the side of bit `side`: `u` (0) along the low and high `v`
/// sides, `v` (1) along the others.
const fn along(side: u8) -> usize {
    if side == 1 || side == 4 { 0 } else { 1 }
}

/// A face's one loop split into the four sides of its `uv` box (the pin's
/// `mesher::grid::Quad`): for each side, in [`SIDES`] order, the loop's points along it,
/// ascending in the parameter that runs along it, corners included.
struct Quad {
    sides: [Vec<usize>; 4],
}

/// The face's boundary as four sides on its box `[lo, hi]`, when it is one (the pin's
/// `mesher::grid::quad`): one loop, every point on the box (within a ten-millionth of its
/// size each way), exactly four corners, the run between neighbouring corners on one side,
/// each side once, and its points rising along it.
fn quad(s: &Points, lo: Point2, hi: Point2) -> Option<Quad> {
    let [(from, to)] = s.rings.as_slice() else {
        return None;
    };
    let ring: Vec<usize> = s
        .order
        .get(*from..*to)?
        .iter()
        .map(|&k| k as usize)
        .collect();
    let n = ring.len();
    if n < 4 {
        return None;
    }
    let ext = [hi.x - lo.x, hi.y - lo.y];
    if !(ext[0] > 0.0 && ext[1] > 0.0 && ext[0].is_finite() && ext[1].is_finite()) {
        return None;
    }
    let eps = [ext[0] * 1e-7, ext[1] * 1e-7];
    let at = |k: usize| s.uv.get(k).copied();
    let mask = |p: Point2| {
        let mut m = 0u8;
        if (p.y - lo.y).abs() <= eps[1] {
            m |= 1;
        }
        if (p.x - hi.x).abs() <= eps[0] {
            m |= 2;
        }
        if (p.y - hi.y).abs() <= eps[1] {
            m |= 4;
        }
        if (p.x - lo.x).abs() <= eps[0] {
            m |= 8;
        }
        m
    };
    let masks: Vec<u8> = ring.iter().map(|&k| at(k).map_or(0, mask)).collect();
    if masks.contains(&0) {
        return None;
    }
    let corners: Vec<usize> = (0..n)
        .filter(|&i| masks.get(i).is_some_and(|m| m.count_ones() == 2))
        .collect();
    if corners.len() != 4 {
        return None;
    }
    let mut sides: [Vec<usize>; 4] = Default::default();
    let mut seen = 0u8;
    for (k, &c0) in corners.iter().enumerate() {
        let c1 = *corners.get((k + 1) % 4)?;
        let len = (c1 + n - c0) % n;
        let chain: Vec<usize> = (0..=len).map(|i| (c0 + i) % n).collect();
        let common = chain
            .iter()
            .fold(0xF_u8, |m, &i| m & masks.get(i).copied().unwrap_or(0));
        let side = SIDES.into_iter().find(|b| common & b != 0)?;
        if seen & side != 0 {
            return None;
        }
        seen |= side;
        let d = along(side);
        let coord = |i: &usize| {
            ring.get(*i)
                .and_then(|&k| at(k))
                .map_or(0.0, |p| if d == 0 { p.x } else { p.y })
        };
        let mut chain = chain;
        if chain.first().map(coord) > chain.last().map(coord) {
            chain.reverse();
        }
        // The edge points must advance along the side.
        if chain.len() > 2
            && chain
                .windows(2)
                .any(|w| matches!(w, [a, b] if coord(a) >= coord(b)))
        {
            return None;
        }
        let slot = SIDES.iter().position(|b| *b == side)?;
        *sides.get_mut(slot)? = chain.iter().filter_map(|i| ring.get(*i).copied()).collect();
    }
    Some(Quad { sides })
}

/// The interior lines along direction `d` (0: `u`) taken from the boundary, when the two sides
/// running along `d` carry the same parameters, each within a billionth of the box (the pin's
/// `mesher::grid::aligned_lines`): a grid on them meets both sides point for point.
fn aligned_lines(s: &Points, q: &Quad, d: usize, (lo, hi): (f64, f64)) -> Option<Vec<f64>> {
    let (a, b) = if d == 0 {
        (q.sides.first()?, q.sides.get(2)?)
    } else {
        (q.sides.get(1)?, q.sides.get(3)?)
    };
    if a.len() != b.len() || a.len() < 3 {
        return None;
    }
    let eps = (hi - lo) * 1e-9;
    let coord = |k: usize| s.uv.get(k).map(|p| if d == 0 { p.x } else { p.y });
    let mut lines = Vec::with_capacity(a.len());
    for (&i, &j) in a.iter().zip(b) {
        let (x, y) = (coord(i)?, coord(j)?);
        if (x - y).abs() > eps {
            return None;
        }
        if x > lo + eps && x < hi - eps {
            lines.push(x);
        }
    }
    Some(lines)
}

/// Cross the seam samples and scale each parameter by its own number of intervals.
/// Only the placement changes. Refinement still checks every triangle and its sides.
fn ring_lattice(
    s: &mut Points,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    rules: &Rules,
) -> Option<(f64, f64)> {
    let q = quad(s, lo, hi)?;
    let mut us = aligned_lines(s, &q, 0, (lo.x, hi.x))?;
    let mut vs = aligned_lines(s, &q, 1, (lo.y, hi.y)).or_else(|| {
        let Kind::Round { v, tube, .. } = rules.kind else {
            return None;
        };
        let a = v.angle(lo.y);
        let b = v.angle(hi.y);
        // End meridians may have been split into different numbers of
        // pieces. Use uniform angles inside. A very short terminal
        // segment then adds no sliver spanning the whole strip.
        let step = ring_step(tube, 0.5 * rules.chord).min(FRAC_PI_4);
        let n = ((b - a) / step).ceil();
        if !(1.0..=f64::from(u16::MAX)).contains(&n) {
            return None;
        }
        Some(
            (1..n as u16)
                .map(|k| v.parameter(a + f64::from(k) * (b - a) / n))
                .collect(),
        )
    })?;
    // A very fine grid starts from evenly chosen lines, so that it fits in memory. That is no
    // cap on the mesh: a triangle past the chord is refined as any other, or the budget ends.
    let _ = crate::sampled::thin(&mut us, &mut vs);
    let su = (us.len() + 1) as f64 / (hi.x - lo.x);
    let sv = (vs.len() + 1) as f64 / (hi.y - lo.y);
    for &v in &vs {
        for &u in &us {
            let uv = Point2::new(u, v);
            s.push(uv, surface.point(uv), None, false);
        }
    }
    Some((su, sv))
}

/// A display mesh's inner points of a curved face whose boundary runs round its `uv` box
/// ([`quad`]), as the pin lays them (`mesher::plan_face`'s structured grid, `mesher::grid`):
/// along each direction the boundary's own lines where its two sides along it agree
/// ([`aligned_lines`]), each interval halved where the surface between them is past the chord,
/// the face's size or the turning bound ([`crate::sampled::Reads::refine`], the pin's
/// `uv::refine`), else the box divided to those limits ([`crate::sampled::Reads::divide`], the
/// pin's `uv::divide`), thinned to the pin's grid cap ([`crate::sampled::thin`]). Where one
/// direction has inner lines and the other none, and the two sides across are single segments,
/// the face is a strip and has no inner point (the pin's `grid::strip`: a cylinder's wall
/// within one side along its axis); otherwise the crossings of the inner lines, a direction
/// with none taking its middle (the pin's `grid::interior`, `grid::structured`). Triangulated,
/// such a grid's triangles are halves of its cells: each has a side along a parameter line, as
/// the pin's do, so a cylinder's facets hold its rulings and a point's nearest point on the
/// mesh keeps its height along the axis (PF4372).
///
/// Only where the points go is read off the surface: every triangle is still held to its
/// proved bound ([`refine`]), so nothing here is owed. `None` for a face whose boundary is
/// not its box's four sides (the pin's Coons, patch and trimmed-grid layouts are not ported:
/// those keep [`lattice`]'s rows).
fn structured(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    s: &mut Points,
) -> Option<Vec<Point2>> {
    let q = quad(s, lo, hi)?;
    let mut spacing = crate::sampled::Spacing::default();
    let limits = crate::sampled::Lines {
        chord: rules.chord,
        longest: rules.spacing([lo.y, hi.y]).unwrap_or(f64::INFINITY),
        angle: rules.angle,
        floor: rules.floor,
    };
    let boxes = [(lo.x, hi.x), (lo.y, hi.y)];
    let mut lines: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
    for (d, line) in lines.iter_mut().enumerate() {
        let (axis, range, across) = if d == 0 {
            (ParamAxis::U, boxes[0], boxes[1])
        } else {
            (ParamAxis::V, boxes[1], boxes[0])
        };
        let mut reads = crate::sampled::Reads::new(surface, axis, across);
        *line = match aligned_lines(s, &q, d, range) {
            Some(own) => {
                let starts: Vec<f64> = core::iter::once(range.0)
                    .chain(own)
                    .chain(core::iter::once(range.1))
                    .collect();
                reads.refine(&starts, &limits)
            }
            None => reads.divide(range, &limits),
        };
        spacing.combine(reads.spacing);
    }
    s.spacing = Some(spacing);
    let [us, vs] = &mut lines;
    // perf: thinned only past the pin's grid cap (150 000 crossings), as the pin's division.
    let _ = crate::sampled::thin(us, vs);
    let inner = |xs: &[f64], (a, b): (f64, f64)| -> Vec<f64> {
        xs.iter().copied().filter(|x| *x > a && *x < b).collect()
    };
    let (lu, lv) = (inner(us, boxes[0]), inner(vs, boxes[1]));
    // A strip: inner lines one way only, the sides across single segments.
    let across_single = |k: [usize; 2]| {
        k.iter()
            .all(|&i| q.sides.get(i).is_some_and(|c| c.len() == 2))
    };
    match (lu.is_empty(), lv.is_empty()) {
        (false, true) if across_single([1, 3]) => return Some(Vec::new()),
        (true, false) if across_single([0, 2]) => return Some(Vec::new()),
        _ => {}
    }
    let mid = |xs: Vec<f64>, (a, b): (f64, f64)| {
        if xs.is_empty() {
            vec![0.5 * (a + b)]
        } else {
            xs
        }
    };
    let (lu, lv) = (mid(lu, boxes[0]), mid(lv, boxes[1]));
    let mut out = Vec::with_capacity(lu.len().saturating_mul(lv.len()));
    for &v in &lv {
        for &u in &lu {
            out.push(Point2::new(u, v));
        }
    }
    clear_of_contacts(s, [(&lu, boxes[0]), (&lv, boxes[1])], &mut out);
    Some(out)
}

/// Takes out of `grid`, the crossings of the inner `lines` (each direction's, ascending, with
/// its box) in rows of the first, those nearer a loop of one point than [`CLEAR`] of the
/// gaps beside them each way: [`quad`] asks the face's one loop with sides to be its box, so
/// a contact is all there can be inside.
fn clear_of_contacts(s: &Points, lines: [(&[f64], (f64, f64)); 2], grid: &mut Vec<Point2>) {
    if s.point_loops.is_empty() {
        return;
    }
    // The lines whose clearance holds `x`, as a range of their places.
    let near = |(xs, (a, b)): (&[f64], (f64, f64)), x: f64| {
        let at = |i: usize| xs.get(i).copied();
        let holds = |i: usize| {
            at(i).is_some_and(|y| {
                let before = i.checked_sub(1).and_then(at).unwrap_or(a);
                let after = at(i + 1).unwrap_or(b);
                (x - y).abs() < CLEAR * (y - before).min(after - y)
            })
        };
        // A clearance is under half the gap to the next line: only the two about `x` can.
        let i = xs.partition_point(|&y| y < x);
        i.checked_sub(1).into_iter().chain([i]).find(|&i| holds(i))
    };
    let across = lines[0].0.len();
    let mut taken: Vec<usize> = s
        .point_loops
        .iter()
        .filter_map(|&i| {
            let q = s.uv.get(i as usize)?;
            Some(near(lines[1], q.y)? * across + near(lines[0], q.x)?)
        })
        .collect();
    taken.sort_unstable();
    let mut k = 0;
    grid.retain(|_| {
        k += 1;
        taken.binary_search(&(k - 1)).is_err()
    });
}

// The division lines depend on the surface and its exact parameter
// box. A trim can change inside the box without changing those lines.
// The boundary crossings and clearances are still checked on every row.
#[derive(Debug)]
struct Division {
    bounds: [u64; 4],
    spacing: crate::sampled::Spacing,
    u: Box<[f64]>,
    v: Box<[f64]>,
}

/// A display mesh's inner points of a face over the box `[lo, hi]`: the crossings of the
/// pin's division lines in `u` and `v` ([`crate::sampled::Reads::divide`], thinned past the
/// pin's grid cap as [`structured`]'s), each kept where it is clear of the boundary by
/// [`CLEAR`] of its neighbouring lines' gaps (the pin's `mesher::cutgrid::cut_grid` keeps the
/// cells clear of the boundary; here the crossings seed the triangulation). Only where the
/// points go is read off the surface: every triangle is still held to the face's bound.
fn division_grid(rules: &Rules, surface: &Surface, lo: Point2, hi: Point2, s: &mut Points) {
    let limits = crate::sampled::Lines {
        chord: rules.chord,
        longest: rules.spacing([lo.y, hi.y]).unwrap_or(f64::INFINITY),
        angle: rules.angle,
        floor: rules.floor,
    };
    let bounds = [lo.x, lo.y, hi.x, hi.y].map(f64::to_bits);
    if limits.angle.is_none()
        && let Some(d) = s
            .interior
            .previous
            .as_ref()
            .and_then(|c| c.division(surface))
            .filter(|d| {
                d.bounds == bounds
                    && d.spacing.accepts(limits.longest)
                    && d.spacing.accepts_chord(limits.chord)
            })
            .cloned()
    {
        seed_division(surface, &d.u, &d.v, s);
        if d.u.len() + d.v.len() <= s.uv.len() {
            s.interior.division = Some(d);
        }
        return;
    }
    let mut x = crate::sampled::Reads::new(surface, ParamAxis::U, (lo.y, hi.y));
    let mut us = x.divide((lo.x, hi.x), &limits);
    let mut y = crate::sampled::Reads::new(surface, ParamAxis::V, (lo.x, hi.x));
    let mut vs = y.divide((lo.y, hi.y), &limits);
    let _ = crate::sampled::thin(&mut us, &mut vs);
    seed_division(surface, &us, &vs, s);
    // Keep at most one line per site in the bounded chart history.
    if limits.angle.is_none()
        && (history::MIN_SITES..=s.interior.allowance).contains(&s.uv.len())
        && us.len() + vs.len() <= s.uv.len()
    {
        let mut spacing = x.spacing;
        spacing.combine(y.spacing);
        s.interior.division = Some(Arc::new(Division {
            bounds,
            spacing,
            u: us.into_boxed_slice(),
            v: vs.into_boxed_slice(),
        }));
    }
}

fn seed_division(surface: &Surface, us: &[f64], vs: &[f64], s: &mut Points) {
    // Each inner line with the narrower of its gaps to its neighbours.
    let inner = |xs: &[f64]| -> Vec<(f64, f64)> {
        xs.windows(3)
            .filter_map(|w| match *w {
                [a, x, b] => Some((x, (x - a).min(b - x))),
                _ => None,
            })
            .collect()
    };
    let (lu, lv) = (inner(us), inner(vs));
    if lu.is_empty() || lv.is_empty() {
        return;
    }
    let mut samples = Samples::new(s, surface);
    let mut contacts = Contacts::new(s);
    let mut near = Vec::new();
    for &(y, gv) in &lv {
        let cv = CLEAR * gv;
        for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
            if let Some(buf) = s.cross.get_mut(c) {
                buf.clear();
            }
            crossings(s, yy, c);
        }
        near_row(s, y - cv, y + cv, &mut near);
        contacts.row(y - cv, y + cv);
        for &(x, gu) in &lu {
            if s.cross.iter().all(|xs| inside(xs, x, CLEAR * gu))
                && contacts.clear(x, CLEAR * gu)
                && clear_of(&s.uv, &near, Point2::new(x, y), (CLEAR * gu, cv))
            {
                let uv = Point2::new(x, y);
                samples.push(s, uv);
            }
        }
    }
}

/// How a sphere's or torus's lattice is laid ([`Rules::round_rows`]).
struct RoundRows {
    /// The lattice's side in space.
    side: f64,
    /// Its side on the unit sphere of normals, on a ring torus under a turning bound
    /// ([`Rules::torus_side`]).
    turn: Option<f64>,
    /// The sag a step round the axis may take, on a torus bounded apart ([`Rules::axis_sag`]).
    sag: Option<f64>,
    centre: f64,
    tube: f64,
}

impl RoundRows {
    /// The lattice's side across the tube, as an angle.
    fn across(&self) -> f64 {
        let side = self.side / self.tube;
        self.turn.map_or(side, |g| g.min(side))
    }

    /// The angle step in `u` of the row at `psi` by its side in space alone: over its
    /// circumference radius, an eighth of a turn at most.
    fn free_step(&self, psi: f64) -> f64 {
        let circ = self.centre + self.tube * cos(psi);
        if circ > 0.0 {
            (self.side / circ).min(FRAC_PI_4)
        } else {
            FRAC_PI_4
        }
    }

    /// The angle step in `u` of the row at `psi`: [`RoundRows::free_step`], its side on the unit
    /// sphere of normals over `|cos psi|` ([`Rules::torus_turn`]), and the step that sags its
    /// share on the wider of the rows beside it, which its triangles reach.
    fn step(&self, psi: f64) -> f64 {
        let mut dphi = self.free_step(psi);
        if let Some(g) = self.turn
            && cos(psi) != 0.0
        {
            dphi = dphi.min(g / cos(psi).abs());
        }
        if let Some(sag) = self.sag {
            let next = ROW * self.across();
            let ring = self.centre + self.tube * cos(psi - next).max(cos(psi + next));
            dphi = dphi.min(ring_step(ring, sag));
        }
        dphi
    }
}

/// How far apart in `v` a ruled face's rows about isometric lie ([`cylinder_rows`]): by the step
/// the chord allows at the wider rim, so a triangle between two rows passes at its larger radius.
/// The angle step and the row spacing.
fn isometric_step(rules: &Rules, y0: f64, y1: f64) -> Option<(f64, f64)> {
    let Kind::Ruled { r0, slope, slant } = rules.kind else {
        return None;
    };
    let rho = (r0 + slope * y0).abs().max((r0 + slope * y1).abs());
    let dphi = SIDE * rules.ruled_step(rho);
    Some((dphi, ROW * dphi * rho / slant))
}

/// Whether a cone's boundary runs across its rows (#740): it has a side, no ruling (to within the
/// resolution), further than an isometric row from the end of the face, `y0` or `y1`, that lies
/// past it. A rim nearer than that, level or not, has its nodes reach the first row, and the cone
/// keeps its few rows. A hole, however small and near an end, has the face all round it: a side
/// of it faces the far end. A step in a rim, or a window of rulings and level sides, counts too:
/// its nodes lie between the rows as a slanted side's do.
///
/// This chooses a spacing and proves nothing: every triangle is held to its bound on either rows.
fn crosses_rows(rules: &Rules, s: &Points, scale: (f64, f64), y0: f64, y1: f64) -> bool {
    let Some((_, row)) = isometric_step(rules, y0, y1) else {
        return false;
    };
    // The sides that are no ruling.
    let sides = || {
        s.segments.iter().filter_map(|&[a, b]| {
            let (a, b) = (*s.uv.get(a as usize)?, *s.uv.get(b as usize)?);
            ((a.x - b.x).abs() * scale.0 > rules.zone).then_some((a, b))
        })
    };
    // Which way round the loops run: the outer one's area is more than its holes'.
    let area: f64 = sides()
        .map(|(a, b)| (a.x - b.x) * (a.y + b.y - 2.0 * y0))
        .sum();
    sides().any(|(a, b)| {
        // Above the side, at the larger `v`, lies the face or what is outside it.
        let past = if (b.x > a.x) == (area > 0.0) {
            a.y.max(b.y) - y0
        } else {
            y1 - a.y.min(b.y)
        };
        past > row
    })
}

/// A cylinder face's rows: about isometric, each row's step the angle the chord allows (a
/// triangle between staggered rows spans at most that), one row spacing the same length.
///
/// A long face has any number of them (#740: 5.1 million on a cone 1 km long at a chord of
/// 0.002). The whole walk is sized first, and refused before any row is made where it passes the
/// points a mesh indexes or the budget left; the rows are then made one at a time. Under a size
/// field that size is a lower estimate: the field may ask more places of any row, which only
/// reading it there tells, so [`row_sites`] counts and charges each row again as it comes.
fn cylinder_rows(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    s: &mut Points,
    cost: &mut Cost<'_>,
) -> Result<(), TessError> {
    let Some((dphi, dv)) = isometric_step(rules, lo.y, hi.y) else {
        return Ok(());
    };
    let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
    let span_u = phi1 - phi0;
    if span_u.is_nan() || span_u <= 0.0 {
        return Ok(());
    }
    let du_per_rad = (hi.x - lo.x) / span_u;
    let n = ((hi.y - lo.y) / dv).ceil();
    if n.is_nan() || n < 2.0 {
        return Ok(());
    }
    let step = (hi.y - lo.y) / n;
    let wide = dphi.min(WIDE * step * scale.1 / (du_per_rad * scale.0));
    let sites = (span_u / wide).ceil();
    let points = (n - 1.0) * sites;
    if points.is_nan() || points >= f64::from(u32::MAX / 4) {
        return Err(TessError::Refused(TessRefusal::FaceTooFine {
            face: cost.face,
            needed: points,
        }));
    }
    let walk = (n as u64 - 1).saturating_mul(row_work(sites, s));
    if walk > cost.budget.remaining() {
        cost.budget.charge(walk)?;
    }
    let rows = (1..n as u32).map(|k| (lo.y + f64::from(k) * step, step, wide));
    place(
        rules,
        surface,
        rows,
        (phi0, phi1),
        du_per_rad,
        s,
        cost,
        true,
    )
}

/// The work of a row of `sites` places: each is tried, and the row is cut with each boundary side.
fn row_work(sites: f64, s: &Points) -> u64 {
    (sites as u64).saturating_add(s.segments.len() as u64)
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

/// How many places the row at `y` has at the angle step `dphi` over `phi0..phi1`, the step cut
/// first to what a size field asks there ([`Rules::narrowed`]), added to `laid`, the places of
/// the rows before it. Asked once a row, before the row is walked: a field asking the least side
/// it can at one spot of a wide cone gives that row alone billions of places. A count that is not
/// finite, or that takes `laid` to the points a mesh indexes, is refused; `charged` then charges
/// the row's work ([`row_work`]).
fn row_sites(
    rules: &Rules,
    surface: &Surface,
    (y, dphi): (f64, f64),
    (phi0, phi1): (f64, f64),
    laid: &mut f64,
    s: &Points,
    cost: &mut Cost<'_>,
    charged: bool,
) -> Result<f64, TessError> {
    let dphi = if rules.ask.is_set() {
        rules.narrowed(surface, y, phi0, phi1, dphi)
    } else {
        dphi
    };
    let n = ((phi1 - phi0) / dphi).ceil();
    *laid += n;
    if !laid.is_finite() || *laid >= f64::from(u32::MAX / 4) {
        return Err(TessError::Refused(TessRefusal::FaceTooFine {
            face: cost.face,
            needed: *laid,
        }));
    }
    if charged {
        cost.budget.charge(row_work(n, s))?;
    }
    Ok(n)
}

/// The rows' points, each row's spaced evenly over the face's angle span (every other row
/// half a step on), kept where they are clear of the boundary. The places of all rows together
/// stay below the points a mesh indexes, and `charged` charges each row before it is walked
/// ([`row_sites`]).
fn place(
    rules: &Rules,
    surface: &Surface,
    rows: impl IntoIterator<Item = (f64, f64, f64)>,
    (phi0, phi1): (f64, f64),
    du_per_rad: f64,
    s: &mut Points,
    cost: &mut Cost<'_>,
    charged: bool,
) -> Result<(), TessError> {
    let span_u = phi1 - phi0;
    let mut samples = Samples::new(s, surface);
    let mut contacts = Contacts::new(s);
    let mut near = Vec::new();
    let mut laid = 0.0;
    for (r, (y, dy, dphi)) in rows.into_iter().enumerate() {
        cost.stop.check()?;
        let (row, turn) = ((y, dphi), (phi0, phi1));
        let n = row_sites(rules, surface, row, turn, &mut laid, s, cost, charged)?;
        if n < 1.0 {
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
        near_row(s, y - cv, y + cv, &mut near);
        contacts.row(y - cv, y + cv);
        let shift = if r % 2 == 0 { 0.5 } else { 0.0 };
        let mut j = 0.0;
        while j <= n {
            cost.stop.check()?;
            let phi = phi0 + (j + shift) * dphi;
            j += 1.0;
            if phi >= phi1 {
                break;
            }
            let x = rules.u.parameter(phi);
            if s.cross.iter().all(|xs| inside(xs, x, cu))
                && contacts.clear(x, cu)
                && clear_of(&s.uv, &near, Point2::new(x, y), (cu, cv))
            {
                let uv = Point2::new(x, y);
                samples.push(s, uv);
            }
        }
    }
    Ok(())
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

/// The loops of one point a lattice point keeps clear of, by height and then along the row.
///
/// A grid whose rows run in several column runs, each with its own rows, takes the contacts of
/// a band of rows once ([`Contacts::band`]) and each run its own of those ([`Band::run`]): no
/// run reads the rest of the row.
///
/// Read as sides of no length, every row would scan them all and every point of a row all of
/// the row's: rows times contacts, and points times contacts where many lie on one row. Sorted,
/// a row finds its own by two searches and a point by one, whether it meets one or not.
pub(crate) struct Contacts {
    /// Their places, by `v`.
    by_height: Vec<Point2>,
    /// The `u` of those on the row being laid, ascending.
    row: Vec<f64>,
}

impl Contacts {
    pub(crate) fn new(s: &Points) -> Self {
        let at = s.point_loops.iter().filter_map(|&i| s.uv.get(i as usize));
        Self::of(at.copied().filter(|q| q.is_finite()).collect())
    }

    fn of(mut by_height: Vec<Point2>) -> Self {
        by_height.sort_unstable_by(|p, q| p.y.total_cmp(&q.y));
        Self {
            by_height,
            row: Vec::new(),
        }
    }

    /// Those with `v` in `[v0, v1]`.
    pub(crate) fn band(&self, v0: f64, v1: f64) -> Band {
        let from = self.by_height.partition_point(|q| q.y < v0);
        let to = self.by_height.partition_point(|q| q.y <= v1);
        let mut along = (self.by_height.get(from..to).unwrap_or_default()).to_vec();
        along.sort_unstable_by(|p, q| p.x.total_cmp(&q.x));
        Band(along)
    }

    /// Takes the row over the open `(y0, y1)`.
    pub(crate) fn row(&mut self, y0: f64, y1: f64) {
        let from = self.by_height.partition_point(|q| q.y <= y0);
        let to = self.by_height.partition_point(|q| q.y < y1);
        let held = self.by_height.get(from..to).unwrap_or_default();
        self.row.clear();
        self.row.extend(held.iter().map(|q| q.x));
        self.row.sort_unstable_by(f64::total_cmp);
    }

    /// Whether none of the row's lies nearer `x` along it than `half`: [`clear_of`]'s open box.
    pub(crate) fn clear(&self, x: f64, half: f64) -> bool {
        let next = self.row.partition_point(|&u| u <= x - half);
        self.row.get(next).is_none_or(|&u| u >= x + half)
    }
}

/// A band's contacts, by `u` ([`Contacts::band`]).
pub(crate) struct Band(Vec<Point2>);

impl Band {
    /// Those with `u` in `[u0, u1]`: a column run's box widened by its points' clearance. The
    /// clearance is a share of the run's own width, so few runs reach any one contact.
    pub(crate) fn run(&self, u0: f64, u1: f64) -> Contacts {
        let from = self.0.partition_point(|q| q.x < u0);
        let to = self.0.partition_point(|q| q.x <= u1);
        Contacts::of(self.0.get(from..to).unwrap_or_default().to_vec())
    }
}

/// The boundary segments of `s` whose `v` extent meets `[y0, y1]`, into `near` (cleared
/// first): those [`clear_of`] reads for a row of lattice points `y1 - y0` tall.
pub(crate) fn near_row(s: &Points, y0: f64, y1: f64, near: &mut Vec<[u32; 2]>) {
    near.clear();
    for &[a, b] in &s.segments {
        let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
            continue;
        };
        if p.y.max(q.y) >= y0 && p.y.min(q.y) <= y1 {
            near.push([a, b]);
        }
    }
}

/// Whether no boundary segment of `near` (ends in `uv`) comes inside the open box about `c`
/// whose half sides are `half` (in `u`, `v`): a lattice point clear of the boundary by
/// [`CLEAR`] of its steps each way. With [`inside`] at the point's line, which says the point
/// is in the face, this is the clearance the lattices promise. The crossings at three lines
/// alone miss a segment lying on the point's own line (none crosses it) or between the lines
/// (PF5276: a cylinder wall's hole 3 tall under a row 8 apart, its top edge on the row, put the
/// row's point on the hole's middle node, and the triangulation refused the face, two points at
/// one place).
pub(crate) fn clear_of(uv: &[Point2], near: &[[u32; 2]], c: Point2, half: (f64, f64)) -> bool {
    near.iter()
        .all(|&[a, b]| match (uv.get(a as usize), uv.get(b as usize)) {
            (Some(p), Some(q)) => !meets_box(*p, *q, c, half),
            _ => true,
        })
}

/// Whether the segment `pq` has a point inside the open box about `c` with half sides `half`:
/// the part of `t` in `[0, 1]` where each coordinate is within its half side, clipped one
/// coordinate at a time, is not empty.
fn meets_box(p: Point2, q: Point2, c: Point2, (hu, hv): (f64, f64)) -> bool {
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for (a, d, m, h) in [(p.x, q.x - p.x, c.x, hu), (p.y, q.y - p.y, c.y, hv)] {
        // `lo < d t < hi`: the box's open interval about `m`, measured from `a`.
        let (lo, hi) = (m - h - a, m + h - a);
        if d == 0.0 {
            if !(lo < 0.0 && 0.0 < hi) {
                return false;
            }
        } else {
            let (u0, u1) = if d > 0.0 {
                (lo / d, hi / d)
            } else {
                (hi / d, lo / d)
            };
            t0 = t0.max(u0);
            t1 = t1.min(u1);
        }
    }
    t0 < t1
}

// A surface may have no normal here. Cache that result as well;
// the fallback then depends on the individual triangle's middle.
#[derive(Clone, Copy)]
struct NormalRead(Option<Vec3>);

/// `read()` kept in `slot` the first time and its copy after; read every time with no slot.
fn read_once<T: Copy>(slot: Option<&mut Option<T>>, read: impl FnOnce() -> T) -> T {
    match slot {
        Some(kept) => *kept.get_or_insert_with(read),
        None => read(),
    }
}

use scx_num::{expansion::ExactVec3, interval::Ivl};

struct CornerNormal {
    exact: ExactVec3,
    bounds: [Ivl; 3],
    direction: Vec3,
}

impl CornerNormal {
    fn orientation(&self, [a, b, c]: [Point3; 3]) -> (Vec3, i32) {
        use scx_num::expansion::{cross3, difference3, dot3};
        // Enclose both the rounded input differences and the exact
        // corner normal. An inconclusive filter uses the exact sign.
        let delta = |p: Point3| {
            [
                Ivl::from(p.x) - Ivl::from(a.x),
                Ivl::from(p.y) - Ivl::from(a.y),
                Ivl::from(p.z) - Ivl::from(a.z),
            ]
        };
        let [x, y, z] = delta(b);
        let [u, v, w] = delta(c);
        let [i, j, k] = self.bounds;
        let dot = (y * w - z * v) * i + (z * u - x * w) * j + (x * v - y * u) * k;
        let sign = if dot.lo > 0. {
            1
        } else if dot.hi < 0. {
            -1
        } else {
            let tri = cross3(&difference3(b, a), &difference3(c, a));
            dot3(&tri, &self.exact).sign()
        };
        (self.direction, sign)
    }
}

/// All triangles in a fan see the same limiting normal from a
/// given side. Bind the small table to one immutable surface, and
/// recompute the orientation for each triangle, including after flips.
type VertexNormalRecord = ([u64; 2], [Approach; 2], CornerNormal);
pub(crate) struct Ends<'s> {
    split: OnceLock<crate::sampled::Jets<'s>>,
    surface: &'s Surface,
    reads: std::sync::Mutex<Vec<VertexNormalRecord>>,
}
impl<'s> Ends<'s> {
    pub(crate) fn new(surface: &'s Surface) -> Self {
        Self {
            surface,
            reads: std::sync::Mutex::default(),
            split: OnceLock::default(),
        }
    }

    /// Keep a reader tied to the exact same immutable support. Reuse
    /// basis functions, never a triangle decision after a split.
    fn split_jets(&self) -> Option<&crate::sampled::Jets<'s>> {
        matches!(self.surface, Surface::Nurbs(_)).then(|| {
            self.split
                .get_or_init(|| std::sync::Mutex::new(crate::fast_jet::Reader::new(self.surface)))
        })
    }

    fn orientation(
        &self,
        uv: Point2,
        side: [Approach; 2],
        tri: [Point3; 3],
    ) -> Option<(Vec3, i32)> {
        let key = [uv.x.to_bits(), uv.y.to_bits()];
        let mut reads = self
            .reads
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some((_, _, normal)) = reads.iter().find(|(k, s, _)| *k == key && *s == side) {
            return Some(normal.orientation(tri));
        }
        let normal = endpoint_normal(self.surface, uv, side)?;
        let value = normal.orientation(tri);
        if reads.len() == 8 {
            reads.swap_remove(0);
        }
        reads.push((key, side, normal));
        Some(value)
    }
}

#[cfg(test)]
fn endpoint_orientation(
    surface: &Surface,
    uv: Point2,
    sides: [Approach; 2],
    at: [Point3; 3],
) -> Option<(Vec3, i32)> {
    Ends::new(surface).orientation(uv, sides, at)
}

/// Normal and orientation at a corner interpolated by its tensor patch.
/// A side with multiplicity at least its degree starts at its first
/// control and has a positive multiple of its first difference as
/// tangent (negate the difference at the opposite end). For rational
/// coordinates H/w the numerator of that difference is w H1 - w1 H.
/// Every scalar dropped before testing the sign is strictly positive.
fn endpoint_normal(surface: &Surface, uv: Point2, sides: [Approach; 2]) -> Option<CornerNormal> {
    use scx_num::expansion::{Expansion, cross3, scale3, sub3};
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    if !std::ptr::eq(net.as_ref(), net.formula()) {
        return None;
    }
    let endpoint = |axis, t, side| {
        let (l, r) = net.knot_vector(axis).ends();
        if t < l || t > r {
            return None;
        }
        let (t, side) = net.home(axis, t, side);
        let p = net.degree(axis);
        let s = net.knot_vector(axis).span(t, side).ok()?;
        let knots = net.knots(axis);
        if p == 0 || p > s {
            return None;
        }
        if knots.get(s + 1 - p..=s)?.iter().all(|&x| x == t) {
            Some((s - p, s - p + 1, false))
        } else if knots.get(s + 1..=s + p)?.iter().all(|&x| x == t) {
            Some((s, s - 1, true))
        } else {
            None
        }
    };
    let (u, u1, rev_u) = endpoint(ParamAxis::U, uv.x, sides[0])?;
    let (v, v1, rev_v) = endpoint(ParamAxis::V, uv.y, sides[1])?;
    let ctrl = net.weighted_points().unwrap_or_else(|| net.points());
    let read = |r: usize, c: usize| {
        if c >= ctrl.ncols() {
            return None;
        }
        let k = r.checked_mul(ctrl.ncols())?.checked_add(c)?;
        let p = ctrl.points().get(k).copied()?.map(Expansion::of);
        let w = Expansion::of(match net.weights() {
            Some(w) => *w.points().get(k)?,
            None => 1.,
        });
        Some((p, w))
    };
    let (x, w) = read(u, v)?;
    let delta = |r, c| {
        let (y, z) = read(r, c)?;
        Some(sub3(&scale3(&y, &w), &scale3(&x, &z)))
    };
    let mut normal = cross3(&delta(u1, v)?, &delta(u, v1)?);
    if rev_u != rev_v {
        normal = normal.map(|x| x.neg());
    }
    // Use a scaled copy for the variation test only. Even a very
    // small normal whose squared norm underflows still has a sign.
    let mut scale = Expansion::of(0.);
    for n in &normal {
        let x = if n.sign() < 0 { n.neg() } else { n.clone() };
        if x.sub(&scale).sign() > 0 {
            scale = x;
        }
    }
    if scale.sign() == 0 {
        return None;
    }
    let [x, y, z] = normal.each_ref().map(|n| n.quotient(&scale));
    Some(CornerNormal {
        bounds: normal.each_ref().map(Expansion::enclosure),
        exact: normal,
        direction: Vec3::new(x, y, z).normalized()?.as_vec(),
    })
}
/// Rehearse a terminal strip against the true one-sided normal.
/// A very short terminal chord can lie outside the tangent cone.
/// If the near triangle turns back but the other wire is visible,
/// bisect the already proposed half nearest the cone. Otherwise
/// seek the first dyadic sample on the far chord that is visible.
/// This proposes an extra station only. The wire cutter evaluates
/// the actual edge and all ordinary triangle tests remain active.
pub(crate) fn biased_tip(
    s: &Points,
    surface: &Surface,
    corner: [usize; 3],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Split>, TessError> {
    // A geometric dead end is optional. Exhaustion and cancellation are
    // sticky and have to escape even when no station was found.
    let proposal = predict_tip(s, surface, corner, zone, || {
        stop.check().ok()?;
        budget.charge(1).ok()
    });
    budget.charge(0)?;
    stop.check()?;
    Ok(proposal)
}

fn predict_tip(
    s: &Points,
    surface: &Surface,
    [v, near, cut]: [usize; 3],
    zone: f64,
    mut visit: impl FnMut() -> Option<()>,
) -> Option<Split> {
    // Bound speculative work on long chains of short boundary sides.
    if s.segments.len() > 512 {
        return None;
    }
    crate::shape::cuttable(s, v as u32, cut as u32, zone)?;
    let a = s.uv.get(v).copied()?;
    let b = s.uv.get(near).copied()?;
    let c = s.uv.get(cut).copied()?;
    let shortest = zone * crate::shape::SHORTEST;
    // The target chord error is not a minimum edge length. A shorter
    // station may be necessary for orientation at a narrow corner.
    // Keep only the wire cutter's actual minimum spacing.
    if (s.at.get(cut).copied()? - s.at.get(v).copied()?).length() <= 4. * shortest {
        return None;
    }
    visit()?;
    if !ill_conditioned_jet(surface, a, b.midpoint(c)) {
        return None;
    }
    visit()?;
    if !sags_past(
        s,
        surface,
        [v as u32, cut as u32],
        Some(s.at.get(near).copied()?),
    )? {
        return None;
    }
    let side = |x, y| {
        if y < x {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let d = b.midpoint(c);
    let toward = [side(a.x, d.x), side(a.y, d.y)];
    let direction = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    if !direction.is_finite() || direction == 0. {
        return None;
    }
    visit()?;
    let normal = endpoint_normal(surface, a, toward)?;
    let faced = |d: Point2, at: Point3| {
        let sign = (b.x - a.x) * (d.y - a.y) - (b.y - a.y) * (d.x - a.x);
        if !sign.is_finite() || sign * direction <= 0. {
            return None;
        }
        let tri = if sign > 0. {
            [s.at.get(v).copied()?, s.at.get(near).copied()?, at]
        } else {
            [s.at.get(v).copied()?, at, s.at.get(near).copied()?]
        };
        Some(normal.orientation(tri).1 > 0)
    };
    // A coordinate at a repeated knot can interpolate the corner of
    // a span without being at the boundary of the whole surface.
    // Test the adjacent chord first. Its other end may lie beyond a
    // short interpolating side. In that case refining the opposite
    // chord can never straighten this particular corner triangle.
    let upright = |uv: Point2, at: Point3| {
        let tri = if direction > 0. {
            [s.at.get(v).copied()?, s.at.get(near).copied()?, at]
        } else {
            [s.at.get(v).copied()?, at, s.at.get(near).copied()?]
        };
        let n = (tri[1] - tri[0]).cross(tri[2] - tri[0]);
        Some(faced(uv, at)? && !leans(normal.direction.dot(n), n))
    };
    if upright(c, s.at.get(cut).copied()?)? {
        return None;
    }
    let mut uv = c;
    let mut at = 1.;
    for _ in 0..f64::MANTISSA_DIGITS {
        let next = uv.midpoint(a);
        if next == uv || next == a {
            break;
        }
        uv = next;
        at *= 0.5;
        visit()?;
        let p = surface.point(uv);
        if (p - s.at.get(v).copied()?).length() <= shortest
            || (p - s.at.get(cut).copied()?).length() <= shortest
        {
            break;
        }
        if upright(uv, p)? {
            return Some(Split {
                ends: [s.mesh.get(v).copied()??, s.mesh.get(cut).copied()??],
                at,
            });
        }
    }
    if faced(s.uv.get(cut).copied()?, s.at.get(cut).copied()?)? {
        return None;
    }
    let (mut prev, mut i) = (v, near);
    for _ in 0..8 {
        visit()?;
        let mut next = s.segments.iter().filter_map(|&[x, y]| {
            let (x, y) = (x as usize, y as usize);
            if i == x && prev != y {
                Some(y)
            } else if i == y && prev != x {
                Some(x)
            } else {
                None
            }
        });
        let (Some(k), None) = (next.next(), next.next()) else {
            return None;
        };
        if (s.at.get(k).copied()? - s.at.get(i).copied()?).length() > shortest {
            if !faced(s.uv.get(k).copied()?, s.at.get(k).copied()?)? {
                crate::shape::cuttable(s, i as u32, k as u32, zone)?;
                // The UV chord is only a predictor. A curved trim may
                // put the actual edge sample at a different parameter.
                let mut uv = s.uv.get(k).copied()?;
                let mut at = 1.;
                let steps = f64::MANTISSA_DIGITS;
                for _ in 0..steps {
                    let next = uv.midpoint(s.uv.get(i).copied()?);
                    if next == uv || next == s.uv.get(i).copied()? {
                        return None;
                    }
                    uv = next;
                    at *= 0.5;
                    visit()?;
                    let p = surface.point(uv);
                    if (p - s.at.get(i).copied()?).length() <= shortest
                        || (p - s.at.get(k).copied()?).length() <= shortest
                    {
                        return None;
                    }
                    if faced(uv, p)? {
                        return Some(Split {
                            ends: [s.mesh.get(i).copied()??, s.mesh.get(k).copied()??],
                            at,
                        });
                    }
                }
                return None;
            }
            return Some(Split {
                ends: [s.mesh.get(v).copied()??, s.mesh.get(cut).copied()??],
                at: 0.25,
            });
        }
        if k == v {
            return None;
        }
        prev = i;
        i = k;
    }
    None
}

/// Look for a reversal very close to a nearly singular corner. This
/// is an additional rejection test. An unsuccessful search supplies
/// no evidence of positive orientation.
///
/// On a clamped Bezier span measured inwards let H = (P,w), after
/// translating its first point to zero. Up to positive factors the
/// projected Jacobian is
///     w (Pu x Pv) - wu (P x Pv) - wv (Pu x P).
/// In its derivative at P=0 all first derivatives of w cancel.
/// Thus six homogeneous nodes give both first derivatives of the
/// projection. Use the resulting slope to select a probe, never to
/// decide its sign. The probe lies on a segment of the UV triangle.
fn corner_reversal(s: &Surface, origin: Point2, c: &Corners) -> Option<bool> {
    let Surface::Nurbs(net) = s else { return None };
    if !std::ptr::eq(net.as_ref(), net.formula()) {
        return None;
    }
    let ctrl = net.weighted_points().unwrap_or_else(|| net.points());
    let axis = |dir, t, n: usize| {
        let p = net.degree(dir);
        if p < 2 || n <= p {
            return None;
        }
        let knots = net.knots(dir);
        if knots.len() != n + p + 1 {
            return None;
        }
        let rev = t == *knots.last()?;
        let get = |i: usize| {
            knots
                .get(if rev { knots.len() - 1 - i } else { i })
                .copied()
        };
        let end = get(p + 1)?;
        if !((0..=p).all(|i| get(i) == Some(t)) && (p + 1..=2 * p).all(|i| get(i) == Some(end)))
            || end == t
        {
            return None;
        }
        Some((p, rev, end))
    };
    let (p, r, u) = axis(ParamAxis::U, origin.x, ctrl.nrows())?;
    let (q, s, v) = axis(ParamAxis::V, origin.y, ctrl.ncols())?;
    let index = |i: usize, j: usize| {
        let i = if r { ctrl.nrows() - 1 - i } else { i };
        let j = if s { ctrl.ncols() - 1 - j } else { j };
        i * ctrl.ncols() + j
    };
    let off = *net.points().points().get(index(0, 0))?;
    let read = |i, j| -> Option<[Ivl; 4]> {
        let k = index(i, j);
        let x = *ctrl.points().get(k)?;
        let w = match net.weights() {
            None => 1.,
            Some(w) => *w.points().get(k)?,
        };
        if !(w > 0. && w.is_finite()) {
            return None;
        }
        let delta = |a, b| scx_nurbs::numerator_off(a, w, b).unwrap_or_else(|| Ivl::from(0.));
        Some([
            delta(x[0], off[0]),
            delta(x[1], off[1]),
            delta(x[2], off[2]),
            Ivl::from(w),
        ])
    };
    let sub = |a: [Ivl; 4], b: [Ivl; 4]| [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]];
    let [a, b, d] = c.at;
    let coords = |p: Point3| {
        [
            Ivl::from(p.x),
            Ivl::from(p.y),
            Ivl::from(p.z),
            Ivl::from(1.),
        ]
    };
    let cross = |[a, b, c, _]: [Ivl; 4], [x, y, z, _]: [Ivl; 4]| {
        [b * z - c * y, c * x - a * z, a * y - b * x]
    };
    let tri = cross(sub(coords(b), coords(a)), sub(coords(d), coords(a)));
    let proj = |x, y| {
        let k = cross(x, y);
        let val = k[0] * tri[0] + k[1] * tri[1] + k[2] * tri[2];
        if r == s { val } else { Ivl::from(0.) - val }
    };
    let o = read(0, 0)?;
    let delta = |i, j| -> Option<[Ivl; 4]> {
        let z = read(i, j)?;
        Some([
            o[3] * z[0] - z[3] * o[0],
            o[3] * z[1] - z[3] * o[1],
            o[3] * z[2] - z[3] * o[2],
            o[3] * z[3] - z[3] * o[3],
        ])
    };
    let a = delta(1, 0)?;
    let b = delta(0, 1)?;
    let h = proj(a, b);
    let mix = sub(sub(delta(1, 1)?, a), b);
    let du = proj(sub(sub(delta(2, 0)?, a), a), b) * Ivl::from((p - 1) as f64)
        + proj(a, mix) * Ivl::from(p as f64);
    let dv = proj(mix, b) * Ivl::from(q as f64)
        + proj(a, sub(sub(delta(0, 2)?, b), b)) * Ivl::from((q - 1) as f64);
    if !h.is_finite() || h.mid() <= 0. {
        return None;
    }
    // Evaluate the point and the penultimate difference using the
    // same work array. The omitted degree factors are positive.
    let eval = |row: &mut [[Ivl; 4]], t: Ivl| {
        for n in (2..=row.len()).rev() {
            for j in 0..n - 1 {
                let x = *row.get(j)?;
                let d = sub(*row.get(j + 1)?, x);
                *row.get_mut(j)? = [
                    x[0] + t * d[0],
                    x[1] + t * d[1],
                    x[2] + t * d[2],
                    x[3] + t * d[3],
                ];
                if n == 2 {
                    return Some((*row.first()?, d));
                }
            }
        }
        Some((*row.first()?, [Ivl::from(0.); 4]))
    };
    for pt in c.uv {
        if pt == origin {
            continue;
        }
        // A displacement along a chart edge has an exact zero
        // component. Outward rounding around zero would straddle
        // the domain and suppress the one-sided test on that edge.
        let fraction = |a: f64, b: f64, e: f64| {
            if a == b {
                Ivl::from(0.)
            } else {
                (Ivl::from(a) - Ivl::from(b)) / (Ivl::from(e) - Ivl::from(b))
            }
        };
        let x = fraction(pt.x, origin.x, u);
        let y = fraction(pt.y, origin.y, v);
        let slope = (du * x + dv * y).mid();
        if slope >= 0. || !slope.is_finite() {
            continue;
        }
        let t = -2. * h.mid() / slope;
        if !(t > 0. && t <= 1.) {
            continue;
        }
        let scale = |a: Ivl| {
            if a.lo == 0. && a.hi == 0. {
                a
            } else {
                a * Ivl::from(t)
            }
        };
        let (x, y) = (scale(x), scale(y));
        if x.lo < 0. || y.lo < 0. || x.hi > 1. || y.hi > 1. {
            continue;
        }
        let mut points = Vec::with_capacity(p + 1);
        let mut across = Vec::with_capacity(p + 1);
        let mut row = Vec::with_capacity(q + 1);
        for i in 0..=p {
            row.clear();
            for j in 0..=q {
                row.push(read(i, j)?);
            }
            let (h, b) = eval(&mut row, y)?;
            points.push(h);
            across.push(b);
        }
        let (h, a) = eval(&mut points, x)?;
        let (b, _) = eval(&mut across, x)?;
        let sign = h[3] * proj(a, b) - a[3] * proj(h, b) - b[3] * proj(a, h);
        if sign.is_finite() && sign.hi < 0. {
            return Some(true);
        }
    }
    Some(false)
}

/// Sample a leaning triangle from the interior of its chart. At a
/// tapered end the normal can turn back between the centre and a
/// corner. Follow that median while its normal changes by as much
/// as the distance to the plane perpendicular to the triangle.
pub(crate) fn inside_turn(ends: &Ends<'_>, c: &Corners, n: Vec3) -> bool {
    let surface = ends.surface;
    if c.pole.iter().any(|&p| p) {
        return false;
    }
    let g = middle(c.uv, c.pole);
    let Some(face) = n.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return true;
    };
    c.uv.iter().any(|&v| {
        let side = |x, y| {
            if y < x {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let toward = [side(v.x, g.x), side(v.y, g.y)];
        let at = if let Some((at, sign)) = ends.orientation(v, toward, c.at) {
            if sign <= 0 {
                return true;
            }
            if ill_conditioned_corner(surface, v, g) && corner_reversal(surface, v, c) == Some(true)
            {
                return true;
            }
            at
        } else {
            let Some(at) = surface
                .normal(v, toward)
                .map(scx_num::math::UnitVec3::as_vec)
            else {
                return false;
            };
            if face.dot(at) <= 0. {
                return true;
            }
            at
        };
        let mut p = g;
        for _ in 0..6 {
            p = v.midpoint(p);
            if p == v {
                break;
            }
            let Some(here) = surface
                .normal(p, toward)
                .map(scx_num::math::UnitVec3::as_vec)
            else {
                break;
            };
            let margin = face.dot(here);
            if margin <= 0. {
                return true;
            }
            if (here - at).length_squared() < margin * margin {
                break;
            }
        }
        false
    })
}

/// Whether the triangle faces away at the middle or a sampled
/// limiting normal along a narrow spline triangle.
fn faces_from(ends: &Ends<'_>, c: &Corners) -> bool {
    let surface = ends.surface;
    let [a, b, d] = c.at;
    let normal = (b - a).cross(d - a);
    let center = middle(c.uv, c.pole);
    let side = [Approach::Above; 2];
    let at = match ends.split_jets() {
        Some(j) => j
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .normal(center, side),
        None => surface.normal(center, side),
    };
    at.is_some_and(|v| {
        let up = v.as_vec().dot(normal);
        up <= 0.
            || (leans(up, normal)
                && matches!(surface, Surface::Nurbs(_))
                && inside_turn(ends, c, normal))
    })
}

/// The triangles on each side of a triangulation.
// Most sides have one or two incident triangles. Keep those IDs in
// the table. The other cases retain every incident triangle in order.
enum Incident {
    Inline([u32; 2], usize),
    Spill(Vec<u32>),
}
impl Default for Incident {
    fn default() -> Self {
        Self::Inline([0; 2], 0)
    }
}
impl Incident {
    fn remove(&mut self, o: u32) {
        match self {
            Self::Inline(ids, count) => {
                if let Some([a, b]) = ids.get(..*count) {
                    if *a == o {
                        let other = *b;
                        *ids = [other, 0];
                        *count = usize::from(other != o);
                    } else if *b == o {
                        *count = 1;
                    }
                } else if *count == 1 && ids[0] == o {
                    *count = 0;
                }
            }
            Self::Spill(ids) => ids.retain(|id| *id != o),
        }
    }

    fn push(&mut self, id: u32) {
        match self {
            Self::Inline(a, n) if *n < 2 => {
                if *n == 0 {
                    a[0] = id;
                } else {
                    a[1] = id;
                }
                *n += 1;
            }
            Self::Inline([a, b], _) => *self = Self::Spill(vec![*a, *b, id]),
            Self::Spill(ids) => ids.push(id),
        }
    }
    fn as_slice(&self) -> &[u32] {
        self
    }
}
impl std::ops::Deref for Incident {
    type Target = [u32];
    fn deref(&self) -> &[u32] {
        match self {
            Self::Inline(a, 0) => &a[..0],
            Self::Inline(a, 1) => &a[..1],
            Self::Inline(a, _) => a,
            Self::Spill(a) => a,
        }
    }
}
impl std::ops::DerefMut for Incident {
    fn deref_mut(&mut self) -> &mut [u32] {
        match self {
            Self::Inline(a, 0) => &mut a[..0],
            Self::Inline(a, 1) => &mut a[..1],
            Self::Inline(a, _) => a,
            Self::Spill(a) => a,
        }
    }
}
type Sides = HashMap<(u32, u32), Incident, BuildHasherDefault<crate::shape::SideHasher>>;

/// Two triangles on one side, joined the other way ([`flip_for`]).
struct Flip {
    /// The triangle across the side.
    across: u32,
    /// What the triangle and the one across become.
    tris: [[u32; 3]; 2],
    /// The side they shared, and the one they share after.
    old: (u32, u32),
    new: (u32, u32),
    /// The side the triangle takes from the one across, and the one it gives.
    taken: (u32, u32),
    given: (u32, u32),
}

impl Flip {
    /// Joins triangle `ti` and the one across the other way in `tris` and `sides`.
    fn join(self, ti: u32, tris: &mut [[u32; 3]], sides: &mut Sides) -> Option<()> {
        for (i, t) in [(ti, self.tris[0]), (self.across, self.tris[1])] {
            *tris.get_mut(i as usize)? = t;
        }
        sides.remove(&self.old);
        for (e, from, to) in [(self.taken, self.across, ti), (self.given, ti, self.across)] {
            let on = sides.entry(e).or_default();
            for x in on.iter_mut().filter(|x| **x == from) {
                *x = to;
            }
        }
        sides.insert(self.new, Incident::Inline([ti, self.across], 2));
        Some(())
    }
}

/// Lays down the triangles of `tris` that stand on `surface` on boundary points alone: each is
/// joined the other way with the one across its inner side where neither then stands.
///
/// The plane a sampled spline face is triangulated in is stretched between each two lattice lines
/// on its own, so an edge nearly straight in `uv` bends there at every line it crosses, and three
/// of its points can make a triangle where no lattice point is near. In space they lie in the
/// edge's own plane: where an edge cuts the face square, the triangle stands on the face, and
/// halving the edge only makes more of them.
///
/// Returns how many ears were tried. One that cannot be laid is tried again only once a flip has
/// changed a triangle beside it: `n` ears are tried once each, and at most four again after each
/// flip, so under `5 n` times. Each try asks `stop`, under a display cap too. `lost` is the
/// error for an index out of range.
fn lay_ears(
    s: &Points,
    tris: &mut [[u32; 3]],
    surface: &Surface,
    stop: &Stop,
    lost: &dyn Fn() -> TessError,
) -> Result<usize, TessError> {
    // Evaluate the very same first derivatives as Surface::normal.
    // Allocate the face-local reader lazily: most triangles have an
    // interior vertex and never need this early orientation check.
    let mut reader = None;
    let cache = tris.len() >= 64 && matches!(surface, Surface::Nurbs(_));
    let mut stands = |c: &Corners| {
        let [a, b, d] = c.at;
        let n = (b - a).cross(d - a);
        let q = middle(c.uv, c.pole);
        let side = [Approach::Above; 2];
        let normal = if cache {
            reader
                .get_or_insert_with(|| crate::fast_jet::Reader::new(surface))
                .normal(q, side)
        } else {
            surface.normal(q, side)
        };
        normal.is_some_and(|m| m.as_vec().dot(n) <= 0.0 || leans(m.as_vec().dot(n), n))
    };
    let mut ear = |t: [u32; 3]| {
        t.iter()
            .all(|&i| s.mesh.get(i as usize).is_some_and(Option::is_some))
            && corners(s, t).is_some_and(|c| stands(&c))
    };
    // The ears to try: by index, then as the flips free them.
    let mut queue = VecDeque::new();
    for (i, &t) in tris.iter().enumerate() {
        if ear(t) {
            queue.push_back(u32::try_from(i).map_err(|_| lost())?);
        }
    }
    if queue.is_empty() {
        return Ok(0);
    }
    let mut standing: BTreeSet<u32> = queue.iter().copied().collect();
    let mut sides = Sides::with_capacity_and_hasher(
        tris.len().saturating_mul(2),
        BuildHasherDefault::default(),
    );
    for (i, t) in tris.iter().enumerate() {
        let i = u32::try_from(i).map_err(|_| lost())?;
        for [a, b] in turns(*t) {
            sides.entry(side_of(a, b)).or_default().push(i);
        }
    }
    let mut kept: Vec<_> = s.segments.iter().map(|&[a, b]| side_of(a, b)).collect();
    kept.sort_unstable();
    let free = |e| kept.binary_search(&e).is_err();
    let mut laid = |c: &Corners| !stands(c);
    let mut tried = 0;
    while let Some(i) = queue.pop_front() {
        // Laid down with the ear across it.
        if !standing.contains(&i) {
            continue;
        }
        stop.check()?;
        tried += 1;
        let t = *tris.get(i as usize).ok_or_else(lost)?;
        let [a, b, c] = corners(s, t).ok_or_else(lost)?.at;
        let len = [a.distance(b), b.distance(c), c.distance(a)];
        let Some(f) = flip_for(s, &mut laid, tris, &sides, &free, i, len) else {
            continue;
        };
        let (made, across) = (f.tris, f.across);
        f.join(i, tris, &mut sides).ok_or_else(lost)?;
        standing.remove(&i);
        standing.remove(&across);
        for [a, b] in made.into_iter().flat_map(turns) {
            let on = sides.get(&side_of(a, b)).into_iter().flat_map(|x| x.iter());
            queue.extend(on.filter(|o| standing.contains(o)));
        }
    }
    Ok(tried)
}

/// Whether the corners `uv` run counterclockwise, as every triangle's do in its frame.
fn turns_left([a, b, c]: [Point2; 3]) -> bool {
    scx_num::predicates::orient2d(a, b, c).is_gt()
}

/// Lays right the triangles of `tris` the warped frame joined wrongly: those `new`
/// that `wrong` names are taken out with the triangles they lie over, and the hole is filled by
/// triangles from one corner, each of them `right` ([`hole_at`]). `right` holds of no triangle
/// that is `wrong`.
///
/// The warp ([`Warp`]) is straight only between two of its lines: a side across a line is
/// straight in the frame and bent there in `uv`. So of points nearly in line on both sides of
/// one, the middle one can lie left of the long side in the frame and right of it in `uv` and on
/// the surface. That triangle lies upside down over the ones across its long side, and its
/// centroid in `uv` lies outside it in the frame: put in, it splits another triangle and is asked
/// for again the next round, which refused the face (PF11279).
///
/// Every hole filled leaves one wrong triangle fewer at least, so it ends; and the triangles
/// tried in a call and those taken out for them, in holes filled or not, are together no more
/// than the face has. Each is paid for before it is taken. A wrong triangle whose hole runs into an edge or a crease, or that has no
/// side to open, stays as it is, for its reading to refuse.
///
/// Returns, for the triangles that stay, the ones not `right` that their holes would have had on
/// an edge's or a crease's side: where that side's chord sags past the corner, only cutting it
/// lets the hole be filled.
// perf: one exact orientation test and one normal for each triangle not read before, on a
// proved face in a warped frame only.
fn turn_right(
    s: &Points,
    tris: &mut [[u32; 3]],
    new: &dyn Fn([u32; 3]) -> bool,
    wrong: &dyn Fn([u32; 3]) -> bool,
    right: &dyn Fn(&Corners) -> bool,
    budget: &mut Budget,
    stop: &Stop,
    lost: &dyn Fn() -> TessError,
) -> Result<Vec<[u32; 3]>, TessError> {
    // A unit a triangle, for this look at it and for its sides below (of which each segment is
    // one).
    budget.charge(tris.len() as u64)?;
    let (mut left, mut held) = (Vec::new(), Vec::new());
    for (i, t) in tris.iter().enumerate() {
        stop.check()?;
        if new(*t) && wrong(*t) {
            left.push(i);
        }
    }
    if left.is_empty() {
        return Ok(held);
    }
    let mut sides = Sides::default();
    for (i, t) in tris.iter().enumerate() {
        stop.check()?;
        let i = u32::try_from(i).map_err(|_| lost())?;
        for [a, b] in turns(*t) {
            sides.entry(side_of(a, b)).or_default().push(i);
        }
    }
    let mut kept = Vec::with_capacity(s.segments.len());
    for &[a, b] in &s.segments {
        stop.check()?;
        kept.push(side_of(a, b));
    }
    kept.sort_unstable();
    let mut room = tris.len();
    // One hole can free another: again while one was filled.
    loop {
        let before = left.len();
        let mut stay = Vec::new();
        held.clear();
        for i in left {
            stop.check()?;
            if room == 0 {
                return Ok(held);
            }
            budget.charge(1)?;
            room -= 1;
            // Taken out with an earlier one.
            if !tris.get(i).is_some_and(|t| wrong(*t)) {
                continue;
            }
            let from = held.len();
            let mut hole = None;
            let mut ends = SplitEnds {
                budget: &mut *budget,
                stop,
                room: &mut room,
            };
            for k in longest_first(s, *tris.get(i).ok_or_else(lost)?).ok_or_else(lost)? {
                let at = (i, k);
                hole = hole_at(
                    s, tris, &sides, &kept, at, right, &mut ends, &mut held, lost,
                )?;
                if hole.is_some() {
                    break;
                }
            }
            let Some(hole) = hole else {
                stay.push(i);
                continue;
            };
            held.truncate(from);
            for &(o, _) in &hole {
                stop.check()?;
                for [a, b] in turns(*tris.get(o as usize).ok_or_else(lost)?) {
                    if let Some(on) = sides.get_mut(&side_of(a, b)) {
                        on.remove(o);
                    }
                }
            }
            for (o, t) in hole {
                stop.check()?;
                *tris.get_mut(o as usize).ok_or_else(lost)? = t;
                for [a, b] in turns(t) {
                    sides.entry(side_of(a, b)).or_default().push(o);
                }
            }
        }
        if stay.is_empty() || stay.len() == before {
            return Ok(held);
        }
        left = stay;
    }
}

/// The sides of `t` by their first corner's place in it, the longest in space first. `None` for
/// an index out of range.
fn longest_first(s: &Points, t: [u32; 3]) -> Option<[usize; 3]> {
    let [a, b, c] = corners(s, t)?.at;
    let len = [a.distance(b), b.distance(c), c.distance(a)];
    let mut order = [0, 1, 2].map(|k| (k, len.get(k).copied().unwrap_or(0.0)));
    order.sort_by(|x, y| y.1.total_cmp(&x.1));
    Some(order.map(|(k, _)| k))
}

/// The triangles a hole takes out, each with the one put in its place ([`hole_at`]).
type Hole = Vec<(u32, [u32; 3])>;

/// What ends the walk of [`hole_at`]: the work paid for, the caller's stop, and how many more
/// triangles the call may take out.
struct SplitEnds<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    room: &'a mut usize,
}

/// The hole that lays triangle `i` of `tris` right: each triangle taken out, `i` first, with the
/// one put in its place. `None` where there is none.
///
/// Side `k` of `i` is opened towards the corner across it: the triangle over that side goes, and
/// so does the next one over each side of the hole that would not make a `right` triangle with
/// the corner. A hole of `k` triangles is filled by `k` from the corner. A side of `kept` (sorted)
/// is not opened, nor one whose other triangle has the corner too; and a hole that meets itself in
/// a point, or whose new side is there already, is none. Where there is no hole, the triangle that
/// a side of `kept` kept from being `right` is added to `held`.
///
/// # Errors
///
/// Each triangle is paid for before it is taken out, whether the hole is made or not, and the stop
/// is asked at every side: either ends the walk with its error, never as a hole there is not.
fn hole_at(
    s: &Points,
    tris: &[[u32; 3]],
    sides: &Sides,
    kept: &[(u32, u32)],
    (i, k): (usize, usize),
    right: &dyn Fn(&Corners) -> bool,
    ends: &mut SplitEnds<'_>,
    held: &mut Vec<[u32; 3]>,
    lost: &dyn Fn() -> TessError,
) -> Result<Option<Hole>, TessError> {
    let [a, b, c] = rotated(*tris.get(i).ok_or_else(lost)?, k);
    let first = u32::try_from(i).map_err(|_| lost())?;
    let (mut out, mut made) = (vec![first], Vec::new());
    let mut gone = BTreeSet::from([first]);
    // The hole's outline still to join to the corner, the way round it runs; the first side is
    // always opened. The points on it, each once.
    let mut open = vec![[a, b]];
    let mut points = BTreeSet::from([a, b]);
    while let Some([p, q]) = open.pop() {
        ends.stop.check()?;
        let new = [p, q, c];
        if out.len() > 1 && right(&corners(s, new).ok_or_else(lost)?) {
            made.push(new);
            continue;
        }
        let side = side_of(p, q);
        if kept.binary_search(&side).is_ok() {
            held.push(new);
            return Ok(None);
        }
        let over = sides
            .get(&side)
            .into_iter()
            .flat_map(|ids| ids.iter().copied());
        let Some(o) = over.into_iter().find(|o| !gone.contains(o)) else {
            return Ok(None);
        };
        if *ends.room == 0 {
            return Ok(None);
        }
        ends.budget.charge(1)?;
        *ends.room -= 1;
        let across = *tris.get(o as usize).ok_or_else(lost)?;
        let Some(d) = across.into_iter().find(|&x| x != p && x != q) else {
            return Ok(None);
        };
        let there = sides.get(&side_of(c, d)).is_some_and(|on| !on.is_empty());
        if d == c || there || !points.insert(d) {
            return Ok(None);
        }
        out.push(o);
        gone.insert(o);
        open.extend([[p, d], [d, q]]);
    }
    Ok(Some(out.into_iter().zip(made).collect()))
}

/// The flip that lays down triangle `ti`, or `None`
/// (the pin's `mesher::sag::flip_with_pos`, its folded case): its longest side first (`len`, side
/// `k` from corner `k`), of those `free`, whose two triangles joined the other way both keep their
/// turn in `uv` and are `laid`. The chord of the new triangles is `reader`'s to hold: they are
/// read as any other.
fn flip_for(
    s: &Points,
    mut laid: impl FnMut(&Corners) -> bool,
    tris: &[[u32; 3]],
    sides: &Sides,
    free: &dyn Fn((u32, u32)) -> bool,
    ti: u32,
    len: [f64; 3],
) -> Option<Flip> {
    let t = *tris.get(ti as usize)?;
    let mut order = [0, 1, 2].map(|k| (k, len.get(k).copied().unwrap_or(0.0)));
    order.sort_by(|x, y| y.1.total_cmp(&x.1));
    order.into_iter().find_map(|(k, _)| {
        let [a, b, c] = rotated(t, k);
        let old = side_of(a, b);
        if !free(old) {
            return None;
        }
        let across = sides.get(&old)?.iter().copied().find(|&o| o != ti)?;
        let other = *tris.get(across as usize)?;
        let d = other.into_iter().find(|&x| x != a && x != b)?;
        let new = side_of(c, d);
        if c == d || sides.contains_key(&new) {
            return None;
        }
        let made = [[a, d, c], [d, b, c]];
        let turn = |t: [u32; 3]| {
            let [Some(x), Some(y), Some(z)] = t.map(|i| s.uv.get(i as usize).copied()) else {
                return None;
            };
            Some(scx_num::predicates::orient2d(x, y, z).is_gt())
        };
        let kept = turn(other)?;
        made.iter()
            .all(|&t| turn(t) == Some(kept) && corners(s, t).is_some_and(|c| laid(&c)))
            .then_some(Flip {
                across,
                tris: made,
                old,
                new,
                taken: side_of(a, d),
                given: side_of(b, c),
            })
    })
}

/// What [`split_sides`] leaves of a face: the most its triangles were read off the surface
/// (those that hold), the ones that lean, the ones still failing, and whether it stopped at its
/// points or with a triangle failing.
struct SplitSides {
    worst: f64,
    leaning: Vec<[u32; 3]>,
    failing: Vec<[u32; 3]>,
    capped: bool,
}

/// A side by its ends, the lower first.
const fn side_of(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

/// The widest corner, past which a triangle is split along its longest side, alone and along
/// a propagation path (the pin's `mesher::sag::refine`, `flat_long_side(.., 150.0)` and
/// `(.., 90.0)`), in degrees.
const FLAT_ALONE: f64 = 150.0;
const FLAT_ACROSS: f64 = 90.0;

/// Twice a triangle's area in space, as a share of its longest side squared, at or below which
/// [`split_sides`] makes no such triangle: no area to draw.
const FLAT_AREA: f64 = 1e-6;

/// A display cap bounds the number of inserted points. Without one,
/// each turn of the refinement queue spends the caller's budget.
struct SplitWork<'a> {
    id: FaceId,
    room: Option<usize>,
    /// Whether a triangle facing away is turned by a flip ([`flip_for`]), not split.
    flips: bool,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl SplitWork<'_> {
    fn step(&mut self) -> Result<(), TessError> {
        self.stop.check()?;
        if self.room.is_none() {
            self.budget.charge(1)?;
        }
        Ok(())
    }
}

/// Refine the triangulation `tris` of `s` in place. On an uncapped strip, bisect the longest
/// inner side until every triangle holds. On a capped face ([`Capping`], row PF4538), follow
/// the pin's `mesher::sag::refine`, adding at most `room` points as follows.
///
/// Each triangle `reader` fails has the side the pin's test picks split at its `uv` middle
/// ([`crate::sampled::pin_split`]: the side inside the face whose middle lies farthest from the
/// surface, past the chord or with the centroid past it), both triangles on it together, so the
/// face stays conforming. A triangle the pin's test keeps is kept as it is, failing or not, so no
/// more is split than the pin splits. A side on the face's boundary (one triangle on it) or a pole
/// cap's fan is never split, nor any segment but a crease's or guide's (an edge's a slit has a
/// triangle either side of); a crease's or guide's segment inside the face is, cut at the new
/// point ([`cut_at`]), as the pin splits every side inside the face. Nor a side whose split
/// would make a triangle with no area in space ([`FLAT_AREA`]), as a pole's middle on an edge
/// through the pole would. A triangle whose widest
/// corner is past [`FLAT_ALONE`] splits its longest side instead, and a split never crosses a
/// triangle whose corner opposite its longest side is past [`FLAT_ACROSS`]: that side is split
/// first, along the path (Rivara's longest-edge propagation, the pin's; its lengths grow, so it
/// ends). Every triangle a split makes is read again. The triangulation is no longer Delaunay:
/// cells long along the way a face hardly bends stay long. Whether a triangle holds is
/// `reader`'s, as for any other face (the pin reads the same points, [`sampled_bound`],
/// [`crate::grid`]). `known` are triangles read before that held.
///
/// Where `work.flips` (a sampled spline face without a cap, PF8206) a triangle facing away from
/// the surface whose chord asks no split is laid down by a flip ([`flip_for`], the pin's
/// `mesher::sag::flip_with_pos`): three points of one lattice row, a rounding apart across it,
/// make a needle whose halves are needles too. One that cannot be flipped yet is tried again
/// once its neighbours changed, as the pin asks the sides round a flip again.
fn split_sides(
    s: &mut Points,
    tris: &mut Vec<[u32; 3]>,
    reader: &Reader<'_>,
    known: &Passed,
    ordered: Option<&[([u32; 3], Held)]>,
    tests: Option<&Comparisons>,
    mut memo: Option<&mut history::Pass>,
    chord: f64,
    mut work: SplitWork<'_>,
) -> Result<SplitSides, TessError> {
    let room = work.room;
    let id = work.id;
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(id),
        })
    };
    let mut basis = None;
    let surface = reader.surface;
    // A length limit may be shorter than the sampled chord floor.
    // The proved reader treats sides within the document zone as points.
    let shortest = if room.is_some() {
        chord * crate::sampled::SHORTEST
    } else {
        reader.zone
    };
    let mut segments: std::collections::HashSet<
        (u32, u32),
        BuildHasherDefault<crate::shape::SideHasher>,
    > = s.segments.iter().map(|&[a, b]| side_of(a, b)).collect();
    // Never split: the pole caps' fan sides and the segments that are neither a crease's nor a
    // guide's (an edge's, a slit's given twice included).
    let free: std::collections::HashSet<(u32, u32), BuildHasherDefault<crate::shape::SideHasher>> =
        s.creases
            .iter()
            .map(|&[a, b]| side_of(a, b))
            .chain(s.guides.iter().flat_map(|g| {
                g.windows(2).filter_map(|w| match *w {
                    [a, b] => Some(side_of(a, b)),
                    _ => None,
                })
            }))
            .collect();
    let fans: std::collections::HashSet<(u32, u32), BuildHasherDefault<crate::shape::SideHasher>> =
        s.fans
            .iter()
            .flat_map(|&[a, b, c]| [side_of(a, b), side_of(b, c), side_of(c, a)])
            .chain(
                s.segments
                    .iter()
                    .map(|&[a, b]| side_of(a, b))
                    .filter(|e| !free.contains(e)),
            )
            .collect();
    let mut sides = Sides::with_capacity_and_hasher(
        tris.len().saturating_mul(2),
        BuildHasherDefault::default(),
    );
    // Each triangle's reading while it stands, `None` till read.
    let mut read: Vec<Option<Option<Held>>> = Vec::with_capacity(tris.len());
    let mut order = ordered.map(|rows| rows.iter().peekable());
    for (ti, t) in tris.iter().enumerate() {
        work.step()?;
        read.push(if let Some(hits) = &mut order {
            // Holds were appended in sequence. Cuts leave the initial
            // walk before this function is reached. All others failed.
            Some(hits.next_if(|(at, _)| at == t).map(|(_, h)| *h))
        } else {
            known.get(&turned(*t)).map(|h| Some(*h))
        });
        let ti = u32::try_from(ti).map_err(|_| lost())?;
        for [a, b] in turns(*t) {
            sides.entry(side_of(a, b)).or_default().push(ti);
        }
    }
    let inner = |sides: &HashMap<(u32, u32), Incident, _>, e: (u32, u32)| {
        !fans.contains(&e) && sides.get(&e).is_some_and(|v: &Incident| v.len() == 2)
    };
    let limit = room.map(|n| s.uv.len().saturating_add(n));
    let mut queue: Vec<u32> = (0..u32::try_from(tris.len()).map_err(|_| lost())?)
        .rev()
        .collect();
    let mut boundary = None;
    let probe = |s: &Points,
                 t: [u32; 3],
                 boundary: &mut Option<Vec<[u32; 2]>>,
                 memo: &mut Option<&mut history::Pass>| {
        let Some(v) = memo.as_deref_mut() else {
            return reader.read(s, t, boundary);
        };
        let (read, limits) = if let Some(hit) = v.get(t) {
            hit
        } else {
            if let Some(tests) = tests {
                tests.reset();
            }
            let r = reader.read(s, t, boundary)?;
            (r, tests.map_or_default(Comparisons::limits))
        };
        v.keep(t, &read, limits);
        Some(read)
    };
    let mut capped = false;
    let ends = Ends::new(surface);
    // The triangles facing away that no flip turned, and whether any triangle changed since.
    let mut stuck: Vec<u32> = Vec::new();
    let mut changed = false;
    let length = |s: &Points, (a, b): (u32, u32)| {
        Some((*s.at.get(a as usize)? - *s.at.get(b as usize)?).length())
    };
    loop {
        let Some(ti) = queue.pop() else {
            // Each pass follows a flip or a split; both end.
            if stuck.is_empty() || !std::mem::take(&mut changed) {
                break;
            }
            queue.append(&mut stuck);
            continue;
        };
        work.step()?;
        if limit.is_some_and(|n| s.uv.len() >= n) {
            capped = true;
            break;
        }
        let t = *tris.get(ti as usize).ok_or_else(lost)?;
        let held = if let Some(h) = *read.get(ti as usize).ok_or_else(lost)? {
            h
        } else {
            let h = match probe(s, t, &mut boundary, &mut memo).ok_or_else(lost)? {
                Read::Holds(h) => Some(h),
                // A boundary segment failing alone is not cut here: no point inside mends
                // it, and the triangle is kept as it is, as the pin keeps it.
                Read::Cut(_) | Read::Fails => None,
            };
            *read.get_mut(ti as usize).ok_or_else(lost)? = Some(h);
            h
        };
        if held.is_some() {
            continue;
        }
        // Under a display cap, split only where the pin splits.
        let (mut c, _) = reader.corners_of(s, t, &mut boundary).ok_or_else(lost)?;
        let ts = turns(t);
        let mut len = [0.0; 3];
        for ((rim, l), [a, b]) in c.rim.iter_mut().zip(len.iter_mut()).zip(ts) {
            *rim = !inner(&sides, side_of(a, b));
            *l = length(s, (a, b)).ok_or_else(lost)?;
        }
        // Without a display cap the reader must accept every triangle. A
        // sampled sag can pass where the proved bound still fails (a
        // rung across the thread in a bore). Bisect the longest inner
        // side in that case, as in the other longest-side refinement.
        let split = if work.flips && faces_from(&ends, &c) {
            let asked = crate::sampled::pin_split(surface, ends.split_jets(), &c, chord, len);
            if asked.is_none() {
                let free = |e| inner(&sides, e) && !segments.contains(&e);
                let laid = |c: &Corners| !faces_from(&ends, c);
                if let Some(f) = flip_for(s, &laid, tris, &sides, &free, ti, len) {
                    let across = f.across;
                    f.join(ti, tris, &mut sides).ok_or_else(lost)?;
                    for i in [ti, across] {
                        *read.get_mut(i as usize).ok_or_else(lost)? = None;
                    }
                    queue.extend([ti, across]);
                    changed = true;
                } else {
                    stuck.push(ti);
                }
            }
            asked
        } else if room.is_none() {
            longest_inner(&c).filter(|&k| len.get(k).is_some_and(|&l| l > shortest))
        } else {
            crate::sampled::pin_split(surface, ends.split_jets(), &c, chord, len)
        }
        .and_then(|k| ts.get(k))
        .map(|&[a, b]| side_of(a, b));
        let Some(mut split) = split else { continue };
        if let Some(long) = flat_long_side(s, &sides, &fans, t, FLAT_ALONE, shortest) {
            split = long;
        }
        let mut from = ti;
        while let Some(&across) = sides
            .get(&split)
            .and_then(|on| on.iter().find(|&&o| o != from))
        {
            work.step()?;
            match tris
                .get(across as usize)
                .and_then(|&o| flat_long_side(s, &sides, &fans, o, FLAT_ACROSS, shortest))
            {
                Some(long) if long != split => (split, from) = (long, across),
                _ => break,
            }
        }
        let (p, q) = split;
        let (ua, ub) = (
            *s.uv.get(p as usize).ok_or_else(lost)?,
            *s.uv.get(q as usize).ok_or_else(lost)?,
        );
        let (pa, pb) = (
            *s.pole.get(p as usize).ok_or_else(lost)?,
            *s.pole.get(q as usize).ok_or_else(lost)?,
        );
        // In `u` the end's off a pole, as the pin's `Poles::mean`.
        let y = 0.5 * (ua.y + ub.y);
        let m = match (pa, pb) {
            (true, false) => Point2::new(ub.x, y),
            (false, true) => Point2::new(ua.x, y),
            _ => Point2::new(0.5 * (ua.x + ub.x), y),
        };
        // A side whose middle so is an end (one along a pole's line, on a face whose pole runs
        // in `v`) is not split: its point would repeat the end, or put the pole's place twice.
        if m == ua || m == ub {
            continue;
        }
        // Nor where a triangle it makes would have no area in space: the middle on the line of
        // its side's other two points (a side from a pole along an edge that runs through it).
        // The UV belongs to this same surface. Only unconstrained,
        // non-pole and non-wire chart points can be replayed.
        let at_m = memo.as_deref().and_then(|v| v.point(m)).unwrap_or_else(|| {
            basis
                .get_or_insert_with(|| crate::fast_jet::Reader::new(surface))
                .point(m)
        });
        let mut flat = false;
        for &o in sides.get(&split).map_or(&[][..], Incident::as_slice) {
            let ot = *tris.get(o as usize).ok_or_else(lost)?;
            let c = ot
                .into_iter()
                .find(|&x| x != p && x != q)
                .ok_or_else(lost)?;
            let at_c = *s.at.get(c as usize).ok_or_else(lost)?;
            for end in [p, q] {
                let at_e = *s.at.get(end as usize).ok_or_else(lost)?;
                let (x, y) = (at_e - at_c, at_m - at_c);
                let longest = x
                    .length_squared()
                    .max(y.length_squared())
                    .max((at_m - at_e).length_squared());
                flat |= x.cross(y).length() <= FLAT_AREA * longest;
            }
        }
        if flat {
            continue;
        }
        // The triangle is looked at again when the split was another's, on its way.
        if from != ti {
            queue.push(ti);
        }
        let mi = u32::try_from(s.uv.len()).map_err(|_| lost())?;
        changed = true;
        s.push(m, at_m, None, false);
        if segments.contains(&split) || memo.as_deref_mut().is_some_and(|v| v.extend(s).is_none()) {
            memo = None;
        }
        if segments.remove(&split) {
            cut_at(s, [p, q], mi);
            // The boundary's sides, as read, are cut too.
            if let Some(on) = boundary.as_mut()
                && let Ok(k) = on.binary_search(&[p.min(q), p.max(q)])
            {
                on.remove(k);
                for e in [[p.min(mi), p.max(mi)], [q.min(mi), q.max(mi)]] {
                    if let Err(k) = on.binary_search(&e) {
                        on.insert(k, e);
                    }
                }
            }
            segments.insert(side_of(p, mi));
            segments.insert(side_of(mi, q));
        }
        // Each triangle on the side becomes two, in its own winding.
        for &o in sides.remove(&split).unwrap_or_default().iter() {
            let ot = *tris.get(o as usize).ok_or_else(lost)?;
            let [a, b, c] = (0..3)
                .map(|k| rotated(ot, k))
                .find(|[a, b, _]| side_of(*a, *b) == split)
                .ok_or_else(lost)?;
            let new = u32::try_from(tris.len()).map_err(|_| lost())?;
            *tris.get_mut(o as usize).ok_or_else(lost)? = [a, mi, c];
            tris.push([mi, b, c]);
            *read.get_mut(o as usize).ok_or_else(lost)? = None;
            read.push(None);
            if let Some(on) = sides.get_mut(&side_of(b, c)) {
                for x in on.iter_mut().filter(|x| **x == o) {
                    *x = new;
                }
            }
            sides.entry(side_of(a, mi)).or_default().push(o);
            sides.entry(side_of(mi, b)).or_default().push(new);
            let across = sides.entry(side_of(mi, c)).or_default();
            across.push(o);
            across.push(new);
            queue.extend([o, new]);
        }
    }
    // What the face is left with: each triangle's reading, those not read yet read now.
    let mut worst = 0.0_f64;
    let mut leaning = Vec::new();
    let mut failing = Vec::new();
    for (t, r) in tris.iter().zip(&read) {
        work.step()?;
        let held = match r {
            Some(h) => *h,
            None => match probe(s, *t, &mut boundary, &mut memo).ok_or_else(lost)? {
                Read::Holds(h) => Some(h),
                Read::Cut(_) | Read::Fails => None,
            },
        };
        match held {
            Some(h) => {
                worst = worst.max(h.sag);
                if h.leans {
                    leaning.push(*t);
                }
            }
            None => failing.push(*t),
        }
    }
    let capped = capped || !failing.is_empty();
    Ok(SplitSides {
        worst,
        leaning,
        failing,
        capped,
    })
}

fn recover_orientation(
    s: &mut Points,
    failed: &[[u32; 3]],
    surface: &Surface,
    chart: &Chart,
) -> Option<bool> {
    let mut locked: Vec<_> = s.segments.iter().map(|&[a, b]| side_of(a, b)).collect();
    locked.sort_unstable();
    let mut cuts = Vec::new();
    let ends = Ends::new(surface);
    for &t in failed {
        let c = corners(s, t)?;
        if !faces_from(&ends, &c) {
            return Some(false);
        }
        let mut best = None;
        for [a, b] in turns(t) {
            let side = side_of(a, b);
            if locked.binary_search(&side).is_ok() {
                continue;
            }
            let length = (*s.at.get(a as usize)? - *s.at.get(b as usize)?).length_squared();
            if best.is_none_or(|(w, _)| length > w) {
                best = Some((length, [side.0, side.1]));
            }
        }
        cuts.push(best?.1);
    }
    cuts.sort_unstable();
    cuts.dedup();
    let mut placed = Placed::of(s, chart);
    for &side in &cuts {
        if !placed.add(side_middle(s, side)?, chart) {
            return Some(false);
        }
    }
    split(s, &cuts, surface)?;
    Some(true)
}

/// Triangle `t` turned to start at its corner `k`.
fn rotated(t: [u32; 3], k: usize) -> [u32; 3] {
    let [a, b, c] = t;
    match k % 3 {
        0 => [a, b, c],
        1 => [b, c, a],
        _ => [c, a, b],
    }
}

/// Three side lengths turned to start at side `k`.
fn rotated_f([a, b, c]: [f64; 3], k: usize) -> [f64; 3] {
    match k % 3 {
        0 => [a, b, c],
        1 => [b, c, a],
        _ => [c, a, b],
    }
}

/// Triangle `t`'s sides as it winds.
fn turns([a, b, c]: [u32; 3]) -> [[u32; 2]; 3] {
    [[a, b], [b, c], [c, a]]
}

/// The longest side of `t` where the corner opposite it is wider than `degrees` and the side
/// lies inside the face (two triangles on it, no pole cap's fan side) and is longer than
/// `shortest` (the pin's `mesher::sag::flat_long_side`).
fn flat_long_side<H: std::hash::BuildHasher>(
    s: &Points,
    sides: &HashMap<(u32, u32), Incident, H>,
    fans: &std::collections::HashSet<(u32, u32), H>,
    t: [u32; 3],
    degrees: f64,
    shortest: f64,
) -> Option<(u32, u32)> {
    let at = |i: u32| s.at.get(i as usize).copied();
    let ts = turns(t);
    let mut l = [0.0; 3];
    for (x, [a, b]) in l.iter_mut().zip(ts) {
        *x = (at(b)? - at(a)?).length();
    }
    let k = (0..3).max_by(|&i, &j| {
        l.get(i)
            .copied()
            .unwrap_or(0.0)
            .total_cmp(&l.get(j).copied().unwrap_or(0.0))
    })?;
    let [long, a, b] = rotated_f(l, k);
    let [p, q] = *ts.get(k)?;
    let side = side_of(p, q);
    let inside =
        !fans.contains(&side) && sides.get(&side).is_some_and(|v| v.len() == 2) && long > shortest;
    let flat = a > 0.0
        && b > 0.0
        && (a * a + b * b - long * long) / (2.0 * a * b) < cos(degrees.to_radians());
    (inside && flat).then_some(side)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use crate::cdt::triangulate;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_surface::Cylinder;

    use std::sync::atomic::AtomicUsize;

    use super::sections::MOST_WORK;
    use super::*;

    /// S(u,v) = (v + d u, e u, e u - (1-v)^2), a regular patch.
    /// The z component of the surface normal is constantly -e. A chord
    /// from (0,1) to (u,1-h), together with the short side to (1,1),
    /// projects onto the limiting normal as h e (2 e - d h). Its sign
    /// becomes positive only below h=1/4096. Neither eight bisections
    /// from h=1/4 nor a minimum step based on chord error can find it.
    #[test]
    fn short_side_needs_a_visible_sample_below_the_chord_error() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let (d, e) = (1. / 65536., 1. / 536870912.);
        let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let v = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let xyz = vec![
            [0., 0., -1.],
            [0.5, 0., 0.],
            [1., 0., 0.],
            [d, e, e - 1.],
            [0.5 + d, e, e],
            [1. + d, e, e],
        ];
        let net = Net::new(2, 3, xyz).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let uv = vec![
            Point2::new(0., 1.),
            Point2::new(1., 1.),
            Point2::new(1., 0.75),
            Point2::new(0., 0.75),
        ];
        let s = Points {
            tol: 0.1,
            at: uv.iter().map(|&q| surface.point(q)).collect(),
            uv,
            pole: vec![false; 4],
            mesh: [0, 1, 2, 3].map(Some).to_vec(),
            segments: vec![[0, 1], [1, 2], [2, 3], [3, 0]],
            ..Points::default()
        };
        let probe = |zone, budget: &mut Budget, stop: &Stop| {
            biased_tip(&s, &surface, [0, 1, 3], zone, budget, stop)
        };
        let stop = Stop::new();
        let mut charge = Budget::unlimited();
        let split = probe(1e-5, &mut charge, &stop).unwrap().unwrap();
        assert!(split.ends == [0, 3] || split.ends == [1, 2]);
        let h = split.at / 4.;
        assert!(h > 4e-5 && 2. * e > d * h);
        assert!(charge.used() > 3);
        for (zone, expected) in [(1e-5, Some(split)), (1e-4, None)] {
            let mut work = Budget::unlimited();
            assert_eq!(probe(zone, &mut work, &stop), Ok(expected));
            assert!(work.used() > 0);
            let mut exact = Budget::new(work.used());
            assert_eq!(probe(zone, &mut exact, &stop), Ok(expected));
            for limit in 0..work.used() {
                let mut short = Budget::new(limit);
                assert_eq!(
                    probe(zone, &mut short, &stop),
                    Err(TessError::Exhausted { limit })
                );
                assert_eq!(short.used(), limit + 1);
            }
        }
        stop.set();
        let mut fresh = Budget::unlimited();
        assert_eq!(probe(1e-5, &mut fresh, &stop), Err(TessError::Cancelled));
        assert_eq!(fresh.used(), 0);
    }

    /// A regular cubic graph x=3u, y=v, z=9u^3+9u(1-u)(4v-u).
    /// The projected normal on the triangle (0,0),(1,0),(1,1) has
    /// the sign of `1+z_u`. On v=u/2 it is 1+18u^2 everywhere.
    /// On v=0 it is 1-18u+54u^2, negative at u=1/9. Even infinitely
    /// many samples along the median cannot see that reversal.
    #[test]
    fn corner_with_an_interior_reversal_off_the_median() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        for xyz in [[0., 0., 0.], [524288., -131072., 65536.]] {
            for reverse in [false, true] {
                for bent in [false, true] {
                    let ku = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
                    let kv = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
                    let mut points = Vec::new();
                    for i in 0..4 {
                        for j in 0..3 {
                            let a = if reverse { 3 - i } else { i };
                            let b = if reverse { 2 - j } else { j };
                            let v = f64::from(b) * 0.5;
                            let z = if bent {
                                match a {
                                    0 => 0.,
                                    1 => 12. * v,
                                    2 => 12. * v - 3.,
                                    _ => 9.,
                                }
                            } else {
                                f64::from(a) * 3.
                            };
                            points.push([f64::from(a) + xyz[0], v + xyz[1], z + xyz[2]]);
                        }
                    }
                    let patch =
                        NurbsSurface::new(ku, kv, Net::new(4, 3, points).unwrap(), None).unwrap();
                    let s = Surface::Nurbs(Arc::new(patch));
                    let uv = [[0., 0.], [1., 0.], [1., 1.]].map(|[x, y]| {
                        if reverse {
                            Point2::new(1. - x, 1. - y)
                        } else {
                            Point2::new(x, y)
                        }
                    });
                    let c = Corners {
                        uv,
                        at: uv.map(|q| s.point(q)),
                        pole: [false; 3],
                        rim: [false; 3],
                        on: None,
                    };
                    assert_eq!(
                        corner_reversal(&s, uv[0], &c),
                        Some(bent),
                        "{xyz:?} {reverse} {bent}"
                    );
                }
            }
        }
    }

    /// S(u, v) = (u², v, uv). The two sides have positive lengths,
    /// but Su vanishes at (0,0). Into (a,b), the limit normal is
    /// proportional to (-b, 0, 2a), not the normal at the centroid.
    #[test]
    fn singular_corner_takes_the_limit_into_its_own_triangle() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let u = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let pts = vec![
            [0., 0., 0.],
            [0., 1., 0.],
            [0., 0., 0.],
            [0., 1., 0.5],
            [1., 0., 0.],
            [1., 1., 1.],
        ];
        let net = Net::new(3, 2, pts).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let uv = Point2::new(0., 0.);
        assert!(surface.normal(uv, [Approach::Above; 2]).is_none());
        for (a, b) in [(0.25, 0.5), (0.5, 0.25)] {
            let g = Point2::new(a, b);
            let want = Vec3::new(-b, 0., 2. * a).normalized().unwrap().as_vec();
            let got = corner_limit(&surface, uv, g).unwrap();
            assert!((got - want).length() < 1e-12);
        }
        assert!(corner_limit(&surface, uv, uv).is_none());
    }

    /// A pole is not needed to lose the derivative direction at one
    /// corner. A regular point of the same patch keeps the ordinary path.
    #[test]
    fn conditioning_dispatches_only_the_flattened_corner() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let p = vec![
            [1000., 0., 0.],
            [1000., 1., 0.],
            [1000., 1e-8, 1e-13],
            [1001., 1., 1.],
        ];
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(2, 2, p).unwrap(), None).unwrap(),
        ));
        let g = Point2::new(0.25, 0.25);
        assert!(ill_conditioned_corner(&s, Point2::new(0., 0.), g));
        assert!(!ill_conditioned_corner(&s, Point2::new(1., 1.), g));
        assert!(!ill_conditioned_corner(&s, g, g));
    }

    /// Two rational spans meeting on a knot with opposite tangent
    /// directions. The normal must be read from the requested span.
    #[test]
    fn exact_corner_test_uses_the_requested_side_and_triangle_order() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let u = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let pts = vec![
            [0., 0., 0.],
            [0., 1., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0.25, 0., 0.],
            [0.25, 1., 0.],
        ];
        let weights = Net::new(3, 2, vec![1., 0.75, 1.125, 1.5, 2., 0.75]).unwrap();
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), Some(weights)).unwrap(),
        ));
        let a = Point3::new(0., 0., 0.);
        let b = Point3::new(1., 0., 0.);
        let c = Point3::new(0., 1., 0.);
        let p = Point2::new(0.5, 1.);
        let ends = Ends::new(&s);
        for (dir, sign) in [(Approach::Below, 1), (Approach::Above, -1)] {
            let at = [dir, Approach::Below];
            let (n, got) = ends.orientation(p, at, [a, b, c]).unwrap();
            assert_eq!(got, sign);
            assert_eq!(n, Vec3::Z * f64::from(sign));
            let (same, reverse) = ends.orientation(p, at, [a, c, b]).unwrap();
            assert_eq!(reverse, -sign);
            assert_eq!(same, n);
            assert!(endpoint_orientation(&s, Point2::new(0.25, 1.), at, [a, b, c]).is_none());
        }
    }

    #[test]
    fn corner_filter_matches_expansions_for_skinny_triangles() {
        use scx_num::expansion::{Expansion, cross3, difference3, dot3};
        for power in [-540, -280, -30, 0, 60, 300, 490] {
            let k = scx_num::fmath::powi(2., power);
            for z in [0., f64::MIN_POSITIVE, k, -k] {
                let exact = cross3(
                    &[k, 0., z].map(Expansion::of),
                    &[0., k, -z].map(Expansion::of),
                );
                let normal = CornerNormal {
                    bounds: exact.each_ref().map(Expansion::enclosure),
                    exact,
                    direction: Vec3::Z,
                };
                for base in [0., -k, k, 1e-105, 630000.] {
                    let a = Point3::new(base, base, -base);
                    let b = Point3::new(base + k, base + k, z - base);
                    let d = base + 2. * k;
                    for y in [d, d.next_up(), d.next_down(), base - k] {
                        let c = Point3::new(d, y, 2. * z - base);
                        for [p, q, r] in [[a, b, c], [c, b, a], [a, c, b]] {
                            let tri = cross3(&difference3(q, p), &difference3(r, p));
                            assert_eq!(
                                normal.orientation([p, q, r]).1,
                                dot3(&tri, &normal.exact).sign()
                            );
                        }
                    }
                }
            }
        }
    }

    /// The cross product here is nonzero but smaller than any
    /// representable positive double. Its direction is still defined.
    #[test]
    fn tiny_corner_retains_its_direction_and_sign() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let p = vec![
            [0., 0., 0.],
            [0., 1e-180, 0.],
            [1e-160, 0., 0.],
            [1., 1., 0.],
        ];
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(2, 2, p).unwrap(), None).unwrap(),
        ));
        let a = Point3::new(0., 0., 0.);
        let b = Point3::new(1., 0., 0.);
        let c = Point3::new(0., 1., 0.);
        let p = Point2::new(0., 0.);
        let (normal, sign) = endpoint_orientation(&s, p, [Approach::Above; 2], [a, b, c]).unwrap();
        assert_eq!(normal, Vec3::Z);
        assert_eq!(sign, 1);
    }

    /// The ring of radius 0.1 and tube 0.0035 about z at `o`, or its mirror image in the plane
    /// through `o` square to z, whose torus has the other sense on the same frame.
    fn small_ring(o: Point3, mirrored: bool) -> scx_brep::Brep {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let ring = scx_testkit::bodies::made::torus(&f, mm(0.1), mm(0.0035), &doc)
            .unwrap()
            .body;
        let ring = if mirrored {
            let mut d = ring.into_draft();
            d.transform(&Affine::reflection(o, Vec3::Z).unwrap(), &doc)
                .unwrap();
            d.finish(&doc).unwrap().0
        } else {
            ring
        };
        let Surface::Torus(t) = ring.faces().next().unwrap().surface() else {
            panic!("a torus");
        };
        assert_eq!(t.frame().z().z, 1.0);
        let sense = if mirrored {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        assert_eq!(t.sense(), sense);
        ring
    }

    /// The triangles of the proved mesh of the [`small_ring`] `b` at `o`, whose bound told is
    /// within `chord` and holds the corners as stored.
    fn held_ring(b: &scx_brep::Brep, o: Point3, chord: f64, units: u64) -> usize {
        let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
        let m = crate::tessellate(b, &spec, &mut Budget::new(units), &Stop::new()).unwrap();
        let [(_, bound)] = m.chord_bound.as_slice() else {
            panic!("one face");
        };
        let bound = bound.mm();
        assert!(bound <= chord, "{o:?}: {bound} told for {chord}");
        let mut worst = 0.0_f64;
        for t in &m.triangles {
            // The corners from the origin, before any mean: the difference of two such near
            // doubles is exact.
            let [a, b, c] = t.map(|i| m.positions[i as usize] - o);
            for i in 0..=8 {
                for j in 0..=8 - i {
                    let p = a + (b - a) * (f64::from(i) / 8.0) + (c - a) * (f64::from(j) / 8.0);
                    let rho = sqrt(p.x * p.x + p.y * p.y) - 0.1;
                    worst = worst.max((sqrt(rho * rho + p.z * p.z) - 0.0035).abs());
                }
            }
        }
        assert!(worst <= bound, "{o:?}: {worst} off, {bound} told");
        m.triangles.len()
    }

    /// 2^27 and 2^30.
    const NEAR: f64 = 134_217_728.0;
    const FAR: f64 = 1_073_741_824.0;

    /// PR #957's review: far from the origin a corner is stored up to half a unit in the last
    /// place of the origin off in every coordinate, 1.5e-8 at 2^27, and a triangle that takes the
    /// chord up otherwise passed it (1.20122790461e-5 for 1.201e-5) with a bound that said it did
    /// not. The bound told holds the corners as stored, and is itself within the chord.
    #[test]
    fn a_thin_ring_far_from_the_origin_is_within_its_chord_as_stored() {
        for (o, chord) in [
            (Point3::ORIGIN, 1.202e-5),
            (Point3::new(NEAR, 0.0, 0.0), 1.201e-5),
            (Point3::new(FAR, FAR, 0.0), 1.202e-5),
        ] {
            let n = held_ring(&small_ring(o, false), o, chord, 6_000_000);
            // The lattice of equal triangles, which the seams' grid replaces, takes 201,000.
            assert!(n <= 70_000, "{o:?}: {n}");
            assert_eq!(held_ring(&small_ring(o, true), o, chord, 6_000_000), n);
        }
    }

    /// A mirrored ring's torus runs its tube the other way on the same frame. Its corners read on
    /// the wrong side were 0.007 off, a bound no triangle could hold, and the work ran out.
    #[test]
    fn a_mirrored_thin_ring_takes_the_same_triangles() {
        for o in [Point3::ORIGIN, Point3::new(NEAR, 0.0, 0.0)] {
            for mirrored in [false, true] {
                let n = held_ring(&small_ring(o, mirrored), o, 5e-4, 100_000);
                assert_eq!(n, 1024, "{o:?}, mirrored: {mirrored}");
            }
        }
    }

    #[test]
    fn the_seam_grid_is_only_for_thin_rings_at_chord_alone() {
        let doc = scx_brep::Document::default();
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let ring = |r| {
            scx_testkit::bodies::made::torus(&f, mm(10.0), mm(r), &doc)
                .unwrap()
                .body
        };
        let spec = TessSpec::new(mm(0.0057), doc.resolution()).unwrap();
        let thin = ring(0.001);
        let face = thin.faces().next().unwrap();
        assert!(RingGrid::of(face, &spec).is_some());
        for r in [3.0, 9.0, 10.0] {
            assert!(RingGrid::of(ring(r).faces().next().unwrap(), &spec).is_none());
        }
        for other in [
            spec.clone().with_angle(0.1).unwrap(),
            spec.clone().with_edge_length(mm(0.2)).unwrap(),
            spec.with_min_angle(0.2).unwrap(),
        ] {
            assert!(RingGrid::of(face, &other).is_none());
        }
    }

    #[test]
    fn repeated_rounds_reuse_only_the_exact_chart_prefix() {
        let p = Point2::new;
        let mut s = Points::default();
        s.xy.extend([p(0., 0.), p(4., 0.), p(4., 4.), p(0., 4.)]);
        s.segments.extend([[0, 1], [1, 2], [2, 3], [3, 0]]);
        let mut work = Budget::unlimited();
        let base = s.initial(&mut work).unwrap();
        let start = s.initial(&mut Budget::unlimited()).unwrap();
        assert_eq!(
            s.chart_triangles(&start).unwrap(),
            base.triangles().unwrap()
        );

        let a = [p(0.5, 2.), p(3., 1.)];
        let b = [p(1., 3.), p(2., 2.)];
        let mut live = Arc::clone(&start);
        s.xy.extend(a);
        s.advance(&mut live, &mut work).unwrap();
        let first = Arc::clone(&live);
        let before = s.chart_triangles(&first).unwrap();
        s.xy.extend(b);
        s.advance(&mut live, &mut work).unwrap();
        let after = s.chart_triangles(&live).unwrap();

        // Repeat the first insertion, change the next one, then return
        // to the old inputs. Match every individual budget failure too.
        for batch in [b, [p(2., 2.), p(1., 3.)], [p(1., 3.), p(2., 2.5)], b] {
            for limit in 0..=work.used() + 1 {
                s.xy.truncate(4);
                let mut held = Budget::new(limit);
                let mut fresh = held;
                let got = s.initial(&mut held).and_then(|mut t| {
                    s.xy.extend(a);
                    s.advance(&mut t, &mut held)?;
                    assert!(Arc::ptr_eq(&first, &t));
                    assert_eq!(s.chart_triangles(&t)?, before);
                    s.xy.extend(batch);
                    s.advance(&mut t, &mut held)?;
                    s.chart_triangles(&t)
                });
                let want =
                    Triangulation::new(s.xy.get(..4).unwrap(), &s.segments, s.lenient, &mut fresh)
                        .and_then(|mut t| {
                            t.insert(&a, &mut fresh)?;
                            t.insert(&batch, &mut fresh)?;
                            t.triangles()
                        });
                assert_eq!(got, want);
                assert_eq!(held, fresh);
                if batch == b && limit == work.used() {
                    assert_eq!(got.unwrap(), after);
                }
            }
        }
        // A live split is private to the face. The same next points
        // must not erase the split or mutate a stored round.
        let mut altered = Arc::clone(&first);
        Arc::make_mut(&mut altered)
            .split([0, 1], p(2., 0.), &mut Budget::unlimited())
            .unwrap();
        s.xy.truncate(6);
        s.xy.push(p(2., 0.));
        s.xy.extend(b);
        s.advance(&mut altered, &mut Budget::unlimited()).unwrap();
        assert_eq!(altered.len(), 9);
        assert_eq!(
            s.chart_triangles(&altered).unwrap(),
            altered.triangles().unwrap()
        );
        assert_eq!(first.len(), 6);
        assert_eq!(s.chart_triangles(&first).unwrap(), before);
    }

    /// [`lattice`] with all the work it asks.
    fn lay(
        rules: &Rules,
        on: &Surface,
        (lo, hi): (Point2, Point2),
        by: (f64, f64),
        s: &mut Points,
    ) {
        let cost = &mut Cost {
            face: FaceIndex::new(0),
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        lattice(rules, on, lo, hi, by, s, cost).unwrap();
    }

    #[test]
    fn only_a_boundary_across_its_rows_gives_a_cone_isometric_ones() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let cone = scx_testkit::bodies::made::cone(&f, [mm(5.0), mm(1.0)], mm(8.0), &doc)
            .unwrap()
            .body;
        let surface = cone
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .surface();
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let rules = Rules::of(surface, &spec).unwrap();
        let (_, row) = isometric_step(&rules, 0.0, 8.0).unwrap();
        assert!(row > 0.1 && row < 1.0, "{row}");
        // A level foot, the seam cut in two, and a rim from 8 down to `8 - drop` and back.
        let chart = |drop| Points {
            uv: vec![
                Point2::new(0., 0.),
                Point2::new(1., 0.),
                Point2::new(1., 3.),
                Point2::new(1., 8.),
                Point2::new(0.5, 8. - drop),
                Point2::new(0., 8.),
            ],
            segments: vec![[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0]],
            ..Points::default()
        };
        let scale = (5., 1.25);
        let across = |s: &Points| crosses_rows(&rules, s, scale, 0.0, 8.0);
        for drop in [0.0, 1e-3, 0.9 * row] {
            assert!(!across(&chart(drop)), "{drop}");
        }
        assert!(across(&chart(1.1 * row)));
        // A hole far smaller than a row, half way up and nearer the rim or the foot than a row:
        // the face is on its outer side, whichever way round the loops run.
        for v in [4.0, 8.0 - 0.5 * row, 0.5 * row] {
            let mut hole = chart(0.0);
            let k = hole.uv.len() as u32;
            hole.uv.extend(
                [[0.5, 0.0], [0.499, 0.001], [0.5, 0.002]].map(|[u, d]| Point2::new(u, v + d)),
            );
            hole.segments
                .extend([[k, k + 1], [k + 1, k + 2], [k + 2, k]]);
            assert!(across(&hole), "{v}");
            for s in &mut hole.segments {
                s.reverse();
            }
            assert!(across(&hole), "{v}, the other way round");
        }
        let mut turned = chart(0.9 * row);
        for s in &mut turned.segments {
            s.reverse();
        }
        assert!(!across(&turned));
        // A window of two rulings and two level sides, and a slant of two rows cut into sides
        // that rise less than the resolution each.
        let mut window = chart(0.0);
        let k = window.uv.len() as u32;
        window.uv.extend(
            [[0.4, 3.0], [0.6, 3.0], [0.6, 5.0], [0.4, 5.0]].map(|[u, v]| Point2::new(u, v)),
        );
        window
            .segments
            .extend([[k, k + 1], [k + 1, k + 2], [k + 2, k + 3], [k + 3, k]]);
        assert!(across(&window));
        let fine = (2.0 * row * scale.1 / (0.5 * rules.zone)).ceil() as u32;
        let mut slant = Points {
            uv: vec![Point2::new(0., 0.), Point2::new(1., 0.)],
            ..Points::default()
        };
        slant.uv.extend((0..=fine).map(|i| {
            let t = f64::from(i) / f64::from(fine);
            Point2::new(1.0 - t, 8.0 - 2.0 * row * t)
        }));
        let n = slant.uv.len() as u32;
        slant.segments = (0..n).map(|i| [i, (i + 1) % n]).collect();
        assert!(across(&slant));
        // The same rising less than a row in all.
        for p in &mut slant.uv {
            if p.y > 0.0 {
                p.y = 8.0 - (8.0 - p.y) * 0.45;
            }
        }
        assert!(!across(&slant));
    }

    /// PR #966's review: a cone 1 km long whose foot is 1 off level asks for 5.1 million rows of
    /// 139 places. They are sized before any is made, and the walk hears a stop.
    #[test]
    fn a_long_cones_rows_are_paid_for_before_they_are_laid() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let spec = TessSpec::new(mm(0.002), doc.resolution()).unwrap();
        let run = |height: f64, budget: &mut Budget, stop: &Stop| {
            let cone = scx_testkit::bodies::made::cone(&f, [mm(5.0), mm(2.0)], mm(height), &doc)
                .unwrap()
                .body;
            let surface = cone
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cone(_)))
                .unwrap()
                .surface();
            let rules = Rules::of(surface, &spec).unwrap();
            let mut s = Points {
                uv: [[0., 1.], [0.5, 0.], [1., 1.], [1., height], [0., height]]
                    .map(|[u, v]| Point2::new(u, v))
                    .into(),
                segments: (0..5).map(|i| [i, (i + 1) % 5]).collect(),
                ..Points::default()
            };
            let (lo, hi) = (Point2::new(0., 0.), Point2::new(1., height));
            let by = scale(&rules, lo, hi).unwrap();
            let cost = &mut Cost {
                face: FaceIndex::new(7),
                budget,
                stop,
            };
            let done = lattice(&rules, surface, lo, hi, by, &mut s, cost);
            (done, s.uv.len() - 5)
        };
        let go = Stop::new();
        let mut short = Budget::new(1_000_000);
        let (done, laid) = run(1e6, &mut short, &go);
        assert!(matches!(done, Err(TessError::Exhausted { .. })), "{done:?}");
        assert_eq!(laid, 0);
        // The refusal asks for the whole walk at once.
        assert!(short.used() > 500_000_000, "{}", short.used());
        // More places than a mesh indexes are refused by name, whatever the budget.
        let (done, laid) = run(1e7, &mut Budget::unlimited(), &go);
        let Err(TessError::Refused(TessRefusal::FaceTooFine { face, needed })) = done else {
            panic!("{done:?}");
        };
        assert_eq!(face, FaceIndex::new(7));
        assert!(needed > 5e9 && laid == 0, "{needed} asked, {laid} laid");
        let halt = Stop::new();
        halt.set();
        let (done, laid) = run(1e6, &mut Budget::unlimited(), &halt);
        assert_eq!(done, Err(TessError::Cancelled));
        assert_eq!(laid, 0);
        // A short one: what it is charged is what it needs, and one unit less lays nothing.
        let mut all = Budget::unlimited();
        let (done, laid) = run(20.0, &mut all, &go);
        done.unwrap();
        assert!(laid > 1000 && all.used() >= laid as u64, "{laid}");
        assert_eq!(run(20.0, &mut Budget::new(all.used()), &go), (Ok(()), laid));
        let (done, laid) = run(20.0, &mut Budget::new(all.used() - 1), &go);
        assert!(matches!(done, Err(TessError::Exhausted { .. })), "{done:?}");
        assert_eq!(laid, 0);
    }

    /// PR #966's review: a size field cuts a row's step after the walk was sized. On a cone 8,000
    /// to 3,200 over 32,000 with a window in it, the least side asked at one spot gives one row
    /// billions of places: it is counted, and refused by name, before it is walked, and the field
    /// is read for it once.
    #[test]
    fn a_row_a_size_field_narrows_is_counted_before_it_is_walked() {
        use core::sync::atomic::{AtomicU32, Ordering};
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let height = 32_000.0;
        let cone = scx_testkit::bodies::made::cone(&f, [mm(8e3), mm(3.2e3)], mm(height), &doc)
            .unwrap()
            .body;
        let surface = cone
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .surface();
        let plain = TessSpec::new(mm(3.2), doc.resolution()).unwrap();
        // The chart with a window from 8,000 to 12,000 up, clear of the seam and of the spot.
        let window = || Points {
            uv: [[0., 0.], [1., 0.], [1., height], [0., height]]
                .into_iter()
                .chain([[0.1, 8e3], [0.1, 1.2e4], [0.2, 1.2e4], [0.2, 8e3]])
                .map(|[u, v]| Point2::new(u, v))
                .collect(),
            segments: vec![
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 5],
                [5, 6],
                [6, 7],
                [7, 4],
            ],
            ..Points::default()
        };
        let (lo, hi) = (Point2::new(0., 0.), Point2::new(1., height));
        let rules = Rules::of(surface, &plain).unwrap();
        let by = scale(&rules, lo, hi).unwrap();
        let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
        let walk = |rules: &Rules, budget: &mut Budget| {
            let mut s = window();
            let cost = &mut Cost {
                face: FaceIndex::new(7),
                budget,
                stop: &Stop::new(),
            };
            let done = cylinder_rows(rules, surface, lo, hi, by, &mut s, cost);
            (done, s.uv.len() - 8)
        };
        // Without a field the count up front is the whole walk, and a modest one.
        let mut whole = Budget::unlimited();
        let (done, places) = walk(&rules, &mut whole);
        done.unwrap();
        assert!(places > 1000 && whole.used() < 100_000, "{places}");

        // The spot: on the row nearest a radius of 6,000, halfway between two of the places the
        // field is read from.
        let (_, dv) = isometric_step(&rules, 0.0, height).unwrap();
        let n = (height / dv).ceil();
        let y = (6e3 - 8e3) / (3.2e3 - 8e3) * height;
        let y = (y * n / height).round() * height / n;
        let at = |k: f64| {
            let phi = phi0 + k * (phi1 - phi0) / f64::from(FIELD_SAMPLES);
            surface.point(Point2::new(rules.u.parameter(phi), y))
        };
        let spot = at(3.0) + (at(4.0) - at(3.0)) * 0.5;
        let reads = Arc::new(AtomicU32::new(0));
        let seen = Arc::clone(&reads);
        let field = crate::SizeField::new(move |p| {
            seen.fetch_add(1, Ordering::Relaxed);
            ((p - spot).length() < 1.0).then_some(mm(1e-9))
        });
        let asked = Rules::of(surface, &plain.clone().with_size_field(field)).unwrap();

        // The count itself, on a grant that would pay for the row: nothing is walked here.
        let s = window();
        let mut grant = Budget::unlimited();
        let cost = &mut Cost {
            face: FaceIndex::new(7),
            budget: &mut grant,
            stop: &Stop::new(),
        };
        let mut count = |y: f64, dphi: f64, laid: &mut f64| {
            row_sites(
                &asked,
                surface,
                (y, dphi),
                (phi0, phi1),
                laid,
                &s,
                cost,
                true,
            )
        };
        let mut laid = 100.0;
        let Err(TessError::Refused(TessRefusal::FaceTooFine { face, needed })) =
            count(y, 0.05, &mut laid)
        else {
            panic!("{laid} places accepted");
        };
        // A turn of eight chords of `2 r sin(pi / 8)`, at 0.8 of the least side.
        let turn = 16.0 * 6e3 * sin(FRAC_PI_4 / 2.0);
        let least = turn / (SIDE * asked.zone);
        assert_eq!(face, FaceIndex::new(7));
        assert!(
            needed > 4e9 && (needed / least - 1.0).abs() < 0.02,
            "{needed}"
        );
        // One reading of the row: each chord's middle, and its start where that asks nothing.
        assert!(reads.load(Ordering::Relaxed) <= 2 * FIELD_SAMPLES);
        // Rows the field leaves alone add up, and the one that passes the limit is refused.
        let mut laid = 0.0;
        let one = count(100.0, 0.05, &mut laid).unwrap();
        assert_eq!((one, laid), (126.0, 126.0));
        let mut laid = f64::from(u32::MAX / 4) - 127.0;
        count(100.0, 0.05, &mut laid).unwrap();
        assert!(count(100.0, 0.05, &mut laid).is_err());
        // A count that is not finite is refused, never a row left out.
        assert!(count(100.0, 0.0, &mut 0.0).is_err());
        assert!(count(100.0, f64::NAN, &mut 0.0).is_err());

        // The walk asks it: refused by name before the row is charged or laid, though the count
        // up front passed. (Were the row charged first, this grant would run out.)
        let (done, laid) = walk(&asked, &mut Budget::new(1_000_000));
        assert!(
            matches!(
                done,
                Err(TessError::Refused(TessRefusal::FaceTooFine { needed, .. })) if needed > 4e9
            ),
            "{done:?}"
        );
        assert!(laid < places, "{laid} of {places}");
    }

    #[test]
    fn large_curved_charts_skip_recording_even_with_space_left() {
        let mut s = Points::default();
        s.interior.allowance = 2048;
        for i in 0..600_u32 {
            let t = f64::from(i) * TAU / 600.;
            let r = if i % 2 == 0 { 1. } else { 1.01 };
            s.xy.push(Point2::new(r * cos(t), r * sin(t)));
            s.segments.push([i, (i + 1) % 600]);
        }
        let mut work = Budget::unlimited();
        let triangles = s.initial(&mut work).unwrap().triangles().unwrap();
        assert_eq!(triangles.len(), 598);
        assert!(s.interior.made.is_none());
        let mut short = Budget::new(work.used() - 1);
        assert!(s.initial(&mut short).is_err());
    }

    #[test]
    fn repeated_charts_start_fresh_and_charge_the_same_work() {
        let p = Point2::new;
        let mut s = Points::default();
        s.xy.extend([p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.0, 2.0)]);
        s.segments.extend([[0, 1], [1, 2], [2, 3], [3, 0]]);
        let mut work = Budget::unlimited();
        let first = s.initial(&mut work).unwrap();
        let tris = first.triangles().unwrap();
        assert_eq!(tris.len(), 2);
        let mut refined = s.initial(&mut Budget::unlimited()).unwrap();
        Arc::make_mut(&mut refined)
            .insert(&[p(1.0, 1.0)], &mut Budget::unlimited())
            .unwrap();
        assert_eq!(refined.triangles().unwrap().len(), 4);
        for limit in 0..=work.used() + 1 {
            let mut fresh = Budget::new(limit);
            let mut reuse = fresh;
            let want = Triangulation::new(&s.xy, &s.segments, s.lenient, &mut fresh)
                .and_then(|t| t.triangles());
            let got = s.initial(&mut reuse).and_then(|t| t.triangles());
            assert_eq!(got, want);
            assert_eq!(reuse, fresh);
        }
        // The same points with crossing constraints can be filled only leniently.
        s.segments.extend([[0, 2], [1, 3]]);
        assert_eq!(
            s.initial(&mut Budget::unlimited()).unwrap_err(),
            CdtError::Crossing
        );
        s.lenient = Lenient::Yes;
        for _ in 0..2 {
            s.initial(&mut Budget::unlimited()).unwrap();
        }
        s.lenient = Lenient::No;
        assert_eq!(
            s.initial(&mut Budget::unlimited()).unwrap_err(),
            CdtError::Crossing
        );
        s.lenient = Lenient::Yes;
        *s.xy.get_mut(1).unwrap() = p(0.0, 0.0);
        assert!(matches!(
            s.initial(&mut Budget::unlimited()),
            Err(CdtError::Duplicate { .. })
        ));
    }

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

    /// `n` triangles along the edge `y = 0` of a face it cuts square, all from its first point, and
    /// an apex off the edge: every triangle but the last stands, and each can only be laid once
    /// the one after it is.
    fn stack(n: u32) -> (Points, Surface, Vec<[u32; 3]>) {
        let net = [0.0, 200.0].map(|v| [[0.0, v, 0.0], [0.5, v, 0.0], [1.0, v - 0.01, 0.01]]);
        let net = (0..3).flat_map(|i| net.map(|row| row[i])).collect();
        let surface = NurbsSurface::new(
            scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 200.0, 200.0]).unwrap(),
            scx_nurbs_surface::Net::new(3, 2, net).unwrap(),
            None,
        );
        let surface: Surface = surface.unwrap().into();
        let mut s = Points::default();
        let along = (0..=n).map(|i| f64::from(i) / f64::from(n));
        let edge = along.map(|u| Point2::new(u, 0.01 * u * u));
        for (k, uv) in (0..).zip(edge.chain([Point2::new(0.5, 200.0)])) {
            s.push(uv, surface.point(uv), Some(k), false);
        }
        s.segments = (0..n + 2).map(|i| [i, (i + 1) % (n + 2)]).collect();
        let tris = (1..=n).map(|k| [0, k, k + 1]).collect();
        (s, surface, tris)
    }

    /// Many sides cut at once end as they do cut one at a time: every list the same, in the same
    /// order. Sides on a segment twice, on a crease, guide, fan or ring, on several, on none, given
    /// either way round and given twice.
    #[test]
    fn many_sides_cut_at_once_are_cut_as_one_by_one() {
        let made = |n: u32| {
            let (mut s, surface, _) = stack(n);
            let lap = |i: u32| [i % (n + 2), (i + 1) % (n + 2)];
            s.segments.extend((0..n).step_by(3).map(|i| [i + 1, i]));
            s.creases = (0..n).step_by(4).map(lap).collect();
            s.creases.extend((0..n).step_by(8).map(lap));
            s.guides = vec![(0..n).collect(), (0..n).rev().step_by(2).collect()];
            s.fans = (0..n).step_by(2).map(|i| [i, i + 1, n + 1]).collect();
            s.fans.extend((1..n).step_by(5).map(|i| [n + 1, i + 1, i]));
            s.ring = (0..n).step_by(5).map(|i| (lap(i), 3)).collect();
            (s, surface)
        };
        for n in [MANY_CUTS, 40, 90].map(|n| u32::try_from(n).unwrap()) {
            let mut sides: Vec<[u32; 2]> = (0..n + 2).map(|i| [i, (i + 1) % (n + 2)]).collect();
            sides.extend((0..n / 2).map(|i| [i + 2, i]));
            sides.extend((0..n).step_by(3).map(|i| [n + 1, i]));
            sides.extend((0..n).step_by(8).map(|i| [i + 1, i]));
            let (mut once, surface) = made(n);
            let (mut each, _) = made(n);
            split(&mut once, &sides, &surface).unwrap();
            for &side in &sides {
                split(&mut each, &[side], &surface).unwrap();
            }
            assert!(once.segments.len() > made(n).0.segments.len());
            assert_eq!(once.uv, each.uv);
            assert_eq!(once.segments, each.segments);
            assert_eq!(once.creases, each.creases);
            assert_eq!(once.guides, each.guides);
            assert_eq!(once.fans, each.fans);
            assert_eq!(once.ring, each.ring);
        }
    }

    /// Ears stacked on one another are each tried twice, not once for every flip, and all are
    /// laid. Where nothing stands nothing is tried, and a stop is heard at once.
    #[test]
    fn stacked_ears_are_laid_in_linear_work() {
        let lost = || TessError::Exhausted { limit: 0 };
        for n in [16, 32, 64, 128, 256] {
            let (s, surface, mut tris) = stack(n);
            let mut idle = tris.clone();
            let tried = lay_ears(&s, &mut tris, &surface, &Stop::new(), &lost).unwrap();
            // All but the last wait for the one after them.
            assert_eq!(tried, 2 * (n as usize - 1) - 1, "{n}");
            assert!(tris.iter().all(|t| t.contains(&(n + 1))), "{n}: {tris:?}");
            let again = lay_ears(&s, &mut tris, &surface, &Stop::new(), &lost).unwrap();
            assert_eq!(again, 0, "{n}");
            let stop = Stop::new();
            stop.set();
            let e = lay_ears(&s, &mut idle, &surface, &stop, &lost).unwrap_err();
            assert_eq!(e, TessError::from(Stopped), "{n}");
        }
        // One ear beside one triangle: one try.
        let (s, surface, mut tris) = stack(2);
        let tried = lay_ears(&s, &mut tris, &surface, &Stop::new(), &lost).unwrap();
        assert_eq!(tried, 1);
    }

    /// Triangles over a line of a warped frame, turned over in `uv`: the frame has the long side
    /// of `[0, 1, 2]` pass below its middle corner, `uv` above it. The two triangles on that side
    /// are joined the other way; where the corner has passed the triangle across whole, the next
    /// one goes too, and three fill the hole. Every triangle then runs the right way round and
    /// they cover what they covered. Where the side is a segment, where the corner passes a
    /// segment behind it, and where nothing lies across, all stay as they were.
    #[test]
    fn triangles_the_warp_turned_over_are_laid_right() {
        let lost = || TessError::Exhausted { limit: 0 };
        let even = Warp::of(vec![-9.0, 9.0], &[18.0], 1.0).unwrap();
        let bent = Warp::of(vec![-9.0, 1.0, 2.0], &[10.0, 3.0], 1.0).unwrap();
        let chart = Chart::Warped(Box::new([bent, even]));
        let surface: Surface = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let made = |more: &[[f64; 2]], segments: &[[u32; 2]]| {
            let mut s = Points::default();
            for &[u, v] in [[0.0, 0.0], [2.0, 2.0], [1.0, 0.75]].iter().chain(more) {
                let uv = Point2::new(u, v);
                s.push(uv, surface.point(uv), None, false);
            }
            s.segments = segments.to_vec();
            s
        };
        let run = |s: &Points, tris: &mut [[u32; 3]], budget: &mut Budget, stop: &Stop| {
            let new = |_| true;
            let wrong = |t: [u32; 3]| !turns_left(corners(s, t).unwrap().uv);
            turn_right(
                s,
                tris,
                &new,
                &wrong,
                &|c| turns_left(c.uv),
                budget,
                stop,
                &lost,
            )
        };
        // Twice the area of `tris` in `uv`, every term as it is turned.
        let area = |s: &Points, tris: &[[u32; 3]]| -> f64 {
            let one = |t: &[u32; 3]| {
                let [a, b, c] = t.map(|i| s.uv[i as usize]);
                (b - a).cross(c - a)
            };
            tris.iter().map(one).sum()
        };
        let pair = [[0, 1, 2], [0, 3, 1]];
        // The corner passes `[0, 3, 1]` whole, to the side `[0, 3]`.
        let deep = [[0, 1, 2], [0, 3, 1], [0, 4, 3]];
        let (near, past) = ([2.0, 0.0], [[1.5, 1.2], [1.5, -1.0]]);
        for (more, segments, tris, laid) in [
            (&[near][..], &[][..], &pair[..], true),
            (&past, &[], &deep, true),
            (&[near], &[[1, 0]], &pair, false),
            (&past, &[[0, 3]], &deep, false),
            (&past[..1], &[], &pair, false),
            (&[], &[], &pair[..1], false),
        ] {
            let s = made(more, segments);
            let in_frame = |t: &[u32; 3]| turns_left(t.map(|i| chart.xy(s.uv[i as usize])));
            assert!(tris.iter().all(in_frame), "{more:?}");
            let mut got = tris.to_vec();
            let held = run(&s, &mut got, &mut Budget::unlimited(), &Stop::new()).unwrap();
            // The side to cut, where one holds the hole.
            let on = |t: &[u32; 3]| {
                turns(*t)
                    .iter()
                    .any(|&[a, b]| segments.contains(&[a, b]) || segments.contains(&[b, a]))
            };
            assert_eq!(held.iter().any(on), !segments.is_empty(), "{held:?}");
            if laid {
                let right = |t: &[u32; 3]| turns_left(corners(&s, *t).unwrap().uv);
                assert!(got.iter().all(right), "{got:?}");
                assert!(got.iter().all(|t| t.contains(&2)), "{got:?}");
                assert!((area(&s, &got) - area(&s, tris)).abs() <= 1e-14);
            } else {
                assert_eq!(got, tris);
            }
        }

        // A stop set before is heard before the first look.
        let (s, mut tris) = (made(&past, &[]), deep);
        let stop = Stop::new();
        stop.set();
        let (new, wrong) = (|_| true, |_| panic!("looked at"));
        let e = turn_right(
            &s,
            &mut tris,
            &new,
            &wrong,
            &|_| true,
            &mut Budget::unlimited(),
            &stop,
            &lost,
        );
        assert_eq!(e.unwrap_err(), TessError::from(Stopped));
        assert_eq!(tris, deep);
    }

    /// Each triangle over the hole is paid for before it is taken: three for the look at them, one
    /// for the try, one for each of the two taken. A grant of 4 takes none, 5 one, 6 both. The one
    /// taken for a hole that is not made (its next side is an edge's) is paid for too, and a stop
    /// set in the walk ends it there. A triangle taken shows by its far corner, asked about next.
    #[test]
    fn a_hole_is_paid_for_a_triangle_at_a_time() {
        use std::sync::atomic::{AtomicU32, Ordering};
        let lost = || TessError::Exhausted { limit: 0 };
        let surface: Surface = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let uv = [[0.0, 0.0], [2.0, 2.0], [1.0, 0.75], [1.5, 1.2], [1.5, -1.0]];
        let deep = [[0, 1, 2], [0, 3, 1], [0, 4, 3]];
        // What came of it, the triangles, the work, and the far corners seen.
        let run = |segments: &[[u32; 2]], grant: u64, stop_at: Option<u32>| {
            let mut s = Points::default();
            for [u, v] in uv {
                let uv = Point2::new(u, v);
                s.push(uv, surface.point(uv), None, false);
            }
            s.segments = segments.to_vec();
            let (stop, seen) = (Stop::new(), AtomicU32::new(0));
            let wrong = |t: [u32; 3]| !turns_left(corners(&s, t).unwrap().uv);
            let right = |c: &Corners| {
                for k in [3, 4] {
                    if c.uv.contains(&s.uv[k as usize]) {
                        seen.fetch_or(1 << k, Ordering::Relaxed);
                        if stop_at == Some(k) {
                            stop.set();
                        }
                    }
                }
                turns_left(c.uv)
            };
            let (mut tris, mut budget) = (deep, Budget::new(grant));
            let got = turn_right(
                &s,
                &mut tris,
                &|_| true,
                &wrong,
                &right,
                &mut budget,
                &stop,
                &lost,
            );
            (got, tris, seen.load(Ordering::Relaxed).count_ones())
        };
        for (grant, taken) in [(3, 0), (4, 0), (5, 1)] {
            let (got, tris, seen) = run(&[], grant, None);
            assert_eq!(got.unwrap_err(), TessError::Exhausted { limit: grant });
            assert_eq!((tris, seen), (deep, taken), "{grant}");
        }
        let (got, tris, seen) = run(&[], 6, None);
        assert!(got.unwrap().is_empty());
        assert!(tris != deep && seen == 2, "{tris:?}");
        let (got, tris, seen) = run(&[[0, 3]], 4, None);
        assert_eq!(got.unwrap_err(), TessError::Exhausted { limit: 4 });
        assert_eq!((tris, seen), (deep, 0));
        let (got, tris, seen) = run(&[[0, 3]], 5, None);
        assert_eq!(got.unwrap(), [[0, 3, 2]]);
        assert_eq!((tris, seen), (deep, 1));
        for (at, taken) in [(3, 1), (4, 2)] {
            let (got, tris, seen) = run(&[], u64::MAX, Some(at));
            assert_eq!(got.unwrap_err(), TessError::from(Stopped), "{at}");
            assert_eq!((tris, seen), (deep, taken), "{at}");
        }
    }

    /// The point put in a triangle is its middle in `uv` where the frame has that inside too, to
    /// the bit; of one the warp turned over it is the frame's middle, inside it there. A triangle
    /// flat to one rounding has no point inside: what is given lies on a side.
    #[test]
    fn a_point_put_in_lies_inside_its_triangle_in_the_frame() {
        let even = Warp::of(vec![-9.0, 9.0], &[18.0], 1.0).unwrap();
        let bent = Warp::of(vec![-9.0, 1.0, 2.0], &[10.0, 3.0], 1.0).unwrap();
        let warped = Chart::Warped(Box::new([bent, even]));
        let at = |c: [f64; 2]| [[0.0, 0.0], [2.0, 2.0], c].map(|[u, v]| Point2::new(u, v));
        let (over, fair) = (at([1.0, 0.75]), at([0.0, 2.0]));
        for (chart, uv, own) in [
            (&warped, fair, true),
            (&warped, over, false),
            (&Chart::Scaled(3.0, 0.1), over, true),
        ] {
            let g = centroid_in(chart, uv);
            assert_eq!(g == centroid(uv), own, "{g:?}");
            let [a, b, c] = uv.map(|p| chart.xy(p));
            let sides = [[a, b], [b, c], [c, a]];
            let left = sides.map(|[p, q]| turns_left([p, q, chart.xy(g)]));
            assert!(own || left == [true; 3], "{left:?}");
        }
        let bent = Warp::of(vec![0.0, 1.0, 2.0], &[1.0, 3.0], 1.0).unwrap();
        let even = Warp::of(vec![0.0, 2.0], &[2.0], 1.0).unwrap();
        let chart = Chart::Warped(Box::new([bent, even]));
        let flat = [[0.0, 1.0], [2.0, 1.0], [1.0, 1.0_f64.next_up()]];
        let flat = flat.map(|[u, v]| Point2::new(u, v));
        assert!(turns_left(flat.map(|p| chart.xy(p))));
        assert_eq!(centroid_in(&chart, flat).y, 1.0);
    }

    /// The rounding of a strip's width is that of the largest coordinate on its two edges: a
    /// line and a circle of radius 1 that touch at the cusp, exact by their records. At the origin
    /// the vertex itself has none; moved, it grows with the place.
    #[test]
    fn a_strip_is_rounded_by_its_largest_coordinate() {
        use scx_num::vector2d::Vec2;
        let surface: Surface = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        for x0 in [0.0, 1000.0] {
            let at = Point3::new(x0, 0.0, 0.0);
            let mut s = Points {
                tol: 1.0,
                ..Points::default()
            };
            let ts = [0.0, 0.25, 0.5];
            let place = |second: bool, t: f64| {
                if second {
                    Point3::new(x0 + sin(t), 1.0 - cos(t), 0.0)
                } else {
                    Point3::new(x0 + t, 0.0, 0.0)
                }
            };
            let mut chains = [vec![(0.0, 0)], vec![(0.0, 0)]];
            s.push(Point2::new(x0, 0.0), at, Some(0), false);
            for (second, ch) in [false, true].into_iter().zip(&mut chains) {
                for &t in &ts[1..] {
                    let p = place(second, t);
                    let k = s.uv.len();
                    s.push(Point2::new(p.x, p.y), p, Some(k as u32), false);
                    ch.push((t, k));
                }
            }
            let line: Curve = scx_curve::Line::new(at, Vec3::X).unwrap().into();
            let line2: Curve2 = scx_curve::Line2::new(Point2::new(x0, 0.0), Vec2::new(1.0, 0.0))
                .unwrap()
                .into();
            let up = Frame::new(Point3::new(x0, 1.0, 0.0), Vec3::Z, -Vec3::Y).unwrap();
            let arc: Curve = scx_curve::Circle::new(up, Length::from_mm(1.0), Sense::Forward)
                .unwrap()
                .into();
            let up = scx_num::frame::Frame2::new(Point2::new(x0, 1.0), Vec2::new(0.0, -1.0));
            let arc2: Curve2 =
                scx_curve::Circle2::new(up.unwrap(), Length::from_mm(1.0), Sense::Forward)
                    .unwrap()
                    .into();
            let zone = 1e-5;
            let exact = [Some(0.0); 2];
            let a = ((&line, &line2), &chains[0][..]);
            let b = ((&arc, &arc2), &chains[1][..]);
            let strip = strip(&s, a, b, &surface, (zone, exact)).unwrap();
            let size = x0 + 0.5;
            assert_eq!(strip.off, rounding_of_copies(size).mm(), "{x0}");
        }
    }

    /// An edge with no record is not taken to be exact on its face (01 §2.1): it stands off by
    /// what its points do. One with a record stands off by what that states.
    #[test]
    fn an_edge_with_no_record_is_measured_at_its_points() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let mut s = Points::default();
        for (k, off) in [0.0, 5e-7, 2e-7].into_iter().enumerate() {
            let uv = Point2::new(0.0, k as f64);
            let p = surface.point(uv);
            let at = Point3::new(p.x * (1.0 - off), p.y * (1.0 - off), p.z);
            s.push(uv, at, Some(k as u32), false);
        }
        let chain = [(0.0, 0), (1.0, 1), (2.0, 2)];
        let read = stands_off(&s, &chain, None, &surface).unwrap();
        assert!((read - 5e-7).abs() < 1e-15, "{read}");
        assert_eq!(stands_off(&s, &chain, Some(3e-6), &surface), Some(3e-6));
    }

    /// A cusp strip's part narrower than its edges stand off the face is left whole along both of
    /// them, from the vertex to the first point walked out where the strip is resolved (that
    /// segment too), and no cut is asked of it: not a station, not by shaping or a fold's mend
    /// through `cuttable`. Beyond it the edges are cut as before (PF1655).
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
            off: zone,
        });
        let whole = [[0, 1], [1, 2], [2, 3], [0, 5], [5, 6]];
        let mut want: Vec<_> = whole.iter().map(|&[i, j]| side_key(at(i), at(j))).collect();
        want.sort_unstable();
        let mut found = unresolved(&s);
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
            let asked = strip_cuts(&s, t, &segments, 0.0, &Chart::Scaled(1.0, 1.0)).unwrap();
            let asked: Vec<([u32; 2], f64)> = asked.iter().map(|c| (c.ends, c.at)).collect();
            assert_eq!(asked.len(), 1, "{t:?}");
            assert_eq!(asked[0].0, [0, 1]);
            assert!((asked[0].1 - 0.6).abs() < 1e-12, "{t:?}: {asked:?}");
        }
        // Facing a corner within a quarter of the segment of an end: that end faces it already.
        let s = strip([0.05, 1e-4], 0.1);
        assert!(
            strip_cuts(&s, [0, 1, 2], &segments, 0.0, &Chart::Scaled(1.0, 1.0))
                .unwrap()
                .is_empty()
        );
        // As wide as the chord: no strip, the fold is mended as before.
        let s = strip([0.24, 1e-4], 1e-3);
        assert!(
            strip_cuts(&s, [0, 1, 2], &segments, 0.0, &Chart::Scaled(1.0, 1.0))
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
            on: None,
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
            on: None,
        };
        (Rules::of(&surface, &spec).unwrap(), c, surface)
    }

    /// PF3934: on a ruled face under a turning bound, a side spanning more angle than the bound
    /// fails alone, as every triangle on it fails [`Rules::bound`] wherever its third corner
    /// is; one within the bound does not, and a triangle on it holds. Z Chain Lower Mount's
    /// face 99 at SolidCraft's Fine display, 4 halvings (chord 1.18e-3, 3 degrees): a quarter
    /// round of a 1 mm cylinder whose rim edge's side at the corner spans the bound and 1.5e-12
    /// of it more, read in the face's `uv`. Not cut, its triangles' centroids closed in on the
    /// side for 19 rounds and the face was refused folded.
    #[test]
    fn a_ruled_side_past_the_turn_fails_alone() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let turn = 12.0 * PI / 180.0 / 4.0;
        let spec = TessSpec::new(
            Length::from_mm(1.183_911e-3),
            scx_num::units::Resolution::DEFAULT,
        )
        .unwrap()
        .with_angle(turn)
        .unwrap();
        let rules = Rules::of(&surface, &spec).unwrap();
        let on = |span: f64, third: [f64; 2]| {
            let uv = [[FRAC_PI_4 - span, 0.0], [FRAC_PI_4, 0.0], third]
                .map(|[phi, v]| Point2::new(rules.u.parameter(phi), v));
            Corners {
                uv,
                at: uv.map(|q| surface.point(q)),
                pole: [false; 3],
                rim: [false; 3],
                on: None,
            }
        };
        let thirds = [1e-8, 1e-4, 0.03, 0.5].map(|v| [FRAC_PI_4 - 0.5 * turn, v]);
        let over = turn * (1.0 + 1.52e-12);
        for third in thirds {
            let c = on(over, third);
            assert!(rules.bound(&surface, &c).is_none(), "{third:?}");
            assert!(rules.side_fails(&surface, &c, 0, 1), "{third:?}");
            assert!(!rules.side_fails(&surface, &c, 1, 2) && !rules.side_fails(&surface, &c, 2, 0));
        }
        let within = turn * (1.0 - 3.8e-13);
        let c = on(within, [FRAC_PI_4 - 0.5 * turn, 0.03]);
        assert!(!rules.side_fails(&surface, &c, 0, 1));
        assert!(rules.bound(&surface, &c).is_some());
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
            unfold(&mut s, &tris, true, 0.0, &Chart::Scaled(1.0, 1.0), &surface),
            Some(Unfold::None)
        );
        let back = |s: &Points, t| -normal_of(s, t).unwrap();
        s.across = vec![([0, 1], back(&s, [0, 1, 3]))];
        let (points, _) = sliver(true);
        assert_eq!(
            unfold(&mut s, &tris, true, 0.0, &Chart::Scaled(1.0, 1.0), &surface),
            Some(Unfold::Moved)
        );
        assert_eq!(s.uv, points.uv.get(..3).unwrap());
        assert_eq!(s.segments, points.segments);

        // Its inner point kept, its longest side inside is split on the surface.
        let (mut s, _) = sliver(true);
        s.across = vec![([0, 1], back(&s, [0, 1, 3]))];
        assert_eq!(
            unfold(
                &mut s,
                &tris,
                false,
                0.0,
                &Chart::Scaled(1.0, 1.0),
                &surface
            ),
            Some(Unfold::Moved)
        );
        assert_eq!(s.uv.len(), 5);
        // The same fold again, its side's middle a point now (a sliver the triangulation kept
        // across it): halving it once more would repeat that point (PF727).
        assert_eq!(
            unfold(
                &mut s,
                &tris,
                false,
                0.0,
                &Chart::Scaled(1.0, 1.0),
                &surface
            ),
            Some(Unfold::Repeats)
        );
        assert_eq!(s.uv.len(), 5);

        // Three boundary sides and no inner point: nothing to mend it with.
        let (mut s, _) = sliver(false);
        s.across = vec![([0, 1], back(&s, [0, 1, 2]))];
        assert_eq!(
            unfold(
                &mut s,
                &[[0, 1, 2]],
                true,
                0.0,
                &Chart::Scaled(1.0, 1.0),
                &surface
            ),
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
            unfold(
                &mut s,
                &[[0, 1, 2]],
                true,
                1.0,
                &Chart::Scaled(1.0, 1.0),
                &surface
            ),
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

    fn ladder_ring(count: usize, skip: usize, dx: f64, scale: f64, teeth: bool) -> Points {
        let at = |u: f64, v: f64| [dx + u * scale, dx + v * scale];
        let h = count as f64;
        let mut p = vec![at(0., 0.)];
        if teeth {
            p.push(at(0.37, 0.02));
        }
        p.extend((0..count).map(|k| at(1., k as f64 + 0.125)));
        p.push(at(1., h));
        if teeth {
            p.push(at(0.53, h + 0.15));
        }
        p.extend((1..=count).rev().map(|k| at(0., k as f64)));
        let n = p.len();
        p.rotate_left(skip % n);
        let mut s = gathered(&[p]);
        s.xy.clone_from(&s.uv);
        s
    }
    #[test]
    fn monotone_strip_preserves_boundaries_and_local_delaunay() {
        use scx_num::predicates::{incircle, orient2d};
        for n in [24, 51, 127, 204] {
            for shift in [0, 1, 7, n - 1, n + 1] {
                for (offset, scale) in [(0., 1.), (-16., 0.125), (1e6, 16.)] {
                    for teeth in [false, true] {
                        for interior in [false, true] {
                            let mut s = ladder_ring(n, shift, offset, scale, teeth);
                            let trim = s.uv.len();
                            if interior {
                                let p = Point2::new(offset + 0.61 * scale, offset + 5.33 * scale);
                                s.uv.push(p);
                                s.xy.push(p);
                            }
                            // Also exercise both horizontal directions and reversed runs.
                            for _ in 0..4 {
                                let mut budget = Budget::unlimited();
                                let tris = ladder(&s, &mut budget).unwrap();
                                assert_eq!(tris.len(), 2 * s.uv.len() - trim - 2);
                                let mut sides = std::collections::BTreeMap::new();
                                let mut seen = vec![false; s.uv.len()];
                                for &t in &tris {
                                    let [a, b, c] = t.map(|x| s.xy[x as usize]);
                                    assert!(orient2d(a, b, c).is_gt());
                                    for (i, [u, v]) in turns(t).into_iter().enumerate() {
                                        seen[u as usize] = true;
                                        let z = t[(i + 2) % 3];
                                        if let Some(q) = sides.remove(&(v, u)) {
                                            assert!(!incircle(a, b, c, s.xy[q as usize]).is_gt());
                                        } else {
                                            assert_eq!(sides.insert((u, v), z), None);
                                        }
                                    }
                                }
                                assert!(seen.into_iter().all(|v| v));
                                assert_eq!(sides.len(), trim);
                                for [u, v] in s.segments.iter().copied() {
                                    assert!(sides.contains_key(&(u, v)));
                                }
                                let mut exact = Budget::new(budget.used());
                                assert_eq!(ladder(&s, &mut exact), Some(tris));
                                let mut short = Budget::new(budget.used() - 1);
                                assert!(ladder(&s, &mut short).is_none());
                                assert!(short.used() > short.limit());
                                for p in s.xy.iter_mut().chain(&mut s.uv) {
                                    *p = Point2::new(-p.y, p.x);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn monotone_strip_rejects_ambiguous_charts_and_folds() {
        for mutation in 0..7 {
            let mut s = ladder_ring(100, 0, 0., 1., true);
            match mutation {
                0 => s.uv[8] = s.uv[7],
                1 => s.uv[10].x = -0.1,
                2 => s.xy[1].y = 5.,
                3 => s.pole[50] = true,
                4 => s.segments[0] = [0, 2],
                5 => s.uv[0].y = f64::NAN,
                _ => {
                    s.xy.push(s.xy[1]);
                    s.uv.push(s.uv[1]);
                }
            }
            // Also exercise both horizontal directions and reversed runs.
            for _ in 0..4 {
                let mut budget = Budget::unlimited();
                assert!(ladder(&s, &mut budget).is_none());
                assert_eq!(budget.used(), 0);
                for p in s.xy.iter_mut().chain(&mut s.uv) {
                    *p = Point2::new(-p.y, p.x);
                }
            }
        }
    }

    fn panel_points(size: usize, crop: bool, shift: f64, scale: f64) -> Points {
        let edge = (size + 1) as f64;
        let point = |u: f64, v: f64| [shift + scale * u, shift + 0.5 * scale * v];
        let mut s = gathered(&[vec![
            point(0., 0.),
            point(edge, 0.),
            point(edge, edge),
            point(0., edge),
        ]]);
        for y in 1..=size {
            let start = if crop && (y == 1 || y == size) { 3 } else { 1 };
            for x in start..=size {
                let [u, v] = point(x as f64, y as f64);
                s.uv.push(Point2::new(u, v));
            }
        }
        s.xy.clone_from(&s.uv);
        s
    }
    #[test]
    fn a_short_budget_does_not_select_another_panel() {
        for s in [
            ladder_ring(51, 1, 0., 1., true),
            panel_points(25, true, 0., 1.),
        ] {
            let mut unlimited = Budget::unlimited();
            let chosen = display_panel(&s, &mut unlimited).unwrap().unwrap();
            let mut exact = Budget::new(unlimited.used());
            assert_eq!(display_panel(&s, &mut exact), Ok(Some(chosen)));
            for limit in [0, unlimited.used() / 2, unlimited.used() - 1] {
                let mut short = Budget::new(limit);
                assert_eq!(
                    display_panel(&s, &mut short),
                    Err(TessError::Exhausted { limit })
                );
                assert!(short.used() > short.limit());
            }
        }
    }

    #[test]
    fn tilted_grid_keeps_the_boundary_and_covers_the_rectangle_once() {
        for size in [25usize, 41, 64] {
            for (shift, scale) in [(0., 1.), (-16., 0.125), (1e6, 16.)] {
                for crop in [false, true] {
                    let s = panel_points(size, crop, shift, scale);
                    let mut cost = Budget::unlimited();
                    let tris = tiled_core(&s, &mut cost).unwrap();
                    assert_eq!(tris.len(), 2 * s.xy.len() - 6);
                    let mut counts = std::collections::BTreeMap::new();
                    let mut seen = vec![false; s.xy.len()];
                    let mut area = 0.;
                    for &t in &tris {
                        let [p, q, r] = t.map(|i| s.xy[i as usize]);
                        let twice = (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
                        assert!(twice > 0.);
                        area += 0.5 * twice;
                        for [u, v] in turns(t) {
                            seen[u as usize] = true;
                            let count =
                                counts.entry([u.min(v), u.max(v)]).or_insert((0usize, 0i32));
                            count.0 += 1;
                            count.1 += if u < v { 1 } else { -1 };
                        }
                    }
                    let length = scale * (size + 1) as f64;
                    assert_eq!(area, 0.5 * length * length);
                    assert!(seen.into_iter().all(|v| v));
                    for &[u, v] in &s.segments {
                        assert_eq!(
                            counts.remove(&[u.min(v), u.max(v)]),
                            Some((1, if u < v { 1 } else { -1 }))
                        );
                    }
                    assert!(counts.values().all(|c| *c == (2, 0)));
                    let mut tight = Budget::new(cost.used());
                    assert_eq!(tiled_core(&s, &mut tight), Some(tris));
                    let mut short = Budget::new(cost.used() - 1);
                    assert!(tiled_core(&s, &mut short).is_none());
                    assert!(short.used() > short.limit());
                }
            }
        }
    }
    #[test]
    fn a_constrained_or_scrambled_grid_uses_the_general_walk() {
        for case in 0..8 {
            let mut s = panel_points(28, true, 1., 1.);
            match case {
                0 => s.guides.push(vec![1, 2]),
                1 => s.creases.push([1, 2]),
                2 => s.point_loops.push(1),
                3 => s.rings.push((0, 4)),
                4 => s.segments.push([0, 2]),
                5 => s.xy.swap(20, 21),
                6 => s.uv.swap(88, 89),
                _ => s.xy[1] = s.xy[120],
            }
            let mut cost = Budget::unlimited();
            assert!(tiled_core(&s, &mut cost).is_none());
            assert_eq!(cost.used(), 0);
        }
    }

    #[test]
    fn only_a_full_turn_closes_the_two_sampled_rims() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward)
            .unwrap()
            .into();
        let p = TAU;
        let mut rim = vec![
            [f64::EPSILON, 0.],
            [p / 4., 1.],
            [p / 2., 0.],
            [3. * p / 4., -1.],
            [p, 0.],
            [p, 3.],
            [3. * p / 4., 2.],
            [p / 2., 3.],
            [p / 4., 4.],
            [0., 3.],
        ];
        for offset in 0..rim.len() {
            let mut s = gathered(&[rim.clone()]);
            s.xy.clone_from(&s.uv);
            let at = |i: usize| (i + offset) % rim.len();
            s.mesh[at(4)] = s.mesh[at(0)];
            s.mesh[at(5)] = s.mesh[at(9)];
            assert!(ruled_strip(&s, &surface).is_none());
            let tris = paired_rims(&s, &surface).unwrap();
            assert_eq!(tris.len(), 8);
            for t in tris {
                let [a, b, c] = t.map(|i| s.mesh[i as usize].unwrap());
                assert!(a != b && a != c && b != c);
            }
            // A second use at a nearby station cannot stand for a seam.
            s.uv[at(4)].x = p - 0.1;
            s.uv[at(5)].x = p - 0.1;
            assert!(paired_rims(&s, &surface).is_none());
            s.uv[at(4)].x = p;
            s.uv[at(5)].x = p;
            s.mesh[at(5)] = Some(51);
            assert!(paired_rims(&s, &surface).is_none());
            s.mesh[at(5)] = s.mesh[at(9)];
            s.uv[at(3)].x += 0.1;
            assert!(paired_rims(&s, &surface).is_none());
            s.uv[at(3)].x = 3. * p / 4.;
            s.mesh[at(2)] = s.mesh[at(8)];
            assert!(paired_rims(&s, &surface).is_none());
            rim.rotate_right(1);
        }
    }
    fn lost_face() -> TessError {
        TessError::Refused(TessRefusal::NotFinite)
    }

    /// `budget` through a share nothing was taken of.
    fn whole(budget: &mut Budget) -> Share<'_> {
        let over = TessUnsupported::FaceKind {
            face: FaceIndex::new(0),
            kind: scx_surface::SurfaceKind::Cylinder,
        };
        Share::new(budget, 0, over)
    }

    fn over_share(e: &TessError) -> bool {
        matches!(e, TessError::Unsupported(TessUnsupported::FaceKind { .. }))
    }

    fn sections_of(s: &Points, intervals: [usize; 3]) -> Option<Sections> {
        let poll = &mut Poll::new(&|| Ok(()));
        Sections::of(s, intervals, &mut whole(&mut Budget::unlimited()), poll).unwrap()
    }

    fn aligned(r: &Sections, s: &Points) -> Option<Vec<Split>> {
        let poll = &mut Poll::new(&|| Ok(()));
        r.align(s, 1e-5, &mut whole(&mut Budget::unlimited()), poll)
            .unwrap()
    }

    fn held(r: &mut Sections, s: &mut Points, creases: &[(f64, f64)]) -> bool {
        let poll = &mut Poll::new(&|| Ok(()));
        r.hold(s, creases, &mut whole(&mut Budget::unlimited()), poll)
            .unwrap()
    }

    /// The ring of a strip from a tip at u = 0: `rails` segments a rail, `arc` across the end,
    /// `pole` along the collapsed edge.
    fn tip_ring(rails: u32, arc: u32, pole: u32) -> Points {
        let part = |k: u32, n: u32| f64::from(k) / f64::from(n);
        let mut rim: Vec<[f64; 2]> = (0..rails).map(|k| [part(k, rails), 0.]).collect();
        rim.extend((0..arc).map(|k| [1., part(k, arc)]));
        rim.extend((1..=rails).rev().map(|k| [part(k, rails), 1.]));
        rim.extend((1..=pole).rev().map(|k| [0., part(k, pole)]));
        let mut s = gathered(&[rim]);
        for i in 0..s.uv.len() {
            if s.uv[i].x == 0. {
                s.pole[i] = true;
                s.mesh[i] = Some(0);
                s.at[i] = Point3::new(0., 0., 0.);
            }
        }
        s
    }

    /// A stop that is seen at the `n`th look, and how many looks were made.
    fn stops_at(n: usize, looks: &AtomicUsize) -> impl Fn() -> Result<(), TessError> {
        move || {
            if looks.fetch_add(1, Ordering::Relaxed) + 1 == n {
                return Err(TessError::Cancelled);
            }
            Ok(())
        }
    }

    /// The collapsed edge's points are paid for and polled though the end arc is one segment,
    /// and so is a ring that is declined at its last points.
    #[test]
    fn a_long_collapsed_edge_is_paid_for_before_it_is_walked() {
        let mut s = tip_ring(2, 1, 100_000);
        let n = s.uv.len();
        let looks = AtomicUsize::new(0);
        let of = |s: &Points, limit: u64, stop: usize| {
            looks.store(0, Ordering::Relaxed);
            let mut work = Budget::new(limit);
            let check = stops_at(stop, &looks);
            let r = Sections::of(s, [2, 1, 2], &mut whole(&mut work), &mut Poll::new(&check));
            (r.map(|r| r.is_some()), work.used())
        };
        let short = n as u64 - 1;
        assert_eq!(
            of(&s, short, 0),
            (Err(TessError::Exhausted { limit: short }), n as u64)
        );
        assert_eq!(looks.load(Ordering::Relaxed), 0);
        assert_eq!(of(&s, n as u64, 0), (Ok(true), n as u64));
        let all = looks.load(Ordering::Relaxed);
        assert!(all > n / 1024, "{all}");
        for k in [1, 2, all / 2, all] {
            assert_eq!(of(&s, n as u64, k).0, Err(TessError::Cancelled), "{k}");
            assert_eq!(looks.load(Ordering::Relaxed), k);
        }
        // The rail's far point back past the one before it: found after every other test.
        let far = s.uv.iter().position(|p| *p == Point2::new(1., 1.)).unwrap();
        s.uv[far].x = 0.5;
        assert_eq!(of(&s, n as u64, 0), (Ok(false), n as u64));
        assert!(looks.load(Ordering::Relaxed) > n / 1024);
    }

    /// Every walk past the ring's is paid ahead and polled within one wide row.
    #[test]
    fn a_wide_row_is_paid_for_and_stops_partway() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward)
            .unwrap()
            .into();
        let (rails, wide) = (2_u32, 20_000_u32);
        let looks = AtomicUsize::new(0);
        let mut s = tip_ring(rails, wide, 1);
        let mut r = sections_of(&s, [2, wide as usize, 2]).unwrap();
        let next = |r: &Sections, s: &Points, ends: &[[u32; 2]]| {
            r.next_pass(s, ends, &mut Poll::new(&|| Ok(()))).unwrap()
        };
        let count = u64::from((2 * rails - 1) * wide);
        assert_eq!(next(&r, &s, &[]), count);
        let mut arc =
            [s.segments[2], s.segments[3]].map(|k| k.map(|i| s.mesh[i as usize].unwrap()));
        arc.sort_unstable();
        // With cuts, the ring, both rails and later the crease are walked again.
        let walks = u64::from(wide + 5 + 6);
        assert_eq!(next(&r, &s, &arc), count + 6 + walks + 2);
        let rail = s.segments[0].map(|i| s.mesh[i as usize].unwrap());
        assert_eq!(next(&r, &s, &[rail]), u64::from(5 * wide) + walks + 2);
        // Without a cut nothing is walked; with one the stop is heard partway.
        for (ends, stop, heard) in [(&[][..], 1, 0), (&arc[..], 5, 5)] {
            looks.store(0, Ordering::Relaxed);
            let check = stops_at(stop, &looks);
            let got = r.next_pass(&s, ends, &mut Poll::new(&check));
            assert_eq!(got.is_err(), heard > 0);
            assert_eq!(looks.load(Ordering::Relaxed), heard);
        }

        let mut work = Budget::new(5);
        let free = || Ok(());
        let got = r.align(&s, 1e-5, &mut whole(&mut work), &mut Poll::new(&free));
        assert_eq!(
            got.map(|c| c.is_some()),
            Err(TessError::Exhausted { limit: 5 })
        );
        let limit = u64::from(wide) - 2;
        let crease = [(0.5, 1e-9)];
        let mut hold = |s: &mut Points, limit: u64, stop: usize| {
            looks.store(0, Ordering::Relaxed);
            let check = stops_at(stop, &looks);
            r.hold(
                s,
                &crease,
                &mut whole(&mut Budget::new(limit)),
                &mut Poll::new(&check),
            )
        };
        assert_eq!(hold(&mut s, limit, 0), Err(TessError::Exhausted { limit }));
        assert_eq!(looks.load(Ordering::Relaxed), 0);
        assert_eq!(hold(&mut s, limit + 1, 3), Err(TessError::Cancelled));
        assert_eq!(hold(&mut s, limit + 1, 0), Ok(true));
        let crease = u64::from(wide + 1);
        assert_eq!(next(&r, &s, &arc), count + 6 + walks + 2 + crease);

        let n = s.uv.len();
        let mut join = |limit: u64, stop: usize| {
            looks.store(0, Ordering::Relaxed);
            s.uv.truncate(n);
            s.at.truncate(n);
            s.mesh.truncate(n);
            s.surface.truncate(n);
            s.pole.truncate(n);
            let mut work = Budget::new(limit);
            let check = stops_at(stop, &looks);
            let t = r.join(
                &mut s,
                &surface,
                &mut whole(&mut work),
                &mut Poll::new(&check),
                &lost_face,
            );
            (t.map(|t| t.len() as u64), s.uv.len() - n)
        };
        let limit = count - 1;
        assert_eq!(join(limit, 0), (Err(TessError::Exhausted { limit }), 0));
        assert_eq!(join(count, 0).0, Ok(count));
        let all = looks.load(Ordering::Relaxed);
        assert!(all as u64 > count / 1024);
        // The arc is read in 20 looks; the ones after it are inside the one inner row.
        let (stopped, put) = join(count, 25);
        assert_eq!(stopped, Err(TessError::Cancelled));
        assert!(0 < put && put < wide as usize / 2, "{put}");
    }

    /// The reading of one pass's triangles is polled too, not only the pass.
    #[test]
    fn a_stop_is_heard_between_the_triangles_of_one_pass() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let mut s = tip_ring(1, 5000, 1);
        s.sections = Some(Box::new(sections_of(&s, [1, 5000, 1]).unwrap()));
        let mut mesh = Mesh {
            positions: s.at.clone(),
            ..Mesh::default()
        };
        let (stop, read) = (Stop::new(), AtomicUsize::new(0));
        let error = refine(
            &mut mesh,
            face,
            &mut s,
            &Chart::Scaled(1., 1.),
            mm(0.02),
            &|_| {
                if read.fetch_add(1, Ordering::Relaxed) == 10 {
                    stop.set();
                }
                Err(Miss::over(Check::Chord, 0.03, 0.02))
            },
            &|_, _, _| false,
            None,
            false,
            1e-5,
            None,
            None,
            None,
            false,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap_err();
        assert_eq!(error, TessError::Cancelled);
        assert!(read.into_inner() <= 1024 && mesh.triangles.is_empty());
    }

    /// Past its own share a face's sections are refused by name with no cut asked of the wire,
    /// the walks before the next pass counted in. Those that fit take just what was foreseen.
    #[test]
    fn sections_past_their_share_ask_for_no_cut() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let free = || Ok(());
        // This pass takes 2. The next, on both rails and the arc halved: the ring's 9 points,
        // the rails' 6 and 12 triangles.
        for (left, fits) in [(29, true), (28, false), (14, false)] {
            let mut s = tip_ring(1, 2, 1);
            s.cut_folds = true;
            s.sections = Some(Box::new(sections_of(&s, [1, 2, 1]).unwrap()));
            s.section_work.insert(face.id(), MOST_WORK - left);
            let mut mesh = Mesh {
                positions: s.at.clone(),
                ..Mesh::default()
            };
            let done = refine(
                &mut mesh,
                face,
                &mut s,
                &Chart::Scaled(1., 1.),
                mm(0.02),
                &|_| Err(Miss::over(Check::Chord, 0.03, 0.02)),
                &|_, _, _| false,
                None,
                false,
                1e-5,
                None,
                None,
                None,
                false,
                &mut Budget::new(2),
                &Stop::new(),
            );
            assert_eq!(s.section_work[&face.id()], MOST_WORK - left + 2);
            if !fits {
                assert!(over_share(&done.unwrap_err()));
                assert!(s.splits.is_empty() && s.awaiting.is_empty());
                continue;
            }
            done.unwrap();
            assert_eq!((s.splits.len(), s.awaiting.len()), (4, 1));
            let mut next = tip_ring(2, 4, 1);
            next.section_work = s.section_work;
            let mut work = Budget::new(27);
            next.on_share(face, &mut work, |s, share| {
                let poll = &mut Poll::new(&free);
                let mut r = Sections::of(s, [2, 4, 2], share, poll)?.unwrap();
                assert!(r.align(s, 1e-5, share, poll)?.unwrap().is_empty());
                assert!(r.hold(s, &[], share, poll)?);
                share.allows(r.next_pass(s, &[], poll)?)?;
                r.join(s, face.surface(), share, poll, &lost_face)
            })
            .unwrap();
            assert_eq!(work.used(), 27);
            assert_eq!(next.section_work[&face.id()], MOST_WORK);
        }
    }

    /// Each walk before a pass is held to the face's share before it is taken, and what was
    /// taken is kept on every way out. Where the common budget has less left it answers.
    #[test]
    fn preparing_sections_takes_no_more_than_the_share() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        // The ring is 9 and the rails 6. `left` is the face's, `grant` the common one.
        let run = |s: &mut Points, left: u64, grant: u64, stop: usize| {
            s.section_work.insert(face.id(), MOST_WORK - left);
            let looks = AtomicUsize::new(0);
            let check = stops_at(stop, &looks);
            let mut work = Budget::new(grant);
            let out = s.on_share(face, &mut work, |s, share| {
                let poll = &mut Poll::new(&check);
                let Some(r) = Sections::of(s, [2, 4, 2], share, poll)? else {
                    return Ok(false);
                };
                Ok(r.align(s, 1e-5, share, poll)?.is_some())
            });
            let took = s.section_work[&face.id()] - (MOST_WORK - left);
            (out, took, work.used())
        };
        let mut s = tip_ring(2, 4, 1);
        assert_eq!(run(&mut s, 15, 15, 0), (Ok(true), 15, 15));
        // The face's share is the tighter, or the same: refused by name, no more is spent.
        for (left, grant, used) in [(12, 13, 9), (12, 12, 9), (8, 100, 0), (0, 100, 0)] {
            let (out, took, spent) = run(&mut s, left, grant, 0);
            assert!(over_share(&out.unwrap_err()), "{left} of {grant}");
            assert_eq!((took, spent), (used, used), "{left} of {grant}");
        }
        // The common budget is the tighter: it ran out.
        for (left, grant, took) in [(13, 12, 9), (12, 11, 9), (8, 7, 0), (100, 14, 9)] {
            let (out, kept, _) = run(&mut s, left, grant, 0);
            let limit = grant;
            assert_eq!(
                out,
                Err(TessError::Exhausted { limit }),
                "{left} of {grant}"
            );
            assert_eq!(kept, took, "{left} of {grant}");
        }
        assert_eq!(run(&mut s, 100, 100, 1), (Err(TessError::Cancelled), 9, 9));
        // A ring declined at its last points was walked all the same, each time it is met.
        let far = s.uv.iter().position(|p| *p == Point2::new(1., 1.)).unwrap();
        s.uv[far].x = 0.25;
        assert_eq!(run(&mut s, 100, 100, 0), (Ok(false), 9, 9));
        assert_eq!(run(&mut s, 9, 100, 0), (Ok(false), 9, 9));
        assert!(over_share(&run(&mut s, 8, 100, 0).0.unwrap_err()));
    }

    /// One fan triangle per real arc segment, however many parameters
    /// the collapsed edge has. Reversing the patch keeps its winding.
    #[test]
    fn joining_a_tip_charges_only_the_real_sections() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward)
            .unwrap()
            .into();
        for reverse in [false, true] {
            for cuts in [2, 1024] {
                let mut rim = vec![
                    [0., 0.],
                    [0.5, 0.],
                    [1., 0.],
                    [1., 0.25],
                    [1., 0.5],
                    [1., 0.75],
                    [1., 1.],
                    [0.5_f64.next_up(), 1.],
                    [0., 1.],
                ];
                rim.extend(
                    (1..cuts)
                        .rev()
                        .map(|j| [0., f64::from(j) / f64::from(cuts)]),
                );
                if reverse {
                    for p in &mut rim {
                        p[0] = 1. - p[0];
                    }
                    rim.reverse();
                }
                let mut s = gathered(&[rim]);
                let tip = if reverse { 1. } else { 0. };
                let id = s.uv.iter().position(|p| p.x == tip).unwrap() as u32;
                for (i, p) in s.uv.iter().enumerate() {
                    if p.x == tip {
                        s.pole[i] = true;
                        s.mesh[i] = Some(id);
                        s.at[i] = Point3::new(tip, 0., 0.);
                    }
                }
                let r = sections_of(&s, [2, 4, 2]).unwrap();
                assert!(aligned(&r, &s).unwrap().is_empty());
                let n = s.uv.len();
                let join = |s: &mut Points, work: &mut Budget, stop: &Stop| {
                    let check = || Ok(stop.check()?);
                    r.join(
                        s,
                        &surface,
                        &mut whole(work),
                        &mut Poll::new(&check),
                        &lost_face,
                    )
                };
                let stop = Stop::new();
                assert!(matches!(
                    join(&mut s, &mut Budget::new(11), &stop),
                    Err(TessError::Exhausted { limit: 11 })
                ));
                assert_eq!(s.uv.len(), n);
                let cancelled = Stop::new();
                cancelled.set();
                assert!(matches!(
                    join(&mut s, &mut Budget::new(12), &cancelled),
                    Err(TessError::Cancelled)
                ));
                assert_eq!(s.uv.len(), n);
                let mut work = Budget::new(12);
                let tris = join(&mut s, &mut work, &stop).unwrap();
                assert_eq!(tris.len(), 12);
                assert_eq!(work.used(), 12);
                assert_eq!(s.mesh.iter().filter(|m| m.is_none()).count(), 3);
                assert!(s.uv.len() <= n + 3 + 4);
                for (i, &tri) in tris.iter().enumerate() {
                    let [a, b, c] = tri.map(|k| s.uv[k as usize]);
                    assert!((b.x - a.x) * (c.y - a.y) > (b.y - a.y) * (c.x - a.x));
                    assert_eq!(
                        tri.iter()
                            .filter(|&&k| s.mesh[k as usize] == Some(id))
                            .count(),
                        usize::from(i < 4)
                    );
                    if i < 4 {
                        assert_eq!(a.y, b.y.midpoint(c.y));
                    }
                    assert_eq!(r.cuts(&s, i, 1e-5).count(), 3);
                }
                assert!(r.cuts(&s, 4, 1e-5).eq(r.cuts(&s, 5, 1e-5)));
            }
        }
    }

    #[test]
    fn a_trimmed_end_keeps_its_own_samples_and_must_not_cross_the_last_row() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward)
            .unwrap()
            .into();
        for reverse in [false, true] {
            let mut rim = vec![
                [0., 0.],
                [0.5, 0.],
                [0.95, 0.],
                [0.875, 0.125],
                [1., 0.625],
                [0.95, 1_f64.next_down()],
                [0.5, 1.],
                [0., 1.],
                [0., 0.5],
            ];
            if reverse {
                for p in &mut rim {
                    p[0] = 1. - p[0];
                }
                rim.reverse();
            }
            for _ in 0..rim.len() {
                rim.rotate_left(1);
                let mut s = gathered(&[rim.clone()]);
                let tip = if reverse { 1. } else { 0. };
                for (i, p) in s.uv.iter().enumerate() {
                    if p.x == tip {
                        s.pole[i] = true;
                        s.mesh[i] = Some(20);
                    }
                }
                let sections = |s: &Points| sections_of(s, [2, 3, 2]);
                let r = sections(&s).unwrap();
                assert!(aligned(&r, &s).unwrap().is_empty());
                let trim = s.uv.iter().position(|p| p.y == 0.125).unwrap();
                let original = s.uv[trim];
                s.uv[trim].x = 0.5;
                assert!(sections(&s).is_none());
                s.uv[trim] = Point2::new(original.x, 0.75);
                assert!(sections(&s).is_none());
                s.uv[trim] = original;
                assert!(sections_of(&s, [2, 2, 2]).is_none());
                let boundary = s.uv.clone();
                let mut work = Budget::new(9);
                let tris = r
                    .join(
                        &mut s,
                        &surface,
                        &mut whole(&mut work),
                        &mut Poll::new(&|| Ok(())),
                        &lost_face,
                    )
                    .unwrap();
                assert_eq!(tris.len(), 9);
                assert_eq!(work.used(), 9);
                assert_eq!(&s.uv[..boundary.len()], boundary);
                assert!(tris.iter().any(|t| t.contains(&(trim as u32))));
            }
        }
    }

    /// Returning at the first uncuttable panel would lose the larger
    /// miss on the second fan triangle. The same cell must be reported
    /// when the wire can be cut but its last cut round has been spent.
    #[test]
    fn a_stopped_section_pass_names_its_worst_triangle() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        for blocked in [false, true] {
            let mut s = gathered(&[vec![[0., 0.], [1., 0.], [1., 0.5], [1., 1.], [0., 1.]]]);
            s.pole[0] = true;
            s.pole[4] = true;
            s.mesh[4] = s.mesh[0];
            s.at[4] = s.at[0];
            s.cut_folds = blocked;
            if blocked {
                for &[i, j] in &s.segments {
                    s.unresolved
                        .push(side_key(s.at[i as usize], s.at[j as usize]));
                }
                s.unresolved.sort_unstable();
            }
            s.sections = Some(Box::new(sections_of(&s, [1, 2, 1]).unwrap()));
            let mut mesh = Mesh {
                positions: s.at.clone(),
                ..Mesh::default()
            };
            let mut work = Budget::new(2);
            let error = refine(
                &mut mesh,
                face,
                &mut s,
                &Chart::Scaled(1., 1.),
                mm(0.02),
                &|c| {
                    let sag = if c.uv.iter().any(|p| p.y == 1.) {
                        0.06
                    } else {
                        0.03
                    };
                    Err(Miss::over(Check::Chord, sag, 0.02))
                },
                &|_, _, _| false,
                None,
                false,
                1e-5,
                None,
                None,
                None,
                false,
                &mut work,
                &Stop::new(),
            )
            .unwrap_err();
            let TessError::Defect(TessDefect::Refinement { face: f, cell }) = error else {
                panic!("{error}");
            };
            assert_eq!(f, face_index(face.id()));
            assert_eq!(cell.check, Check::Chord);
            assert_eq!(cell.reading, Some((0.06, 0.02)));
            assert_eq!(cell.uv, [[0., 0.75], [1., 0.5], [1., 1.]]);
            assert_eq!(work.used(), 2);
            assert!(s.splits.is_empty() && mesh.triangles.is_empty());
        }
    }

    #[test]
    fn only_a_missing_rail_station_asks_for_a_shared_cut() {
        let mut s = gathered(&[vec![
            [0., 0.],
            [0.25, 0.],
            [1., 0.],
            [1., 1.],
            [0.75, 1.],
            [0.25_f64.next_up(), 1.],
            [0., 1.],
        ]]);
        s.pole[0] = true;
        s.pole[6] = true;
        s.mesh[6] = s.mesh[0];
        let r = sections_of(&s, [2, 1, 3]).unwrap();
        let cuts = aligned(&r, &s).unwrap();
        assert_eq!(
            cuts,
            [Split {
                ends: [1, 2],
                at: 2. / 3.
            }]
        );
        s.uv[3] = Point2::new(0.9, 0.9);
        assert!(sections_of(&s, [2, 1, 3]).is_none());
    }

    /// A crease down the round is a side of the sections where the end arc has a sample on it,
    /// put there from a rounding away; one past every sample, or on a rail, is not held.
    #[test]
    fn sections_hold_a_crease_through_a_sample_of_the_arc() {
        let mut s = gathered(&[vec![
            [0., 0.],
            [1., 0.],
            [1., 0.5_f64.next_down()],
            [1., 1.],
            [0., 1.],
        ]]);
        s.pole[0] = true;
        s.pole[4] = true;
        s.mesh[4] = s.mesh[0];
        let mut r = sections_of(&s, [1, 2, 1]).unwrap();
        for v in [0.25, 0., 1.] {
            assert!(!held(&mut r, &mut s, &[(0.5, 1e-9), (v, 1e-9)]), "{v}");
            assert_eq!(s.uv[2].y, 0.5_f64.next_down());
        }
        assert!(held(&mut r, &mut s, &[]) && held(&mut r, &mut s, &[(0.5, 1e-9)]));
        assert_eq!(s.uv[2], Point2::new(1., 0.5));
    }

    /// The wire takes no second point within a zone of one it has, so a station that near on
    /// the other rail is the same one: asked for, it would never come. One past that is asked
    /// for on both rails.
    #[test]
    fn a_station_the_wire_would_not_take_is_the_one_beside_it() {
        let rim = |off: f64| {
            let mut s = gathered(&[vec![
                [0., 0.],
                [0.25, 0.],
                [1., 0.],
                [1., 1.],
                [0.25 + off, 1.],
                [0., 1.],
            ]]);
            s.pole[0] = true;
            s.pole[5] = true;
            s.mesh[5] = s.mesh[0];
            aligned(&sections_of(&s, [2, 1, 2]).unwrap(), &s)
        };
        for off in [1e-12, 1e-9, 9e-6, -9e-6] {
            assert_eq!(rim(off), Some(Vec::new()), "{off}");
        }
        for off in [1e-3, -1e-3] {
            assert_eq!(rim(off).unwrap().len(), 2, "{off}");
        }
    }

    #[test]
    fn cylinder_strip_needs_two_runs_and_distinct_mesh_points() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward)
            .unwrap()
            .into();
        let mut rim = vec![
            [0., 0.],
            [0.2, 0.],
            [0.4, 0.],
            [0.4, 1.],
            [0.1, 1.],
            [0., 1.],
        ];
        let points = |rim: &[[f64; 2]]| {
            let mut s = gathered(&[rim.to_vec()]);
            s.xy.clone_from(&s.uv);
            s
        };
        for _ in 0..rim.len() {
            rim.rotate_left(1);
            let mut s = points(&rim);
            assert_eq!(ruled_strip(&s, &surface).unwrap().len(), 4);
            s.mesh[3] = s.mesh[0];
            assert!(ruled_strip(&s, &surface).is_none());
        }
        let mut s = points(&rim);
        s.order.swap(0, 1);
        assert!(ruled_strip(&s, &surface).is_none());
        // Points on a straight end are fanned to the first corner past it.
        rim.insert(3, [0.4, 0.5]);
        for left in [None, Some([[0., 0.7], [0., 0.2]])] {
            let mut rim = rim.clone();
            rim.extend(left.into_iter().flatten());
            for _ in 0..rim.len() {
                rim.rotate_left(1);
                let s = points(&rim);
                let strip = ruled_strip(&s, &surface).unwrap();
                assert_eq!(strip.len(), rim.len() - 2);
                let area = |t: &[u32; 3]| {
                    let [a, b, c] = t.map(|i| s.xy[i as usize]);
                    ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)) / 2.
                };
                assert!(strip.iter().all(|t| area(t) > 0.));
                assert!((strip.iter().map(area).sum::<f64>() - 0.4).abs() < 1e-12);
            }
        }
        rim[3] = [0.5, 0.5];
        assert!(ruled_strip(&points(&rim), &surface).is_none());
        rim.remove(3);
        rim[4] = [0.1, -0.1];
        assert!(ruled_strip(&points(&rim), &surface).is_none());
    }

    #[test]
    fn cylinder_strip_respects_short_edges_and_stops_during_splitting() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let surface = face.surface();
        // Only the diagonal exceeds the requested edge length. In the smaller
        // patch even that diagonal is shorter than a thousandth of the chord.
        let run = |width: f64, cancel: bool, budget: &mut Budget| {
            let mut s = gathered(&[vec![[0., 0.], [width, 0.], [width, width], [0., width]]]);
            s.tol = 1.;
            for (p, &uv) in s.at.iter_mut().zip(&s.uv) {
                *p = surface.point(uv);
            }
            let spec = TessSpec::new(mm(1.), doc.resolution())
                .unwrap()
                .with_edge_length(mm(width * 1.2))
                .unwrap();
            let rules = Rules::of(surface, &spec).unwrap();
            let stop = Stop::new();
            let reads = AtomicUsize::new(0);
            let mut mesh = Mesh {
                positions: s.at.clone(),
                ..Mesh::default()
            };
            refine(
                &mut mesh,
                face,
                &mut s,
                &Chart::Scaled(1., 1.),
                mm(1.),
                &|c| {
                    // Both original triangles have been read. Cancel in the queue.
                    if cancel && reads.fetch_add(1, Ordering::Relaxed) == 2 {
                        stop.set();
                    }
                    rules.bound_at(surface, c, &|sag| sag <= rules.chord * (1.0 + SLACK))
                },
                &|c, i, j| rules.side_fails(surface, c, i, j),
                None,
                false,
                rules.zone,
                None,
                None,
                None,
                false,
                budget,
                &stop,
            )?;
            assert_eq!(mesh.triangles.len(), 4);
            for &t in &mesh.triangles {
                for [i, j] in turns(t) {
                    assert!(
                        mesh.positions[i as usize].distance(mesh.positions[j as usize])
                            <= width * 1.2
                    );
                }
            }
            Ok::<_, TessError>(())
        };
        assert_eq!(
            run(0.006, true, &mut Budget::unlimited()),
            Err(TessError::Cancelled)
        );
        let mut budget = Budget::unlimited();
        run(0.0006, false, &mut budget).unwrap();
        let used = budget.used();
        run(0.0006, false, &mut Budget::new(used)).unwrap();
        let limit = used - 1;
        assert_eq!(
            run(0.0006, false, &mut Budget::new(limit)),
            Err(TessError::Exhausted { limit })
        );
    }

    /// Two triangular trims of a unit cylinder. The boundary cannot be
    /// cut again, so an overlong chord really stops the refinement walk.
    #[test]
    fn refinement_names_the_worst_remaining_cylinder_cell() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let surface = face.surface();
        // The patch starting at `blind` has no bound, as where the surface can't be evaluated.
        let run_with = |spec: &TessSpec, spans: [f64; 2], blind: Option<f64>| {
            let rules = Rules::of(surface, spec).unwrap();
            let patch = |v, span| vec![[0., v], [rules.u.parameter(span), v], [0., v + 1.]];
            let mut s = gathered(&[patch(0., spans[0]), patch(2., spans[1])]);
            s.cut_folds = false;
            s.tol = rules.chord;
            for (p, &uv) in s.at.iter_mut().zip(&s.uv) {
                *p = surface.point(uv);
            }
            let mut mesh = Mesh {
                positions: s.at.clone(),
                ..Mesh::default()
            };
            refine(
                &mut mesh,
                face,
                &mut s,
                &Chart::Scaled(1., 1.),
                spec.chord(),
                &|c| {
                    if blind.is_some_and(|v| c.uv.iter().any(|p| p.y == v)) {
                        return Err(Miss::new(Check::Unresolved));
                    }
                    rules.bound_at(surface, c, &|sag| sag <= rules.chord * (1.0 + SLACK))
                },
                &|c, i, j| rules.side_fails(surface, c, i, j),
                None,
                false,
                rules.zone,
                None,
                None,
                None,
                false,
                &mut Budget::unlimited(),
                &Stop::new(),
            )?;
            Ok::<_, TessError>(mesh.triangles.len())
        };
        let run = |spec: &TessSpec, spans| run_with(spec, spans, None);
        let spec = |chord| TessSpec::new(mm(chord), doc.resolution()).unwrap();
        let miss = |spec: &TessSpec, spans, v: f64, check, bound: f64, limit, unit: &str| {
            let err = run(spec, spans).unwrap_err();
            assert_eq!(err, run(spec, spans).unwrap_err());
            let TessError::Defect(TessDefect::Refinement { face: f, cell }) = err else {
                panic!("{err}");
            };
            assert_eq!(f, face_index(face.id()));
            assert_eq!(cell.check, check);
            let (got, allowed) = cell.reading.unwrap();
            assert_eq!(allowed, limit);
            assert!((got - bound).abs() < 1e-12, "{err}");
            assert!(
                err.to_string()
                    .contains(&format!("{limit} {unit} by {} {unit}", got - limit))
            );
            assert!(cell.uv.contains(&[0., v]) && cell.uv.contains(&[0., v + 1.]));
        };
        // At radius 1 a chord of angular span a sags 1 - cos(a/2).
        let sag = 1.0 - cos(0.25);
        miss(
            &spec(0.005),
            [0.25, 0.5],
            2.,
            Check::Chord,
            sag,
            0.005,
            "mm",
        );
        miss(
            &spec(0.005),
            [0.5, 0.25],
            0.,
            Check::Chord,
            sag,
            0.005,
            "mm",
        );
        miss(&spec(0.005), [0.5, 0.5], 0., Check::Chord, sag, 0.005, "mm");
        miss(
            &spec(0.04).with_angle(0.2).unwrap(),
            [0.25, 0.5],
            2.,
            Check::Turn,
            0.5,
            0.2,
            "rad",
        );
        let diagonal = sqrt(1.0 + 4.0 * sin(0.25) * sin(0.25));
        miss(
            &spec(0.04).with_edge_length(mm(1.01)).unwrap(),
            [0.25, 0.5],
            2.,
            Check::Edge,
            diagonal,
            1.01,
            "mm",
        );
        // The larger raw number is the second trim's turn. The first
        // misses its chord by a larger factor, so it must be reported.
        miss(
            &spec(0.002).with_angle(0.3).unwrap(),
            [0.25, 0.5],
            0.,
            Check::Chord,
            1.0 - cos(0.125),
            0.002,
            "mm",
        );
        assert_eq!(
            run(&spec(0.04).with_angle(0.6).unwrap(), [0.25, 0.5]),
            Ok(2)
        );
        // No number of points mends the patch without a bound: it is named, though the other
        // misses its chord by six times, and even where the other passes.
        for chord in [0.005, 0.04] {
            for (blind, spans) in [(0., [0.25, 0.5]), (2., [0.5, 0.25])] {
                let err = run_with(&spec(chord), spans, Some(blind)).unwrap_err();
                let TessError::Defect(TessDefect::Refinement { cell, .. }) = err else {
                    panic!("{err}");
                };
                assert_eq!((cell.check, cell.reading), (Check::Unresolved, None));
                assert!(cell.uv.contains(&[0., blind]), "{err}");
            }
        }
    }

    /// The same rim samples on a unit cylinder at each chord, one run
    /// rising with the turn. At the middle setting only some rungs fail.
    #[test]
    fn cylinder_strip_splits_the_rungs_that_miss_the_chord() {
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(1.), mm(5.), &doc)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let surface = face.surface();
        let mut rim: Vec<_> = (0..=8).map(|i| [f64::from(i) * 0.2, 0.]).collect();
        rim.extend((0..=8).rev().map(|i| {
            let u = f64::from(i) * 0.2;
            [u, 4. + sin(u)]
        }));
        for (chord, sampled) in [
            (0.01, true),
            (0.005, true),
            (0.004, true),
            (0.01, false),
            (0.004, false),
        ] {
            let mut s = gathered(std::slice::from_ref(&rim));
            s.tol = chord;
            s.cut_folds = true;
            s.xy.clone_from(&s.uv);
            for (p, &uv) in s.at.iter_mut().zip(&s.uv) {
                *p = surface.point(uv);
            }
            let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
            let rules = Rules::of(surface, &spec).unwrap();
            let sides = crate::sampled::Sides::default();
            let folded = OnceLock::new();
            let bound = |c: &Corners| match rules
                .bound_at(surface, c, &|sag| sag <= rules.chord * (1.0 + SLACK))
            {
                Err(_) if sampled => sampled_bound(&rules, surface, c, &sides, &folded, &|sag| {
                    sag <= rules.chord * (1.0 + SLACK)
                }),
                h => h,
            };
            let reader = Reader {
                bound: &|c| bound(c).ok(),
                side: &|c, i, j| !sampled && rules.side_fails(surface, c, i, j),
                rims: sampled,
                zone: rules.zone,
                size: 0.,
                surface,
                stored: None,
            };
            let strip = ruled_strip(&s, surface).unwrap();
            let misses = strip
                .iter()
                .filter(|&&t| matches!(reader.read(&s, t, &mut None), Some(Read::Fails)))
                .count();
            let mut mesh = Mesh {
                positions: s.at.clone(),
                ..Mesh::default()
            };
            let cap = Capping {
                most: 1000,
                measure: &|_| None,
            };
            refine(
                &mut mesh,
                face,
                &mut s,
                &Chart::Scaled(1., 1.),
                mm(chord),
                &bound,
                reader.side,
                None,
                sampled,
                rules.zone,
                None,
                Some(&|_, _| panic!("a strip never lays the lattice")),
                sampled.then_some(&cap),
                false,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            if sampled {
                assert!(s.over.is_some_and(|o| !o.capped && o.sag <= chord));
                assert!(s.awaiting.is_empty());
            } else if chord == 0.004 {
                // In the proved mesh a rim segment that misses by itself
                // asks for a shared edge cut, never a lattice.
                assert!(!s.splits.is_empty());
                assert_eq!(s.awaiting, [face.id()]);
                assert_eq!(mesh.triangles, strip);
                continue;
            }
            assert_eq!(&mesh.positions[..rim.len()], &s.at[..rim.len()]);
            if chord == 0.01 {
                assert_eq!(misses, 0);
                assert_eq!(mesh.triangles, strip);
            } else {
                assert!(misses > 0);
                if chord == 0.005 {
                    assert!(misses < strip.len());
                }
                assert!(mesh.triangles.len() > strip.len());
            }
        }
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
        s.weld(None).unwrap();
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

    /// Row PF6325: one loop passing a vertex twice on the same side of the seam (the lower
    /// cylinder of two with tangent walls: down its seam to the tangent point, round the round's
    /// foot and back to it, on down the seam), the second reading off another pcurve and a few
    /// units of roundoff off the first. Read apart, the foot's last side crosses the seam's next
    /// one; welded, the triangles follow the loop through its pinch and cover the face.
    #[test]
    fn a_loop_passing_a_vertex_twice_read_apart_by_roundoff_is_one_point() {
        // The square [0, 4] x [0, 4], its left side the seam; the foot a triangle standing on
        // the seam's point (0, 2), out to (2, 1) and (2, 3).
        let pinch = [0.0, 2.0];
        let again = [5.551_115_123_125_783e-16, 2.0 - 4.0 * f64::EPSILON];
        let lp = vec![
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [0.0, 4.0],
            again,
            [2.0, 3.0],
            [2.0, 1.0],
            pinch,
        ];
        let mut s = gathered(&[lp]);
        // both readings are the one vertex
        s.mesh[4] = s.mesh[7];
        assert_eq!(
            triangulate(&s.uv, &s.segments, &mut Budget::unlimited()),
            Err(CdtError::Crossing)
        );
        s.weld(Some(turn_of(8.0))).unwrap();
        assert_eq!(s.uv.len(), 7);
        let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
        let (ok, area) = closed(&s, &tris);
        assert!(ok, "the triangles follow the loop through its pinch");
        // the square less the foot (base 2 on x = 2, apex on the seam)
        assert!((area - 14.0).abs() < 1e-12, "area {area}");
    }

    /// The evidence of a cylinder whose turn is `turn` long, at the default resolution.
    fn turn_of(turn: f64) -> Near<'static> {
        let r = Length::from_mm(turn / TAU);
        let c = Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap();
        let Some(Near::Cylinder { turn, zone }) = Near::of(&c.into(), 1e-6) else {
            unreachable!()
        };
        Near::Cylinder { turn, zone }
    }

    /// Row PF6060: the wall of the lower of two cylinders with tangent walls as a net, one turn
    /// of radius 1 and 6 long, its loop leaving its seam at the tangent point `(0, 3)`, round the
    /// round's foot by `(pi, 3)` and back, the two readings of that vertex those the blend's
    /// pcurves gave. Read apart the loop crossed itself, and the face was not drawn. They are one
    /// place on the net whether it states its period or not; on a net so long that the rounding
    /// between them passes the resolution they stay two.
    #[test]
    fn a_nets_loop_passing_a_vertex_twice_read_apart_by_roundoff_is_one_point() {
        let rod = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, TAU, 6.0).unwrap();
        let open = rod.to_nurbs(&over).unwrap();
        let round = open.clone().with_period(ParamAxis::U).unwrap();
        let long = NurbsSurface::new(
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, TAU, TAU]).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 6.0, 6.0]).unwrap(),
            scx_nurbs_surface::Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 1e12, 0.0],
                    [1e12, 0.0, 0.0],
                    [1e12, 1e12, 0.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let first = [0.0, 3.000_000_000_000_001];
        let again = [3.400_601_480_751_27e-16, 3.000_000_000_000_000_4];
        let lp = vec![
            [0.0, 0.0],
            [TAU, 0.0],
            [TAU, 3.0],
            [TAU, 6.0],
            [0.0, 6.0],
            again,
            [FRAC_PI_2, 4.1],
            [PI, 3.0],
            [FRAC_PI_2, 1.9],
            first,
        ];
        let gather = || {
            let mut s = gathered(std::slice::from_ref(&lp));
            // the one vertex, and the seam's other side of it
            s.mesh[5] = s.mesh[9];
            s.mesh[2] = s.mesh[9];
            s
        };
        let s = gather();
        assert_eq!(
            triangulate(&s.uv, &s.segments, &mut Budget::unlimited()),
            Err(CdtError::Crossing)
        );
        for net in [open, round] {
            let net = Surface::from(net);
            let mut s = gather();
            s.weld(Near::of(&net, 1e-6)).unwrap();
            assert_eq!(s.uv.len(), 9, "the seam's two sides stay two");
            let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
            let (ok, area) = closed(&s, &tris);
            assert!(ok, "the triangles follow the loop through its pinch");
            // the turn less the foot, a rhombus of diagonals pi and 2.2
            assert!((area - (6.0 * TAU - 1.1 * PI)).abs() < 1e-12, "area {area}");
        }
        let mut s = gather();
        s.weld(Near::of(&long.into(), 1e-6)).unwrap();
        assert_eq!(s.uv.len(), 10);
    }

    /// Two readings of one vertex a resolution apart (1e-9 of a 4-wide boundary, far past the
    /// pcurves' rounding) are two places, as a seam's two uses are: not welded.
    #[test]
    fn readings_of_one_vertex_apart_past_roundoff_stay_apart() {
        let mut s = gathered(&[vec![
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [1e-9, 2e-9],
            [0.0, 4.0],
        ]]);
        s.mesh[3] = s.mesh[0];
        let before = (s.uv.clone(), s.segments.clone());
        s.weld(Some(turn_of(8.0))).unwrap();
        assert_eq!((s.uv.clone(), s.segments.clone()), before);
    }

    /// A closed wall's one loop over `[a, a + 1] x [0, 1]`, a turn of `u` wide: the lower rim
    /// up, the upper one back, the cut's two sides one mesh index at each rim.
    fn wall(a: f64) -> Points {
        let u = [0.0, 0.25, 0.5, 0.75, 1.0].map(|x| a + x);
        let up = u.iter().map(|&x| [x, 0.0]);
        let back = u.iter().rev().map(|&x| [x, 1.0]);
        let mut s = gathered(&[up.chain(back).collect()]);
        s.mesh = [0, 1, 2, 3, 0, 4, 5, 6, 7, 4].map(Some).to_vec();
        s
    }

    /// A seam's two sides stay apart wherever the chart starts: at `2^48` every station is
    /// exact, but 32 units of roundoff of `u` itself are longer than the turn. A closed net
    /// that reports no period gives no evidence of a turn: the box between the cut's sides holds
    /// all of it, no one place. A cylinder's bound is of its turn, not of where its readings lie.
    #[test]
    fn a_seam_translated_far_along_its_chart_keeps_both_sides() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        for a in [0.0, 281_474_976_710_656.0] {
            let ku = [
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ];
            let ku = KnotVector::new(2, ku.iter().map(|k| a + k).collect()).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let round = [
                [1.0, 0.0],
                [1.0, 1.0],
                [0.0, 1.0],
                [-1.0, 1.0],
                [-1.0, 0.0],
                [-1.0, -1.0],
                [0.0, -1.0],
                [1.0, -1.0],
                [1.0, 0.0],
            ];
            let net = round.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
            let net = Net::new(9, 2, net.collect()).unwrap();
            let w = (0..18).map(|i| {
                if i / 2 % 2 == 0 {
                    1.0
                } else {
                    core::f64::consts::FRAC_1_SQRT_2
                }
            });
            let w = Net::new(9, 2, w.collect()).unwrap();
            let closed_net: Surface = NurbsSurface::new(ku, kv, net, Some(w)).unwrap().into();
            for near in [Near::of(&closed_net, 1e-6), Some(turn_of(1.0))] {
                let mut s = wall(a);
                let before = (s.uv.clone(), s.segments.clone());
                s.weld(near).unwrap();
                assert_eq!((s.uv.clone(), s.segments.clone()), before);
                let twice: f64 = s
                    .segments
                    .iter()
                    .map(|&[i, j]| (s.uv[i as usize], s.uv[j as usize]))
                    .map(|(p, q)| (p.x - a) * q.y - (q.x - a) * p.y)
                    .sum();
                assert_eq!(twice, 2.0);
            }
            assert!(matches!(
                Near::of(&closed_net, 1e-6),
                Some(Near::Net { .. })
            ));
        }
    }

    /// Readings of one index `0`, `24 eps` and `48 eps` along a turn 1 long: the second is the
    /// first's place, the third is `48 eps` off the reading kept, past the `32 eps` allowed, and
    /// stays, though it is near the second. The order they are gathered in does not matter.
    #[test]
    fn a_chain_of_near_readings_joins_only_the_one_kept() {
        let e = f64::EPSILON;
        for [x, y, z] in [[0.0, 24.0, 48.0], [48.0, 24.0, 0.0], [24.0, 0.0, 48.0]] {
            let mut s = gathered(&[vec![
                [x * e, 0.5],
                [0.5, 0.0],
                [y * e, 0.5],
                [0.5, 0.5],
                [z * e, 0.5],
                [0.5, 1.0],
            ]]);
            s.mesh[2] = s.mesh[0];
            s.mesh[4] = s.mesh[0];
            s.weld(Some(turn_of(1.0))).unwrap();
            let mut left: Vec<f64> = s.uv.iter().map(|q| q.x / e).filter(|x| *x < 99.0).collect();
            left.sort_by(f64::total_cmp);
            assert_eq!(left, [0.0, 48.0]);
        }
    }

    /// Two readings of a pole at one place of its line are one point, near ones two, whatever
    /// evidence the surface gives.
    #[test]
    fn a_poles_equal_readings_join_and_its_near_ones_do_not() {
        for near in [None, Some(turn_of(1.0))] {
            let mut s = gathered(&[vec![
                [0.25, 0.0],
                [1.0, 0.0],
                [0.25, 0.0],
                [1.0, 1.0],
                [0.25 + 4.0 * f64::EPSILON, 0.0],
                [0.0, 1.0],
            ]]);
            s.mesh[4] = s.mesh[0];
            for k in [0, 2, 4] {
                s.pole[k] = true;
            }
            s.weld(near).unwrap();
            assert_eq!(s.uv.len(), 5);
            assert_eq!(s.order, [0, 1, 0, 2, 3, 4]);
        }
    }

    /// No scale that is not finite, or whose rounding passes the resolution, joins readings
    /// that differ; a side whose two ends are one index is not joined away.
    #[test]
    fn near_readings_join_only_on_a_scale_the_resolution_holds() {
        let wide = Cylinder::new(Frame::WORLD, Length::from_mm(1e9), Sense::Forward).unwrap();
        assert!(Near::of(&wide.into(), 1e-6).is_none());
        let unit = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        for zone in [f64::NAN, f64::INFINITY, 0.0] {
            assert!(Near::of(&unit.into(), zone).is_none());
        }
        let near = turn_of(1.0);
        let p = Point2::new;
        assert!(near.joins(p(0.0, 1e3), p(0.0, 1e3 + 1e-12)));
        // 32 units of roundoff of 2^48 are 2 mm.
        let far = 281_474_976_710_656.0;
        assert!(!near.joins(p(0.0, far), p(0.0, far + 1.0)));
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert!(!near.joins(p(0.0, bad), p(0.0, 1.0)));
            assert!(!near.joins(p(0.0, bad), p(0.0, bad)));
            assert!(!near.joins(p(bad, 0.0), p(1.0, 0.0)));
        }
        let mut s = gathered(&[vec![
            [0.0, 0.0],
            [f64::EPSILON, 0.0],
            [0.5, 0.0],
            [0.5, 1.0],
        ]]);
        s.mesh[1] = s.mesh[0];
        s.weld(Some(near)).unwrap();
        assert_eq!(s.uv.len(), 4);
    }

    /// A vertex read very many times is held against one reading each time, not against every
    /// other: 200 000 readings, equal, near and a turn apart by turns, leave one place a turn.
    #[test]
    fn a_vertex_read_very_many_times_leaves_one_place_a_turn() {
        let n = 200_000u32;
        let mut s = Points::default();
        for k in 0..n {
            let near = f64::from(k % 5) * f64::EPSILON;
            let q = Point2::new(f64::from(k % 2) + near, 0.5);
            s.push(q, Point3::new(0.0, 0.0, 0.0), Some(0), false);
        }
        s.weld(Some(turn_of(1.0))).unwrap();
        assert_eq!(s.uv.len(), 2);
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
        s.weld(None).unwrap();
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
        s.weld(Some(turn_of(1.0))).unwrap();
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
        beside(&mut s, [Some(10.0), None]);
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
        beside(&mut s, [Some(10.0), None]);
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
        beside(&mut s, [Some(10.0), None]);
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

    fn beside(s: &mut Points, periods: [Option<f64>; 2]) {
        s.holes_beside_outer(periods, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
    }

    /// The helical strip of `a_hole_below_a_strip_wider_than_a_period_stays_inside_it`, over
    /// four periods of 10 and 19 tall; `turned` swaps `u` and `v`.
    fn coil(turned: bool) -> Vec<Point2> {
        [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [40.0, 16.0],
            [40.0, 19.0],
            [0.0, 3.0],
        ]
        .map(|[a, b]| if turned { [b, a] } else { [a, b] })
        .map(|[u, v]| Point2::new(u, v))
        .to_vec()
    }

    /// [`coil`] as the outer loop, with the contacts `at`.
    fn coil_with(at: &[Point2], turned: bool) -> Points {
        let mut s = gathered(&[coil(turned).iter().map(|q| [q.x, q.y]).collect()]);
        for (k, &q) in at.iter().enumerate() {
            s.point_loops.push(s.uv.len() as u32);
            s.push(q, Point3::ORIGIN, Some(99 + k as u32), false);
        }
        s
    }

    /// The two shifts are one choice: the strip is wider than its period of 10 and
    /// narrower than the other's of 100, so its long way is read at the point brought home
    /// along the other. The point 22 along and 1 up is inside two periods back; written 101
    /// up it stayed at 22, outside. Every copy of a point goes to the one inside, and a point
    /// inside already stays.
    #[test]
    fn a_contact_off_by_periods_of_both_directions_goes_inside() {
        for turned in [false, true] {
            let point = |a: f64, b: f64| {
                if turned {
                    Point2::new(b, a)
                } else {
                    Point2::new(a, b)
                }
            };
            let ways = |a, b| if turned { [b, a] } else { [a, b] };
            // One point on the low band, one on the strip two and a half turns on.
            for (a, b) in [(2.0, 1.0), (25.0, 11.0)] {
                for (i, j) in (-3..=3).flat_map(|i| (-2..=2).map(move |j| (i, j))) {
                    let at = point(a + 10.0 * f64::from(i), b + 100.0 * f64::from(j));
                    let mut s = coil_with(&[at], turned);
                    beside(&mut s, ways(Some(10.0), Some(100.0)));
                    assert_eq!(s.uv[6], point(a, b), "{i} {j} {turned}");
                }
            }
            // A hole takes the same pair.
            let hole = [(2.0, 1.0), (2.0, 2.5), (3.0, 2.5), (3.0, 1.0)];
            let off = hole.map(|(a, b)| point(a + 20.0, b + 100.0));
            let outer = coil(turned).iter().map(|q| [q.x, q.y]).collect();
            let mut s = gathered(&[outer, off.iter().map(|q| [q.x, q.y]).collect()]);
            beside(&mut s, ways(Some(10.0), Some(100.0)));
            assert_eq!(s.uv[6..], hole.map(|(a, b)| point(a, b)), "{turned}");
        }
    }

    /// An outer loop wider than a period along both directions: only a pair of shifts tells a
    /// copy inside. The strip with a second period of 15, which it is 19 tall against.
    #[test]
    fn a_loop_wider_than_both_periods_tests_the_shifts_as_pairs() {
        let outer = coil(false);
        let inside = |q: Point2| polygon::contains(&outer, q);
        let mut paired = 0;
        for (a, b) in [(2.0, 1.0), (12.0, 6.0), (25.0, 11.0), (38.0, 17.0)] {
            for (i, j) in (-3..=3).flat_map(|i| (-2..=2).map(move |j| (i, j))) {
                let at = Point2::new(a + 10.0 * f64::from(i), b + 15.0 * f64::from(j));
                let mut s = coil_with(&[at], false);
                beside(&mut s, [Some(10.0), Some(15.0)]);
                let got = s.uv[6];
                assert!(inside(got), "{at:?} to {got:?}");
                assert!(!inside(at) || got == at, "{at:?} was inside: {got:?}");
                paired += usize::from(got.x != at.x && got.y != at.y);
            }
        }
        assert!(paired > 0);
    }

    /// The copy is taken off in one rounding. With `h = 2^-23` and a period of `1 + 3 h`, the
    /// contact `2147484417 + 4 h` is `h` on the copy `2^31 + 1` periods back, the middle of a
    /// face `h` wide; those periods rounded first are the contact itself, and it went to 0,
    /// outside. In a face wider than a period, a sliver at that place, too. Negative counts as well.
    #[test]
    fn a_contact_is_moved_into_a_face_narrower_than_the_rounding_of_its_periods() {
        let h = 1.0 / f64::from(1_u32 << 23);
        let (per, k) = (1.0 + 3.0 * h, f64::from(1_u32 << 31) + 1.0);
        let far = 2_147_484_417.0 + 4.0 * h;
        assert_eq!((k * per, far - k * per), (far, 0.0));
        let narrow = vec![
            [0.5 * h, 0.0],
            [1.5 * h, 0.0],
            [1.5 * h, 2.0],
            [0.5 * h, 2.0],
        ];
        // The same sliver up to v = 2, then a run on over three periods.
        let mut wide = narrow[..3].to_vec();
        wide.extend([[3.0, 2.0], [3.0, 3.0], [0.5 * h, 3.0]]);
        for outer in [narrow, wide] {
            for turned in [false, true] {
                for (sign, at) in [(1.0, h), (1.0, far), (-1.0, -h), (-1.0, -far)] {
                    let way = |a: f64, b: f64| if turned { [b, a] } else { [a, b] };
                    let ring: Vec<[f64; 2]> =
                        outer.iter().map(|q| way(sign * q[0], q[1])).collect();
                    let corners: Vec<Point2> =
                        ring.iter().map(|q| Point2::new(q[0], q[1])).collect();
                    let mut s = gathered(&[ring]);
                    let i = s.uv.len();
                    let [u, v] = way(at, 1.0);
                    s.point_loops.push(i as u32);
                    s.push(Point2::new(u, v), Point3::ORIGIN, Some(99), false);
                    beside(
                        &mut s,
                        if turned {
                            [None, Some(per)]
                        } else {
                            [Some(per), None]
                        },
                    );
                    let [u, v] = way(sign * h, 1.0);
                    assert_eq!(
                        s.uv[i],
                        Point2::new(u, v),
                        "{at} {turned} of {}",
                        outer.len()
                    );
                    assert!(polygon::contains(&corners, s.uv[i]));
                }
            }
        }
    }

    /// A band's column runs take their own contacts alone: over 1,000 runs beside each other,
    /// each reaching 0.4 of its step past its ends, 200,000 contacts on one row are taken
    /// little more than twice, not once a run.
    #[test]
    fn column_runs_share_out_a_crowded_row() {
        let n = 200_000_u32;
        let mut s = Points::default();
        for k in 0..n {
            // 77,773 is prime to the count: every place once, in no order.
            let x = f64::from((u64::from(k) * 77_773 % u64::from(n)) as u32) / f64::from(n);
            s.point_loops.push(k);
            s.push(Point2::new(x, 1.0), Point3::ORIGIN, None, false);
        }
        let band = Contacts::new(&s).band(0.0, 2.0);
        let (mut taken, w) = (0, 1e-3);
        for i in 0..1000 {
            let u0 = w * f64::from(i);
            let mut run = band.run(u0 - 0.4 * w, u0 + 1.4 * w);
            taken += run.by_height.len();
            run.row(0.5, 1.5);
            assert!(!run.clear(u0 + 0.5 * w, 0.4 * w));
        }
        assert!((n as usize..2 * n as usize).contains(&taken), "{taken}");
        assert!(Contacts::new(&s).band(1.5, 2.0).0.is_empty());
    }

    /// A loop whose place in the period its coordinates cannot tell is refused by name: at ten
    /// times 2^54 the count of periods plus one is the same double, and the walk over the
    /// copies never ended. So is an outer loop of more turns than are counted. A coordinate that is
    /// not finite is left as it is.
    #[test]
    fn a_contact_too_far_off_to_place_is_refused() {
        let far = 10.0 * (1_u64 << 54) as f64;
        let place = |q: Point2, periods, turned| {
            let mut s = coil_with(&[q], turned);
            let got = s.holes_beside_outer(periods, &mut Budget::unlimited(), &Stop::new());
            assert!(got.is_ok() || s.uv[6] == q);
            got.map(|()| s.uv[6])
        };
        for x in [far, -far] {
            for (q, turned) in [(Point2::new(x, 1.0), false), (Point2::new(1.0, x), true)] {
                for periods in [[Some(10.0), Some(100.0)], [Some(100.0), Some(10.0)]] {
                    assert_eq!(place(q, periods, turned), Err(NotPlaced::Unresolved));
                }
            }
        }
        // The strip over 4e7 turns, and over a million pairs of 40 by 190,000.
        let q = Point2::new(2.0, 1.0);
        for periods in [[Some(1e-6), None], [Some(1.0), Some(1e-4)]] {
            assert_eq!(place(q, periods, false), Err(NotPlaced::Unresolved));
        }
        let odd = Point2::new(f64::INFINITY, 1.0);
        assert_eq!(place(odd, [Some(10.0), Some(100.0)], false), Ok(odd));
        // A finite place whose count of periods is not finite is refused, not left.
        for turned in [false, true] {
            let way = |a: f64, b: f64| if turned { [b, a] } else { [a, b] };
            let sliver = [(0.0, 0.0), (5e-11, 0.0), (5e-11, 2.0), (0.0, 2.0)];
            let mut s = gathered(&[sliver.map(|(a, b)| way(a, b)).to_vec()]);
            let [u, v] = way(1e300, 1.0);
            s.point_loops.push(4);
            s.push(Point2::new(u, v), Point3::ORIGIN, Some(99), false);
            let per = if turned {
                [None, Some(1e-10)]
            } else {
                [Some(1e-10), None]
            };
            let got = s.holes_beside_outer(per, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(got, Err(NotPlaced::Unresolved));
            assert_eq!(s.uv[4], Point2::new(u, v));
        }
        let far = TessUnsupported::PeriodCopy {
            face: FaceIndex::new(7),
        };
        let named = NotPlaced::Unresolved.on(FaceIndex::new(7));
        assert_eq!(named, TessError::Unsupported(far));
        assert_eq!(named.name(), "period_copy");
    }

    /// The copies are charged and the stop is read at each: a short allowance and a set stop
    /// end the walk with every point where it was.
    #[test]
    fn placing_many_contacts_ends_with_the_budget_or_the_stop() {
        let at: Vec<Point2> = (0..1000)
            .map(|k| Point2::new(22.0 + 1e-3 * f64::from(k), 101.0))
            .collect();
        let run = |budget: &mut Budget, stop: &Stop| {
            let mut s = coil_with(&at, false);
            let got = s.holes_beside_outer([Some(10.0), Some(100.0)], budget, stop);
            (got, s.uv[6..].to_vec())
        };
        let mut all = Budget::unlimited();
        let (got, moved) = run(&mut all, &Stop::new());
        assert_eq!(got, Ok(()));
        assert!(moved.iter().all(|q| q.x < 10.0 && q.y == 1.0));
        // Each contact tests at least the copy it takes, and at most the five that meet the strip.
        assert!((1000..=5000).contains(&all.used()), "{}", all.used());
        assert_eq!(run(&mut Budget::new(all.used()), &Stop::new()).0, Ok(()));
        let (got, left) = run(&mut Budget::new(all.used() - 1), &Stop::new());
        assert!(matches!(got, Err(NotPlaced::Exhausted(_))));
        assert_eq!(left, at);
        let stop = Stop::new();
        stop.set();
        let mut none = Budget::unlimited();
        let (got, left) = run(&mut none, &stop);
        assert!(matches!(got, Err(NotPlaced::Stopped(_))));
        assert_eq!((left, none.used()), (at.clone(), 0));
    }

    /// The contacts by row and place answer as a scan of them all does, on the ends of the box
    /// too, which is open.
    #[test]
    fn the_index_of_contacts_answers_as_the_scan() {
        let mut s = Points::default();
        for k in 0..60_u32 {
            // Sevenths and fifths in no order, several on each row, some at one place.
            let q = Point2::new(f64::from(k * 11 % 28) / 7.0, f64::from(k * 7 % 15) / 5.0);
            s.point_loops.push(s.uv.len() as u32);
            s.push(q, Point3::ORIGIN, Some(k), false);
        }
        let all: Vec<[u32; 2]> = s.point_loops.iter().map(|&i| [i, i]).collect();
        let mut contacts = Contacts::new(&s);
        let mut seen = [0, 0];
        for (hu, hv) in [(1.0 / 7.0, 0.2), (0.05, 0.1), (0.3, 0.45)] {
            for y in (-2..36).map(|j| f64::from(j) / 10.0) {
                contacts.row(y - hv, y + hv);
                for x in (-2..60).map(|i| f64::from(i) / 14.0) {
                    let want = clear_of(&s.uv, &all, Point2::new(x, y), (hu, hv));
                    assert_eq!(contacts.clear(x, hu), want, "{x} {y} by {hu} {hv}");
                    seen[usize::from(want)] += 1;
                }
            }
        }
        assert!(seen.into_iter().all(|n| n > 500), "{seen:?}");
    }

    /// A crowded row: 200,000 contacts on one height, asked for at 200,000 places that miss
    /// them all. A scan of the row at each would read 4e10 of them, minutes of work.
    #[test]
    fn a_crowded_row_is_searched_and_not_scanned() {
        let n = 200_000_u32;
        let mut s = Points::default();
        for k in 0..n {
            s.point_loops.push(k);
            s.push(Point2::new(f64::from(k), 1.0), Point3::ORIGIN, None, false);
        }
        let mut contacts = Contacts::new(&s);
        contacts.row(0.5, 1.5);
        assert!((0..n).all(|k| contacts.clear(f64::from(k) + 0.5, 0.4)));
        assert!((0..n).all(|k| !contacts.clear(f64::from(k) + 0.25, 0.4)));
        contacts.row(1.0, 1.5);
        assert!(contacts.clear(5.0, 0.4));
    }

    /// A contact, a loop of one point, is moved into the outer loop's window as a hole is, to
    /// the copy inside a loop wider than a period, and stays where it lies in the window
    /// already, on its very end too (a seam).
    #[test]
    fn a_contact_a_period_past_the_outer_loop_is_moved_inside_it() {
        let moved = |outer: &[[f64; 2]], q: [f64; 2]| {
            let mut s = gathered(&[outer.to_vec()]);
            let i = s.uv.len();
            s.push(Point2::new(q[0], q[1]), Point3::ORIGIN, Some(99), false);
            s.point_loops.push(i as u32);
            beside(&mut s, [Some(10.0), None]);
            s.uv[i]
        };
        let round = [[10.0, 0.0], [20.0, 0.0], [20.0, 4.0], [10.0, 4.0]];
        assert_eq!(moved(&round, [23.0, 1.0]), Point2::new(13.0, 1.0));
        assert_eq!(moved(&round, [3.0, 1.0]), Point2::new(13.0, 1.0));
        for x in [10.0, 12.0, 20.0] {
            assert_eq!(moved(&round, [x, 1.0]), Point2::new(x, 1.0));
        }
        let strip = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [40.0, 16.0],
            [40.0, 19.0],
            [0.0, 3.0],
        ];
        assert_eq!(moved(&strip, [22.0, 1.0]), Point2::new(2.0, 1.0));
    }

    /// The mend of folds takes a face's inner points out and lays them anew: a contact is no
    /// inner point, and is named by its new number after.
    #[test]
    fn a_contact_is_not_taken_out_with_the_inner_points() {
        let mut s = gathered(&[vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]]);
        s.push(Point2::new(1.0, 1.0), Point3::ORIGIN, None, false);
        s.push(Point2::new(2.0, 2.0), Point3::ORIGIN, Some(99), false);
        s.point_loops.push(5);
        assert_eq!(drop_inner(&mut s, &[[0, 4, 5]], &[0]), Some(true));
        assert_eq!((s.uv.len(), s.point_loops.as_slice()), (5, &[4][..]));
        assert_eq!(s.uv[4], Point2::new(2.0, 2.0));
    }

    /// The crossing of a structured grid nearest a contact gives way to it within the
    /// clearance of both its lines, and no other does.
    #[test]
    fn a_grid_gives_way_to_a_contact() {
        let taken = |x: f64, y: f64| {
            let mut s = Points::default();
            s.push(Point2::new(x, y), Point3::ORIGIN, Some(0), false);
            s.point_loops.push(0);
            let (us, vs) = ([1.0, 2.0, 3.0], [1.0, 3.0]);
            let all: Vec<Point2> = (vs.iter())
                .flat_map(|&v| us.iter().map(move |&u| Point2::new(u, v)))
                .collect();
            let mut kept = all.clone();
            clear_of_contacts(&s, [(&us, (0.0, 4.0)), (&vs, (0.0, 4.0))], &mut kept);
            all.into_iter()
                .filter(|p| !kept.contains(p))
                .collect::<Vec<_>>()
        };
        assert_eq!(taken(2.0, 1.0), [Point2::new(2.0, 1.0)]);
        assert_eq!(taken(2.3, 2.7), [Point2::new(2.0, 3.0)]);
        assert_eq!(taken(0.7, 1.3), [Point2::new(1.0, 1.0)]);
        for (x, y) in [(2.5, 1.0), (2.0, 2.0), (0.2, 1.0), (3.9, 3.9)] {
            assert!(taken(x, y).is_empty(), "{x} {y}");
        }
    }

    /// PF3880: a display lattice crowds no row between close nodes. A quarter round of a unit
    /// cylinder whose low rim lies a hair off a parameter line (its corners 1.5e-8 and 1.7e-7
    /// above its lowest node, as a rim cut by a plane tilted 2e-7 from square lies, Z Chain
    /// Lower Mount's face 99): both corners are ruling nodes, and their rows lie within 1.7e-7
    /// of the box's low edge. The lower one's gaps were both under 1.6e-7, its step in `u` 2.3e-7:
    /// over a million points along the rim, whose triangulation did not end. Held at
    /// SolidCraft's display ladder (Normal, Fine and Ultra on a body 63.1 mm across, each
    /// refined by four halvings of the chord), for the proved lattice and the display one, each
    /// triangulated.
    #[test]
    fn a_display_lattice_crowds_no_row_between_close_nodes() {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let q = FRAC_PI_4;
        let us = [-q, -0.485, -0.169, 0.169, 0.485, q];
        let low = [1.68e-7, 1.09e-7, 5.5e-8, 1.27e-8, 0.0, 1.51e-8];
        let inner = [2.72, 5.44, 8.16, 10.88];
        let mut uv: Vec<[f64; 2]> = us.iter().zip(low).map(|(&u, v)| [u, 22.76 + v]).collect();
        uv.extend(inner.iter().map(|&v| [q, 22.76 + v]));
        uv.extend(us.iter().rev().map(|&u| [u, 36.36]));
        uv.extend(inner.iter().rev().map(|&v| [-q, 22.76 + v]));
        let rim = || {
            let mut s = Points::default();
            for (i, &[u, v]) in (0u32..).zip(&uv) {
                let at = Point2::new(u, v);
                s.push(at, surface.point(at), Some(i), false);
            }
            let n = s.uv.len() as u32;
            s.segments = (0..n).map(|i| [i, (i + 1) % n]).collect();
            s
        };
        let n = uv.len();
        let (lo, hi) = (Point2::new(-q, 22.76), Point2::new(q, 36.36));
        let mut rows: Vec<f64> = vec![22.76 + low[5], 22.76 + low[0]];
        rows.extend(inner.iter().map(|v| 22.76 + v));
        assert_eq!(ruling_nodes(&rim(), lo, hi), rows);
        let size = 63.1;
        for (fraction, degrees) in [(1e-3, 20.0), (3e-4, 12.0), (1e-4, 7.0)] {
            let mut angle = degrees * PI / 180.0;
            for k in 0..=4 {
                let chord = size * fraction / f64::from(1 << k);
                let spec =
                    TessSpec::new(Length::from_mm(chord), scx_num::units::Resolution::DEFAULT)
                        .unwrap()
                        .with_angle(angle)
                        .unwrap();
                let proved = Rules::of(&surface, &spec).unwrap();
                let display = proved
                    .clone()
                    .with_most(crate::sampled::longest(size, chord));
                for rules in [proved, display] {
                    let mut s = rim();
                    let scale = scale(&rules, lo, hi).unwrap();
                    lay(&rules, &surface, (lo, hi), scale, &mut s);
                    // The rows' own points: about the face's area over a triangle's at the
                    // chord, far under the million a row at a corner laid.
                    let laid = s.uv.len() - n;
                    assert!(laid < 50_000, "chord {chord}: {laid} points laid");
                    let xy: Vec<Point2> =
                        s.uv.iter()
                            .map(|p| Point2::new(p.x * scale.0, p.y * scale.1))
                            .collect();
                    let tris = triangulate(&xy, &s.segments, &mut Budget::unlimited()).unwrap();
                    assert!(!tris.is_empty(), "chord {chord}");
                }
                angle *= core::f64::consts::FRAC_1_SQRT_2;
            }
        }
    }

    /// PF4487: a display lattice on a torus face whose tube is far narrower than the chord, its
    /// boundary not its box's four sides (SolidCraft's `issue_851` round: a tube 0.001 on a ring
    /// 21.001 at a chord of 0.67, a quarter of the ring, its ends cut slantwise), is the pin's
    /// division: no line across the tube (it sags far under the chord), so no inner point,
    /// where rows spaced by the tube's own radius laid 85 735. The proved lattice keeps its
    /// rows (it is held to its proved bound).
    #[test]
    fn division_rechecks_the_trim_box_surface_and_spacing() {
        let ball = |r| {
            Surface::from(
                scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
            )
        };
        let surface = ball(10.);
        let ask = |chord| {
            let spec =
                TessSpec::new(Length::from_mm(chord), scx_num::units::Resolution::DEFAULT).unwrap();
            Rules::of(&surface, &spec).unwrap().with_most(2.)
        };
        let lo = Point2::new(0.1, 0.2);
        let hi = Point2::new(0.9, 0.8);
        let build = |surface: &Surface,
                     rules: &Rules,
                     hi: Point2,
                     notch: bool,
                     old: Option<Arc<Checks>>| {
            let mut s = Points::default();
            s.interior.allowance = 8192;
            s.interior.previous = old;
            let mut border = vec![lo, Point2::new(hi.x, lo.y), hi];
            if notch {
                border.extend([
                    Point2::new(0.6, hi.y),
                    Point2::new(0.6, 0.5),
                    Point2::new(0.4, 0.5),
                    Point2::new(0.4, hi.y),
                ]);
            }
            border.push(Point2::new(lo.x, hi.y));
            for (i, p) in (0u32..).zip(border) {
                s.push(p, surface.point(p), Some(i), false);
            }
            let n = s.uv.len() as u32;
            s.segments = (0..n).map(|i| [i, (i + 1) % n]).collect();
            division_grid(rules, surface, lo, hi, &mut s);
            Checks::prepare(&mut s, surface, n as usize, TriangleBounds::analytic(rules));
            (s.uv, s.at, s.interior.checks.unwrap())
        };
        let rules = ask(0.025);
        let (original, _, prior) = build(&surface, &rules, hi, false, None);
        let first = prior.division(&surface).unwrap();
        for (next, spec, upper, reuse) in [
            (&surface, rules.clone(), hi, true),
            (&surface, ask(0.01), hi, false),
            (&surface, rules.clone(), Point2::new(0.91, hi.y), false),
            (&ball(11.), rules.clone(), hi, false),
        ] {
            let (uv, at, kept) = build(next, &spec, upper, true, Some(prior.clone()));
            let (plain, points, _) = build(next, &spec, upper, true, None);
            assert_eq!(uv, plain);
            assert_eq!(at, points);
            assert_eq!(Arc::ptr_eq(first, kept.division(next).unwrap()), reuse);
            if reuse {
                assert!(uv.len() < original.len());
            }
        }
        let mut angle = rules;
        angle.angle = Some(0.4);
        let (_, _, held) = build(&surface, &angle, hi, true, Some(prior.clone()));
        assert!(held.division(&surface).is_none());
    }

    #[test]
    fn a_thin_tubes_display_lattice_is_the_pins_division() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let surface: Surface = scx_surface::Torus::new(
            frame,
            Length::from_mm(21.001),
            Length::from_mm(0.001),
            Sense::Reversed,
        )
        .unwrap()
        .into();
        let chord = 0.672_889_402_866_443_6;
        let spec =
            TessSpec::new(Length::from_mm(chord), scx_num::units::Resolution::DEFAULT).unwrap();
        let proved = Rules::of(&surface, &spec).unwrap();
        let (u, Kind::Round { v, .. }) = (proved.u, proved.kind) else {
            panic!("a torus is round");
        };
        // A quarter of the ring and a quarter of the tube, its ends slanted: a pentagon.
        let at = |phi: f64, psi: f64| Point2::new(u.parameter(phi), v.parameter(psi));
        let uv = [
            at(0.0, PI),
            at(FRAC_PI_2, PI),
            at(FRAC_PI_2 - 0.01, 1.25 * PI),
            at(FRAC_PI_2, 1.5 * PI),
            at(0.02, 1.5 * PI),
        ];
        let rim = || {
            let mut s = Points::default();
            for (i, &p) in (0u32..).zip(&uv) {
                s.push(p, surface.point(p), Some(i), false);
            }
            let n = s.uv.len() as u32;
            s.segments = (0..n).map(|i| [i, (i + 1) % n]).collect();
            s
        };
        let least = |f: fn(&Point2) -> f64| uv.iter().map(f).fold(f64::INFINITY, f64::min);
        let most = |f: fn(&Point2) -> f64| uv.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
        let lo = Point2::new(least(|p| p.x), least(|p| p.y));
        let hi = Point2::new(most(|p| p.x), most(|p| p.y));
        let display = proved
            .clone()
            .with_most(crate::sampled::longest(68.0, chord));
        let mut s = rim();
        let scale = scale(&display, lo, hi).unwrap();
        lay(&display, &surface, (lo, hi), scale, &mut s);
        assert_eq!(s.uv.len(), uv.len(), "the display lattice laid points");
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

    /// [`apart_sag`] holds every triangle of a torus with a narrow hole, wherever its corners
    /// lie and whatever its shape, and holds a side alone; a horn torus's too.
    #[test]
    fn the_sag_bounded_apart_holds_a_torus_with_a_narrow_hole() {
        let tube = 1.7;
        let mut state = 11_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        for hole in [0.0, 0.002, 0.09, 1.1] {
            let [big, small] = [tube + hole, tube].map(Length::from_mm);
            let surface: Surface = if hole == 0.0 {
                scx_surface::Torus::horn(Frame::WORLD, small, Sense::Forward)
            } else {
                scx_surface::Torus::new(Frame::WORLD, big, small, Sense::Forward)
            }
            .unwrap()
            .into();
            let spec =
                TessSpec::new(Length::from_mm(0.1), scx_num::units::Resolution::DEFAULT).unwrap();
            let rules = Rules::of(&surface, &spec).unwrap();
            let Kind::Round { v, .. } = rules.kind else {
                panic!("a torus is round");
            };
            let off = |p: Point3| {
                let w = sqrt(p.x * p.x + p.y * p.y) - (tube + hole);
                (sqrt(w * w + p.z * p.z) - tube).abs()
            };
            let mut held = 0;
            for _ in 0..4000 {
                // From long along the tube to long round the axis; half of them at the hole.
                let (wide, tall) = (2.5 * next(), 1.2 * next());
                let about = if next() < 0.5 { PI } else { TAU * next() };
                let phi = 0.5 + 2.0 * next();
                let uv = [(); 3].map(|()| {
                    let psi = (about + tall * (next() - 0.5)).clamp(0.0, TAU - 1e-9);
                    Point2::new(
                        rules.u.parameter(phi + wide * (next() - 0.5)),
                        v.parameter(psi),
                    )
                });
                let at = uv.map(|q| surface.point(q));
                let [a, b, c] = at;
                let sides = [b - a, c - b, a - c].map(Vec3::length_squared);
                let area2 = (b - a).cross(c - a).length_squared();
                let r2 = enclosing_squared(sides, area2);
                if let Some(bound) = apart_sag(&rules, uv.into_iter().zip([false; 3]), r2) {
                    held += 1;
                    for i in 0..=8 {
                        for j in 0..=(8 - i) {
                            let (s, t) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                            let d = off(a + (b - a) * s + (c - a) * t);
                            assert!(d <= bound + 1e-12, "{hole} {uv:?}: {d} past {bound}");
                        }
                    }
                }
                let [ua, ub, _] = uv;
                let ends = [(ua, false), (ub, false)];
                if let Some(bound) = apart_sag(&rules, ends.into_iter(), sides[0] / 4.0) {
                    for i in 0..=16 {
                        let d = off(a + (b - a) * (f64::from(i) / 16.0));
                        assert!(d <= bound + 1e-12, "{hole} {ends:?}: {d} past {bound}");
                    }
                }
            }
            assert!(held > 3000, "{hole}: {held}");
        }
    }

    /// A triangle whose corners are edge points off the surface is bounded through the
    /// surface's points there: the mesh's lie closer together here, and the third within the
    /// circle on the long side, so their circle and the gap state less than the side's own
    /// middle is off.
    #[test]
    fn corners_off_the_surface_are_bounded_through_its_points() {
        const OFF: f64 = 8e-6;
        let mm = Length::from_mm;
        let ring = scx_surface::Torus::new(Frame::WORLD, mm(1.2), mm(1.0), Sense::Forward);
        let surface: Surface = ring.unwrap().into();
        let zone = scx_num::units::Resolution::DEFAULT;
        let rules = Rules::of(&surface, &TessSpec::new(mm(0.2), zone).unwrap()).unwrap();
        let Kind::Round { v, .. } = rules.kind else {
            panic!("a torus is round");
        };
        let mut s = Points::default();
        for (k, (phi, psi, off)) in [
            (0.0, -PI / 6.0, OFF),
            (4e-4, 0.0, 0.0),
            (0.0, PI / 6.0, OFF),
        ]
        .into_iter()
        .enumerate()
        {
            let uv = Point2::new(rules.u.parameter(phi), v.parameter(psi));
            let ring = 1.2 + (1.0 - off) * cos(psi);
            let at = Point3::new(ring * cos(phi), ring * sin(phi), (1.0 - off) * sin(psi));
            assert!((at.distance(surface.point(uv)) - off).abs() < 1e-14);
            s.push(uv, at, Some(k as u32), false);
        }
        let reader = Reader {
            bound: &|c| rules.bound(&surface, c),
            side: &|_, _, _| false,
            rims: false,
            zone: rules.zone,
            size: 0.0,
            surface: &surface,
            stored: None,
        };
        let Some(Read::Holds(held)) = reader.read(&s, [0, 1, 2], &mut None) else {
            panic!("not held");
        };
        // The long side's middle: `(1 - OFF) cos(pi / 6)` from the tube's centre.
        let middle = s.at[0].midpoint(s.at[2]);
        let off = 1.0 - (middle.x - 1.2);
        assert!((off - (1.0 - (1.0 - OFF) * cos(PI / 6.0))).abs() < 1e-14);
        assert!(held.sag >= off, "{} stated, {off} off", held.sag);
        // No looser than its parts: the surface's circle, the turn round the axis, the gap.
        let turn = 4.4 * sin(1e-4) * sin(1e-4);
        assert!(held.sag <= 1.0 - cos(PI / 6.0) + turn + OFF + 1e-12);

        // Where the surface has no point at a corner nothing is stated, a triangle within the
        // resolution's zone included.
        let reader = Reader {
            zone: 10.0,
            ..reader
        };
        assert!(matches!(
            reader.read(&s, [0, 1, 2], &mut None),
            Some(Read::Holds(_))
        ));
        s.uv[0].x = f64::NAN;
        assert!(matches!(
            reader.read(&s, [0, 1, 2], &mut None),
            Some(Read::Fails)
        ));
    }
}

/// A failed applicability test leaves the general triangulator available.
/// A failed charge ends the request. Never switch triangulations on an
/// insufficient budget, even if the other triangulation would be cheaper.
fn display_panel(s: &Points, budget: &mut Budget) -> Result<Option<Vec<[u32; 3]>>, TessError> {
    let mut work = Budget::new(budget.remaining());
    let mut choice = ladder(s, &mut work);
    if choice.is_none() && work.used() <= work.limit() {
        choice = tiled_core(s, &mut work);
    }
    budget.charge(work.used())?;
    Ok(choice)
}

/// A complete interior rectangle of grid points, separated from every
/// existing trim. The perimeter is a hole in the temporary CDT of the
/// fringe only. The original constraint list used for all subsequent
/// geometric checks and refinement stays unchanged.
fn tiled_core(s: &Points, budget: &mut Budget) -> Option<Vec<[u32; 3]>> {
    if s.xy.len() < 512
        || !s.creases.is_empty()
        || !s.fans.is_empty()
        || !s.apart.is_empty()
        || !s.point_loops.is_empty()
        || !s.guides.is_empty()
        || s.rings.len() != 1
    {
        return None;
    }
    let first = 1 + *s.segments.iter().flatten().max()? as usize;
    let interior = s.xy.get(first..)?;
    if interior.len() < 256 || s.xy.iter().any(|q| !(q.x.is_finite() && q.y.is_finite())) {
        return None;
    }
    let mut rows = Vec::new();
    let mut at = first;
    for row in interior.chunk_by(|a, b| a.y == b.y) {
        let start = row.first()?;
        if row.array_windows::<2>().any(|[a, b]| a.x >= b.x)
            || at > first && s.xy.get(at - 1)?.y >= start.y
        {
            return None;
        }
        rows.push((at, row));
        at += row.len();
    }
    // Clipped rows can be much shorter at a moving trim. Leave them
    // to the fringe instead of letting one clipped row dictate the width.
    let core = rows
        .chunk_by(|(_, a), (_, b)| a.len() == b.len() && a.iter().zip(*b).all(|(p, q)| p.x == q.x))
        .filter(|chunk| chunk.len() >= 4 && chunk.first().is_some_and(|x| x.1.len() >= 4))
        .max_by_key(|chunk| chunk.first().map(|x| (chunk.len() - 2) * (x.1.len() - 2)))?;
    let reference = core.first()?.1;
    let nx = reference.len();
    let ny = core.len();
    if (nx - 2) * (ny - 2) < interior.len() / 2 {
        return None;
    }
    let left = reference.first()?.x;
    let right = reference.last()?.x;
    let bottom = reference.first()?.y;
    let top = core.last()?.1.first()?.y;
    let starts: Vec<_> = core.iter().map(|(i, _)| *i).collect();
    // The entire closed box is off every boundary and vertex. Opposite
    // limits exclude even exact tangencies. A horizontal ray from a box
    // corner must therefore have odd crossing parity.
    if s.xy
        .get(..first)?
        .iter()
        .any(|p| p.x >= left && p.x <= right && p.y >= bottom && p.y <= top)
    {
        return None;
    }
    let mut inside = false;
    for &[a, b] in &s.segments {
        let p = s.xy.get(a as usize)?;
        let q = s.xy.get(b as usize)?;
        if p.x.min(q.x) <= right
            && p.x.max(q.x) >= left
            && p.y.min(q.y) <= top
            && p.y.max(q.y) >= bottom
        {
            return None;
        }
        if (p.y > bottom) != (q.y > bottom) && p.x.min(q.x) > right {
            inside = !inside;
        }
    }
    if !inside {
        return None;
    }
    let mut map = vec![u32::MAX; s.xy.len()];
    let mut fringe = Vec::new();
    let mut old = Vec::new();
    let mut j = 0;
    for (k, &p) in s.xy.iter().enumerate() {
        while j + 1 < ny && k >= *starts.get(j + 1)? {
            j += 1;
        }
        if j > 0 && j + 1 < ny && k > *starts.get(j)? && k < *starts.get(j)? + nx - 1 {
            continue;
        }
        *map.get_mut(k)? = u32::try_from(fringe.len()).ok()?;
        fringe.push(p);
        old.push(u32::try_from(k).ok()?);
    }
    let mut sides = s.segments.clone();
    for x in 1..nx {
        for y in [0, ny - 1] {
            sides.push([
                *map.get(*starts.get(y)? + x - 1)?,
                *map.get(*starts.get(y)? + x)?,
            ]);
        }
    }
    for y in 1..ny {
        for x in [0, nx - 1] {
            sides.push([
                *map.get(*starts.get(y - 1)? + x)?,
                *map.get(*starts.get(y)? + x)?,
            ]);
        }
    }
    // Also require a regular chart in the original coordinates and
    // no orientation reversal in its constrained fringe.
    let uv = s.uv.get(*starts.first()?..*starts.first()? + nx)?;
    if uv.array_windows::<2>().any(|[a, b]| a.x >= b.x) {
        return None;
    }
    for (j, &i) in starts.iter().enumerate() {
        let row = s.uv.get(i..i + nx)?;
        let y = row.first()?.y;
        if j > 0 && s.uv.get(*starts.get(j - 1)?)?.y >= y {
            return None;
        }
        if row.iter().zip(uv).any(|(a, b)| a.x != b.x || a.y != y) {
            return None;
        }
    }
    let mut tris = Triangulation::new(&fringe, &sides, Lenient::No, budget)
        .ok()?
        .triangles()
        .ok()?;
    for t in &mut tris {
        for k in t {
            *k = *old.get(*k as usize)?;
        }
    }
    for &[a, b, c] in &tris {
        if scx_num::predicates::orient2d(
            *s.uv.get(a as usize)?,
            *s.uv.get(b as usize)?,
            *s.uv.get(c as usize)?,
        ) != std::cmp::Ordering::Greater
        {
            return None;
        }
    }
    let count = 2 * (nx - 1) * (ny - 1);
    budget.charge(u64::try_from(count).ok()?).ok()?;
    tris.reserve(count);
    for y in 1..ny {
        for x in 1..nx {
            let a = (*starts.get(y - 1)? + x - 1) as u32;
            let c = (*starts.get(y)? + x - 1) as u32;
            tris.extend([[a, a + 1, c + 1], [a, c + 1, c]]);
        }
    }
    Some(tris)
}

/// A single ring with long monotone runs on opposite sides in chart
/// coordinates. A positive triangulation in both charts preserves every
/// boundary sample. Ambiguous rings and interior contacts stay on CDT.
fn ladder(s: &Points, budget: &mut Budget) -> Option<Vec<[u32; 3]>> {
    let [(0, n)] = s.rings.as_slice() else {
        return None;
    };
    let n = *n;
    if !(32..=16384).contains(&n)
        || n > s.xy.len()
        || s.xy.len() - n > (n / 32).min(8)
        || s.uv.len() != s.xy.len()
        || s.pole.contains(&true)
        || s.order.len() != n
        || s.segments.len() != n
        || !s.guides.is_empty()
        || !s.apart.is_empty()
        || !s.creases.is_empty()
        || !s.across.is_empty()
        || !s.strips.is_empty()
        || s.shape.is_some()
        || !s.fans.is_empty()
        || !s.point_loops.is_empty()
        || s.order.iter().enumerate().any(|(i, &p)| p as usize != i)
        || s.segments
            .iter()
            .enumerate()
            .any(|(i, &[a, b])| a as usize != i || b as usize != (i + 1) % n)
    {
        return None;
    }
    if s.xy
        .iter()
        .chain(&s.uv)
        .any(|p| !p.x.is_finite() || !p.y.is_finite())
    {
        return None;
    }
    let first = ladder_along(s, n, budget, false);
    if first.is_some() || budget.used() > budget.limit() {
        return first;
    }
    ladder_along(s, n, budget, true)
}

/// Candidate generation can use either pair of coordinate directions.
/// Turning by a proper quarter turn preserves ring and endpoint order.
/// The final orientation and in-circle predicates use original points.
fn ladder_along(s: &Points, n: usize, budget: &mut Budget, across: bool) -> Option<Vec<[u32; 3]>> {
    use scx_num::predicates::{incircle, orient2d};
    let project = |p: Point2| if across { Point2::new(-p.y, p.x) } else { p };
    // The tolerant end-run detector is a candidate generator only.
    let at = |i: usize| s.xy.get(i % n).copied().map(project);
    let (a, na) = end_run(n, &at, false)?;
    let (b, nb) = end_run(n, &at, true)?;
    let l = |i: usize| (a + na - i) % n;
    let r = |i: usize| (b + i) % n;
    if na < 4 || nb < 4 || na + nb < n * 3 / 4 || na + nb >= n {
        return None;
    }
    let lower = (r(0) + n - l(0)) % n;
    let upper = (l(na) + n - r(nb)) % n;
    if lower == 0 || upper == 0 || lower + upper + na + nb != n {
        return None;
    }
    // Certify simplicity independently in XY and UV. Each end occupies
    // a separate band. The two rising runs have disjoint x projections;
    // only their first and last segments may touch an end. The strict
    // orientation test below rules out an overlap at a common vertex.
    for data in [&s.xy, &s.uv] {
        let p = |i: usize| data.get(i).copied().map(project);
        let mut x0 = f64::NEG_INFINITY;
        let mut x1 = f64::INFINITY;
        for i in 0..=na {
            x0 = x0.max(p(l(i))?.x);
            if i > 0 && p(l(i - 1))?.y >= p(l(i))?.y {
                return None;
            }
        }
        for i in 0..=nb {
            x1 = x1.min(p(r(i))?.x);
            if i > 0 && p(r(i - 1))?.y >= p(r(i))?.y {
                return None;
            }
        }
        if x0 >= x1 {
            return None;
        }
        for (start, count, base) in [(l(0), lower, true), (r(nb), upper, false)] {
            let at = |i: usize| p((start + i) % n);
            if !orient2d(p((start + n - 1) % n)?, at(0)?, at(1)?).is_gt()
                || !orient2d(at(count - 1)?, at(count)?, at(count + 1)?).is_gt()
            {
                return None;
            }
            let y = if base {
                p(l(1))?.y.min(p(r(1))?.y)
            } else {
                p(l(na - 1))?.y.max(p(r(nb - 1))?.y)
            };
            for i in 0..=count {
                let u = at(i)?;
                if (if base { u.y >= y } else { u.y <= y })
                    || (i > 0
                        && if base {
                            at(i - 1)?.x >= u.x
                        } else {
                            at(i - 1)?.x <= u.x
                        })
                    || (i > 0 && i < count && (u.x <= x0 || u.x >= x1))
                {
                    return None;
                }
            }
        }
    }
    let mut tris = Vec::with_capacity(n + 2 * (s.xy.len() - n));
    let positive = |[i, j, k]: [u32; 3]| {
        [&s.xy, &s.uv]
            .into_iter()
.all(|pts|matches!((pts.get(i as usize),pts.get(j as usize),pts.get(k as usize)),(Some(&a),Some(&b),Some(&c)) if orient2d(a,b,c).is_gt()))
    };
    let mut add = |i, j, k| {
        let t = [i as u32, j as u32, k as u32];
        if !positive(t) {
            return None;
        }
        tris.push(t);
        Some(())
    };
    for (a, m, x, y) in [
        (l(0), lower, l(1), r(1)),
        (r(nb), upper, r(nb - 1), l(na - 1)),
    ] {
        let v = |i| (a + i) % n;
        let mid = m / 2;
        for i in 0..m {
            add(v(i), v(i + 1), if i < mid { x } else { y })?;
        }
        add(v(mid), y, x)?;
    }
    let (mut i, mut j) = (1, 1);
    while i < na - 1 || j < nb - 1 {
        let (u, v) = (l(i), r(j));
        let next = if j == nb - 1 {
            true
        } else if i == na - 1 {
            false
        } else {
            let p = &s.xy;
            !incircle(*p.get(u)?, *p.get(v)?, *p.get(l(i + 1))?, *p.get(r(j + 1))?).is_gt()
        };
        if next {
            i += 1;
            add(u, v, l(i))?;
        } else {
            j += 1;
            add(u, v, r(j))?;
        }
    }
    if tris.len() != n - 2 {
        return None;
    }
    for k in n..s.xy.len() {
        let k = k as u32;
        let h = tris.iter().position(|&[a, b, c]| {
            positive([a, b, k]) && positive([b, c, k]) && positive([c, a, k])
        })?;
        let [a, b, c] = *tris.get(h)?;
        *tris.get_mut(h)? = [a, b, k];
        tris.extend([[b, c, k], [c, a, k]]);
    }
    // Restore the constrained Delaunay property exactly, including
    // the small fans at the ends. A tie may choose either diagonal.
    // The local work list has a linear cutoff; expensive cases retain
    // the normal CDT path.
    let mut sides = Sides::with_capacity_and_hasher(
        tris.len().saturating_mul(2),
        BuildHasherDefault::default(),
    );
    let mut pending = Vec::with_capacity(tris.len());
    for (i, t) in tris.iter().enumerate() {
        let i = u32::try_from(i).ok()?;
        for [a, b] in turns(*t) {
            let edge = side_of(a, b);
            let row = sides.entry(edge).or_default();
            if !row.is_empty() {
                pending.push(edge);
            }
            row.push(i);
        }
    }
    let mut cost = 0;
    while let Some(edge) = pending.pop() {
        cost += 1;
        if cost > 4 * tris.len() {
            return None;
        }
        let Some(row) = sides.get(&edge) else {
            continue;
        };
        let [a, b] = **row else {
            continue;
        };
        let ta = *tris.get(a as usize)?;
        let tb = *tris.get(b as usize)?;
        let i = ta.iter().position(|&x| x != edge.0 && x != edge.1)?;
        let (u, v, k) = (*ta.get((i + 1) % 3)?, *ta.get((i + 2) % 3)?, *ta.get(i)?);
        let m = *tb.iter().find(|&&x| x != u && x != v)?;
        let (p, q, r, t) = (
            *s.xy.get(u as usize)?,
            *s.xy.get(v as usize)?,
            *s.xy.get(k as usize)?,
            *s.xy.get(m as usize)?,
        );
        if incircle(p, q, r, t).is_gt() {
            let pair = [[k, u, m], [m, v, k]];
            if !pair.into_iter().all(positive) {
                return None;
            }
            let flip = Flip {
                across: b,
                tris: pair,
                old: edge,
                new: side_of(k, m),
                taken: side_of(u, m),
                given: side_of(v, k),
            };
            if sides.contains_key(&flip.new) {
                return None;
            }
            flip.join(a, &mut tris, &mut sides)?;
            pending.extend([side_of(u, m), side_of(v, k), side_of(u, k), side_of(v, m)]);
        }
    }
    budget.charge((tris.len() + cost) as u64).ok()?;
    Some(tris)
}

/// A one-shot description of a face's initial sampled triangles. The owning
/// worker retains the entire refinement walk and consumes readings in its
/// original order. Other workers may supply individual tests, including their recorded bounds.
#[derive(Default)]
pub(crate) struct Assist {
    progress: std::sync::atomic::AtomicUsize,
    pending: std::sync::Mutex<bool>,
    ready: std::sync::Condvar,
    batch: OnceLock<ReadBatch>,
    cursor: std::sync::atomic::AtomicUsize,
    closed: std::sync::atomic::AtomicBool,
}

struct ReadBatch {
    chart: Box<Points>,
    boundary: Vec<[u32; 2]>,
    triangles: Vec<[u32; 3]>,
    holds: Vec<OnceLock<(Option<Held>, crate::sampled::Limits)>>,
}

pub(crate) struct Preparing<'a>(&'a Assist);
impl Drop for Preparing<'_> {
    fn drop(&mut self) {
        self.0.publish();
    }
}
impl Assist {
    pub(crate) fn begin(&self) -> Preparing<'_> {
        if let Ok(mut waiting) = self.pending.lock() {
            *waiting = true;
        }
        Preparing(self)
    }
    fn publish(&self) {
        if let Ok(mut waiting) = self.pending.lock() {
            *waiting = false;
        }
        self.ready.notify_all();
    }
    pub(crate) fn await_job(&self) -> bool {
        let Ok(waiting) = self.pending.lock() else {
            return false;
        };
        if !*waiting {
            return false;
        }
        self.ready.wait_while(waiting, |v| *v).is_ok()
    }

    fn start(&self, s: &Points, tris: &[[u32; 3]], regular_ring: bool) {
        // A collapsed trim may share a mesh index without a surface
        // pole. The owner has already removed all pole pairs. On a
        // regular ring corners_of clears the remaining pole markers in
        // both readers, so along_ruling does not consult the face size.
        if tris.len() < 640
            || tris.len() > 16384
            || s.uv.len() > 8192
            || (!regular_ring && s.pole.contains(&true))
        {
            self.publish();
            return;
        }
        let mut chart = Box::new(Points::default());
        chart.uv.clone_from(&s.uv);
        chart.at.clone_from(&s.at);
        chart.mesh.clone_from(&s.mesh);
        chart.pole.clone_from(&s.pole);
        chart.unresolved.clone_from(&s.unresolved);
        chart.surface.clone_from(&s.surface);
        chart.keep_surface_points();
        drop(self.batch.set(ReadBatch {
            chart,
            boundary: boundary_sides(s),
            triangles: tris.to_vec(),
            holds: (0..tris.len()).map(|_| OnceLock::new()).collect(),
        }));
        self.publish();
    }

    fn lookup(&self, i: usize, t: [u32; 3]) -> Option<(Read, crate::sampled::Limits)> {
        let batch = self.batch.get()?;
        if i.is_multiple_of(64) {
            self.progress.store(i, Ordering::Relaxed);
        }
        if batch.triangles.get(i)? != &t {
            return None;
        }
        let &(h, limits) = batch.holds.get(i)?.get()?;
        Some((h.map_or(Read::Fails, Read::Holds), limits))
    }

    pub(crate) fn help_round(&self, surface: &Surface, rules: &Rules) -> bool {
        let Surface::Torus(torus) = surface else {
            return false;
        };
        let Some((batch, begin, end)) = self.claim() else {
            return false;
        };
        let stored = Stored { rules, torus };
        // Only positive proofs are transferable. A cut or failure
        // remains for the owner, with its normal boundary checks.
        let reader = Reader {
            bound: &|c| {
                rules
                    .bound_at(surface, c, &|sag| sag <= rules.chord * (1.0 + SLACK))
                    .ok()
            },
            side: &|_, _, _| false,
            rims: false,
            size: 0.,
            zone: rules.zone,
            surface,
            stored: Some(&stored),
        };
        let mut boundary = Some(batch.boundary.clone());
        for i in begin..end {
            if self.closed.load(Ordering::Relaxed) {
                break;
            }
            let (Some(&triangle), Some(slot)) = (batch.triangles.get(i), batch.holds.get(i)) else {
                break;
            };
            if let Some(Read::Holds(h)) = reader.read(&batch.chart, triangle, &mut boundary) {
                let _already_written = slot.set((Some(h), crate::sampled::Limits::default()));
            }
        }
        true
    }

    fn claim(&self) -> Option<(&ReadBatch, usize, usize)> {
        const CHUNK: usize = 144;
        if self.closed.load(Ordering::Relaxed) {
            return None;
        }
        let batch = self.batch.get()?;
        let n = batch.triangles.len();
        let claimed = self.cursor.fetch_add(CHUNK, Ordering::Relaxed);
        let lower = self.progress.load(Ordering::Relaxed).max(n / 8);
        let end = n.saturating_sub(claimed);
        if end <= lower {
            return None;
        }
        let begin = end.saturating_sub(CHUNK).max(lower);
        Some((batch, begin, end))
    }

    pub(crate) fn help(&self, surface: &Surface, grid: &crate::grid::Grid) -> bool {
        let Some((batch, begin, end)) = self.claim() else {
            return false;
        };
        let on = grid.on_face(surface);
        on.prepare_sides(end - begin);
        let reader = Reader {
            bound: &|c| on.check(c).ok(),
            side: &|c, i, j| side_folds(surface, c, i, j),
            rims: true,
            size: 0.,
            zone: grid.zone,
            surface,
            stored: None,
        };
        let mut boundary = Some(batch.boundary.clone());
        for i in begin..end {
            if self.closed.load(Ordering::Relaxed) {
                break;
            }
            let (Some(&triangle), Some(slot)) = (batch.triangles.get(i), batch.holds.get(i)) else {
                break;
            };
            on.tests.reset();
            if let Some(read) = reader.read(&batch.chart, triangle, &mut boundary) {
                let h = match read {
                    Read::Holds(h) => Some(h),
                    Read::Fails => None,
                    Read::Cut(_) => continue,
                };
                let _already_written = slot.set((h, on.tests.limits()));
            }
        }
        true
    }
}
