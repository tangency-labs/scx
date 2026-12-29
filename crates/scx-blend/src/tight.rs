// Written for solidcorex. Apache-2.0.
//! The tight corner (row `PF102`; the pin's #24283, `blend_corner/tight_corner.rs`): a round
//! of radius `R` along a tangent chain that runs past a tighter corner cylinder `Cr` (radius
//! `r < R`, of the round's convexity) standing square on the base plane `F` between two plane
//! walls `W1`, `W2`. The ball does not fit in `Cr`, so the round's march along the arc refuses
//! (`TraceError::TooTight`); the arc is bridged instead.
//!
//! **The geometry** ([`Tight`]), all closed form. With `n_F` the base's ball-side normal, `O`
//! the axis's point on `F`, `n_i` the walls' ball-side normals (toward `O`), `c = |n1 + n2| / 2`
//! the half-turn cosine and `b = (n1 + n2) / |n1 + n2|`:
//!
//! - `V_i = O - r n_i`, the arc's ends (the walls' contacts with `Cr`);
//! - `V0 = O - (r / c) b`, the walls' sharp corner on `F`;
//! - `P = O + ((R - r) / c) b`, the point of `F` at `R` from both walls (the pole);
//! - `U_i = V_i + R n_F`, the flanks' wall rail ends, on `Cr`.
//!
//! Each flank (the round of `F` and `W_i`, a cylinder) ends on the plane through `V_i` and `P`
//! square to `F`. Its section there (the seam) is the quarter ellipse from `U_i` to `P`: the
//! rational quadratic `[U_i, V_i, P]`, weights `[1, 1/sqrt 2, 1]` ([`Tight::seam`]).
//!
//! **The patch** ([`Tight::patch`]) is the ball of radius `r` rolled along the crease of the two
//! flanks' rounds (row `PF7558`), where `Cr`'s own ball goes on past `Cr`: larger rounds first,
//! the smaller along what they leave. With `a` the turn about a flank's axis (a quarter on `Cr`,
//! 0 on `F`), the ball touches flank `i` in the direction `u_i = -cos a n_F - sin a n_i` from its
//! centre `C(a) = O + R n_F + (R - r) (b / c - cos a n_F - sin a b / c)`:
//!
//! - `C + r u_i` is the flank's own point at `a`, so the ball runs from seam to seam and the
//!   boundary is the seams, the arc of `Cr` at height `R` ([`Tight::arc`]) and the pole `P`;
//! - `u_1 + u_2` and `u_1 - u_2` are square to `C'`, so the arc of the ball from `u_1` to `u_2` is
//!   the circle it touches its envelope in: the patch is the envelope, no fit of it, and its
//!   normal is the ball's radius, along the seams the flanks', on the arc `Cr`'s, at `P` that of `F`;
//! - `C` is a quarter ellipse and the ball's contacts lie on its outer side, so the band's
//!   element `r (|C'| + r psi' cos phi)`, `psi` the turn of the section and `phi` the angle in it,
//!   is above zero for every `0 < r < R` and every turn short of a half: the band never folds.
//!   At `r = R` it is the ball itself.
//!
//! With `2 h` the angle between the `u_i`, `cos^2 h = cos^2 a + c^2 sin^2 a` is rational in the
//! seam's parameter where `cos h` is not, so the arc is written with the weights
//! `[1, cos^2 h, cos^2 h]`: a rational net of degree `(2, 6)`, exact. The pin's patch on the same
//! boundary, a rational biquadratic, is no ball's: at `r = 0.4 R` up to 0.4 per cent of `R` inside it at a right
//! angle and 1.6 per cent at a turn of 120 degrees (bug:pin-tight-corner-not-a-ball).
//!
//! **Where it applies** ([`bridge_at`]): the pin's `derive_from_supports` and
//! `detect_bridge_for_solver` checks, read off the body: the arc is a circle edge between a
//! plane and a cylinder of its radius, square to the plane; at each end one flank (a line
//! edge between the base and a plane wall square to it) and one vertical edge (a line between
//! the wall and `Cr`) meet it; each wall touches `Cr` on the ball's side; and the room proofs
//! (the base's setback inside both flanks, the pole `P` inside the base face, the vertical
//! edges longer than `R` and leaving along `n_F`, and the arc the minor one). The faces are
//! read as the quadrics they stand for (the pin's `classify_base_quadric`): a NURBS or offset
//! face proved a plane or a cylinder ([`crate::stand_in`]) counts as one. The pin's three
//! `contact_in_face` proofs are kept: each rail end `U_i` on its wall, the pole `P` strictly
//! inside the base, and the arc's middle at height `R` on the corner cylinder.
//!
//! **A chamfer** (row `PF3899`, the pin's #12127): an equal chamfer of distance `R` along the
//! same chain is the round's chord, its section the straight segment between the ball's feet,
//! so its rails are the round's ([`Profile::Chord`]). Past `r` its rail on the base is the
//! walls' offset by `R`, which comes to the sharp corner `P`, and its rail on `Cr` stays the arc
//! at height `R`. Its corner is the chord surface of the patch: the exact oblique cone ruled from
//! that arc straight to `P`, rational of degree `(2, 1)`, rows `[U_1, V0 + R n_F, U_2]` and
//! `[P, P, P]`, both weighted `[1, c, 1]` (the pin's `chord_patch_for_rails`). Its seams
//! `U_i -> P` are straight and lie on the flanking chamfers' planes, which are its tangent
//! planes there (G1). The chamfer's bridge needs `P` past the flanks' end sections by more than
//! the fit margin ([`crate::plan::FIT_MARGIN`] of the arc's tolerances, the pin's open bound
//! `setback > 0`): within it the chamfer is the arc's own and refused as before.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide, VertexId};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    PcurveAim, PcurveFitError, StandIn, Surface, SurfaceError, fit_pcurve, pcurve_of,
};

use crate::corner::{self, Contact, CornerError, CornerFace, SidesFrom};
use crate::flat::Halt;
use crate::flat_corner::two_faces;
use crate::geom::{BlendFace, FaceEnd};

/// The least half-turn cosine taken (the pin's `MIN_HALF_TURN_COS`): walls nearer
/// antiparallel leave `P` too far.
const MIN_HALF_TURN_COS: f64 = 1e-4;

/// How near square (a cosine) the walls must stand on the base and the axis to it (the pin's
/// `ORTHO_TOL`).
const ORTHO_TOL: f64 = 1e-6;

/// The least sine between the walls (the pin's 3-plane determinant bound).
const MIN_WALL_SINE: f64 = 1e-6;

/// How near (a cosine) an edge must leave its vertex along the direction the bridge reads
/// (the pin's `1 - 1e-3`).
const LEAVES_ALONG: f64 = 1.0 - 1.0e-3;

const FRAC_1_SQRT_2: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// The bridged blend's section (the pin's `constant_equal_offset`): the flanks and the arc
/// are all of one kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Profile {
    /// A round's ball of radius `R`: the corner is the ball of `r` rolled along the crease.
    Ball,
    /// An equal chamfer of distance `R`, the ball's chord (#12127): the corner is the cone
    /// from the arc to `P`.
    Chord,
}

/// The closed-form tight corner (the pin's `TightCornerSpec`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Tight {
    /// The base's ball-side unit normal `n_F`.
    pub(crate) up: Vec3,
    /// The axis's point on the base, `O`.
    pub(crate) axis: Point3,
    /// The walls' ball-side unit normals `n_i`, toward `O`.
    pub(crate) walls: [Vec3; 2],
    /// The corner cylinder's radius `r`.
    pub(crate) r: f64,
    /// The round's radius `R` (a chamfer's distance).
    pub(crate) big: f64,
    /// A round's or a chamfer's corner.
    pub(crate) profile: Profile,
}

impl Tight {
    /// The corner of base normal `up`, axis point `axis`, wall normals `walls`, cylinder radius
    /// `r`, round radius (chamfer distance) `big` and section `profile`; `None` where the walls
    /// are near parallel or antiparallel, the round is not larger than the cylinder, or a value
    /// is not finite.
    pub(crate) fn new(
        up: Vec3,
        axis: Point3,
        walls: [Vec3; 2],
        r: f64,
        big: f64,
        profile: Profile,
    ) -> Option<Self> {
        let t = Self {
            up,
            axis,
            walls,
            r,
            big,
            profile,
        };
        let [n1, n2] = walls;
        let ok = r > 0.0
            && big > r
            && big.is_finite()
            && axis.is_finite()
            && n1.cross(n2).length() > MIN_WALL_SINE
            && t.half_turn_cos() > MIN_HALF_TURN_COS;
        ok.then_some(t)
    }

    /// `c = |n1 + n2| / 2`, the cosine of half the walls' turn.
    pub(crate) fn half_turn_cos(&self) -> f64 {
        let [n1, n2] = self.walls;
        (n1 + n2).length() / 2.0
    }

    /// `b`, the unit bisector of the walls' normals.
    fn bisector(&self) -> Option<Vec3> {
        let [n1, n2] = self.walls;
        (n1 + n2).normalized().map(scx_num::math::UnitVec3::as_vec)
    }

    /// `V0`, the walls' sharp corner on the base.
    pub(crate) fn sharp_corner(&self) -> Option<Point3> {
        Some(self.axis - self.bisector()? * (self.r / self.half_turn_cos()))
    }

    /// `P`, the base's point at `R` from both walls: the patch's pole.
    pub(crate) fn apex(&self) -> Option<Point3> {
        Some(self.axis + self.bisector()? * ((self.big - self.r) / self.half_turn_cos()))
    }

    /// `V_i`, the walls' contacts with the cylinder on the base: the arc's ends.
    pub(crate) fn contacts(&self) -> [Point3; 2] {
        self.walls.map(|n| self.axis - n * self.r)
    }

    /// `U_i`, the flanks' wall rail ends, on the cylinder at height `R`.
    pub(crate) fn rail_ends(&self) -> [Point3; 2] {
        self.contacts().map(|v| v + self.up * self.big)
    }

    /// `(R - r) tan(theta / 2)`, how far `P` lies past the flanks' base contacts at `V_i`.
    pub(crate) fn setback(&self) -> f64 {
        let c = self.half_turn_cos();
        (self.big - self.r) * (1.0 - c * c).max(0.0).sqrt() / c
    }

    /// The seam on side `i`: the flank's section by the plane through `V_i` and `P` square to
    /// the base, from `U_i` (`s = 0`) to `P` (`s = 1`): a round's exact quarter ellipse, a
    /// chamfer's straight segment (the pin's `chord_seam_curve`), each the patch's side there
    /// pointwise.
    pub(crate) fn seam(&self, i: usize) -> Option<NurbsCurve<3>> {
        let v = *self.contacts().get(i)?;
        let u = *self.rail_ends().get(i)?;
        match self.profile {
            Profile::Ball => quadratic([u, v, self.apex()?], [1.0, FRAC_1_SQRT_2, 1.0]),
            Profile::Chord => {
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
                NurbsCurve::new(knots, vec![u.to_array(), self.apex()?.to_array()], None).ok()
            }
        }
    }

    /// The arc of the cylinder at height `R` from `U_1` (`s = 0`) to `U_2` (`s = 1`): the
    /// patch's side `v = 0`, an exact circular arc.
    pub(crate) fn arc(&self) -> Option<NurbsCurve<3>> {
        let [u1, u2] = self.rail_ends();
        let top = self.sharp_corner()? + self.up * self.big;
        let c = self.half_turn_cos();
        let weights = match self.profile {
            // the rolled patch's own parameter on it
            Profile::Ball => [1.0, c * c, c * c],
            Profile::Chord => [1.0, c, 1.0],
        };
        quadratic([u1, top, u2], weights)
    }

    /// The patch: `u` from side 1 to side 2, `v` from the arc (`v = 0`) to the pole (`v = 1`).
    pub(crate) fn patch(&self) -> Option<NurbsSurface<3>> {
        match self.profile {
            Profile::Ball => self.rolled(),
            Profile::Chord => self.cone(),
        }
    }

    /// A round's patch: the ball of `r` rolled along the crease of the two flanks' rounds, an
    /// exact rational net of degree `(2, 6)` (module docs).
    fn rolled(&self) -> Option<NurbsSurface<3>> {
        let [n1, n2] = self.walls;
        let (c, b) = (self.half_turn_cos(), self.bisector()?);
        let (r, p) = (self.r, self.big - self.r);
        // over `D`: 1, `sin a` and `cos a`, the ball's turn about a flank's axis
        let h = FRAC_1_SQRT_2;
        let (one, sin, cos) = (vec![1.0, h, 1.0], vec![1.0, h, 0.0], vec![0.0, h, 1.0]);
        let one2 = times(&one, &one);
        // `D^2 (cos^2 a + c^2 sin^2 a)`
        let half: Vec<f64> = times(&cos, &cos)
            .into_iter()
            .zip(times(&sin, &sin))
            .map(|(x, y)| x + c * c * y)
            .collect();
        // the rows across the ball, each its weight's degree 4 part and the direction from the
        // ball's centre as its parts along `-up` and level, over `D`, with its own degree 4 factor
        let rows = [
            (&one2, &one2, -n1),
            (&half, &one2, b * -c),
            (&half, &half, -n2),
        ];
        let from = self.axis + self.up * self.big + b * (p / c);
        let mut points = Vec::with_capacity(3 * 7);
        let mut weights = Vec::with_capacity(3 * 7);
        for (weight, reach, level) in rows {
            let w = times(weight, &one);
            let centre = (times(weight, &cos), times(weight, &sin));
            let contact = (times(reach, &cos), times(reach, &sin));
            let parts = centre.0.iter().zip(&centre.1);
            for ((&w, (&mc, &ms)), (&kc, &ks)) in
                w.iter().zip(parts).zip(contact.0.iter().zip(&contact.1))
            {
                let off = self.up * -(p * mc + r * kc) - b * (p / c * ms) + level * (r * ks);
                points.push((from + off * (1.0 / w)).to_array());
                weights.push(w);
            }
        }
        rational([2, 6], points, weights)
    }

    /// A chamfer's patch: the chord of the rounds, the cone ruled from the arc straight to `P`,
    /// degree 1 in `v` (the pin's `chord_patch_from_points`).
    fn cone(&self) -> Option<NurbsSurface<3>> {
        let c = self.half_turn_cos();
        let [v1, v2] = self.contacts();
        let up = self.up * self.big;
        let p = self.apex()?.to_array();
        let mut points = Vec::with_capacity(3 * 2);
        let mut weights = Vec::with_capacity(3 * 2);
        for (x, w) in [(v1, 1.0), (self.sharp_corner()?, c), (v2, 1.0)] {
            points.extend([(x + up).to_array(), p]);
            weights.extend([w, w]);
        }
        rational([2, 1], points, weights)
    }
}

/// The product of two polynomials in Bernstein form.
fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    // the binomials `n` over 0, 1, .. `n`
    let over = |n: usize| -> Vec<f64> {
        let mut row = vec![1.0_f64];
        for _ in 0..n {
            let next = std::iter::once(0.0).chain(row.iter().copied());
            let mut next: Vec<f64> = next
                .zip(row.iter().copied().chain([0.0]))
                .map(|(x, y)| x + y)
                .collect();
            std::mem::swap(&mut row, &mut next);
        }
        row
    };
    let n = (a.len() + b.len()).saturating_sub(2);
    let mut out = vec![0.0; n + 1];
    for (i, (x, bx)) in a.iter().zip(over(a.len().saturating_sub(1))).enumerate() {
        for (j, (y, by)) in b.iter().zip(over(b.len().saturating_sub(1))).enumerate() {
            if let Some(o) = out.get_mut(i + j) {
                *o += x * bx * y * by;
            }
        }
    }
    out.into_iter().zip(over(n)).map(|(o, w)| o / w).collect()
}

/// The one-span rational net of `degrees` over the unit square.
fn rational(
    degrees: [usize; 2],
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
) -> Option<NurbsSurface<3>> {
    let [m, n] = degrees;
    let knots = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).ok();
    NurbsSurface::new(
        knots(m)?,
        knots(n)?,
        Net::new(m + 1, n + 1, points).ok()?,
        Some(Net::new(m + 1, n + 1, weights).ok()?),
    )
    .ok()
}

/// The rational quadratic Bezier of `points` and `weights` over `[0, 1]`.
fn quadratic(points: [Point3; 3], weights: [f64; 3]) -> Option<NurbsCurve<3>> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    NurbsCurve::new(
        knots,
        points.map(Point3::to_array).to_vec(),
        Some(weights.to_vec()),
    )
    .ok()
}

/// A bridge: the arc edge `edge` from `vertices[0]` to `vertices[1]` between the base `base`
/// and the corner cylinder `cylinder`, its flanks `flanks[i]` (on wall `walls[i]`) and
/// vertical edges `uprights[i]` at `vertices[i]`, and its geometry.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bridge {
    /// The bridged edges: the arc, or a bend's rim in turn ([`crate::bend_corner`]).
    pub(crate) edges: Vec<EdgeId>,
    pub(crate) vertices: [VertexId; 2],
    pub(crate) flanks: [EdgeId; 2],
    pub(crate) base: FaceId,
    /// The faces beside the bridged edges across from the base: the corner cylinder, or a bend's walls.
    pub(crate) across: Vec<FaceId>,
    pub(crate) over: Over,
}

/// What a bridge crosses.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Over {
    /// An arc on the corner cylinder.
    Arc { cylinder: FaceId, tight: Tight },
    /// A smooth bend tighter than the round (row `PF11513`).
    Bend(Box<crate::bend_corner::Bridged>),
}

impl Bridge {
    /// The ends of the flanks of a bend tighter than the round, each edge with its vertex: past them
    /// the round turns over ([`crate::closed::Rims::held_at`]). An arc's flanks do not.
    pub(crate) fn held(&self) -> Vec<(EdgeId, VertexId)> {
        match self.over {
            Over::Bend(_) => self.flanks.into_iter().zip(self.vertices).collect(),
            Over::Arc { .. } => Vec::new(),
        }
    }
}

impl From<crate::bend_corner::Bridged> for Bridge {
    fn from(b: crate::bend_corner::Bridged) -> Self {
        Self {
            edges: b.edges.clone(),
            vertices: b.vertices,
            flanks: b.flanks,
            base: b.base,
            across: b.walls.clone(),
            over: Over::Bend(Box::new(b)),
        }
    }
}

/// Solves bridge `b` over the faces `all`: each flank's rails trimmed at the plane through
/// its arc end `V_i` and the pole `P` square to the base, the flank ended there on its seam
/// (slot `i`, both keyed at the bridge's first vertex so the patch finds them), and the
/// patch returned, on the seams, the arc's contact with the corner cylinder and the pole.
/// Each trimmed rail must end within `reach` of its seam's end.
pub(crate) fn solve(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    b: &Bridge,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CornerFace>, CornerError> {
    let (t, cylinder_face) = match &b.over {
        Over::Arc { cylinder, tight } => (tight, *cylinder),
        Over::Bend(bend) => {
            return crate::bend_corner::solve(body, all, bend, reach, res, budget, stop);
        }
    };
    let p = t.apex().ok_or(CornerError::Shape)?;
    let patch = Surface::Nurbs(Arc::new(t.patch().ok_or(CornerError::Shape)?));
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    let [first, _] = b.vertices;
    let mut ribs = Vec::with_capacity(2);
    let mut like = None;
    let sides = b
        .vertices
        .into_iter()
        .zip(t.contacts().into_iter().zip(t.rail_ends()));
    for (i, (v, (c, u))) in sides.enumerate() {
        let at = corner::ends_at(all, v);
        let [x] = at.as_slice() else {
            return Err(CornerError::Faces);
        };
        let n = (p - c)
            .cross(t.up)
            .normalized()
            .ok_or(CornerError::Shape)?
            .as_vec();
        let f = corner::face_at(all, *x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        for rail in &mut f.rails {
            let q = corner::trim_rail(body, &surface, rail, x.2, c, n, res, edge)?;
            if !(q.distance(u) <= reach || q.distance(p) <= reach) {
                return Err(CornerError::Trim { edge });
            }
        }
        let seam = Curve::Nurbs(Arc::new(t.seam(i).ok_or(CornerError::Shape)?));
        let rib = corner::rib_on(f, &seam, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: first,
                slot: i,
                rib,
            };
        }
        let on_patch = pcurve_of(&seam, &patch, over, res).map_err(CornerError::Pcurve)?;
        ribs.push((i, on_patch));
        like.get_or_insert(*x);
    }
    let arc = Curve::Nurbs(Arc::new(t.arc().ok_or(CornerError::Shape)?));
    let cylinder = body
        .face(cylinder_face)
        .ok_or(CornerError::Faces)?
        .surface();
    let contact = Contact {
        on_face_stands: None,
        face: cylinder_face,
        on_corner: pcurve_of(&arc, &patch, over, res).map_err(CornerError::Pcurve)?,
        on_face: on_cylinder(&arc, cylinder, over, res, budget, stop)?,
        curve: arc,
        over,
    };
    Ok(vec![CornerFace {
        vertex: first,
        surface: patch,
        ribs,
        like: like.ok_or(CornerError::Faces)?,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: true,
    }])
}

/// The pcurve of the arc `arc` on the corner cylinder's face `cylinder`: its closed form, or
/// on a NURBS face standing for the cylinder ([`crate::stand_in`]) a fit certified within the
/// approximation tolerance, the bound an exact pcurve is held to ([`pcurve_of`]).
fn on_cylinder(
    arc: &Curve,
    cylinder: &Surface,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Curve2, CornerError> {
    let aim = PcurveAim::within(res.approx().mm());
    match fit_pcurve(arc, cylinder, over, aim, res, budget, stop) {
        Ok(fit) => Ok(fit.curve()),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Patch),
    }
}

/// The analytic surface face `f` stands for: its entry in `stands` (a NURBS or offset face
/// read as the quadric it is, [`crate::stand_in`]), else its own surface (the pin's
/// `classify_base_quadric`).
fn standing<'a>(
    body: &'a Brep,
    stands: &'a BTreeMap<FaceId, StandIn>,
    f: FaceId,
) -> Option<&'a Surface> {
    match stands.get(&f) {
        Some(s) => Some(s.surface()),
        None => Some(body.face(f)?.surface()),
    }
}

/// The plane face `f` stands for: a point and its unit normal.
fn plane(body: &Brep, stands: &BTreeMap<FaceId, StandIn>, f: FaceId) -> Option<(Point3, Vec3)> {
    match standing(body, stands, f)? {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// Whether `point` lies on face `f` within `tol` and inside its bounds: strictly inside
/// (`strict`), or inside or on its boundary (the pin's `contact_in_face`, which classifies the
/// point against the trimmed face). The face's own surface is read, so the foot's uv is the
/// face's. On its boundary is within coincidence of one of its edges
/// ([`scx_bodyq::face_contains`]): a point the walls' contacts put on an edge of the wall can
/// fall a rounding outside the loops' uv, where the uv side alone would read it off the face.
pub(crate) fn on_face(
    body: &Brep,
    f: FaceId,
    point: Point3,
    tol: f64,
    strict: bool,
) -> Option<bool> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    // neither can end it
    on_face_within(body, f, point, tol, strict, &mut budget, &stop)
        .ok()
        .flatten()
}

/// [`on_face`] on the caller's budget and stop.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn on_face_within(
    body: &Brep,
    f: FaceId,
    point: Point3,
    tol: f64,
    strict: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    budget.charge(1).map_err(Halt::Exhausted)?;
    stop.check().map_err(|_| Halt::Stopped)?;
    let at = match face.surface().invert(point, None, None, budget, stop) {
        Ok(found) => found.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    if exceeds(face.surface().point(at).distance(point), tol) {
        return Ok(Some(false));
    }
    // the boundary is read and paid for first, then the look at it
    match face.read_region_within(budget, stop) {
        Ok(()) => {}
        Err(CurveError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    }
    let side = face.contains_uv_by(at, |units| {
        budget.charge(units).map_err(Halt::Exhausted)?;
        #[cfg(test)]
        crate::bend_corner::sets_the_stop(stop);
        stop.check().map_err(|_| Halt::Stopped)
    })?;
    Ok(match side {
        None => None,
        Some(UvSide::Inside) => Some(true),
        Some(UvSide::Near) => Some(!strict),
        // perf: an edge read only where the uv side puts the point outside, on a bridge's
        // room proof (one per wall)
        Some(UvSide::Outside) if !strict => {
            // its foot is placed in the face's box, so the side is looked for at another uv, if only by a
            // rounding, and may cost much more than here: it pays for that look itself
            match scx_bodyq::face_contains_paid(body, f, point, budget, stop) {
                Ok(on) => Some(on),
                Err(e) => match halt_of(e) {
                    Some(halt) => return Err(halt),
                    None => None,
                },
            }
        }
        Some(UvSide::Outside) => Some(false),
    })
}

/// The caller's halt a body's query ended by, if that is what it is.
pub(crate) const fn halt_of(e: BodyqError) -> Option<Halt> {
    match e {
        BodyqError::Exhausted { limit } => Some(Halt::Exhausted(Exhausted { limit })),
        BodyqError::Cancelled => Some(Halt::Stopped),
        _ => None,
    }
}

/// The length of line edge `e` and its unit direction leaving `v`.
fn line_leaving(body: &Brep, e: EdgeId, v: VertexId) -> Option<(f64, Vec3)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let [a, b] = edge.ends();
    let far = if a == v {
        b
    } else if b == v {
        a
    } else {
        return None;
    };
    let d = body.vertex(far)?.point() - body.vertex(v)?.point();
    let len = d.length();
    Some((len, d.normalized()?.as_vec()))
}

/// The bridge across arc edge `edge` for a round of radius `big` (a chamfer of distance `big`,
/// `profile` [`Profile::Chord`]), where every check holds (the module docs), `tol` the edge
/// tolerance; `None` otherwise. It reads only the body: whether the flanks are asked with the
/// arc is the plan's.
pub(crate) fn bridge_at(
    body: &Brep,
    stands: &BTreeMap<FaceId, StandIn>,
    edge: EdgeId,
    big: f64,
    profile: Profile,
    tol: f64,
) -> Option<Bridge> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circle),
        interval,
    } = e.shape()
    else {
        return None;
    };
    let r = circle.radius().mm();
    if not_below(r, big - tol) {
        return None;
    }
    let vertices = e.ends();
    let [s, t] = vertices;
    if s == t {
        return None;
    }
    let mid = circle.point(interval.mid());
    // the base plane and the corner cylinder, its axis square to the base
    let [fa, fb] = two_faces(body, edge)?;
    let (base, cylinder) = match (standing(body, stands, fa)?, standing(body, stands, fb)?) {
        (Surface::Plane(_), Surface::Cylinder(_)) => (fa, fb),
        (Surface::Cylinder(_), Surface::Plane(_)) => (fb, fa),
        _ => return None,
    };
    let (origin, normal) = plane(body, stands, base)?;
    let Surface::Cylinder(cyl) = standing(body, stands, cylinder)? else {
        return None;
    };
    if exceeds((cyl.radius().mm() - r).abs(), tol) {
        return None;
    }
    let dir = cyl.frame().z().as_vec();
    if exceeds(dir.cross(normal).length(), ORTHO_TOL) {
        return None;
    }
    let a0 = cyl.frame().origin();
    let axis = a0 - normal * (a0 - origin).dot(normal);
    // at each end: the flank (base and a wall) and the upright (the wall and the cylinder)
    let mut flanks = [edge; 2];
    let mut walls = [base; 2];
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut ups = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut lengths = [0.0; 2];
    let far = [t, s];
    for (i, &v) in vertices.iter().enumerate() {
        let vx = body.vertex(v)?;
        let others: Vec<EdgeId> = vx
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != edge)
            .collect();
        let [x, y] = others.as_slice() else {
            return None;
        };
        let (flank, upright) = if two_faces(body, *x)?.contains(&base) {
            (*x, *y)
        } else {
            (*y, *x)
        };
        let fl = two_faces(body, flank)?;
        let wall = if fl.first() == Some(&base) {
            *fl.get(1)?
        } else if fl.get(1) == Some(&base) {
            *fl.first()?
        } else {
            return None;
        };
        let up_faces = two_faces(body, upright)?;
        if !(up_faces.contains(&wall) && up_faces.contains(&cylinder)) {
            return None;
        }
        let (w0, wn) = plane(body, stands, wall)?;
        if exceeds(wn.dot(normal).abs(), ORTHO_TOL) {
            return None;
        }
        // the ball's side of the wall is the base's (toward the arc's far end)
        let p = vx.point();
        let to_far = body.vertex(*far.get(i)?)?.point() - p;
        let n = if wn.dot(to_far) > 0.0 { wn } else { -wn };
        // tangent to the cylinder on the ball's side: the axis at r from the wall, inward
        if exceeds(((axis - w0).dot(n) - r).abs(), tol) {
            return None;
        }
        let (len, along) = line_leaving(body, flank, v)?;
        let (rise, up) = line_leaving(body, upright, v)?;
        // the flank runs back along the wall (away from the arc), the upright off the base
        if !(along.dot(n.cross(normal)).abs() >= LEAVES_ALONG && along.dot(to_far) < 0.0) {
            return None;
        }
        if !(up.dot(normal).abs() >= LEAVES_ALONG && rise > big + tol) {
            return None;
        }
        if let (Some(fs), Some(ws), Some(ns), Some(ps), Some(ls)) = (
            flanks.get_mut(i),
            walls.get_mut(i),
            normals.get_mut(i),
            ups.get_mut(i),
            lengths.get_mut(i),
        ) {
            *fs = flank;
            *ws = wall;
            *ns = n;
            *ps = up;
            *ls = len;
        }
    }
    let [u0, u1] = ups;
    // the walls rise to the ball's side of the base: n_F along both uprights
    if not_below(0.0, u0.dot(u1)) {
        return None;
    }
    let up = if normal.dot(u0) > 0.0 {
        normal
    } else {
        -normal
    };
    let tight = Tight::new(up, axis, normals, r, big, profile)?;
    // the arc's ends are the walls' contacts, and it is the minor arc (toward V0)
    let [c0, c1] = tight.contacts();
    let [p0, p1] = vertices.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    if !(p0?.distance(c0) <= tol && p1?.distance(c1) <= tol) {
        return None;
    }
    if not_below((mid - axis).dot(tight.bisector()?), 0.0) {
        return None;
    }
    // room: the base's setback inside both flanks
    let setback = tight.setback();
    if !(setback > 0.0 && lengths.iter().all(|&l| setback < l - tol)) {
        return None;
    }
    // (#12127) a chamfer's flanks end on the seam to `P`, `setback` past their end sections on
    // the base; `setback > 0` is an open bound (at 0 the corner is the arc's own cone), honoured
    // less the fit margin of the arc's tolerance as every open bound of the blend: within it
    // the chamfer is the arc's own, refused as before
    if profile == Profile::Chord
        && not_below(
            crate::plan::FIT_MARGIN * crate::chain::accuracy(body, e),
            setback,
        )
    {
        return None;
    }
    // room (the pin's `contact_in_face`): each rail end `U_i` on its wall, inside or on its
    // bounds; the pole `P` strictly inside the base face; the arc's middle at height `R` on
    // the corner cylinder, inside or on its bounds
    for (w, u) in walls.into_iter().zip(tight.rail_ends()) {
        if !on_face(body, w, u, tol, false)? {
            return None;
        }
    }
    if !on_face(body, base, tight.apex()?, tol, true)? {
        return None;
    }
    let top = tight.axis - tight.bisector()? * tight.r + tight.up * tight.big;
    if !on_face(body, cylinder, top, tol, false)? {
        return None;
    }
    Some(Bridge {
        edges: vec![edge],
        vertices,
        flanks,
        base,
        across: vec![cylinder],
        over: Over::Arc { cylinder, tight },
    })
}

/// `x > limit`, or either is NaN: a guard that fails closed.
fn exceeds(x: f64, limit: f64) -> bool {
    x.partial_cmp(&limit).is_none_or(std::cmp::Ordering::is_gt)
}

/// `x >= limit`, or either is NaN: a guard that fails closed.
fn not_below(x: f64, limit: f64) -> bool {
    x.partial_cmp(&limit).is_none_or(std::cmp::Ordering::is_ge)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;
    use scx_nurbs::Approach;

    /// The pin's `make_spec_angle`: walls standing at `theta` to each other (a turn of `pi -
    /// theta`) about the z axis, base z = 0.
    fn spec(theta: f64, r: f64, big: f64) -> Tight {
        let h = (core::f64::consts::PI - theta) / 2.0;
        // n1, n2 symmetric about +x, pi - theta apart
        let n1 = Vec3::new(fmath::cos(h), fmath::sin(h), 0.0);
        let n2 = Vec3::new(fmath::cos(h), -fmath::sin(h), 0.0);
        Tight::new(
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
            [n1, n2],
            r,
            big,
            Profile::Ball,
        )
        .unwrap()
    }

    fn at(c: &NurbsCurve<3>, s: f64) -> Point3 {
        Point3::from_array(c.point(s, Approach::Above).unwrap())
    }

    /// The pin's `right_angle_17346_points_and_exact_continuity`: the pocket's corner, r 2
    /// under R 4.
    #[test]
    fn right_angle_points() {
        // walls x = 10 (n +x) and y = 10 (n -y), the r 2 axis at (12, 8), base z = 10
        let t = Tight::new(
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(12.0, 8.0, 10.0),
            [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)],
            2.0,
            4.0,
            Profile::Ball,
        )
        .unwrap();
        let near = |a: Point3, b: [f64; 3]| a.distance(Point3::from_array(b)) < 1e-12;
        assert!(near(t.sharp_corner().unwrap(), [10.0, 10.0, 10.0]));
        assert!(near(t.apex().unwrap(), [14.0, 6.0, 10.0]));
        let [v1, v2] = t.contacts();
        assert!(near(v1, [10.0, 8.0, 10.0]) && near(v2, [12.0, 10.0, 10.0]));
        let [u1, u2] = t.rail_ends();
        assert!(near(u1, [10.0, 8.0, 14.0]) && near(u2, [12.0, 10.0, 14.0]));
        assert!((t.setback() - 2.0).abs() < 1e-12);
    }

    /// Each seam lies on its flank's cylinder (axis along the wall at `R` from base and wall,
    /// radius `R`) and the arc on the corner cylinder at height `R`; the patch's sides are the
    /// seams, the arc and the pole.
    #[test]
    fn seams_arc_and_patch_are_exact() {
        for theta in [0.3, 1.0, core::f64::consts::FRAC_PI_2, 2.0, 2.8] {
            for (r, big) in [(2.0, 4.0), (2.0, 5.0), (0.5, 3.0)] {
                let t = spec(theta, r, big);
                let patch = t.patch().unwrap();
                let arc = t.arc().unwrap();
                let p = t.apex().unwrap();
                for k in 0..=16 {
                    let s = f64::from(k) / 16.0;
                    // the arc on the cylinder of radius r about the axis, at height R
                    let a = at(&arc, s);
                    let radial = Vec3::new(a.x - t.axis.x, a.y - t.axis.y, 0.0).length();
                    assert!((radial - r).abs() < 1e-12 && (a.z - big).abs() < 1e-12);
                    let q =
                        Point3::from_array(patch.point([s, 0.0], [Approach::Above; 2]).unwrap());
                    assert!(q.distance(a) < 1e-12);
                    assert!(
                        Point3::from_array(patch.point([s, 1.0], [Approach::Above; 2]).unwrap())
                            .distance(p)
                            < 1e-12
                    );
                    for (i, u) in [(0, 0.0), (1, 1.0)] {
                        let seam = t.seam(i).unwrap();
                        let x = at(&seam, s);
                        // on the flank cylinder: its axis through V_i + R (n_i + up) along
                        // the wall's line
                        let n = *t.walls.get(i).unwrap();
                        let v = *t.contacts().get(i).unwrap();
                        let line = n.cross(t.up);
                        let c = v + (n + t.up) * big;
                        let d = x - c;
                        let off = d - line * d.dot(line);
                        assert!((off.length() - big).abs() < 1e-12, "{theta} {r} {big} {s}");
                        let y =
                            Point3::from_array(patch.point([u, s], [Approach::Above; 2]).unwrap());
                        assert!(y.distance(x) < 1e-12);
                    }
                }
            }
        }
    }

    /// The ball rolled along the crease, apart from the patch: its centre at turn `a` about the
    /// flanks' axes (0 on the base, a quarter turn on the corner cylinder), and the unit
    /// directions from it to its two contacts.
    fn ball(t: &Tight, a: f64) -> (Point3, [Vec3; 2]) {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let u = t.walls.map(|n| t.up * -c - n * s);
        // at `R - r` from both flanks' axes, which stand at `R` from the base and their walls
        let b = t.bisector().unwrap() * (1.0 / t.half_turn_cos());
        let axes = t.axis + t.up * t.big + b * (t.big - t.r);
        (
            axes + t.up * -((t.big - t.r) * c) - b * ((t.big - t.r) * s),
            u,
        )
    }

    /// The patch is the ball's own: every point of it at `r` from the centre of the ball that
    /// touches both flanks there, square to the way the ball rolls, so the patch's normal is the
    /// ball's radius: on the two seams the flanks' rounds', on the arc the corner cylinder's, at
    /// the pole the base's. For turns from near none to near a half, `r` from next to nothing, where
    /// the patch comes to the flanks' mitre, to all but `R`, where it comes to the ball itself.
    #[test]
    fn the_patch_is_the_rolled_ball() {
        for theta in [0.05, 1.0, core::f64::consts::FRAC_PI_2, 2.0, 2.8] {
            for (r, big) in [
                (0.3, 0.5),
                (2.0, 5.0),
                (0.5, 5.0),
                (4.0, 5.0),
                // either side of the resolution from the ball itself, and from the mitre
                (5.0 - 1e-4, 5.0),
                (5.0 - 1e-6, 5.0),
                (1e-4, 5.0),
                (1e-6, 5.0),
            ] {
                let t = spec(theta, r, big);
                let patch = t.patch().unwrap();
                for iv in 0..=16 {
                    let v = f64::from(iv) / 16.0;
                    // the seam's turn at `v`, off the conic it is
                    let q = at(&t.seam(0).unwrap(), v);
                    let n = *t.walls.first().unwrap();
                    let from = t.axis + t.up * big + n * (big - r);
                    let a = fmath::atan2((from - q).dot(n), (from - q).dot(t.up));
                    let (centre, u) = ball(&t, a);
                    // the way it rolls, off its quarter ellipse
                    let level = t.bisector().unwrap() * (fmath::cos(a) / t.half_turn_cos());
                    let along = (t.up * fmath::sin(a) - level)
                        .normalized()
                        .unwrap()
                        .as_vec();
                    for iu in 0..=16 {
                        let s = f64::from(iu) / 16.0;
                        let x =
                            Point3::from_array(patch.point([s, v], [Approach::Above; 2]).unwrap());
                        let off = x - centre;
                        let what = format!("turn {theta} r {r} R {big} at {s} {v}");
                        assert!(
                            (off.length() - r).abs() < 1e-12 * big,
                            "{what}: {}",
                            off.length()
                        );
                        assert!(off.dot(along).abs() < 1e-12 * big, "{what}");
                        // between its two contacts
                        let [u0, u1] = u;
                        let side = u0.cross(u1);
                        assert!(u0.cross(off).dot(side) >= -1e-12 * big, "{what}");
                        assert!(off.cross(u1).dot(side) >= -1e-12 * big, "{what}");
                    }
                }
            }
        }
    }

    /// The volume under the patch is the rolled ball's (`scx_testkit::tight_corner`, which slices
    /// of the space the ball leaves agree with).
    #[test]
    fn volume_under_the_patch() {
        let turned = [core::f64::consts::FRAC_PI_2, 2.0, 1.0];
        for (turn, (r, big)) in turned
            .into_iter()
            .flat_map(|turn| [(0.3, 0.5), (2.0, 5.0), (2.0, 4.0)].map(|x| (turn, x)))
        {
            let t = spec(core::f64::consts::PI - turn, r, big);
            let want = scx_testkit::tight_corner::under_band(big, r, turn);
            let patch = t.patch().unwrap();
            // the field (0, 0, z): only the patch has a share
            let (x, w) = gauss(48);
            let mut v = 0.0;
            for (&u, &wu) in x.iter().zip(&w) {
                for (&s, &ws) in x.iter().zip(&w) {
                    let h = 1e-6;
                    let p = |a: f64, b: f64| {
                        Point3::from_array(patch.point([a, b], [Approach::Above; 2]).unwrap())
                    };
                    let su = (p(u + h, s) - p(u - h, s)) * (0.5 / h);
                    let sv = (p(u, s + h) - p(u, s - h)) * (0.5 / h);
                    v += wu * ws * p(u, s).z * su.cross(sv).z;
                }
            }
            assert!((v.abs() - want).abs() < 1e-6 * want, "{v} {want}");
        }
    }

    /// The pin's `chord_patch_is_the_cone_from_the_arc_to_the_apex_and_g1_to_its_flanks`
    /// (#12127): the chamfer's corner on the #17346 corner (axis (28, 8, 10), r 2, R 5, P =
    /// (25, 5, 10)). Its `v = 0` side is the arc on `Cr` at height `R`, its `v = 1` side the apex
    /// `P`, every `u` section the straight segment between them (a cone, apex `P`); its sides
    /// `u = 0, 1` are the seams pointwise; along each seam `dS/du` runs along the wall and the
    /// tangent plane's normal is the flanking chamfer plane's, `(n_i + n_F) / sqrt 2` (G1).
    #[test]
    fn chord_patch_is_the_cone_from_the_arc_to_the_apex_and_g1_to_its_flanks() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let walls = [Vec3::new(0.0, -1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)];
        let t = Tight::new(
            up,
            Point3::new(28.0, 8.0, 10.0),
            walls,
            2.0,
            5.0,
            Profile::Chord,
        )
        .unwrap();
        let apex = Point3::new(25.0, 5.0, 10.0);
        assert!(t.apex().unwrap().distance(apex) < 1e-12);
        let patch = t.patch().unwrap();
        let p =
            |u: f64, v: f64| Point3::from_array(patch.point([u, v], [Approach::Above; 2]).unwrap());
        for iu in 0..=20 {
            let u = f64::from(iu) / 20.0;
            let top = p(u, 0.0);
            assert!((top.z - 15.0).abs() < 1e-12);
            let radial = Vec3::new(top.x - 28.0, top.y - 8.0, 0.0);
            assert!((radial.length() - 2.0).abs() < 1e-12, "u {u}");
            assert!(p(u, 1.0).distance(apex) < 1e-12, "u {u}");
            for iv in 1..10 {
                let v = f64::from(iv) / 10.0;
                assert!(
                    p(u, v).distance(top + (apex - top) * v) < 1e-12,
                    "u {u} v {v}"
                );
            }
        }
        // the walls' directions away from the corner: along the arc's tangent at each end
        let rulings = [Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)];
        for (side, (ruling, n)) in rulings.into_iter().zip(walls).enumerate() {
            let u = if side == 0 { 0.0 } else { 1.0 };
            let seam = t.seam(side).unwrap();
            let flank = (n + up).normalized().unwrap().as_vec();
            let h = 1e-6;
            for iv in 0..=20 {
                let v = f64::from(iv) / 20.0;
                assert!(p(u, v).distance(at(&seam, v)) < 1e-12, "side {side} v {v}");
                // at the apex (v = 1) the cone's u-derivative vanishes
                if iv < 20 {
                    let (ua, ub) = if side == 0 { (0.0, h) } else { (1.0 - h, 1.0) };
                    let du = (p(ub, v) - p(ua, v)) * (1.0 / h);
                    let dv = at(&seam, (v + h).min(1.0)) - at(&seam, v);
                    let du1 = du.normalized().unwrap().as_vec();
                    assert!(du1.cross(ruling).length() < 1e-5, "side {side} v {v}");
                    let normal = du.cross(dv).normalized().unwrap().as_vec();
                    assert!(normal.cross(flank).length() < 1e-5, "side {side} v {v}");
                }
            }
        }
    }

    /// Gauss-Legendre nodes and weights on [0, 1].
    fn gauss(n: usize) -> (Vec<f64>, Vec<f64>) {
        let mut x = Vec::with_capacity(n);
        let mut w = Vec::with_capacity(n);
        for i in 0..n {
            #[allow(clippy::cast_precision_loss)]
            let mut z = fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, z);
                for k in 2..=n {
                    #[allow(clippy::cast_precision_loss)]
                    let k = k as f64;
                    let p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                #[allow(clippy::cast_precision_loss)]
                let nf = n as f64;
                dp = nf * (z * p1 - p0) / (z * z - 1.0);
                let dz = p1 / dp;
                z -= dz;
                if dz.abs() < 1e-16 {
                    break;
                }
            }
            x.push(0.5 * (1.0 - z));
            w.push(1.0 / ((1.0 - z * z) * dp * dp));
        }
        (x, w)
    }
}
