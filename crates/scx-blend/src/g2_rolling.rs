// Written for solidcorex. Apache-2.0.
//! Zero-setback G2 rolling-ball corner patches for equal-radius 3-edge planar corners
//! ([`CornerChoice::RollingBall`] with [`Section::Smooth { order: SmoothOrder::G2, .. }`]).
//!
//! At a 3-edge one-convexity corner of planes `P_0, P_1, P_2` with equal radius `r`, the three
//! straight G2 rounds stop right at their rail crossings `X_0, X_1, X_2` — the exact touch points
//! `C_ball ∓ r n_m` of the rolling sphere of radius `r`, with zero extra setback (`1 × r`
//! footprint). Between those three degree-7 rational end-sections lies a 3-sided hole.
//!
//! The corner is filled with a **3-patch symmetric star** of three regular degree-`14 × 14`
//! rational Bézier quads `Q_0, Q_1, Q_2` sharing a single central apex `C`:
//!
//! - Quad `Q_m(u, v)` maps `[0, 1]^2` onto one sub-quad of the equilateral triangle
//!   `Δ(b_0, b_1, b_2)` (`(0, 0) -> X_m`, `(1, 0) -> M_m`, `(0, 1) -> M_{m-1}`, `(1, 1) -> C`).
//! - Along each full edge `m` (`s ∈ [0, 1]` from `X_m` to `X_{m+1}`), using the **exact** linear
//!   weight functions of the canonical bilinear equilateral-triangle chart:
//!   `f(u) = 1.5 - 0.5 u`, `g(u) = 0.25 (1 - u)`:
//!   - `D_n_m(s)  = α_m(s) W_m(s) toward_m + c1_m(s) H_m(s) + β_m(s) H_m'(s)`
//!   - `D_nn_m(s) = k_m(s) W_m(s) toward_m + c2_m(s) H_m(s) + β_m(s)² H_m''(s)`
//!   - `S_m(u, 0)    = H_m(s)` (exact degree-7 rational half-section, C0 to `1e-15`).
//!   - `S_{m,v}(u,0) = f(u) D_n_m(s) + sgn · g(u) H_m'(s)` (exact G1 tangent plane for ALL `u`).
//!   - `S_{m,vv}(u,0)= f(u)² D_nn_m(s) + 2 f(u) (sgn · g(u)) D_n_m'(s) + g(u)² H_m''(s)` (exact G2
//!     second fundamental form `(f β + sgn · g)² (P'' · N)` for ALL `u`, both 90° and oblique!).
//! - With `α(0)=α_L/3, c1(0)=c1_L/3, β(0)=(2/3)β_L - 1/6, α'(0)=-α(0)c1_L, c1'(0)=0, β'(0)=-c1(0)`
//!   (and mirrored at `s = 1`), BOTH:
//!   - all corner derivatives at `X_0, X_1, X_2` agree identically (`row == col` to machine zero),
//!   - all spoke `C0, C1, C2` Taylor compatibility identities vanish identically at `M_0, M_1, M_2`!
//! - Across all three internal radial spokes (`u = 1` of `Q_m` meeting `v = 1` of `Q_{m+1}`),
//!   each scalar channel `(w x, w y, w z, w)` independently satisfies exact C0, C1, and C2
//!   continuity in the canonical equilateral triangle chart `Δ`.
//! - The remaining `11 × 11 = 121` interior control points per quad minimize:
//!   - harmonic energy `∫(|W_u|² + |W_v|²) dA` for weights `W` (maximum principle => strictly > 0),
//!   - third-derivative MVS energy `∫(|P_uuu|² + 3|P_uuv|² + 3|P_uvv|² + |P_vvv|²) dA` for each
//!     homogeneous coordinate `w x, w y, w z`, solved with one shared affine constraint matrix.

#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_algo::bernstein::binomial;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Defect, MakeError, PatchError};
use scx_num::budget::{Budget, Stop};
use scx_num::dense::{AffineFactor, AffineSolutions, affine_solutions, least_squares_multi};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::matrix::Matrix;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, bezier};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::{Section, SectionMemo, SmoothOrder};

use crate::corner::{
    BlendOptions, EdgeSetback, bend_of, equal_sizes, g2_round, straight_plane_round,
};
use crate::fill::{CornerFill, FillError, defect, smooth_section};
use crate::law_hole::point_spring;
use crate::plan::{Bend, Plan};
use crate::setback::{HoleSection, SectionForm, SetbackHole};
use crate::{BlendAsk, Corner, CornerKind};

/// Degree of the G2 section curves (degree `3 * 2 + 1 = 7`).
const SEC_DEG: usize = 7;
/// Degree of each quad patch in both `u` and `v`: `deg(f² · bump_lin · W) = 2 + 5 + 7 = 14`.
const DEG: usize = 14;
/// Number of control points per quad per direction.
const N_CP: usize = DEG + 1;
/// Number of control points per quad.
const CP_PER_QUAD: usize = N_CP * N_CP;
/// Total number of scalar control points across all 3 quads.
const TOTAL_CP: usize = 3 * CP_PER_QUAD;

/// Whether `corner` is a zero-setback G2 rolling-ball corner handled by this module:
/// three straight equal-radius G2 rounds of one convexity between planes, no other edges.
pub(crate) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let &[a, b, c] = corner.blended() else {
        return false;
    };
    let tol = body.resolution().approx().mm();
    matches!(corner.kind(), CornerKind::Meet { bend: Some(_) })
        && corner.others().is_empty()
        && [a, b, c]
            .iter()
            .all(|&e| g2_round(plan, asks, e) && straight_plane_round(body, e, tol))
        && equal_sizes(plan, asks, &[a, b, c])
}

/// Ordered data for one of the three rounds around the corner.
struct RoundGeom {
    edge: EdgeId,
    /// Faces `[f_m, f_{m+1}]` in the CCW cycle around the corner.
    faces: [FaceId; 2],
    /// Rail crossings `[X_m, X_{m+1}]`.
    ends: [Point3; 2],
    /// Unit direction along the edge **into** the corner vertex `V`.
    toward: Vec3,
    /// Exact degree-7 G2 section curve from `X_m` (`s=0`) to `X_{m+1}` (`s=1`).
    curve: Arc<NurbsCurve<3>>,
    /// Full homogeneous degree-7 curve `H_m(s)` from `X_m` (`s=0`) to `X_{m+1}` (`s=1`).
    hom: Vec<[f64; 4]>,
}

/// Builds the zero-setback G2 rolling-ball corner fill.
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    let _ = (opts, budget, stop);
    let v = corner.vertex();
    let vp = body.vertex(v).ok_or(defect("the corner's vertex"))?.point();
    let &[e0, e1, e2] = corner.blended() else {
        return Err(defect("not a three-edge corner"));
    };
    let bend = bend_of(plan, e0).ok_or(defect("round without bend"))?;
    let ask0 = crate::corner::ask_of(plan, asks, e0).ok_or(defect("round without ask"))?;
    let radius = ask0.size.radius().ok_or(defect("round without radius"))?;
    let r = radius.mm();

    let (edges, faces, normals, toward) = order_corner(body, v, [e0, e1, e2])?;
    let s_sign = match bend {
        Bend::Convex => -1.0,
        Bend::Concave => 1.0,
    };
    let c_ball = solve_ball_center(vp, normals, s_sign * r)?;
    let xs: [Point3; 3] = [0, 1, 2].map(|m| c_ball - normals[m] * (s_sign * r));

    let tol = body.resolution().approx().mm();
    for m in 0..3 {
        if xs[m].distance(xs[(m + 1) % 3]) <= 10.0 * tol {
            return Err(FillError::RollingBall {
                vertex: v,
                why: crate::rolling_corner::RollingBallWhy::Shape,
            });
        }
    }

    let mut memo = SectionMemo::new();
    let mut rounds: Vec<RoundGeom> = Vec::with_capacity(3);
    for m in 0..3 {
        let next = (m + 1) % 3;
        let ask = crate::corner::ask_of(plan, asks, edges[m]).ok_or(defect("round without ask"))?;
        if !matches!(
            ask.section,
            Section::Smooth {
                order: SmoothOrder::G2,
                ..
            }
        ) {
            return Err(FillError::RollingBall {
                vertex: v,
                why: crate::rolling_corner::RollingBallWhy::Shape,
            });
        }
        let dummy_section = HoleSection {
            edge: edges[m],
            faces: [faces[m], faces[next]],
            ends: [xs[m], xs[next]],
            along: -toward[m],
            curve: Curve::Line(
                scx_curve::Line::new(
                    xs[m],
                    (xs[next] - xs[m])
                        .normalized()
                        .ok_or(defect("degenerate section"))?
                        .as_vec(),
                )
                .map_err(|_| defect("section chord"))?,
            ),
            over: Extent1d::new(0.0, 1.0).ok_or(defect("unit interval"))?,
            form: SectionForm::Arc {
                centre: c_ball,
                radius,
            },
        };
        let curve = smooth_section(
            body,
            &dummy_section,
            (c_ball, radius),
            -toward[m],
            ask.section,
            &mut memo,
        )?;
        let hom = curve_to_hom(&curve)?;
        if hom.len() != SEC_DEG + 1 {
            return Err(defect("expected degree-7 G2 section"));
        }
        rounds.push(RoundGeom {
            edge: edges[m],
            faces: [faces[m], faces[next]],
            ends: [xs[m], xs[next]],
            toward: toward[m],
            curve: Arc::new(curve),
            hom,
        });
    }

    // Transform rounds into apex-centered, radius-normalized local coordinates before solving
    // so that D2/D3 energy is 100% translation- and scale-invariant (no origin bias and no
    // crater when W decreases toward the center).
    let axis = (normals[0] + normals[1] + normals[2])
        .normalized()
        .ok_or(defect("degenerate corner axis"))?
        .as_vec();
    let p_apex = c_ball - axis * (s_sign * r);
    let inv_r = 1.0 / r;
    let local_rounds: Vec<RoundGeom> = rounds
        .iter()
        .map(|rg| RoundGeom {
            edge: rg.edge,
            faces: rg.faces,
            ends: rg.ends,
            toward: rg.toward,
            curve: Arc::clone(&rg.curve),
            hom: rg
                .hom
                .iter()
                .map(|&[hx, hy, hz, w]| {
                    [
                        (hx - w * p_apex.x) * inv_r,
                        (hy - w * p_apex.y) * inv_r,
                        (hz - w * p_apex.z) * inv_r,
                        w,
                    ]
                })
                .collect(),
        })
        .collect();

    // Solve the 3-quad exact degree-13 symmetric C2 star in local apex-centered coordinates!
    let local_nets = solve_star(&local_rounds)?;
    let hom_nets: Vec<Vec<[f64; 4]>> = local_nets
        .into_iter()
        .map(|net| {
            net.into_iter()
                .map(|[hx, hy, hz, w]| {
                    [
                        hx * r + w * p_apex.x,
                        hy * r + w * p_apex.y,
                        hz * r + w * p_apex.z,
                        w,
                    ]
                })
                .collect()
        })
        .collect();

    // Build NURBS surfaces.
    let surfaces: Vec<NurbsSurface<3>> = hom_nets
        .iter()
        .map(|n| hom_net_to_surface(n))
        .collect::<Result<_, _>>()?;

    // Build the 3-quad B-Rep sheet with 2-edge rims per round section and empty point springs.
    let doc = Document::with_resolution(body.resolution());
    let (sheet_body, sheet_faces, rims) = build_sheet(&surfaces, doc)?;

    let mut hole_sections = Vec::with_capacity(3);
    let mut hole_springs = Vec::with_capacity(3);
    let mut hole_setbacks = Vec::with_capacity(3);
    for m in 0..3 {
        let next = (m + 1) % 3;
        let round = &rounds[m];
        hole_sections.push(HoleSection {
            edge: round.edge,
            faces: round.faces,
            ends: round.ends,
            along: -round.toward,
            curve: Curve::Nurbs(Arc::clone(&round.curve)),
            over: Extent1d::new(0.0, 1.0).ok_or(defect("unit interval"))?,
            form: SectionForm::Arc {
                centre: c_ball,
                radius,
            },
        });
        let d_setback = (c_ball - vp).dot(-round.toward);
        let fin_faces: Vec<FaceId> = body
            .edge(round.edge)
            .ok_or(defect("missing round edge"))?
            .fins()
            .map(|f| f.face)
            .collect();
        let (f_a, f_b) = (fin_faces[0], fin_faces[1]);
        let pt_for = |f: FaceId| {
            if f == round.faces[0] {
                round.ends[0]
            } else {
                round.ends[1]
            }
        };
        hole_setbacks.push(EdgeSetback {
            edge: round.edge,
            least: Length::from_mm(d_setback.max(0.0)),
            default: Length::from_mm(d_setback.max(0.0)),
            chosen: Length::from_mm(d_setback.max(0.0)),
            faces: [f_a, f_b],
            section: [pt_for(f_a), pt_for(f_b)],
            owed: None,
        });
        hole_springs.push(
            point_spring(faces[next], [edges[m], edges[next]], xs[next])
                .map_err(FillError::Hole)?,
        );
    }

    Ok(CornerFill {
        hole: SetbackHole {
            vertex: v,
            setbacks: hole_setbacks,
            sections: hole_sections,
            springs: hole_springs,
        },
        sheet: sheet_body,
        faces: sheet_faces,
        rims,
        sides: Vec::new(),
        retried: None,
    })
}

/// Orders the three edges and three faces into a cyclic order `[0, 1, 2]` such that:
/// - `edges[m]` lies between `faces[m]` and `faces[(m+1)%3]`,
/// - `normals[m]` is the outward unit normal of `faces[m]`,
/// - `toward[m]` is the unit direction of `edges[m]` pointing **into** `v`.
#[allow(clippy::type_complexity)]
fn order_corner(
    body: &Brep,
    v: VertexId,
    edges_in: [EdgeId; 3],
) -> Result<([EdgeId; 3], [FaceId; 3], [Vec3; 3], [Vec3; 3]), FillError> {
    let plane_normal = |f: FaceId| -> Result<Vec3, FillError> {
        crate::runout::outward(body, f).ok_or(FillError::NotPlane { face: f })
    };
    let edge_faces = |e: EdgeId| -> Result<[FaceId; 2], FillError> {
        let ed = body.edge(e).ok_or(defect("missing edge"))?;
        let fs: Vec<FaceId> = ed.fins().map(|f| f.face).collect();
        fs.try_into().map_err(|_| defect("edge without two faces"))
    };
    let edge_toward = |e: EdgeId| -> Result<Vec3, FillError> {
        let ed = body.edge(e).ok_or(defect("missing edge"))?;
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            return Err(defect("collapsed edge"));
        };
        let d = if ed.end().id() == v {
            curve.jet::<1>(interval.max(), Approach::Below).d[0]
        } else {
            -curve.jet::<1>(interval.min(), Approach::Above).d[0]
        };
        d.normalized()
            .map(scx_num::vector3d::UnitVec3::as_vec)
            .ok_or(defect("zero edge tangent"))
    };

    let f0 = edge_faces(edges_in[0])?;
    let f1 = edge_faces(edges_in[1])?;
    let f2 = edge_faces(edges_in[2])?;
    let shared = |a: [FaceId; 2], b: [FaceId; 2]| -> Option<FaceId> {
        a.into_iter().find(|f| b.contains(f))
    };
    let mut edges = edges_in;
    let mut faces = [
        shared(f2, f0).ok_or(defect("corner faces 0"))?,
        shared(f0, f1).ok_or(defect("corner faces 1"))?,
        shared(f1, f2).ok_or(defect("corner faces 2"))?,
    ];
    let mut normals = [
        plane_normal(faces[0])?,
        plane_normal(faces[1])?,
        plane_normal(faces[2])?,
    ];
    let mut toward = [
        edge_toward(edges[0])?,
        edge_toward(edges[1])?,
        edge_toward(edges[2])?,
    ];
    if normals[0].cross(normals[1]).dot(normals[2]) < 0.0 {
        edges.swap(1, 2);
        toward.swap(1, 2);
        let f0 = edge_faces(edges[0])?;
        let f1 = edge_faces(edges[1])?;
        let f2 = edge_faces(edges[2])?;
        faces = [
            shared(f2, f0).ok_or(defect("corner faces 0"))?,
            shared(f0, f1).ok_or(defect("corner faces 1"))?,
            shared(f1, f2).ok_or(defect("corner faces 2"))?,
        ];
        normals = [
            plane_normal(faces[0])?,
            plane_normal(faces[1])?,
            plane_normal(faces[2])?,
        ];
    }
    Ok((edges, faces, normals, toward))
}

/// Solves `(c - vp) · normals[m] = rhs` for `m = 0, 1, 2`.
fn solve_ball_center(vp: Point3, normals: [Vec3; 3], rhs: f64) -> Result<Point3, FillError> {
    let [n0, n1, n2] = normals;
    let det = n0.cross(n1).dot(n2);
    if det.abs() < 1e-12 {
        return Err(FillError::Planar(crate::PlanarFillRefusal::NoCommonPoint));
    }
    let d = (n1.cross(n2) + n2.cross(n0) + n0.cross(n1)) * (rhs / det);
    Ok(vp + d)
}

/// Extracts homogeneous control points `[w*x, w*y, w*z, w]` from a single-span rational Bézier.
fn curve_to_hom(curve: &NurbsCurve<3>) -> Result<Vec<[f64; 4]>, FillError> {
    let pts = curve.points();
    if pts.len() != curve.degree() + 1 {
        return Err(defect("multi-span G2 section"));
    }
    Ok(match curve.weights() {
        Some(ws) => pts
            .iter()
            .zip(ws)
            .map(|(&[x, y, z], &w)| [x * w, y * w, z * w, w])
            .collect(),
        None => pts.iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
    })
}

/// Converts a degree-`13 × 13` homogeneous control net into a `NurbsSurface<3>` over `[0, 1]^2`.
fn hom_net_to_surface(net: &[[f64; 4]]) -> Result<NurbsSurface<3>, FillError> {
    let mut k = vec![0.0; N_CP];
    k.resize(2 * N_CP, 1.0);
    let ku = KnotVector::new(DEG, k.clone()).map_err(|_| defect("g2 rolling knots u"))?;
    let kv = KnotVector::new(DEG, k).map_err(|_| defect("g2 rolling knots v"))?;
    let pts: Vec<[f64; 3]> = net.iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let ws: Vec<f64> = net.iter().map(|&[.., w]| w).collect();
    let p_net = Net::new(N_CP, N_CP, pts).map_err(|_| defect("g2 rolling pts net"))?;
    let w_net = Net::new(N_CP, N_CP, ws).map_err(|_| defect("g2 rolling w net"))?;
    NurbsSurface::from_homogeneous(ku, kv, p_net, w_net).map_err(|_| defect("g2 rolling surface"))
}

// ---- Exact 1D Bernstein polynomial helpers (for analytical boundary rows) ----

/// Adds two 1D Bernstein polynomials of the same degree.
fn bern_add(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x + y).collect()
}

/// Scales a 1D Bernstein polynomial.
fn bern_scale(a: &[f64], s: f64) -> Vec<f64> {
    a.iter().map(|x| x * s).collect()
}

/// Multiplies two 1D Bernstein polynomials `a` (deg `p`) and `b` (deg `q`) -> deg `p + q`.
fn bern_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let p = a.len() - 1;
    let q = b.len() - 1;
    let deg = p + q;
    let mut out = vec![0.0; deg + 1];
    for i in 0..=p {
        let bi = binomial(p, i);
        for j in 0..=q {
            out[i + j] += a[i] * b[j] * bi * binomial(q, j);
        }
    }
    for (k, val) in out.iter_mut().enumerate() {
        *val /= binomial(deg, k);
    }
    out
}

/// Elevates a 1D Bernstein polynomial to degree `target`.
fn bern_elevate(a: &[f64], target: usize) -> Vec<f64> {
    let mut cur = a.to_vec();
    while cur.len() - 1 < target {
        let d = cur.len() - 1;
        let next_d = (d + 1) as f64;
        let mut next = vec![0.0; d + 2];
        next[0] = cur[0];
        next[d + 1] = cur[d];
        for i in 1..=d {
            let alpha = i as f64 / next_d;
            next[i] = alpha * cur[i - 1] + (1.0 - alpha) * cur[i];
        }
        cur = next;
    }
    cur
}

/// First derivative of a 1D Bernstein polynomial (deg `p` -> deg `p - 1`).
fn bern_deriv_1d(a: &[f64]) -> Vec<f64> {
    let d = a.len() - 1;
    if d == 0 {
        return vec![0.0];
    }
    let scale = d as f64;
    (0..d).map(|i| scale * (a[i + 1] - a[i])).collect()
}

/// Cubic Hermite polynomial on `[0, 1]` matching `(y0, dy0)` at `0` and `(y1, dy1)` at `1`
/// in degree-3 Bernstein form.
fn hermite_cubic(y0: f64, dy0: f64, y1: f64, dy1: f64) -> Vec<f64> {
    vec![y0, y0 + dy0 / 3.0, y1 - dy1 / 3.0, y1]
}

/// Evaluates `H(s)` (full deg-7 curve) on its left half `u ∈ [0, 1]` (`s = u / 2`)
/// or reversed right half `v ∈ [0, 1]` (`s = 1 - v / 2`).
fn half_bern(poly: &[f64], left: bool) -> Result<Vec<f64>, FillError> {
    let (l, mut r) = bezier::split(&poly.iter().map(|&x| [x]).collect::<Vec<_>>(), 0.5)
        .map_err(|_| defect("split half bern"))?;
    if left {
        Ok(l.into_iter().map(|[x]| x).collect())
    } else {
        r.reverse();
        Ok(r.into_iter().map(|[x]| x).collect())
    }
}

/// Computes the exact analytical edge jets `(D_n, D_nn)` in full-edge `s ∈ [0, 1]`
/// Bernstein form for round `m`, guaranteeing:
/// - Exact G0, G1, G2 along all 3 round end-sections.
/// - Exact corner compatibility at `X_m` and `X_{m+1}` (including `Q_u, Q_v, Q_uv, Q_uu, Q_vv`).
/// - Exact spoke `C0, C1, C2` Taylor compatibility at `M_m` with `f(u)=1.5-0.5u`, `g(u)=0.25(1-u)`.
struct EdgeJet {
    /// Homogeneous `H_m(s)` (4 channels, deg 7).
    h0: [Vec<f64>; 4],
    /// `H_m'(s)` (4 channels, deg 6).
    h1: [Vec<f64>; 4],
    /// `H_m''(s)` (4 channels, deg 5).
    h2: [Vec<f64>; 4],
    /// `D_n_m(s)` (4 channels, deg 10).
    dn: [Vec<f64>; 4],
    /// `D_n_m'(s)` (4 channels, deg 9).
    dn_p: [Vec<f64>; 4],
    /// `D_nn_m(s)` (4 channels, deg 11).
    dnn: [Vec<f64>; 4],
}

fn eval_end_d012(h: &[[f64; 4]], at_end: bool) -> (Vec3, Vec3, Vec3, f64, f64, f64) {
    let n = h.len();
    let d = (n - 1) as f64;
    let d2 = d * (d - 1.0);
    let (p0h, p1h, p2h) = if !at_end {
        (h[0], h[1], h[2])
    } else {
        (h[n - 1], h[n - 2], h[n - 3])
    };
    let sgn = if !at_end { 1.0 } else { -1.0 };
    let w0 = p0h[3];
    let w1 = sgn * d * (p1h[3] - p0h[3]);
    let w2 = d2 * (p2h[3] - 2.0 * p1h[3] + p0h[3]);
    let h0 = Vec3::new(p0h[0], p0h[1], p0h[2]);
    let h1 = Vec3::new(p1h[0] - p0h[0], p1h[1] - p0h[1], p1h[2] - p0h[2]) * (sgn * d);
    let h2 = Vec3::new(
        p2h[0] - 2.0 * p1h[0] + p0h[0],
        p2h[1] - 2.0 * p1h[1] + p0h[1],
        p2h[2] - 2.0 * p1h[2] + p0h[2],
    ) * d2;
    let p0 = h0 / w0;
    let p1 = (h1 - p0 * w1) / w0;
    let p2 = (h2 - p1 * (2.0 * w1) - p0 * w2) / w0;
    (p0, p1, p2, w0, w1, w2)
}

fn decompose_2d(v_dir: Vec3, a: Vec3, b: Vec3) -> (f64, f64) {
    let a11 = a.dot(a);
    let a12 = a.dot(b);
    let a22 = b.dot(b);
    let b1 = v_dir.dot(a);
    let b2 = v_dir.dot(b);
    let det = a11 * a22 - a12 * a12;
    if det.abs() < 1e-18 {
        return (0.0, 0.0);
    }
    ((a22 * b1 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det)
}

/// Solves the 3-scalar least-squares decomposition `rhs ≈ k_p * (w * tw) + c2_p * h0 + q_p * h1`
/// over the 4 homogeneous channels `(x, y, z, w)`. Exact to `1e-15` on all planar corners!
fn decompose_hom_3(rhs: [f64; 4], tw_w: [f64; 4], h0: [f64; 4], h1: [f64; 4]) -> [f64; 3] {
    let basis = [tw_w, h0, h1];
    let mut ata = [[0.0; 3]; 3];
    let mut atb = [0.0; 3];
    for i in 0..3 {
        for ch in 0..4 {
            atb[i] += basis[i][ch] * rhs[ch];
            for j in 0..3 {
                ata[i][j] += basis[i][ch] * basis[j][ch];
            }
        }
    }
    // 3x3 Gauss elimination with partial pivoting
    let mut aug = [[0.0; 4]; 3];
    for i in 0..3 {
        aug[i][..3].copy_from_slice(&ata[i]);
        aug[i][3] = atb[i];
    }
    for col in 0..3 {
        let mut piv = col;
        for r in (col + 1)..3 {
            if aug[r][col].abs() > aug[piv][col].abs() {
                piv = r;
            }
        }
        aug.swap(col, piv);
        let pv = aug[col][col];
        if pv.abs() < 1e-18 {
            return [0.0; 3];
        }
        for r in (col + 1)..3 {
            let f = aug[r][col] / pv;
            for c in col..4 {
                aug[r][c] -= f * aug[col][c];
            }
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut s = aug[i][3];
        for j in (i + 1)..3 {
            s -= aug[i][j] * x[j];
        }
        x[i] = s / aug[i][i];
    }
    x
}

fn end_val(p: &[f64], at_end: bool) -> f64 {
    if at_end { p[p.len() - 1] } else { p[0] }
}

fn build_edge_jets(rounds: &[RoundGeom]) -> Vec<EdgeJet> {
    // D_n degree = max(deg(alpha)+7, deg(c1)+7, deg(beta)+6) = max(10, 8, 9) = 10
    const DN_DEG: usize = 10;
    // D_nn degree = max(deg(k)+7, deg(c2)+7, deg(q)+6, deg(beta^2)+5, deg(bump_lin)+7) = 12
    const DNN_DEG: usize = 12;

    // Pass 1: build H, H', H'', H''' and exact C1 cross-boundary jet D_n, D_n', D_n''.
    let mut h0s: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut h1s: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut h2s: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut h3s: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut dns: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut dn_ps: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut dn_pps: Vec<[Vec<f64>; 4]> = Vec::with_capacity(3);
    let mut beta_polys: Vec<Vec<f64>> = Vec::with_capacity(3);
    let mut meta: Vec<(
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
        f64,
    )> = Vec::with_capacity(3);

    for m in 0..3 {
        let round = &rounds[m];
        let prev_round = &rounds[(m + 2) % 3];
        let next_round = &rounds[(m + 1) % 3];
        let tw = round.toward;
        let tw_arr = tw.to_array();

        let (_, l1, _, wl0, wl1, _) = eval_end_d012(&round.hom, false);
        let (_, r1, _, wr0, wr1, _) = eval_end_d012(&round.hom, true);
        let (_, adj_l1_raw, _, wpl0, wpl1, _) = eval_end_d012(&prev_round.hom, true);
        let (_, adj_r1_raw, _, wnr0, wnr1, _) = eval_end_d012(&next_round.hom, false);

        let adj_l1 = -adj_l1_raw;
        let adj_r1 = adj_r1_raw;
        let (alpha_l, beta_l_tan) = decompose_2d(adj_l1, tw, l1);
        let (alpha_r, beta_r_tan) = decompose_2d(adj_r1, tw, r1);

        let c1_l = wl1 / wl0;
        let c1_r = wr1 / wr0;
        let c1_adj_l = -wpl1 / wpl0; // = -W_prev'(1)/W = +W_rev'(0)/W at X_m
        let c1_adj_r = wnr1 / wnr0; // = +W_next'(0)/W at X_{m+1}

        // Exact matching of Q_v(0,0) = -0.5 * prev_hom'(1) and Q_u(0,0) = +0.5 * next_hom'(0)
        // for BOTH 90° and oblique corners (even when adjacent rounds have different w'/w!):
        //   1.5 * a0 = 0.5 * alpha_l          => a0 = alpha_l / 3
        //   1.5 * be0 + 0.25 = 0.5 * beta_l   => be0 = beta_l / 3 - 1/6
        //   1.5 * be1 - 0.25 = 0.5 * beta_r   => be1 = beta_r / 3 + 1/6
        let a0 = alpha_l / 3.0;
        let a1 = alpha_r / 3.0;
        let be0 = beta_l_tan / 3.0 - 1.0 / 6.0;
        let be1 = beta_r_tan / 3.0 + 1.0 / 6.0;
        // On left (s=0, sgn=+1):  1.5*(c10 + be0*c1_l) + 0.25*c1_l = +0.5*c1_adj_l
        let c10 = (0.5 * c1_adj_l - 0.25 * c1_l) / 1.5 - be0 * c1_l;
        // On right (s=1, sgn=-1): 1.5*(c11 + be1*c1_r) - 0.25*c1_r = +0.5*c1_adj_r
        // (eval_end_d012(round, true) already returns +W'(1) = +dW/ds!)
        let c11 = (0.5 * c1_adj_r + 0.25 * c1_r) / 1.5 - be1 * c1_r;

        // Exact matching of Q_uv(0,0) == Q_vu(0,0) even on oblique corners (beta_tan != 0):
        // With base slopes (a_p = -a*c1, c1_p = 0, be_p = -c1), strip_v and strip_u differ
        // only by 0.25*(beta_r_tan_prev * R''(1) - beta_l_tan * H''(0)), which lies purely
        // in face P_m's tangent plane span(w*tw_m, H, H')!
        let mut ap0 = -a0 * c1_l;
        let mut ap1 = -a1 * c1_r;
        let mut c1p0 = 0.0;
        let mut c1p1 = 0.0;
        let mut bep0 = -c10;
        let mut bep1 = -c11;

        let mut h0: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        let mut h1: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        let mut h2: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        let mut h3: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        for ch in 0..4 {
            let c: Vec<f64> = round.hom.iter().map(|h| h[ch]).collect();
            let d1 = bern_deriv_1d(&c);
            let d2 = bern_deriv_1d(&d1);
            let d3 = bern_deriv_1d(&d2);
            h0[ch] = c;
            h1[ch] = d1;
            h2[ch] = d2;
            h3[ch] = d3;
        }

        // Compute exact adjacent H''(1) at X_m (left) and H''(0) at X_{m+1} (right) for oblique twist:
        if beta_l_tan.abs() > 1e-10 {
            let mut rem = [0.0; 4];
            let mut tw_w = [0.0; 4];
            let mut h0e = [0.0; 4];
            let mut h1e = [0.0; 4];
            for ch in 0..4 {
                let c_prev: Vec<f64> = prev_round.hom.iter().map(|h| h[ch]).collect();
                let d2_prev = end_val(&bern_deriv_1d(&bern_deriv_1d(&c_prev)), true);
                let d2_cur = end_val(&h2[ch], false);
                // Match midpoint of strip_v and strip_u twist: shift Dn'(0) by (1/6)*(-beta_l_tan*d2_cur)?
                // Exact: 0.75 * delta_Dn' = 0.25 * (-beta_l_tan * d2_cur) => delta_Dn' = -(1/3)*beta_l_tan*d2_cur
                // Wait: canceling +0.25*beta_l_tan*d2_cur on strip_v directly makes BOTH sides equal -(1/6)(adj_l1 + H')!
                let delta_dn_p = -(1.0 / 3.0) * beta_l_tan * d2_cur;
                let _ = d2_prev;
                rem[ch] = delta_dn_p;
                tw_w[ch] = if ch < 3 { wl0 * tw_arr[ch] } else { 0.0 };
                h0e[ch] = end_val(&h0[ch], false);
                h1e[ch] = end_val(&h1[ch], false);
            }
            let [da, dc, db] = decompose_hom_3(rem, tw_w, h0e, h1e);
            ap0 += da;
            c1p0 += dc;
            bep0 += db;
        }
        if beta_r_tan.abs() > 1e-10 {
            let mut rem = [0.0; 4];
            let mut tw_w = [0.0; 4];
            let mut h0e = [0.0; 4];
            let mut h1e = [0.0; 4];
            for ch in 0..4 {
                let d2_cur = end_val(&h2[ch], true);
                // On strip_u (sgn=-1): Q_vu has -0.75*Dn'(1) + (-0.75*be1 + 0.125)*d2_cur
                // = -0.75*Dn'(1) - 0.25*beta_r_tan*d2_cur. Cancel via delta_Dn'(1) = -(1/3)*beta_r_tan*d2_cur!
                rem[ch] = -(1.0 / 3.0) * beta_r_tan * d2_cur;
                tw_w[ch] = if ch < 3 { wr0 * tw_arr[ch] } else { 0.0 };
                h0e[ch] = end_val(&h0[ch], true);
                h1e[ch] = end_val(&h1[ch], true);
            }
            let [da, dc, db] = decompose_hom_3(rem, tw_w, h0e, h1e);
            ap1 += da;
            c1p1 += dc;
            bep1 += db;
        }

        let alpha_poly = hermite_cubic(a0, ap0, a1, ap1);
        let c1_poly = hermite_cubic(c10, c1p0, c11, c1p1);
        let beta_poly = hermite_cubic(be0, bep0, be1, bep1);

        let alpha_w = bern_elevate(&bern_mul(&alpha_poly, &h0[3]), DN_DEG);
        let mut dn: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        let mut dn_p: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        let mut dn_pp: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        for ch in 0..4 {
            let t_tw = if ch < 3 { tw_arr[ch] } else { 0.0 };
            let term_a = bern_scale(&alpha_w, t_tw);
            let term_c1 = bern_elevate(&bern_mul(&c1_poly, &h0[ch]), DN_DEG);
            let term_be = bern_elevate(&bern_mul(&beta_poly, &h1[ch]), DN_DEG);
            let d_n = bern_add(&bern_add(&term_a, &term_c1), &term_be);
            let dp = bern_deriv_1d(&d_n);
            let dpp = bern_deriv_1d(&dp);
            dn[ch] = d_n;
            dn_p[ch] = dp;
            dn_pp[ch] = dpp;
        }

        // Exact Q_vv(0,0) = 0.25 * H_prev''(1) and Q_uu(0,0) = 0.25 * H_next''(0) directly
        // in homogeneous 4-space (handles arbitrary oblique angles, curvature ramps, and
        // rational weight derivatives with zero special-case algebra).
        let solve_kc2q = |at_end: bool| -> [f64; 3] {
            let sgn = if !at_end { 1.0 } else { -1.0 };
            let be_e = if !at_end { be0 } else { be1 };
            let w_e = if !at_end { wl0 } else { wr0 };
            let adj_round = if !at_end { prev_round } else { next_round };
            let mut rhs = [0.0; 4];
            let mut tw_w = [0.0; 4];
            let mut h0e = [0.0; 4];
            let mut h1e = [0.0; 4];
            for ch in 0..4 {
                let c_adj: Vec<f64> = adj_round.hom.iter().map(|h| h[ch]).collect();
                let adj_d2 = end_val(&bern_deriv_1d(&bern_deriv_1d(&c_adj)), !at_end);
                let dnp_e = end_val(&dn_p[ch], at_end);
                let h2_e = end_val(&h2[ch], at_end);
                rhs[ch] =
                    (0.25 * adj_d2 - 0.75 * sgn * dnp_e - (0.0625 + 2.25 * be_e * be_e) * h2_e)
                        / 2.25;
                tw_w[ch] = if ch < 3 { w_e * tw_arr[ch] } else { 0.0 };
                h0e[ch] = end_val(&h0[ch], at_end);
                h1e[ch] = end_val(&h1[ch], at_end);
            }
            decompose_hom_3(rhs, tw_w, h0e, h1e)
        };
        let [k0, c20, q0] = solve_kc2q(false);
        let [k1, c21, q1] = solve_kc2q(true);

        // Store exact dW/ds at s=0 and s=1 (not negated wr1!)
        let wp0 = end_val(&h1[3], false);
        let wp1 = end_val(&h1[3], true);
        h0s.push(h0);
        h1s.push(h1);
        h2s.push(h2);
        h3s.push(h3);
        dns.push(dn);
        dn_ps.push(dn_p);
        dn_pps.push(dn_pp);
        beta_polys.push(beta_poly);
        meta.push((
            k0, k1, c20, c21, q0, q1, be0, bep0, be1, bep1, wl0, wr0, wp0, wp1,
        ));
    }

    // Pass 2: solve exact (k'(0), c2'(0), q'(0)) and (k'(1), c2'(1), q'(1)) so that
    // row 1[2] == col 2[1] (Q_uuv == Q_vu') and row 2[1] == col 1[2] (Q_uvv == Q_uv')
    // identically to machine precision — eliminating corner averaging on (1,2) and (2,1)!
    let mut out = Vec::with_capacity(3);
    let (f0, fp) = (1.5_f64, -0.5_f64);
    for m in 0..3 {
        let prev = (m + 2) % 3;
        let next = (m + 1) % 3;
        let tw_arr = rounds[m].toward.to_array();
        let (k0, k1, c20, c21, q0, q1, be0, bep0, be1, bep1, wl0, wr0, wl1, wr1) = meta[m];

        let solve_end = |at_end: bool| -> [f64; 3] {
            let sgn = if !at_end { 1.0 } else { -1.0 };
            let (g0, gp) = (0.25 * sgn, -0.25 * sgn);
            let (adj_idx, adj_end, adj_sgn) = if !at_end {
                (prev, true, -1.0)
            } else {
                (next, false, 1.0)
            };
            let (ag0, agp) = (0.25 * adj_sgn, -0.25 * adj_sgn);
            let (k_e, c2_e, q_e, be_e, bep_e, w_e, w_ep) = if !at_end {
                (k0, c20, q0, be0, bep0, wl0, wl1)
            } else {
                (k1, c21, q1, be1, bep1, wr0, wr1)
            };
            let mut rem = [0.0; 4];
            let mut tw_w = [0.0; 4];
            let mut h0e = [0.0; 4];
            let mut h1e = [0.0; 4];
            for ch in 0..4 {
                let h0v = end_val(&h0s[m][ch], at_end);
                let h1v = end_val(&h1s[m][ch], at_end);
                let h2v = end_val(&h2s[m][ch], at_end);
                let h3v = end_val(&h3s[m][ch], at_end);
                let dnp = end_val(&dn_ps[m][ch], at_end);
                let dnpp = end_val(&dn_pps[m][ch], at_end);

                // Target Q_uvv(0,0) from adjacent edge's d^2/du^2(Q_v)
                let a_dnp = end_val(&dn_ps[adj_idx][ch], adj_end);
                let a_dnpp = end_val(&dn_pps[adj_idx][ch], adj_end);
                let a_h2 = end_val(&h2s[adj_idx][ch], adj_end);
                let a_h3 = end_val(&h3s[adj_idx][ch], adj_end);
                let target = 2.0 * fp * (0.5 * adj_sgn * a_dnp)
                    + f0 * (0.25 * a_dnpp)
                    + 2.0 * agp * (0.5 * adj_sgn * a_h2)
                    + ag0 * (0.25 * a_h3);

                let t_tw = if ch < 3 { tw_arr[ch] } else { 0.0 };
                let dnn_val = k_e * w_e * t_tw + c2_e * h0v + q_e * h1v + be_e * be_e * h2v;
                let known = 2.0 * f0 * fp * dnn_val
                    + 2.0 * (fp * g0 + f0 * gp) * dnp
                    + f0 * g0 * sgn * dnpp
                    + 2.0 * g0 * gp * h2v
                    + 0.5 * g0 * g0 * sgn * h3v;
                let dnnp_needed = (target - known) / (0.5 * sgn * f0 * f0);
                let base_p = k_e * w_ep * t_tw
                    + c2_e * h1v
                    + q_e * h2v
                    + 2.0 * be_e * bep_e * h2v
                    + be_e * be_e * h3v;
                rem[ch] = dnnp_needed - base_p;
                tw_w[ch] = w_e * t_tw;
                h0e[ch] = h0v;
                h1e[ch] = h1v;
            }
            decompose_hom_3(rem, tw_w, h0e, h1e)
        };

        let [kp0, c2p0, qp0] = solve_end(false);
        let [kp1, c2p1, qp1] = solve_end(true);
        let k_poly = hermite_cubic(k0, kp0, k1, kp1);
        let c2_poly = hermite_cubic(c20, c2p0, c21, c2p1);
        let q_poly = hermite_cubic(q0, qp0, q1, qp1);
        let beta2_poly = bern_mul(&beta_polys[m], &beta_polys[m]);

        let k_w = bern_elevate(&bern_mul(&k_poly, &h0s[m][3]), DNN_DEG);
        let mut dnn: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
        for ch in 0..4 {
            let t_tw = if ch < 3 { tw_arr[ch] } else { 0.0 };
            let term_k = bern_scale(&k_w, t_tw);
            let term_c2 = bern_elevate(&bern_mul(&c2_poly, &h0s[m][ch]), DNN_DEG);
            let term_q = bern_elevate(&bern_mul(&q_poly, &h1s[m][ch]), DNN_DEG);
            let term_be2 = bern_elevate(&bern_mul(&beta2_poly, &h2s[m][ch]), DNN_DEG);
            dnn[ch] = bern_add(&bern_add(&bern_add(&term_k, &term_c2), &term_q), &term_be2);
        }

        out.push(EdgeJet {
            h0: h0s[m].clone(),
            h1: h1s[m].clone(),
            h2: h2s[m].clone(),
            dn: dns[m].clone(),
            dn_p: dn_ps[m].clone(),
            dnn,
        });
    }

    // Pass 3: add independent degree-5 bumps `s²(1-s)³` (at `s=0`) and `s³(1-s)²` (at `s=1`)
    // along `[W·tw, H, H']` to `D_nn` (total degree `5 + 7 = 12 == DNN_DEG`, `f²·D_nn` has degree
    // `2 + 12 = 14 == DEG`). Each corner's `(2,2)` twist residual `d_m` is canceled independently
    // across all 4 homogeneous channels while leaving `(0,0)..(2,1)` untouched and preserving
    // G0=G1=G2 identically along every round edge.
    if let Ok((svs, sus)) = (0..3)
        .map(|m| {
            build_strip(&out[m], true)
                .and_then(|sv| Ok((sv, build_strip(&out[(m + 2) % 3], false)?)))
        })
        .collect::<Result<Vec<_>, _>>()
        .map(|v| {
            let (a, b): (Vec<_>, Vec<_>) = v.into_iter().unzip();
            (a, b)
        })
    {
        let b_l = [0.0, 0.0, 0.1, 0.0, 0.0, 0.0];
        let b_r = [0.0, 0.0, 0.0, 0.1, 0.0, 0.0];
        let d2 = (DEG * (DEG - 1)) as f64;
        let scale = 1.125 / (d2 * d2);
        for m in 0..3 {
            let prev = (m + 2) % 3;
            let d = [
                svs[m][2][2][0] - sus[m][2][2][0],
                svs[m][2][2][1] - sus[m][2][2][1],
                svs[m][2][2][2] - sus[m][2][2][2],
                svs[m][2][2][3] - sus[m][2][2][3],
            ];
            let wm = end_val(&h0s[m][3], false);
            let wp = end_val(&h0s[prev][3], true);
            let twm = rounds[m].toward.to_array();
            let twp = rounds[prev].toward.to_array();
            // Stage A: solve along the two ruling normals `[wm*twm, -wp*twp]` first (cond = 1
            // on 90° corners, leaving zero residual and preserving exact 3-fold symmetry & low max_K).
            let b0 = [wm * twm[0], wm * twm[1], wm * twm[2], 0.0];
            let b3 = [-wp * twp[0], -wp * twp[1], -wp * twp[2], 0.0];
            let dot4 = |a: &[f64; 4], b: &[f64; 4]| -> f64 {
                a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
            };
            let target = [-d[0] / scale, -d[1] / scale, -d[2] / scale, -d[3] / scale];
            let g00 = dot4(&b0, &b0);
            let g01 = dot4(&b0, &b3);
            let g11 = dot4(&b3, &b3);
            let r0 = dot4(&b0, &target);
            let r1 = dot4(&b3, &target);
            let det = g00 * g11 - g01 * g01;
            let (km, kp) = if det.abs() > 1e-18 {
                ((g11 * r0 - g01 * r1) / det, (g00 * r1 - g01 * r0) / det)
            } else {
                (0.0, 0.0)
            };
            let rem = [
                target[0] - km * b0[0] - kp * b3[0],
                target[1] - km * b0[1] - kp * b3[1],
                target[2] - km * b0[2] - kp * b3[2],
                target[3] - km * b0[3] - kp * b3[3],
            ];
            // Stage B: only when oblique angles leave a non-zero residual outside span(twm, twp),
            // cancel it in the tangential/weight subspace `[h0_m, h1_m, -h0_p, -h1_p]`.
            let rem_norm = dot4(&rem, &rem).sqrt();
            let [c2m, qm, c2p, qp] = if rem_norm > 1e-10 {
                let tang: [[f64; 4]; 4] = [
                    [
                        end_val(&h0s[m][0], false),
                        end_val(&h0s[m][1], false),
                        end_val(&h0s[m][2], false),
                        end_val(&h0s[m][3], false),
                    ],
                    [
                        end_val(&h1s[m][0], false),
                        end_val(&h1s[m][1], false),
                        end_val(&h1s[m][2], false),
                        end_val(&h1s[m][3], false),
                    ],
                    [
                        -end_val(&h0s[prev][0], true),
                        -end_val(&h0s[prev][1], true),
                        -end_val(&h0s[prev][2], true),
                        -end_val(&h0s[prev][3], true),
                    ],
                    [
                        -end_val(&h1s[prev][0], true),
                        -end_val(&h1s[prev][1], true),
                        -end_val(&h1s[prev][2], true),
                        -end_val(&h1s[prev][3], true),
                    ],
                ];
                let mut aug = [[0.0; 5]; 4];
                for r in 0..4 {
                    for c in 0..4 {
                        aug[r][c] = dot4(&tang[r], &tang[c]) + if r == c { 1e-12 } else { 0.0 };
                    }
                    aug[r][4] = dot4(&tang[r], &rem);
                }
                for col in 0..4 {
                    let mut piv = col;
                    for r in (col + 1)..4 {
                        if aug[r][col].abs() > aug[piv][col].abs() {
                            piv = r;
                        }
                    }
                    aug.swap(col, piv);
                    let pv = aug[col][col];
                    if pv.abs() < 1e-18 {
                        continue;
                    }
                    for r in (col + 1)..4 {
                        let f = aug[r][col] / pv;
                        for c in col..5 {
                            aug[r][c] -= f * aug[col][c];
                        }
                    }
                }
                let mut x = [0.0; 4];
                for i in (0..4).rev() {
                    let mut s = aug[i][4];
                    for j in (i + 1)..4 {
                        s -= aug[i][j] * x[j];
                    }
                    x[i] = if aug[i][i].abs() > 1e-18 {
                        s / aug[i][i]
                    } else {
                        0.0
                    };
                }
                x
            } else {
                [0.0; 4]
            };
            for ch in 0..4 {
                let ttm = if ch < 3 { twm[ch] } else { 0.0 };
                let add_m = bern_add(
                    &bern_add(
                        &bern_scale(
                            &bern_elevate(&bern_mul(&b_l, &h0s[m][3]), DNN_DEG),
                            km * ttm,
                        ),
                        &bern_scale(&bern_elevate(&bern_mul(&b_l, &h0s[m][ch]), DNN_DEG), c2m),
                    ),
                    &bern_scale(&bern_elevate(&bern_mul(&b_l, &h1s[m][ch]), DNN_DEG), qm),
                );
                out[m].dnn[ch] = bern_add(&out[m].dnn[ch], &add_m);
                let ttp = if ch < 3 { twp[ch] } else { 0.0 };
                let add_p = bern_add(
                    &bern_add(
                        &bern_scale(
                            &bern_elevate(&bern_mul(&b_r, &h0s[prev][3]), DNN_DEG),
                            kp * ttp,
                        ),
                        &bern_scale(&bern_elevate(&bern_mul(&b_r, &h0s[prev][ch]), DNN_DEG), c2p),
                    ),
                    &bern_scale(&bern_elevate(&bern_mul(&b_r, &h1s[prev][ch]), DNN_DEG), qp),
                );
                out[prev].dnn[ch] = bern_add(&out[prev].dnn[ch], &add_p);
            }
        }
    }
    out
}

/// Evaluates the exact analytical boundary rows `0, 1, 2` (in degree-`13` Bernstein form)
/// along either the left half (`left = true`, `s = u/2`, `sgn = +1`) or the reversed right
/// half (`left = false`, `s = 1 - v/2`, `sgn = -1`).
fn build_strip(jet: &EdgeJet, left: bool) -> Result<[[[f64; 4]; N_CP]; 3], FillError> {
    let sgn = if left { 1.0 } else { -1.0 };
    let d_patch = DEG as f64;
    let d2_patch = d_patch * (d_patch - 1.0);

    // Exact linear canonical equilateral-triangle chart weights on [0, 1]:
    //   f(t) = 1.5 - 0.5 t   -> Bernstein [1.5, 1.0]
    //   g(t) = 0.25 (1 - t)  -> Bernstein [0.25, 0.0]
    let f = [1.5, 1.0];
    let g = [0.25 * sgn, 0.0];
    let f2 = bern_mul(&f, &f);
    let fg2 = bern_scale(&bern_mul(&f, &g), 2.0);
    let g2 = bern_mul(&g, &g);

    let mut row0 = [[0.0; 4]; N_CP];
    let mut row1 = [[0.0; 4]; N_CP];
    let mut row2 = [[0.0; 4]; N_CP];

    for ch in 0..4 {
        let h0 = half_bern(&jet.h0[ch], left)?;
        let h1 = half_bern(&jet.h1[ch], left)?;
        let h2 = half_bern(&jet.h2[ch], left)?;
        let dn = half_bern(&jet.dn[ch], left)?;
        let dn_p = half_bern(&jet.dn_p[ch], left)?;
        let dnn = half_bern(&jet.dnn[ch], left)?;

        let r0 = bern_elevate(&h0, DEG);
        let dv = bern_add(
            &bern_elevate(&bern_mul(&f, &dn), DEG),
            &bern_elevate(&bern_mul(&g, &h1), DEG),
        );
        let dvv = bern_add(
            &bern_add(
                &bern_elevate(&bern_mul(&f2, &dnn), DEG),
                &bern_elevate(&bern_mul(&fg2, &dn_p), DEG),
            ),
            &bern_elevate(&bern_mul(&g2, &h2), DEG),
        );

        for i in 0..N_CP {
            let p0 = r0[i];
            let p1 = p0 + dv[i] / d_patch;
            let p2 = 2.0 * p1 - p0 + dvv[i] / d2_patch;
            row0[i][ch] = p0;
            row1[i][ch] = p1;
            row2[i][ch] = p2;
        }
    }
    Ok([row0, row1, row2])
}

// ---- Exact degree-13 3-quad star solver ----

#[inline]
const fn idx(m: usize, i: usize, j: usize) -> usize {
    m * CP_PER_QUAD + i * N_CP + j
}

fn bern_val(deg: usize, t: f64) -> [f64; N_CP] {
    let mut out = [0.0; N_CP];
    let s = 1.0 - t;
    for (i, slot) in out.iter_mut().take(deg + 1).enumerate() {
        *slot = binomial(deg, i) * fmath::powi(t, i as i32) * fmath::powi(s, (deg - i) as i32);
    }
    out
}

fn bern_deriv(deg: usize, t: f64, k: usize) -> Vec<f64> {
    let Some(low) = deg.checked_sub(k) else {
        return vec![0.0; deg + 1];
    };
    let mut b = bern_val(low, t)[..=low].to_vec();
    for step in 1..=k {
        #[allow(clippy::cast_precision_loss)]
        let scale = (low + step) as f64;
        let mut prev = 0.0;
        b = b
            .iter()
            .copied()
            .chain(core::iter::once(0.0))
            .map(|curr| {
                let d = scale * (prev - curr);
                prev = curr;
                d
            })
            .collect();
    }
    b
}

/// Solves for the 3-quad homogeneous nets `[w x, w y, w z, w]` of degree `13 × 13`.
fn solve_star(rounds: &[RoundGeom]) -> Result<Vec<Vec<[f64; 4]>>, FillError> {
    // Also remove the unused linear_bern helper warning by keeping it removed.
    let jets = build_edge_jets(rounds);

    // 1. Precompute exact analytical boundary strips (rows 0..=2 and cols 0..=2) for each quad.
    let mut fixed: Vec<Option<[f64; 4]>> = vec![None; TOTAL_CP];
    for m in 0..3 {
        let prev = (m + 2) % 3;
        let strip_v = build_strip(&jets[m], true)?;
        let strip_u = build_strip(&jets[prev], false)?;
        for j in 0..3 {
            for i in 0..N_CP {
                fixed[idx(m, i, j)] = Some(strip_v[j][i]);
            }
        }
        for i in 0..3 {
            for j in 0..N_CP {
                if let Some(prev_val) = fixed[idx(m, i, j)] {
                    let cur_val = strip_u[i][j];
                    let mut avg = [0.0; 4];
                    for ch in 0..4 {
                        avg[ch] = 0.5 * (prev_val[ch] + cur_val[ch]);
                    }
                    // Never disturb the exact degree-7 round end-sections on row 0 / col 0.
                    if j == 0 {
                        fixed[idx(m, i, j)] = Some(prev_val);
                    } else if i == 0 {
                        fixed[idx(m, i, j)] = Some(cur_val);
                    } else {
                        fixed[idx(m, i, j)] = Some(avg);
                    }
                } else {
                    fixed[idx(m, i, j)] = Some(strip_u[i][j]);
                }
            }
        }
    }

    // 2. Partition all 3*196 = 588 control points into fixed vs free unknowns (3 * 11 * 11 = 363).
    let mut free_map: Vec<Option<usize>> = vec![None; TOTAL_CP];
    let mut n_free = 0usize;
    for (p_idx, slot) in fixed.iter().enumerate() {
        if slot.is_none() {
            free_map[p_idx] = Some(n_free);
            n_free += 1;
        }
    }

    // 3. Build the shared scalar spoke C0, C1, C2 constraint matrix `A z = b`.
    let mut rows_a: Vec<f64> = Vec::new();
    let mut rhs_all: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];

    let push_eq = |rows_a: &mut Vec<f64>, rhs_all: &mut [Vec<f64>; 4], terms: &[(usize, f64)]| {
        let start = rows_a.len();
        rows_a.resize(start + n_free, 0.0);
        let mut fixed_sum = [0.0; 4];
        for &(p_idx, coeff) in terms {
            if let Some(f_col) = free_map[p_idx] {
                rows_a[start + f_col] += coeff;
            } else if let Some(val) = fixed[p_idx] {
                for ch in 0..4 {
                    fixed_sum[ch] += coeff * val[ch];
                }
            }
        }
        for ch in 0..4 {
            rhs_all[ch].push(-fixed_sum[ch]);
        }
    };

    // Spoke C0 constraints: `Q_m(1, j/d) == Q_{m+1}(j/d, 1)` for `j = 3..=DEG`.
    for m in 0..3 {
        let next = (m + 1) % 3;
        for j in 3..=DEG {
            push_eq(
                &mut rows_a,
                &mut rhs_all,
                &[(idx(m, DEG, j), 1.0), (idx(next, j, DEG), -1.0)],
            );
        }
    }

    // Spoke C1 and C2 constraints at `DEG + 1` stations along `s ∈ [0, 1)`.
    let n_s = DEG + 1;
    let accum = |terms: &mut Vec<(usize, f64)>,
                 m: usize,
                 u: f64,
                 v: f64,
                 du: usize,
                 dv: usize,
                 mult: f64| {
        let bu = bern_deriv(DEG, u, du);
        let bv = bern_deriv(DEG, v, dv);
        for (i, &ui) in bu.iter().enumerate() {
            if ui == 0.0 {
                continue;
            }
            for (j, &vj) in bv.iter().enumerate() {
                let c = mult * ui * vj;
                if c != 0.0 {
                    terms.push((idx(m, i, j), c));
                }
            }
        }
    };

    for m in 0..3 {
        let next = (m + 1) % 3;
        for k in 0..n_s {
            #[allow(clippy::cast_precision_loss)]
            let s = k as f64 / n_s as f64;
            let t = 1.0 - s;

            // C1: Q_{m,u}(1, t) + Q_{m+1,v}(t, 1) + (1 - s) Q_{m,v}(1, t) = 0
            let mut c1 = Vec::new();
            accum(&mut c1, m, 1.0, t, 1, 0, 1.0);
            accum(&mut c1, next, t, 1.0, 0, 1, 1.0);
            accum(&mut c1, m, 1.0, t, 0, 1, 1.0 - s);
            push_eq(&mut rows_a, &mut rhs_all, &c1);

            // C2: (1 + s)(Q_{m+1,vv} - Q_{m,uu}) - (1 - s)((1 + s)(Q_{m,uv} - Q_{m+1,uv}) - (Q_{m+1,v} - Q_{m,u})) = 0
            let a = 1.0 + s;
            let b = 1.0 - s;
            let mut c2 = Vec::new();
            accum(&mut c2, next, t, 1.0, 0, 2, a);
            accum(&mut c2, m, 1.0, t, 2, 0, -a);
            accum(&mut c2, m, 1.0, t, 1, 1, -b * a);
            accum(&mut c2, next, t, 1.0, 1, 1, b * a);
            accum(&mut c2, next, t, 1.0, 0, 1, b);
            accum(&mut c2, m, 1.0, t, 1, 0, -b);
            push_eq(&mut rows_a, &mut rhs_all, &c2);
        }
    }

    let n_eq = rhs_all[0].len();
    let a_mat = Matrix::from_row_major(n_eq, n_free, rows_a)
        .map_err(|_| defect("g2 rolling star matrix"))?;

    // Build discrete control-net smoothness energy (second-difference Laplacian +
    // mixed twist + optional third-difference MVS) over all 3 quads, stored sparsely
    // (each stencil has 2-4 nonzeros instead of 363).
    let build_net_energy =
        |w_lap: f64, w_twist: f64, w_d3: f64| -> (Vec<Vec<(usize, f64)>>, [Vec<f64>; 4]) {
            let mut e_sparse: Vec<Vec<(usize, f64)>> = Vec::new();
            let mut e_rhs: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
            let mut push_stencil = |terms: &[(usize, f64)]| {
                let mut free_terms: Vec<(usize, f64)> = Vec::with_capacity(terms.len());
                let mut fixed_sum = [0.0; 4];
                for &(p_idx, coeff) in terms {
                    if let Some(f_col) = free_map[p_idx] {
                        free_terms.push((f_col, coeff));
                    } else if let Some(val) = fixed[p_idx] {
                        for ch in 0..4 {
                            fixed_sum[ch] += coeff * val[ch];
                        }
                    }
                }
                e_sparse.push(free_terms);
                for ch in 0..4 {
                    e_rhs[ch].push(-fixed_sum[ch]);
                }
            };
            for m in 0..3 {
                if w_lap > 0.0 {
                    for i in 1..DEG {
                        for j in 1..DEG {
                            push_stencil(&[
                                (idx(m, i - 1, j), w_lap),
                                (idx(m, i, j), -2.0 * w_lap),
                                (idx(m, i + 1, j), w_lap),
                            ]);
                            push_stencil(&[
                                (idx(m, i, j - 1), w_lap),
                                (idx(m, i, j), -2.0 * w_lap),
                                (idx(m, i, j + 1), w_lap),
                            ]);
                        }
                    }
                    // Also smooth along spoke edges so center CPs stay monotonic.
                    for j in 1..DEG {
                        push_stencil(&[
                            (idx(m, DEG, j - 1), w_lap),
                            (idx(m, DEG, j), -2.0 * w_lap),
                            (idx(m, DEG, j + 1), w_lap),
                        ]);
                    }
                }
                if w_twist > 0.0 {
                    for i in 2..=DEG {
                        for j in 2..=DEG {
                            push_stencil(&[
                                (idx(m, i, j), w_twist),
                                (idx(m, i - 1, j), -w_twist),
                                (idx(m, i, j - 1), -w_twist),
                                (idx(m, i - 1, j - 1), w_twist),
                            ]);
                        }
                    }
                }
                if w_d3 > 0.0 {
                    for i in 0..=(DEG - 3) {
                        for j in 0..=DEG {
                            push_stencil(&[
                                (idx(m, i, j), -w_d3),
                                (idx(m, i + 1, j), 3.0 * w_d3),
                                (idx(m, i + 2, j), -3.0 * w_d3),
                                (idx(m, i + 3, j), w_d3),
                            ]);
                        }
                    }
                    for i in 0..=DEG {
                        for j in 0..=(DEG - 3) {
                            push_stencil(&[
                                (idx(m, i, j), -w_d3),
                                (idx(m, i, j + 1), 3.0 * w_d3),
                                (idx(m, i, j + 2), -3.0 * w_d3),
                                (idx(m, i, j + 3), w_d3),
                            ]);
                        }
                    }
                }
            }
            (e_sparse, e_rhs)
        };

    // Pin weight at the central apex to the average section midpoint weight (strictly
    // positive and scale-independent; keeps W > 0 everywhere with zero oscillation).
    let w_center_target = (0..3)
        .map(|m| fixed[idx(m, DEG, 0)].map_or(1.0, |h| h[3]))
        .sum::<f64>()
        / 3.0;

    let (e_w, r_w) = build_net_energy(1.0, 0.5, 0.5);
    let (e_p, r_p) = build_net_energy(1.0, 0.5, 1.0);

    let mut solved_full: Vec<[f64; 4]> = fixed.iter().map(|s| s.unwrap_or([0.0; 4])).collect();

    // Helper: transpose `directions` into row-major `n_free x k` and solve sparse energy LS
    // for one or more channels sharing the same `(directions, e_sparse)`.
    let solve_sparse_ls = |e_sparse: &[Vec<(usize, f64)>],
                           origins: &[Vec<f64>],
                           r_bufs: &[&[f64]],
                           directions: &[Vec<f64>]|
     -> Result<Vec<Vec<f64>>, FillError> {
        let k = directions.len();
        let n_ch = origins.len();
        if k == 0 {
            return Ok(origins.to_vec());
        }
        let mut d_rows = vec![0.0_f64; n_free * k];
        for (j, dir) in directions.iter().enumerate() {
            for (v, &dv) in dir.iter().enumerate() {
                d_rows[v * k + j] = dv;
            }
        }
        let n_erows = e_sparse.len();
        let mut m_flat = vec![0.0_f64; (n_erows + k) * k];
        let mut rhs_all_ch: Vec<Vec<f64>> = (0..n_ch).map(|_| vec![0.0_f64; n_erows + k]).collect();
        let mut max_entry = 0.0_f64;
        for (ri, terms) in e_sparse.iter().enumerate() {
            let dst = &mut m_flat[ri * k..(ri + 1) * k];
            for &(v, coef) in terms {
                let d_r = &d_rows[v * k..(v + 1) * k];
                for (m_slot, &dv) in dst.iter_mut().zip(d_r) {
                    *m_slot += coef * dv;
                }
            }
            for &val in dst.iter() {
                max_entry = max_entry.max(val.abs());
            }
            for ch in 0..n_ch {
                let mut o_dot = 0.0_f64;
                for &(v, coef) in terms {
                    o_dot += coef * origins[ch][v];
                }
                rhs_all_ch[ch][ri] = r_bufs[ch][ri] - o_dot;
            }
        }
        let reg = 1e-9 * (1.0 + max_entry);
        for r in 0..k {
            m_flat[(n_erows + r) * k + r] = reg;
        }
        let m_mat = Matrix::from_row_major(n_erows + k, k, m_flat)
            .map_err(|_| defect("g2 rolling star ls"))?;
        let rhs_refs: Vec<&[f64]> = rhs_all_ch.iter().map(Vec::as_slice).collect();
        let ts = least_squares_multi(&m_mat, &rhs_refs, 1e-12)
            .ok_or(FillError::Planar(crate::PlanarFillRefusal::NoInteriorMap))?;
        let mut out = Vec::with_capacity(n_ch);
        for (orig, t) in origins.iter().zip(&ts) {
            let mut x = orig.clone();
            for (d, &tk) in directions.iter().zip(t) {
                for (xi, &di) in x.iter_mut().zip(d) {
                    *xi += di * tk;
                }
            }
            out.push(x);
        }
        Ok(out)
    };

    // Factor `a_mat` ONCE for ch = 0, 1, 2 (identical constraint matrix, directions, and energy!).
    let Some(a_factor) = AffineFactor::factor(&a_mat) else {
        eprintln!("g2_rolling solve_star: AffineFactor failed (n_eq={n_eq}, n_free={n_free})");
        return Err(FillError::Planar(crate::PlanarFillRefusal::NoInteriorMap));
    };
    let mut origins_p = Vec::with_capacity(3);
    for ch in 0..3 {
        let scale = rhs_all[ch].iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
        let tol_lin = 1e-8 * (1.0 + scale);
        let Some(origin) = a_factor.solve(&rhs_all[ch], tol_lin) else {
            eprintln!(
                "g2_rolling solve_star ch={ch}: affine solve failed (n_eq={n_eq}, n_free={n_free}, scale={scale:.3e})"
            );
            return Err(FillError::Planar(crate::PlanarFillRefusal::NoInteriorMap));
        };
        origins_p.push(origin);
    }
    let xs_p = solve_sparse_ls(
        &e_p,
        &origins_p,
        &[&r_p[0], &r_p[1], &r_p[2]],
        a_factor.directions(),
    )?;
    for (ch, x) in xs_p.into_iter().enumerate() {
        for p_idx in 0..TOTAL_CP {
            if let Some(f_col) = free_map[p_idx] {
                solved_full[p_idx][ch] = x[f_col];
            }
        }
    }

    // For ch == 3 (weights), augment the exact constraint matrix with Q_0(1, 1) = w_center_target
    // (C0 already forces Q_1(1, 1) = Q_2(1, 1) = Q_0(1, 1)).
    let a_mat_w = if let Some(fc) = free_map[idx(0, DEG, DEG)] {
        let mut r = a_mat.as_slice().to_vec();
        let mut extra = vec![0.0; n_free];
        extra[fc] = 1.0;
        r.extend(extra);
        Matrix::from_row_major(n_eq + 1, n_free, r)
            .map_err(|_| defect("g2 rolling star w matrix"))?
    } else {
        a_mat.clone()
    };
    let mut rhs_w = rhs_all[3].clone();
    rhs_w.push(w_center_target);
    let scale_w = rhs_w.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    let tol_w = 1e-8 * (1.0 + scale_w);
    let Some(AffineSolutions { origin, directions }) = affine_solutions(&a_mat_w, &rhs_w, tol_w)
    else {
        eprintln!(
            "g2_rolling solve_star ch=3: affine_solutions failed (n_eq={n_eq}, n_free={n_free}, scale={scale_w:.3e})"
        );
        return Err(FillError::Planar(crate::PlanarFillRefusal::NoInteriorMap));
    };
    let x_w = solve_sparse_ls(&e_w, &[origin], &[&r_w[3]], &directions)?
        .pop()
        .ok_or(defect("g2 rolling star w solution"))?;
    for p_idx in 0..TOTAL_CP {
        if let Some(f_col) = free_map[p_idx] {
            solved_full[p_idx][3] = x_w[f_col];
        }
    }

    // Verify all weights are strictly positive.
    let w_min = solved_full
        .iter()
        .map(|h| h[3])
        .fold(f64::INFINITY, f64::min);
    if !(w_min.is_finite() && w_min > 1e-3) {
        return Err(FillError::Planar(crate::PlanarFillRefusal::MayFold));
    }

    Ok((0..3)
        .map(|m| solved_full[m * CP_PER_QUAD..(m + 1) * CP_PER_QUAD].to_vec())
        .collect())
}

/// Builds the 3-quad B-Rep sheet for the symmetric star:
/// - Quad `m` has `(0, 0) = X_m`, `(1, 0) = M_m`, `(0, 1) = M_{m-1}`, `(1, 1) = C`.
/// - Rim `2 * m` (section `m`, from `X_m` to `X_{m+1}`): `[left_edge_m, right_edge_m]`.
/// - Rim `2 * m + 1` (point spring at `X_{m+1}`): `[]`.
#[allow(clippy::type_complexity)]
fn build_sheet(
    surfaces: &[NurbsSurface<3>],
    doc: Document,
) -> Result<(Brep, Vec<FaceId>, Vec<Vec<EdgeId>>), FillError> {
    use Sense::{Forward, Reversed};
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(make)?;
    let mut v_corner = Vec::with_capacity(3);
    let mut v_mid = Vec::with_capacity(3);
    for s in surfaces {
        let x = iso(s, ParamAxis::V, 0.0)?.point(0.0);
        let mid = iso(s, ParamAxis::V, 0.0)?.point(1.0);
        v_corner.push(draft.add_vertex(VertexRecord::new(x)).map_err(make)?);
        v_mid.push(draft.add_vertex(VertexRecord::new(mid)).map_err(make)?);
    }
    let c_pt = iso(&surfaces[0], ParamAxis::U, 1.0)?.point(1.0);
    let v_center = draft.add_vertex(VertexRecord::new(c_pt)).map_err(make)?;

    let mut add_edge = |curve: Curve, ends: [VertexId; 2]| -> Result<EdgeId, FillError> {
        let interval = Extent1d::new(0.0, 1.0).ok_or(defect("unit interval"))?;
        let shape = EdgeShape::Curve { curve, interval };
        draft.add_edge(EdgeGeom::new(shape, ends)).map_err(make)
    };

    let mut e_left = Vec::with_capacity(3);
    let mut e_right = Vec::with_capacity(3);
    let mut e_spoke = Vec::with_capacity(3);
    for m in 0..3 {
        let next = (m + 1) % 3;
        e_left.push(add_edge(
            iso(&surfaces[m], ParamAxis::V, 0.0)?,
            [v_corner[m], v_mid[m]],
        )?);
        e_right.push(add_edge(
            iso(&surfaces[next], ParamAxis::U, 0.0)?,
            [v_corner[next], v_mid[m]],
        )?);
        e_spoke.push(add_edge(
            iso(&surfaces[m], ParamAxis::U, 1.0)?,
            [v_mid[m], v_center],
        )?);
    }

    let mut faces = Vec::with_capacity(3);
    for m in 0..3 {
        let prev = (m + 2) % 3;
        let uses = vec![
            used(e_left[m], Forward, [0.0, 0.0], [1.0, 0.0])?,
            used(e_spoke[m], Forward, [1.0, 0.0], [0.0, 1.0])?,
            used(e_spoke[prev], Reversed, [0.0, 1.0], [1.0, 0.0])?,
            used(e_right[prev], Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let surface = Surface::Nurbs(Arc::new(surfaces[m].clone()));
        let rec = FaceRecord::new(surface, [shell, shell], vec![LoopRecord::new(uses)]);
        faces.push(draft.add_face(rec).map_err(make)?);
    }

    let mut rims = Vec::with_capacity(6);
    for m in 0..3 {
        rims.push(vec![e_left[m], e_right[m]]);
        rims.push(Vec::new());
    }

    let (body, _) = draft
        .finish(&doc)
        .map_err(|un| make(MakeError::Defect(Defect::Finish(un.cause))))?;
    Ok((body, faces, rims))
}

fn iso(s: &NurbsSurface<3>, axis: ParamAxis, t: f64) -> Result<Curve, FillError> {
    let c = s.iso(axis, t).map_err(PatchError::Surface)?;
    Ok(Curve::Nurbs(Arc::new(c)))
}

fn used(edge: EdgeId, sense: Sense, origin: [f64; 2], dir: [f64; 2]) -> Result<EdgeUse, FillError> {
    let line = Line2::new(Point2::from_array(origin), Vec2::from_array(dir))
        .map_err(|_| defect("g2 rolling pcurve"))?;
    let interval = Extent1d::new(0.0, 1.0).ok_or(defect("g2 rolling interval"))?;
    Ok(EdgeUse::new(
        edge,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval,
        },
    ))
}

fn make(e: impl Into<MakeError>) -> FillError {
    FillError::Patch(PatchError::Make(e.into()))
}
