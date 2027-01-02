// Written for solidcorex. Apache-2.0.
//! The turn mitre of two chamfers or chords on curved supports (row `BL9n`; research 80,
//! `BL9n` as built): where neither face is a plane (so [`crate::corner`]'s line of two
//! planes does not hold), the two faces are their certified nets, and the mitre is the
//! curve the nets meet in, traced by the general intersector. Two net rounds turn the same
//! way (row `BL61`): where the intersector declines (the rounds touch, tangent, where they
//! meet the shared support, a region it cannot prove loop-free), the mitre is the pin's
//! march of the two nets, sampled ([`Owed::RibTrace`], or [`Owed::RibTangentEnd`] at a
//! tangent end).
//!
//! | pin (`fillet_geom/p4.rs`, `blend_corner`) | here |
//! |---|---|
//! | `calc_nx2_vert_fillet_x_fillet`: the two fillet surfaces marched (`srf_srf_intersection`), the `FilletXFillet` edge ending at the curve end nearer the vertex | [`net_mitre`]: [`scx_ssi::general::intersect`] of the two nets (each continued a little past its rims and ends, as its end pieces' polynomials), the branch's arc from the side point to where it crosses the shared support's rails, certified to the resolution's approximation tolerance; where it declines, the march ([`crate::rib_march`]) from the side point to the shared rails' crossing, closing on it as a tangent end (row `BL7s`), sampled; also a cylinder or torus round beside a circle-section net on one plane ([`mixed_round_turn`], blend-corners5 slice 2) |
//! | `blend_corner::exact_mitre_curve`, then the same march, for two chamfers whose faces are analytic | [`exact_mitre`] with [`section`] (row `PF901`): the closed form the two surfaces meet in, else the march |
//! | `calc_rail_limited_fillet_pair` (`fillet_geom/p5.rs`): two chamfers that share no support, each ending on the seam they share and on one of the other's supports | [`stepped_mitre`] (row `PF528`), where one is analytic and the other a net |
//! | a turn whose side rails reach the sharp edge apart: the `FilletXSideFace` edge, one fillet cut by the other's side face | [`exact_side_turn`] for two analytic rounds (row `NP1`) and for two analytic chamfers on a curved support, the deeper a cone and the other's side face a plane ([`chamfer_side_turn`], row `PF1297`), [`stepped_mitre`] for an analytic chamfer and a net, its side face a plane (row `PF962`) or curved (row `PF1192`, `curved_split_end_support`); else refused at the route ([`closes`]): row `BL22b`'s |
//!
//! **Why the nets.** A procedural blend face evaluates as its net (the face *is* the net, the
//! net's gap to the true blend being the face's own recorded bound), so a curve certified on
//! the two nets is certified on the two faces the inserter makes. Continuing each net past its rims
//! and ends (exactly, bit for bit inside: [`scx_nurbs_surface::NurbsSurface::extended`])
//! keeps the mitre's two ends, each on two rails and often at a run's end, off the corners
//! of both boxes at once, which no survey resolves; the rib is then the branch's arc between
//! the side point and its crossing of the shared rail's `v` row, inside both domains.
//!
//! **Closing.** Each side rail runs on until it leaves its support, across the sharp edge;
//! the turn closes where the two side rails leave at one point, within the reach the
//! corner step allows any rail end (four tolerances and the traces' bound). A turn that
//! does not close is the pin's `FilletXSideFace` shape, a later row's.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError, Inversion, Line};
use scx_local::Halted;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, DecisionSite, Owed, Proofs, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::expansion::{self, Expansion};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::{Affine, EFF_ZERO};
use scx_num::trig::Trig;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};
use scx_nurbs::{Approach, NurbsCurve, less_point};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection};
use scx_ssi::general::OnSurface;
use scx_surface::blend::{
    Blend, ExactRound, FeetNear, NetError, Section, SectionMemo, Size, SmoothOrder,
};
use scx_surface::{
    Aim, BlendSurface, Closed, CurveKind, CurveSurfaceHit, Cylinder, Definition, GapError,
    PcurveAim, PcurveError, PcurveFit, PcurveFitError, Plane, Procedural, Short, Surface,
    SurfaceError, SurfaceKind, circle_row_gap, fit_pcurve, pcurve_edge_gap, pcurve_of,
};

use crate::corner::{At, CornerError};
use crate::geom::GeomError;
use crate::pole_fault::over_pole;
use crate::retried::Retried;
use crate::rib_march::Miss;
use crate::split_back::{BLOCK, Meter};
use crate::{BlendFace, Corner, FaceEnd, FaceRail, Plan, Rib, Run, SideGap};

mod closing;
mod one_turn;
pub(crate) mod rail_x;
mod sampled;
pub(crate) mod slight;

/// The traced run of edge `e`.
fn run_of(plan: &Plan, e: EdgeId) -> Option<&Run> {
    plan.run_in_chain(e)
}

/// Whether the round of edge `e` is a net: traced, with no analytic form.
pub(crate) fn is_net(plan: &Plan, e: EdgeId) -> bool {
    run_of(plan, e).is_some_and(|r| r.exact().is_none())
}

/// The foot of `run`'s rail on support `j` at its end at `v`, `at` (row `PF2334`): the end by
/// the edge's own ends (the rails run by its parameter, [`crate::runout::end_at`]), never as
/// the rail end nearer the vertex, which a short piece against its radius or a radius falling
/// steeply away from `v` makes the far one (`L^2 + r_far^2 < r_near^2` on two planes). A
/// closed edge has both its ends at `v`, so there the nearer is the one at `v`.
fn foot_at(body: &Brep, run: &Run, j: usize, v: VertexId, at: Point3) -> Option<Point3> {
    let support = run.blend().supports().get(j)?;
    let t = run.rails().get(j).copied()?;
    let foot = |t: f64| support.surface().point(support.rail().point(t));
    let [p0, p1] = [foot(t[0]), foot(t[1])];
    Some(
        match crate::runout::end_at(body, run.at_vertex(body, v), v) {
            Some(0) => p0,
            None if (p0 - at).length() <= (p1 - at).length() => p0,
            Some(_) | None => p1,
        },
    )
}

/// Whether the turn at `corner` of two chamfers, chords or rounds on curved supports is
/// [`net_mitre`]'s: both runs are nets (no analytic round), and the two rails beside the
/// sharp edge leave their supports at one point, within four tolerances and the runs'
/// bound. Read at the route, off the plan's traces; the solve checks the same ends again.
/// Two nets on one plane support whose side rails reach the sharp edge closer than the
/// pin's corner tolerance ([`corner_tol`]) close too (row `PF4528`): the pin's
/// `adjust_concave_corner_topology` makes its bevel gap only where they are that far apart.
pub(crate) fn closes(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    sides(body, plan, corner).is_some_and(|s| {
        s.exact.iter().all(Option::is_none) && (s.close || (s.merged && s.plane_shared(body)))
    })
}

/// The pin's corner approximation tolerance at a turn of the blended edges `edges`
/// (`SmFilletNx2Corner`'s `m_dThisApproxTol3d`, `fillet_corner/p3.rs` `create`): the
/// tightest of its solvers', each [`crate::insert::TOL_FACTOR`] times how accurately its
/// edge is known, at least the zone ([`crate::chain::accuracy`], as
/// [`crate::insert`]'s band test reads the solvers'). Its `adjust_concave_corner_topology`
/// (`fillet_corner/p2.rs`) keeps the two side rails on one vertex where they reach the
/// sharp edge closer than this, and makes the bevel gap only past it (row `PF4528`).
pub(crate) fn corner_tol(body: &Brep, edges: [EdgeId; 2]) -> f64 {
    edges
        .into_iter()
        .filter_map(|e| body.edge(e))
        .map(|e| crate::insert::TOL_FACTOR * crate::chain::accuracy(body, e))
        .reduce(f64::min)
        .unwrap_or_else(|| crate::insert::TOL_FACTOR * body.resolution().zone().mm())
}

/// Whether the turn at `corner` is two nets' on one plane support whose side rails reach the
/// sharp edge apart (row `PF4342`, pin #31415): the pin's concave corner
/// (`adjust_concave_corner_topology`, its bevel-gap patch), which [`net_side_turn`] solves
/// as it solves a round and a net's. The bottom loop of a smooth loft: the two walls' rails
/// reach the seam between them 1.7e-4 apart at 0.01.
///
/// Rails reaching it closer than the pin's corner tolerance ([`corner_tol`]) are no bevel
/// gap: the pin keeps them on one vertex (row `PF4528`), and [`closes`] takes the turn.
pub(crate) fn nets_side_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    sides(body, plan, corner).is_some_and(|s| {
        !s.close
            && !s.merged
            && s.exact.iter().all(Option::is_none)
            && s.plane_shared(body)
            && s.side.iter().all(|f| body.face(*f).is_some())
    })
}

/// Whether the turn at `corner` is an analytic chamfer's or chord's and a chord-section
/// net's on one plane support whose side rails reach the sharp edge apart (row `PF6829`): a
/// cone cut by a slanted plane that also crosses its base, the cut's edge on the cone and
/// its straight edge on the base chamfered together. The pin's `FilletXSideFace`
/// (`adjust_topology_nx2`, `blend/fillet_corner/p3.rs`) whatever the two faces are;
/// [`net_side_turn`] solves it, as [`chamfer_and_net`] picks it at the solve (row `PF5596`).
pub(crate) fn chamfer_net_side_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let Some(s) = sides(body, plan, corner) else {
        return false;
    };
    let net = match &s.exact {
        [Some(e), None] if chamfer(e) => corner.blended().get(1),
        [None, Some(e)] if chamfer(e) => corner.blended().first(),
        _ => return false,
    };
    !s.close
        && s.plane_shared(body)
        && net
            .and_then(|e| run_of(plan, *e))
            .is_some_and(|r| r.blend().section() == Section::Chord)
}

/// Whether the turn at `corner` of two chamfers or chords with a curved support is solved
/// here: the two rails beside the sharp edge leave their supports at one point, and the two
/// faces are both nets ([`net_mitre`], as [`closes`] reads it), both analytic, one of them
/// a cone or a plane ([`exact_mitre`], row `PF901`), or a net and an analytic chamfer
/// ([`net_mitre`] on the analytic one's own surface, SolidCraft #19691: the pin's
/// `calc_nx2_vert_fillet_x_fillet` meets the two faces whatever they are). A net with an
/// analytic face whose side rails leave apart is [`stepped`]'s where they share none, or
/// share a curved one.
pub(crate) fn chord_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    sides(body, plan, corner).is_some_and(|s| {
        s.close
            && match s.exact {
                [None, None] => true,
                [Some(a), Some(b)] => chamfered([&a, &b]),
                [Some(e), None] | [None, Some(e)] => chamfer(&e),
            }
    })
}

/// Whether the turn at `corner` of two analytic chamfers on one support whose side
/// rails reach the sharp edge apart is [`exact_mitre`]'s side turn ([`exact_side_turn`],
/// row `PF1297`; the pin's `calc_nx2_vert_fillet_x_fillet` with its `FilletXSideFace` edge,
/// which meets the two faces whatever they are): the deeper cut by the other chamfer's side
/// face, a plane. The deeper is a cone, or a plane cut by the cone's side face in a line
/// (row `BL22b`, `chamfer_turn`'s arc and upright set apart, as the pin builds them:
/// [`planes_cut`], [`rail_on_plane`]). SolidCraft #12316's groove: its top arc's
/// chamfer, a cone, and an upright edge's, a plane, both on the groove's cylinder, reach the
/// front top edge 0.012 apart at 0.5 (the plane chamfer's equal distances are chords on the
/// cylinder); the cone runs on to the front face and is cut by it on a generator
/// ([`side_cut`]). On a plane support the shallower's side face may be a cylinder that cuts
/// the deeper, a plane, in an ellipse (row `PF8166`: the mouth of a slot in a post, its top
/// edge's chamfer cut by the post's wall past the upright's;
/// [`crate::corner`]'s side turn of two planes).
pub(crate) fn chamfer_side_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let Some(s) = sides(body, plan, corner) else {
        return false;
    };
    let [Some(ea), Some(eb)] = &s.exact else {
        return false;
    };
    // the deeper, the one whose side rail reaches the sharp edge further out, is cut by the
    // other's side face
    let (deep, side) = if s.further > 0.0 {
        (ea, s.side[1])
    } else {
        (eb, s.side[0])
    };
    let cuts = match body.face(side).map(scx_brep::Face::surface) {
        Some(Surface::Plane(_)) => true,
        Some(Surface::Cylinder(_)) => matches!(deep, ExactRound::Plane(_)) && s.plane_shared(body),
        _ => false,
    };
    !s.close && chamfer(ea) && chamfer(eb) && s.shared[0] == s.shared[1] && cuts
}

/// Whether one of two analytic faces is a cone or a plane: a chord's or a chamfer's. The one
/// circular round that is a cone is a varying one between two planes, and a turn it is at has
/// no curved support.
pub(crate) fn chamfered(faces: [&ExactRound; 2]) -> bool {
    faces.into_iter().any(chamfer)
}

/// Whether the turn at `corner` is a crossed one (row `PF35`, the pin's regular 4x2 bevel
/// corner, `make_nx2_corner_topology`): two rounds that share no support, at a vertex of
/// two other edges, each between one support of either round. Each rail then meets the
/// other round's across one of the other edges, and [`crate::corner::mitre`] pairs them so.
pub(crate) fn crossed(body: &Brep, corner: &Corner) -> bool {
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        fs.try_into().ok()
    };
    let ([a, b], [x, y]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let (Some(fa), Some(fb)) = (faces(*a), faces(*b)) else {
        return false;
    };
    if fa.iter().any(|f| fb.contains(f)) {
        return false;
    }
    [*x, *y].into_iter().all(|e| {
        faces(e).is_some_and(|[p, q]| {
            (fa.contains(&p) && fb.contains(&q)) || (fa.contains(&q) && fb.contains(&p))
        })
    })
}

/// Whether the turn at `corner` is [`stepped_mitre`]'s: an analytic chamfer's and a net's,
/// whose supports beside one of the vertex's other edges are one surface and beside the other
/// are the net's side face (row `PF528`, a [`crossed`] turn), or which share a curved support
/// and whose rails leave apart across the one sharp edge (row `PF962`). The net's side face
/// may be a plane or curved (row `PF1192`): [`stepped_mitre`] cuts the analytic chamfer with
/// its own surface either way. Two chamfer nets so placed (row `PF1192` a, the pin's
/// `calc_rail_limited_fillet_pair`) are stepped too, the one split read from their ends.
/// The analytic face may be a round's too (row `PF2459`: a torus round on the cove beside a
/// round net on the slope, #23831's stand-in rounded): the pin's limited pair takes any
/// section, and so does [`stepped_mitre`].
/// At a [`crossed`] turn an analytic face is one only where it is the one kept: its side rail
/// ends farther from the vertex than the net's.
pub(crate) fn stepped(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    if let Some(s) = sides(body, plan, corner) {
        let plane = |f: &FaceId| {
            body.face(*f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        let net_side = match &s.exact {
            [Some(_), None] => &s.side[1],
            // two nets (row `PF1192` a): which one is split is [`stepped_mitre`]'s, read from
            // their side rails' ends (the pin's `adjust_topology_nx2`); each has a side face
            [None, Some(_) | None] => &s.side[0],
            _ => return false,
        };
        return !s.close
            && s.shared[0] == s.shared[1]
            && !plane(&s.shared[0])
            && body.face(*net_side).is_some();
    }
    let [a, b] = corner.blended() else {
        return false;
    };
    if !crossed(body, corner) {
        return false;
    }
    let (Some(a), Some(b)) = (run_of(plan, *a), run_of(plan, *b)) else {
        return false;
    };
    let (exact, net) = match (a.exact(), b.exact()) {
        (None, Some(_)) => (b, a),
        // two nets (row `PF1192` a): which one's rails are split is [`stepped_mitre`]'s, read
        // from their ends (the pin's `adjust_topology_nx2`)
        (Some(_) | None, None) => (a, b),
        _ => return false,
    };
    let Some([i, j]) = one_surface(body, exact.faces(), net.faces()) else {
        return false;
    };
    // off a shared support [`stepped_mitre`] runs the split face's rail on over its net, and it
    // splits the face whose side rail ends nearer the vertex ([`split_of`]): an analytic round
    // that ends nearer than the net has none to run on over, so the turn is not this one
    if exact.exact().is_some() {
        let v = corner.vertex();
        let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
            return false;
        };
        let reach = |run: &Run, k: usize| foot_at(body, run, k, v, at).map(|p| (p - at).length());
        let (Some(kept), Some(split)) = (reach(exact, 1 - i), reach(net, 1 - j)) else {
            return false;
        };
        if !(kept > split + body.resolution().approx().mm()) {
            return false;
        }
    }
    net.faces().get(1 - j).and_then(|f| body.face(*f)).is_some()
}

/// The NURBS wall two nets' stepped turn at `corner` shares (row `PF7233`): both runs nets,
/// their side rails leaving apart across the one sharp edge ([`stepped`]). `None` for any other
/// turn.
pub(crate) fn nets_on_a_wall(body: &Brep, plan: &Plan, corner: &Corner) -> Option<FaceId> {
    let s = sides(body, plan, corner)?;
    let [shared, other] = s.shared;
    (shared == other
        && s.exact.iter().all(Option::is_none)
        && body
            .face(shared)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
        && stepped(body, plan, corner))
    .then_some(shared)
}

/// Which of the supports `a` and which of `b` lie on one surface ([`on_one`]): the only such
/// pair, else `None`.
fn one_surface(body: &Brep, a: [FaceId; 2], b: [FaceId; 2]) -> Option<[usize; 2]> {
    let mut found = None;
    for (i, f) in a.into_iter().enumerate() {
        for (j, g) in b.into_iter().enumerate() {
            if on_one(body, f, g) && found.replace([i, j]).is_some() {
                return None;
            }
        }
    }
    found
}

/// Whether faces `f` and `g` are proved to lie on one surface: one record, or two cylinders
/// no further apart over both faces than the approximation tolerance.
pub(crate) fn on_one(body: &Brep, f: FaceId, g: FaceId) -> bool {
    let (Some(f), Some(g)) = (body.face(f), body.face(g)) else {
        return false;
    };
    if f.surface() == g.surface() {
        return true;
    }
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (f.surface(), g.surface()) else {
        return false;
    };
    let (Some(bf), Some(bg)) = (f.bounding_box(), g.bounding_box()) else {
        return false;
    };
    let corners = || bf.corners().into_iter().chain(bg.corners());
    a.sense() == b.sense() && cylinders_apart(a, b, corners()) <= body.resolution().approx().mm()
}

/// At least as far as a point of either cylinder stands from the other, over the heights that
/// `about` spans on the first's axis: the difference of the radii, and the furthest the axes
/// are apart across the first. That is at an end of the heights, a distance from a line having
/// no greatest value inside a span; the span is a radius longer each way, for the feet of the
/// points on the other axis.
fn cylinders_apart(a: &Cylinder, b: &Cylinder, about: impl Iterator<Item = Point3>) -> f64 {
    let (o, u) = (a.frame().origin(), a.frame().z().as_vec());
    let (p, w) = (b.frame().origin(), b.frame().z().as_vec());
    let cos = u.dot(w).abs();
    if !(cos > 0.8) {
        return f64::INFINITY;
    }
    let (lo, hi) = about.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
        let h = u.dot(q - o);
        (lo.min(h), hi.max(h))
    });
    let r = a.radius().mm().max(b.radius().mm());
    let off = |h: f64| (o + u * h - p).cross(w).length() / cos;
    (a.radius().mm() - b.radius().mm()).abs() + off(lo - r).max(off(hi + r))
}

/// Whether the analytic face `f` is a chamfer's or a chord's: a cone or a plane.
const fn chamfer(f: &ExactRound) -> bool {
    matches!(f, ExactRound::Cone(_) | ExactRound::Plane(_))
}

/// Whether the turn at `corner` is [`exact_mitre`]'s (row `NP1`, the pin's
/// `calc_nx2_vert_fillet_x_fillet`): two analytic rounds on one curved support (not a
/// plane: [`plane_turn`]'s and [`side_face_turn`]'s there), whose rails beside the sharp
/// edge either leave their supports at one point, as [`closes`] reads it, or leave apart
/// where one round is a cylinder and the other's side face a plane, which cuts it
/// ([`exact_side_turn`]), or where both are tori (row `PF1887`: two concave rounds at a
/// convex crease on a sphere, the deeper cut by the shallower's side face, the shallower's
/// side rail run on round its circle to the deeper); or a cylinder and a torus on one plane support whose rails leave
/// apart, the torus cut by the cylinder's side face, a plane; or two tori on one plane
/// support (row `PF1595`: a half torus's flat rim and a notch's top arc, a boss's rim and a
/// notch's), met as on a curved support: where their side rails leave at one point, the two
/// rounds marched ([`exact_mitre`]); where they leave apart, the deeper cut by the
/// shallower's side face, a plane or a quadric ([`exact_side_turn`], the cut marched as the
/// pin marches every side face).
pub(crate) fn exact_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let Some(s) = sides(body, plan, corner) else {
        return false;
    };
    let [Some(ea), Some(eb)] = s.exact else {
        return false;
    };
    let curved = s.shared[0] == s.shared[1]
        && body
            .face(s.shared[0])
            .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)));
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let cut = (matches!(ea, ExactRound::Cylinder(_)) && plane(s.side[1]))
        || (matches!(eb, ExactRound::Cylinder(_)) && plane(s.side[0]));
    // on a plane support, a cylinder and a torus whose rails leave apart, the torus cut by
    // the cylinder's side face, a plane (the pin's D prism; equal ones meeting at one point
    // are [`plane_turn`]'s)
    let flat = s.shared[0] == s.shared[1] && plane(s.shared[0]);
    let torus_cut = match (&ea, &eb) {
        (ExactRound::Cylinder(_), ExactRound::Torus(_)) => plane(s.side[0]),
        (ExactRound::Torus(_), ExactRound::Cylinder(_)) => plane(s.side[1]),
        _ => false,
    };
    // two tori on a plane support (row `PF1595`): the pin's `calc_nx2_vert_fillet_x_fillet`
    // meets the two rounds whatever they are, and its `FilletXSideFace` cuts the deeper by
    // the shallower's side face whatever that is
    let tori = matches!((&ea, &eb), (ExactRound::Torus(_), ExactRound::Torus(_)));
    (curved && (s.close || cut || tori)) || (flat && !s.close && torus_cut) || (flat && tori)
}

/// The two runs at a sharp-1 turn read beside its sharp edge: each run's analytic form,
/// the support it shares with the other and its side face (the one beside the sharp edge),
/// and whether their two side rails leave their supports at one point, within four
/// tolerances and the runs' bound.
struct Sides {
    exact: [Option<ExactRound>; 2],
    shared: [FaceId; 2],
    side: [FaceId; 2],
    close: bool,
    /// Whether the two side rails leave their supports closer than the pin's corner
    /// tolerance ([`corner_tol`]), both runs circle-section rounds: its concave corner keeps
    /// them on one vertex (row `PF4528`). Chords and chamfers keep the bevel-gap patch
    /// ([`nets_side_turn`]): on the two-circle loft's bottom loop at 0.05 their nets meet
    /// 1.5e-4 off the side point, which no trace from it reaches (row `PF4528` slice 2).
    merged: bool,
    /// How much further from the vertex the first side rail's end is than the second's.
    further: f64,
}

impl Sides {
    /// Whether the two runs share one support, and it is a plane.
    fn plane_shared(&self, body: &Brep) -> bool {
        self.shared[0] == self.shared[1]
            && body
                .face(self.shared[0])
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    }
}

fn sides(body: &Brep, plan: &Plan, corner: &Corner) -> Option<Sides> {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return None;
    };
    let at = body.vertex(v).map(scx_brep::Vertex::point)?;
    let sharp = body.edge(*s)?;
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let tol = body.resolution().approx().mm();
    let mut bound = 0.0_f64;
    let mut rounds = true;
    let mut read = Vec::with_capacity(2);
    for e in [*a, *b] {
        let run = run_of(plan, e)?;
        bound = bound.max(run.reaching(tol, run.bound()));
        rounds &= run.blend().section() == Section::Circle;
        let j = run.faces().iter().position(|f| beside.contains(f))?;
        // the rail's end at the vertex
        let end = foot_at(body, run, j, v, at)?;
        read.push((
            end,
            run.exact(),
            *run.faces().get(1 - j)?,
            *run.faces().get(j)?,
        ));
    }
    let reach = 4.0 * tol + bound;
    let [(pa, ea, sa, fa), (pb, eb, sb, fb)] = read.as_slice() else {
        return None;
    };
    Some(Sides {
        exact: [ea.clone(), eb.clone()],
        shared: [*sa, *sb],
        side: [*fa, *fb],
        close: (*pa - *pb).length() <= reach,
        merged: rounds && (*pa - *pb).length() < corner_tol(body, [*a, *b]),
        further: (*pa - at).length() - (*pb - at).length(),
    })
}

/// Whether the turn at `corner` is a mitre of an analytic round and a constant-radius net
/// round (circle or smooth section) on one support (blend-corners5 slice 2; a curved one, row
/// `PF1631`: the end round of a cone rib beside its root torus on a frustum): a D boss's base
/// where the line's round is a cylinder and the far wall's (an ellipse's or a spline's
/// extrusion) a net. The pin's `calc_nx2_vert_fillet_x_fillet` meets the two faces whatever
/// they are; where their side rails leave at one point [`net_mitre`] meets them, the net
/// first and the analytic round on its own surface, as it meets a net and an analytic chamfer
/// (#19691); where they leave apart, [`net_side_turn`] (the pin's `FilletXSideFace`: the box
/// in a torus, an upright round beside a torus round, row `PF1144`). So too where that support
/// runs on smoothly from the one round's face into the other's at the turn (row `PF7802`, pin
/// #37495: a flat top running on into a round just where the wall below turns), as two nets
/// there ([`closes`]), where the rib is the line on both rounds ([`slight`]).
pub(crate) fn mixed_round_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let Some(s) = sides(body, plan, corner) else {
        return false;
    };
    let round = |e: &ExactRound| matches!(e, ExactRound::Cylinder(_) | ExactRound::Torus(_));
    let net = match s.exact {
        [Some(e), None] if round(&e) => corner.blended().get(1),
        [None, Some(e)] if round(&e) => corner.blended().first(),
        _ => return false,
    };
    (s.shared[0] == s.shared[1] || (s.close && corner.slight()))
        && net.and_then(|e| run_of(plan, *e)).is_some_and(|r| {
            matches!(
                r.blend().section(),
                Section::Circle | Section::Smooth { .. }
            )
        })
}

/// The surface the general intersector reads for a net face (its net, which the face
/// evaluates as) and its domain, of a net shared with the next faces ([`own_part`]) the
/// face's own part.
pub(crate) fn net_of(f: &BlendFace) -> Result<(Surface, Extent2d), CornerError> {
    let bad = CornerError::NotNet { edge: f.lead() };
    let Surface::Procedural(p) = &f.surface else {
        return Err(bad);
    };
    let Definition::Blend(_) = p.definition() else {
        return Err(bad);
    };
    let net = p.net();
    Ok((
        Surface::Nurbs(Arc::new(net.clone())),
        own_part(f, net.domain()),
    ))
}

/// Box `d` of face `f`'s net cut back to the face where it joins the next on the same net (row
/// `PF7705`), as an end face's cut is (`own_part` in [`crate::geom`]): a group's net round a closed
/// profile runs on past both its corners, so its two ends lie over each other there and the mitre
/// at one corner was met on the other's part. A net of the face's own ends at its joins, so is
/// left whole.
fn own_part(f: &BlendFace, d: Extent2d) -> Extent2d {
    let [r, _] = &f.rails;
    let us = [r.over.min(), r.over.max()].map(|t| r.on_blend.point(t).x);
    let (mut lo, mut hi) = (d.x_min(), d.x_max());
    for (k, end) in f.ends.iter().enumerate() {
        if !matches!(end, FaceEnd::Join { .. }) {
            continue;
        }
        let (u, other) = if k == 0 {
            (us[0], us[1])
        } else {
            (us[1], us[0])
        };
        if u < other {
            lo = lo.max(u);
        } else {
            hi = hi.min(u);
        }
    }
    Extent1d::new(lo, hi)
        .filter(|x| x.length() > 0.0)
        .map_or(d, |x| d.with_x_interval(x))
}

/// Net `s` cut to box `d` where it runs on past it, on the same parameters (row `PF9238`): the
/// surface a corner's feet are read on. A net round a closed profile runs on past both its
/// corners, so it covers the start of its sections twice, a turn apart. A foot is the nearest over
/// the whole surface, whichever copy that is found on ([`Surface::invert`]), and a mitre's two ends
/// were placed a turn from each other: no march joined them. Held to `d`, a point has one place.
/// Any other surface, and a net that ends where `d` does, is as it is.
///
/// # Errors
///
/// [`CornerError::Shape`] where the net does not cut there.
// perf: a net's rows cut at one or two lines, only where a face shares its net with the next
fn held_to(s: Surface, d: &Extent2d) -> Result<Surface, CornerError> {
    let Surface::Nurbs(n) = &s else {
        return Ok(s);
    };
    let whole = n.domain();
    match whole.intersect(*d) {
        Some(part) if part != whole => n
            .restrict(&part)
            .map(|n| Surface::Nurbs(Arc::new(n)))
            .map_err(|_| CornerError::Shape),
        _ => Ok(s),
    }
}

/// Net `s` continued over box `d`, each line past its end as its end piece's polynomial.
pub(crate) fn widen(s: &Surface, d: Extent2d) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    n.extended(d).ok().map(|n| Surface::Nurbs(Arc::new(n)))
}

/// The `v` row of rail `r` on its net (its pcurve there is the line `v = const`).
fn row(r: &FaceRail) -> Option<f64> {
    match &r.on_blend {
        Curve2::Line(l) => Some(l.origin().y),
        _ => None,
    }
}

/// The box `d` widened by `k` of its `v` span past both rails' rows, and by `k / 8` of its
/// `u` span past both ends: the mitre's ends, each on two rails and often at a run's end,
/// are then no corner of both boxes at once, which no survey resolves. The two nets take
/// different `k`, so their boxes' rims do not cross the mitre at one point either.
pub(crate) fn beyond(d: &Extent2d, k: f64) -> Option<Extent2d> {
    d.expanded_vec(Vec2::new(0.125 * k * d.x_length(), k * d.y_length()))
}

/// Box `d` on `surface` held, in each periodic direction where it spans more than a period,
/// to the one period about `at` (row `PF5457`), on the chart of the round's rails: `at` is
/// its side rail's end at the corner, where the mitre starts. Where `d` is a face's box
/// ([`face_box`]) widened by [`beyond`], a round run nearly a whole turn about its axis (a
/// rim round on a drum cut by one flat) spans past the turn, so covers points of its
/// surface twice: the certified intersector met the round continued past its far end where
/// it crosses the other round again, on two turns at once, and refused the corner
/// `Unresolved`. One period covers each point of the surface once. The mitre runs from the
/// side point `at` to the shared rails' crossing at the same corner, so lies inside unless
/// it runs half a turn from `at`; a branch cut at the window's edge reaches its two ends on
/// no one branch, so is refused ([`traced_mitre`]), never misread. A direction a period or
/// less is left as it is ([`crate::geom::padded_in_period`] leaves a raw box already a period
/// or longer padded: here the limit is taken on the final box, after every widening).
fn in_turn_about(surface: &Surface, d: &Extent2d, at: Point2) -> Option<Extent2d> {
    let dm = surface.domain();
    let hold = |period: Option<f64>, i: Extent1d, c: f64| match period {
        Some(p) if i.length() > p => {
            Extent1d::new(i.min().max(c - 0.5 * p), i.max().min(c + 0.5 * p))
        }
        _ => Some(i),
    };
    Some(Extent2d::from_intervals(
        hold(dm.u.period(), d.x_interval(), at.x)?,
        hold(dm.v.period(), d.y_interval(), at.y)?,
    ))
}

/// The point on rail `r`'s pcurve at its end nearer `p` in space: the rail's end at the
/// corner `p` is at ([`in_turn_about`]).
fn corner_end(r: &FaceRail, p: Point3) -> Point2 {
    let (lo, hi) = (r.over.min(), r.over.max());
    let near_lo = (r.curve.point(lo) - p).length() <= (r.curve.point(hi) - p).length();
    r.on_blend.point(if near_lo { lo } else { hi })
}

/// [`in_turn_about`] for the net of face `f`, whose own parameters do not repeat: where its spine
/// closes on itself and `d` spans more than a turn of it, one turn that holds `at` (row `PF1992`,
/// [`one_turn::one_turn`]). The net of a chamfer run nearly round a torus's rim covers the first
/// of its sections twice once its ends are carried on, and the intersector's branch between the
/// two chamfers was read on the far copy: the face's loop then crossed from one to the other and
/// its area had the wrong sign.
fn in_spines_turn(f: &BlendFace, d: Extent2d, at: Point2, zone: f64) -> Extent2d {
    blend_of(f)
        .and_then(|b| one_turn::one_turn(b, d.x_interval(), at.x, zone))
        .map_or(d, |u| Extent2d::from_intervals(u, d.y_interval()))
}

/// [`beyond`] held at the net's `u` ends `held` marks (`[min, max]`): an end where the face's
/// run ran out at a limit point of its sections (a turn's run-on that stalled, row `PF3781`,
/// [`held_ends`]) is not continued, its end pieces shrinking toward that point, whose
/// polynomials past it run wild; the run already reaches past the vertex there.
fn beyond_held(d: &Extent2d, k: f64, held: [bool; 2]) -> Option<Extent2d> {
    let w = beyond(d, k)?;
    let (u, wu) = (d.x_interval(), w.x_interval());
    let lo = if held[0] { u.min() } else { wu.min() };
    let hi = if held[1] { u.max() } else { wu.max() };
    Some(Extent2d::from_intervals(
        Extent1d::new(lo, hi)?,
        w.y_interval(),
    ))
}

/// Per `u` end of face `f`'s net (`[min, max]`), whether its run ran out there at a stall
/// ([`crate::trace::Run::stall`]): any stalled end, whether the plan settled it at a turn of
/// two rounds (row `PF3781`), through a roll-on (row `PF1602`) or to an End (`Rims::to_ends`).
fn held_ends(plan: &Plan, f: &BlendFace) -> [bool; 2] {
    let Some(run) = run_of(plan, f.lead()) else {
        return [false; 2];
    };
    let ends = [run.stall(0).is_some(), run.stall(1).is_some()];
    if f.against { [ends[1], ends[0]] } else { ends }
}

/// The parameter in `[from, to]` of a branch where its pcurve `on` reaches row `v`, by
/// bisection from `from` (on one side of the row) toward `to` (on the other); `None` where
/// the two are on one side.
fn reach_row(on: &Curve2, v: f64, from: f64, to: f64) -> Option<f64> {
    let g = |t: f64| on.point(t).y - v;
    let (mut lo, mut hi) = (from, to);
    let s = g(lo);
    if !(s * g(hi) <= 0.0) {
        return None;
    }
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if g(mid) * s > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Where a branch from parameter `tx` (over `dom`) reaches row `v` of net box `d` on its
/// pcurve `on`: the bisection toward whichever end lies past the row ([`reach_row`]); or the
/// branch's end nearer the row where the row is an edge of `d` (a net not widened past that
/// rail, [`toward_end`]), since a branch of the box cannot pass it, or where that end lies on
/// the row to rounding ([`EFF_ZERO`] of the box's rows). The second is the branch ending at
/// the rails' crossing itself, where the two nets touch and the intersector's branches meet
/// (row `PF5935`: the torus less a box, all sixteen cut curves rounded 0.5, where the end
/// stood `2.3e-15` short of the row on one of the four mirror-image corners). The caller
/// proves the end on both shared rails in 3D.
fn row_crossing(on: &Curve2, v: f64, d: &Extent2d, tx: f64, dom: Extent1d) -> Option<f64> {
    let ends = [dom.min(), dom.max()];
    if let Some(t) = ends.into_iter().find_map(|end| reach_row(on, v, tx, end)) {
        return Some(t);
    }
    let rows = d.y_interval();
    let off = |t: f64| (on.point(t).y - v).abs();
    let [a, b] = ends;
    let near = if off(a) <= off(b) { a } else { b };
    let on_edge = v == rows.min() || v == rows.max();
    (on_edge || off(near) <= EFF_ZERO * rows.length()).then_some(near)
}

/// A branch's end on the shared rails ([`traced_mitre`]): where the branch (its curve, its
/// pcurve `on_a` on A, from `tx` over `dom`) reaches A's shared row `row` of box `d`
/// ([`row_crossing`]), and that point's feet on the two shared rails, `(tc, ta, tb)`; `None`
/// where the row is not reached or the point stands past `reach` from either rail in 3D (a
/// row reached in parameter alone, by rounding, is not a crossing; row `PF5935`).
///
/// # Errors
///
/// [`rail_foot`]'s.
fn crossing_on_rails(
    (curve, on_a, tx, dom): (&Curve, &Curve2, f64, Extent1d),
    (row, d): (f64, &Extent2d),
    rails: [&FaceRail; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64, f64)>, CornerError> {
    let Some(tc) = row_crossing(on_a, row, d, tx, dom) else {
        return Ok(None);
    };
    let c = curve.point(tc);
    let (ta, da) = rail_foot(rails[0], c, budget, stop)?;
    let (tb, db) = rail_foot(rails[1], c, budget, stop)?;
    Ok((da <= reach && db <= reach).then_some((tc, ta, tb)))
}

/// Box `d` widened along `u` past its end `k` alone, by [`beyond`]'s share `k8 / 8` of its
/// `u` span: a net side turn's mitre lies past the large round's run end at the corner (the
/// pin meets the rounds' whole surfaces, `calc_nx2_vert_fillet_x_fillet`), never past its
/// far end, nor past its rails' rows, where a rational net's continued weights can turn
/// negative (row `PF1631`); the mitre's end on the shared rail is then on the box's edge
/// ([`row_crossing`]).
fn toward_end(d: &Extent2d, k: usize, share: f64) -> Option<Extent2d> {
    let u = d.x_interval();
    let du = 0.125 * share * u.length();
    let u = if k == 0 {
        Extent1d::new(u.min() - du, u.max())
    } else {
        Extent1d::new(u.min(), u.max() + du)
    }?;
    Some(Extent2d::from_intervals(u, d.y_interval()))
}

/// The run `over` of a circle or ellipse taken on past its end `k` by `by` radians, or by as much
/// as keeps what is stored to at most half a turn more and one turn in all: far from 0 the new
/// end is rounded by more than the sum is, so it is stepped back until both hold. `over` itself
/// where nothing is left to add, never less.
fn round_itself(over: Extent1d, k: usize, by: f64) -> Option<Extent1d> {
    use core::f64::consts::PI;
    let (start, end) = if k == 0 {
        (over.max(), over.min())
    } else {
        (over.min(), over.max())
    };
    let way = if k == 0 { -1.0 } else { 1.0 };
    let d = by.min(PI).min(TAU - over.length());
    // the differences below are rounded too: strictly under, so the true ones are at most the turn
    let fits = |to: f64| (to - end) * way < PI && (to - start) * way < TAU;
    let ulp = f64::EPSILON * start.abs().max(end.abs()).max(TAU);
    let to = (0..8)
        .map(|n| end + way * (d - f64::from(n) * ulp))
        .find(|to| fits(*to))
        .filter(|to| (to - end) * way > 0.0);
    match to {
        None => Some(over),
        Some(to) if k == 0 => Extent1d::new(to, start),
        Some(to) => Extent1d::new(start, to),
    }
}

/// Side rail `rail` run on past its end `k` by about the arc length `by` (the pin meets the
/// rounds' whole surfaces, and its side surface is continued, row `PF1631`), with its run: a
/// NURBS curve past its knots at that end, as its end piece's polynomial; a line along itself
/// by `by` exactly (the pin's plane widened as a plane, `extend_concave_side_surface`, #31415:
/// a side rail on a plane is a line, and the side plane continued holds it continued; row
/// `PF4327`); a circle or ellipse round itself, the cut of an analytic round or chamfer on
/// that plane (row `PF10810`); otherwise as it is.
///
/// # Errors
///
/// [`CornerError::Shape`] where the continued curve's weights leave the pin's limits.
fn run_on_side(rail: &FaceRail, k: usize, by: f64) -> Result<(Curve, Extent1d), CornerError> {
    use scx_nurbs::extend_by::{Continuation, Reach};
    use scx_nurbs::proportion::CurveEnd;
    if let Curve::Line(l) = &rail.curve {
        let d = by / l.direction().length();
        let over = if k == 0 {
            Extent1d::new(rail.over.min() - d, rail.over.max())
        } else {
            Extent1d::new(rail.over.min(), rail.over.max() + d)
        }
        .ok_or(CornerError::Shape)?;
        return Ok((rail.curve.clone(), over));
    }
    // a circle or ellipse goes on round itself, at most half a turn (past that it comes back
    // toward the corner from behind) and never over its own start
    if matches!(&rail.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        let end = if k == 0 {
            rail.over.min()
        } else {
            rail.over.max()
        };
        let speed = rail.curve.jet::<1>(end, Approach::Above).d[0].length();
        let over = round_itself(rail.over, k, by / speed).ok_or(CornerError::Shape)?;
        return Ok((rail.curve.clone(), over));
    }
    let Curve::Nurbs(n) = &rail.curve else {
        return Ok((rail.curve.clone(), rail.over));
    };
    let side = if k == 0 {
        CurveEnd::Start
    } else {
        CurveEnd::End
    };
    let longer = n
        .extended_by_length(Reach::Absolute(by), side, Continuation::Polynomial)
        .map_err(|_| CornerError::Shape)?;
    let e = longer.domain();
    let over = if k == 0 {
        Extent1d::new(e.min(), rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), e.max())
    }
    .ok_or(CornerError::Shape)?;
    Ok((Curve::Nurbs(Arc::new(longer)), over))
}

/// Face `f`'s rails as (on the support it shares with `g`, the other); `None` where it
/// shares none, or both.
fn pair<'f>(f: &'f BlendFace, g: &BlendFace) -> Option<(&'f FaceRail, &'f FaceRail)> {
    let [r0, r1] = &f.rails;
    let on = |r: &FaceRail| g.rails.iter().any(|q| q.face == r.face);
    match (on(r0), on(r1)) {
        (true, false) => Some((r0, r1)),
        (false, true) => Some((r1, r0)),
        _ => None,
    }
}

/// [`pair`] at the turn at vertex `v`: where both of `f`'s rails lie on faces `g` has a rail
/// on too, the closed Turn (row `PF1930`, pin #2349: one closed edge meeting itself at an
/// angle, split in two, so both halves run between the same two supports), the rail beside
/// the turn's sharp edge is the one on the face of the seam at `v` ([`seam_face_at`]). The
/// pin's closed Turn reads that seam's edge use as the corner's side edge and the other
/// support as the face the round meets itself on (`SmFilletNx1ClosedCorner::MakeCornerTopology`).
fn pair_at<'f>(
    body: &Brep,
    v: VertexId,
    seams: &[EdgeId],
    f: &'f BlendFace,
    g: &BlendFace,
) -> Option<(&'f FaceRail, &'f FaceRail)> {
    if let Some(p) = pair(f, g) {
        return Some(p);
    }
    let [r0, r1] = &f.rails;
    let on = |r: &FaceRail| g.rails.iter().any(|q| q.face == r.face);
    if r0.face == r1.face {
        return None;
    }
    if !on(r0) && !on(r1) {
        return split_pair(body, seams, f, g);
    }
    if !on(r0) || !on(r1) {
        return None;
    }
    let side = seam_face_at(body, v)?;
    if r1.face == side {
        Some((r0, r1))
    } else if r0.face == side {
        Some((r1, r0))
    } else {
        None
    }
}

/// [`pair`] across a split of the shared support at a turn (row `PF5210`: a post's side split
/// where its rim meets a gable's ridge): `f`'s rail on the one face of the two that one of the
/// turn's `seams` ([`crate::Corner::turn_seams`], smooth) splits the support into, `g`'s
/// rail on the other, as the pin's
/// supports are its surfaces (`calc_nx2_vert_fillet_x_fillet` crosses the rails there), and
/// its other rail; `None` where no such pair is, or both are.
fn split_pair<'f>(
    body: &Brep,
    seams: &[EdgeId],
    f: &'f BlendFace,
    g: &BlendFace,
) -> Option<(&'f FaceRail, &'f FaceRail)> {
    let [r0, r1] = &f.rails;
    let split = |r: &FaceRail| {
        seams.iter().filter_map(|&e| body.edge(e)).any(|e| {
            let mut fins = e.fins().map(|fin| fin.face);
            let (Some(x), Some(y)) = (fins.next(), fins.next()) else {
                return false;
            };
            g.rails
                .iter()
                .any(|q| (x, y) == (r.face, q.face) || (y, x) == (r.face, q.face))
        })
    };
    match (split(r0), split(r1)) {
        (true, false) => Some((r0, r1)),
        (false, true) => Some((r1, r0)),
        _ => None,
    }
}

/// The face of the seam edge at vertex `v` (an edge with both its fins on one face), where
/// the vertex's seams lie on exactly one face; `None` otherwise.
fn seam_face_at(body: &Brep, v: VertexId) -> Option<FaceId> {
    let mut found = None;
    for e in body.edges() {
        if e.start().id() != v && e.end().id() != v {
            continue;
        }
        let mut fins = e.fins().map(|fin| fin.face);
        let (Some(x), Some(y), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        if x == y && found.replace(x).is_some_and(|seen| seen != x) {
            return None;
        }
    }
    found
}

/// Whether the faces at `a` and `b` lie on no one support face (a stepped turn's pair,
/// [`stepped`]: two of their supports on one surface at most, row `PF528`).
pub(crate) fn share_no_support(
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    Ok(!fa
        .rails
        .iter()
        .any(|r| fb.rails.iter().any(|q| q.face == r.face)))
}

/// Whether faces `a` and `b` have their rails on the two faces of one of the turn's `seams`
/// (row `PF5210`, [`split_pair`]): a support they share, split.
///
/// # Errors
///
/// [`CornerError::Faces`] where a face is missing.
pub(crate) fn split_shared(
    body: &Brep,
    seams: &[EdgeId],
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    Ok(split_pair(body, seams, fa, fb).is_some())
}

pub(crate) fn face(all: &[Vec<BlendFace>], at: At) -> Result<&BlendFace, CornerError> {
    all.get(at.0)
        .and_then(|f| f.get(at.1))
        .ok_or(CornerError::Faces)
}

/// The foot of `p` on `rail` within its run, and its distance: a foot past the run's ends
/// (or a turn round) is the nearer end's ([`Curve::foot_within`], row `PF1492`), so the
/// distance is the gap to the rail as it runs, the one its trim ([`trim`]) leaves.
pub(crate) fn rail_foot(
    rail: &FaceRail,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), CornerError> {
    let run_on;
    let curve = match run_curve(rail)? {
        Some(c) => {
            run_on = c;
            &run_on
        }
        None => &rail.curve,
    };
    match curve.invert_within(p, Some(&rail.over), budget, stop) {
        Ok(i) => {
            let f = curve.foot_within(&rail.over, p, i);
            Ok((f.at, f.distance))
        }
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// A NURBS rail's curve continued over its run where the run passes its knots (an exact
/// round's rail run on past its trace, row `PF1631`), as its end pieces' polynomials
/// ([`scx_nurbs::NurbsCurve::extended`]): its inversion keeps to the knots, so a foot past
/// them would be the knots' end. `None` where the curve covers the run.
///
/// # Errors
///
/// [`CornerError::Shape`] where the continued curve's weights are not all positive.
pub(crate) fn run_curve(rail: &FaceRail) -> Result<Option<Curve>, CornerError> {
    let Curve::Nurbs(n) = &rail.curve else {
        return Ok(None);
    };
    let d = n.domain();
    if rail.over.min() >= d.min() && rail.over.max() <= d.max() {
        return Ok(None);
    }
    n.extended(rail.over)
        .map(|c| Some(Curve::Nurbs(Arc::new(c))))
        .map_err(|_| CornerError::Shape)
}

/// The foot of `p` on `curve`, and its distance.
pub(crate) fn curve_foot(
    curve: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), CornerError> {
    match curve.invert_within(p, None, budget, stop) {
        Ok(Inversion::Inside(f) | Inversion::Outside(f)) => Ok((f.at, f.distance)),
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// Moves rail end `k` of `rail` to spine parameter `t`, inside its run (a net's rail cannot
/// run past its trace), and rebuilds its pcurve on the support where that is closed-form.
/// The pcurve on the net is its `v` row whatever the run.
pub(crate) fn trim(
    body: &Brep,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    let t = t.clamp(rail.over.min(), rail.over.max());
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    if rail.closed_form {
        let support = body.face(rail.face).ok_or(bad)?.surface();
        rail.on_support = match pcurve_of(&rail.curve, support, over, res) {
            Ok(on) => on,
            // a spline rail on a spline support (a loft's wall, row `PF4342`) has no closed
            // form to rebuild, but its pcurve over the longer run holds over the shorter one:
            // the pin trims the edge's interval alone
            Err(PcurveError::NoClosedForm { .. })
                if rail.over.contains_value(over.min(), 0.0)
                    && rail.over.contains_value(over.max(), 0.0) =>
            {
                rail.on_support.clone()
            }
            Err(e) => return Err(over_pole(support, &rail.curve, res, e)),
        };
    }
    rail.over = over;
    Ok(())
}

/// Whether `rail` is a closed-form line or circle on its support, which runs on past its
/// traced run exactly: the pin's corner meets the rounds' whole surfaces
/// (`calc_nx2_vert_fillet_x_fillet`'s `srf_srf_intersection`) and ends each rail at the
/// mitre's end wherever that lies along it, not only within the trace's reach past the
/// vertex.
fn exact_runs_on(rail: &FaceRail) -> bool {
    rail.closed_form && matches!(rail.curve, Curve::Line(_) | Curve::Circle(_))
}

/// [`trim`] for a rail that [`exact_runs_on`]: end `k` moved to spine parameter `t` wherever it
/// lies along the curve (a circle's within one turn of the run's other end), its pcurves on
/// the support rebuilt there.
fn run_on_to(
    body: &Brep,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    // a circle's end taken within one turn of the run's other end, on the side it ends
    let t = match rail.curve.domain().period() {
        Some(period) if k == 0 => rail.over.max() - (rail.over.max() - t).rem_euclid(period),
        Some(period) => rail.over.min() + (t - rail.over.min()).rem_euclid(period),
        None => t,
    };
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    let support = body.face(rail.face).ok_or(bad)?.surface();
    rail.on_support = pcurve_of(&rail.curve, support, over, res)
        .map_err(|e| over_pole(support, &rail.curve, res, e))?;
    rail.over = over;
    Ok(())
}

/// Trims rail end `k` of a net round's `rail` (no closed-form line, row `PT12`) to its foot
/// of `want`, a setback section's end on it, within `reach`; rebuilds its pcurves there. The
/// foot is the rail's own (a net's rail is its trace's), so the section's end and the rail's
/// agree to `reach` as a line rail's plane cut does; its pcurve on the net, the `v` row by
/// the same parameter, holds over the shorter run. Gives the rail's new end.
///
/// # Errors
///
/// [`CornerError::Apart`] where the foot is farther than `reach`; [`CornerError::Trim`],
/// [`CornerError::Shape`], [`CornerError::Pcurve`], [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_net_to(
    body: &Brep,
    rail: &mut FaceRail,
    k: usize,
    want: Point3,
    reach: f64,
    res: Resolution,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, CornerError> {
    let (t, d) = rail_foot(rail, want, budget, stop)?;
    if !(d <= reach) {
        return Err(CornerError::Apart { gap: d });
    }
    // the pcurve on the net is its `v` row by the same parameter: the shorter run keeps it
    trim(body, rail, k, t, res, edge)?;
    Ok(rail.curve.point(t))
}

/// [`trim_net_to`] for a rail of an analytic round on its `surface` (row `PF898`): its foot of
/// `want` within its run, a circle's in the run's period, and its pcurves rebuilt there.
///
/// # Errors
///
/// As [`trim_net_to`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_exact_to(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    want: Point3,
    reach: f64,
    res: Resolution,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (t, d) = rail_foot(rail, want, budget, stop)?;
    if !(d <= reach) {
        return Err(CornerError::Apart { gap: d });
    }
    trim(body, rail, k, in_run(rail, t), res, edge)?;
    rebuild_on_blend(rail, surface, res)
}

/// The rib of `curve` over `over` on net face `f` (row `PT12`): its pcurve on the net the
/// face evaluates as ([`net_of`]), the same points at the same `uv`, fitted within the
/// approximation tolerance and certified span by span where no closed form holds (a Gⁿ
/// section on a Gⁿ round's net), as the insert fits a net rib's use.
///
/// # Errors
///
/// [`CornerError::NotNet`] for a face that is not a net; [`CornerError::Pcurve`] where the
/// fit is refused; [`CornerError::Exhausted`] and [`CornerError::Stopped`].
pub(crate) fn rib_on_net(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, CornerError> {
    let (net, _) = net_of(f)?;
    let (on_blend, stands) = held_on_net(&net, curve, over, res, budget, stop)?;
    Ok(Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend,
        on_face: None,
        sampled: None,
        stands: Some(stands),
        standoff: None,
        corner: None,
    })
}

/// The pcurve of `curve` over `over` on the NURBS surface `net`, as [`rib_on_net`] takes it,
/// and how far its image stands from the curve, proved over all of `over`: a fit's own bound,
/// and [`form_stands`]'s for a closed form, which is of a row within the tolerance of the
/// curve, not only of the curve itself.
///
/// # Errors
///
/// [`rib_on_net`]'s, but [`CornerError::NotNet`].
fn held_on_net(
    net: &Surface,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve2, Length), CornerError> {
    let aim = PcurveAim::within(res.approx().mm());
    let missed = || {
        CornerError::Pcurve(PcurveError::NoClosedForm {
            curve: CurveKind::of(curve),
            surface: SurfaceKind::of(net),
        })
    };
    match fit_pcurve(curve, net, over, aim, res, budget, stop) {
        Ok(PcurveFit::Exact(pc)) => {
            let stands = form_stands(net, &pc, curve, over, res, budget, stop)?;
            Ok((pc, stands))
        }
        // the aim's proofs are `Prove`: the bound is proved span by span
        Ok(PcurveFit::Fitted(f)) => Ok((f.curve(), Length::from_mm(f.bound))),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(missed()),
    }
}

/// How far `curve` stands from the image of its closed-form pcurve `pc` on the NURBS surface
/// `net`, at most, proved over all of `over`: never nothing, as no form here is shown to be of
/// the curve itself, only of a row within the tolerance of it.
///
/// A circle's form is a control row's, bounded from its points ([`circle_row_gap`]). Any other's
/// is searched ([`pcurve_edge_gap`]), to [`scx_surface::NEAR`] of the tolerance, with both moved
/// to the curve's middle ([`beside`]). Neither bound grows with the distance from the origin.
///
/// # Errors
///
/// [`CornerError::Pcurve`] where no finite bound is proved; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
// perf: a circle's row is read again for its distance, one more bound of a three-point arc and no
// search; a line's or a spline's is a copy of the net and one certified gap (row PF6400)
fn form_stands(
    net: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Length, CornerError> {
    if let Some(gap) = circle_row_gap(curve, pc, net, over, res) {
        return Ok(gap);
    }
    let unproved = || {
        CornerError::Pcurve(PcurveError::NoClosedForm {
            curve: CurveKind::of(curve),
            surface: SurfaceKind::of(net),
        })
    };
    let (net, curve, moved) = beside(net, curve, over).ok_or_else(unproved)?;
    let upper = lift_upper(&net, pc, &curve, over, res, budget, stop)?;
    let upper = (upper + moved) * (1.0 + f64::EPSILON);
    if !upper.is_finite() {
        return Err(unproved());
    }
    Ok(Length::from_mm(upper))
}

/// How far `curve` stands from the image of `pc` on `surface` at most, searched over `over` to
/// [`scx_surface::NEAR`] of the tolerance; infinite where no bound is proved.
fn lift_upper(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CornerError> {
    let aim = Aim::Width(scx_surface::NEAR * res.approx().mm());
    match pcurve_edge_gap(surface, pc, curve, &over, aim, budget, stop) {
        Ok(b) => Ok(b.upper()),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(CornerError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(CornerError::Stopped),
        Err(GapError::Undecided { reached, .. }) => Ok(reached.upper()),
        Err(_) => Ok(f64::INFINITY),
    }
}

/// The NURBS surface `net` and `curve`, a line or a spline, moved together so that the curve's
/// middle over `over` is the origin, and at most how much the move's rounding changes their
/// distance at a parameter: the sum of how far each lies from its exact place. The stored
/// numerators are moved, never made again from the points ([`NurbsSurface::less`],
/// [`NurbsCurve::less`]): far from the origin the rounding of a stored `w P` is all of a small
/// distance, and the moved net would be another one. A line's origin moves and its direction
/// stays. `None` for another kind of curve, or an overflow.
fn beside(net: &Surface, curve: &Curve, over: Extent1d) -> Option<(Surface, Curve, f64)> {
    let mid = curve.point(f64::midpoint(over.min(), over.max()));
    let c = [mid.x, mid.y, mid.z];
    let Surface::Nurbs(n) = net else {
        return None;
    };
    let (curve, on_curve) = match curve {
        Curve::Line(l) => {
            let o = l.origin();
            let (to, off) = less_point([o.x, o.y, o.z], None, c);
            let by = Affine::translation(Point3::ORIGIN - mid);
            let (moved, _) = curve.transformed(&by).ok()?;
            let Curve::Line(m) = &moved else {
                return None;
            };
            if m.origin() != Point3::from(to) || m.direction() != l.direction() {
                return None;
            }
            (moved, off)
        }
        Curve::Nurbs(k) => {
            let (moved, off) = k.less(c).ok()?;
            (Curve::Nurbs(Arc::new(moved)), off)
        }
        _ => return None,
    };
    let (net, on_net) = n.less(c).ok()?;
    let moved = (on_curve + on_net).next_up();
    moved
        .is_finite()
        .then(|| (Surface::Nurbs(Arc::new(net)), curve, moved))
}

/// Solves the turn mitre at `v` of two net faces `[a, b]` (the module docs): the nets'
/// intersection, from the crossing of their rails on the shared support to the point where
/// their side rails leave across the sharp edge, ends both faces as their one rib; each
/// rail is trimmed to its end of it. Answers the proof owed where the rib is the march's
/// after the intersector declined ([`traced_or_marched`]: [`Owed::ScxRetry`], RD48), for the
/// caller to note on its operation; `None` otherwise.
///
/// `within` is how far apart the side rails' ends may stand and still close: `reach`, or the
/// pin's corner tolerance ([`corner_tol`]) for two nets on one plane support (row
/// `PF4528`). `line` where the plan reads the turn as [`slight`]'s ([`Corner::slight`]).
///
/// # Errors
///
/// [`CornerError::NotNet`] for a face that is not a net; [`CornerError::Apart`] where the
/// side rails end apart; [`CornerError::Trace`] where the intersector refuses or no branch
/// joins the two ends certified to the resolution's approximation tolerance, and the march
/// finds no rib between them either ([`marched_mitre`]); [`CornerError::SectionMitre`] for
/// two circle-section rounds on one plane support whose section mitre is not proved;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn net_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    seams: &[EdgeId],
    [a, b]: [At; 2],
    (reach, within): (f64, f64),
    line: bool,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    proofs: Proofs,
) -> Result<Vec<Owed>, CornerError> {
    // the net first: the rib ends on its shared rail's row; an analytic chamfer beside it
    // is read on its own surface over its face's box (SolidCraft #19691)
    let [a, b] = if face(all, a)?.exact.is_some() {
        [b, a]
    } else {
        [a, b]
    };
    let ([xa, xb], on_edge) = side_ends_on_edge(body, v, seams, all, [a, b], reach, budget, stop)?;
    let gap = (xa - xb).length();
    if !(gap <= within) {
        return Err(CornerError::Apart { gap });
    }
    // row PF4528: side rails apart past the reach but within the pin's corner tolerance
    // (`adjust_concave_corner_topology` keeps them on one vertex) meet at the first's
    // crossing of the sharp edge, the pin's `SM_FV_RAIL_X_EDGEUSE` vertex
    // (`calc_rail_int_edgeuse`, its first fillet geometry's rail), the other rail's end a
    // gap from it that its vertex records
    let one_vertex = !(gap <= reach);
    // row PF12665: the first is the round that leaves the sharp edge nearer the corner,
    // whichever was picked first. Its crossing lies on both rounds; the other's lies past the
    // first one's rail, where its net ends
    let from = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let other_first = one_vertex
        && !line
        && face(all, b)?.exact.is_none()
        && (xb - from).length() < (xa - from).length();
    let ([a, b], [xa, xb]) = if other_first {
        ([b, a], [xb, xa])
    } else {
        ([a, b], [xa, xb])
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sa, da) = net_of(fa)?;
    // each face's rails as (shared support, beside the sharp edge)
    let (Some((a0, a1)), Some((b0, b1))) = (
        pair_at(body, v, seams, fa, fb),
        pair_at(body, v, seams, fb, fa),
    ) else {
        return Err(CornerError::Faces);
    };
    let x = if one_vertex { xa } else { xa + (xb - xa) * 0.5 };
    // the decision site TwoPointDirect (rows PF4598, PF4656), chosen up front: under Sample
    // the pin's upright gate on the section mitre (`section_pair`) and its two-point trace
    // before any intersector; under Prove and Defer the section mitre wherever it applies,
    // proved or refused, then the certified intersector
    let pin = pin_route(proofs);
    let pair = section_pair(
        body,
        [fa, fb],
        [a0, b0],
        [a1, b1],
        // the pin's upright gate where its side point is the first rail's crossing (row
        // PF4528), and on the pin's route (rows PF4598, PF4656)
        one_vertex || pin,
        x,
        budget,
        stop,
    )?;
    let leaning = matches!(pair, Pair::Leaning);
    // the pin's order: two circle-section rounds on one plane take the section mitre,
    // proved or refused (#23151), read on the two rounds over their own nets, as the pin
    // holds its trims in each round's natural domain (`section_mitre_curve`,
    // `held_in_domain`): no net is continued for it (row PF5198: a round whose radius nears
    // its wall's tightest radius has an end piece whose continuation runs wild, millions of
    // mm out, so the continued net's certified foot was only to a relative gap of that
    // size, the rib's pcurve jumped and the mitre was refused). The others, the
    // intersector over the nets continued past their rails and ends, as before.
    let Retried {
        value:
            Mitre {
                curve,
                over,
                on: [on_a, on_b],
                ts: [ts_a, ts_b],
                sampled,
                stands,
            },
        retried,
    } = if let Pair::Taken(sections, from) = pair {
        let (sb, db) = net_of(fb)?;
        let nets = Nets {
            s: [&sa, &sb],
            d: [da, db],
            rails: [[a0, a1], [b0, b1]],
            row_a: row(a0).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?,
            x,
            proofs,
            body,
            radius: one_radius([fa, fb]),
            touching: touches_support(fa) && touches_support(fb),
            slow: false,
            v,
            edges: [fa, fb].map(|f| f.at_vertex(body, v)),
        };
        Retried::owing_none(
            section_mitre(
                &nets,
                &sections,
                from,
                [true, true],
                reach,
                res,
                budget,
                stop,
            )?
            .map_err(|reason| CornerError::SectionMitre { reason })?,
        )
    } else {
        let da = beyond(&da, 0.25).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
        let sa = widen(&sa, da).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
        let da = in_spines_turn(fa, da, corner_end(a1, x), res.zone().mm());
        let sa = held_to(sa, &da)?;
        let (sb, db) = if fb.exact.is_some() {
            let db = face_box(fb)
                .and_then(|d| beyond(&d, 0.375))
                .and_then(|d| in_turn_about(&fb.surface, &d, corner_end(b1, x)));
            (fb.surface.clone(), db.ok_or(CornerError::Shape)?)
        } else {
            let (sb, db) = net_of(fb)?;
            let db = beyond(&db, 0.375).ok_or_else(|| CornerError::NotNet { edge: fb.lead() })?;
            let wide = widen(&sb, db).ok_or_else(|| CornerError::NotNet { edge: fb.lead() })?;
            let db = in_spines_turn(fb, db, corner_end(b1, x), res.zone().mm());
            (held_to(wide, &db)?, db)
        };
        let row_a = row(a0).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
        let nets = Nets {
            s: [&sa, &sb],
            d: [da, db],
            rails: [[a0, a1], [b0, b1]],
            row_a,
            x,
            proofs,
            body,
            radius: one_radius([fa, fb]),
            touching: touches_support(fa) && touches_support(fb),
            slow: false,
            v,
            edges: [fa, fb].map(|f| f.at_vertex(body, v)),
        };
        // a slight turn just where the shared support bends: the line on both rounds (row
        // PF7802, the pin's `line_on_both_fillets`), chosen by the plan, no trace before it
        if line {
            slight::mitre(&nets, [fa, fb], reach, res, budget, stop)?
        } else {
            // a leaning pair on the pin's route, the pin's two-point trace first; the others,
            // the intersector. Row PF5256: so too a pair whose shared rails lie on the two
            // pieces of a split support (a turn seam, row PF5210): the pin's rails hit the split
            // edge there (`RailXEdgeuse`) and its `srf_srf_intersection` traces the rib between
            // the two fillet vertices (`two_pnts_intersection`); the intersector's branch is cut
            // on A's shared row, which the nets cross nearly tangent past A's piece, so its end
            // there stands off the crossing along the split (by 2.7e-4 mm at 3 degrees)
            let split = a0.face != b0.face;
            // rows PF6005, PF6006: two rounds that both touch the shared support along their rails
            // meet tangentially where those cross, an end the intersector meets as a valley of
            // the two nets (a sphere's two rim rounds at a groove's tip) and does not trace: on
            // the pin's route, the pin's march between the side point and its X (the one ball
            // both hold, [`rail_x`]), as the kept round of a stepped mitre reads its crossing off
            // the rails (row PF3781). Chosen from the faces up front.
            let route = if one_rail(&nets) {
                MitreRoute::March
            } else if pin && (leaning || split || nets.touching) {
                MitreRoute::Pin
            } else {
                MitreRoute::Certified
            };
            traced_or_marched(&nets, route, reach, res, budget, stop)?
        }
    };
    let first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        pair_at(body, v, seams, f, g).is_some_and(|(shared, _)| core::ptr::eq(shared, r0))
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sh_a, sh_b) = (first(fa, fb), first(fb, fa));
    // the pin's one side vertex at the side edge (`RailXEdgeuse`): sampled side rails end
    // on it at their crossing `x`, each within its bound; certified ones end there already,
    // but where they reach the edge apart within the corner tolerance (`one_vertex`)
    let sampled_side = on_edge && (fa.sampled.is_some() || fb.sampled.is_some());
    // row PF7802: at a slight turn the rib ends on the first's shared rail, and the second's
    // reaches the split up to the corner tolerance from there
    let split_x = line.then(|| a0.curve.point(ts_a[0]));
    for (at, shared_first, ts, on_blend) in [(a, sh_a, ts_a, on_a), (b, sh_b, ts_b, on_b)] {
        let f = all
            .get_mut(at.0)
            .and_then(|f| f.get_mut(at.1))
            .ok_or(CornerError::Faces)?;
        let edge = f.lead();
        // an analytic face's rails: their pcurves on it rebuilt over the shorter run
        let exact = f.exact.is_some().then(|| f.surface.clone());
        let [r0, r1] = &mut f.rails;
        let (shared, side) = if shared_first { (r0, r1) } else { (r1, r0) };
        for (rail, t) in [(shared, ts[0]), (side, ts[1])] {
            match &exact {
                Some(surface) => {
                    trim(body, rail, at.2, in_run(rail, t), res, edge)?;
                    rebuild_on_blend(rail, surface, res)?;
                }
                None => trim(body, rail, at.2, t, res, edge)?,
            }
        }
        // the second link's side rail ending on the first's crossing (row PF4528, certified
        // or sampled), or a sampled side rail standing off the edge (row PF1955)
        let on_side = (one_vertex && at == b) || (sampled_side && f.sampled.is_some());
        if let Some(meet) = f.meet.get_mut(at.2) {
            let [m0, m1] = meet;
            let (shared, side) = if shared_first { (m0, m1) } else { (m1, m0) };
            if on_side {
                *side = Some(x);
            }
            if at == b && split_x.is_some() {
                *shared = split_x;
            }
        }
        if let Some(e) = f.ends.get_mut(at.2) {
            *e = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib: Rib {
                    grown: None,
                    curve: curve.clone(),
                    over,
                    on_blend,
                    on_face: None,
                    sampled: sampled.clone(),
                    stands,
                    standoff: None,
                    corner: None,
                },
            };
        }
    }
    Ok(retried)
}

/// Each sampled net face's net taken again where an end of the face is trimmed within the
/// approximation tolerance past a joint of its net (row PF4480): the joint held as the
/// net's end there ([`scx_surface::blend::BlendNet::held_at`]), so the net has no break just short of the
/// face's end. A ruled support's old boundary (row PF1955) is a knot line the rails cross;
/// where a mitre trims a face a hair past it, the sliver of net between the joint and the
/// face's end leaves the face's edges at the corner undecided against its neighbours. The
/// pin's net, over the face's run, has no joint there. A net that does not take it again is
/// kept as it is.
///
/// The face's ribs were measured on the net it had: each that says how far it stands off it
/// ([`Rib::stands`]) is measured again on the new one, and says the larger. Where no bound is
/// proved there, the face keeps the net its ribs were measured on.
///
/// # Errors
///
/// [`Stopped`] where the stop flag is set.
pub(crate) fn hold_end_joints(
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Stopped> {
    for f in all.iter_mut().flatten() {
        for k in 0..2 {
            hold_end_joint(plan, f, k, res, budget, stop)?;
        }
    }
    Ok(())
}

/// [`hold_end_joints`] at face `f`'s end `k`.
fn hold_end_joint(
    plan: &Plan,
    f: &mut BlendFace,
    k: usize,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Stopped> {
    if f.exact.is_some() {
        return Ok(());
    }
    let Surface::Procedural(p) = &f.surface else {
        return Ok(());
    };
    let Definition::Blend(s) = p.definition() else {
        return Ok(());
    };
    let net = s.base();
    if s.across().is_some() || (net.sampled().is_none() && net.deferred().is_none()) {
        return Ok(());
    }
    let start = k == 0;
    let ends = f
        .rails
        .each_ref()
        .map(|r| if start { r.over.min() } else { r.over.max() });
    let [e0, e1] = ends;
    let end = if start { e0.min(e1) } else { e0.max(e1) };
    let near = |t: f64| {
        f.rails
            .iter()
            .zip(ends)
            .any(|(r, e)| (r.curve.point(t) - r.curve.point(e)).length() <= res.approx().mm())
    };
    let past = net
        .joints()
        .iter()
        .map(scx_surface::blend::NetJoint::t)
        .filter(|&t| if start { t < end } else { t > end })
        .filter(|&t| near(t));
    let Some(t) = (if start {
        past.reduce(f64::max)
    } else {
        past.reduce(f64::min)
    }) else {
        return Ok(());
    };
    let stations = run_of(plan, f.lead()).map_or(&[][..], Run::stations);
    let held = match net.held_at(t, start, stations, budget, stop) {
        Ok(n) => n,
        Err(NetError::Stopped) => return Err(Stopped),
        Err(_) => return Ok(()),
    };
    let Ok(placed) = BlendSurface::placed(held, s.place(), s.flip()) else {
        return Ok(());
    };
    let Ok(p) = Procedural::new(Definition::Blend(placed)) else {
        return Ok(());
    };
    let had = core::mem::replace(&mut f.surface, Surface::Procedural(Arc::new(p)));
    match stand_again(f, res, budget, stop) {
        Ok(ends) => {
            f.ends = ends;
            Ok(())
        }
        Err(CornerError::Stopped) => Err(Stopped),
        Err(_) => {
            f.surface = had;
            Ok(())
        }
    }
}

/// Face `f`'s ends, each rib and cut that says how far it stands off the face's surface saying
/// at least how far it stands off the one the face has now.
///
/// # Errors
///
/// Those of [`slight::off_stored`].
// perf: one certified gap for each such rib of a face whose net was taken again, else none
fn stand_again(
    f: &BlendFace,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[FaceEnd; 2], CornerError> {
    let mut ends = f.ends.clone();
    for end in &mut ends {
        if let FaceEnd::SideCut { ribs, off, .. } = end {
            let ([_, cut], [on_blend, _]) = (&**ribs, off);
            if let Some(had) = on_blend {
                let now =
                    slight::off_stored(f, &cut.on_blend, &cut.curve, cut.over, res, budget, stop)?;
                *had = had.max(now);
            }
        }
        for rib in end.ribs_mut() {
            if let Some(had) = rib.stands {
                let now =
                    slight::off_stored(f, &rib.on_blend, &rib.curve, rib.over, res, budget, stop)?;
                rib.stands = Some(Length::from_mm(had.mm().max(now)));
            }
        }
    }
    Ok(ends)
}

/// The ends at the turn of the rails beside the sharp edge of the faces at `a` and `b`
/// at vertex `v` (each face's rail not on the support the two share, [`pair_at`]).
///
/// # Errors
///
/// [`CornerError::Faces`] where a face is missing or the two share no one support.
pub(crate) fn side_ends(
    body: &Brep,
    v: VertexId,
    seams: &[EdgeId],
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<[Point3; 2], CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((_, a1)), Some((_, b1))) = (
        pair_at(body, v, seams, fa, fb),
        pair_at(body, v, seams, fb, fa),
    ) else {
        return Err(CornerError::Faces);
    };
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    Ok([end(a1, a.2), end(b1, b.2)])
}

/// [`side_ends`] read where the pin reads them: on the side edge. Where the two side rails
/// lie on the two faces of one edge at `v` (the pin's `RailXEdgeuse` corner vertex, made by
/// topology in `FilletCorner::create`'s side loop), each end is its foot on that edge, as the
/// pin's `adjust_topology_nx2` (`fillet_corner/p3.rs`) reads each rail's crossing: by its
/// parameter on the side edge, evaluated on the edge's curve, the two compared against the
/// tolerance to choose the mitre (one crossing) or the split end (two). A rail end that
/// stands off the edge (a sampled rail, within its bound, row `PF1955`) is read at its
/// crossing along the edge, not by its stand-off across it; a certified rail ends on the
/// edge and reads the same either way. Only an end within `reach` of its foot, plus its
/// rail's bound (the most a sampled rail stands off its support, row `PF4480`), crosses the
/// edge there: one farther off (a rail run on past the edge's end onto its face continued, the
/// pin's side-face turn, row `PF1631`) has no crossing on it, and reads as its own end, not as
/// the edge's end its foot is clamped to. Where no one edge at `v` has the two side rails'
/// faces (they share a face, or no edge joins them), the rails' own ends, as [`side_ends`].
/// The flag says whether both were read on the side edge: a choice of the turn's shape, not a
/// proof that either rail ends there ([`ends_on_side_edge`]).
///
/// # Errors
///
/// As [`side_ends`]; [`CornerError::Exhausted`] and [`CornerError::Stopped`] from the foot
/// search on a NURBS side edge; [`CornerError::Shape`] where it has no foot.
pub(crate) fn side_ends_on_edge(
    body: &Brep,
    v: VertexId,
    seams: &[EdgeId],
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<([Point3; 2], bool), CornerError> {
    let ends = side_ends(body, v, seams, all, [a, b])?;
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((_, a1)), Some((_, b1))) = (
        pair_at(body, v, seams, fa, fb),
        pair_at(body, v, seams, fb, fa),
    ) else {
        return Err(CornerError::Faces);
    };
    let Some((curve, interval)) = side_edge_at(body, v, [a1.face, b1.face]) else {
        return Ok((ends, false));
    };
    // a rail stands off its support, and so off the side edge on it, by at most its bound
    let off = |r: &FaceRail| reach + r.bound.filter(|b| b.is_finite()).unwrap_or(0.0);
    let mut on_edge =
        |p: Point3, within: f64| match curve.invert_within(p, Some(&interval), budget, stop) {
            Ok(i) => {
                let foot = curve.foot_within(&interval, p, i).point;
                Ok(((foot - p).length() <= within).then_some(foot))
            }
            Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
            Err(CurveError::Stopped) => Err(CornerError::Stopped),
            Err(_) => Err(CornerError::Shape),
        };
    let [xa, xb] = ends;
    match (on_edge(xa, off(a1))?, on_edge(xb, off(b1))?) {
        (Some(fa), Some(fb)) => Ok(([fa, fb], true)),
        (fa, fb) => Ok(([fa.unwrap_or(xa), fb.unwrap_or(xb)], false)),
    }
}

/// Whether side rail `rail` ends at its end `k` on the side edge `edge` (row `PF6368`), read on
/// its support: the point its support pcurve ends at stands within `reach` of the trimmed edge.
/// How far the rail's own curve stands off that point is another matter, held apart to `reach`
/// and the rail's bound: the bound is the rail's distance from its support, and none of it is
/// room along the support toward the edge. A rail that ends short of the edge, or runs past
/// it or past its end, does not end on it.
///
/// # Errors
///
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`] from the foot search on a NURBS side
/// edge; [`CornerError::Shape`] where it has no foot.
fn ends_on_side_edge(
    rail: &FaceRail,
    k: usize,
    support: &Surface,
    (curve, interval): (&Curve, &Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    let t = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    let on_support = support.point(rail.on_support.point(t));
    let lift = reach + rail.bound.filter(|b| b.is_finite()).unwrap_or(0.0);
    if !((rail.end_point(k) - on_support).length() <= lift) {
        return Ok(false);
    }
    match curve.invert_within(on_support, Some(interval), budget, stop) {
        Ok(i) => {
            let foot = curve.foot_within(interval, on_support, i).point;
            Ok((foot - on_support).length() <= reach)
        }
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// The curve and interval of the one edge at vertex `v` between faces `[f, g]` (two different
/// faces, one fin on each); `None` where there is none or more than one.
fn side_edge_at(body: &Brep, v: VertexId, [f, g]: [FaceId; 2]) -> Option<(Curve, Extent1d)> {
    if f == g {
        return None;
    }
    let mut found = None;
    for e in body.edges() {
        if e.start().id() != v && e.end().id() != v {
            continue;
        }
        let mut fins = e.fins().map(|fin| fin.face);
        let (Some(x), Some(y), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        if !((x == f && y == g) || (x == g && y == f)) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if found.replace((curve.clone(), *interval)).is_some() {
            return None;
        }
    }
    found
}

/// Whether one of the faces at `a` and `b` is a cylinder or torus round and the other a
/// net round (circle or smooth section; [`mixed_round_turn`]'s pair).
pub(crate) fn round_and_net(all: &[Vec<BlendFace>], [a, b]: [At; 2]) -> Result<bool, CornerError> {
    let round = |f: &BlendFace| {
        matches!(
            f.exact,
            Some(ExactRound::Cylinder(_) | ExactRound::Torus(_))
        )
    };
    let net = |f: &BlendFace| {
        f.exact.is_none()
            && matches!(&f.surface, Surface::Procedural(p) if matches!(
                p.definition(),
                Definition::Blend(b) if matches!(
                    b.base().blend().section(),
                    Section::Circle | Section::Smooth { .. }
                )
            ))
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    Ok((round(fa) && net(fb)) || (net(fa) && round(fb)))
}

/// Whether one of the faces at `a` and `b` is an analytic chamfer or chord (a plane or a cone)
/// and the other a chord-section net (row `PF5596`): a chamfer whose setbacks are held at
/// every station is built as its net ([`crate::kept`]), so at a sharp corner of a closed rim
/// where one link is held (a smooth run bending past a round) and the next keeps its
/// own plane, the two meet as an analytic face and a net. Where they share a plane support
/// and their side rails reach the sharp edge apart, the pin's `FilletXSideFace`
/// (`adjust_topology_nx2`, `blend/fillet_corner/p3.rs`) cuts the deeper by the other's side
/// face, whatever the two faces are: [`net_side_turn`].
pub(crate) fn chamfer_and_net(
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let analytic = |f: &BlendFace| f.exact.as_ref().is_some_and(chamfer);
    let net = |f: &BlendFace| {
        f.exact.is_none()
            && matches!(&f.surface, Surface::Procedural(p) if matches!(
                p.definition(),
                Definition::Blend(b) if b.base().blend().section() == Section::Chord
            ))
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    Ok((analytic(fa) && net(fb)) || (net(fa) && analytic(fb)))
}

/// Solves the turn at `v` of a cylinder or torus round and a circle-section net round on
/// one plane support whose side rails reach the sharp edge apart (row `PF1144`; the pin's
/// `FilletXSideFace`, `blend/fillet_corner/p2.rs`, its cut
/// `fillet_geom::calc_fillet_int_side_face`), as [`crate::corner`]'s `side_turn` solves
/// two cylinders'; and two nets' on one plane support ([`nets_side_turn`], row `PF4342`, the
/// pin's bevel-gap patch at a concave corner, #31415). The pin's order: of the two side rails' ends on the sharp edge, the
/// farther from the vertex is the large round's, the nearer the small one's.
///
/// - The small round's side rail ends where it meets the large round (the pin's
///   `FilletXFillet` vertex, on both rounds and the small one's side face), proved
///   ([`scx_surface::intersect_curve`]).
/// - The two rounds meet in the mitre from their shared rails' crossing to that point, as
///   [`net_mitre`] meets them: the intersector, certified, else the march, sampled.
/// - The large round's side rail keeps its end on the sharp edge, and the large round is
///   cut by the small one's side face from the mitre's end to it: the pin's march of the
///   two surfaces ([`crate::corner::side_march`]), sampled and owed its certificate
///   ([`Owed::SideFaceTurn`]).
///
/// The small round ends on the mitre alone; the large one on the mitre and the cut
/// ([`FaceEnd::SideCut`]). Answers the proof owed where the mitre is the march's after the
/// intersector declined ([`traced_or_marched`]: [`Owed::ScxRetry`], RD48); `None` otherwise.
///
/// # Errors
///
/// [`CornerError::Apart`] where the small round's side rail does not meet the large round
/// or the march finds no cut; [`CornerError::Trace`] where neither the intersector nor the
/// march finds the mitre; [`CornerError::Faces`], [`CornerError::NotNet`],
/// [`CornerError::Shape`], [`CornerError::Trim`], [`CornerError::Pcurve`],
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn net_side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    seams: &[EdgeId],
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    proofs: Proofs,
) -> Result<Vec<Owed>, CornerError> {
    // the net first, as [`net_mitre`] reads them
    let [a, b] = if face(all, a)?.exact.is_some() {
        [b, a]
    } else {
        [a, b]
    };
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let ([xa, xb], _) = side_ends_on_edge(body, v, seams, all, [a, b], reach, budget, stop)?;
    let gap = (xa - xb).length();
    // the large round: its side rail's end on the sharp edge the farther from the vertex
    // (the pin's `pnt_l`)
    let a_large = (xa - vertex).length() >= (xb - vertex).length();
    let (large, small) = if a_large { (a, b) } else { (b, a) };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let (sa, da) = net_of(fa)?;
    let da = toward_end(&da, a.2, 0.25).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
    let sa = widen(&sa, da).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
    // a net run on more than once round its closed spine is read over the turn about its side
    // rail's end here, as [`net_mitre`] reads it (row `PF1992`): each point of the mitre has a
    // second place on it a turn away, and the rib's pcurve was read there while the rails
    // were trimmed here
    let side_end = |r: &FaceRail, k: usize| {
        r.on_blend
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    let da = in_spines_turn(fa, da, side_end(a1, a.2), res.zone().mm());
    let sa = held_to(sa, &da)?;
    // a second net (row `PF4342`) widened toward its end as the first is; an analytic face
    // read past its box
    let (sb, db) = if fb.exact.is_none() {
        let (sb, db) = net_of(fb)?;
        let db =
            toward_end(&db, b.2, 0.25).ok_or_else(|| CornerError::NotNet { edge: fb.lead() })?;
        let wide = widen(&sb, db).ok_or_else(|| CornerError::NotNet { edge: fb.lead() })?;
        let db = in_spines_turn(fb, db, side_end(b1, b.2), res.zone().mm());
        (held_to(wide, &db)?, db)
    } else {
        let end = if b.2 == 0 {
            b1.over.min()
        } else {
            b1.over.max()
        };
        let db = face_box(fb)
            .and_then(|d| beyond(&d, 0.375))
            .and_then(|d| in_turn_about(&fb.surface, &d, b1.on_blend.point(end)))
            .ok_or(CornerError::Shape)?;
        (fb.surface.clone(), db)
    };
    // the small round's side rail, from its end at the turn, meets the large round
    let (small_side, large_on) = if a_large {
        (b1, (&sa, da))
    } else {
        (a1, (&sb, db))
    };
    let end = |r: &FaceRail, k: usize| if k == 0 { r.over.min() } else { r.over.max() };
    let apart = CornerError::Apart { gap };
    // run on over the side face continued as the pin continues it, by ten times the gap
    // between the two side rails' ends (`adjust_concave_corner_topology`'s
    // `extended_sides(.., 10.0 * gap_dist)`, row `PF1631`)
    let (small_curve, small_over) = run_on_side(small_side, small.2, 10.0 * gap)?;
    let from = end(small_side, small.2);
    // the small side rail's end on the sharp edge, the pin's "Small" vertex (`new_vert_s`)
    let small_at = small_side.curve.point(from);
    let ends = [fa, fb].map(|f| f.at_vertex(body, v));
    let touching = touches_support(fa) && touches_support(fb);
    let slow = parts_slowly(body, ends, v, touching);
    let meeting = if slow {
        first_crossing(&small_curve, small_over, from, large_on, res, budget, stop)?
    } else {
        first_meeting(&small_curve, small_over, from, large_on, res, budget, stop)?
    };
    let (tx, x, _) = meeting.ok_or(apart)?;
    // a run past the rail's end no longer than the zone is no run (12-12 sub-resolution
    // ruling, row `PF4342` option A): `x` and the rail's end are one place, the mitre and the
    // cut end at the rail's end, and the pin's bevel gap there, thinner than the resolution,
    // goes ([`SideGap::Gone`]), the side face kept on its own surface
    let beyond = !small_side.over.contains_value(tx, 0.0);
    let runon = (x - small_at).length();
    let (tx, x) = if beyond && runon <= res.zone().mm() {
        (from, small_at)
    } else {
        (tx, x)
    };
    // the small side rail meets the large round past its run, on the side surface continued
    let runs_on = beyond && runon > res.zone().mm();
    // Two constant-radius smooth nets on one plane support whose walls have constant
    // non-overhanging lean take the certified height-sliced section mitre up front, on their
    // own unwidened nets (like `net_mitre`, row `PF5198`), proved or refused.
    let side_pair = section_pair_side(
        body,
        [fa, fb],
        [a0, b0],
        [a1, b1],
        x,
        res.approx().mm(),
        budget,
        stop,
    )?;
    let Retried {
        value:
            Mitre {
                curve,
                over,
                on: [on_a, on_b],
                ts: [ts_a, ts_b],
                sampled,
                stands,
            },
        retried,
    } = if let Pair::Taken(sections, from) = side_pair {
        let (sa, da) = net_of(fa)?;
        let (sb, db) = net_of(fb)?;
        let row_a = row(a0).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
        let nets = Nets {
            s: [&sa, &sb],
            d: [da, db],
            rails: [[a0, a1], [b0, b1]],
            row_a,
            x,
            proofs,
            body,
            radius: one_radius([fa, fb]),
            touching,
            slow,
            v,
            edges: ends,
        };
        let side_ends_at_x = [!a_large && !runs_on, a_large && !runs_on];
        Retried::owing_none(
            section_mitre(
                &nets,
                &sections,
                from,
                side_ends_at_x,
                reach,
                res,
                budget,
                stop,
            )?
            .map_err(|reason| CornerError::SectionMitre { reason })?,
        )
    } else {
        let row_a = row(a0).ok_or_else(|| CornerError::NotNet { edge: fa.lead() })?;
        let ([sa, sb], [da, db], [a0, b0]) = nets_past_crossing(
            [(&sa, da, a), (&sb, db, b)],
            [a0, b0],
            [fa, fb],
            x,
            [gap, res.zone().mm()],
            budget,
            stop,
        )?;
        let nets = Nets {
            s: [&sa, &sb],
            d: [da, db],
            rails: [[&a0, a1], [&b0, b1]],
            row_a,
            x,
            proofs,
            body,
            radius: one_radius([fa, fb]),
            touching,
            slow,
            v,
            edges: ends,
        };
        traced_or_marched(&nets, side_route(slow), reach, res, budget, stop)?
    };
    // the large round's cut by the small one's side face, from the mitre's end to the large
    // side rail's end on the sharp edge
    let (large_face, large_side) = if a_large { (fa, a1) } else { (fb, b1) };
    let side_face = small_side.face;
    let side_f = body.face(side_face).ok_or(CornerError::Faces)?;
    let side_box = side_f.uv_box().ok_or(CornerError::Shape)?;
    // the side surface continued as the pin continues it there (`adjust_concave_corner_
    // topology`'s `extended_sides(.., 10.0 * gap_dist)`, registered by
    // `add_extended_original_surface_with_map`, row `PF1726`): an analytic surface is its own
    // continuation; a net or procedural one is continued by its own pieces ([`scx_surface::
    // extend_ruling`], the same surface on its old domain to rounding, which the insert charges) over the
    // face's box grown by ten times the gap, and the side face takes it on with the cut
    // ([`Rib::grown`]). Where x lies within the run, the side surface is read as it is.
    let bounded = matches!(side_f.surface(), Surface::Nurbs(_) | Surface::Procedural(_));
    // so too where the small side rail, traced on the side surface continued, meets the large
    // round off the surface's own domain (row PF6388: both rails pass over the sharp edge's
    // end): the cut starts there, so the surface is continued at least that far
    let met = small_side.on_support.point(tx);
    let off = match side_f.surface() {
        Surface::Nurbs(n) => !n.domain().contains_point(met, 0.0),
        _ => false,
    };
    let (side, past, grown) = if bounded && (runs_on || off) {
        let near = scx_surface::grown_by(side_f.surface(), side_box, 10.0 * gap);
        let to = match Extent2d::from_corners(met, met) {
            Some(at) if off && !near.contains_point(met, 0.0) => {
                scx_surface::grown_by(side_f.surface(), side_box.union(at), 10.0 * gap)
            }
            _ => near,
        };
        let (wide, _) = scx_surface::extend_ruling(side_f.surface(), to)
            .map_err(|_| CornerError::SideCutOffFace { face: side_face })?;
        let grown = crate::geom::Grown {
            over: to,
            on_own: false,
            run_on: false,
        };
        (wide, to, Some(grown))
    } else {
        let past = (side_box.expanded_relative(0.5)).ok_or(CornerError::Shape)?;
        (side_f.surface().clone(), past, None)
    };
    // the large round's cut ends at its side rail's end where that is on the sharp edge, the
    // side face's own boundary ([`ends_on_side_edge`], row `PF1144`; the pin's `new_vert_l`, `adjust_concave_corner_
    // topology`: the rail's crossing with the side edge, read on the edge, no surface met
    // again; row `PF6368`, a twisted side wall). Where the rail runs past the edge (traced past
    // the plane end face, row `PF1631`), at its crossing with the side face's surface nearest
    // its end at the turn (the pin's large rail's `FilletXSideFace` vertex on the extended
    // side surface); one that crosses it nowhere ends at its own end
    let large_end = end(large_side, large.2);
    let large_on_edge = match side_edge_at(body, v, [a1.face, b1.face]) {
        Some((curve, interval)) => {
            let support = body.face(large_side.face).ok_or(CornerError::Faces)?;
            ends_on_side_edge(
                large_side,
                large.2,
                support.surface(),
                (&curve, &interval),
                reach,
                budget,
                stop,
            )?
        }
        None => false,
    };
    let met = if large_on_edge {
        None
    } else {
        first_meeting(
            &large_side.curve,
            large_side.over,
            large_end,
            (&side, past),
            res,
            budget,
            stop,
        )?
    };
    let (low_t, low) = match met {
        Some((t, p, _)) => (t, p),
        None if large_on_edge || !runs_on => (large_end, large_side.curve.point(large_end)),
        None => return Err(apart),
    };
    let (large_surface, _) = queried(large_face)?;
    // the cut between its given ends: the march, each end solved onto both surfaces within
    // `reach`; under Sample, where the march declines, the pin's two-point trace from point to
    // point (row PF4526), each end kept as given
    let marched = |s: [&Surface; 2], budget: &mut Budget| {
        crate::corner::side_march(s[0], s[1], [x, low], reach, res, budget, stop).map(|m| {
            m.map(|m| {
                let owed = m.owed.unwrap_or(Owed::SideFaceTurn);
                (m, Basis::Sampled { owed })
            })
        })
    };
    let (m, basis) = proofs
        .fork_decision(
            DecisionSite::SideCutTwoPoint,
            &mut *budget,
            [&large_surface, &side],
            |budget, s| Ok(marched(s, budget)),
            |budget, lic, s| sampled::side_cut(lic, s, [x, low], reach, res, budget, stop),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        // the arm's basis rides on the rib
        .settle_with(|_| ())?
        .ok_or(apart)?;
    let acc = Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?;
    let [cut_blend, cut_face] = m.on;
    let cut = Rib {
        grown,
        curve: m.curve,
        over: m.over,
        on_blend: cut_blend,
        on_face: Some(cut_face),
        sampled: Some(Arc::new(Recorded { acc, basis })),
        stands: None,
        standoff: None,
        corner: None,
    };
    // the pin's bevel gap: a face of its own where the run-on is longer than the zone, else
    // gone (option A), none where the small rail meets the large round within its run
    let side_gap = if runs_on {
        grown.map(|_| SideGap::Patch { at: small_at })
    } else if beyond {
        Some(SideGap::Gone {
            area: 0.5 * gap * runon,
        })
    } else {
        None
    };
    let first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sh_a, sh_b) = (first(fa, fb), first(fb, fa));
    let mut cut = Some(cut);
    for (at, shared_first, ts, on_blend) in [(a, sh_a, ts_a, on_a), (b, sh_b, ts_b, on_b)] {
        let is_large = at == large;
        let f = all
            .get_mut(at.0)
            .and_then(|f| f.get_mut(at.1))
            .ok_or(CornerError::Faces)?;
        let edge = f.lead();
        // an analytic face's rails: their pcurves on it rebuilt over the shorter run
        let exact = f.exact.is_some().then(|| f.surface.clone());
        let [r0, r1] = &mut f.rails;
        let (shared, side) = if shared_first { (r0, r1) } else { (r1, r0) };
        // a net's shared rail whose crossing lies past its run is refused: a net's rail is
        // never run on past its trace ([`nets_past_crossing`]; the trace reaches past the
        // crossing up front, `trace::search_reach`)
        if f.exact.is_none() && !shared.over.contains_value(ts[0], 0.0) {
            return Err(rail_short(shared, at.2, shared.curve.point(ts[0]), edge));
        }
        // the large round's side rail ends at the cut's far end, on the sharp edge or where it
        // crosses the side face's surface
        let trims = if is_large {
            vec![(shared, ts[0]), (side, low_t)]
        } else if !runs_on {
            vec![(shared, ts[0]), (side, ts[1])]
        } else {
            // the small side rail meets the large round past its run, on the side surface
            // continued (row `PF1631`): it runs on to `x` along its own curve continued (a
            // conic's homogeneous continuation stays on it), the pin's `RailExtension` edge
            side.curve = small_curve.clone();
            side.over = small_over;
            vec![(shared, ts[0]), (side, tx)]
        };
        for (rail, t) in trims {
            match &exact {
                Some(surface) => {
                    trim(body, rail, at.2, in_run(rail, t), res, edge)?;
                    rebuild_on_blend(rail, surface, res)?;
                }
                None => trim(body, rail, at.2, t, res, edge)?,
            }
        }
        let mitre = Rib {
            grown: None,
            curve: curve.clone(),
            over,
            on_blend,
            on_face: None,
            sampled: sampled.clone(),
            stands,
            standoff: None,
            corner: None,
        };
        let new_end = match (is_large, cut.take()) {
            (true, Some(cut)) => FaceEnd::SideCut {
                vertex: v,
                slot: 0,
                face: side_face,
                ribs: Box::new([mitre, cut]),
                // the chain runs from rail 0's end: the cut first where rail 0 is the side
                // rail
                cut_first: !shared_first,
                off: [None; 2],
                // the gap between the small rail's run-on, the cut and the sharp edge is its
                // own face on the side surface grown (the pin's `bevel_gap_patch`, row
                // `PF4342`)
                gap: side_gap,
            },
            (true, None) => return Err(CornerError::Faces),
            (false, rest) => {
                cut = rest;
                FaceEnd::Rounded {
                    vertex: v,
                    slot: 0,
                    rib: mitre,
                }
            }
        };
        if let Some(e) = f.ends.get_mut(at.2) {
            *e = new_end;
        }
    }
    Ok(retried)
}

/// The nets of [`net_side_turn`] and their shared rails, checked against their shared
/// rails' crossing: the pin meets the two blends' whole surfaces
/// (`calc_nx2_vert_fillet_x_fillet`, `fillet_geom/p4.rs`, its `srf_srf_intersection`) and
/// takes the intersection's end nearer the large side rail's end on the sharp edge; between
/// two chamfers on a concave support corner (row `PF5799`) the shared rails cross near the
/// small net's end. The crossing is looked for from the side point `x` ([`crossing`]) on the
/// rails as traced, and where they do not come within the zone of each other there, on the rails
/// run on toward the turn by ten times the gap between the side rails' ends, as the pin continues
/// the side face (`adjust_concave_corner_topology`'s `extended_sides(.., 10.0 * gap_dist)`). A
/// rail run on that far turns back on itself, and can cross the other a second time nearer `x`
/// than where the two really do (row `PF7431`). A net keeps its box (already taken
/// past its end by [`toward_end`]'s search margin, which only locates the mitre) and its
/// rail; an analytic face keeps its box and takes the run-on rail.
///
/// That crossing is an estimate: the mitre's crossing, feet and gaps are read from the nets
/// after, and decide. No net or rail is continued past its trace: the trace reaches past the
/// crossing up front (`trace::search_reach`), and a crossing past a net's box is refused.
///
/// # Errors
///
/// [`CornerError::RailShort`] where the crossing lies past a net's box;
/// those of [`run_on_side`], [`crossing`] and [`rail_foot`].
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn nets_past_crossing(
    nets: [(&Surface, Extent2d, At); 2],
    shared: [&FaceRail; 2],
    faces: [&BlendFace; 2],
    x: Point3,
    [gap, zone]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<([Surface; 2], [Extent2d; 2], [FaceRail; 2]), CornerError> {
    // the crossing only checks the nets' boxes below; the mitre's own crossing, feet and gaps
    // are read from these nets after (`Nets`), and decide
    let traced = crossing(shared[0], shared[1], x, budget, stop)?;
    let (c, [ra, rb]) = if traced.1 <= zone {
        (traced.0, shared.map(FaceRail::clone))
    } else {
        // perf: PF7431: rails traced short of their crossing are asked twice
        let mut runs = Vec::with_capacity(2);
        for ((_, _, at), (r, f)) in nets.iter().zip(shared.into_iter().zip(faces)) {
            let mut on = r.clone();
            if f.exact.is_none() {
                let (curve, over) = run_on_side(r, at.2, 10.0 * gap)?;
                on.curve = curve;
                on.over = over;
            }
            runs.push(on);
        }
        let runs: [FaceRail; 2] = runs.try_into().map_err(|_| CornerError::Faces)?;
        (crossing(&runs[0], &runs[1], x, budget, stop)?.0, runs)
    };
    let mut out_s = Vec::with_capacity(2);
    let mut out_d = Vec::with_capacity(2);
    let mut out_r = Vec::with_capacity(2);
    for ((s, d, at), (run, (r, f))) in nets
        .into_iter()
        .zip([ra, rb].into_iter().zip(shared.into_iter().zip(faces)))
    {
        if f.exact.is_some() {
            out_s.push(s.clone());
            out_d.push(d);
            out_r.push(run);
            continue;
        }
        let (t, _) = rail_foot(&run, c, budget, stop)?;
        let u = run.on_blend.point(t).x;
        let span = d.x_interval();
        let past = if at.2 == 0 {
            u < span.min()
        } else {
            u > span.max()
        };
        // `d` is the net's box as [`net_side_turn`] widened it toward the turn ([`toward_end`],
        // [`widen`]), past its trace by that search margin already: a crossing past it is not
        // traced, and is refused rather than met on a net or rail run on past its trace
        if past {
            return Err(rail_short(r, at.2, c, f.lead()));
        }
        out_s.push(s.clone());
        out_d.push(d);
        out_r.push(r.clone());
    }
    let [sa, sb]: [Surface; 2] = out_s.try_into().map_err(|_| CornerError::Faces)?;
    let [da, db]: [Extent2d; 2] = out_d.try_into().map_err(|_| CornerError::Faces)?;
    let [ra, rb]: [FaceRail; 2] = out_r.try_into().map_err(|_| CornerError::Faces)?;
    Ok(([sa, sb], [da, db], [ra, rb]))
}

/// The refusal of a corner whose shared rail `r`, of the blend on `edge`, ends at its end
/// `end` (0 its start) before the crossing `c` it was to run to (row `PF9477`). Nothing was
/// looked for between the nets there, so it is no contact an intersector left untraced.
fn rail_short(r: &FaceRail, end: usize, c: Point3, edge: EdgeId) -> CornerError {
    let t = if end == 0 { r.over.min() } else { r.over.max() };
    let end = r.curve.point(t);
    CornerError::RailShort {
        edge,
        end,
        short: (c - end).length(),
    }
}

/// Whether a turn mitre takes the pin's route, chosen up front at the decision site
/// [`DecisionSite::TwoPointDirect`] (rows PF4598, PF4656): under [`Proofs::Sample`] the pin's
/// upright gate on the section mitre ([`section_pair`]), and for a pair it turns away the
/// pin's two-point trace before any intersector ([`traced_or_marched`]); under Prove and
/// Defer not.
fn pin_route(proofs: Proofs) -> bool {
    proofs
        .fork_decision(
            DecisionSite::TwoPointDirect,
            &mut (),
            (),
            |(), ()| Ok(false),
            |(), lic, ()| sampled::pin_route(lic),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        // a route, not a value: the trace's own site marks the rib it builds
        .settle_with(|_| ())
}

/// How a turn mitre's rib is found, chosen from the faces before any method is tried
/// ([`traced_or_marched`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MitreRoute {
    /// The certified intersector, and where it declines, the march.
    Certified,
    /// The pin's order: its two-point trace, and where that finds no rib, the intersector.
    Pin,
    /// The march alone ([`one_rail`]).
    March,
    /// The march alone in either mode, no two-point trace under Sample ([`side_route`]).
    Marched,
}

/// Whether the two shared rails of a mitre of chamfers are taken to run on into each other along
/// one curve (row `PF8080`): the two edges leave the turn's vertex opposite each other, beside one
/// support, and the blends do not both touch it. It chooses the route and proves nothing: opposed
/// tangents do not make one curve, and the rib marched is proved, or owed, as any other. A cylinder's flat top over walls that meet in a crease has such a
/// corner: both chamfers' feet on the top lie on one circle. Run on past the corner, the two nets
/// then share that circle beside the rib, at a vanishing angle toward the rib's end, so the
/// intersector has a second branch there that it can't decide within the tolerance. The march
/// goes from the side point to the crossing and reads neither net past it.
fn one_rail(n: &Nets<'_>) -> bool {
    let [[a, _], [b, _]] = n.rails;
    if n.touching || a.face != b.face {
        return false;
    }
    let [ea, eb] = n.edges.map(|e| crate::runout::leaving(n.body, e, n.v));
    matches!((ea, eb), (Some(a), Some(b))
        if a.dot(b) < 0.0 && a.cross(b).length() <= crate::crease::SMOOTH * a.length() * b.length())
}

/// The turn (radians) between two edges up to which the rib of their rounds is marched and not
/// intersected ([`parts_slowly`]), five degrees. It chooses a route, not a shape. Measured (row
/// PF12455): the intersector takes over a minute a rib at 0.3 to 1.4 degrees, 1 to 87 s at 2 to 4,
/// and a tenth of one at 7.5.
const RUNS_ON: f64 = core::f64::consts::PI / 36.0;

/// Whether two rounds of a turn part slowly along their mitre: both touch their shared support, so
/// they are tangent to each other where their rails on it cross, and the two edges run on into each
/// other to [`RUNS_ON`] (row PF12455: a wall across a tunnel that starts to climb).
fn parts_slowly(body: &Brep, [a, b]: [EdgeId; 2], v: VertexId, touching: bool) -> bool {
    let along = |e| crate::runout::leaving(body, e, v);
    touching
        && along(a).zip(along(b)).is_some_and(|(a, b)| {
            let sin = a.cross(b).length();
            a.dot(b) < 0.0 && fmath::atan2(sin, -a.dot(b)) <= RUNS_ON
        })
}

/// The route of a side-face turn's rib ([`net_side_turn`]), chosen from the faces up front. Where
/// the two rounds part slowly ([`parts_slowly`]) the intersector's boxes close neither beside the
/// tangent end nor along the rib, at a minute and more a try. The march closes there; its rib is
/// sampled and owed its certificate ([`Owed::RibTrace`], [`Owed::RibTangentEnd`]). Every other turn
/// keeps the intersector first.
fn side_route(slow: bool) -> MitreRoute {
    if slow {
        MitreRoute::Marched
    } else {
        MitreRoute::Certified
    }
}

/// The rib of a turn mitre where no section mitre takes it. With [`MitreRoute::Pin`] (a pair the pin's
/// upright gate turned from its section mitre under [`Proofs::Sample`], the route chosen up
/// front at the decision site [`DecisionSite::TwoPointDirect`], row PF4656, [`net_mitre`])
/// the pin's order: the two-point trace first ([`two_point_or_marched`], the rib's basis
/// recorded there) and its general intersector ([`traced_mitre`]) only where the trace finds
/// no rib, as the pin's `two_pnts_intersection` falls back; no certified attempt before the
/// trace, nothing retried. Otherwise the certified intersector first and, where it declines,
/// the march ([`certified_first`]): every other turn keeps it, as the pin's two-point trace
/// as ported leaves a kinked rib where two nets meet nearly tangent at their rails' crossing
/// (blend-track 18653's tilted crease, which the intersector's branch re-traced by the pin's
/// spans builds clean, row PF4442). With [`MitreRoute::March`] the march alone: where it finds no
/// rib the turn is refused, nothing else tried.
fn traced_or_marched(
    n: &Nets<'_>,
    route: MitreRoute,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Mitre, Vec<Owed>>, CornerError> {
    let found = match route {
        MitreRoute::March => Retried::owing_none(
            two_point_or_marched(n, reach, res, budget, stop)?
                .ok_or(CornerError::Trace(SsiError::Untraced { at: n.x }))?,
        ),
        MitreRoute::Marched => Retried::owing_none(
            marched_mitre(n, reach, res, budget, stop)?
                .ok_or(CornerError::Trace(SsiError::Untraced { at: n.x }))?,
        ),
        MitreRoute::Pin => match two_point_or_marched(n, reach, res, budget, stop)? {
            Some(rib) => Retried::owing_none(rib),
            None => traced_mitre(n, reach, res, budget, stop)?,
        },
        MitreRoute::Certified => certified_first(n, reach, res, budget, stop)?,
    };
    match off_its_turn(n, &found.value, res) {
        Some(edge) => Err(CornerError::OffItsTurn { edge }),
        None => Ok(found),
    }
}

/// The edge whose net the mitre `m` ends on a turn away from where the rails do (row `PF1992`). A
/// net run on more than once round a closed rim passes one place in space twice, so a mitre read on
/// the far pass meets both nets and the rails all the same, and the face's loop would run from one
/// pass to the other. [`in_spines_turn`] leaves one pass to search where it finds the turn; this
/// reads what came of it: an end of the mitre at a rail's own point, to the zone `res` gives, but
/// more than a quarter of the net from it along `u` (no net is run on to four turns). A rail's
/// point the mitre ends nowhere near is no such pass: a side-face turn's side rail may meet the
/// side face elsewhere.
fn off_its_turn(n: &Nets<'_>, m: &Mitre, res: Resolution) -> Option<EdgeId> {
    let nets = n.s.iter().zip(&n.d).zip(&n.rails).zip(&n.edges);
    nets.zip(m.on.iter().zip(&m.ts))
        .find_map(|((((s, d), rails), &edge), (on, ts))| {
            if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
                return None;
            }
            let most = 0.25 * d.x_interval().length();
            let ends = [m.over.min(), m.over.max()].map(|t| on.point(t));
            let off = rails.iter().zip(ts).any(|(rail, &t)| {
                let at = rail.on_blend.point(t);
                let place = s.point(at);
                let here = |end: &Point2| (s.point(*end) - place).length() <= res.zone().mm();
                ends.iter().all(|end| (end.x - at.x).abs() > most) && ends.iter().any(here)
            });
            off.then_some(edge)
        })
}

/// Prove's and Defer's route of [`traced_or_marched`]: the certified intersector, and where it
/// declines, the march.
///
/// Retry, declared (RD48, PF1205; scx's own, [`Owed::ScxRetry`]): a [`CornerError::Trace`]
/// from the intersector falls back to the march. The pin's `srf_srf_intersection`
/// (`fillet_geom/p2.rs`) holds the same two methods in the other order, the march first and
/// the intersector where it fails; scx keeps the certified intersector first where it proves
/// (12-05 ruling). A mitre found by the march is handed up owing [`Owed::ScxRetry`] (the
/// caller holding `cx` notes it on the operation, [`crate::retried`]); one found by the
/// intersector owes what its answer owes (PF1216's `ScxRetry`, or none).
fn certified_first(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Mitre, Vec<Owed>>, CornerError> {
    match traced_mitre(n, reach, res, budget, stop) {
        Err(CornerError::Trace(cause)) => {
            let marched = two_point_or_marched(n, reach, res, budget, stop)?
                .ok_or(CornerError::Trace(cause))?;
            Ok(Retried {
                value: marched,
                retried: vec![Owed::ScxRetry],
            })
        }
        found => found,
    }
}

/// The rib between the side point and the crossing at the decision site
/// [`DecisionSite::MitreTwoPointTrace`] (row PF4352): under [`Proofs::Sample`] traced as the
/// pin's two-point intersection traces it (`sampled::two_point_mitre`), the site's basis
/// recorded on the rib; under Prove and Defer the march (`marched_mitre`). `None` where
/// neither finds a rib.
fn two_point_or_marched(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mitre>, CornerError> {
    n.proofs
        .fork_decision(
            DecisionSite::MitreTwoPointTrace,
            &mut (budget, stop),
            n,
            |run, n| Ok(marched_mitre(n, reach, res, run.0, run.1)),
            |run, lic, n| sampled::two_point_mitre(lic, n, reach, res, run.0, run.1),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        // the arm wrote the site's basis on the rib
        .settle_with(|_| ())
}

/// The two continued nets of a turn mitre, with each face's rails as (shared support,
/// beside the sharp edge), the shared rail's row on the first net, and the side point.
struct Nets<'a> {
    s: [&'a Surface; 2],
    d: [Extent2d; 2],
    rails: [[&'a FaceRail; 2]; 2],
    row_a: f64,
    x: Point3,
    /// The caller's proofs, for the [`DecisionSite::MitreTrace`] fork ([`traced_mitre`]).
    proofs: Proofs,
    /// The body, and the radius both nets roll at where they are circle-section rounds of
    /// one constant radius: the pin's ball at the rails' crossing ([`rail_x::ball_foot`],
    /// row PF4598) is read off the faces with it.
    body: &'a Brep,
    radius: Option<f64>,
    /// Whether the two rounds part slowly ([`parts_slowly`]).
    slow: bool,
    /// Whether both rounds touch the shared support along their rails ([`touches_support`]), so
    /// that they touch each other where those cross.
    touching: bool,
    /// The turn's vertex and the two rounded edges, the pin's guesses for that ball
    /// ([`rail_x::guesses`]).
    v: VertexId,
    edges: [EdgeId; 2],
}

impl Nets<'_> {
    /// The band of the first net a rib from `ends[0]` to `ends[1]` runs in, where those stand on
    /// its side rail and on its shared one, each within `reach`: `None` where they do not, or the
    /// side rail is no row of the net.
    ///
    /// The rib leaves the side point into this band, and not always the way the chord to the
    /// shared rails' crossing points: two rounds of the curves a box cuts on a torus meet in a rib
    /// that starts along the upright, up toward the torus, and comes down past the side point's
    /// height again before it ends (row PF11522: every size whose crossing is the lower of the two).
    fn band(&self, ends: &MitreEnds, reach: f64) -> Option<Extent2d> {
        let ([[_, side], _], [d, _], [s, _]) = (self.rails, self.d, self.s);
        let [(_, [x, _]), (_, [c, _])] = ends;
        let on = |foot: &Point2, row: f64| {
            let there = Point2::new(foot.x, row);
            s.point(*foot).distance(s.point(there)) <= reach
        };
        if !(on(x, row(side)?) && on(c, self.row_a)) {
            return None;
        }
        Extent2d::from_bounds(d.x_min(), x.y.min(c.y), d.x_max(), x.y.max(c.y))
    }
}

/// A mitre's rib traced between its ends ([`sampled::mitre_between`]): its curve, its pcurves
/// and the samples' largest deviation, in mm.
type Retraced = (NurbsCurve<3>, [Curve2; 2], f64);

/// A solved mitre: the rib, its pcurves on the two nets, each face's trims (shared rail,
/// side rail), and its record where it is sampled.
struct Mitre {
    curve: Curve,
    over: Extent1d,
    on: [Curve2; 2],
    ts: [[f64; 2]; 2],
    sampled: Option<Arc<Recorded>>,
    /// How far the rib's pcurves stand off it, both of the rib's uses recording it
    /// ([`Rib::stands`](crate::geom::Rib)): a traced branch's certificate's, inside the zone
    /// too (row PF7143: the volume and the areas close only an edge with a record), a fitted
    /// pcurve's own bound, a slight turn's line's ([`slight::mitre`], row PF7802), and, past the
    /// zone, a two-point trace's ended on the pin's X between nets that part there (row PF4598).
    /// `None` where `sampled` holds it.
    stands: Option<Length>,
}

/// [`net_mitre`]'s rib by the general intersector, certified to the resolution's
/// approximation tolerance, owing what the intersector's answer owes for its own retry
/// and for a node it read ([`scx_ssi::general::Traced::debts`], PF1216, PF8202).
fn traced_mitre(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Mitre, Vec<Owed>>, CornerError> {
    let within = res.approx();
    let traced = scx_ssi::general::intersect(
        n.s[0],
        &n.d[0],
        n.s[1],
        &n.d[1],
        [Accuracy::ZERO; 2],
        res,
        within,
        budget,
        stop,
    )
    .map_err(|cause| match cause {
        SsiError::Budget(x) => CornerError::Exhausted(x),
        SsiError::Stopped => CornerError::Stopped,
        cause => CornerError::Trace(cause),
    })?;
    // the branch through the side point with an end on both shared rails: the rib is its
    // arc between the two
    let owed = traced.debts().collect();
    let mut found = None;
    for branch in traced.branches {
        let curve = Curve::Nurbs(branch.curve.clone());
        let ParamDomain::Bounded(dom) = curve.domain() else {
            continue;
        };
        let (tx, dx) = curve_foot(&curve, n.x, budget, stop)?;
        if !(dx <= reach) {
            continue;
        }
        let side = curve.point(tx);
        // the crossing of the shared rails: where the branch reaches A's shared row, toward
        // whichever end lies past it
        let [on_a, _] = &branch.pcurves;
        let Some((tc, ta, tb)) = crossing_on_rails(
            (&curve, on_a, tx, dom),
            (n.row_a, &n.d[0]),
            [n.rails[0][0], n.rails[1][0]],
            reach,
            budget,
            stop,
        )?
        else {
            continue;
        };
        // the rails' crossing: the branch's point on A's shared row, which both shared rails
        // pass within `reach` of. The one point both rails end at and the rib's end there
        let c = curve.point(tc);
        let Some(mut over) = Extent1d::new(tc.min(tx), tc.max(tx)).filter(|o| o.length() > 0.0)
        else {
            continue;
        };
        let cert = &branch.certificate;
        let mut sampled = None;
        let mut retraced = None;
        let mut side = side;
        // two rounds that touch the shared support touch each other at the crossing (row
        // PF7792): there the nets, 1e-10 off the rounds, cross in a hook of radius 1e-5 about
        // that touch, which the branch follows and the rounds' own mitre does not have. Such a
        // branch is certified on the nets but is no rib of the rounds: it is taken as one not
        // certified, so the rib closes on the touch as a tangent end
        // perf: a radius scan of half the rib, only between two rounds that touch
        let hooked = n.touching
            && Extent1d::new(tc.min(over.mid()), tc.max(over.mid()))
                .is_some_and(|half| scx_curve::turns_sharp(&branch.curve, &half));
        if hooked
            || !(cert.curve.to_surfaces() <= within)
            || cert
                .on_surface
                .iter()
                .any(|o| matches!(o, OnSurface::Within(w) if !(*w <= within)))
        {
            // a branch not certified to the tolerance (row PF3747): refused as before under
            // Prove and Defer (the march then tried, RD48); under Sample the rib is traced
            // between the side point and the rails' crossing `c` as the pin's intersector
            // traces with "Certify geometry" off (row PF4442), both ends kept as given: the rib
            // ends at the middle of `c`'s feet on the two nets, its gap to the shared rails
            // bounded by the merge reach below
            let tol = within.mm();
            // the branch's way from the side point to the crossing: its derivative there, its
            // sign from which of the two comes first along the branch
            let ahead = if tc < tx {
                Approach::Below
            } else {
                Approach::Above
            };
            let along = curve.jet::<1>(tx, ahead).d[0];
            let heading = if tc < tx { -along } else { along };
            let mut decided = None;
            let got = n
                .proofs
                .fork_decision(
                    DecisionSite::MitreTrace,
                    budget,
                    ([side, c], heading),
                    |_, _| Ok::<_, core::convert::Infallible>(Ok(None)),
                    |budget, lic, ask| sampled::mitre_between(lic, n, ask, tol, budget, stop),
                )
                .unwrap_or_else(|never| match never {})
                .settle_with(|mark| decided = Some(mark.site().basis()))?;
            let (Some((rib, on, gap)), Some(basis)) = (got, decided) else {
                return Err(CornerError::Trace(SsiError::Uncertified { at: c }));
            };
            sampled = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(gap.max(f64::EPSILON)))
                    .ok_or(CornerError::Shape)?,
                basis,
            }));
            over = rib.domain();
            let rib = Curve::Nurbs(Arc::new(rib));
            side = rib.point(over.min());
            // the rib's end is the rails' crossing: both shared rails end there, so neither may
            // stand farther off it than they may off each other (row `PF6158`)
            let end = rib.point(over.max());
            for rail in [n.rails[0][0], n.rails[1][0]] {
                let (_, off) = rail_foot(rail, end, budget, stop)?;
                if !(off <= reach) {
                    return Err(CornerError::Trace(SsiError::Uncertified { at: end }));
                }
            }
            retraced = Some((rib, on));
        }
        let (sa_t, _) = rail_foot(n.rails[0][1], side, budget, stop)?;
        let (sb_t, _) = rail_foot(n.rails[1][1], side, budget, stop)?;
        // a rib traced again records its samples' gap instead (`sampled`)
        let stands = retraced
            .is_none()
            .then(|| crate::geom::traced_stands(n.s, cert));
        let (curve, on) = retraced.unwrap_or((curve, branch.pcurves));
        found = Some(Mitre {
            curve,
            over,
            on,
            ts: [[ta, sa_t], [tb, sb_t]],
            sampled,
            stands,
        });
        break;
    }
    found
        .map(|value| Retried {
            value,
            retried: owed,
        })
        .ok_or(CornerError::Trace(SsiError::Untraced { at: n.x }))
}

/// Where the shared rails of a turn at `v` cross ahead of the vertex along the rail of the
/// round whose other face closes to a point there ([`closing::closing_edge`],
/// [`closing::crossing_ahead`]): each round's face and its rail on the shared support, read
/// beside the vertex at the vertex's foot on it. `None` where no face closes there or the
/// rails' osculating circles meet nowhere ahead along that rail.
///
/// # Errors
///
/// Those of [`rail_foot`].
fn closing_crossing(
    body: &Brep,
    v: VertexId,
    rounds: [(&BlendFace, &FaceRail); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let [(fa, ra), (fb, rb)] = rounds;
    let Some(closing) = closing::closing_edge(body, v, [fa, fb].map(|f| f.at_vertex(body, v)))
    else {
        return Ok(None);
    };
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut rails = Vec::with_capacity(2);
    for (f, r) in [(fa, ra), (fb, rb)] {
        let (t, _) = rail_foot(r, vertex, budget, stop)?;
        let Some(rail) =
            closing::RailAtVertex::of_edge(body, f.at_vertex(body, v), v, r.curve.point(t))
        else {
            return Ok(None);
        };
        rails.push(rail);
    }
    let Ok(rails) = <[closing::RailAtVertex; 2]>::try_from(rails) else {
        return Ok(None);
    };
    Ok(closing::crossing_ahead(rails, closing))
}

/// The crossing of shared rails `a` and `b` nearest `near`, by alternating feet from
/// `near`'s, then along their tangents where that runs out; with the gap left between the
/// last two feet. From the foot of `near` (the side point or the vertex), not from the
/// rail's end nearer it: a rail run on past the vertex can cross the other a second time
/// beyond it, as a rim's rail run on across a notch crosses the notch's at both of its ends
/// (SolidCraft #19691).
pub(crate) fn crossing(
    a: &FaceRail,
    b: &FaceRail,
    near: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, f64), CornerError> {
    let mut p = near;
    let mut gap = f64::INFINITY;
    for _ in 0..64 {
        let (ta, _) = rail_foot(a, p, budget, stop)?;
        let pa = a.curve.point(ta);
        let (tb, _) = rail_foot(b, pa, budget, stop)?;
        let pb = b.curve.point(tb);
        let g = (pa - pb).length();
        // the point goes with the gap it is the middle of
        if !(g < gap) {
            return Ok((p, gap));
        }
        (p, gap) = (pa + (pb - pa) * 0.5, g);
    }
    // rails that cross at a shallow angle close slowly that way: on to where their tangents
    // pass, while that brings the feet nearer; where the tangents pass far beyond the crossing
    // (rails almost side by side at `p`, bending into each other: a ball's two rim rounds by
    // the size that uses up the edge between them, row PF6523), as far that way as does
    for _ in 0..16 {
        let (ta, _) = rail_foot(a, p, budget, stop)?;
        let (tb, _) = rail_foot(b, p, budget, stop)?;
        let [ja, jb] = [(a, ta), (b, tb)].map(|(r, t)| r.curve.jet::<1>(t, Approach::Above));
        let (u, w, d) = (ja.d[0], jb.d[0], jb.point - ja.point);
        let (uu, uw, ww) = (u.dot(u), u.dot(w), w.dot(w));
        let det = uu * ww - uw * uw;
        if !(det > 0.0) {
            break;
        }
        let (k, l) = (
            (d.dot(u) * ww - d.dot(w) * uw) / det,
            (d.dot(u) * uw - d.dot(w) * uu) / det,
        );
        let (qa, qb) = (ja.point + u * k, jb.point + w * l);
        let step = qa + (qb - qa) * 0.5 - p;
        let mut nearer = None;
        let mut share = 1.0;
        // perf: PF6523: up to 15 more pairs of feet each time round this loop than the full
        // step alone; a step none of whose shares comes nearer ends it
        for _ in 0..16 {
            let q = p + step * share;
            share *= 0.5;
            let (ta, _) = rail_foot(a, q, budget, stop)?;
            let (tb, _) = rail_foot(b, q, budget, stop)?;
            let (pa, pb) = (a.curve.point(ta), b.curve.point(tb));
            let g = (pa - pb).length();
            if g < gap {
                nearer = Some((pa + (pb - pa) * 0.5, g));
                break;
            }
            // met to rounding: no shorter step is nearer
            if gap <= EFF_ZERO {
                break;
            }
        }
        let Some(found) = nearer else {
            break;
        };
        (p, gap) = found;
    }
    Ok((p, gap))
}

/// The ends of a net mitre's rib ([`marched_mitre`], [`sampled::two_point_mitre`]): the side
/// point and the shared rails' crossing nearest it, where the rounds touch on the shared
/// support, each with its feet on the two nets. `None` where the rails do not cross within
/// `reach` or a foot is undecided.
fn mitre_ends(
    n: &Nets<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, MitreEnds)>, CornerError> {
    let [[a0, _], [b0, _]] = n.rails;
    let (c, gap) = crossing(a0, b0, n.x, budget, stop)?;
    if !(gap <= reach) {
        return Ok(None);
    }
    let Some(at_x) = net_feet(n, n.x, budget, stop)? else {
        return Ok(None);
    };
    let Some(at_c) = net_feet(n, c, budget, stop)? else {
        return Ok(None);
    };
    Ok(Some((c, [(n.x, at_x), (c, at_c)])))
}

/// The feet of `q` on the two nets. `None` where one is undecided; any other failure is the
/// step's refusal (row `PF1555`).
fn net_feet(
    n: &Nets<'_>,
    q: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, CornerError> {
    let mut uv = [Point2::new(0.0, 0.0); 2];
    for (slot, (s, d)) in uv.iter_mut().zip(n.s.into_iter().zip(n.d)) {
        let Some(i) = crate::foot::on_surface(s.invert(q, None, Some(&d), budget, stop))? else {
            return Ok(None);
        };
        *slot = i.into_foot().at;
    }
    Ok(Some(uv))
}

/// The foot on face `faces[0]` of the one ball of radius `r` that touches all three `faces`, from the
/// ball over the first point of `near` toward the second ([`rail_x::ball_on`]); `rounds` are points
/// inside the two rounds that hold it, the first between `faces[0]` and `faces[1]`. An estimate, with no
/// certificate: a net that lies in one plane within `tol` is read as that plane, since the ball may
/// touch it past the net's end, and its contacts are read to `tol`, as a foot on a net settles no
/// nearer than about 1e-8. `None` too beside a procedural surface, whose copy into the solve's frame
/// has no known cost.
///
/// # Errors
///
/// Those of [`rail_x::ball_on`]; a spent budget and a stop ([`flattened`]).
pub(crate) fn ball_foot(
    body: &Brep,
    faces: [FaceId; 3],
    (r, tol): (f64, f64),
    near: (Point3, Point3),
    rounds: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let surface = |f| Ok::<_, CornerError>(body.face(f).ok_or(CornerError::Faces)?.surface());
    let s = [surface(faces[0])?, surface(faces[1])?, surface(faces[2])?];
    let on = flattened(s, tol, &mut Meter::new(budget, stop)).map_err(|h| match h {
        Halted::Exhausted(x) => CornerError::Exhausted(x),
        Halted::Stopped => CornerError::Stopped,
    })?;
    let Some([s0, s1, s2]) = &on else {
        return Ok(None);
    };
    rail_x::ball_on([s0, s1, s2], s0, (r, tol), near, rounds, budget, stop)
}

/// The surfaces `s` for [`ball_foot`], a net within `tol` of one plane as that plane; `None` where one is
/// procedural. What [`rail_x::ball_on`] copies of a net that stays one it pays for itself.
///
/// # Errors
///
/// A spent budget and a stop.
fn flattened(
    s: [&Surface; 3],
    tol: f64,
    m: &mut Meter<'_>,
) -> Result<Option<[Surface; 3]>, Halted> {
    let mut on = s.map(Clone::clone);
    for slot in &mut on {
        let net = match slot {
            Surface::Nurbs(net) => Arc::clone(net),
            Surface::Procedural(_) => return Ok(None),
            _ => continue,
        };
        let plane =
            flat_net(&net, tol, m)?.and_then(|(o, n)| Frame::new(o, n, n.any_perp().as_vec()));
        if let Some(at) = plane {
            *slot = Surface::Plane(Plane::new(at));
        }
    }
    Ok(Some(on))
}

/// A point and the unit normal of a plane every control point of `net` lies within `tol` of, its weights
/// positive: square to the control point farthest from their middle and the one farthest from that line.
/// Each pass is paid block by block before it is read, so a net on no plane costs what one on a plane
/// does at most.
///
/// # Errors
///
/// A spent budget and a stop.
fn flat_net(
    net: &NurbsSurface<3>,
    tol: f64,
    m: &mut Meter<'_>,
) -> Result<Option<(Point3, Vec3)>, Halted> {
    /// Whether `holds` of each of `all`, paid.
    fn each<T>(
        all: &[T],
        m: &mut Meter<'_>,
        mut holds: impl FnMut(&T) -> bool,
    ) -> Result<bool, Halted> {
        for block in all.chunks(BLOCK) {
            m.step(block.len() as u64)?;
            if !block.iter().all(&mut holds) {
                return Ok(false);
            }
        }
        Ok(true)
    }
    if let Some(w) = net.weights()
        && !each(w.points(), m, |w| w.is_finite() && *w > 0.0)?
    {
        return Ok(None);
    }
    let points = net.points().points();
    #[allow(clippy::cast_precision_loss)]
    let count = points.len() as f64;
    let at = |p: &[f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let mut middle = Vec3::new(0.0, 0.0, 0.0);
    if !each(points, m, |p| {
        middle += at(p) / count;
        p.iter().all(|x| x.is_finite())
    })? {
        return Ok(None);
    }
    let mut far = (0.0, Vec3::new(0.0, 0.0, 0.0));
    each(points, m, |p| {
        let d = at(p) - middle;
        if d.length() >= far.0 {
            far = (d.length(), d);
        }
        true
    })?;
    let mut wide = (0.0, Vec3::new(0.0, 0.0, 0.0));
    each(points, m, |p| {
        let d = at(p) - middle;
        let off = far.1.cross(d).length();
        if off >= wide.0 {
            wide = (off, d);
        }
        true
    })?;
    let Some(n) = far.1.cross(wide.1).normalized() else {
        return Ok(None);
    };
    let n = n.as_vec();
    let flat = each(points, m, |p| (at(p) - middle).dot(n).abs() <= tol)?;
    Ok(flat.then_some((Point3::ORIGIN + middle, n)))
}

/// The pin's crossing X of the shared rails, with its feet on the two nets: the foot on the
/// shared support of the one ball both rounds hold ([`rail_x::ball_foot`]), solved from the
/// pin's guesses ([`rail_x::guesses`], row PF4598). `None` where the nets are not
/// circle-section rounds of one constant radius, the ball's solve does not settle, or a foot
/// is undecided.
///
/// # Errors
///
/// Those of [`rail_x::ball_foot`] and the feet's searches.
fn rail_x(
    n: &Nets<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, [Point2; 2])>, CornerError> {
    let Some(r) = n.radius else {
        return Ok(None);
    };
    let [[a0, a1], [b0, b1]] = n.rails;
    let Some(g) = rail_x::guesses(n.body, n.v, n.edges, [a0, b0], r, budget, stop)? else {
        return Ok(None);
    };
    let faces = [a0.face, a1.face, b1.face];
    // a point inside each round's ball at the guess's station: its two rails' midpoint, on
    // the side of both its supports the ball stands on; B's side of the shared support is
    // read on B's own face there (another chart where the support is split) and must agree
    // with A's in space ([`rail_x::ball_foot`])
    let chord = |[r0, r1]: [&FaceRail; 2], near: Point3, budget: &mut Budget| {
        let (t, _) = rail_foot(r0, near, budget, stop)?;
        Ok::<_, CornerError>(r0.curve.point(t) + (r1.curve.point(t) - r0.curve.point(t)) * 0.5)
    };
    let solve = |near: Point3, budget: &mut Budget| -> Result<Option<Point3>, CornerError> {
        let (t, _) = rail_foot(a1, near, budget, stop)?;
        let toward = a1.curve.point(t);
        let (in_a, in_b) = (
            chord([a0, a1], near, budget)?,
            chord([b0, b1], near, budget)?,
        );
        rail_x::ball_foot(
            n.body,
            faces,
            b0.face,
            r,
            (near, toward),
            [in_a, in_b],
            budget,
            stop,
        )
    };
    let Some(one) = solve(g.first, budget)? else {
        return Ok(None);
    };
    let two = match g.second {
        Some(near) => solve(near, budget)?,
        None => None,
    };
    let x = g.pick(one, two);
    let mut uv = [Point2::new(0.0, 0.0); 2];
    for (slot, (s, d)) in uv.iter_mut().zip(n.s.into_iter().zip(n.d)) {
        let Some(i) = crate::foot::on_surface(s.invert(x, None, Some(&d), budget, stop))? else {
            return Ok(None);
        };
        *slot = i.into_foot().at;
    }
    Ok(Some((x, uv)))
}

/// A mitre rib's two ends, each a point and its feet on the two nets.
type MitreEnds = [(Point3, [Point2; 2]); 2];

/// [`net_mitre`]'s rib where the intersector declines: the pin's march of the two surfaces
/// (`srf_srf_intersection`, [`crate::rib_march`]) from the side point to the shared rails'
/// crossing, sampled and owed its certificate ([`Owed::RibTrace`], the pin's
/// `fillet_geom`); where the crossing is a tangent end, as [`crate::rib_march`] closes on it,
/// proved on both nets ([`crate::geom::rib_on_both`]), and [`Owed::RibTangentEnd`] where that
/// falls short. `None` where the rails do not cross within `reach` or the march finds
/// no rib between the two.
fn marched_mitre(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mitre>, CornerError> {
    let [[a0, a1], [b0, b1]] = n.rails;
    let Some((c, ends)) = mitre_ends(n, reach, budget, stop)? else {
        return Ok(None);
    };
    let tol = res.approx().mm();
    let band = n.band(&ends, reach);
    // where both touch the shared face and the two part slowly the march is told that they touch at `c`
    let march = if n.slow {
        crate::rib_march::between_rounds_touching
    } else {
        crate::rib_march::between
    };
    let m = match march(
        n.s[0],
        n.s[1],
        n.d.map(Some),
        ends,
        tol,
        reach,
        band.as_ref(),
        budget,
        stop,
    ) {
        Ok(m) => m,
        Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => return Err(CornerError::Stopped),
        Err(Miss::Declined) => return Ok(None),
    };
    let (ta, _) = rail_foot(a0, c, budget, stop)?;
    let (tb, _) = rail_foot(b0, c, budget, stop)?;
    let (sa, _) = rail_foot(a1, n.x, budget, stop)?;
    let (sb, _) = rail_foot(b1, n.x, budget, stop)?;
    // a tangent end's rib is proved on both nets as an end face's is (row PF1001)
    let proved = if m.tangent_end && m.owed.is_none() {
        let [on_a, on_b] = &m.on;
        crate::geom::rib_on_both(
            n.proofs,
            &[(n.s[0], on_a), (n.s[1], on_b)],
            (&m.curve, m.over, m.gap),
            tol,
            budget,
            stop,
        )
        .map_err(|e| match e {
            GeomError::Exhausted(x) => CornerError::Exhausted(x),
            GeomError::Stopped => CornerError::Stopped,
            _ => CornerError::Shape,
        })?
    } else {
        None
    };
    let record = match proved {
        Some(rec) => rec,
        None => Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?,
            basis: Basis::Sampled {
                owed: m.owed.unwrap_or(if m.tangent_end {
                    Owed::RibTangentEnd
                } else {
                    Owed::RibTrace
                }),
            },
        }),
    };
    Ok(Some(Mitre {
        curve: m.curve,
        over: m.over,
        on: m.on,
        ts: [[ta, sa], [tb, sb]],
        sampled: Some(record),
        stands: None,
    }))
}

/// The section mitre's first station count and most ([`section_mitre`], the pin's
/// `section_mitre_curve`: 8 doubling to 256).
const SECTION_FIRST: usize = 8;
const SECTION_MOST: usize = 256;
/// The most Newton steps a station's solve takes ([`meet`], the pin's `STEPS`).
const SECTION_STEPS: usize = 40;

/// Why the section mitre of two circle-section rounds on one plane support does not give
/// the rib (the pin's `section_mitre::refused` reasons, #23151): the turn is refused, the
/// section mitre being proved or refused ([`CornerError::SectionMitre`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SectionMiss {
    /// The stations' ends do not meet the shared rails' crossing and the side point within
    /// the reach (the pin's `NO_ENDS`).
    NoEnds,
    /// A station's solve does not settle, or the rounds run parallel there (`NO_STATION`).
    NoStation,
    /// The pin's `NO_STATION` at the first station, the shared rails' crossing (`θ = 0`):
    /// the two rails graze there without a settled crossing (row `PF1594`, #13911). The pin
    /// takes such a corner as a Join over the gap between the rounds (its
    /// `blend_corner::join_gap`, row `PF1613`), a route scx does not have yet: the corner is
    /// unsupported, not a defect.
    Grazes,
    /// The rib is not proved on both nets within the tolerance at the most stations
    /// (`NOT_PROVED`).
    NotProved,
}

/// The section two rounds on one plane share, by how far each of its points stands off the
/// rail across the plane and how high over it.
enum Profile {
    /// The ball's circle, at the angle `θ` from the plane: `r sin θ` off, `r (1 - cos θ)` high.
    Circle,
    /// A smooth section (row `PF8641`), read once on one of the rounds: on a plane and a wall
    /// whose sections square to the rail are straight and lean by one angle, it is one curve
    /// at every station of both.
    Smooth(Box<SmoothProfile>),
    /// Two constant-radius smooth rounds on one plane whose heights are matched slice by slice
    /// over their shared range (unequal radii, differing smooth orders/fullnesses, or differing
    /// constant non-overhanging wall leans).
    SmoothPair(Box<SmoothPair>),
}

/// The smooth section of a [`Profile`].
struct SmoothProfile {
    /// The section, from foot 0 to foot 1.
    curve: NurbsCurve<3>,
    /// Whether its foot on the plane is foot 1.
    turned: bool,
    /// That foot, and the unit direction across the section in the plane from it.
    foot: Point3,
    across: Vec3,
}

/// Two smooth sections matched by height over a shared plane support.
struct SmoothPair {
    profiles: [SmoothProfile; 2],
    /// Order exponent `p = order + 1` (G2 -> 3, G3 -> 4, G4 -> 5) for asymptotic height scaling
    /// `h(a) ~ α a^p` near `a = 0`.
    exps: [usize; 2],
    /// Height `h(1.0)` over the plane of each profile at its wall foot.
    h_max: [f64; 2],
}

/// Shifts a curve's control points so `origin` sits at the coordinate origin, eliminating
/// constant-offset cancellation when evaluating small heights `h(a) ~ α a^p` near `a = 0`.
fn shift_curve(curve: &NurbsCurve<3>, origin: Point3) -> Option<NurbsCurve<3>> {
    let pts: Vec<[f64; 3]> = curve
        .points()
        .iter()
        .map(|&[x, y, z]| [x - origin.x, y - origin.y, z - origin.z])
        .collect();
    NurbsCurve::new(
        curve.knot_vector().clone(),
        pts,
        curve.weights().map(<[f64]>::to_vec),
    )
    .ok()
}

/// The contact-order exponent `p = order + 1` governing `h(a) ~ α a^p` near the plane foot.
const fn smooth_exp(order: SmoothOrder) -> usize {
    match order {
        SmoothOrder::G2 => 3,
        SmoothOrder::G3 => 4,
        SmoothOrder::G4 => 5,
    }
}

impl SmoothProfile {
    /// Evaluates `(rho, h)` at profile parameter `a ∈ [0, 1]`.
    fn eval(&self, a: f64, n: Vec3) -> Option<(f64, f64)> {
        let (s, side) = if self.turned {
            (1.0 - a, Approach::Below)
        } else {
            (a, Approach::Above)
        };
        let [x, y, z] = self.curve.point(s, side).ok()?;
        let d = Point3::new(x, y, z) - self.foot;
        Some((d.dot(self.across), d.dot(n)))
    }

    /// Evaluates `(rho, h, dh/da)` at profile parameter `a ∈ [0, 1]`.
    fn eval_jet(&self, a: f64, n: Vec3) -> Option<(f64, f64, f64)> {
        let (s, side, sign) = if self.turned {
            (1.0 - a, Approach::Below, -1.0)
        } else {
            (a, Approach::Above, 1.0)
        };
        let (pt, [d1]) = self.curve.jet::<1>(s, side).ok()?;
        let d = Point3::new(pt[0], pt[1], pt[2]) - self.foot;
        let dh = sign * Vec3::new(d1[0], d1[1], d1[2]).dot(n);
        Some((d.dot(self.across), d.dot(n), dh))
    }

    /// Checks that `h(a)` is strictly monotone increasing on `[0, 1]` with `h(1.0) > 0`.
    fn is_height_monotone(&self, n: Vec3) -> bool {
        const SAMPLES: usize = 32;
        let Some((_, h1)) = self.eval(1.0, n) else {
            return false;
        };
        if !(h1 > 0.0) {
            return false;
        }
        let mut prev_h = 0.0;
        for k in 1..=SAMPLES {
            let a = k as f64 / SAMPLES as f64;
            let Some((_, h, dh)) = self.eval_jet(a, n) else {
                return false;
            };
            if !(h > prev_h && dh > 0.0) {
                return false;
            }
            prev_h = h;
        }
        true
    }

    /// Inverts `h(a) = target_h` on `[0, 1]`, returning `(a, rho)`.
    ///
    /// Uses bracketed power-adjusted Newton on `g(a) = h(a)^(1/p) - target_h^(1/p)` (where
    /// `p = order + 1`, so `h(a) ~ α a^p` near `a = 0`), safeguarded by bisection.
    fn param_for_height(
        &self,
        target_h: f64,
        n: Vec3,
        p: usize,
        snap_tol: f64,
    ) -> Option<(f64, f64)> {
        if !target_h.is_finite() {
            return None;
        }
        if target_h <= 0.0 {
            return Some((0.0, 0.0));
        }
        let (rho1, h1) = self.eval(1.0, n)?;
        if (target_h - h1).abs() <= snap_tol {
            return Some((1.0, rho1));
        }
        if target_h > h1 + snap_tol {
            return None;
        }
        let pf = p as f64;
        let inv_p = 1.0 / pf;
        let (mut lo, mut hi) = (0.0, 1.0);
        let mut a = fmath::powf(target_h / h1, inv_p).clamp(0.0, 1.0);
        for _ in 0..64 {
            let (rho, h, dh) = self.eval_jet(a, n)?;
            if h < target_h {
                lo = a;
            } else if h > target_h {
                hi = a;
            } else {
                return Some((a, rho));
            }
            if hi - lo <= 1e-14 {
                let mid = 0.5 * (lo + hi);
                let (rho_m, _) = self.eval(mid, n)?;
                return Some((mid, rho_m));
            }
            let next = if h > 0.0 && dh > 0.0 {
                let step = pf * h * (1.0 - fmath::powf(target_h / h, inv_p)) / dh;
                a - step
            } else {
                f64::NAN
            };
            a = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        None
    }
}

/// Two constant-radius rounds on one plane support (the pin's `round_on_plane` and
/// `section_pair`): their radii, their section profile(s), the plane's unit normal toward the
/// balls, and each one's rail on the plane with the side (`±1`) its section turns to, off the
/// rail across `n × T`.
struct Sections<'a> {
    r: [f64; 2],
    profile: Profile,
    n: Vec3,
    rails: [&'a FaceRail; 2],
    side: [f64; 2],
    /// Each round's definition, the slot of its plane support in it and its other rail: the
    /// station's feet read on it ([`Sections::foot`]); `None` only for a rail that is its
    /// round's exact foot curve itself (a line, in the tests), read as it is.
    defs: [Option<(&'a Blend, usize, &'a FaceRail)>; 2],
}

/// The pin's `AGREE` (`blend_corner/section_mitre.rs`): how nearly a face must stand
/// square to the plane for [`upright`].
const UPRIGHT_AGREE: f64 = 1e-12;

/// The pin's `upright_round` test of a round's other face (`blend_corner/section_mitre.rs`):
/// face `f` stands square to the plane of unit normal `up`: a plane whose normal lies in it,
/// a cylinder or an extrusion along `up`, an extrusion's net among them ([`net_extrusion`],
/// the pin's `BSpline` arm, row PF4724). Any other face does not.
fn upright(body: &Brep, f: FaceId, up: Vec3) -> bool {
    let along = |d: Vec3| d.cross(up).length() <= UPRIGHT_AGREE * d.length();
    match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => p.frame().z().as_vec().dot(up).abs() <= UPRIGHT_AGREE,
        Some(Surface::Cylinder(c)) => along(c.frame().z().as_vec()),
        Some(Surface::Procedural(p)) => match p.definition() {
            Definition::Extrusion(e) => along(e.along()),
            _ => false,
        },
        Some(Surface::Nurbs(n)) => net_extrusion(n).is_some_and(along),
        _ => false,
    }
}

/// How far face `f` leans off square to the plane of unit normal `up`, one angle all along:
/// the sine of that angle, without its sense (the pin's `round_on_plane` for a smooth
/// section, 7c231e143b): 0 where it stands [`upright`], a plane's own, or that of a cone
/// about `up`. `None` for any other face.
fn lean(body: &Brep, f: FaceId, up: Vec3) -> Option<f64> {
    if upright(body, f, up) {
        return Some(0.0);
    }
    match body.face(f)?.surface() {
        Surface::Plane(p) => Some(p.frame().z().as_vec().dot(up).abs()),
        Surface::Cone(c) => (c.frame().z().as_vec().cross(up).length() <= UPRIGHT_AGREE)
            .then(|| fmath::sin(c.half_angle()).abs()),
        _ => None,
    }
}

/// Like [`lean`], but accepts only walls whose smooth section is truly invariant along the
/// spine: a plane, a cylinder about `up`, or a cone about `up` (excluding variable-curvature
/// spline extrusions). Returns the unsigned sine of the lean angle off square to `up`.
fn constant_smooth_lean(body: &Brep, f: FaceId, up: Vec3) -> Option<f64> {
    let along = |d: Vec3| d.cross(up).length() <= UPRIGHT_AGREE * d.length();
    match body.face(f)?.surface() {
        Surface::Plane(p) => {
            let dot = p.frame().z().as_vec().dot(up).abs();
            Some(if dot <= UPRIGHT_AGREE { 0.0 } else { dot })
        }
        Surface::Cylinder(c) => along(c.frame().z().as_vec()).then_some(0.0),
        Surface::Cone(c) => (c.frame().z().as_vec().cross(up).length() <= UPRIGHT_AGREE)
            .then(|| fmath::sin(c.half_angle()).abs()),
        _ => None,
    }
}

/// The pin's `ANALYTIC_TOL_SCALE` (100) times its `EFF_ZERO` (`1e-12`)
/// (`surface/surf_of_extrusion/p2.rs`): its extrusion test's tolerance before the scale of
/// the net's corners ([`net_extrusion`]).
const EXTRUSION_TOL: f64 = 100.0 * EXTRUSION_ZERO;

/// The pin's `EFF_ZERO`: the shortest sweep its extrusion test takes ([`net_extrusion`]).
const EXTRUSION_ZERO: f64 = 1e-12;

/// The sweep of a net that is an extrusion as the pin reads one in [`upright`]
/// (`SurfOfExtrusion::is_nurb_surface_surf_of_extrusion` at tolerance scale 1), its test as
/// the pin writes it: degree 1 with two control points in exactly one direction (the sweep,
/// [`NurbsSurface::ruling_pairs`]); the sweep vector `S(end) - S(min)`, from the domain's
/// first corner to its corner at the sweep's end, not shorter than `EFF_ZERO`; every ruling's
/// translation (Cartesian control points) within `tol = 100 EFF_ZERO (1 + |S(min)| +
/// |S(max)|)` of it (largest coordinates of the domain's corners); on a rational net, the
/// weights of each ruling in the first ruling's ratio, `|w0_i we_0 - we_i w0_0| <= tol`. The
/// unit sweep; `None` for any other net.
fn net_extrusion(n: &NurbsSurface<3>) -> Option<Vec3> {
    let lin_u = n.degree(ParamAxis::U) == 1;
    if lin_u == (n.degree(ParamAxis::V) == 1) {
        return None;
    }
    let pairs = n.ruling_pairs()?;
    let d = n.domain();
    let at = |u: f64, v: f64, side: [Approach; 2]| {
        n.point([u, v], side)
            .ok()
            .map(|[x, y, z]| Point3::new(x, y, z))
    };
    let (lo, hi) = (d.min(), d.max());
    let origin = at(lo.x, lo.y, [Approach::Above; 2])?;
    let corner = at(hi.x, hi.y, [Approach::Below; 2])?;
    // the sweep's end: the far end of the degree-1 direction, the other at its start
    let end = if lin_u {
        at(hi.x, lo.y, [Approach::Below, Approach::Above])?
    } else {
        at(lo.x, hi.y, [Approach::Above, Approach::Below])?
    };
    let big = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let tol = EXTRUSION_TOL * (1.0 + big(origin) + big(corner));
    let sweep = end - origin;
    if !(sweep.length() >= EXTRUSION_ZERO) {
        return None;
    }
    let points = n.points();
    let weights = n.weights();
    let weight = |(i, j): (usize, usize)| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
    let first = *pairs.first()?;
    let (ws0, we0) = (weight(first[0])?, weight(first[1])?);
    for [p, q] in pairs {
        let (a, b) = (points.get(p.0, p.1)?, points.get(q.0, q.1)?);
        let moved = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        if !((moved - sweep).length() <= tol) {
            return None;
        }
        if weights.is_some() && !((weight(p)? * we0 - weight(q)? * ws0).abs() <= tol) {
            return None;
        }
    }
    Some(sweep * (1.0 / sweep.length()))
}

/// The radius two faces both roll at, circle-section rounds of one constant radius (as
/// [`section_pair`] reads them); `None` otherwise.
fn one_radius([fa, fb]: [&BlendFace; 2]) -> Option<f64> {
    match (circle_radius(fa), circle_radius(fb)) {
        (Some(r), Some(rb)) if r == rb => Some(r),
        _ => None,
    }
}

/// Whether face `f` is a net round of a circle section (row `PF4528`: only such turns take
/// the pin's one vertex within its corner tolerance, [`Sides::merged`]).
pub(crate) fn circle_section(f: &BlendFace) -> bool {
    blend_of(f).is_some_and(|b| b.section() == Section::Circle)
}

/// A blend face's definition: its procedural surface's blend, where it is one.
fn blend_of(f: &BlendFace) -> Option<&Blend> {
    let Surface::Procedural(p) = &f.surface else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    Some(b.base().blend())
}

/// The radius of a round of constant radius and a circle section, its surface a net or exact
/// (row `PF5402`: a round between a cylinder and a torus about one axis is a torus, and the
/// pin's crossing X of its turn with a net round is solved by the same ball); `None`
/// otherwise.
pub(crate) fn circle_radius(f: &BlendFace) -> Option<f64> {
    f.ball.or_else(|| circle_of(blend_of(f)?))
}

/// The radius of `blend` where it is a round of constant radius and a circle section.
pub(crate) fn circle_of(blend: &Blend) -> Option<f64> {
    match (blend.size(), blend.section()) {
        (Size::Constant(r), Section::Circle) if r.mm() > 0.0 && blend.two_sided() => Some(r.mm()),
        _ => None,
    }
}

/// The radius of round `f` where it is constant and its section a circle or a smooth one,
/// with the smooth one; `None` otherwise.
fn one_section(f: &BlendFace) -> Option<(f64, Option<Section>)> {
    if let Some(r) = circle_radius(f) {
        return Some((r, None));
    }
    let blend = blend_of(f)?;
    match (blend.size(), blend.section()) {
        (Size::Constant(r), s @ Section::Smooth { .. }) => Some((r.mm(), Some(s))),
        _ => None,
    }
}

/// The pin's `section_pair`: the turn of two net rounds `fa`, `fb` of one radius and one
/// section, a circle or a smooth one (row `PF8641`: only between walls that lean on the plane
/// by one angle, [`lean`]; any other smooth pair takes the intersector, as in the pin), whose
/// shared support is a plane, read as [`Sections`] about the side
/// point `x` (where the side rails leave). The pin also asks each round's other face to
/// stand upright; the stations here are the balls' sections over the plane whatever the
/// other face, so only the side point's height enters (`SectionMiss`-free gate: `None`
/// where the pair is not such a turn).
///
/// Where `gated`, the pin's own gate holds: both other faces `[a1, b1]` stand upright on the
/// plane ([`upright`], the pin's `upright_round`), else the pair takes the intersector as in
/// the pin. The caller gates where the side rails do not leave at one point (apart past the
/// reach but within the pin's corner tolerance, row `PF4528`: the side point is the first
/// rail's crossing, not where the two sections meet at its height), and under
/// [`Proofs::Sample`], which follows the pin's route ([`DecisionSite::TwoPointDirect`]): a
/// leaning plate's rounds take the pin's two-point trace to its X (rows `PF4598`, `PF4656`).
/// Prove keeps the section mitre first on any
/// other faces, proved or refused: its intersector marches where the pin traces, and the
/// gate there lost 12 of 23 Prove builds of the leaning plate (row `PF4524`). The route is
/// chosen up front; a section mitre that misses is refused, not retried (RD96 not used).
#[allow(clippy::too_many_arguments)]
fn section_pair<'a>(
    body: &Brep,
    [fa, fb]: [&'a BlendFace; 2],
    [a0, b0]: [&'a FaceRail; 2],
    [a1, b1]: [&FaceRail; 2],
    gated: bool,
    x: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pair<'a>, CornerError> {
    let (Some((r, smooth)), Some((rb, smooth_b))) = (one_section(fa), one_section(fb)) else {
        return Ok(Pair::Not);
    };
    let Some(Surface::Plane(plane)) = body.face(a0.face).map(scx_brep::Face::surface) else {
        return Ok(Pair::Not);
    };
    if a0.face != b0.face {
        return Ok(Pair::Not);
    }
    let up = plane.frame().z().as_vec();
    let both_smooth = matches!((smooth, smooth_b), (Some(_), Some(_)));
    let same_smooth = both_smooth && r == rb && smooth == smooth_b;
    // the pin's gate for a smooth section, in every mode: it is one profile on both rounds
    // only where their walls lean by one angle all along; differing smooth sections or
    // differing constant non-overhanging leans use [`Profile::SmoothPair`].
    let leans = [a1, b1].map(|s| lean(body, s.face, up));
    if same_smooth {
        if leans.contains(&None) {
            return Ok(Pair::Not);
        }
    } else if both_smooth {
        if [a1, b1]
            .iter()
            .any(|s| constant_smooth_lean(body, s.face, up).is_none())
        {
            return Ok(Pair::Not);
        }
    } else if smooth.is_some() || smooth_b.is_some() || r != rb {
        return Ok(Pair::Not);
    } else if gated && ![a1, b1].iter().all(|s| upright(body, s.face, up)) {
        return Ok(Pair::Leaning);
    }
    let (ta, _) = rail_foot(a0, x, budget, stop)?;
    let (tb, _) = rail_foot(b0, x, budget, stop)?;
    let h = (x - a0.curve.point(ta)).dot(up);
    let n = if h < 0.0 { -up } else { up };
    let side = |rail: &FaceRail, t: f64| {
        let j = rail.curve.jet::<1>(t, Approach::Above);
        let across = n.cross(j.d[0]);
        if (x - j.point).dot(across) < 0.0 {
            -1.0
        } else {
            1.0
        }
    };
    // each round's definition, with its plane rail's slot and its other rail
    let def = |f: &'a BlendFace, plane: &FaceRail| {
        let [r0, r1] = &f.rails;
        let (slot, other) = if core::ptr::eq(r0, plane) {
            (0, r1)
        } else {
            (1, r0)
        };
        blend_of(f).map(|b| (b, slot, other))
    };
    let (Some(da), Some(db)) = (def(fa, a0), def(fb, b0)) else {
        return Ok(Pair::Not);
    };
    let mut sections = Sections {
        r: [r, rb],
        profile: Profile::Circle,
        n,
        rails: [a0, b0],
        side: [side(a0, ta), side(b0, tb)],
        defs: [Some(da), Some(db)],
    };
    if let (Some(Section::Smooth { order: oa, .. }), Some(Section::Smooth { order: ob, .. })) =
        (smooth, smooth_b)
    {
        if same_smooth {
            let at = [(0, ta, leans[0]), (1, tb, leans[1])].map(|(k, t, by)| {
                let (_, _, out) = sections.feet(k, t)?;
                Some(by?.copysign(out.dot(n)))
            });
            let [Some(la), Some(lb)] = at else {
                return Ok(Pair::Not);
            };
            // where the walls lean over the plane the section turns back along them, so the rib
            // passes the side point's stations and leaves the nets, which end there: the
            // intersector meets such a pair on the nets run on
            if la > UPRIGHT_AGREE || lb > UPRIGHT_AGREE {
                return Ok(Pair::Not);
            }
            if (la - lb).abs() <= UPRIGHT_AGREE {
                let Some(profile) = sections.smooth_profile(ta) else {
                    return Ok(Pair::Not);
                };
                sections.profile = profile;
                return Ok(Pair::Taken(sections, [ta, tb]));
            }
        }
        let Some(profile) = sections.smooth_pair_profile(body, [a1, b1], up, [ta, tb], [oa, ob])
        else {
            return Ok(Pair::Not);
        };
        sections.profile = profile;
    }
    Ok(Pair::Taken(sections, [ta, tb]))
}

/// Like [`section_pair`], for [`net_side_turn`] where two constant-radius smooth nets share
/// one plane support and their side rails leave the sharp edge apart. Accepts only walls whose
/// smooth section is constant along the spine (`Plane`, `Cylinder`, or `Cone` about the plane
/// normal) with non-overhanging lean and strictly monotone heights.
#[allow(clippy::too_many_arguments)]
fn section_pair_side<'a>(
    body: &Brep,
    [fa, fb]: [&'a BlendFace; 2],
    [a0, b0]: [&'a FaceRail; 2],
    [a1, b1]: [&FaceRail; 2],
    x: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pair<'a>, CornerError> {
    if fa.exact.is_some() || fb.exact.is_some() {
        return Ok(Pair::Not);
    }
    let (
        Some((ra, Some(Section::Smooth { order: oa, .. }))),
        Some((rb, Some(Section::Smooth { order: ob, .. }))),
    ) = (one_section(fa), one_section(fb))
    else {
        return Ok(Pair::Not);
    };
    let Some(Surface::Plane(plane)) = body.face(a0.face).map(scx_brep::Face::surface) else {
        return Ok(Pair::Not);
    };
    if a0.face != b0.face {
        return Ok(Pair::Not);
    }
    let up = plane.frame().z().as_vec();
    if [a1, b1]
        .iter()
        .any(|s| constant_smooth_lean(body, s.face, up).is_none())
    {
        return Ok(Pair::Not);
    }
    let (ta, _) = rail_foot(a0, x, budget, stop)?;
    let (tb, _) = rail_foot(b0, x, budget, stop)?;
    let h = (x - a0.curve.point(ta)).dot(up);
    let n = if h < 0.0 { -up } else { up };
    let h_x = h.abs();
    if !(h_x > 0.0) {
        return Ok(Pair::Not);
    }
    let side = |rail: &FaceRail, t: f64| {
        let j = rail.curve.jet::<1>(t, Approach::Above);
        let across = n.cross(j.d[0]);
        if (x - j.point).dot(across) < 0.0 {
            -1.0
        } else {
            1.0
        }
    };
    let def = |f: &'a BlendFace, plane: &FaceRail| {
        let [r0, r1] = &f.rails;
        let (slot, other) = if core::ptr::eq(r0, plane) {
            (0, r1)
        } else {
            (1, r0)
        };
        blend_of(f).map(|b| (b, slot, other))
    };
    let (Some(da), Some(db)) = (def(fa, a0), def(fb, b0)) else {
        return Ok(Pair::Not);
    };
    let mut sections = Sections {
        r: [ra, rb],
        profile: Profile::Circle,
        n,
        rails: [a0, b0],
        side: [side(a0, ta), side(b0, tb)],
        defs: [Some(da), Some(db)],
    };
    let Some(profile) = sections.smooth_pair_profile(body, [a1, b1], up, [ta, tb], [oa, ob]) else {
        return Ok(Pair::Not);
    };
    if let Profile::SmoothPair(ref pair) = profile
        && (h_x > pair.h_max[0] + tol || h_x > pair.h_max[1] + tol)
    {
        return Ok(Pair::Not);
    }
    sections.profile = profile;
    Ok(Pair::Taken(sections, [ta, tb]))
}

/// What [`section_pair`] makes of a turn.
enum Pair<'a> {
    /// Not two rounds of one radius and one section, a circle's or a smooth one's between
    /// walls that lean alike, on one plane support.
    Not,
    /// Such a pair whose other faces lean on the plane where the caller gates it: the pin's
    /// `upright_round` turns it from its section mitre.
    Leaning,
    /// The pair's sections, and where each shared rail is read at the side point.
    Taken(Sections<'a>, [f64; 2]),
}

impl Sections<'_> {
    /// Round `k`'s section foot at spine parameter `t` offset `rho` across its rail (the
    /// station's point at angle `θ` is this, `rho = r sin θ`, raised `r (1 - cos θ)` along
    /// `n`), and its derivative in `t`.
    ///
    /// The point is the round's definition's ([`Sections::foot`], the pin's `meet` on the
    /// rounds evaluated as themselves, row `PF1955`); the derivative is the rail's, the
    /// step's direction only: the rail is fitted to those feet, and its tangent turned
    /// across jumps where the centre curve has a corner (fillets/12034's side point on a
    /// wall ruled past its face).
    fn across(&self, k: usize, rho: f64, t: f64) -> Option<(Point3, Vec3)> {
        let j = self.rails.get(k)?.curve.jet::<2>(t, Approach::Above);
        let (d1, d2) = (j.d[0], j.d[1]);
        let speed = d1.length();
        if !(speed > 0.0) {
            return None;
        }
        let tan = d1 * (1.0 / speed);
        let dtan = (d2 - tan * d2.dot(tan)) * (1.0 / speed);
        let s = self.side.get(k)? * rho;
        let point = match self.defs.get(k)? {
            Some(_) => {
                let (foot, across) = self.foot(k, t)?;
                foot + across * rho
            }
            None => j.point + self.n.cross(tan) * s,
        };
        Some((point, d1 + self.n.cross(dtan) * s))
    }

    /// Round `k`'s foot on the plane at spine parameter `t` and the unit direction across
    /// its section in the plane, from that foot toward the ball's other foot: the station
    /// solved on the round's definition from its rails' feet there ([`Blend::feet_from`]).
    /// The direction is the section's own, not the rail's tangent turned (`n × T`): where a
    /// support is only tangent-continuous (a wall ruled past its face, row `PF1955`) the
    /// centre curve has a corner and `n × T` jumps, while the feet and so the section stay
    /// continuous, as the pin's rounds evaluate as their definitions.
    fn foot(&self, k: usize, t: f64) -> Option<(Point3, Vec3)> {
        let (f, slot, far) = self.feet(k, t)?;
        let foot = *f.feet.get(slot)?;
        let w = far - self.n * far.dot(self.n);
        let len = w.length();
        (len > 0.0).then(|| (foot, w * (1.0 / len)))
    }

    /// Round `k`'s feet at spine parameter `t`, solved on its definition from its rails'
    /// there; the slot of the foot on the plane; and the other foot from the ball's centre.
    fn feet(&self, k: usize, t: f64) -> Option<(FeetNear, usize, Vec3)> {
        let (blend, slot, other) = (*self.defs.get(k)?)?;
        let rail = self.rails.get(k)?;
        let (p, q) = (rail.on_support.point(t), other.on_support.point(t));
        let seed = if slot == 0 { [p, q] } else { [q, p] };
        let f = blend.feet_from(t, seed).ok()?;
        let far = *f.feet.get(slot ^ 1)? - f.centre;
        Some((f, slot, far))
    }

    /// Round `k`'s smooth section at spine parameter `t`.
    fn smooth_profile_of(&self, k: usize, t: f64) -> Option<SmoothProfile> {
        let (blend, ..) = (*self.defs.get(k)?)?;
        let (near, slot, _) = self.feet(k, t)?;
        let (foot, across) = self.foot(k, t)?;
        let section = blend.section_near(&near, &mut SectionMemo::new()).ok()?;
        Some(SmoothProfile {
            curve: section.curve().clone(),
            turned: slot == 1,
            foot,
            across,
        })
    }

    /// The smooth section of the first round at `t`, as the [`Profile`] of both; `None` where
    /// the round has none there.
    fn smooth_profile(&self, t: f64) -> Option<Profile> {
        self.smooth_profile_of(0, t)
            .map(|p| Profile::Smooth(Box::new(p)))
    }

    /// Builds [`Profile::SmoothPair`] for two constant-radius smooth rounds on one plane whose
    /// walls have constant non-overhanging lean and strictly monotone heights.
    fn smooth_pair_profile(
        &self,
        body: &Brep,
        [a1, b1]: [&FaceRail; 2],
        up: Vec3,
        [ta, tb]: [f64; 2],
        orders: [SmoothOrder; 2],
    ) -> Option<Profile> {
        let [Some(ba), Some(bb)] = [a1, b1].map(|s| constant_smooth_lean(body, s.face, up)) else {
            return None;
        };
        let [Some(la), Some(lb)] = [(0, ta, ba), (1, tb, bb)].map(|(k, t, by)| {
            let (_, _, out) = self.feet(k, t)?;
            Some(by.copysign(out.dot(self.n)))
        }) else {
            return None;
        };
        if la > UPRIGHT_AGREE || lb > UPRIGHT_AGREE {
            return None;
        }
        let mut p0 = self.smooth_profile_of(0, ta)?;
        let mut p1 = self.smooth_profile_of(1, tb)?;
        p0.curve = shift_curve(&p0.curve, p0.foot)?;
        p0.foot = Point3::ORIGIN;
        p1.curve = shift_curve(&p1.curve, p1.foot)?;
        p1.foot = Point3::ORIGIN;
        if !p0.is_height_monotone(self.n) || !p1.is_height_monotone(self.n) {
            return None;
        }
        let h0 = p0.eval(1.0, self.n)?.1;
        let h1 = p1.eval(1.0, self.n)?.1;
        Some(Profile::SmoothPair(Box::new(SmoothPair {
            profiles: [p0, p1],
            exps: orders.map(smooth_exp),
            h_max: [h0, h1],
        })))
    }

    /// The pin's `meet`: the spine parameters where both rounds' sections at `rho` reach
    /// one point over the plane, by Newton from `t` (the station's two equations, the
    /// difference of the two feet in the plane, in the two parameters); with that point.
    /// `None` where the two run parallel there or the solve does not settle within
    /// [`SECTION_STEPS`] to `1e-12` of the size.
    fn meet(&self, rho: [f64; 2], mut t: [f64; 2]) -> Option<([f64; 2], Point3)> {
        let scale = self.r[0].max(self.r[1]);
        for _ in 0..SECTION_STEPS {
            let (p, dp) = self.across(0, rho[0], t[0])?;
            let (q, dq) = self.across(1, rho[1], t[1])?;
            let f = p - q;
            let size = scale + (p - Point3::new(0.0, 0.0, 0.0)).length();
            if f.length() <= 1e-12 * size {
                return Some((t, p + (q - p) * 0.5));
            }
            // f + dp δ0 - dq δ1 = 0 in the plane
            let det = dp.cross(dq).dot(self.n);
            if !(det.abs() > 1e-12 * dp.length() * dq.length()) {
                return None;
            }
            t[0] -= f.cross(dq).dot(self.n) / det;
            t[1] -= f.cross(dp).dot(self.n) / det;
            if !(t[0].is_finite() && t[1].is_finite()) {
                return None;
            }
        }
        None
    }

    /// How far the profile stands off the rail and over the plane at `a`: a circle's angle
    /// from the plane, a smooth section's parameter from its foot there. `None` for
    /// [`Profile::SmoothPair`], which is sliced by height directly in [`section_mitre`].
    fn profile(&self, a: f64) -> Option<(f64, f64)> {
        match &self.profile {
            Profile::Circle => {
                let r = self.r[0];
                Some((r * fmath::sin(a), r * (1.0 - fmath::cos(a))))
            }
            Profile::Smooth(p) => p.eval(a, self.n),
            Profile::SmoothPair(_) => None,
        }
    }

    /// The station at `a` ([`Sections::profile`]): its spine parameters and its point, from
    /// `t`.
    fn station(&self, a: f64, t: [f64; 2]) -> Option<([f64; 2], Point3)> {
        let (rho, h) = self.profile(a)?;
        let (t, p) = self.meet([rho, rho], t)?;
        Some((t, p + self.n * h))
    }
}

/// The pin's `section_mitre_curve` (#23151): the turn mitre of two net rounds of one radius
/// and a circle section on one plane support, station by station. Every point on both
/// balls' circles at one angle `θ` from the plane stands `r (1 - cos θ)` over it, so the
/// two circles meet at the same `θ`, where both sections' feet `rail + r sin θ (n × T)`
/// agree ([`Sections::meet`]): from the shared rails' crossing (`θ = 0`) to the side point.
/// Two smooth sections of one profile meet the same way at one parameter across (row
/// `PF8641`, the pin's 703413f6a4), from 0 at the crossing to 1 at the side point. Two
/// differing smooth sections ([`Profile::SmoothPair`]) are sliced by height over the plane,
/// driven by the higher-order (or smaller-radius) round.
/// The stations, 8 doubling to 256, are interpolated by a cubic in `θ`; once the stations
/// between agree with it within a quarter of the tolerance, its pcurves on both nets are
/// fitted and certified within the tolerance ([`fit_pcurve`], the pin's `lifted_trim` and
/// `proved_trim_gap`): the rib is proved on both faces, not sampled.
#[allow(clippy::too_many_arguments)]
fn section_mitre(
    n: &Nets<'_>,
    sections: &Sections<'_>,
    from: [f64; 2],
    side_ends_at_x: [bool; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Mitre, SectionMiss>, CornerError> {
    let tol = res.approx().mm();
    // the side point's angle, from its height over the plane
    let Some((t0, crossing)) = sections.meet([0.0, 0.0], from) else {
        return Ok(Err(SectionMiss::Grazes));
    };
    let smooth_pair_ends = match &sections.profile {
        Profile::SmoothPair(pair) => {
            let h_x = (n.x - crossing).dot(sections.n);
            if !(h_x > 0.0) {
                return Ok(Err(SectionMiss::NoEnds));
            }
            // Clamp to both profiles' max heights when h_x is within `tol` of the shorter
            // round's wall foot, so every interior station stays strictly inside (0, 1).
            let h_target = h_x.min(pair.h_max[0]).min(pair.h_max[1]);
            let Some((s0, _)) =
                pair.profiles[0].param_for_height(h_target, sections.n, pair.exps[0], tol)
            else {
                return Ok(Err(SectionMiss::NoEnds));
            };
            let Some((s1, _)) =
                pair.profiles[1].param_for_height(h_target, sections.n, pair.exps[1], tol)
            else {
                return Ok(Err(SectionMiss::NoEnds));
            };
            let s_end = [s0, s1];
            let driver = if pair.exps[0] == pair.exps[1] {
                usize::from(s_end[0] < s_end[1])
            } else {
                usize::from(pair.exps[0] < pair.exps[1])
            };
            Some((s_end, driver))
        }
        Profile::Circle | Profile::Smooth(_) => None,
    };
    // a smooth section runs whole, to its foot on the wall (or to `u = 1` for a SmoothPair)
    let end = match &sections.profile {
        Profile::Circle => {
            let h = (n.x - crossing).dot(sections.n);
            fmath::acos((1.0 - h / sections.r[0]).clamp(-1.0, 1.0))
        }
        Profile::Smooth(_) | Profile::SmoothPair(_) => 1.0,
    };
    if !(end > 0.0) {
        return Ok(Err(SectionMiss::NoEnds));
    }
    let [[a0, a1], [b0, b1]] = n.rails;
    let (_, da) = rail_foot(a0, crossing, budget, stop)?;
    let (_, db) = rail_foot(b0, crossing, budget, stop)?;
    if !(da <= reach && db <= reach) {
        return Ok(Err(SectionMiss::NoEnds));
    }
    let over = Extent1d::new(0.0, end).ok_or(CornerError::Shape)?;
    let aim = PcurveAim::within(tol);
    let mut m = SECTION_FIRST;
    while m <= SECTION_MOST {
        // the stations at `2m` steps: the even ones interpolated, the odd ones checked
        let mut feet = Vec::with_capacity(2 * m + 1);
        let mut pts = Vec::with_capacity(m + 1);
        let mut mid = Vec::with_capacity(m);
        let mut t = t0;
        for k in 0..=2 * m {
            stop.check().map_err(|_| CornerError::Stopped)?;
            budget.charge(1).map_err(CornerError::Exhausted)?;
            let (tk, p, s_pair, u) = if let (Profile::SmoothPair(pair), Some((s_end, driver))) =
                (&sections.profile, smooth_pair_ends)
            {
                let (d_prof, d_end, o_prof, o_exp, o_end, o_hmax) = if driver == 0 {
                    (
                        &pair.profiles[0],
                        s_end[0],
                        &pair.profiles[1],
                        pair.exps[1],
                        s_end[1],
                        pair.h_max[1],
                    )
                } else {
                    (
                        &pair.profiles[1],
                        s_end[1],
                        &pair.profiles[0],
                        pair.exps[0],
                        s_end[0],
                        pair.h_max[0],
                    )
                };
                let tau = k as f64 / (2 * m) as f64;
                // When the two orders differ, grade stations quadratically toward `u = 0` so
                // the algebraic ratio `u^(p_hi / p_lo)` is resolved without losing curve
                // regularity (`curve` remains parameterized by `u`, not `tau`).
                let u = if pair.exps[0] == pair.exps[1] {
                    tau
                } else {
                    tau * tau
                };
                let s_d = if k == 2 * m { d_end } else { u * d_end };
                let Some((rho_d, h)) = d_prof.eval(s_d, sections.n) else {
                    return Ok(Err(SectionMiss::NoStation));
                };
                let (s_o, rho_o) = if k == 0 {
                    (0.0, 0.0)
                } else if k == 2 * m {
                    let Some((rho_o, _)) = o_prof.eval(o_end, sections.n) else {
                        return Ok(Err(SectionMiss::NoStation));
                    };
                    (o_end, rho_o)
                } else {
                    let snap = 1e-12 * o_hmax;
                    let Some(res_o) = o_prof.param_for_height(h, sections.n, o_exp, snap) else {
                        return Ok(Err(SectionMiss::NoStation));
                    };
                    res_o
                };
                let (rho, s_pair) = if driver == 0 {
                    ([rho_d, rho_o], [s_d, s_o])
                } else {
                    ([rho_o, rho_d], [s_o, s_d])
                };
                let Some((tk, p_plane)) = sections.meet(rho, t) else {
                    return Ok(Err(SectionMiss::NoStation));
                };
                (tk, p_plane + sections.n * h, s_pair, u)
            } else {
                let a = end * k as f64 / (2 * m) as f64;
                let Some((tk, p)) = sections.station(a, t) else {
                    return Ok(Err(SectionMiss::NoStation));
                };
                (tk, p, [a, a], a)
            };
            t = tk;
            feet.push((tk, p, s_pair, u));
            if k % 2 == 0 {
                pts.push(([p.x, p.y, p.z], u));
            } else {
                mid.push((p, u));
            }
        }
        let Some(&(last, _)) = pts.last() else {
            return Ok(Err(SectionMiss::NoStation));
        };
        if !((Point3::new(last[0], last[1], last[2]) - n.x).length() <= reach) {
            return Ok(Err(SectionMiss::NoEnds));
        }
        if matches!(
            sections.profile,
            Profile::Smooth(_) | Profile::SmoothPair(_)
        ) {
            if let Some((curve, on)) = smooth_rib(n, &feet, res, budget, stop)? {
                let side = curve.point(end);
                let sa = if side_ends_at_x[0] {
                    rail_foot(a1, side, budget, stop)?.0
                } else {
                    0.0
                };
                let sb = if side_ends_at_x[1] {
                    rail_foot(b1, side, budget, stop)?.0
                } else {
                    0.0
                };
                return Ok(Ok(Mitre {
                    curve,
                    over,
                    on,
                    ts: [[t0[0], sa], [t0[1], sb]],
                    sampled: None,
                    stands: None,
                }));
            }
            m *= 2;
            continue;
        }
        let (data, at): (Vec<[f64; 3]>, Vec<f64>) = pts.into_iter().unzip();
        let Some(cubic) = crate::rib_march::cubic(&data, &at) else {
            return Ok(Err(SectionMiss::NoStation));
        };
        let curve = Curve::Nurbs(Arc::new(cubic));
        if mid
            .iter()
            .all(|(p, a)| (curve.point(*a) - *p).length() <= 0.25 * tol)
        {
            let mut on = Vec::with_capacity(2);
            let mut stands = Length::ZERO;
            for s in n.s {
                match fit_pcurve(&curve, s, over, aim, res, budget, stop) {
                    Ok(fit) => {
                        let off = match &fit {
                            PcurveFit::Exact(pc) => {
                                form_stands(s, pc, &curve, over, res, budget, stop)?
                            }
                            PcurveFit::Fitted(f) => Length::from_mm(f.bound),
                        };
                        stands = if off > stands { off } else { stands };
                        on.push(fit.curve());
                    }
                    Err(PcurveFitError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                    Err(PcurveFitError::Stopped) => return Err(CornerError::Stopped),
                    Err(_) => break,
                }
            }
            if let Ok(on) = <[Curve2; 2]>::try_from(on) {
                let side = curve.point(end);
                let sa = if side_ends_at_x[0] {
                    rail_foot(a1, side, budget, stop)?.0
                } else {
                    0.0
                };
                let sb = if side_ends_at_x[1] {
                    rail_foot(b1, side, budget, stop)?.0
                } else {
                    0.0
                };
                return Ok(Ok(Mitre {
                    curve,
                    over,
                    on,
                    ts: [[t0[0], sa], [t0[1], sb]],
                    sampled: None,
                    stands: Some(stands),
                }));
            }
        }
        m *= 2;
    }
    Ok(Err(SectionMiss::NotProved))
}

/// The rib of two smooth rounds through its `stations` (each one's spine parameters, point,
/// per-round profile fractions across each section, and curve parameter), and its pcurves on
/// both nets through the same stations: a station is where each net has it, its row across
/// the section's own parameter from the plane's rail to the wall's (the pin fits the edge and
/// its two trims through the stations alike).
/// Quintics, as a smooth section turns fastest near its middle and a cubic took four times the
/// stations. `None` where the rib through every other station stands off the ones between by
/// more than a quarter of the approximation tolerance, or a pcurve is not certified within it of
/// the rib on its net.
///
/// perf: PF8641: a slow-down on the sizes the intersector settled. Both rounds of a D-shaped
/// bar's end cost 3.2 (r 0.2) to 4.8 (r 0.9) times the instructions under Sample, 2.1 to 2.6
/// under Prove: most of it is enclosing the two nets for the pcurves' gaps. Half the stations
/// cost 2.0 to 3.1 times, but the mitre of a block's corner is then not right to 1e-8.
fn smooth_rib(
    n: &Nets<'_>,
    stations: &[([f64; 2], Point3, [f64; 2], f64)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, [Curve2; 2])>, CornerError> {
    let tol = res.approx().mm();
    let rib = |every: usize| {
        let (data, at): (Vec<_>, Vec<_>) = stations
            .iter()
            .step_by(every)
            .map(|&(_, p, _, u)| ([p.x, p.y, p.z], u))
            .unzip();
        quintic(&data, &at).map(|c| Curve::Nurbs(Arc::new(c)))
    };
    let (Some(half), Some(curve)) = (rib(2), rib(1)) else {
        return Ok(None);
    };
    let settled = stations
        .iter()
        .all(|(_, p, _, u)| (half.point(*u) - *p).length() <= 0.25 * tol);
    if !settled {
        return Ok(None);
    }
    let (Some(first), Some(last)) = (stations.first(), stations.last()) else {
        return Ok(None);
    };
    let over = Extent1d::new(first.3, last.3).ok_or(CornerError::Shape)?;
    let mut on = Vec::with_capacity(2);
    for (k, (s, [plane, wall])) in n.s.into_iter().zip(n.rails).enumerate() {
        let (Some(v0), Some(v1)) = (row(plane), row(wall)) else {
            return Ok(None);
        };
        let (data, at): (Vec<_>, Vec<_>) = stations
            .iter()
            .filter_map(|(t, _, s_pair, u_param)| {
                let u = plane.on_blend.point(*t.get(k)?).x;
                let s_k = *s_pair.get(k)?;
                Some(([u, v0 + (v1 - v0) * s_k], *u_param))
            })
            .unzip();
        let Some(pc) = quintic(&data, &at) else {
            return Ok(None);
        };
        let pc = Curve2::Nurbs(Arc::new(pc));
        match pcurve_edge_gap(s, &pc, &curve, &over, Aim::near(tol), budget, stop) {
            Ok(b) if b.exceeds(tol) == Some(false) => {}
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => return Err(CornerError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(CornerError::Stopped),
            _ => return Ok(None),
        }
        on.push(pc);
    }
    Ok(<[Curve2; 2]>::try_from(on).ok().map(|on| (curve, on)))
}

/// The quintic through `data` at the parameters `at`.
fn quintic<const N: usize>(data: &[[f64; N]], at: &[f64]) -> Option<NurbsCurve<N>> {
    let end = scx_nurbs::fit::End::Point;
    scx_nurbs::fit::interpolate(data, at, 5, &end, &end)
        .ok()?
        .into_curve()
        .ok()
}

/// The plane both spines of a cylinder and a torus round lie in, where they share a plane
/// support at the radius `r` of both (row `BL54d`), as [`Lift`] reads it: everything but the
/// branch and its end.
#[derive(Debug, Clone, Copy)]
struct Spines {
    /// The cylinder's axis point: the origin of the spines' plane.
    origin: Point3,
    /// Along the cylinder's axis.
    x: Vec3,
    /// Across it, in the spines' plane.
    y: Vec3,
    /// Out of the spines' plane, toward the shared support.
    w: Vec3,
    /// Both rounds' radius.
    r: f64,
    /// The torus's spine: its centre in `(x, y)` and its radius.
    centre: (f64, f64),
    major: f64,
    /// How far the cylinder and the torus each stand from the round this reads of it, at most,
    /// over all a [`Lift`] reaches ([`Nominal`]).
    off: [f64; 2],
    /// The tolerance both were read within.
    tol: f64,
}

impl Spines {
    /// The spines of `cyl` and `tor` on the plane support `plane`, where both lie in the
    /// plane `r` off it on one side, within `tol` (a distance; an angle over the spines'
    /// size). `None` otherwise.
    fn of(cyl: &Cylinder, tor: &Ring, plane: &Plane, tol: f64) -> Option<Self> {
        let r = cyl.radius().mm();
        let major = tor.major;
        let n = plane.frame().z().as_vec();
        let po = plane.frame().origin();
        let (co, d) = (cyl.frame().origin(), cyl.frame().z().as_vec());
        let (to, k) = (tor.frame.origin(), tor.frame.z().as_vec());
        let angle = tol / r.max(major).max(1.0);
        let (hc, ht) = ((co - po).dot(n), (to - po).dot(n));
        let fits = (tor.minor - r).abs() <= tol
            && d.dot(n).abs() <= angle
            && k.cross(n).length() <= angle
            && (hc - ht).abs() <= tol
            && (hc.abs() - r).abs() <= tol
            // a spindle torus too (`major <= r`, the pin's #17511: a round of 8 on an arc of
            // radius 10): the lift keeps to its apple, off the axis ([`Self::lift`])
            && major > 0.0;
        if !fits {
            return None;
        }
        let y = n.cross(d).normalized()?.as_vec();
        let x = y.cross(n);
        let w = if hc > 0.0 { -n } else { n };
        let c = to - co;
        let centre = (c.dot(x), c.dot(y));
        let read = Nominal {
            origin: co,
            axes: [x, y, w],
            r,
            reach: sum(&[centre.0.abs(), centre.1.abs(), major, major, r, r]).hi,
        };
        Some(Self {
            origin: co,
            x,
            y,
            w,
            r,
            centre,
            major,
            off: [read.line_off(d), read.ring_off(tor, centre)],
            tol,
        })
    }

    /// Where the spines cross nearest `near` (projected onto their plane), as `x`; `None`
    /// where they do not cross at an angle.
    fn crossing(&self, near: Point3) -> Option<f64> {
        let (cx, cy) = self.centre;
        // as a product, as [`Lift`] reads it: the squares of two spines that nearly touch cancel
        let disc = (self.major - cy.abs()) * (self.major + cy.abs());
        if !(disc > 0.0) {
            return None;
        }
        let root = disc.sqrt();
        let at = (near - self.origin).dot(self.x);
        Some(if (at - (cx + root)).abs() <= (at - (cx - root)).abs() {
            cx + root
        } else {
            cx - root
        })
    }

    /// The mitre from the spines' crossing `xc` to the side point `p` (where both side rails
    /// leave), as a [`Lift`]; `None` where `p` is not on both rounds within `reach` or
    /// stands at the crossing.
    ///
    /// Where the edges touch, the vertex is as near to one crossing as to the other, and `xc` is
    /// either by the last bit: there the mitre is on the side both edges run to (`touch`), where
    /// the face between them lies. Only there: the gap is read first, and edges that cross,
    /// however shallowly, keep `xc`'s side.
    fn lift(&self, xc: f64, touch: Option<&Touch>, p: Point3, reach: f64) -> Option<Lift> {
        let q = p - self.origin;
        let (px, py, h) = (q.dot(self.x), q.dot(self.y), q.dot(self.w));
        let (cx, cy) = self.centre;
        let rho = fmath::hypot(px - cx, py - cy);
        let (da, db) = (py.abs(), (rho - self.major).abs());
        if !((da - db).abs() <= reach) {
            return None;
        }
        let delta = 0.5 * (da + db);
        if !((fmath::hypot(delta, h) - self.r).abs() <= reach) {
            return None;
        }
        let end = fmath::atan2(delta, h);
        if !(end > 0.0 && end < core::f64::consts::PI) {
            return None;
        }
        // on the spine circle's inner side the foot's radius `major - r sin t` falls as the
        // balls turn: it must stay off the axis over the whole lift, where the torus is still
        // the round's own sheet (a ring torus's tube never reaches it; a spindle torus's does)
        let sides = (py.signum(), (rho - self.major).signum());
        let most = if end < core::f64::consts::FRAC_PI_2 {
            delta
        } else {
            self.r
        };
        if sides.1 < 0.0 && !(self.major - most > 0.0) {
            return None;
        }
        // the two edges' gap at their touch: the feet's circle and line touch where the balls
        // stand a quarter turn on
        let toward = sides.1 + cy.signum() * sides.0;
        let gap = Ivl::difference(self.major, cy.abs()) - Ivl::difference(self.r, -self.r);
        let [on_line, on_ring] = self.off;
        let touching = on_line.max(sum(&[on_ring, gap.mag()]).hi);
        let near = toward < -1.0 && touching <= 0.25 * self.tol;
        let at_end = gap.mid() + 2.0 * self.r * (1.0 - fmath::sin(end));
        let short = if !near && toward < -1.0 {
            (-at_end).max(0.0)
        } else {
            0.0
        };
        let branch = touch
            .filter(|_| near)
            .and_then(|t| t.along(self.x))
            .unwrap_or_else(|| (xc - cx).signum());
        Some(Lift {
            spines: *self,
            sides,
            branch,
            touch: near,
            off: if near { touching } else { on_line.max(on_ring) },
            short,
            domain: Extent1d::new(0.0, end)?,
        })
    }
}

/// An enclosure of the sum of `xs`.
fn sum(xs: &[f64]) -> Ivl {
    xs.iter().fold(Ivl::from(0.0), |s, &x| s + Ivl::from(x))
}

/// The frame a mitre in closed form is written in, and how far the rounds of the body stand from
/// the ones it reads there. A round is read in it within the tolerance only: its axis tilted, its
/// centre out of the plane, its radius another, and the axes are square and of length one only to
/// their rounding. A point's distance to a circle or a line changes by no more than the circle or
/// the line is moved, so each difference counts once, at the largest it moves any point of it.
#[derive(Debug, Clone, Copy)]
struct Nominal {
    origin: Point3,
    /// Two axes in the spines' plane, and out of it.
    axes: [Vec3; 3],
    /// The balls' radius.
    r: f64,
    /// No point of the mitre or of a spine it meets is further than this from `origin`.
    reach: f64,
}

impl Nominal {
    /// What the axes' rounding moves a point, a line and a circle within `reach` together: with
    /// `M` the axes and `g` at least `|M'M - 1|`, `M` is a rotation but for at most `g`. Beside
    /// it the few roundings of a constant of the closed form (a half of pi, an axis' length).
    fn skew(&self) -> Ivl {
        let mut g = Ivl::from(4.0 * f64::EPSILON);
        for (i, a) in self.axes.iter().enumerate() {
            for (j, b) in self.axes.iter().enumerate() {
                let one = Ivl::from(if i == j { 1.0 } else { 0.0 });
                let dot = Ivl::from(a.x) * Ivl::from(b.x)
                    + Ivl::from(a.y) * Ivl::from(b.y)
                    + Ivl::from(a.z) * Ivl::from(b.z);
                g = g + Ivl::from((dot - one).mag());
            }
        }
        Ivl::from(8.0) * g * Ivl::from(self.reach)
    }

    /// How far a cylinder of the radius `r` through `origin` along `d` stands from the one along
    /// the first axis.
    fn line_off(&self, d: Vec3) -> f64 {
        let [x, ..] = self.axes;
        (Ivl::from(moved(d, x)) * Ivl::from(self.reach) + self.skew()).hi
    }

    /// How far `ring` stands from the torus of the balls' radius about the centre `(x, y)` in
    /// the spines' plane, of its own major radius.
    fn ring_off(&self, ring: &Ring, (x, y): (f64, f64)) -> f64 {
        let ([ex, ey, w], o, c) = (self.axes, self.origin, ring.frame.origin());
        let along = |c: f64, o: f64, ex: f64, ey: f64| {
            (Ivl::difference(c, o) - Ivl::from(x) * Ivl::from(ex) - Ivl::from(y) * Ivl::from(ey))
                .mag()
        };
        let centre = norm3_upper([
            along(c.x, o.x, ex.x, ey.x),
            along(c.y, o.y, ex.y, ey.y),
            along(c.z, o.z, ex.z, ey.z),
        ]);
        let axis = ring.frame.z().as_vec();
        let tilt = moved(axis, w).min(moved(axis, -w));
        (Ivl::from(centre)
            + Ivl::from(tilt) * Ivl::from(ring.major)
            + Ivl::from(Ivl::difference(ring.minor, self.r).mag())
            + self.skew())
        .hi
    }
}

/// `|a - b|` at most.
fn moved(a: Vec3, b: Vec3) -> f64 {
    norm3_upper([
        Ivl::difference(a.x, b.x).mag(),
        Ivl::difference(a.y, b.y).mag(),
        Ivl::difference(a.z, b.z).mag(),
    ])
}

/// Two edges that touch where they meet (row `PF9558`): they leave their vertex one way, and
/// the face between them narrows to a point there. A line running out on an arc, or two arcs.
#[derive(Debug, Clone, Copy)]
struct Touch {
    /// The unit direction each leaves the vertex in.
    runs: [Vec3; 2],
}

impl Touch {
    /// Whether `edges` touch at `v`. Where one bends more than the other by `bend` they are
    /// `bend s^2 / 2` apart at `s` along them, so the place where they touch is held along them
    /// only to `sqrt(2 tol / bend)`, `tol` across: they leave it along one direction to the sine
    /// `sqrt(2 tol bend)`, and closer than that they are not told from two that touch.
    fn at(body: &Brep, v: VertexId, edges: [EdgeId; 2], tol: f64) -> Option<Self> {
        let [a, b] = edges.map(|e| {
            let run = crate::runout::leaving(body, e, v)?;
            let edge = body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let (t, side) = if edge.start().id() == v {
                (interval.min(), Approach::Above)
            } else {
                (interval.max(), Approach::Below)
            };
            let [d1, d2] = curve.jet::<2>(t, side).d;
            let speed = d1.dot(d1);
            (speed > 0.0).then(|| (run, (d2 - run * d2.dot(run)) / speed))
        });
        let ((run, ka), (other, kb)) = (a?, b?);
        let bend = (ka - kb).length();
        let sine = run.cross(other).length();
        (run.dot(other) > 0.0 && sine * sine <= 2.0 * tol * bend)
            .then_some(Self { runs: [run, other] })
    }

    /// The way along the unit vector `x` that both edges run: `1` or `-1`, `None` where they do
    /// not both run mostly along it, one way.
    fn along(&self, x: Vec3) -> Option<f64> {
        let [a, b] = self.runs.map(|run| run.dot(x));
        (a.abs().min(b.abs()) > 0.5 && a * b > 0.0).then_some(a.signum())
    }
}

/// The turn mitre of two torus rounds of one radius on one plane support whose edges, two
/// arcs, touch at the vertex (row `PF9558`), by the angle `t` of the balls about their spines
/// from the shared support, as [`Lift`] is a cylinder's and a torus's: its foot is where the
/// two circles `r sin t` off the spines cross. They touch at a quarter turn, where the pin's
/// march has no tangent to leave the side point along; the height off the line of centres is
/// read as [`Lift`]'s, `2 sqrt(r) sin((pi/2 - t) / 2)` times a smooth factor.
#[derive(Debug, Clone, Copy)]
struct TwoRings {
    /// The first spine's centre, the direction to the second's and across it to the side the
    /// edges run to, and out of their plane toward the support.
    frame: [Vec3; 4],
    /// The distance between the centres.
    apart: f64,
    /// Both rounds' radius.
    r: f64,
    /// The spines' radii, and the side of each its foot is on.
    major: [f64; 2],
    sides: [f64; 2],
    /// Which of `R1 + R2 - d`, `R1 - R2 + d` and `R2 - R1 + d` is none at the touch.
    none: usize,
    /// How far a point may stand off either round: the edges' gap at the touch is taken as none,
    /// and the rounds are read in one frame ([`Nominal`]).
    off: f64,
    domain: Extent1d,
}

impl TwoRings {
    /// The mitre of rounds `[a, b]` on `plane` whose edges touch as `touch`, their side rails
    /// leaving at `p`; `None` where they are not such a pair within `tol`.
    fn of([a, b]: [&Ring; 2], plane: &Plane, touch: &Touch, p: Point3, tol: f64) -> Option<Self> {
        let r = a.minor;
        let n = plane.frame().z().as_vec();
        let angle = tol / r.max(a.major).max(b.major).max(1.0);
        let heights = [a, b].map(|k| (k.frame.origin() - plane.frame().origin()).dot(n));
        let fits = (b.minor - r).abs() <= tol
            && [a, b]
                .iter()
                .all(|k| k.frame.z().as_vec().cross(n).length() <= angle)
            && (heights[0] - heights[1]).abs() <= tol
            && (heights[0].abs() - r).abs() <= tol
            // the side point a quarter turn on, as beside sides square to the support
            && ((p - a.frame.origin()).dot(n)).abs() <= tol;
        let between = b.frame.origin() - a.frame.origin();
        let between = between - n * between.dot(n);
        let apart = between.length();
        if !fits || !(apart > tol) {
            return None;
        }
        let x = between / apart;
        let [run, _] = touch.runs;
        let across = run - x * run.dot(x) - n * run.dot(n);
        let y = across.normalized()?.as_vec();
        // the edges run out across the line of centres, both one way
        touch.along(y)?;
        let w = if heights[0] > 0.0 { -n } else { n };
        let sides = [a, b].map(|k| {
            let q = p - k.frame.origin();
            ((q - n * q.dot(n)).length() - k.major).signum()
        });
        // a foot inside its spine's circle stays off the axis
        if [a, b]
            .iter()
            .zip(sides)
            .any(|(k, s)| s < 0.0 && !(k.major - r > 0.0))
        {
            return None;
        }
        // the factor that is none at a quarter turn, `2 r (1 - sin t)`, in enclosures: the
        // radii's sum can round a gap away
        let (ma, mb) = (a.major, b.major);
        let [ia, ib, id, ir] = [ma, mb, apart, r].map(Ivl::from);
        let [sa, sb] = sides;
        let factors = [
            (ia + ib - id, sa + sb),
            (ia - ib + id, sa - sb),
            (ib - ia + id, sb - sa),
        ];
        let none = factors.iter().position(|(_, s)| *s < -1.0)?;
        // the foot's height squared is the four factors over `4 d^2`: the gap moves it by the
        // other three's share, and the foot's distance to a centre by that over its radius
        let mut gap = Ivl::from(0.0);
        let mut most = ia + ib + ir + ir + id;
        for (i, (g, s)) in factors.into_iter().enumerate() {
            if i == none {
                gap = Ivl::from((g - ir - ir).mag());
            } else if (g + Ivl::from(s.min(0.0)) * ir).lo > 0.0 {
                most = most * (g + Ivl::from(s.max(0.0)) * ir);
            } else {
                return None;
            }
        }
        let least =
            (ia + Ivl::from(sa.min(0.0)) * ir).pointwise_min(ib + Ivl::from(sb.min(0.0)) * ir);
        if !(least.lo > 0.0) {
            return None;
        }
        let read = Nominal {
            origin: a.frame.origin(),
            axes: [x, y, w],
            r,
            reach: sum(&[ma, mb, apart, r, r]).hi,
        };
        let stands = read
            .ring_off(a, (0.0, 0.0))
            .max(read.ring_off(b, (apart, 0.0)));
        let off = (gap * most / (Ivl::from(4.0) * id * id * least) + Ivl::from(stands)).hi;
        if !(off <= 0.25 * tol) {
            return None;
        }
        Some(Self {
            frame: [a.frame.origin() - Point3::new(0.0, 0.0, 0.0), x, y, w],
            apart,
            r,
            major: [ma, mb],
            sides,
            none,
            off,
            domain: Extent1d::new(0.0, core::f64::consts::FRAC_PI_2)?,
        })
    }
}

impl CurveFn<3> for TwoRings {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let (sin, cos) = t.sin_cos();
        let delta = T::lift(self.r) * sin;
        let ([ma, mb], [sa, sb]) = (self.major, self.sides);
        let [ra, rb] = [(ma, sa), (mb, sb)].map(|(m, s)| T::lift(m) + T::lift(s) * delta);
        let d = T::lift(self.apart);
        let factors = [ra + rb - d, ra - rb + d, rb - ra + d];
        let mut rest = ra + rb + d;
        for (i, f) in factors.into_iter().enumerate() {
            if i != self.none {
                rest = rest * f;
            }
        }
        let (half, _) = ((T::lift(core::f64::consts::FRAC_PI_2) - t) * T::lift(0.5)).sin_cos();
        let over = T::lift(0.5) / d;
        let y = T::lift(2.0) * T::lift(self.r).sqrt() * half * rest.sqrt() * over;
        let x = ((ra - rb) * (ra + rb) + d * d) * over;
        let h = T::lift(self.r) * cos;
        let [o, ex, ey, ew] = self.frame;
        let at = |o: f64, ex: f64, ey: f64, ew: f64| {
            T::lift(o) + x * T::lift(ex) + y * T::lift(ey) + h * T::lift(ew)
        };
        [
            at(o.x, ex.x, ey.x, ew.x),
            at(o.y, ex.y, ey.y, ew.y),
            at(o.z, ex.z, ey.z, ew.z),
        ]
    }
}

/// The turn mitre of a cylinder and a torus round on one plane support (row `BL54d`), by
/// the angle `t` of the balls about their spines from the shared support: in the spines'
/// plane its foot is where both spines are `r sin t` off (on the sides `sides`), the
/// cylinder's offset line met by the torus's offset circle on the branch `branch` (the
/// crossing's side of the circle's centre), and it stands `r cos t` out toward the support.
/// Every point is at `r` from both spines: on both rounds.
///
/// Where the two edges touch (row `PF9558`: a block's bottom edge and the edge of a cylinder
/// cut tangent to the bottom), the offset line touches the offset circle at `t` a quarter
/// turn: `x` there is the root of a double zero, `sqrt(2 r (1 - sin t))` times a smooth
/// factor. It is read as `2 sqrt(r) sin((pi/2 - t) / 2)`, the same number, smooth through the
/// touch. The root itself has no bounded derivative there and no fit of it is certified.
///
/// Where a line runs on into an arc at a slight turn (row `PF12264`: an outline whose points are
/// rounded to four decimals), the two squares under the root agree but for `R^2 a^2`, `a` the turn.
/// Their difference over a span of `t` then encloses 0 until the span is about `a^2` long, and
/// the fit's certificate cuts it down that far. As a product each factor is a constant and 0 or
/// `2 r sin t` or its negative, so monotone in `t` up to `pi / 2` and again after it, and the small
/// one, the spines' own gap, is constant where both rounds lie on one side.
#[derive(Debug, Clone, Copy)]
struct Lift {
    spines: Spines,
    sides: (f64, f64),
    branch: f64,
    /// Whether the edges touch, the gap left between them taken as none; not where they cross at
    /// an angle, or are further apart or deeper across each other than that.
    touch: bool,
    /// How far a point may stand off either round. The rounds are read in one frame
    /// ([`Nominal`]). The gap `touch` takes as none moves the foot along the cylinder's offset
    /// line, and its distance `rho'` to the torus's axis by the gap times
    /// `(rho + |dy|) / (rho + rho')`, at most the gap, as `rho' >= |dy|`.
    off: f64,
    /// How far the edges stop short of each other where they should touch, where that is too
    /// far to take as none: no curve on both rounds ends there. Zero otherwise.
    short: f64,
    domain: Extent1d,
}

impl Lift {
    /// Where the mitre leaves the shared support, over the spines' crossing: the function that is
    /// fitted, at its own start. On a touch that is not the stored spines' crossing: the gap taken
    /// as none moves the two apart along the band by many times itself.
    fn from(&self) -> Point3 {
        let [x, y, z] = self.eval(self.domain.min());
        Point3::new(x, y, z)
    }
}

impl CurveFn<3> for Lift {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let s = &self.spines;
        let (sin, cos) = t.sin_cos();
        let delta = T::lift(s.r) * sin;
        let y = T::lift(self.sides.0) * delta;
        // `rho^2 - dy^2`, of the foot's distance `rho` to the torus's axis and its height `dy` over
        // the centre, as `(rho - |dy|) (rho + |dy|)`, each factor with `r sin t` gathered
        let (major, height) = (T::lift(s.major), T::lift(s.centre.1.abs()));
        let toward = s.centre.1.signum() * self.sides.0;
        let far = major + height + T::lift(self.sides.1 - toward) * delta;
        let along = if self.touch {
            // the first factor is `4 r sin^2(u / 2)`
            let (half, _) = ((T::lift(core::f64::consts::FRAC_PI_2) - t) * T::lift(0.5)).sin_cos();
            T::lift(2.0) * T::lift(s.r).sqrt() * half * far.sqrt()
        } else {
            let near = major - height + T::lift(self.sides.1 + toward) * delta;
            (near * far).sqrt()
        };
        let x = T::lift(s.centre.0) + T::lift(self.branch) * along;
        let h = T::lift(s.r) * cos;
        let at = |o: f64, ex: f64, ey: f64, ew: f64| {
            T::lift(o) + x * T::lift(ex) + y * T::lift(ey) + h * T::lift(ew)
        };
        let (o, ex, ey, ew) = (s.origin, s.x, s.y, s.w);
        [
            at(o.x, ex.x, ey.x, ew.x),
            at(o.y, ex.y, ey.y, ew.y),
            at(o.z, ex.z, ey.z, ew.z),
        ]
    }
}

/// A round about an axis as [`Spines`] reads it: its centre circle (the frame's origin its
/// centre, z the axis; `major` its radius) and the ball's radius `minor`. A ring torus's
/// ([`ExactRound::Torus`]) or a spindle torus's apple band ([`ExactRound::Spindle`], the
/// centre circle nearer the axis than the ball: a round on an arc shorter than its
/// diameter, the pin's #17511) alike: the mitre needs only the circle and the radius.
#[derive(Debug, Clone, Copy)]
struct Ring {
    frame: Frame,
    major: f64,
    minor: f64,
}

impl Ring {
    fn of(round: &ExactRound) -> Option<Self> {
        match round {
            ExactRound::Torus(t) => Some(Self {
                frame: *t.frame(),
                major: t.major().mm(),
                minor: t.minor().mm(),
            }),
            ExactRound::Spindle(k) => Some(Self {
                frame: *k.frame(),
                major: k.major().mm(),
                minor: k.minor().mm(),
            }),
            _ => None,
        }
    }
}

/// The round face `f` is in closed form: its exact form, or, for a spindle band (row
/// `PF1080b`, which keeps its face on its exact revolution net, so `exact` is `None`), its
/// blend's spindle round, read from the net's definition where the net is unplaced.
pub(crate) fn round_of(f: &BlendFace) -> Option<ExactRound> {
    if let Some(e) = &f.exact {
        return Some(e.clone());
    }
    let Surface::Procedural(p) = &f.surface else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    if *b.place() != Affine::IDENTITY {
        return None;
    }
    b.base()
        .blend()
        .exact()
        .filter(|e| matches!(e, ExactRound::Spindle(_)))
}

/// Whether faces `[a, b]` are a cylinder round and a spindle band (row `PF3164`, the pin's
/// #17511: a round on an arc shorter than its diameter), [`plane_mitre`]'s pair once they
/// share a plane support.
pub(crate) fn cylinder_and_spindle(
    all: &mut [Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let spindle = |f: &BlendFace| f.exact.is_none() && round_of(f).is_some();
    let cylinder = |f: &BlendFace| matches!(f.exact, Some(ExactRound::Cylinder(_)));
    Ok((cylinder(fa) && spindle(fb)) || (spindle(fa) && cylinder(fb)))
}

/// The cylinder, round about an axis ([`Ring`]) and plane of a turn of two rounds on one
/// plane support (row `BL54d`): `exact` the rounds' forms in the corner's order, `shared`
/// the support both rails reach; with the cylinder's index.
fn plane_pair(
    exact: [Option<&ExactRound>; 2],
    shared: &Surface,
) -> Option<(Cylinder, Ring, Plane, usize)> {
    let Surface::Plane(plane) = shared else {
        return None;
    };
    match exact {
        [Some(ExactRound::Cylinder(c)), Some(t)] => Some((*c, Ring::of(t)?, *plane, 0)),
        [Some(t), Some(ExactRound::Cylinder(c))] => Some((*c, Ring::of(t)?, *plane, 1)),
        _ => None,
    }
}

/// Whether the turn at `corner` is a side-face turn (row `BL64a`, the pin's
/// `FilletXSideFace`): two cylinder rounds off one plane support whose rails beside the
/// sharp edge leave their side faces (a plane and a plane or a cylinder) apart, beyond four
/// tolerances and the runs' bound. Read at the route, off the plan's traces; the solve
/// (`corner::side_turn`) checks the same ends again.
pub(crate) fn side_face_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let (Some(at), Some(sharp)) = (body.vertex(v).map(scx_brep::Vertex::point), body.edge(*s))
    else {
        return false;
    };
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let tol = body.resolution().approx().mm();
    let mut bound = 0.0_f64;
    let mut ends = Vec::with_capacity(2);
    let mut shared = Vec::with_capacity(2);
    for e in [*a, *b] {
        let Some(run) = run_of(plan, e) else {
            return false;
        };
        if !matches!(run.exact(), Some(ExactRound::Cylinder(_))) {
            return false;
        }
        bound = bound.max(run.reaching(tol, run.bound()));
        let Some(j) = run.faces().iter().position(|f| beside.contains(f)) else {
            return false;
        };
        let (Some(&side), Some(&other)) = (run.faces().get(j), run.faces().get(1 - j)) else {
            return false;
        };
        let curved = body
            .face(side)
            .is_none_or(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)));
        if curved {
            return false;
        }
        let Some(end) = foot_at(body, run, j, v, at) else {
            return false;
        };
        shared.push(other);
        ends.push(end);
    }
    let reach = 4.0 * tol + bound;
    let ([fa, fb], [pa, pb]) = (shared.as_slice(), ends.as_slice()) else {
        return false;
    };
    fa == fb
        && body
            .face(*fa)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        && (*pa - *pb).length() > reach
}

/// Whether the turn at `corner` is [`plane_mitre`]'s (row `BL54d`): a cylinder and a torus
/// round of one radius whose spines lie in one plane off a shared plane support, crossing
/// there, and whose two rails beside the sharp edge leave their supports at one point on
/// both rounds, within four tolerances and the runs' bound. Read at the route, off the
/// plan's traces; the solve checks the same ends again. Not where the torus's band on the
/// shared support has no length between this turn's crossing and the one at its edge's other
/// end ([`band_vanishes`], row `PF3164`, `SD380`): no mitre there leaves the band a face.
pub(crate) fn plane_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    plane_crossing(body, plan, corner).is_some_and(|here| !band_vanishes(body, plan, &here))
}

/// [`plane_turn`]'s turn as read at the route: the vertex, the torus's edge and form, and
/// where the two spines cross (on the plane `r` off the shared support).
struct PlaneCrossing {
    vertex: VertexId,
    edge: EdgeId,
    ring: Ring,
    point: Point3,
}

/// The turn at `corner` as [`plane_turn`] routes it, before its band is read; `None` where
/// it is not [`plane_mitre`]'s.
fn plane_crossing(body: &Brep, plan: &Plan, corner: &Corner) -> Option<PlaneCrossing> {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return None;
    };
    let (at, sharp) = (body.vertex(v)?.point(), body.edge(*s)?);
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let tol = body.resolution().approx().mm();
    let mut bound = 0.0_f64;
    let mut ends = Vec::with_capacity(2);
    let mut exact = Vec::with_capacity(2);
    let mut shared = Vec::with_capacity(2);
    for e in [*a, *b] {
        let run = run_of(plan, e)?;
        exact.push(run.exact());
        bound = bound.max(run.reaching(tol, run.bound()));
        let j = run.faces().iter().position(|f| beside.contains(f))?;
        let end = foot_at(body, run, j, v, at)?;
        let &other = run.faces().get(1 - j)?;
        shared.push(other);
        ends.push(end);
    }
    let reach = 4.0 * tol + bound;
    let ([fa, fb], [pa, pb], [ea, eb]) = (shared.as_slice(), ends.as_slice(), exact.as_slice())
    else {
        return None;
    };
    let face = body.face(*fa).filter(|_| fa == fb)?;
    let (cyl, ring, plane, i) = plane_pair([ea.as_ref(), eb.as_ref()], face.surface())?;
    let spines = Spines::of(&cyl, &ring, &plane, tol)?;
    let p = *pa + (*pb - *pa) * 0.5;
    if !((*pa - *pb).length() <= reach) {
        return None;
    }
    let touch = Touch::at(body, v, [*a, *b], tol);
    let lift = spines.lift(spines.crossing(at)?, touch.as_ref(), p, reach)?;
    Some(PlaneCrossing {
        vertex: v,
        edge: if i == 0 { *b } else { *a },
        ring,
        point: lift.from(),
    })
}

/// Whether the torus's band on the shared support at `here` vanishes (row `PF3164`, `SD380`):
/// the other end of its edge is a [`plane_turn`] too, of the same torus, and along the edge
/// the two crossings of the spines, where the band's rail ends at either turn, leave it no
/// more than the tolerance between them (an arc shorter than the rounds allow: each side's
/// round takes the whole band). Read about the torus's axis, in the edge's own sense from
/// `here`'s end. Exact in the form read: each end is where its mitre function starts on the shared
/// support, including the touch adjustment, as [`plane_mitre`] builds it. `false` where the other end is no such turn: a band that
/// runs on (tangent into the next round, or ended otherwise) is not judged here.
fn band_vanishes(body: &Brep, plan: &Plan, here: &PlaneCrossing) -> bool {
    let Some(edge) = body.edge(here.edge) else {
        return false;
    };
    let [s, t] = edge.ends();
    let far = if s == here.vertex { t } else { s };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let there = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == far && far != here.vertex)
        .and_then(|c| plane_crossing(body, plan, c))
        .filter(|x| x.edge == here.edge);
    let (Some(there), Some(near), Some(away)) = (
        there,
        body.vertex(here.vertex).map(scx_brep::Vertex::point),
        body.vertex(far).map(scx_brep::Vertex::point),
    ) else {
        return false;
    };
    let left = band_left(
        &here.ring,
        [(near, here.point), (away, there.point)],
        curve.point(interval.mid()),
    );
    !(left > body.resolution().approx().mm())
}

/// The length along `ring`'s spine that two turns leave of its band: each end of its edge with
/// the place its mitre leaves the shared support ([`Lift::from`]), and the edge's middle, all read
/// about the torus's axis. None or less where the two mitres meet or pass each other.
fn band_left(ring: &Ring, [(near, from), (away, to)]: [(Point3, Point3); 2], mid: Point3) -> f64 {
    let (o, x, y) = (
        ring.frame.origin(),
        ring.frame.x().as_vec(),
        ring.frame.y().as_vec(),
    );
    let angle = |p: Point3| fmath::atan2((p - o).dot(y), (p - o).dot(x));
    let turn = |d: f64| d.rem_euclid(TAU);
    let (a0, a1) = (angle(near), angle(away));
    // the edge's sense about the axis from `near`, and its sweep
    let (sense, sweep) = if turn(angle(mid) - a0) < turn(a1 - a0) {
        (1.0, turn(a1 - a0))
    } else {
        (-1.0, turn(a0 - a1))
    };
    let from = wrap_angle(sense * (angle(from) - a0));
    let to = sweep + wrap_angle(sense * (angle(to) - a1));
    (to - from) * ring.major
}

/// Solves the turn mitre at `v` of a cylinder and a torus round on one plane support, `[a,
/// b]` (row `BL54d`; [`plane_turn`] routes it): the curve both rounds meet in, from their
/// rails' crossing on the shared support to the point where their side rails leave across
/// the sharp edge, ends both faces as their one rib; each rail is trimmed to its end of it.
///
/// The mitre is exact in closed form ([`Lift`]) but not rational: the rib is its cubic fit
/// ([`fit_within`]) with a certified same-parameter bound that counts how far the closed form
/// stands off either round ([`Lift::off`]): the two within half the resolution's approximation
/// tolerance, or where the rounds are read in one frame more loosely than a quarter of it,
/// within the tolerance ([`fitted_mitre`]).
///
/// # Errors
///
/// [`CornerError::Shape`] where the faces are not such a pair or the side point is not on
/// both; [`CornerError::Apart`] where the side rails end apart, or a rail end misses the
/// mitre's end; [`CornerError::Fit`] where the fit is not certified within the aim;
/// [`CornerError::Trim`] and [`CornerError::Pcurve`] for the rails and the rib;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn plane_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((_, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let support = body.face(a0.face).ok_or(CornerError::Faces)?;
    let (ra, rb) = (round_of(fa), round_of(fb));
    let (cyl, tor, plane, _) =
        plane_pair([ra.as_ref(), rb.as_ref()], support.surface()).ok_or(CornerError::Shape)?;
    let tol = res.approx().mm();
    let spines = Spines::of(&cyl, &tor, &plane, tol).ok_or(CornerError::Shape)?;
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    let (xa, xb) = (end(a1, a.2), end(b1, b.2));
    let gap = (xa - xb).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let touch = Touch::at(body, v, [fa, fb].map(|f| f.at_vertex(body, v)), tol);
    let lift = spines
        .crossing(vertex)
        .and_then(|xc| spines.lift(xc, touch.as_ref(), xa + (xb - xa) * 0.5, reach))
        .ok_or(CornerError::Shape)?;
    if lift.short > 0.0 {
        return Err(CornerError::Fit { bound: lift.short });
    }
    let (curve, over) = fitted_mitre(&lift, lift.off, tol, budget, stop)?;
    end_exact(
        body,
        all,
        v,
        [a, b],
        &curve,
        over,
        None,
        None,
        reach,
        res,
        budget,
        stop,
    )
}

/// The most work, in units of the budget, the fit of a mitre in closed form may take. Chosen, not
/// derived: 18 times the most any of 324 mitres of plates took (3,640; the least 1,165), and some
/// 0.2 s where a fit goes nowhere. One that comes to it is refused as a fit past the aim
/// ([`CornerError::Fit`]), so a turn asked mitred first goes on to the next; the caller's own
/// budget running out stays [`CornerError::Exhausted`].
const MITRE_WORK: u64 = 1 << 16;

/// What `fit` makes with at most [`MITRE_WORK`] units of `budget`, its spend carried back. Work past
/// what the caller had left is the caller's budget run out, whichever limit the last charge met
/// first and however far past both it went; only work past the fit's own bound alone is a fit
/// past the aim.
///
/// # Errors
///
/// [`CornerError::Exhausted`], [`CornerError::Stopped`] and [`CornerError::Fit`].
fn own_work<T>(
    budget: &mut Budget,
    fit: impl FnOnce(&mut Budget) -> Result<T, FitError>,
) -> Result<T, CornerError> {
    let left = budget.remaining();
    let mut own = Budget::new(MITRE_WORK.min(left));
    let made = fit(&mut own);
    budget.record(own.used());
    if own.used() > left {
        return Err(CornerError::Exhausted(Exhausted {
            limit: budget.limit(),
        }));
    }
    made.map_err(|e| match e {
        FitError::Stopped(_) => CornerError::Stopped,
        _ => CornerError::Fit {
            bound: f64::INFINITY,
        },
    })
}

/// The cubic fit of a mitre in closed form that stands at most `off` off either round; with its
/// run. The fit's certified bound and `off` together are within half `tol` where `off` is within a
/// quarter. Past that (edges that cross at an angle, their rounds read within `tol` only) they are
/// within `tol`, or the mitre is refused by the two together.
fn fitted_mitre(
    mitre: &impl CurveFn<3>,
    off: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Extent1d), CornerError> {
    let aim = FitAim {
        within: (0.5 * tol - off).max(0.25 * tol),
        degree: 3,
        start: None,
        end: None,
    };
    let fitted = own_work(budget, |own| fit_within(mitre, &aim, own, stop))?;
    let bound = sum(&[fitted.bound, off]).hi;
    if fitted.ended != Ended::Within || !(fitted.bound <= aim.within) || !(bound <= tol) {
        return Err(CornerError::Fit { bound });
    }
    Ok((Curve::Nurbs(Arc::new(fitted.curve)), mitre.domain()))
}

/// Ends both analytic faces `[a, b]` of a turn at `v` on the mitre `curve` over `over`
/// (from the shared rails' crossing to the side point, either way): each rail trimmed to
/// its foot of its end of the mitre, within `reach`, its pcurves rebuilt there, and the
/// rib on both faces: where the mitre is `marched`, on its pcurves there and with its
/// record, else on its pcurves made here, exact on both surfaces unless it `stands` off them
/// within a certified bound, recorded on both uses ([`Rib::stands`]).
#[allow(clippy::too_many_arguments)]
fn end_exact(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    curve: &Curve,
    over: Extent1d,
    marched: Option<&([Curve2; 2], Arc<Recorded>)>,
    stands: Option<Length>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let (p, q) = (curve.point(over.min()), curve.point(over.max()));
    // the side point: the mitre's end nearer the side rail's end at the vertex, face a's end
    // by its index (row `PF2334`, [`FaceRail::end_point`])
    let near = a1.end_point(a.2);
    let (c, x) = if (p - near).length() <= (q - near).length() {
        (q, p)
    } else {
        (p, q)
    };
    // each rail's end: the shared ones at the crossing, the side ones at the side point; a
    // net face's (a spindle band, row `PF3164`) within its run, as [`net_mitre`] ends one
    let (net_a, net_b) = (fa.exact.is_none(), fb.exact.is_none());
    let mut ts = Vec::with_capacity(4);
    for (rail, p, net) in [
        (a0, c, net_a),
        (a1, x, net_a),
        (b0, c, net_b),
        (b1, x, net_b),
    ] {
        let (t, d) = if !net && exact_runs_on(rail) {
            curve_foot(&rail.curve, p, budget, stop)?
        } else {
            rail_foot(rail, p, budget, stop)?
        };
        if !(d <= reach) {
            return Err(CornerError::Apart { gap: d });
        }
        ts.push(in_run(rail, t));
    }
    let [ta0, ta1, tb0, tb1] = ts.as_slice() else {
        return Err(CornerError::Faces);
    };
    let first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (sh_a, sh_b) = (first(fa, fb), first(fb, fa));
    for (i, (at, shared_first, ts)) in [(a, sh_a, [*ta0, *ta1]), (b, sh_b, [*tb0, *tb1])]
        .into_iter()
        .enumerate()
    {
        let f = all
            .get_mut(at.0)
            .and_then(|f| f.get_mut(at.1))
            .ok_or(CornerError::Faces)?;
        let (edge, surface, net) = (f.lead(), f.surface.clone(), f.exact.is_none());
        let [r0, r1] = &mut f.rails;
        let (shared, side) = if shared_first { (r0, r1) } else { (r1, r0) };
        for (rail, t) in [(shared, ts[0]), (side, ts[1])] {
            if net {
                // the pcurve on a net is its `v` row whatever the run ([`trim`])
                trim(body, rail, at.2, t, res, edge)?;
                continue;
            }
            if exact_runs_on(rail) {
                run_on_to(body, rail, at.2, t, res, edge)?;
            } else {
                trim(body, rail, at.2, t, res, edge)?;
            }
            rebuild_on_blend(rail, &surface, res)?;
        }
        let rib = match marched {
            // the march's own pcurves, on the face's `uv`
            Some((on, rec)) => Rib {
                grown: None,
                curve: curve.clone(),
                over,
                on_blend: on.get(i).cloned().ok_or(CornerError::Faces)?,
                on_face: None,
                sampled: Some(Arc::clone(rec)),
                stands: None,
                standoff: None,
                corner: None,
            },
            // a net face's rib fitted on its net, as [`net_mitre`]'s ([`rib_on_net`])
            None if net => rib_on_net(f, curve, over, res, budget, stop)?,
            None => Rib {
                stands,
                ..crate::corner::rib_on(f, curve, over, res)?
            },
        };
        if let Some(e) = f.ends.get_mut(at.2) {
            *e = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// The conic two chamfer cones of one form share between `ends` (the side point and the shared
/// rails' crossing), with its run: the common curve [`crate::cone_join`] gives a Join of two such
/// (row `PF1982`), at a turn (row `PF12270`). `None` where the faces are not such cones.
fn cones_conic(
    [a, b]: [&BlendFace; 2],
    ends: [Point3; 2],
    res: Resolution,
) -> Option<(Curve, Extent1d)> {
    let (Some(ExactRound::Cone(ka)), Some(ExactRound::Cone(kb))) = (&a.exact, &b.exact) else {
        return None;
    };
    // the ball over the chord, which the curve bows out of by no more than its control point says
    let ball = (
        ends[0].midpoint(ends[1]),
        0.5 * (ends[1] - ends[0]).length(),
    );
    // as near as two places are one section's (`crate::trace`)
    let fine = res.zone().mm() / 1024.0;
    let conic = crate::cone_join::meet([ka, kb], ball, res)?.conic(ends, fine, res)?;
    let curve = Curve::Nurbs(Arc::new(conic.curve(ends[0])?));
    Some((curve, Extent1d::new(0.0, 1.0)?))
}

/// The closed-form section of chamfer faces `f` between `ends` (the side point and the shared
/// rails' crossing), and its run between them. `None` where the two surfaces have none.
///
/// Two surfaces can meet in several pieces (a cone's two nappes, two conics). The one taken
/// has both ends on it within `reach`, and is on the two faces between them, by what the
/// faces' rails are:
///
/// - *A cone or a cylinder on two circles* is its surface between two heights along its axis.
///   A height is a linear function along a conic: it turns once on a parabola or on a branch
///   of a hyperbola, and twice, half a turn apart, on an ellipse. So where the curve climbs
///   the same way at both ends of a run under half a turn, it climbs all along it, and is
///   between the two rails.
/// - *A plane on two lines* is a strip, from a straight edge, and the other face is one of
///   the kind above, whose edge is a circle on the shared support. On a shared plane that
///   axis is square to the support, so to the strip's rails: the strip is the plane between
///   two heights, and the climb settles it too. On a shared cylinder the straight edge is a
///   ruling, so the rails are along the axis and the plane is parallel to it: the curve's
///   height turns only where the plane is nearest the axis, and the way across the strip is
///   measured from there. So where the height climbs all along the run, the run goes across
///   the strip one way. A straight edge on a cone has no analytic chamfer.
/// - *A plane on two circles* is a flat ring, from a circle whose two setbacks end at one
///   height. The other face can be about another axis (two circles on one sphere), and its
///   climb says nothing of the ring: [`meets_ring`] looks for the rails along the run.
///
/// # Errors
///
/// [`CornerError::Leaves`] where the run leaves a flat ring between its ends (the march would
/// follow the same curve); [`CornerError::Shape`] where the ring is not decided;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
fn section(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, Extent1d)>, CornerError> {
    let Some((curve, over)) = climbing(f, ends, reach, res) else {
        return Ok(None);
    };
    for g in f {
        if matches!(g.surface, Surface::Plane(_))
            && meets_ring(g, (&curve, over), reach, res, budget, stop)?
        {
            return Err(CornerError::Leaves { edge: g.lead() });
        }
    }
    Ok(Some((curve, over)))
}

/// The section of a plane chamfer and a cone chamfer at the side point `x` where the plane
/// passes through the cone's apex: the cone's generator through `x`, from `x` to where it
/// crosses the two faces' rails on their shared support (`shared`), near the crossing `c`
/// of those rails. A line through the apex and a point of the cone lies on the cone; it
/// is taken where both its ends lie on the plane within the resolution's approximation
/// tolerance (the plane is flat, so the line between them is too) and its far end on both
/// shared rails within `reach`. Decided from the ends before any intersector is asked.
///
/// The line is on both surfaces only within a bound, returned with it for the rib to record
/// on both its uses (01 §2.1, as a traced rib's [`Rib::stands`]): the plane need not pass
/// exactly through the apex (in SolidCraft's plate it misses it by about `r k^2`), nor `x` lie
/// exactly on the cone. A line's distance from a plane is affine along it, so its ends bound
/// it; a cone is its own image under scaling about its apex, so the line's distance from the
/// cone at `apex + t (x - apex)` is `t` times `x`'s, at most `max(1, t)` of it over the run. The
/// bound is the larger end's plane distance plus that, plus the rounding of the readings.
///
/// The plane through the apex meets the cone in two generators. Where a plane chamfer meets
/// a cone chamfer at a near-tangent kink of their edges (row PF3039, SolidCraft's stepped
/// plate with a 1e-4 rad kink), they are nearly one, the plane tangent to the cone along a
/// generator just past the joint: the analytic section is that tangent generator, which
/// neither end lies on, and the two shared rails run within a hair of each other, so their
/// crossing `c` is placed only to about `reach` along them. The generator through `x` meets
/// both of them within the tolerance, and is the mitre.
///
/// `None` where the faces are not a plane and a cone, or the generator does not end so.
///
/// # Errors
///
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`] from the rails' feet.
fn on_generator(
    f: [&BlendFace; 2],
    shared: [&FaceRail; 2],
    [x, c]: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, Extent1d, Length)>, CornerError> {
    let plane = f.iter().find_map(|g| match &g.surface {
        Surface::Plane(p) => Some(p),
        _ => None,
    });
    let cone = f.iter().find_map(|g| match &g.surface {
        Surface::Cone(k) => Some(k),
        _ => None,
    });
    let (Some(plane), Some(cone)) = (plane, cone) else {
        return Ok(None);
    };
    let apex = cone.pole().point;
    let Ok(line) = Line::through(apex, x) else {
        return Ok(None);
    };
    // the point of the generator nearest the crossing, on x's side of the apex
    let d = line.direction();
    let tc = (c - apex).dot(d) / d.dot(d);
    let end = line.point(tc);
    let tol = res.approx().mm();
    let off_plane = plane
        .closest(x)
        .distance()
        .max(plane.closest(end).distance());
    if !(tc > 0.0 && off_plane <= tol) {
        return Ok(None);
    }
    for rail in shared {
        let (_, gap) = rail_foot(rail, end, budget, stop)?;
        if !(gap <= reach) {
            return Ok(None);
        }
    }
    let Some(over) = Extent1d::new(tc.min(1.0), tc.max(1.0)).filter(|o| o.length() > 0.0) else {
        return Ok(None);
    };
    let off_cone = over.max() * cone.closest(x).distance();
    let size = [apex, x, end]
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, v| m.max(v.abs()));
    let stands = Length::from_mm(off_plane + off_cone) + scx_num::tol::rounding_of_copies(size);
    Ok(Some((Curve::Line(line), over, stands)))
}

/// Whether the run `over` of `curve`, in the plane of the chamfer face `f` and between its
/// rails at its two ends, meets a circular rail of it further than `reach` from both.
fn meets_ring(
    f: &BlendFace,
    (curve, over): (&Curve, Extent1d),
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    let ends = [over.min(), over.max()].map(|t| curve.point(t));
    for rail in &f.rails {
        let Curve::Circle(c) = &rail.curve else {
            continue;
        };
        // the plane's curve meets the circle where it meets the cylinder on it
        let wall = Cylinder::new(*c.frame(), c.radius(), Sense::Forward)
            .map_err(|_| CornerError::Shape)?;
        // a whole turn of its arc lengths, about the circle's height
        let turn = Extent2d::from_intervals(
            Extent1d::new(0.0, TAU * c.radius().mm()).ok_or(CornerError::Shape)?,
            Extent1d::new(-1.0, 1.0).ok_or(CornerError::Shape)?,
        );
        let hits = scx_surface::intersect_curve(
            curve,
            &over,
            &Surface::Cylinder(wall),
            &turn,
            res,
            budget,
            stop,
        )
        .map_err(meeting_refused)?;
        let away = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Point { point, .. } => {
                ends.iter().all(|e| !((*point - *e).length() <= reach))
            }
            CurveSurfaceHit::Overlap { .. } => true,
        };
        if hits.iter().any(away) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The piece the chamfer faces `f` meet in with both `ends` on it within `reach`, and its run
/// between them, climbing all along it on each cone and cylinder ([`section`]).
fn climbing(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
) -> Option<(Curve, Extent1d)> {
    let [fa, fb] = f;
    climbing_on(
        [(&fa.surface, face_box(fa)?), (&fb.surface, face_box(fb)?)],
        ends,
        reach,
        res,
    )
}

/// [`climbing`] on the surfaces themselves, each over a box of its parameters.
fn climbing_on(
    s: [(&Surface, Extent2d); 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
) -> Option<(Curve, Extent1d)> {
    let [(sa, da), (sb, db)] = s;
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        analytic::intersect(sa, &da, sb, &db, [Accuracy::ZERO; 2], res)
    else {
        return None;
    };
    let axes = s.map(|(s, _)| match s {
        Surface::Cone(c) => Some(c.frame().z().as_vec()),
        Surface::Cylinder(c) => Some(c.frame().z().as_vec()),
        _ => None,
    });
    curves
        .into_iter()
        .filter(|c| c.near == Length::ZERO)
        .find_map(|piece| {
            let curve = piece.curve;
            let mut at = [0.0; 2];
            for (t, p) in at.iter_mut().zip(ends) {
                let foot = *curve.invert(p, None).ok()?.foot();
                if !(foot.distance <= reach) {
                    return None;
                }
                *t = foot.at;
            }
            let [t0, t1] = at;
            let over = if curve.domain().period().is_some() {
                crate::corner::short_arc(t0, t1)?
            } else {
                Extent1d::new(t0.min(t1), t0.max(t1)).filter(|o| o.length() > 0.0)?
            };
            let [d0, d1] = [over.min(), over.max()].map(|t| curve.tangent_dir(t, Approach::Above));
            let (d0, d1) = (d0?.as_vec(), d1?.as_vec());
            axes.iter()
                .flatten()
                .all(|z| d0.dot(*z) * d1.dot(*z) > 0.0)
                .then_some((curve, over))
        })
}

/// Solves the turn mitre at `v` of two analytic faces, `[a, b]`: two chamfers
/// ([`chord_turn`], row `PF901`) on the closed form their surfaces meet in ([`section`]),
/// and where they have none, or the faces are two rounds on one curved support (row `NP1`;
/// [`exact_turn`] routes it), on the pin's `calc_nx2_vert_fillet_x_fillet`: the
/// two round surfaces marched (`srf_srf_intersection`, [`crate::rib_march`]) from the side
/// point, where both side rails leave across the sharp edge, to the shared rails' crossing,
/// where the rounds touch on the shared support (a tangent end, closed by a chord). The
/// faces stay analytic; the rib is sampled, owed its certificate ([`Owed::RibTangentEnd`],
/// or [`Owed::RibTrace`] where the march ends on no tangent end), as [`marched_mitre`]'s.
///
/// Two rounds of one radius on two arcs that touch at `v` ([`TwoRings`], row `PF9558`) meet in
/// closed form, fitted and certified as [`plane_mitre`]'s.
///
/// # Errors
///
/// [`CornerError::Apart`] where the side rails end apart, the shared rails do not cross,
/// or a rail end misses the mitre's end; [`CornerError::Leaves`] where the closed form
/// leaves a flat ring between its ends; [`CornerError::Trace`] where the march finds no
/// rib between the two ends; [`CornerError::Trim`] and [`CornerError::Pcurve`] for the
/// rails and the rib; [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn exact_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Owed>, CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    let (xa, xb) = (end(a1, a.2), end(b1, b.2));
    let gap = (xa - xb).length();
    if !(gap <= reach) {
        return exact_side_turn(body, all, v, [a, b], [xa, xb], reach, res, budget, stop);
    }
    let x = xa + (xb - xa) * 0.5;
    let tol = res.approx().mm();
    let touch = Touch::at(body, v, [fa, fb].map(|f| f.at_vertex(body, v)), tol);
    // two rounds of one radius whose edges, two arcs, touch: their mitre in closed form (row
    // `PF9558`)
    if let Some(touch) = &touch
        && let (Some(ra), Some(rb)) = (round_of(fa), round_of(fb))
        && let (Some(ra), Some(rb)) = (Ring::of(&ra), Ring::of(&rb))
        && a0.face == b0.face
        && let Some(Surface::Plane(plane)) = body.face(a0.face).map(scx_brep::Face::surface)
        && let Some(mitre) = TwoRings::of([&ra, &rb], plane, touch, x, tol)
    {
        let (curve, over) = fitted_mitre(&mitre, mitre.off, tol, budget, stop)?;
        return end_exact(
            body,
            all,
            v,
            [a, b],
            &curve,
            over,
            None,
            None,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| None);
    }
    let (c, gap) = crossing(a0, b0, x, budget, stop)?;
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let chamfers = matches!((&fa.exact, &fb.exact), (Some(ea), Some(eb)) if chamfered([ea, eb]));
    // two chamfers: a plane through a cone's apex on the generator through the side point
    // ([`on_generator`], decided from the ends, refusing nothing: no retry), else their
    // closed-form section
    // closed forms on both surfaces, exact, except the generator, within its returned bound
    let found = if chamfers {
        match on_generator([fa, fb], [a0, b0], [x, c], reach, res, budget, stop)? {
            Some((curve, over, stands)) => Some((curve, over, Some(stands))),
            None => section([fa, fb], [x, c], reach, res, budget, stop)?
                .or_else(|| cones_conic([fa, fb], [x, c], res))
                .map(|(curve, over)| (curve, over, None)),
        }
    } else {
        None
    };
    if let Some((curve, over, stands)) = found {
        return end_exact(
            body,
            all,
            v,
            [a, b],
            &curve,
            over,
            None,
            stands,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| None);
    }
    // two plane rounds of unequal radii (row `PF933`): their section in closed form, the
    // class decided before it is asked (row `PF1004`)
    if tee(body, [fa, fb]) {
        let (curve, over) = tee_section([fa, fb], [x, c], reach, res, budget, stop)?;
        return end_exact(
            body,
            all,
            v,
            [a, b],
            &curve,
            over,
            None,
            None,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| None);
    }
    let (m, sampled) = march_rounds([fa, fb], [x, c], reach, res, budget, stop)?;
    end_exact(
        body,
        all,
        v,
        [a, b],
        &m.curve,
        m.over,
        Some(&(m.on, sampled)),
        None,
        reach,
        res,
        budget,
        stop,
    )
    .map(|()| None)
}

/// The box in round `f`'s `uv` about `ends` (their feet on its surface, within its
/// [`face_box`]), widened each way by half its larger side and kept to the face's box: where
/// the march would go from one end to the other, so the intersector is asked there, as the
/// pin's march is, and not across the whole face, past the round's other end (the turn's
/// other vertex, a tangent end the intersector need not resolve here). `None` where the face
/// has no box or an end has no foot on it.
fn near_box(
    f: &BlendFace,
    ends: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, CornerError> {
    let Some(d) = face_box(f) else {
        return Ok(None);
    };
    let mut at = Vec::with_capacity(2);
    for q in ends {
        match f.surface.invert(q, None, Some(&d), budget, stop) {
            Ok(i) => at.push(i.into_foot().at),
            Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
            Err(_) => return Ok(None),
        }
    }
    let Some(b) = Extent2d::hull(at) else {
        return Ok(None);
    };
    let (u, v) = (b.x_interval(), b.y_interval());
    let w = 0.5 * u.length().max(v.length());
    let near = Extent1d::new(u.min() - w, u.max() + w).zip(Extent1d::new(v.min() - w, v.max() + w));
    Ok(near.and_then(|(u, v)| Extent2d::from_intervals(u, v).intersect(d)))
}

/// [`traced_rounds`]'s rib: the curve, its run, its pcurves on the two rounds, its record (the
/// certificate's bound, or the sampled check's) and how far the pcurves stand from it
/// ([`Rib::stands`]).
pub(crate) type Traced = (Curve, Extent1d, [Curve2; 2], Arc<Recorded>, Option<Length>);

/// The rib of rounds `f` by the general intersector (the pin's second method in
/// `srf_srf_intersection`, [`exact_side_turn`]'s retry): the branch of their surfaces'
/// section over the faces' boxes with both `ends` (the side point and the shared rails' crossing)
/// within `reach`, its arc between them, certified to the resolution's approximation
/// tolerance, or, where the certificate is wider, sampled within it and owing `owed`:
/// [`Owed::RibTangentEnd`] into a tangent end, else [`Owed::RibTrace`]. `None` where the intersector declines, finds no such branch, or answers only
/// through its own retry (PF1216), which would go unrecorded here.
///
/// # Errors
///
/// [`CornerError::Trace`] where the branch is neither certified nor sampled within the
/// tolerance;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
pub(crate) fn traced_rounds(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    owed: Owed,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, CornerError> {
    let [fa, fb] = f;
    let (Some(da), Some(db)) = (
        near_box(fa, ends, budget, stop)?,
        near_box(fb, ends, budget, stop)?,
    ) else {
        return Ok(None);
    };
    let within = res.approx();
    let traced = match scx_ssi::general::intersect(
        &fa.surface,
        &da,
        &fb.surface,
        &db,
        [Accuracy::ZERO; 2],
        res,
        within,
        budget,
        stop,
    ) {
        Ok(t) => t,
        Err(SsiError::Budget(x)) => return Err(CornerError::Exhausted(x)),
        Err(SsiError::Stopped) => return Err(CornerError::Stopped),
        Err(_) => return Ok(None),
    };
    if traced.debts().next().is_some() {
        return Ok(None);
    }
    let [x, c] = ends;
    for branch in traced.branches {
        let curve = Curve::Nurbs(branch.curve.clone());
        let (tx, dx) = curve_foot(&curve, x, budget, stop)?;
        let (tc, dc) = curve_foot(&curve, c, budget, stop)?;
        if !(dx <= reach && dc <= reach) {
            continue;
        }
        let Some(over) = Extent1d::new(tc.min(tx), tc.max(tx)).filter(|o| o.length() > 0.0) else {
            continue;
        };
        let mid = curve.point(over.mid());
        if !f.iter().all(|g| between_rails(g, mid, reach)) {
            continue;
        }
        let cert = &branch.certificate;
        if cert.curve.to_surfaces() <= within
            && !cert
                .on_surface
                .iter()
                .any(|o| matches!(o, OnSurface::Within(w) if !(*w <= within)))
        {
            // a fitted curve: recording no bound would claim it exact (row PF1568)
            let rec = Arc::new(Recorded {
                acc: Accuracy::new(cert.curve.to_surfaces()).ok_or(CornerError::Shape)?,
                basis: Basis::Certified(cert.curve.cert(Reads::NONE)),
            });
            let stands = crate::geom::traced_stands([&fa.surface, &fb.surface], cert);
            return Ok(Some((curve, over, branch.pcurves, rec, Some(stands))));
        }
        // a branch into a tangent end, where the rounds touch on their shared support, is
        // not certified to the tolerance there (its enclosure widens as the surfaces turn
        // together): it is taken on the pin's own sampled check, as the march's chord into
        // that end is ([`Owed::RibTangentEnd`]), its pcurves within the tolerance of the
        // curve at every station, else refused; so is a branch no certificate holds elsewhere
        // ([`Owed::RibTrace`])
        let tol = within.mm();
        let mut gap = 0.0_f64;
        for (surface, pc) in [&fa.surface, &fb.surface].into_iter().zip(&branch.pcurves) {
            let g = crate::geom::sampled_gap(surface, pc, &curve, over, tol)
                .ok_or(CornerError::Trace(SsiError::Uncertified { at: c }))?;
            gap = gap.max(g);
        }
        let rec = Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(gap.max(f64::EPSILON))).ok_or(CornerError::Shape)?,
            basis: Basis::Sampled { owed },
        });
        return Ok(Some((curve, over, branch.pcurves, rec, None)));
    }
    Ok(None)
}

/// Whether faces `f` are two plane rounds of unequal radii in the tangent tee (row
/// `PF1004`), decided on the input doubles before any section is asked: both surfaces are
/// cylinders, the faces share a rail on a plane support, and the cylinders' axes are exactly
/// square and exactly `R - r` apart ([`analytic::tangent_tee`]). Then [`tee_section`] is
/// their mitre's section and nothing else is; off the class by any rounding (turned bodies,
/// radii that are no doubles), the march is.
fn tee(body: &Brep, [fa, fb]: [&BlendFace; 2]) -> bool {
    let (Surface::Cylinder(ca), Surface::Cylinder(cb)) = (&fa.surface, &fb.surface) else {
        return false;
    };
    let on_plane = fa.rails.iter().any(|r| {
        fb.rails.iter().any(|q| q.face == r.face)
            && body
                .face(r.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    });
    on_plane && analytic::tangent_tee(ca, cb)
}

/// The section of two plane rounds of unequal radii turning on one support (row `PF933`),
/// in the tangent tee ([`tee`], row `PF1004`), from the side point `ends[0]` to the shared
/// rails' crossing `ends[1]`, where it closes in closed form. The pin marches the two
/// surfaces (`calc_nx2_vert_fillet_x_fillet`, `srf_srf_intersection`). Two cylinders of
/// radii `R > r` tangent to one plane, with square axes, stand `R - r` apart along that
/// plane's normal. The smaller touches the larger from inside where the shared rails cross.
/// That is the tangent tee, whose section is a nodal quartic through that point, exact and
/// certified ([`scx_ssi::analytic`], research 74 §82).
///
/// Each lobe runs from the node back to it, so the crossing is at either end of a lobe's
/// piece. The run taken has its other end at the side point, and its middle on both rounds
/// between their rails ([`between_rails`]). An end's tangent may lie square to an axis
/// (the side point's is in the side face's plane), so no climb is read from its signs.
///
/// # Errors
///
/// The pin refuses where its march finds no curve (`SurfIntFailure`); here the class is
/// decided, so a section that does not close is refused, never marched:
/// [`CornerError::TeeUnanswered`] where the closed form is not answered within a sixteenth
/// of the tolerance; [`CornerError::TeeRuns`] where not exactly one run qualifies;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
fn tee_section(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Extent1d), CornerError> {
    let [fa, fb] = f;
    let (Some(da), Some(db)) = (face_box(fa), face_box(fb)) else {
        return Err(CornerError::TeeUnanswered);
    };
    let curves =
        match analytic::intersect(&fa.surface, &da, &fb.surface, &db, [Accuracy::ZERO; 2], res) {
            Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
            // Partly one surface (an extrusion partly in a plane): no tee to read.
            Closed::Solved(Intersection::Mixed { .. }) => return Err(CornerError::TeeUnanswered),
            Closed::Solved(_) => Vec::new(),
            _ => return Err(CornerError::TeeUnanswered),
        };
    let [x, c] = ends;
    let mut found = Vec::with_capacity(1);
    for piece in curves
        .iter()
        .filter(|p| p.near == Length::ZERO && matches!(p.curve, Curve::Nurbs(_)))
    {
        let curve = &piece.curve;
        let foot = match curve.invert_within(x, Some(&piece.span), budget, stop) {
            Ok(Inversion::Inside(f)) => f,
            Err(CurveError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(CornerError::Stopped),
            Ok(Inversion::Outside(_)) | Err(_) => continue,
        };
        if !(foot.distance <= reach) {
            continue;
        }
        for tc in [piece.span.min(), piece.span.max()] {
            if !((curve.point(tc) - c).length() <= reach) {
                continue;
            }
            let Some(over) =
                Extent1d::new(tc.min(foot.at), tc.max(foot.at)).filter(|o| o.length() > 0.0)
            else {
                continue;
            };
            let mid = curve.point(over.mid());
            if f.iter().all(|g| between_rails(g, mid, reach)) {
                found.push((curve.clone(), over));
            }
        }
    }
    let runs = found.len();
    match <[_; 1]>::try_from(found) {
        Ok([one]) => Ok(one),
        Err(_) => Err(CornerError::TeeRuns { runs }),
    }
}

/// The pcurve of an analytic round's rail `rail` on its `surface` rebuilt over its run
/// (after a trim), on the rail's own turn (row PF5403): the closed form may read a periodic
/// round on any turn, so the rebuilt pcurve is moved by whole periods to where the rail's
/// pcurve stood at the run's middle. A rail moved a turn off its face's other rail gave the
/// face's box ([`face_box`]) a turn or more too many, and the round's second turn mitre
/// found its side point's foot on another turn, at that box's edge (PF5403's oneflat,
/// radius 2.5).
///
/// # Errors
///
/// [`CornerError::Pcurve`] where the pcurve has no closed form, or no exact move by whole
/// periods.
pub(crate) fn rebuild_on_blend(
    rail: &mut FaceRail,
    surface: &Surface,
    res: Resolution,
) -> Result<(), CornerError> {
    rail.on_blend = on_own_turn(rail, surface, rail.over, res)?;
    Ok(())
}

/// The pcurve of [`rebuild_on_blend`] over `over`, the run `rail` is being trimmed to.
///
/// # Errors
///
/// Those of [`rebuild_on_blend`].
pub(crate) fn on_own_turn(
    rail: &FaceRail,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
) -> Result<Curve2, CornerError> {
    let built = pcurve_of(&rail.curve, surface, over, res).map_err(CornerError::Pcurve)?;
    let d = surface.domain();
    let periods = [d.u.period(), d.v.period()];
    let t = over.mid();
    let (was, now) = (rail.on_blend.point(t), built.point(t));
    let turns = |p: Option<f64>, g: f64| p.map_or(0.0, |p| (g / p).round());
    let m = [
        turns(periods[0], was.x - now.x),
        turns(periods[1], was.y - now.y),
    ];
    if m == [0.0, 0.0] {
        return Ok(built);
    }
    scx_brep::pcurve::shifted(&built, m, periods).ok_or_else(|| {
        CornerError::Pcurve(PcurveError::NoClosedForm {
            curve: CurveKind::of(&rail.curve),
            surface: SurfaceKind::of(surface),
        })
    })
}

/// The box in face `f`'s `uv` its rails' ends span, widened by half its size each way: the
/// period of a closed round's parameters the face is in, which the march keeps to, so its
/// pcurves are on the face's own `uv`.
pub(crate) fn face_box(f: &BlendFace) -> Option<Extent2d> {
    let ends = f
        .rails
        .iter()
        .flat_map(|r| [r.over.min(), r.over.max()].map(|t| r.on_blend.point(t)));
    Extent2d::hull(ends)?.expanded_relative(0.5)
}

/// The pin's march (`srf_srf_intersection`, [`crate::rib_march`]) of two faces `f`, each on
/// its own surface where that is analytic and on its net where not, from the side point
/// `ends[0]` to `ends[1]`: the shared rails' crossing, where two rounds touch on their shared
/// support (a tangent end, closed by a chord), or a plain end ([`stepped_mitre`]'s); with its
/// record, owed its certificate ([`Owed::RibTangentEnd`], or [`Owed::RibTrace`] where the
/// march ends on no tangent end).
pub(crate) fn march_rounds(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(crate::rib_march::Marched, Arc<Recorded>), CornerError> {
    let [(sa, da), (sb, db)] = [queried(f[0])?, queried(f[1])?];
    let [fa, fb] = [own_net(f[0], &sa, da)?, own_net(f[1], &sb, db)?];
    march_on(
        [(&sa, da), (&sb, db)],
        [&fa, &fb],
        ends,
        reach,
        res,
        budget,
        stop,
    )
}

/// [`march_rounds`] of a mixed corner's ridge ([`mixed_apex`]): each analytic face's box is grown
/// to hold both ends of the ridge, with a quarter of its size past them. A chamfer of size `d` in
/// a flat wall runs on half its width past its rail, just what [`face_box`] adds, and further
/// where a support bends (row `PF10809`). A net was run on already, and its box with it.
fn march_to_apex(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(crate::rib_march::Marched, Arc<Recorded>), CornerError> {
    let mut on = Vec::with_capacity(2);
    for face in f {
        let (s, d) = queried(face)?;
        let d = match d {
            Some(d) if face.exact.is_some() => Some(box_with(&s, d, ends, budget, stop)?),
            d => d,
        };
        on.push((own_net(face, &s, d)?, s, d));
    }
    let [(fa, sa, da), (fb, sb, db)] = on.as_slice() else {
        return Err(CornerError::Faces);
    };
    march_on(
        [(sa, *da), (sb, *db)],
        [fa, fb],
        ends,
        reach,
        res,
        budget,
        stop,
    )
}

/// The box `d` of `surface`'s parameters; where `ends`' feet leave it, grown to hold them and a
/// quarter of its size past them. Each foot is taken on the turn nearest the box's middle.
fn box_with(
    surface: &Surface,
    d: Extent2d,
    ends: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extent2d, CornerError> {
    let sides = [d.x_interval(), d.y_interval()];
    let mid = Point2::new(sides[0].mid(), sides[1].mid());
    let mut out = sides;
    for p in ends {
        let (foot, _, _) = foot_on(&(surface.clone(), None), p, budget, stop)?;
        let foot = nearest_turn(surface, mid, foot, None);
        for ((o, side), x) in out.iter_mut().zip(sides).zip([foot.x, foot.y]) {
            let room = 0.25 * side.length();
            let (mut lo, mut hi) = (o.min(), o.max());
            if x < side.min() {
                lo = lo.min(x - room);
            }
            if x > side.max() {
                hi = hi.max(x + room);
            }
            *o = Extent1d::new(lo, hi).ok_or(CornerError::Shape)?;
        }
    }
    let [u, v] = out;
    Ok(Extent2d::from_intervals(u, v))
}

/// `on`, face `f`'s surface, a net cut to its own part `d` ([`own_part`]) on the same parameters:
/// to look for a foot on, and for nothing else (row `PF9453`). A joined round that runs past a whole
/// turn of its rim lies over itself at the corner, and the nearest point of the whole net was found
/// on the copy a turn away, outside the box the march keeps to, so the march declined. The cut can
/// round the control points it makes, so no distance is measured on it. An analytic face's surface,
/// and a net that is the face's own throughout, come back as they are.
fn own_net(f: &BlendFace, on: &Surface, d: Option<Extent2d>) -> Result<Surface, CornerError> {
    match d.filter(|_| f.exact.is_none()) {
        Some(d) => on.restrict(d).map_err(|_| CornerError::Shape),
        None => Ok(on.clone()),
    }
}

/// [`march_rounds`] on two surfaces, each over its box of parameters where it has one. The ends'
/// feet are looked for on `feet`, each the surface itself or a part of it on the same parameters:
/// the march starts from their parameters, and corrects and measures on the surfaces.
fn march_on(
    on: [(&Surface, Option<Extent2d>); 2],
    feet: [&Surface; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(crate::rib_march::Marched, Arc<Recorded>), CornerError> {
    let [(sa, da), (sb, db)] = on;
    let (s, dom) = ([sa, sb], [da, db]);
    let origin = Point2::new(0.0, 0.0);
    let mut at = ends.map(|p| (p, [origin; 2]));
    for (q, uv) in &mut at {
        for (slot, (surface, d)) in uv.iter_mut().zip(feet.into_iter().zip(&dom)) {
            *slot = match surface.invert(*q, None, d.as_ref(), budget, stop) {
                Ok(i) => i.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => return Err(CornerError::Shape),
            };
        }
    }
    // both ends on one sheet of a periodic surface: one end's parameters moved by whole
    // periods, within the face's box, to the copy nearest the other's (row `PF1128`: a torus
    // box wider than a turn holds two copies of an end, and a march between copies a turn
    // apart goes the long way round)
    let [(_, near), (_, far)] = &mut at;
    for (k, (surface, d)) in s.into_iter().zip(&dom).enumerate() {
        let (Some(n), Some(f)) = (near.get_mut(k), far.get_mut(k)) else {
            return Err(CornerError::Faces);
        };
        let moved_far = nearest_turn(surface, *n, *f, d.as_ref());
        let moved_near = nearest_turn(surface, *f, *n, d.as_ref());
        if (moved_far - *n).length() <= (moved_near - *f).length() {
            *f = moved_far;
        } else {
            *n = moved_near;
        }
    }
    let tol = res.approx().mm();
    let m = match crate::rib_march::between(s[0], s[1], dom, at, tol, reach, None, budget, stop) {
        Ok(m) => m,
        Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => return Err(CornerError::Stopped),
        Err(Miss::Declined) => {
            return Err(CornerError::Trace(SsiError::Untraced { at: ends[0] }));
        }
    };
    let acc = Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?;
    let owed = m.owed.unwrap_or(if m.tangent_end {
        Owed::RibTangentEnd
    } else {
        Owed::RibTrace
    });
    let rec = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    });
    Ok((m, rec))
}

/// `p` moved by whole periods of `surface` in each periodic parameter to the copy nearest
/// `near` that lies in `domain` (any copy where there is no domain); `p` itself where no copy
/// near it lies in it.
fn nearest_turn(surface: &Surface, near: Point2, p: Point2, domain: Option<&Extent2d>) -> Point2 {
    let d = surface.domain();
    let mut out = p;
    for (k, period) in [d.u.period(), d.v.period()].into_iter().enumerate() {
        let Some(period) = period.filter(|t| *t > 0.0) else {
            continue;
        };
        let (from, at) = if k == 0 {
            (near.x, out.x)
        } else {
            (near.y, out.y)
        };
        let span = domain.map(|b| {
            if k == 0 {
                b.x_interval()
            } else {
                b.y_interval()
            }
        });
        let shift = ((from - at) / period).round();
        let mut best: Option<f64> = None;
        for n in [shift, shift - 1.0, shift + 1.0] {
            let x = at + n * period;
            if span.is_some_and(|s| !s.contains_value(x, 0.0)) {
                continue;
            }
            if best.is_none_or(|b| (x - from).abs() < (b - from).abs()) {
                best = Some(x);
            }
        }
        if let Some(x) = best {
            out = if k == 0 {
                Point2::new(x, out.y)
            } else {
                Point2::new(out.x, x)
            };
        }
    }
    out
}

/// A circle's foot `t` on `rail`, in the period of its run.
pub(crate) fn in_run(rail: &FaceRail, t: f64) -> f64 {
    match rail.curve.domain().period() {
        Some(period) => t - period * ((t - rail.over.mid()) / period).round(),
        None => t,
    }
}

/// The direction of `p` across the tube of `round`, from its spine: a circular round's
/// section is the arc from one rail's direction to the other's.
fn tube_direction(round: &ExactRound, p: Point3) -> Option<Vec2> {
    let (f, spine) = match round {
        ExactRound::Cylinder(c) => (c.frame(), None),
        // a linear rolling-ball law's cone (row PF712): the section across its axis
        ExactRound::Cone(c) => (c.frame(), None),
        ExactRound::Torus(t) => (t.frame(), Some(t.major().mm())),
        _ => return None,
    };
    let w = p - f.origin();
    let (x, y) = (w.dot(f.x().as_vec()), w.dot(f.y().as_vec()));
    Some(match spine {
        None => Vec2::new(x, y),
        Some(major) => Vec2::new(fmath::hypot(x, y) - major, w.dot(f.z().as_vec())),
    })
}

/// Whether `p`, on the surface of the circular round `f`, is on the round itself, the arc
/// (less than a half turn) between its two rails, not on the surface past a rail; on a
/// chamfer's cone, the generator between its two circles. Past a
/// rail the surface leaves the face the rail is tangent to as `r (1 - cos)` of the angle:
/// where that is at most `within`, `p` is on that face as well as a vertex can be, and passes.
pub(crate) fn between_rails(f: &BlendFace, p: Point3, within: f64) -> bool {
    let Some(round) = &f.exact else {
        return false;
    };
    // a chamfer's cone between two of its circles (row `PF1297`): its section is the
    // generator from one rail to the other, so `p` is on the face between the rails' heights
    // along the axis, and past a rail by no more than `within` along it
    if let ExactRound::Cone(c) = round
        && f.rails.iter().all(|r| matches!(r.curve, Curve::Circle(_)))
    {
        let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
        let h = |q: Point3| (q - o).dot(z);
        let [h0, h1] = f.rails.each_ref().map(|r| h(r.curve.point(r.over.mid())));
        let hp = h(p);
        return h0.min(h1) - within <= hp && hp <= h0.max(h1) + within;
    }
    // a chamfer's plane between two line rails (row `BL22b`): its section is the segment
    // between the rails' feet of `p`, so `p` is on the face between them, and past a rail by
    // no more than `within` across them
    if let ExactRound::Plane(_) = round
        && let [Curve::Line(l0), Curve::Line(l1)] = f.rails.each_ref().map(|r| &r.curve)
    {
        let foot = |l: &Line| {
            let d = l.direction();
            l.origin() + d * d.dot(p - l.origin())
        };
        let (q0, q1) = (foot(l0), foot(l1));
        let w = q1 - q0;
        let (len, s) = (w.length(), w.dot(p - q0));
        return len > 0.0 && -within * len <= s && s <= len * (len + within);
    }
    let at = |q: Point3| tube_direction(round, q);
    let [r0, r1] = f.rails.each_ref().map(|r| at(r.curve.point(r.over.mid())));
    let (Some(a), Some(b), Some(p)) = (r0, r1, at(p)) else {
        return false;
    };
    let turn = |v: Vec2, w: Vec2| v.x * w.y - v.y * w.x;
    let way = turn(a, b);
    let off = |rail: Vec2| {
        let r = fmath::hypot(rail.x, rail.y);
        r - (rail.x * p.x + rail.y * p.y) / r
    };
    (turn(a, p) * way > 0.0 || off(a) <= within) && (turn(p, b) * way > 0.0 || off(b) <= within)
}

/// The cut of the round `deep` by the shallower one's side face `plane`, beside `at`: a
/// cylinder's circle or ellipse, a cone's conic ([`crate::law_turn::cone_cut`], rows `PF712`,
/// `PF6449`), or a torus's meridian circle where the plane holds its axis
/// (within `tol` over the tube, as [`scx_ssi::analytic`] reads it). `None` for any other
/// plane: a torus's cut there has no closed form.
pub(crate) fn side_cut(deep: &ExactRound, plane: &Plane, at: Point3, tol: f64) -> Option<Curve> {
    let torus = match deep {
        ExactRound::Cylinder(c) => return crate::corner::cylinder_cut(c, plane),
        // a linear rolling-ball law's cone (row PF712)
        ExactRound::Cone(c) => {
            return crate::law_turn::cone_cut(c, plane, at, Resolution::new(Length::from_mm(tol))?);
        }
        ExactRound::Torus(t) => t,
        // a chamfer's plane (row `BL22b`, the plane the deeper): the line the two planes meet
        // in, through the point of it nearest `at`
        ExactRound::Plane(p) => return planes_cut(p, plane, at),
        _ => return None,
    };
    let (o, z) = (torus.frame().origin(), torus.frame().z().as_vec());
    let (n, r) = (plane.frame().z().as_vec(), torus.minor());
    let off = n.dot(plane.frame().origin() - o);
    if !(off.abs() + n.dot(z).abs() * r.mm() <= tol) {
        return None;
    }
    let out = n.cross(z).normalized()?;
    let side = if (at - o).dot(*out) < 0.0 { -1.0 } else { 1.0 };
    let centre = o + out * (side * torus.major().mm());
    let circle = Circle::new(Frame::new(centre, n, *out)?, r, Sense::Forward).ok()?;
    Some(Curve::Circle(circle))
}

/// Where the side rail `rail` crosses the plane `plane` nearest its end `k` (row `BL22b`): a
/// line's one crossing ([`crate::corner::rail_meets`]); a circle's, `A cos t + B sin t = D`
/// in its own frame, the root of the two nearest the end. `None` for a rail that misses the
/// plane or is neither.
fn rail_on_plane(rail: &FaceRail, k: usize, plane: &Plane) -> Option<f64> {
    let c = match &rail.curve {
        Curve::Line(_) => {
            return crate::corner::rail_meets(rail, k, &Surface::Plane(*plane));
        }
        Curve::Circle(c) => c,
        _ => return None,
    };
    let (n, f) = (plane.frame().z().as_vec(), c.frame());
    let r = c.radius().mm();
    let (a, b) = (
        r * n.dot(f.x().as_vec()),
        r * c.sense().sign() * n.dot(f.y().as_vec()),
    );
    let d = n.dot(plane.frame().origin() - f.origin());
    let h = fmath::hypot(a, b);
    let q = d / h;
    if !(h > 0.0 && q.abs() <= 1.0) {
        return None;
    }
    let (phi, half) = (fmath::atan2(b, a), fmath::acos(q));
    let end = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    // each root moved by whole turns to the nearest the end
    let near = |t: f64| t + TAU * ((end - t) / TAU).round();
    [near(phi - half), near(phi + half)]
        .into_iter()
        .min_by(|x, y| (x - end).abs().total_cmp(&(y - end).abs()))
}

/// The line where the planes `a` and `b` meet, its origin the point of it nearest `at`
/// (`at + x n_a + y n_b` on both planes). `None` for planes that do not cross (parallel, or
/// too near it for the solve to have a value).
fn planes_cut(a: &Plane, b: &Plane, at: Point3) -> Option<Curve> {
    let (na, nb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let dir = na.cross(nb).normalized()?;
    let c = na.dot(nb);
    let det = 1.0 - c * c;
    let (ra, rb) = (
        na.dot(a.frame().origin() - at),
        nb.dot(b.frame().origin() - at),
    );
    let (x, y) = ((ra - c * rb) / det, (rb - c * ra) / det);
    let origin = at + na * x + nb * y;
    if !(origin.x.is_finite() && origin.y.is_finite() && origin.z.is_finite()) {
        return None;
    }
    Line::new(origin, *dir).ok().map(Curve::Line)
}

/// The parameter where the line `rail` meets cylinder `cyl` nearest its end `k`, inside its run
/// or past that end (row `PF933`: beside a reflex angle the shallower round's side rail reaches
/// the sharp edge outside the deeper round and runs on, on its side face's plane, to meet it),
/// and whether it is known closer than the approximation tolerance. `None` for a rail that is
/// no line, a line along the axis or missing the cylinder, or a nearest meeting past the rail's
/// other end.
///
/// The meetings are the roots of `a t² + 2 b t + c`, however short the line's way through the
/// cylinder is beside its run (row `PF12713`: a round of 0.06 on an edge of 30). Whether there
/// are any, which is the nearer, whether it is past the other end and whether the end is midway
/// between them are read off the signs of expansions of the stored line and cylinder, so they
/// are exact; the root itself is enclosed.
///
/// # Errors
///
/// [`CornerError::Contenders`] where the end lies between two meetings more than `res`'s zone
/// apart and as far from both within it: as [`nearest_of`], neither is taken.
/// [`CornerError::Shape`] where the meeting has no finite enclosure.
fn line_on_cylinder(
    rail: &FaceRail,
    k: usize,
    cyl: &Cylinder,
    res: Resolution,
) -> Result<Option<(f64, bool)>, CornerError> {
    let Curve::Line(l) = &rail.curve else {
        return Ok(None);
    };
    // the line's offset and direction across the axis `u`, each by `|u|`
    let u = expansion::vec3(cyl.frame().z().as_vec());
    let offset = expansion::difference3(l.origin(), cyl.frame().origin());
    let across = expansion::cross3(&offset, &u);
    let along = expansion::cross3(&expansion::vec3(l.direction()), &u);
    let r = Expansion::of(cyl.radius().mm());
    let a = expansion::dot3(&along, &along);
    let b = expansion::dot3(&across, &along);
    let c = expansion::dot3(&across, &across).sub(&r.mul(&r).mul(&expansion::dot3(&u, &u)));
    let disc = b.mul(&b).sub(&a.mul(&c));
    if a.sign() == 0 || disc.sign() < 0 {
        return Ok(None);
    }
    // the parameter turned round at end 1, so that the run goes up from `from` to `far`
    let (turn, b, from, far) = if k == 0 {
        (1.0, b, rail.over.min(), rail.over.max())
    } else {
        (-1.0, b.neg(), -rail.over.max(), -rail.over.min())
    };
    // on which side of the middle between the two roots `t` lies
    let side = |t: f64| Expansion::of(t).mul(&a).add(&b).sign();
    let upper = side(from) > 0;
    let end = Expansion::of(far);
    let value = end.mul(&end.mul(&a).add(&b).add(&b)).add(&c).sign();
    let reached = if upper {
        side(far) >= 0 && value >= 0
    } else {
        side(far) >= 0 || value <= 0
    };
    if !reached {
        return Ok(None);
    }
    // twice a length in mm along the line, `x / a` in its parameter, against the zone: the
    // squares of both, by `a^2`
    let d = expansion::vec3(l.direction());
    let four = Expansion::of(4.0).mul(&expansion::dot3(&d, &d));
    let zone = Expansion::of(res.zone().mm()).mul(&a);
    let zone = zone.mul(&zone);
    let off = Expansion::of(from).mul(&a).add(&b);
    let apart = four.mul(&disc).sub(&zone).sign() > 0;
    let tied = four.mul(&off.mul(&off)).sub(&zone).sign() <= 0;
    let speed = l.direction().length();
    if apart && tied {
        let margin = 2.0 * off.quotient(&a).abs() * speed;
        return Err(CornerError::Contenders { margin });
    }
    let a = a.enclosure();
    let (middle, half) = (b.neg().enclosure() / a, disc.enclosure().sqrt() / a);
    let root = if upper { middle + half } else { middle - half };
    let (t, error) = (root.mid(), (root - Ivl::from(root.mid())).mag());
    if !(t.is_finite() && error.is_finite()) {
        return Err(CornerError::Shape);
    }
    Ok(Some((turn * t, error * speed <= res.approx().mm())))
}

/// `over`, line `l`'s run, continued past its end `k` to where the line leaves the ball of
/// radius `r` about `centre` (never shortened), or `over` itself where the line misses
/// that ball.
fn run_on_within(l: &Line, over: Extent1d, k: usize, centre: Point3, r: f64) -> Extent1d {
    let (w, d) = (l.origin() - centre, l.direction());
    let (a, b, c) = (d.dot(d), 2.0 * w.dot(d), w.dot(w) - r * r);
    let disc = b * b - 4.0 * a * c;
    if !(a > 0.0 && disc >= 0.0) {
        return over;
    }
    // the roots without cancellation
    let q = -0.5 * (b + b.signum() * disc.sqrt());
    let roots = [q / a, if q == 0.0 { q / a } else { c / q }];
    let (lo, hi) = (roots[0].min(roots[1]), roots[0].max(roots[1]));
    let run = if k == 0 {
        Extent1d::new(lo.min(over.min()), over.max())
    } else {
        Extent1d::new(over.min(), hi.max(over.max()))
    };
    run.unwrap_or(over)
}

/// `over`, circle `c`'s run, continued past its end `k` round the circle to where it leaves
/// the ball of radius `r` about `centre` (row `PF1887`), never shortened and never past one
/// whole turn; `over` itself where its end `k` lies outside that ball. The squared distance
/// from `centre` is a sinusoid in the angle, `m + a cos t + b sin t` (read off the circle at
/// 0, a quarter and a half turn, so either sense holds), and the circle leaves the ball where
/// it reaches `r^2`, in closed form.
fn circle_on_within(c: &Circle, over: Extent1d, k: usize, centre: Point3, r: f64) -> Extent1d {
    let d2 = |t: f64| (c.point(t) - centre).length_squared();
    let (f0, fq, fh) = (
        d2(0.0),
        d2(0.5 * core::f64::consts::PI),
        d2(core::f64::consts::PI),
    );
    let (m, a) = (0.5 * (f0 + fh), 0.5 * (f0 - fh));
    let b = fq - m;
    let end = if k == 0 { over.min() } else { over.max() };
    if !(d2(end) <= r * r) {
        return over;
    }
    // inside the ball where `cos(t - phi) <= (r^2 - m) / amp`
    let amp = fmath::hypot(a, b);
    let reach = if amp > 0.0 && (r * r - m) / amp < 1.0 {
        let (phi, alpha) = (
            fmath::atan2(b, a),
            fmath::acos(((r * r - m) / amp).max(-1.0)),
        );
        if k == 0 {
            end - (end - (phi + alpha)).rem_euclid(TAU)
        } else {
            end + (phi + TAU - alpha - end).rem_euclid(TAU)
        }
    } else if k == 0 {
        over.max() - TAU
    } else {
        over.min() + TAU
    };
    let run = if k == 0 {
        Extent1d::new(reach.max(over.max() - TAU).min(over.min()), over.max())
    } else {
        Extent1d::new(over.min(), reach.min(over.min() + TAU).max(over.max()))
    };
    run.unwrap_or(over)
}

/// The crossing of shared rails `a` and `b` beyond their runs: of two lines (row `PF933`,
/// [`line_crossing`]), or of a line and a circle (row `PF1602`, [`line_circle_crossing`]:
/// two concave rounds across a convex sharp edge, one's shared rail a ruling of their
/// cylinder support, the other's a circle of it). `None` for two circles.
fn past_crossing(a: &FaceRail, b: &FaceRail) -> Option<(Point3, f64)> {
    match (&a.curve, &b.curve) {
        (Curve::Line(_), Curve::Line(_)) => line_crossing(a, b),
        (Curve::Line(l), Curve::Circle(c)) | (Curve::Circle(c), Curve::Line(l)) => {
            line_circle_crossing(l, c)
        }
        _ => None,
    }
}

/// Where line `l` passes circle `c`: the line's point in the circle's plane and its foot on
/// the circle, their middle and how far apart they are. `None` where the line runs along
/// the plane or meets it on the circle's axis.
fn line_circle_crossing(l: &Line, c: &Circle) -> Option<(Point3, f64)> {
    let (o, n) = (c.frame().origin(), c.frame().z().as_vec());
    let along = n.dot(l.direction());
    if !(along.abs() > 0.0) {
        return None;
    }
    let p = l.origin() + l.direction() * (n.dot(o - l.origin()) / along);
    let w = p - o;
    let across = w - n * n.dot(w);
    let len = across.length();
    if !(len > 0.0) {
        return None;
    }
    let q = o + across * (c.radius().mm() / len);
    Some((p + (q - p) * 0.5, (q - p).length()))
}

/// The foot of `p` on line or circle rail `rail`, past its run as well (a circle's in the
/// period of its run): its parameter and distance. `None` for a rail of another kind.
fn past_foot(rail: &FaceRail, p: Point3) -> Option<(f64, f64)> {
    match &rail.curve {
        Curve::Line(_) => line_foot(rail, p),
        Curve::Circle(c) => {
            let f = *c.invert(p, None).foot();
            Some((in_run(rail, f.at), f.distance))
        }
        _ => None,
    }
}

/// The crossing of the lines of shared rails `a` and `b` beyond their runs (row `PF933`):
/// the middle of their nearest points, and how far apart those are. `None` for a rail that is
/// no line, or two parallel lines.
fn line_crossing(a: &FaceRail, b: &FaceRail) -> Option<(Point3, f64)> {
    let (Curve::Line(la), Curve::Line(lb)) = (&a.curve, &b.curve) else {
        return None;
    };
    let (u, w) = (la.direction(), lb.direction());
    let d = lb.origin() - la.origin();
    let (uu, uw, ww) = (u.dot(u), u.dot(w), w.dot(w));
    let det = uu * ww - uw * uw;
    if !(det > 0.0) {
        return None;
    }
    let s = (d.dot(u) * ww - d.dot(w) * uw) / det;
    let t = (d.dot(u) * uw - d.dot(w) * uu) / det;
    let (p, q) = (la.origin() + u * s, lb.origin() + w * t);
    Some((p + (q - p) * 0.5, (q - p).length()))
}

/// The foot of `p` on the line of line rail `rail`, past its run as well: its parameter and
/// distance. `None` for a rail that is no line.
fn line_foot(rail: &FaceRail, p: Point3) -> Option<(f64, f64)> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let f = *l.invert(p, None).foot();
    Some((f.at, f.distance))
}

/// The parameter where the shallower round's side rail `rail` first meets the deeper round
/// `fd` from its end `k`, where it left its support: on a cylinder by
/// [`line_on_cylinder`] for a line, or by [`nearest_meeting`] to `vertex` for a circle (row
/// `PF7089`) and any other curve; on a cone by [`crate::law_turn::rail_on_cone`] for a line (row
/// `PF712`), by [`nearest_meeting`] to `vertex` for any other rail (row `PF6449`); on a torus where the rail,
/// a line of the plane the torus is cut by, meets the cut circle; on a torus cut off its axis,
/// where the rail meets the torus ([`first_meeting`], every meeting isolated). With it, whether
/// that is proved and not read at samples: the line's meetings with the cylinder are told apart
/// exactly, those with the torus are in closed form, and the meetings with the torus and the cone are isolated.
#[allow(clippy::too_many_arguments)]
fn rail_stops(
    rail: &FaceRail,
    k: usize,
    fd: &BlendFace,
    deep: &ExactRound,
    cut: &Cut,
    vertex: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, bool)>, CornerError> {
    Ok(match (deep, cut) {
        // a circular rail (row `PF7089`): the first round's rail on a slot's floor, run on
        // past the slot's wall to the wall's upright round. Every meeting over its circle is
        // isolated, and the one nearest the vertex taken, as on a cone below. No other curve is
        // known to come here: it would be read over its own run, and the meeting nearest the
        // vertex need not be the first along it
        (ExactRound::Cylinder(_), _) if !matches!(rail.curve, Curve::Line(_)) => {
            let Some(domain) = face_box(fd) else {
                return Ok(None);
            };
            let (over, cut) = (whole_turn(rail, k), (&fd.surface, domain));
            nearest_meeting(&rail.curve, over, vertex, cut, res, budget, stop)?
                .map(|n| (n.t, n.rivals.is_empty()))
        }
        (ExactRound::Cylinder(c), _) => line_on_cylinder(rail, k, c, res)?,
        // the line meets the circle where it meets the cylinder through it
        (ExactRound::Torus(_), Cut::Closed(Curve::Circle(c))) => {
            let Ok(through) = Cylinder::new(*c.frame(), c.radius(), Sense::Forward) else {
                return Ok(None);
            };
            crate::corner::rail_meets(rail, k, &Surface::Cylinder(through)).map(|t| (t, true))
        }
        // a chamfer's plane (row `BL22b`): where the rail crosses it
        (ExactRound::Plane(p), _) => rail_on_plane(rail, k, p).map(|t| (t, true)),
        // a linear rolling-ball law's cone (row PF712): the line's roots on the quadric
        (ExactRound::Cone(c), _) if matches!(rail.curve, Curve::Line(_)) => {
            crate::law_turn::rail_on_cone(rail, k, c).map(|t| (t, true))
        }
        // a chamfer's cone (row PF6449): any curved side rail (a circle beside a chamfered
        // circle, two faces of a cube a ball cuts) meets the cone in no closed form. Every
        // meeting over its run is isolated, and the one nearest the vertex in space is where
        // it stops, as the pin's `rail_crossing_nearest` ranks them: a long arc may meet the
        // cone again near the vertex at its far end, the first along the rail being another
        (ExactRound::Cone(_), _) => {
            let Some(domain) = face_box(fd) else {
                return Ok(None);
            };
            let over = whole_turn(rail, k);
            let cone = (&fd.surface, domain);
            nearest_meeting(&rail.curve, over, vertex, cone, res, budget, stop)?
                .map(|n| (n.t, n.rivals.is_empty()))
        }
        (ExactRound::Torus(torus), Cut::Marched) => {
            let Some(domain) = face_box(fd) else {
                return Ok(None);
            };
            let from = if k == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            // beside a reflex angle a line rail meets the torus past its end, as on a
            // cylinder ([`line_on_cylinder`]): it is searched on past end `k` as far as it stays
            // inside the ball about the torus's centre that holds the whole torus
            // (row `PF1887`): a circle, past a convex sharp edge between two concave rounds
            // on a curved support, the same way, round its own circle
            let (centre, ball) = (
                torus.frame().origin(),
                torus.major().mm() + torus.minor().mm(),
            );
            let over = match &rail.curve {
                Curve::Line(l) => run_on_within(l, rail.over, k, centre, ball),
                Curve::Circle(c) => circle_on_within(c, rail.over, k, centre, ball),
                _ => rail.over,
            };
            first_meeting(
                &rail.curve,
                over,
                from,
                (&fd.surface, domain),
                res,
                budget,
                stop,
            )?
            .map(|(t, _, once)| (t, once))
        }
        _ => None,
    })
}

/// The run a side rail is searched over for where it stops on the deeper round, from its end
/// `k`: a circle's whole turn from its other end, any other rail's own run. Beside a convex
/// sharp edge between two concave blends (a box's foot on a ball, row `PF6101`), or a concave
/// one between two convex (a slot's wall and floor, row `PF7089`), the rail stops past its
/// end, round its own circle. The pin searches a rail's whole curve (`rail_crossings`,
/// `fillet_geom/p4.rs`, over its `natural_interval`).
fn whole_turn(rail: &FaceRail, k: usize) -> Extent1d {
    let over = rail.over;
    let turn = match &rail.curve {
        Curve::Circle(_) if k == 0 => Extent1d::new(over.max() - TAU, over.max()),
        Curve::Circle(_) => Extent1d::new(over.min(), over.min() + TAU),
        _ => None,
    };
    turn.unwrap_or(over)
}

/// The deeper round's cut by the shallower one's side face.
enum Cut {
    /// In closed form ([`side_cut`]).
    Closed(Curve),
    /// A cut with no closed form (a torus's by a plane off its axis, or any round's by a
    /// curved side face): the pin's march of the round and the side face between the cut's
    /// ends (`fillet_geom::calc_fillet_int_side_face`, [`crate::corner::side_march`]),
    /// sampled.
    Marched,
}

/// Where the shallower of two rounds stops on the deeper.
struct Turn {
    /// The shallower round's side face's surface.
    side: Surface,
    /// The deeper round's cut by it.
    cut: Cut,
    /// The shallower side rail's end on the deeper round: its parameter, whether it is proved
    /// the rail's only one, its point.
    ts: f64,
    once: bool,
    fv: Point3,
}

/// The turn at `vertex` with `fd` the deeper round, run on to the side face of `fs`, whose
/// side rail stops on it from its end `k`. `None` where a plane's cut has no closed form
/// ([`side_cut`]) and the round is no torus (a torus's cut by a plane, and any cut by a
/// curved side face, is marched, [`Cut::Marched`]), the rail misses the
/// round, or it would end past one of the round's own rails by more than `reach`
/// ([`between_rails`]).
#[allow(clippy::too_many_arguments)]
fn runs_on(
    body: &Brep,
    fd: &BlendFace,
    fs: &BlendFace,
    k: usize,
    vertex: Point3,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Turn>, CornerError> {
    let Some((_, s1)) = pair(fs, fd) else {
        return Ok(None);
    };
    let Some(side) = body.face(s1.face).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    let Some(round) = fd.exact.as_ref() else {
        return Ok(None);
    };
    // a plane side face cuts a cylinder in closed form, a torus where it holds the axis, and a
    // cylinder one a chamfer's plane; any other curved one (a quadric, a torus wall, row
    // PF4741, or a spline) has none, and is marched
    // as the pin marches every side face (`calc_fillet_int_side_face`)
    let cut = match side {
        Surface::Plane(plane) => match (side_cut(round, plane, vertex, res.zone().mm()), round) {
            (Some(c), _) => Cut::Closed(c),
            (None, ExactRound::Torus(_)) => Cut::Marched,
            (None, _) => return Ok(None),
        },
        // a chamfer's plane cut by a post's wall (row `PF8166`): the ellipse, or the march
        // where the plane runs along the axis
        Surface::Cylinder(c) => match round {
            ExactRound::Plane(p) => {
                crate::corner::cylinder_cut(c, p).map_or(Cut::Marched, Cut::Closed)
            }
            _ => Cut::Marched,
        },
        _ => Cut::Marched,
    };
    let Some((ts, once)) = rail_stops(s1, k, fd, round, &cut, vertex, res, budget, stop)? else {
        return Ok(None);
    };
    let fv = s1.curve.point(ts);
    Ok(between_rails(fd, fv, reach).then_some(Turn {
        side: side.clone(),
        cut,
        ts,
        once,
        fv,
    }))
}

/// Solves the turn at `v` of two analytic rounds on one curved support, `[a, b]`, whose
/// side rails leave apart, at `ends` (row `NP1`; the pin's `calc_nx2_vert_fillet_x_fillet`
/// with its `FilletXSideFace` edge, as row `BL64a`'s [`crate::corner`] side turn on a plane
/// support): the deeper round's side rail runs on to the shallower round's side face, a
/// plane. The shallower round's side rail ends where it meets the deeper round; the two
/// rounds meet in the mitre from there to the shared rails' crossing (marched, sampled,
/// [`march_rounds`]); the deeper round runs on past and is cut by the plane ([`side_cut`]),
/// from that point to its own side rail's end. The shallower round ends on the mitre alone,
/// the deeper on the mitre and the cut ([`FaceEnd::SideCut`]). Where the march declines, the
/// mitre is the general intersector's ([`traced_rounds`], the pin's own second method, RD85),
/// and the turn owes [`Owed::PinRetry`], handed up for the caller's record.
///
/// **Which is deeper** (row `PF821`): the round whose side rail reaches the sharp edge
/// further from the vertex. Each round takes the material between its section and the
/// vertex. On the shallower round's side face, the deeper round takes what lies between its
/// cut and the vertex, and the cut starts at the deeper rail's end on the sharp edge. The
/// shallower rail's end on that edge is nearer the vertex, so it is in the part taken, and
/// the rail, followed into the body, comes out through the cut: it ends there. The deeper
/// rail's end is outside what the shallower round takes, so its rail is not cut, and meets
/// only the shallower surface's continuation past its rail. Ends no further apart along the
/// edge than `reach` are neither order, and refused.
///
/// The other order is taken only where the right one has no cut: [`between_rails`] lets it pass
/// only where what it leaves out is within `reach`. It is never taken for a cut that is merely
/// thin (row `PF8620`): the shallower round run on past its own rail turns back over the
/// material, and its cut runs back along the sharp edge, a spike as long as the two ends are
/// apart (6e-3 mm for a depth of 7e-6).
///
/// **The cut** is the deeper round's section by the shallower one's side plane: in closed
/// form where there is one ([`side_cut`]); a torus cut off its axis has none, and is the pin's
/// march of the torus and the plane (`calc_fillet_int_side_face`,
/// [`crate::corner::side_march`]), sampled and owed its certificate ([`Owed::SideFaceTurn`]).
///
/// # Errors
///
/// [`CornerError::Apart`] where neither round is the deeper by more than `reach`, the
/// shallower one's side face is a plane that cuts the deeper one, no torus, in no closed form
/// ([`side_cut`]), the torus's march finds no cut, a rail misses the other round or the side
/// face, the shallower rail would end past a rail of the deeper round ([`between_rails`]), or
/// the shared rails do not cross; [`CornerError::Trace`] where neither the march nor the
/// general intersector finds the mitre; [`CornerError::Shape`],
/// [`CornerError::Trim`], [`CornerError::Pcurve`], [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn exact_side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Owed>, CornerError> {
    let mut retried = None;
    let mut stands = None;
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let [xa, xb] = ends;
    let apart = CornerError::Apart {
        gap: (xa - xb).length(),
    };
    let further = (xa - vertex).length() - (xb - vertex).length();
    let (deep, shallow) = if further > reach {
        (a, b)
    } else if further < -reach {
        (b, a)
    } else {
        return Err(apart);
    };
    let mut ordered = |deep: At, shallow: At| -> Result<Option<Turn>, CornerError> {
        let (fd, fs) = (face(all, deep)?, face(all, shallow)?);
        runs_on(body, fd, fs, shallow.2, vertex, reach, res, budget, stop)
    };
    let (deep, shallow, turn) = match ordered(deep, shallow)? {
        Some(turn) => (deep, shallow, turn),
        None => (shallow, deep, ordered(shallow, deep)?.ok_or(apart)?),
    };
    let (fd, fs) = (face(all, deep)?, face(all, shallow)?);
    let (Some((d0, d1)), Some((s0, s1))) = (pair(fd, fs), pair(fs, fd)) else {
        return Err(CornerError::Faces);
    };
    let Turn {
        side,
        cut,
        ts,
        once,
        fv,
    } = turn;
    let [_, last] = &fd.rails;
    let i_deep = usize::from(d1.face == last.face);
    let side_face = s1.face;
    // beside a reflex angle the shallower side rail meets the deeper round past its end
    // ([`line_on_cylinder`]): the rounds run on past the vertex, every rail a line on a plane, so
    // the shared rails cross past their runs too and every rail is run on to its end
    let side_past = !(s1.over.min() <= ts && ts <= s1.over.max());
    // two circles on a curved support (row `PF1887`: two concave rounds across a convex
    // sharp edge on a sphere) cross inside their runs: only the shallower side rail runs on,
    // round its circle, past the sharp edge
    let circles = matches!((&s0.curve, &d0.curve), (Curve::Circle(_), Curve::Circle(_)));
    let past = side_past && !circles;
    // the deep side rail's end on the side face: a line's, run on to it; a torus's circle
    // meets it at its own end
    let td = match &d1.curve {
        Curve::Line(_) => crate::corner::rail_meets(d1, deep.2, &side).ok_or(apart)?,
        _ if deep.2 == 0 => d1.over.min(),
        _ => d1.over.max(),
    };
    let low = d1.curve.point(td);
    let (c, cgap) = if past {
        past_crossing(s0, d0).ok_or(apart)?
    } else {
        // where a round's other face closes to a point at the vertex, the rails cross ahead
        // of it along that round's rail, not beside the vertex (the pin's `rails_crossing`
        // with its closing rail, #30686): the feet start from that crossing, to second order
        let near = closing_crossing(body, v, [(fs, s0), (fd, d0)], budget, stop)?.unwrap_or(vertex);
        crossing(s0, d0, near, budget, stop)?
    };
    if !(cgap <= reach) {
        return Err(CornerError::Apart { gap: cgap });
    }
    // the cut, from the mitre's end to the deep rail's: in closed form, its ends' feet on it
    // within the reach; else the round and the side face marched between those ends
    let cut = match cut {
        Cut::Closed(cut) => {
            let (u0, d_fv) = curve_foot(&cut, fv, budget, stop)?;
            let (u1, d_low) = curve_foot(&cut, low, budget, stop)?;
            if !(d_fv <= reach && d_low <= reach) {
                return Err(CornerError::Apart {
                    gap: d_fv.max(d_low),
                });
            }
            // a conic's short arc; a cone's generator (the plane through its axis) between
            // the two feet
            let over = if cut.domain().period().is_some() {
                crate::corner::short_arc(u0, u1)
            } else {
                Extent1d::new(u0.min(u1), u0.max(u1)).filter(|o| o.length() > 0.0)
            }
            .ok_or(CornerError::Shape)?;
            Rib {
                grown: None,
                on_blend: pcurve_of(&cut, &fd.surface, over, res).map_err(CornerError::Pcurve)?,
                on_face: Some(pcurve_of(&cut, &side, over, res).map_err(CornerError::Pcurve)?),
                curve: cut,
                over,
                // it starts where the shallower round's rail meets the cylinder, which may be
                // read at samples only (row PF853)
                sampled: if once {
                    None
                } else {
                    Some(Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(d_fv.max(f64::EPSILON)))
                            .ok_or(CornerError::Shape)?,
                        basis: Basis::Sampled {
                            owed: Owed::RailEnd,
                        },
                    }))
                },
                stands: None,
                standoff: None,
                corner: None,
            }
        }
        Cut::Marched => {
            let m =
                crate::corner::side_march(&fd.surface, &side, [fv, low], reach, res, budget, stop)?
                    .ok_or(apart)?;
            let [on_blend, on_face] = m.on;
            Rib {
                grown: None,
                curve: m.curve,
                over: m.over,
                on_blend,
                on_face: Some(on_face),
                sampled: Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?,
                    basis: Basis::Sampled {
                        owed: m.owed.unwrap_or(Owed::SideFaceTurn),
                    },
                })),
                stands: None,
                standoff: None,
                corner: None,
            }
        }
    };
    // two plane rounds of unequal radii (row `PF933`): their section in closed form, its
    // pcurves on each round, the class decided before it is asked (row `PF1004`); else the
    // march, sampled
    let (curve, over, [on_s, on_d], sampled) = if tee(body, [fs, fd]) {
        let (curve, over) = tee_section([fs, fd], [fv, c], reach, res, budget, stop)?;
        let on =
            |f: &BlendFace| pcurve_of(&curve, &f.surface, over, res).map_err(CornerError::Pcurve);
        let on = [on(fs)?, on(fd)?];
        (curve, over, on, None)
    } else if let (Some(es), Some(ed)) = (&fs.exact, &fd.exact)
        && chamfered([es, ed])
        && let Some((curve, over)) = section([fs, fd], [fv, c], reach, res, budget, stop)?
    {
        // two chamfers (a cone and a plane, row `PF1297`): the closed form they meet in, as
        // at their mitre where the side rails leave at one point (row `PF901`)
        let on =
            |f: &BlendFace| pcurve_of(&curve, &f.surface, over, res).map_err(CornerError::Pcurve);
        let on = [on(fs)?, on(fd)?];
        (curve, over, on, None)
    } else {
        match march_rounds([fs, fd], [fv, c], reach, res, budget, stop) {
            Ok((m, sampled)) => (m.curve, m.over, m.on, Some(sampled)),
            // Retry, declared (RD85, PF2227; the pin's own, [`Owed::PinRetry`]): the pin's
            // `srf_srf_intersection` (`fillet_geom/p2.rs`) marches first and takes the
            // general intersector where the march fails; so here, where the march declines
            // (two rounds near tangent beside their shared support, where its steps stall),
            // the intersector's branch from the side point to the crossing
            // ([`traced_rounds`]), with its pcurves on each round
            Err(CornerError::Trace(cause)) => {
                let (curve, over, on, record, off) = traced_rounds(
                    [fs, fd],
                    [fv, c],
                    Owed::RibTangentEnd,
                    reach,
                    res,
                    budget,
                    stop,
                )?
                .ok_or(CornerError::Trace(cause))?;
                retried = Some(Owed::PinRetry);
                stands = off;
                (curve, over, on, Some(record))
            }
            Err(e) => return Err(e),
        }
    };
    // the shared rails at the crossing
    let ((t_s0, ds), (t_d0, dd)) = if past {
        (
            past_foot(s0, c).ok_or(CornerError::Faces)?,
            past_foot(d0, c).ok_or(CornerError::Faces)?,
        )
    } else {
        (
            rail_foot(s0, c, budget, stop)?,
            rail_foot(d0, c, budget, stop)?,
        )
    };
    if !(ds <= reach && dd <= reach) {
        return Err(CornerError::Apart { gap: ds.max(dd) });
    }
    let (t_s0, t_d0) = (in_run(s0, t_s0), in_run(d0, t_d0));
    let shared_first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (sh_s, sh_d) = (shared_first(fs, fd), shared_first(fd, fs));
    // the shallower round: both rails trimmed, ended on the mitre
    let f = face_mut(all, shallow)?;
    let (edge, surface) = (f.lead(), f.surface.clone());
    let [r0, r1] = &mut f.rails;
    let (sh, sd) = if sh_s { (r0, r1) } else { (r1, r0) };
    for (rail, t, past) in [(sh, t_s0, past), (sd, ts, side_past)] {
        if past {
            crate::corner::trim_rail_at(body, &surface, rail, shallow.2, t, res, edge)?;
        } else {
            trim(body, rail, shallow.2, t, res, edge)?;
            rebuild_on_blend(rail, &surface, res)?;
        }
    }
    let rib = Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend: on_s,
        on_face: None,
        sampled: sampled.clone(),
        stands,
        standoff: None,
        corner: None,
    };
    if let Some(e) = f.ends.get_mut(shallow.2) {
        *e = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    // the deeper round: its shared rail trimmed at the crossing, its side rail run on to
    // the plane; ended on the mitre and the cut
    let f = face_mut(all, deep)?;
    let (edge, surface) = (f.lead(), f.surface.clone());
    let [r0, r1] = &mut f.rails;
    let (sh, sd) = if sh_d { (r0, r1) } else { (r1, r0) };
    if past {
        crate::corner::trim_rail_at(body, &surface, sh, deep.2, t_d0, res, edge)?;
    } else {
        trim(body, sh, deep.2, t_d0, res, edge)?;
        rebuild_on_blend(sh, &surface, res)?;
    }
    if matches!(sd.curve, Curve::Line(_)) {
        crate::corner::trim_rail_at(body, &surface, sd, deep.2, td, res, edge)?;
    }
    let shared = Rib {
        grown: None,
        curve,
        over,
        on_blend: on_d,
        on_face: None,
        sampled,
        stands,
        standoff: None,
        corner: None,
    };
    if let Some(e) = f.ends.get_mut(deep.2) {
        *e = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: side_face,
            ribs: Box::new([shared, cut]),
            cut_first: i_deep == 0,
            off: [None; 2],
            gap: None,
        };
    }
    Ok(retried)
}

/// Which of the faces at `a` and `b` a stepped turn ([`stepped_mitre`]) keeps and which it
/// splits, as `(kept, split)`: the pin's `adjust_topology_nx2`, where the two rails beside the
/// vertex's other edge (each face's rail off the surface the two share, [`one_surface`]) end
/// apart, the one nearer the vertex is the small round's, split onto the side face, and the
/// farther stays. One rule for every pair: an analytic chamfer beside a net (rows `PF528`,
/// `PF962`) is the farther in every case built, and of two nets (row `PF1192` a) it decides.
/// Ends at one distance, where the pin splits nothing, are refused.
///
/// # Errors
///
/// [`CornerError::Faces`] where a face or rail is missing or the two share no surface;
/// [`CornerError::Apart`] (gap 0) where the side rails end equally far from the vertex.
fn split_of(
    body: &Brep,
    all: &[Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    res: Resolution,
) -> Result<(At, At), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let faces = |f: &BlendFace| f.rails.each_ref().map(|r| r.face);
    let [i, j] = one_surface(body, faces(fa), faces(fb)).ok_or(CornerError::Faces)?;
    let at = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let reach = |f: &BlendFace, k: usize, end: usize| -> Result<f64, CornerError> {
        let r = f.rails.get(k).ok_or(CornerError::Faces)?;
        let t = if end == 0 { r.over.min() } else { r.over.max() };
        Ok((r.curve.point(t) - at).length())
    };
    let (da, db) = (reach(fa, 1 - i, a.2)?, reach(fb, 1 - j, b.2)?);
    if (da - db).abs() <= res.approx().mm() {
        return Err(CornerError::Apart { gap: 0.0 });
    }
    Ok(if da < db { (b, a) } else { (a, b) })
}

/// Whether face `f` touches its supports along its rails: a circle-section round, analytic (a
/// cylinder or torus) or a net (row `PF3781`).
fn touches_support(f: &BlendFace) -> bool {
    match (&f.exact, &f.surface) {
        (Some(e), _) => matches!(e, ExactRound::Cylinder(_) | ExactRound::Torus(_)),
        (None, Surface::Procedural(p)) => matches!(
            p.definition(),
            Definition::Blend(b) if b.base().blend().section() == Section::Circle
        ),
        (None, _) => false,
    }
}

/// The parameter where the net's rail `curve` first meets `cut` over `over`, from its `from`
/// end, and whether it meets it there alone; every meeting is isolated
/// ([`scx_surface::intersect_curve`]), so both are proved. `None` where it meets none, or runs
/// along it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn first_meeting(
    curve: &Curve,
    over: Extent1d,
    from: f64,
    cut: (&Surface, Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3, bool)>, CornerError> {
    let hits = scx_surface::intersect_curve(curve, &over, cut.0, &cut.1, res, budget, stop)
        .map_err(meeting_refused)?;
    Ok(first_of(hits, from))
}

/// [`first_meeting`] on the net itself: each meeting of the rail with a net `cut` is taken to the
/// crossing it stands for ([`scx_surface::net_root`], proved), and the first of those is given. A
/// meeting is read to within the zone of the net. Two rounds that part slowly cross at a small angle
/// there, and a mitre from it is off by the distance over that angle: 8e-7 at 5e-3 rad is 1.7e-4,
/// past what the mitre's end may stand off (row PF12455). A meeting no crossing is proved at stays
/// as it was read, and so does one whose crossing lies nearer another meeting along the rail: a proof
/// that the rail crosses the net at a place does not say it is the crossing the meeting was read for.
/// Beside a crossing the search has missed it still cannot tell.
///
/// # Errors
///
/// As [`first_meeting`].
#[allow(clippy::too_many_arguments)]
fn first_crossing(
    curve: &Curve,
    over: Extent1d,
    from: f64,
    (cut, d): (&Surface, Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meeting>, CornerError> {
    let mut hits = scx_surface::intersect_curve(curve, &over, cut, &d, res, budget, stop)
        .map_err(meeting_refused)?;
    if let Surface::Nurbs(net) = cut {
        let mut read = Vec::with_capacity(hits.len());
        for h in &hits {
            if let CurveSurfaceHit::Point { t, .. } = h {
                read.push(*t);
            }
        }
        for h in &mut hits {
            budget
                .charge(1 + read.len() as u64)
                .map_err(CornerError::Exhausted)?;
            if let CurveSurfaceHit::Point { t, uv, point, .. } = h
                && let Some(c) =
                    crossing_from(curve, cut, net, (*t, *uv)).and_then(|r| r.over(curve, over))
                && read
                    .iter()
                    .all(|o| o == t || (c.t - *t).abs() < (c.t - o).abs())
            {
                (*t, *uv, *point) = (c.t, c.uv, c.point);
            }
        }
    }
    Ok(first_of(hits, from))
}

/// The proved crossing of the rail `curve` and `net` (`cut`, the same) by its reading at
/// `(t, uv)`. Near the size at which two rounds no longer meet Newton's second step is longer than
/// its first, which [`scx_surface::net_root`]'s own solve ends at: it is given the place the steps
/// come to.
fn crossing_from(
    curve: &Curve,
    cut: &Surface,
    net: &NurbsSurface<3>,
    (t, uv): (f64, Point2),
) -> Option<scx_surface::NetRoot> {
    let at = |[u, v, t]: [f64; 3]| -> Result<_, core::convert::Infallible> {
        let j = cut.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
        let c = curve.jet::<1>(t, Approach::Above);
        let columns = j.get(1, 0).zip(j.get(0, 1)).map(|(su, sv)| {
            let f = j.point().to_point() - curve.point(t);
            (f.to_array(), [su, sv, c.d[0] * -1.0].map(Vec3::to_array))
        });
        Ok(columns)
    };
    let settle = scx_algo::krawczyk::Settle::Residual;
    let [u, v, t] = scx_algo::krawczyk::newton_until([uv.x, uv.y, t], settle, at)
        .ok()
        .flatten()?;
    scx_surface::net_root(curve, net, t, Point2::new(u, v))
}

/// The refusal of a rail's meeting search ([`first_meeting`]): the budget's, the stop's, else
/// the intersector's own cause ([`CornerError::MeetingUndecided`],
/// [`CornerError::MeetingRefused`]).
fn meeting_refused(e: SurfaceError) -> CornerError {
    match e {
        SurfaceError::Exhausted(x) => CornerError::Exhausted(x),
        SurfaceError::Stopped => CornerError::Stopped,
        SurfaceError::Undecided { t } => CornerError::MeetingUndecided { t },
        cause => CornerError::MeetingRefused {
            cause: cause.name(),
        },
    }
}

/// Of a rail's meetings `hits` with a face, the one nearest its `from` end and whether it is
/// the only one; `None` where there is none or the rail runs along the face.
fn first_of(hits: Vec<CurveSurfaceHit>, from: f64) -> Option<Meeting> {
    let once = hits.len() == 1;
    let mut first: Option<Meeting> = None;
    for h in hits {
        let CurveSurfaceHit::Point { t, point, .. } = h else {
            return None;
        };
        if first.is_none_or(|(u, ..)| (t - from).abs() < (u - from).abs()) {
            first = Some((t, point, once));
        }
    }
    first
}

/// A rail's meeting nearest its `from` end ([`first_meeting`]): the rail's parameter, the
/// point, and whether it is the only meeting.
type Meeting = (f64, Point3, bool);

/// The rail's meeting with `cut` over `over` nearest the point `at` in space, as the pin's
/// `rail_crossing_nearest` (`fillet_geom/p4.rs`) ranks a rail's crossings by their distance
/// to the corner's vertex (row `PF5981`): [`nearest_of`] of the isolated meetings. `None`
/// where it meets none, or runs along it.
///
/// # Errors
///
/// [`CornerError::Contenders`] where two distinct meetings are as near `at` as each other
/// within `zone`, and the intersector's refusals ([`meeting_refused`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn nearest_meeting(
    curve: &Curve,
    over: Extent1d,
    at: Point3,
    cut: (&Surface, Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Nearest>, CornerError> {
    let hits = scx_surface::intersect_curve(curve, &over, cut.0, &cut.1, res, budget, stop)
        .map_err(meeting_refused)?;
    nearest_of(hits, at, res.zone().mm())
}

/// Of a rail's meetings `hits` with a face, the one nearest the point `at` in space and every
/// other distinct one (more than `zone` from it), its rivals; `None` where there is none
/// or the rail runs along the face. Unlike [`first_of`] (the first along the rail from an
/// end), the rank is the pin's: on a curved rail the two differ (a circle of radius 10 from
/// `(10, 0, 0)` meets a plane at 60 and 340 degrees: 60 is first along it, 340 nearest).
///
/// # Errors
///
/// [`CornerError::Contenders`] where the nearest rival is no more than `zone` farther from `at`.
fn nearest_of(
    hits: Vec<CurveSurfaceHit>,
    at: Point3,
    zone: f64,
) -> Result<Option<Nearest>, CornerError> {
    let mut points = Vec::with_capacity(hits.len());
    for h in hits {
        let CurveSurfaceHit::Point { t, point, .. } = h else {
            return Ok(None);
        };
        points.push((t, point, (point - at).length()));
    }
    points.sort_by(|a, b| a.2.total_cmp(&b.2));
    let Some(&(t, point, d)) = points.first() else {
        return Ok(None);
    };
    // sorted, so the first rival is the nearest `at`
    let rivals: Vec<(Point3, f64)> = points
        .iter()
        .filter(|o| (o.1 - point).length() > zone)
        .map(|o| (o.1, o.2))
        .collect();
    if let Some(&(_, e)) = rivals.first()
        && !(e - d > zone)
    {
        return Err(CornerError::Contenders { margin: e - d });
    }
    Ok(Some(Nearest {
        t,
        point,
        rivals: rivals.into_iter().map(|r| r.0).collect(),
    }))
}

/// Whether the rails' crossing `c`, refined from the chosen meeting `p`, stays on it (row
/// `PF5981`): nearer `p` than every one of its `rivals` by more than `zone`. The rival nearest
/// `c` may be any of them, not the one nearest the vertex (a rail meeting a face at -4, 0 and
/// 4 along x, the 0 chosen, refined to 4).
///
/// # Errors
///
/// [`CornerError::Strayed`] where it is not, with the signed margin
/// `min |c - rival| - |c - p|`.
fn kept_branch(c: Point3, p: Point3, rivals: &[Point3], zone: f64) -> Result<(), CornerError> {
    let own = (c - p).length();
    let margin = rivals
        .iter()
        .map(|r| (c - *r).length() - own)
        .fold(f64::INFINITY, f64::min);
    if rivals.is_empty() || margin > zone {
        Ok(())
    } else {
        Err(CornerError::Strayed { margin })
    }
}

/// A rail's meeting nearest a point in space ([`nearest_meeting`]).
#[derive(Debug, Clone)]
pub(crate) struct Nearest {
    /// The rail's parameter there.
    pub(crate) t: f64,
    /// The meeting.
    pub(crate) point: Point3,
    /// The other distinct meetings, nearest the point first.
    pub(crate) rivals: Vec<Point3>,
}

/// A rail's meeting with a face, as [`first_meeting`] asks it: the rail's curve, its run, the
/// end it is read from, the face's surface and box.
type MeetAsk<'a> = (
    &'a Curve,
    Extent1d,
    f64,
    (&'a Surface, Extent2d),
    Resolution,
);

/// Solves the turn at `v` of an analytic chamfer and a net that share no support, `[a, b]`
/// ([`stepped`], row `PF528`; the pin's `calc_rail_limited_fillet_pair`, `fillet_geom/p5.rs`),
/// or of two nets (row `PF1192` a). Which face is split is [`split_of`]'s (below, "the net"
/// is the split one, "the analytic chamfer" the kept one); a kept net is read on its net
/// continued past its box, and its cut by the side face is always marched.
/// Beside one of the vertex's other edges their supports are one surface, beside the other
/// the net's is its side face. Each chamfer ends on two ribs ([`FaceEnd::SideCut`]), the seam the
/// two share and a cut of its own:
///
/// - on the one surface the net's rail runs on past its own support's edge, on its trace, to
///   the analytic chamfer: the analytic one's rail there ends where they cross (`p`), and the
///   piece run on is the net's cut, trimming the analytic one's support;
/// - on the side face the net's rail ends where it meets the analytic chamfer (`q`), and that
///   chamfer runs on to its own rail's end, cut by the side face's surface: in closed form
///   on a plane, and on a curved side face (row `PF1192`, the pin's
///   `curved_split_end_support`) marched as the seam is, both ends proved on the face first
///   ([`curved_split_end_support`]); the route is chosen from the face, never by fallback;
/// - the seam is the two faces' march from `p` to `q` ([`march_rounds`]), sampled.
///
/// Where the two share their curved support and their side rails reach the sharp edge apart
/// (row `PF962`, the pin's `FilletXSideFace` end), the solve is the same but for `p`: the
/// rails on the shared face cross there, at the meeting nearest the corner (the pin's
/// `rail_crossing_nearest`; a net run round two corners meets the other's rail at each, row
/// `PF5981`), nearest the vertex in space as the pin ranks them (two as near are refused), within
/// the zone, and both end at `p`, so the net ends on the
/// seam alone ([`FaceEnd::Rounded`]). The face beside the net there may be analytic or a net.
/// Where the kept face is a round (row `PF3781`, F21's corners), it touches the shared support
/// along its rail, so `p` is the rails' crossing read off the rails alone ([`crossing`]), as
/// [`marched_mitre`] reads it, not proved once by the intersector; a kept net whose run ran out
/// at a stall past the vertex is not continued past that end ([`held_ends`]).
/// The analytic chamfer is cut by the net's side face as above.
///
/// # Errors
///
/// [`CornerError::Apart`] where either rail of the net misses the analytic chamfer (within
/// the trace, for the one run on), the analytic one's rail does not reach `p`, or its cut by a
/// plane side face has no closed form through its two ends; [`CornerError::SplitEndOffSupport`]
/// where an end of the cut lies off a curved side face; [`CornerError::Trace`] where a march
/// finds no seam or cut; [`CornerError::Faces`], [`CornerError::NotNet`], [`CornerError::Shape`],
/// [`CornerError::Trim`], [`CornerError::Pcurve`], [`CornerError::Contenders`] (no clear
/// nearest meeting), [`CornerError::Strayed`] (the refined crossing favours another),
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn stepped_mitre(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    proofs: Proofs,
) -> Result<(), CornerError> {
    let (at_e, at_n) = split_of(body, all, v, [a, b], res)?;
    let (fe, fn_) = (face(all, at_e)?, face(all, at_n)?);
    let faces = |f: &BlendFace| f.rails.each_ref().map(|r| r.face);
    let [i, j] = one_surface(body, faces(fe), faces(fn_)).ok_or(CornerError::Faces)?;
    // each face's rail on the one surface, then its other
    let split = |f: &BlendFace, i: usize| {
        let [r0, r1] = f.rails.clone();
        if i == 0 { (r0, r1) } else { (r1, r0) }
    };
    let ((e_one, e_own), (n_one, n_plane)) = (split(fe, i), split(fn_, j));
    let end = |r: &FaceRail, k: usize| if k == 0 { r.over.min() } else { r.over.max() };
    let apart = |p: Point3, q: Point3| CornerError::Apart {
        gap: (p - q).length(),
    };
    // the kept face's surface: an analytic chamfer's own over its face's box; a net's (row
    // `PF1192` a) its net continued past its box, as [`net_mitre`] reads it, the split rail
    // meeting it past the kept face's end
    let kept = if fe.exact.is_some() {
        (fe.surface.clone(), face_box(fe).ok_or(CornerError::Shape)?)
    } else {
        let (s, d) = net_of(fe)?;
        let d = beyond_held(&d, 0.375, held_ends(plan, fe))
            .ok_or_else(|| CornerError::NotNet { edge: fe.lead() })?;
        (
            widen(&s, d).ok_or_else(|| CornerError::NotNet { edge: fe.lead() })?,
            d,
        )
    };
    let chamfer = (&kept.0, kept.1);
    let from = end(&n_one, at_n.2);
    let low = e_one.curve.point(end(&e_one, at_e.2));
    // on a support they share (row `PF962`) the two rails cross on it, over the other rail's
    // run, so the other face may be analytic (row `PF5981`: a plane chamfer across a post's
    // top beside the deeper chamfer net round its wall, both on the cut's cylinder; the pin's
    // `calc_rail_limited_fillet_pair` meets the two whatever they are); else the other is a
    // net whose rail runs on past its own support's edge, over the rest of its net's run
    let shared = e_one.face == n_one.face;
    let past = if shared {
        n_one.over
    } else {
        let (_, net_box) = net_of(fn_)?;
        let far = if at_n.2 == 0 {
            net_box.x_min()
        } else {
            net_box.x_max()
        };
        Extent1d::new(from.min(far), from.max(far))
            .filter(|o| o.length() > 0.0)
            .ok_or_else(|| apart(n_one.curve.point(from), low))?
    };
    // row PF3781: a kept round touches the shared support along its rail, so the net's rail
    // meets it tangentially where the rails cross, an end no intersector isolates cheaply (at
    // F21's corners the proof took most of a minute each): the crossing is read off the rails
    // alone from the vertex's foot, as [`marched_mitre`] reads it, the route chosen from the
    // kept face up front
    let rails_only = shared && touches_support(fe);
    let corner = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let (tp, p, rivals) = if rails_only {
        (from, corner, Vec::new())
    } else if shared {
        // the meeting nearest the vertex in space, however many there are, as the pin's
        // `rail_crossing_nearest` ranks them (row PF5981: a chamfer net run round a post's wall
        // meets the top's chamfer rail once at each of its two corners); two as near as each
        // other are refused, and it is proved the rails' crossing below, within the zone
        let n = nearest_meeting(&n_one.curve, past, corner, chamfer, res, budget, stop)?
            .ok_or_else(|| apart(n_one.curve.point(from), low))?;
        (n.t, n.point, n.rivals)
    } else {
        // off a shared support the net's rail run on past its own support's edge meets the
        // analytic chamfer first from its corner end
        let (tp, p, _) = first_meeting(&n_one.curve, past, from, chamfer, res, budget, stop)?
            .ok_or_else(|| apart(n_one.curve.point(from), low))?;
        (tp, p, Vec::new())
    };
    // row PF2811: on the shared support `p` is where the two rails cross, read off the rails
    // themselves: the net's rail meets the other face there tangentially (the face touches
    // the support along its own rail), so a meeting `delta` off moves `p` by about
    // `sqrt(2 r delta)`, and the seam's tangent close there kinks. The rails cross
    // transversally, each net holding the exact crossing as a station (`geom::turn_stations`)
    let (tp, p) = if shared {
        let (c, gap) = crossing(&n_one, &e_one, p, budget, stop)?;
        if !(gap <= res.zone().mm()) {
            return Err(CornerError::Apart { gap });
        }
        // the refined crossing stays on the meeting chosen (row PF5981): nearer it than every
        // other, else the refinement has moved to another's; refused, not solved again
        kept_branch(c, p, &rivals, res.zone().mm())?;
        (rail_foot(&n_one, c, budget, stop)?.0, c)
    } else {
        (tp, p)
    };
    let (te, d) = rail_foot(&e_one, p, budget, stop)?;
    if !(d <= if shared { res.zone().mm() } else { reach }) {
        return Err(CornerError::Apart { gap: d });
    }
    let te = in_run(&e_one, te);
    // the net's rail on the plane, back to the chamfer
    let start = end(&n_plane, at_n.2);
    let own = e_own.curve.point(end(&e_own, at_e.2));
    // the decision site StepRailMeet (row PF3833): under Prove and Defer every meeting is
    // isolated (`first_meeting`); under Sample they are found as the pin's
    // `rail_crossing_nearest` finds them, by its global solver's seeds and Newton, the mark
    // recorded on the seam rib below. A meeting either arm misses refuses the turn alike.
    // perf: row PF3781, F21: the net's rail on F20's chamfer face meets the kept round a few
    // mrad from tangent (the chamfer folds by 6.7e-3 rad at the rib), and the proved meeting
    // there is most of F21's build under Prove and Defer (tier L, the Prove path); under Sample
    // F21's op is about the pin's (PF3833)
    let mut met_by = None;
    let ask: MeetAsk<'_> = (&n_plane.curve, n_plane.over, start, chamfer, res);
    let (tq, q, _) = proofs
        .fork_decision(
            DecisionSite::StepRailMeet,
            &mut (&mut *budget, stop),
            ask,
            |run, (c, over, from, cut, res)| {
                Ok(first_meeting(c, over, from, cut, res, run.0, run.1))
            },
            |run, lic, ask| sampled::first_meeting(lic, ask, run.0, run.1),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        .settle_with(|mark| met_by = Some(mark.site().basis()))?
        .ok_or_else(|| apart(n_plane.curve.point(start), own))?;
    // the analytic chamfer's cut by the side face, from there to its own rail's end
    let side_face = body.face(n_plane.face).ok_or(CornerError::Faces)?;
    let side = side_face.surface().clone();
    let uv = if let Surface::Plane(plane) = &side {
        // the plane about the two ends, as far each way as they are apart
        let (w, r) = (q - plane.frame().origin(), (own - q).length());
        let [x, y] = [plane.frame().x(), plane.frame().y()].map(|d| w.dot(d.as_vec()));
        Extent2d::from_bounds(x - 2.0 * r, y - 2.0 * r, x + 2.0 * r, y + 2.0 * r)
            .ok_or(CornerError::Shape)?
    } else {
        curved_split_end_support(body, n_plane.face, [q, own], res.zone().mm())?
    };
    // the cut, its route chosen up front from the side face: a plane's section with the
    // analytic chamfer in closed form; a curved face's marched, as the pin intersects the
    // chamfer with the face's own surface (`curved_split_end_support`), so no closed form is
    // tried first and nothing falls back.
    // A round's analytic face (a cylinder or torus, row `PF2459`) has no closed form here
    // ([`climbing_on`] reads a chamfer's cone or plane): it is marched as a curved side face's
    // cut is, chosen from the face up front.
    // perf: a kept net (two nets, row `PF1192` a) is cut by marching on its widened net: the
    // tilted stepped_chamfers op is 1.80G instructions against the pin's 0.37G (4.9x; the
    // analytic + net pair is 0.80G against 0.33G); no corpus case reaches it (12-06)
    // perf: a round's analytic face is marched too (row `PF2459`): the four edges up the
    // stepped part rounded 0.5 and 1 take 1.67G and 1.95G instructions against the pin's 0.70G
    // (2.4x, 2.8x; refused before); no corpus case reaches it (12-09)
    let (cut, cut_over, cut_marched) = if fe.exact.as_ref().is_some_and(crate::turn::chamfer)
        && matches!(side, Surface::Plane(_))
    {
        let (cut, over) = climbing_on([chamfer, (&side, uv)], [q, own], reach, res)
            .ok_or_else(|| apart(q, own))?;
        (cut, over, None)
    } else {
        // perf: a march even where a closed form may exist (a cone or cylinder chamfer on a
        // quadric side face); measured on the stepped_chamfers curved case only, 0.43x the
        // pin's op
        let (m, rec) = march_on(
            [(chamfer.0, Some(chamfer.1)), (&side, Some(uv))],
            [chamfer.0, &side],
            [q, own],
            reach,
            res,
            budget,
            stop,
        )?;
        let [on_c, on_side] = m.on;
        (m.curve, m.over, Some((on_c, on_side, rec)))
    };
    let (m, sampled) = march_rounds([fe, fn_], [p, q], reach, res, budget, stop)?;
    // the seam ends at `q`: where the sampled arm placed it, its record is that decision's too
    let sampled = match met_by {
        Some(basis) => Arc::new(Recorded {
            acc: sampled.acc,
            basis: sampled.basis.join(basis),
        }),
        None => sampled,
    };
    let [on_e, on_n] = m.on;
    let seam = |on_blend: Curve2| Rib {
        grown: None,
        curve: m.curve.clone(),
        over: m.over,
        on_blend,
        on_face: None,
        sampled: Some(Arc::clone(&sampled)),
        stands: None,
        standoff: None,
        corner: None,
    };
    let net_end = if shared {
        FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib: seam(on_n),
        }
    } else {
        let run_on = Extent1d::new(from.min(tp), from.max(tp))
            .filter(|o| o.length() > 0.0)
            .ok_or(CornerError::Shape)?;
        // its piece run on, on the support it trims: proved to lie on it, the two being one
        // surface only within the tolerance
        let one = body
            .face(e_one.face)
            .ok_or(CornerError::Faces)?
            .surface()
            .clone();
        let (on_face, gap) =
            crate::geom::dropped(&n_one.curve, &one, run_on, reach, res, budget, stop)?;
        let run_on = Rib {
            grown: None,
            curve: n_one.curve.clone(),
            over: run_on,
            on_blend: n_one.on_blend.clone(),
            on_face: Some(on_face),
            sampled: None,
            stands: None,
            standoff: None,
            corner: None,
        };
        FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: e_one.face,
            ribs: Box::new([seam(on_n), run_on]),
            cut_first: j == 0,
            off: [None, Some(gap)],
            gap: None,
        }
    };
    let cut_rib = if let Some((on_blend, on_side, rec)) = cut_marched {
        // the march's own pcurves, on the chamfer's surface and the side face's
        (
            Rib {
                grown: None,
                on_blend,
                on_face: Some(on_side),
                curve: cut,
                over: cut_over,
                sampled: Some(rec),
                stands: None,
                standoff: None,
                corner: None,
            },
            None,
        )
    } else {
        let aim = PcurveAim::within(res.approx().mm());
        let (on_blend, fitted) =
            match fit_pcurve(&cut, &fe.surface, cut_over, aim, res, budget, stop) {
                Ok(PcurveFit::Fitted(fit)) => (fit.curve(), Some(fit.bound)),
                Ok(fit) => (fit.curve(), None),
                Err(PcurveFitError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(PcurveFitError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => {
                    return Err(CornerError::Pcurve(PcurveError::NoClosedForm {
                        curve: CurveKind::of(&cut),
                        surface: SurfaceKind::of(&fe.surface),
                    }));
                }
            };
        (
            Rib {
                grown: None,
                on_blend,
                on_face: Some(pcurve_of(&cut, &side, cut_over, res).map_err(CornerError::Pcurve)?),
                curve: cut,
                over: cut_over,
                sampled: None,
                stands: None,
                standoff: None,
                corner: None,
            },
            fitted,
        )
    };
    let (cut_rib, fitted) = cut_rib;
    let ribs_e = Box::new([seam(on_e), cut_rib]);
    let f = face_mut(all, at_e)?;
    let (edge, surface) = (f.lead(), f.surface.clone());
    let rail = f.rails.get_mut(i).ok_or(CornerError::Faces)?;
    trim(body, rail, at_e.2, te, res, edge)?;
    // a net's rail keeps its row on the net; an analytic face's is read again on it
    if f.exact.is_some() {
        let rail = f.rails.get_mut(i).ok_or(CornerError::Faces)?;
        rebuild_on_blend(rail, &surface, res)?;
    }
    let slot = f.ends.get_mut(at_e.2).ok_or(CornerError::Faces)?;
    *slot = FaceEnd::SideCut {
        vertex: v,
        slot: 0,
        face: n_plane.face,
        ribs: ribs_e,
        cut_first: i == 1,
        off: [fitted, None],
        gap: None,
    };
    let f = face_mut(all, at_n)?;
    let edge = f.lead();
    let rail = f.rails.get_mut(1 - j).ok_or(CornerError::Faces)?;
    trim(body, rail, at_n.2, tq, res, edge)?;
    if shared {
        let rail = f.rails.get_mut(j).ok_or(CornerError::Faces)?;
        trim(body, rail, at_n.2, tp, res, edge)?;
    }
    let slot = f.ends.get_mut(at_n.2).ok_or(CornerError::Faces)?;
    *slot = net_end;
    Ok(())
}

/// The box of curved side face `face`'s parameters a stepped turn's cut is sought over (the
/// pin's `curved_split_end_support`, `fillet_geom::p5`, #23831): the cut is the analytic
/// chamfer's crossing with the face's own surface, which must hold both `ends` of the cut,
/// each on the face within `tol` (inside it or on its boundary).
///
/// # Errors
///
/// [`CornerError::SplitEndOffSupport`] where an end lies off the face, decided before any cut
/// is sought (the pin's `SplitEndSupportNotPlanar`); [`CornerError::Faces`] where the face is
/// not the body's; [`CornerError::Shape`] where it has no box of parameters.
fn curved_split_end_support(
    body: &Brep,
    face: FaceId,
    ends: [Point3; 2],
    tol: f64,
) -> Result<Extent2d, CornerError> {
    let f = body.face(face).ok_or(CornerError::Faces)?;
    for end in ends {
        if crate::tight::on_face(body, face, end, tol, false) != Some(true) {
            return Err(CornerError::SplitEndOffSupport { face });
        }
    }
    f.uv_box().ok_or(CornerError::Shape)
}

/// The surface face `f` is queried on, with its domain: its own where analytic, its net where
/// not (as [`march_rounds`] reads it), the face's own part of it ([`held_to`]).
pub(crate) fn queried(f: &BlendFace) -> Result<(Surface, Option<Extent2d>), CornerError> {
    Ok(if f.exact.is_some() {
        (f.surface.clone(), face_box(f))
    } else {
        let (net, d) = net_of(f)?;
        (held_to(net, &d)?, Some(d))
    })
}

/// A ridge of [`curved_apex`]: the two faces (indices into the corner's three) whose rails on
/// one support cross, which rail of each, and where they cross.
struct Ridge {
    faces: [usize; 2],
    rails: [usize; 2],
    from: Point3,
}

/// Solves the mitre of three chamfers at `v` where a support is curved (the
/// pin's bevel N x N corner, `fillet_geom::p4` `calc_fillet_int_2_fillets`): on each support
/// the two chamfers' rails cross ([`crossing`]); from each crossing the two chamfers meet on a
/// ridge, their surfaces' section ([`section`] where it is a closed form, else the pin's march,
/// [`march_rounds`], `srf_srf_intersection`), up to the point all three faces meet, which is the
/// pin's common point of the ridges (`global_curve_intersect`), found here on the three surfaces
/// at once ([`meet_three`]). Each rail is trimmed at its crossing and each face ends on its two
/// ridges ([`FaceEnd::Mitred`]), each ridge one rib shared by its two faces, by slot, as
/// [`crate::corner::apex`] ends plane chamfers.
///
/// Three chamfers of both convexities meet past two of them's rails, which run on over the third's
/// wedge ([`mixed_apex`], row `PF7426`).
///
/// # Errors
///
/// Those of [`mixed_apex`];
/// [`CornerError::Faces`] where the corner is not three faces each sharing one support with
/// each other; [`CornerError::Apart`] where two rails do not cross within `reach`, the three
/// faces do not meet within the tolerance, or a rail's foot misses its crossing;
/// [`CornerError::Shape`] where a normal or a foot is missing or the faces meet at no one
/// point; those of [`section`] and [`march_rounds`]; [`CornerError::Trim`] and
/// [`CornerError::Pcurve`] for the rails.
#[allow(clippy::too_many_arguments)]
pub(crate) fn curved_apex(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let at = crate::corner::ends_at(all, v);
    curved_apex_of_ends(body, plan, all, v, &at, reach, res, budget, stop)
}

/// [`curved_apex`] of the ends `at` at `v`, found already.
#[allow(clippy::too_many_arguments)]
pub(crate) fn curved_apex_of_ends(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let &[x0, x1, x2] = at else {
        return Err(CornerError::Faces);
    };
    let at = [x0, x1, x2];
    let pick = |i: usize| at.get(i).copied().ok_or(CornerError::Faces);
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut ridges: Vec<Ridge> = Vec::with_capacity(3);
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let (fi, fj) = (face(all, pick(i)?)?, face(all, pick(j)?)?);
        for (ki, ri) in fi.rails.iter().enumerate() {
            let Some(kj) = fj.rails.iter().position(|r| r.face == ri.face) else {
                continue;
            };
            let rj = fj.rails.get(kj).ok_or(CornerError::Faces)?;
            let (from, gap) = crossing(ri, rj, vertex, budget, stop)?;
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
            ridges.push(Ridge {
                faces: [i, j],
                rails: [ki, kj],
                from,
            });
        }
    }
    if ridges.len() != 3 {
        return Err(CornerError::Faces);
    }
    let start = ridges
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, r| s + (r.from - vertex))
        * (1.0 / 3.0);
    let bends =
        [0, 1, 2].map(|i| face_of(all, at, i).and_then(|f| crate::corner::bend_of(plan, f.lead())));
    let odd = match bends {
        [a, b, c] if a == b && b == c => None,
        [a, b, c] if a == b && c.is_some() => Some(2),
        [a, b, c] if a == c && b.is_some() => Some(1),
        [a, b, c] if b == c && a.is_some() => Some(0),
        _ => return Err(CornerError::Faces),
    };
    let (apex, run_on) = match odd {
        None => {
            let mut surfaces = Vec::with_capacity(3);
            for x in at {
                surfaces.push(queried(face(all, x)?)?);
            }
            let apex = meet_three(&surfaces, vertex + start, res, budget, stop)?;
            (apex, [false; 3])
        }
        Some(odd) => mixed_apex(
            body, all, at, odd, &ridges, vertex, reach, res, budget, stop,
        )?,
    };
    // each ridge from its crossing to the apex, with the march's pcurves and record if marched
    let mut curves = Vec::with_capacity(3);
    for r in &ridges {
        let [a, b] = r.faces;
        let (fa, fb) = (face(all, pick(a)?)?, face(all, pick(b)?)?);
        let ends = [r.from, apex];
        let closed = if fa.exact.is_some() && fb.exact.is_some() {
            section([fa, fb], ends, reach, res, budget, stop)?
        } else {
            None
        };
        curves.push(if let Some((curve, over)) = closed {
            (curve, over, None)
        } else {
            // the pair's faces run on past their rails to the apex, further than a face's box
            // is widened for (row `PF10809`)
            let (m, rec) = if odd.is_some() {
                march_to_apex([fa, fb], ends, reach, res, budget, stop)?
            } else {
                march_rounds([fa, fb], ends, reach, res, budget, stop)?
            };
            (m.curve, m.over, Some((m.on, rec)))
        });
    }
    for (i, &x) in at.iter().enumerate() {
        let f = all
            .get_mut(x.0)
            .and_then(|f| f.get_mut(x.1))
            .ok_or(CornerError::Faces)?;
        let (edge, surface) = (f.lead(), f.surface.clone());
        let mut ribs = Vec::with_capacity(2);
        for k in 0..2 {
            let (n, r, side) = ridges
                .iter()
                .enumerate()
                .find_map(|(n, r)| {
                    (0..2)
                        .find(|&s| r.faces.get(s) == Some(&i) && r.rails.get(s) == Some(&k))
                        .map(|s| (n, r, s))
                })
                .ok_or(CornerError::Faces)?;
            let rail = f.rails.get_mut(k).ok_or(CornerError::Faces)?;
            let (t, d) = rail_foot(rail, r.from, budget, stop)?;
            if !(d <= reach) {
                return Err(CornerError::Apart { gap: d });
            }
            let t = in_run(rail, t);
            trim(body, rail, x.2, t, res, edge)?;
            // a face run on across its rails has the same parameters: its rails' curves there
            // are still theirs, now inside its domain
            if run_on.get(i) != Some(&true) {
                rebuild_on_blend(rail, &surface, res)?;
            }
            let (curve, over, marched) = curves.get(n).ok_or(CornerError::Faces)?;
            let rib = match marched {
                Some((on, rec)) => Rib {
                    grown: None,
                    curve: curve.clone(),
                    over: *over,
                    on_blend: on.get(side).cloned().ok_or(CornerError::Faces)?,
                    on_face: None,
                    sampled: Some(Arc::clone(rec)),
                    stands: None,
                    standoff: None,
                    corner: None,
                },
                None => crate::corner::rib_on(f, curve, *over, res)?,
            };
            let [a, b] = r.faces;
            ribs.push((3 + 3 * a + b, rib));
        }
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Mitred {
                vertex: v,
                ribs,
                cuts: Vec::new(),
            };
        }
    }
    Ok(())
}

/// Face `i` of the corner's three ends `at`.
fn face_of(all: &[Vec<BlendFace>], at: [At; 3], i: usize) -> Option<&BlendFace> {
    at.get(i).and_then(|&x| face(all, x).ok())
}

/// The foot of `p` on `surface` and the surface's unit normal there.
fn foot_on(
    (surface, dom): &(Surface, Option<Extent2d>),
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point2, Point3, Vec3), CornerError> {
    let at = match surface.invert(p, None, dom.as_ref(), budget, stop) {
        Ok(i) => i.into_foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
        Err(_) => return Err(CornerError::Shape),
    };
    let n = surface
        .normal(at, [Approach::Above; 2])
        .ok_or(CornerError::Shape)?
        .as_vec();
    Ok((at, surface.point(at), n))
}

/// The apex of [`curved_apex`] where the chamfers are of both convexities (row `PF7426`; on
/// planes `corner::mixed_ends`, row `BL22b`, the pin's #23136 mitre): `odd` is the one of the
/// other convexity than the pair's. The pair's faces run on over the odd one's wedge until all
/// three meet, past the rails the pair has on the odd one's supports, so each face of the pair is
/// continued there across its rails, its chords run on ([`scx_surface::extend`]: the same surface
/// on its old domain, its parameters kept). Which faces were continued is answered with the
/// apex.
///
/// It is taken as a mitre where, each by more than `reach`: the apex, projected on the chord
/// between its nearest points of the odd chamfer's two rails, falls between them (a clearance
/// along that chord, not from the two supports, which `corner::mixed_ends` measures); it lies on
/// the side of the support the pair shares that both the pair's other rails are on
/// ([`beside_shared`]); and each support's crossing of rails is on the vertex's side of the third
/// chamfer. All are read at the points' feet on the surfaces. The three faces' common point is
/// checked to lie on each of them, not to be the only one.
///
/// # Errors
///
/// [`CornerError::ChamferOnNet`] beside a NURBS face not proved flat; [`CornerError::Shape`] where the
/// mitre does not exist, or a face does not run on; [`CornerError::Apart`] where the three faces
/// meet in no one point of theirs; those of [`meet_three`].
#[allow(clippy::too_many_arguments)]
fn mixed_apex(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    at: [At; 3],
    odd: usize,
    ridges: &[Ridge],
    vertex: Point3,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, [bool; 3]), CornerError> {
    let mut surfaces = Vec::with_capacity(3);
    for x in at {
        surfaces.push(queried(face(all, x)?)?);
    }
    // beside a curved net a chamfer is cut to another size than beside the face the net stands
    // for, with no finding (row `PF6008`): refused until it is sized right. The planes are read
    // for this alone, not built on.
    let acc = Accuracy::new(res.approx()).ok_or(CornerError::Shape)?;
    for x in at {
        let f = face(all, x)?;
        for rail in &f.rails {
            let on = body.face(rail.face).ok_or(CornerError::Faces)?.surface();
            if matches!(on, Surface::Nurbs(_))
                && crate::flat::proved_plane(body, rail.face, acc, budget, stop)
                    .map_err(|h| match h {
                        crate::flat::Halt::Exhausted(e) => CornerError::Exhausted(e),
                        crate::flat::Halt::Stopped => CornerError::Stopped,
                    })?
                    .is_none()
            {
                return Err(CornerError::ChamferOnNet {
                    edge: f.lead(),
                    face: rail.face,
                });
            }
        }
    }
    // the pair's rails cross on the support they share, the reflex one at the vertex
    let shared = ridges
        .iter()
        .find(|r| !r.faces.contains(&odd))
        .ok_or(CornerError::Faces)?;
    // where the tangent planes at the faces' feet meet: exact between planes, and between
    // others the place the faces are run on to
    let mut apex = meet_three(&surfaces, vertex, res, budget, stop)?;
    let mut run_on = [false; 3];
    for i in shared.faces {
        let x = at.get(i).copied().ok_or(CornerError::Faces)?;
        let f = face(all, x)?;
        if f.exact.is_some() {
            continue;
        }
        let slot = surfaces.get_mut(i).ok_or(CornerError::Faces)?;
        let (foot, _, _) = foot_on(slot, apex, budget, stop)?;
        let Some(d) = slot.1 else {
            return Err(CornerError::Shape);
        };
        // the apex along the chord through its foot, in the net's `v`
        let v = d.y_interval();
        let [p, q] = [v.min(), v.max()].map(|v| slot.0.point(Point2::new(foot.x, v)));
        let chord = q - p;
        let along = (apex - p).dot(chord) / chord.dot(chord);
        if !along.is_finite() {
            return Err(CornerError::Shape);
        }
        // as far again past the apex as a quarter of the chord: room for its foot, and for a
        // support that bends
        let to = v.min() + along * v.length();
        let room = 0.25 * v.length();
        let v = Extent1d::new(v.min().min(to - room), v.max().max(to + room))
            .ok_or(CornerError::Shape)?;
        let over = Extent2d::from_intervals(d.x_interval(), v);
        let wide =
            scx_surface::extend_paid(&f.surface, over, budget, stop).map_err(|e| match e {
                SurfaceError::Exhausted(x) => CornerError::Exhausted(x),
                SurfaceError::Stopped => CornerError::Stopped,
                _ => CornerError::Shape,
            })?;
        let f = face_mut(all, x)?;
        f.surface = wide.surface;
        *slot = queried(f)?;
        if let Some(done) = run_on.get_mut(i) {
            *done = true;
        }
    }
    apex = meet_three(&surfaces, apex, res, budget, stop)?;
    // on all three faces, not on their tangent planes past an end
    for s in &surfaces {
        let (_, q, _) = foot_on(s, apex, budget, stop)?;
        let gap = (q - apex).length();
        if !(gap <= res.approx().mm()) {
            return Err(CornerError::Apart { gap });
        }
    }
    // between the odd chamfer's rails, along the chord of its nearest points there
    let odd_face = face_of(all, at, odd).ok_or(CornerError::Faces)?;
    let mut feet = Vec::with_capacity(2);
    for rail in &odd_face.rails {
        let (t, _) = rail_foot(rail, apex, budget, stop)?;
        feet.push(rail.curve.point(t));
    }
    let &[p, q] = feet.as_slice() else {
        return Err(CornerError::Faces);
    };
    let across = q - p;
    let width = across.length();
    let along = (apex - p).dot(across) / width;
    if !(along > reach && along < width - reach) {
        return Err(CornerError::Shape);
    }
    // on the pair's side of the support they share: both ones' other rails'
    let mut on = None;
    let mut others = [apex; 2];
    for ((i, k), foot) in shared.faces.into_iter().zip(shared.rails).zip(&mut others) {
        let of = face_of(all, at, i).ok_or(CornerError::Faces)?;
        let (rail, other) = match k {
            0 => (&of.rails[0], &of.rails[1]),
            _ => (&of.rails[1], &of.rails[0]),
        };
        on = Some(rail.face);
        let (t, _) = rail_foot(other, apex, budget, stop)?;
        *foot = other.curve.point(t);
    }
    let support = on.and_then(|f| body.face(f)).ok_or(CornerError::Faces)?;
    let support = (support.surface().clone(), support.uv_box());
    if !beside_shared(&support, others, apex, reach, budget, stop)? {
        return Err(CornerError::Shape);
    }
    // each crossing on the vertex's side of the third chamfer
    for r in ridges {
        let third = (0..3)
            .find(|i| !r.faces.contains(i))
            .and_then(|i| surfaces.get(i))
            .ok_or(CornerError::Faces)?;
        let mut sides = [0.0; 2];
        for (side, p) in sides.iter_mut().zip([vertex, r.from]) {
            let (_, q, n) = foot_on(third, p, budget, stop)?;
            *side = n.dot(p - q);
        }
        let [of_vertex, crossing] = sides;
        if !(of_vertex.abs() > reach && crossing * of_vertex.signum() > reach) {
            return Err(CornerError::Shape);
        }
    }
    Ok((apex, run_on))
}

/// Whether `apex` stands off `support`, the one the pair of [`mixed_apex`] shares, by more than
/// `reach` on the side both `others` do, points of the pair's rails on their other supports.
/// `false` where either of them is on the support or they stand on its two sides.
fn beside_shared(
    support: &(Surface, Option<Extent2d>),
    others: [Point3; 2],
    apex: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    let mut off = |p: Point3| {
        let (_, q, n) = foot_on(support, p, budget, stop)?;
        Ok::<_, CornerError>(n.dot(p - q))
    };
    let at = off(apex)?;
    for p in others {
        let own = off(p)?;
        if !(own.abs() > reach && at * own.signum() > reach) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The point where the three surfaces `s` meet, by Newton's steps from `start` on their
/// tangent planes at the feet of each step's point (the pin's common point of two ridges,
/// read on the surfaces the ridges lie on). It is checked within the approximation tolerance
/// of each surface.
///
/// # Errors
///
/// [`CornerError::Shape`] where a foot or a normal is missing or the tangent planes meet in no
/// one point; [`CornerError::Apart`] where the steps end further than the tolerance from a
/// surface; [`CornerError::Exhausted`] and [`CornerError::Stopped`].
pub(crate) fn meet_three(
    s: &[(Surface, Option<Extent2d>)],
    start: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, CornerError> {
    let tol = res.approx().mm();
    let mut p = start;
    let mut near: [Option<Point2>; 3] = [None; 3];
    let mut gap = f64::INFINITY;
    for _ in 0..APEX_STEPS {
        let mut rows = [Vec3::new(0.0, 0.0, 0.0); 3];
        let mut rhs = [0.0; 3];
        gap = 0.0;
        for (k, (surface, dom)) in s.iter().enumerate() {
            let slot = near.get_mut(k).ok_or(CornerError::Faces)?;
            let at = match surface.invert(p, *slot, dom.as_ref(), budget, stop) {
                Ok(i) => i.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => return Err(CornerError::Shape),
            };
            *slot = Some(at);
            let q = surface.point(at);
            let n = surface
                .normal(at, [Approach::Above; 2])
                .ok_or(CornerError::Shape)?
                .as_vec();
            let h = n.dot(q - p);
            gap = gap.max(h.abs());
            if let (Some(row), Some(r)) = (rows.get_mut(k), rhs.get_mut(k)) {
                *row = n;
                *r = h;
            }
        }
        if gap <= 1e-3 * tol {
            break;
        }
        let [h0, h1, h2] = rhs;
        let d =
            crate::corner::solve3_rows(rows, Vec3::new(h0, h1, h2)).ok_or(CornerError::Shape)?;
        p += d;
    }
    if !(gap <= tol) {
        return Err(CornerError::Apart { gap });
    }
    Ok(p)
}

/// The most Newton steps [`meet_three`] takes; it converges quadratically from the rails'
/// crossings, within a few.
const APEX_STEPS: usize = 32;

pub(crate) fn face_mut(all: &mut [Vec<BlendFace>], at: At) -> Result<&mut BlendFace, CornerError> {
    all.get_mut(at.0)
        .and_then(|f| f.get_mut(at.1))
        .ok_or(CornerError::Faces)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    //! Row `BL54d`'s truth: the mitre of a cylinder and a torus round on one plane is the
    //! curve at the radius from both spines; its fit is certified within the aim, and every
    //! point of the fit stands within the aim of both rounds.

    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::fit::{CurveFn, Ended, FitAim, fit_within};
    use scx_surface::{Cylinder, Plane, Surface, Torus};

    use super::Spines;

    const R: f64 = 0.5;

    /// Review 1385U: a strip of 4,000 spans, flat but for one control point at its far end, is read to that
    /// end to say it is on no plane, and is paid for block by block: a short grant and a
    /// stop inside the walk end it there. Without the dent it is the plane it lies in.
    #[test]
    fn a_long_net_is_paid_for_whether_or_not_it_is_flat() {
        use crate::split_back::Meter;
        use scx_local::Halted;

        let long = 4000_u32;
        let knots = |n: u32| {
            let mut k = vec![0.0; 2];
            k.extend((1..n).map(f64::from));
            k.extend([f64::from(n); 2]);
            scx_nurbs::KnotVector::new(1, k).unwrap()
        };
        let strip = |dent: f64| {
            let mut rows: Vec<[f64; 3]> = (0..3)
                .flat_map(|i| (0..=long).map(move |j| [f64::from(i), 0.01 * f64::from(j), 2.0]))
                .collect();
            // the middle row's last but one
            rows[2 * long as usize] = [1.0, 0.01 * f64::from(long - 1), 2.0 + dent];
            let net = scx_nurbs_surface::Net::new(3, long as usize + 1, rows).unwrap();
            let s = scx_nurbs_surface::NurbsSurface::new(knots(2), knots(long), net, None);
            Surface::Nurbs(std::sync::Arc::new(s.unwrap()))
        };
        let other = Surface::Plane(d_top().2);
        let poles = 3 * (u64::from(long) + 1);
        for (dent, flat, all) in [(0.0, true, 4 * poles), (0.1, false, 3 * poles)] {
            let s = strip(dent);
            let run = |grant: u64, halt: u64| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut m = Meter::new(&mut budget, &stop);
                m.halt = halt;
                let on = super::flattened([&s, &other, &other], 1e-5, &mut m);
                (on, budget.used())
            };
            let (on, used) = run(u64::MAX, u64::MAX);
            let [first, _, _] = on.unwrap().unwrap();
            assert!(used >= all, "{used}");
            match &first {
                Surface::Plane(p) => {
                    assert!(flat);
                    assert!((p.frame().z().z.abs() - 1.0).abs() < 1e-12);
                    assert!((p.frame().origin().z - 2.0).abs() < 1e-9);
                }
                _ => assert!(!flat),
            }
            for at in [1, 700, poles, used / 2, used - 1] {
                let (short, _) = run(at, u64::MAX);
                assert!(matches!(short, Err(Halted::Exhausted(_))), "{at} of {used}");
                let (halted, spent) = run(u64::MAX, at);
                if at + 64 < used {
                    assert!(matches!(halted, Err(Halted::Stopped)), "{at} of {used}");
                    assert!(spent <= at + 64, "{spent} for {at}");
                }
            }
        }
    }

    /// The rounds of a D-shaped top at `z = 10`: the flat side along `y = 0`, the arc of
    /// radius 5 about `(0, 3)`, meeting at `(4, 0, 10)`; both rounds of radius `R`.
    fn d_top() -> (Cylinder, Torus, Plane) {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cyl = Frame::new(Point3::new(0.0, R, 10.0 - R), x, Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let tor = Frame::new(Point3::new(0.0, 3.0, 10.0 - R), z, x).unwrap();
        let top = Frame::new(Point3::new(0.0, 0.0, 10.0), z, x).unwrap();
        (
            Cylinder::new(cyl, Length::from_mm(R), Sense::Forward).unwrap(),
            Torus::new(
                tor,
                Length::from_mm(5.0 - R),
                Length::from_mm(R),
                Sense::Forward,
            )
            .unwrap(),
            Plane::new(top),
        )
    }

    /// Row `PF7426`: the apex of [`super::mixed_apex`] is held to the side of the shared support
    /// that both the pair's other rails stand on, whichever comes first: on a plane and on a
    /// cylinder, neither a second rail grazing the support nor one past it is taken.
    #[test]
    fn a_mixed_apex_stands_on_the_side_both_the_pairs_rails_are_on() {
        let reach = 1e-5;
        let (_, _, top) = d_top();
        let up = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let rod = Cylinder::new(up, Length::from_mm(10.0), Sense::Forward).unwrap();
        // the points `h` off each, over different places of it
        let off_top = |k: f64, h: f64| Point3::new(k, 2.0 * k, 10.0 + h);
        let off_rod = |k: f64, h: f64| {
            let (s, c) = fmath::sin_cos(0.1 * k);
            Point3::new((10.0 + h) * c, (10.0 + h) * s, k)
        };
        let held = |support: Surface, at: &dyn Fn(f64, f64) -> Point3, h: [f64; 3]| {
            let [a, b, apex] = h;
            super::beside_shared(
                &(support, None),
                [at(1.0, a), at(2.0, b)],
                at(3.0, apex),
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        for side in [1.0, -1.0] {
            for (own, other, apex, want) in [
                (2.0, 1.0, 0.5, true),
                (2.0, 0.4 * reach, 0.5, false),
                (2.0, -0.4 * reach, 0.5, false),
                (2.0, -1.0, 0.5, false),
                (2.0, 1.0, 0.4 * reach, false),
                (2.0, 1.0, -0.5, false),
            ] {
                for [a, b] in [[own, other], [other, own]] {
                    let h = [a, b, apex].map(|h| side * h);
                    assert_eq!(held(Surface::Plane(top), &off_top, h), want, "plane {h:?}");
                    assert_eq!(held(Surface::Cylinder(rod), &off_rod, h), want, "rod {h:?}");
                }
            }
        }
    }

    /// The distances from `p` to the cylinder's axis and to the torus's spine circle.
    fn to_spines(p: Point3) -> (f64, f64) {
        let a = fmath::hypot(p.y - R, p.z - (10.0 - R));
        let rho = fmath::hypot(p.x, p.y - 3.0);
        (a, fmath::hypot(rho - (5.0 - R), p.z - (10.0 - R)))
    }

    /// A cubic profile in the `xy` plane swept `h` along `z` (the `v` direction degree 1),
    /// its top row's point `k` moved by `nudge`; rational where `weights` gives each
    /// ruling's (bottom, top) weights.
    fn swept(
        h: f64,
        nudge: (usize, Vec3),
        weights: Option<[[f64; 2]; 4]>,
    ) -> scx_nurbs_surface::NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let profile = [[0.0, 0.0], [3.0, 1.0], [6.0, -1.0], [9.0, 0.5]];
        let mut pts = Vec::new();
        for (i, [x, y]) in profile.into_iter().enumerate() {
            let d = if i == nudge.0 {
                nudge.1
            } else {
                Vec3::new(0.0, 0.0, 0.0)
            };
            pts.extend([[x, y, 0.0], [x + d.x, y + d.y, h + d.z]]);
        }
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let w = weights.map(|w| Net::new(4, 2, w.into_iter().flatten().collect()).unwrap());
        NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), w).unwrap()
    }

    /// Row PF4724: the pin's upright test takes a wall written as an extrusion's net (its
    /// `BSpline` arm, `is_nurb_surface_surf_of_extrusion` at scale 1), so a turn of two rounds
    /// on a plane between spline walls (fillets 3779) takes the section mitre under Sample as
    /// the pin does. The sweep is read to the pin's tolerance, `1e-10 (1 + corners)`: a ruling
    /// off by a tenth of it is an extrusion, one off by ten times it is not; a rational net's
    /// rulings must keep the first one's weight ratio, as the pin's test reads them.
    #[test]
    fn a_net_swept_straight_is_an_extrusion_to_the_pins_tolerance() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let still = (0, Vec3::new(0.0, 0.0, 0.0));
        let axis = super::net_extrusion(&swept(5.0, still, None)).unwrap();
        assert!((axis - z).length() <= 1e-15, "{axis:?}");
        // corners (0, 0, 0) and (9, 0.5, 5): the tolerance is 1e-10 (1 + 0 + 9)
        let tol = super::EXTRUSION_TOL * 10.0;
        let x = Vec3::new(1.0, 0.0, 0.0);
        assert!(super::net_extrusion(&swept(5.0, (2, x * (0.1 * tol)), None)).is_some());
        assert!(super::net_extrusion(&swept(5.0, (2, x * (10.0 * tol)), None)).is_none());
        // a ruled net leaning differently along the profile is no extrusion
        assert!(super::net_extrusion(&swept(5.0, (1, x), None)).is_none());
        // rational: the top row's weights twice the bottom's is one ratio, the pin's
        // extrusion; one ruling out of that ratio is not
        let kept = [[1.0, 2.0], [0.5, 1.0], [0.5, 1.0], [1.0, 2.0]];
        assert!(super::net_extrusion(&swept(5.0, still, Some(kept))).is_some());
        let broken = [[1.0, 2.0], [0.5, 1.0], [0.5, 1.5], [1.0, 2.0]];
        assert!(super::net_extrusion(&swept(5.0, still, Some(broken))).is_none());
    }

    #[test]
    fn the_mitre_is_at_the_radius_from_both_spines_and_its_fit_is_certified() {
        let (cyl, tor, plane) = d_top();
        let spines = Spines::of(&cyl, &ring(&tor), &plane, 1e-9).unwrap();
        let xc = spines.crossing(Point3::new(4.0, 0.0, 10.0)).unwrap();
        assert!((xc - 14.0_f64.sqrt()).abs() < 1e-12);
        let side = Point3::new(4.0, 0.0, 10.0 - R);
        let lift = spines.lift(xc, None, side, 1e-9).unwrap();
        let dom = lift.domain;
        let at = |t: f64| {
            let [x, y, z] = lift.eval(t);
            Point3::new(x, y, z)
        };
        assert!((at(dom.min()) - Point3::new(xc, R, 10.0)).length() < 1e-12);
        assert!((at(dom.max()) - side).length() < 1e-12);
        for k in 0..=64 {
            let (a, b) = to_spines(at(dom.min() + dom.length() * f64::from(k) / 64.0));
            assert!(
                (a - R).abs() < 1e-12 && (b - R).abs() < 1e-12,
                "{k}: {a} {b}"
            );
        }
        let within = 0.5 * Resolution::DEFAULT.approx().mm();
        let aim = FitAim {
            within,
            degree: 3,
            start: None,
            end: None,
        };
        let fit = fit_within(&lift, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(fit.ended, Ended::Within);
        assert!(fit.bound <= within, "{}", fit.bound);
        let curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(fit.curve));
        for k in 0..=256 {
            let t = dom.min() + dom.length() * f64::from(k) / 256.0;
            let (a, b) = to_spines(curve.point(t));
            assert!(
                (a - R).abs() <= within && (b - R).abs() <= within,
                "{k}: {a} {b}"
            );
        }
    }

    /// Two arcs of one outline, the second's circle `apart` off the first's: along the line of
    /// centres, or by the radius.
    fn two_arcs(shift: f64, grown: f64) -> scx_brep::Brep {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let on = |r: f64, a: f64, x: f64| Point2::new(x + r * fmath::cos(a), r * fmath::sin(a));
        let r = 5.0 + grown;
        let (a, b) = (on(5.0, 0.0, 0.0), on(5.0, 1.0, 0.0));
        let (c, d) = (on(r, 1.5, shift), on(r, 2.5, shift));
        let origin = Point2::new(0.0, 0.0);
        let notch = on(4.0, 1.25, 0.0);
        let segs = vec![
            Segment::arc(origin, a, b, Sense::Forward),
            Segment::line(b, notch),
            Segment::line(notch, c),
            Segment::arc(Point2::new(shift, 0.0), c, d, Sense::Forward),
            Segment::line(d, Point2::new(0.0, -2.0)),
            Segment::line(Point2::new(0.0, -2.0), a),
        ];
        let doc = scx_brep::Document::default();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(3.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// Row `PF528`: two cylinders are one surface up to the approximation tolerance apart and
    /// not past it, in the place of their axes and in their radii.
    #[test]
    fn two_cylinders_are_one_surface_within_the_approximation_tolerance_only() {
        let within = Resolution::DEFAULT.approx().mm();
        let one = |body: &scx_brep::Brep| {
            let round: Vec<_> = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(round.len(), 2);
            super::on_one(body, round[0], round[1])
        };
        assert!(one(&two_arcs(0.0, 0.0)));
        for (shift, grown) in [(1.0, 0.0), (0.0, 1.0), (0.0, -1.0), (0.5, 0.5)] {
            let at = |k: f64| two_arcs(k * within * shift, k * within * grown);
            assert!(one(&at(0.999)), "{shift} {grown}");
            assert!(!one(&at(1.001)), "{shift} {grown}");
        }
    }

    #[test]
    fn spines_off_one_plane_are_not_the_rows() {
        let (cyl, _, plane) = d_top();
        let x = Vec3::new(1.0, 0.0, 0.0);
        let low = Frame::new(Point3::new(0.0, 3.0, 9.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let tor = Torus::new(
            low,
            Length::from_mm(4.5),
            Length::from_mm(R),
            Sense::Forward,
        )
        .unwrap();
        assert!(Spines::of(&cyl, &ring(&tor), &plane, 1e-9).is_none());
    }

    /// A spindle torus round (row `PF3164`, the pin's #17511): its centre circle, of radius
    /// 0.2 about `(0, 0.6)`, nearer its axis than the ball (`R` 0.5). A lift whose foot stays
    /// inside the circle, 0.1 in at most, keeps off the axis and is the mitre; one that runs
    /// below the spines' plane brings the foot `R` in, past the axis, and is no lift.
    #[test]
    fn a_spindle_lift_inside_its_circle_stays_off_the_axis() {
        let (cyl, _, plane) = d_top();
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let spindle = super::Ring {
            frame: Frame::new(Point3::new(0.0, 0.6, 10.0 - R), z, x).unwrap(),
            major: 0.2,
            minor: R,
        };
        let spines = Spines::of(&cyl, &spindle, &plane, 1e-9).unwrap();
        let xc = spines.crossing(Point3::new(0.2, 0.5, 10.0)).unwrap();
        // the foot 0.1 off the cylinder's spine and 0.1 inside the circle
        let up = (R * R - 0.01_f64).sqrt();
        let above = Point3::new(0.1, 0.6, 10.0 - R + up);
        let lift = spines.lift(xc, None, above, 1e-9).unwrap();
        let [px, py, pz] = lift.eval(lift.domain.max());
        assert!((Point3::new(px, py, pz) - above).length() < 1e-12);
        let below = Point3::new(0.1, 0.6, 10.0 - R - up);
        assert!(spines.lift(xc, None, below, 1e-9).is_none());
    }

    /// The approximation tolerance the touching rounds below are read within.
    const TOL: f64 = 5e-6;

    /// A round of 2 on an arc: its spine of `major` about `(x, y, z)`, square to `axis`.
    fn arc_round([x, y, z]: [f64; 3], axis: Vec3, major: f64) -> super::Ring {
        let across = Vec3::new(1.0, 0.0, 0.0);
        super::Ring {
            frame: Frame::new(Point3::new(x, y, z), axis, across).unwrap(),
            major,
            minor: 2.0,
        }
    }

    /// The plane `z = 0`.
    fn floor() -> Plane {
        Plane::new(Frame::WORLD)
    }

    fn up() -> Vec3 {
        Vec3::new(0.0, 0.0, 1.0)
    }

    /// The largest distance of `mitre` from the balls' rounds `off`, at 257 places.
    fn furthest(mitre: &impl CurveFn<3>, off: impl Fn(Point3) -> f64) -> f64 {
        let dom = mitre.domain();
        (0..=256)
            .map(|k| {
                let [x, y, z] = mitre.eval(dom.min() + dom.length() * f64::from(k) / 256.0);
                off(Point3::new(x, y, z)).abs()
            })
            .fold(0.0, f64::max)
    }

    /// How far `p` stands off the round `k`.
    fn off_ring(k: &super::Ring, p: Point3) -> f64 {
        let q = p - k.frame.origin();
        let h = q.dot(k.frame.z().as_vec());
        let rho = (q.dot(q) - h * h).sqrt();
        fmath::hypot(rho - k.major, h) - k.minor
    }

    /// Row `PF9558`: two arcs that touch at `(10, 0)` along y, rounded by 2. Whatever sets the
    /// two rounds apart from a pair in one plane that touches is counted once in `off`, and a
    /// pair further off than a quarter of the tolerance is no such pair, in either order.
    #[test]
    fn two_rings_count_every_difference_between_their_rounds() {
        let run = Vec3::new(0.0, 1.0, 0.0);
        let touch = super::Touch { runs: [run, run] };
        let read = |a: &super::Ring, b: &super::Ring, p: Point3| {
            [[a, b], [b, a]].map(|pair| super::TwoRings::of(pair, &floor(), &touch, p, TOL))
        };
        let a = arc_round([0.0, 0.0, 2.0], up(), 12.0);
        let tilted = Vec3::new(1e-7, 0.0, 1.0);
        let held = [
            ("none", 0.0, arc_round([20.0, 0.0, 2.0], up(), 12.0)),
            (
                "height",
                1e-6,
                arc_round([20.0, 0.0, 2.000_001], up(), 12.0),
            ),
            ("tilt", 1e-6, arc_round([20.0, 0.0, 2.0], tilted, 12.0)),
            (
                "apart",
                5e-7,
                arc_round([20.0, 0.0, 2.0], up(), 12.0 - 5e-7),
            ),
            (
                "across",
                5e-7,
                arc_round([20.0, 0.0, 2.0], up(), 12.0 + 5e-7),
            ),
        ];
        for (what, by, b) in held {
            for mitre in read(&a, &b, Point3::new(10.0, 0.0, 2.0)) {
                let mitre = mitre.unwrap_or_else(|| panic!("{what}"));
                let off = furthest(&mitre, |p| off_ring(&a, p).abs().max(off_ring(&b, p).abs()));
                assert!(off <= mitre.off + 1e-13, "{what}: {off} past {}", mitre.off);
                assert!(mitre.off >= 0.9 * by, "{what}: {}", mitre.off);
                assert!(by > 0.0 || mitre.off < 1e-11, "{what}: {}", mitre.off);
            }
        }
        // each difference within the tolerance, and the mitre 4e-6 off the second round
        let high = arc_round([20.0, 0.0, 2.000_004], up(), 12.0);
        let mut wide = arc_round([20.0, 0.0, 2.0], up(), 12.0);
        wide.minor += 2e-6;
        for b in [&high, &wide] {
            let p = Point3::new(10.0, 0.0, 2.000_002);
            assert!(read(&a, b, p).iter().all(Option::is_none));
        }
        // a gap of 2^-17 that the sum of the radii rounds away
        let h = 34_359_738_368.0;
        let a = arc_round([0.0, 0.0, 2.0], up(), h + 2.0);
        let b = arc_round([2.0 * h, 0.0, 2.0], up(), h + 2.0 + 1.0 / 131_072.0);
        let p = Point3::new(h, 0.0, 2.0);
        assert!(read(&a, &b, p).iter().all(Option::is_none));
    }

    /// The spines of rounds of 2 on the edge `y = 0` and on an arc of radius 20 whose lowest
    /// point is `low` under it, both edges in `z = 0`; the cylinder's axis tilted out of the
    /// plane by `tilt`.
    fn line_and_arc(low: f64, tilt: f64) -> (Cylinder, super::Ring, Spines) {
        let along = Vec3::new(1.0, 0.0, tilt);
        let axis = Frame::new(Point3::new(0.0, 2.0, 2.0), along, Vec3::new(0.0, 1.0, 0.0));
        let cyl = Cylinder::new(axis.unwrap(), Length::from_mm(2.0), Sense::Forward).unwrap();
        let tor = arc_round([0.0, 20.0 - low, 2.0], up(), 22.0);
        let spines = Spines::of(&cyl, &tor, &floor(), TOL).unwrap();
        (cyl, tor, spines)
    }

    /// Row `PF9558`: a line and an arc that touch at the origin. The closed form stands off
    /// either round by no more than it says: the gap, and the drift of a cylinder's axis that
    /// leaves the plane over the length of the mitre.
    #[test]
    fn a_lift_counts_the_gap_and_the_drift_of_its_axis() {
        let side = Point3::new(0.0, 0.0, 2.0);
        for (low, tilt) in [
            (0.0, 0.0),
            (1e-6, 0.0),
            (-1e-6, 0.0),
            (0.0, 1e-8),
            (1e-6, 2e-9),
        ] {
            let (cyl, tor, spines) = line_and_arc(low, tilt);
            let xc = spines.crossing(Point3::new(-1.0, 0.0, 0.0)).unwrap();
            let lift = spines.lift(xc, None, side, TOL).unwrap();
            assert!(lift.touch, "{low} {tilt}");
            let (o, d) = (cyl.frame().origin(), cyl.frame().z().as_vec());
            let off = furthest(&lift, |p| {
                let on_line = (p - o).cross(d).length() - 2.0;
                on_line.abs().max(off_ring(&tor, p).abs())
            });
            assert!(
                off <= lift.off + 1e-13,
                "{low} {tilt}: {off} past {}",
                lift.off
            );
            assert!(lift.off >= low.abs(), "{low} {tilt}: {}", lift.off);
            assert!(
                low != 0.0 || tilt != 0.0 || lift.off < 1e-11,
                "{}",
                lift.off
            );
        }
        // the axis is read within the tolerance, and drifts by more than a quarter of it
        let (.., spines) = line_and_arc(0.0, 2e-7);
        let xc = spines.crossing(Point3::new(-1.0, 0.0, 0.0)).unwrap();
        let lift = spines.lift(xc, None, side, TOL).unwrap();
        assert!(!lift.touch && lift.off > 0.25 * TOL, "{}", lift.off);
    }

    /// Row `PF9558`: only edges that touch take the side they run to, and only where both run
    /// one way. A shallow crossing keeps the one its vertex is at, on either side of the
    /// quarter of the tolerance and of the angle [`super::Touch::at`] reads as a touch.
    #[test]
    fn a_shallow_crossing_keeps_the_side_its_vertex_is_on() {
        let side = Point3::new(0.0, 0.0, 2.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let near = Vec3::new(1.0, 1e-4, 0.0);
        for (low, touches) in [
            (0.0, true),
            (0.24 * TOL, true),
            (0.26 * TOL, false),
            (0.99 * TOL, false),
            (1.01 * TOL, false),
        ] {
            let (.., spines) = line_and_arc(low, 0.0);
            for at in [-1.0, 1.0] {
                let vertex = Point3::new(at * (40.0 * low).sqrt(), 0.0, 0.0);
                let stored = at * (22.0_f64 * 22.0 - 18.0 * 18.0).sqrt();
                let branch = |runs: [Vec3; 2]| {
                    let xc = spines.crossing(vertex).unwrap();
                    assert!(low == 0.0 || (xc - stored).abs() < 1e-3, "{low} {at}: {xc}");
                    let touch = super::Touch { runs };
                    // the reach of a turn whose rails are exact
                    let lift = spines.lift(stored, Some(&touch), side, 4.0 * TOL).unwrap();
                    assert_eq!(lift.touch, touches, "{low}");
                    let to = lift.from();
                    // on a touch `2 sqrt(r M')`, `2 M'` the major radius and the centre's height
                    let start = if touches {
                        (2.0 * 2.0 * (22.0 + 18.0 - low)).sqrt()
                    } else {
                        (22.0_f64 * 22.0 - (18.0 - low) * (18.0 - low)).sqrt()
                    };
                    assert!((to.x - lift.branch * start).abs() < 1e-12, "{low}: {to:?}");
                    lift.branch
                };
                for way in [-1.0, 1.0] {
                    let to = if touches { way } else { at };
                    assert_eq!(branch([x * way, near * way]), to, "{low} {at} {way}");
                    assert_eq!(branch([near * way, x * way]), to, "{low} {at} {way}");
                }
                assert_eq!(branch([x, -near]), at, "{low}");
                assert_eq!(branch([-near, x]), at, "{low}");
            }
        }
    }

    /// Row `PF9558`: the route reads what is left of the arc's band from the place the fitted
    /// mitre starts, on either side of a true touch. A round of 0.01 on an arc of radius 100: a
    /// gap of 1e-6 moves the stored spines' crossing 5e-5 along the band, ten tolerances, and a
    /// second end a tolerance from the start is told on its right side of it.
    #[test]
    fn the_band_is_read_from_where_the_fitted_mitre_starts() {
        let (r, major) = (0.01, 100.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let axis = Frame::new(Point3::new(0.0, r, r), x, Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let cyl = Cylinder::new(axis, Length::from_mm(r), Sense::Forward).unwrap();
        for low in [-1e-6, 0.0, 1e-6] {
            let centre = Point3::new(0.0, major - r - low, r);
            let tor = super::Ring {
                frame: Frame::new(centre, up(), x).unwrap(),
                major,
                minor: r,
            };
            let spines = Spines::of(&cyl, &tor, &floor(), TOL).unwrap();
            for way in [1.0, -1.0] {
                let touch = super::Touch { runs: [x * way; 2] };
                let xc = spines.crossing(Point3::new(way, 0.0, 0.0)).unwrap();
                let side = Point3::new(0.0, 0.0, r);
                let lift = spines.lift(xc, Some(&touch), side, 4.0 * TOL).unwrap();
                assert!(lift.touch && lift.branch == way, "{low}");
                let aim = FitAim {
                    within: 0.5 * TOL - lift.off,
                    degree: 3,
                    start: None,
                    end: None,
                };
                let fit = fit_within(&lift, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(fit.ended, Ended::Within);
                let start = scx_curve::Curve::Nurbs(std::sync::Arc::new(fit.curve)).point(0.0);
                let angle = |p: Point3| {
                    let q = p - centre;
                    fmath::atan2(q.x, -q.y)
                };
                let along = |p: Point3| angle(p) * major;
                let apart = along(lift.from()) - along(start);
                assert!(apart.abs() < 1e-9, "{low} {way}: {apart}");
                let stored = along(Point3::new(xc, r, r)) - along(start);
                assert!(
                    (stored - way * low * 50.0).abs() < 1e-6,
                    "{low} {way}: {stored}"
                );
                // the arc's edge runs from the touch to 1 past the start, where a second mitre
                // starts `left` along the band from the first, or as far before it
                let on = |s: f64| {
                    let (sin, cos) = fmath::sin_cos(s / major);
                    centre + Vec3::new(major * sin, -major * cos, 0.0)
                };
                let touching = on(0.0);
                let far = on(along(start) + way);
                let mid = on(0.5 * (along(start) + way));
                for left in [1.1 * TOL, 0.9 * TOL, 0.0, -1.1 * TOL] {
                    let second = on(along(start) + way * left);
                    let ends = [(touching, lift.from()), (far, second)];
                    for ends in [ends, [ends[1], ends[0]]] {
                        let got = super::band_left(&tor, ends, mid);
                        assert!((got - left).abs() < 1e-9, "{low} {way}: {got}, not {left}");
                        assert_eq!(got > TOL, left > TOL, "{low} {way} {left}");
                    }
                }
            }
        }
    }

    fn ring(t: &Torus) -> super::Ring {
        super::Ring::of(&scx_surface::blend::ExactRound::Torus(*t)).unwrap()
    }

    /// The fit's own bound against the caller's budget: a failed charge past what the caller had
    /// left is the caller's budget run out, at the tie and where one block leaps over both limits;
    /// past the fit's own bound alone it is a fit past the aim, which a turn asked mitred first
    /// goes on from. The spend is the caller's either way.
    #[test]
    fn a_fit_past_its_own_bound_is_told_from_the_caller_s_budget_run_out() {
        use super::{CornerError, FitError, MITRE_WORK, own_work};
        assert_eq!(MITRE_WORK, 65_536);
        let spend = |left: u64, blocks: &[u64]| {
            let mut budget = Budget::new(left + 7);
            budget.charge(7).unwrap();
            let got = own_work(&mut budget, |own| {
                blocks
                    .iter()
                    .try_for_each(|&w| own.charge(w))
                    .map_err(FitError::Exhausted)
            });
            (got, budget.used() - 7)
        };
        for (left, blocks, out) in [
            (65_535, vec![65_535, 1], true),
            (65_536, vec![65_536, 1], true),
            (65_537, vec![65_536, 1], false),
            (65_537, vec![65_536, 2], true),
            (100_000, vec![200_000], true),
            (1 << 20, vec![200_000], false),
        ] {
            let (got, used) = spend(left, &blocks);
            assert_eq!(used, blocks.iter().sum::<u64>(), "{left} {blocks:?}");
            let told = match &got {
                Err(CornerError::Exhausted(x)) => out && x.limit == left + 7,
                Err(CornerError::Fit { .. }) => !out,
                _ => false,
            };
            assert!(told, "{left} {blocks:?}: {got:?}");
        }
        // room for all of it, in both: to the last unit of each
        for left in [65_536, 1 << 20] {
            let (got, used) = spend(left, &[65_535, 1]);
            assert!(got.is_ok(), "{left}: {got:?}");
            assert_eq!(used, 65_536);
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod held_tests {
    //! Row `PF6400`: a closed form on a net is of a row near the curve, and says how near.

    use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    /// A blend net's layout, one rational quadratic section by a line: its first row the
    /// quarter of the circle of radius `r` about `(x, 0, 0)`, turned by `a` about its chord,
    /// which leaves the two feet where they are.
    fn turned(x: f64, r: f64, a: f64) -> Surface {
        let m = f64::midpoint(1.0, fmath::cos(a));
        let row = |z: f64| {
            let lift = FRAC_1_SQRT_2 * fmath::sin(a);
            [[1.0, 0.0, 0.0], [m, m, lift], [0.0, 1.0, 0.0]]
                .map(|p| [x + r * p[0], r * p[1], z + r * p[2]])
        };
        let points: Vec<[f64; 3]> = row(0.0).into_iter().chain(row(1.0)).collect();
        let weights = [1.0, FRAC_1_SQRT_2, 1.0].repeat(2);
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(
            u,
            v,
            Net::new(2, 3, points).unwrap(),
            Some(Net::new(2, 3, weights).unwrap()),
        );
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    fn quarter(x: f64, r: f64) -> (Curve, Extent1d) {
        let (ex, ez) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), ez, ex).unwrap();
        let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        (
            Curve::Circle(circle),
            Extent1d::new(0.0, FRAC_PI_2).unwrap(),
        )
    }

    /// The closed form of `curve` on `net`, and how far it says it stands, in mm.
    fn held(net: &Surface, curve: &Curve, over: Extent1d) -> (Curve2, f64) {
        let (res, stop) = (Resolution::DEFAULT, Stop::new());
        let (pc, off) =
            super::held_on_net(net, curve, over, res, &mut Budget::unlimited(), &stop).unwrap();
        (pc, off.mm())
    }

    /// Where the fixtures stand along x: the lifts are along z, so none of them changes with it.
    const PLACES: [f64; 6] = [0.0, 40.0, 1e3, 1e6, 1e8, 1e9];

    /// The most a coordinate near `x` is rounded by where a net stores it, three times over for
    /// a point's.
    fn stored(x: f64) -> f64 {
        3.0 * f64::EPSILON * x
    }

    /// The row's arc turned about the chord of the edge's shares its feet and stands off it
    /// between them, `r (1 - 1/sqrt 2) sin a` up at the middle, wherever the two lie. The angle
    /// line is still its pcurve, and comes with a bound of all of that; with no turn the bound
    /// is rounding.
    #[test]
    fn a_row_turned_about_its_feet_says_how_far_it_stands() {
        for (x, r) in PLACES.iter().flat_map(|&x| [1.0, 2.0, 3.0].map(|r| (x, r))) {
            let (curve, over) = quarter(x, r);
            let (pc, off) = held(&turned(x, r, 0.0), &curve, over);
            assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
            let rounding = 1e-12 * r + 4.0 * stored(x);
            assert!(off <= rounding, "the circle itself at {x}: {off}");
            for a in [5e-6 / r, 5e-8, 5e-10] {
                let net = turned(x, r, a);
                let (pc, off) = held(&net, &curve, over);
                assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                let up = r * (1.0 - FRAC_1_SQRT_2) * fmath::sin(a);
                assert!(up <= off, "{x} {r} {a}: {off} under {up}");
                // the bound is of the control points' differences, over the least weights
                assert!(off <= 4.0 * up + rounding, "{x} {r} {a}: {off} for {up}");
                let seen = (0..=256)
                    .map(|k| {
                        let t = over.max() * f64::from(k) / 256.0;
                        let d = net.point(pc.point(t)) - curve.point(t);
                        // across x alone, where the place rounds nothing
                        (d.y * d.y + d.z * d.z).sqrt()
                    })
                    .fold(0.0, f64::max);
                assert!(
                    (seen - up).abs() <= 1e-14 * r,
                    "{x} {r} {a}: {seen} not {up}"
                );
            }
        }
    }

    /// A line's and a spline's closed forms on a net say it too: the row is the parabola through
    /// the edge's ends that rises `h / 2` between them.
    #[test]
    fn a_row_bent_between_a_straight_edge_s_ends_says_how_far_it_stands() {
        let quadratic = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        for x in PLACES {
            let row = |h: f64| [[x, 0.0, 0.0], [x, 0.5, h], [x, 1.0, 0.0]];
            let from = Point3::new(x, 0.0, 0.0);
            let edges = [
                Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap()),
                Curve::Nurbs(Arc::new(
                    NurbsCurve::new(quadratic(), row(0.0).to_vec(), None).unwrap(),
                )),
            ];
            let over = Extent1d::new(0.0, 1.0).unwrap();
            for (curve, h) in edges
                .iter()
                .flat_map(|c| [2e-6, 2e-8, 2e-10].map(|h| (c, h)))
            {
                let points = [0.0, 1.0].map(|z| row(h).map(|p| [p[0], p[1], p[2] + z]));
                let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let points = Net::new(2, 3, points.concat()).unwrap();
                let net = NurbsSurface::new(u, quadratic(), points, None).unwrap();
                let (pc, off) = held(&Surface::Nurbs(Arc::new(net)), curve, over);
                assert!(matches!(pc, Curve2::Line(_)), "{pc:?}");
                let up = 0.5 * h;
                assert!(up <= off, "{x} {h}: {off} under {up}");
                // the search ends within this much of the distance
                let width = scx_surface::NEAR * Resolution::DEFAULT.approx().mm();
                assert!(off <= up + width + 1e-12, "{x} {h}: {off} for {up}");
            }
        }
    }

    /// Far from the origin a rational net's stored `w x` rounds: here `w (2^30 + 1)` loses the
    /// `2^-25` of the weight, so the row stands `2^-25 / w` off the spline its points lie on. The
    /// distance said holds that: it is of the net as stored, not of one made again from its points.
    #[test]
    fn a_row_off_its_points_by_its_stored_products_says_so() {
        let x = 1_073_741_825.0;
        let lost = 1.0 / 33_554_432.0;
        let w = 0.75 + lost;
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[x, 0.0, 0.0], [x, 1.0, 0.0], [x, 0.0, 1.0], [x, 1.0, 1.0]];
        let net = NurbsSurface::new(
            line(),
            line(),
            Net::new(2, 2, points).unwrap(),
            Some(Net::new(2, 2, vec![w, w, 1.0, 1.0]).unwrap()),
        );
        let net = Surface::Nurbs(Arc::new(net.unwrap()));
        let from = Point3::new(x, 0.0, 0.0);
        let along = Vec3::new(0.0, 1.0, 0.0);
        let ends = vec![[x, 0.0, 0.0], [x, 1.0, 0.0]];
        let edges = [
            Curve::Nurbs(Arc::new(NurbsCurve::new(line(), ends, None).unwrap())),
            Curve::Line(Line::new(from, along).unwrap()),
        ];
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let pc = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let (res, stop) = (Resolution::DEFAULT, Stop::new());
        for curve in &edges {
            let budget = &mut Budget::unlimited();
            let off = super::form_stands(&net, &pc, curve, over, res, budget, &stop).unwrap();
            let (off, up) = (off.mm(), lost / w);
            assert!(up * (1.0 - 1e-6) <= off, "{off} under {up}");
            let width = scx_surface::NEAR * res.approx().mm();
            assert!(off <= up + width + 1e-12, "{off} for {up}");
        }
    }

    /// Row `PF9453`: a net cut to a part keeps its parameters and not its points, which are rounded
    /// where they are stored. Here a flat net at `2^30` cut at 0.02, and a line inside the part: the
    /// cut's own bound for the line is under the distance on the net the face holds. So a rib's
    /// distance is taken on that net, and there it holds.
    #[test]
    fn a_line_s_distance_is_that_from_the_whole_net_not_from_a_cut_of_it() {
        let h = 1_073_741_824.0;
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [
            [h, 0.0, 0.0],
            [h, 1.0, 0.0],
            [h + 1.0, 0.0, 0.0],
            [h + 1.0, 1.0, 0.0],
        ];
        let net = NurbsSurface::new(
            line(),
            line(),
            Net::new(2, 2, points.to_vec()).unwrap(),
            None,
        );
        let whole = Surface::Nurbs(Arc::new(net.unwrap()));
        let part = Extent2d::from_bounds(0.02, 0.0, 1.0, 1.0).unwrap();
        let cut = whole.restrict(part).unwrap();
        let from = Point3::new(h + 0.04, 0.0, 0.0);
        let curve = Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        // the net is x = h + u, so the miss is exact: h + 0.04 as stored, less h, is no rounding
        let miss = |pc: &Curve2| {
            (0..=64)
                .map(|k| ((from.x - h) - pc.point(f64::from(k) / 64.0).x).abs())
                .fold(0.0, f64::max)
        };
        let (on_cut, said) = held(&cut, &curve, over);
        assert!(
            said < miss(&on_cut),
            "the cut's bound {said} holds on the net: {}",
            miss(&on_cut)
        );
        let (on_whole, said) = held(&whole, &curve, over);
        assert!(miss(&on_whole) <= said, "{said} under {}", miss(&on_whole));
    }

    /// The edge two such faces share records the larger of their distances whichever comes
    /// first, though their feet are the same and both pcurves are closed forms, and wherever
    /// they lie.
    #[test]
    fn two_rows_on_one_pair_of_feet_record_the_larger_distance_in_either_order() {
        for (x, turns) in PLACES
            .iter()
            .flat_map(|&x| [[1e-6, 5e-6], [1e-10, 5e-10]].map(|t| (x, t)))
        {
            let (curve, over) = quarter(x, 1.0);
            let [small, large] = turns.map(|a| {
                let off = held(&turned(x, 1.0, a), &curve, over).1;
                let up = (1.0 - FRAC_1_SQRT_2) * fmath::sin(a);
                assert!(up <= off, "{x} {a}: {off} under {up}");
                off
            });
            let id = scx_brep::EdgeId::from_raw(0);
            for pair in [[small, large], [large, small]] {
                let mut stood = Vec::new();
                for off in pair {
                    crate::insert::stand(&mut stood, id, off);
                }
                assert_eq!(stood, [(id, small.max(large))]);
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod section_tests {
    //! Row `LP1-NG5`'s truth: two rounds of one radius on the plane `z = 0` along the lines
    //! through the origin at `±β` off `+x`, their walls outside, meet
    //! where both sections' feet agree: at angle `θ` the feet are `ρ = r sin θ` across both
    //! rails, which cross on the bisector at `x = -ρ / sin β`, and the mitre's point stands
    //! `r (1 - cos θ)` over the plane.

    use scx_brep::FaceId;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};

    use super::{CornerError, Cylinder, FaceRail, Profile, Sections, line_on_cylinder};

    fn rail(dir: Vec3) -> FaceRail {
        let line2 = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        FaceRail {
            face: FaceId::from_raw(0),
            curve: Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), dir).unwrap()),
            over: Extent1d::new(-100.0, 100.0).unwrap(),
            on_blend: Curve2::Line(line2),
            on_support: Curve2::Line(line2),
            closed_form: true,
            bound: None,
            pole: false,
        }
    }

    /// The two rails at `±beta` off `+x`.
    fn pair(beta: f64) -> [FaceRail; 2] {
        let (s, c) = (fmath::sin(beta), fmath::cos(beta));
        [rail(Vec3::new(c, s, 0.0)), rail(Vec3::new(c, -s, 0.0))]
    }

    #[test]
    fn slightly_turned_rounds_meet_on_the_bisector_at_every_angle() {
        let r = 1.0;
        for beta in [1e-4, 1e-3, 0.01, 0.2] {
            let rails = pair(beta);
            let s = Sections {
                r: [r, r],
                profile: Profile::Circle,
                n: Vec3::new(0.0, 0.0, 1.0),
                rails: [&rails[0], &rails[1]],
                side: [1.0, -1.0],
                defs: [None, None],
            };
            let mut t = [0.0, 0.0];
            for k in 0..=8 {
                let theta = core::f64::consts::FRAC_PI_2 * f64::from(k) / 8.0;
                let rho = r * fmath::sin(theta);
                let (tk, p) = s.station(theta, t).expect("the station settles");
                t = tk;
                let want = Point3::new(-rho / fmath::sin(beta), 0.0, r * (1.0 - fmath::cos(theta)));
                assert!(
                    (p - want).length() <= 1e-9 * (1.0 + rho / beta),
                    "beta {beta} theta {theta}: {p:?} vs {want:?}"
                );
            }
        }
    }

    /// Where the line from `o` along `d`, run over `over`, meets the cylinder of radius `r`
    /// about z nearest its end `k`.
    fn met(
        o: Point3,
        d: Vec3,
        r: f64,
        over: [f64; 2],
        k: usize,
    ) -> Result<Option<(f64, bool)>, CornerError> {
        let mut on = rail(d);
        on.curve = Curve::Line(Line::new(o, d).unwrap());
        on.over = Extent1d::new(over[0], over[1]).unwrap();
        let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
        line_on_cylinder(&on, k, &cyl, Resolution::DEFAULT)
    }

    /// The line `y = 8` through the cylinder of radius 10 about z, at `x = -6` and `6`: the
    /// meeting nearest the run's end, inside it or past it, and none where that is past the
    /// other end. On a run of 1e6 the 12 between the two is no longer missed.
    #[test]
    fn a_line_meets_a_cylinder_nearest_its_end_however_long_it_is() {
        for (lo, hi, k, want) in [
            (1.0, 20.0, 0, Some(6.0)),
            (-20.0, 20.0, 0, Some(-6.0)),
            (-20.0, 20.0, 1, Some(6.0)),
            (-7.0, 1e6, 0, Some(-6.0)),
            (-1e6, 7.0, 1, Some(6.0)),
            (-5.0, 5.0, 0, Some(-6.0)),
            (-20.0, -10.0, 0, None),
            (10.0, 20.0, 1, None),
            (-20.0, -6.0, 0, Some(-6.0)),
            (6.0, 20.0, 1, Some(6.0)),
            (1.0, 5.0, 0, None),
            (1.0, 6.0, 0, Some(6.0)),
            (-5.0, -1.0, 1, None),
        ] {
            let got = met(Point3::new(0.0, 8.0, 0.0), Vec3::X, 10.0, [lo, hi], k).unwrap();
            assert_eq!(got.is_some(), want.is_some(), "{lo} {hi} {k}");
            if let (Some((t, known)), Some(w)) = (got, want) {
                assert!((t - w).abs() < 1e-14 && known, "{lo} {hi} {k}: {t:?}");
            }
        }
    }

    /// The same run named from either end: as far from both meetings, neither is taken, and no
    /// nearer one within the zone.
    #[test]
    fn an_end_midway_between_two_meetings_takes_neither() {
        let o = Point3::new(0.0, 8.0, 0.0);
        for off in [0.0, 4e-6, -4e-6] {
            for got in [
                met(o, Vec3::X, 10.0, [off, 20.0], 0),
                met(o, -Vec3::X, 10.0, [-20.0, -off], 1),
            ] {
                assert!(
                    matches!(got, Err(CornerError::Contenders { margin }) if margin < 1e-5),
                    "{off}: {got:?}"
                );
            }
        }
        // far along the line, where a double of the root is coarser than the zone, and a margin
        // of 9.9996e-6 or of the zone itself
        for (m, off) in [
            (1e10, 0.0),
            (2e10, 0.0),
            (1e6, 4.9998e-6),
            (0.0, 5e-6),
            (0.0, -5e-6),
        ] {
            let o = Point3::new(-m, 8.0, 0.0);
            for got in [
                met(o, Vec3::X, 10.0, [m + off, m + 20.0], 0),
                met(o, -Vec3::X, 10.0, [-m - 20.0, -m - off], 1),
            ] {
                assert!(
                    matches!(got, Err(CornerError::Contenders { margin }) if margin <= 1.000_001e-5),
                    "{m} {off}: {got:?}"
                );
            }
        }
        for (off, want) in [(1e-5, 6.0), (-1e-5, -6.0)] {
            let (t, _) = met(o, Vec3::X, 10.0, [off, 20.0], 0).unwrap().unwrap();
            assert!((t - want).abs() < 1e-14);
            let (t, _) = met(o, -Vec3::X, 10.0, [-20.0, -off], 1).unwrap().unwrap();
            assert!((t + want).abs() < 1e-14);
        }
    }

    /// The zone is a length in mm, whatever the length of the line's direction; two meetings no
    /// farther apart than it are one place, taken; and a meeting beyond the doubles' range is
    /// refused.
    #[test]
    fn a_tie_is_told_in_mm() {
        let o = Point3::new(0.0, 8.0, 0.0);
        for scale in [1e-3, 1e3] {
            let d = Vec3::X * scale;
            let run = |x: f64| [x / scale, 20.0 / scale];
            let got = met(o, d, 10.0, run(4.9e-6), 0);
            assert!(
                matches!(got, Err(CornerError::Contenders { .. })),
                "{got:?}"
            );
            let (t, _) = met(o, d, 10.0, run(5.1e-6), 0).unwrap().unwrap();
            assert!((t * scale - 6.0).abs() < 1e-12, "{t}");
        }
        // meetings at x = -4e-6 and 4e-6, then -6e-6 and 6e-6, on a radius of 1e-3
        for (half, tie) in [(4e-6, false), (6e-6, true)] {
            let r: f64 = 1e-3;
            let o = Point3::new(0.0, (r * r - half * half).sqrt(), 0.0);
            let got = met(o, Vec3::X, r, [0.0, 1.0], 0);
            assert_eq!(got.is_err(), tie, "{half}: {got:?}");
        }
        let got = met(Point3::ORIGIN, Vec3::X, 1e200, [0.0, 1.0], 1);
        assert!(matches!(got, Err(CornerError::Shape)), "{got:?}");
    }

    /// Lines so nearly tangent, or tangent so far along, that a difference of squares in doubles
    /// answers wrong. The roots are those of the stored doubles, to 60 digits.
    #[test]
    fn a_line_near_tangent_is_read_from_its_stored_numbers() {
        let far = [0.0, 2e6];
        // two meetings 6e-5 apart about 1e6: the first, not the middle
        let o = Point3::new(-800_006.0, -599_992.0, 0.0);
        let (t, known) = met(o, Vec3::new(0.8, 0.6, 0.0), 10.0, far, 0)
            .unwrap()
            .unwrap();
        assert!((t - (1e6 - 2.980_232e-5)).abs() < 1e-9 && known, "{t:?}");
        // it passes 4.4e-11 outside
        let o = Point3::new(-600_008.0, -799_994.0, 0.0);
        assert_eq!(
            met(o, Vec3::new(0.6, 0.8, 0.0), 10.0, far, 0).unwrap(),
            None
        );
        // the same line written so that it touches
        let (t, _) = met(o, Vec3::new(3.0, 4.0, 0.0), 10.0, far, 0)
            .unwrap()
            .unwrap();
        assert!((t - 2e5).abs() < 1e-9, "{t:?}");
        // a last bit under the top of a radius of 1e5
        let o = Point3::new(-10.0, 1e5_f64.next_down(), 0.0);
        let (t, known) = met(o, Vec3::X, 1e5, [0.0, 20.0], 0).unwrap().unwrap();
        assert!(
            (t - 10.0 + 0.001_705_984_48).abs() < 1e-12 && known,
            "{t:?}"
        );
    }

    #[test]
    fn parallel_rounds_have_no_station() {
        let r = 1.0;
        let rails = pair(0.0);
        let s = Sections {
            r: [r, r],
            profile: Profile::Circle,
            n: Vec3::new(0.0, 0.0, 1.0),
            rails: [&rails[0], &rails[1]],
            side: [1.0, -1.0],
            defs: [None, None],
        };
        assert!(s.meet([0.5, 0.5], [0.0, 0.0]).is_none());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tee_tests {
    //! Row `PF1004`: two rounds in the tangent tee, radius 1 along x and radius 2 along y, both
    //! on the plane `z = 0`, so their axes are square and 1 apart and the node is the origin.
    //! Once the class is decided, a section with no run between its ends is refused by name,
    //! not marched.

    use core::f64::consts::FRAC_PI_2;

    use scx_brep::{EdgeId, FaceId, VertexId};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::ExactRound;
    use scx_surface::{Cylinder, Surface};

    use super::{BlendFace, FaceEnd, FaceRail, tee_section};
    use crate::corner::CornerError;

    /// A round of radius `r` about the axis `z` at height `r` over the origin, its rails
    /// a quarter turn apart, the box of its parameters spanning `[-5, 5]` along the axis.
    fn round(r: f64, z: Vec3, x: Vec3) -> BlendFace {
        round_at(r, z, x, 0.0)
    }

    /// [`round`] with its axis through `(far, far, r)`.
    fn round_at(r: f64, z: Vec3, x: Vec3, far: f64) -> BlendFace {
        let frame = Frame::new(Point3::new(far, far, r), z, x).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let rail = |a: f64| {
            let (p, q) = (
                c.from_step(Point2::new(a, -5.0)),
                c.from_step(Point2::new(a, 5.0)),
            );
            FaceRail {
                face: FaceId::from_raw(0),
                curve: Curve::Line(Line::new(c.point(p), z).unwrap()),
                over: Extent1d::new(-5.0, 5.0).unwrap(),
                on_blend: Curve2::Line(Line2::new(p, (q - p) * 0.1).unwrap()),
                on_support: Curve2::Line(Line2::new(p, (q - p) * 0.1).unwrap()),
                closed_form: true,
                bound: None,
                pole: false,
            }
        };
        let end = FaceEnd::Corner {
            vertex: VertexId::from_raw(0),
        };
        BlendFace {
            edges: EdgeId::from_raw(0).into(),
            surface: Surface::Cylinder(c),
            exact: Some(ExactRound::Cylinder(c)),
            ball: None,
            proof: None,
            sampled: None,
            rails: [rail(0.0), rail(FRAC_PI_2)],
            ends: [end.clone(), end],
            turned: [None, None],
            ends_owed: crate::geom::EndSlots::default(),
            meet: [[None; 2]; 2],
            against: false,
            surface_group: [None; 2],
            moved: 0.0,
            joints: Vec::new(),
            pieces: Vec::new(),
            later: Vec::new(),
        }
    }

    /// The tangent tee of radii 1 and 2 (axes along x and y, `1` apart along z), its axes
    /// through `(far, far, r)`: a node at `(far, far, 0)`.
    fn tee_pair(far: f64) -> [BlendFace; 2] {
        let small = round_at(1.0, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), far);
        let big = round_at(2.0, Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0), far);
        let (Surface::Cylinder(a), Surface::Cylinder(b)) = (&small.surface, &big.surface) else {
            unreachable!()
        };
        assert!(scx_ssi::analytic::tangent_tee(a, b));
        [small, big]
    }

    fn section(
        [small, big]: &[BlendFace; 2],
        ends: [Point3; 2],
        reach: f64,
    ) -> Result<(Curve, Extent1d), CornerError> {
        tee_section(
            [small, big],
            ends,
            reach,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// The same tee placed near `1e9` is still in the tee class (the doubles are exactly
    /// square and exactly `R - r` apart), but its closed form is not answered within the
    /// tolerance at that distance: the section is refused as unanswered, at any reach,
    /// never marched. At the origin the same pair is answered (it gets as far as its runs).
    #[test]
    fn a_tee_far_from_the_origin_is_unanswered_not_marched() {
        let far = 1e9;
        let pair = tee_pair(far);
        let node = Point3::new(far, far, 0.0);
        for reach in [1e-6, 0.5, 5.0] {
            let got = section(&pair, [node, node], reach);
            assert!(
                matches!(got, Err(CornerError::TeeUnanswered)),
                "reach {reach}: {:?}",
                got.map(|(_, o)| o)
            );
        }
        let near = section(&tee_pair(0.0), [Point3::ORIGIN; 2], 5.0);
        assert!(
            !matches!(near, Err(CornerError::TeeUnanswered)),
            "{:?}",
            near.map(|(_, o)| o)
        );
    }

    /// A side point at the node itself is at the end of both lobes of the quartic, and the
    /// crossing is too: both lobes have a run from the node to the node, so two runs qualify
    /// and none is chosen over the other. Refused as [`CornerError::TeeRuns`] with the count.
    #[test]
    fn a_side_point_at_the_node_leaves_two_runs() {
        let pair = tee_pair(0.0);
        let got = section(&pair, [Point3::ORIGIN; 2], 5.0);
        assert!(
            matches!(got, Err(CornerError::TeeRuns { runs: 2 })),
            "{:?}",
            got.map(|(_, o)| o)
        );
    }

    #[test]
    fn a_tee_section_with_no_run_between_its_ends_is_refused_not_marched() {
        let small = round(1.0, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let big = round(2.0, Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let (Surface::Cylinder(a), Surface::Cylinder(b)) = (&small.surface, &big.surface) else {
            unreachable!()
        };
        assert!(scx_ssi::analytic::tangent_tee(a, b));
        let far = [Point3::new(50.0, 50.0, 50.0), Point3::ORIGIN];
        let got = tee_section(
            [&small, &big],
            far,
            1e-6,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(got, Err(CornerError::TeeRuns { runs: 0 })),
            "{got:?}"
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod nearest_meeting_tests {
    //! Row `PF5981`'s rank of a rail's meetings on a shared support, the pin's
    //! `rail_crossing_nearest`: nearest the corner in space, not first along the rail. A rail
    //! round a cylinder of radius 10, from `(10, 0, 0)` to 350 degrees, meets the plane
    //! `z = cos(t - 20) - cos 40` (the other rail's, on the same cylinder) at 60 and 340
    //! degrees: 60 is 10.472 along it and 10 away, 340 is 59.341 along it and 3.473 away.

    //!
    //! Review 1220zzJT's three meetings: a cubic rail along x meets the plane `y = z` at
    //! x = -4, 0 and 4 (or 5), 0 nearest the corner `(0, -1, 0)`; the other rail is the x axis
    //! from 3.99 (or 4.99), so the rails' crossing refined from 0 lands on 4 (or 5). That
    //! crossing favours another meeting, refused either way round the rail.

    use std::sync::Arc;

    use scx_brep::FaceId;
    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cone, Plane, Surface};

    use super::{
        crossing, crossing_on_rails, first_meeting, kept_branch, nearest_meeting, rail_foot,
    };
    use crate::FaceRail;
    use crate::corner::CornerError;

    #[test]
    fn a_branch_end_on_the_row_by_rounding_must_also_meet_both_rails() {
        // the branch along x from (0, 0, 0) to (1, 0, 0), its pcurve on A from v 0.3 to a
        // hair short of the row v = 0.7 (in parameter, the row by rounding, row PF5935)
        let line = |o: [f64; 3], d: [f64; 3]| {
            Curve::Line(
                Line::new(Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2])).unwrap(),
            )
        };
        let branch = line([0.0; 3], [1.0, 0.0, 0.0]);
        let on_a =
            Curve2::Line(Line2::new(Point2::new(1.0, 0.3), Vec2::new(1.0, 0.4 - 2.3e-15)).unwrap());
        let dom = Extent1d::new(0.0, 1.0).unwrap();
        let d = Extent2d::from_intervals(
            Extent1d::new(0.0, 4.0).unwrap(),
            Extent1d::new(0.0, 1.0).unwrap(),
        );
        let over = Extent1d::new(-1.0, 1.0).unwrap();
        // both rails through the end (1, 0, 0): the crossing
        let a = face_rail(line([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), over);
        let b = face_rail(line([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]), over);
        let got = crossing_on_rails(
            (&branch, &on_a, 0.0, dom),
            (0.7, &d),
            [&a, &b],
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(got.map(|g| g.0), Some(1.0));
        // the second rail 0.01 off the end in space: the row qualifies, the end is refused
        let b = face_rail(line([1.0, 0.01, 0.0], [0.0, 0.0, 1.0]), over);
        let got = crossing_on_rails(
            (&branch, &on_a, 0.0, dom),
            (0.7, &d),
            [&a, &b],
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(got, None);
    }

    /// A rail on face 0 along `curve` over `over` (its pcurves stand in; unread here).
    fn face_rail(curve: Curve, over: Extent1d) -> FaceRail {
        let line2 = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        FaceRail {
            face: FaceId::from_raw(0),
            curve,
            over,
            on_blend: Curve2::Line(line2),
            on_support: Curve2::Line(line2),
            closed_form: false,
            bound: None,
            pole: false,
        }
    }

    /// Row `PF6368`: a side rail ends on the side edge where its support point stands within
    /// the reach of it, whatever its bound: the edge is `x = 0`, `y` in `[0, 1]` on the plane
    /// `z = 0`, and the rail runs to `(-short, y)` on it, its own curve `lift` above, from
    /// either side in parameter.
    #[test]
    fn a_side_rail_ends_on_the_edge_by_its_support_point_not_its_bound() {
        let reach = 1e-3;
        let support = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        ));
        let edge = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Y).unwrap());
        let span = Extent1d::new(0.0, 1.0).unwrap();
        let ends = |short: f64, y: f64, lift: f64, bound: Option<f64>| {
            let mut read = [0, 1].map(|k: usize| {
                // the rail's end `k` at its parameter 0, the rail running in from `-x`
                let way = if k == 0 { -1.0 } else { 1.0 };
                let over = if k == 0 { [0.0, 1.0] } else { [-1.0, 0.0] };
                let mut rail = face_rail(
                    Curve::Line(
                        Line::new(Point3::new(-short, y, lift), Vec3::new(way, 0.0, 0.0)).unwrap(),
                    ),
                    Extent1d::new(over[0], over[1]).unwrap(),
                );
                rail.on_support =
                    Curve2::Line(Line2::new(Point2::new(-short, y), Vec2::new(way, 0.0)).unwrap());
                rail.bound = bound;
                super::ends_on_side_edge(
                    &rail,
                    k,
                    &support,
                    (&edge, &span),
                    reach,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
            });
            read.sort_unstable();
            assert_eq!(read[0], read[1]);
            read[0]
        };
        // on the edge, its curve off the support by a rail's fit
        assert!(ends(0.0, 0.5, 0.0, None));
        assert!(ends(0.5 * reach, 0.5, 0.4 * reach, Some(0.5 * reach)));
        assert!(ends(0.0, 0.5, 1.4 * reach, Some(0.5 * reach)));
        // short of the edge or past it by more than the reach: a loose bound is no room
        for short in [1.25 * reach, -1.25 * reach] {
            for bound in [None, Some(0.5 * reach), Some(100.0 * reach)] {
                assert!(!ends(short, 0.5, 0.0, bound), "{short} {bound:?}");
            }
        }
        // past the edge's own end
        assert!(!ends(0.0, 1.0 + 1.25 * reach, 0.0, Some(0.5 * reach)));
        // a curve farther off its support than its bound says is no record of an end there
        assert!(!ends(0.0, 0.5, 1.6 * reach, Some(0.5 * reach)));
    }

    /// The cubic Bezier rail with x running -8 to 8 and y's controls `ys` (z 0), reversed
    /// where asked.
    fn cubic(ys: [f64; 4], reversed: bool) -> FaceRail {
        let xs = [-8.0, -8.0 / 3.0, 8.0 / 3.0, 8.0];
        let mut points: Vec<[f64; 3]> = (0..4).map(|i| [xs[i], ys[i], 0.0]).collect();
        if reversed {
            points.reverse();
        }
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        face_rail(curve, Extent1d::new(0.0, 1.0).unwrap())
    }

    /// The selection and refinement of `stepped_mitre`'s shared support, on the cubic with
    /// y's controls `ys` against the plane `y = z`, the other rail the x axis from `from`:
    /// the chosen meeting, its rivals, and the guard's answer at the refined crossing.
    fn three(ys: [f64; 4], reversed: bool, from: f64) -> (Point3, Result<(), CornerError>) {
        let rail = cubic(ys, reversed);
        let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, -1.0), Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let bounds = Extent2d::from_bounds(-9.0, -1.0, 60.0, 1.0).unwrap();
        let x_axis = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let other = face_rail(x_axis, Extent1d::new(from, 40.0).unwrap());
        let (res, stop) = (Resolution::DEFAULT, Stop::new());
        let mut budget = Budget::unlimited();
        let corner = Point3::new(0.0, -1.0, 0.0);
        let n = nearest_meeting(
            &rail.curve,
            rail.over,
            corner,
            (&plane, bounds),
            res,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        assert!(near(n.point, Point3::ORIGIN), "{:?}", n.point);
        assert_eq!(n.rivals.len(), 2, "{:?}", n.rivals);
        let (c, gap) = crossing(&rail, &other, n.point, &mut budget, &stop).unwrap();
        assert!(gap <= res.zone().mm(), "{gap}");
        (c, kept_branch(c, n.point, &n.rivals, res.zone().mm()))
    }

    /// The x axis from x = 1 on, and the line y = x, which would meet at the origin: the search
    /// stops at the axis's end, where the feet no longer come nearer. The gap is that of the end
    /// and its foot (0.5, 0.5), and the point is the middle of that pair, whichever rail is first
    /// and whichever end of its run the axis stops at.
    #[test]
    fn a_crossing_past_a_rail_s_end_stops_at_the_nearest_pair() {
        let line = |dir: Vec3| Curve::Line(Line::new(Point3::ORIGIN, dir).unwrap());
        let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let diagonal = face_rail(line(Vec3::new(1.0, 1.0, 0.0)), over(-30.0, 30.0));
        let axes = [
            face_rail(line(Vec3::X), over(1.0, 40.0)),
            face_rail(line(-Vec3::X), over(-40.0, -1.0)),
        ];
        for axis in &axes {
            for [a, b] in [[axis, &diagonal], [&diagonal, axis]] {
                let from = Point3::new(10.0, 3.0, 0.0);
                let mut budget = Budget::unlimited();
                let (c, gap) = crossing(a, b, from, &mut budget, &Stop::new()).unwrap();
                assert!((gap - 0.5_f64.sqrt()).abs() < 1e-12, "{gap}");
                // the gap is flat about its least: its rounding is 1e-8 of the point
                let off = (c - Point3::new(0.75, 0.25, 0.0)).length();
                assert!(off < 1e-7, "{c:?}");
                for rail in [a, b] {
                    let (_, foot) = rail_foot(rail, c, &mut budget, &Stop::new()).unwrap();
                    assert!(foot <= 0.5 * gap + 1e-12, "{foot} for {gap}");
                }
            }
        }
    }

    /// y = 3/32 x (x^2 - 16): meetings at x = -4, 0, 4.
    const SYMMETRIC: [f64; 4] = [-36.0, 52.0, -52.0, 36.0];
    /// y = x (x + 4) (x - 5) / 10: meetings at x = -4, 0, 5.
    const SKEW: [f64; 4] = [-41.6, 176.0 / 3.0, -54.4, 28.8];

    /// Refined from 0 to the meeting at 4 (or 5), the crossing favours that rival by its
    /// whole distance: refused either way round the rail, whichever rival is nearest the
    /// corner.
    #[test]
    fn a_crossing_refined_onto_another_meeting_is_refused_either_way_round() {
        for (ys, from, x) in [(SYMMETRIC, 3.99, 4.0), (SKEW, 4.99, 5.0)] {
            for reversed in [false, true] {
                let (c, kept) = three(ys, reversed, from);
                assert!(near(c, Point3::new(x, 0.0, 0.0)), "{c:?}");
                let Err(CornerError::Strayed { margin }) = kept else {
                    panic!("x {x} reversed {reversed}: {kept:?}");
                };
                assert!(
                    (margin + x).abs() <= 1e-6,
                    "x {x} reversed {reversed}: {margin}"
                );
            }
        }
    }

    /// With the other rail through 0, the crossing stays on the meeting chosen, either way.
    #[test]
    fn a_crossing_on_the_meeting_chosen_is_kept_either_way_round() {
        for ys in [SYMMETRIC, SKEW] {
            for reversed in [false, true] {
                let (c, kept) = three(ys, reversed, -8.0);
                assert!(near(c, Point3::ORIGIN), "{c:?}");
                assert!(kept.is_ok(), "reversed {reversed}: {kept:?}");
            }
        }
    }

    fn deg(a: f64) -> f64 {
        a.to_radians()
    }

    /// The circle of radius 10 about z, its parameter turning about `axis` (+z or -z).
    fn rail(axis: Vec3) -> Curve {
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), axis, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap())
    }

    /// The plane `z = (x cos 20 + y sin 20) / 10 - cos 40`, with its box.
    fn cut() -> (Surface, Extent2d) {
        let (c, s) = (fmath::cos(deg(20.0)), fmath::sin(deg(20.0)));
        let n = Vec3::new(-0.1 * c, -0.1 * s, 1.0);
        let x = Vec3::new(c, s, 0.1);
        let frame = Frame::new(Point3::new(0.0, 0.0, -fmath::cos(deg(40.0))), n, x).unwrap();
        let bounds = Extent2d::from_bounds(-30.0, -30.0, 30.0, 30.0).unwrap();
        (Surface::Plane(Plane::new(frame)), bounds)
    }

    fn at(a: f64) -> Point3 {
        Point3::new(10.0 * fmath::cos(deg(a)), 10.0 * fmath::sin(deg(a)), 0.0)
    }

    fn near(p: Point3, q: Point3) -> bool {
        (p - q).length() <= 1e-7
    }

    /// Either way round the rail, the meeting kept is the one at 340 degrees, nearest the
    /// rail's start `(10, 0, 0)`, where the first along the rail is the one at 60.
    #[test]
    fn the_nearest_in_space_is_kept_either_way_round() {
        let (plane, bounds) = cut();
        let start = at(0.0);
        // forward: the parameter is the angle, from 0 to 350
        let fwd = rail(Vec3::Z);
        let over = Extent1d::new(0.0, deg(350.0)).unwrap();
        // reversed: the parameter is minus the angle, the same arc from 10 to 360
        let rev = rail(-Vec3::Z);
        let back = Extent1d::new(deg(10.0), deg(360.0)).unwrap();
        for (curve, over, from) in [(&fwd, over, 0.0), (&rev, back, deg(360.0))] {
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let res = Resolution::DEFAULT;
            let cut = (&plane, bounds);
            let n = nearest_meeting(curve, over, start, cut, res, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!(near(n.point, at(340.0)), "{:?}", n.point);
            assert!(((n.point - start).length() - 3.473).abs() <= 1e-3);
            assert!(
                n.rivals.len() == 1 && near(n.rivals[0], at(60.0)),
                "{:?}",
                n.rivals
            );
            // the first along the rail from that end is the other
            let (_, first, once) = first_meeting(curve, over, from, cut, res, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!(near(first, at(60.0)) && !once, "{first:?}");
        }
    }

    /// A 45 degree cone about x with its apex at `(-2, 0, 8)` (row `PF6449`, review 1222aO):
    /// the circle of radius 10 meets it at `(8, 6, 0)` and `(8, -6, 0)`, both 10 along its
    /// axis. From the rail's end at -20 degrees the first is 56.87 degrees along it and 9.523
    /// away, the second 343.13 along and 2.934 away: the second is kept, either way round. From
    /// `(10, 0, 0)` they are as near as each other: refused.
    #[test]
    fn a_circle_stops_on_a_cone_where_it_is_nearest() {
        let frame = Frame::new(Point3::new(-2.0, 0.0, 8.0), Vec3::X, Vec3::Z).unwrap();
        let quarter = core::f64::consts::FRAC_PI_4;
        let cone = Cone::new(frame, Length::from_mm(0.0), quarter, Sense::Forward).unwrap();
        let cone = Surface::Cone(cone);
        let bounds = Extent2d::from_bounds(0.0, 1.0, 1.0, 30.0).unwrap();
        let start = at(-20.0);
        let ways = [
            (rail(Vec3::Z), Extent1d::new(deg(-20.0), deg(330.0))),
            (rail(-Vec3::Z), Extent1d::new(deg(-330.0), deg(20.0))),
        ];
        let (one, other) = (Point3::new(8.0, 6.0, 0.0), Point3::new(8.0, -6.0, 0.0));
        for (i, (curve, over)) in ways.into_iter().enumerate() {
            let over = over.unwrap();
            let from = if i == 0 { over.min() } else { over.max() };
            assert!(near(curve.point(from), start));
            let (res, stop) = (Resolution::DEFAULT, Stop::new());
            let (cut, mut budget) = ((&cone, bounds), Budget::unlimited());
            let n = nearest_meeting(&curve, over, start, cut, res, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!(near(n.point, other), "{:?}", n.point);
            assert!(((n.point - start).length() - 2.9337).abs() <= 1e-4);
            assert!(
                n.rivals.len() == 1 && near(n.rivals[0], one),
                "{:?}",
                n.rivals
            );
            let (_, first, once) = first_meeting(&curve, over, from, cut, res, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!(near(first, one) && !once, "{first:?}");
            let tie = nearest_meeting(&curve, over, at(0.0), cut, res, &mut budget, &stop);
            assert!(
                matches!(tie, Err(CornerError::Contenders { .. })),
                "{tie:?}"
            );
        }
    }

    /// From the point at 20 degrees the two meetings are as near as each other: refused.
    #[test]
    fn two_meetings_as_near_are_refused() {
        let (plane, bounds) = cut();
        let over = Extent1d::new(0.0, deg(350.0)).unwrap();
        let got = nearest_meeting(
            &rail(Vec3::Z),
            over,
            at(20.0),
            (&plane, bounds),
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(got, Err(CornerError::Contenders { .. })),
            "{got:?}"
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod turn_copy_tests {
    //! Row `PF1128`'s periodic ends: on the D prism's arc round, a torus whose face box runs
    //! past one turn, the side point inverts to `u = -0.181` and the crossing to `u = 0.7986`,
    //! a turn apart on the face's two copies. The march takes them on one turn.

    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Surface, Torus};

    use super::nearest_turn;

    fn torus() -> Surface {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 7.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Surface::Torus(
            Torus::new(
                frame,
                Length::from_mm(7.0),
                Length::from_mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// An end moves by whole turns to the copy nearest the other end, inside the box; where
    /// that copy is outside it, the end stays.
    #[test]
    fn an_end_a_turn_away_moves_to_the_copy_beside_the_other() {
        let t = torus();
        let wide = Extent2d::from_bounds(-0.196, 0.0, 1.196, 0.5).unwrap();
        let (side, cross) = (Point2::new(-0.181, 0.25), Point2::new(0.7986, 0.3));
        // the crossing's copy beside the side point, at -0.2014, is outside the box
        assert_eq!(nearest_turn(&t, side, cross, Some(&wide)), cross);
        // the side point's copy beside the crossing, at 0.819, is inside it
        let moved = nearest_turn(&t, cross, side, Some(&wide));
        assert!((moved.x - (1.0 - 0.181)).abs() <= 1e-15, "{moved:?}");
        assert_eq!(moved.y, 0.25);
        // with no copy in the box, the end stays
        let narrow = Extent2d::from_bounds(0.9, 0.0, 1.0, 0.5).unwrap();
        assert_eq!(nearest_turn(&t, cross, side, Some(&narrow)), side);
        // with no box, any copy
        let free = nearest_turn(&t, Point2::new(3.1, 0.25), cross, None);
        assert!((free.x - 2.7986).abs() <= 1e-12, "{free:?}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod in_turn_tests {
    //! Row `PF5457`: the flat nut groove's cylinder round at r 3, an exact torus run nearly
    //! a whole turn about the nut's axis (`u` 0.074..0.926 on its side rail, its rail on the
    //! groove run on to -0.006..1.006); its face box widened past the turn read the other
    //! round's crossing at the flat's middle (`u = 0`) on two turns.

    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface, Torus};

    use super::in_turn_about;

    fn torus() -> Surface {
        let frame = Frame::new(Point3::new(0.0, 0.0, 7.4), Vec3::Z, Vec3::X).unwrap();
        Surface::Torus(
            Torus::new(
                frame,
                Length::from_mm(7.0),
                Length::from_mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// The r 3 box (the face box of the rails above, widened): held to the one turn about
    /// each corner, so each point of the torus once, the corner `0.5` turn from both of the
    /// window's edges; the `v` span, under a turn, as it was.
    #[test]
    fn a_box_past_a_turn_is_held_to_the_turn_about_its_corner() {
        let t = torus();
        let wide = Extent2d::from_bounds(-0.607, -0.419, 1.607, 0.233).unwrap();
        for corner in [0.074, 0.926] {
            let got = in_turn_about(&t, &wide, Point2::new(corner, 0.0)).unwrap();
            assert!((got.x_min() - (corner - 0.5)).abs() <= 1e-15, "{got:?}");
            assert!((got.x_max() - (corner + 0.5)).abs() <= 1e-15, "{got:?}");
            assert_eq!(got.y_interval(), wide.y_interval());
        }
        // a corner near the box's edge: the window cut to the box, never widened past it
        let got = in_turn_about(&t, &wide, Point2::new(1.5, 0.0)).unwrap();
        assert_eq!((got.x_min(), got.x_max()), (1.0, 1.607));
    }

    /// A box a turn or less in a periodic direction, and any box on a surface with no
    /// period, are left as they are; a box past a turn in `v` too is held in both.
    #[test]
    fn a_box_within_a_turn_or_with_no_period_is_left() {
        let t = torus();
        let turn = Extent2d::from_bounds(-0.5, -0.2, 0.5, 0.3).unwrap();
        assert_eq!(in_turn_about(&t, &turn, Point2::new(0.3, 0.0)), Some(turn));
        let both = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let got = in_turn_about(&t, &both, Point2::new(0.25, 0.1)).unwrap();
        assert_eq!(got.x_interval().length(), 1.0);
        assert!((got.y_min() - (-0.4)).abs() <= 1e-15 && (got.y_max() - 0.6).abs() <= 1e-15);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let wide = Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap();
        assert_eq!(
            in_turn_about(&plane, &wide, Point2::new(0.0, 0.0)),
            Some(wide)
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod split_end_tests {
    //! The pin's `a_side_edge_leaving_a_curved_split_end_support_is_refused_at_the_face`
    //! (`fillet_geom/p5.rs`, #23831): a stepped turn's cut on a curved side face stays on that
    //! face's surface, so an end off the face is refused at it, no size deciding it.

    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made;

    use super::curved_split_end_support;
    use crate::corner::CornerError;

    #[test]
    fn a_cut_end_off_a_curved_side_face_is_refused_at_the_face() {
        let doc = Document::default();
        let made = made::cylinder(
            &Frame::WORLD,
            Length::from_mm(5.0),
            Length::from_mm(10.0),
            &doc,
        )
        .unwrap();
        let (body, wall) = (made.body, made.faces.wall);
        let tol = body.resolution().zone().mm();
        let p = Point3::new;
        // one end on the wall, the other far above it
        let got = curved_split_end_support(&body, wall, [p(5.0, 0.0, 2.0), p(0.0, 5.0, 13.0)], tol);
        assert_eq!(got, Err(CornerError::SplitEndOffSupport { face: wall }));
        // an end off the wall's surface, beside it
        let got = curved_split_end_support(&body, wall, [p(5.0, 0.0, 2.0), p(0.0, 5.5, 3.0)], tol);
        assert_eq!(got, Err(CornerError::SplitEndOffSupport { face: wall }));
        // both on it, one on its rim: the wall's box
        let got = curved_split_end_support(&body, wall, [p(5.0, 0.0, 2.0), p(0.0, 5.0, 10.0)], tol);
        assert_eq!(got.ok(), body.face(wall).unwrap().uv_box());
    }
}

#[cfg(test)]
mod side_turn_tests {
    //! Row `PF1631`: a side-face turn on a curved shared support reads its rails past their
    //! knots and its mitre's end on the net box's edge.
    use std::sync::Arc;

    use scx_brep::FaceId;
    use scx_curve::{Circle, Curve, Curve2, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{FaceRail, rail_foot, row_crossing, run_on_side, toward_end};

    /// The unit circle's quarter in z = 0 from +x to +y, as one rational quadratic span,
    /// a rail whose run starts `before` past its first knot.
    fn quarter(before: f64) -> FaceRail {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let n = NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap();
        let line2 = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        FaceRail {
            face: FaceId::from_raw(0),
            curve: Curve::Nurbs(Arc::new(n)),
            over: Extent1d::new(-before, 1.0).unwrap(),
            on_blend: Curve2::Line(line2),
            on_support: Curve2::Line(line2),
            closed_form: false,
            bound: None,
            pole: false,
        }
    }

    #[test]
    fn a_rail_run_past_its_knots_has_its_foot_there() {
        // 20 degrees below +x: on the circle continued, inside the run past its first knot
        let p = Point3::new(
            scx_num::fmath::cos(20.0_f64.to_radians()),
            -scx_num::fmath::sin(20.0_f64.to_radians()),
            0.0,
        );
        let rail = quarter(0.4);
        let (t, d) = rail_foot(&rail, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(t < 0.0 && d < 1e-9, "foot {t} at {d}");
        // a run within the knots keeps to them: the end's distance
        let rail = quarter(0.0);
        let (t, d) = rail_foot(&rail, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(t == 0.0 && (d - (p - Point3::new(1.0, 0.0, 0.0)).length()).abs() < 1e-12);
    }

    #[test]
    fn a_side_rail_runs_on_past_its_end_on_its_own_conic() {
        let rail = quarter(0.0);
        let (curve, over) = run_on_side(&rail, 0, 0.5).unwrap();
        assert!(over.min() < 0.0 && over.max() == 1.0, "{over:?}");
        let p = curve.point(over.min());
        // continued by about half a unit of arc, on the unit circle still
        assert!(
            (scx_num::fmath::hypot(p.x, p.y) - 1.0).abs() < 1e-9 && p.z == 0.0 && p.y < -0.4,
            "{p:?}"
        );
        let (_, over) = run_on_side(&rail, 1, 0.5).unwrap();
        assert!(over.min() == 0.0 && over.max() > 1.0, "{over:?}");
    }

    #[test]
    fn a_straight_side_rail_runs_on_along_its_line() {
        // row PF4327: the pin widens a plane side face as a plane (#31415), so a line rail
        // on it runs on by the distance asked, at either end
        let line =
            scx_curve::Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 0.0, 2.0)).unwrap();
        let mut rail = quarter(0.0);
        rail.curve = Curve::Line(line);
        rail.over = Extent1d::new(0.25, 1.0).unwrap();
        let (curve, over) = run_on_side(&rail, 1, 0.5).unwrap();
        assert!(
            over.min() == 0.25 && (over.max() - 1.25).abs() < 1e-15,
            "{over:?}"
        );
        assert!((curve.point(over.max()) - Point3::new(1.0, 2.0, 5.5)).length() < 1e-12);
        let (_, over) = run_on_side(&rail, 0, 0.5).unwrap();
        assert!(
            (over.min() - 0.0).abs() < 1e-15 && over.max() == 1.0,
            "{over:?}"
        );
    }

    #[test]
    fn a_circle_side_rail_runs_on_round_its_circle_at_most_half_a_turn() {
        // row PF10810: a chamfer's or round's rim on a flat side face, of radius 2 here
        use core::f64::consts::{PI, TAU};
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let circle = Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
        let on = |from: f64, to: f64| {
            let mut rail = quarter(0.0);
            rail.curve = Curve::Circle(circle);
            rail.over = Extent1d::new(from, to).unwrap();
            rail
        };
        // half a unit of arc is a quarter radian at radius 2, at either end
        let (curve, over) = run_on_side(&on(0.0, 1.0), 1, 0.5).unwrap();
        assert!(
            over.min() == 0.0 && (over.max() - 1.25).abs() < 1e-15,
            "{over:?}"
        );
        let p = curve.point(over.max());
        assert!(
            (scx_num::fmath::hypot(p.x, p.y) - 2.0).abs() < 1e-14,
            "{p:?}"
        );
        let (_, over) = run_on_side(&on(0.0, 1.0), 0, 0.5).unwrap();
        assert!(
            (over.min() + 0.25).abs() < 1e-15 && over.max() == 1.0,
            "{over:?}"
        );
        // an arc of 100 asked: half a turn, no farther
        let (_, over) = run_on_side(&on(0.0, 1.0), 1, 100.0).unwrap();
        assert!((over.max() - (1.0 + PI)).abs() < 1e-14, "{over:?}");
        // a rail most of the way round stops at its own start
        let (_, over) = run_on_side(&on(0.0, 5.0), 1, 100.0).unwrap();
        assert!((over.length() - TAU).abs() < 1e-14, "{over:?}");
        // a whole circle has nowhere to run on to
        let (_, over) = run_on_side(&on(0.0, TAU), 1, 0.5).unwrap();
        assert!(over.min() == 0.0 && over.max() == TAU, "{over:?}");
        // far from 0, where the ends are 7.6e-6 apart at the nearest: the stored run keeps to both
        let a = 34_359_738_368.0; // 2^35
        for (from, to) in [(a, a + 1.0), (a, a + 5.0), (a, a + 6.0)] {
            for (rail, k) in [(on(from, to), 1), (on(-to, -from), 0)] {
                let (_, over) = run_on_side(&rail, k, 100.0).unwrap();
                let more = over.length() - (to - from);
                assert!(more > 0.0 && more <= PI, "{over:?}");
                assert!(over.length() <= TAU, "{over:?}");
                assert!(over.min() <= rail.over.min() && over.max() >= rail.over.max());
            }
        }
    }

    #[test]
    fn a_branch_ending_on_the_box_edge_at_the_row_ends_the_mitre_there() {
        let d = Extent2d::from_intervals(
            Extent1d::new(0.0, 4.0).unwrap(),
            Extent1d::new(0.0, 1.0).unwrap(),
        );
        let dom = Extent1d::new(0.0, 1.0).unwrap();
        // from v = 0.3 down to a hair above the row v = 0, the box's edge
        let on = Curve2::Line(
            Line2::new(Point2::new(1.0, 0.3), Vec2::new(1.0, -(0.3 - 1e-14))).unwrap(),
        );
        assert_eq!(row_crossing(&on, 0.0, &d, 0.0, dom), Some(1.0));
        // a row inside the box is crossed, or not reached
        let t = row_crossing(&on, 0.15, &d, 0.0, dom).unwrap();
        assert!((t - 0.5).abs() < 1e-9, "{t}");
        assert_eq!(row_crossing(&on, 0.5, &d, 0.0, dom), None);
        // a row inside the box that the branch's end meets to rounding, short of it (row
        // PF5935): that end; a hair further off, not
        let short =
            Curve2::Line(Line2::new(Point2::new(1.0, 0.3), Vec2::new(1.0, 0.4 - 2.3e-15)).unwrap());
        assert_eq!(row_crossing(&short, 0.7, &d, 0.0, dom), Some(1.0));
        let shorter =
            Curve2::Line(Line2::new(Point2::new(1.0, 0.3), Vec2::new(1.0, 0.4 - 1e-9)).unwrap());
        assert_eq!(row_crossing(&shorter, 0.7, &d, 0.0, dom), None);
    }

    #[test]
    fn a_net_box_widens_toward_the_corner_alone() {
        let d = Extent2d::from_intervals(
            Extent1d::new(0.0, 8.0).unwrap(),
            Extent1d::new(0.0, 1.0).unwrap(),
        );
        let at0 = toward_end(&d, 0, 0.25).unwrap();
        assert_eq!(at0.x_interval(), Extent1d::new(-0.25, 8.0).unwrap());
        assert_eq!(at0.y_interval(), d.y_interval());
        let at1 = toward_end(&d, 1, 0.25).unwrap();
        assert_eq!(at1.x_interval(), Extent1d::new(0.0, 8.25).unwrap());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod generator_tests {
    //! Row `PF3039`: a plane chamfer and a cone chamfer whose edges meet at a near-tangent
    //! kink meet on the cone's generator through the side point ([`on_generator`]).

    use core::f64::consts::FRAC_PI_4;

    use scx_brep::{EdgeId, FaceId, VertexId};
    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cone, Plane, Surface};

    use super::{BlendFace, FaceEnd, FaceRail, on_generator};

    /// A rail along `curve` over `over` (its pcurves placeholders: only the curve is read).
    fn rail(curve: Curve, over: Extent1d) -> FaceRail {
        let flat = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        FaceRail {
            face: FaceId::from_raw(0),
            curve,
            over,
            on_blend: flat.clone(),
            on_support: flat,
            closed_form: true,
            bound: None,
            pole: false,
        }
    }

    /// A face on `surface` with its shared rail `shared` (the other a copy).
    fn face(surface: Surface, shared: FaceRail) -> BlendFace {
        let end = FaceEnd::Corner {
            vertex: VertexId::from_raw(0),
        };
        BlendFace {
            edges: EdgeId::from_raw(0).into(),
            surface,
            exact: None,
            ball: None,
            proof: None,
            sampled: None,
            rails: [shared.clone(), shared],
            ends: [end.clone(), end],
            turned: [None, None],
            ends_owed: crate::geom::EndSlots::default(),
            meet: [[None; 2]; 2],
            against: false,
            surface_group: [None; 2],
            moved: 0.0,
            joints: Vec::new(),
            pieces: Vec::new(),
            later: Vec::new(),
        }
    }

    fn z_frame(z: f64) -> Frame {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The point of the 45 degree cone `rho = 3 + z` at azimuth `a` and height `z`.
    fn on_cone(a: f64, z: f64) -> Point3 {
        let rho = 3.0 + z;
        Point3::new(rho * fmath::cos(a), rho * fmath::sin(a), z)
    }

    /// The cone chamfer `rho = 3 + z` (its top rail the circle of radius 3.5 at `z = 0.5`) and
    /// the plane chamfer through the cone's apex and its generator at azimuth 0, turned about
    /// that generator by `tilt` (its top rail where it meets `z = 0.5`).
    fn pair(tilt: f64) -> [BlendFace; 2] {
        let cone = Cone::new(
            z_frame(0.0),
            Length::from_mm(3.0),
            FRAC_PI_4,
            Sense::Forward,
        )
        .unwrap();
        let circle = Circle::new(z_frame(0.5), Length::from_mm(3.5), Sense::Forward).unwrap();
        let top = rail(Curve::Circle(circle), Extent1d::new(-1.0, 1.0).unwrap());
        let apex = Point3::new(0.0, 0.0, -3.0);
        let along = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
        let side = Vec3::new(0.0, 1.0, 0.0);
        let n = along.cross(side) * fmath::cos(tilt) + side * fmath::sin(tilt);
        let plane = Plane::new(Frame::new(apex, n, along).unwrap());
        // the plane's top rail: through its point at height 0.5 on the generator, along the
        // plane's direction square to z there
        let p = apex + along * (3.5 * core::f64::consts::SQRT_2);
        let dir = n.cross(Vec3::new(0.0, 0.0, 1.0));
        let line = rail(
            Curve::Line(Line::new(p, dir).unwrap()),
            Extent1d::new(-5.0, 5.0).unwrap(),
        );
        [
            face(Surface::Plane(plane), line),
            face(Surface::Cone(cone), top),
        ]
    }

    fn generator(f: &[BlendFace; 2], ends: [Point3; 2]) -> Option<(Curve, Extent1d, Length)> {
        on_generator(
            [&f[0], &f[1]],
            [&f[0].rails[0], &f[1].rails[0]],
            ends,
            2.3e-5,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The stepped plate's joint: the plane tangent to the cone along its generator at
    /// azimuth 0, the cone chamfer's face ending at azimuth -1e-4, its side point there on
    /// the wall (`z = 0`), and the shared rails' crossing placed 3e-5 off along them (their
    /// crossing is that ill-conditioned). The mitre is the generator through the side point,
    /// up to the top rails.
    #[test]
    fn a_plane_chamfer_at_a_near_tangent_kink_meets_the_cone_chamfer_on_a_generator() {
        let f = pair(0.0);
        let x = on_cone(-1.0e-4, 0.0);
        let c = Point3::new(3.5, -3.0e-5, 0.5);
        let (curve, over, stands) = generator(&f, [x, c]).unwrap();
        let Curve::Line(_) = curve else {
            panic!("{curve:?}")
        };
        let ends = [over.min(), over.max()].map(|t| curve.point(t));
        assert!(ends.iter().any(|p| (*p - x).length() < 1e-12), "{ends:?}");
        let top = on_cone(-1.0e-4, 0.5);
        // the crossing read square onto the generator: within its own offset of the top rail
        assert!(ends.iter().any(|p| (*p - top).length() < 1e-7), "{ends:?}");
        // the side point's generator stands off the tangent plane by `rho (1e-4)^2 / 2 sqrt 2`,
        // 1.06e-8 at the wall and 1.24e-8 at the top: recorded, and every point of the run
        // within it of both surfaces
        let s = stands.mm();
        assert!(s > 1.2e-8 && s <= Resolution::DEFAULT.approx().mm(), "{s}");
        let (Surface::Plane(plane), Surface::Cone(cone)) = (&f[0].surface, &f[1].surface) else {
            panic!("not a plane and a cone");
        };
        for k in 0..=8 {
            let p = curve.point(over.min() + over.length() * f64::from(k) / 8.0);
            let d = [plane.closest(p).distance(), cone.closest(p).distance()];
            assert!(d.iter().all(|d| *d <= s), "{d:?} {s}");
        }
    }

    /// A plane through the apex at a real angle to the cone meets it in two generators, at
    /// azimuths 0 and `-2 atan(sqrt 2 tan t)` for the turn `t`: on the second, the side
    /// point's, the mitre is that generator up to the rails' crossing. A side point off
    /// the plane (a cone point away from the generator) is no such mitre.
    #[test]
    fn a_plane_through_the_apex_at_an_angle_meets_the_cone_on_the_side_points_generator() {
        let t: f64 = 0.3;
        let f = pair(t);
        let a = -2.0 * fmath::atan(core::f64::consts::SQRT_2 * fmath::tan(t));
        let (x, c) = (on_cone(a, 0.0), on_cone(a, 0.5));
        let (curve, over, stands) = generator(&f, [x, c]).unwrap();
        // on both, up to rounding
        assert!(stands.mm() < 1e-12, "{stands:?}");
        let ends = [over.min(), over.max()].map(|t| curve.point(t));
        assert!(ends.iter().any(|p| (*p - x).length() < 1e-12), "{ends:?}");
        assert!(ends.iter().any(|p| (*p - c).length() < 1e-9), "{ends:?}");
        let f = pair(0.0);
        assert!(generator(&f, [on_cone(-0.3, 0.0), on_cone(-0.3, 0.5)]).is_none());
        // two planes are not a plane and a cone
        let two = [f[0].clone(), f[0].clone()];
        assert!(generator(&two, [on_cone(0.0, 0.0), on_cone(0.0, 0.5)]).is_none());
    }
}
