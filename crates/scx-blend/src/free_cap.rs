// Written for solidcorex. Apache-2.0.
//! A free cap where a round ends at a crowded vertex (row `BL14i`, research 80's
//! "`BL14i` as built").
//!
//! At an [`EndKind::OnEndFace`](crate::EndKind::OnEndFace) end whose vertex holds more edges
//! than the one end face (two others) or the two end faces of row `BL14h` (three) take, the
//! sides of the end need not lie on one face the rib could be put in. Where both supports
//! are bounded at the vertex by a line that runs through their rail's foot (a "split" spoke
//! of row `BL10`), the end is the pin's free cap ("an End whose sides do not lie on the same
//! extended face builds a free cap bounded by its end rib and side edges"): the plane
//! through the vertex square to the edge, bounded by the rib at the vertex's station and the
//! two side lines from the feet to the vertex. It is [`corner::cap`]'s cap, built by the
//! same step.
//!
//! **Ended on the side edges** (row `PF6385`). Where the supports' other edges at the vertex
//! are lines leaning off that plane, each on the round's side, the rails run to those edges and
//! the cap is on the plane the two lines span ([`side_lines`]). A square cap there stops
//! short of an edge that leans out past the vertex and leaves a stub of the sharp corner beyond
//! it, and is crossed by the end face where the edge leans in. A rail that crosses its line past
//! the edge's end has no cap, and the end is refused as crowded.
//!
//! **Why the cap is the body's boundary.** The round's section at the vertex's station is
//! the region `C` between the rib and the two spokes, inside the triangle `T` of the vertex
//! and the two feet (the rib bows toward the vertex). Where no face of the body meets the
//! open triangle `T`, the body's indicator is the same on both sides of every point of open
//! `C`: the region the round takes (material for a convex round, void for a concave one)
//! continues past the vertex's station, so `C` is the boundary between what the round
//! changes and what it leaves. A face meeting open `T` (a lip across the end, a face of the
//! corner reaching over the section) makes the cap wrong, and the end stays refused as
//! [`SetbackWhy::Crowded`](crate::SetbackWhy::Crowded).
//!
//! **The proof.** Every face whose box meets `T`'s box ([`Brep::faces_meeting`]: every
//! face with a point within the resolution of it) is shown clear of open `T`, in closed
//! form against the cap plane `P`: a plane meets `P` in a line (or not at all, parallel; a
//! plane on `P` is refused); a cylinder whose axis lies along `P` in at most two lines of
//! its axis direction; a sphere in at most a point where it touches `P`; a NURBS surface
//! whose control net lies on one closed side of `P` (positive weights, the face within the
//! net's domain) in the hull of its control points on `P`, which must lie across a line
//! from `T`. Each line or point must miss open `T` by more than the resolution's
//! approximation tolerance. Any other face (a cone, a torus, a procedural face, a cylinder
//! tilted to `P`, a sphere or net through `P`, or a face whose surface crosses `T` past its
//! edges) is decided over cells of its parameters (row `PF1291`, [`Triangle::clear_over_cells`]):
//! each cell the face is proved off, or whose certified surface box lies on one side of `P`
//! or casts on `P` a shadow apart from `T`, holds none of it; a cell proved wholly in the face
//! whose shadow lies inside `T` and whose surface is on both sides of `P` is a witness that
//! the face crosses `T`. The pin proves nothing here (it builds the cap and checks the body);
//! a face neither proved clear nor crossing within the cells is not proved and refused.
//!
//! **Along a curve** (row `PF7662`). A spoke may be a piece of a curved edge in the cap's plane, or
//! a curved support's section by it, and `C` then reaches past `T` by the lens between that curve
//! and its chord. Such a cap is proved over the hull of its spokes' curves instead of `T`
//! ([`Footprint`]).
//!
//! **On an end face's plane** (row `PF922`). Where two plane end faces meet at the end and
//! neither side edge lies along the other's end face, the cap is on the squarer end face's
//! plane instead of the plane square to the edge ([`end_plane`]): each rail runs to that
//! plane, and the same proof holds of the triangle there, for any section. Where a step face
//! lies in that plane beneath a wall that crosses the triangle (row `PF3985`, [`step`]), the
//! triangle is proved in its two parts either side of the wall, the step face covering the
//! part on its side: the section cuts the step face back there.
//!
//! **Cost.** Only an end that was refused before reaches it: the vertex's edge count first,
//! then row `BL14h`'s test, the cap, one box query and one closed-form test per face found. The
//! cells, and the reading of a curve and of a region's sides, are paid for by the caller, whose
//! budget running out or stop is an error of its own and never a cap not proved.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeMap;

use scx_brep::UseGeom;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::polygon::convex_hull;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{Blend, Section};
use scx_surface::{
    Aim, Definition, GapError, OnSurface, Short, Surface, SurfaceError, curve_on_surface,
    curve_surface_gap,
};

use crate::corner::{self, Cap, EndPlane, Spoke, SpokeKind};
use crate::flat::Halt;
use crate::runout::{leaving, outward};
use crate::{Bend, Corner, CornerKind, EndKind, Plan, PlanError};

/// The cosine under which two directions are square (a cylinder's axis along the plane).
const ALONG: f64 = 1e-9;

/// The free cap where the round of `e` ends at `v`, `None` where the end is no crowded
/// [`EndKind::OnEndFace`] end of a plane round, its supports' edges at `v` are no lines
/// through the feet, or a face of the body is not proved clear of the cap's triangle.
///
/// Two plane end faces are row `BL14h`'s cut, but for the ends of [`end_plane`], whose cap is
/// on one end face's plane.
///
/// # Errors
///
/// That end face, where its plane closes the end and no cap on it is proved: the round's
/// rails do not both reach it on their faces, or a face of the body is in its way, or a rail is not
/// proved to come to that plane first where it ends ([`walked_to`]). So too the cliff's end face where the
/// end is on the supports' side edges ([`past_smooth_side`]) and no cap there is proved. The outer error is [`Halt`]:
/// the budget ran out or the call was stopped.
pub(crate) fn free_cap(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Option<Cap>, FaceId>, Halt> {
    let mut meter = Meter { budget, stop };
    Ok(match unwalked_cap(body, plan, (v, e), &mut meter)? {
        Ok(Some((cap, Some(face)))) => {
            if walked_to(body, plan, (v, e), &cap, &mut meter)? {
                Ok(Some(cap))
            } else {
                Err(face)
            }
        }
        Ok(cap) => Ok(cap.map(|(cap, _)| cap)),
        Err(face) => Err(face),
    })
}

/// A cap with the end face its rails are still to be proved to come to first ([`unwalked_cap`]).
type Unwalked = (Cap, Option<FaceId>);

/// [`free_cap`]'s cap, with the end face it is on where its rails are still to be proved to come
/// to that face's plane first where they end.
fn unwalked_cap(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    meter: &mut Meter<'_>,
) -> Result<Result<Option<Unwalked>, FaceId>, Halt> {
    let Some(c) = plan.corner(v) else {
        return Ok(Ok(None));
    };
    if c.kind() != CornerKind::End(EndKind::OnEndFace) || c.blended() != [e] {
        return Ok(Ok(None));
    }
    // a plain end: the end face read first, so the route is chosen by its geometry. A plane
    // whose section crosses a step's wall above a short side edge (row PF4356); a curved one
    // tangent along a support's side edge to the plane square to the edge, the round's
    // ledge on that plane (row PF6133); else the cut by the end face
    if c.others().len() <= 2 {
        let curved = plain_end(body, e, c.others()).filter(|&(end, _)| {
            body.face(end)
                .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)))
        });
        return if let Some(at) = curved {
            match on_tangent_plane(plan, v, e) {
                Ok(None) => {
                    let cap = gap_cap(body, plan, (v, e), at, meter)?;
                    Ok(Ok(cap.map(|cap| (cap, None))))
                }
                done => Ok(done.map(|cap| cap.map(|cap| (cap, None)))),
            }
        } else {
            Ok(Ok(
                on_step(body, plan, (v, e), c.others(), meter)?.map(|cap| (cap, None))
            ))
        };
    }
    let supports: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    let Ok(supports) = <[FaceId; 2]>::try_from(supports) else {
        return Ok(Ok(None));
    };
    // a support that another face carries on past the vertex (row PF7373): the ledge's end is
    // the same as where the two are one face
    match on_tangent_plane(plan, v, e) {
        Ok(Some(cap)) => return Ok(Ok(Some((cap, None)))),
        Ok(None) => {}
        Err(face) => return Ok(Err(face)),
    }
    if follows_past_split(plan, v, e) {
        return Ok(Ok(None));
    }
    // two plane end faces are row BL14h's cut; the free cap takes a two-end-face end only
    // where an end face is curved (row BL38a), or on one end face's plane (rows PF922, PF963,
    // PF976); and not where both side edges bend as the round's or meet their end faces
    // smoothly (the plan's [`crate::Corner::both_sides_same`]): the pin cuts that round by
    // both end faces, running it on past the vertex (row PF982)
    // But a section tangent to its supports is never cut by end faces that run on from both of them
    // and fall away from it: it ends on the plane of the two side lines (row PF12587)
    if c.both_sides_same() {
        return Ok(Ok(
            falling_away(body, plan, (v, e), supports, meter)?.map(|cap| (cap, None))
        ));
    }
    // both side edges cliffs between two end faces, a curved one of which holds the other side
    // edge: the pin closes the round on that face's surface (`finish_nx1_end`, its
    // `face_holds_edge` pick), which is the cut by both end faces, not a free cap (row FC10-1)
    // so too with faces between the two (row PF6777): the cut by that one face
    // or by nothing (row PF6777)
    if c.hold().is_some() {
        return Ok(Ok(None));
    }
    // the end faces' nets, read for a flush overhang ([`flush_overhang`])
    if let Some((_, ends)) = corner::two_end_faces(body, c.others(), supports) {
        meter.pay(flat_work(body, supports.into_iter().chain(ends)))?;
    }
    match walls(body, plan, (v, e), c.others(), supports) {
        Some(Walls::Plane(on)) => {
            // a net is not continued past its domain: the cap that closes the round on its
            // tangent plane is a face of its own beside it (row PF6955)
            let cap_on = if is_plane(body, on.face) {
                corner::CapOn::End(on)
            } else {
                corner::CapOn::Tangent(on.out)
            };
            let cap = corner::cap_by(body, plan, v, e, corner::Next::One, cap_on);
            return Ok(match cap.filter(|cap| sections_straight(body, cap)) {
                Some(mut cap) if proved_by(body, e, &cap, true, meter)? => {
                    cap.beside = cap.on.is_none().then_some(on.face);
                    let walked = (!net_round(body, e, supports)).then_some(on.face);
                    Ok(Some((cap, walked)))
                }
                _ => Err(on.face),
            });
        }
        Some(Walls::Sides(on, cliff)) => {
            let cap = on.and_then(|on| corner::cap_by(body, plan, v, e, corner::Next::One, on));
            return Ok(match cap.filter(|cap| sections_straight(body, cap)) {
                Some(cap) if proved_by(body, e, &cap, true, meter)? => Ok(Some((cap, None))),
                // never the cut by both end faces: it takes the corner off
                _ => Err(cliff),
            });
        }
        Some(Walls::Cut) => return Ok(Ok(None)),
        None => {}
    }
    let net = net_round(body, e, supports);
    if !(corner::plane_round(body, e) || net) {
        return Ok(Ok(None));
    }
    // where the side edges are lines leaning off the square plane, the cap is on the plane
    // through them (row PF6385), an end face's where one lies on it; square to the edge where
    // neither leaves that plane on the round's side; else no plane closes the end (row PF6777)
    let on = match side_lines(body, v, e, supports) {
        SideLines::Square => corner::CapOn::Square,
        SideLines::Leaning(n) => flush_end_face(body, v, supports, n)
            .map_or(corner::CapOn::Tangent(n), |face| {
                corner::CapOn::End(EndPlane { face, out: n })
            }),
        SideLines::Off { .. } => return Ok(Ok(None)),
    };
    // between nets the square plane closes the end only where both side edges lie in it, and no
    // plane does where a curved net across one side edge may hold the other (the pin ends the
    // round on such a face: `face_holds_edge`): that end stays crowded
    if net
        && (corner::end_faces(body, c.others(), supports)
            .is_some_and(|(_, ends)| tangency_open(body, (v, e), supports, ends))
            || matches!(on, corner::CapOn::Square) && !sides_square(body, v, e, supports)
            || may_hold(body, v, e, supports))
    {
        return Ok(Ok(None));
    }
    let cap = corner::cap_by(body, plan, v, e, corner::Next::One, on);
    Ok(Ok(match cap.filter(|cap| sections_straight(body, cap)) {
        Some(cap) if proved_by(body, e, &cap, net || cap.on.is_some(), meter)? => Some((cap, None)),
        _ => None,
    }))
}

/// Where the supports of a blend run on past its end, each along a line side edge and tangent as far as
/// the blend reaches, into a face that bends away from the ball (row `PF12587`): an upright edge of a
/// post whose foot was filled before, or of a pocket whose rim was rounded.
///
/// **Why no face there ends a blend tangent to its supports.** Each such face touches its support's plane
/// along the side line and bends off it on the side the blend is not on, so near the vertex the blend,
/// inside both supports, meets it at no point but its rail's own end. There is no cut by both faces to
/// take, and nothing to roll on to. A chord section is not tangent to its supports and does cross faces
/// that fall away, so it keeps that cut.
///
/// **The plane** is the one the two side lines span, as at [`SideLines::Leaning`]: each rail ends where
/// its support does. It is square to the edge where the lines are, and leans by as much as they do: at a
/// post whose walls lean, the plane square to the edge is crossed by the rails past their supports'
/// ends, or leaves a stub of the sharp edge.
///
/// **Tangent** is asked once, here, for all that read this class: the choice of an end
/// ([`crate::BlendEnd`]), the plan, the cap, and how far out a run-on looks for its crossings. A face
/// that leaves its support at a slope, carried back over it from the side line as far as the rail lies
/// from the vertex, may stand half the approximation accuracy off it, no more. A face that turns off its
/// support at an angle, though it bends away as well, is none of this class. The slope is read at the
/// vertex and where the rail comes to the side line. Along a cylinder's or a cone's line it is the same
/// everywhere; a net may turn between the two, which is not read.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FallsAway {
    /// The plane's unit normal, out along the edge.
    normal: Vec3,
    /// Whether that plane is square to the edge.
    square: bool,
    /// Whether a side edge curves: the plane is then the one its and the other's tangents span, and the
    /// end is the surface swept from one to the other ([`swept`], row `PF13441`).
    pub(crate) bent: bool,
}

impl FallsAway {
    /// [`FallsAway`] at the end `v` of the blend of `e` (of bend `bend`) between `supports`, `None`
    /// where the end is not of that class or a face or edge there is not read. `set_back` gives how far
    /// back from the edge the rails lie on the supports, in their order, across a wedge of an angle
    /// ([`set_back`] for a blend).
    ///
    /// # Errors
    ///
    /// [`Halt`] where the budget runs out or the call is stopped.
    pub(crate) fn at(
        body: &Brep,
        (v, e, bend): (VertexId, EdgeId, Bend),
        supports: [FaceId; 2],
        set_back: impl FnOnce(f64) -> Option<[f64; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Halt> {
        let mut meter = Meter { budget, stop };
        if !straight_between_flats(body, e, supports, &mut meter)? {
            return Ok(None);
        }
        let (Some(at), Some(out)) = (body.vertex(v), leaving(body, e, v).map(|d| -d)) else {
            return Ok(None);
        };
        // both supports' side edges are looked for among the edges here and their faces
        for g in at.edges() {
            meter.passed(g.fins())?;
        }
        let Some(sides) = side_edges(body, v, e, supports) else {
            return Ok(None);
        };
        let mut read = [(Vec3::Z, Vec3::Z); 2];
        for (s, read) in supports.into_iter().zip(&mut read) {
            let Some(face) = body.face(s) else {
                return Ok(None);
            };
            meter.passed(face.uses())?;
            crate::flat::pay_wall(face, meter.budget, meter.stop)?;
            let (Some(n), Some(into)) = (outward_at(body, s, v), into_support(body, s, e, v))
            else {
                return Ok(None);
            };
            *read = (n, into);
        }
        let [(_, a), (_, b)] = read;
        let Some(back) = set_back(fmath::acos(a.dot(b).clamp(-1.0, 1.0))) else {
            return Ok(None);
        };
        let away = match bend {
            Bend::Convex => 1.0,
            Bend::Concave => -1.0,
        };
        let tol = body.resolution().approx().mm();
        let mut bent = false;
        for (((s, (side, tau)), (n, into)), back) in
            supports.into_iter().zip(sides).zip(read).zip(back)
        {
            meter.unit()?;
            let Some(g) = body.edge(side) else {
                return Ok(None);
            };
            let Some(end) = g.fins().map(|f| f.face).find(|&f| f != s) else {
                return Ok(None);
            };
            let aside = tau.dot(into);
            if aside <= ALONG {
                return Ok(None);
            }
            // where its rail comes to the side edge, and the edge's direction there
            let wide = back / aside;
            let far = if is_line_paid(g, tol, &mut meter)? {
                (at.point() + tau * wide, tau)
            } else {
                bent = true;
                match swept::reached(g, at, into, back, tol, &mut meter)? {
                    Some(to) => (to.point, to.tangent),
                    None => return Ok(None),
                }
            };
            // the edge is a line to within the tolerance, so its far point may lie that much off the face
            for ((p, tau), slack) in [((at.point(), tau), tol), (far, 2.0 * tol)] {
                meter.pay(flat_work(body, [end]))?;
                let Some((m, falls)) =
                    bend_across(body, end, (p, slack), n.cross(tau), &mut meter)?
                else {
                    return Ok(None);
                };
                let tangent = n.dot(m) > 0.0 && n.cross(m).length() * wide <= 0.5 * tol;
                if !tangent || falls * away <= ALONG {
                    return Ok(None);
                }
            }
        }
        let [(_, a), (_, b)] = sides;
        let Some(n) = a.cross(b).normalized().map(scx_num::math::UnitVec3::as_vec) else {
            return Ok(None);
        };
        let normal = if n.dot(out) < 0.0 { -n } else { n };
        Ok((normal.dot(out) > ALONG).then(|| Self {
            normal,
            square: normal.cross(out).length() <= corner::FLUSH,
            bent,
        }))
    }

    /// The unit normal of the plane of the two side lines, out along the edge past its end.
    pub(crate) const fn normal(&self) -> Vec3 {
        self.normal
    }
}

/// How far back from their edge the rails of `blend` lie on its two supports, planes at the angle
/// `wedge`; of a law, by its largest value. `None` where the size gives none there.
pub(crate) fn set_back(blend: &Blend, wedge: f64) -> Option<[f64; 2]> {
    use scx_num::units::Length;
    use scx_surface::blend::{Measure, Size};
    let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
    let ball = |r: f64| [r / fmath::tan(0.5 * wedge); 2];
    let chord = |w: f64| [w / (2.0 * fmath::sin(0.5 * wedge)); 2];
    let back = match blend.size() {
        Size::Constant(r) => ball(r.mm()),
        Size::ChordWidth(w) => chord(w.mm()),
        Size::Law(law) => match law.measure() {
            Measure::Radius => ball(law.largest()),
            Measure::ChordWidth => chord(law.largest()),
        },
        Size::Offsets(o) => {
            let [r1, r2] = o.map(Length::mm);
            [(r2 + r1 * c) / s, (r1 + r2 * c) / s]
        }
        Size::Setbacks(d) | Size::Chords(d) => d.map(Length::mm),
        Size::Angled {
            distance,
            angle,
            on,
        } => {
            let d = distance.mm();
            let other = d * fmath::sin(*angle) / fmath::sin(wedge + *angle);
            if *on == 0 { [d, other] } else { [other, d] }
        }
        // a size of a later kind gives no reach
        _ => return None,
    };
    back.iter().all(|d| d.is_finite()).then_some(back)
}

/// Whether `e` is a line between planes, or between nets or a net and a plane, as
/// [`corner::plane_round`] and [`net_round`] read it, its poles paid for before they are read.
fn straight_between_flats(
    body: &Brep,
    e: EdgeId,
    supports: [FaceId; 2],
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    meter.unit()?;
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    if supports.iter().all(|&s| is_plane(body, s)) {
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = edge.shape()
        {
            meter.scan(n.points().len())?;
        }
        return Ok(corner::plane_round(body, e));
    }
    let flat = |s: FaceId| {
        body.face(s)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
    };
    Ok(supports.into_iter().all(flat)
        && is_line_paid(edge, body.resolution().approx().mm(), meter)?)
}

/// [`is_line`], a unit paid before each pole is read.
fn is_line_paid(g: scx_brep::Edge<'_>, tol: f64, meter: &mut Meter<'_>) -> Result<bool, Halt> {
    let EdgeShape::Curve { curve, interval } = g.shape() else {
        return Ok(false);
    };
    line_paid(curve, *interval, tol, meter)
}

/// Whether `curve` is a line over `interval` within `tol`, a unit paid before each pole is read.
fn line_paid(
    curve: &Curve,
    interval: Extent1d,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let line = curve.line_within_paid(interval, tol, || meter.unit())?;
    Ok(line.is_some())
}

/// The cap at an end of the class [`FallsAway`]. `None` where the end is not of it, or the cap is not
/// proved clear of the body's faces: the end is then the cut by both faces, as before.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn falling_away(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    supports: [FaceId; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<Cap>, Halt> {
    let (Some(bend), Some((run, _))) = (
        corner::bend_of(plan, e),
        corner::planned_of(plan, e).and_then(|p| p.run_ending(e, v)),
    ) else {
        return Ok(None);
    };
    // the rule before Brett's D166 runs a chamfer on; asked to stop, it ends where a round does
    if run.blend().section() == Section::Chord && !plan.stops_at(e, v) {
        return Ok(None);
    }
    // the sizes stand in the run's order of its faces
    let faces = run.faces();
    let faces = if faces == [supports[1], supports[0]] {
        faces
    } else {
        supports
    };
    let sized = |wedge| set_back(run.blend(), wedge);
    let at = FallsAway::at(body, (v, e, bend), faces, sized, meter.budget, meter.stop)?;
    let Some(at) = at else {
        return Ok(None);
    };
    if at.bent {
        return swept::cap(body, plan, (v, e, bend), supports, &at, meter);
    }
    let on = if at.square {
        corner::CapOn::Square
    } else {
        corner::CapOn::Tangent(at.normal)
    };
    let Some(cap) = corner::cap_by(body, plan, v, e, corner::Next::One, on)
        .filter(|cap| sections_straight(body, cap))
    else {
        return Ok(None);
    };
    Ok(proved_by(body, e, &cap, true, meter)?.then_some(cap))
}

/// The unit normal of face `f` at the point `at` on it, to within `slack`, away from the solid, and how
/// `f` bends there along `across`: its normal curvature about that normal, above zero where it bends
/// toward it. `None` where the foot is not found so near or the surface has neither there.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn bend_across(
    body: &Brep,
    f: FaceId,
    (at, slack): (Point3, f64),
    across: Vec3,
    meter: &mut Meter<'_>,
) -> Result<Option<(Vec3, f64)>, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let s = face.surface();
    let foot = match s.invert(at, None, None, meter.budget, meter.stop) {
        Ok(found) => found.into_foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    if (s.point(foot) - at).length() > slack {
        return Ok(None);
    }
    // at a net's upper end the piece before it is the only one
    let side = match s {
        Surface::Nurbs(net) => {
            let d = net.domain();
            [(foot.x, d.x_max()), (foot.y, d.y_max())].map(|(t, end)| {
                if t >= end {
                    Approach::Below
                } else {
                    Approach::Above
                }
            })
        }
        _ => [Approach::Above; 2],
    };
    let Some(n) = s.normal(foot, side).map(scx_num::math::UnitVec3::as_vec) else {
        return Ok(None);
    };
    let Some(bend) = s.normal_curvature(foot, side, across - n * n.dot(across)) else {
        return Ok(None);
    };
    let out = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    Ok(Some((n * out, bend.along * out)))
}

mod swept;

/// The points, knots or sides of one scan read for a unit of work.
const BLOCK: usize = 256;

/// The caller's budget and stop, as the proof of a cap spends them. Either one ending the work is
/// [`Halt`], never the answer that a cap is not proved.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Meter<'_> {
    /// `units` of work, the stop read at each.
    fn pay(&mut self, units: usize) -> Result<(), Halt> {
        for _ in 0..units {
            self.unit()?;
        }
        Ok(())
    }

    /// One unit of work, the stop read first.
    fn unit(&mut self) -> Result<(), Halt> {
        #[cfg(test)]
        crate::trace::sets_the_stop(self.stop, self.budget.used());
        self.stop.check().map_err(|_| Halt::Stopped)?;
        self.budget.charge(1).map_err(Halt::Exhausted)
    }

    /// The work of a walk over `items`, a unit paid before each is asked for, the end of them included.
    fn passed<T>(&mut self, items: impl IntoIterator<Item = T>) -> Result<(), Halt> {
        let mut items = items.into_iter();
        loop {
            self.unit()?;
            if items.next().is_none() {
                return Ok(());
            }
        }
    }

    /// The work of a scan over `items`, a unit for each [`BLOCK`] of them, paid before it is made.
    fn scan(&mut self, items: usize) -> Result<(), Halt> {
        self.pay(items.div_ceil(BLOCK))
    }
}

/// The most pieces [`first_reached`] cuts one rail into.
const WALK_PIECES: usize = 4096;

/// Whether each foot of `cap`, on an end face's plane, is the first point of its rail on that plane
/// as the ball walks along the edge of `e` from its other end to `v` and on past it, on the
/// support's own surface carried on (row `PF9632`). A curved rail may cross the plane twice, and a
/// round ended at the far crossing, or at one behind the vertex, is a clean body with the wrong
/// material. A rail in a plane support beside a straight edge is a line, which crosses once.
///
/// Proved rail by rail ([`first_reached`]), the first crossing within the approximation tolerance
/// of the foot. Not proved is no: the end is refused by that face. So is what the proof cannot be
/// asked of: a run whose parameter is not this edge's all the way, over two edges or a piece rolled
/// on over a seam, two supports on one face, whose rails are not told apart by it, and a foot
/// behind the edge's other end, which the walk does not come to.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn walked_to(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    cap: &Cap,
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let tol = body.resolution().approx().mm();
    let (Some(edge), Surface::Plane(p)) = (body.edge(e), &cap.plane) else {
        return Ok(false);
    };
    if is_line(edge, tol) && cap.spokes.iter().all(|s| is_plane(body, s.face)) {
        return Ok(true);
    }
    let Some((run, None)) = corner::planned_of(plan, e).and_then(|p| p.run_ending(e, v)) else {
        return Ok(false);
    };
    if run.pieces().single() != Some(e) || run.faces()[0] == run.faces()[1] {
        return Ok(false);
    }
    let (EdgeShape::Curve { interval, .. }, Some(back)) = (edge.shape(), leaving(body, e, v))
    else {
        return Ok(false);
    };
    let back_along = edge.start().id() == v;
    let from = if back_along {
        interval.max()
    } else {
        interval.min()
    };
    // out past the vertex: the cap's normal is that or its opposite
    let n = Vec3::from(p.frame().z());
    let n = if n.dot(back) > 0.0 { -n } else { n };
    // a traced rail is a curve over its spans alone
    let traced = run
        .spans()
        .iter()
        .map(scx_surface::blend::RailSpan::t)
        .reduce(|[a, b], [c, d]| [a.min(c), b.max(d)]);
    for spoke in &cap.spokes {
        let Some((s, _)) = run
            .blend()
            .supports()
            .iter()
            .zip(run.faces())
            .find(|(_, f)| *f == spoke.face)
        else {
            return Ok(false);
        };
        let ahead = if back_along {
            spoke.t < from
        } else {
            from < spoke.t
        };
        if !ahead {
            return Ok(false);
        }
        let rail = Rail {
            surface: s.surface(),
            curve: s.rail(),
            over: traced,
        };
        let within = [from, spoke.t];
        if !first_reached(&rail, (cap.point, n), within, tol, meter.budget, meter.stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A rail as [`first_reached`] walks it: `curve` in the uv of `surface`, over `over` alone where it
/// is a traced one.
struct Rail<'a> {
    surface: &'a Surface,
    curve: &'a Curve2,
    over: Option<[f64; 2]>,
}

impl Rail<'_> {
    /// How far over the plane `n . p = level` the rail's point at `t` lies.
    fn height(&self, (n, level): (Vec3, Ivl), t: f64) -> Option<Ivl> {
        let Point2 { x: u, y: v } = self.curve.point_over(Ivl::from(t));
        let cell = Extent2d::from_corners(Point2::new(u.lo, v.lo), Point2::new(u.hi, v.hi))?;
        Some(self.surface.range_along(n, cell)? - level)
    }

    /// The rail's cell of uv over `[a, b]`, `a < b`, with its rate there.
    fn cell(&self, a: f64, b: f64) -> Option<(Extent2d, Vec2Ivl)> {
        let jet = self.curve.enclose_jet_over(a, b);
        let ([u, v], [d]) = ([jet.point.x, jet.point.y], jet.d);
        let cell = Extent2d::from_corners(Point2::new(u.lo, v.lo), Point2::new(u.hi, v.hi))?;
        Some((cell, [d.x, d.y]))
    }

    /// How far over the plane `n . p = level` the rail lies over `[a, b]`, its rate there, and the
    /// cell of uv both are read over.
    fn over_plane(&self, (n, level): (Vec3, Ivl), a: f64, b: f64) -> Option<([Ivl; 2], Extent2d)> {
        let (cell, [du, dv]) = self.cell(a, b)?;
        let on = self.surface.along(n, cell)?;
        Some(([on.range - level, on.du * du + on.dv * dv], cell))
    }

    /// Whether the surface is proved to take no step over the closed cell `uv`, nor at its border.
    /// A rail's own curve takes none, but a net with a period may stand apart at its cut by as much
    /// as the period's proof allows, which no rate counts ([`Surface::step_over`]). The cell is
    /// widened to the next numbers, so a cut along its border is in it: the two pieces of a rail
    /// that meet there read the point apart. Only a step of nothing is none; one not known is not.
    fn unbroken(&self, uv: Extent2d) -> bool {
        let (lo, hi) = (uv.min(), uv.max());
        let Some(wide) = Extent2d::from_corners(
            Point2::new(lo.x.next_down(), lo.y.next_down()),
            Point2::new(hi.x.next_up(), hi.y.next_up()),
        ) else {
            return false;
        };
        let step = match self.surface {
            Surface::Procedural(p) => match p.definition() {
                // a circle's turn, a line and a continuous generator: closed only where it is a conic
                Definition::Revolution(_) | Definition::Extrusion(_) => Some(0.0),
                // a blend's face is its net; of the others no step is told
                _ => p
                    .exact_shared_net()
                    .filter(|_| p.net_over(&uv).is_some())
                    .and_then(|n| Surface::Nurbs(std::sync::Arc::clone(n)).step_over(wide)),
            },
            s => s.step_over(wide),
        };
        step == Some(0.0)
    }

    /// Whether the whole rail over `[a, b]` is proved within `tol` of `p`.
    fn within(&self, p: Point3, a: f64, b: f64, tol: f64) -> bool {
        let axes = [
            (Vec3::new(1.0, 0.0, 0.0), p.x),
            (Vec3::new(0.0, 1.0, 0.0), p.y),
            (Vec3::new(0.0, 0.0, 1.0), p.z),
        ];
        let square = self.cell(a, b).and_then(|(cell, _)| {
            axes.iter().try_fold(Ivl::from(0.0), |sum, &(n, at)| {
                let off = self.surface.range_along(n, cell)? - Ivl::from(at);
                Some(sum + off * off)
            })
        });
        square.is_some_and(|q| q.hi <= (Ivl::from(tol) * Ivl::from(tol)).lo)
    }
}

/// The rate of a uv point along each parameter.
type Vec2Ivl = [Ivl; 2];

/// Whether the first point of `rail` on the plane through `at` of normal `n`, walking from the first
/// of `ends` to the second and on, is proved to lie within `tol` of the rail's point at the second,
/// the foot. The foot itself is on the plane only within the tolerance (`corner::station_on`), and
/// where the rail runs nearly along the plane its crossing may be far from there.
///
/// - **The bracket**: a piece of the rail about the foot, all of it proved within `tol` of the
///   foot, that starts proved short of the plane and ends proved past it, with no step in the rail
///   over it ([`Rail::unbroken`]). It holds a crossing.
/// - **The way there**, from the first end to the bracket's start: over each piece the rail is
///   enclosed short of the plane, or its rate towards the plane is enclosed above zero with no step
///   over the piece or at its ends. A crossing in it would lie in a piece of the second kind, and
///   every later piece would then start past the plane, be of the second kind too and end past it,
///   the last one as well, where the bracket starts short of it. A step lies between pieces of the
///   first kind alone, both sides of it short of the plane.
///
/// A traced rail is a rail over its spans alone, so all of the walk has to lie in them.
///
/// Not proved within [`WALK_PIECES`] is no. Each piece is a unit of `budget` and polls `stop`.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn first_reached(
    rail: &Rail<'_>,
    (at, n): (Point3, Vec3),
    [from, foot]: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let level = [(at.x, n.x), (at.y, n.y), (at.z, n.z)]
        .into_iter()
        .fold(Ivl::from(0.0), |sum, (o, n)| {
            sum + Ivl::from(o) * Ivl::from(n)
        });
    let plane = (n, level);
    let mut pieces = 0;
    let mut spend = || -> Result<bool, Halt> {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(1).map_err(Halt::Exhausted)?;
        pieces += 1;
        Ok(pieces <= WALK_PIECES)
    };
    // the bracket reaches past the foot, and is asked for itself
    let traced = |a: f64, b: f64| rail.over.is_none_or(|[lo, hi]| lo <= a && b <= hi);
    if !traced(from.min(foot), from.max(foot)) {
        return Ok(false);
    }
    let sign = if from < foot { 1.0 } else { -1.0 };
    let way = Ivl::from(sign);
    // the widest bracket about the foot that stays within the tolerance of it
    let on = |t: f64| rail.surface.point(rail.curve.point(t));
    let p = on(foot);
    let mut half = (foot - from).abs();
    let [start, end] = loop {
        if !spend()? {
            return Ok(false);
        }
        let ends = [foot - sign * half, foot + sign * half];
        let [a, b] = [ends[0].min(ends[1]), ends[0].max(ends[1])];
        if !(a < foot && foot < b) {
            return Ok(false);
        }
        if traced(a, b) && rail.within(p, a, b, tol) {
            if !rail.cell(a, b).is_some_and(|(uv, _)| rail.unbroken(uv)) {
                return Ok(false);
            }
            break ends;
        }
        half *= 0.5;
    };
    let (Some(short), Some(past)) = (rail.height(plane, start), rail.height(plane, end)) else {
        return Ok(false);
    };
    if !(short.hi < 0.0 && past.lo > 0.0) {
        return Ok(false);
    }
    let mut left = vec![[from.min(start), from.max(start)]];
    while let Some([a, b]) = left.pop() {
        if !spend()? {
            return Ok(false);
        }
        // the bracket starts at the edge's other end, short of the plane
        if !(a < b) {
            continue;
        }
        let Some(([h, rate], uv)) = rail.over_plane(plane, a, b) else {
            return Ok(false);
        };
        if h.hi < 0.0 || (rate * way).lo > 0.0 && rail.unbroken(uv) {
            continue;
        }
        let mid = a.midpoint(b);
        if !(a < mid && mid < b) {
            return Ok(false);
        }
        left.extend([[a, mid], [mid, b]]);
    }
    Ok(true)
}

fn is_plane(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
}

/// Whether `e` is a line and its supports are nets, or a net and a plane (row `PF6955`). Its
/// rounds' ends are read off the lines at the vertex and the nets' own normals there, as the
/// pin's `finish_nx1_end` asks each side face's surface whatever its form. No net is taken for
/// a plane by it, so geometry promotion (`PF6194`) has no part in it: the round, its rails and
/// its rib stay the nets'.
fn net_round(body: &Brep, e: EdgeId, supports: [FaceId; 2]) -> bool {
    let tol = body.resolution().approx().mm();
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    };
    supports.iter().any(|&s| net(s))
        && supports.iter().all(|&s| net(s) || is_plane(body, s))
        && body.edge(e).is_some_and(|g| is_line(g, tol))
}

/// Whether `c` is the crowded end of one round between nets ([`net_round`]) that its two end
/// faces do not cut: one the free cap may close on the nets themselves. Where geometry promotion
/// proves those nets planes, the blend takes them so ([`crate::flat::corner_flats`]), its round
/// a cylinder as the pin's is; the cap on the nets is only for the rest (row `PF6955`).
pub(crate) fn crowded_nets(body: &Brep, c: &Corner) -> bool {
    let &[e] = c.blended() else {
        return false;
    };
    c.kind() == CornerKind::End(EndKind::OnEndFace)
        && c.others().len() > 2
        && c.hold().is_none()
        && body
            .edge(e)
            .and_then(|x| {
                <[FaceId; 2]>::try_from(x.fins().map(|f| f.face).collect::<Vec<_>>()).ok()
            })
            .is_some_and(|s| {
                net_round(body, e, s)
                    && corner::cut_by_two(body, c.others(), s, e, c.vertex()).is_none()
            })
}

/// Whether every net the round of `c` stands on is one of the faces of `with` put on their planes (it may
/// hold faces put on cylinders and spheres too).
pub(crate) fn on_planes(body: &Brep, c: &Corner, with: &[(FaceId, Surface)]) -> bool {
    c.blended()
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        .all(|f| {
            is_plane(body, f)
                || with
                    .iter()
                    .any(|(g, s)| *g == f && matches!(s, Surface::Plane(_)))
        })
}

/// The natural unit normal at `v` of face `f`, a plane or a net ([`corner::net_normal_at`]);
/// `None` for any other surface, or a net with no one normal there.
fn normal_at(body: &Brep, f: FaceId, v: VertexId) -> Option<Vec3> {
    let f = body.face(f)?;
    match f.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        s @ Surface::Nurbs(_) => corner::net_normal_at(f, s, v),
        _ => None,
    }
}

/// [`normal_at`], away from the solid.
pub(crate) fn outward_at(body: &Brep, f: FaceId, v: VertexId) -> Option<Vec3> {
    if is_plane(body, f) {
        return outward(body, f);
    }
    let n = normal_at(body, f, v)?;
    let solid = body.face(f)?.shell(FaceSide::Front).region().is_solid();
    Some(if solid { -n } else { n })
}

/// Each support's own other edge at `v` with its direction leaving `v`; `None` where a support
/// has none or several.
fn side_edges(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    supports: [FaceId; 2],
) -> Option<[(EdgeId, Vec3); 2]> {
    let side = |s: FaceId| {
        let mut on = body.vertex(v)?.edges().filter(|g| {
            g.id() != e
                && !matches!(g.shape(), EdgeShape::Collapsed)
                && g.fins().any(|f| f.face == s)
        });
        let (Some(g), None) = (on.next(), on.next()) else {
            return None;
        };
        Some((g.id(), leaving(body, g.id(), v)?))
    };
    Some([side(supports[0])?, side(supports[1])?])
}

/// Whether both supports' side edges at `v` leave it in the plane square to `e`.
fn sides_square(body: &Brep, v: VertexId, e: EdgeId, supports: [FaceId; 2]) -> bool {
    let (Some(out), Some(sides)) = (leaving(body, e, v), side_edges(body, v, e, supports)) else {
        return false;
    };
    sides
        .iter()
        .all(|(_, tau)| tau.dot(out).abs() <= corner::FLUSH)
}

/// The error allowed a net's evaluated normal, the agreement [`corner::net_normal_at`] asks of
/// its readings.
const NORMAL_ERROR: f64 = 1e-9;

/// Whether the pin's tangency at a round's end between nets, which chooses the end
/// ([`end_plane`]), is left open by the normals' error: the angle of a support to its end face,
/// or of a side edge to the other's end face, is the tangency itself to within it.
fn tangency_open(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    supports: [FaceId; 2],
    ends: [FaceId; 2],
) -> bool {
    let open = |x: f64| (x.abs() - corner::PIN_TANGENCY_SIN).abs() <= NORMAL_ERROR;
    let (Some([(_, a), (_, b)]), [Some(s0), Some(s1)], [Some(f0), Some(f1)]) = (
        side_edges(body, v, e, supports),
        supports.map(|f| normal_at(body, f, v)),
        ends.map(|f| normal_at(body, f, v)),
    ) else {
        return false;
    };
    open(s0.cross(f0).length()) || open(s1.cross(f1).length()) || open(f0.dot(b)) || open(f1.dot(a))
}

/// Whether a net across one side edge may hold the other: that edge leaves `v` in the net's
/// tangent plane there, and the net is not proved to run along that plane. A line that leaves the
/// tangent plane is not on the surface.
fn may_hold(body: &Brep, v: VertexId, e: EdgeId, supports: [FaceId; 2]) -> bool {
    let Some([a, b]) = side_edges(body, v, e, supports) else {
        return true;
    };
    let tol = body.resolution().approx().mm();
    [(a, b), (b, a)].into_iter().any(|((side, _), (_, other))| {
        body.edge(side).is_none_or(|g| {
            g.fins()
                .filter(|f| !supports.contains(&f.face) && !is_plane(body, f.face))
                .any(|f| {
                    normal_at(body, f.face, v).is_none_or(|n| {
                        n.dot(other).abs() <= corner::FLUSH
                            && body
                                .face(f.face)
                                .is_none_or(|x| near_plane(x, tol).is_none())
                    })
                })
        })
    })
}

/// Whether each support's section by the cap's plane runs along its spoke, a line: the round's
/// section, tangent to both at the feet, then lies in the triangle of the vertex and the feet. A
/// plane's does, and any support's where the spoke is its line edge. A net's across its inside
/// does to the tolerance, measured in the cap's plane, where the whole net lies so near a plane
/// (a bound on its control points; the net is kept).
fn sections_straight(body: &Brep, cap: &Cap) -> bool {
    let tol = body.resolution().approx().mm();
    matches!(cap.plane, Surface::Plane(_))
        && cap.spokes.iter().all(|s| {
            is_plane(body, s.face)
                || body.face(s.face).is_some_and(|f| {
                    !matches!(f.surface(), Surface::Nurbs(_))
                        || matches!(s.kind, SpokeKind::Split | SpokeKind::Whole)
                        || net_section_straight(f, cap, tol).is_some()
                })
        })
}

/// The normal of the plane net face `f` lies along ([`near_plane`]) where the net's section by
/// `cap`'s plane runs along a line to the tolerance, measured in the cap's plane.
fn net_section_straight(f: scx_brep::Face<'_>, cap: &Cap, tol: f64) -> Option<Vec3> {
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let n = Vec3::from(p.frame().z());
    near_plane(f, tol)
        .filter(|&(_, m, off)| off <= tol * m.cross(n).length())
        .map(|(_, m, _)| m)
}

/// A point and unit normal of the tangent plane at the middle of net face `f`'s uv box, and how
/// far the net's control points, so the net, lie from it, where that is within `tol`. `None`
/// farther, for a face whose uv box leaves the net's domain, or for any other surface. What the
/// face runs past an open end of the net by, which the uv box leaves out, is in it ([`past_end`]).
fn near_plane(f: scx_brep::Face<'_>, tol: f64) -> Option<(Point3, Vec3, f64)> {
    let s = f.surface();
    let hull = hull_of(s)?;
    let uv = f.uv_box()?;
    if !in_domain(s, uv) {
        return None;
    }
    let mid = uv.mid();
    let (at, m) = (s.point(mid), s.normal(mid, [Approach::Above; 2])?.as_vec());
    let off = hull
        .iter()
        .map(|&q| (q - at).dot(m).abs())
        .fold(0.0, f64::max)
        + past_end(f)?;
    (off <= tol).then_some((at, m, off))
}

/// Parameters holding all of face `f`, for a proof over the whole of it. The uv box of a face on a net
/// leaves out what passes the net's cut or its open end by less than a bar that grows with the
/// parameters, 0.017 with the knots from `2^34` ([`scx_brep::Face::net_reach`], row `PF5973`).
/// `None` where they cannot be enclosed: nothing is proved of the face then.
// perf: a net's loops read once for a side the uv box cut
fn whole_uv(f: scx_brep::Face<'_>) -> Option<Extent2d> {
    match f.surface() {
        Surface::Nurbs(_) => f.net_reach(),
        _ => f.uv_box(),
    }
}

/// How far a point of face `f` is at most from its net over the net's own domain: 0 but where the
/// face runs on past an open end, whose continuation leaves the control points' hull
/// ([`scx_brep::Face::net_cover_past`]). `None` where that has no bound.
fn past_end(f: scx_brep::Face<'_>) -> Option<f64> {
    let Surface::Nurbs(net) = f.surface() else {
        return Some(0.0);
    };
    let (_, past) = f.net_cover_past()?;
    if past == 0.0 {
        return Some(0.0);
    }
    let points = Extent3d::hull(net.points().points().iter().map(|&p| Point3::from(p)))?;
    Some(past * points.size().length() * (1.0 + 1e-12))
}

/// What the rounding `e` of the control points of a net moved into another frame ([`moved_into`]) is
/// taken times for a point of face `f`: 1 over the net's domain. The square of it holds for a partial.
///
/// Past an open end a point is the end span's control points weighed by numbers that sum to 1 and in
/// size to `1 + N`, `N` growing with the way past over that span ([`scx_brep::Face::net_cover_past`],
/// whose share `a` is `N / 2`): it moves by at most `(1 + N) e = (1 + 2 a) e`. With weights, the
/// largest `r` times the least and `s = N r` at most a half, `a = s / (1 - s)`: the sum is at most
/// `1 + s` of the largest and the weight at least `1 - s` of the least, `r` counted in `s`, so
/// `(1 + s) / (1 - s) = 1 + 2 a` again. The partials' coefficients run on alike, over that weight once
/// more and with the point's own error in them. `None` where `a` has no bound.
fn moved_times(f: scx_brep::Face<'_>) -> Option<f64> {
    if !matches!(f.surface(), Surface::Nurbs(_)) {
        return Some(1.0);
    }
    let (_, past) = f.net_cover_past()?;
    Some((1.0 + 2.0 * past) * if past > 0.0 { 1.0 + 1e-12 } else { 1.0 })
}

/// `part` drawn into the domain of `net` along each direction with an open end, no thinner there
/// than a 2^-26 of the domain: the points nearest to what of it lies past the end.
fn up_to_ends(net: &scx_nurbs_surface::NurbsSurface<3>, part: Extent2d) -> Option<Extent2d> {
    let d = net.domain();
    let side = |axis, lo: f64, hi: f64, a: f64, b: f64| {
        if net.period(axis).is_some() || (a <= lo && hi <= b) {
            return (lo, hi);
        }
        let thin = (b - a) / f64::from(1_u32 << 26);
        (lo.clamp(a, b - thin), hi.clamp(a + thin, b))
    };
    let (u0, u1) = side(
        ParamAxis::U,
        part.x_min(),
        part.x_max(),
        d.x_min(),
        d.x_max(),
    );
    let (v0, v1) = side(
        ParamAxis::V,
        part.y_min(),
        part.y_max(),
        d.y_min(),
        d.y_max(),
    );
    Extent2d::from_bounds(u0, v0, u1, v1)
}

/// Whether the uv box `uv` lies in the domain of the net `s`, over which alone its control points'
/// hull holds it. No slack: a face's box is already cut to the domain where only its pcurves'
/// enclosures round past it.
fn in_domain(s: &Surface, uv: Extent2d) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let dom = n.domain();
    uv.x_min() >= dom.x_min()
        && uv.x_max() <= dom.x_max()
        && uv.y_min() >= dom.y_min()
        && uv.y_max() <= dom.y_max()
}

/// The control points of a net of positive weights, whose hull holds the surface over its
/// domain; `None` for any other surface.
fn hull_of(s: &Surface) -> Option<Vec<Point3>> {
    let Surface::Nurbs(ns) = s else { return None };
    ns.weights()
        .is_none_or(|w| w.points().iter().all(|&x| x > 0.0))
        .then(|| {
            ns.points()
                .points()
                .iter()
                .map(|q| Point3::new(q[0], q[1], q[2]))
                .collect()
        })
}

/// The plane face at `v` beside a support's side edge that lies on the plane through `v` of
/// unit normal `n`: a wing's own underside, where the other wing's edge runs in its plane.
fn flush_end_face(body: &Brep, v: VertexId, supports: [FaceId; 2], n: Vec3) -> Option<FaceId> {
    let mut beside = body
        .vertex(v)?
        .edges()
        .map(|g| g.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| f.iter().any(|x| supports.contains(x)))
        .flatten()
        .filter(|f| !supports.contains(f));
    beside.find(|&f| corner::flush_with(body, f, n))
}

/// Where the supports' own other edges at a round's end leave the plane square to the edge
/// ([`side_lines`]).
#[derive(Debug, Clone, Copy)]
enum SideLines {
    /// Nowhere the round reaches: the square plane closes the end.
    Square,
    /// Both are lines on the round's side, not both in that plane: they span the plane of this
    /// unit normal, out along the edge.
    Leaning(Vec3),
    /// One leaves it on the round's side and no plane holds both; `both` whether both edges are
    /// on that side.
    Off { both: bool },
}

/// How the supports' other edges at `v` leave it, beside the round of `e` (rows `PF6385`,
/// `PF6777`).
///
/// **Two lines** on the round's side: the plane through `v` and the two rails' crossings with
/// them (the pin's free cap, whose sides are its rib and the two side edges, each
/// rail ended on its side edge: `finish_nx1_end`, two cliffs neither end face holds). Each rail
/// is a line along the straight edge `e` in a plane support, so its foot at the vertex's
/// station is square to `e` in the support, and the line to the crossing and the side edge's
/// own line are the same: the side edges' directions give the plane whatever the round's size.
/// Side edges square to `e` give the plane square to it.
///
/// **An edge away from the round** (its support runs on past `v`, and the rail never reaches
/// the edge) bounds nothing: the square plane closes the end where the other edge lies in it.
///
/// **A curve** on the round's side leaves the square plane: that plane meets the plane support
/// in a line. The rail ends on the curve and no plane holds it and the other side, so a cap
/// square to the edge would leave a stub of the sharp corner beyond it, or hang below the
/// support's end. The pin builds no solid there; a curved end face that holds the other side
/// edge is asked before ([`holding_end_face`]).
///
/// A support with several other edges at `v` is not judged, nor a line across which the face is
/// curved (a cylinder can hold both side edges, and the pin ends the round on it:
/// `face_holds_edge`): the square plane, as before.
fn side_lines(body: &Brep, v: VertexId, e: EdgeId, supports: [FaceId; 2]) -> SideLines {
    let tol = body.resolution().approx().mm();
    let Some(out) = leaving(body, e, v).map(|d| -d) else {
        return SideLines::Square;
    };
    let net = net_round(body, e, supports);
    // a side edge's direction where it is on the round's side of the edge, with whether it is
    // a line; `Ok(None)` for one that goes away
    let side = |s: FaceId| -> Result<Option<(Vec3, bool)>, ()> {
        if !net && !is_plane(body, s) {
            return Err(());
        }
        let mut on = body.vertex(v).ok_or(())?.edges().filter(|g| {
            g.id() != e
                && !matches!(g.shape(), EdgeShape::Collapsed)
                && g.fins().any(|f| f.face == s)
        });
        let (Some(g), None) = (on.next(), on.next()) else {
            return Err(());
        };
        let line = is_line(g, tol);
        let flat = g.fins().all(|f| {
            is_plane(body, f.face)
                || (net
                    && body
                        .face(f.face)
                        .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_))))
        });
        if line && !flat {
            return Err(());
        }
        let d = leaving(body, g.id(), v).ok_or(())?;
        let into = into_support(body, s, e, v).ok_or(())?;
        Ok((d.dot(into) > ALONG).then_some((d, line)))
    };
    let (Ok(a), Ok(b)) = (side(supports[0]), side(supports[1])) else {
        return SideLines::Square;
    };
    let square = |(d, line): (Vec3, bool)| line && d.dot(out).abs() <= corner::FLUSH;
    match (a, b) {
        (None, None) => SideLines::Square,
        (Some(x), None) | (None, Some(x)) => {
            if square(x) {
                SideLines::Square
            } else {
                SideLines::Off { both: false }
            }
        }
        (Some((a, true)), Some((b, true))) => {
            let Some(n) = a.cross(b).normalized().map(scx_num::math::UnitVec3::as_vec) else {
                return SideLines::Square;
            };
            let n = if n.dot(out) < 0.0 { -n } else { n };
            if n.cross(out).length() <= corner::FLUSH {
                // square to the edge already, to rounding
                SideLines::Square
            } else if n.dot(out) > ALONG {
                SideLines::Leaning(n)
            } else {
                SideLines::Off { both: true }
            }
        }
        (Some(_), Some(_)) => SideLines::Off { both: true },
    }
}

/// The unit direction into the face `s` square to its line edge `e` at `v`:
/// [`corner::into_face`]'s, or at a round between nets ([`net_round`]) [`into_support`]'s, which
/// reads the loop by the net's normal at `v`.
fn into_side(body: &Brep, s: FaceId, e: EdgeId, v: VertexId, net: bool) -> Option<Vec3> {
    if net {
        into_support(body, s, e, v)
    } else {
        corner::into_face(body, s, e, v).ok()
    }
}

/// The unit direction into the plane or net support `s` from its line edge `e`, square to it: the
/// face's normal crossed with the way its loop runs along `e`, the face to the loop's left.
/// It asks nothing of the support's other edge at `v`, which may be a curve or run away from the
/// round ([`corner::into_face`] reads that edge's line). A net's normal is its own at `v`. A fitted
/// edge that is a line within the approximation is read along its chord ([`is_line`]): its tangent
/// at `v` may point well off it (row PF8697). `None` for a support that is neither, or which `e`
/// bounds twice.
pub(crate) fn into_support(body: &Brep, s: FaceId, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let f = body.face(s)?;
    let n = normal_at(body, s, v)?;
    let mut on = f.uses().filter(|u| u.edge().id() == e);
    let (Some(u), None) = (on.next(), on.next()) else {
        return None;
    };
    let edge = u.edge();
    let chord = match edge.shape() {
        EdgeShape::Curve {
            curve: curve @ Curve::Nurbs(_),
            interval,
        } => crate::flat::line_of(curve, *interval, body.resolution().approx().mm()),
        _ => None,
    };
    let off = match chord {
        Some((_, along)) if edge.start().id() == v => along,
        Some((_, along)) if edge.end().id() == v => -along,
        _ => leaving(body, e, v)?,
    };
    let way = if u.end().id() == v { -off } else { off };
    n.cross(way)
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
}

/// The curved end face that closes a round's end between two cliffs, its surface holding the
/// other side edge (the pin's `finish_nx1_end`, its `face_holds_edge` pick). Read once, as the
/// plan is made, and kept with the corner ([`crate::Corner::hold`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EndHold {
    /// One edge parts the two end faces, and this one's surface holds the other's side edge: the
    /// cut by both (row `FC10-1`), or by this one alone where a rail runs on past the end of a
    /// short side edge (row `PF6974`, [`past_short_side`]).
    Two(FaceId),
    /// Faces stand between them, and the round is cut by the one surface (row `PF6777`).
    Crowded(Held),
    /// Nothing closes it (row `PF6777`): no end face's surface holds the other's side edge and no
    /// plane holds both, at least one a leaning curve ([`SideLines::Off`]). The pin builds no
    /// solid there. Or two different surfaces hold them and neither is the one to take
    /// ([`Holding::Both`], row `PF6974`); with one edge between the end faces such an end has no
    /// hold and is cut by both.
    Nothing,
}

/// [`EndHold`] at the end `v` of the round of `e` (of bend `mine`), `others` the vertex's
/// other edges; `cliffs` whether the plan reads both side edges as cliffs between two end faces
/// sharing an edge ([`crate::Corner::same_side`]), and `stops` whether the blend stops where its edge
/// ends ([`Plan::stops_at`]).
///
/// With faces between, the sides are read here ([`crowded_sides`]), and the round is cut by one
/// surface alone, continued, from one rail's end to the other's, whichever pieces the end's
/// outline is split into:
/// - both side edges cliffs: the end face whose surface holds the other side edge;
/// - one a cliff, the other support running on past `v`: the cliff's end face, the other rail
///   run on to it.
///
/// `None` for any other end, or where the end face is a plane (the free cap's own, [`walls`]).
///
/// Work: per curved end face, the feet of the side edge's ends and the edge's coincidence with
/// the surface, charged to `budget`.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
pub(crate) fn end_hold(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    mine: Bend,
    (cliffs, stops): (bool, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndHold>, PlanError> {
    let Some(supports) = body
        .edge(e)
        .and_then(|x| <[FaceId; 2]>::try_from(x.fins().map(|f| f.face).collect::<Vec<_>>()).ok())
    else {
        return Ok(None);
    };
    if others.len() == 3 {
        if !cliffs {
            return Ok(None);
        }
        let at = (v, e, mine);
        match held_at_overhang(body, at, others, supports, stops, budget, stop)? {
            Overhang::Not => {}
            Overhang::Flat | Overhang::Rises { .. } => return Ok(None),
            Overhang::Curved(held) => return Ok(Some(EndHold::Crowded(held))),
        }
        return Ok(
            match holding_end_face(body, others, supports, budget, stop)? {
                Holding::One(f) => Some(EndHold::Two(f)),
                Holding::Neither | Holding::Both => None,
            },
        );
    }
    let Some(Crowd {
        ends,
        sides,
        cliffs,
    }) = crowded_sides(body, (v, e), others, supports, mine)
    else {
        return Ok(None);
    };
    let first = match cliffs {
        [true, true] => match holding_end_face(body, others, supports, budget, stop)? {
            Holding::One(face) => face == ends[0],
            Holding::Neither => return Ok(unheld(body, (v, e), others, supports)),
            Holding::Both => return Ok(Some(EndHold::Nothing)),
        },
        [one, other] if one != other => one,
        _ => return Ok(None),
    };
    let mut order = [
        (supports[0], ends[0], sides[0], cliffs[0]),
        (supports[1], ends[1], sides[1], cliffs[1]),
    ];
    if !first {
        order.reverse();
    }
    let [(_, face, side, _), (on, far, far_side, far_cliff)] = order;
    let curved = body
        .face(face)
        .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)));
    Ok(curved.then_some(EndHold::Crowded(Held {
        face,
        sides: [Some(side), far_cliff.then_some(far_side)],
        on,
        meets: if far_cliff { far } else { on },
    })))
}

/// [`EndHold::Nothing`] at an end with faces between two cliffs, one of them curved, neither of
/// whose surfaces holds the other's side edge, where no plane holds both side edges either.
///
/// Not where an edge between the end faces runs out on the round's side of both supports: there
/// the faces themselves cross the round's section and may close it.
/// That is read from the edge's direction at `v` alone: one that leaves along a support and
/// then curves under the round is not seen, so this says no surface was found, not that there
/// is none.
fn unheld(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<EndHold> {
    let (middle, _) = corner::end_faces(body, others, supports)?;
    let [a, b] = supports.map(|s| into_support(body, s, e, v));
    let (a, b) = (a?, b?);
    let across = middle
        .iter()
        .any(|&x| leaving(body, x, v).is_none_or(|d| d.dot(a) > ALONG && d.dot(b) > ALONG));
    (!across
        && matches!(
            side_lines(body, v, e, supports),
            SideLines::Off { both: true }
        ))
    .then_some(EndHold::Nothing)
}

/// The sides of a round's end with faces between its two end faces, in the order of the
/// supports.
struct Crowd {
    /// The end face across each support's side edge.
    ends: [FaceId; 2],
    /// Each support's own other edge at the vertex.
    sides: [EdgeId; 2],
    /// Whether each is a cliff on the round's side of the edge (it bends against the round's
    /// edge); else its support runs on past the vertex.
    cliffs: [bool; 2],
}

/// [`Crowd`] at an end of a round between planes, one of its end faces curved. `None` for any
/// other end, or where a side is neither: a support runs on where its side edge bends as the
/// round's edge does on the far side of it, or is a flat seam to another piece of its own plane
/// clear of the round.
fn crowded_sides(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    supports: [FaceId; 2],
    mine: Bend,
) -> Option<Crowd> {
    if others.len() < 4 || !corner::plane_round(body, e) {
        return None;
    }
    let (middle, ends) = corner::end_faces(body, others, supports)?;
    let curved = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
    };
    if !ends.into_iter().any(curved) {
        return None;
    }
    let up = leaving(body, e, v)?;
    let side = |s: FaceId| {
        others.iter().copied().find(|&y| {
            !middle.contains(&y)
                && body
                    .edge(y)
                    .is_some_and(|y| y.fins().any(|fin| fin.face == s))
        })
    };
    let sides = [side(supports[0])?, side(supports[1])?];
    // whether the side edge between support `s` and end face `f` is a cliff
    let cliff = |s: FaceId, f: FaceId, side: EdgeId| -> Option<bool> {
        let tau = leaving(body, side, v)?;
        // into the plane support from its side edge: toward the round's edge, or away from it
        // where the support's angle between the two is past a half turn
        let into = up - tau * up.dot(tau);
        let round = tau.dot(into_support(body, s, e, v)?);
        let into = if round < 0.0 { -into } else { into };
        let n = if curved(f) {
            tangent_outward(body, f, v, Some(side))?
        } else {
            outward(body, f)?
        };
        let across = into.dot(n);
        if across.abs() <= corner::PIN_TANGENCY_SIN {
            // a flat seam: the support runs on over it, clear of the round's side
            return (outward(body, s)?.dot(n) > 0.0 && round <= ALONG).then_some(false);
        }
        let cliff = match mine {
            Bend::Convex => across > 0.0,
            Bend::Concave => across < 0.0,
        };
        // a support that runs on has its side edge on the other side of the round's edge
        (if cliff {
            round.abs() > ALONG
        } else {
            round < -ALONG
        })
        .then_some(cliff)
    };
    let cliffs = [
        cliff(supports[0], ends[0], sides[0])?,
        cliff(supports[1], ends[1], sides[1])?,
    ];
    Some(Crowd {
        ends,
        sides,
        cliffs,
    })
}

/// How a round ends on one curved end face with faces standing between the two end faces
/// ([`EndHold::Crowded`]). The vertex stays, the edges between the end faces ending at it, and a
/// new edge runs from it to the end of the rail on the other support.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Held {
    /// The end face whose surface closes the round.
    pub(crate) face: FaceId,
    /// The side edges a rail ends on, each re-ended there.
    pub(crate) sides: [Option<EdgeId>; 2],
    /// The other support, whose rail the new edge runs to.
    pub(crate) on: FaceId,
    /// The face the new edge divides from `face`: the other end face, along the piece of the
    /// other side edge that `face`'s surface holds; or `on` itself, where that support runs on
    /// past the vertex.
    pub(crate) meets: FaceId,
}

impl Held {
    /// Whether the rails leave onto the faces the end was read by, `onto` in the order of
    /// `supports`: the first support's onto [`Held::face`], and the other's onto [`Held::meets`],
    /// across the side edge the surface holds. A rail that ran on past a short side edge onto the
    /// face beyond it does not: the held edge says nothing of that face. A support that runs on
    /// past the vertex is not left at the end, so its rail's leave, further on, is not asked.
    pub(crate) fn takes(&self, supports: [FaceId; 2], onto: [FaceId; 2]) -> bool {
        supports.contains(&self.on)
            && supports.iter().zip(onto).all(|(&s, f)| {
                if s == self.on {
                    self.meets == self.on || f == self.meets
                } else {
                    f == self.face
                }
            })
    }
}

/// The rail of `run` at its end `end`, the vertex `v`, on the support that runs on past the
/// vertex, where one curved end face closes the round ([`EndHold::Crowded`] with
/// [`Held::meets`] that support): the rail ends where it crosses the end face's surface, not at
/// its leave further on (row `PF6777`). The hold, and the rail's index.
///
/// Read by the plan, which passes over that one leave, and by the construction, which clips the
/// rail: `None` where a rail has no leave there or leaves onto a face the end was not read by.
pub(crate) fn running_rail(
    plan: &Plan,
    run: &crate::trace::Run,
    leaves: &[crate::leave::Leave],
    (v, end): (VertexId, usize),
) -> Option<(Held, usize)> {
    let Some(EndHold::Crowded(h)) = plan.corner(v).and_then(Corner::hold) else {
        return None;
    };
    if h.meets != h.on {
        return None;
    }
    let onto = |rail: usize| {
        leaves
            .iter()
            .find(|l| l.rail() == rail && l.end() == end)
            .map(crate::leave::Leave::onto)
    };
    let supports = corner::split_faces(plan, run, end);
    if !h.takes(supports, [onto(0)?, onto(1)?]) {
        return None;
    }
    Some((h, supports.iter().position(|&f| f == h.on)?))
}

/// An end [`past_short_side`] finds.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ShortSide {
    pub(crate) vertex: VertexId,
    /// The rail's leave past the side edge.
    pub(crate) overflow: crate::Overflow,
}

/// The first end of `plan` whose one curved end face holds the other's side edge ([`EndHold`])
/// and one of whose rails runs on past its own side edge onto a face beyond it, that side edge
/// being shorter than the round is wide (row `PF6974`). A concave round alone. The round ends
/// there on the holding face's surface, not on the faces the end's outline happens to be split
/// into: cut by each in turn, its crossings come out of order, one of them back over the rail.
///
/// Not where only the holding face's own rail runs past its side edge: the held edge is not short,
/// and the cut by the faces in turn ([`corner::end_chain`]) ends that rail on the face beyond;
/// where that cut is refused, the holding face's wing carried on past its wall does
/// ([`crate::carry_on`]).
///
/// Two end faces on one cylinder all over the body and beyond ([`one_wall`]) are one wall in two
/// pieces: neither side edge is held by another face's surface, and the end is not one of these.
///
/// Two plane end faces are read alike ([`plane_over_side`], row `PF7331`).
///
/// Decided from the plan, before anything is built; the crease trim makes the end
/// ([`crate::crease`]).
pub(crate) fn past_short_side(body: &Brep, plan: &Plan) -> Option<ShortSide> {
    plan.chains().iter().enumerate().find_map(|(chain, c)| {
        if c.bend() != Bend::Concave {
            return None;
        }
        let runs = c.trace()?.runs();
        runs.iter()
            .zip(c.leaves())
            .enumerate()
            .find_map(|(run, (r, leaves))| {
                (r.along(body).ok()?.ends(body).ok()?)
                    .into_iter()
                    .enumerate()
                    .find_map(|(end, v)| {
                        let corner = plan.corner(v)?;
                        let supports = corner::split_faces(plan, r, end);
                        let (holds, flat) = match corner.hold() {
                            Some(EndHold::Two(f)) => (Some(f), false),
                            Some(EndHold::Crowded(h)) if h.meets != h.on => (Some(h.face), false),
                            Some(EndHold::Crowded(_) | EndHold::Nothing) => return None,
                            None => match plane_over_side(body, corner, supports)? {
                                PlaneHold::One(f) => (Some(f), true),
                                PlaneHold::Either => (None, true),
                            },
                        };
                        let (_, ends) = corner::end_faces(body, corner.others(), supports)?;
                        if !flat && one_wall(body, ends, &reach_of(body)?) {
                            return None;
                        }
                        let past = |l: &&crate::leave::Leave| {
                            l.end() == end
                                && ends
                                    .get(l.rail())
                                    .is_some_and(|&f| f != l.onto() && Some(f) != holds)
                        };
                        let leave = *leaves.iter().find(past)?;
                        Some(ShortSide {
                            vertex: v,
                            overflow: crate::Overflow::Leaves { chain, run, leave },
                        })
                    })
            })
    })
}

/// Of two plane end faces, the one whose plane holds the other's side edge, where the other's does
/// not hold its own (row `PF7331`: a slanted wing beside a stepped one), however many faces the
/// vertex has between the two (row `PF7669`: undersides split through it): they are not beside the
/// round. With faces between, two in one plane all over the reach of the end ([`one_wall`]) hold each
/// other's: [`PlaneHold::Either`]. Which of the side edges is too short is the rails' to say
/// (`crease::held_plane_cap`), not the edges' lengths. With one edge between, `None` there (row
/// `PF7332` ends that round). `None` at any other end, and where two planes hold each other's side
/// edge within the tolerance and part farther out.
pub(crate) fn plane_over_side(
    body: &Brep,
    corner: &Corner,
    supports: [FaceId; 2],
) -> Option<PlaneHold> {
    if corner.kind() != CornerKind::End(EndKind::OnEndFace) {
        return None;
    }
    let tol = body.resolution().approx().mm();
    let (middle, ends) = corner::end_faces(body, corner.others(), supports)?;
    let side = |g: FaceId| {
        corner.others().iter().find_map(|&y| {
            let y = body.edge(y).filter(|_| !middle.contains(&y))?;
            y.fins().any(|fin| fin.face == g).then_some(y)
        })
    };
    // whether the plane of `f` holds the straight side edge of `g`
    let holds = |f: FaceId, g: FaceId| -> Option<bool> {
        let Surface::Plane(p) = body.face(f)?.surface() else {
            return None;
        };
        let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
        let side = side(g)?;
        Some(
            is_line(side, tol)
                && [side.start().point(), side.end().point()]
                    .into_iter()
                    .all(|p| (p - o).dot(n).abs() <= tol),
        )
    };
    match (holds(ends[0], ends[1])?, holds(ends[1], ends[0])?) {
        (true, false) => Some(PlaneHold::One(ends[0])),
        (false, true) => Some(PlaneHold::One(ends[1])),
        (true, true) if middle.len() > 1 => {
            one_wall(body, ends, &reach_of(body)?).then_some(PlaneHold::Either)
        }
        _ => None,
    }
}

/// Which of two plane end faces holds the other's side edge ([`plane_over_side`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PlaneHold {
    /// This one alone.
    One(FaceId),
    /// The two are one plane, and either ends the round.
    Either,
}

/// The corners of a box that holds the end of any round on `body` between its rails: both end on
/// the body, so what is between them is within its box run on by its size.
fn reach_of(body: &Brep) -> Option<[Point3; 8]> {
    let all = body.bounding_box()?;
    Some(all.expanded(all.size().length())?.corners())
}

/// Whether the two faces lie on one cylinder or one plane, within the body's tolerance, over both
/// faces and out to the points `beyond`, the farthest their surfaces are used ([`agree`]).
pub(crate) fn one_wall(body: &Brep, [f, g]: [FaceId; 2], beyond: &[Point3]) -> bool {
    let tol = body.resolution().approx().mm();
    let (Some(f), Some(g)) = (body.face(f), body.face(g)) else {
        return false;
    };
    let (Some(a), Some(b)) = (f.bounding_box(), g.bounding_box()) else {
        return false;
    };
    let over = a.corners().into_iter().chain(b.corners());
    agree(
        f.surface(),
        g.surface(),
        over.chain(beyond.iter().copied()),
        tol,
    )
}

/// Whether two cylinders, or two planes, are nowhere farther than `tol` apart within the hull of
/// the points `over`: how much farther a point is from the one than from the other is bounded by a
/// convex function of the point, so its largest value over the hull is at one of them. The
/// same whichever comes first and wherever on its surface either's frame stands. Two of any kind
/// that are written alike are one everywhere. `false` for any other pair, or no points.
pub(crate) fn agree(
    a: &Surface,
    b: &Surface,
    over: impl IntoIterator<Item = Point3>,
    tol: f64,
) -> bool {
    if a == b {
        return true;
    }
    let mut over = over.into_iter().peekable();
    if over.peek().is_none() {
        return false;
    }
    match (a, b) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            // from the axis to the point
            let across = |c: &scx_surface::Cylinder, p: Point3| {
                let (to, z) = (p - c.frame().origin(), Vec3::from(c.frame().z()));
                to - z * to.dot(z)
            };
            let wider = (a.radius().mm() - b.radius().mm()).abs();
            over.all(|p| wider + (across(a, p) - across(b, p)).length() <= tol)
        }
        (Surface::Plane(a), Surface::Plane(b)) => {
            let (n, m) = (Vec3::from(a.frame().z()), Vec3::from(b.frame().z()));
            let m = if n.dot(m) < 0.0 { -m } else { m };
            let (o, q) = (a.frame().origin(), b.frame().origin());
            over.all(|p| ((p - o).dot(n) - (p - q).dot(m)).abs() <= tol)
        }
        _ => false,
    }
}

/// The free cap of a plain end, at a vertex of three edges, whose section crosses a step's
/// wall (row `PF4356`): the end face `F` between the two side edges is a plane, one side edge
/// is a short line ending below the rail's foot on its support, at a vertex where a line edge
/// of the support runs on along it through the foot, between the support and a face `G`
/// coplanar with `F` (the end face beyond the step), and the round's section on `F`'s plane
/// crosses `F`'s wall at that vertex ([`step`]). The cap is on that plane, built into `G`, the
/// step face `F` cut back by the section beneath the wall, as at a crowded end's step ([`step`],
/// row `PF3985`); `None` for any other end.
///
/// That is the pin's step split (`split_smooth_end_at_step_face`, with `find_step_wall_crossing`
/// finding the wall) carried to a wall at the short side edge's far vertex: the pin finds the
/// wall at the vertex only, and builds this end by its crease trim instead (`trim_at_creases`,
/// row `PF4376`), the same body.
fn on_step(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    meter: &mut Meter<'_>,
) -> Result<Option<Cap>, Halt> {
    match step_cap(body, plan, (v, e), others) {
        Some(cap) if proved(body, e, &cap, meter)? => Ok(Some(cap)),
        _ => Ok(None),
    }
}

/// [`on_step`]'s cap, still to be proved.
fn step_cap(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
) -> Option<Cap> {
    let tol = body.resolution().approx().mm();
    let faces_of = |y: EdgeId| -> Option<[FaceId; 2]> {
        let f: Vec<FaceId> = body.edge(y)?.fins().map(|f| f.face).collect();
        f.try_into().ok()
    };
    let &[a, b] = others else {
        return None;
    };
    let supports = faces_of(e)?;
    let [fa, fb] = [faces_of(a)?, faces_of(b)?];
    let end = fa
        .into_iter()
        .find(|f| fb.contains(f) && !supports.contains(f))?;
    let Surface::Plane(p) = body.face(end)?.surface() else {
        return None;
    };
    let n = Vec3::from(p.frame().z());
    let origin = p.frame().origin();
    // topology first: a side edge that is a line whose far vertex has a line edge on along it,
    // of a face coplanar with the end face
    let coplanar = |g: FaceId| {
        g != end
            && corner::flush_with(body, g, n)
            && body.face(g).is_some_and(|f| match f.surface() {
                Surface::Plane(q) => (q.frame().origin() - origin).dot(n).abs() <= tol,
                _ => false,
            })
    };
    let runs_on = |y: EdgeId| {
        body.edge(y).is_some_and(|g| {
            let far = if g.start().id() == v {
                g.end()
            } else {
                g.start()
            };
            is_line(g, tol)
                && far
                    .edges()
                    .any(|h| h.id() != y && is_line(h, tol) && h.fins().any(|f| coplanar(f.face)))
        })
    };
    // At a concave ledge a wall edge can end at the vertex, pointing
    // away from the rail. The other spoke splits its edge and the
    // missing span extends the wall on its own plane.
    let extended = !others.iter().any(|&y| runs_on(y));
    // Only extend the free end of a straight landing rail. At
    // the opposite end the selected upright must turn the bend
    // from concave to convex. A tangent chain continuing up a
    // rounded step keeps its existing end treatment (PF4890).
    let meets_upright = || {
        let Some(rail) = body.edge(e) else {
            return false;
        };
        let other = if rail.start().id() == v {
            rail.end()
        } else {
            rail.start()
        };
        plan.corner(other.id()).is_some_and(|c| {
            matches!(
                c.kind(),
                CornerKind::Mixed | CornerKind::Meet { bend: None }
            ) && c.blended().iter().any(|&edge| {
                corner::plane_round(body, edge) && plan_bend(plan, edge) == Some(Bend::Convex)
            })
        })
    };
    if extended
        && (plan_bend(plan, e) != Some(Bend::Concave)
            || !meets_upright()
            || !corner::plane_round(body, e)
            || !others
                .iter()
                .all(|&id| body.edge(id).is_some_and(|g| is_line(g, tol))))
    {
        return None;
    }
    let along = -leaving(body, e, v)?;
    let out = if n.dot(along) < 0.0 { -n } else { n };
    // a straight edge's step alone: a curved one's rails are not read against the step's wall
    if !body.edge(e).is_some_and(|g| is_line(g, tol)) {
        return None;
    }
    let mut cap = corner::cap_by(
        body,
        plan,
        v,
        e,
        if extended {
            corner::Next::Landing
        } else {
            corner::Next::Chained
        },
        corner::CapOn::End(EndPlane { face: end, out }),
    )?;
    if extended {
        let span = cap.spokes.iter().any(|s| s.kind == SpokeKind::Lean);
        let split = cap.spokes.iter().any(|s| s.kind == SpokeKind::Split);
        return (span && split).then_some(cap);
    }
    let mut chained = cap.spokes.iter().filter_map(|s| match s.kind {
        SpokeKind::Chain { on, .. } => Some((s.face, on)),
        _ => None,
    });
    let (Some((face, on)), None) = (chained.next(), chained.next()) else {
        return None;
    };
    let into = body.edge(on)?.fins().map(|f| f.face).find(|&f| f != face)?;
    if !coplanar(into) || !cap.spokes.iter().any(|s| s.kind == SpokeKind::Split) {
        return None;
    }
    cap.on = Some(into);
    Some(cap)
}

/// The end face of a plain end at a vertex of three edges, the round's `e` and the two side
/// edges `others`: the face both side edges bound other than the round's supports, with the
/// supports. `None` for any other end.
fn plain_end(body: &Brep, e: EdgeId, others: &[EdgeId]) -> Option<(FaceId, [FaceId; 2])> {
    let faces_of = |y: EdgeId| -> Option<[FaceId; 2]> {
        let f: Vec<FaceId> = body.edge(y)?.fins().map(|f| f.face).collect();
        f.try_into().ok()
    };
    let &[a, b] = others else {
        return None;
    };
    let supports = faces_of(e)?;
    let [fa, fb] = [faces_of(a)?, faces_of(b)?];
    let end = fa
        .into_iter()
        .find(|f| fb.contains(f) && !supports.contains(f))?;
    Some((end, supports))
}

/// The largest sine between two faces' normals where one may touch the other ([`gap_at`]).
pub(crate) const TOUCH: f64 = 5e-3;

/// How much of the resolution may lie between two faces that touch, by the gap as [`gap_at`] estimates it.
/// It cuts off that estimate, the mean of two places a resolution to either side, which holds a term of the
/// nose's own bend: a small nose set off by just this much may be refused. From about 4e-6 on
/// at the default resolution the check doesn't settle whether a round and the nose cross.
const NEAR: f64 = 0.2;

/// The cap at the tip of a gap that closes to nothing ([`gap_cap`]) where the blend of `e` ends
/// alone at `v` on the one end face of a plain end, for the ends that aren't [`free_cap`]'s: one a
/// rail runs out at ([`corner::missed_side_cap`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn in_gap(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cap>, Halt> {
    let Some(c) = plan.corner(v).filter(|c| c.blended() == [e]) else {
        return Ok(None);
    };
    match plain_end(body, e, c.others()) {
        Some(at) => gap_cap(body, plan, (v, e), at, &mut Meter { budget, stop }),
        None => Ok(None),
    }
}

/// Whether the end face `end` and the support across the side edge `side` close a gap to nothing at
/// the end `v` of `e`: they touch there, one facing the other, and air lies between them. Where `e` is
/// concave, the wedge between them is the body's own instead, and each faces away from the other: the
/// same reads with their signs turned over (row `PF12089`).
///
/// They touch where at most [`NEAR`] of the resolution lies between them at the vertex, and as little
/// where they come nearest: a nose set that far off its wall, or into it, leaves no slot and no wall
/// of its own (solidcore ends the blend flat there too, up to 1e-6). A round's side runs out along the
/// wall, so that beside a nose set into the wall it crosses the nose at a graze, some way short of the
/// vertex: there the nose may stand in the wall by no more than the two draw apart over half the
/// resolution, as they bend, and any farther in the end is read as before.
///
/// The gap is read as a parabola along `e` about the vertex, from its width and its slope a
/// resolution to either side, and it must open both ways from where it is narrowest: two walls that
/// lean to each other do not. These reads are samples and choose the end alone: the cap is still
/// proved. A nose set farther in crosses its wall, and one farther off leaves a slot, and both end as
/// before. Air lies between the two where `side` is a concave edge, read to second order
/// ([`crate::chain::sides`]); it is convex where the material closes to nothing instead (a knife edge),
/// as it does beside a concave `e`. `false` where any of this does not read.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn gap_at(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    (end, side): (FaceId, EdgeId),
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let (Some(edge), Some(vertex), Some(out)) = (body.edge(e), body.vertex(v), leaving(body, e, v))
    else {
        return Ok(false);
    };
    let Some(support) = body
        .edge(side)
        .and_then(|x| x.fins().map(|x| x.face).find(|&f| f != end))
    else {
        return Ok(false);
    };
    // beside a convex edge the gap is outside the body, both faces' normals into it; beside a concave
    // one it is a wedge of the body's own, and both point away from it
    let (side_of_gap, tip) = match corner::bend_of(plan, e) {
        Some(Bend::Convex) => (1.0, Bend::Concave),
        Some(Bend::Concave) => (-1.0, Bend::Convex),
        None => return Ok(false),
    };
    let zone = body.resolution().zone().mm();
    // the gap's slope along `e` and its width, a resolution to either side of the vertex
    let (mut slopes, mut gaps) = ([0.0; 2], [0.0; 2]);
    for ((slope, gap), by) in slopes.iter_mut().zip(&mut gaps).zip([-zone, zone]) {
        let q = vertex.point() + out * by;
        let (Some((n, a)), Some((m, b))) = (
            outward_near(body, end, q, meter)?,
            outward_near(body, support, q, meter)?,
        ) else {
            return Ok(false);
        };
        if n.dot(m) >= 0.0 || n.cross(m).length() > TOUCH {
            return Ok(false);
        }
        *slope = side_of_gap * (n + m).dot(out);
        *gap = side_of_gap * (b - a).dot(n);
    }
    let bend = (slopes[1] - slopes[0]) / (2.0 * zone);
    if !(bend > 0.0) {
        return Ok(false);
    }
    let (slope, here) = (0.5 * (slopes[0] + slopes[1]), 0.5 * (gaps[0] + gaps[1]));
    let nearest = here - slope * slope / (2.0 * bend);
    let near = NEAR * zone;
    let into = if plan.chamfered(e) {
        near
    } else {
        0.125 * bend * zone * zone
    };
    if !(here.abs() <= near && nearest <= near && nearest >= -into) {
        return Ok(false);
    }
    let size = (edge.end().point() - edge.start().point()).length();
    match crate::plan::character(body, side, size, meter.budget, meter.stop) {
        Ok(c) => Ok(c == crate::plan::Character::Sharp(tip)),
        Err(PlanError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(PlanError::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(false),
    }
}

/// The outward normal of face `f` at the foot of `q` on its surface, and that foot; `None` where it
/// does not read.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn outward_near(
    body: &Brep,
    f: FaceId,
    q: Point3,
    meter: &mut Meter<'_>,
) -> Result<Option<(Vec3, Point3)>, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let s = face.surface();
    let foot = match s.invert(q, None, None, meter.budget, meter.stop) {
        Ok(found) => found.into_foot(),
        Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    let solid_front = face.shell(FaceSide::Front).region().is_solid();
    Ok(s.normal(foot.at, [Approach::Above; 2]).map(|n| {
        let n = n.as_vec();
        (if solid_front { -n } else { n }, s.point(foot.at))
    }))
}

/// The cap of the blend of `e` at its plain end `v` in the tip of a gap that closes to
/// nothing: the curved end face `end` touches a support there ([`gap_at`]; a round nose that
/// touches the wall the edge runs along, scx issue 2833). The end face leaves the vertex along the
/// edge, so its surface doesn't cross the blend beside the vertex and can't cut it. The material
/// runs on past the vertex, and the cap square to the edge is its boundary. In a pocket of the same
/// outline the gap is a wedge of the body's own, and the fill of the edge between the pocket's floor
/// and its wall ends on the same section (row `PF12089`). `None` where the end is
/// no such tip or the cap is not proved ([`proved_by`], the module's docs): the cut by the end face,
/// as before.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn gap_cap(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    (end, supports): (FaceId, [FaceId; 2]),
    meter: &mut Meter<'_>,
) -> Result<Option<Cap>, Halt> {
    let curved = body
        .face(end)
        .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)));
    if !curved {
        return Ok(None);
    }
    let sides: Vec<EdgeId> = body.vertex(v).map_or_else(Vec::new, |x| {
        x.edges()
            .filter(|x| {
                let on = |f: FaceId| x.fins().any(|g| g.face == f);
                on(end) && supports.iter().any(|&s| on(s))
            })
            .map(scx_brep::Edge::id)
            .collect()
    });
    let mut gap = false;
    for side in sides {
        gap |= gap_at(body, plan, (v, e), (end, side), meter)?;
    }
    if !gap {
        return Ok(None);
    }
    let cap = corner::cap_by(body, plan, v, e, corner::Next::One, corner::CapOn::Gap);
    Ok(match cap.filter(|cap| sections_straight(body, cap)) {
        Some(cap) if proved_by(body, e, &cap, true, meter)? => Some(cap),
        _ => None,
    })
}

/// [`plain_end`], or that end with one support split along an edge that ends at the vertex, the
/// face past it (its continuation) carrying the support on smoothly there and meeting the end
/// face in its place (row `PF7373`): a block's end and a log's end disc in one plane, left two
/// faces. The end face, and for each support the face that meets it at the vertex: the support
/// itself, or its continuation. `None` for any other end.
///
/// The round ends as if the two were one face, for the edge between them only divides it: the
/// cap's spoke runs across the support itself, and [`proved`] asks the continuation like any
/// face. An end face whose wall is the split one is no such end: the ledge's line would lie on
/// the continuation, where the round's rail does not run.
pub(crate) fn ledge_sides(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, [Side; 2])>, SurfaceError> {
    if let Some((end, supports)) = plain_end(body, e, others) {
        return Ok(Some((end, supports.map(|s| Side { support: s, on: s }))));
    }
    let faces_of = |y: EdgeId| -> Option<[FaceId; 2]> {
        let f: Vec<FaceId> = body.edge(y)?.fins().map(|f| f.face).collect();
        f.try_into().ok()
    };
    let Some([a, b]) = faces_of(e) else {
        return Ok(None);
    };
    if others.len() > 3 {
        return crowded_ledge_sides(body, v, others, [a, b], budget, stop);
    }
    if others.len() != 3 {
        return Ok(None);
    }
    for (split, whole) in [(a, b), (b, a)] {
        // the split's edge, the continuation past it, and its other edge at the vertex
        for &y in others {
            let Some(next) = faces_of(y).and_then(|f| match f {
                [a, b] if a == split => Some(b),
                [a, b] if b == split => Some(a),
                _ => None,
            }) else {
                continue;
            };
            let rest: Vec<EdgeId> = others.iter().copied().filter(|&x| x != y).collect();
            let Some(end) = end_between(body, &rest, [next, whole]) else {
                continue;
            };
            let (Some(a), Some(b)) = (
                tangent_outward_by(body, split, v, Some(y), budget, stop)?,
                tangent_outward_by(body, next, v, Some(y), budget, stop)?,
            ) else {
                continue;
            };
            if a.dot(b) > 0.0 && a.cross(b).length() <= corner::PIN_TANGENCY_SIN {
                let side = |support, on| Side { support, on };
                return Ok(Some((end, [side(split, next), side(whole, whole)])));
            }
        }
    }
    Ok(None)
}

/// The faces round a vertex from one support to the other ([`fan`]).
#[derive(Debug, PartialEq, Eq)]
struct Fan {
    /// The faces between the two supports, in order.
    faces: Vec<FaceId>,
    /// The first support's edge at the vertex, and the second's.
    creases: [EdgeId; 2],
}

/// The edges at a vertex that bound one face, by their place in the list ([`fan`]).
#[derive(Debug, Clone, Copy, Default)]
struct Links {
    /// The edge with both fins on the face.
    seam: Option<usize>,
    /// Those between the face and another.
    sides: [Option<usize>; 2],
}

/// The faces round the vertex from `from` to `to`, each beside the last along one of `others`, as
/// [`corner::faces_round`] orders them and with its answer: every edge taken once but a collapsed
/// one, a face with a seam through the vertex met once each side of it. The edges are indexed by
/// their faces and that adjacency walked in a single pass; each edge and each step is a unit of work.
fn fan(
    body: &Brep,
    others: &[EdgeId],
    [from, to]: [FaceId; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<Fan>, Halt> {
    let mut links: BTreeMap<FaceId, Links> = BTreeMap::new();
    let mut left = 0_usize;
    let mut ends: Vec<[FaceId; 2]> = Vec::with_capacity(others.len());
    for (i, &y) in others.iter().enumerate() {
        meter.unit()?;
        let Some(g) = body.edge(y) else {
            return Ok(None);
        };
        let mut fins = g.fins().map(|f| f.face);
        let (p, q, more) = (fins.next(), fins.next(), fins.next());
        if matches!(g.shape(), EdgeShape::Collapsed) {
            // a point of its one face: in the list's order, on no walk
            let Some(p) = p else { return Ok(None) };
            ends.push([p, p]);
            continue;
        }
        let (Some(p), Some(q), None) = (p, q, more) else {
            return Ok(None);
        };
        ends.push([p, q]);
        left += 1;
        if p == q {
            if links.entry(p).or_default().seam.replace(i).is_some() {
                return Ok(None);
            }
            continue;
        }
        for f in [p, q] {
            let at = links.entry(f).or_default();
            let Some(free) = at.sides.iter_mut().find(|x| x.is_none()) else {
                return Ok(None);
            };
            *free = Some(i);
        }
    }
    let mut faces = Vec::with_capacity(left);
    let mut creases: Option<[EdgeId; 2]> = None;
    let (mut face, mut came) = (from, None);
    // each step takes an edge not taken before: a face has two at the most, the one it is come to
    // by and the one it is left by
    loop {
        meter.unit()?;
        let Some(at) = links.get(&face) else {
            return Ok(None);
        };
        if at.seam.is_some() {
            if face == from {
                return Ok(None);
            }
            left -= 1;
            faces.push(face);
        }
        let mut on = at.sides.into_iter().flatten().filter(|&i| Some(i) != came);
        let (Some(i), None) = (on.next(), on.next()) else {
            return Ok(None);
        };
        let (Some(&y), Some(&[p, q])) = (others.get(i), ends.get(i)) else {
            return Ok(None);
        };
        left -= 1;
        creases = Some([creases.map_or(y, |[first, _]| first), y]);
        face = if p == face { q } else { p };
        came = Some(i);
        if face == to {
            break;
        }
        faces.push(face);
    }
    Ok(creases
        .filter(|_| left == 0 && !faces.is_empty())
        .map(|creases| Fan { faces, creases }))
}

/// [`ledge_sides`] with more faces between the support's continuation and the end face (row
/// `PF9632`: an upright on a disc's rim, the disc's wall and its flat side below it): the end face is
/// still the one across the whole support's side edge, and it meets the last of those faces.
///
/// The fan is read from both its ends, whichever support the edge's fins name first: the split
/// support is the one the fan goes smoothly on from, and the end face the one across the other. A fan
/// that goes smoothly on from both has no such end: whichever of the two were the wall, its end face
/// would go smoothly on from it, where a ledge's meets its wall sharply ([`class_along`]).
fn crowded_ledge_sides(
    body: &Brep,
    v: VertexId,
    others: &[EdgeId],
    [a, b]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, [Side; 2])>, SurfaceError> {
    let Some(Fan { faces, creases }) = fan(body, others, [a, b], &mut Meter { budget, stop })?
    else {
        return Ok(None);
    };
    let (&[first, second, ..], &[.., before, last]) = (faces.as_slice(), faces.as_slice()) else {
        return Ok(None);
    };
    let mut smooth = |support: FaceId, crease: EdgeId, next: FaceId| {
        let (Some(m), Some(n)) = (
            tangent_outward_by(body, support, v, Some(crease), budget, stop)?,
            tangent_outward_by(body, next, v, Some(crease), budget, stop)?,
        ) else {
            return Ok::<_, SurfaceError>(false);
        };
        Ok(m.dot(n) > 0.0 && m.cross(n).length() <= corner::PIN_TANGENCY_SIN)
    };
    let side = |support, on| Side { support, on };
    let [on_a, on_b] = creases;
    Ok(match (smooth(a, on_a, first)?, smooth(b, on_b, last)?) {
        (true, false) => Some((last, [side(a, before), side(b, b)])),
        (false, true) => Some((first, [side(b, second), side(a, a)])),
        _ => None,
    })
}

/// Whether the end face of a ledge past a split support ([`ledge_sides`]) falls behind the wall, the
/// support that is whole: its edge on the split one's continuation leaves the vertex to the wall's
/// open side, so none of the face is under the blend ([`tangent_class`] asks the same). It meets the
/// wall and the continuation sharply: one that goes on smoothly from either (a raised cone over the
/// cone that carries the support on, the lab's `tapered_stadium`) is no end of the rail.
pub(crate) fn falls_behind(
    body: &Brep,
    v: VertexId,
    others: &[EdgeId],
    (end, sides): (FaceId, [Side; 2]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let whole = |s: &Side| s.on == s.support;
    let (Some(wall), Some(split)) = (
        sides.iter().find(|s| whole(s)),
        sides.iter().find(|s| !whole(s)),
    ) else {
        return Ok(false);
    };
    let trace = others.iter().copied().find(|&y| {
        body.edge(y).is_some_and(|g| {
            g.fins().any(|f| f.face == split.on) && g.fins().any(|f| f.face == end)
        })
    });
    let Some(out) = trace.and_then(|y| leaving(body, y, v)) else {
        return Ok(false);
    };
    let Some(open) = tangent_outward_by(body, wall.on, v, None, budget, stop)? else {
        return Ok(false);
    };
    if out.dot(open) <= ALONG {
        return Ok(false);
    }
    let (Some(n), Some(next)) = (
        tangent_outward_by(body, end, v, None, budget, stop)?,
        tangent_outward_by(body, split.on, v, None, budget, stop)?,
    ) else {
        return Ok(false);
    };
    let sharp = |m: Vec3| n.cross(m).length() > corner::PIN_TANGENCY_SIN;
    Ok(sharp(open) && sharp(next))
}

/// One side of a ledge's end ([`ledge_sides`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Side {
    /// The round's support.
    pub(crate) support: FaceId,
    /// The face that meets the end face at the vertex: the support, or the face that carries it on.
    pub(crate) on: FaceId,
}

/// The face, none of `on`, that the two edges `others` both bound, each beside another of `on`.
fn end_between(body: &Brep, others: &[EdgeId], on: [FaceId; 2]) -> Option<FaceId> {
    let &[a, b] = others else {
        return None;
    };
    let past = |y: EdgeId, s: FaceId| {
        let f: Vec<FaceId> = body.edge(y)?.fins().map(|f| f.face).collect();
        match *f.as_slice() {
            [p, q] if p == s && !on.contains(&q) => Some(q),
            [p, q] if q == s && !on.contains(&p) => Some(p),
            _ => None,
        }
    };
    [[a, b], [b, a]]
        .into_iter()
        .find_map(|[x, y]| past(x, on[0]).filter(|&f| past(y, on[1]) == Some(f)))
}

/// The ledge where a plain end's curved end face `F` meets a support sharply along a line, or
/// (row `PF7662`) a curve that stays in one plane, and is tangent to one plane `P` all along it, lying on `P`'s far side from the round: the free
/// cap on `P`, its spoke on that support the side edge's piece to the foot, the other a new
/// line across its support. `P` is `F`'s own tangent plane at any tilt to the edge: square to
/// it on a full half-round nose (row `PF6133`, t2 1220zzLT), leaning on a drafted or fitted
/// one (row `PF6136`, t2 1220zzLY). A convex round only.
///
/// **Why the end is `P` and not `F` run on.** `F`'s tangent plane is `P` along the whole side
/// edge, and `F` lies on
/// the closed side of `P` away from the round: `F` meets `P` in that line only, on the cap's
/// side between the vertex and the foot. Every face is then proved clear of the cap's open
/// triangle ([`proved`]), as for any free cap: the body's material is the same on both sides
/// of the open section there, so the section is the boundary between what the round takes and
/// what it leaves, and nothing of the body lies beneath it that `F` run on could end the round
/// on. `F` run on past its side edge into the round's footprint (what both kernels built
/// before, the cylinder "out of nowhere") cuts away stock below the selected edge that no face
/// of the body bounds, changes by a jump as the last strip of a flat face beside `F` goes
/// (a lip rounded by `h/2 - ε` keeps a strip of its top on `P`, and its end there is this
/// ledge, the cut by that strip's plane), and limits the round to `F`'s radius. The cap square to
/// the edge stands in for `P` where its feet are within the approximation tolerance of `P`;
/// else the cap is on `P` itself
/// ([`corner::CapOn::Tangent`], row `PF6378`): a straight edge's, or a curved one's where a support is
/// split at the vertex ([`may_lean`]). A cylinder
/// that touches `P` at one point only, or along a line that is not this side edge, is no such
/// end: the cut by `F` holds there. Nor is a concave edge's: its fill runs on past `P` up to
/// `F` (row `PF7308`). The same reading for a nose of one face or of two.
///
/// The cap is the one proved when the plan was made ([`ledges`]); nothing is proved here.
///
/// Read the same at an end the plan finds a rail runs out at ([`crate::EndKind::RunsOut`]):
/// that is a fact of the trace past the vertex, and the ledge ends the round at the vertex
/// ([`corner::runout_cap`]), so the end is one law whatever the round's size.
///
/// # Errors
///
/// The end face, where the end is of this class (`F` tangent to `P` along the side edge, past
/// `P`) but the cap is not built or not proved clear: refused, never the cut by
/// `F` instead.
pub(crate) fn on_tangent_plane(plan: &Plan, v: VertexId, e: EdgeId) -> Result<Option<Cap>, FaceId> {
    let Some(c) = plan.corner(v) else {
        return Ok(None);
    };
    if c.blended() != [e] {
        return Ok(None);
    }
    match plan.ledge(v, e) {
        Ledge::Open(end) => Err(end),
        Ledge::On(end, ..) => plan.ledge_cap(v, e).cloned().map(Some).ok_or(end),
        Ledge::Turns | Ledge::Follows | Ledge::Not => Ok(None),
    }
}

/// The cap of a ledge's end as [`ledge_cap`] draws it, with its spokes' curves and the region they
/// bound, each read once for the class ([`class_along`]) and the proof ([`Drawn::closes`]).
struct Drawn {
    cap: Cap,
    /// [`bows`].
    bows: Option<[Option<Bow>; 2]>,
    /// The cap's region where a spoke is curved ([`Footprint::of`]).
    region: Option<Footprint>,
}

impl Drawn {
    fn of(
        body: &Brep,
        cap: Cap,
        bows: Option<[Option<Bow>; 2]>,
        meter: &mut Meter<'_>,
    ) -> Result<Self, Halt> {
        let region = match &bows {
            Some(b) if b.iter().any(Option::is_some) => Footprint::of(body, &cap, b, meter)?,
            _ => None,
        };
        Ok(Self { cap, bows, region })
    }

    /// Whether the cap closes the round of `e` at `v`: a spoke lies along `junction`, and the cap is
    /// proved clear of the body's faces ([`proved`]). Where `walk`, a cap that leans off a curved
    /// edge's section also has each rail proved to come to its plane first at the cap's foot
    /// ([`walked_to`]: such a rail may meet the plane twice).
    fn closes(
        &self,
        body: &Brep,
        plan: &Plan,
        (v, e): (VertexId, EdgeId),
        (junction, walk): (EdgeId, bool),
        meter: &mut Meter<'_>,
    ) -> Result<bool, Halt> {
        let cap = &self.cap;
        let along = cap
            .spokes
            .iter()
            .any(|s| s.next == junction && matches!(s.kind, SpokeKind::Split | SpokeKind::Whole));
        let Some(bows) = self.bows.as_ref().filter(|_| along) else {
            return Ok(false);
        };
        let region = self.region.as_ref();
        if !proved_over(body, e, cap, cap.on.is_some(), (bows, region), meter)? {
            return Ok(false);
        }
        let tol = body.resolution().approx().mm();
        if !walk || !cap.tilted || body.edge(e).is_some_and(|g| is_line(g, tol)) {
            return Ok(true);
        }
        walked_to(body, plan, (v, e), cap, meter)
    }
}

/// Whether a support is split at the crowded end of `e` at `v`, or its edge is a line: the ends whose
/// ledge's plane may lean off the plane square to the edge ([`ledge_cap`]). A plain end of a curved
/// edge has no such cap yet ([`Ledge::Turns`]).
fn may_lean(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    let tol = body.resolution().approx().mm();
    body.edge(e).is_some_and(|g| is_line(g, tol))
        || plan.corner(v).is_some_and(|c| c.others().len() > 2)
}

/// The cap of the round of `e` at `v` on the ledge's plane, `n` its unit normal out past the
/// vertex: the cap square to the edge where that plane stays within the approximation
/// tolerance of it over the cap, else the cap on the plane itself, where one may lean ([`may_lean`]).
fn ledge_cap(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    n: Vec3,
    meter: &mut Meter<'_>,
) -> Result<Option<Drawn>, Halt> {
    let tol = body.resolution().approx().mm();
    if let Some(cap) = corner::cap(body, plan, v, e)
        && let Some(bows) = bows(body, &cap, meter)?
    {
        meter.scan(points_of(&bows))?;
        if within(n, &cap, &bows, tol) {
            return Drawn::of(body, cap, Some(bows), meter).map(Some);
        }
    }
    if !may_lean(body, plan, v, e) {
        return Ok(None);
    }
    let on = corner::CapOn::Tangent(n);
    let Some(cap) = corner::cap_by(body, plan, v, e, corner::Next::One, on) else {
        return Ok(None);
    };
    let bows = bows(body, &cap, meter)?;
    Drawn::of(body, cap, bows, meter).map(Some)
}

/// How many points the curves of a cap's spokes are read by.
fn points_of(bows: &[Option<Bow>; 2]) -> usize {
    bows.iter().flatten().map(|b| b.points.len()).sum()
}

/// Whether the plane of unit normal `n` through `cap`'s vertex stays within `tol` of `cap` all over
/// it. The vertex, the feet and the points of its spokes' curves (`bows`) hold the cap in their
/// hull but for the curves' stray from their chords (the section's arc bends toward the vertex), and
/// a height over a plane is greatest at a point of the hull. The feet alone do not: a curved spoke
/// may stand highest between its ends.
fn within(n: Vec3, cap: &Cap, bows: &[Option<Bow>; 2], tol: f64) -> bool {
    let sag = Ivl::from(bows.iter().flatten().map(|b| b.sag).fold(0.0, f64::max));
    cap.spokes
        .iter()
        .map(|s| s.foot)
        .chain(bows.iter().flatten().flat_map(|b| b.points.iter().copied()))
        .all(|q| (Ivl::from(reach_along(n, q, cap.point).mag()) + sag).hi <= tol)
}

/// Whether the round of `e` ends at `v` on a curved face carried on ([`Ledge::Follows`],
/// [`Ledge::Turns`]) where a support is split at the vertex (row `PF7373`). A flat end through the
/// vertex, which such a crowded end is else closed by, is then neither what was picked nor the tangent
/// plane: the end is cut by the face, or refused.
pub(crate) fn follows_past_split(plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    match plan.ledge(v, e) {
        Ledge::Follows => true,
        Ledge::Turns => plan.corner(v).is_some_and(|c| c.others().len() > 2),
        _ => false,
    }
}

/// The end face of the ledge the round of `e` ends on at `v`, as [`on_tangent_plane`] takes it.
pub(crate) fn ledge_end(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<FaceId> {
    if let Ledge::On(end, ..) | Ledge::Open(end) = plan.ledge(v, e) {
        return Some(end);
    }
    let c = plan.corner(v)?;
    plain_end(body, e, c.others()).map(|(end, _)| end)
}

/// Whether the blend of `e` ends flat on a level end face (row `PF6133`) and on any other carried on:
/// a round under [`crate::SurfaceExtension::FollowUnlessLevel`], and a chamfer under every choice,
/// which is a round's (Brett D120).
fn carries_on(plan: &Plan, e: EdgeId, v: VertexId) -> bool {
    plan.chamfered(e) || plan.extension(e, v) == Some(crate::SurfaceExtension::FollowUnlessLevel)
}

/// Whether a round of `plan` asked to follow ends on `f`, carried on, at a plain end:
/// not one whose level ledge ends the round (row `PF9502`).
pub(crate) fn followed(body: &Brep, plan: &Plan, f: FaceId) -> bool {
    plan.corners().iter().any(|c| {
        matches!(c.blended(), &[e] if plan.follows(e, c.vertex())
            && !matches!(plan.ledge(c.vertex(), e), Ledge::On(..))
            && ledge_end(body, plan, c.vertex(), e) == Some(f))
    })
}

/// Whether `f` is [`followed`] and a NURBS face: its surface stops with its net, so there may be
/// nothing to follow.
pub(crate) fn followed_net(body: &Brep, plan: &Plan, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
        && followed(body, plan, f)
}

/// The ledge's plane where the round of `e` ends at `v` on it ([`on_tangent_plane`]): the end
/// face's tangent plane along the junction, given as the vertex and the plane's unit normal
/// into the round. It leans off the plane square to the edge by the end face's tilt: a caller that
/// cuts square instead bounds the difference over its section ([`within`]).
pub(crate) fn ledge_plane(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Option<(Point3, Vec3)> {
    let c = plan.corner(v)?;
    if c.blended() != [e] {
        return None;
    }
    let Ledge::On(_, _, n) = plan.ledge(v, e) else {
        return None;
    };
    Some((body.vertex(v)?.point(), -n))
}

/// A plain end's class for the ledge ([`on_tangent_plane`]), read once per end when the plan is
/// made ([`ledges`]) under the plan's budget and stop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Ledge {
    /// The end face `F` is tangent along this side edge, over the cap's reach, to one plane `P`
    /// and lies past it from the round there: the
    /// round ends on `P`, given by its unit normal out past the vertex. `F` first, then the edge.
    On(FaceId, EdgeId, Vec3),
    /// No such end: the round ends as any other plain end.
    Not,
    /// The end is of the class, but `F`'s slope at the wall changes along it (a cone under a flat
    /// wall): no one plane goes straight on from `F`. The round ends on `F` carried on, as under
    /// [`crate::SurfaceExtension::Follow`], and the result says so ([`crate::end_notes`]); the ruled
    /// extension is not built yet. So too a round along a curved edge (a drum's rim beside a boss)
    /// where `P` leans off the plane square to it, but at a vertex where a support is split and a cap
    /// on `P` is proved to close the end ([`may_lean`], [`Drawn::closes`]).
    Turns,
    /// The end is of the class at a vertex where a support is split ([`ledge_sides`]), and `F` is
    /// carried on there ([`carries_on`], [`follows_past_split`]).
    Follows,
    /// The end's topology is of the class, but the reads of `F` neither prove nor rule out
    /// its geometry (an inversion not found, a cone not proved within the pieces' limit, or no
    /// box for the face's reach): refused by the end face, never taken as either law.
    Open(FaceId),
}

impl Ledge {
    /// The class of an end with two side edges, of these classes, in either order: a ledge proved
    /// along one of them is the end's whatever the other's read; else one left open refuses it.
    const fn or(self, other: Self) -> Self {
        match (self, other) {
            (Self::On(..), _) | (Self::Open(_), Self::Turns | Self::Follows | Self::Not) => self,
            (_, Self::On(..) | Self::Open(_)) | (Self::Not, _) => other,
            _ => self,
        }
    }
}

/// A plain end of a plan with its ledge class ([`ledges`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct LedgeEnd {
    pub(crate) vertex: VertexId,
    pub(crate) edge: EdgeId,
    pub(crate) class: Ledge,
    /// Under [`Ledge::On`], the cap proved to close the end; `None` where none is.
    pub(crate) cap: Option<Box<Cap>>,
}

/// The ledge class of the plain end of `e` at each vertex of `plan` where one round ends
/// alone ([`tangent_class`]), each read once, with the cap that closes it on its ledge: proved here,
/// under the plan's budget and stop, and taken from the plan by every later reader
/// ([`on_tangent_plane`]).
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub(crate) fn ledges(
    body: &Brep,
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<LedgeEnd>, SurfaceError> {
    let mut out = Vec::new();
    for c in plan.corners() {
        let &[e] = c.blended() else {
            continue;
        };
        // the caller's pick (row PF6136, Brett D120): the face itself carried on, whatever its slope
        let follows = plan.follows(e, c.vertex());
        if follows && !carries_on(plan, e, c.vertex()) && c.others().len() <= 2 {
            continue;
        }
        let at = (c.vertex(), e);
        let (mut class, cap) = tangent_class(body, plan, at, c.others(), budget, stop)?;
        // with faces between a support's continuation and the end face (row PF9632), an end is this
        // one's only where its cap closes it: any other keeps the ends it has
        if c.others().len() > 3 && (cap.is_none() || follows || plan.chamfered(e)) {
            class = Ledge::Not;
        }
        // (row PF9502) one that ends flat where the face is level has read that class already
        if follows && !carries_on(plan, e, c.vertex()) && class != Ledge::Not {
            class = Ledge::Follows;
        }
        if class != Ledge::Not {
            out.push(LedgeEnd {
                vertex: c.vertex(),
                edge: e,
                class,
                cap: cap.filter(|_| matches!(class, Ledge::On(..))),
            });
        }
    }
    Ok(out)
}

/// The side edge along which a plain end's end face `F` is tangent to one plane `P`, curving away past `P` from the round ([`on_tangent_plane`]'s class).
///
/// Read from `F`'s surface as it is stored, whatever its kind (row `PF6272`), so a cylinder and
/// its exact NURBS image answer alike; no surface is recognized as another kind. The topology
/// first: `e` convex, the side edge `L` a line of `F`, or a curve of it that stays in `P`
/// ([`stays_on`], row `PF7662`), on a support `F` meets sharply at `v`, and
/// `F`'s trace on the other support leaving on the wall's open side. Then `F`'s geometry over
/// the cap's reach, the ball about `v` holding the cap's triangle (its farthest foot), or the
/// whole face where the plan has no cap at `v`:
///
/// - **tangent along `L`** ([`tangent_along`]): over pieces of `L`'s pcurve on `F`, `F`'s
///   normals proved within an angle of `P`'s whose tilt across the reach stays within the
///   resolution;
/// - **past `P`** ([`past_plane`]): over cells of `F` in the reach, no point proved back
///   through `P` toward the round by more than the resolution, and some point proved past it
///   by more (an exact plane's NURBS image, within the resolution of `P` everywhere, is no
///   such end: the cut by it is the cap's plane already).
///
/// Every bound is in the resolution, over the reach the cap needs: how long the side edge
/// runs on past the reach does not change the class (t2 1221zzSF). A read neither proves nor
/// rules out is [`Ledge::Open`].
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
fn tangent_class(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Ledge, Option<Box<Cap>>), SurfaceError> {
    let tol = body.resolution().approx().mm();
    // a round that takes material away: its footprint behind the wall is the body's, which F
    // does not bound. A concave edge's blend adds material, and F is what bounds it: past P
    // there is open space up to F, which the fill takes (row PF7308)
    if corner::bend_of(plan, e) != Some(Bend::Convex) {
        return Ok((Ledge::Not, None));
    }
    let Some((end, sides)) = ledge_sides(body, v, e, others, budget, stop)? else {
        return Ok((Ledge::Not, None));
    };
    let (Some(face), Some(leave)) = (body.face(end), leaving(body, e, v)) else {
        return Ok((Ledge::Not, None));
    };
    // perf: an exact plane is within the resolution of P wherever it is tangent to it, so
    // `past_plane` would answer no ledge: not read (the same class, without the cap's build)
    if matches!(face.surface(), Surface::Plane(_)) {
        return Ok((Ledge::Not, None));
    }
    let out = -leave;
    // where `F` is carried on ([`carries_on`]: a chamfer, whatever the choice, and a round asked to
    // follow unless level, row PF9502) the class is the level one alone (row PF6133). Any other end is on
    // `F` carried on, as solidcore's; where a support is split at the vertex that is said
    // ([`Ledge::Follows`]), so that no flat cap closes the crowded end in its place (row PF7884)
    let chamfer = plan.chamfered(e);
    let carried = carries_on(plan, e, v);
    let is_level = |y: EdgeId| {
        body.edge(y).is_some_and(|g| {
            matches!(g.shape(), EdgeShape::Curve { .. })
                && g.fins().any(|f| f.face == end)
                && leaving(body, y, v).is_some_and(|d| d.dot(out).abs() <= corner::FLUSH)
        })
    };
    let level = others.iter().any(|&y| is_level(y));
    let split = sides.iter().any(|s| s.on != s.support);
    if carried && !split && !level {
        return Ok((Ledge::Not, None));
    }
    // past a split support the flat end stands only on a level nose, `F` itself square to the edge
    // at the vertex as [`class_along`] asks it: a log's side edge is level too, and its flat end was
    // a wrong one however near to square the log meets the wall (t2 1283Q, 1288V)
    if carried && split && level {
        let Some(n) = tangent_outward_by(body, end, v, None, budget, stop)? else {
            return Ok((Ledge::Open(end), None));
        };
        if n.cross(out).length() <= corner::FLUSH {
            return Ok((Ledge::Not, None));
        }
    }
    // the wall `W`: the support past which `F` lies, on its open side. The other support's edge on
    // `F` runs away there from the round's side of `W`, and so `F` ends at `W` and none of it is
    // under the round. Where neither runs so, `F` is on both sides of `e` at `v` (a boss over a
    // top face, a cylinder sticking out past a block's end), and the round runs on to it as it is
    let at = End { face: end, out };
    // a line first, then a curve (row PF7662), which holds a plane of its own or none: where `F`'s
    // two edges both run past the other's wall, one that stays in its plane is the ledge
    let mut curves = Vec::new();
    let mut class = Ledge::Not;
    for (wall, other) in [(sides[0], sides[1]), (sides[1], sides[0])] {
        // the wall itself split: no line of it for the cap ([`ledge_sides`])
        if wall.on != wall.support {
            continue;
        }
        let (wall, other) = (wall.on, other.on);
        let edge_on = |s: FaceId| {
            others.iter().copied().find(|&y| {
                body.edge(y).is_some_and(|g| {
                    g.fins().any(|f| f.face == s) && g.fins().any(|f| f.face == end)
                })
            })
        };
        let (Some(junction), Some(trace)) = (edge_on(wall), edge_on(other)) else {
            return Ok((Ledge::Not, None));
        };
        let Some(open) = tangent_outward_by(body, wall, v, None, budget, stop)? else {
            return Ok((Ledge::Open(end), None));
        };
        if junction == trace || leaving(body, trace, v).is_none_or(|d| d.dot(open) <= ALONG) {
            continue;
        }
        if carried && split {
            return Ok((Ledge::Follows, None));
        }
        // the side edge of an end carried on leaves the vertex square to the edge
        let side = (junction, open, !carried || is_level(junction));
        if body.edge(junction).is_some_and(|g| is_line(g, tol)) {
            return class_along(body, plan, (v, e), at, side, budget, stop);
        }
        // a round goes on along `F` from a curved side edge (row PF7662)
        if carried && !chamfer {
            continue;
        }
        curves.push(side);
    }
    for side in curves {
        let (read, cap) = class_along(body, plan, (v, e), at, side, budget, stop)?;
        if matches!(read, Ledge::On(..)) {
            return Ok((read, cap));
        }
        class = class.or(read);
    }
    Ok((class, None))
}

/// A plain end as [`tangent_class`] reads it: its end face `F`, and the unit direction the edge
/// runs out past the vertex.
#[derive(Debug, Clone, Copy)]
struct End {
    face: FaceId,
    out: Vec3,
}

/// [`tangent_class`] of the end `at` with one side edge of `F`: that edge, the outward normal at
/// the vertex of the wall it is on, and whether it may be this blend's (that of an end carried on,
/// [`carries_on`], leaves the vertex square to the edge).
///
/// # Errors
///
/// As [`tangent_class`].
fn class_along(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    at: End,
    (junction, open, level): (EdgeId, Vec3, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Ledge, Option<Box<Cap>>), SurfaceError> {
    let End { face: end, out } = at;
    let tol = body.resolution().approx().mm();
    let carried = carries_on(plan, e, v);
    let (Some(face), Some(vertex)) = (body.face(end), body.vertex(v)) else {
        return Ok((Ledge::Not, None));
    };
    let point = vertex.point();
    // `P`: F's own tangent plane holding the side edge's line, at whatever tilt to the edge (row
    // PF6136): F's normal at the vertex less its part along that line, out past the vertex. No
    // angle chooses between this end and the cut by F
    let (Some(normal), Some(line)) = (
        tangent_outward_by(body, end, v, Some(junction), budget, stop)?,
        leaving(body, junction, v),
    ) else {
        return Ok((Ledge::Open(end), None));
    };
    let Some(n) = (normal - line * normal.dot(line)).normalized() else {
        return Ok((Ledge::Open(end), None));
    };
    let n = n.as_vec();
    // a plane along the edge closes nothing: `F` touches a support there ([`gap_cap`])
    if n.dot(out).abs() <= TOUCH
        && gap_at(
            body,
            plan,
            (v, e),
            (end, junction),
            &mut Meter { budget, stop },
        )
        .map_err(|h| match h {
            Halt::Exhausted(x) => SurfaceError::Exhausted(x),
            Halt::Stopped => SurfaceError::Stopped,
        })?
    {
        return Ok((Ledge::Not, None));
    }
    if carried
        && !(level
            && n.cross(out).length() <= corner::FLUSH
            && open.cross(out).length() > corner::FLUSH)
    {
        return Ok((Ledge::Not, None));
    }
    // F sharp to the wall: a wall F runs on from smoothly (an earlier round's tangent face) has
    // no end there, and the round ends on F as before. Smooth is the corner classification's
    // own tangency ([`corner::PIN_TANGENCY_SIN`]), so an edge fitted or imported as tangent is
    // read as one
    if !carried && n.cross(open).length() <= corner::PIN_TANGENCY_SIN {
        return Ok((Ledge::Not, None));
    }
    // a round along a curved edge ends on a plane that leans off its section only where a support is
    // split at the vertex ([`may_lean`]), and there only on a cap proved to close it
    let leans = !carried
        && n.cross(out).length() > corner::FLUSH
        && body.edge(e).is_some_and(|g| !is_line(g, tol));
    let out = if n.dot(out) < 0.0 { -n } else { n };
    // the reach: the ball about the vertex holding the cap's triangle. Where the plan has no
    // cap there, the whole face: a face proved within the resolution of `P` over it (a plane's
    // exact NURBS image) is no ledge and ends as any plain end; one of the class is refused by
    // its end face ([`on_tangent_plane`], no cap to build), as is one the reads leave open
    let s = face.surface();
    let feet = |c: &Cap| {
        c.spokes
            .iter()
            .map(|s| (s.foot - point).length())
            .fold(0.0, f64::max)
    };
    // a curved spoke may run farther from the vertex than its foot (row PF7662); where its curve is
    // not read, the feet's reach still tells a side edge that leaves `P` within it
    let mut unread = false;
    let mut meter = Meter { budget, stop };
    let mut drawn = ledge_cap(body, plan, (v, e), out, &mut meter)?;
    // the rails of a crowded end's cap are walked too, as [`free_cap`]'s are
    let crowded = plan.corner(v).is_some_and(|c| c.others().len() > 3);
    let mut closed = None;
    if leans && let Some(d) = &drawn {
        // on a plane that leans off a curved edge's section the cap must close the end, else the end
        // is on `F` carried on as before
        let closes = d.closes(body, plan, (v, e), (junction, true), &mut meter)?;
        if !closes {
            drawn = None;
        }
        closed = Some(closes);
    }
    let rho = if let Some(d) = &drawn {
        match (&d.bows, &d.region) {
            (Some(bows), None) if bows.iter().all(Option::is_none) => feet(&d.cap),
            (_, Some(region)) => region.reach,
            _ => {
                unread = true;
                feet(&d.cap)
            }
        }
    } else {
        let Some(bx) = whole_uv(face).and_then(|uv| s.box_over(uv)) else {
            return Ok((Ledge::Open(end), None));
        };
        let (lo, hi) = (bx.min(), bx.max());
        Vec3::new(
            (point.x - lo.x).abs().max((hi.x - point.x).abs()),
            (point.y - lo.y).abs().max((hi.y - point.y).abs()),
            (point.z - lo.z).abs().max((hi.z - point.z).abs()),
        )
        .length()
    };
    let reach = Reach {
        o: point,
        out,
        rho,
        tol,
        moved: Moved::default(),
    };
    let Some((pcurve, over)) = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.edge().id() == junction)
        .find_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => Some((curve.clone(), *interval)),
            UseGeom::Point(_) => None,
        })
    else {
        return Ok((Ledge::Open(end), None));
    };
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(junction).map(scx_brep::Edge::shape)
    else {
        return Ok((Ledge::Open(end), None));
    };
    // a side edge that leaves `P` has a slope at the wall that is no one plane's
    let stays = stays_on(curve, *interval, reach, budget, stop)?;
    let level = moved_times(face).and_then(|times| levelled(s, line, reach, times));
    let (s, reach) = level.as_ref().map_or((s, reach), |(s, r)| (s, *r));
    let along = match stays {
        Reading::Holds if unread => Reading::Open,
        Reading::Holds => tangent_along(s, &pcurve, [over.min(), over.max()], reach, budget, stop)?,
        other => other,
    };
    let past = match along {
        Reading::Holds => match whole_uv(face) {
            Some(uv) => {
                let mut sides = face.cell_sides();
                past_plane(s, uv, &mut |c| sides.side_of(c), reach, budget, stop)?
            }
            None => Reading::Open,
        },
        // the tangent plane turns along the edge: no one plane goes straight on from it
        Reading::Fails if carried => return Ok((Ledge::Not, None)),
        Reading::Fails => return Ok((Ledge::Turns, None)),
        _ => Reading::Open,
    };
    let class = match past {
        Reading::Back if carried => Ledge::Not,
        // no cap closes the end on the leaning plane, and the crease trim has no such cut: on `F`
        // carried on, as it is where the read is open, for no answer of it ends the round elsewhere
        Reading::Holds | Reading::Back | Reading::Open if leans && drawn.is_none() => Ledge::Turns,
        // whichever way the face curves off `P`, the round ends on `P` (Brett, D120)
        Reading::Holds | Reading::Back => Ledge::On(end, junction, out),
        // a plane's own image: the cut by it is that plane
        Reading::Fails => Ledge::Not,
        Reading::Open => Ledge::Open(end),
    };
    let (Ledge::On(..), Some(d)) = (class, drawn) else {
        return Ok((class, None));
    };
    let mut meter = Meter { budget, stop };
    let closes = match closed {
        Some(closes) => closes,
        None => d.closes(body, plan, (v, e), (junction, crowded), &mut meter)?,
    };
    Ok((class, closes.then(|| Box::new(d.cap))))
}

/// The frame a ledge's geometry is read in: the cap's plane `P` through `o`, `out` its unit
/// normal pointing past it away from the round, the cap's reach `rho` about `o` and the
/// resolution `tol`; `moved`, how far the surface read may be from the face's own.
///
/// A read of a moved net speaks of the face's own surface, so each comparison is made at the end
/// of `moved` that proves it: what is near or out of reach by more than the move is, and what is a
/// witness (a point in the reach, a point off `P`) is one whichever way the move fell.
#[derive(Debug, Clone, Copy)]
struct Reach {
    o: Point3,
    out: Vec3,
    rho: f64,
    tol: f64,
    moved: Moved,
}

/// How far the net a [`Reach`] is read on may be from the face's own moved exactly: a point by
/// `by`, its two partials by `partials` ([`levelled`]). Nothing for a surface read as stored.
#[derive(Debug, Clone, Copy, Default)]
struct Moved {
    by: f64,
    partials: [f64; 2],
}

impl Reach {
    /// The distances from `o` to the points of the box `b`, rounded outward.
    fn distance(&self, b: &Extent3d) -> Ivl {
        let (lo, hi) = (b.min(), b.max());
        let square = |lo: f64, hi: f64, o: f64| {
            let d = Ivl::new(lo, hi) - Ivl::from(o);
            let d = Ivl::new(d.mig(), d.mag());
            d * d
        };
        (square(lo.x, hi.x, self.o.x) + square(lo.y, hi.y, self.o.y) + square(lo.z, hi.z, self.o.z))
            .sqrt()
    }

    /// Whether the box `b` may come within the reach of `o`: `false` proves that no point of
    /// it does. `true` proves nothing: the box's nearest corner need not be a point of what it
    /// encloses ([`Self::holds`]).
    fn meets(&self, b: &Extent3d) -> bool {
        !(self.distance(b).lo > self.rho + self.moved.by)
    }

    /// Whether every point of the box `b` is proved within the reach.
    fn holds(&self, b: &Extent3d) -> bool {
        self.distance(b).hi <= self.rho - self.moved.by
    }

    /// A distance off `P` read no more than this is within the resolution.
    fn near(&self) -> f64 {
        self.tol - self.moved.by
    }

    /// A distance off `P` read past this is past the resolution.
    fn clear(&self) -> f64 {
        self.tol + self.moved.by
    }

    /// A cone holding the normals of the face's own surface over `uv`, read on `s`
    /// ([`Surface::normal_cone_over`]).
    ///
    /// The two partials of `s` are each within [`Moved::partials`] of the exact ones, so their
    /// cross product is within `d = du |S_v| + dv |S_u| + du dv` of the exact one, and its
    /// direction within `asin(d / |S_u x S_v|)`. `None` where the product is not proved longer
    /// than `d` over the whole of `uv`: the normal cannot be told from none there.
    fn normals(&self, s: &Surface, uv: Extent2d) -> Option<(Vec3, f64)> {
        let (axis, half) = s.normal_cone_over(uv)?;
        let [du, dv] = self.moved.partials;
        if du == 0.0 && dv == 0.0 {
            return Some((axis, half));
        }
        let [x, y, z] = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ]
        .map(|d| s.along(d, uv));
        let (x, y, z) = (x?, y?, z?);
        let length = |v: [Ivl; 3]| {
            let [a, b, c] = v.map(|c| {
                let c = Ivl::new(c.mig(), c.mag());
                c * c
            });
            (a + b + c).sqrt()
        };
        let (su, sv) = ([x.du, y.du, z.du], [x.dv, y.dv, z.dv]);
        let [[a, b, c], [p, q, r]] = [su, sv];
        let n = length([b * r - c * q, c * p - a * r, a * q - b * p]);
        let (du, dv) = (Ivl::from(du), Ivl::from(dv));
        let d = du * length(sv) + dv * length(su) + du * dv;
        // a NaN or an unbounded partial is no proof
        if !(d.hi < n.lo) {
            return None;
        }
        // the quotient and its arc sine to a few units of rounding
        let turn = fmath::asin((d.hi / n.lo).min(1.0)) * (1.0 + 16.0 * f64::EPSILON);
        Some((axis, half + turn))
    }

    /// The signed distances from `P` of the points of `s` over `cell`, rounded outward, and
    /// the most they vary over it along each of its sides.
    fn past(&self, s: &Surface, cell: Extent2d) -> Option<(Ivl, [f64; 2])> {
        let [x, y, z] = [
            (self.o.x, self.out.x),
            (self.o.y, self.out.y),
            (self.o.z, self.out.z),
        ]
        .map(|(o, n)| Ivl::from(o) * Ivl::from(n));
        let (a, w) = (s.along(self.out, cell)?, cell.size());
        let h = a.range - (x + y + z);
        h.is_finite()
            .then(|| (h, [a.du.mag() * w.x, a.dv.mag() * w.y]))
    }

    /// Whether some point of `s` is proved within the reach: all of a piece, by its image's
    /// box `image`, or one parameter pair of it, by the image of `at`, a box about that pair
    /// alone (its three coordinates then go together, as those of a larger box need not).
    fn shows(&self, s: &Surface, image: Option<&Extent3d>, at: Option<Extent2d>) -> bool {
        image.is_some_and(|b| self.holds(b))
            || at
                .and_then(|at| s.box_over(at))
                .is_some_and(|b| self.holds(&b))
    }
}

/// A NURBS face's surface `s` and the frame `r` moved so that `r.o` is the origin, `P` the plane
/// `z = 0` and the side edge's direction `line` in it the `x` axis: `None` for any other surface,
/// or a net the move overflows.
///
/// The enclosures over a cell are boxes in the coordinates' axes. Along the side edge of a net that
/// lies slanted to them, a normal's box carries the edge's own length into every coordinate, and
/// halving takes as many pieces as that length holds of the resolution. In this frame that length
/// is all in `x`. The parameters are the same, and a point of the moved net is the point moved to
/// within `e`, the rounding of the map over the net's coordinates and `o`'s.
///
/// **Its partials.** Two control points near each other and far from the origin come out with their
/// difference wrong by up to `2 e`, however small it is, so a bound on points says nothing of a
/// normal. The partial of a net of degree `p` is `p` times a mean of the differences of
/// neighbours over spans of `p` knots, the least of them `h`: it moves by at most `2 p e / h`.
/// With weights, whose greatest over their least is `w`, `S = A / W` gives
/// `dS_u = (dA_u - dS W_u) / W`, with `|dA_u| <= 2 p e max w / h` and `|dS W_u| <= p e max w / h`:
/// at most `3 p e w / h`, taken for both.
///
/// `times` is what `e` is taken times for a point, and its square for a partial ([`moved_times`]).
fn levelled(s: &Surface, line: Vec3, r: Reach, times: f64) -> Option<(Surface, Reach)> {
    let x = (line - r.out * line.dot(r.out)).normalized()?.as_vec();
    let (moved, _, e) = moved_into(s, r.o, x, r.out.cross(x))?;
    let e = times * e;
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let w = net.weights().map_or(1.0, |w| {
        let (lo, hi) = (w.points().iter()).fold((f64::INFINITY, 0.0_f64), |(lo, hi), x| {
            (lo.min(*x), hi.max(*x))
        });
        hi / lo
    });
    let partial = |axis| {
        let (knots, p) = (net.knots(axis), net.degree(axis));
        // the spans the first differences are over: a knot repeated past the degree parts the
        // net, and there is no difference across it
        let h = (knots
            .get(1..knots.len().saturating_sub(1))
            .unwrap_or_default())
        .windows(p + 1)
        .filter_map(|k| Some(k.last()? - k.first()?))
        .filter(|h| *h > 0.0)
        .fold(f64::INFINITY, f64::min);
        #[allow(clippy::cast_precision_loss)]
        let p = p as f64;
        // the bound's own rounding, a few units
        3.0 * p * (times * e) * w / h * (1.0 + 64.0 * f64::EPSILON)
    };
    let level = Reach {
        o: Point3::new(0.0, 0.0, 0.0),
        out: Vec3::new(0.0, 0.0, 1.0),
        rho: r.rho,
        tol: r.tol,
        moved: Moved {
            by: e,
            partials: [partial(ParamAxis::U), partial(ParamAxis::V)],
        },
    };
    (level.near() > 0.0).then_some((moved, level))
}

/// A NURBS surface `s` in the frame of the plane through `o` along `x` and `y`, the map there
/// ([`scx_num::math::Affine::into_plane_frame`]), and how far a point of the moved net may be
/// from the point moved: the map's rounding over the net's coordinates and `o`'s. `None` for any
/// other surface, or where the move overflows.
fn moved_into(
    s: &Surface,
    o: Point3,
    x: Vec3,
    y: Vec3,
) -> Option<(Surface, scx_num::math::Affine, f64)> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let to = scx_num::math::Affine::into_plane_frame(o, x, y).ok()?;
    let moved = net.transformed(&to).ok()?;
    let far = net
        .points()
        .points()
        .iter()
        .flatten()
        .fold(o.to_vec().length(), |m, c| m.max(c.abs()));
    let e = 64.0 * f64::EPSILON * far;
    Some((Surface::Nurbs(std::sync::Arc::new(moved)), to, e))
}

/// What a read of the ledge's geometry proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reading {
    /// The condition holds over the reach.
    Holds,
    /// It is proved not to hold somewhere in the reach.
    Fails,
    /// [`past_plane`]'s: a point of the face is proved back through `P`.
    Back,
    /// Neither, within the pieces' limit.
    Open,
}

/// The most times a piece of the side edge, or a cell of the face no larger than the reach, is
/// halved.
const HALVINGS: usize = 24;

/// The most pieces, or cells, one read takes before it is left open. The halvings' limit
/// bounds a cell's depth, not its siblings, and a cell larger than the reach is halved
/// uncounted: where the enclosures do not shrink, or the region decides no cell, the cells
/// would run to `2^24` and past it, and a caller's budget may be unlimited.
const PIECES: usize = 1 << 16;

/// Whether edge `side` of `face` is proved to leave the face's tangent plane at `v`, by more than half the
/// resolution somewhere within `rho` of `v` ([`stays_on`]; row PF7530). `false` where it stays in that
/// plane and where the read is left open.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub(crate) fn leaves_plane(
    body: &Brep,
    face: FaceId,
    v: VertexId,
    side: EdgeId,
    rho: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let (Some(vertex), Some(EdgeShape::Curve { curve, interval })) =
        (body.vertex(v), body.edge(side).map(scx_brep::Edge::shape))
    else {
        return Ok(false);
    };
    let Some(out) = tangent_outward_by(body, face, v, Some(side), budget, stop)? else {
        return Ok(false);
    };
    let reach = Reach {
        o: vertex.point(),
        out,
        rho,
        tol: body.resolution().approx().mm(),
        moved: Moved::default(),
    };
    Ok(matches!(
        stays_on(curve, *interval, reach, budget, stop)?,
        Reading::Fails
    ))
}

/// Whether the side edge `curve` stays on the plane `P` of `r`, to the resolution, wherever
/// it lies in the reach (row `PF7662`): a rounded plate's contact line bends with the plate's
/// side and lies in its flat top all the way. Each piece's distance from `P` is enclosed along
/// `P`'s own normal ([`Piece`]), so a curve in a plane is read in few pieces however `P` leans to
/// the coordinates; a piece past the reach is not read, one neither proved on `P` nor off it is
/// halved. A line that leaves the vertex in `P` to the kernel's angle stays there. A piece with
/// no enclosure is left open.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per piece, and per [`BLOCK`] of a net's points
/// and knots) runs out, [`SurfaceError::Stopped`] when `stop` is set.
fn stays_on(
    curve: &Curve,
    over: Extent1d,
    r: Reach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, SurfaceError> {
    if crate::flat::line_of(curve, over, r.tol).is_some() {
        return Ok(Reading::Holds);
    }
    let net = match curve {
        Curve::Nurbs(n) => Some(n.as_ref()),
        _ => None,
    };
    let mut meter = Meter { budget, stop };
    let held = match net {
        Some(n) => Some(weighted_about(n, r.o, &mut meter)?),
        None => None,
    };
    let pieces = spans(net, over, usize::MAX, &mut meter)?.unwrap_or_default();
    let mut stack: Vec<(f64, f64, usize)> = (pieces.into_iter()).map(|[a, b]| (a, b, 0)).collect();
    let mut open = false;
    let mut read = 0_usize;
    while let Some((a, b, depth)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if read == PIECES {
            return Ok(Reading::Open);
        }
        read += 1;
        let piece = match (net, &held) {
            (Some(n), Some(points)) => Piece::of_net(n, points, [a, b], r),
            _ => Piece::of_kind(curve, [a, b], r),
        };
        let Some(Piece { image, height: h }) = piece else {
            return Ok(Reading::Open);
        };
        if !r.meets(&image) {
            continue;
        }
        let held = r.holds(&image);
        let m = 0.5 * (a + b);
        if h.lo >= -r.tol && h.hi <= r.tol {
            continue;
        }
        if held && (h.lo > r.tol || h.hi < -r.tol) {
            return Ok(Reading::Fails);
        } else if depth < HALVINGS && m > a && m < b {
            stack.push((a, m, depth + 1));
            stack.push((m, b, depth + 1));
        } else {
            open = true;
        }
    }
    Ok(if open { Reading::Open } else { Reading::Holds })
}

/// `over` cut at the knots of `net` inside it, in order: each piece lies in one knot span. `None`
/// for more than `most` pieces, the knots past them not read.
fn spans(
    net: Option<&NurbsCurve<3>>,
    over: Extent1d,
    most: usize,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<[f64; 2]>>, Halt> {
    let mut pieces = Vec::new();
    let mut from = over.min();
    for knots in net.map_or(&[][..], NurbsCurve::knots).chunks(BLOCK) {
        meter.unit()?;
        for &k in knots {
            if from < k && k < over.max() {
                pieces.push([from, k]);
                from = k;
            }
        }
        if pieces.len() >= most {
            return Ok(None);
        }
    }
    pieces.push([from, over.max()]);
    Ok(Some(pieces))
}

/// Where a piece of a side edge lies, enclosed for [`stays_on`]: a box of it, and its height over
/// the plane of a [`Reach`].
struct Piece {
    image: Extent3d,
    height: Ivl,
}

/// The weighted control points of `n` about `o`, `(w (P - o), w)`, each enclosed. A rational
/// curve's points are held as its control points and as its stored numerators over the weights both:
/// the two differ by the rounding of the quotient.
fn weighted_about(
    n: &NurbsCurve<3>,
    o: Point3,
    meter: &mut Meter<'_>,
) -> Result<Vec<[Ivl; 4]>, Halt> {
    let [ox, oy, oz] = o.to_array().map(Ivl::from);
    let off = |&[x, y, z]: &[f64; 3], w: Ivl| {
        let c = |a: f64, o: Ivl| w * (Ivl::from(a) - o);
        [c(x, ox), c(y, oy), c(z, oz), w]
    };
    let mut held = Vec::with_capacity(n.points().len());
    if let Some((ws, qs)) = n.weights().zip(n.weighted_points()) {
        let blocks = n.points().chunks(BLOCK).zip(ws.chunks(BLOCK));
        for ((ps, ws), qs) in blocks.zip(qs.chunks(BLOCK)) {
            meter.unit()?;
            held.extend(ps.iter().zip(ws).zip(qs).map(|((p, &w), &[qx, qy, qz])| {
                let w = Ivl::from(w);
                let [x, y, z, _] = off(p, w);
                let c = |a: Ivl, q: f64, o: Ivl| a.hull(Ivl::from(q) - w * o);
                [c(x, qx, ox), c(y, qy, oy), c(z, qz, oz), w]
            }));
        }
    } else {
        for ps in n.points().chunks(BLOCK) {
            meter.unit()?;
            held.extend(ps.iter().map(|p| off(p, Ivl::from(1.0))));
        }
    }
    Ok(held)
}

impl Piece {
    /// The piece of `n` over `[a, b]`, in one knot span, `points` its weighted control points about
    /// `r.o` ([`weighted_about`]).
    ///
    /// Its Bernstein coefficients are enclosed from those points and the curve's own knots, both
    /// factors of every step bounded ([`enclosed_piece`]). It is not cut to `[a, b]` first: a cut
    /// takes one factor as what the other leaves of 1, and beside a weight many powers of two greater
    /// a factor lost so is a part of the curve lost. With every coefficient's weight proved
    /// positive the piece is a convex combination of the coefficients' points; `None` where one is
    /// not.
    fn of_net(n: &NurbsCurve<3>, points: &[[Ivl; 4]], [a, b]: [f64; 2], r: Reach) -> Option<Self> {
        let mut held: Option<([Ivl; 3], Ivl)> = None;
        for [x, y, z, w] in enclosed_piece(n.knot_vector(), points, a, b)? {
            if !(w.lo > 0.0) {
                return None;
            }
            let (px, py, pz) = (x / w, y / w, z / w);
            let up = (x * Ivl::from(r.out.x) + y * Ivl::from(r.out.y) + z * Ivl::from(r.out.z)) / w;
            held = Some(match held {
                Some(([x, y, z], h)) => ([x.hull(px), y.hull(py), z.hull(pz)], h.hull(up)),
                None => ([px, py, pz], up),
            });
        }
        let ([x, y, z], height) = held?;
        let [x, y, z] = [(x, r.o.x), (y, r.o.y), (z, r.o.z)].map(|(c, o)| c + Ivl::from(o));
        let image =
            Extent3d::from_corners(Point3::new(x.lo, y.lo, z.lo), Point3::new(x.hi, y.hi, z.hi))?;
        Some(Self { image, height })
    }

    /// The piece over `[a, b]` of a curve that is no net: its certified box, and the height of that.
    ///
    /// A conic lies in the plane of its frame, at `x X + y Y` off its origin, the frame's axes `x`
    /// and `y` square to rounding, so `X` and `Y` are each less than twice as far as the box
    /// reaches from the origin. Its height is then the origin's to within that times how far the two
    /// axes lean out of `P`: nothing but rounding for one in `P`, however long the piece.
    fn of_kind(curve: &Curve, [a, b]: [f64; 2], r: Reach) -> Option<Self> {
        let p = curve.enclose_tight_over(a, b);
        let image = Extent3d::from_corners(
            Point3::new(p.x.lo, p.y.lo, p.z.lo),
            Point3::new(p.x.hi, p.y.hi, p.z.hi),
        )?;
        let along = |x: Ivl, o: f64, n: f64| (x - Ivl::from(o)) * Ivl::from(n);
        let mut height =
            along(p.x, r.o.x, r.out.x) + along(p.y, r.o.y, r.out.y) + along(p.z, r.o.z, r.out.z);
        let frame = match curve {
            Curve::Circle(c) => Some(c.frame()),
            Curve::Ellipse(c) => Some(c.frame()),
            Curve::Parabola(c) => Some(c.frame()),
            Curve::Hyperbola(c) => Some(c.frame()),
            _ => None,
        };
        if let Some(frame) = frame {
            let o = frame.origin();
            let far = [(p.x, o.x), (p.y, o.y), (p.z, o.z)]
                .map(|(c, o)| Ivl::from((c - Ivl::from(o)).mag()));
            let lean = [frame.x(), frame.y()].map(|m| {
                let m = Point3::ORIGIN + m.as_vec();
                Ivl::from(reach_along(r.out, m, Point3::ORIGIN).mag())
            });
            let [i, j, k] = far;
            let [u, w] = lean;
            let most = (Ivl::from(2.0) * (i + j + k) * (u + w)).hi;
            let flat = reach_along(r.out, o, r.o) + Ivl::new(-most, most);
            height = Ivl::new(height.lo.max(flat.lo), height.hi.min(flat.hi));
        }
        Some(Self { image, height })
    }
}

/// Whether `s` is tangent to the plane `P` of `r` along the side edge's pcurve `pcurve` over
/// `t` (where it lies in the reach), to the resolution over the reach.
///
/// Each piece's normals lie in a cone proved over the pcurve's uv enclosure
/// ([`Reach::normals`]). A tangent plane tilted by `theta` off `P` along the edge
/// stands `sin theta` per unit off `P` across it, so over the reach `rho` the cap's plane and
/// `F`'s tangent plane part by at most `rho sin theta`: the piece holds where that is within
/// the resolution at the cone's widest, fails where it is past it at the cone's narrowest and
/// a point of the edge on it is proved within the reach ([`Reach::shows`]), and is halved
/// otherwise. Pieces whose image lies past the reach are not read. Past [`PIECES`] pieces the
/// read is left open.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per piece) runs out,
/// [`SurfaceError::Stopped`] when `stop` is set.
fn tangent_along(
    s: &Surface,
    pcurve: &Curve2,
    [t0, t1]: [f64; 2],
    r: Reach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, SurfaceError> {
    // the rounding of the angle read (its atan2 and the cone's own half angle are proved;
    // the products here are a few units of rounding each)
    let slack = 16.0 * f64::EPSILON;
    let mut stack = vec![(t0, t1, 0_usize)];
    let mut open = false;
    let mut read_so_far = 0_usize;
    while let Some((a, b, depth)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if read_so_far == PIECES {
            return Ok(Reading::Open);
        }
        read_so_far += 1;
        let m = 0.5 * (a + b);
        let splits = m > a && m < b;
        let p = pcurve.enclose_over(a, b);
        let read = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi).and_then(|uv| {
            let image = s.box_over(uv);
            if image.is_some_and(|bx| !r.meets(&bx)) {
                return Some(Reading::Holds);
            }
            let (axis, half) = r.normals(s, uv)?;
            let n = axis.normalized()?.as_vec();
            // the cone's axis off the line of `out`, unsigned
            let theta = fmath::atan2(n.cross(r.out).length(), n.dot(r.out).abs());
            let wide = (theta + half).min(core::f64::consts::FRAC_PI_2) + slack;
            let narrow = theta - half - slack;
            // the edge's point at the piece's middle
            let middle = || {
                let q = pcurve.enclose_over(m, m.next_up());
                Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi).filter(|_| splits)
            };
            Some(if (r.rho + r.moved.by) * fmath::sin(wide) <= r.near() {
                Reading::Holds
            } else if narrow > 0.0
                && (r.rho - r.moved.by) * fmath::sin(narrow) > r.clear()
                && r.shows(s, image.as_ref(), middle())
            {
                Reading::Fails
            } else {
                Reading::Open
            })
        });
        match read {
            Some(Reading::Holds) => {}
            Some(Reading::Fails) => return Ok(Reading::Fails),
            _ if depth < HALVINGS && splits => {
                stack.push((a, m, depth + 1));
                stack.push((m, b, depth + 1));
            }
            _ => open = true,
        }
    }
    Ok(if open { Reading::Open } else { Reading::Holds })
}

/// Whether `s` over the face's uv box `uv` lies past the plane `P` of `r` within its reach:
/// no point of the face proved back through `P` toward the round by more than the resolution,
/// and some point proved past it by more.
///
/// Each cell's signed distance from `P` is enclosed ([`Surface::range_along`], second order
/// in the cell's size where the face is seen along its normal, as beside a tangent edge).
/// `side` tells a cell's place in the face's region: a cell `Outside` holds no point of the
/// face and is not read; only a cell wholly `Inside` proves a point of the face back through
/// `P` or past it; one the region does not decide is halved. A cell whose image lies past the
/// reach is not read, but one kept may still hold no point in the reach (its image's box is
/// larger than its image): a cell wholly on one side of `P` decides only where the image of
/// all of it, or of its middle, is proved within the reach ([`Reach::shows`]), and is halved
/// otherwise.
///
/// The halvings are counted from the reach's size, not the face's: a cell whose image is
/// larger than the reach's ball is halved uncounted. Beside a tangent edge a cell `w` across
/// it is enclosed to about `3 w^2 / 8 R` back through `P` (`R` the face's radius there), so
/// it is decided once `w` is some `sqrt(8 R tol / 3)`; counted from the face's own box, a face
/// large beside the reach ran out of halvings short of that (a boss's whole turn, 0.018 a
/// cell for a radius of 12 and a round of 0.5) and was left open. Past [`PIECES`] cells the
/// read is left open.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per cell) runs out,
/// [`SurfaceError::Stopped`] when `stop` is set.
fn past_plane(
    s: &Surface,
    uv: Extent2d,
    side: &mut dyn FnMut(Extent2d) -> Option<scx_brep::UvSide>,
    r: Reach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, SurfaceError> {
    let size = uv.size();
    let mut stack = vec![(uv, 0_usize)];
    // a point of the face proved past `P` by more than the resolution, in the reach; a cell
    // left at the halvings' limit that may hold one; one there that may hold a point back
    // through `P`
    let (mut past, mut above, mut open) = (false, false, false);
    let mut read_so_far = 0_usize;
    while let Some((cell, depth)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if read_so_far == PIECES {
            return Ok(Reading::Open);
        }
        read_so_far += 1;
        let image = s.box_over(cell);
        if image.is_some_and(|bx| !r.meets(&bx)) {
            continue;
        }
        // a cell larger than the reach's ball does not count toward the limit; one with no
        // finite box does
        let larger = image.is_some_and(|bx| {
            let d = (bx.max() - bx.min()).length();
            d.is_finite() && d > 2.0 * r.rho
        });
        let deeper = if larger { depth } else { depth + 1 };
        let place = side(cell);
        if place == Some(scx_brep::UvSide::Outside) {
            continue;
        }
        // whether the cell holds a point of the face in the reach
        let shown = || {
            let m = cell.mid();
            place == Some(scx_brep::UvSide::Inside)
                && r.shows(s, image.as_ref(), Extent2d::from_bounds(m.x, m.y, m.x, m.y))
        };
        // whether the cell needs halving: `None` when it is decided, `Some(true)` when a
        // point of it may lie back through `P`, `Some(false)` when only the search for a
        // point past `P` would go on in it
        let read = r.past(s, cell);
        let halve = match read {
            Some((h, _)) if h.hi < -r.clear() && shown() => return Ok(Reading::Back),
            Some((h, _)) if h.lo < -r.near() => Some(true),
            Some((h, _)) if past || h.hi <= r.near() => None,
            Some((h, _)) if h.lo > r.clear() && shown() => {
                past = true;
                None
            }
            Some(_) => Some(false),
            None => Some(true),
        };
        let Some(needed) = halve else {
            continue;
        };
        let w = cell.size();
        let (lo, hi) = (cell.min(), cell.max());
        // a cell across a level of the resolution, its distance from `P` varying by more than
        // that, is halved on the side it varies more along (beside a tangent edge the side
        // across it, however long the edge); any other, whose place in the reach or the region
        // is what is open, on the side longer against the box's own
        let across = match read {
            Some((h, [du, dv]))
                if du + dv > r.tol && !(h.lo > r.tol || h.hi < -r.tol) && du != dv =>
            {
                dv > du
            }
            _ => w.y * size.x > w.x * size.y,
        };
        let halves = if across {
            let m = 0.5 * (lo.y + hi.y);
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m),
                Extent2d::from_bounds(lo.x, m, hi.x, hi.y),
            ]
        } else {
            let m = 0.5 * (lo.x + hi.x);
            [
                Extent2d::from_bounds(lo.x, lo.y, m, hi.y),
                Extent2d::from_bounds(m, lo.y, hi.x, hi.y),
            ]
        };
        match halves {
            [Some(a), Some(b)] if depth < HALVINGS && a != cell && b != cell => {
                stack.push((a, deeper));
                stack.push((b, deeper));
            }
            _ if needed => open = true,
            _ => above = true,
        }
    }
    Ok(if open {
        Reading::Open
    } else if past {
        Reading::Holds
    } else if above {
        // perhaps past `P` somewhere, which no cell could prove
        Reading::Open
    } else {
        // within the resolution of `P` over the whole reach: `P` itself, no curved end
        Reading::Fails
    })
}

/// Whether the round of `e` ends at `v` on one end face's plane ([`end_plane`]): the free cap's
/// end there, built or refused by that face, whatever the round's section.
pub(crate) fn on_end_plane(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    let Some(c) = plan.corner(v) else {
        return false;
    };
    let supports: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    c.kind() == CornerKind::End(EndKind::OnEndFace)
        && c.blended() == [e]
        && <[FaceId; 2]>::try_from(supports).is_ok_and(|s| {
            matches!(
                walls(body, plan, (v, e), c.others(), s),
                Some(Walls::Plane(_))
            )
        })
}

/// Of the two end faces at an end, one edge between them or faces (row `PF6777`), a curved
/// one whose surface holds the whole side edge on the other (the pin's `face_holds_edge`: its
/// coincidence check of that edge on the face's surface continued past the face). `None` where
/// both are planes or neither curved one holds it.
///
/// Where both are curved and each holds the other's (row `PF6974`), the pick does not go by the
/// order of the faces: it is the one whose side edge has its ends farther apart, by more than the
/// tolerance. That distance is a fixed choice, not the edges' order by length, which it need not
/// give for curves. With the distances as large, either where the two are one wall all over the
/// reach of the end ([`one_wall`]), else [`Holding::Both`]: their surfaces part past the faces, and
/// nothing says which one ends the round.
///
/// The check is [`curve_on_surface`] over the face's uv box grown to the feet of the edge's
/// ends, so it reaches the surface past the face (an edge of the face itself is held, unasked): an exact answer (proved, or every event
/// isolated near), not a sampled one. A check left undecided answers no hold where a point
/// of the edge stands off the surface ([`stands_off`]), and is refused where none does; one that
/// fails otherwise (a defect in the isolation) answers no hold: the free cap's end, as before.
///
/// # Errors
///
/// [`PlanError::HoldUndecided`], [`PlanError::Exhausted`] and [`PlanError::Stopped`].
fn holding_end_face(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Holding, PlanError> {
    let Some((_, ends)) = corner::end_faces(body, others, supports) else {
        return Ok(Holding::Neither);
    };
    let [f, g] = ends;
    let mut holds = |f: FaceId, g: FaceId| -> Result<bool, PlanError> {
        let curved = body
            .face(f)
            .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)));
        Ok(curved && holds_side(body, others, supports, (f, g), budget, stop)?)
    };
    if !holds(f, g)? {
        return Ok(if holds(g, f)? {
            Holding::One(g)
        } else {
            Holding::Neither
        });
    }
    let apart = |f: FaceId| {
        let y = side_edge_of(body, others, supports, f)?;
        Some(y.start().point().distance(y.end().point()))
    };
    let tol = body.resolution().approx().mm();
    let more = apart(f).zip(apart(g)).map_or(0.0, |(a, b)| b - a);
    // the second is asked only where it can change the pick
    if more < -tol
        || (more <= tol && reach_of(body).is_some_and(|reach| one_wall(body, ends, &reach)))
        || !holds(g, f)?
    {
        return Ok(Holding::One(f));
    }
    Ok(if more > tol {
        Holding::One(g)
    } else {
        Holding::Both
    })
}

/// What [`holding_end_face`] finds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Holding {
    /// No curved end face's surface holds the other's side edge.
    Neither,
    /// This one's does, and ends the round.
    One(FaceId),
    /// Both do, on two surfaces, and neither is the one to take.
    Both,
}

/// Whether each of the two end faces at an end, in the supports' order, holds the other's whole
/// side edge on its surface continued ([`holds_side`]), planes too. `None` at an end on one face.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
pub(crate) fn holding_ends(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[bool; 2]>, PlanError> {
    let Some((_, [f, g])) = corner::end_faces(body, others, supports) else {
        return Ok(None);
    };
    Ok(Some([
        holds_side(body, others, supports, (f, g), budget, stop)?,
        holds_side(body, others, supports, (g, f), budget, stop)?,
    ]))
}

/// The side edge of the end face `g`: its edge at the vertex that is not between the two end faces.
fn side_edge_of<'a>(
    body: &'a Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    g: FaceId,
) -> Option<scx_brep::Edge<'a>> {
    let (middle, _) = corner::end_faces(body, others, supports)?;
    others
        .iter()
        .filter(|y| !middle.contains(y))
        .filter_map(|&y| body.edge(y))
        .find(|y| y.fins().any(|fin| fin.face == g))
}

/// Whether the surface of the end face `f` holds the side edge of the other, `g`
/// ([`holding_end_face`]).
fn holds_side(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    (f, g): (FaceId, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let (Some(face), Some(side)) = (body.face(f), side_edge_of(body, others, supports, g)) else {
        return Ok(false);
    };
    // an edge of the face itself (the two end faces are one, about a seam) lies on it
    if side.fins().any(|fin| fin.face == f) {
        return Ok(true);
    }
    let s = face.surface();
    let (EdgeShape::Curve { curve, interval }, Some(uv_box)) = (side.shape(), face.uv_box()) else {
        return Ok(false);
    };
    let mut hull = Hull2d::EMPTY;
    hull.add_extent(uv_box);
    for p in [side.start().point(), side.end().point()] {
        match s.invert(p, None, Some(&uv_box), budget, stop) {
            Ok(foot) => hull.add(foot.into_foot().at),
            Err(SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(PlanError::Stopped),
            Err(_) => return Ok(false),
        }
    }
    let Some(over) = hull.finish() else {
        return Ok(false);
    };
    match curve_on_surface(curve, interval, s, &over, body.resolution(), budget, stop) {
        Ok(OnSurface::Proved(_) | OnSurface::Isolated(_)) => Ok(true),
        Err(SurfaceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(PlanError::Stopped),
        Err(SurfaceError::Undecided { .. }) => {
            match stands_off((curve, interval), s, body.resolution(), budget, stop) {
                Ok(true) => Ok(false),
                Err(SurfaceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
                Err(SurfaceError::Stopped) => Err(PlanError::Stopped),
                Ok(false) | Err(_) => Err(PlanError::HoldUndecided {
                    face: f,
                    edge: side.id(),
                }),
            }
        }
        Ok(_) | Err(_) => Ok(false),
    }
}

/// Whether `curve` over `interval` is proved to leave the surface `s` by more than the
/// approximation tolerance: `s` then does not hold the whole of it. `false` proves nothing. Asked
/// where [`curve_on_surface`] is undecided.
///
/// On a net one of nine points of the curve, its ends among them, has to be proved farther than that
/// from every point of the net, the point's own rounding taken off
/// ([`Surface::curve_point_farther_than`]); the distance of the foot an inversion gives is no
/// such proof. On the other kinds it is the certified lower end of the curve's largest distance
/// ([`curve_surface_gap`]).
///
/// # Errors
///
/// As [`Surface::invert`].
pub(crate) fn stands_off(
    (curve, interval): (&Curve, &Extent1d),
    s: &Surface,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let tol = res.approx().mm();
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return match curve_surface_gap(curve, interval, s, Aim::near(tol), budget, stop) {
            Ok(gap) => Ok(gap.lower() > tol),
            Err(GapError::Undecided { reached, why }) => match why {
                Short::Exhausted(x) => Err(SurfaceError::Exhausted(x)),
                Short::Stopped => Err(SurfaceError::Stopped),
                _ => Ok(reached.lower() > tol),
            },
            Err(_) => Ok(false),
        };
    }
    let (lo, hi) = (interval.min(), interval.max());
    for i in 0..=8_u32 {
        let t = (lo + (hi - lo) * f64::from(i) / 8.0).clamp(lo, hi);
        if s.curve_point_farther_than(curve, t, tol, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How a round ends at two plane end faces.
enum Walls {
    /// On one end face's plane ([`end_plane`]).
    Plane(EndPlane),
    /// On the plane of the supports' side edges, where they have one, beside that cliff's end face
    /// ([`past_smooth_side`]).
    Sides(Option<corner::CapOn>, FaceId),
    /// One edge joins the end faces, and the end is row `BL14h`'s cut by both.
    Cut,
}

/// How the round of `e` ends at `v` between two end faces, one of them a plane; `None` for any other end.
fn walls(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<Walls> {
    // three other edges are the common end, and the cheaper ask (row PF976)
    let two = corner::two_end_faces(body, others, supports);
    let more = match two {
        None if others.len() > 3 => corner::end_faces(body, others, supports),
        _ => None,
    };
    let (middle, ends) = two
        .as_ref()
        .map(|(x, ends)| (std::slice::from_ref(x), *ends))
        .or_else(|| more.as_ref().map(|(m, ends)| (m.as_slice(), *ends)))?;
    // at a round between nets (row PF6955) an end face's plane is its tangent plane at `v`, a
    // net's as a plane's own: the choice asks each face's normal there, as the pin's does
    let net = net_round(body, e, supports);
    let planar = |f: FaceId| is_plane(body, f) || (net && normal_at(body, f, v).is_some());
    if net && tangency_open(body, (v, e), supports, ends) {
        return None;
    }
    let tol = body.resolution().approx().mm();
    let straight =
        supports.iter().all(|&f| planar(f)) && body.edge(e).is_some_and(|g| is_line(g, tol));
    if straight
        && middle.len() == 1
        && let Some(bend) = corner::bend_of(plan, e)
        && let Some((on, cliff)) = past_smooth_side(body, (v, e, bend), supports, ends)
    {
        return Some(Walls::Sides(on, cliff));
    }
    let flat = ends.map(planar);
    // a curved round, or one along a curved support (row PF9632): the pin asks nothing of either,
    // so where faces stand between the two end faces the cliff's plane closes it as it does a round
    // between planes. Where one of two planes holds the other's side edge the end is the crease
    // trim's ([`plane_over_side`])
    let curved = |normals: [Option<Vec3>; 2]| -> Option<Walls> {
        if middle.len() < 2 || plane_over_side(body, plan.corner(v)?, supports).is_some() {
            return None;
        }
        curved_on_cliff(body, plan, (v, e), middle, (supports, ends), normals).map(Walls::Plane)
    };
    match flat {
        [true, true] => {}
        // one end face curved (row LB54): its tangent plane at `v` stands in for its plane
        // in [`end_plane`]'s choice, and the end is capped there only on the planar one;
        // any other end is the free cap's, as before
        [true, false] | [false, true] => {
            let bent = if flat[0] { ends[1] } else { ends[0] };
            let normals = ends.map(|f| {
                if f == bent {
                    tangent_outward(body, f, v, side_on(body, others, supports, f))
                } else {
                    outward_at(body, f, v)
                }
            });
            let on = if straight {
                end_plane(body, plan, (v, e), middle, supports, ends, normals)
            } else if net {
                None
            } else if let Some(Walls::Plane(on)) = curved(normals) {
                Some(on)
            } else {
                None
            }?;
            return (on.face != bent).then_some(Walls::Plane(on));
        }
        [false, false] => return None,
    }
    let normals = ends.map(|f| outward_at(body, f, v));
    if !straight && !net {
        return curved(normals);
    }
    match straight
        .then(|| end_plane(body, plan, (v, e), middle, supports, ends, normals))
        .flatten()
    {
        Some(on) => Some(Walls::Plane(on)),
        None => (middle.len() == 1).then_some(Walls::Cut),
    }
}

/// The plane of both side edges, and the cliff's end face, at the end `v` of the blend of `e` (of
/// bend `bend`), where one support runs on smoothly into a curved wall and the other stops at a cliff's
/// flat end face (row `PF14202`): the foot of a wall whose upright corner is round, where a chamfer along
/// the floor's side took the floor off exactly up to that round. `None` for any other end.
///
/// The cliff's end face falls away under the blend, and the curved wall only touches it, so neither face
/// ends the blend past the vertex. The cliff's plane carried on above the floor would end it, but short of
/// the vertex: it takes a corner off what the floor carries. The supports end at the vertex, each
/// along its own side edge, and the blend ends with them, as it does where the floor goes on beside the round
/// by any width ([`EndKind::AtSmooth`]). The pin ends it there too (`make_nx1_corner_topology`, its
/// `seam_side`, and `square_end_past_seam`).
///
/// **No plane** holds the side edges where one is no line (the edge of a wall with a draft whose corner arc
/// leaves the front at an angle: a plane cuts a cone there), or where the two span one along the edge itself.
/// Such an end is this one all the same, and is told from the others by its cliff's face alone: what the
/// end faces would cut takes the same corner off. Only where both are lines and the smooth one runs in the
/// cliff's own plane is the end read as any other; a curve that leaves in that plane need not stay in it.
///
/// **Smooth** is the pin's tangency, as in [`end_plane`]. A flat end face past a shallow crease (row
/// `PF963`) keeps the cliff's plane, as in the pin. So do side edges that leave the vertex away from the blend.
fn past_smooth_side(
    body: &Brep,
    (v, e, bend): (VertexId, EdgeId, Bend),
    supports: [FaceId; 2],
    ends: [FaceId; 2],
) -> Option<(Option<corner::CapOn>, FaceId)> {
    let tol = body.resolution().approx().mm();
    let sides = side_edges(body, v, e, supports)?;
    let mut smooth = [false; 2];
    let mut normals = [Vec3::Z; 2];
    for ((((s, end), (side, tau)), smooth), normal) in supports
        .into_iter()
        .zip(ends)
        .zip(sides)
        .zip(&mut smooth)
        .zip(&mut normals)
    {
        let on = outward_at(body, s, v)?;
        let n = tangent_outward(body, end, v, Some(side))?;
        *normal = n;
        *smooth = on.cross(n).length() <= corner::PIN_TANGENCY_SIN && on.dot(n) > 0.0;
        // the side edge may be a curve, which [`into_side`] does not read between planes
        let across = into_support(body, s, side, v)?.dot(n);
        let cliff = on.cross(n).length() > corner::PIN_TANGENCY_SIN
            && match bend {
                Bend::Convex => across > 0.0,
                Bend::Concave => across < 0.0,
            };
        if !(*smooth || cliff) || !(tau.dot(into_support(body, s, e, v)?) > ALONG) {
            return None;
        }
    }
    // the curved wall, the cliff's end face with its normal, and the way the smooth side edge leaves
    let (wall, (cliff, off), along) = match smooth {
        [true, false] => (ends[0], (ends[1], normals[1]), sides[0].1),
        [false, true] => (ends[1], (ends[0], normals[0]), sides[1].1),
        _ => return None,
    };
    // perf: a net's control points read last, only where the directions agree
    if is_flat(body, wall) || !is_flat(body, cliff) {
        return None;
    }
    let out = -leaving(body, e, v)?;
    let mut lines = true;
    for (side, _) in sides {
        lines &= is_line(body.edge(side)?, tol);
    }
    let n = sides[0]
        .1
        .cross(sides[1].1)
        .normalized()
        .filter(|_| lines)
        .map(scx_num::math::UnitVec3::as_vec)
        .map(|n| if n.dot(out) < 0.0 { -n } else { n });
    let on = match n {
        Some(n) if n.cross(out).length() <= corner::FLUSH => Some(corner::CapOn::Square),
        Some(n) if n.dot(out) > ALONG => Some(corner::CapOn::Tangent(n)),
        _ if lines && along.dot(off).abs() <= corner::FLUSH => return None,
        _ => None,
    };
    Some((on, cliff))
}

/// The end plane ([`cliff_and_same`]) of a round along a curved edge or a curved support, `ends` two
/// planes of outward `normals` with faces between them (row `PF9632`: the end of a hollow groove
/// floor under a wall that stands along the floor's flat start). Each support is read by its tangent
/// plane at `v`, which is what the pin's convexity test reads. `None` for two sides that are both
/// cliffs or neither.
fn curved_on_cliff(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    middle: &[EdgeId],
    (supports, ends): ([FaceId; 2], [FaceId; 2]),
    normals: [Option<Vec3>; 2],
) -> Option<EndPlane> {
    let bend = corner::bend_of(plan, e)?;
    let normals = [normals[0]?, normals[1]?];
    let [a, b] = side_edges(body, v, e, supports)?;
    let read = |s: FaceId, (side, _): (EdgeId, Vec3), n: Vec3| -> Option<[bool; 2]> {
        let on = tangent_outward(body, s, v, Some(side))?;
        let sharp = on.cross(n).length() > corner::PIN_TANGENCY_SIN;
        let across = into_tangent(body, s, side, v, on)?.dot(n);
        let cliff = match bend {
            Bend::Convex => across > 0.0,
            Bend::Concave => across < 0.0,
        };
        // a side that runs on smoothly over a fold back on itself closes nothing ([`end_plane`])
        (sharp || on.dot(n) > 0.0).then_some([sharp && !cliff, sharp])
    };
    let [same0, sharp0] = read(supports[0], a, normals[0])?;
    let [same1, sharp1] = read(supports[1], b, normals[1])?;
    let out = -leaving(body, e, v)?;
    cliff_and_same(
        (middle, ends, normals),
        ([same0, same1], [sharp0, sharp1]),
        out,
        [a.1, b.1],
    )
}

/// The unit direction into the face `s` at its vertex `v` from its edge `e`, square to the edge in
/// the tangent plane there, `on` the face's outward normal: [`into_support`] for any surface.
fn into_tangent(body: &Brep, s: FaceId, e: EdgeId, v: VertexId, on: Vec3) -> Option<Vec3> {
    let f = body.face(s)?;
    let n = if f.shell(FaceSide::Front).region().is_solid() {
        -on
    } else {
        on
    };
    let mut uses = f.uses().filter(|u| u.edge().id() == e);
    let (Some(u), None) = (uses.next(), uses.next()) else {
        return None;
    };
    let off = leaving(body, e, v)?;
    let way = if u.end().id() == v { -off } else { off };
    n.cross(way)
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
}

/// The edge of `others` between the end face `f` and a support: its side edge.
fn side_on(body: &Brep, others: &[EdgeId], supports: [FaceId; 2], f: FaceId) -> Option<EdgeId> {
    others.iter().copied().find(|&y| {
        body.edge(y).is_some_and(|y| {
            y.fins().any(|fin| fin.face == f) && y.fins().any(|fin| supports.contains(&fin.face))
        })
    })
}

/// The unit outward normal of the curved face `f` at its vertex `v` (away from the solid): its
/// surface's normal at the vertex's foot on it. `None` where the foot is not found.
///
/// **At a cone's apex** (row PF3160: an earlier chamfer's cone ending at the vertex) the
/// surface has no normal, and the normal is the one the face has as it reaches the vertex
/// along its side edge `side`: every curve on a cone that reaches the apex does so along a
/// ruling, and the cone's normal is the same at every point of a ruling past the apex, so the
/// ruling the side edge leaves along gives it, read at a point of that ruling one edge chord
/// from the apex. `None` with no side edge.
fn tangent_outward(body: &Brep, f: FaceId, v: VertexId, side: Option<EdgeId>) -> Option<Vec3> {
    // perf: one inversion, only at a crowded end beside a curved end face (row LB54)
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    tangent_outward_by(body, f, v, side, &mut budget, &stop)
        .ok()
        .flatten()
}

/// [`tangent_outward`] under the caller's `budget` and `stop` (row `PF6272`): `Ok(None)` where
/// the foot is not found or no normal is read there.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub(crate) fn tangent_outward_by(
    body: &Brep,
    f: FaceId,
    v: VertexId,
    side: Option<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, SurfaceError> {
    let (Some(face), Some(vertex)) = (body.face(f), body.vertex(v)) else {
        return Ok(None);
    };
    let at = vertex.point();
    let s = face.surface();
    let tol = body.resolution().approx().mm();
    let near = match s {
        Surface::Cone(c) if (c.pole().point - at).length() <= tol => {
            let Some(g) = side.and_then(|y| body.edge(y)) else {
                return Ok(None);
            };
            let chord = (g.end().point() - g.start().point()).length();
            let Some(d) = leaving(body, g.id(), v) else {
                return Ok(None);
            };
            at + d * chord
        }
        _ => at,
    };
    let foot = match s.invert(near, None, None, budget, stop) {
        Ok(found) => found.into_foot(),
        Err(SurfaceError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(SurfaceError::Stopped),
        Err(_) => return Ok(None),
    };
    if (s.point(foot.at) - near).length() > tol {
        return Ok(None);
    }
    let Some(n) = s.normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = n.as_vec();
    Ok(Some(if face.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    }))
}

/// The end face whose plane closes the round of `e` at its end `v`, where two plane end faces
/// `ends` meet there along the edge `middle`, or with faces between them along the edges
/// `middle` (row `PF976`), and neither side edge lies along the other's end face (row
/// `PF922`); `None` where the end is row `BL14h`'s cut by both.
///
/// **Where.** `e` meets at `v` a side edge where each support ends on its end face, and the
/// edges `middle` running from one end face to the other. Both side edges are cliffs (they bend against `e`, by more than the pin's
/// tangency) or one is and the other bends against `e` by less (row `PF963`), and neither
/// leaves `v` within the pin's tangency of the plane of the other's end face. There the pin (`finish_nx1_end`) closes the round on one end face and runs the
/// other support's rail on to that face's plane (`rail_ends_on_end_face`); at every other
/// such end it ends that rail on its own side edge.
///
/// **One cliff.** The cliff's end face. A side that runs on into its end face within the
/// pin's tangency is smooth to it, and bends as the round does (WR-600): the round is closed
/// on the end face at the cliff's edge (`make_nx1_corner_topology`), in whatever order the
/// vertex's edges come. Both sides smooth keep the cut by both.
///
/// **Two cliffs.** The face squarer to the round: the larger cosine between `e`'s direction and a
/// face's normal. That is the measure of the pin's own `squarest_end_face` (the blended
/// tangent against the normal of the side and middle edges' tangents, which lie in the end
/// face), though not the pin's choice here: the pin never asks it at such an end and takes
/// the first of the two in the order of the vertex's edges, so its body depends on that
/// order (`docs/12-solidcore-bugs.md`). The measure does not: a body and its mirror image
/// get the same solid.
///
/// **A cliff and a side of the round's convexity** (row PF3985). Where faces stand between the
/// two end faces, one side a cliff and the other sharp and bending as the round does: the
/// cliff's end face ([`cliff_and_same`], the pin's choice), however the side edges leave.
///
/// **Reached on the face** (row PF7168). The face is taken only where the rail on the other
/// support reaches its plane on that support: where the other side edge ends beyond the plane.
/// Where it ends short of the plane (both end faces lean in over the round), the rail leaves its
/// support across that edge first and the plane closes nothing. Then no end face's plane closes
/// the end: with faces between the two the cap is on the plane through both side edges
/// ([`side_lines`]), as where a side edge leaves by less than the tangency.
///
/// **A flush overhang** (row PF13148). Where the other end face carries a support's own plane on, the
/// support's end face, whatever the side edges leave by ([`flush_overhang`]).
///
/// **A tie** has no squarer face, and is row `BL14h`'s cut by both, which treats the two
/// alike. Two measures tie where they differ by no more than their rounding. The directions
/// are differences of points of coordinates up to `c` over edges of length `l` or more, each
/// point off by half a unit of rounding in each coordinate, so a direction is off by up to
/// `2 eps c / l`, and by `4 eps` more from its scaling to a unit vector; a normal is off as
/// the edges it spans are. One measure is a product of two such, off by twice that and
/// `2 eps` of its sum; the two measures together by less than `32 eps (1 + c / l)`.
pub(crate) fn end_plane(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    middle: &[EdgeId],
    supports: [FaceId; 2],
    ends: [FaceId; 2],
    normals: [Option<Vec3>; 2],
) -> Option<EndPlane> {
    let bend = corner::bend_of(plan, e)?;
    let [s0, s1] = supports;
    let [f0, f1] = ends;
    let others = plan.corner(v)?.others();
    let side = |s: FaceId| {
        others.iter().copied().find(|&y| {
            !middle.contains(&y)
                && body
                    .edge(y)
                    .is_some_and(|y| y.fins().any(|fin| fin.face == s))
        })
    };
    let sides = [side(s0)?, side(s1)?];
    let net = net_round(body, e, supports);
    let normals = [normals[0]?, normals[1]?];
    let mut sharp = [false; 2];
    let mut same = [false; 2];
    for ((((s, side), n), sharp), same) in supports
        .into_iter()
        .zip(sides)
        .zip(normals)
        .zip(&mut sharp)
        .zip(&mut same)
    {
        let on = outward_at(body, s, v)?;
        *sharp = on.cross(n).length() > corner::PIN_TANGENCY_SIN;
        // a side within the pin's tangency bends as the round does (the doc's "one cliff"),
        // whatever the sign of its near-zero bend: a tangent side reads zero, its sign the
        // rounding's (row PF3160)
        let across = into_side(body, s, side, v, net)?.dot(n);
        let cliff = !*sharp
            || match bend {
                Bend::Convex => across > 0.0,
                Bend::Concave => across < 0.0,
            };
        // a sharp side that bends as the round does (the pin's `same`): the doc's "a cliff
        // and a side of the round's convexity", read below
        *same = *sharp && !cliff;
        if !*same && !(cliff && (*sharp || on.dot(n) > 0.0)) {
            return None;
        }
    }
    let out = -leaving(body, e, v)?;
    let taus = [leaving(body, sides[0], v)?, leaving(body, sides[1], v)?];
    if same == [false, false]
        && middle.len() == 1
        && let Some((on, _)) = flush_overhang(
            body,
            (v, bend),
            (supports, ends),
            (normals, taus),
            (out, plan.stops_at(e, v)),
        )
    {
        return Some(on);
    }
    if same != [false, false] {
        return cliff_and_same((middle, ends, normals), (same, sharp), out, taus);
    }
    let by = |cosines| squarer(body, &[&[e, sides[0], sides[1]], middle].concat(), cosines);
    let (face, n) = if closes_on_first(sharp, (normals, taus), out, by)? {
        (f0, normals[0])
    } else {
        (f1, normals[1])
    };
    Some(EndPlane {
        face,
        out: if n.dot(out) < 0.0 { -n } else { n },
    })
}

/// Which of two end faces closes an end between two cliffs, or a cliff and a smooth side, by the rules of [`end_plane`]: whether the
/// first. `None` where neither does, and the end is cut by both. `by` is the squarer of the two, by their cosines.
fn closes_on_first(
    sharp: [bool; 2],
    (normals, taus): ([Vec3; 2], [Vec3; 2]),
    out: Vec3,
    by: impl FnOnce([f64; 2]) -> Option<bool>,
) -> Option<bool> {
    let leaves = |n: Vec3, tau: Vec3| !(n.dot(tau).abs() > corner::PIN_TANGENCY_SIN);
    if leaves(normals[0], taus[1]) || leaves(normals[1], taus[0]) {
        return None;
    }
    let [a, b] = normals.map(|n| n.dot(out));
    let on_first = match sharp {
        [true, false] => true,
        [false, true] => false,
        [true, true] => by([a.abs(), b.abs()])?,
        [false, false] => return None,
    };
    let (n, along, other) = if on_first {
        (normals[0], a, taus[1])
    } else {
        (normals[1], b, taus[0])
    };
    // the other side edge ends short of the plane: the rail leaves its support before it. The
    // sign is no rounding's, for the edge leaves the plane by more than the tangency (`leaves`)
    ((n.dot(other) > 0.0) == (along > 0.0)).then_some(on_first)
}

/// Whether the blend's own end is cut by both of two flat walls that it ends at, with no other face between them, as
/// [`end_plane`] reads them: both stand off their supports by more than the tangency. `edges` are the blended edge, the two side
/// edges and the one between the walls; `normals`, `taus` and `out` as there.
pub(crate) fn cut_by_both(
    body: &Brep,
    edges: [EdgeId; 4],
    (normals, taus): ([Vec3; 2], [Vec3; 2]),
    out: Vec3,
) -> bool {
    let by = |cosines| squarer(body, &edges, cosines);
    closes_on_first([true; 2], (normals, taus), out, by).is_none()
}

/// The end face that closes a round's end beside a flush overhang (row `PF13148`): one support, the
/// landing, stops at its end face, and the other end face carries the landing's plane on, facing the
/// other way, under a wall that runs on past the vertex (the foot of a step longer than the plate it
/// stands on). The round ends on the landing's end face, whose plane both rails reach. Cut by both
/// end faces, its section would run on over the underside, which lies along the landing's rail and
/// closes nothing, to the overhang's far end.
///
/// `normals` are the end faces' outward ones at the vertex, `taus` the side edges' directions
/// leaving it, both in the order of `supports`, and `out` the round's edge's direction out through
/// the vertex.
///
/// **What is asked.** The underside is flat ([`is_flat`]) and its plane is the landing's within the
/// pin's tangency, that angle included wherever the part stands ([`crate::chain::within_tangency`]), and the wall's side edge runs on through the plane of the landing's end face, off
/// it by more than that tangency. Nothing is asked of the faces' kind, nor whether the edges and
/// faces are square to one another: a net, a leaning wall and a leaning end are read alike. The pin's
/// bodies (`finish_nx1_end`) end on the landing's end face there too.
///
/// An underside that sinks from the vertex, away from the round, is taken at any angle: for a cut,
/// `bend` convex, the same edge of the cavity such a part leaves.
///
/// One that rises by more than the tangency (row `PF13257`) is taken only of an end that `stops`
/// ([`Plan::stops_at`]), beside a flat end face of the landing, and the answer says so. There it is taken
/// at any angle too, where the landing's end face, carried on, does not end the round short of its edge's
/// end ([`ends_short`]): the round stops where the edge does. By every other style it runs on past the
/// vertex until the underside's plane, or the step's far end, closes it. Where the end face does lean back over the round, the end is
/// [`end_plane`]'s other rules': a round down a rib's sloping end, the block's front leaning back from it
/// by the slope's own angle, ends on the top of the block. Where each end face could close the round by
/// this, neither is chosen here, for the choice would be the supports' order.
///
/// Whether the round's supports reach the plane clear of the body is the cap's own proof.
fn flush_overhang(
    body: &Brep,
    (v, bend): (VertexId, Bend),
    (supports, ends): ([FaceId; 2], [FaceId; 2]),
    (normals, taus): ([Vec3; 2], [Vec3; 2]),
    (out, stops): (Vec3, bool),
) -> Option<(EndPlane, bool)> {
    let [n0, n1] = normals;
    let [t0, t1] = taus;
    let [s0, s1] = supports;
    let [f0, f1] = ends;
    let at = [(s0, (f0, n0), (f1, n1), t1), (s1, (f1, n1), (f0, n0), t0)];
    let read = at.map(|(landing, (face, n), (under, back), along)| {
        let up = outward_at(body, landing, v)?;
        let faces_away = back.dot(up) < 0.0;
        let flush = faces_away && crate::chain::within_tangency(back, -up);
        // the wall's side edge leaves the vertex on the side of the landing's plane the round does
        // not lie on (below it for a fill, above it for a cut): the underside bounds nothing of the
        // round there, however steeply it sinks, and a cut by it as well would hang the round there
        let side = along.dot(up);
        let sinks = faces_away
            && match bend {
                Bend::Concave => side < 0.0,
                Bend::Convex => side > 0.0,
            };
        let reach = n.dot(along);
        let ahead = n.dot(out);
        let level = flush || sinks;
        (faces_away
            && reach.abs() > corner::PIN_TANGENCY_SIN
            && (reach > 0.0) == (ahead > 0.0)
            && (level || (stops && !ends_short(n, along, out)))
            // perf: a net's control points read last, only where the directions agree
            && is_flat(body, landing)
            && is_flat(body, under)
            && (level || is_flat(body, face)))
        .then(|| {
            let on = EndPlane {
                face,
                out: if ahead < 0.0 { -n } else { n },
            };
            (level, on)
        })
    });
    match read {
        [Some((true, on)), _] | [_, Some((true, on))] => Some((on, false)),
        [Some((_, on)), None] | [None, Some((_, on))] => Some((on, true)),
        _ => None,
    }
}

/// Whether the plane of normal `n` through a round's end, carried on over the wall beside it, ends the
/// round short of its edge's end there, by more than the pin's tangency. `out` is the edge's direction
/// out through the vertex and `along` that of the wall's side edge leaving it, which span the wall's
/// plane: the two planes meet in a line, and it leans back from the wall's direction square to the edge.
fn ends_short(n: Vec3, along: Vec3, out: Vec3) -> bool {
    let (reach, ahead) = (n.dot(along), n.dot(out));
    let line = (along * ahead - out * reach) * if ahead < 0.0 { -1.0 } else { 1.0 };
    let square = along - out * along.dot(out);
    line.dot(out) < 0.0 && !crate::chain::within_tangency(line, square)
}

/// Whether a face lies on one plane: a plane, or a net within the approximation tolerance of its
/// tangent plane ([`near_plane`]).
fn is_flat(body: &Brep, f: FaceId) -> bool {
    is_plane(body, f)
        || body
            .face(f)
            .is_some_and(|x| near_plane(x, body.resolution().approx().mm()).is_some())
}

/// The plane of a flat face ([`is_flat`]): its own, or for a net the one through `at` of normal `n`.
pub(crate) fn flat_plane(
    body: &Brep,
    f: FaceId,
    at: Point3,
    n: Vec3,
) -> Option<scx_surface::Plane> {
    if let Surface::Plane(p) = body.face(f)?.surface() {
        return Some(*p);
    }
    scx_num::frame::Frame::toward_first(at, n, &[Vec3::X, Vec3::Y, Vec3::Z])
        .map(scx_surface::Plane::new)
}

/// The units of work to read the nets of `faces` for [`is_flat`], a unit for each [`BLOCK`] of their
/// control points and one a face.
fn flat_work(body: &Brep, faces: impl IntoIterator<Item = FaceId>) -> usize {
    faces
        .into_iter()
        .filter_map(|f| match body.face(f)?.surface() {
            Surface::Nurbs(net) => Some(1 + net.points().points().len().div_ceil(BLOCK)),
            _ => Some(1),
        })
        .sum()
}

/// The end of a round read for a flush overhang ([`held_at_overhang`]).
#[derive(Debug, Clone, Copy)]
enum Overhang {
    /// None there.
    Not,
    /// The landing's end face is flat and holds nothing: its plane closes the end ([`walls`]).
    Flat,
    /// The same, where the underside rises and the blend stops all the same: the underside, and that
    /// plane.
    Rises { under: FaceId, on: EndPlane },
    /// The landing's end face is curved, the surface the round is cut by, the rail on the wall run
    /// on to it.
    Curved(Held),
}

/// What holds the end of the round of `e` at `v` beside a flush overhang ([`flush_overhang`], row
/// `PF13148`). The underside never holds the end: a net's surface holds the landing's side edge
/// only as the plane it lies on does, along the landing.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`], from reading a curved end face's normal and the
/// nets' control points.
fn held_at_overhang(
    body: &Brep,
    (v, e, mine): (VertexId, EdgeId, Bend),
    others: &[EdgeId],
    supports: [FaceId; 2],
    stops: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Overhang, PlanError> {
    let (Some((_, ends)), Some(sides), Some(back)) = (
        corner::two_end_faces(body, others, supports),
        side_edges(body, v, e, supports),
        leaving(body, e, v),
    ) else {
        return Ok(Overhang::Not);
    };
    let mut meter = Meter { budget, stop };
    match meter.pay(flat_work(body, supports.into_iter().chain(ends))) {
        Ok(()) => {}
        Err(Halt::Stopped) => return Err(PlanError::Stopped),
        Err(Halt::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
    }
    let mut normals = [Vec3::ZERO; 2];
    for (n, &f) in normals.iter_mut().zip(&ends) {
        let read = if let Some(read) = outward_at(body, f, v) {
            Some(read)
        } else {
            let side = side_on(body, others, supports, f);
            match tangent_outward_by(body, f, v, side, budget, stop) {
                Ok(read) => read,
                Err(SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(PlanError::Stopped),
                Err(_) => None,
            }
        };
        let Some(read) = read else {
            return Ok(Overhang::Not);
        };
        *n = read;
    }
    let taus = sides.map(|(_, tau)| tau);
    let found = flush_overhang(
        body,
        (v, mine),
        (supports, ends),
        (normals, taus),
        (-back, stops),
    );
    let Some((on, rises)) = found else {
        return Ok(Overhang::Not);
    };
    let face = on.face;
    if rises {
        let [first, second] = ends;
        let under = if face == first { second } else { first };
        return Ok(Overhang::Rises { under, on });
    }
    if is_flat(body, face) {
        return Ok(Overhang::Flat);
    }
    let [(first, _), (second, _)] = sides;
    let (side, wall) = if face == ends[0] {
        (first, supports[1])
    } else {
        (second, supports[0])
    };
    Ok(Overhang::Curved(Held {
        face,
        sides: [Some(side), None],
        on: wall,
        meets: wall,
    }))
}

/// Where the blend of the straight edge `e` (of bend `mine`), between two flat supports, ends under an
/// overhang whose underside rises by more than the tangency from the end `v`, `others` the vertex's other
/// edges ([`flush_overhang`], row `PF13257`): the underside, and the plane a blend that stops ends on.
/// `None` at any other end.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
// perf: PF13257: an end where three other edges meet alone: the edge's poles, its faces' normals, the nets' points and
// their loops, once
pub(crate) fn under_rising(
    body: &Brep,
    at: (VertexId, EdgeId, Bend),
    others: &[EdgeId],
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, EndPlane)>, PlanError> {
    match straight_on_flats(body, at.1, others, supports, &mut Meter { budget, stop }) {
        Ok(true) => {}
        Ok(false) => return Ok(None),
        Err(Halt::Stopped) => return Err(PlanError::Stopped),
        Err(Halt::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
    }
    Ok(
        match held_at_overhang(body, at, others, supports, true, budget, stop)? {
            Overhang::Rises { under, on } => Some((under, on)),
            _ => None,
        },
    )
}

/// Whether `e` is straight between two flat `supports`, with two end faces past them round the `others` at
/// its end ([`under_rising`]). Everything [`held_at_overhang`] reads of the loops of those four faces is paid
/// for here ([`pay_loops`]), a face's before its first read; their nets' points it pays for itself.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn straight_on_flats(
    body: &Brep,
    e: EdgeId,
    others: &[EdgeId],
    supports: [FaceId; 2],
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    meter.unit()?;
    let (Some((_, ends)), Some(edge)) =
        (corner::two_end_faces(body, others, supports), body.edge(e))
    else {
        return Ok(false);
    };
    if !is_line_paid(edge, body.resolution().approx().mm(), meter)? {
        return Ok(false);
    }
    meter.pay(flat_work(body, supports))?;
    for f in supports {
        pay_loops(body, f, meter)?;
        if !is_flat(body, f) {
            return Ok(false);
        }
    }
    for f in ends {
        pay_loops(body, f, meter)?;
    }
    Ok(true)
}

/// Pays for the walks of the loops of a net's face, each hole's too, that [`is_flat`] and [`normal_at`] make: a
/// unit for each use and each stored point of its image, then what the face's box and its reach past the net
/// take ([`scx_brep::Face::net_cover_past_within`]). Nothing for any other face.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn pay_loops(body: &Brep, f: FaceId, meter: &mut Meter<'_>) -> Result<(), Halt> {
    if let Some(face) = body.face(f) {
        face.net_cover_past_within(|n| meter.pay(usize::try_from(n).unwrap_or(usize::MAX)))?;
    }
    Ok(())
}

/// The end plane where one side edge is a cliff and the other a sharp edge of the round's own
/// convexity (row PF3985; the doc's "a cliff and a side of the round's convexity" of
/// [`end_plane`]), with faces standing between the two end faces (`middle` of two edges or
/// more): the cliff's end face, its plane closing the round. That is the pin's
/// `finish_nx1_end` where the side edges share no face at a vertex of more than three edges and
/// one side is of the round's convexity (`same`): it ends the round on the cliff's end face,
/// and the rail on the other support runs to that face's plane (its cap edge along the support
/// and the plane, `OnExtendEdge`). The pin first refuses a side that leaves the vertex along
/// the round's edge within its tangency (`cusp_side_edge`: the face between them comes to a
/// point, so there is no cap), and so does this. `None` there, where both sides are of the
/// round's convexity, and where one middle edge joins the end faces, which stays row
/// `BL14h`'s cut by both.
///
/// `out` is the round's edge's direction out through the vertex, `taus` the side edges'
/// tangents leaving it, `sharp` whether each side edge is sharp (not tangent to its end face).
fn cliff_and_same(
    (middle, ends, normals): (&[EdgeId], [FaceId; 2], [Vec3; 2]),
    (same, sharp): ([bool; 2], [bool; 2]),
    out: Vec3,
    taus: [Vec3; 2],
) -> Option<EndPlane> {
    if middle.len() < 2 {
        return None;
    }
    let cliff = match same {
        [false, true] => 0,
        [true, false] => 1,
        _ => return None,
    };
    // `out` points away from the edge, the side tangents away from the vertex along their
    // edges: a cusp side runs back along the edge, against `out`; a side smooth to its end
    // face is no cusp (the pin passes over a tangential side edge use)
    if taus
        .iter()
        .zip(sharp)
        .any(|(tau, sharp)| sharp && -tau.dot(out) >= corner::PIN_TANGENCY_COS)
    {
        return None;
    }
    let (face, n) = (*ends.get(cliff)?, *normals.get(cliff)?);
    Some(EndPlane {
        face,
        out: if n.dot(out) < 0.0 { -n } else { n },
    })
}

/// Whether the first of two end faces is the squarer by its measure, of `[a, b]`; `None` at a
/// tie ([`end_plane`]). `edges` are the vertex's.
fn squarer(body: &Brep, edges: &[EdgeId], [a, b]: [f64; 2]) -> Option<bool> {
    let mut reach = 0.0_f64;
    let mut short = f64::INFINITY;
    for &id in edges {
        let g = body.edge(id)?;
        let [p, q] = [g.start().point(), g.end().point()];
        short = short.min((q - p).length());
        for c in [p, q] {
            reach = reach.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
        }
    }
    let tie = 32.0 * f64::EPSILON * (1.0 + reach / short);
    ((a - b).abs() > tie).then_some(a > b)
}

/// Whether `cap`, the end of the round of `e`, is the body's boundary: every spoke that is no
/// edge clear of its support's other edges, and every face near the cap's triangle proved
/// clear of it (the module docs).
///
/// A cap on an end face's plane across which a step face's wall runs ([`step`], row
/// `PF3985`) is proved by its two parts instead: every face clear of each, but the step face,
/// which covers the part on its side.
///
/// Where the wall is an arc ([`ArcWall`], row `PF4315`), the step face and the wall's other
/// face are proved by their edges instead of by the part on the cliff's side, whose chord
/// the arc bulges past: each meets the triangle by no edge but the wall (the step face
/// keeps its spoke's edge on the triangle's side), so within the triangle the step face lies
/// on its side of the arc, which covers the part on the step's side and the arc's lens, and
/// the wall's other face, a cylinder about the arc's axis, meets the cap's plane in the arc
/// only.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped, as for every proof below it: the
/// faces, their cells and each scan over a region's sides or a curve's points are paid for.
fn proved(body: &Brep, e: EdgeId, cap: &Cap, meter: &mut Meter<'_>) -> Result<bool, Halt> {
    proved_by(body, e, cap, cap.on.is_some(), meter)
}

/// [`proved`], `bounded` whether a face is proved clear within its edges too: a cap on an end
/// face's plane, which another end face's surface crosses past the face. A cap with a spoke along
/// a curve is proved over the hull of its spokes ([`Footprint`], row `PF7662`), any other over its
/// triangle.
fn proved_by(
    body: &Brep,
    e: EdgeId,
    cap: &Cap,
    bounded: bool,
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let Some(bows) = bows(body, cap, meter)? else {
        return Ok(false);
    };
    let region = if bows.iter().any(Option::is_some) {
        Footprint::of(body, cap, &bows, meter)?
    } else {
        None
    };
    proved_over(body, e, cap, bounded, (&bows, region.as_ref()), meter)
}

/// [`proved_by`] with the spokes' curves `bows` and, where one is curved, the region they bound
/// (`None` where it is not read, and nothing is proved over it).
fn proved_over(
    body: &Brep,
    e: EdgeId,
    cap: &Cap,
    bounded: bool,
    (bows, region): (&[Option<Bow>; 2], Option<&Footprint>),
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    if bows.iter().any(Option::is_some) {
        return match region {
            Some(region) if spokes_alone(body, e, cap, bounded, bows, meter)? => {
                region.clear(body, meter)
            }
            _ => Ok(false),
        };
    }
    let chained = cap
        .spokes
        .iter()
        .any(|s| matches!(s.kind, SpokeKind::Chain { .. }));
    let Some(tri) = triangle(body, e, cap, bounded, bows, meter)? else {
        return Ok(false);
    };
    let Some((host, parts, arc)) = step(body, cap, &tri) else {
        // a chained spoke's cap is built only across a step's wall (row PF4356)
        return if chained {
            Ok(false)
        } else {
            clear(body, &tri, bounded, meter)
        };
    };
    let (Some((cliff, under)), Some(bx)) = (
        parts.split_first(),
        Extent3d::hull([tri.o, tri.feet[0], tri.feet[1]]),
    ) else {
        return Ok(false);
    };
    for f in body.faces_meeting(bx) {
        meter.unit()?;
        let id = f.id();
        let held = match arc {
            Some(w) if id == host => {
                let skip = |g: scx_brep::Edge<'_>| w.holds(g, tri.tol);
                tri.edges_off_but(f, bx, &skip)
                    && under.iter().all(|b| b.covered_by_but(f, bx, &skip))
            }
            Some(w) if id == w.face => {
                tri.edges_off_but(f, bx, &|g: scx_brep::Edge<'_>| w.holds(g, tri.tol))
            }
            // another face with an edge on the wall's circle (the cap's end face
            // beyond the vertex): that edge is off both parts
            Some(w) => {
                let skip = |g: scx_brep::Edge<'_>| w.holds(g, tri.tol);
                let mut held = true;
                for t in &parts {
                    held = held
                        && (clear_one(f, t, true, bx, meter)? || t.clear_of_face_but(f, bx, &skip));
                }
                held
            }
            None => {
                let mut held = clear_one(f, cliff, true, bx, meter)?;
                for b in under {
                    held = held
                        && ((id == host && b.covered_by(f, bx))
                            || clear_one(f, b, true, bx, meter)?);
                }
                held
            }
        };
        if !held {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where the cap on an end face's plane `cap` has a split spoke whose next edge's other face
/// is a step face, a plane face flush with the cap, whose other edge at the vertex (its wall)
/// is a line in the cap's plane across the open triangle `tri` and on past the side between
/// the feet (row `PF3985`), or an arc so placed ([`arc_wall`], row `PF4315`): the step face,
/// the triangle's parts either side of the wall (the part on the other spoke's side first,
/// cut at the wall's crossing of the side between the feet, then the step's), and the wall
/// where it is an arc. `None` for any other cap.
///
/// Where the other spoke is chained ([`SpokeKind::Chain`], row `PF4356`, [`on_step`]), the
/// wall is the step face's arc at the short edge's far vertex, which starts on that spoke:
/// the cliff's part is the triangle from there to the crossing and the other foot, the
/// step's the two triangles from the vertex below the wall's chord.
///
/// That is the pin's `finish_nx1_end` for a cliff and a side of the round's convexity
/// ([`cliff_and_same`]): the cap is the cliff's end face extended, and the rail on the other
/// support runs on to that plane (`OnExtendEdge`), where the end face on that side, the step
/// face, lies in the same plane beneath the wall. The round's section then crosses the wall:
/// the cap is the part between the wall and the cliff, built into the end face, and the step
/// face is cut back by the section (the insertion's `step_wall`, the pin's
/// `split_smooth_end_at_step_face`). The two parts are proved as one cap each is: no face
/// meets the open part on the cliff's side, and none but the step face, which covers it,
/// meets the open part on the step's side, so the section bounds what the round takes there.
fn step(
    body: &Brep,
    cap: &Cap,
    tri: &Triangle,
) -> Option<(FaceId, Vec<Triangle>, Option<ArcWall>)> {
    cap.on?;
    let tol = tri.tol;
    let v = cap.vertex;
    // the other spoke's short edge and its far vertex, where it is chained (row PF4356): the
    // step face's wall is at that vertex, its start on the spoke
    let chain = cap.spokes.iter().find_map(|s| match s.kind {
        SpokeKind::Chain { far, .. } => Some((s.next, far)),
        _ => None,
    });
    let [f0, f1] = [tri.flat(tri.feet[0]), tri.flat(tri.feet[1])];
    let mut found = None;
    for (k, s) in cap.spokes.iter().enumerate() {
        if s.kind != SpokeKind::Split {
            continue;
        }
        let Some(host) = body
            .edge(s.next)
            .and_then(|g| g.fins().map(|f| f.face).find(|&f| f != s.face))
        else {
            continue;
        };
        if Some(host) == cap.on || !corner::flush_with(body, host, tri.n) {
            continue;
        }
        let face = body.face(host)?;
        let at = chain.map_or(v, |(_, far)| far);
        let mut walls = face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
            .filter(|g| g.id() != s.next && g.id() != cap.edge)
            .filter(|g| chain.is_none_or(|(short, _)| g.id() != short))
            .filter(|g| g.start().id() == at || g.end().id() == at);
        let (Some(wall), None) = (walls.next(), walls.next()) else {
            return None;
        };
        let from = body.vertex(at)?.point();
        let part = |o: Point3, feet| Triangle { o, feet, ..*tri };
        let [a, b] = tri.feet;
        let (mine, other) = if k == 0 { (a, b) } else { (b, a) };
        // the parts either side of the wall from `from` to its crossing `x`: the cliff's,
        // then the step's (two where the wall starts on the other spoke, row PF4356)
        let parts = |x: Point3| {
            if chain.is_some() {
                vec![
                    part(from, [other, x]),
                    part(tri.o, [x, mine]),
                    part(tri.o, [from, x]),
                ]
            } else {
                vec![part(tri.o, [other, x]), part(tri.o, [x, mine])]
            }
        };
        // an arc for a wall (row PF4315): the pin's `find_step_wall_crossing` takes the
        // wall's curve whatever its kind
        if !is_line(wall, tol) {
            let (x, arc) = arc_wall(body, tri, (at, from), wall, host, k)?;
            if found.is_some() {
                return None;
            }
            let x = tri.o + tri.u * x[0] + tri.w * x[1];
            found = Some((host, parts(x), Some(arc)));
            continue;
        }
        // a line wall from the vertex only
        if chain.is_some() {
            return None;
        }
        let far = if wall.start().id() == v {
            wall.end().point()
        } else {
            wall.start().point()
        };
        if (far - tri.o).dot(tri.n).abs() > tol {
            return None;
        }
        // the wall's line `t d` meets the side between the feet at `f0 + s (f1 - f0)`,
        // strictly between them, and the wall reaches it
        let d = tri.flat(far);
        let g = [f1[0] - f0[0], f1[1] - f0[1]];
        let det = d[0] * -g[1] + g[0] * d[1];
        if !(det.abs() > 0.0) {
            return None;
        }
        let t = (f0[0] * -g[1] + g[0] * f0[1]) / det;
        let at = (d[0] * f0[1] - d[1] * f0[0]) / det;
        let x = [d[0] * t, d[1] * t];
        let side = fmath::hypot(g[0], g[1]);
        if !(t > 0.0
            && at * side > tol
            && (1.0 - at) * side > tol
            && t <= 1.0 + tol / fmath::hypot(x[0], x[1]))
        {
            return None;
        }
        if found.is_some() {
            return None;
        }
        let x = tri.o + tri.u * x[0] + tri.w * x[1];
        found = Some((host, parts(x), None));
    }
    found
}

/// A step face's wall that is an arc ([`arc_wall`], row `PF4315`): the edge, its other face,
/// and its circle's centre, axis and radius.
#[derive(Debug, Clone, Copy)]
struct ArcWall {
    wall: EdgeId,
    face: FaceId,
    centre: Point3,
    axis: Vec3,
    radius: f64,
}

impl ArcWall {
    /// Whether edge `g` is the wall or an arc of the wall's circle: [`arc_wall`] proved that
    /// circle meets the triangle in the wall's piece from the vertex to the crossing only.
    fn holds(&self, g: scx_brep::Edge<'_>, tol: f64) -> bool {
        g.id() == self.wall
            || matches!(
                g.shape(),
                EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if Vec3::from(c.frame().z()).cross(self.axis).length() <= ALONG
                        && (c.frame().origin() - self.centre).length() <= tol
                        && (c.radius().mm() - self.radius).abs() <= tol
            )
    }
}

/// Where the wall of step face `host` at `end` (the vertex, or a chained spoke's far vertex,
/// at `from`, row `PF4356`) is an arc in the triangle's plane whose other face is a cylinder about
/// the arc's axis, of its radius (so that face meets the plane in the arc's circle only), and
/// the circle crosses the triangle's side between the feet once, strictly between them, and
/// its other sides only at `from`: the crossing in the plane's axes, and the wall (row
/// `PF4315`). The arc's piece from `from` to the crossing is under a quarter turn and bulges
/// toward the other spoke's foot (spoke `k` is the step's), so it lies in the part on the
/// cliff's side, the lens between it and its chord the step face's. `None` otherwise.
fn arc_wall(
    body: &Brep,
    tri: &Triangle,
    (end, from): (VertexId, Point3),
    wall: scx_brep::Edge<'_>,
    host: FaceId,
    k: usize,
) -> Option<([f64; 2], ArcWall)> {
    let tol = tri.tol;
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = wall.shape()
    else {
        return None;
    };
    let fr = c.frame();
    let z = Vec3::from(fr.z());
    if tri.n.cross(z).length() > ALONG || (fr.origin() - tri.o).dot(tri.n).abs() > tol {
        return None;
    }
    let face = wall.fins().map(|f| f.face).find(|&f| f != host)?;
    let Surface::Cylinder(cy) = body.face(face)?.surface() else {
        return None;
    };
    let axis = Vec3::from(cy.frame().z());
    let r = c.radius().mm();
    if axis.cross(z).length() > ALONG
        || (fr.origin() - cy.frame().origin()).cross(axis).length() > tol
        || (cy.radius().mm() - r).abs() > tol
    {
        return None;
    }
    let cc = tri.flat(fr.origin());
    // the circle's crossings of the segment from `p` to `q`, as fractions along it
    let roots = |p: [f64; 2], q: [f64; 2]| -> Option<Vec<f64>> {
        let g = [q[0] - p[0], q[1] - p[1]];
        let h = [p[0] - cc[0], p[1] - cc[1]];
        let a = g[0] * g[0] + g[1] * g[1];
        let b = 2.0 * (h[0] * g[0] + h[1] * g[1]);
        let c0 = h[0] * h[0] + h[1] * h[1] - r * r;
        let disc = b * b - 4.0 * a * c0;
        if !(a > 0.0) || disc.is_nan() {
            return None;
        }
        if disc < 0.0 {
            return Some(Vec::new());
        }
        let sq = disc.sqrt();
        let len = a.sqrt();
        Some(
            [(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)]
                .into_iter()
                .filter(|s| *s * len >= -tol && (*s - 1.0) * len <= tol)
                .collect(),
        )
    };
    let o = [0.0, 0.0];
    let start = tri.flat(from);
    let [f0, f1] = [tri.flat(tri.feet[0]), tri.flat(tri.feet[1])];
    // the sides from the vertex: the circle passes through them at the wall's start only
    for f in [f0, f1] {
        let near = |s: &f64| fmath::hypot(s * f[0] - start[0], s * f[1] - start[1]) <= tol;
        if !roots(o, f)?.iter().all(near) {
            return None;
        }
    }
    let side = fmath::hypot(f1[0] - f0[0], f1[1] - f0[1]);
    let [at] = roots(f0, f1)?[..] else {
        return None;
    };
    if !(at * side > tol && (1.0 - at) * side > tol) {
        return None;
    }
    let x = [f0[0] + at * (f1[0] - f0[0]), f0[1] + at * (f1[1] - f0[1])];
    let x3 = tri.o + tri.u * x[0] + tri.w * x[1];
    let scx_num::invert::Inversion::Inside(foot) = c.invert(x3, Some(interval)) else {
        return None;
    };
    if !(foot.distance <= tol) {
        return None;
    }
    let t_v = if wall.start().id() == end {
        interval.min()
    } else {
        interval.max()
    };
    if !((foot.at - t_v).abs() < core::f64::consts::FRAC_PI_2) {
        return None;
    }
    let mid = tri.flat(c.point(0.5 * (foot.at + t_v)));
    let other = if k == 0 { f1 } else { f0 };
    let (bulge, toward) = (side_of(start, x, mid), side_of(start, x, other));
    if !(bulge * toward > 0.0) {
        return None;
    }
    Some((
        x,
        ArcWall {
            wall: wall.id(),
            face,
            centre: fr.origin(),
            axis: z,
            radius: r,
        },
    ))
}

/// Whether face `f`, whose box meets `bx`, is proved clear of `tri` ([`clear`]'s test).
fn clear_one(
    f: scx_brep::Face<'_>,
    tri: &Triangle,
    bounded: bool,
    bx: Extent3d,
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let grow = f.accuracy().map_or(0.0, |x| x.length().mm());
    let whole = match f.surface() {
        s @ Surface::Nurbs(_) => {
            past_end(f).is_some_and(|past| tri.clear_of_whole_net(s, f.uv_box(), grow, past))
        }
        s => tri.clear_of(s, f.uv_box(), grow),
    };
    if whole || (bounded && (tri.clear_of_face(f, bx) || tri.clear_of_flat_net(f))) {
        return Ok(true);
    }
    tri.clear_over_cells(f, meter)
}

/// Whether every face whose box meets `tri`'s box is proved clear of it: its surface, or
/// where `bounded` (a cap on an end face's plane, row `PF922`) the face within its edges too,
/// or else the face over cells of its uv box ([`Triangle::clear_over_cells`], row `PF1291`).
/// The end face not taken stands across the cap there, beyond the vertex, so its plane
/// crosses the triangle while the face does not.
fn clear(body: &Brep, tri: &Triangle, bounded: bool, meter: &mut Meter<'_>) -> Result<bool, Halt> {
    let Some(bx) = Extent3d::hull([tri.o, tri.feet[0], tri.feet[1]]) else {
        return Ok(false);
    };
    for f in body.faces_meeting(bx) {
        meter.unit()?;
        if !clear_one(f, tri, bounded, bx, meter)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The cap's triangle, once each spoke that is no edge is clear of its support's other
/// edges ([`spokes_alone`]); `None` too where a spoke bends out of it (`bows`, [`bows`]).
fn triangle(
    body: &Brep,
    e: EdgeId,
    cap: &Cap,
    bounded: bool,
    bows: &[Option<Bow>; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<Triangle>, Halt> {
    if bows.iter().any(Option::is_some) || !spokes_alone(body, e, cap, bounded, bows, meter)? {
        return Ok(None);
    }
    let Surface::Plane(p) = &cap.plane else {
        return Ok(None);
    };
    let frame = p.frame();
    Ok(Some(Triangle {
        o: cap.point,
        n: Vec3::from(frame.z()),
        u: Vec3::from(frame.x()),
        w: Vec3::from(frame.y()),
        feet: cap.spokes.map(|s| s.foot),
        tol: body.resolution().approx().mm(),
    }))
}

/// Whether each spoke of `cap` that is no edge, which runs across its support from the vertex to
/// the foot, is clear of that face's other edges ([`Across`], row `BL38a`).
fn spokes_alone(
    body: &Brep,
    e: EdgeId,
    cap: &Cap,
    bounded: bool,
    bows: &[Option<Bow>; 2],
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    for (s, bow) in cap.spokes.iter().zip(bows) {
        if s.kind != SpokeKind::Lean {
            continue;
        }
        let Some(face) = body.face(s.face) else {
            return Ok(false);
        };
        let Some(across) = Across::of(body, cap, s, bow.as_ref(), bounded) else {
            return Ok(false);
        };
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            meter.unit()?;
            let own = u.edge().id() == e || u.edge().id() == s.next;
            if !own && !across.clear_of(&u, meter)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A spoke across its support, as the support's edges are held off it ([`spokes_alone`]).
#[derive(Debug, Clone)]
struct Across {
    /// Points whose hull holds the spoke to `reach` less the tolerance.
    points: Vec<Point3>,
    /// How far from the points' hull an edge must stay: the tolerance, with how far the
    /// support's section by the cap's plane may stray from that hull.
    reach: f64,
    /// The normal of the plane the support lies along, where its edges are read along the
    /// directions of that plane too.
    normal: Option<Vec3>,
    /// The body's resolution: what a record not given stands for at an edge or a vertex.
    zone: f64,
}

impl Across {
    /// Spoke `s` of `cap` with its curve `bow`. Its section strays from it by nothing on a plane, by
    /// the curve's sag on a curved support, by the tolerance where that curve was read as a line, and
    /// by up to twice the tolerance on a net lying along a plane ([`net_section_straight`], row
    /// `PF7781`). `None` on any other net: nothing holds its section to the spoke.
    fn of(body: &Brep, cap: &Cap, s: &Spoke, bow: Option<&Bow>, bounded: bool) -> Option<Self> {
        let res = body.resolution();
        let tol = res.approx().mm();
        let f = body.face(s.face)?;
        let (normal, stray) = match (f.surface(), bow) {
            (_, Some(b)) => (None, b.sag),
            (Surface::Plane(p), None) => (Some(Vec3::from(p.frame().z())), 0.0),
            (Surface::Nurbs(_), None) => (Some(net_section_straight(f, cap, tol)?), 2.0 * tol),
            _ => (None, tol),
        };
        Some(Self {
            points: bow.map_or_else(|| vec![cap.point, s.foot], |b| b.points.clone()),
            reach: tol + stray,
            normal: normal.filter(|_| bounded),
            zone: res.zone().mm(),
        })
    }

    /// Whether the edge of use `u` is proved to stay farther than `reach` from the spoke: a
    /// direction parts the two, a coordinate one, or in the support's plane one square to the
    /// spoke or to the edge's chord. Points stand no nearer than they look along a unit direction,
    /// whichever is taken.
    ///
    /// The edge is all of it: its curve and its end vertices, grown by the largest of their
    /// records, and by the use's record past that, as its image on the support is what bounds the
    /// face. An edge or a vertex with no record is held within the resolution only; a use with
    /// none is exact but for rounding.
    fn clear_of(&self, u: &scx_brep::Use<'_>, meter: &mut Meter<'_>) -> Result<bool, Halt> {
        let g = u.edge();
        let by = |r: Option<&scx_num::cert::Recorded>, or: f64| {
            Ivl::from(r.map_or(or, |r| r.acc.length().mm()))
        };
        let ends = [g.start(), g.end()];
        let own = [g.accuracy(), ends[0].accuracy(), ends[1].accuracy()]
            .into_iter()
            .map(|r| by(r, self.zone).hi)
            .fold(0.0, f64::max);
        let chord = ends.map(scx_brep::Vertex::point);
        let room = Ivl::from(self.reach) + Ivl::from(own) + by(u.bound(), 0.0);
        let parted = |held: &[Point3], err: f64, m: Vec3| {
            let Some(&o) = self.points.first() else {
                return false;
            };
            let span = |q: &[Point3]| {
                q.iter()
                    .map(|&q| reach_along(m, q, o))
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                        (lo.min(x.lo), hi.max(x.hi))
                    })
            };
            // the points' own rounding, and the direction's length's
            let size = held
                .iter()
                .chain(&self.points)
                .map(|q| q.to_vec().length())
                .fold(0.0, f64::max);
            let room = (room + Ivl::from(err) + Ivl::from(gamma(POINT_ROUNDING) * size)).hi;
            let ((a, b), (x, y)) = (span(&self.points), span(held));
            (Ivl::from(x) - Ivl::from(b)).lo > room || (Ivl::from(a) - Ivl::from(y)).lo > room
        };
        let with_ends = |mut held: Vec<Point3>| {
            held.extend(chord);
            held
        };
        let boxed = match g.shape() {
            EdgeShape::Collapsed => Some(Vec::new()),
            EdgeShape::Curve { .. } => g.curve_box().map(|b| b.corners().to_vec()),
        };
        let axes = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        if let Some(held) = boxed.map(with_ends) {
            for m in axes {
                meter.scan(held.len() + self.points.len())?;
                if parted(&held, 0.0, m) {
                    return Ok(true);
                }
            }
        }
        let Some(n) = self.normal else {
            return Ok(false);
        };
        let Some((held, err)) = curve_hull(g, meter)? else {
            return Ok(false);
        };
        let held = with_ends(held);
        let spoke = [self.points.first(), self.points.last()].map(Option::<&Point3>::copied);
        let [Some(a), Some(b)] = spoke else {
            return Ok(false);
        };
        for [a, b] in [[a, b], chord] {
            meter.scan(held.len() + self.points.len())?;
            if let Some(m) = n.cross(b - a).normalized()
                && parted(&held, err, m.as_vec())
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Operations, at the most, in a coordinate of a line's point and in a unit direction's length
/// ([`gamma`]). A spline's points and a spoke's conic are enclosed instead ([`hull_points`],
/// [`conic_chord`]).
const POINT_ROUNDING: usize = 512;

/// Points whose hull holds the curve of edge `g` over its interval but for the distance returned
/// with them: a line's ends, a spline of positive weights' [`spline_hull`], else its box's
/// corners. `None` for an edge with no curve or no box.
fn curve_hull(
    g: scx_brep::Edge<'_>,
    meter: &mut Meter<'_>,
) -> Result<Option<(Vec<Point3>, f64)>, Halt> {
    let EdgeShape::Curve { curve, interval } = g.shape() else {
        return Ok(None);
    };
    Ok(match curve {
        Curve::Line(_) => Some((
            [interval.min(), interval.max()]
                .map(|t| curve.point(t))
                .to_vec(),
            0.0,
        )),
        Curve::Nurbs(n) => return spline_hull(n, *interval, meter),
        _ => g.curve_box().map(|b| (b.corners().to_vec(), 0.0)),
    })
}

/// Points whose hull holds `n` over `over` but for the distance returned with them
/// ([`hull_points`], a knot span at a time). `None` where a weight is not proved positive.
fn spline_hull(
    n: &NurbsCurve<3>,
    over: Extent1d,
    meter: &mut Meter<'_>,
) -> Result<Option<(Vec<Point3>, f64)>, Halt> {
    let Some(o) = n.points().first().map(|&[x, y, z]| Point3::new(x, y, z)) else {
        return Ok(None);
    };
    let held = weighted_about(n, o, meter)?;
    let (mut points, mut err) = (Vec::new(), 0.0_f64);
    for piece in spans(Some(n), over, usize::MAX, meter)?.unwrap_or_default() {
        meter.unit()?;
        let Some(hull) = hull_points(n, &held, o, piece) else {
            return Ok(None);
        };
        for c in hull {
            let q = middle(c);
            err = err.max(off_segment(c, [q, q]));
            points.push(q);
        }
    }
    Ok(err.is_finite().then_some((points, err)))
}

/// The points whose hull holds the piece of `n` over `[a, b]`, in one knot span, each enclosed,
/// `points` the weighted control points of `n` about `o` ([`weighted_about`]).
///
/// They are the piece's Bernstein points from the curve's own points and knots
/// ([`enclosed_piece`]), so nothing of the curve is lost beside a weight many powers of two greater,
/// as a cut to `[a, b]` first can lose it ([`Piece::of_net`]). `None` where a weight is not proved
/// positive: the hull holds nothing then.
fn hull_points(
    n: &NurbsCurve<3>,
    points: &[[Ivl; 4]],
    o: Point3,
    [a, b]: [f64; 2],
) -> Option<Vec<[Ivl; 3]>> {
    let [ox, oy, oz] = o.to_array().map(Ivl::from);
    enclosed_piece(n.knot_vector(), points, a, b)?
        .into_iter()
        .map(|[x, y, z, w]| (w.lo > 0.0).then(|| [x / w + ox, y / w + oy, z / w + oz]))
        .collect()
}

/// A cap's spoke that runs along a curve (row `PF7662`): points on it from the vertex to the foot,
/// and how far it is proved to stray from the chords between them.
#[derive(Debug, Clone)]
struct Bow {
    points: Vec<Point3>,
    sag: f64,
}

/// The most chords one spoke's curve is read by ([`Bow`]).
const CHORDS: usize = 4096;

impl Bow {
    /// `curve` over `over` by chords it is proved to stray from by at most half of `tol`: a
    /// piece of a spline of positive weights lies in the hull of its Bernstein points, so no
    /// farther from a chord than the farthest of them, each enclosed ([`hull_points`]); a line or
    /// a conic is read as it stands ([`conic_chord`]). `None` where it is not proved so within
    /// [`CHORDS`] chords: a spline of more knot spans than that is not read at all.
    fn along(
        curve: &Curve,
        over: Extent1d,
        tol: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, Halt> {
        let Curve::Nurbs(n) = curve else {
            let whole = vec![[over.min(), over.max()]];
            return Self::of_chords(whole, tol, |piece| conic_chord(curve, piece), meter);
        };
        let Some(o) = n.points().first().map(|&[x, y, z]| Point3::new(x, y, z)) else {
            return Ok(None);
        };
        let Some(pieces) = spans(Some(n.as_ref()), over, CHORDS, meter)? else {
            return Ok(None);
        };
        let held = weighted_about(n, o, meter)?;
        let chord = |piece| {
            let hull = hull_points(n, &held, o, piece)?;
            let ends = [middle(*hull.first()?), middle(*hull.last()?)];
            let off = hull.iter().map(|&c| off_segment(c, ends));
            Some((ends, off.fold(0.0, f64::max)))
        };
        Self::of_chords(pieces, tol, chord, meter)
    }

    /// The chords of `pieces`, in order, each halved until `chord` reads its curve within half of
    /// `tol` of the segment between the two points it gives, each reading a unit of work. `None`
    /// where it reads none, or for more than [`CHORDS`] chords, those given counted.
    fn of_chords(
        mut pieces: Vec<[f64; 2]>,
        tol: f64,
        chord: impl Fn([f64; 2]) -> Option<([Point3; 2], f64)>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, Halt> {
        if pieces.len() > CHORDS {
            return Ok(None);
        }
        pieces.reverse();
        let (mut points, mut sag) = (Vec::new(), 0.0_f64);
        while let Some([a, b]) = pieces.pop() {
            meter.unit()?;
            let Some((ends, off)) = chord([a, b]) else {
                return Ok(None);
            };
            if off <= 0.5 * tol {
                sag = sag.max(off);
                points.extend(ends);
                continue;
            }
            let m = a.midpoint(b);
            if !(a < m && m < b) || points.len() / 2 + pieces.len() + 2 > CHORDS {
                return Ok(None);
            }
            pieces.push([m, b]);
            pieces.push([a, m]);
        }
        Ok(Some(Self { points, sag }))
    }
}

/// The ends of a line's or a conic's piece over `[a, b]` and how far the piece can lie from the
/// segment between them, at the most.
///
/// At the same share of the way the curve lies within `(b - a)^2 / 8` times its greatest second
/// derivative of the chord of its own ends, and that chord within the ends' error of this one. All
/// of it is enclosed from the curve itself: an end keeps the rounding of its separate terms however
/// near they cancel (a circle of radius 2^40 beside the origin), which its form as a spline, rounded
/// already, no longer shows (t2 1283Q).
fn conic_chord(curve: &Curve, [a, b]: [f64; 2]) -> Option<([Point3; 2], f64)> {
    let at = |t: f64| {
        let p = curve.point_over(Ivl::from(t));
        let held = [p.x, p.y, p.z];
        let q = middle(held);
        (q, off_segment(held, [q, q]))
    };
    let ((p, off_a), (q, off_b)) = (at(a), at(b));
    let over = Ivl { lo: a, hi: b };
    let bend = curve.jet_over::<Ivl, 2>(over, Approach::Above).d[1];
    let bend = (bend.x.square() + bend.y.square() + bend.z.square()).sqrt();
    let step = Ivl::from(b) - Ivl::from(a);
    let sag = step.square() * bend / Ivl::from(8.0);
    let off = (Ivl::from(off_a.max(off_b)) + sag).hi;
    off.is_finite().then_some(([p, q], off))
}

/// The middle of a box.
fn middle([x, y, z]: [Ivl; 3]) -> Point3 {
    Point3::new(x.mid(), y.mid(), z.mid())
}

/// How far any point of the box `q` can lie from the segment between `ends`, at the most: from the
/// segment's point nearest the middle of the box.
fn off_segment(q: [Ivl; 3], [a, b]: [Point3; 2]) -> f64 {
    let (_, k) = scx_num::line::nearest_on_segment(middle(q), a, b);
    let off = |x: Ivl, a: f64, b: f64| {
        let (a, b) = (Ivl::from(a), Ivl::from(b));
        (x - (a + (b - a) * Ivl::from(k))).square()
    };
    let [x, y, z] = q;
    (off(x, a.x, b.x) + off(y, a.y, b.y) + off(z, a.z, b.z))
        .sqrt()
        .hi
}

/// Each spoke's curve where it is no line: along its next edge, the edge's piece from the vertex
/// to the foot; across a curved support, the support's section by the cap's plane
/// ([`corner::spoke_curve`], the curve the cap is built on). A net's own section is a line to the
/// tolerance or no cap's ([`sections_straight`]). `None` where a curve is not read.
///
/// perf: a curved support's section is drawn here and again where the cap is built.
fn bows(body: &Brep, cap: &Cap, meter: &mut Meter<'_>) -> Result<Option<[Option<Bow>; 2]>, Halt> {
    let tol = body.resolution().approx().mm();
    // the spoke's curve and the piece of it, `None` for a line; the outer one where it is not read
    let drawn = |s: &Spoke| -> Option<Option<(Curve, Extent1d)>> {
        Some(Some(match s.kind {
            SpokeKind::Split | SpokeKind::Whole => {
                let g = body.edge(s.next)?;
                if is_line(g, tol) {
                    return Some(None);
                }
                let EdgeShape::Curve { curve, interval } = g.shape() else {
                    return None;
                };
                let at_start = (g.start().point() - cap.point).length()
                    <= (g.end().point() - cap.point).length();
                let from = if at_start {
                    interval.min()
                } else {
                    interval.max()
                };
                let to = corner::foot_on_next(curve, *interval, s.foot, tol)?;
                (curve.clone(), Extent1d::new(from.min(to), from.max(to))?)
            }
            SpokeKind::Lean => {
                let support = body.face(s.face)?.surface();
                if matches!(support, Surface::Plane(_) | Surface::Nurbs(_)) {
                    return Some(None);
                }
                let res = body.resolution();
                let drawn =
                    corner::spoke_curve(&cap.plane, cap.point, s.kind, support, s.foot, res)?;
                if crate::flat::line_of(&drawn.curve, drawn.over, tol).is_some() {
                    return Some(None);
                }
                (drawn.curve, drawn.over)
            }
            SpokeKind::Short { .. } | SpokeKind::Chain { .. } => return Some(None),
        }))
    };
    let mut read = [None, None];
    for (s, bow) in cap.spokes.iter().zip(&mut read) {
        let Some(curve) = drawn(s) else {
            return Ok(None);
        };
        if let Some((curve, over)) = curve {
            *bow = Bow::along(&curve, over, tol, meter)?;
            if bow.is_none() {
                return Ok(None);
            }
        }
    }
    Ok(Some(read))
}

/// The region a cap with a curved spoke is proved over (row `PF7662`): the hull, in the cap's
/// plane, of the vertex, the feet and the points of its spokes' curves ([`Bow`]).
///
/// The cap lies between its rib and its spokes, and the rib between the two supports' sections,
/// so all of it is in that hull but for the curves' stray from their chords (`sag`). A face is
/// clear where nothing of it in the plane lies deeper in the hull than the tolerance less that
/// stray, so than the tolerance in the cap itself, as a triangle's faces are read
/// ([`Triangle`]). A spoke bowed into the triangle is still held by the hull, whose own support
/// then stands in it: that cap is not proved.
#[derive(Debug, Clone)]
struct Footprint {
    o: Point3,
    n: Vec3,
    /// Each side of the hull: a unit direction into it and how far along that, from `o`, a face
    /// may reach.
    sides: Vec<(Vec3, f64)>,
    /// A box of the region, for the faces near it.
    bx: Extent3d,
    /// The farthest the region reaches from `o`.
    reach: f64,
    tol: f64,
    /// How far the region reaches along `n` either way: nowhere for a cap on the plane.
    rise: [f64; 2],
    /// The walls the first of `sides` stand on, in their order. A face that shares an edge with one is read
    /// past it without the face's accuracy: the edge holds that already.
    walls: Vec<FaceId>,
    /// The chords of the curved side edges the region is between, which are no sides of it.
    chords: usize,
}

impl Footprint {
    /// The footprint of `cap` with its curved spokes `bows`; `None` for a cap on no plane, or one
    /// whose hull has no inside.
    fn of(
        body: &Brep,
        cap: &Cap,
        bows: &[Option<Bow>; 2],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, Halt> {
        let Surface::Plane(p) = &cap.plane else {
            return Ok(None);
        };
        let (o, frame) = (cap.point, p.frame());
        let [n, u, w] = [frame.z(), frame.x(), frame.y()].map(Vec3::from);
        let tol = body.resolution().approx().mm();
        let curved = || bows.iter().flatten();
        let sag = curved().map(|b| b.sag).fold(0.0, f64::max);
        let points: Vec<Point3> = [cap.point]
            .into_iter()
            .chain(cap.spokes.iter().map(|s| s.foot))
            .chain(curved().flat_map(|b| b.points.iter().copied()))
            .collect();
        meter.scan(points.len())?;
        let flat = points.iter().map(|&q| [(q - o).dot(u), (q - o).dot(w)]);
        let round = convex_hull(flat, Point2::from);
        if round.len() < 3 {
            return Ok(None);
        }
        // rounded outward: the least any of the points reaches along the side's direction, and
        // the most a face may
        let mut sides = Vec::with_capacity(round.len());
        for (a, b) in round.iter().zip(round.iter().cycle().skip(1)) {
            let Some(m) = (u * (a[1] - b[1]) + w * (b[0] - a[0])).normalized() else {
                continue;
            };
            let m = m.as_vec();
            meter.scan(points.len())?;
            let least = points
                .iter()
                .map(|&q| reach_along(m, q, o).lo)
                .fold(f64::INFINITY, f64::min);
            sides.push((m, (Ivl::from(least) + Ivl::from(tol) - Ivl::from(sag)).lo));
        }
        let far = points.iter().map(|&q| (q - o).length()).fold(0.0, f64::max);
        let bx = Extent3d::hull(points).and_then(|b| b.expanded(tol + sag));
        Ok(bx.map(|bx| Self {
            o,
            n,
            sides,
            bx,
            reach: far + sag,
            tol,
            rise: [0.0; 2],
            walls: Vec::new(),
            chords: 0,
        }))
    }

    /// Whether every face whose box meets the region's is proved clear of it.
    fn clear(&self, body: &Brep, meter: &mut Meter<'_>) -> Result<bool, Halt> {
        for f in body.faces_meeting(self.bx) {
            if !self.clear_of(f, meter)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the surface of `form`, read as `parts` parts, lies past every side into the region: a
    /// unit of work for [`BLOCK`] parts asked, each along each side.
    fn holds(
        &self,
        form: &scx_surface::AlongForm<'_>,
        parts: usize,
        meter: &mut Meter<'_>,
    ) -> Result<bool, Halt> {
        for sides in self.sides.chunks((BLOCK / parts).max(1)) {
            meter.scan(sides.len() * parts)?;
            let past = |&(m, give): &(Vec3, f64)| {
                let own = reach_along(m, self.o, Point3::ORIGIN);
                form.range_along(m).is_some_and(|r| (r - own).lo > give)
            };
            if !sides.iter().all(past) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether face `f` is clear of the region, decided over cells of its parameters: a cell is
    /// where the surface over it, grown by the face's accuracy, is off the plane, or no deeper
    /// past one side of the region than is given it, or where the face is proved off it. Both are read by the
    /// surface's enclosures along the plane's normal and into the side ([`Surface::along_form`]),
    /// which beside a side that leans to the coordinates are as narrow as the surface is there. A
    /// cell proved in the face, wholly over the region, with points on both sides of the plane
    /// is a witness that it is not. Another is halved across the way it runs farthest into the
    /// side, or across its climb off the plane where that takes half of it away, at most [`CELLS`]
    /// and [`CELLS_A_SIDE`] for each side in all; a face not decided within them is not clear. Nor is
    /// one whose net has more than [`PATCHES`] knot-span patches in a cell, which are counted before
    /// any is read: that is no proof, not a halt. A patch whose weights are not proved positive over
    /// the cell is no proof either: it is not cut to prove them
    /// ([`Surface::along_form_uncut`]), so what is counted is what is read. Nor is a face proved whose definition may be read past what
    /// its patches bound ([`Surface::along_patches`]). Each cell is a unit of work, or one for each patch
    /// in it, which pays for the two directions it is read along by itself; each scan over the sides
    /// is its blocks ([`Meter::scan`]), a side counted for each patch it is asked of.
    fn clear_of(&self, f: scx_brep::Face<'_>, meter: &mut Meter<'_>) -> Result<bool, Halt> {
        let Some(uv) = whole_uv(f) else {
            return Ok(false);
        };
        let s = f.surface();
        let grow = Ivl::from(f.accuracy().map_or(0.0, |x| x.length().mm()));
        let grow = grow * Ivl::from(1.0 + 4.0 * f64::EPSILON);
        let from = |m: Vec3, along: Ivl| along - reach_along(m, self.o, Point3::ORIGIN);
        let mut place = f.cell_sides();
        let mut cells = vec![uv];
        let mut touches = Vec::with_capacity(self.walls.len());
        if !self.walls.is_empty() {
            for &w in &self.walls {
                let mut beside = false;
                for u in f.uses() {
                    meter.unit()?;
                    beside |= u.edge().fins().any(|x| x.face == w);
                }
                touches.push(beside && w != f.id());
            }
        }
        // perf: a face that ends on a curved spoke is cut to about the length of its chords, each a
        // side here or counted as one, so the limit goes with them
        let mut left = CELLS + CELLS_A_SIDE * (self.sides.len() + self.chords);
        while let Some(cell) = cells.pop() {
            if left == 0 {
                return Ok(false);
            }
            left -= 1;
            meter.unit()?;
            let Some(patches) = s.along_patches(cell, PATCHES) else {
                return Ok(false);
            };
            meter.pay(patches - 1)?;
            let Some(form) = s.along_form_uncut(cell) else {
                return Ok(false);
            };
            // an analytic kind's arcs are a few parts, counted as one patch
            let parts = form.parts().max(patches);
            meter.pay(parts - patches)?;
            let Some(up) = form.along(self.n) else {
                return Ok(false);
            };
            let h = from(self.n, up.range);
            if (h - grow).lo > self.rise[1] || (h + grow).hi < self.rise[0] {
                continue;
            }
            // the side the cell's middle is farthest past
            meter.scan(self.sides.len())?;
            let mid = s.point(cell.mid()) - self.o;
            let past = |&(m, give): &(Vec3, f64)| mid.dot(m) - give;
            // a face that touches a wall is read past that wall first: beside the edge they share the cell's
            // middle may be farther past another side by less than the face's accuracy, which counts there
            let mut clear = false;
            for (k, &(m, give)) in self.sides.iter().enumerate().take(touches.len()) {
                if touches.get(k) != Some(&true) {
                    continue;
                }
                meter.pay(parts)?;
                let Some(into) = form.along(m) else {
                    return Ok(false);
                };
                if from(m, into.range).hi <= give {
                    clear = true;
                    break;
                }
            }
            if clear {
                continue;
            }
            let Some(&(m, give)) = self.sides.iter().min_by(|a, b| past(a).total_cmp(&past(b)))
            else {
                return Ok(false);
            };
            let Some(into) = form.along(m) else {
                return Ok(false);
            };
            if (from(m, into.range) + grow).hi <= give {
                continue;
            }
            let side = place.side_of(cell);
            if side == Some(scx_brep::UvSide::Outside) {
                continue;
            }
            let (lo, hi) = (cell.min(), cell.max());
            if side == Some(scx_brep::UvSide::Inside) && self.holds(&form, parts, meter)? {
                let at = [(lo.x, lo.y), (hi.x, lo.y), (hi.x, hi.y), (lo.x, hi.y)]
                    .map(|(x, y)| (s.point(Point2::new(x, y)) - self.o).dot(self.n));
                if at.iter().any(|&d| d > self.rise[1] + self.tol)
                    && at.iter().any(|&d| d < self.rise[0] - self.tol)
                {
                    return Ok(false);
                }
            }
            let run =
                |a: scx_surface::Along| [a.du.mag() * (hi.x - lo.x), a.dv.mag() * (hi.y - lo.y)];
            let ([ix, iy], [ox, oy]) = (run(into), run(up));
            // the way it runs farthest off the plane, the other, and the first's rate and run into
            // the side
            let (most, least, rate, across) = if ox < oy {
                (oy, ox, up.dv, iy)
            } else {
                (ox, oy, up.du, ix)
            };
            // perf: a surface that climbs off the plane one way over the whole cell has half of the
            // cell off it at each halving that way. A wall leaning over a curved side was else cut
            // along the side first, and each piece of it halved down to the plane by itself
            let climbs = (rate.lo > 0.0 || rate.hi < 0.0) && least <= 0.25 * most;
            let (x, y) = if climbs && across > 0.25 * self.tol {
                (ox, oy)
            } else if ix.max(iy) > 0.25 * self.tol {
                (ix, iy)
            } else {
                // all but level with the side, it is the plane it has still to leave
                (ox, oy)
            };
            let at = if x >= y {
                (0, lo.x.midpoint(hi.x))
            } else {
                (1, lo.y.midpoint(hi.y))
            };
            match cut_cells(cell, [at]) {
                Some(two) if two.len() > 1 => cells.extend(two),
                _ => return Ok(false),
            }
        }
        Ok(true)
    }
}

/// `m . (q - o)`, rounded outward.
fn reach_along(m: Vec3, q: Point3, o: Point3) -> Ivl {
    let one = |q: f64, o: f64, m: f64| (Ivl::from(q) - Ivl::from(o)) * Ivl::from(m);
    one(q.x, o.x, m.x) + one(q.y, o.y, m.y) + one(q.z, o.z, m.z)
}

/// Whether `g` is a line edge, or a NURBS one proved within `tol` of a line
/// ([`crate::flat::line_of`]).
fn is_line(g: scx_brep::Edge<'_>, tol: f64) -> bool {
    matches!(
        g.shape(),
        EdgeShape::Curve { curve, interval }
            if crate::flat::line_of(curve, *interval, tol).is_some()
    )
}

/// The two free caps where the two rounds of a crowded turn at `v` end apart (row `BL38b`,
/// research 80 "`BL38b` as built"), in the corner's blended order; `None` where the corner
/// is no such turn.
///
/// The pin's separate ends: two concave rounds meet at a vertex where an opening in their
/// shared floor starts, so neither runs on into the other. Each round ends on its own free
/// cap, the plane square to its edge through the vertex, and the two caps meet on the one
/// edge both rounds' other supports share at the vertex (the post's upright), split at the
/// feet both rails put there. It holds where:
///
/// - each round's cap has its spokes along edges ([`SpokeKind::Split`], or
///   [`SpokeKind::Whole`] where the foot is the edge's far vertex, row `BL38c`), found
///   beside the round's edge in each support's loop ([`corner::Next::InLoop`]): the floor
///   passes through the vertex twice, once per round;
/// - the two caps share exactly one spoke edge, at one foot;
/// - each cap is the body's boundary, proved as a single free cap is ([`proved`]);
/// - each cap's open triangle lies strictly beyond the other cap's plane, on the side away
///   from the other round. A round's region is the sweep of its section along its line edge
///   up to its cap, so it lies on its own side of its cap's plane; the two caps' triangles
///   and the two rounds' regions are then apart, meeting on the shared spoke only.
///
/// Each round's sweep must be proved clear of every other face ([`Sweep::Clear`], the
/// pin's corridor): the caps alone do not see a face the round passes wholly over. A sweep
/// a face reaches, or one not proved either way, refuses it, as the pin's unproven
/// corridor is not a separated end.
///
/// Each cap records the wall it is built into, where it has one ([`wall_across`], rows
/// `PF993` and `PF1018`).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn two_caps(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Cap; 2]>, Halt> {
    let Some((edges, mut caps)) = turn_caps(body, plan, v) else {
        return Ok(None);
    };
    if !(apart(body, plan, edges, &caps, &mut Meter { budget, stop })?
        && edges
            .iter()
            .zip(&caps)
            .all(|(&e, c)| sweep(body, e, c) == Sweep::Clear))
    {
        return Ok(None);
    }
    let later = usize::from(edges[1] > edges[0]);
    let walls = [0, 1].map(|i| wall_across(body, &caps, i, i == later));
    for (cap, wall) in caps.iter_mut().zip(walls) {
        cap.wall = wall;
    }
    Ok(Some(caps))
}

/// The free caps of the chamfers that end apart at `v` (rows `BL38b`, `PF5184`): the two of a
/// turn ([`two_caps`]), or at a meeting of three concave chords or chamfers at a saddle vertex
/// (three concave line edges between planes and three convex ones), each one's own, every two
/// apart as [`two_caps`]' are and each sweep clear; `None` otherwise. The three caps' corner is
/// then the mitre's ([`crate::saddle_mitre`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn apart_caps(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Cap>>, Halt> {
    let Some(c) = plan.corner(v) else {
        return Ok(None);
    };
    if c.kind() == CornerKind::Turn {
        return Ok(two_caps(body, plan, v, budget, stop)?.map(Vec::from));
    }
    let blended = c.blended();
    if !(matches!(
        c.kind(),
        CornerKind::Meet {
            bend: Some(Bend::Concave)
        }
    ) && blended.len() == 3
        && c.others().len() == 3
        && blended.iter().all(|&e| corner::plane_round(body, e)))
    {
        return Ok(None);
    }
    let caps: Option<Vec<Cap>> = blended
        .iter()
        .map(|&e| {
            corner::cap_by(
                body,
                plan,
                v,
                e,
                corner::Next::InLoop,
                corner::CapOn::Square,
            )
        })
        .collect();
    let Some(caps) = caps else {
        return Ok(None);
    };
    let mut meter = Meter { budget, stop };
    for (i, a) in caps.iter().enumerate() {
        for b in caps.iter().skip(i + 1) {
            if !apart(
                body,
                plan,
                [a.edge, b.edge],
                &[a.clone(), b.clone()],
                &mut meter,
            )? {
                return Ok(None);
            }
        }
    }
    let swept = caps
        .iter()
        .all(|cap| sweep(body, cap.edge, cap) == Sweep::Clear);
    Ok(swept.then_some(caps))
}

/// The face the cap `caps[i]` of two rounds ending apart is built into (rows `PF993`,
/// `PF1018`): the face across its spoke the other cap does not share, where that spoke runs
/// along its edge and the face is a plane flush with the cap; for the earlier round's cap
/// (`later` false) only where that spoke is a split one. `None` otherwise: the cap stays a
/// face of its own.
///
/// The pin (`blend_corner::separate_ends`, `SeparateEndGroups::build`) blends the two edges
/// in two passes, the one earlier in the body's edge list first, each by the ordinary
/// single-edge end. The second round's end has one cliff, so its cap is closed on the
/// extended surface of the face across it (`finish_nx1_end`): its wall. Where the first
/// round's free spoke splits its edge, the pin builds that cap into its wall as well: the
/// triangular opening (`post_foot_blends_at_a_triangular_opening`) and the square one, each
/// read from its record, at every size short of the rim (2, 3, 4.2, 4.99): both caps in
/// their walls, the vertex between the walls gone. Where the spoke is the whole rim (5), the
/// first cap stays a face of its own (16/39/24). (The square opening as the pin's Booleans
/// leave it, not read back, keeps the first cap apart at 2 and 4.2 too: the same shape, the
/// other answer, research 88 "PF1018 as built".) scx builds both ends in one pass
/// ([`two_caps`]); the later round is the larger edge id, as the pin's edge list orders its
/// passes, whatever order the edges were asked in.
fn wall_across(body: &Brep, caps: &[Cap; 2], i: usize, later: bool) -> Option<FaceId> {
    let cap = caps.get(i)?;
    let other = caps.get(1 - i)?;
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let mut free = cap
        .spokes
        .iter()
        .filter(|s| !other.spokes.iter().any(|t| t.next == s.next));
    let s = free.next()?;
    if free.next().is_some() || !s.along() || !(later || s.kind == SpokeKind::Split) {
        return None;
    }
    let across = body
        .edge(s.next)?
        .fins()
        .map(|f| f.face)
        .find(|&f| f != s.face)?;
    corner::flush_with(body, across, n).then_some(across)
}

/// Where the two rounds of a crowded turn at `v` would end apart ([`two_caps`]) but for
/// their size (row `BL38c`): a spoke runs along its support's next edge toward its foot and
/// that edge ends short of it ([`SpokeKind::Short`]). The answer is the round whose spoke
/// limits and the largest scale `k < 1` of the asks that builds: at `k` every foot is drawn
/// toward the vertex by `k` (a plane-line round's rails lie at distances linear in its
/// radius, so its cap's triangle at scale `k` is the triangle scaled about the vertex), the
/// limiting spoke is the whole of its edge, and [`two_caps`]' proof holds of the scaled caps.
/// `None` where no spoke is short or the scaled caps are not proved apart.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn two_caps_room(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, f64)>, Halt> {
    let Some((edges, caps)) = turn_caps(body, plan, v) else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let mut least: Option<(f64, EdgeId)> = None;
    for (e, cap) in edges.iter().zip(&caps) {
        for s in &cap.spokes {
            if let SpokeKind::Short { room } = s.kind {
                let k = room / (s.foot - cap.point).length();
                if !(k > 0.0 && k < 1.0) {
                    return Ok(None);
                }
                if least.is_none_or(|(x, _)| k < x) {
                    least = Some((k, *e));
                }
            }
        }
    }
    let Some((k, edge)) = least else {
        return Ok(None);
    };
    // a spoke's edge that only splits a straight support (the line runs on past its far
    // vertex) is no bound on the room: the pin's `support_stops`
    for cap in &caps {
        for s in &cap.spokes {
            if matches!(s.kind, SpokeKind::Short { .. }) && runs_on(body, cap.vertex, s.next) {
                return Ok(None);
            }
        }
    }
    let scaled = |cap: &Cap| -> Cap {
        let mut c = cap.clone();
        for s in &mut c.spokes {
            let d = (s.foot - c.point).length();
            s.foot = c.point + (s.foot - c.point) * k;
            s.kind = match s.kind {
                SpokeKind::Short { room } if (room - k * d).abs() <= tol => SpokeKind::Whole,
                SpokeKind::Short { room } if room > k * d => SpokeKind::Split,
                SpokeKind::Whole => SpokeKind::Split,
                kind => kind,
            };
        }
        c
    };
    let caps = [scaled(&caps[0]), scaled(&caps[1])];
    let apart = apart(body, plan, edges, &caps, &mut Meter { budget, stop })?
        && edges
            .iter()
            .zip(&caps)
            .all(|(&e, c)| sweep(body, e, c) == Sweep::Clear);
    Ok(apart.then_some((edge, k)))
}

/// Whether the support edge `next` from `v` runs on past its far vertex, so that vertex
/// is no bound on the room (the pin's `support_stops`): another edge there is no line (the
/// pin proves only line continuations off), or is a line whose far end departs sideways
/// from `next`'s line by no more than twice the tolerance (the pin's zones at both ends).
/// `true` where `next` or its ends are missing.
fn runs_on(body: &Brep, v: VertexId, next: EdgeId) -> bool {
    let Some(g) = body.edge(next) else {
        return true;
    };
    let [s, t] = g.ends();
    let far = if s == v { t } else { s };
    let (Some(from), Some(at)) = (body.vertex(v), body.vertex(far)) else {
        return true;
    };
    let dir = at.point() - from.point();
    let tol = body.resolution().approx().mm();
    at.edges().filter(|o| o.id() != next).any(|o| {
        let line = matches!(
            o.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        let [a, z] = o.ends();
        let q = if a == far { z } else { a };
        !line
            || body.vertex(q).is_none_or(|q| {
                (q.point() - at.point()).cross(dir).length() <= 2.0 * tol * dir.length()
            })
    })
}

/// What the box holding a round's sweep meets ([`sweep`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sweep {
    /// No face but the round's own reaches it: every other face is proved off it.
    Clear,
    /// A point of another face is proved inside it.
    Obstructed,
    /// Neither proved within the budget (a face touching its boundary, a region the
    /// enclosures cannot side), or the frame does not span.
    Unproven,
}

/// The uv cells one face is given in [`Frame::face`] before it is left unproven.
const CELLS: usize = 1024;

/// The uv cells one face is given more for each side of a [`Footprint`] and each chord of its side edges.
const CELLS_A_SIDE: usize = 8;

/// The most knot-span patches of a face's net read over one cell ([`Footprint::clear_of`]).
const PATCHES: usize = 1024;

/// The affine frame of a round's sweep ([`sweep`]): the cap's vertex `o`, the edge `a` to
/// the far vertex and the cap's sides `u`, `w`, with the tolerance along each in frame
/// units.
struct Frame {
    o: Point3,
    a: Vec3,
    u: Vec3,
    w: Vec3,
    det: f64,
    eps: [f64; 3],
}

impl Frame {
    /// The coordinates of `q` in `(a, u, w)`, by Cramer's rule.
    fn coords(&self, q: Point3) -> [f64; 3] {
        let (a, u, w) = (self.a, self.u, self.w);
        let d = q - self.o;
        [
            d.dot(u.cross(w)) / self.det,
            a.dot(d.cross(w)) / self.det,
            a.dot(u.cross(d)) / self.det,
        ]
    }

    /// The extent in frame coordinates of the hull of `points`; `None` if not finite.
    fn extent(&self, points: impl IntoIterator<Item = Point3>) -> Option<[[f64; 2]; 3]> {
        let mut x = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for p in points {
            for (c, [l, h]) in self.coords(p).into_iter().zip(x.iter_mut()) {
                *l = l.min(c);
                *h = h.max(c);
            }
        }
        x.iter().flatten().all(|v| v.is_finite()).then_some(x)
    }

    /// Whether an extent may reach the box: open along the edge and closed across, or
    /// closed along and touching neither support plane only (the pin's span rules; a touch
    /// at `0` across is the support's own plane).
    fn crosses(&self, [[la, ha], [lu, hu], [lw, hw]]: [[f64; 2]; 3]) -> bool {
        let [ea, eu, ew] = self.eps;
        let closed = |l: f64, h: f64, e: f64| l <= 1.0 + e && h >= -e;
        let open = |l: f64, h: f64, e: f64| l < 1.0 - e && h > e;
        let from = |l: f64, h: f64, e: f64| l <= 1.0 + e && h > e;
        (open(la, ha, ea) && closed(lu, hu, eu) && closed(lw, hw, ew))
            || (closed(la, ha, ea) && from(lu, hu, eu) && from(lw, hw, ew))
    }

    /// Whether `q` lies inside the open box by more than the tolerance on every side.
    fn holds(&self, q: Point3) -> bool {
        self.coords(q)
            .into_iter()
            .zip(self.eps)
            .all(|(c, e)| c > e && c < 1.0 - e)
    }

    /// Whether face `f` reaches the box, decided over cells of its parameters: a cell the
    /// face's region is proved off ([`scx_brep::Face::side_of_cell`]), or whose certified
    /// surface box ([`Surface::box_over`], grown by `grow`) misses the box, holds none of
    /// it; a cell whose middle is proved inside the region and whose point lies inside the
    /// open box is a witness. Other cells are halved across their longer side, at most
    /// [`CELLS`] in all.
    fn face(&self, f: scx_brep::Face<'_>, grow: f64) -> Sweep {
        let Some(uv) = whole_uv(f) else {
            return Sweep::Unproven;
        };
        let s = f.surface();
        let mut cells = vec![uv];
        let mut left = CELLS;
        while let Some(cell) = cells.pop() {
            if left == 0 {
                return Sweep::Unproven;
            }
            left -= 1;
            if f.side_of_cell(cell) == Some(scx_brep::UvSide::Outside) {
                continue;
            }
            let Some(over) = s.box_over(cell).and_then(|b| b.expanded(grow)) else {
                return Sweep::Unproven;
            };
            match self.extent(over.corners()) {
                Some(x) if !self.crosses(x) => continue,
                Some(_) => {}
                None => return Sweep::Unproven,
            }
            let m = cell.mid();
            if f.contains_uv(m) == Some(scx_brep::UvSide::Inside) && self.holds(s.point(m)) {
                return Sweep::Obstructed;
            }
            match halves(cell) {
                Some(two) => cells.extend(two),
                None => return Sweep::Unproven,
            }
        }
        Sweep::Clear
    }
}

/// The most cells [`cut_cells`] makes, so that most of [`CELLS`] is left to halve them with.
const CUT_CELLS: usize = CELLS / 4;

/// The box `uv` cut at each of `cuts` (the axis, 0 or 1, and the parameter there) strictly inside
/// it, by cells that together cover all of it. `None` where it has no area, or as soon as the cuts
/// read make more than [`CUT_CELLS`] cells: the box is then taken whole.
fn cut_cells(uv: Extent2d, cuts: impl IntoIterator<Item = (usize, f64)>) -> Option<Vec<Extent2d>> {
    let mut lines = [[uv.x_min(), uv.x_max()], [uv.y_min(), uv.y_max()]].map(Vec::from);
    if !lines.iter().all(|line| line.is_sorted_by(|a, b| a < b)) {
        return None;
    }
    for (k, at) in cuts {
        let line = lines.get_mut(k)?;
        // the end lines are never passed, and a NaN is before them all
        let i = line.partition_point(|&x| x < at);
        if i == 0 || line.get(i).is_none_or(|&x| x <= at) {
            continue;
        }
        line.insert(i, at);
        if lines.iter().map(|line| line.len() - 1).product::<usize>() > CUT_CELLS {
            return None;
        }
    }
    let [us, vs] = &lines;
    let mut cells = Vec::with_capacity(CUT_CELLS);
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return None;
            };
            cells.push(Extent2d::from_bounds(u0, v0, u1, v1)?);
        }
    }
    Some(cells)
}

/// `cell` halved across its longer side; `None` where the middle is not strictly inside
/// (the cell no wider than the rounding allows).
fn halves(cell: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (cell.min(), cell.max());
    let two = if hi.x - lo.x >= hi.y - lo.y {
        let c = lo.x.midpoint(hi.x);
        (lo.x < c && c < hi.x).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, c, hi.y),
                Extent2d::from_bounds(c, lo.y, hi.x, hi.y),
            ]
        })
    } else {
        let c = lo.y.midpoint(hi.y);
        (lo.y < c && c < hi.y).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, c),
                Extent2d::from_bounds(lo.x, c, hi.x, hi.y),
            ]
        })
    };
    match two {
        Some([Some(p), Some(q)]) => Some([p, q]),
        _ => None,
    }
}

/// What reaches the box that holds the round of `e` swept along its line edge to its far
/// vertex (rows `PT36`, `PT36b`, the pin's separate-ends corridor). In the affine frame of
/// the cap's triangle ([`Frame`]), `t` along the edge over `[0, 1]` and the triangle's two
/// sides over `[0, 1]` each, every other face must miss the open box, or touch it only on
/// the support planes (`0` across either side) or the two ends ([`Frame::crosses`]); a
/// face lying in an end's plane through that end's vertex is the face the round ends on
/// (the pin's far cap and near caps).
///
/// A face whose box, or (a planar polygon of lines) whose vertices' extent, misses it is
/// clear at once; any other face, plane or curved, is decided over uv cells
/// ([`Frame::face`]): proved off it, or proved inside by a witness point. The pin proves
/// a curved face only off it (its certified box disjoint from both arms) and leaves the
/// rest unproven; here a curved face across the sweep is [`Sweep::Obstructed`] as a planar
/// one is.
fn sweep(body: &Brep, e: EdgeId, cap: &Cap) -> Sweep {
    let Some(g) = body.edge(e) else {
        return Sweep::Unproven;
    };
    let [s, t] = g.ends();
    let far = if s == cap.vertex { t } else { s };
    let Some(far) = body.vertex(far).filter(|_| s != t) else {
        return Sweep::Unproven;
    };
    let o = cap.point;
    let a = far.point() - o;
    let [u, w] = cap.spokes.map(|s| s.foot - o);
    let det = a.dot(u.cross(w));
    if !(det.abs() > 0.0 && det.is_finite()) {
        return Sweep::Unproven;
    }
    let tol = body.resolution().approx().mm();
    let frame = Frame {
        o,
        a,
        u,
        w,
        det,
        eps: [a, u, w].map(|x| tol / x.length()),
    };
    let ea = frame.eps[0];
    let corners = [o, far.point()].into_iter().flat_map(|p| [p, p + u, p + w]);
    let Some(bx) = Extent3d::hull(corners) else {
        return Sweep::Unproven;
    };
    let supports: Vec<FaceId> = g.fins().map(|f| f.face).collect();
    let mut seen = Sweep::Clear;
    for f in body.faces_meeting(bx) {
        if supports.contains(&f.id()) {
            continue;
        }
        match f.bounding_box().and_then(|b| frame.extent(b.corners())) {
            Some(x) if !frame.crosses(x) => continue,
            Some(_) => {}
            None => {
                seen = Sweep::Unproven;
                continue;
            }
        }
        let lines = f.loops().flat_map(scx_brep::Loop::uses).all(|us| {
            matches!(
                us.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        });
        if lines && matches!(f.surface(), Surface::Plane(_)) {
            let vertices = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|us| us.start().point());
            let Some(x) = frame.extent(vertices) else {
                seen = Sweep::Unproven;
                continue;
            };
            if !frame.crosses(x) {
                continue;
            }
            let [la, ha] = x[0];
            // an end face of the sweep: at the far vertex or the cap's, in that end's plane
            let at_end = |end: f64, v: VertexId| {
                (la - end).abs() <= ea
                    && (ha - end).abs() <= ea
                    && f.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .any(|us| us.start().id() == v)
            };
            if at_end(1.0, far.id()) || at_end(0.0, cap.vertex) {
                continue;
            }
        }
        let grow = tol + f.accuracy().map_or(0.0, |x| x.length().mm());
        match frame.face(f, grow) {
            Sweep::Clear => {}
            Sweep::Obstructed => return Sweep::Obstructed,
            Sweep::Unproven => seen = Sweep::Unproven,
        }
    }
    seen
}

/// The two rounds of a crowded turn at `v` of plane-line rounds and their caps, each
/// spoke beside the round's edge in its support's loop; `None` where the corner is no such
/// turn.
fn turn_caps(body: &Brep, plan: &Plan, v: VertexId) -> Option<([EdgeId; 2], [Cap; 2])> {
    let c = plan.corner(v)?;
    // a turn with one other edge closes on its mitre (row BL15)
    if c.kind() != CornerKind::Turn || c.others().len() < 2 {
        return None;
    }
    let &[a, b] = c.blended() else { return None };
    if !(corner::plane_round(body, a) && corner::plane_round(body, b)) {
        return None;
    }
    let caps = [a, b].map(|e| {
        corner::cap_by(
            body,
            plan,
            v,
            e,
            corner::Next::InLoop,
            corner::CapOn::Square,
        )
    });
    let [Some(ca), Some(cb)] = caps else {
        return None;
    };
    Some(([a, b], [ca, cb]))
}

/// Whether the caps of the rounds `edges` end them apart ([`two_caps`]' conditions): every
/// spoke along its edge, one shared spoke at one foot, each triangle beyond the other's
/// plane, and each proved clear of the body.
fn apart(
    body: &Brep,
    plan: &Plan,
    [a, b]: [EdgeId; 2],
    [ca, cb]: &[Cap; 2],
    meter: &mut Meter<'_>,
) -> Result<bool, Halt> {
    let tol = body.resolution().approx().mm();
    if !ca.spokes.iter().chain(&cb.spokes).all(Spoke::along) {
        return Ok(false);
    }
    let shared: Vec<(&Spoke, &Spoke)> = ca
        .spokes
        .iter()
        .flat_map(|x| cb.spokes.iter().map(move |y| (x, y)))
        .filter(|(x, y)| x.next == y.next)
        .collect();
    let [(x, y)] = shared.as_slice() else {
        return Ok(false);
    };
    if (x.foot - y.foot).length() > tol {
        return Ok(false);
    }
    let mut tris = [None, None];
    for ((e, cap), tri) in [(a, ca), (b, cb)].into_iter().zip(&mut tris) {
        if let Some(bows) = bows(body, cap, meter)? {
            *tri = triangle(body, e, cap, cap.on.is_some(), &bows, meter)?;
        }
    }
    let [Some(ta), Some(tb)] = tris else {
        return Ok(false);
    };
    // each triangle beyond the other cap's plane: the cap's normal points out of its round's
    // side for a concave round, into it for a convex one
    let away = |e: EdgeId| match plan_bend(plan, e) {
        Some(Bend::Concave) => Some(1.0),
        Some(Bend::Convex) => Some(-1.0),
        None => None,
    };
    let (Some(out_a), Some(out_b)) = (away(a), away(b)) else {
        return Ok(false);
    };
    if !(ta.beyond(&tb, out_b) && tb.beyond(&ta, out_a)) {
        return Ok(false);
    }
    Ok(clear(body, &ta, false, meter)? && clear(body, &tb, false, meter)?)
}

/// The bend of `e`'s chain in `plan`.
fn plan_bend(plan: &Plan, e: EdgeId) -> Option<Bend> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.covers(e)))
        .map(crate::Planned::bend)
}

/// Roundings, at the most, that the axes of a cone's frame are off unit and square
/// ([`scx_num::frame::AXIS_TOLERANCE`] and the point's own), for [`Triangle::beside_cone`].
const CONE_ROUNDING: usize = 64;

/// The cap's triangle: the vertex `o`, the plane's unit normal `n` and in-plane axes `u`,
/// `w`, the two feet, and the tolerance.
#[derive(Debug, Clone, Copy)]
struct Triangle {
    o: Point3,
    n: Vec3,
    u: Vec3,
    w: Vec3,
    feet: [Point3; 2],
    tol: f64,
}

impl Triangle {
    /// `q` in the plane's axes about the vertex.
    fn flat(&self, q: Point3) -> [f64; 2] {
        let d = q - self.o;
        [d.dot(self.u), d.dot(self.w)]
    }

    /// The triangle's corners in the plane's axes.
    fn corners(&self) -> [[f64; 2]; 3] {
        [[0.0, 0.0], self.flat(self.feet[0]), self.flat(self.feet[1])]
    }

    /// Whether the surface (over `uv`, the face's box in its parameters) misses the open
    /// triangle, as proved in closed form; `false` where it is not proved. The face may stand
    /// `grow` off a net `s`.
    fn clear_of(&self, s: &Surface, uv: Option<Extent2d>, grow: f64) -> bool {
        let tol = self.tol;
        match s {
            Surface::Plane(p) => {
                let m = Vec3::from(p.frame().z());
                let dir = self.n.cross(m);
                let len2 = dir.dot(dir);
                if len2 <= ALONG * ALONG {
                    // parallel: clear off the plane; on it, where the face's uv box lies
                    // across a line from the triangle (row BL38a)
                    if (p.frame().origin() - self.o).dot(self.n).abs() > tol {
                        return true;
                    }
                    let Some(b) = uv else { return false };
                    let corners = [
                        (b.x_min(), b.y_min()),
                        (b.x_max(), b.y_min()),
                        (b.x_max(), b.y_max()),
                        (b.x_min(), b.y_max()),
                    ]
                    .map(|(x, y)| self.flat(p.point(Point2::new(x, y))));
                    return self.apart(&corners);
                }
                // a point of both planes: `n.y = 0`, `m.y = b` about the vertex
                let b = (p.frame().origin() - self.o).dot(m);
                let x0 = dir.cross(self.n) * (b / len2);
                self.line_clear(self.flat(self.o + x0), [dir.dot(self.u), dir.dot(self.w)])
            }
            Surface::Cylinder(c) => {
                let a = Vec3::from(c.frame().z());
                if a.dot(self.n).abs() >= 1.0 - ALONG {
                    return self.arc_clear(c, uv);
                }
                if a.dot(self.n).abs() > ALONG {
                    return false;
                }
                let rho = c.radius().mm();
                let d = (c.frame().origin() - self.o).dot(self.n);
                if d.abs() > rho + tol {
                    return true;
                }
                let foot = c.frame().origin() - self.n * d;
                let h = (rho * rho - d * d).max(0.0).sqrt();
                let Some(side) = a.cross(self.n).normalized() else {
                    return false;
                };
                let side = Vec3::from(side);
                let dir = [a.dot(self.u), a.dot(self.w)];
                [h, -h]
                    .iter()
                    .all(|&k| self.line_clear(self.flat(foot + side * k), dir))
            }
            Surface::Sphere(sp) => {
                let rho = sp.radius().mm();
                let d = (sp.frame().origin() - self.o).dot(self.n);
                if d.abs() > rho + tol {
                    return true;
                }
                if d.abs() < rho - tol {
                    return false;
                }
                !self.holds(self.flat(sp.frame().origin() - self.n * d))
            }
            Surface::Nurbs(_) => self.clear_of_whole_net(s, uv, grow, 0.0),
            Surface::Cone(k) => self.apex_clear(k, uv) || self.beside_cone(k),
            _ => false,
        }
    }

    /// [`Self::clear_of`] of a net by all of its control points, for a face within `past` of the
    /// net over its domain ([`past_end`]). `uv` is the face's box.
    fn clear_of_whole_net(&self, s: &Surface, uv: Option<Extent2d>, grow: f64, past: f64) -> bool {
        let Some(uv) = uv else {
            return false;
        };
        let (true, Some(pts)) = (in_domain(s, uv), hull_of(s)) else {
            return false;
        };
        if s.normal(uv.mid(), [Approach::Above; 2])
            .is_some_and(|m| self.parted(m.as_vec(), &pts, past))
        {
            return true;
        }
        self.clear_of_net(&pts, grow + past, 0.0)
    }

    /// Whether a plane of unit normal `m` parts the triangle from the points `hull` of a net of
    /// positive weights (row `PF6955`): the net lies in its points' hull, so in the triangle's
    /// plane it stays across a line from the open triangle, but for the tolerance measured in
    /// that plane, as [`Self::line_clear`] measures a plane's line. `false` for `m` along the
    /// triangle's own normal, which parts nothing in its plane. The face may be `past` off the net.
    fn parted(&self, m: Vec3, hull: &[Point3], past: f64) -> bool {
        let across = m.cross(self.n).length();
        if !(across > ALONG) {
            return false;
        }
        let span = |points: &[Point3]| {
            points
                .iter()
                .map(|&q| (q - self.o).dot(m))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                    (a.min(x), b.max(x))
                })
        };
        let (lo, hi) = span(&[self.o, self.feet[0], self.feet[1]]);
        let (a, b) = span(hull);
        let slack = self.tol * across;
        b + past <= lo + slack || a - past >= hi - slack
    }

    /// Whether a net of positive weights, or a face within `grow` of it, misses the open triangle by
    /// its control points `hull`, each within `err` of the net's own. The net lies in their hull, so
    /// the face meets the triangle's plane where the net is within `grow` of it: within the
    /// hull's section by the slab of `grow` and the errors to either side. It is clear where a
    /// line of [`Self::partings`] has all of that section on its far side. The points within
    /// the tolerance of the plane are held there too: a net that runs along the plane that near is
    /// not clear of it.
    ///
    /// In the plane the net is held to the tolerance, and the face so to the tolerance and `grow`: a
    /// face with a side of the triangle for its edge is known there no better than its own
    /// record, and no bound could put it nearer.
    ///
    /// The section is the points in the slab and, on each of its two faces, where a segment
    /// between a point past that face and one before it crosses. The crossings matter: a net can
    /// cross the plane where none of its points is near it. They are not listed. With `x` a
    /// point's distance over the line and `d` its distance past the face, those of `a` (`d > 0`) and
    /// `b` (`d < 0`) cross at `(x_a |d_b| + x_b d_a) / (d_a + |d_b|)`, which is not over the line
    /// just where `x_a / d_a <= x_b / d_b`; so the greatest left side is held to the least right
    /// one: a plane through the line on that face, its slope between the two, parts the hull from
    /// the triangle there.
    fn clear_of_net(&self, hull: &[Point3], grow: f64, err: f64) -> bool {
        let far = hull
            .iter()
            .chain([&self.o, &self.feet[0], &self.feet[1]])
            .flat_map(|q| [q.x, q.y, q.z])
            .fold(0.0_f64, |m, c| m.max(c.abs()));
        // the points' distances here are rounded, over the coordinates
        let e = err + 64.0 * f64::EPSILON * far;
        // negated, so a value that is no number proves nothing
        if !(e < self.tol && grow.is_finite()) {
            return false;
        }
        let slab = grow + e;
        let near = slab.max(self.tol + e);
        let points: Vec<(f64, [f64; 2])> = hull
            .iter()
            .map(|&q| ((q - self.o).dot(self.n), self.flat(q)))
            .collect();
        if points.iter().all(|&(h, _)| h > near) || points.iter().all(|&(h, _)| h < -near) {
            return true;
        }
        self.partings().any(|(a, b, inward)| {
            let over = |p: [f64; 2]| inward * side_of(a, b, p) + e - self.tol;
            points
                .iter()
                .all(|&(h, p)| h.abs() > near || over(p) <= 0.0)
                && [1.0, -1.0].iter().all(|&face| {
                    let (mut past, mut before) = (f64::NEG_INFINITY, f64::INFINITY);
                    for &(h, p) in &points {
                        let d = face * h - slab;
                        if d > 0.0 {
                            past = past.max(over(p) / d);
                        } else if d < 0.0 {
                            before = before.min(over(p) / d);
                        }
                    }
                    past <= before
                })
        })
    }

    /// Whether a face on a cone whose apex is the triangle's vertex (within the tolerance) misses the open
    /// triangle (row PF3160: an earlier chamfer's cone ending at the vertex). `false` where it is not proved, and
    /// for a cone whose apex is elsewhere.
    ///
    /// The apex may stand off the triangle's plane by a part of the tolerance, and where the plane all but
    /// touches the cone along a ruling, its cut then spreads sideways like the square root of that. So no
    /// ruling is drawn: the cone, where it stands, is asked about the triangle drawn in by the tolerance from
    /// each side, which holds every point deeper than that.
    ///
    /// At a height `t` along the axis and `p` off it, a point is inside the face's nappe where
    /// `g = r + k t - |p| > 0`, and `g` is concave. So the smaller triangle is inside where its three corners
    /// are. It is outside where some `e` square to the axis, no longer than 1, has `e . p > r + k t` at all three: that is
    /// linear, so it holds over the triangle, and `|p| >= e . p`. The best `e` for the least of the three
    /// differences is a unit one toward a corner, a unit one that makes two of them equal, or a shorter one that
    /// makes all three equal. It is found in rounded numbers and then proved: the corners and both conditions
    /// are enclosed.
    fn apex_clear(&self, k: &scx_surface::Cone, uv: Option<Extent2d>) -> bool {
        let Some(uv) = uv else { return false };
        let apex = k.pole();
        let off = (apex.point - self.o).length();
        // a face that runs past its apex onto the other nappe may do so within the tolerance of the vertex
        let on_nappe = |v: f64| {
            let past = (v - apex.v) * k.half_angle() < 0.0;
            let at = k.point(Point2::new(uv.x_min(), v));
            !past || off + (at - apex.point).length() <= self.tol
        };
        if !(off <= self.tol && on_nappe(uv.y_min()) && on_nappe(uv.y_max())) {
            return false;
        }
        let Some(corners) = self.drawn_in(k.frame().origin()) else {
            return false;
        };
        let dot = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| a * x + b * y + c * z;
        let axes =
            [k.frame().x(), k.frame().y(), k.frame().z()].map(|a| [a.x, a.y, a.z].map(Ivl::from));
        // how far the stored axes are off unit and square moves a point by that share of its distance
        let [x, y, z] = axes;
        let one = Ivl::from(1.0);
        let skew = [dot(x, y), dot(y, z), dot(z, x)].map(|d| d.mag() * 2.0);
        let long = [dot(x, x), dot(y, y), dot(z, z)].map(|d| (d - one).mag());
        let share = skew.into_iter().chain(long).map(Ivl::from);
        let share = share.fold(Ivl::from(0.0), |sum, d| sum + d);
        let arm = corners
            .map(|q| dot(q, q).sqrt().hi)
            .into_iter()
            .fold(0.0, f64::max);
        let slack = (Ivl::from(arm) * share / (one - share)).hi;
        let (r, rate) = (Ivl::from(k.radius().mm()), Ivl::from(k.slope_along_z()));
        let at = corners.map(|q| {
            let [x, y, t] = axes.map(|a| dot(q, a) + Ivl::new(-slack, slack));
            (x, y, r + rate * t)
        });
        if at
            .iter()
            .all(|&(x, y, rho)| (rho - (x.square() + y.square()).sqrt()).is_positive())
        {
            return true;
        }
        let beyond = |[ex, ey]: [f64; 2], inner: bool| {
            let (ex, ey) = (Ivl::from(ex), Ivl::from(ey));
            let length = (ex.square() + ey.square()).sqrt();
            let length = if inner { one } else { length };
            at.iter()
                .all(|&(x, y, rho)| (ex * x + ey * y - length * rho).is_positive())
        };
        let mid = at.map(|(x, y, rho)| [x.mid(), y.mid(), rho.mid()]);
        let [a, b, c] = mid;
        let less = |p: [f64; 3], q: [f64; 3]| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
        // all three equal, where the plane passes the axis beyond the apex
        let ([ax, ay, ar], [bx, by, br]) = (less(a, c), less(b, c));
        let det = ax * by - ay * bx;
        let even = [(ar * by - ay * br) / det, (ax * br - ar * bx) / det];
        mid.iter().any(|&[x, y, _]| beyond([x, y], false))
            || [(a, b), (b, c), (c, a)].iter().any(|&(p, q)| {
                let [x, y, rise] = less(p, q);
                let length = fmath::hypot(x, y);
                let across = ((length - rise) * (length + rise)).max(0.0).sqrt();
                [across, -across]
                    .iter()
                    .any(|h| beyond([rise * x - h * y, rise * y + h * x], false))
            })
            || (fmath::hypot(even[0], even[1]) < 1.0 - ALONG && beyond(even, true))
    }

    /// The corners, from `origin`, of the triangle drawn in by the tolerance from each side: moved toward the
    /// centre of its inner circle by the tolerance's share of that circle's radius. `None` where nothing is
    /// proved to be left.
    fn drawn_in(&self, origin: Point3) -> Option<[[Ivl; 3]; 3]> {
        let apart = |p: Point3, q: Point3| {
            let d = Ivl::difference;
            [d(p.x, q.x), d(p.y, q.y), d(p.z, q.z)]
        };
        let length = |v: [Ivl; 3]| {
            let [x, y, z] = v.map(Ivl::square);
            (x + y + z).sqrt()
        };
        let [f0, f1] = self.feet;
        let sum = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| [a + x, b + y, c + z];
        let (a, b) = (apart(f0, self.o), apart(f1, self.o));
        let (along_a, along_b) = (length(a), length(b));
        let around = along_a + along_b + length(apart(f1, f0));
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        let twice = length([ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]);
        if !twice.is_positive() {
            return None;
        }
        let share = Ivl::from(self.tol) * around / twice;
        if !(share.hi < 1.0) {
            return None;
        }
        // each corner weighs as the side across from it
        let centre = sum(a.map(|x| x * along_b), b.map(|x| x * along_a)).map(|x| x / around);
        let (kept, moved) = (Ivl::from(1.0) - share, centre.map(|x| x * share));
        let start = sum(apart(self.o, origin), moved);
        Some([
            start,
            sum(start, a.map(|x| x * kept)),
            sum(start, b.map(|x| x * kept)),
        ])
    }

    /// Whether a cone misses the open triangle, read over the triangle alone (row `PF14202`: the round of a
    /// wall drawn with a draft, which touches the cap's plane's side along one ruling). `false` where it is
    /// not proved, and where the plane is square to the axis or meets the cone at its apex in reach.
    ///
    /// In the plane let `X` run along the axis's direction in it and `Y` across, from the cone's own origin, whose
    /// distance from the plane is `d`. With `m` the cosine between the normal and the axis and
    /// `s^2 = 1 - m^2`, a point of the plane stands `s X + m d` along the axis, and the cone of radius `r`
    /// and slope `k` meets the plane where
    ///
    /// `Y^2 = Q(X) = rho^2 - g^2`, `rho = r + k (s X + m d)`, `g = m X - s d`.
    ///
    /// Nothing here reaches for the apex, however far it is. Where `Q > 0` over the triangle's span `L` of `X`,
    /// both branches `Y = +-sqrt(Q)` are graphs there, and from the two linear forms
    /// `Y'' = -(m r + k d)^2 / Q^(3/2)`: a branch stands off its chord by no more than
    /// `L^2 (m r + k d)^2 / (8 Q^(3/2))`, and by nothing where the plane holds the apex. Each branch then has to
    /// pass the triangle's corners all on one side, but for the tolerance less that sag, as
    /// [`Self::line_clear`] asks of a line.
    ///
    /// Every step is enclosed, the two directions in the plane with it: where the axis is all but square to the
    /// plane, `X`'s is what is left of two equal vectors, and its enclosure is then so wide over the distance from
    /// the origin that nothing is proved. What the cone's own frame is off square, a few roundings, moves a point by
    /// that times its distance from the origin.
    fn beside_cone(&self, k: &scx_surface::Cone) -> bool {
        let unit = |v: [Ivl; 3]| {
            let [x, y, z] = v.map(Ivl::square);
            let length = (x + y + z).sqrt();
            (length, v.map(|c| c / length))
        };
        let wide = |v: Vec3| unit([v.x, v.y, v.z].map(Ivl::from)).1;
        let dot = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| a * x + b * y + c * z;
        let (n, axis) = (wide(self.n), wide(Vec3::from(k.frame().z())));
        let m = dot(n, axis);
        let ([nx, ny, nz], [ax, ay, az]) = (n, axis);
        let (s, along) = unit([ax - nx * m, ay - ny * m, az - nz * m]);
        let [x, y, z] = along;
        let across = [ny * z - nz * y, nz * x - nx * z, nx * y - ny * x];
        let o = k.frame().origin();
        let corners = [self.o, self.feet[0], self.feet[1]].map(|q| {
            let apart = Ivl::difference;
            [apart(q.x, o.x), apart(q.y, o.y), apart(q.z, o.z)]
        });
        let arm = corners
            .map(|q| unit(q).0.hi)
            .into_iter()
            .fold(0.0, f64::max);
        let slack = arm * gamma(CONE_ROUNDING);
        let part = |q, d| dot(q, d) + Ivl::new(-slack, slack);
        let (r, rate) = (Ivl::from(k.radius().mm()), Ivl::from(k.slope_along_z()));
        let [d0, d1, d2] = corners.map(|q| part(q, n));
        let d = d0.hull(d1).hull(d2);
        let squared = |x: Ivl| (r + rate * (s * x + m * d)).square() - (m * x - s * d).square();
        let at = corners.map(|q| (part(q, along), part(q, across)));
        let [(x0, _), (x1, _), (x2, _)] = at;
        let span = x0.hull(x1).hull(x2);
        let least = Ivl::from(squared(span).lo);
        if !least.is_positive() {
            return false;
        }
        let long = Ivl::difference(span.hi, span.lo);
        let sag = (long * (m * r + rate * d)).square() / (Ivl::from(8.0) * least * least.sqrt());
        let room = (Ivl::from(self.tol) - sag).lo;
        room >= 0.0
            && [1.0, -1.0].map(Ivl::from).into_iter().all(|branch| {
                let off = at.map(|(x, y)| y - branch * squared(x).sqrt());
                off.iter().all(|f| f.lo >= -room) || off.iter().all(|f| f.hi <= room)
            })
    }

    /// Whether face `f` misses the open triangle, decided over cells of its parameters (row
    /// `PF1291`): a cell the face's region is proved off ([`scx_brep::Face::side_of_cell`]),
    /// or whose certified surface box ([`Surface::box_over`], grown by the face's recorded
    /// accuracy) lies wholly on one side of the plane or casts on it a shadow (the hull of
    /// its corners in the plane) [`Self::apart`] from the triangle, holds none of it. A cell
    /// proved wholly in the face, its shadow [`Self::holds`] inside the triangle, with surface
    /// points (its uv corners) farther than the tolerance on both sides of the plane, is a
    /// witness: the face is connected over it and crosses the plane inside, so it is not
    /// clear. Other cells are halved across their longer side, at most [`CELLS`] in all
    /// (the pin's adaptive subdivision by an enclosure, as [`Frame::face`]; no retry).
    ///
    /// A face touching the plane along a line near the triangle (a support's spoke) is left
    /// unproved by its halves, which straddle the line to the last: the closed forms of
    /// [`Self::clear_of`] take the analytic ones, and where the line is an edge of the face on an
    /// iso line of its surface (a cylinder's NURBS image beside the wall it is tangent to, row
    /// PF6773) the cells are cut beside it first ([`Self::beside_edges`]).
    ///
    /// A cell's box lies along the coordinates' axes, so beside such a line slanted to them it
    /// is as deep as the line is long, however narrow the cell. A NURBS face left undecided is read
    /// again moved into the triangle's plane, along either of its sides (row PF6136).
    fn clear_over_cells(&self, f: scx_brep::Face<'_>, meter: &mut Meter<'_>) -> Result<bool, Halt> {
        let Some(uv) = whole_uv(f) else {
            return Ok(false);
        };
        let s = f.surface();
        let grow = f.accuracy().map_or(0.0, |x| x.length().mm());
        let cells = cut_cells(uv, self.beside_edges(f, uv)).unwrap_or_else(|| vec![uv]);
        // a face that is part of a longer net (a log's far side) can lie on one side of the plane
        // where the rest does not. Its uv box may pass its edge a little, where the net's next leg
        // leaves the plane, so each cell cut beside the edges is read by itself, all of it (row PF7373),
        // on the net's own copy where the face runs across its cut (row PF5973), and up to an open
        // end where it runs on past that, the way it may leave the net there charged
        let allow = self.tol / 64.0;
        if let (Surface::Nurbs(ns), Some(past)) = (s, past_end(f))
            && cells.iter().all(|&c| {
                f.side_of_cell(c) == Some(scx_brep::UvSide::Outside)
                    || scx_surface::on_own_copy(ns, &c).iter().all(|part| {
                        up_to_ends(ns, *part)
                            .filter(|part| in_domain(s, *part))
                            .and_then(|part| crate::insert::restricted_within(ns, &part, allow))
                            .and_then(|part| hull_of(&part.into()))
                            .is_some_and(|hull| self.clear_of_net(&hull, grow + past, allow))
                    })
            })
        {
            return Ok(true);
        }
        if let Some(clear) = self.over_cells(f, s, grow, cells.clone(), meter)? {
            return Ok(clear);
        }
        let Some(times) = moved_times(f) else {
            return Ok(false);
        };
        for foot in self.feet {
            let x = foot - self.o;
            let Some((moved, to, e)) = moved_into(s, self.o, x, self.n.cross(x)) else {
                continue;
            };
            let level = Self {
                o: to.apply(self.o),
                n: to.apply_vec(self.n),
                u: to.apply_vec(self.u),
                w: to.apply_vec(self.w),
                feet: self.feet.map(|q| to.apply(q)),
                tol: self.tol,
            };
            let room = grow + times * e;
            if level.over_cells(f, &moved, room, cells.clone(), meter)? == Some(true) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// [`Self::clear_over_cells`] of `f`'s region over `cells` of its uv box, on the surface `s`
    /// within `grow` of it; `None` where it is not decided.
    fn over_cells(
        &self,
        f: scx_brep::Face<'_>,
        s: &Surface,
        grow: f64,
        mut cells: Vec<Extent2d>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, Halt> {
        let mut left = CELLS;
        while let Some(cell) = cells.pop() {
            if left == 0 {
                return Ok(None);
            }
            left -= 1;
            meter.unit()?;
            let side = f.side_of_cell(cell);
            if side == Some(scx_brep::UvSide::Outside) {
                continue;
            }
            let Some(over) = s.box_over(cell).and_then(|b| b.expanded(grow)) else {
                return Ok(None);
            };
            let corners = over.corners();
            let off = corners.map(|q| (q - self.o).dot(self.n));
            if off.iter().all(|&d| d > 0.0) || off.iter().all(|&d| d < 0.0) {
                continue;
            }
            let shadow = corners.map(|q| self.flat(q));
            if self.apart(&shadow) {
                continue;
            }
            if side == Some(scx_brep::UvSide::Inside) && shadow.iter().all(|&q| self.holds(q)) {
                let (lo, hi) = (cell.min(), cell.max());
                let at = [(lo.x, lo.y), (hi.x, lo.y), (hi.x, hi.y), (lo.x, hi.y)]
                    .map(|(x, y)| (s.point(Point2::new(x, y)) - self.o).dot(self.n));
                if at.iter().any(|&d| d > self.tol) && at.iter().any(|&d| d < -self.tol) {
                    return Ok(Some(false));
                }
            }
            let Some(two) = halves(cell) else {
                return Ok(None);
            };
            cells.extend(two);
        }
        Ok(Some(true))
    }

    /// Where to cut the uv box `uv` of face `f` (the axis, 0 or 1, and the parameter): either side
    /// of each iso line an edge of `f` near the triangle runs along, so that the strip holding the
    /// line casts a shadow narrower than the tolerance and the cells beside it lie on one side of
    /// the edge. Where a cut falls decides nothing by itself: every cell is proved as any other.
    fn beside_edges<'a>(
        &'a self,
        f: scx_brep::Face<'a>,
        uv: Extent2d,
    ) -> impl Iterator<Item = (usize, f64)> + 'a {
        let s = f.surface();
        let near = Extent3d::hull([self.o, self.feet[0], self.feet[1]]);
        let sides = [uv.size().x, uv.size().y];
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .filter(move |u| {
                near.zip(u.edge().bounding_box())
                    .is_none_or(|(a, b)| a.intersect(b).is_some())
            })
            .filter_map(|u| match u.geom() {
                UseGeom::Pcurve { curve, interval } => Some((curve, interval)),
                UseGeom::Point(_) => None,
            })
            .flat_map(move |(curve, interval)| {
                let on = curve.enclose_over(interval.min(), interval.max());
                let at = curve.point(interval.mid());
                let axes = [
                    (on.x, sides[0], Vec2::new(1.0, 0.0)),
                    (on.y, sides[1], Vec2::new(0.0, 1.0)),
                ];
                axes.into_iter()
                    .enumerate()
                    // an iso line, to the rounding of a pcurve
                    .filter(|(_, (x, side, _))| x.hi - x.lo <= 1e-9 * side)
                    .flat_map(move |(k, (x, side, along))| {
                        let h = 1e-6 * side;
                        let speed = s.point(at + along * h).distance(s.point(at)) / h;
                        let step = 0.25 * self.tol / speed;
                        [(k, x.lo - step), (k, x.hi + step)]
                    })
            })
    }

    /// Whether the net face `f`, lying along a plane ([`near_plane`]), misses the open triangle by
    /// its edges (row `PF6955`): no point of the face lies deeper in the triangle than the
    /// tolerance.
    ///
    /// Take the net's plane `P` with unit normal `m`, the net within `off` of it, and `K` the part
    /// within `off` of `P` of the triangle drawn in by the tolerance: convex, and holding every
    /// point the face can share with that triangle. Project both along `m` onto `P`.
    /// - The face's normals over its uv box all lean to one side of `P`
    ///   ([`Surface::normal_cone_over`]), so the projection keeps the face's inside open and its
    ///   sense everywhere: a point off the rim's image has as many points of the face over it as
    ///   the rim winds about it.
    /// - The rim is its uses' images on the net and, where one image ends off the next's start,
    ///   the net between. Each piece is proved apart from `K` by a line with its chord on the
    ///   same side, so that count is one over all of `K`, and is read at `K`'s middle by the
    ///   chords, which turn about it as the pieces do.
    /// - An image is held by its edge's curve grown by the use's record and the edge's together,
    ///   whichever of them states the bound, and by its own two ends, read on the net: so nothing
    ///   is asked of the vertices' points or records. The curve is its own chord within a small
    ///   part of the tolerance, or else its box.
    ///
    /// Count zero is clear. It asks no foot of a point on the net, and nothing of the angle the
    /// two planes make: a net all but along the triangle's plane is taken at its own crossing. One
    /// within the tolerance of the whole triangle stands on it, and `K` is then all of it. `false`
    /// where a step is not proved: the cells decide.
    fn clear_of_flat_net(&self, f: scx_brep::Face<'_>) -> bool {
        let (Some((at, m, off)), Some(uv)) = (near_plane(f, self.tol), whole_uv(f)) else {
            return false;
        };
        let Some((axis, half)) = f.surface().normal_cone_over(uv) else {
            return false;
        };
        if !(axis.dot(m).abs() > axis.length() * (fmath::sin(half) + 1e-9)) {
            return false;
        }
        let mut k = self.corners().to_vec();
        for (a, b, c) in sides(self.corners()) {
            let inward = side_of(a, b, c).signum();
            if inward == 0.0 {
                return false;
            }
            k = clipped(&k, |p| inward * side_of(a, b, p) - self.tol);
        }
        let Some(hull) = hull_of(f.surface()) else {
            return false;
        };
        let size = [at, self.o, self.feet[0], self.feet[1]]
            .iter()
            .chain(&hull)
            .map(|q| q.to_vec().length())
            .fold(0.0, f64::max);
        let round = 64.0 * f64::EPSILON * size;
        let height = |[x, y]: [f64; 2]| (self.o + self.u * x + self.w * y - at).dot(m);
        if k.iter().any(|&p| height(p).abs() > off + self.tol) {
            let reach = off + self.tol * m.cross(self.n).length() + round;
            k = clipped(&k, |p| reach - height(p));
            k = clipped(&k, |p| reach + height(p));
        }
        if k.is_empty() {
            return true;
        }
        // the axes of `P`: the first across the triangle's normal where the planes differ
        let Some(u) = [m.cross(self.n), m.cross(self.u)]
            .into_iter()
            .find(|d| d.length() > 0.5)
            .and_then(Vec3::normalized)
            .map(Vec3::from)
        else {
            return false;
        };
        let w = m.cross(u);
        let onto = |q: Point3| [(q - self.o).dot(u), (q - self.o).dot(w)];
        let k: Vec<_> = k
            .iter()
            .map(|p| onto(self.o + self.u * p[0] + self.w * p[1]))
            .collect();
        let part = 1.0 / k.len() as f64;
        let mid = k
            .iter()
            .fold([0.0; 2], |s, p| [s[0] + p[0] * part, s[1] + p[1] * part]);
        let turn_of = |a: Point3, b: Point3| {
            let [a, b] = [a, b].map(|q| {
                let q = onto(q);
                [q[0] - mid[0], q[1] - mid[1]]
            });
            fmath::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1])
        };
        let mut turn = 0.0;
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let (Some([a, b]), Some([next, _])) = (image_ends(&u), image_ends(&u.next())) else {
                return false;
            };
            let [from, to] = [a, b].map(|p| f.surface().point(p));
            // how far the image may stray from what is read of its edge's curve
            let Some((held, stray)) = self.curve_held(u.edge()) else {
                return false;
            };
            let by = |r: Option<&scx_num::cert::Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
            let gap = stray + by(u.bound()) + by(u.edge().accuracy()) + round;
            let held: Vec<_> = held.into_iter().chain([from, to]).map(onto).collect();
            if !split_by_line(&k, &held, gap) {
                return false;
            }
            turn += turn_of(from, to);
            if b != next {
                let start = f.surface().point(next);
                let Some(over) = Extent2d::from_bounds(
                    b.x.min(next.x),
                    b.y.min(next.y),
                    b.x.max(next.x),
                    b.y.max(next.y),
                )
                .and_then(|x| f.surface().box_over(x)) else {
                    return false;
                };
                let over: Vec<_> = over
                    .corners()
                    .into_iter()
                    .chain([to, start])
                    .map(onto)
                    .collect();
                if !split_by_line(&k, &over, round) {
                    return false;
                }
                turn += turn_of(to, start);
            }
        }
        // a whole number of turns, a turn or more unless none
        turn.abs() < 1.0
    }

    /// Points whose hull holds the curve of edge `g` but for the distance returned with them: its
    /// two ends where it is all but straight, else its box's corners. `None` for an edge with no
    /// curve or no box.
    fn curve_held(&self, g: scx_brep::Edge<'_>) -> Option<(Vec<Point3>, f64)> {
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return None;
        };
        let bow = self.tol / 64.0;
        if is_line(g, bow) {
            // off the line by up to `bow`, and past an end by as much
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            return Some((ends.to_vec(), 2.0 * bow));
        }
        Some((g.curve_box()?.corners().to_vec(), 0.0))
    }

    /// Whether the plane face `f` misses the open triangle, in the box `bx`, by its edges (row
    /// `PF922`): none of them meets the open triangle, so the part of the face's plane in it lies
    /// wholly in the face or wholly off it, and a point of that part is off it. `false` for a face
    /// on any other surface.
    fn clear_of_face(&self, f: scx_brep::Face<'_>, bx: Extent3d) -> bool {
        self.clear_of_face_but(f, bx, &|_| false)
    }

    /// [`Self::clear_of_face`], the edges `skip` takes aside: an arc wall's circle, which
    /// meets the open triangle nowhere ([`arc_wall`], row `PF4315`).
    fn clear_of_face_but(
        &self,
        f: scx_brep::Face<'_>,
        bx: Extent3d,
        skip: &dyn Fn(scx_brep::Edge<'_>) -> bool,
    ) -> bool {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        if !self.edges_off_but(f, bx, skip) {
            return false;
        }
        let (origin, m) = (p.frame().origin(), Vec3::from(p.frame().z()));
        let dir = self.n.cross(m);
        let len2 = dir.dot(dir);
        let inside = if len2 <= ALONG * ALONG {
            Some(self.centre())
        } else {
            let b = (origin - self.o).dot(m);
            let x0 = dir.cross(self.n) * (b / len2);
            self.middle_of(self.flat(self.o + x0), [dir.dot(self.u), dir.dot(self.w)])
        };
        inside.is_some_and(|at| self.side_at(f, at) == Some(scx_brep::UvSide::Outside))
    }

    /// Whether the plane face `f`, flush with the triangle's plane, covers the whole open
    /// triangle (row `PF3985`, a step face [`step_split`] cuts back): none of its edges meets
    /// the open triangle, so the triangle lies wholly in the face or wholly off it, and its
    /// centre is in it.
    fn covered_by(&self, f: scx_brep::Face<'_>, bx: Extent3d) -> bool {
        self.covered_by_but(f, bx, &|_| false)
    }

    /// [`Self::covered_by`], the edges `skip` takes aside: an arc wall's circle, which meets
    /// the open triangle nowhere ([`arc_wall`], row `PF4315`).
    fn covered_by_but(
        &self,
        f: scx_brep::Face<'_>,
        bx: Extent3d,
        skip: &dyn Fn(scx_brep::Edge<'_>) -> bool,
    ) -> bool {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let m = Vec3::from(p.frame().z());
        self.n.cross(m).length() <= ALONG
            && (p.frame().origin() - self.o).dot(self.n).abs() <= self.tol
            && self.edges_off_but(f, bx, skip)
            && self.side_at(f, self.centre()) == Some(scx_brep::UvSide::Inside)
    }

    /// The triangle's centre, in the plane's axes.
    fn centre(&self) -> [f64; 2] {
        let [_, f0, f1] = self.corners();
        [(f0[0] + f1[0]) / 3.0, (f0[1] + f1[1]) / 3.0]
    }

    /// Where the point `at` of the triangle's plane (in its axes) lies against the plane face `f`;
    /// `None` where `f` is none or it is not decided.
    fn side_at(&self, f: scx_brep::Face<'_>, [x, y]: [f64; 2]) -> Option<scx_brep::UvSide> {
        let Surface::Plane(p) = f.surface() else {
            return None;
        };
        let at = self.o + self.u * x + self.w * y;
        let q = at - p.frame().origin();
        let uv = Point2::new(
            q.dot(Vec3::from(p.frame().x())),
            q.dot(Vec3::from(p.frame().y())),
        );
        f.contains_uv(uv)
    }

    /// Whether no edge of `f` but those `skip` takes (an arc wall's circle, row `PF4315`)
    /// meets the open triangle: a curved one whose box misses `bx`, or a line whose part
    /// within the tolerance of the plane lies apart from it.
    fn edges_off_but(
        &self,
        f: scx_brep::Face<'_>,
        bx: Extent3d,
        skip: &dyn Fn(scx_brep::Edge<'_>) -> bool,
    ) -> bool {
        let tol = self.tol;
        f.loops().flat_map(scx_brep::Loop::uses).all(|u| {
            let g = u.edge();
            if skip(g) {
                return true;
            }
            if !is_line(g, tol) {
                return g.bounding_box().is_some_and(|b| b.intersect(bx).is_none());
            }
            // the edge's part within the tolerance of the cap's plane
            let [a, b] = [g.start().point(), g.end().point()];
            let [da, db] = [a, b].map(|q| (q - self.o).dot(self.n));
            if (da > tol && db > tol) || (da < -tol && db < -tol) {
                return true;
            }
            let at = |to: f64| (to - da) / (db - da);
            let [lo, hi] = if (db - da).abs() > 0.0 {
                let [i, j] = [at(-tol), at(tol)];
                [i.min(j).max(0.0), i.max(j).min(1.0)]
            } else {
                [0.0, 1.0]
            };
            self.apart(&[lo, hi].map(|k| self.flat(a + (b - a) * k)))
        })
    }

    /// The middle of the part in the triangle of the line through `p` along `d`.
    fn middle_of(&self, p: [f64; 2], d: [f64; 2]) -> Option<[f64; 2]> {
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for (a, b, c) in sides(self.corners()) {
            let inward = side_of(a, b, c).signum();
            // the signed distance inward of the side's line: `g0 + k g1` at `p + k d`
            let g0 = inward * side_of(a, b, p);
            let g1 = inward * side_of(a, b, [p[0] + d[0], p[1] + d[1]]) - g0;
            if g1 > 0.0 {
                lo = lo.max(-g0 / g1);
            } else if g1 < 0.0 {
                hi = hi.min(-g0 / g1);
            } else if !(g0 > 0.0) {
                return None;
            }
        }
        let k = 0.5 * (lo + hi);
        (lo < hi && k.is_finite()).then(|| [p[0] + d[0] * k, p[1] + d[1] * k])
    }

    /// Whether a cylinder face whose axis is square to the plane misses the open triangle
    /// (row `BL38a`): off the plane over its uv box's axial range, or its circle's arc over
    /// the box's angular range on the far closed side of one of [`Self::apart`]'s lines.
    /// The arc is read from three points (its ends and middle); the most a line's signed
    /// distance reaches on it is at an end, or at the circle's point farthest along the
    /// line's normal where that lies on the arc's side of its chord.
    fn arc_clear(&self, c: &scx_surface::Cylinder, uv: Option<Extent2d>) -> bool {
        let tol = self.tol;
        let Some(b) = uv else { return false };
        let along = |v: f64| (c.point(Point2::new(b.x_min(), v)) - self.o).dot(self.n);
        let (lo, hi) = (along(b.y_min()), along(b.y_max()));
        if (lo > tol && hi > tol) || (lo < -tol && hi < -tol) {
            return true;
        }
        let rho = c.radius().mm();
        let centre = self.flat(c.frame().origin());
        let at = |u: f64| self.flat(c.point(Point2::new(u, b.y_min())));
        let (u0, u1) = (b.x_min(), b.x_max());
        let whole = c.domain().u.period().is_some_and(|t| u1 - u0 >= t);
        let ends = [at(u0), at(0.5 * (u0 + u1)), at(u1)];
        let [p0, pm, p1] = ends;
        // the arc holds the circle's point `q` where `q` is on its middle's side of the chord
        let on_arc = |q: [f64; 2]| {
            whole || {
                let s = side_of(p0, p1, pm);
                s.abs() > tol && side_of(p0, p1, q) * s.signum() >= -tol
            }
        };
        // the most `g(p) = k.p + k0` reaches on the arc
        let most = |k: [f64; 2], k0: f64| {
            let g = |p: [f64; 2]| k[0] * p[0] + k[1] * p[1] + k0;
            let kl = fmath::hypot(k[0], k[1]);
            let far = [centre[0] + rho * k[0] / kl, centre[1] + rho * k[1] / kl];
            let mut m = g(p0).max(g(p1));
            if kl.is_nan() || kl <= 0.0 || on_arc(far) {
                m = m.max(g(far));
            }
            m
        };
        let [_, f0, f1] = self.corners();
        let by_side = sides(self.corners()).iter().any(|&(a, bb, cc)| {
            let inward = side_of(a, bb, cc).signum();
            let d = [bb[0] - a[0], bb[1] - a[1]];
            let l = fmath::hypot(d[0], d[1]);
            if inward == 0.0 || l.is_nan() || l <= 0.0 {
                return false;
            }
            // `inward * side_of(a, b, p)`, linear in `p`
            let k = [-d[1] * inward / l, d[0] * inward / l];
            let k0 = -(k[0] * a[0] + k[1] * a[1]);
            most(k, k0) <= tol
        });
        let unit = |p: [f64; 2]| {
            let l = fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let by_corner = match (unit(f0), unit(f1)) {
            (Some(a), Some(bb)) => {
                unit([a[0] + bb[0], a[1] + bb[1]]).is_some_and(|m| most(m, 0.0) <= tol)
            }
            _ => false,
        };
        by_side || by_corner
    }

    /// Whether the line through `p` along `d` misses the open triangle.
    fn line_clear(&self, p: [f64; 2], d: [f64; 2]) -> bool {
        let len = fmath::hypot(d[0], d[1]);
        if len.is_nan() || len <= 0.0 {
            return false;
        }
        let s = self
            .corners()
            .map(|t| (d[0] * (t[1] - p[1]) - d[1] * (t[0] - p[0])) / len);
        let hi = s.iter().copied().fold(f64::MIN, f64::max);
        let lo = s.iter().copied().fold(f64::MAX, f64::min);
        !(hi > self.tol && lo < -self.tol)
    }

    /// Whether the triangle lies beyond `other`'s plane on the side `out` (`1` along its
    /// normal, `-1` against it): no corner nearer than the tolerance on the near side, and
    /// one corner farther than it on the far side (row `BL38b`).
    fn beyond(&self, other: &Self, out: f64) -> bool {
        let d = [self.o, self.feet[0], self.feet[1]].map(|q| out * (q - other.o).dot(other.n));
        d.iter().all(|&x| x >= -self.tol) && d.iter().any(|&x| x > self.tol)
    }

    /// Whether `q` lies in the open triangle farther than the tolerance from its sides.
    fn holds(&self, q: [f64; 2]) -> bool {
        sides(self.corners()).iter().all(|&(a, b, c)| {
            let inward = side_of(a, b, c).signum();
            inward != 0.0 && inward * side_of(a, b, q) > self.tol
        })
    }

    /// Lines with the open triangle on one side: each side's, and the one through the vertex square
    /// to the bisector of its corner. Two points of the line, and the sign of [`side_of`] on the
    /// triangle's side.
    fn partings(&self) -> impl Iterator<Item = ([f64; 2], [f64; 2], f64)> {
        let [o, f0, f1] = self.corners();
        let unit = |p: [f64; 2]| {
            let l = fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let corner = unit(f0)
            .zip(unit(f1))
            .and_then(|(a, b)| unit([a[0] + b[0], a[1] + b[1]]))
            .map(|m| (o, [m[1], -m[0]], 1.0));
        sides([o, f0, f1])
            .into_iter()
            .map(|(a, b, c)| (a, b, side_of(a, b, c).signum()))
            .filter(|&(_, _, inward)| inward != 0.0)
            .chain(corner)
    }

    /// Whether the points' hull misses the open triangle: one of [`Self::partings`] has every point
    /// on its far closed side.
    fn apart(&self, q: &[[f64; 2]]) -> bool {
        q.is_empty()
            || self
                .partings()
                .any(|(a, b, inward)| q.iter().all(|&p| inward * side_of(a, b, p) <= self.tol))
    }
}

/// Where the image of use `u` starts and ends in its surface's parameters, the loop's way round;
/// `None` for one that is a point.
fn image_ends(u: &scx_brep::Use<'_>) -> Option<[Point2; 2]> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
    Some(match u.sense() {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    })
}

/// The part of the convex polygon `q` where `inside`, a function linear in the point, is not
/// negative.
fn clipped(q: &[[f64; 2]], inside: impl Fn([f64; 2]) -> f64) -> Vec<[f64; 2]> {
    let mut kept = Vec::with_capacity(q.len() + 1);
    for (&a, &b) in q.iter().zip(q.iter().cycle().skip(1)) {
        let (da, db) = (inside(a), inside(b));
        if da >= 0.0 {
            kept.push(a);
        }
        if (da >= 0.0) != (db >= 0.0) {
            let t = da / (da - db);
            kept.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]);
        }
    }
    kept
}

/// Whether a line parts the hulls of `p` and `q` with more than `gap` between them. Of two convex
/// polygons apart, one has a side along such a line; the lines square to a side serve a segment,
/// which has no other side.
fn split_by_line(p: &[[f64; 2]], q: &[[f64; 2]], gap: f64) -> bool {
    let across = |s: &[[f64; 2]]| -> Vec<[f64; 2]> {
        s.iter()
            .enumerate()
            .flat_map(|(i, a)| {
                s.iter()
                    .skip(i + 1)
                    .map(move |b| [b[0] - a[0], b[1] - a[1]])
            })
            .filter_map(|d| {
                let l = fmath::hypot(d[0], d[1]);
                (l > 0.0).then(|| [d[0] / l, d[1] / l])
            })
            .flat_map(|d| [d, [-d[1], d[0]]])
            .collect()
    };
    let span = |s: &[[f64; 2]], d: [f64; 2]| {
        s.iter()
            .map(|x| x[0] * d[0] + x[1] * d[1])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    };
    [p, q].into_iter().flat_map(across).any(|d| {
        let ((a, b), (x, y)) = (span(p, d), span(q, d));
        x - b > gap || a - y > gap
    })
}

/// Each side of the triangle `t` with the corner across it.
fn sides(t: [[f64; 2]; 3]) -> [([f64; 2], [f64; 2], [f64; 2]); 3] {
    let [a, b, c] = t;
    [(a, b, c), (b, c, a), (c, a, b)]
}

/// The signed distance of `p` from the line through `a` and `b` (positive on its left).
fn side_of(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len = fmath::hypot(d[0], d[1]);
    if len.is_nan() || len <= 0.0 {
        return 0.0;
    }
    (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) / len
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `read` with a budget that never runs out.
    fn paid<T>(read: impl FnOnce(&mut Meter<'_>) -> Result<T, Halt>) -> T {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        read(&mut Meter {
            budget: &mut budget,
            stop: &stop,
        })
        .unwrap()
    }

    /// `read` asked of each grant short of the work `read` takes, or of about 64 of them spread over
    /// it, runs out, and is stopped under each by a stop that is set; the work it takes is returned.
    fn halts<T: core::fmt::Debug>(read: impl Fn(&mut Meter<'_>) -> Result<T, Halt>) -> u64 {
        let (mut spent, stop, set) = (Budget::unlimited(), Stop::new(), Stop::new());
        set.set();
        let mut meter = Meter {
            budget: &mut spent,
            stop: &stop,
        };
        read(&mut meter).unwrap();
        let whole = spent.used();
        let step = usize::try_from(whole / 64).unwrap().max(1);
        for grant in (0..whole).step_by(step).chain([whole - 1]) {
            for (stop, stopped) in [(&stop, false), (&set, true)] {
                let mut budget = Budget::new(grant);
                let got = read(&mut Meter {
                    budget: &mut budget,
                    stop,
                });
                let halted = match &got {
                    Err(Halt::Stopped) => stopped,
                    Err(Halt::Exhausted(_)) => !stopped,
                    Ok(_) => false,
                };
                assert!(halted, "{grant} of {whole}, stopped {stopped}: {got:?}");
                // nothing is done past the grant but the unit that ran out
                assert!(budget.used() <= grant + 1);
            }
        }
        whole
    }

    /// A cube of 20 with two edges of its top rounded by 2, the upright between them, its vertex under the
    /// rounds and its faces: the cube's own corner, or that of a notch cut down to height 12 (`notch`). The
    /// notch's walls go over into the rounds, which bend away from a fill of its upright where it ends.
    fn rounded_top(notch: bool) -> (Brep, EdgeId, VertexId, [FaceId; 2]) {
        use crate::Size;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cube = |at: Point3, size: f64| {
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let made = made::block(&at, [Length::from_mm(size); 3], &doc);
            made.unwrap().body
        };
        let mut b = cube(Point3::new(0.0, 0.0, 0.0), 20.0);
        if notch {
            let tool = cube(Point3::new(-1.0, -1.0, 12.0), 11.0);
            let cut = scx_boolean::BooleanOp::Subtract;
            b = scx_boolean::boolean(&b, &tool, cut, &mut cx).unwrap().body;
        }
        let on = |b: &Brep, q: [f64; 3]| {
            let at = |p: Point3| (p.x - q[0]).abs() + (p.y - q[1]).abs() < 1e-9;
            let on = |e: &scx_brep::Edge<'_>| {
                let (a, z) = (e.start().point(), e.end().point());
                at(a.midpoint(z)) && a.z.max(z.z) == q[2]
            };
            b.edges().find(on).unwrap().id()
        };
        let (corner, half) = if notch { (10.0, 5.0) } else { (0.0, 10.0) };
        let top = [[half, corner, 20.0], [corner, half, 20.0]];
        let ask = crate::BlendAsk {
            edges: top.map(|q| on(&b, q)).to_vec(),
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        };
        let b = crate::blend(&b, &[ask], &mut cx).unwrap().done.body;
        let e = b.edge(on(&b, [corner, corner, 18.0])).unwrap();
        let ends = [e.start(), e.end()];
        let v = ends.into_iter().find(|v| v.point().z == 18.0).unwrap().id();
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let e = e.id();
        (b, e, v, faces.try_into().unwrap())
    }

    /// A step 12 deep on a plate 30 long, past whose end at x = 30 it runs on by 6 over an underside that rises
    /// 45 degrees, `holes` square holes through the plate along x; the step's foot, its end there, the other
    /// edges that meet at it and the foot's faces.
    fn step(holes: u32) -> (Brep, (VertexId, EdgeId), Vec<EdgeId>, [FaceId; 2]) {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_planar::{Region, Segment};
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let sides = |at: &[[f64; 2]]| -> Vec<Segment> {
            (at.iter().zip(at.iter().cycle().skip(1)))
                .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
                .collect()
        };
        let mut solid = |outer: &[[f64; 2]], holes, at: Frame, [from, to]: [f64; 2]| {
            let region = Region::new(sides(outer), holes, doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(from), Length::from_mm(to));
            scx_make::extrude(&region, &at, span, &mut cx).unwrap().body
        };
        let holes = (0..holes).map(|i| {
            let (y, z) = (1.0 + 1.5 * f64::from(i % 16), -9.0 + f64::from(i / 16));
            sides(&[[y, z], [y, z + 0.5], [y + 0.5, z + 0.5], [y + 0.5, z]])
        });
        let plate = solid(
            &[[0.0, -10.0], [26.0, -10.0], [26.0, 0.0], [0.0, 0.0]],
            holes.collect(),
            Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
            [0.0, 30.0],
        );
        let step = solid(
            &[
                [0.0, 0.0],
                [30.0, 0.0],
                [36.0, 6.0],
                [36.0, 8.0],
                [0.0, 8.0],
            ],
            vec![],
            Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap(),
            [-26.0, -14.0],
        );
        let unite = scx_boolean::BooleanOp::Union;
        let b = scx_boolean::boolean(&plate, &step, unite, &mut PlainCx::new().cx(&doc));
        let b = b.unwrap().body;
        let (v, e, others) = {
            let end = Point3::new(30.0, 14.0, 0.0);
            let v = (b.vertices().find(|v| (v.point() - end).length() < 1e-9)).unwrap();
            let along = |e: &scx_brep::Edge<'_>| {
                let [a, z] = [e.start().point(), e.end().point()];
                (a - z).cross(Vec3::X).length() < 1e-9
            };
            let e = v.edges().find(along).unwrap().id();
            let others = v
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&x| x != e)
                .collect();
            (v.id(), e, others)
        };
        let faces: Vec<FaceId> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
        (b, (v, e), others, faces.try_into().unwrap())
    }

    /// The work of [`under_rising`] at the end of [`step`]'s foot, which finds the underside there; every short
    /// grant runs out, and a stop stops it at the start and on the way, both as themselves.
    fn rising_work(
        b: &Brep,
        (v, e): (VertexId, EdgeId),
        others: &[EdgeId],
        supports: [FaceId; 2],
    ) -> u64 {
        let read = |m: &mut Meter<'_>| {
            let at = (v, e, Bend::Concave);
            match under_rising(b, at, others, supports, m.budget, m.stop) {
                Ok(found) => Ok(found.unwrap().0),
                Err(PlanError::Stopped) => Err(Halt::Stopped),
                Err(PlanError::Exhausted(x)) => Err(Halt::Exhausted(x)),
                Err(other) => panic!("{other:?}"),
            }
        };
        let work = halts(read);
        for units in [work / 4, work / 2, work - 1] {
            let mut budget = Budget::unlimited();
            let got = crate::trace::stops_after(units, |stop| {
                read(&mut Meter {
                    budget: &mut budget,
                    stop,
                })
            });
            assert!(matches!(got, Err(Halt::Stopped)), "{units}: {got:?}");
            assert_eq!(budget.used(), units);
        }
        work
    }

    /// A foot that is a spline along its line: a unit for each pole and one for its ends, beside the 7 of the
    /// four planes.
    #[test]
    fn a_rising_overhang_pays_for_each_pole_of_the_foot() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let (b, at, others, supports) = step(0);
        for spans in [16_u32, 64, 256, 1024, 4096] {
            let EdgeShape::Curve { curve, interval } = b.edge(at.1).unwrap().shape() else {
                panic!("a curve")
            };
            let (curve, interval) = (curve.clone(), *interval);
            let t = |i: u32| match i {
                0 => interval.min(),
                _ if i == spans => interval.max(),
                _ => interval.min() + interval.length() * f64::from(i) / f64::from(spans),
            };
            let knots = (core::iter::once(t(0)).chain((0..=spans).map(t))).chain([t(spans)]);
            let poles = (0..=spans).map(|i| curve.point(t(i)).to_array()).collect();
            let knots = KnotVector::new(1, knots.collect()).unwrap();
            let line = NurbsCurve::new(knots, poles, None).unwrap();
            let mut draft = b.edit();
            draft.edge_mut(at.1).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(std::sync::Arc::new(line)),
                interval,
            };
            let b = draft.finish(&scx_brep::Document::default()).unwrap().0;
            let work = rising_work(&b, at, &others, supports);
            assert_eq!(work, u64::from(spans) + 2 + 7, "{spans}");
        }
    }

    /// The plate's end a net with many holes: each hole's loop is walked, and paid for.
    #[test]
    fn a_rising_overhang_pays_for_each_hole_of_the_end_face() {
        let [none, few, some, many] = [0, 8, 32, 128].map(|holes| {
            let (b, at, others, supports) = step(holes);
            let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            rising_work(&twin, at, &others, supports)
        });
        // four sides a hole, a unit at least for each
        assert!(few - none >= 4 * 8, "{none}, {few}");
        assert_eq!(
            [some - none, many - none],
            [4, 16].map(|k| k * (few - none))
        );
    }

    /// The class is read alike on a body and its spline copy, with the faces either way round, as far as the rail
    /// lies; every short grant runs out and a stop stops it, at the start and on the way.
    #[test]
    fn falls_away_pays_and_stops() {
        let (b, e, v, faces) = rounded_top(true);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (b, net) in [(&b, false), (&twin, true)] {
            for faces in [faces, [faces[1], faces[0]]] {
                let read = |m: &mut Meter<'_>| {
                    let at = (v, e, Bend::Concave);
                    FallsAway::at(b, at, faces, |_| Some([1.0, 0.5]), m.budget, m.stop)
                };
                let at = paid(|m| read(m)).unwrap();
                assert!(at.square && (at.normal - Vec3::Z).length() < 1e-9);
                // a net's poles are paid for in one charge, so a grant that ran out may have been passed by more
                // than a unit: nothing is read on it
                let ask = |grant: u64, stop: &Stop| {
                    let mut budget = Budget::new(grant);
                    let got = read(&mut Meter {
                        budget: &mut budget,
                        stop,
                    });
                    (got, budget.used())
                };
                let (free, set) = (Stop::new(), Stop::new());
                set.set();
                let whole = ask(u64::MAX, &free).1;
                assert!(ask(whole, &free).0.unwrap().is_some());
                for grant in 0..whole {
                    let short = ask(grant, &free).0;
                    assert!(
                        matches!(short, Err(Halt::Exhausted(_))),
                        "{net}, {grant}: {short:?}"
                    );
                    let stopped = ask(grant, &set).0;
                    assert!(
                        matches!(stopped, Err(Halt::Stopped)),
                        "{net}, {grant}: {stopped:?}"
                    );
                }
                for units in [whole / 4, whole / 2] {
                    let mut budget = Budget::unlimited();
                    let got = crate::trace::stops_after(units, |stop| {
                        read(&mut Meter {
                            budget: &mut budget,
                            stop,
                        })
                    });
                    assert!(matches!(got, Err(Halt::Stopped)), "{net}, {units}: {got:?}");
                }
                // a cut there is on the side the rounds bend to
                let cut = paid(|m| {
                    let at = (v, e, Bend::Convex);
                    FallsAway::at(b, at, faces, |_| Some([1.0; 2]), m.budget, m.stop)
                });
                assert!(cut.is_none());
                // no size at the wedge, no reach
                let none = paid(|m| {
                    let at = (v, e, Bend::Concave);
                    FallsAway::at(b, at, faces, |_| None, m.budget, m.stop)
                });
                assert!(none.is_none());
            }
        }
    }

    /// Whether a chamfer went past an end of its edge is read off the body it made: the rounds of the top cut it
    /// past the upper end, and it ends in the plane of the lower one. Every short grant runs out.
    #[test]
    fn a_chamfer_past_its_end_is_seen_on_the_body() {
        use crate::Size;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::units::Length;
        let (b, e, up, _) = rounded_top(false);
        let edge = b.edge(e).unwrap();
        let low = if edge.start().id() == up {
            edge.end().id()
        } else {
            edge.start().id()
        };
        let ask = crate::BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(1.0))),
            section: Section::Chord,
        };
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = crate::blend(&b, &[ask], &mut cx).unwrap();
        for (v, out, want) in [(up, Vec3::Z, true), (low, -Vec3::Z, false)] {
            let past = |grant: u64| {
                let mut budget = Budget::new(grant);
                let on = (&made.done.body, &made.made[..]);
                let got = crate::insert::went_past(&b, (v, [e, e], out), on, &mut budget, &stop);
                (got, budget.used())
            };
            let (got, used) = past(u64::MAX);
            assert_eq!(got.unwrap(), want);
            for grant in 0..used {
                let short = past(grant).0.unwrap_err();
                assert_eq!(
                    short.kind(),
                    scx_num::error::ErrorKind::Exhausted,
                    "{grant}"
                );
            }
        }
    }

    /// A straight spline whose last pole alone stands off its line is read to there, each pole paid for:
    /// four times the poles, four times the work.
    #[test]
    fn a_line_missed_at_its_last_pole_is_paid_to_there() {
        use std::sync::Arc;
        let work = |n: usize, off: f64| {
            let mut knots = vec![0.0; 2];
            knots.extend((1..n - 1).map(|i| i as f64));
            knots.extend([(n - 1) as f64; 2]);
            let mut points: Vec<[f64; 3]> = (0..n).map(|i| [i as f64, 0.0, 0.0]).collect();
            // the ends stay on the line, and the pole before the last leaves it
            points[n - 2][1] = off;
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            let over = Extent1d::new(0.0, (n - 1) as f64).unwrap();
            assert_eq!(paid(|m| line_paid(&c, over, 1e-5, m)), off == 0.0);
            halts(|m| line_paid(&c, over, 1e-5, m))
        };
        let (short, long) = (work(100, 1.0), work(400, 1.0));
        assert!(short >= 99, "{short}");
        assert!(long >= 4 * short - 4, "{short} {long}");
        assert_eq!(work(100, 0.0), short + 1);
    }

    /// A blend's rails from its own size are those of the size asked, for each kind a chamfer has.
    #[test]
    fn set_back_is_the_size_asked() {
        use crate::Size;
        use crate::plan::plan;
        use scx_num::units::Length;
        let (b, e, _, faces) = rounded_top(false);
        let mm = Length::from_mm;
        let sizes = [
            (Size::Radius(mm(1.5)), Section::Circle),
            (Size::Radius(mm(1.5)), Section::Chord),
            (Size::ChordWidth(mm(1.5)), Section::Chord),
            (
                Size::Chamfer(crate::Chamfer::Equal(mm(1.5))),
                Section::Chord,
            ),
            (
                Size::Chamfer(crate::Chamfer::Distances {
                    first: mm(1.5),
                    second: mm(0.4),
                    along: faces[1],
                }),
                Section::Chord,
            ),
            (
                Size::Chamfer(crate::Chamfer::DistanceAngle {
                    distance: mm(1.5),
                    angle: 0.4,
                    along: faces[0],
                }),
                Section::Chord,
            ),
        ];
        for (size, section) in sizes {
            let wedge = core::f64::consts::FRAC_PI_2;
            let want = size.at_wedge(e, faces, wedge, section).unwrap().setbacks;
            let name = format!("{size:?}");
            let ask = crate::BlendAsk {
                edges: vec![e],
                size,
                section,
            };
            let tol = b.resolution().approx();
            let made = plan(&b, &[ask], tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let (run, _) = corner::planned_of(&made, e)
                .and_then(|p| p.run_ending(e, b.edge(e).unwrap().start().id()))
                .unwrap();
            let got = set_back(run.blend(), wedge).unwrap();
            let got = if run.faces() == faces {
                got
            } else {
                [got[1], got[0]]
            };
            for (got, want) in got.into_iter().zip(want) {
                assert!((got - want).abs() < 1e-12, "{name}: {got} {want}");
            }
        }
    }

    /// [`agree`] either way round, over the box of half width 1 about the z axis, `high` up.
    fn agreed(a: &Surface, b: &Surface, high: f64) -> [bool; 2] {
        let over = Extent3d::hull([Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, high)])
            .unwrap()
            .corners();
        [agree(a, b, over, 1e-5), agree(b, a, over, 1e-5)]
    }

    /// t2's review 1320V (PF9162): two lines wholly on a net's surface, whose undecided search asked
    /// [`stands_off`] and was told no hold. Nothing proves either off the surface.
    #[test]
    fn a_line_on_the_surface_is_never_told_to_stand_off_it() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let net = |u: [f64; 2], rows: [[f64; 3]; 4]| -> Surface {
            let ends = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let net = Net::new(2, 2, rows.to_vec()).unwrap();
            NurbsSurface::new(ends(u), ends([0.0, 1.0]), net, None)
                .unwrap()
                .into()
        };
        let line = |[x, y, z]: [f64; 3], [a, b, c]: [f64; 3]| -> Curve {
            scx_curve::Line::new(Point3::new(x, y, z), Vec3::new(a, b, c))
                .unwrap()
                .into()
        };
        let res = Resolution::default();
        let told = |curve: &Curve, over: Extent1d, s: &Surface| {
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let u = match s.domain().u {
                scx_num::domain::ParamDomain::Bounded(u) => u,
                other => panic!("{other:?}"),
            };
            let on = Extent2d::from_bounds(u.min(), 0.0, u.max(), 1.0).unwrap();
            let search = curve_on_surface(curve, &over, s, &on, res, budget, &stop);
            assert!(
                matches!(search, Err(SurfaceError::Undecided { .. })),
                "{search:?}"
            );
            stands_off((curve, &over), s, res, budget, &stop).unwrap()
        };
        // one unit in the last place wide in `u`: no `u` lies between the sides, 1 mm either way of
        // the line, and an inversion's foot is on one of them
        let thin = net(
            [1.0, 1.0_f64.next_up()],
            [
                [-1.0, 0.0, 0.0],
                [-1.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ],
        );
        let up = line([0.0; 3], [0.0, 1.0, 0.0]);
        assert!(!told(&up, Extent1d::new(0.0, 1.0).unwrap(), &thin));
        // `x = 3 y, z = 0` is the net's own line at `v = 1/2`; 2^37 down its parameter a point of the
        // curve is evaluated 9.6e-6 mm off it
        let leaning = net(
            [0.0, 1.0],
            [
                [-2.0, -1.0, -1.0],
                [-4.0, -1.0, 1.0],
                [4.0, 2.0, -1.0],
                [8.0, 2.0, 1.0],
            ],
        );
        let h = 137_438_953_472.0; // 2^37
        let far = line([-3.0 * h, -h, 0.0], [3.0, 1.0, 0.0]);
        let over = Extent1d::new(h, h + 1.000_244_140_625).unwrap();
        assert!(!told(&far, over, &leaning));
        // a line that does leave is told to, on a net and on a plane
        let off = line([0.0, 0.0, 0.0], [0.0, 1.0, 0.01]);
        let one = Extent1d::new(0.0, 1.0).unwrap();
        let level = Surface::Plane(scx_surface::Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0])));
        for s in [&thin, &level] {
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            assert!(stands_off((&off, &one), s, res, budget, &stop).unwrap());
            assert!(!stands_off((&up, &one), s, res, budget, &stop).unwrap());
        }
    }

    fn frame(at: [f64; 3], z: [f64; 3]) -> scx_num::frame::Frame {
        let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
        scx_num::frame::Frame::new(
            Point3::new(at[0], at[1], at[2]),
            v(z),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap()
    }

    /// The rail `uv(t) = (t, 0)` round a cylinder of radius 5 about z, `P(t)` its point, walked from
    /// `from` and met from `start` with the plane `x = P(at).x`, its normal +x: the station `corner::station_on` finds,
    /// and what [`first_reached`] says of it within `budget`.
    fn walked(
        [from, start]: [f64; 2],
        at: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> (f64, Result<bool, Halt>) {
        let z = scx_num::frame::Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let five = scx_num::units::Length::from_mm(5.0);
        let surface =
            Surface::Cylinder(scx_surface::Cylinder::new(z, five, Sense::Forward).unwrap());
        let along = Vec2::new(1.0, 0.0);
        let curve = Curve2::Line(scx_curve::Line2::new(Point2::new(0.0, 0.0), along).unwrap());
        let on = |t: f64| surface.point(curve.point(t));
        let (at, n, tol) = (on(at), Vec3::new(1.0, 0.0, 0.0), 5e-6);
        let rate = surface
            .jet::<1>(curve.point(start), [Approach::Above; 2])
            .get(1, 0)
            .unwrap();
        let foot = corner::station_on(on, (at, n), start, rate, tol).unwrap();
        let rail = Rail {
            surface: &surface,
            curve: &curve,
            over: None,
        };
        (
            foot,
            first_reached(&rail, (at, n), [from, foot], tol, budget, stop),
        )
    }

    /// t2's review 1325A: beside the cylinder's farthest point the rail nears the plane by 1.6e-6
    /// a unit, so a foot 2.0e-6 past the plane is on it within the tolerance and stands 0.0045 mm
    /// past the crossing. It is refused, walked either way.
    #[test]
    fn a_foot_a_long_way_past_its_rails_crossing_is_not_the_first_reached() {
        for side in [1.0, -1.0] {
            let ends = [-0.5 * side, -1e-5 * side];
            let (foot, took) = walked(ends, -0.005 * side, &mut Budget::unlimited(), &Stop::new());
            assert!(
                (foot - ends[1]).abs() < 1e-15,
                "side {side}: the foot is at {foot}"
            );
            assert_eq!(took, Ok(false), "side {side}");
        }
    }

    /// A rail that crosses the plane steeply, 2.5 round from the cylinder's farthest point: its first crossing is taken either way, the
    /// one after a whole turn more and the one back through the plane are not. The walk is charged to
    /// the operation and stops with it.
    #[test]
    fn a_rails_first_crossing_is_taken_and_a_later_one_is_not() {
        let (met, turn) = (2.5, 5.0 * core::f64::consts::TAU);
        for side in [1.0, -1.0] {
            let walk = |from: f64, start: f64, budget: &mut Budget, stop: &Stop| {
                walked([from * side, start * side], met, budget, stop)
            };
            let mut spent = Budget::unlimited();
            let (foot, took) = walk(-4.0, -2.4, &mut spent, &Stop::new());
            assert!((foot + met * side).abs() < 1e-9, "side {side}: {foot}");
            assert_eq!(took, Ok(true), "side {side}");
            for (from, start) in [(-4.0 - turn, -2.4), (-4.0, 2.4)] {
                let (_, took) = walk(from, start, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(took, Ok(false), "side {side}, from {from} to {start}");
            }
            let mut short = Budget::new(spent.used() - 1);
            let (_, took) = walk(-4.0, -2.4, &mut short, &Stop::new());
            assert!(matches!(took, Err(Halt::Exhausted(_))), "side {side}");
            let stop = Stop::new();
            stop.set();
            let (_, took) = walk(-4.0, -2.4, &mut Budget::unlimited(), &stop);
            assert_eq!(took, Err(Halt::Stopped), "side {side}");
        }
    }

    /// A net of degree one with a stated period of 5 in `u`, whose rows stand at `rows` of `(x, z)`.
    fn cut_net(rows: [[f64; 2]; 6]) -> Surface {
        let u = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]);
        let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
        let points = rows
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let points = scx_nurbs_surface::Net::new(6, 2, points).unwrap();
        let net = scx_nurbs_surface::NurbsSurface::new(u.unwrap(), v.unwrap(), points, None)
            .unwrap()
            .with_stated_period(ParamAxis::U)
            .unwrap();
        Surface::Nurbs(std::sync::Arc::new(net))
    }

    /// What [`first_reached`] says of the rail `uv(t) = (t + shift, 0.5)` on [`cut_net`] of `rows`:
    /// walked between `ends` to the plane `z = 0` of normal `up` along z, over `over` alone where it is
    /// traced.
    fn over_the_cut(
        rows: [[f64; 2]; 6],
        ends: [f64; 2],
        (up, shift): (f64, f64),
        over: Option<[f64; 2]>,
    ) -> bool {
        let surface = cut_net(rows);
        let start = Point2::new(shift, 0.5);
        let line = scx_curve::Line2::new(start, Vec2::new(1.0, 0.0)).unwrap();
        let rail = Rail {
            surface: &surface,
            curve: &Curve2::Line(line),
            over,
        };
        let plane = (Point3::ORIGIN, Vec3::new(0.0, 0.0, up));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        first_reached(&rail, plane, ends, 5e-6, &mut budget, &stop).unwrap()
    }

    /// The rows of the net of t2's review 1326C, its end rows `2 d` apart: it climbs
    /// by 1e-6 a unit each side of the cut.
    fn stepped(d: f64) -> [[f64; 2]; 6] {
        let h = 1e-6;
        [
            [0.0, -d],
            [1.0, h - d],
            [1.0, 3.0 + h],
            [-1.0, 3.0 - h],
            [-1.0, d - h],
            [0.0, d],
        ]
    }

    /// A step down at a net's cut lets the rail cross again, 0.02 past its first crossing, and a step
    /// up takes it over the plane with no crossing at all. Neither foot is taken, walked either way;
    /// the same net closed to the bit is.
    #[test]
    fn a_step_at_a_nets_cut_proves_no_first_crossing() {
        for side in [1.0, -1.0] {
            for (d, foot, want) in [(1e-8, 0.01, false), (-1e-8, 0.0, false), (0.0, 0.0, true)] {
                let took = over_the_cut(stepped(d), [-0.75 * side, foot * side], (side, 0.0), None);
                assert_eq!(took, want, "side {side}, d {d}");
            }
        }
    }

    /// A step between two pieces of the way: walked down in `u` the rail crosses the plane 1e-8 of a
    /// unit before the cut, steps back short of it there, stays short and crosses again at -1.25. The
    /// first halving of the way cuts it at the net's cut. The net closed to the bit does not cross
    /// there, and its foot is taken. A cell that only touches the cut, from either side, has the
    /// step at its border.
    #[test]
    fn a_step_between_two_pieces_of_the_way_is_seen() {
        let ends = [1.25, -1.25];
        // the bracket is the widest halving of the way within 5e-6 of the foot, at 4 mm a unit
        let start = ends[1] + 2.5 / f64::from(1 << 21);
        let shift = -ends[0].midpoint(start);
        for (d, want) in [(1e-8, false), (-1e-8, true)] {
            let rows = [
                [0.0, d],
                [1.0, -1.0],
                [1.0, -2.0],
                [-1.0, 3.0],
                [-1.0, -1.0],
                [0.0, -1e-8],
            ];
            let took = over_the_cut(rows, ends, (1.0, shift), None);
            assert_eq!(took, want, "d {d}");
        }
        let line = scx_curve::Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap();
        for (d, closed) in [(1e-8, false), (0.0, true)] {
            let rail = Rail {
                surface: &cut_net(stepped(d)),
                curve: &Curve2::Line(line),
                over: None,
            };
            let over =
                |a: f64, b: f64| rail.unbroken(Extent2d::from_bounds(a, 0.4, b, 0.6).unwrap());
            for (a, b) in [(0.0, 1.0), (-1.0, 0.0), (4.0, 5.0), (5.0, 6.0)] {
                assert_eq!(over(a, b), closed, "d {d}, over {a} to {b}");
            }
            assert!(over(0.5, 4.5), "d {d}");
        }
    }

    /// The whole of the way has to lie in a traced rail's spans, not the bracket alone.
    #[test]
    fn a_way_that_leaves_the_trace_is_not_proved() {
        for side in [1.0, -1.0] {
            for (reach, want) in [(0.5, false), (0.75, false), (1.0, true)] {
                let over = Some([-reach, reach]);
                let from = if reach == 0.75 { -0.8 } else { -0.75 };
                let took = over_the_cut(stepped(0.0), [from * side, 0.0], (side, 0.0), over);
                assert_eq!(took, want, "side {side}, trace to {reach}");
            }
        }
    }

    /// t2's review 1247V: two planes 8e-10 apart in direction are one over a small part and two over
    /// a long one, whichever is asked first and wherever on either plane its frame stands.
    #[test]
    fn two_planes_are_one_by_the_part_they_are_used_over_alone() {
        let plane = |at: [f64; 3], tilt: f64| {
            Surface::Plane(scx_surface::Plane::new(frame(at, [tilt, 0.0, 1.0])))
        };
        let leaning = [
            plane([0.0, 0.0, 0.0], 8e-10),
            plane([1e5, 0.0, -8e-5], 8e-10),
        ];
        for level in [plane([0.0, 0.0, 0.0], 0.0), plane([1e5, 0.0, 0.0], 0.0)] {
            for leans in &leaning {
                assert_eq!(agreed(&level, leans, 1.0), [true; 2]);
                let far = [Point3::new(0.0, 0.0, 0.0), Point3::new(1e5, 0.0, 0.0)];
                assert!(!agree(&level, leans, far, 1e-5) && !agree(leans, &level, far, 1e-5));
            }
        }
        // turned over it is the same plane; a step over it is another
        let down = Surface::Plane(scx_surface::Plane::new(frame(
            [3.0, 4.0, 0.0],
            [0.0, 0.0, -1.0],
        )));
        let level = plane([0.0, 0.0, 0.0], 0.0);
        assert_eq!(agreed(&level, &down, 1.0), [true; 2]);
        assert_eq!(
            agreed(&level, &plane([0.0, 0.0, 2e-5], 0.0), 1.0),
            [false; 2]
        );
    }

    /// The corner between two walls, its lower vertex the origin and the edge up from it, over two
    /// undersides split from the vertex along `x = y`, a step up of 1 past their side edges: `long`
    /// along `x` and 2 along `y`. The underside beside `y` is the net `z = k x y (x - y)(y - 2)(x + 4)`
    /// where `bulge` is `k`, the other `z = 0`, both over the square `-4..6`. Each holds both
    /// side edges and every edge of its own exactly. With `turned` the two walls change places.
    fn between_nets(long: f64, bulge: f64, turned: bool) -> (Brep, [FaceId; 2]) {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        let doc = Document::default();
        let at = |x: f64, y: f64, z: f64| {
            if turned {
                Point3::new(y, x, z)
            } else {
                Point3::new(x, y, z)
            }
        };
        let points = [
            at(0.0, 0.0, 0.0),
            at(-4.0, -4.0, 0.0),
            at(long, -4.0, 0.0),
            at(long, 0.0, 0.0),
            at(0.0, 2.0, 0.0),
            at(-4.0, 2.0, 0.0),
            // the step past the side along x, then past that along y
            at(long, -4.0, 1.0),
            at(6.0, -4.0, 1.0),
            at(6.0, 0.0, 1.0),
            at(long, 0.0, 1.0),
            at(-4.0, 2.0, 1.0),
            at(0.0, 2.0, 1.0),
            at(0.0, 6.0, 1.0),
            at(-4.0, 6.0, 1.0),
            // the top
            at(0.0, 0.0, 10.0),
            at(-4.0, -4.0, 10.0),
            at(6.0, -4.0, 10.0),
            at(6.0, 0.0, 10.0),
            at(0.0, 6.0, 10.0),
            at(-4.0, 6.0, 10.0),
        ];
        let rings: [&[usize]; 13] = [
            &[0, 3, 2, 1],
            &[1, 5, 4, 0],
            &[2, 3, 9, 6],
            &[9, 8, 7, 6],
            &[1, 2, 6, 7, 16, 15],
            &[7, 8, 17, 16],
            &[8, 9, 3, 0, 14, 17],
            &[4, 5, 10, 11],
            &[13, 12, 11, 10],
            &[0, 4, 11, 12, 18, 14],
            &[12, 13, 19, 18],
            &[13, 10, 5, 1, 15, 19],
            &[15, 16, 17, 14, 18, 19],
        ];
        let rings = rings.map(|r| {
            let mut r = r.to_vec();
            if turned {
                r.reverse();
            }
            r
        });
        let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
        let b = scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        // the coefficient `i` over -4..6 of a cubic, by powers
        let part = |c: [f64; 4], i: usize| {
            let [r, s, t] = [0, 1, 2].map(|k| if k < i { 6.0 } else { -4.0 });
            c[0] + c[1] * (r + s + t) / 3.0
                + c[2] * (r * s + s * t + t * r) / 3.0
                + c[3] * r * s * t
        };
        let net = |k: f64| {
            // over (y, x), its normal down
            patch(3, 3, |i, j| {
                let [x, y] = if turned { [i, j] } else { [j, i] };
                let z = part([0.0, 0.0, 4.0, 1.0], x) * part([0.0, -2.0, 1.0, 0.0], y)
                    - part([0.0, 4.0, 1.0, 0.0], x) * part([0.0, 0.0, -2.0, 1.0], y);
                let place = |i: usize| -4.0 + 10.0 * i as f64 / 3.0;
                [place(j), place(i), k * z]
            })
        };
        let under = |q: Point3| {
            let on = |f: &scx_brep::Face<'_>| {
                let mut c = f.uses().map(|u| u.start().point());
                f.uses().all(|u| u.start().point().z == 0.0) && c.any(|p| p.distance(q) < 1e-9)
            };
            b.faces().find(on).unwrap().id()
        };
        let faces = [under(at(long, 0.0, 0.0)), under(at(0.0, 2.0, 0.0))];
        let mut draft = b.edit();
        for (f, s) in faces.into_iter().zip([net(0.0), net(bulge)]) {
            let loops: Vec<Vec<_>> = b
                .face(f)
                .unwrap()
                .record()
                .loops
                .iter()
                .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
                .collect();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let (loops, _) = draft
                .fitted_loops(
                    &s,
                    &loops,
                    &[],
                    &doc,
                    scx_brep::op::Proofs::Prove,
                    &mut budget,
                    &stop,
                )
                .unwrap();
            draft
                .edit_face(f, |r| {
                    r.surface = s;
                    r.loops = loops;
                })
                .unwrap();
        }
        (draft.finish(&doc).unwrap().0, faces)
    }

    /// t2's review 1257O: two undersides on different nets, each holding both side edges, the nets
    /// 0.02 apart at `(2, 1)`. With side edges as long, or one longer by half the tolerance, neither
    /// is taken, whichever support comes first and whichever wall is which: the end has no hold, it is
    /// no short side's, and the round is refused. One longer by more is taken in every order, and either
    /// where the two are one net. The nets are the review's with two factors more, which make every
    /// edge of a face straight and on its net.
    #[test]
    fn of_two_nets_that_both_hold_neither_is_taken_by_order() {
        use crate::{Size, plan::plan};
        use scx_brep::op::PlainCx;
        use scx_num::units::Length;
        let doc = scx_brep::Document::default();
        let tol = doc.resolution().approx();
        let bulge = -0.02 / 12.0;
        for (long, k, want) in [
            (2.0, bulge, Some(None)),
            (2.0 + 0.5 * tol.mm(), bulge, Some(None)),
            (2.0 - 0.5 * tol.mm(), bulge, Some(None)),
            (2.5, bulge, Some(Some(0))),
            (1.5, bulge, Some(Some(1))),
            (2.0, 0.0, None),
        ] {
            for turned in [false, true] {
                let (b, faces) = between_nets(long, k, turned);
                let e = b
                    .edges()
                    .find(|e| {
                        e.ends().iter().all(|&v| {
                            let p = b.vertex(v).unwrap().point();
                            p.x == 0.0 && p.y == 0.0
                        })
                    })
                    .unwrap();
                let v = b.vertices().find(|v| v.point() == Point3::ORIGIN).unwrap();
                let mut others: Vec<EdgeId> = v
                    .edges()
                    .map(scx_brep::Edge::id)
                    .filter(|&y| y != e.id())
                    .collect();
                others.sort_unstable();
                let [s, t] =
                    <[FaceId; 2]>::try_from(e.fins().map(|f| f.face).collect::<Vec<_>>()).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                for supports in [[s, t], [t, s]] {
                    let both = holding_ends(&b, &others, supports, &mut budget, &stop);
                    assert_eq!(both.unwrap(), Some([true; 2]), "{long}");
                    let got = holding_end_face(&b, &others, supports, &mut budget, &stop).unwrap();
                    match want {
                        Some(None) => assert_eq!(got, Holding::Both, "{long}"),
                        Some(Some(i)) => assert_eq!(got, Holding::One(faces[i]), "{long}"),
                        None => assert!(matches!(got, Holding::One(_)), "{long}"),
                    }
                }
                // what the plan makes of it, and the route
                let ask = crate::BlendAsk {
                    edges: vec![e.id()],
                    size: Size::Radius(Length::from_mm(3.0)),
                    section: Section::Circle,
                };
                let asks = [ask];
                let planned = plan(&b, &asks, tol, &mut budget, &stop).unwrap();
                let hold = planned.corner(v.id()).unwrap().hold();
                let short = past_short_side(&b, &planned).is_some();
                let made = crate::blend(&b, &asks, &mut PlainCx::new().cx(&doc));
                match want {
                    Some(None) => assert_eq!((hold, short), (None, false), "{long}"),
                    Some(Some(i)) => {
                        assert_eq!(
                            (hold, short),
                            (Some(EndHold::Two(faces[i])), true),
                            "{long}"
                        );
                    }
                    None => {
                        assert!(matches!(hold, Some(EndHold::Two(_))) && !short, "{long}");
                    }
                }
                // refused by the end's own route: the crease trim's on the face taken, or neither's
                assert!(
                    matches!(made, Err(crate::InsertError::EndFaces { held, .. }) if held == short),
                    "{long}"
                );
            }
        }
    }

    /// Two cylinders of radius 1 whose axes cross at a tilt of 5e-6: one near the crossing, two 10
    /// along the axis, where the axes are 5e-5 apart, either way round and from any origin.
    #[test]
    fn two_cylinders_are_one_by_the_part_they_are_used_over_alone() {
        let cylinder = |at: [f64; 3], tilt: f64, r: f64| {
            let c = scx_surface::Cylinder::new(
                frame(at, [tilt, 0.0, 1.0]),
                scx_num::units::Length::from_mm(r),
                Sense::Forward,
            );
            Surface::Cylinder(c.unwrap())
        };
        for upright in [
            cylinder([0.0; 3], 0.0, 1.0),
            cylinder([0.0, 0.0, 1e3], 0.0, 1.0),
        ] {
            for leans in [
                cylinder([0.0; 3], 5e-6, 1.0),
                cylinder([5e-3, 0.0, 1e3], 5e-6, 1.0),
            ] {
                assert_eq!(agreed(&upright, &leans, 1.0), [true; 2]);
                assert_eq!(agreed(&upright, &leans, 10.0), [false; 2]);
            }
            assert_eq!(
                agreed(&upright, &cylinder([0.0; 3], 0.0, 1.00002), 1.0),
                [false; 2]
            );
        }
    }

    /// The NURBS patch of degrees `du`, `dv` over the unit square with control points
    /// `points(i, j)` (Bezier: one span each way).
    fn patch(du: usize, dv: usize, points: impl Fn(usize, usize) -> [f64; 3]) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let knots = |d: usize| {
            let mut k = vec![0.0; d + 1];
            k.extend(vec![1.0; d + 1]);
            KnotVector::new(d, k).unwrap()
        };
        let net: Vec<[f64; 3]> = (0..=du)
            .flat_map(|i| (0..=dv).map(move |j| (i, j)))
            .map(|(i, j)| points(i, j))
            .collect();
        let n = NurbsSurface::new(
            knots(du),
            knots(dv),
            Net::new(du + 1, dv + 1, net).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n))
    }

    /// The cap's plane `z = 0` through the origin, the round below it, a reach of `rho` and
    /// the resolution `1e-5`.
    fn reach(rho: f64) -> Reach {
        Reach {
            o: Point3::new(0.0, 0.0, 0.0),
            out: Vec3::new(0.0, 0.0, 1.0),
            rho,
            tol: 1e-5,
            moved: Moved::default(),
        }
    }

    /// The side edge `v = 0` of a patch, `u` over `[0, 1]`.
    fn side_edge() -> Curve2 {
        use scx_num::vector2d::Vec2;
        Curve2::Line(scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
    }

    fn unit() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    fn along(s: &Surface, rho: f64) -> Reading {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        tangent_along(s, &side_edge(), [0.0, 1.0], reach(rho), &mut budget, &stop).unwrap()
    }

    fn past(s: &Surface, uv: Extent2d, rho: f64) -> Reading {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        past_plane(
            s,
            uv,
            &mut |_| Some(scx_brep::UvSide::Inside),
            reach(rho),
            &mut budget,
            &stop,
        )
        .unwrap()
    }

    /// t2 1221zzSF's graph `S(u, v) = (u, v, v^2 + u (1 - u) v)`: its side edge `v = 0` is a
    /// straight line in `P` (`z = 0`), the normals at both ends are `P`'s and the curvature
    /// across it at the vertex is 2 toward `+z`, yet at `u = 1/2` the slope across is `1/4`:
    /// the tangent plane turns along the edge, so it is no ledge (the old endpoint reading
    /// admitted it). Its `z` in Bernstein form: `v^2` is `(0, 0, 1)` in `v`, `v` is
    /// `(0, 1/2, 1)`, and `u (1 - u)` is `(0, 1/2, 0)` in `u`.
    #[test]
    fn a_tangent_plane_turning_along_the_side_edge_is_no_ledge() {
        let (c, d, e) = ([0.0, 0.0, 1.0], [0.0, 0.5, 1.0], [0.0, 0.5, 0.0]);
        let s = patch(2, 2, |i, j| {
            [i as f64 / 2.0, j as f64 / 2.0, c[j] + d[j] * e[i]]
        });
        assert_eq!(along(&s, 1.0), Reading::Fails);
    }

    /// t2 1224F's patch, `2^25` from the origin: its normals along `v = 0` turn by 1.862e-5, past
    /// the resolution at a reach of 1, and the net moved into the ledge's frame is flat to the
    /// last bit. The move's rounding is told from the turn near the origin, and with weights;
    /// far from it nothing is proved.
    #[test]
    fn a_turn_the_move_rounds_away_is_not_read_as_none() {
        let (a, d) = (13424.0 * fmath::powi(2.0, -27), fmath::powi(2.0, -28));
        let read = |o: f64, weighted: bool| {
            let mut s = patch(1, 1, |i, j| {
                let (i, j) = (i as f64, j as f64);
                [0.5 * i, o - j * (a - d * i), o + j * a]
            });
            if let (Surface::Nurbs(n), true) = (&s, weighted) {
                let w = scx_nurbs_surface::Net::new(2, 2, vec![1.0, 2.0, 1.0, 2.0]).unwrap();
                let [u, v] = [ParamAxis::U, ParamAxis::V].map(|x| n.knot_vector(x).clone());
                let n = scx_nurbs_surface::NurbsSurface::new(u, v, n.points().clone(), Some(w));
                s = Surface::Nurbs(std::sync::Arc::new(n.unwrap()));
            }
            let h = 0.5_f64.sqrt();
            let r = Reach {
                o: Point3::new(0.0, o, o),
                out: Vec3::new(0.0, h, h),
                ..reach(1.0)
            };
            let (s, r) = levelled(&s, Vec3::new(1.0, 0.0, 0.0), r, 1.0).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            tangent_along(&s, &side_edge(), [0.0, 1.0], r, &mut budget, &stop).unwrap()
        };
        for weighted in [false, true] {
            assert_eq!(read(1.0, weighted), Reading::Fails, "weights {weighted}");
            let far = read(fmath::powi(2.0, 25), weighted);
            assert_eq!(far, Reading::Open, "weights {weighted}");
        }
    }

    /// A box between the reach and the reach less the move is no witness of a point in it, and
    /// one between the reach and the reach more the move may hold one.
    #[test]
    fn a_move_takes_witnesses_in_and_leaves_no_point_out() {
        let r = Reach {
            moved: Moved {
                by: 1e-6,
                partials: [0.0; 2],
            },
            ..reach(1.0)
        };
        let at = |x: f64| {
            let p = Point3::new(x, 0.0, 0.0);
            Extent3d::from_point(p).unwrap()
        };
        assert!(r.holds(&at(1.0 - 2e-6)) && !r.holds(&at(1.0 - 5e-7)));
        assert!(r.meets(&at(1.0 + 5e-7)) && !r.meets(&at(1.0 + 2e-6)));
        // a sheet off `P` by the resolution and half the move is past it by no proof
        let sheet = |z: f64| patch(1, 1, |i, j| [i as f64 / 4.0, j as f64 / 4.0, z]);
        let read = |z: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let inside = &mut |_: Extent2d| Some(scx_brep::UvSide::Inside);
            past_plane(&sheet(z), unit(), inside, r, &mut budget, &stop).unwrap()
        };
        assert_eq!(read(1e-5 + 5e-7), Reading::Open);
        assert_eq!(read(1e-5 + 2e-6), Reading::Holds);
        assert_eq!(read(-1e-5 - 5e-7), Reading::Open);
        assert_eq!(read(-1e-5 - 2e-6), Reading::Back);
        assert_eq!(read(1e-5 - 2e-6), Reading::Fails);
    }

    /// The graph `z = v^2 (1 - 2 v)`: tangent to `P` all along `v = 0` and bending past it,
    /// but back through it past `v = 1/2` (`z(3/4) = -9/32`), within a reach of 1 of the
    /// vertex. Within a reach of 0.4 it never comes back. Its `z` in
    /// cubic Bernstein form in `v`: `(0, 0, 1/3, -1)`.
    #[test]
    fn a_face_coming_back_through_the_plane_within_the_reach_is_read_so() {
        let z = [0.0, 0.0, 1.0 / 3.0, -1.0];
        let s = patch(1, 3, |i, j| [i as f64, j as f64 / 3.0, z[j]]);
        assert_eq!(along(&s, 1.0), Reading::Holds);
        assert_eq!(past(&s, unit(), 1.0), Reading::Back);
        assert_eq!(past(&s, unit(), 0.4), Reading::Holds);
    }

    /// A plane's NURBS image in `P`, 50 by 30, read over the whole face (no cap at the end,
    /// the reach its box): tangent along the side edge, and nowhere past `P`, so no ledge.
    #[test]
    fn a_flat_nurbs_face_read_whole_is_no_ledge() {
        let s = patch(2, 2, |i, j| [25.0 * i as f64, 15.0 * j as f64, 0.0]);
        assert_eq!(along(&s, 60.0), Reading::Holds);
        assert_eq!(past(&s, unit(), 60.0), Reading::Fails);
    }

    /// The control, `z = v^2` along a side edge 1 or 1000 long (`x = l u`): a ledge either
    /// way, the reach the same; the class is read over the cap's reach, not the face's size
    /// (t2 1221zzSF: the old bound, the curvature times the face box's half diagonal squared,
    /// changed with the length). A thin strip of it (`v` up to 0.01, `z` up to `1e-4`) is
    /// one too, and one up to 0.001 (`z` up to `1e-6`, within the resolution of `P`) is not:
    /// `P` itself to the resolution, whatever the length.
    #[test]
    fn a_long_or_thin_face_is_read_over_the_reach() {
        for l in [1.0, 1000.0] {
            let s = patch(1, 2, |i, j| {
                [l * i as f64, j as f64 / 2.0, if j == 2 { 1.0 } else { 0.0 }]
            });
            assert_eq!(along(&s, 1.0), Reading::Holds, "length {l}");
            assert_eq!(past(&s, unit(), 1.0), Reading::Holds, "length {l}");
            for (w, class) in [(0.01, Reading::Holds), (0.001, Reading::Fails)] {
                let strip = Extent2d::from_bounds(0.0, 0.0, 1.0, w).unwrap();
                assert_eq!(past(&s, strip, 1.0), class, "length {l} width {w}");
            }
        }
    }

    /// A cylinder of radius `r` and height 40 tangent to `P` along its ruling at `phase` of a
    /// turn, past it from the round, its whole turn the face (a boss joined at a box's side):
    /// past `P` within a reach of 0.5 whatever the radius and wherever its seam lies (the
    /// halvings counted from the turn, not the reach, left these open; solidcraft#556).
    #[test]
    fn a_whole_turn_of_a_large_cylinder_is_read_to_the_reach() {
        use core::f64::consts::TAU;
        for r in [12.0, 60.0, 2000.0] {
            for phase in [0.0, 0.25, 0.651_057] {
                let a = TAU * phase;
                let (sin, cos) = (fmath::sin(a), fmath::cos(a));
                // the ruling at the angle `a` from `x` is the one through the origin, along `y`
                let frame = scx_num::frame::Frame::new(
                    Point3::new(0.0, 0.0, r),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(sin, 0.0, -cos),
                )
                .unwrap();
                let (radius, sense) = (scx_num::units::Length::from_mm(r), Sense::Forward);
                let s =
                    Surface::Cylinder(scx_surface::Cylinder::new(frame, radius, sense).unwrap());
                let uv = Extent2d::from_bounds(0.0, -20.0, TAU * r, 20.0).unwrap();
                assert_eq!(past(&s, uv, 0.5), Reading::Holds, "r {r} phase {phase}");
            }
        }
    }

    /// t2 1221zzWU's patch `S(u, v) = (0.8 u + v, 0.8 u - v, k v^2)`, `k = 4.35e-5`: its squared
    /// distance from the origin is `2 (0.8 u)^2 + 2 v^2 + k^2 v^4`, so within a reach `rho` of
    /// 0.675 `z <= k rho^2 / 2 = 9.91e-6`, under the resolution: `P` itself there, no ledge. The
    /// box of `[1/8, 1/4] x [1/2, 5/8]`, wholly past `P` by more than the resolution, comes
    /// within 0.671 of the origin, though every point of the cell is at least 0.721 away: no
    /// witness. Within a reach of 0.7 `z` runs up to `1.066e-5`, past the resolution, and it is a
    /// ledge. The other sign the same: `z = u^2 / 1000 - k v^2` is past `P`, and back through it
    /// by more than the resolution only farther than 0.675, so it is read past `P` there and back
    /// through it within 0.7. The cells touching the boundary are near it, as a face's are.
    #[test]
    fn a_box_near_the_vertex_is_no_witness_of_a_point_in_the_reach() {
        let near = |c: Extent2d| {
            let (lo, hi) = (c.min(), c.max());
            let inner = lo.x > 0.0 && lo.y > 0.0 && hi.x < 1.0 && hi.y < 1.0;
            Some(if inner {
                scx_brep::UvSide::Inside
            } else {
                scx_brep::UvSide::Near
            })
        };
        for (c, k, rho, class) in [
            (0.0, 4.35e-5, 0.675, Reading::Fails),
            (0.0, 4.35e-5, 0.7, Reading::Holds),
            (1e-3, -4.35e-5, 0.675, Reading::Holds),
            (1e-3, -4.35e-5, 0.7, Reading::Back),
        ] {
            // moved off the origin, the read is the same: the bounds are outward
            for at in [[0.0; 3], [1000.0, -700.0, 300.0]] {
                let s = patch(2, 2, |i, j| {
                    let (u, v) = (0.4 * i as f64, j as f64 / 2.0);
                    let z = if i == 2 { c } else { 0.0 } + if j == 2 { k } else { 0.0 };
                    [at[0] + u + v, at[1] + u - v, at[2] + z]
                });
                let r = Reach {
                    o: Point3::new(at[0], at[1], at[2]),
                    ..reach(rho)
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let read = past_plane(&s, unit(), &mut { near }, r, &mut budget, &stop).unwrap();
                assert_eq!(read, class, "c {c} k {k} reach {rho} at {at:?}");
            }
        }
    }

    /// The tilt's witness, by the same rule: the plane `(u - v, u + v, v / 10)`, tilted off `P`
    /// all along the edge `(t, t)`, from a point 0.7071 off that line. Its image's box over the
    /// whole edge holds that point, but no point of the edge is within 0.7 of it, so nothing
    /// there fails; within 0.71 some are, and it fails.
    #[test]
    fn a_tilt_past_the_reach_is_no_failure() {
        let s = patch(1, 1, |i, j| {
            let (u, v) = (i as f64, j as f64);
            [u - v, u + v, v / 10.0]
        });
        for (rho, class) in [(0.7, Reading::Holds), (0.71, Reading::Fails)] {
            let r = Reach {
                // the edge's middle is (0.5, 0.5, 0)
                o: Point3::new(1.0, 0.0, 0.0),
                ..reach(rho)
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let read = tangent_along(&s, &side_edge(), [0.0, 1.0], r, &mut budget, &stop).unwrap();
            assert_eq!(read, class, "reach {rho}");
        }
    }

    /// A read whose cells decide nothing (a region that places no cell, on `z = v^2` past `P`)
    /// ends open at the pieces' limit under an unlimited budget, not after `2^24` cells; one
    /// under a small budget is exhausted and one stopped is stopped, neither taken as open.
    /// A reach of nothing ends too.
    #[test]
    fn a_read_that_decides_nothing_ends_open() {
        let s = patch(1, 2, |i, j| {
            [i as f64, j as f64 / 2.0, if j == 2 { 1.0 } else { 0.0 }]
        });
        let read = |rho: f64, budget: &mut Budget, stop: &Stop| {
            let side = &mut |_| Some(scx_brep::UvSide::Near);
            past_plane(&s, unit(), side, reach(rho), budget, stop)
        };
        let mut budget = Budget::unlimited();
        assert_eq!(read(1.0, &mut budget, &Stop::new()).unwrap(), Reading::Open);
        assert_eq!(budget.used(), PIECES as u64 + 1);
        for rho in [0.0, 1e-300, 1e-12] {
            let mut budget = Budget::unlimited();
            assert_ne!(
                read(rho, &mut budget, &Stop::new()).unwrap(),
                Reading::Holds
            );
            assert!(budget.used() < 1000, "reach {rho}: {}", budget.used());
        }
        let stopped = Stop::new();
        stopped.set();
        assert!(matches!(
            read(1.0, &mut Budget::new(10), &Stop::new()),
            Err(SurfaceError::Exhausted(_))
        ));
        assert!(matches!(
            read(1.0, &mut Budget::unlimited(), &stopped),
            Err(SurfaceError::Stopped)
        ));
        let edge = |budget: &mut Budget, stop: &Stop| {
            tangent_along(&s, &side_edge(), [0.0, 1.0], reach(1.0), budget, stop)
        };
        assert!(matches!(
            edge(&mut Budget::new(0), &Stop::new()),
            Err(SurfaceError::Exhausted(_))
        ));
        assert!(matches!(
            edge(&mut Budget::unlimited(), &stopped),
            Err(SurfaceError::Stopped)
        ));
    }

    /// The cap triangle of a 2 mm round on the corner `x, z >= 0` at the origin, its plane
    /// `y = 0`: the feet at `(2, 0, 0)` and `(0, 0, 2)`.
    fn tri() -> Triangle {
        Triangle {
            o: Point3::new(0.0, 0.0, 0.0),
            n: Vec3::new(0.0, 1.0, 0.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            w: Vec3::new(0.0, 0.0, 1.0),
            feet: [Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 0.0, 2.0)],
            tol: 1e-6,
        }
    }

    /// The two caps of 2 mm rounds on the feet of a post at `x, y <= 0` on the floor `z = 0`
    /// (row `BL38b`): the round along `y` capped on `y = 0` over `x >= 0`, the round along `x`
    /// capped on `x = 0` over `y >= 0`, both normals pointing out of their rounds' sides.
    fn post_caps() -> [Triangle; 2] {
        let up = Point3::new(0.0, 0.0, 2.0);
        [
            Triangle {
                feet: [Point3::new(2.0, 0.0, 0.0), up],
                ..tri()
            },
            Triangle {
                o: Point3::new(0.0, 0.0, 0.0),
                n: Vec3::new(1.0, 0.0, 0.0),
                u: Vec3::new(0.0, 1.0, 0.0),
                w: Vec3::new(0.0, 0.0, 1.0),
                feet: [Point3::new(0.0, 2.0, 0.0), up],
                tol: 1e-6,
            },
        ]
    }

    /// A cone about the x axis, of radius 2 at the origin and `half_angle`.
    fn lying(half_angle: f64) -> scx_surface::Cone {
        let frame = scx_num::frame::Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let r = scx_num::units::Length::from_mm(2.0);
        scx_surface::Cone::new(frame, r, half_angle, Sense::Forward).unwrap()
    }

    /// The triangle in the plane `z = 0` from `(0, y)` with a foot `1` along the x axis and one `up`.
    fn beside(y: f64, rise: f64, up: f64) -> Triangle {
        Triangle {
            o: Point3::new(0.0, y, 0.0),
            n: Vec3::new(0.0, 0.0, 1.0),
            u: Vec3::X,
            w: Vec3::Y,
            feet: [
                Point3::new(1.0, y + rise, 0.0),
                Point3::new(0.0, y + up, 0.0),
            ],
            tol: 1e-5,
        }
    }

    /// A cone whose apex is millions of mm away is read where the triangle is: a ruling that crosses the
    /// triangle by five tolerances, or by a little more than one, is never clear, and one along its side is.
    #[test]
    fn a_far_apex_hides_no_ruling_across_the_triangle() {
        for half in [1e-6, 1e-7, -1e-6, -1e-7, 1e-9] {
            let k = lying(half);
            for (y, up) in [
                (2.000_05, -1.0),
                (1.999_8, 1.0),
                (2.000_011, -1.0),
                (1.999_989, 1.0),
            ] {
                assert!(!beside(y, 0.0, up).beside_cone(&k), "{half} {y}");
                // the other half of the cone, and the normal turned over
                let mut other = beside(-y, 0.0, -up);
                assert!(!other.beside_cone(&k), "{half} {y}");
                other.n = -other.n;
                assert!(!other.beside_cone(&k), "{half} {y}");
            }
            let rise = k.slope_along_z();
            for (y, up) in [
                (2.0, 1.0),
                (2.0, -1.0),
                (2.000_008, -1.0),
                (1.999_992, 1.0),
                (2.5, 1.0),
            ] {
                assert!(beside(y, rise, up).beside_cone(&k), "{half} {y}");
            }
        }
    }

    /// Whether points of the triangle's inside, `1 / 40` of it or more from its sides, lie on both sides of the
    /// cone `k`, by its own equation.
    fn cut(t: &Triangle, k: &scx_surface::Cone) -> bool {
        let (origin, axis) = (k.frame().origin(), Vec3::from(k.frame().z()));
        let mut sides = [false; 2];
        for (i, j) in (1..40).flat_map(|i| (1..40 - i).map(move |j| (i, j))) {
            let (a, b) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
            let q = t.o + (t.feet[0] - t.o) * a + (t.feet[1] - t.o) * b - origin;
            let radius = (k.radius().mm() + k.slope_along_z() * q.dot(axis)).abs();
            let over = q.cross(axis).length() - radius;
            sides[usize::from(over > 0.0)] |= over.abs() > 1e-9;
        }
        sides == [true, true]
    }

    /// A cap all but square to a cone's axis, far along it: the direction of the axis in the cap is what is left of
    /// two equal vectors, and over 100 mm its rounding is worth a hundred tolerances. A cap the cone cuts
    /// is never clear, however near to square and however the two are turned.
    #[test]
    fn a_cap_all_but_square_to_a_far_cone_is_not_taken_for_clear() {
        let cone = |axis: Vec3, hint: Vec3| {
            let frame = scx_num::frame::Frame::new(Point3::ORIGIN, axis, hint).unwrap();
            let r = scx_num::units::Length::from_mm(1.0);
            scx_surface::Cone::new(frame, r, 0.01, Sense::Forward).unwrap()
        };
        let (mut clear, mut crossed) = (0, 0);
        for (n, u) in [
            (Vec3::new(0.6, 0.0, 0.8), Vec3::new(0.8, 0.0, -0.6)),
            (Vec3::new(0.48, 0.6, 0.64), Vec3::new(0.8, 0.0, -0.6)),
            (Vec3::new(-0.8, 0.36, 0.48), Vec3::new(0.6, 0.48, 0.64)),
        ] {
            let w = n.cross(u);
            let cap = |at: Point3, [a, b]: [Vec3; 2]| Triangle {
                o: at,
                n,
                u,
                w,
                feet: [at + a, at + b],
                tol: 5e-6,
            };
            // the review's own: cut by 0.0004 mm
            let k = cone(n + u * 4e-12, u);
            let t = cap(
                Point3::ORIGIN + n * 100.0 + u * 1.2 + w * 1.5999,
                [u * 0.001, w * 0.0011],
            );
            assert!(cut(&t, &k) && !t.beside_cone(&k), "{n:?}");
            for (tilt, arm) in (1..16)
                .map(|i| 4.0 * fmath::powi(0.1, i))
                .flat_map(|tilt| [0.5, 100.0, 5000.0].map(|arm| (tilt, arm)))
            {
                let k = cone(n + u * tilt, u);
                let axis = Vec3::from(k.frame().z());
                let hub = Point3::ORIGIN + axis * (arm / axis.dot(n));
                let rho = 1.0 + arm * k.slope_along_z();
                for (out, off) in [u, w, u * 0.6 + w * 0.8, u * -0.8 + w * 0.6]
                    .into_iter()
                    .flat_map(|out| [-0.01, -5e-4, 0.0, 5e-4, 0.01].map(|off| (out, off)))
                {
                    let t = cap(hub + out * (rho + off), [u * 0.001, w * 0.001]);
                    let (is_cut, is_clear) = (cut(&t, &k), t.beside_cone(&k));
                    assert!(!(is_cut && is_clear), "{n:?} {tilt} {arm} {out:?} {off}");
                    clear += usize::from(is_clear);
                    crossed += usize::from(is_cut);
                }
            }
        }
        assert!(clear > 20 && crossed > 100, "{clear} clear, {crossed} cut");
    }

    /// Wherever a cone is found clear, steep or shallow and its plane leaning or off the axis, the
    /// triangle's inside lies on one side of it.
    #[test]
    fn a_cone_found_clear_has_the_triangle_on_one_side() {
        let (mut clear, mut across) = (0, 0);
        for half in [-1.2_f64, -0.3, 0.01, 0.1, 0.8] {
            let k = lying(half);
            let (rate, [ca, sa]) = (k.slope_along_z(), [0.8_f64, 0.6]);
            let dirs = [[1.0, 0.0, 0.0], [ca, 0.0, sa], [sa, sa * ca, ca * ca + 0.1]];
            for (dir, y, off, up) in dirs.iter().flat_map(|&d| {
                [1.2, 1.9, 2.0, 2.1, 3.0].into_iter().flat_map(move |y| {
                    [0.0, 1e-7, 0.05, 1.0]
                        .into_iter()
                        .flat_map(move |off| [-0.4, 0.4].map(|up| (d, y, off, up)))
                })
            }) {
                let u = Vec3::new(dir[0], dir[1], dir[2])
                    .normalized()
                    .unwrap()
                    .as_vec();
                let n = u.cross(Vec3::Y).normalized().unwrap().as_vec();
                let o = Point3::new(0.0, y, off);
                let t = Triangle {
                    o,
                    n,
                    u,
                    w: n.cross(u),
                    feet: [
                        o + u * 0.3 + Vec3::Y * (0.3 * rate * u.x),
                        o + n.cross(u) * up,
                    ],
                    tol: 1e-5,
                };
                let is_cut = cut(&t, &k);
                if t.beside_cone(&k) {
                    assert!(!is_cut, "{half} {dir:?} {y} {off} {up}");
                    clear += 1;
                }
                across += usize::from(is_cut);
            }
        }
        assert!(clear > 50 && across > 50, "{clear} clear, {across} across");
    }

    /// How a cone stands to the triangle drawn in by the tolerance from each side: the least and the most of
    /// `r + k t - |p|` over it, whose zero is the cone. It is concave, so its least is at a corner, and its most
    /// is the most over `s` of the most over the chord at the share `s` of the way from the vertex, each
    /// closed in on by thirds.
    fn standing(t: &Triangle, k: &scx_surface::Cone) -> [f64; 2] {
        let (origin, axis) = (k.frame().origin(), Vec3::from(k.frame().z()));
        let over = |q: Point3| {
            let d = q - origin;
            k.radius().mm() + k.slope_along_z() * d.dot(axis) - d.cross(axis).length()
        };
        // along a corner's bisector, the tolerance over the sine of half its angle
        let all = [t.o, t.feet[0], t.feet[1]];
        let [c, a, b] = [0, 1, 2].map(|i| {
            let way = |j: usize| (all[(i + j) % 3] - all[i]).normalized().expect("a side");
            let (p, q) = (way(1).as_vec(), way(2).as_vec());
            let along = (p + q).normalized().expect("a corner").as_vec();
            all[i] + along * (t.tol / along.cross(p).length())
        });
        let most = |f: &dyn Fn(f64) -> f64| {
            let (mut lo, mut hi, mut most) = (0.0, 1.0, f64::NEG_INFINITY);
            for _ in 0..70 {
                let third = (hi - lo) / 3.0;
                let (x, y) = (f(lo + third), f(hi - third));
                most = most.max(x).max(y);
                if x < y {
                    lo += third;
                } else {
                    hi -= third;
                }
            }
            most
        };
        let least = [a, b, c]
            .map(over)
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        let at = |s: f64| {
            let (p, q) = (c + (a - c) * s, c + (b - c) * s);
            most(&|r| over(p + (q - p) * r))
        };
        [least, most(&at).max(over(c)).max(over(a)).max(over(b))]
    }

    /// The cap in `z = 0` from the origin, its spokes of length `size` at the angles `from` and `to`.
    fn cap_of(size: f64, [from, to]: [f64; 2]) -> Triangle {
        let at = |a: f64| Point3::new(size * fmath::cos(a), size * fmath::sin(a), 0.0);
        Triangle {
            o: Point3::ORIGIN,
            n: Vec3::Z,
            u: Vec3::X,
            w: Vec3::Y,
            feet: [at(from), at(to)],
            tol: 5e-6,
        }
    }

    /// The cone of `half` from the apex `at`, its axis `lean` off the plane `z = 0` along `x`, its
    /// origin `arm` along the axis; and a box of its parameters from near the apex.
    fn from_apex(
        at: Vec3,
        lean: f64,
        half: f64,
        arm: f64,
        sense: Sense,
    ) -> (Surface, Option<Extent2d>) {
        let axis = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
        let frame = scx_num::frame::Frame::new(
            Point3::ORIGIN + at + axis * arm,
            axis * sense.sign(),
            Vec3::new(axis.z, 0.0, -axis.x),
        )
        .unwrap();
        let r = scx_num::units::Length::from_mm(arm * fmath::tan(half));
        let k = scx_surface::Cone::new(frame, r, half, sense).unwrap();
        (
            Surface::Cone(k),
            Extent2d::from_bounds(0.0, -0.9 * arm, 1.0, arm),
        )
    }

    /// The review's own (1456L): the plane touches a cone whose apex is less than the tolerance below it. The
    /// ruling it would touch along at the apex leaves beside the triangle, but 0.5 mm out the cut stands 0.0019 mm
    /// inside, at a point of the face.
    #[test]
    fn a_cone_that_touches_from_an_apex_below_the_plane_is_not_clear() {
        let t = Triangle {
            feet: [
                Point3::new(1.0, 0.0001, 0.0),
                Point3::new(-0.0001, 1.0, 0.0),
            ],
            ..cap_of(1.0, [0.0, 1.0])
        };
        let cone = |below: f64| {
            let frame = scx_num::frame::Frame::new(
                Point3::new(0.8, 0.0, 0.6 - below),
                Vec3::new(0.8, 0.0, 0.6),
                Vec3::new(0.6, 0.0, -0.8),
            )
            .unwrap();
            let r = scx_num::units::Length::from_mm(0.75);
            scx_surface::Cone::new(frame, r, fmath::atan(0.75), Sense::Forward).unwrap()
        };
        let uv = Extent2d::from_bounds(0.0, -0.75, 1.0, -0.5);
        let k = cone(4.8e-6);
        let cut = k.point(Point2::new(0.001_116_572_999_545_713_5, -0.599_997_12));
        assert!(cut.z.abs() < 1e-12 && (cut.x - 0.5).abs() < 1e-8 && cut.y > 0.0018);
        assert!(!k_clear(&t, &k, uv));
        // with the apex in the plane, or above it, where the plane passes the cone by, it is clear
        for below in [0.0, -4.8e-6] {
            assert!(k_clear(&t, &cone(below), uv), "{below}");
        }
    }

    /// The answer of both calls, which agree where the other closed form does not prove it.
    fn k_clear(t: &Triangle, k: &scx_surface::Cone, uv: Option<Extent2d>) -> bool {
        let told = t.apex_clear(k, uv);
        let whole = t.clear_of(&Surface::Cone(*k), uv, 0.0);
        assert_eq!(whole, told || t.beside_cone(k));
        told
    }

    /// Cones from within the tolerance of the vertex, touching the cap's plane, all but touching it and far from
    /// it, with the touched ruling inside the corner, along a spoke and beside it, over four scales: one found
    /// clear is nowhere deeper than the tolerance in the triangle, and one that stands off it is found clear.
    #[test]
    fn a_cone_from_about_the_vertex_is_clear_where_it_stands_off() {
        let (mut clear, mut across) = (0, 0);
        let places = [-1.0, -1e-3, -1e-4, 0.0, 1e-4, 0.1, 1.5]
            .into_iter()
            .flat_map(|from| [0.3, 2.9].map(|corner| [from, from + corner]));
        let caps: Vec<[f64; 2]> = places.collect();
        let angles = [0.1, 0.7, 1.3].into_iter().flat_map(|lean| {
            [0.0, 1e-8, 1e-5, 0.1, -1e-8, -1e-5, -1e-3].map(|wider| (lean, lean + wider))
        });
        let angles: Vec<(f64, f64)> = angles.filter(|&(_, half)| half > 0.0).collect();
        for (size, up) in [0.01, 1.0, 10.0, 1000.0]
            .into_iter()
            .flat_map(|size| [0.0, 1e-15, 1e-10, -1e-7, 1e-6, 4.8e-6, -4.8e-6].map(|up| (size, up)))
        {
            for (i, &(lean, half)) in angles.iter().enumerate() {
                let sense = [Sense::Forward, Sense::Reversed][i % 2];
                let (Surface::Cone(k), uv) =
                    from_apex(Vec3::new(0.0, 0.0, up), lean, half, size, sense)
                else {
                    panic!("a cone")
                };
                for &[from, to] in &caps {
                    let t = cap_of(size, [from, to]);
                    let told = k_clear(&t, &k, uv);
                    assert_eq!(told, k_clear(&cap_of(size, [to, from]), &k, uv));
                    let [least, most] = standing(&t, &k);
                    let what = format!("{size} {up} {lean} {half} {from} {to}: {least} {most}");
                    let (bar, far) = (1e-14 * size, 1e-10 * size);
                    assert!(!(told && least < -bar && most > bar), "{what}");
                    assert!(told || (least <= far && most >= -far), "{what}");
                    clear += usize::from(told);
                    across += usize::from(least < -bar && most > bar);
                }
            }
        }
        assert!(
            clear > 1000 && across > 1000,
            "{clear} clear, {across} across"
        );
    }

    /// A face that runs past its cone's apex onto the other nappe is not proved clear by the one; one
    /// that does by a rounding is.
    #[test]
    fn a_face_on_both_nappes_is_not_read_as_one() {
        let (Surface::Cone(k), _) =
            from_apex(Vec3::new(0.0, 0.0, 0.0), 0.0, 0.3, 1.0, Sense::Forward)
        else {
            panic!("a cone")
        };
        let t = cap_of(1.0, [1.0, 2.0]);
        for (past, clear) in [(0.0, true), (1e-12, true), (1e-5, false), (0.5, false)] {
            let uv = Extent2d::from_bounds(0.0, -1.0 - past, 1.0, 1.0);
            assert_eq!(t.apex_clear(&k, uv), clear, "{past}");
        }
    }

    #[test]
    fn two_caps_on_a_post_foot_are_each_beyond_the_other() {
        let [a, b] = post_caps();
        assert!(a.beyond(&b, 1.0) && b.beyond(&a, 1.0));
        // on the rounds' own sides, they would cross
        assert!(!a.beyond(&b, -1.0) && !b.beyond(&a, -1.0));
        // a cap folded back over the other round's side crosses its plane
        let folded = Triangle {
            feet: [Point3::new(-2.0, 0.0, 0.0), Point3::new(0.0, 0.0, 2.0)],
            ..tri()
        };
        assert!(!folded.beyond(&b, 1.0));
        // a cap that lies in the other's plane is not beyond it
        let flat = Triangle {
            feet: [Point3::new(0.0, 0.0, 2.0), Point3::new(0.0, 0.0, 1.0)],
            ..tri()
        };
        assert!(!flat.beyond(&b, 1.0));
    }

    #[test]
    fn a_line_on_a_side_or_beside_is_clear_and_one_across_is_not() {
        let t = tri();
        // a spoke's own line, and a line through the vertex outside the corner
        assert!(t.line_clear([0.0, 0.0], [1.0, 0.0]));
        assert!(t.line_clear([0.0, 0.0], [1.0, -1.0]));
        // the line through the triangle's middle
        assert!(!t.line_clear([0.5, 0.5], [1.0, -1.0]));
        // beyond the chord
        assert!(t.line_clear([2.0, 2.0], [1.0, -1.0]));
    }

    #[test]
    fn a_point_inside_is_held_and_one_on_a_side_is_not() {
        let t = tri();
        assert!(t.holds([0.5, 0.5]));
        assert!(!t.holds([1.0, 0.0]));
        assert!(!t.holds([-0.5, 0.5]));
    }

    #[test]
    fn points_behind_the_vertex_are_apart_and_one_inside_is_not() {
        let t = tri();
        // a sphere corner's tangent row, in the quarter opposite the triangle
        assert!(t.apart(&[[0.0, 0.0], [-1.0, 0.0], [0.0, -1.0], [-0.7, -0.7]]));
        assert!(t.apart(&[]));
        assert!(!t.apart(&[[0.0, 0.0], [0.5, 0.5]]));
    }

    #[test]
    fn a_cylinder_tangent_along_a_spoke_is_clear_and_one_through_the_cap_is_not() {
        let t = tri();
        let cyl = |origin: Point3, axis: Vec3| {
            let frame =
                scx_num::frame::Frame::new(origin, axis, Vec3::new(0.0, 0.0, 1.0)).expect("frame");
            Surface::Cylinder(
                scx_surface::Cylinder::new(
                    frame,
                    scx_num::units::Length::from_mm(5.0),
                    Sense::Forward,
                )
                .expect("cylinder"),
            )
        };
        // axis along x at y = 5: tangent to y = 0 along the x axis (spoke 0's line)
        assert!(t.clear_of(
            &cyl(Point3::new(0.0, 5.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            None,
            0.0
        ));
        // axis along x at y = 4: cuts y = 0 in the lines z = +-3, z = 3 misses the cap
        // but its twin z = -3 too, so it is clear
        assert!(t.clear_of(
            &cyl(Point3::new(0.0, 4.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            None,
            0.0
        ));
        // axis along x at y = 4, z = 4: the line z = 1 crosses the cap
        assert!(!t.clear_of(
            &cyl(Point3::new(0.0, 4.0, 4.0), Vec3::new(1.0, 0.0, 0.0)),
            None,
            0.0
        ));
        // tilted to the plane: not proved
        assert!(!t.clear_of(
            &cyl(Point3::new(0.0, 9.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            None,
            0.0
        ));
    }

    /// A cone from the vertex meets the cap's plane in two lines from there, on the side its face is on. It
    /// is clear where neither runs into the corner between the spokes, which lie at 0 degrees (x) and
    /// 90 (z).
    #[test]
    fn a_cone_from_the_vertex_is_clear_where_its_lines_leave_the_corner() {
        let t = tri();
        // the cone's axis is its frame's z, or in the other sense the opposite; `degrees` below 0 has
        // the face on the other side of the vertex
        let cone = |axis: [f64; 3], degrees: f64, off: Vec3, sense: Sense| {
            let axis = Vec3::from(Vec3::from(axis).normalized().expect("axis"));
            let half = degrees.to_radians();
            let at = t.o + off + axis * (1.0 / fmath::tan(half));
            let x = if axis.x.abs() < 0.9 { Vec3::X } else { Vec3::Z };
            let frame = scx_num::frame::Frame::new(at, axis * sense.sign(), x).expect("frame");
            let radius = scx_num::units::Length::from_mm(1.0);
            Surface::Cone(scx_surface::Cone::new(frame, radius, half, sense).expect("cone"))
        };
        let near = Extent2d::from_bounds(0.0, -0.1, 1.0, 0.1);
        let none = Vec3::new(0.0, 0.0, 0.0);
        for (axis, degrees, clear) in [
            // about x: lines at 30 and -30, or at 150 and 210
            ([1.0, 0.0, 0.0], 30.0, false),
            ([1.0, 0.0, 0.0], -30.0, true),
            // about the corner's middle: both lines in it, along the spokes, and round it
            ([1.0, 0.0, 1.0], 30.0, false),
            ([1.0, 0.0, 1.0], -30.0, true),
            ([1.0, 0.0, 1.0], 44.0, false),
            ([1.0, 0.0, 1.0], 45.0, true),
            ([1.0, 0.0, 1.0], 46.0, true),
            // the one line in it, or the other: at 15 and -105, at 195 and 75
            ([1.0, 0.0, -1.0], 60.0, false),
            ([-1.0, 0.0, 1.0], 60.0, false),
            ([1.0, 0.0, -1.0], 40.0, true),
            // the plane is square to the axis, or passes the cone by
            ([0.0, 1.0, 0.0], 30.0, true),
            ([1.0, 2.0, 1.0], 30.0, true),
            // leaning 54.7 degrees off the plane: a wider cone meets it in two lines about the middle
            ([1.0, 2.0, 1.0], 56.0, false),
            ([1.0, 2.0, 1.0], -56.0, true),
            ([1.0, 2.0, 1.0], 80.0, true),
            // the plane touches the cone along the one line at 45, or at -45
            ([1.0, std::f64::consts::SQRT_2, 1.0], 45.0, false),
            ([1.0, std::f64::consts::SQRT_2, -1.0], 45.0, true),
        ] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let s = cone(axis, degrees, none, sense);
                let told = t.clear_of(&s, near, 0.0);
                assert_eq!(told, clear, "{axis:?} {degrees} {sense:?}");
            }
        }
        // not proved where it is not told which side its face is on, or where the apex is not the vertex:
        // the last one's lines run through the cap
        let at =
            |x: f64, z: f64| cone([1.0, 0.0, 0.0], -30.0, Vec3::new(x, 0.0, z), Sense::Forward);
        assert!(!t.clear_of(&at(0.0, 0.0), None, 0.0));
        for (x, z, clear) in [(-0.5e-6, 0.0, true), (-2e-6, 0.0, false), (1.0, 0.5, false)] {
            assert_eq!(t.clear_of(&at(x, z), near, 0.0), clear, "{x} {z}");
        }
    }

    /// A sphere is clear off the cap's plane, and where it touches the plane beside the cap. One that
    /// cuts the plane by more than the tolerance is not proved clear: here its circle runs into the cap.
    #[test]
    fn a_sphere_is_clear_off_the_plane_or_where_it_touches_it_beside_the_cap() {
        let t = tri();
        let clear = |x: f64, y: f64, z: f64| {
            let at = Point3::new(x, y, z);
            let frame = scx_num::frame::Frame::new(at, Vec3::Z, Vec3::X).expect("frame");
            let radius = scx_num::units::Length::from_mm(5.0);
            let s = scx_surface::Sphere::new(frame, radius, Sense::Forward).expect("sphere");
            t.clear_of(&Surface::Sphere(s), None, 0.0)
        };
        for side in [1.0, -1.0] {
            assert!(clear(0.5, side * 9.0, 0.5) && clear(0.5, side * (5.0 + 2e-6), 0.5));
            assert!(!clear(4.5, side * 3.0, 0.5));
            assert!(!clear(-0.001, side * (5.0 - 2e-6), 0.5));
            for near in [-0.5e-6, 0.0, 0.5e-6] {
                let y = side * (5.0 + near);
                assert!(!clear(0.5, y, 0.5), "in the cap, {near}");
                assert!(
                    clear(1.0, y, 0.0) && clear(1.0, y, 1.0),
                    "on a side, {near}"
                );
                assert!(clear(-1.0, y, -1.0) && clear(3.0, y, 3.0), "beside, {near}");
            }
        }
    }

    #[test]
    fn a_cylinder_square_to_the_cap_is_clear_off_its_corner_and_not_around_it() {
        let t = tri();
        let cyl = |origin: Point3| {
            let frame = scx_num::frame::Frame::new(
                origin,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .expect("frame");
            scx_surface::Cylinder::new(frame, scx_num::units::Length::from_mm(5.0), Sense::Forward)
                .expect("cylinder")
        };
        let whole = |c: &scx_surface::Cylinder, v0: f64, v1: f64| {
            let p = c.domain().u.period().expect("periodic");
            Extent2d::from_bounds(0.0, v0, p, v1)
        };
        // the whole circle behind the vertex: clear by the corner's line
        let behind = cyl(Point3::new(-6.0, -1.0, -6.0));
        assert!(t.arc_clear(&behind, whole(&behind, 0.0, 2.0)));
        // the whole circle about the cap: not proved
        let about = cyl(Point3::new(1.0, -1.0, 1.0));
        assert!(!t.arc_clear(&about, whole(&about, 0.0, 2.0)));
        // the same, its face wholly on one side of the cap's plane: clear
        assert!(t.arc_clear(&about, whole(&about, 2.0, 3.0)));
        // no box: not proved
        assert!(!t.arc_clear(&about, None));
    }

    #[test]
    fn a_coplanar_plane_is_clear_only_when_its_box_is_apart() {
        let t = tri();
        let frame = scx_num::frame::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .expect("frame");
        let plane = Surface::Plane(scx_surface::Plane::new(frame));
        let bx = |a: f64, b: f64, c: f64, d: f64| Extent2d::from_bounds(a, b, c, d);
        // a box wholly behind the vertex
        let behind = bx(-5.0, -5.0, -1.0, -1.0);
        assert!(t.clear_of(&plane, behind, 0.0));
        // a box over the cap
        assert!(!t.clear_of(&plane, bx(-1.0, -1.0, 1.0, 1.0), 0.0));
        assert!(!t.clear_of(&plane, None, 0.0));
    }
    /// Face `f` of `body`.
    fn face_of(body: &Brep, f: FaceId) -> scx_brep::Face<'_> {
        body.face(f).expect("face")
    }

    /// Row `PF6773`: a box is cut only at lines strictly inside it, each once, into cells that
    /// cover it; a box with no area, or cut into too many, is left whole, and no more cuts are
    /// read than that takes (the supply here has no end).
    #[test]
    fn a_box_is_cut_into_cells_that_cover_it_or_left_whole() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 4.0, 2.0).expect("box");
        let cuts = [
            (0, 3.0),
            (0, 1.0),
            (0, 3.0),
            (0, 0.0),
            (0, 4.0),
            (0, -1.0),
            (0, 5.0),
            (0, f64::NAN),
            (1, f64::INFINITY),
            (1, f64::NEG_INFINITY),
            (1, 0.5),
        ];
        let cells = cut_cells(uv, cuts).expect("cells");
        let mut want = Vec::new();
        for [u0, u1] in [[0.0, 1.0], [1.0, 3.0], [3.0, 4.0]] {
            for [v0, v1] in [[0.0, 0.5], [0.5, 2.0]] {
                want.push(Extent2d::from_bounds(u0, v0, u1, v1).expect("cell"));
            }
        }
        assert_eq!(cells, want);
        assert_eq!(cut_cells(uv, []), Some(vec![uv]));
        // cuts without an end on one axis, and on both
        let dense = (2..).map(|k| 1.0 / f64::from(k));
        assert_eq!(cut_cells(uv, dense.clone().map(|x| (0, x))), None);
        assert_eq!(cut_cells(uv, dense.flat_map(|x| [(0, x), (1, x)])), None);
        for [x, y] in [[0.0, 2.0], [4.0, 0.0], [0.0, 0.0]] {
            let flat = Extent2d::from_bounds(0.0, 0.0, x, y).expect("box");
            assert_eq!(cut_cells(flat, [(0, 0.0), (1, 1.0)]), None, "{x} {y}");
        }
    }

    /// A side edge is read against its face's tangent plane at the vertex to half the resolution, 5e-6,
    /// within the reach ([`leaves_plane`], row PF7530): the rim of radius `d` of a wall leaning at 45
    /// degrees rises `s^2 / (2 sqrt(2) d)` over that plane at `s` from the vertex, so within 0.2 it
    /// leaves the plane up to `d = 2828.4`. On the disc it bounds the same rim is
    /// flat.
    #[test]
    fn a_side_edge_leaves_its_faces_plane_by_more_than_the_ledge_allows() {
        use scx_brep::Document;
        use scx_num::frame::Frame as F;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let doc = Document::default();
        let mm = Length::from_mm;
        let at = Point3::new(0.0, 0.0, 0.0);
        let frame = F::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        for (d, rho, wall) in [
            (2.0, 0.2, true),
            (2600.0, 0.2, true),
            (3060.0, 0.2, false),
            (3060.0, 0.25, true),
        ] {
            let made = made::cone(&frame, [d, d - 2.0].map(mm), mm(2.0), &doc).unwrap();
            let body = &made.body;
            let on_floor = |e: &scx_brep::Edge<'_>| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                curve.point(interval.min()).z.abs() < 1e-9
                    && curve.point(0.5 * (interval.min() + interval.max())).z.abs() < 1e-9
            };
            let rim = body.edges().find(on_floor).unwrap();
            let [v, _] = rim.geometry().ends;
            for f in rim.fins().map(|f| f.face) {
                let disc = matches!(body.face(f).unwrap().surface(), Surface::Plane(_));
                let got = leaves_plane(
                    body,
                    f,
                    v,
                    rim.id(),
                    rho,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert_eq!(got.unwrap(), wall && !disc, "{d} {rho} disc {disc}");
            }
        }
    }

    /// Row `PF1291`: faces the closed forms do not take (a cone, a tilted cylinder, a torus),
    /// decided over their uv cells: clear where they pass beside the cap, not where they cross
    /// it (a witness cell), and a crossing surface whose face stops short of the cap is clear.
    #[test]
    fn cones_tilted_cylinders_and_tori_are_decided_over_cells() {
        use scx_brep::Document;
        use scx_num::frame::Frame as F;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let t = tri();
        let doc = Document::default();
        let mm = Length::from_mm;
        let y = Vec3::new(0.0, 1.0, 0.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        // a cone square to the cap's plane, through it in a circle of radius 1.5 about
        // (x, z) = (3, 3): 2.83 from the triangle's long side, clear
        let cone = |at: Point3, radii: [f64; 2]| {
            let frame = F::new(at, y, x).expect("frame");
            made::cone(&frame, radii.map(mm), mm(2.0), &doc).expect("cone")
        };
        let beside = cone(Point3::new(3.0, -1.0, 3.0), [2.0, 1.0]);
        assert!(!t.clear_of(
            face_of(&beside.body, beside.faces.wall).surface(),
            None,
            0.0
        ));
        assert!(paid(
            |m| t.clear_over_cells(face_of(&beside.body, beside.faces.wall), m)
        ));
        // the same about (0.6, 0.6): its circle crosses the triangle's inside
        let across = cone(Point3::new(0.6, -1.0, 0.6), [0.6, 0.2]);
        assert!(!paid(
            |m| t.clear_over_cells(face_of(&across.body, across.faces.wall), m)
        ));
        // the same whose wall stops short of the plane (y from 0.5 to 2.5): clear
        let short = cone(Point3::new(0.6, 0.5, 0.6), [0.6, 0.2]);
        assert!(paid(
            |m| t.clear_over_cells(face_of(&short.body, short.faces.wall), m)
        ));
        // a cylinder tilted to the plane (axis (1, 1, 0)), passing the triangle's corner
        // behind the vertex, clear; and the same through the triangle, not
        let tilted = |at: Point3| {
            let frame =
                F::new(at, Vec3::new(1.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).expect("frame");
            made::cylinder(&frame, mm(0.5), mm(4.0), &doc).expect("cylinder")
        };
        let behind = tilted(Point3::new(-3.0, -2.0, -1.0));
        let wall = face_of(&behind.body, behind.faces.wall);
        assert!(!t.clear_of(wall.surface(), None, 0.0));
        assert!(paid(|m| t.clear_over_cells(wall, m)));
        let through = tilted(Point3::new(-1.3, -2.0, 0.6));
        assert!(!paid(|m| t.clear_over_cells(
            face_of(&through.body, through.faces.wall),
            m
        )));
        // a torus whose axis is the plane's normal, its equator in the plane: it meets the
        // plane in two circles about its centre, radii 3.7 and 4.3 about the vertex, clear of
        // the triangle; about (x, z) = (1.4, 0.3), major 0.9, its inner circle of radius 0.6
        // crosses the triangle, not
        let torus = |at: Point3, major: f64| {
            let frame = F::new(at, y, x).expect("frame");
            made::torus(&frame, mm(major), mm(0.3), &doc).expect("torus")
        };
        let far = torus(Point3::new(0.0, 0.0, 0.0), 4.0);
        let ring = far.body.faces().next().expect("face");
        assert!(!t.clear_of(ring.surface(), None, 0.0));
        assert!(paid(|m| t.clear_over_cells(ring, m)));
        let near = torus(Point3::new(1.4, 0.0, 0.3), 0.9);
        assert!(!paid(
            |m| t.clear_over_cells(near.body.faces().next().expect("face"), m)
        ));
    }

    /// Row `PF6955`: a net through the triangle's side, slanted to its plane, is clear up to the
    /// tolerance measured in that plane and not past it.
    #[test]
    fn a_net_along_a_spoke_is_clear_to_the_tolerance() {
        let t = tri();
        // x = shift + 0.3 y over y in -1..1, z in 0..2: the plane `y = 0` cuts it at x = shift
        let net = |shift: f64| {
            patch(1, 1, |i, j| {
                let y = [-1.0, 1.0][i];
                [shift + 0.3 * y, y, [0.0, 2.0][j]]
            })
        };
        let whole = Some(unit());
        assert!(t.clear_of(&net(0.0), whole, 0.0));
        assert!(t.clear_of(&net(0.8e-6), whole, 0.0));
        assert!(!t.clear_of(&net(1.2e-6), whole, 0.0));
        // a net in the triangle's own plane over it is parted by nothing
        let flush = patch(1, 1, |i, j| [2.0 * i as f64, 0.0, 2.0 * j as f64]);
        assert!(!t.clear_of(&flush, whole, 0.0));
    }

    /// Row `PF7373` (t2 1239C): a net can cross the triangle between control points none of which is
    /// near its plane. The net `z = tol (2 x - 0.3)` over `y` in 0.2..0.3 crosses the triangle
    /// `(0, 0), (1, 0), (0, 1)` along `x = 0.15`. It is stored from `x = -1`, with points past the
    /// tolerance on both sides, and trimmed at `x = -0.1`, where its points stand at -0.5 and 1.5
    /// tolerances: the left two alone are near the plane, and they lie clear of the triangle.
    #[test]
    fn a_net_that_crosses_between_its_points_is_not_clear() {
        let tol = 1e-6;
        let t = Triangle {
            o: Point3::new(0.0, 0.0, 0.0),
            n: Vec3::Z,
            u: Vec3::X,
            w: Vec3::Y,
            feet: [Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            tol,
        };
        let net = |from: f64, to: f64, z: &dyn Fn(f64) -> f64| {
            patch(1, 1, |i, j| {
                let x = [from, to][i];
                [x, [0.2, 0.3][j], z(x)]
            })
        };
        let slope = |x: f64| tol * (2.0 * x - 0.3);
        let points = |s: &Surface| hull_of(s).unwrap();
        // the piece, the whole net, and one steep enough that no point is near the plane
        for (from, z) in [
            (-0.1, &slope as &dyn Fn(f64) -> f64),
            (-1.0, &slope),
            (-0.1, &|x| x - 0.15),
        ] {
            let s = net(from, 0.9, z);
            assert!(!t.clear_of_net(&points(&s), 0.0, 0.0), "from {from}");
            assert!(!t.clear_of(&s, Some(unit()), 0.0), "from {from}");
        }
        // the same steep net crossing at `x = -0.15`, and there alone, is clear; not by points no
        // better known than the tolerance, nor of a face that may stand 0.2 off it
        let beside = points(&net(-1.0, 0.9, &|x| x + 0.15));
        for (grow, err, clear) in [
            (0.0, 0.0, true),
            (0.0, 0.5 * tol, true),
            (0.0, tol, false),
            (0.1, 0.0, true),
            (0.2, 0.0, false),
        ] {
            assert_eq!(t.clear_of_net(&beside, grow, err), clear, "{grow} {err}");
        }
        // an upright net on the triangle's side is clear, however far its face is recorded off it
        let side = points(&patch(1, 1, |i, j| [[-0.5, 1.5][i], 0.0, [-1.0, 1.0][j]]));
        assert!(t.clear_of_net(&side, 10.0 * tol, 0.0));

        let long = net(-1.0, 0.9, &slope);
        let cut = 0.9 / 1.9;
        let body = trimmed(
            &long,
            &[[cut, 0.0], [1.0, 0.0], [1.0, 1.0], [cut, 1.0]],
            &[],
        );
        let f = body.faces().next().unwrap();
        assert!(!paid(|m| t.clear_over_cells(f, m)));
        // the piece of it left of the triangle is clear
        let body = trimmed(
            &long,
            &[[0.0, 0.0], [cut, 0.0], [cut, 1.0], [0.0, 1.0]],
            &[],
        );
        assert!(paid(|m| t.clear_over_cells(body.faces().next().unwrap(), m)));
    }

    /// Row `PF6955`: a net whose control points alone reach into the triangle is left to the
    /// cells, which prove its face clear; one whose surface does is not clear.
    #[test]
    fn a_net_whose_points_alone_cross_is_decided_over_cells() {
        use scx_brep::Document;
        use scx_num::frame::Frame as F;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let t = tri();
        let bx = Extent3d::hull([t.o, t.feet[0], t.feet[1]]).expect("box");
        // a cylinder's image square to the triangle, radius 1.6 about (c, c) in (x, z): its arc
        // is `sqrt 2 (c - 1) - 1.6` off the long side, a control point 0.66 nearer
        let clear_at = |c: f64| {
            let frame = F::new(
                Point3::new(c, -1.0, c),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .expect("frame");
            let made = made::cylinder(
                &frame,
                Length::from_mm(1.6),
                Length::from_mm(2.0),
                &Document::default(),
            )
            .expect("cylinder");
            let twin = scx_bodyq::nurbs_twin(&made.body, &[]).expect("twin").body;
            let wall = face_of(&twin, made.faces.wall);
            let hull = hull_of(wall.surface()).expect("net");
            assert!(hull.iter().any(|q| q.x + q.z < 2.0));
            assert!(!t.clear_of(wall.surface(), wall.uv_box(), 0.0));
            paid(|m| clear_one(wall, &t, false, bx, m))
        };
        assert!(clear_at(2.2));
        assert!(!clear_at(2.0));
    }

    /// The sheet of `net` inside the polygon `outer` of its parameters (counter-clockwise), the
    /// polygon `hole` (clockwise) taken out of it where it has corners.
    fn trimmed(net: &Surface, outer: &[[f64; 2]], hole: &[[f64; 2]]) -> Brep {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_planar::{Region, Segment};
        let doc = Document::default();
        let sides = |at: &[[f64; 2]]| -> Vec<Segment> {
            at.iter()
                .zip(at.iter().cycle().skip(1))
                .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
                .collect()
        };
        let holes = if hole.is_empty() {
            vec![]
        } else {
            vec![sides(hole)]
        };
        let region = Region::new(sides(outer), holes, doc.resolution()).unwrap();
        let Surface::Nurbs(n) = net else {
            panic!("a net")
        };
        scx_make::nurbs_sheet(
            (**n).clone(),
            Some(&scx_make::Bound::Region(region)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// Row `PF6955`: a flat net crossing a wide triangle is not clear however small the angle
    /// between them, and the same net trimmed along the triangle's long side, or round it by a
    /// hole, is. The net is `y = slope (x - 50000)` over `-20000..320000` each way, the triangle's
    /// feet 300000 along `x` and `z`: at the slope `8e-10` the net crosses it along `x = 50000`
    /// and is within `2e-4` of it all over, `4e-5` off at `(100000, 0, 100000)`. At slope 0 it lies on
    /// the triangle.
    #[test]
    fn a_flat_net_is_clear_by_its_edges_at_any_angle_and_never_where_it_crosses() {
        let t = Triangle {
            feet: [
                Point3::new(300_000.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 300_000.0),
            ],
            ..tri()
        };
        let bx = Extent3d::hull([t.o, t.feet[0], t.feet[1]]).expect("box");
        let (lo, hi) = (-20_000.0, 320_000.0);
        let whole = [[lo, lo], [hi, lo], [hi, hi], [lo, hi]];
        let past_long_side = [[hi, lo], [hi, hi], [lo, hi]];
        let round_it = [
            [-9_000.0, -9_000.0],
            [-9_000.0, 311_000.0],
            [311_000.0, 311_000.0],
            [311_000.0, -9_000.0],
        ];
        for slope in [0.0, 1e-13, 8e-10, -8e-10, 1.1e-9, 1e-6, 1e-3, 0.5] {
            let net = {
                use scx_nurbs::KnotVector;
                use scx_nurbs_surface::{Net, NurbsSurface};
                let k = || KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
                let at = |x: f64, z: f64| [x, slope * (x - 50_000.0), z];
                let net = vec![at(lo, lo), at(lo, hi), at(hi, lo), at(hi, hi)];
                Surface::from(
                    NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap(),
                )
            };
            for (what, outer, hole, clear) in [
                ("whole", &whole[..], &[][..], false),
                ("past the long side", &past_long_side[..], &[][..], true),
                ("a hole round it", &whole[..], &round_it[..], true),
            ] {
                let body = trimmed(&net, outer, hole);
                let f = body.faces().next().expect("face");
                assert_eq!(
                    paid(|m| clear_one(f, &t, true, bx, m)),
                    clear,
                    "slope {slope}, {what}"
                );
                assert_eq!(
                    t.clear_of_flat_net(f),
                    clear,
                    "slope {slope}, {what}: by its edges"
                );
            }
        }
    }

    /// Row `PF7781`: a spoke across a flat net from its corner is clear of the slanted edge opposite,
    /// whose box holds it, up to that edge and five tolerances short of it; never where it reaches or
    /// crosses the edge, nor on a net bowed off its plane by more than the tolerance.
    #[test]
    fn a_spoke_across_a_net_is_read_against_the_lines_of_its_edges() {
        for (bow, flat) in [(0.0, true), (1.0, false)] {
            let net = patch(2, 2, |i, j| {
                let lift = if (i, j) == (1, 1) { bow } else { 0.0 };
                [5.0 * i as f64, lift, 5.0 * j as f64]
            });
            let body = trimmed(&net, &[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], &[]);
            let f = body.faces().next().expect("face");
            let slanted = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .find(|u| {
                    let [a, b] = [u.edge().start().point(), u.edge().end().point()];
                    (a.x - b.x).abs() > 1.0 && (a.z - b.z).abs() > 1.0
                })
                .expect("the slanted edge");
            let tol = body.resolution().approx().mm();
            // the edge is x + z = 10
            for (short, clear) in [
                (3.0, true),
                // the tolerance, the section's two and the edge's own resolution, two more
                (5.1 * tol, true),
                (4.9 * tol, false),
                (-1.0, false),
            ] {
                let k = 5.0 - short * core::f64::consts::FRAC_1_SQRT_2;
                let spoke = [Point3::new(0.0, 0.0, 0.0), Point3::new(k, 0.0, k)];
                let cap = across(&body, f.id(), spoke);
                let read = |bounded: bool| {
                    Across::of(&body, &cap, &cap.spokes[0], None, bounded)
                        .map(|a| paid(|m| a.clear_of(&slanted, m)))
                };
                assert_eq!(
                    read(true),
                    flat.then_some(clear),
                    "bow {bow}, {short} short of the edge"
                );
                assert_ne!(read(false), Some(true), "read by its box alone");
            }
        }
    }

    /// Row `PF7781`: a spoke across a plane is read against all of an edge there. One bowed toward
    /// the spoke by less than the tolerance, a line to the tolerance, leaves less than that between
    /// them though its ends stand farther; so does one whose curve stands off its vertices within
    /// its record. The same edge straight and on its vertices is clear at the same place.
    #[test]
    fn a_spoke_across_a_plane_is_read_against_the_whole_of_an_edge() {
        use scx_brep::Document;
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::{Accuracy, Length};
        use scx_testkit::bodies::made;
        use std::sync::Arc;
        let doc = Document::default();
        let plain = made::block(
            &scx_num::frame::Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &doc,
        )
        .unwrap()
        .body;
        let tol = plain.resolution().approx().mm();
        let g = plain.edges().next().unwrap();
        let (id, a, b) = (g.id(), g.start().point(), g.end().point());
        let face = g.fins().next().unwrap().face;
        let read = |body: &Brep, m: Vec3, off: f64| {
            let f = body.face(face).unwrap();
            let u = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .find(|u| u.edge().id() == id)
                .unwrap();
            let cap = across(body, face, [a, b].map(|q| q + m * (off * tol)));
            let across = Across::of(body, &cap, &cap.spokes[0], None, true).unwrap();
            paid(|m| across.clear_of(&u, m))
        };
        // into the face from the edge
        let mid = plain.face(face).unwrap().surface_box().unwrap();
        let d = (b - a) * 0.1;
        let to = mid.min().midpoint(mid.max()) - a;
        let m = (to - d * to.dot(d)).normalized().unwrap().as_vec();
        // the tolerance, and the resolution an edge with no record is held within: two more
        assert!(read(&plain, m, 3.1), "straight");
        assert!(!read(&plain, m, 2.9), "straight, too near");
        let with = |points: [Point3; 3], record: Option<f64>| {
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = points.map(|p| [p.x, p.y, p.z]).to_vec();
            let mut draft = plain.edit();
            let g = draft.edge_mut(id).unwrap();
            g.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            g.accuracy = record.map(|r| {
                Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(r * tol)).unwrap(),
                    basis: Basis::Measured,
                })
            });
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let half = a + (b - a) * 0.5;
        // the middle 0.45 of the tolerance nearer
        let bowed = with([a, half + m * (0.9 * tol), b], None);
        assert!(!read(&bowed, m, 3.1), "bowed toward the spoke");
        assert!(read(&bowed, m, 4.0), "bowed, clear all along");
        // the curve 1.8 tolerances nearer than its vertices, 0.7 from the spoke at 2.5
        let shift = m * (1.8 * tol);
        let moved = with([a + shift, half + shift, b + shift], Some(1.8));
        assert!(read(&plain, m, 3.5), "on its vertices");
        assert!(!read(&moved, m, 3.5), "off its vertices");
        assert!(!read(&moved, m, 4.5), "off its vertices, within its record");
        assert!(
            read(&moved, m, 5.0),
            "off its vertices, clear by its record too"
        );
    }

    /// A cap on the plane that holds `spoke` and the normal of face `f`, its spoke 0 running across
    /// `f` along `spoke`. Its other spoke is an edge's, and no edge of `f` is the round's or the
    /// next one but the first.
    fn across(body: &Brep, f: FaceId, spoke: [Point3; 2]) -> Cap {
        let face = body.face(f).unwrap();
        let g = face.uses().next().unwrap().edge();
        let mid = face.uv_box().unwrap().mid();
        let up = face.surface().normal(mid, [Approach::Above; 2]).unwrap();
        let along = spoke[1] - spoke[0];
        let frame = scx_num::frame::Frame::new(spoke[0], along.cross(*up), along).unwrap();
        let one = Spoke {
            face: f,
            foot: spoke[1],
            t: 0.0,
            next: g.id(),
            kind: SpokeKind::Lean,
        };
        let split = Spoke {
            kind: SpokeKind::Split,
            ..one
        };
        Cap {
            vertex: g.start().id(),
            edge: g.id(),
            point: spoke[0],
            spokes: [one, split],
            plane: Surface::Plane(scx_surface::Plane::new(frame)),
            on: None,
            tilted: false,
            beside: None,
            wall: None,
            sides: [face.shell(FaceSide::Front).id(); 2],
            retried: Vec::new(),
        }
    }

    /// Row `PF7662` (t2 1243D): a spoke is held off an edge's trim as every record states it, by the
    /// edge's box too. The spoke runs along `y = 0` of a sheet, on a plane and on a flat net, below
    /// an edge along `y = top` whose image bows down to it within the use's record, or whose end
    /// vertex is held only by a wide one. The edge's box, grown by its own record, stands clear of
    /// the spoke's in every case refused here.
    #[test]
    fn a_spoke_is_held_off_an_edge_by_its_use_s_and_its_vertices_records() {
        use scx_brep::Document;
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::{Accuracy, Length};
        use std::sync::Arc;
        let doc = Document::default();
        let tol = doc.resolution().approx().mm();
        // `y` is the net's second parameter, from -5 to 5; a plane's parameters are the lengths
        let plane = Surface::Plane(scx_surface::Plane::new(scx_num::frame::Frame::WORLD));
        let net = patch(1, 1, |i, j| [[0.0, 10.0][i], [-5.0, 5.0][j], 0.0]);
        let alone = |on_net: bool, top: f64, used: Option<f64>, end: Option<f64>| {
            let (s, scale) = if on_net {
                (net.clone(), 0.1)
            } else {
                (plane.clone(), 1.0)
            };
            let at = [
                (0.0, -4.0),
                (10.0, -4.0),
                (10.0, top * tol),
                (0.0, top * tol),
            ]
            .map(|(x, y)| {
                if on_net {
                    Point2::new(x * scale, (y + 5.0) * scale)
                } else {
                    Point2::new(x, y)
                }
            });
            let bow = used.map_or(0.0, |r| -0.999 * r * tol * scale);
            let bounds = [used.map(|r| r * tol), None];
            let mut body = straight_edged(s, &at, Some((2, Vec2::new(0.0, bow))), bounds, &[]);
            if let Some(r) = end {
                let v = body
                    .vertices()
                    .find(|v| v.point().distance(Point3::new(10.0, top * tol, 0.0)) < 1e-9)
                    .unwrap()
                    .id();
                let mut draft = body.edit();
                draft.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(r * tol)).unwrap(),
                    basis: Basis::Measured,
                }));
                body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            }
            let f = body.faces().next().unwrap().id();
            let cap = across(
                &body,
                f,
                [Point3::new(1.0, 0.0, 0.0), Point3::new(9.0, 0.0, 0.0)],
            );
            let read =
                |bounded| paid(|m| spokes_alone(&body, cap.edge, &cap, bounded, &[None, None], m));
            assert_eq!(read(true), read(false), "{on_net} {top} {used:?} {end:?}");
            read(true)
        };
        // the tolerance and the resolution on a plane, the section's two tolerances more on a net
        for (on_net, least) in [(false, 3.0), (true, 5.0)] {
            assert!(!alone(on_net, least - 0.1, None, None), "{on_net}");
            assert!(alone(on_net, least + 0.1, None, None), "{on_net}");
            // the image comes within half the tolerance on the plane
            assert!(!alone(on_net, 4.0, Some(3.5), None), "{on_net}, the use's");
            assert!(
                !alone(on_net, least + 1.4, Some(1.5), None),
                "{on_net}, the use's"
            );
            assert!(
                alone(on_net, least + 1.6, Some(1.5), None),
                "{on_net}, the use's"
            );
            // a wider record of one end vertex in place of the resolution
            assert!(
                !alone(on_net, least + 2.9, None, Some(5.0)),
                "{on_net}, an end's"
            );
            assert!(
                alone(on_net, least + 3.1, None, Some(5.0)),
                "{on_net}, an end's"
            );
        }
    }

    /// Row `PF7662` (t2 1243D): a plane leaning about the line of a cap's vertex and foot is level
    /// with both, and stands highest over the middle of the curve the spoke takes between them: read
    /// there, not at the feet, and with the curve's stray from its chords.
    #[test]
    fn a_plane_level_at_the_feet_leans_off_a_curved_spoke_s_middle() {
        use scx_brep::Document;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let block = made::block(
            &scx_num::frame::Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let tol = block.resolution().approx().mm();
        let f = block.faces().next().unwrap().id();
        let mut cap = across(
            &block,
            f,
            [Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)],
        );
        cap.spokes[1].foot = Point3::new(1.0, -0.1, 0.0);
        // half a circle of radius 1 from the vertex to the foot, its top at y = 1
        let centre = scx_num::frame::Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let arc = scx_curve::Circle::new(centre, Length::from_mm(1.0), Sense::Forward).unwrap();
        let half = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        let bow = paid(|m| Bow::along(&Curve::Circle(arc), half, tol, m)).expect("chords");
        assert!(bow.sag > 0.0 && bow.sag <= 0.5 * tol);
        let lean = |a: f64| Vec3::new(0.0, a * tol, 1.0).normalized().unwrap().as_vec();
        let straight = [None, None];
        let curved = [Some(bow.clone()), None];
        // 1.5 tolerances at the top of the arc, 0.15 at the foot
        assert!(within(lean(1.5), &cap, &straight, tol));
        assert!(!within(lean(1.5), &cap, &curved, tol));
        // the chords' stray counts: at the tolerance less half of it the points alone would pass
        assert!(within(lean(1.0 - 1.1 * bow.sag / tol), &cap, &curved, tol));
        assert!(!within(lean(1.0 - 0.5 * bow.sag / tol), &cap, &curved, tol));
    }

    /// Row `PF7662`: a cap whose spoke is the arc of the rounded plate it stands on is proved over
    /// the arc's lens too. A blind bore from below that opens on the cap in that lens, off the
    /// triangle of the vertex and the feet, leaves the cap unproved and the end refused by its end
    /// face; without the bore, or with it beside the cap, the cap holds.
    #[test]
    fn a_bore_in_the_lens_of_a_curved_spoke_leaves_the_cap_unproved() {
        use crate::corner::missed_side_halts::{nearest, stood_on_a_round};
        use crate::{BlendAsk, Size};
        use scx_brep::Document;
        use scx_num::units::Length;
        let doc = Document::default();
        let radius = 2.0;
        let bored = |at: Option<[f64; 2]>, nets: bool| {
            let mut b = stood_on_a_round(doc, nets);
            if let Some([x, y]) = at {
                let region = scx_planar::Region::new(
                    vec![scx_planar::Segment::circle(
                        Point2::new(x, y),
                        0.001,
                        Sense::Forward,
                    )],
                    vec![],
                    doc.resolution(),
                )
                .unwrap();
                let span = scx_make::Span::new(Length::from_mm(-10.0), Length::from_mm(0.05));
                let mut own = scx_brep::op::PlainCx::new();
                let cx = &mut own.cx(&doc);
                let frame = scx_num::frame::Frame::WORLD;
                let tool = scx_make::extrude(&region, &frame, span, cx).unwrap().body;
                let cut = scx_boolean::BooleanOp::Subtract;
                b = scx_boolean::boolean(&b, &tool, cut, cx).unwrap().body;
            }
            let e = nearest(&b, Point3::new(38.0, 304.0_f64.sqrt(), 5.0));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(radius)),
                section: Section::Circle,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let tol = b.resolution().approx();
            let plan = crate::plan::plan(&b, &[ask], tol, &mut budget, &stop).unwrap();
            let edge = b.edge(e).unwrap();
            let v = [edge.start(), edge.end()]
                .into_iter()
                .find(|v| v.point().z.abs() < 1e-6)
                .unwrap()
                .id();
            on_tangent_plane(&plan, v, e)
        };
        let lens = [37.620_731_01, 17.751_406_44];
        for nets in [false, true] {
            let whole = bored(None, nets);
            assert!(matches!(whole, Ok(Some(_))), "nets {nets}: {whole:?}");
        }
        let across = bored(Some(lens), false);
        assert!(across.is_err(), "{across:?}");
        let beside = bored(Some([34.0, 17.0]), false);
        assert!(matches!(beside, Ok(Some(_))), "{beside:?}");
    }

    /// Row `PF10878`: the proof of that cap is paid for by the caller, its curve, its region's sides and
    /// each face's cells: a grant short of its work ends it as out of budget and a stop as stopped,
    /// neither as a cap that is not proved.
    #[test]
    fn a_curved_caps_proof_halts_with_its_caller() {
        use crate::corner::missed_side_halts::{nearest, stood_on_a_round};
        use crate::{BlendAsk, Size};
        use scx_num::units::Length;
        for nets in [false, true] {
            let b = stood_on_a_round(scx_brep::Document::default(), nets);
            let e = nearest(&b, Point3::new(38.0, 304.0_f64.sqrt(), 5.0));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(2.0)),
                section: Section::Circle,
            };
            let tol = b.resolution().approx();
            let made = |budget: &mut Budget, stop: &Stop| {
                crate::plan::plan(&b, core::slice::from_ref(&ask), tol, budget, stop)
            };
            let mut spent = Budget::unlimited();
            let plan = made(&mut spent, &Stop::new()).unwrap();
            let v = b
                .edge(e)
                .unwrap()
                .ends()
                .into_iter()
                .find(|&v| b.vertex(v).unwrap().point().z.abs() < 1e-6)
                .unwrap();
            let cap = plan.ledge_cap(v, e).expect("a proved cap");
            assert!(paid(|m| proved(&b, e, cap, m)), "nets {nets}");
            let work = halts(|m| proved(&b, e, cap, m));
            assert!(work > 20, "nets {nets}: {work}");
            // the plan pays for the proof it keeps, and is never made without it
            let short = made(&mut Budget::new(spent.used() - 1), &Stop::new());
            assert!(matches!(short, Err(PlanError::Exhausted(_))), "{short:?}");
        }
    }

    /// Row `PF10878` (review 1359J): a flat face beside a cap's region is read by its net's patches, each
    /// paid for, and one with more of them than a cell may have is not proved at all: decided at
    /// once, with little work left as with much, and still stopped as any other. The same face as one
    /// patch is clear.
    #[test]
    fn a_dense_faces_patches_are_counted_before_they_are_read() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let face = |n: usize, z: f64| {
            let at = |i: usize| i as f64 / n as f64;
            let knots = || {
                let mut k: Vec<f64> = (0..=n).map(at).collect();
                k.insert(0, 0.0);
                k.push(1.0);
                KnotVector::new(1, k).unwrap()
            };
            let points = (0..=n)
                .flat_map(|i| (0..=n).map(move |j| (i, j)))
                .map(|(i, j)| [8.0 * at(i) - 4.0, 8.0 * at(j) - 4.0, z])
                .collect();
            let net = Net::new(n + 1, n + 1, points).unwrap();
            let s = NurbsSurface::new(knots(), knots(), net, None).unwrap();
            let whole = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
            trimmed(&Surface::Nurbs(std::sync::Arc::new(s)), &whole, &[])
        };
        // a disc's outline of 512 sides about the origin, in the plane z = 0
        let sides = (0..512)
            .map(|i| {
                let a = core::f64::consts::TAU * f64::from(i) / 512.0;
                (Vec3::new(fmath::cos(a), fmath::sin(a), 0.0), -20.0)
            })
            .collect();
        let region = Footprint {
            rise: [0.0; 2],
            walls: Vec::new(),
            chords: 0,
            o: Point3::ORIGIN,
            n: Vec3::Z,
            sides,
            bx: Extent3d::from_bounds(-20.0, -20.0, -1.0, 20.0, 20.0, 1.0).unwrap(),
            reach: 20.0,
            tol: 5e-6,
        };
        // off the plane: decided by its height, a unit a patch
        for (n, units) in [(1, 1), (32, PATCHES as u64)] {
            let body = face(n, 1.0);
            let f = body.faces().next().unwrap();
            assert!(paid(|m| region.clear_of(f, m)), "{n}");
            if units > 1 {
                assert_eq!(halts(|m| region.clear_of(f, m)), units);
            }
        }
        // each side is asked of each patch: 512 sides at 256 patches are 512 blocks, at one 2
        for (n, units) in [(16, 512), (1, 2), (32, 4 * 512)] {
            let body = face(n, 0.0);
            let f = body.faces().next().unwrap();
            let over = f.uv_box().unwrap();
            let form = f.surface().along_form(over).unwrap();
            assert_eq!(form.parts(), n * n);
            assert!(paid(|m| region.holds(&form, n * n, m)), "{n}");
            assert_eq!(halts(|m| region.holds(&form, n * n, m)), units, "{n}");
        }
        for n in [33, 256] {
            let body = face(n, 1.0);
            let f = body.faces().next().unwrap();
            let set = Stop::new();
            set.set();
            for (stop, want) in [(Stop::new(), Ok(false)), (set, Err(Halt::Stopped))] {
                let mut one = Budget::new(1);
                let read = region.clear_of(
                    f,
                    &mut Meter {
                        budget: &mut one,
                        stop: &stop,
                    },
                );
                assert_eq!(read, want, "{n}");
            }
        }
    }

    /// The sheet of `surface` over `along` by `0..1`, where it is `g(u) + v Y`.
    fn raised_sheet(surface: Surface, g: Curve, along: Extent1d) -> Brep {
        use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_face};
        let up = Extent1d::new(0.0, 1.0).unwrap();
        let (a, b) = (along.min(), along.max());
        let (from, to) = (g.point(a), g.point(b));
        let corners = [from, to, to + Vec3::Y, from + Vec3::Y];
        let upright = |p| Curve::Line(scx_curve::Line::new(p, Vec3::Y).unwrap());
        let edge = |curve, over, ends| RegionEdge {
            curve,
            over,
            ends,
            accuracy: None,
        };
        let raised = g
            .transformed(&scx_num::math::Affine::translation(Vec3::Y))
            .unwrap()
            .0;
        let edges = vec![
            edge(g, along, [0, 1]),
            edge(upright(to), up, [1, 2]),
            edge(raised, along, [3, 2]),
            edge(upright(from), up, [0, 3]),
        ];
        let used = |edge, sense, x: f64, y: f64, along: Vec2| RegionUse {
            edge,
            sense,
            pcurve: Some(Curve2::Line(
                scx_curve::Line2::new(Point2::new(x, y), along).unwrap(),
            )),
            bound: None,
        };
        let uses = vec![
            used(0, Sense::Forward, 0.0, 0.0, Vec2::new(1.0, 0.0)),
            used(1, Sense::Forward, b, 0.0, Vec2::new(0.0, 1.0)),
            used(2, Sense::Reversed, 0.0, 1.0, Vec2::new(1.0, 0.0)),
            used(3, Sense::Reversed, a, 0.0, Vec2::new(0.0, 1.0)),
        ];
        let face = RegionFace { surface, uses };
        open_face(&corners, edges, face, scx_brep::Document::default())
            .unwrap()
            .0
    }

    /// Row `PF10878` (review 1361V): a face whose definition may be read past what its patches bound,
    /// however narrow the face, is not proved clear and costs the one unit of its first cell: a face
    /// inside one leg of a long path, and one carried through a long chain of maps. Without that
    /// unit it runs out, and it stops as any other.
    #[test]
    fn a_face_whose_work_its_patches_do_not_bound_is_not_read() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_surface::frames::{Path, Piece};
        use scx_surface::{
            Definition, InVolume, MapChain, PathMotion, Plane, Procedural, Sweep, Twist, VolumeMap,
        };
        let region = Footprint {
            rise: [0.0; 2],
            walls: Vec::new(),
            chords: 0,
            o: Point3::ORIGIN,
            n: Vec3::Z,
            sides: vec![(Vec3::X, -20.0), (-Vec3::X, -20.0)],
            bx: Extent3d::from_bounds(-20.0, -20.0, -1.0, 20.0, 20.0, 1.0).unwrap(),
            reach: 20.0,
            tol: 5e-6,
        };
        let res = scx_brep::Document::default().resolution();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let at = |x: f64| Point3::new(x, 0.0, 1.0);
        let legs: Vec<Piece> = (0..64)
            .map(f64::from)
            .map(|x| Piece::Line {
                from: at(x),
                to: at(x + 1.0),
            })
            .collect();
        let m = PathMotion::new(Path::new(&legs, res).unwrap(), 0.0, 1.0, res).unwrap();
        let g = Curve::Line(scx_curve::Line::new(at(0.0), Vec3::Y).unwrap());
        let long = Definition::from(Sweep::new(&g, unit, m).unwrap());
        let plane = Plane::new(Frame::new(at(0.0), Vec3::Z, Vec3::X).unwrap());
        // each twist undone by the next, so the image is the plane
        let twist = |mm| VolumeMap::Twist(Twist::new(Frame::WORLD, Length::from_mm(mm)).unwrap());
        let maps: Vec<_> = (0..64).flat_map(|_| [twist(1e6), twist(-1e6)]).collect();
        let chained = InVolume::new(
            Surface::from(plane),
            VolumeMap::Chain(MapChain::new(maps)),
            Extent2d::from_bounds(0.0, 0.0, 16.0, 1.0).unwrap(),
            1e-6,
            &mut Budget::new(50_000_000),
            &Stop::new(),
        );
        for def in [long, Definition::from(chained.unwrap())] {
            let surface = Surface::from(Procedural::new(def).unwrap());
            let line = Curve::Line(scx_curve::Line::new(at(0.0), Vec3::X).unwrap());
            let body = raised_sheet(surface, line, Extent1d::new(10.2, 10.8).unwrap());
            let f = body.faces().next().unwrap();
            let over = f.uv_box().unwrap();
            assert_eq!(f.surface().along_patches(over, PATCHES), None);
            assert!(!paid(|m| region.clear_of(f, m)));
            assert_eq!(halts(|m| region.clear_of(f, m)), 1);
        }
    }

    /// Row `PF10878` (review 1360C): a face with patches whose weights are not proved positive is not
    /// proved clear, nor cut in parts to prove them. It costs the patches counted before, on a net
    /// read whole and on a wall read along each direction by itself; short of that it runs out, and
    /// it stops as any other.
    #[test]
    fn a_face_whose_weights_vary_costs_the_patches_counted() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let region = Footprint {
            rise: [0.0; 2],
            walls: Vec::new(),
            chords: 0,
            o: Point3::ORIGIN,
            n: Vec3::Z,
            sides: vec![(Vec3::X, -20.0), (-Vec3::X, -20.0)],
            bx: Extent3d::from_bounds(-20.0, -20.0, -1.0, 20.0, 20.0, 1.0).unwrap(),
            reach: 20.0,
            tol: 5e-6,
        };
        let quadratic = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // review 1360C's net, (i, j, 1) at the weights 50, 1, 1 along u and n spans along v
        let net = |n: usize| {
            let mut k: Vec<f64> = (0..=n).map(|j| j as f64).collect();
            k.insert(0, 0.0);
            k.push(n as f64);
            let at = (0..3).flat_map(|i| (0..=n).map(move |j| (i, j)));
            let points = at
                .clone()
                .map(|(i, j)| [f64::from(i), j as f64, 1.0])
                .collect();
            let weights = at.map(|(i, _)| if i == 0 { 50.0 } else { 1.0 }).collect();
            let s = NurbsSurface::new(
                quadratic(),
                KnotVector::new(1, k).unwrap(),
                Net::new(3, n + 1, points).unwrap(),
                Some(Net::new(3, n + 1, weights).unwrap()),
            );
            let far = n as f64;
            let whole = [[0.0, 0.0], [1.0, 0.0], [1.0, far], [0.0, far]];
            trimmed(
                &Surface::Nurbs(std::sync::Arc::new(s.unwrap())),
                &whole,
                &[],
            )
        };
        // a wall over n spans of a curve, each with the weights 50, 1, 1 one way or the other
        let wall = |n: usize| {
            let mut k = vec![0.0];
            k.extend((0..=n).flat_map(|i| [i as f64; 2]));
            k.push(n as f64);
            let points = (0..=2 * n).map(|i| [i as f64, 0.0, 1.0]).collect();
            let weights = (0..=2 * n).map(|i| if i % 4 == 0 { 50.0 } else { 1.0 });
            let g = NurbsCurve::new(
                KnotVector::new(2, k).unwrap(),
                points,
                Some(weights.collect()),
            );
            let g = Curve::Nurbs(g.unwrap().into());
            let along = Extent1d::new(0.0, n as f64).unwrap();
            let up = Extent1d::new(0.0, 1.0).unwrap();
            let e = scx_surface::Extrusion::new(&g, along, Vec3::Y, up).unwrap();
            let surface = scx_surface::Procedural::new(e).unwrap();
            raised_sheet(Surface::from(surface), g, along)
        };
        for (body, patches) in [(net(93), 93), (net(94), 94), (wall(1), 1), (wall(8), 8)] {
            let f = body.faces().next().unwrap();
            let over = f.uv_box().unwrap();
            assert_eq!(f.surface().along_patches(over, PATCHES), Some(patches));
            assert!(!paid(|m| region.clear_of(f, m)));
            assert_eq!(halts(|m| region.clear_of(f, m)), patches as u64);
        }
    }

    /// Row `PF10878`: a curve of more knot spans than a spoke may have chords is not read, however flat
    /// each span is; one of as many is, a unit a chord, and a short grant or a stop ends the reading.
    #[test]
    fn a_dense_flat_curve_has_no_more_chords_than_a_spoke_may() {
        let line = |spans: usize| {
            let at = |i: usize| i as f64 / 64.0;
            let mut knots: Vec<f64> = (0..=spans).map(at).collect();
            knots.insert(0, 0.0);
            knots.push(at(spans));
            let points = (0..=spans).map(|i| [at(i), 0.0, 0.0]).collect();
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let over = Extent1d::new(0.0, at(spans)).unwrap();
            let n = NurbsCurve::new(knots, points, None).unwrap();
            (Curve::Nurbs(n.into()), over)
        };
        let (curve, over) = line(CHORDS);
        let bow = paid(|m| Bow::along(&curve, over, 1e-5, m)).expect("chords");
        assert_eq!(bow.points.len(), 2 * CHORDS);
        let work = halts(|m| Bow::along(&curve, over, 1e-5, m));
        assert!(work > CHORDS as u64, "{work}");
        let (curve, over) = line(CHORDS + 1);
        let mut few = Budget::new(64);
        let read = Bow::along(
            &curve,
            over,
            1e-5,
            &mut Meter {
                budget: &mut few,
                stop: &Stop::new(),
            },
        );
        assert!(matches!(read, Ok(None)), "{read:?}");
    }

    /// A pyramid of `n` sides, its apex at the origin `high` over a base of radius 1, with one apex
    /// edge, the two faces beside it and the other apex edges.
    fn pyramid(n: usize, high: f64) -> (Brep, VertexId, [FaceId; 2], Vec<EdgeId>) {
        let mut at: Vec<Point3> = (0..n)
            .map(|i| {
                let a = core::f64::consts::TAU * i as f64 / n as f64;
                Point3::new(fmath::cos(a), fmath::sin(a), -high)
            })
            .collect();
        at.push(Point3::ORIGIN);
        let mut rings: Vec<Vec<usize>> = (0..n).map(|i| vec![i, (i + 1) % n, n]).collect();
        rings.push((0..n).rev().collect());
        let mut own = scx_brep::op::PlainCx::new();
        let doc = scx_brep::Document::default();
        let body = scx_make::polyhedron(&at, &rings, &mut own.cx(&doc))
            .unwrap()
            .body;
        let apex = body
            .vertices()
            .find(|v| v.point().distance(Point3::ORIGIN) < 1e-9)
            .unwrap()
            .id();
        let mut edges: Vec<EdgeId> = body
            .vertex(apex)
            .unwrap()
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        let e = edges.remove(0);
        let supports: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
        (body, apex, supports.try_into().unwrap(), edges)
    }

    /// Row `PF10878`: the faces round a crowded vertex are walked once, from either support the same
    /// round and as [`corner::faces_round`] orders them, whatever the edges' order; two units an edge
    /// at the most, each of which can run out or stop the walk. An edge short is no fan.
    #[test]
    fn a_crowded_fan_is_walked_once_and_halts_with_its_caller() {
        let n = 200;
        let (body, _, [a, b], mut edges) = pyramid(n, 1.0);
        for _ in 0..2 {
            let one = paid(|m| fan(&body, &edges, [a, b], m)).expect("a fan");
            assert_eq!(one.faces.len(), n - 2);
            let (round, _) = corner::faces_round(&body, &edges, [a, b]).unwrap();
            assert_eq!(one.faces, round);
            let mut back = paid(|m| fan(&body, &edges, [b, a], m)).expect("a fan");
            back.faces.reverse();
            back.creases.reverse();
            assert_eq!(one, back);
            let on = |y: EdgeId, f: FaceId| body.edge(y).unwrap().fins().any(|x| x.face == f);
            assert!(on(one.creases[0], a) && on(one.creases[1], b));
            let work = halts(|m| fan(&body, &edges, [a, b], m));
            assert!(work <= 2 * n as u64, "{work}");
            edges.reverse();
        }
        edges.remove(n / 2);
        assert_eq!(paid(|m| fan(&body, &edges, [a, b], m)), None);
    }

    /// Row `PF10878`: a fan that goes smoothly on from both supports has no ledge's end in either
    /// order, and one that meets both sharply has none.
    #[test]
    fn a_fan_smooth_from_both_supports_names_no_end() {
        for high in [0.01, 1.0] {
            let (body, apex, [a, b], edges) = pyramid(6, high);
            for supports in [[a, b], [b, a]] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let ends =
                    crowded_ledge_sides(&body, apex, &edges, supports, &mut budget, &stop).unwrap();
                assert!(ends.is_none(), "high {high}: {ends:?}");
            }
        }
    }

    /// Row `PF7662`: the piece of a rational side edge beside its end, where the weights fall by 2^54 a
    /// point, so all three points weigh there as 1, 2, 1 and the piece starts 0.25 off the plane.
    /// Cutting the curve to it loses the first two. It is never read as on the plane, from either end;
    /// nor is a longer piece. Level points of those weights are.
    #[test]
    fn a_side_edge_is_read_with_every_weight_at_its_end() {
        let curve = |top: f64, turned: bool| {
            let mut points = vec![[0.0, 0.0, top], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
            let mut weights = vec![fmath::powi(2.0, 108), fmath::powi(2.0, 54), 1.0];
            if turned {
                points.reverse();
                weights.reverse();
            }
            let knots = vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
            let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
            Curve::Nurbs(
                NurbsCurve::new(knots, points, Some(weights))
                    .unwrap()
                    .into(),
            )
        };
        let read = |c: &Curve, over: [f64; 2]| {
            let over = Extent1d::new(over[0], over[1]).unwrap();
            stays_on(c, over, reach(2.0), &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let last = 1.0_f64.next_down();
        assert_eq!(read(&curve(1.0, false), [last, 1.0]), Reading::Open);
        assert_eq!(read(&curve(1.0, true), [-1.0, -last]), Reading::Open);
        assert_eq!(read(&curve(1.0, false), [0.0, 1.0]), Reading::Fails);
        assert_eq!(read(&curve(1.0, true), [-1.0, 0.0]), Reading::Fails);
        for over in [[last, 1.0], [0.0, 1.0], [-1.0, 1.0]] {
            assert_eq!(read(&curve(0.0, false), over), Reading::Holds, "{over:?}");
        }
    }

    /// Row `PF8272`: the hull and the chords of that curve's piece hold the curve. The piece from the
    /// last number below 1 starts at `(0.5, 0, 0.25)`; cut to the piece, the curve lost both of its
    /// greater weights and was read as its end alone.
    #[test]
    fn a_curve_s_hull_and_chords_hold_it_beside_a_far_greater_weight() {
        let points = vec![[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
        let weights = vec![fmath::powi(2.0, 108), fmath::powi(2.0, 54), 1.0];
        let knots = vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
        let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
        let n = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let last = Extent1d::new(1.0_f64.next_down(), 1.0).unwrap();
        let (hull, err) = paid(|m| spline_hull(&n, last, m)).unwrap();
        assert!(err < 1e-12, "{err}");
        let start = Point3::new(0.5, 0.0, 0.25);
        assert!(hull[0].distance(start) < 1e-12, "{hull:?}");
        assert!(hull[2].distance(Point3::ORIGIN) < 1e-12, "{hull:?}");
        // no chord holds it to a tolerance this fine, and no parameter lies between its ends
        let curve = Curve::Nurbs(n.into());
        assert!(paid(|m| Bow::along(&curve, last, 1e-6, m)).is_none());
        // to a coarse one, its chord starts where the piece does
        let bow = paid(|m| Bow::along(&curve, last, 1.0, m)).unwrap();
        assert!(bow.points[0].distance(start) < 1e-12, "{bow:?}");
        assert!(bow.sag > 0.1 && bow.sag <= 0.5, "{bow:?}");
    }

    /// Row `PF8272` (t2 1283Q): an arc of radius 2^40 beside the origin is read by chords only to a
    /// tolerance its terms can hold. Its end, 8192 along, lies 3.05e-5 inside the tangent at its
    /// start; the difference of two numbers near 2^40 loses that, and the arc was read as straight.
    #[test]
    fn a_great_circle_s_chords_carry_the_rounding_of_its_terms() {
        let radius = fmath::powi(2.0, 40);
        let turn = fmath::powi(2.0, -27);
        let centre = scx_num::frame::Frame::new(
            Point3::new(-radius, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let radius_mm = scx_num::units::Length::from_mm(radius);
        let arc = Curve::Circle(scx_curve::Circle::new(centre, radius_mm, Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, turn).unwrap();
        assert!(paid(|m| Bow::along(&arc, over, 5e-6, m)).is_none());
        // the true points, no term of them near the radius
        let on = |t: f64| {
            let half = fmath::sin(0.5 * t);
            Point3::new(-2.0 * radius * half * half, radius * fmath::sin(t), 0.0)
        };
        let bow = paid(|m| Bow::along(&arc, over, 1.0, m)).expect("chords");
        assert!(bow.sag > 3e-5, "{bow:?}");
        for i in 0..=64 {
            let p = on(turn * f64::from(i) / 64.0);
            let near = bow
                .points
                .chunks(2)
                .any(|c| off_segment(p.to_array().map(Ivl::from), [c[0], c[1]]) <= bow.sag + 1e-9);
            assert!(near, "{p:?} {bow:?}");
        }
    }

    /// Row `PF7662`: an arc of radius 20 in a plane that leans to all three axes is read on it in one
    /// piece, its exact spline in one a knot span; on a plane turned 1e-3 about the arc's
    /// tangent, both leave it.
    #[test]
    fn a_side_edge_in_a_leaning_plane_is_read_in_few_pieces() {
        let out = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
        let x = Vec3::new(3.0, 0.0, -1.0).normalized().unwrap().as_vec();
        let frame = scx_num::frame::Frame::new(Point3::new(7.0, -3.0, 5.0), out, x).unwrap();
        let radius = scx_num::units::Length::from_mm(20.0);
        let arc = Curve::Circle(scx_curve::Circle::new(frame, radius, Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 1.5).unwrap();
        let net = Curve::Nurbs(arc.nurbs_over(over).unwrap().into());
        let tangent = Vec3::from(arc.tangent_dir(0.0, Approach::Above).unwrap());
        let tilted = (out + out.cross(tangent) * 1e-3)
            .normalized()
            .unwrap()
            .as_vec();
        // a unit a piece, and on the net one for its points and one for its knots
        for (curve, most) in [(&arc, 1), (&net, 2 + 2)] {
            for (n, want) in [(out, Reading::Holds), (tilted, Reading::Fails)] {
                let r = Reach {
                    o: arc.point(0.0),
                    out: n,
                    ..reach(40.0)
                };
                let mut budget = Budget::unlimited();
                let got = stays_on(curve, over, r, &mut budget, &Stop::new()).unwrap();
                assert_eq!(got, want, "{curve:?}");
                if want == Reading::Holds {
                    let few = stays_on(curve, over, r, &mut Budget::new(most), &Stop::new());
                    assert_eq!(few.ok(), Some(want), "{curve:?}");
                }
            }
        }
    }

    /// Row `PF7662`: an end with two side edges is a ledge along the one that is proved, whichever is
    /// read first and whatever the other's read: here the arc an upright stands on, and the lower
    /// round's edge on the end wall, which falls away from the flat.
    #[test]
    fn a_ledge_along_one_side_edge_is_the_end_s_in_either_order() {
        use crate::corner::missed_side_halts::{nearest, stood_on_a_round};
        use crate::{BlendAsk, Size};
        use scx_num::units::Length;
        let doc = scx_brep::Document::default();
        for nets in [false, true] {
            let b = stood_on_a_round(doc, nets);
            let e = nearest(&b, Point3::new(38.0, 304.0_f64.sqrt(), 5.0));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let tol = b.resolution().approx();
            let plan = crate::plan::plan(&b, &[ask], tol, &mut budget, &stop).unwrap();
            let edge = b.edge(e).unwrap();
            let v = [edge.start(), edge.end()]
                .into_iter()
                .find(|v| v.point().z.abs() < 1e-6)
                .unwrap()
                .id();
            let others = plan.corner(v).unwrap().others().to_vec();
            let (face, supports) = plain_end(&b, e, &others).unwrap();
            let at = End {
                face,
                out: -leaving(&b, e, v).unwrap(),
            };
            let classes: Vec<(EdgeId, Ledge)> = others
                .iter()
                .map(|&y| {
                    let on = |s: &FaceId| b.edge(y).unwrap().fins().any(|f| f.face == *s);
                    let wall = supports.into_iter().find(on).unwrap();
                    let open = tangent_outward_by(&b, wall, v, None, &mut budget, &stop)
                        .unwrap()
                        .unwrap();
                    let side = (y, open, true);
                    let class = class_along(&b, &plan, (v, e), at, side, &mut budget, &stop);
                    (y, class.unwrap().0)
                })
                .collect();
            let [(p, one), (q, two)] = classes[..] else {
                panic!("{classes:?}");
            };
            let proved =
                |y: EdgeId, l: Ledge| matches!(l, Ledge::On(f, j, _) if f == face && j == y);
            assert!(proved(p, one) != proved(q, two), "nets {nets}: {classes:?}");
            let ledge = if proved(p, one) { one } else { two };
            for class in [one.or(two), two.or(one), plan.ledge(v, e)] {
                assert_eq!(class, ledge, "nets {nets}");
            }
            for other in [Ledge::Not, Ledge::Turns, Ledge::Open(face)] {
                assert_eq!([ledge.or(other), other.or(ledge)], [ledge; 2]);
                let open = Ledge::Open(face);
                assert_eq!([open.or(other), other.or(open)], [open; 2]);
            }
        }
    }

    /// Row `PF5973` (review 1320H): the top of a block at `z = 8` runs past its net's cut by 1/128 of the
    /// turn and bows up to 8.001 there. With the knots from `2^34` its uv box stops on the cut, and
    /// a cap's plane at 8.0005, which the bow crosses at (7.879, 4), was proved clear of it; so were
    /// the region of a curved cap and the sweep's box there. The flat top is clear of each, and so is
    /// one whose trims end on the cut: the bow is not its.
    #[test]
    fn a_face_past_its_nets_cut_is_read_to_its_end_however_far_the_knots_are() {
        let z = 8.0005;
        let at = |x: f64, y: f64| Point3::new(x, y, z);
        let (o, feet) = (at(-1.0, -1.0), [at(23.0, -1.0), at(-1.0, 23.0)]);
        let t = Triangle {
            o,
            n: Vec3::Z,
            u: Vec3::X,
            w: Vec3::Y,
            feet,
            tol: 5e-6,
        };
        let h = 0.5_f64.sqrt();
        let region = Footprint {
            rise: [0.0; 2],
            walls: Vec::new(),
            chords: 0,
            o,
            n: Vec3::Z,
            sides: vec![
                (Vec3::X, t.tol),
                (Vec3::Y, t.tol),
                (Vec3::new(-h, -h, 0.0), t.tol - 24.0 * h),
            ],
            bx: Extent3d::hull([o, feet[0], feet[1]]).unwrap(),
            reach: 24.0,
            tol: t.tol,
        };
        let frame = Frame {
            o,
            a: Vec3::Z,
            u: Vec3::X * 24.0,
            w: Vec3::Y * 24.0,
            det: 576.0,
            eps: [t.tol, t.tol / 24.0, t.tol / 24.0],
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            for base in [0.0, fmath::powi(2.0, 34)] {
                for (past, bow) in [(1.0 / 128.0, 1e-3), (1.0 / 128.0, 0.0), (0.0, 1e-3)] {
                    let what = format!("{axis:?} from {base}, past {past}, bow {bow}");
                    let (body, id) =
                        crate::own_plane::tests::passing([8.0; 3], axis, base, past, bow);
                    let f = body.face(id).unwrap();
                    let clear = past * bow == 0.0;
                    assert_eq!(paid(|m| t.clear_over_cells(f, m)), clear, "{what}");
                    assert_eq!(
                        paid(|m| clear_one(f, &t, true, region.bx, m)),
                        clear,
                        "{what}"
                    );
                    assert_eq!(paid(|m| region.clear_of(f, m)), clear, "{what}, region");
                    assert_eq!(frame.face(f, 0.0) == Sweep::Clear, clear, "{what}, sweep");
                    // a round ends on the plane of the flat top where the bow leaves it, else the top is that
                    // plane's own image
                    let mut sides = f.cell_sides();
                    let read = past_plane(
                        f.surface(),
                        whole_uv(f).unwrap(),
                        &mut |c| sides.side_of(c),
                        Reach {
                            o: Point3::new(4.0, 4.0, 8.0),
                            out: Vec3::Z,
                            rho: 6.0,
                            tol: t.tol,
                            moved: Moved::default(),
                        },
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    let own = [Reading::Holds, Reading::Fails][usize::from(clear)];
                    assert_eq!(read, own, "{what}");
                }
            }
        }
    }

    /// Row `PF5973` (t2 1323V): a sheet in the plane through (0, 0, 1) that runs on past the open end of its
    /// net, 4.8e-6 along it, where the last span is 2^-30 long: moved into that plane's frame its points
    /// leave it by more than four times the rounding of the control points, and by no more than is counted.
    #[test]
    fn a_net_moved_past_its_open_end_is_off_by_no_more_than_is_counted() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let (h, u) = (fmath::powi(2.0, -30), fmath::powi(2.0, -31));
        let (x, y) = (fmath::powi(2.0, 21), 1.75 * fmath::powi(2.0, 21));
        let points = [-1.0, 0.0, u]
            .iter()
            .flat_map(|t| [0.0, 1.0].map(|z| [x + 3.0 * t, y + 4.0 * t, z]))
            .collect();
        let net = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0 - h, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(3, 2, points).unwrap(),
                None,
            )
            .unwrap(),
        ));
        let end = 1.0 + 2048.0 * h;
        let o = Point3::new(x, y, 0.0);
        let (moved, _, e) = moved_into(&net, o, Vec3::new(0.6, 0.8, 0.0), Vec3::Z).unwrap();
        let off = moved.point(Point2::new(end, 0.5)).z.abs();
        assert!(off > 3.0 * 4.0 * e, "{off:e} against {e:e}");
        let body = trimmed(&net, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
        let id = body.faces().next().unwrap().id();
        assert_eq!(moved_times(body.face(id).unwrap()), Some(1.0));
        let mut d = body.into_draft();
        for g in d
            .face_mut(id)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            let UseGeom::Pcurve { curve, interval } = &mut g.geom else {
                panic!("a side of the sheet");
            };
            let [a, b] = [interval.min(), interval.max()].map(|t| {
                let p = curve.point(t);
                Point2::new(if p.x > 0.5 { end } else { p.x }, p.y)
            });
            let along = (b - a) * (1.0 / interval.length());
            let line = scx_curve::Line2::new(a - along * interval.min(), along).unwrap();
            *curve = Curve2::Line(line);
        }
        let (body, _) = d.finish(&scx_brep::Document::default()).unwrap();
        let times = moved_times(body.face(id).unwrap()).unwrap();
        assert!(off <= times * e, "{off:e} against {times} of {e:e}");
    }

    /// Row `PF6955`: a net that folds over in its own plane reaches past its edges, onto the triangle
    /// here though every edge is off it and winds about it no time: not read by its edges.
    #[test]
    fn a_net_folded_in_its_own_plane_is_not_read_by_its_edges() {
        let t = tri();
        // the fourth corner drawn back inside the first three: the fold passes it by the diagonal
        let corners = [[[-2.4, -2.4], [-2.4, 7.6]], [[7.6, -2.4], [-0.4, -0.4]]];
        let net = patch(1, 1, |i, j| [corners[i][j][0], 0.0, corners[i][j][1]]);
        let on = net.point(Point2::new(0.6, 0.6));
        assert!(t.holds(t.flat(on)), "{on:?}");
        let body = trimmed(&net, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
        let f = body.faces().next().expect("face");
        assert!(near_plane(f, t.tol).is_some());
        assert!(!t.clear_of_flat_net(f));
        assert!(!t.clear_of(f.surface(), f.uv_box(), 0.0));
    }

    /// Row `PF6955`: a net's edge is read where it runs, not along its chord: one whose chord lies
    /// 0.7 of the tolerance inside the triangle's long side is clear, and is not where it bows in
    /// by 0.45 more, though it is within the tolerance of a line.
    #[test]
    fn a_net_s_edge_bowed_past_the_tolerance_is_not_its_chord() {
        let t = tri();
        let clear = |bow: f64| {
            let net = patch(2, 1, |i, j| {
                let s = [-0.2, 0.5, 1.2][i];
                let inner = 0.7 * t.tol + if i == 1 { 2.0 * bow } else { 0.0 };
                let out = [-inner, 3.0][j] * 0.5_f64.sqrt();
                [2.0 * (1.0 - s) + out, 0.0, 2.0 * s + out]
            });
            let body = trimmed(&net, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
            let f = body.faces().next().expect("face");
            assert!(f.uses().all(|u| is_line(u.edge(), t.tol)), "{bow}");
            t.clear_of_flat_net(f)
        };
        assert!(clear(0.0));
        assert!(!clear(0.45 * t.tol));
    }

    /// The sheet on `net` inside the polygon `at` of its parameters (counter-clockwise), its edges
    /// straight. The image of the edge from corner `bowed.0` strays from its chord by `bowed.1` at
    /// the middle, and `bounds` are the records of that use and of that edge. The images are
    /// quadratics, or with no edge bowed lines; an edge's own in `given` is
    /// taken instead, a spline whose edge is then its control points taken to the sheet.
    fn straight_edged(
        net: Surface,
        at: &[Point2],
        bowed: Option<(usize, Vec2)>,
        bounds: [Option<f64>; 2],
        given: &[Option<&Curve2>],
    ) -> Brep {
        use scx_brep::{
            Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
            VertexRecord,
        };
        use scx_curve::{Curve, Line, Line2};
        use scx_num::cert::{Basis, Recorded};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::{Accuracy, Length};
        use scx_nurbs::{KnotVector, NurbsCurve};
        use std::sync::Arc;
        let recorded = |mm: f64| {
            Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                basis: Basis::Measured,
            })
        };
        let mut d = Draft::new();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs: Vec<_> = at
            .iter()
            .map(|&p| d.add_vertex(VertexRecord::new(net.point(p))).unwrap())
            .collect();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let mut uses = Vec::new();
        for (a, &p) in at.iter().enumerate() {
            let b = (a + 1) % at.len();
            let q = at[b];
            let (from, to) = (net.point(p), net.point(q));
            let own = given.get(a).copied().flatten();
            let straight = match own {
                Some(Curve2::Nurbs(n)) => {
                    let lift = |&[u, v]: &[f64; 2]| net.point(Point2::new(u, v)).to_array();
                    let points = n.points().iter().map(lift).collect();
                    let weights = n.weights().map(<[f64]>::to_vec);
                    let c = NurbsCurve::new(n.knot_vector().clone(), points, weights);
                    Curve::Nurbs(Arc::new(c.unwrap()))
                }
                _ => Curve::Line(Line::new(from, to - from).unwrap()),
            };
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: straight,
                    interval: over,
                },
                [vs[a], vs[b]],
            );
            let mut of = [None; 2];
            let image = if let Some(c) = own {
                c.clone()
            } else if let Some((at, by)) = bowed {
                let mut mid = p + (q - p) * 0.5;
                if a == at {
                    mid += by * 2.0;
                    of = bounds;
                }
                let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let points = vec![p.to_array(), mid.to_array(), q.to_array()];
                Curve2::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
            } else {
                Curve2::Line(Line2::through(p, q).unwrap())
            };
            let [of_use, of_edge] = of;
            g.accuracy = of_edge.map(recorded);
            let mut u = EdgeUse::new(
                d.add_edge(g).unwrap(),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: image,
                    interval: over,
                },
            );
            u.bound = of_use.map(recorded);
            uses.push(u);
        }
        d.add_face(FaceRecord::new(
            net,
            [outer, outer],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// The sheet on the net `x = 0.5` between `y = -0.5` and `y = top`, `z` from 0.25 to 1. Its
    /// edge at `top` is straight; that edge's image on the net bows from it by `bow` at the
    /// middle, up in `y`. `bounds` are the records of that use and of that edge.
    fn bowed_image(top: f64, bow: f64, bounds: [Option<f64>; 2]) -> Brep {
        let net = patch(1, 1, |i, j| [0.5, [-1.0, 1.0][i], [0.0, 2.0][j]]);
        let at = [(-0.5, 0.25), (top, 0.25), (top, 1.0), (-0.5, 1.0)]
            .map(|(y, z)| Point2::new(0.5 * (y + 1.0), 0.5 * z));
        straight_edged(net, &at, Some((1, Vec2::new(0.5 * bow, 0.0))), bounds, &[])
    }

    /// Row `PF6955`: a net's trim is its uses' images, not its edges' curves. The net `x = 0.5`
    /// crosses the triangle along `y = 0`; the face's straight edge runs 0.3 of the tolerance
    /// short of that and its image bows 0.15 past it. It is not clear, whichever record states
    /// the bow; it is where the edge is exact, or as far off as the records together ask.
    #[test]
    fn a_net_s_trim_is_read_where_its_images_run_whichever_record_holds_them() {
        let t = tri();
        let bx = Extent3d::hull([t.o, t.feet[0], t.feet[1]]).expect("box");
        let clear = |top: f64, bow: f64, bounds: [Option<f64>; 2]| {
            let body = bowed_image(
                top * t.tol,
                bow * t.tol,
                bounds.map(|b| b.map(|b| b * t.tol)),
            );
            let f = body.faces().next().expect("face");
            (
                t.clear_of_flat_net(f),
                paid(|m| clear_one(f, &t, true, bx, m)),
            )
        };
        assert_eq!(clear(-0.3, 0.0, [None; 2]), (true, true));
        for bounds in [
            [Some(0.45), Some(0.45)],
            [Some(0.45), Some(0.1)],
            [Some(0.45), None],
            [None, Some(0.45)],
            [Some(0.25), Some(0.2)],
            [Some(0.2), Some(0.25)],
        ] {
            assert_eq!(clear(-0.3, 0.45, bounds), (false, false), "{bounds:?}");
        }
        for bounds in [
            [Some(0.45), None],
            [None, Some(0.45)],
            [Some(0.25), Some(0.2)],
        ] {
            assert!(clear(-0.6, 0.45, bounds).0, "{bounds:?}");
        }
    }

    /// Row `PF6955`: how far a face's box may leave its net's domain is not a part of how far the
    /// domain lies from the parameters' origin.
    #[test]
    fn a_box_off_a_net_s_domain_is_off_it_wherever_the_domain_lies() {
        for a in [0.0, FAR] {
            let s = roof(a, &[0.5], 1.0);
            let over = |x0: f64, x1: f64| {
                in_domain(&s, Extent2d::from_bounds(a + x0, 0.0, a + x1, 1.0).unwrap())
            };
            assert!(over(0.0, 1.0) && over(0.25, 0.5), "{a}");
            assert!(
                !over(-0.5, 1.0) && !over(0.0, 1.5) && !over(1.25, 1.5),
                "{a}"
            );
        }
    }

    /// t2 1281P: a weighted net at `2^32` whose points, divided and rounded, are 4.77e-6 off its
    /// tangent plane, and whose last stored numerator is 5.09e-6 off it over its weight. It is not
    /// within 5e-6; flat there, or the same net near the origin, it is.
    #[test]
    fn a_weighted_net_is_read_by_its_stored_numerators() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let rise = 5.0 * fmath::powi(2.0, -20);
        let far = fmath::powi(2.0, 32);
        for (z, rise, on) in [(far, rise, false), (far, 0.0, true), (0.0, rise, true)] {
            let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = [(0.0, z), (0.5, z), (1.0, z + rise)]
                .iter()
                .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
                .collect();
            let weights = vec![1.0, 1.0, 1.0, 1.0, 1.5, 1.5];
            let points = Net::new(3, 2, points).unwrap();
            let weights = Net::new(3, 2, weights).unwrap();
            let s = Surface::from(NurbsSurface::new(us, vs, points, Some(weights)).unwrap());
            let plane = (Point3::new(0.0, 0.0, z), Vec3::Z);
            assert_eq!(
                scx_surface::net_on_plane(&s, [Ivl::new(0.0, 1.0); 2], plane, 5e-6),
                on,
                "{z} {rise}"
            );
        }
    }

    /// A parameter whose own spacing is `2^-22`.
    const FAR: f64 = 1_073_741_824.0;

    /// The net flat to `x = 0.5` and from there up by `rise` per unit of `x`, `x` from 0 to 1 at the
    /// parameters `a` to `a + 1`, with a knot at each of `knots` (from `a`).
    fn roof(a: f64, knots: &[f64], rise: f64) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let xs: Vec<f64> = [0.0]
            .into_iter()
            .chain(knots.iter().copied())
            .chain([1.0])
            .collect();
        let us = [0.0]
            .into_iter()
            .chain(xs.iter().copied())
            .chain([1.0])
            .map(|x| a + x)
            .collect();
        let u = KnotVector::new(1, us).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |x: f64, y: f64| [x, y, rise * (x - 0.5).max(0.0)];
        let net = xs.iter().flat_map(|&x| [at(x, 0.0), at(x, 1.0)]).collect();
        Surface::from(NurbsSurface::new(u, v, Net::new(xs.len(), 2, net).unwrap(), None).unwrap())
    }

    /// The normal of the net `s` at the first corner of the sheet inside `outer`, its trim drawn
    /// by lines or by quadratics.
    fn first_corner(s: &Surface, outer: &[Point2], lines: bool) -> Option<Vec3> {
        let bowed = (!lines).then_some((0, Vec2::new(0.0, 0.0)));
        corner_normal(
            s,
            outer[0],
            &straight_edged(s.clone(), outer, bowed, [None; 2], &[]),
        )
    }

    /// The normal of the net `s` of `body`'s one face at its corner at `at`.
    fn corner_normal(s: &Surface, at: Point2, body: &Brep) -> Option<Vec3> {
        let at = s.point(at);
        let v = body
            .vertices()
            .find(|v| v.point().distance(at) < 1e-9)
            .expect("the corner")
            .id();
        corner::net_normal_at(body.faces().next().expect("face"), s, v)
    }

    /// Row `PF6955`: a side that leaves the corner off the crease enters the quarter past it however
    /// small its angle in the parameters, which their scales make as small as they like: the roof
    /// 64 long, its other parameter 0 to `h`, and a face whose last side leaves the crease by
    /// `2^-21` over all of `h`, 3e-5 mm on the other side. Along the crease it stays on one side.
    #[test]
    fn a_side_off_a_crease_by_any_angle_enters_the_quarter_past_it() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        for a in [0.0, FAR] {
            for h in [1.0, 1024.0] {
                let u = KnotVector::new(1, vec![a, a, a + 0.5, a + 1.0, a + 1.0]).unwrap();
                let v = KnotVector::new(1, vec![0.0, 0.0, h, h]).unwrap();
                // `turned`: 1, or -1 for the roof and the face mirrored in the crease
                let read = |off: f64, turned: f64| {
                    let rise = |x: f64| 64.0 * (turned * (x - 0.5)).max(0.0);
                    let net = [0.0, 0.5, 1.0_f64]
                        .iter()
                        .flat_map(|&x| [0.0, 1.0].map(|y| [64.0 * x, y, rise(x)]))
                        .collect();
                    let net = Net::new(3, 2, net).unwrap();
                    let s =
                        Surface::from(NurbsSurface::new(u.clone(), v.clone(), net, None).unwrap());
                    let mut outer = vec![[0.0, 0.0], [0.5, 0.0], [0.0, 0.5], [-off, 1.0]];
                    if off == 0.0 {
                        outer.remove(2);
                    }
                    if turned < 0.0 {
                        outer[1..].reverse();
                    }
                    let outer: Vec<_> = outer
                        .iter()
                        .map(|[x, y]| Point2::new(a + 0.5 + turned * x, h * y))
                        .collect();
                    // a quadratic's own rounding out there is past what a sheet this long takes
                    let drawn: &[bool] = if a == 0.0 { &[true, false] } else { &[true] };
                    drawn
                        .iter()
                        .map(|&lines| first_corner(&s, &outer, lines))
                        .collect::<Vec<_>>()
                };
                let off = 1.0 / 2_097_152.0;
                for turned in [1.0, -1.0] {
                    let of = format!("{a}, {h}, {turned}");
                    assert!(read(off, turned).iter().all(Option::is_none), "{of}");
                    let one = Vec3::new(-turned, 0.0, 1.0) * 0.5_f64.sqrt();
                    // along the crease all the way
                    for n in read(0.0, turned) {
                        assert!(n.is_some_and(|n| (n - one).length() < 1e-12), "{of}: {n:?}");
                    }
                }
            }
        }
    }

    /// Row `PF6955` (t2 1227E): the roof level to `u = k` and up from there, and the face right of
    /// the crease whose last side is a rational trim of points all on it. With `k` the double 0.1
    /// the trim is stored short of the crease, on the level side: no one normal. With 0.125 it is
    /// on the crease, and the normal is the slope's.
    #[test]
    fn a_rational_side_stored_off_the_crease_its_points_are_on_gives_no_normal() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        let read = |k: f64| {
            let u = KnotVector::new(1, vec![0.0, 0.0, k, 0.6, 0.6]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64| [0.0, 1.0].map(|y| [x, y, (x - k).max(0.0)]);
            let net = Net::new(3, 2, [0.0, k, 0.6].into_iter().flat_map(at).collect()).unwrap();
            let s = Surface::from(NurbsSurface::new(u, v, net, None).unwrap());
            let outer = [[k, 0.0], [0.6, 0.0], [k, 1.0]].map(|[x, y]| Point2::new(x, y));
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[k, 1.0], [k, 0.2], [k, 0.0]];
            let side = NurbsCurve::new(knots, points, Some(vec![4.0, 2.5, 1.0])).unwrap();
            let side = Curve2::Nurbs(std::sync::Arc::new(side));
            let body = straight_edged(
                s.clone(),
                &outer,
                None,
                [None; 2],
                &[None, None, Some(&side)],
            );
            corner_normal(&s, outer[0], &body)
        };
        assert_eq!(read(0.1), None);
        let slope = Vec3::new(-1.0, 0.0, 1.0) * 0.5_f64.sqrt();
        assert!(read(0.125).is_some_and(|n| (n - slope).length() < 1e-12));
    }

    /// Row `PF6955` (t2 1228H): the same roof, and two sides that both leave the crease to the right
    /// at their corner, as rational trims whose ends there are computed on it: `2.5 k` over 2.5.
    /// With `k` the double 0.1 both are stored `2^-56` short of `2.5 k`, so they start on the level
    /// side and cross: no one normal, whichever of the two is so and whichever way the face is
    /// run. With 0.125 they start on the crease, and the normal is the slope's.
    #[test]
    fn a_corner_computed_on_a_crease_its_sides_start_short_of_has_no_one_normal() {
        use scx_curve::Line2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        let read = |k: f64, stored: [bool; 2], turned: bool| {
            let u = KnotVector::new(1, vec![0.0, 0.0, k, 0.6, 0.6]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64| [0.0, 1.0].map(|y| [x, y, (x - k).max(0.0)]);
            let net = Net::new(3, 2, [0.0, k, 0.6].into_iter().flat_map(at).collect()).unwrap();
            let s = Surface::from(NurbsSurface::new(u, v, net, None).unwrap());
            // the corner first; `turned`, the face mirrored in the other parameter
            let far = [[0.6, 0.0], [0.2, 1.0]];
            let [a, b] = if turned {
                [[0.15, 0.0], [0.2, 1.0]]
            } else {
                far
            };
            let corner = [k, f64::from(u8::from(turned))];
            let side = |points: [[f64; 2]; 2], w: [f64; 2], rational: bool| {
                let [from, to] = points.map(|[x, y]| Point2::new(x, y));
                if !rational {
                    return Curve2::Line(Line2::through(from, to).unwrap());
                }
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let c = NurbsCurve::new(knots, points.to_vec(), Some(w.to_vec())).unwrap();
                Curve2::Nurbs(std::sync::Arc::new(c))
            };
            let first = side([corner, a], [2.5, 1.0], stored[0]);
            let last = side([b, corner], [1.0, 2.5], stored[1]);
            assert_eq!(first.point(0.0).x, k);
            assert_eq!(last.point(1.0).x, k);
            let outer = [corner, a, b].map(|[x, y]| Point2::new(x, y));
            let given = [Some(&first), None, Some(&last)];
            let body = straight_edged(s.clone(), &outer, None, [None; 2], &given);
            corner_normal(&s, outer[0], &body)
        };
        assert_eq!(2.5 * 0.1, 0.25);
        let slope = Vec3::new(-1.0, 0.0, 1.0) * 0.5_f64.sqrt();
        for turned in [false, true] {
            for stored in [[true, true], [true, false], [false, true]] {
                assert_eq!(read(0.1, stored, turned), None, "{stored:?}, {turned}");
                let exact = read(0.125, stored, turned);
                assert!(
                    exact.is_some_and(|n| (n - slope).length() < 1e-12),
                    "{stored:?}, {turned}: {exact:?}"
                );
            }
        }
    }

    /// Row `PF6955`: a net's normal at a corner of a face on both sides of a crease of the net is
    /// none, however little of the face lies past it, and on one side it is that side's: wherever
    /// the parameters lie, and with another knot beside the crease.
    #[test]
    fn a_corner_across_a_crease_of_its_net_has_no_one_normal() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let slant = Vec3::new(-1.0, 0.0, 1.0) * 0.5_f64.sqrt();
        let near = |n: Option<Vec3>, m: Vec3| n.is_some_and(|n| (n - m).length() < 1e-12);
        let beside = 1.0 / 1024.0;
        for a in [0.0, FAR] {
            for knots in [
                &[0.5][..],
                &[0.5 - beside, 0.5],
                &[0.5, 0.5 + beside],
                &[0.5 - beside, 0.5, 0.5 + beside],
            ] {
                // the normal at the first corner of `outer`
                let read = |rise: f64, outer: &[[f64; 2]]| {
                    let s = roof(a, knots, rise);
                    let outer: Vec<_> = outer.iter().map(|p| Point2::new(a + p[0], p[1])).collect();
                    [true, false].map(|lines| first_corner(&s, &outer, lines))
                };
                let of = format!("{a}, {knots:?}");
                // the wedge mostly right of the crease, and mostly left of it; a corner where the far
                // side crosses the crease keeps every edge straight
                let right = [[0.5, 0.0], [1.0, 0.1], [0.5, 0.85], [0.4, 1.0]];
                let left = [[0.5, 0.0], [0.6, 1.0], [0.5, 0.85], [0.0, 0.1]];
                for across in [&right[..], &left[..]] {
                    assert_eq!(read(1.0, across), [None; 2], "{of}, {across:?}");
                    assert!(
                        read(0.0, across).iter().all(|&n| near(n, up)),
                        "{of}, {across:?}"
                    );
                }
                // all of it on one side, with a side along the crease and without, and with the
                // corner a hair off the crease
                let hair = 1.0 / 65_536.0;
                for (what, outer, n) in [
                    ("along", [[0.5, 0.0], [1.0, 0.0], [0.5, 1.0]], slant),
                    ("off", [[0.5, 0.0], [1.0, 0.1], [0.7, 1.0]], slant),
                    ("left", [[0.5, 0.0], [0.5, 1.0], [0.0, 0.0]], up),
                    ("past", [[0.5 + hair, 0.0], [1.0, 0.1], [0.7, 1.0]], slant),
                    ("short", [[0.5 - hair, 0.0], [0.3, 1.0], [0.0, 0.0]], up),
                ] {
                    assert!(
                        read(1.0, &outer).iter().all(|&m| near(m, n)),
                        "{of}, {what}"
                    );
                }
                // nearer than the parameter's rounding the side may not be known: never the other's
                let step = 1.0 / 2_097_152.0;
                for (outer, n) in [
                    ([[0.5 + step, 0.0], [1.0, 0.1], [0.7, 1.0]], slant),
                    ([[0.5 - step, 0.0], [0.3, 1.0], [0.0, 0.0]], up),
                ] {
                    for got in read(1.0, &outer) {
                        assert!(got.is_none() || near(got, n), "{of}, {outer:?}: {got:?}");
                    }
                }
            }
        }
    }

    /// Row `PF13148`: at the foot of a step longer than its plate the plate's flat end closes the
    /// round, on planes and on nets, in whatever order the vertex's edges come. The reading is paid
    /// for: one unit short it is `Exhausted`, and a stop is `Stopped`.
    #[test]
    fn a_flush_overhang_is_read_within_its_grant() {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        let points = [
            [0.0, 0.0, -10.0],
            [30.0, 0.0, -10.0],
            [30.0, 26.0, -10.0],
            [0.0, 26.0, -10.0],
            [0.0, 0.0, 0.0],
            [30.0, 0.0, 0.0],
            [30.0, 14.0, 0.0],
            [0.0, 14.0, 0.0],
            [30.0, 26.0, 0.0],
            [33.0, 14.0, 0.0],
            [33.0, 26.0, 0.0],
            [0.0, 14.0, 8.0],
            [33.0, 14.0, 8.0],
            [33.0, 26.0, 8.0],
            [0.0, 26.0, 8.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z));
        let rings: [&[usize]; 10] = [
            &[0, 3, 2, 1],
            &[0, 1, 5, 4],
            &[1, 2, 8, 6, 5],
            &[4, 5, 6, 7],
            &[7, 6, 9, 12, 11],
            &[6, 8, 10, 9],
            &[9, 10, 13, 12],
            &[11, 12, 13, 14],
            &[3, 14, 13, 10, 8, 2],
            &[0, 4, 7, 11, 14, 3],
        ];
        let doc = Document::default();
        let planes = scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for body in [&planes, &nets] {
            let near =
                |v: VertexId, p: Point3| (body.vertex(v).unwrap().point() - p).length() < 1e-9;
            let v = body.vertices().find(|v| near(v.id(), points[6])).unwrap();
            let other = |e: &scx_brep::Edge<'_>| {
                if e.start().id() == v.id() {
                    e.end().id()
                } else {
                    e.start().id()
                }
            };
            let e = v.edges().find(|e| near(other(e), points[7])).unwrap().id();
            let mut others: Vec<EdgeId> = v
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&x| x != e)
                .collect();
            let fins: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
            for _ in 0..others.len() {
                others.rotate_left(1);
                for supports in [[fins[0], fins[1]], [fins[1], fins[0]]] {
                    let read = |budget: &mut Budget, stop: &Stop| {
                        held_at_overhang(
                            body,
                            (v.id(), e, Bend::Concave),
                            &others,
                            supports,
                            false,
                            budget,
                            stop,
                        )
                    };
                    let least = (0..64)
                        .find(|&n| read(&mut Budget::new(n), &Stop::new()).is_ok())
                        .unwrap();
                    assert!(least > 0);
                    let got = read(&mut Budget::new(least), &Stop::new()).unwrap();
                    assert!(matches!(got, Overhang::Flat), "{got:?}");
                    let short = read(&mut Budget::new(least - 1), &Stop::new());
                    assert!(matches!(short, Err(PlanError::Exhausted(_))), "{short:?}");
                    let stop = Stop::new();
                    stop.set();
                    let stopped = read(&mut Budget::unlimited(), &stop);
                    assert!(matches!(stopped, Err(PlanError::Stopped)), "{stopped:?}");
                }
            }
        }
    }
}
