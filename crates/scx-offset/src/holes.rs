// Written for solidcorex. Apache-2.0.
//! Plain holes opening on a moved plane, filled before the move and drilled again after it
//! (the pin's #24675, `offset_faces/holes.rs`).
//!
//! **Why.** A hole drilled into a moved plane, or into the round on its rim, follows the
//! plane when the faces around it run on to the plane's new place. Where a narrowing side
//! passes through the hole on the way (a frustum's rounded top raised until the frustum's
//! wall reaches inside the hole), the hole's rim and the plane's outer rim cross, and the
//! round put back on the moved plane runs out at the hole ([`OffsetError::Reblend`]). The
//! part as modelled, the move made before the hole was drilled, is then the body with the
//! hole filled, moved with its rounds following, and drilled again along the same wall from
//! the same floor up past the plane's new place.
//!
//! **When.** As the pin: only after the move refuses, and only for a plain hole: one
//! cylinder wall (its seam may cut it into pieces) about an axis along the moved plane's
//! normal, and one flat floor facing out along that normal below the plane, the floor
//! bounded only by the wall and the wall only by the floor and the faces the hole opens on
//! (the moved plane and the rounds across its tangent edges). Any refusal on the way leaves
//! the move's first refusal standing. This is the pin's own retry, recorded as
//! `Owed::PinRetry` on the result when it builds (RD70).
//!
//! **How.** The blends that follow the moved faces come off ([`crate::blends`]); on the body
//! without them each plain hole is found again and its faces deleted (`scx_local`'s loop
//! drop: the plane's own surface covers the mouth, exact, where the pin fills it with a
//! planar cap it then lays on the plane); where no blend comes off that is the body looked at
//! before, and what was read of it then is not read again; the faces move and the blends go back; each hole
//! is drilled again, from its floor to the plane's new place and on by its radius, by one
//! Boolean difference with a cylinder on the wall's own frame (so the seams agree).
//!
//! The wall is a stored cylinder, or a NURBS or procedural face proved within the body's
//! resolution of one ([`scx_surface::recognize`]; the pin proves a NURBS or swept face one by
//! `analytic_of`, exactly or within its tolerance on a dense grid).

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{Deleted, LocalError, Offsetting};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::bend_holes::{Found, Look, some};
use crate::blends::PIN_TANGENCY_DEG;
use crate::error::OffsetError;
use crate::join::Offset;
use crate::read_nets::OwnSurfaces;
use crate::shell::solid_boolean;
use crate::standing::beside;

/// A plain hole, as found before it is filled: its faces, and the cylinder that drills it
/// again.
#[derive(Debug, Clone)]
pub(crate) struct Hole {
    /// Its wall's pieces and its floor.
    faces: Vec<FaceId>,
    /// The drill's frame: its origin the axis's foot on the floor, its z axis along the
    /// moved plane's outward normal, its x axis the wall's (so the seams agree).
    frame: Frame,
    /// The wall's radius, mm.
    radius: f64,
    /// The floor's depth below the plane, along its normal, mm.
    depth: f64,
    /// The moved plane's distance.
    distance: Length,
}

/// A cylinder wall: a point of its axis, its unit axis, its radius and its frame's x axis.
#[derive(Clone, Copy)]
struct Wall {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    x: Vec3,
}

/// The cylinder wall face `f` lies on (the pin's `cylinder_of`): its own surface, or a NURBS
/// or procedural surface proved within the body's resolution of one over the face's uv box
/// ([`Look::surface`], where the pin proves a NURBS or swept face one by `analytic_of`). `None`
/// for a face on another surface, or where the proof fails.
///
/// # Errors
///
/// Stopped or exhausted.
fn wall_of(
    look: &mut Look<'_>,
    f: FaceId,
    budget: &mut Budget,
) -> Result<Option<Wall>, OffsetError> {
    let Some(Surface::Cylinder(c)) = look.surface(f, budget)? else {
        return Ok(None);
    };
    let frame = c.frame();
    Ok(Some(Wall {
        origin: frame.origin(),
        axis: frame.z().as_vec(),
        radius: c.radius().mm(),
        x: frame.x().as_vec(),
    }))
}

/// The cosine of the pin's tangency (`TANGENCY_TOL_DEG`), the limit for parallel axes and
/// normals here as there.
fn cos_tol() -> f64 {
    fmath::cos(PIN_TANGENCY_DEG.to_radians())
}

/// Whether unit vectors `a` and `b` are parallel or opposite within the pin's tangency.
fn parallel(a: Vec3, b: Vec3) -> bool {
    let cos = a.dot(b).abs();
    !cos.is_nan() && cos >= cos_tol()
}

/// Whether `p` and `q` are one cylinder: parallel axes, each origin within `tol` of the
/// other's axis, radii within `tol`.
fn same_wall(p: &Wall, q: &Wall, tol: f64) -> bool {
    if !parallel(p.axis, q.axis) || (p.radius - q.radius).abs() > tol {
        return false;
    }
    let off = q.origin - p.origin;
    let across = off - p.axis * off.dot(p.axis);
    across.length() <= tol
}

/// A plane face's point and outward normal, `None` for any other face.
fn plane(body: &Brep, f: FaceId) -> Option<(Point3, Vec3)> {
    scx_bodyq::outward_plane(body, f)
        .ok()
        .map(|p| (p.point, p.outward))
}

/// The faces a hole may open on beside `moved`: the moved face and the faces across its
/// manifold tangent edges (its rounds).
///
/// # Errors
///
/// Stopped or exhausted.
fn mouth_of(
    look: &mut Look<'_>,
    moved: FaceId,
    budget: &mut Budget,
) -> Result<Vec<FaceId>, OffsetError> {
    let body = look.body;
    let mut mouth = vec![moved];
    let Some(face) = body.face(moved) else {
        return Ok(mouth);
    };
    for (edge, g) in beside(face) {
        let manifold = body.edge(edge).is_some_and(|e| e.fins().count() == 2);
        if manifold && !mouth.contains(&g) && look.tangent(edge, budget)? {
            mouth.push(g);
        }
    }
    Ok(mouth)
}

/// The plain hole whose wall holds `start`, opening on the faces `mouth` of the moved plane
/// `(origin, normal)`, or `None` for anything else (a boss, a groove, a pocket of another
/// shape, a hole across the plane or not along its normal).
fn hole_from(
    look: &mut Look<'_>,
    start: FaceId,
    mouth: &[FaceId],
    (origin, normal): (Point3, Vec3),
    distance: Length,
    budget: &mut Budget,
) -> Found<Hole> {
    let body = look.body;
    let tol = body.resolution().xsect().mm();
    let wall = some(wall_of(look, start, budget)?)?;
    if !parallel(wall.axis, normal) {
        return Err(None);
    }
    let mut pieces = vec![start];
    let mut floor: Option<(FaceId, Point3)> = None;
    let mut ii = 0usize;
    while let Some(&f) = pieces.get(ii) {
        ii += 1;
        for u in some(body.face(f))?.uses() {
            let e = u.edge();
            let mut across = e.fins().map(|n| n.face).filter(|&g| g != f);
            let Some(g) = across.next() else {
                // the wall's own seam
                continue;
            };
            if across.next().is_some() {
                return Err(None);
            }
            if pieces.contains(&g) || mouth.contains(&g) {
                continue;
            }
            if let Some(other) = wall_of(look, g, budget)? {
                if same_wall(&wall, &other, tol) {
                    pieces.push(g);
                    continue;
                }
                return Err(None);
            }
            match (floor, plane(body, g)) {
                (Some((had, _)), _) if had == g => {}
                (None, Some((at, up))) if up.dot(normal) >= cos_tol() => floor = Some((g, at)),
                _ => return Err(None),
            }
        }
    }
    let (floor, at) = some(floor)?;
    // the floor bounded by the wall alone
    for u in some(body.face(floor))?.uses() {
        let mut across = u.edge().fins().map(|n| n.face).filter(|&g| g != floor);
        match (across.next(), across.next()) {
            (Some(g), None) if pieces.contains(&g) => {}
            _ => return Err(None),
        }
    }
    let depth = normal.dot(origin - at);
    if depth.is_nan() || depth <= tol {
        return Err(None);
    }
    // the drill's frame: its origin the axis's foot on the floor, its z axis the plane's
    // outward normal, its x axis the wall's own
    let along = wall.axis.dot(normal);
    let axis = if along < 0.0 {
        wall.axis * -1.0
    } else {
        wall.axis
    };
    let foot = wall.origin + axis * (normal.dot(at - wall.origin) / along.abs());
    let frame = some(Frame::new(foot, axis, wall.x))?;
    let mut faces = pieces;
    faces.push(floor);
    Ok(Hole {
        faces,
        frame,
        radius: wall.radius,
        depth,
        distance,
    })
}

/// The plain holes opening on the asked planes of `asks` or on their rounds, each once.
///
/// **Cost.** On `budget`, the proofs of tangency along the planes' edges, and the nets among the faces
/// beside those and among the walls they lead to: each once, and nothing that `look` has read before.
///
/// # Errors
///
/// Stopped or exhausted.
fn plain_holes(
    look: &mut Look<'_>,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Vec<Hole>, OffsetError> {
    let body = look.body;
    let mut holes: Vec<Hole> = Vec::new();
    for &(f, d) in asks {
        let Some(on) = plane(body, f) else { continue };
        let mouth = mouth_of(look, f, budget)?;
        for &m in &mouth {
            let Some(face) = body.face(m) else { continue };
            for (_, g) in beside(face) {
                if mouth.contains(&g) || holes.iter().any(|h| h.faces.contains(&g)) {
                    continue;
                }
                look.stop().check().map_err(|_| OffsetError::Stopped)?;
                match hole_from(look, g, &mouth, on, d, budget) {
                    Ok(hole) => holes.push(hole),
                    Err(None) => {}
                    // no answer about a hole
                    Err(Some(e)) => return Err(e),
                }
            }
        }
    }
    Ok(holes)
}

/// `body` with the plain holes `holes` deleted (the plane's surface run across its mouth);
/// `None` where there is none or one does not come off.
fn filled(
    body: &Brep,
    holes: &[Hole],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Deleted>>, OffsetError> {
    if holes.is_empty() {
        return Ok(None);
    }
    let faces: Vec<FaceId> = holes.iter().flat_map(|h| h.faces.iter().copied()).collect();
    match scx_local::delete_picks_alone(body, &faces, cx) {
        Ok(done) => Ok(Some(done)),
        Err(LocalError::Stopped) => Err(OffsetError::Stopped),
        Err(e) if e.spent() => Err(OffsetError::Local(e)),
        Err(_) => Ok(None),
    }
}

/// Whether a refusal of the move is one the pin retries with the holes filled: any but a
/// stop, the budget ([`OffsetError::spent`], in whatever it is wrapped) or a defect, the
/// offset's own or one of the local operations under it. A foot left hanging is the move's
/// answer, whatever holes there are.
const fn retried(e: &OffsetError) -> bool {
    use crate::error::{BlendWhy, OffsetUnsupported};
    !e.spent()
        && !matches!(
            e,
            OffsetError::Defect(_)
                | OffsetError::Local(LocalError::Defect(_))
                | OffsetError::Unsupported(OffsetUnsupported::Blend {
                    why: BlendWhy::Hanging,
                    ..
                })
        )
}

/// The move of `asks` made again with their plain holes filled, after `first` refused it
/// (module docs); `Err(first)` where it does not build. Stops and the budget are passed on.
///
/// `look` is the one at the body, with what was read of it for the move before. The looks for the holes, here
/// and on the body without its blends, are on one budget. That work is noted as in no report
/// ([`Scratch::unreported`](scx_brep::op::Scratch::unreported)) and the caller's to tell.
pub(crate) fn without_holes(
    look: &mut Look<'_>,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    first: OffsetError,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    // perf: SD151. A refusal with a plain hole runs the move again; where the second attempt
    // refuses where the first did (a hole clear of the round, PF1841), the refused case costs
    // about twice main's (frustum hole x 0.50: 50.2M -> 100.3M instructions).
    if !retried(&first) {
        return Err(first);
    }
    let mut budget = cx.budget();
    let body = look.body;
    let mut holes = |on: &Brep, asks: &[(FaceId, Length)], cx: &mut Cx<'_>| {
        let before = budget.used();
        let found = if core::ptr::eq(on, body) {
            plain_holes(look, asks, &mut budget)
        } else {
            // the blends are off: other faces, on another body
            plain_holes(&mut Look::of_nets(on, cx.stop), asks, &mut budget)
        };
        cx.scratch.note_unreported(budget.used() - before);
        found
    };
    if holes(body, asks, cx)?.is_empty() {
        return Err(first);
    }
    let mut drills: Vec<Hole> = Vec::new();
    let mut fill = |removed: &Brep,
                    rest: &[(FaceId, Length)],
                    cx: &mut Cx<'_>|
     -> Result<Option<Done<Offset>>, OffsetError> {
        drills = holes(removed, rest, cx)?;
        Ok(filled(removed, &drills, cx)?.map(Done::kind))
    };
    let moved = match crate::blends::moved_prepared(body, own, asks, offsetting, &mut fill, cx) {
        Ok(Some(m)) => m,
        Err(e) if e.spent() => return Err(e),
        Ok(None) | Err(_) => return Err(first),
    };
    match drilled(moved, &drills, cx)? {
        Some(done) => {
            // The pin's own retry (`offset_faces_editing`, #24675; RD70), recorded on the result.
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(done)
        }
        None => Err(first),
    }
}

/// `moved` with each hole of `drills` drilled again from its floor to its plane's new place
/// and on by its radius; `None` where a hole would close under the plane or a drill does not
/// leave a closed solid.
fn drilled(
    moved: Done<Offset>,
    drills: &[Hole],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let tol = moved.body.resolution().xsect().mm();
    let mut moved = moved;
    for hole in drills {
        let reach = hole.depth + hole.distance.mm();
        if reach.is_nan() || reach <= tol {
            return Ok(None);
        }
        let drill = match scx_make::cylinder(
            &hole.frame,
            Length::from_mm(hole.radius),
            Length::from_mm(reach + hole.radius),
            cx,
        ) {
            Ok(drill) => drill,
            Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        };
        let cut = match solid_boolean(&moved.body, &drill.body, BooleanOp::Subtract, cx) {
            Ok(cut) => cut,
            Err(scx_boolean::BooleanError::Cancelled) => return Err(OffsetError::Stopped),
            Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted => {
                return Err(OffsetError::Exhausted);
            }
            Err(_) => return Ok(None),
        };
        moved = moved.then(cut.kind());
    }
    Ok(Some(moved))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::op::{PlainCx, Removal, Report, Warning, WarningKind};
    use scx_brep::{Document, Entity};
    use scx_num::budget::Stop;

    use super::*;

    /// A spent budget or a stop is no refusal to fill the holes for, in whatever it is wrapped.
    #[test]
    fn a_spent_move_is_not_made_again_without_its_holes() {
        use scx_blend::InsertError;
        use scx_curve::CurveError;
        use scx_num::budget::Exhausted;
        let ran_out = Exhausted { limit: 7 };
        for e in [
            OffsetError::Exhausted,
            OffsetError::Stopped,
            OffsetError::Local(CurveError::Exhausted(ran_out).into()),
            OffsetError::Local(LocalError::Stopped),
            OffsetError::Reblend(InsertError::Exhausted(ran_out)),
            OffsetError::Reblend(InsertError::Stopped),
            // a defect, not a refusal
            OffsetError::Local(LocalError::Defect(scx_local::LocalDefect::Boundary)),
            // the move's own answer
            crate::blends::unsupported(FaceId::from_raw(1), crate::error::BlendWhy::Hanging),
        ] {
            assert!(!retried(&e), "{e:?}");
        }
        assert!(retried(&OffsetError::Reblend(InsertError::OtherDocument)));
    }

    /// A hole whose wall is a net, in the top of a block: the net is read once and each of the top's edges
    /// asked once whether it is tangent, and nothing again when the holes are filled on the same body. Each limit short of that is spent, and is no hole that isn't there; a
    /// stop is a stop.
    #[test]
    fn a_plain_hole_s_net_is_read_once_on_the_budget() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let size = [10.0; 3].map(Length::from_mm);
        let block = scx_make::block(&Frame::WORLD, size, &mut cx).unwrap().body;
        let at = Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap();
        let (r, h) = (Length::from_mm(1.0), Length::from_mm(5.0));
        let drill = scx_make::cylinder(&at, r, h, &mut cx).unwrap().body;
        let holed = scx_boolean::boolean(&block, &drill, BooleanOp::Subtract, &mut cx).unwrap();
        let of = |which: &dyn Fn(&Surface) -> bool| {
            let mut of = holed.body.faces().filter(|f| which(f.surface()));
            of.next().unwrap().id()
        };
        let wall = of(&|s| matches!(s, Surface::Cylinder(_)));
        let top = of(&|s| matches!(s, Surface::Plane(p) if p.frame().origin().z == 10.0));
        let b = scx_bodyq::nurbs_twin_of(&holed.body, &[wall]).unwrap().body;
        let asks = [(top, Length::from_mm(1.0))];
        let stop = Stop::new();
        let run = |look: &mut Look<'_>, grant: u64| {
            let mut budget = Budget::new(grant);
            let made = plain_holes(look, &asks, &mut budget);
            (made.map(|h| h.len()), budget.used())
        };
        let mut look = Look::of_nets(&b, &stop);
        let (found, whole) = run(&mut look, u64::MAX);
        assert_eq!(found, Ok(1));
        let alone = &mut Budget::unlimited();
        let read = Look::of_nets(&b, &stop).surface(wall, alone).unwrap();
        assert!(matches!(read, Some(Surface::Cylinder(_))), "{read:?}");
        // the rim and the four sides of the top
        for (edge, _) in beside(b.face(top).unwrap()) {
            crate::standing::tangent_within(&b, edge, alone, &stop).unwrap();
        }
        assert_eq!(whole, alone.used());
        assert_eq!(run(&mut look, 0), (Ok(1), 0));
        for grant in 0..whole {
            let (short, _) = run(&mut Look::of_nets(&b, &stop), grant);
            assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {whole}");
        }
        assert_eq!(run(&mut Look::of_nets(&b, &stop), whole), (Ok(1), whole));
        let stopped = Stop::new();
        stopped.set();
        let halted = run(&mut Look::of_nets(&b, &stopped), u64::MAX);
        assert_eq!(halted, (Err(OffsetError::Stopped), 0));
    }

    /// Row PF3482: what the move with the holes filled says reaches the result once the
    /// holes are drilled again. A block "moved" by a step that names a feature it removed,
    /// one hole drilled into its top: the warning stands.
    #[test]
    fn the_moves_warning_survives_the_holes_drilled_again() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = scx_make::block(&f, [10.0; 3].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let named = Warning {
            entity: Entity::Face(FaceId::from_raw(1)),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        };
        let (body, changes) = body.edit().finish(cx.doc).unwrap();
        let mut report = Report::<Offset>::empty(0);
        report.warnings.push(named);
        let moved = Done::new(body, changes, report);
        let hole = Hole {
            faces: Vec::new(),
            frame: Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap(),
            radius: 1.0,
            depth: 3.0,
            distance: Length::ZERO,
        };
        let done = drilled(moved, &[hole], cx).unwrap().unwrap();
        assert_eq!(done.body.faces().len(), 8);
        assert!(done.report.warnings.contains(&named), "{:?}", done.report);
    }

    /// Holes to be drilled again with the stop set: the stop, not a hole that does not fit.
    #[test]
    fn a_stop_while_the_holes_are_drilled_again_is_the_answer() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = Document::default();
        let at = |z: f64| Frame::new(Point3::new(5.0, 5.0, z), Vec3::Z, Vec3::X).unwrap();
        let size = [10.0; 3].map(Length::from_mm);
        let body = scx_make::block(&at(0.0), size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let (body, changes) = body.edit().finish(&doc).unwrap();
        let moved = Done::new(body, changes, Report::<Offset>::empty(0));
        let hole = Hole {
            faces: Vec::new(),
            frame: at(7.0),
            radius: 1.0,
            depth: 3.0,
            distance: Length::ZERO,
        };
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        stop.set();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = drilled(moved, &[hole], &mut cx).unwrap_err();
        assert_eq!(e, OffsetError::Stopped);
    }
}
