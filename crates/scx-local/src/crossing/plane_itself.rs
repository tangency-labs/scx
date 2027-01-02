// Written for solidcorex. Apache-2.0.
//! A plane face of one loop that crosses itself once its walls have moved, rebuilt from the
//! loops its stretches close into (row PF4473; the pin's `classify_one_loop`,
//! `chain_orientation` and the one-loop arm of `resolve_crossing_loops_of_face`,
//! solidcraft#16983 and #25013, with fork 1b016ca's `floor_is_cavity` and solidcore#3329's
//! `under_an_opening` on the regions it winds round the other way).
//!
//! A wall top that carries the foot of a tab whose outer face is open: inset, the wall's
//! sides move in and the open face does not, so the top's one loop runs out past the tab's
//! moved side and back, and crosses itself twice. Between the crossings the loop winds round
//! a region the other way, under the opening: there the cavity reaches up through the open
//! face, and the region is the cavity's floor, turned over. The loop may cross itself only
//! once (a fin's side carried past the lip it stands on), or not at all: a lip thinner than
//! the wall turns its top over whole (its edges run the other way, [`crate::replace`]'s
//! inverted edges), and the one loop winds round the face the other way (the pin's inverted
//! faces, solidcraft#16983, which skip `loop_crosses_itself` and resolve a face of no
//! crossings whose one loop winds the other way).
//!
//! 1. **Crossings.** Two uses of the loop that are not neighbours at the point cross where
//!    their lines and circles meet in closed form inside both edges ([`super::carrier_meets`],
//!    as the two-loop case finds them; any other curve by its meetings,
//!    [`super::curve_crossings`]). A meet at a vertex the two uses share is the loop's own
//!    corner; two lines of one carrier apart along it do not meet. A meet at another vertex,
//!    a touch, or a run along leaves the face as it is, for the gate (the pin's
//!    `only_clear_crossings`). Each edge is cut there and the two passes share one vertex
//!    ([`super::cut_at`]).
//! 2. **Chains.** The loop's uses, so cut, are its stretches. A stretch goes on to the next
//!    in the loop, past a crossing to the stretch leaving it on the other pass (the pin's
//!    `classify_one_loop`), so the stretches close into simple chains.
//! 3. **Orientation.** Each chain is read as a region of the plane (the pin's
//!    `chain_orientation`, the sign of its area): counter-clockwise, seen from the face's
//!    front, it bounds the face; clockwise, the face is turned inside out there. A chain
//!    whose region is not proved (it crosses itself, or touches) leaves the face as it is.
//! 4. **Faces.** Each counter-clockwise chain is a face of its own (the pin's one face per
//!    outer loop). A clockwise chain is the cavity's floor, a face on the plane turned over
//!    and bounded by the chain, where it lies under an opening (one of its stretches bounds
//!    an open face: [`Cavity::open`]) and the cavity lies beyond it ([`floor_is_cavity`]).
//!    Where no chain runs counter-clockwise and the one clockwise chain is such a floor, the
//!    face itself becomes the floor: its plane turned over, its loop the chain.
//!
//! **Not built** (the face is left as it is, for the gate to refuse as before): a clockwise
//! chain under no opening of a shell that opens faces (the pin carries its walls on until
//! they meet, `extend_walls_across`, and its merge cuts them), and one whose far side is not
//! cavity (the pin drops it and its merge closes the walls across it): both need the merge.
//! Nor is a face whose loop crosses at a vertex, touches, or runs along itself.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, FaceId, LoopRecord, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{PlanarError, Region, Segment};
use scx_surface::{Plane, Surface};

use super::{
    Crossing, On, Resolved, Stretch, absent, add_derived_face, carrier_meets, combine_done,
    curve_crossings, cut_at, is_carrier, on_edge, segments, stretch_use,
};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::plane_use_pieces;

/// What a shell's cavity is read against: the body offset, its open faces, and the wall.
#[derive(Clone, Copy)]
pub struct Cavity<'a> {
    /// The body the offset is of (the pin's `original`).
    pub original: &'a Brep,
    /// The shell's open faces (none for an offset that opens nothing).
    pub open: &'a BTreeSet<FaceId>,
    /// The wall: the offset's distance, unsigned.
    pub wall: f64,
}

/// Whether edge `e` of `body` runs the other way from its own in `original`: its ends, two
/// vertices, come in the other order (the pin's inverted edge, `trim_points_inverted`, as
/// `crate::replace` turns it).
fn turned_edge(body: &Brep, original: &Brep, e: scx_brep::EdgeId) -> bool {
    let ends = |b: &Brep| {
        b.edge(e).and_then(|x| {
            (x.start().id() != x.end().id()).then(|| {
                (
                    [x.start().id(), x.end().id()],
                    x.end().point() - x.start().point(),
                )
            })
        })
    };
    match (ends(body), ends(original)) {
        (Some((now, run)), Some((was, old))) => now == was && run.dot(old) < 0.0,
        _ => false,
    }
}

/// Whether plane face `f` of one loop has a loop proved to cross itself (the region of its
/// one loop refused as crossing), or one that winds round the other way, clockwise seen from
/// the face's front (the face turned over whole: the pin's inverted face whose loop is
/// `Opposite`).
fn plane_loop_crosses_itself(body: &Brep, f: FaceId) -> bool {
    body.face(f).is_some_and(|face| {
        face.loops().len() == 1
            && matches!(face.surface(), Surface::Plane(_))
            && plane_use_pieces(face, None).is_some_and(|l| {
                let Some(outer) = l.into_iter().next() else {
                    return false;
                };
                let outer: Vec<Segment> = outer.into_iter().flatten().collect();
                match Region::new(outer, Vec::new(), body.resolution()) {
                    Ok(r) => r.outer_reversed(),
                    Err(e) => matches!(e, PlanarError::Crossing { .. }),
                }
            })
    })
}

/// `body` (the offset of `cavity.original`) with each plane face of one loop among `faces`
/// whose loop crosses itself rebuilt from the chains its stretches close into (module docs),
/// one face at a time; `None` when no face is rebuilt. A face of a kind not built is left as
/// it is, for the caller's gate to refuse. One budget pays for all of it, and what is spent is told
/// whatever comes of it: in the report of a body made, else as work no report carries.
///
/// # Errors
///
/// [`LocalError`]: the stop flag, the budget and the draft's defects.
pub fn resolve_plane_loops_crossing_themselves(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cavity: Cavity<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut budget = cx.budget();
    let made = resolved_within(body, faces, cavity, &mut budget, cx);
    super::told(made, budget.used(), cx)
}

/// [`resolve_plane_loops_crossing_themselves`] on `budget`, which alone has the work.
fn resolved_within(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cavity: Cavity<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut made: Option<Done<Resolved>> = None;
    for &f in faces {
        let now = made.as_ref().map_or(body, |d| &d.body);
        if !plane_loop_crosses_itself(now, f) {
            continue;
        }
        let Some(next) = resolve_face(now, f, cavity, budget, cx)? else {
            continue;
        };
        made = Some(combine_done(made, next));
    }
    Ok(made)
}

/// Face `f`'s self-crossing loop rebuilt, or `None` for a kind not built (module docs).
#[allow(clippy::too_many_lines)]
fn resolve_face(
    body: &Brep,
    f: FaceId,
    cavity: Cavity<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let fr = *plane.frame();
    let Some(pieces) = plane_use_pieces(face, None) else {
        return Ok(None);
    };
    let all_uses: Vec<Vec<scx_brep::EdgeId>> = face
        .loops()
        .map(|l| l.uses().map(|u| u.edge().id()).collect())
        .collect();
    let ([lp], [uses]) = (pieces.as_slice(), all_uses.as_slice()) else {
        return Ok(None);
    };
    let stop = cx.stop;
    let curve_of = |e| match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, .. } => Some(curve),
        EdgeShape::Collapsed => None,
    };
    let ends_of = |e| {
        body.edge(e)
            .map_or_else(Vec::new, |x| vec![x.start().id(), x.end().id()])
    };

    // 1. Crossings: every pair of uses of the loop, away from the vertices they share.
    let mut found: Vec<Crossing> = Vec::new();
    for (i, a) in lp.iter().enumerate() {
        for (j, b) in lp.iter().enumerate().skip(i + 1) {
            let (Some(&ea), Some(&eb)) = (uses.get(i), uses.get(j)) else {
                return Ok(None);
            };
            let (Some(ca), Some(cb)) = (curve_of(ea), curve_of(eb)) else {
                return Ok(None);
            };
            let shared: Vec<Point3> = ends_of(ea)
                .into_iter()
                .filter(|v| ends_of(eb).contains(v))
                .filter_map(|v| body.vertex(v).map(scx_brep::Vertex::point))
                .collect();
            let at_shared = |p: Point3| shared.iter().any(|s| s.distance(p) <= zone);
            let meets = match (a.as_slice(), b.as_slice()) {
                ([sa], [sb]) if is_carrier(sa, ca) && is_carrier(sb, cb) => {
                    match carrier_meets((sa, ca), (sb, cb), zone) {
                        Some(meets) => meets,
                        // Two lines of one carrier, end to end at the vertex they share,
                        // meet only there (the pin's single touch at its own corner); with no
                        // vertex shared, apart along it by more than the zone, they do not
                        // meet at all (the pin's intersector finds no point on both).
                        None if collinear_apart(
                            sa,
                            sb,
                            if shared.is_empty() { -zone } else { zone },
                        ) =>
                        {
                            Vec::new()
                        }
                        None => return Ok(None),
                    }
                }
                _ if shared.is_empty() => {
                    let Some(more) = curve_crossings(body, (ea, eb), zone, budget, stop)? else {
                        return Ok(None);
                    };
                    found.extend(more);
                    continue;
                }
                // A spline's or an ellipse's use beside its neighbour: not built.
                _ => return Ok(None),
            };
            for p in meets {
                let at = fr.origin() + fr.x().as_vec() * p.x + fr.y().as_vec() * p.y;
                if at_shared(at) {
                    continue;
                }
                match (
                    on_edge(body, ea, at, zone, budget, stop)?,
                    on_edge(body, eb, at, zone, budget, stop)?,
                ) {
                    (On::Inside(ta), On::Inside(tb)) => found.push(Crossing {
                        at,
                        cuts: [(ea, ta), (eb, tb)],
                    }),
                    (On::Off, _) | (_, On::Off) => {}
                    // At a vertex of the loop: left as it is (the pin's `AtLoopVertex`
                    // under `only_clear_crossings`).
                    _ => return Ok(None),
                }
            }
        }
    }
    // A loop crossing itself fewer than twice is read only on the pin's inverted face (one
    // of its edges turned, [`turned_edge`]): crossing once, or nowhere where it winds round
    // the other way (the face turned over whole, its one loop `Opposite`); elsewhere it is
    // left, as the pin's `loop_crosses_itself` leaves it.
    if found.len() < 2 && !uses.iter().any(|&e| turned_edge(body, cavity.original, e)) {
        return Ok(None);
    }
    let mut draft = body.edit();
    let xs = if found.is_empty() {
        Vec::new()
    } else {
        let Some(xs) = cut_at(&mut draft, &found, budget, stop)? else {
            return Ok(None);
        };
        xs
    };

    // 2. Chains (the pin's `classify_one_loop`).
    let record = draft
        .face(f)
        .ok_or_else(|| absent(f.into()))?
        .record()
        .clone();
    let [lp] = record.loops.as_slice() else {
        return Ok(None);
    };
    let mut st: Vec<Stretch> = Vec::with_capacity(lp.uses.len());
    for u in &lp.uses {
        let g = draft
            .edge(u.edge)
            .ok_or_else(|| absent(u.edge.into()))?
            .geometry();
        st.push(Stretch {
            from: 0,
            edge: u.edge,
            sense: u.sense,
            start: g.start(u.sense),
            end: g.end(u.sense),
        });
    }
    let Some(chains) = chains_of(&st, &xs) else {
        return Ok(None);
    };

    // 3. Orientation (the pin's `chain_orientation`): the chain's region, counter-clockwise
    // or clockwise in the plane's frame.
    let mut kept: Vec<Vec<Stretch>> = Vec::new();
    let mut floors: Vec<Vec<Stretch>> = Vec::new();
    for chain in chains {
        let lp: Vec<Stretch> = chain.iter().filter_map(|&i| st.get(i).cloned()).collect();
        let Some(s) = segments(&draft, &fr, &lp) else {
            return Ok(None);
        };
        let Ok(r) = Region::new(s, Vec::new(), res) else {
            return Ok(None);
        };
        if r.outer_reversed() {
            floors.push(lp);
        } else {
            kept.push(lp);
        }
    }
    if kept.is_empty() && floors.len() != 1 {
        return Ok(None);
    }

    // 4. Faces: each counter-clockwise chain one; each clockwise chain the cavity's floor,
    // turned over, where it lies under an opening and the cavity lies beyond it.
    for lp in &floors {
        let under = cavity.open.is_empty() || under_an_opening(&draft, f, lp, cavity.open);
        let Some(p) = chain_middle(&draft, lp, &fr) else {
            return Ok(None);
        };
        if !under || !floor_is_cavity(body, f, p, &fr, cavity, budget, stop)? {
            return Ok(None);
        }
    }
    let mut written: Vec<FaceId> = vec![f];
    for (k, lp) in kept.iter().enumerate() {
        let loops = vec![LoopRecord::new(lp.iter().map(stretch_use).collect())];
        if k == 0 {
            draft
                .edit_face(f, |rec| rec.loops = loops)
                .ok_or_else(|| absent(f.into()))?;
        } else {
            let Some(new) =
                add_derived_face(&mut draft, record.surface.clone(), record.sides, loops, f)?
            else {
                return Ok(None);
            };
            written.push(new);
        }
    }
    for lp in &floors {
        let Some(turned) = Frame::new(fr.origin(), -fr.z().as_vec(), fr.x().as_vec()) else {
            return Ok(None);
        };
        let loops = vec![LoopRecord::new(lp.iter().map(stretch_use).collect())];
        // The face turned over whole: the floor stays on it.
        if kept.is_empty() {
            draft
                .edit_face(f, |rec| {
                    rec.surface = Surface::Plane(Plane::new(turned));
                    rec.loops = loops;
                })
                .ok_or_else(|| absent(f.into()))?;
            continue;
        }
        let Some(new) = add_derived_face(
            &mut draft,
            Surface::Plane(Plane::new(turned)),
            record.sides,
            loops,
            f,
        )?
        else {
            return Ok(None);
        };
        written.push(new);
    }
    for g in &written {
        draft
            .write_pcurves(*g, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(0))))
}

/// Two line segments of one carrier apart along it: `true` where `b` lies wholly before
/// `a`'s start or past its end, overlapping it by at most `zone` (a positive `zone` lets
/// them share an end, a negative one asks for a gap of at least its size).
fn collinear_apart(a: &Segment, b: &Segment, zone: f64) -> bool {
    let (Segment::Line { start, end }, Segment::Line { start: s2, end: e2 }) = (*a, *b) else {
        return false;
    };
    let d = end - start;
    let len = d.length();
    if len <= zone.abs() {
        return false;
    }
    let u = d * (1.0 / len);
    let along = |p: scx_num::vector2d::Point2| (p - start).dot(u);
    let (lo, hi) = {
        let (x, y) = (along(s2), along(e2));
        (x.min(y), x.max(y))
    };
    // b lies wholly before a's start or wholly past its end.
    hi <= zone || lo >= len - zone
}

/// The loop's stretches `st` closed into simple chains: each goes on to the next in the loop,
/// past a crossing (`xs`) to the stretch leaving it on the other pass (the pin's
/// `classify_one_loop`). `None` where a crossing is not passed twice or a chain does not
/// close on its first stretch (the pin's `StretchUnclassified`).
fn chains_of(st: &[Stretch], xs: &[VertexId]) -> Option<Vec<Vec<usize>>> {
    let n = st.len();
    let mut next: Vec<usize> = Vec::with_capacity(n);
    for (i, s) in st.iter().enumerate() {
        let follower = (i + 1) % n;
        if !xs.contains(&s.end) {
            next.push(follower);
            continue;
        }
        let leaving: Vec<usize> = (0..n)
            .filter(|&j| st.get(j).is_some_and(|t| t.start == s.end))
            .collect();
        let [a, b] = leaving[..] else {
            return None;
        };
        next.push(if a == follower {
            b
        } else if b == follower {
            a
        } else {
            return None;
        });
    }
    let mut done = vec![false; n];
    let mut chains = Vec::new();
    for seed in 0..n {
        if done.get(seed).copied().unwrap_or(true) {
            continue;
        }
        let mut chain = Vec::new();
        let mut i = seed;
        while let Some(slot) = done.get_mut(i)
            && !*slot
        {
            *slot = true;
            chain.push(i);
            i = next.get(i).copied().unwrap_or(n);
        }
        if i != seed {
            return None;
        }
        chains.push(chain);
    }
    Some(chains)
}

/// Whether the region a clockwise chain `lp` of face `f` winds round lies under an opening
/// (the pin's `under_an_opening`): one of its stretches bounds an open face, which does not
/// move with the walls, so the loop runs past the moved side across from it with the cavity
/// reaching through between them.
fn under_an_opening(
    draft: &scx_brep::Draft,
    f: FaceId,
    lp: &[Stretch],
    open: &BTreeSet<FaceId>,
) -> bool {
    lp.iter().any(|s| {
        draft.edge(s.edge).is_some_and(|e| {
            e.fins()
                .any(|fin| fin.face != f && open.contains(&fin.face))
        })
    })
}

/// The middle of the middles of chain `lp`'s stretches, on the plane of frame `fr` (the
/// pin's point of the region in `floor_is_cavity`).
fn chain_middle(draft: &scx_brep::Draft, lp: &[Stretch], fr: &Frame) -> Option<Point3> {
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for s in lp {
        let g = draft.edge(s.edge)?.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return None;
        };
        sum += curve.point(interval.mid()) - Point3::new(0.0, 0.0, 0.0);
    }
    #[allow(clippy::cast_precision_loss)] // a loop's stretch count
    let count = lp.len() as f64;
    let mid = Point3::new(0.0, 0.0, 0.0) + sum * (1.0 / count);
    let n = fr.z().as_vec();
    Some(mid - n * (mid - fr.origin()).dot(n))
}

/// Whether the region of plane face `f` (of `body`, the offset; frame `fr`) a clockwise chain
/// winds round, whose middle is `p`, is the cavity's floor (fork 1b016ca's
/// `floor_is_cavity`): the point a thousandth of the wall beyond `p`, on the side the body's
/// outward normal at the face points to, lies inside the body offset, not within the wall of
/// two closed faces of it on opposite sides (walls crossed, row PF6018), and on the cavity side
/// of every other face of the offset whose wall it lies within (its foot on that face's
/// surface inside the face, nearer than the wall). A face's cavity side is against the
/// outward normal there. A point the classification refuses to place is not taken as cavity:
/// the face is left for the gate.
///
/// # Errors
///
/// [`LocalError`]: the stop flag and the budget.
fn floor_is_cavity(
    body: &Brep,
    f: FaceId,
    p: Point3,
    fr: &Frame,
    cavity: Cavity<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let wall = cavity.wall;
    let n = fr.z().as_vec();
    let Some(sign) = out_side(cavity.original, f)? else {
        return Ok(false);
    };
    let q = p + n * (sign * 1.0e-3 * wall);
    let in_body = match classify_point(cavity.original, q, budget, stop) {
        Ok(PointClass::In(r)) => cavity
            .original
            .region(r)
            .is_some_and(scx_brep::Region::is_solid),
        Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
        Err(e @ BodyqError::Exhausted { .. }) => return Err(LocalDefect::Query(e).into()),
        Ok(_) | Err(_) => false,
    };
    if !in_body {
        return Ok(false);
    }
    // Walls that have crossed leave no cavity: a point within the wall of two closed faces of
    // the original that it lies on opposite sides of (its feet inside them, the ways from them
    // more than a right angle apart) is in both walls, whatever the offset's faces say; there
    // those faces are turned over too and bound nothing (row PF6018: a box 4 x 4.0002 open at
    // its top, shelled 2.1, whose turned walls read as a floor and left a cavity 0.2 x 0.1998
    // wide). One face near (an opening's side) is no crossing.
    let mut ways: Vec<Vec3> = Vec::new();
    for face in cavity.original.faces() {
        if cavity.open.contains(&face.id()) {
            continue;
        }
        let foot = face
            .surface()
            .invert(q, None, None, budget, stop)?
            .into_foot();
        if foot.distance >= wall
            || face.contains_uv(foot.at) != Some(scx_brep::UvSide::Inside)
            || foot.distance <= 0.0
        {
            continue;
        }
        let way = (q - foot.point) * (1.0 / foot.distance);
        if ways.iter().any(|w| w.dot(way) < -0.5) {
            return Ok(false);
        }
        ways.push(way);
    }
    for other in body.faces() {
        let g = other.id();
        if g == f {
            continue;
        }
        let surface = other.surface();
        let foot = surface.invert(q, None, None, budget, stop)?.into_foot();
        if foot.distance >= wall {
            continue;
        }
        if other.contains_uv(foot.at) != Some(scx_brep::UvSide::Inside) {
            continue;
        }
        let Some(normal) = surface.normal(foot.at, [Approach::Above; 2]) else {
            continue;
        };
        let Some(g_sign) = out_side(body, g)? else {
            continue;
        };
        if (q - foot.point).dot(normal.as_vec() * g_sign) >= 0.0 {
            return Ok(false);
        }
    }
    Ok(true)
}
