// Written for solidcorex. Apache-2.0.
//! A convex chain's end on an end face narrower than its blend (row `PF2702`, beyond the pin,
//! docs/12 `chamfer-notch-past-narrow-end-face`).
//!
//! **The pin** cuts the blend at its end vertex `v` by its end face `E`'s plane carried on
//! (SMLib's Nx1 end on the extended end face). Where `E` is narrower than the blend (a small
//! corner chamfer under a wide chamfer), that plane runs past `E` into the face beyond it, and
//! the blend's cap there notches that face.
//!
//! **Here** the blend runs on across `E` and is capped where `E` ends:
//!
//! - `E` is narrower than the blend where an edge of `E` from `v` along a support `G` of the
//!   blend ends at a vertex `v'` inside the blend's band on `G`. That is, `v'` lies past `v`
//!   along the run-out direction `t` (the edge's tangent at `v`, away from it) by `d > tol`,
//!   and its foot in `v`'s section plane lies on the section's leg from the edge to the foot
//!   on `G`, within `tol` of it, more than `tol` from the edge's line and short of the foot.
//! - `E` faces out along `t`. A wall facing the chain, which the edge runs into (a window's side
//!   under its ceiling), is no end of the part: the material goes on beside it, and a blend run
//!   on past it would notch that material (row `PF6539`). There the pin's cut on `E`'s plane
//!   stands, whatever the size.
//! - The face `F` beyond `E` at `v'` (the one face there that is neither `E` nor `G`) must be
//!   a plane, or curved and sharp to `E`, standing square to `G` or leaning back over it. A
//!   face that bevels `G`'s edge there is another blend ending on `E` (a chamfer of `G`'s next
//!   edge, built before): the two blends meet past `E`, and the pin's cut on `E`'s plane
//!   settles that (rule 3), as the cube's top chamfers past its upright ones are built
//!   (`pin_move_pm1_2c.rs`), and as a round beside a chamfered narrow end is, whose two cuts
//!   share no volume (row `PF8446`).
//! - The body goes on past `E` at `v'`: `F` leaves `E`'s plane there on its outer side, along `F`'s
//!   edge on `G`. Where `F` turns back instead, as an end wall that leans out less above a bend
//!   (#4681), the body is on the inner side of `E`'s plane there, and a cap at `v'` square to `t` would
//!   leave a stub of the edge's corner (rule 3). One flush on `F` is the same end, unless the wall comes out past
//!   `F`'s plane within the section ([`comes_out`]): that wall bends twice, and ends on `E`'s plane too. A step
//!   along the edge past `F` is a still narrower end instead, whose front `F` is.
//! - (1) The cap lies flush on `F` where `F` crosses the run-out. Its plane through
//!   `v'` must stay past `v`'s section plane over the whole section, so it never cuts the
//!   chain's own run before its end: across the section's widest span `s` the plane leans
//!   back by at most `s sqrt(1 - c^2) / c` along `t`, `c = |n . t|`, so it is taken where
//!   `d c >= s sqrt(1 - c^2)`. A face along the run-out (`c = 0`) never caps. The cap lies
//!   flush on `F` and adds no plane of its own.
//! - (2) Otherwise, where the body goes on past `E`, the cap is the plane through `v'` square to `t`: the
//!   blend ends flat where `E` ends (row `PF8133`, the pin's `narrow_end_cap_section`, #33634). A round takes
//!   either cap only past an `E` known to be a plane: a curved end cuts the round itself.
//!   A curved `F` is read by its normal at `v'` and takes this cap alone, where it leaves `E` at
//!   a corner (row `PF8446`): its plane there is no face of the body to lie flush on.
//!   Where `F` stands across the run-out and leans out further than `E`, an end wall that bends, the
//!   finished blend is taken on up `F` from this cap, where a run-on is built there ([`crate::crease::rising`], #3610).
//! - (3) Where no edge of `E` from `v` ends inside the band, neither cap is taken, or the face beyond is not one plane square to `G` or leaning back, the pin's cut on `E`'s plane
//!   stands (the caller's).
//! - `E` is the whole flat wall, in however many faces it lies side by side along `G`: a line in a plane
//!   ends nothing ([`straight_on`], #4597), so `v'` and `F` are read where the last of them ends.
//! - An end that meets another chamfer of the same request across `E`
//!   ([`crate::plan::Earlier::ends`], row `PF7628`) is not read here: the two chamfers are one
//!   corner past `E`, and a cap would leave a stub proud of the other. The pin's cut stands.
//!
//! SolidCraft's `hell_with_a_chamfer` (`tests/hell_chamfer.rs`) takes (2): past its corner
//! chamfer the face at `v'` is the boss's side, along the run-out.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use crate::flat::{Flats, Halt};
use crate::runout::leaving;

/// The cosine past which the face beyond the end face bevels the support (module docs): no
/// more than two unit normals' rounding, so only a face square to the support or leaning back
/// over it is taken.
const BEVEL: f64 = 1e-12;

/// The cap of a blend run on across a narrow end face (module docs).
#[derive(Debug, Clone, Copy)]
pub(crate) struct RunOut {
    /// `v'`, a point of the cap's plane.
    pub(crate) at: Point3,
    /// The cap's unit normal, toward the chain.
    pub(crate) normal: Vec3,
    /// The face whose plane the cap lies on (rule 1), or `None` for the plane square to the
    /// run-out (rule 2).
    pub(crate) on: Option<FaceId>,
}

/// The blend's section where it reaches its end vertex.
pub(crate) struct EndSection {
    /// The end vertex `v` and its point.
    pub(crate) vertex: (VertexId, Point3),
    /// The unit direction the chain runs out in at `v`, away from the edge.
    pub(crate) out: Vec3,
    /// From `v` to each foot of the section there, with the support it lies on.
    pub(crate) feet: [(Vec3, FaceId); 2],
    /// The chain's edge ending at `v`.
    pub(crate) edge: EdgeId,
    /// Whether the section is a round's, which the caller runs on past the whole body.
    pub(crate) round: bool,
}

/// The cap at `sec`'s vertex where the end face `end` is narrower than the blend (module
/// docs, rules 1 and 2); `None` where it is not (rule 3: the caller's cut on `end`'s plane).
///
/// # Errors
///
/// [`BeyondWhy::Read`]: a NURBS face to read as a plane first ([`Flats::plane`]), where the operation
/// `promotes` nets to the planes they are: asked again, the answer is a plane's (row `PF8133`). The budget's
/// and the stop's.
pub(crate) fn run_out(
    body: &Brep,
    sec: &EndSection,
    end: FaceId,
    (flats, promotes): (&Flats, bool),
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<RunOut>, BeyondWhy> {
    let facing = |f: FaceId| {
        flats
            .facing_read(body, f, promotes)
            .map_err(BeyondWhy::Read)
    };
    let (v, pv) = sec.vertex;
    let t = sec.out;
    // a wall the edge runs into (its concave side edge under a convex blend) is no narrow end:
    // the body goes on past it, and the blend is cut on its plane carried on (row PF6539)
    let out = facing(end)?;
    if out.is_some_and(|n| n.dot(t) <= 0.0) {
        return Ok(None);
    }
    // a round is capped past a planar end face alone: a curved one, or a net not read as a
    // plane, cuts it itself, whatever lies past it (row PF8133)
    if sec.round && out.is_none() {
        return Ok(None);
    }
    let square = |w: Vec3| w - t * w.dot(t);
    let [(f0, _), (f1, _)] = sec.feet;
    let s = (f0 - f1).length().max(f0.length()).max(f1.length());
    let Some(vx) = body.vertex(v) else {
        return Ok(None);
    };
    'edges: for e in vx.edges() {
        if e.id() == sec.edge {
            continue;
        }
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if !faces.contains(&end) {
            continue;
        }
        // the leg of the section on the support this edge of `end` runs along
        let Some(&(leg, g)) = sec
            .feet
            .iter()
            .find(|(_, g)| *g != end && faces.contains(g))
        else {
            continue;
        };
        let [a, b] = e.ends();
        let mut far = if a == v { b } else { a };
        // the last face of the flat wall `end` is one of
        let mut wall = end;
        let (d, q) = loop {
            let Some(q) = body.vertex(far).map(scx_brep::Vertex::point) else {
                continue 'edges;
            };
            let d = (q - pv).dot(t);
            if d.is_nan() || d <= tol {
                continue 'edges;
            }
            let (p, w) = (square(q - pv), square(leg));
            let ww = w.dot(w);
            if ww.is_nan() || ww <= 0.0 {
                continue 'edges;
            }
            let lam = p.dot(w) / ww;
            // a far end in line with the blended edge leaves the band no width there
            if !(lam > 0.0 && lam < 1.0 && p.length() > tol && (p - w * lam).length() <= tol) {
                continue 'edges;
            }
            let pay = |n| crate::flat::pay(n, budget, stop);
            match straight_on(body, (wall, g), far, pay)? {
                // (each step goes on along one line, so none comes back)
                Some(on) if on.straight && out.is_some() => {
                    if facing(g)?.is_none() || facing(on.face)?.is_none() {
                        break (d, q);
                    }
                    (wall, far) = (on.face, on.end);
                }
                _ => break (d, q),
            }
        };
        // the faces at v' other than the wall's and `G`
        let mut beyond: Vec<FaceId> = Vec::new();
        for e2 in body.vertex(far).iter().flat_map(|x| x.edges()) {
            for f in e2.fins() {
                if f.face != wall && f.face != g && !beyond.contains(&f.face) {
                    beyond.push(f.face);
                }
            }
            if beyond.len() > 1 {
                return Ok(None);
            }
        }
        // the one face beyond, standing square to `G` or leaning back over it: one
        // that bevels `G`'s edge there (another blend ending on `E`, built before) meets this
        // blend past `E`, which the pin's cut on `E`'s plane settles (rule 3)
        let [f] = beyond.as_slice() else {
            return Ok(None);
        };
        let (plane, Some(ng)) = (facing(*f)?, facing(g)?) else {
            return Ok(None);
        };
        // a curved face beyond is read at v' alone, and only (2) caps past it (row PF8446)
        let curved = || {
            let n = out?;
            curved_normal(body, n, (*f, g), (far, q))
        };
        let Some(nf) = plane.or_else(curved) else {
            return Ok(None);
        };
        if nf.dot(ng) > BEVEL {
            return Ok(None);
        }
        // (1) the body's own face beyond `end` at v', crossing the run-out
        let c = nf.dot(t).abs();
        let on_face = (plane.is_some() && c > 0.0 && d * c >= s * (1.0 - c * c).max(0.0).sqrt())
            .then_some((*f, nf));
        // (3) the body turns back past the wall: what of it is there lies on the inner side of `end`'s plane,
        // which cuts the blend. So it is where `F` would cap it, but the wall comes out past `F` within the section
        if out.is_some_and(|n| !goes_on(body, n, *f, g, far))
            && (on_face.is_none() || {
                let pay = |n| crate::flat::pay(n, budget, stop);
                comes_out(body, (*f, g), (v, far), (t, nf, square(leg)), tol, pay)?
            })
        {
            return Ok(None);
        }
        // (2) otherwise the plane through v' square to the run-out
        let (on, mut normal) = on_face.map_or((None, t), |(f, n)| (Some(f), n));
        if normal.dot(t) > 0.0 {
            normal *= -1.0;
        }
        return Ok(Some(RunOut { at: q, normal, on }));
    }
    Ok(None)
}

/// Whether the end face `end` of the asked `edge` at its vertex `v` runs on past `v` along a
/// face of the edge, by more than `tol`: without it no size of blend is wider than the face
/// ([`run_out`]). The topology and one tangent only, so that most ends are told before their
/// section is read.
pub(crate) fn runs_past(body: &Brep, edge: EdgeId, v: VertexId, end: FaceId, tol: f64) -> bool {
    let (Some(e), Some(vx), Some(d)) = (body.edge(edge), body.vertex(v), leaving(body, edge, v))
    else {
        return false;
    };
    vx.edges().filter(|x| x.id() != edge).any(|x| {
        let on = |f: FaceId| x.fins().any(|u| u.face == f);
        let [a, b] = x.ends();
        on(end)
            && e.fins().any(|u| on(u.face))
            && body
                .vertex(if a == v { b } else { a })
                .is_some_and(|w| (vx.point() - w.point()).dot(d) > tol)
    })
}

/// Whether an end wall comes out past the plane of its face `f` (outward normal `nf`), farther along the support
/// `side` than `far`, where `f` begins, and within the section's width `across` on it. `false` where it comes out
/// along the blended edge, `t`: a narrower end stands there, and `f` is its front. Each edge is read by its ends.
/// `v` is the blended edge's end, and `pay` is asked before each edge is read.
///
/// # Errors
///
/// `pay`'s.
// perf: #4681: three edges at the end of each face beside the section, for a cap on a wall that turns back
fn comes_out<E>(
    body: &Brep,
    (f, side): (FaceId, FaceId),
    (v, far): (VertexId, VertexId),
    (t, nf, across): (Vec3, Vec3, Vec3),
    tol: f64,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let place = |w: VertexId| body.vertex(w).map(scx_brep::Vertex::point);
    let (Some(pv), Some(foot)) = (place(v), place(far)) else {
        return Ok(false);
    };
    // where `f` ends on the support
    let mut end = None;
    for e in body.vertex(far).iter().flat_map(|x| x.edges()) {
        pay(1)?;
        let on = |x: FaceId| e.fins().any(|u| u.face == x);
        if on(f) && on(side) {
            let [a, b] = e.ends();
            end = Some(if a == far { b } else { a });
        }
    }
    let Some(mut at) = end else {
        return Ok(false);
    };
    let mut wall = f;
    // (the side's loop comes back to `v`)
    while at != v && at != far {
        let Some(p) = place(at) else {
            return Ok(false);
        };
        // how far over the section, whose whole width is 1
        let over = |q: Point3| (q - pv).dot(across) / across.dot(across);
        let left = 1.0 - over(p);
        if left.is_nan() || left * across.length() <= tol {
            return Ok(false);
        }
        let Some(on) = straight_on(body, (wall, side), at, &mut pay)? else {
            return Ok(false);
        };
        let Some(q) = place(on.end) else {
            return Ok(false);
        };
        // the edge as far as the section goes
        let (run, wide) = (q - p, over(q) - over(p));
        let run = if wide > left {
            run * (left / wide)
        } else {
            run
        };
        if (p + run - foot).dot(nf) > tol {
            let along = run.cross(t).length() <= crate::crease::SMOOTH * run.length();
            return Ok(!along);
        }
        (wall, at) = (on.face, on.end);
    }
    Ok(false)
}

/// The face past a wall's along a support ([`straight_on`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct On {
    pub(crate) face: FaceId,
    /// The far end of its edge on the support.
    pub(crate) end: VertexId,
    /// Whether that edge goes straight on from the wall's. Two flat faces are then in one plane: they share this
    /// line and the edge between them.
    pub(crate) straight: bool,
}

/// What follows the face `wall` along the face `side` at the corner `far` of both; `None` where other than three
/// edges meet there, or an edge is not read. `pay` is asked before each edge is read.
///
/// # Errors
///
/// `pay`'s.
pub(crate) fn straight_on<E>(
    body: &Brep,
    (wall, side): (FaceId, FaceId),
    far: VertexId,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<On>, E> {
    let (mut back, mut next) = (None, None);
    let mut count = 0_u32;
    for e in body.vertex(far).iter().flat_map(|x| x.edges()) {
        pay(1)?;
        count += 1;
        if count > 3 {
            return Ok(None);
        }
        let on = |f: FaceId| e.fins().any(|u| u.face == f);
        if !on(side) {
            continue;
        }
        let Some(to) = leaving(body, e.id(), far) else {
            return Ok(None);
        };
        if on(wall) {
            back = Some(to);
        } else {
            let [a, b] = e.ends();
            let end = if a == far { b } else { a };
            let face = e.fins().map(|u| u.face).find(|f| *f != side);
            next = face.map(|f| (f, end, to));
        }
    }
    let (Some(back), Some((face, end, to)), 3) = (back, next, count) else {
        return Ok(None);
    };
    let straight = back.dot(to) < 0.0 && back.cross(to).length() <= crate::crease::SMOOTH;
    Ok(Some(On {
        face,
        end,
        straight,
    }))
}

/// The flat faces that go on in the planes of the flat faces an edge of the supports `sides` ends on at `v`, along
/// either support ([`straight_on`]): the rest of its end wall, where lines part it. `flat` tells a flat face, and
/// `pay` is asked before each edge is read.
///
/// # Errors
///
/// `pay`'s.
// perf: #4597: the edges at the end, and three at the end of each face in line
pub(crate) fn rest_of_wall<E>(
    body: &Brep,
    (v, sides): (VertexId, [FaceId; 2]),
    mut flat: impl FnMut(FaceId) -> bool,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let mut rest = Vec::new();
    for e in body.vertex(v).iter().flat_map(|x| x.edges()) {
        pay(1)?;
        let on = |f: FaceId| e.fins().any(|u| u.face == f);
        let Some(side) = sides.into_iter().find(|f| on(*f)) else {
            continue;
        };
        let Some(mut wall) = e.fins().map(|u| u.face).find(|f| !sides.contains(f)) else {
            continue;
        };
        if !flat(side) || !flat(wall) {
            continue;
        }
        let [a, b] = e.ends();
        let mut far = if a == v { b } else { a };
        while let Some(on) = straight_on(body, (wall, side), far, &mut pay)? {
            if !on.straight || !flat(on.face) || on.end == v {
                break;
            }
            rest.push(on.face);
            (wall, far) = (on.face, on.end);
        }
    }
    Ok(rest)
}

/// Whether a convex blend's rail on the face `side`, `foot` from the end `v` of the blended edge square to
/// it, where the edge runs out along `out`, passes the far corner of the end face `end`, and as far as the rail
/// reaches from there flat faces go on in `end`'s plane, or one turns back from it. Nothing of the body stands
/// out of that plane beside the rail then, and the blend ends on it (module docs, rule 3), as where the rail
/// runs out.
///
/// # Errors
///
/// [`BeyondWhy::Read`]: a NURBS face to read as a plane first; the budget's and the stop's.
pub(crate) fn turns_back(
    body: &Brep,
    (v, out, foot): (VertexId, Vec3, Vec3),
    (end, side): (FaceId, FaceId),
    (flats, promotes): (&Flats, bool),
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, BeyondWhy> {
    let Some(vx) = body.vertex(v) else {
        return Ok(false);
    };
    // how deep a point lies from the edge, against the rail's depth
    let deep = foot.length();
    let depth = |w: VertexId| {
        let p = body.vertex(w)?.point();
        Some((p - vx.point()).dot(foot) / deep)
    };
    let mut corner = None;
    for e in vx.edges() {
        crate::flat::pay(1, budget, stop)?;
        let on = |f: FaceId| e.fins().any(|u| u.face == f);
        if on(end) && on(side) {
            let [a, b] = e.ends();
            corner = Some(if a == v { b } else { a });
        }
    }
    let Some(mut far) = corner else {
        return Ok(false);
    };
    let inside = |w: VertexId| depth(w).is_some_and(|d| d > tol && d < deep - tol);
    if !inside(far) {
        return Ok(false);
    }
    let facing = |f: FaceId| {
        flats
            .facing_read(body, f, promotes)
            .map_err(BeyondWhy::Read)
    };
    let mut wall = end;
    loop {
        let pay = |n| crate::flat::pay(n, budget, stop);
        let Some(on) = straight_on(body, (wall, side), far, pay)? else {
            return Ok(false);
        };
        let reaches = depth(on.end).is_some_and(|d| d >= deep - tol);
        if !(reaches || on.straight && inside(on.end)) {
            return Ok(false);
        }
        let (Some(n), Some(_), Some(_)) = (facing(end)?, facing(side)?, facing(on.face)?) else {
            return Ok(false);
        };
        // a wall the edge runs into has the body on past it
        if n.dot(out) <= 0.0 {
            return Ok(false);
        }
        if reaches {
            return Ok(on.straight || !goes_on(body, n, on.face, side, far));
        }
        // (each step goes on along one line, so none comes back)
        (wall, far) = (on.face, on.end);
    }
}

/// Why [`run_out`] or [`turns_back`] does not tell.
#[derive(Debug)]
pub(crate) enum BeyondWhy {
    /// A NURBS face is to be read as a plane first.
    Read(FaceId),
    /// The budget is spent or the call stopped.
    Halt(Halt),
}

impl From<Halt> for BeyondWhy {
    fn from(h: Halt) -> Self {
        Self::Halt(h)
    }
}

/// The outward unit normal at `far`, the point `at`, of the curved face `f` past the end face
/// `end` of normal `n`, by the face's own surface and side: a face rounding the edge of the support
/// `g` is tangent to `g` there, which no edge of it can tell the side of. `None` where it has no one
/// normal there, or unless the body goes on past `end` ([`goes_on`]) round a sharp corner: a face
/// tangent to `end` carries it on.
fn curved_normal(
    body: &Brep,
    n: Vec3,
    (f, g): (FaceId, FaceId),
    (far, at): (VertexId, Point3),
) -> Option<Vec3> {
    let along = body.vertex(far)?.edges().find_map(|e| {
        let on = |x: FaceId| e.fins().any(|u| u.face == x);
        (on(f) && on(g)).then(|| leaving(body, e.id(), far))?
    })?;
    if along.dot(n) <= crate::crease::SMOOTH {
        return None;
    }
    crate::cliff::outward_at(body, f, at).or_else(|| {
        let face = body.face(f)?;
        let up = crate::corner::net_normal_at(face, face.surface(), far)?;
        crate::chain::outward(body, f, up)
    })
}

/// Whether the body goes on past the end face at its vertex `far`, a narrower end beside the
/// blend: the face `f` beyond leaves it there on its outer side, `n`, along its edge on `g`.
fn goes_on(body: &Brep, n: Vec3, f: FaceId, g: FaceId, far: VertexId) -> bool {
    body.vertex(far).iter().flat_map(|v| v.edges()).any(|e| {
        let on = |x: FaceId| e.fins().any(|u| u.face == x);
        on(f)
            && on(g)
            && leaving(body, e.id(), far).is_some_and(|w| w.dot(n) > crate::crease::SMOOTH)
    })
}
