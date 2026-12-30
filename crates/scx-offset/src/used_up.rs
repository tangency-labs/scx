// Written for solidcorex. Apache-2.0.
//! The faces an offset of a body of planes used up on its way, where the winding rule built it
//! (`crate::planar`, row `PF7500`, Brett's D128), and where an empty strip among planes comes off
//! (`crate::lens`): which face closed, how far the move had gone,
//! and what met over it. The winding rule solves the end of the move alone and keeps no
//! distance, so the closing is read from the planes, once the result has no part of the face.
//!
//! **The rule.** Let every plane go its distance at one pace, plane `i` at
//! `n_i . x = h_i + d_i t / D` with `D` the largest distance and `t` how far the move has gone.
//! Inside face `f`'s moving plane the face is where the planes round it leave it, so it lives
//! while some point of its plane keeps to the right side of each:
//!
//! ```text
//! max t  subject to  x on f's plane at t,  +-(n_i . x - h_i - d_i t / D) <= 0  for every i
//! ```
//!
//! a linear programme in the plane's two coordinates and `t`. It is walked from a corner of the
//! face: each step follows an edge of the feasible set on which `t` grows, to the next plane it
//! meets. So `t` grows at every step, no corner comes twice, and the cost is the planes times
//! the corners passed. Where no edge goes on, the face has closed, and the planes that stand
//! there say so: a sum of their rows, none taken less than zero times, is `t` alone
//! ([`sums`]). Where no such sum is found the corner was not made out, and nothing is told.
//! That sum is a check in floating point. It is no proof of closure: what it leaves over, up to
//! [`SUM`], times a way along the plane, is a distance the walk does not look at. Near the end
//! of the move it is taken as far as the face goes ([`walked`]), and what is left there is read from
//! the planes themselves ([`Rest`]). So the walk serves the warning, and where a face is to come off a body it only picks the
//! route ([`shut_among_planes`]); the finished body is what shows it.
//!
//! **Which planes.** Of a convex body all of them: the offset is the meet of the moved
//! half-spaces. Of any other body those across the face's own edges, each on the side the
//! face's corners stand on, for a face whose corners stand on one side of each (a convex one
//! of one loop). Something else of the body may then have cut the face earlier, so how far the
//! move had gone is told only where the result shows the same faces meeting; the face is
//! gone by then either way.
//!
//! **Not stated:** a face whose own neighbours do not close it by the end of the move (another
//! part of the body grew over it), a face that is not convex on a body that is not, and one the
//! winding rule names itself (`FeatureRemoved`).

use scx_brep::op::{Closure, Done, Mm, UsedUp, WarningKind};
use scx_brep::{Brep, Entity, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::between::read;
use crate::error::OffsetError;
use crate::join::Offset;

/// A plane of the body as it cuts the moving plane of the face read: `row . (u, v, t) <= c`.
struct Cut {
    face: FaceId,
    row: Vec3,
    c: f64,
    /// How much nearer the plane is for each unit out of the face's plane.
    lean: f64,
    /// How far `c` may be off ([`height`]).
    doubt: f64,
}

/// How far `q` stands from the plane through `p` with the unit normal `n`, on the side that points to. Both are
/// taken as stored: a plane may be given by a point far off along it, whose rounding is more than what is
/// asked here, and is read exactly then.
// perf: exact only where the plain product may be off by a millionth of the zone at most.
pub(crate) fn height(p: Point3, n: Vec3, q: Point3) -> Ivl {
    let off = 8.0 * f64::EPSILON * (p.to_vec().length() + q.to_vec().length());
    if off > 1e-11 {
        return Expansion::height(p, n, q);
    }
    let h = (q - p).dot(n);
    Ivl::new(h - off, h + off)
}

/// A flat face as the planes beside it cut it: a corner of it, its axes and unit normal, its other corners, and how
/// far it goes itself for each unit of the move.
struct Flat {
    o: Vec3,
    axes: [Vec3; 3],
    corners: Vec<Vec3>,
    own: f64,
}

impl Flat {
    /// The plane of `face` through `p` with the outward normal `m`, that goes `pace` for each unit of the move.
    /// `None` where the corners do not stand on one side of it, within `zone`.
    fn cut(&self, face: FaceId, (p, m): (Point3, Vec3), pace: f64, zone: f64) -> Option<Cut> {
        let over = |q: &Vec3| height(p, m, q.to_point());
        let side = if self.corners.iter().all(|q| over(q).lo <= zone) {
            1.0
        } else if self.corners.iter().all(|q| over(q).hi >= -zone) {
            -1.0
        } else {
            return None;
        };
        let [x, y, n] = self.axes;
        let at = over(&self.o);
        Some(Cut {
            face,
            row: Vec3::new(m.dot(x), m.dot(y), m.dot(n) * self.own - pace) * side,
            c: -0.5 * (at.lo + at.hi) * side,
            lean: m.dot(n) * side,
            doubt: 0.5 * (at.hi - at.lo),
        })
    }
}

impl Cut {
    /// How far `q` stands on the right side.
    fn slack(&self, q: Vec3) -> f64 {
        self.c - self.row.dot(q)
    }
}

/// A direction this near square to a plane runs along it: the rounding of a unit vector's
/// product, with room for the crossed rows it is made of.
const ALONG: f64 = 1e-12;

/// A sum of rows is the one asked for within this, of its length: the rounding of the rows, with
/// room for planes that lean to each other as little as a degree.
const SUM: f64 = 1e-9;

/// The faces of `body` that `done`, its offset by `asks`, has no part of and does not name yet,
/// as the events they closed in.
///
/// # Errors
///
/// As [`End::thin`].
pub(crate) fn closures(
    body: &Brep,
    asks: &[(FaceId, Length)],
    done: &Done<Offset>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Closure>, OffsetError> {
    let faces = &done.changes.faces;
    let named = |f: FaceId| {
        done.report.warnings.iter().any(|w| {
            w.entity == Entity::Face(f) && matches!(w.kind, WarningKind::FeatureRemoved { .. })
        })
    };
    let gone: Vec<Face<'_>> = body
        .faces()
        .filter(|f| faces.kept(f.id()).is_empty() && !named(f.id()))
        .collect();
    let far = farthest(asks);
    if gone.is_empty() || far <= 0.0 {
        return Ok(Vec::new());
    }
    let convex = crate::polygons::convex(body);
    let one = one_distance(asks, far);
    let zone = body.resolution().zone().mm();
    let mut told = true;
    let mut end = End::of(body, asks);
    let mut used = Vec::new();
    for f in gone {
        if let Some(it) = end.closing(f, convex, budget, stop)? {
            told &= convex || done.meet(&it.0).is_some();
            used.push(it);
        }
    }
    let mut out = Closure::events(body, used, zone);
    if !(one && told) {
        for c in &mut out {
            c.after = None;
        }
    }
    Ok(out)
}

/// The largest distance asked.
pub(crate) fn farthest(asks: &[(FaceId, Length)]) -> f64 {
    asks.iter().map(|a| a.1.mm().abs()).fold(0.0, f64::max)
}

/// Whether every plane that moves goes `far`: with several distances, how far the move had
/// gone is no one length.
pub(crate) fn one_distance(asks: &[(FaceId, Length)], far: f64) -> bool {
    asks.iter()
        .all(|a| a.1.mm() == 0.0 || a.1.mm().abs().to_bits() == far.to_bits())
}

/// The tip that the neighbours of a flat face make in its place ([`shut_among_planes`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Tip {
    /// The face's unit normal toward the tip.
    pub(crate) n: Vec3,
    /// The face's height along it at the end of the move.
    pub(crate) height: f64,
    /// 1 where the tip is material, `n` out of the solid; -1 where it is air, a pocket's end
    /// under its floor, `n` into the solid.
    pub(crate) side: f64,
}

/// The tip in place of the flat face `face`, among flat faces, where it is empty at the end of
/// the move: its own neighbours close it, and moved they leave nothing past its moved plane
/// (`crate::lens`, rows `PF7962` and `PF7500`). The first is read with the zone's slack and only
/// finds which planes to ask; the second is read from those planes ([`top_of`]), within `tol`.
/// Both only pick the route. What shows it is the finished body: no face the walls became may
/// stand past the moved plane there, or the offset is refused (`crate::lens`, `tip_clear`). An
/// end between two level walls closes too, but they never meet: nothing takes its place, and
/// what lies behind it goes with it.
// perf: for each flat face at a moved one, a walk over its own neighbours, in every offset.
///
/// # Errors
///
/// As [`End::thin`].
pub(crate) fn shut_among_planes(
    end: &mut End<'_>,
    face: Face<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Tip>, OffsetError> {
    let (body, asks) = (end.body, end.asks);
    let moves = |f: FaceId| asks.iter().any(|a| a.0 == f && a.1.mm() != 0.0);
    if !face
        .uses()
        .flat_map(|u| u.edge().fins())
        .any(|x| moves(x.face))
    {
        return Ok(None);
    }
    let Some((used, _)) = end.closing(face, false, budget, stop)? else {
        return Ok(None);
    };
    let Some((o, out)) = face.outward_flat() else {
        return Ok(None);
    };
    let own = asks
        .iter()
        .find(|a| a.0 == face.id())
        .map_or(0.0, |a| a.1.mm());
    Ok([1.0, -1.0].into_iter().find_map(|side| {
        let n = out * side;
        let height = n.dot(o.to_vec()) + own * side;
        let top = top_of(body, face, &used.met, asks, side)?;
        (top <= height + tol).then_some(Tip { n, height, side })
    }))
}

/// How many vertices are read between two polls of the stop.
const VERTICES: usize = 1024;

/// What the end of a move leaves of a face that would close past it, and of the piece its neighbours
/// would add there, or cut off, by running on over it to where they meet.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Left {
    /// The width of the face, the least of its heights: of a triangle the smallest one, never a side.
    pub(crate) wide: f64,
    /// How far over the face its neighbours meet, at the most along it; without end where they do not.
    pub(crate) high: f64,
    /// How far the move had still to go; none where that is not told.
    pub(crate) way: f64,
}

impl Left {
    /// Whether that stays: the face is `thin` or wider, and the piece over it is not thinner both ways,
    /// over the face and along the move (D190: only what is thinner goes).
    pub(crate) fn stays(self, thin: f64) -> bool {
        self.wide >= thin && self.high.max(self.way) >= thin
    }
}

/// How wide a face with the unit normal `n` is between two neighbours with the normals `m` and `r`, for each
/// unit it lies under their meet: the planes go down from it at their own slopes. `None` where they
/// do not meet over it.
pub(crate) fn spread(n: Vec3, m: Vec3, r: Vec3) -> Option<f64> {
    let e = n.cross(m.cross(r)).normalized()?.as_vec();
    let goes = |m: Vec3| m.dot(n) / m.dot(e);
    let wide = (goes(m) - goes(r)).abs();
    wide.is_finite().then_some(wide)
}

/// The largest `|x|`, `|y|` and `|z|` of the vertices of `body`, each vertex charged.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn farthest_out(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[f64; 3], OffsetError> {
    let mut at = [0.0_f64; 3];
    let mut vertices = body.vertices();
    while vertices.len() > 0 {
        let some = vertices.by_ref().take(VERTICES);
        read(budget, some.len(), stop)?;
        for v in some {
            let p = v.point();
            for (a, c) in at.iter_mut().zip([p.x, p.y, p.z]) {
                *a = a.max(c.abs());
            }
        }
    }
    Ok(at)
}

/// The end of the move of `asks` on `body`, asked of one face after another.
pub(crate) struct End<'a> {
    pub(crate) body: &'a Brep,
    pub(crate) asks: &'a [(FaceId, Length)],
    far: f64,
    /// [`Self::thin`], once read.
    thin: Option<f64>,
}

impl<'a> End<'a> {
    pub(crate) fn of(body: &'a Brep, asks: &'a [(FaceId, Length)]) -> Self {
        Self {
            body,
            asks,
            far: farthest(asks),
            thin: None,
        }
    }

    /// The least width at which what the move leaves of a face stays (D190: only what is thinner goes): the
    /// resolution, less the rounding of the places the body reaches in the direction that rounds most
    /// ([`least_apart_along`]), as a face may be thin any way; the resolution itself where that is not
    /// told. Every vertex is charged, once for the move.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(crate) fn thin(&mut self, budget: &mut Budget, stop: &Stop) -> Result<f64, OffsetError> {
        if let Some(thin) = self.thin {
            return Ok(thin);
        }
        let at @ [x, y, z] = farthest_out(self.body, budget, stop)?.map(|a| a + self.far);
        let res = self.body.resolution();
        let thin = least_apart_along(res, Vec3::new(x, y, z), at).unwrap_or_else(|| res.zone());
        Ok(*self.thin.insert(thin.mm()))
    }
}

/// The height along the flat face `face`'s normal, out of the solid or (`side` -1) into it, up to
/// which the planes of `met`, each moved by its ask, reach, to rounding: the least sum of their
/// distances over the sums of their normals to that side, none taken less than zero times, that
/// are the face's ([`sums`]), all read from a corner of the face, so that where the part lies in
/// space does not count. `None` where there is none, the planes leaving a way up without end, or
/// where the face is not within each of them.
fn top_of(
    body: &Brep,
    face: Face<'_>,
    met: &[FaceId],
    asks: &[(FaceId, Length)],
    side: f64,
) -> Option<f64> {
    let zone = body.resolution().zone().mm();
    let up = face.outward_flat()?.1 * side;
    let from = face.uses().next()?.start().point();
    let mut rows = Vec::with_capacity(met.len());
    let mut ends = Vec::with_capacity(met.len());
    for &f in met {
        let (p, m) = body.face(f)?.outward_flat()?;
        let m = m * side;
        if face
            .uses()
            .any(|u| height(p, m, u.start().point()).lo > zone)
        {
            return None;
        }
        let ask = asks.iter().find(|a| a.0 == f).map_or(0.0, |a| a.1.mm());
        rows.push(m);
        ends.push(ask * side - height(p, m, from).mid());
    }
    sums(&rows, up)
        .map(|sum| {
            sum.iter()
                .filter_map(|&(i, k)| Some(ends.get(i)? * k))
                .sum::<f64>()
        })
        .reduce(f64::min)
        .map(|over| up.dot(from.to_vec()) + over)
}

impl End<'_> {
    /// Where `face` closes and how far the move has gone then; `None` where it does not by the end, what
    /// is left of it there being no thinner than the resolution, or is not read (module docs).
    ///
    /// # Errors
    ///
    /// As [`Self::thin`].
    pub(crate) fn closing(
        &mut self,
        face: Face<'_>,
        convex: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(UsedUp, f64)>, OffsetError> {
        let Some((used, after, rest)) = closing(self.body, face, self.asks, self.far, convex)
        else {
            return Ok(None);
        };
        if let Some(rest) = rest {
            let thin = self.thin(budget, stop)?;
            if rest.stays(self.far, thin, budget, stop)? {
                return Ok(None);
            }
        }
        Ok(Some((used, after)))
    }
}

/// Where `face` closes, how far the move, `far` along at its end, has gone then, and the planes round it,
/// where they may leave something of it at the end. `None` where it does not close within the zone past the
/// end, or is not read (module docs).
fn closing(
    body: &Brep,
    face: Face<'_>,
    asks: &[(FaceId, Length)],
    far: f64,
    convex: bool,
) -> Option<(UsedUp, f64, Option<Rest>)> {
    let zone = body.resolution().zone().mm();
    let asked = |f: FaceId| asks.iter().find(|a| a.0 == f).map(|a| a.1.mm());
    let pace = |f: FaceId| asked(f).unwrap_or(0.0) / far;
    let (_, n) = face.outward_flat()?;
    let corners: Vec<Vec3> = face.uses().map(|u| u.start().point().to_vec()).collect();
    let o = *corners.first()?;
    let hint = if n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let frame = Frame::new(o.to_point(), n, hint)?;
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let own = pace(face.id());
    let flat = Flat {
        o,
        axes: [x, y, n],
        corners,
        own,
    };

    let beside: Vec<FaceId> = if convex {
        body.faces()
            .map(Face::id)
            .filter(|&f| f != face.id())
            .collect()
    } else {
        if face.loops().len() != 1 {
            return None;
        }
        let mut fs: Vec<FaceId> = face
            .uses()
            .flat_map(|u| u.edge().fins().map(|x| x.face))
            .filter(|&f| f != face.id())
            .collect();
        fs.sort_unstable();
        fs.dedup();
        fs
    };
    let mut cuts = Vec::with_capacity(beside.len());
    for f in beside {
        let cut = flat.cut(f, body.face(f)?.outward_flat()?, pace(f), zone)?;
        // A neighbour in the face's own plane bounds it by a line no plane here gives.
        if !convex && hypot(cut.row.x, cut.row.y) <= ALONG {
            return None;
        }
        cuts.push(cut);
    }

    // The corner's own planes stand on it within what the body holds it to, far under the
    // zone; a closing read this much early is no other place.
    let long = flat.corners.iter().map(|c| (*c - o).length());
    let size = long.fold(0.0, f64::max) + far;
    let (top, late) = walked(&cuts, zone * 1e-3, size, far + zone)?;
    let after = top.z;
    let q = middle(&cuts, top, zone);
    let at = o + x * q.x + y * q.y + n * (own * after);
    let met = cuts
        .iter()
        .filter(|c| c.slack(q).abs() <= zone)
        .map(|c| c.face)
        .collect();
    Some((
        UsedUp {
            face: face.id(),
            at: [at.x, at.y, at.z].map(Mm::new),
            met,
            asked: asked(face.id()).filter(|&d| d != 0.0).map(Mm::new),
        },
        after.min(far),
        (late > far).then_some(Rest { cuts, q: top, size }),
    ))
}

/// The planes round a face that closes at `q`, read as [`Cut`]s, to tell what they leave of it. `size` is as
/// far as its corners stand from the origin and the move goes.
struct Rest {
    cuts: Vec<Cut>,
    q: Vec3,
    size: f64,
}

impl Rest {
    /// Whether something of the face stays at the end of the move, `far` along (D190: only what is thinner than
    /// `thin` goes). It goes where it is thinner than that one way across, or where the piece between it and
    /// where its neighbours meet, on the side they close on, is thinner both ways: over the face, and along
    /// the move. All of it is read off the planes where they are then, not off the place they were found
    /// to close at, and every bound is let out by its rounding: in doubt the face stays.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn stays(
        &self,
        far: f64,
        thin: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let face = self.at(far, 0.0, budget, stop)?;
        if face.is_empty() {
            return Ok(false);
        }
        // Between two parallels, one of them along a plane round it, it is the least wide.
        for c in &self.cuts {
            read(budget, face.len(), stop)?;
            let l = hypot(c.row.x, c.row.y);
            let most = face.iter().map(|p| self.room(c, far, 0.0, *p));
            if l > ALONG && most.fold(0.0, f64::max) < thin * l {
                return Ok(false);
            }
        }
        Ok(!self.at(far + thin, 0.0, budget, stop)?.is_empty()
            || !self.at(far, thin, budget, stop)?.is_empty()
                && !self.at(far, -thin, budget, stop)?.is_empty())
    }

    /// How far inside `c` the place `p` along the face from `q` is, `up` over it, with the move `t` along.
    fn room(&self, c: &Cut, t: f64, up: f64, p: Point2) -> f64 {
        let rounding = rounding(self.size, self.q) + c.doubt;
        let on = c.slack(self.q) + c.row.z * (self.q.z - t) - c.lean * up;
        on + rounding - (c.row.x * p.x + c.row.y * p.y)
    }

    /// The corners of what the planes leave there, a convex piece read from `q`; none where nothing is left. The
    /// frame it is cut from is far out of the face.
    // perf: each plane goes over the corners the ones before it leave, each charged.
    fn at(
        &self,
        t: f64,
        up: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Point2>, OffsetError> {
        let b = 8.0 * (self.size + self.q.length());
        let mut face: Vec<Point2> = [[-b, -b], [b, -b], [b, b], [-b, b]]
            .map(|[x, y]| Point2::new(x, y))
            .to_vec();
        for c in &self.cuts {
            read(budget, face.len(), stop)?;
            let rooms: Vec<f64> = face.iter().map(|&p| self.room(c, t, up, p)).collect();
            if rooms.iter().all(|r| *r >= 0.0) {
                continue;
            }
            let mut cut = Vec::with_capacity(face.len() + 1);
            let next = face.iter().zip(&rooms).cycle().skip(1);
            for ((&p, &r), (&to, &s)) in face.iter().zip(&rooms).zip(next) {
                if r >= 0.0 {
                    cut.push(p);
                }
                if (r >= 0.0) != (s >= 0.0) {
                    cut.push(p + (to - p) * (r / (r - s)));
                }
            }
            face = cut;
            if face.is_empty() {
                break;
            }
        }
        Ok(face)
    }
}

/// What the products of the rows round to, for a place `q` on a face as long as `size`.
fn rounding(size: f64, q: Vec3) -> f64 {
    16.0 * f64::EPSILON * (size + q.length())
}

/// The point of the feasible set of `cuts` farthest along `t`, from the origin, a corner of
/// it, and how large `t` may still be at most; `None` where the point is past `end`, or where the planes there
/// do not show that `t` goes no farther. Slacks under `eps` are none for the walk; the most `t` counts them,
/// and how far each constant may be off, as many times as the sum of the rows takes its plane, and what that sum leaves over ([`SUM`]) across a face
/// as long as `size`.
fn walked(cuts: &[Cut], eps: f64, size: f64, end: f64) -> Option<(Vec3, f64)> {
    let mut q = Vec3::ZERO;
    // `t` grows at every step, so no corner comes twice: the bound only stops a walk that
    // rounding keeps going, of a face so thin that its closing is not told.
    for _ in 0..=4 * cuts.len() {
        let tight: Vec<&Cut> = cuts.iter().filter(|c| c.slack(q) <= eps).collect();
        let along = tight
            .iter()
            .enumerate()
            .flat_map(|(i, a)| tight.iter().skip(i + 1).map(move |b| a.row.cross(b.row)))
            .filter_map(|d| {
                let l = d.length();
                (l > ALONG).then(|| d * (d.z.signum() / l))
            })
            .filter(|d| d.z > ALONG && tight.iter().all(|c| c.row.dot(*d) <= ALONG))
            .reduce(|a, b| if b.z > a.z { b } else { a });
        let Some(d) = along else {
            let rows: Vec<Vec3> = tight.iter().map(|c| c.row).collect();
            if q.z > end {
                return None;
            }
            let (mut over, mut room) = (-Vec3::Z, 0.0);
            for (i, k) in sums(&rows, Vec3::Z).next()? {
                let c = tight.get(i)?;
                over += c.row * k;
                room += k * (c.slack(q).max(0.0) + c.doubt + rounding(size, q));
            }
            return Some((q, q.z + room + over.length() * (size + q.length())));
        };
        let step = cuts
            .iter()
            .filter(|c| c.row.dot(d) > ALONG)
            .map(|c| c.slack(q).max(0.0) / c.row.dot(d))
            .reduce(f64::min)?;
        q += d * step;
        if q.z > end {
            return None;
        }
    }
    None
}

/// The ways to make `to` a sum of at most three of `rows`, none taken less than zero times: which,
/// and how many times each. If any sum of them does it, one of at most three does. Were the sum
/// exact, nothing on the right side of the rows (`row . x <= c`) would go farther along `to` than
/// the same sum of the `c`; within [`SUM`] it is a numerical check, and no proof.
fn sums(rows: &[Vec3], to: Vec3) -> impl Iterator<Item = Vec<(usize, f64)>> {
    let shown = move |sum: Vec<(usize, f64)>| {
        let made = sum
            .iter()
            .filter_map(|&(i, k)| Some(*rows.get(i)? * k))
            .fold(Vec3::ZERO, |a, b| a + b);
        let holds = sum.iter().all(|s| s.1 >= 0.0) && (made - to).length() <= SUM * to.length();
        holds.then_some(sum)
    };
    let from = move |k: usize| rows.iter().enumerate().skip(k);
    let pairs = move || from(0).flat_map(move |a| from(a.0 + 1).map(move |b| (a, b)));
    let one = from(0).map(move |(i, a)| vec![(i, a.dot(to) / a.dot(*a))]);
    let two = pairs().map(move |((i, a), (j, b))| {
        let n = a.cross(*b);
        let l = n.dot(n);
        vec![(i, to.cross(*b).dot(n) / l), (j, a.cross(to).dot(n) / l)]
    });
    let three = pairs().flat_map(move |((i, a), (j, b))| {
        from(j + 1).map(move |(k, c)| {
            let det = a.cross(*b).dot(*c);
            vec![
                (i, to.cross(*b).dot(*c) / det),
                (j, a.cross(to).dot(*c) / det),
                (k, a.cross(*b).dot(to) / det),
            ]
        })
    });
    one.chain(two).chain(three).filter_map(shown)
}

/// The middle of the longest line the closed face leaves at `q`, where it closed along one, or
/// `q`: on each plane that meets it there, the stretch every other one leaves.
fn middle(cuts: &[Cut], q: Vec3, zone: f64) -> Vec3 {
    let mut best = (zone, q);
    for a in cuts.iter().filter(|c| c.slack(q).abs() <= zone) {
        let l = hypot(a.row.x, a.row.y);
        if l <= ALONG {
            continue;
        }
        let d = Vec3::new(-a.row.y / l, a.row.x / l, 0.0);
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for c in cuts {
            let (r, s) = (c.row.dot(d), c.slack(q).max(0.0));
            if r > ALONG {
                hi = hi.min(s / r);
            } else if r < -ALONG {
                lo = lo.max(s / r);
            }
        }
        if hi - lo > best.0 && (hi - lo).is_finite() {
            best = (hi - lo, q + d * (0.5 * (lo + hi)));
        }
    }
    best.1
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    fn cut(row: Vec3, c: f64) -> Cut {
        Cut {
            face: FaceId::from_raw(0),
            row,
            c,
            lean: 0.0,
            doubt: 0.0,
        }
    }

    /// Two level walls 2 apart that close at pace 1 each meet at 1, shown by the two alone. One
    /// wall square to the corner bounds nothing, and a corner no plane stands on is not made out.
    #[test]
    fn a_closing_is_told_only_where_the_planes_bound_it() {
        let (x, y, t) = (Vec3::X, Vec3::Y, Vec3::Z);
        let walls = [cut(x + t, 0.0), cut(-x + t, 2.0), cut(y, 0.0), cut(-y, 1.0)];
        let (at, late) = walked(&walls, 1e-9, 3.0, 5.0).unwrap();
        assert!(
            (late - 1.0).abs() < 1e-12 && (at.z - 1.0).abs() < 1e-12 && (at.x + 1.0).abs() < 1e-12
        );
        assert_eq!(walked(&[cut(x, 0.0)], 1e-9, 3.0, 5.0), None);
        assert_eq!(walked(&[cut(x + t, 1.0)], 1e-9, 3.0, 5.0), None);
        let sum = sums(&[x + t, -x + t], t).next().unwrap();
        assert!(sum.iter().all(|s| (s.1 - 0.5).abs() < 1e-12) && sum.len() == 2);
    }

    /// Four walls round a flat top 2 by 2 that all move in by nearly 1, the pair along x leaning in more. At the end
    /// the ridge of the pair along y stands 1.4e-5 over what is left, which is 1.0006e-5 by 1.0211e-5: it stays, though the
    /// closing is found 8e-9 before the pair along x comes to it. With 2e-7 less to go it is 9.6e-6 wide and goes.
    /// Read from either end of the top.
    #[test]
    fn a_wall_that_comes_a_little_later_leaves_the_width_it_does() {
        let up = |a: f64| (1.0 - a * a).sqrt();
        let walls = [
            (Vec3::new(-0.96, 0.0, 1.0), 0.0, 0.28),
            (Vec3::new(0.96, 0.0, 1.0), 2.000_000_008, 0.28),
            (Vec3::new(0.0, -0.94, 1.0), 0.0, up(0.94)),
            (Vec3::new(0.0, 0.94, 1.0), 2.0, up(0.94)),
        ];
        let far_end = Vec3::new(2.000_000_008 / 0.96, 2.0 / 0.94, 0.0);
        for from in [Vec3::ZERO, far_end] {
            let cuts = || -> Vec<Cut> {
                let one = |&(row, c, lean): &(Vec3, f64, f64)| Cut {
                    lean,
                    ..cut(row, c - row.dot(from))
                };
                walls.iter().map(one).collect()
            };
            for (short, stays) in [(4.799e-6, true), (4.6e-6, false)] {
                let far = 1.0 - short;
                let (q, late) = walked(&cuts(), 1e-8, 4.0, far + 1e-5).unwrap();
                assert!(late > far && late < far + 5e-6);
                let (cuts, size) = (cuts(), 4.0);
                let rest = Rest { cuts, q, size };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let left = rest.stays(far, 1e-5, &mut budget, &stop).unwrap();
                assert_eq!(left, stays, "{short} from {from:?}");
            }
        }
    }

    /// A top on a plane at 45 degrees, 4 long, between two level walls and two that lean over it and move in. The
    /// wall planes are stored by a point where they are, or by one 2^40 off along them, where a plain product
    /// loses the last 1e-6 of what is between them. What is left is 1.0638e-5 wide and its ridge 1.47e-5 high, and stays
    /// either way, read from either end; with 1e-6 more to go it is 8.5e-6 wide and goes.
    #[test]
    fn a_plane_stored_by_a_point_far_off_is_read_as_the_plane_it_is() {
        // 2^40
        const FAR: f64 = 1_099_511_627_776.0;
        let h = 0.5_f64.sqrt();
        let (n, along) = (Vec3::new(0.0, h, h), Vec3::new(0.0, h, -h));
        let u = ((1.0 - 0.94 * 0.94) / 2.0_f64).sqrt();
        let b = 2.000_001 / 0.94;
        let ends = [Vec3::ZERO, Vec3::X * b];
        for off in [0.0, FAR] {
            let by = Vec3::new(0.0, off, -off);
            for o in ends {
                for (far, stays) in [(0.999_995_5, true), (0.999_996_5, false)] {
                    let flat = Flat {
                        o,
                        axes: [Vec3::X, along, n],
                        corners: ends.iter().flat_map(|&e| [e, e + along * 4.0]).collect(),
                        own: 0.0,
                    };
                    let planes = [
                        (ends[0] + by, Vec3::new(-0.94, u, u), -1.0),
                        (ends[1] + by, Vec3::new(0.94, u, u), -1.0),
                        (Vec3::ZERO, -along, 0.0),
                        (along * 4.0, along, 0.0),
                    ];
                    let cuts = planes.map(|(p, m, pace)| {
                        flat.cut(FaceId::from_raw(0), (p.to_point(), m), pace, 1e-5)
                    });
                    let cuts: Vec<Cut> = cuts.into_iter().map(Option::unwrap).collect();
                    let (q, late) = walked(&cuts, 1e-8, 6.0, far + 1e-5).unwrap();
                    assert!(late > far);
                    let rest = Rest { cuts, q, size: 6.0 };
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let left = rest.stays(far, 1e-5, &mut budget, &stop).unwrap();
                    assert_eq!(left, stays, "{off:e} from {o:?}, {far}");
                }
            }
        }
        let p = Point3::new(0.0, FAR, -FAR);
        let off = height(p, n, Point3::new(0.0, 2e-5, 0.0));
        assert!(off.lo > 1.414e-5 && off.hi < 1.415e-5, "{off:?}");
    }

    /// A cap of 1,000 sides that closes in a point: what is left of it is told for a charge within the square of the sides,
    /// each grant short of it is a spent budget, and a stop is heard.
    #[test]
    fn a_cap_of_many_sides_is_told_for_its_charge() {
        let k = std::f64::consts::FRAC_1_SQRT_2;
        let side = |i: u32| {
            let (s, c) = scx_num::fmath::sin_cos(std::f64::consts::TAU * f64::from(i) / 1000.0);
            Cut {
                lean: k,
                ..cut(Vec3::new(k * c, k * s, 1.0), 1.0)
            }
        };
        let rest = Rest {
            cuts: (0..1000).map(side).collect(),
            q: Vec3::Z,
            size: 3.0,
        };
        for (left, stays) in [(3e-6, false), (3e-5, true)] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let told = rest.stays(1.0 - left, 1e-5, &mut budget, &stop);
            assert_eq!(told, Ok(stays), "{left}");
            let work = budget.used();
            assert!(work < 4_000_000, "{work}");
            for limit in [0, 3, work / 2, work - 1] {
                let mut short = Budget::new(limit);
                let told = rest.stays(1.0 - left, 1e-5, &mut short, &stop);
                assert_eq!(told, Err(OffsetError::Exhausted), "{limit} of {work}");
                assert!(short.used() <= limit + 1004);
            }
            stop.set();
            let told = rest.stays(1.0 - left, 1e-5, &mut Budget::unlimited(), &stop);
            assert_eq!(told, Err(OffsetError::Stopped));
        }
    }
}
