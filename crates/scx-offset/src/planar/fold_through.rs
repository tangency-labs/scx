// Written for solidcorex. Apache-2.0.
//! A corner that a fold runs straight through (solidcraft#44375).
//!
//! Two walls meet in an inside corner, and the roof over them folds along a line straight through its top. The face
//! on the far side of the fold passes the corner with a straight angle, and what is on the wall's side of it is two
//! pieces of one plane, so five faces meet there: a wall, one piece, the far face, the other piece, the other wall.
//!
//! The planes at the corner are four: the two walls', the near one and the far one. Moved, they part it in one of two
//! ways. What is outside the walls is a wedge whose tip was on the fold and whose sides run off on the near side.
//!
//! - **The tip has gone over the fold.** Both sides of the wedge cut the fold, each at a corner of its own. The walls
//!   meet under the far face, which gets three corners here.
//! - **It has drawn back from it.** The fold runs through whole, and the two pieces are one beside it: the walls meet
//!   under the near plane, and from there to the fold each piece has an edge that is the other's as well.
//!
//! Which one is read from where the walls' moved line meets the near plane. The same with solid and air
//! exchanged, and with a fold that is a valley.
//!
//! **Not told:** a move that comes to another body where it stops at its neighbour's end than where it cuts through to
//! the next face. Which one is a choice of its own (#3737); without it the move is refused here. Those are
//!
//! - a piece of the roof raised at a valley, so that the fold passes the corner,
//! - a wall moved so that the corner goes over a valley: what rises beyond stays, or is cut. The same where the valley
//!   comes back past where the corner was,
//! - a wall moved out where a ridge comes back past where the corner was, by a roof moved with it: the wall's new strip
//!   runs on at the near height, or falls with the roof.
//!
//! A wall moved in over a ridge leaves nothing over either way, and is made. Past it the walls' corner may come to more
//! folds: it is followed over the roof ([`comes_to_a_valley`]), and past a valley there the move is refused too. That
//! hangs on how far it goes in plan and not on how far it comes under the near plane: past a shallow ridge that is less
//! than the zone for a long way.

use scx_brep::{Brep, EdgeId, FaceId, Vertex, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use std::collections::{BTreeMap, BTreeSet};

use super::{In, Pl, SAME_DIR, Slide, meet3};
use crate::between::read as charge;
use crate::error::OffsetError;

/// The sine under which two directions are not told apart.
const FLAT: f64 = 1e-9;

/// The most edges read at a corner: one more than such a corner has.
const MOST: usize = 6;

/// Where the edges at such a corner end in the raw offset.
#[derive(Debug, Clone)]
pub(super) struct Through {
    /// Each edge at the corner, and the meet its end goes to.
    pub ends: [Slide; 5],
    /// The far face, and the corner it gets between those of its two edges, its planes as a [`Slide`]'s.
    pub far: Option<(FaceId, [(Pl, f64); 3])>,
}

/// What a corner is read as.
#[derive(Debug, Clone)]
pub(super) enum Corner {
    /// No fold runs straight through it.
    Other,
    /// One does, and which body is asked for is not told (module docs).
    Untold,
    /// One does, and the corner parts so.
    Parts(Box<Through>),
}

impl Through {
    /// The planes the end of `edge` goes to the meet of.
    pub(super) fn end(&self, edge: EdgeId) -> Option<[(Pl, f64); 3]> {
        let mut ends = self.ends.iter();
        ends.find(|s| s.edge == edge).map(|s| s.planes)
    }
}

/// An edge at the corner: the way it goes from there, and the faces beside it.
#[derive(Clone, Copy)]
struct Ray {
    id: EdgeId,
    to: Vec3,
    beside: [In; 2],
}

impl Ray {
    /// The face across it from `f`.
    fn across(&self, f: FaceId) -> Option<In> {
        let [a, b] = self.beside;
        if a.id == f {
            Some(b)
        } else if b.id == f {
            Some(a)
        } else {
            None
        }
    }
}

/// How the corner `v` of `body` parts where a fold runs straight through it (module docs).
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]: the edges at the corner, those of each face the walls' corner is
/// followed over, and those at their ends are charged, and the stop polled, before they are read.
pub(super) fn read(
    body: &Brep,
    v: Vertex<'_>,
    planes: &BTreeMap<FaceId, In>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Corner, OffsetError> {
    charge(budget, MOST, stop)?;
    let Some((corner, path)) = parts(v, planes, tol) else {
        return Ok(Corner::Other);
    };
    match path {
        Some(path) if comes_to_a_valley(body, planes, &path, tol, budget, stop)? => {
            Ok(Corner::Untold)
        }
        _ => Ok(corner),
    }
}

/// The way of the walls' corner over the roof, from the fold on, seen along the edge the walls share.
struct Path {
    /// Where the corner was.
    from: Vec3,
    /// The way the walls' edge runs, and the way the corner goes, square to it.
    post: Vec3,
    way: Vec3,
    /// How far it goes.
    reach: f64,
    /// The face past the fold, and the fold's edges.
    first: FaceId,
    fold: [EdgeId; 2],
    walls: [FaceId; 2],
    /// Whether the shape is solid, and not a pocket.
    out: bool,
}

/// Whether the corner comes past a valley of the roof on `path`, or its way isn't told: along an edge, through a
/// vertex, over a face that stands or leans back under the roof, by an edge whose ends move with a face of the roof, by
/// two edges at one place, or by an edge so shallow that its two planes put it elsewhere than its ends do.
fn comes_to_a_valley(
    body: &Brep,
    planes: &BTreeMap<FaceId, In>,
    path: &Path,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let across = path.post.cross(path.way);
    let cut = (across, across.dot(path.from));
    let moved = |i: &In| (i.n, i.h + i.d);
    let mut seen: BTreeSet<EdgeId> = path.fold.into();
    let (mut on, mut at) = (path.first, 0.0_f64);
    let mut up = None;
    // Whether a face of the roof at a vertex moves, each vertex read once.
    let mut loose: BTreeMap<VertexId, bool> = BTreeMap::new();
    loop {
        let (Some(face), Some(me)) = (body.face(on), planes.get(&on)) else {
            return Ok(true);
        };
        let rise = path.post.dot(me.n);
        if rise.abs() <= FLAT || *up.get_or_insert(rise > 0.0) != (rise > 0.0) {
            return Ok(true);
        }
        // the way the corner goes on this face
        let along = path.way - path.post * (path.way.dot(me.n) / rise);
        // The nearest edge the corner crosses, and how near the one after it lies.
        let mut next: Option<(f64, EdgeId, FaceId, bool)> = None;
        let mut second = f64::INFINITY;
        for edge in face.uses().map(scx_brep::Use::edge) {
            charge(budget, 1, stop)?;
            if seen.contains(&edge.id()) {
                continue;
            }
            let other = edge.fins().map(|x| x.face).find(|f| *f != on);
            let Some(other) = other.and_then(|f| planes.get(&f)) else {
                return Ok(true);
            };
            let [p, q] = [edge.start(), edge.end()].map(|v| across.dot(v.point().to_vec()) - cut.1);
            let (lo, hi) = (p.min(q), p.max(q));
            let clear = lo > tol || hi < -tol;
            let Some(meet) = meet3(cut, moved(me), moved(other)) else {
                if clear {
                    continue;
                }
                return Ok(true);
            };
            let place = path.way.dot(meet - path.from);
            let off = |place: f64| place < at - tol || place > path.reach - tol;
            // Where neither face moves the edge itself says it too, and of two planes nearly in one it says it better.
            let still = me.d == 0.0 && other.d == 0.0 && !clear && p != q;
            let told = still.then(|| {
                let [a, b] = [edge.start(), edge.end()].map(|v| v.point().to_vec() - path.from);
                let (a, b) = (path.way.dot(a), path.way.dot(b));
                a + (b - a) * (p / (p - q)).clamp(0.0, 1.0)
            });
            if off(place) && told.is_none_or(&off) {
                continue;
            }
            if told.is_some_and(|told| (told - place).abs() > tol) {
                return Ok(true);
            }
            // The ends are read where they were: one on a face of the roof that moves may come to the path's other side.
            let crosses = lo < -tol && hi > tol;
            let mut goes = false;
            for v in [edge.start(), edge.end()] {
                if let Some(&was) = loose.get(&v.id()) {
                    goes |= was;
                    continue;
                }
                let mut here = false;
                for x in v.edges() {
                    charge(budget, 1, stop)?;
                    here |= x.fins().any(|x| {
                        !path.walls.contains(&x.face)
                            && planes.get(&x.face).is_none_or(|i| i.d != 0.0)
                    });
                }
                loose.insert(v.id(), here);
                goes |= here;
            }
            if goes || !crosses && !clear {
                return Ok(true);
            }
            if clear {
                continue;
            }
            let bend = other.n.dot(along);
            let valley = if path.out { bend < 0.0 } else { bend > 0.0 };
            if next.is_none_or(|n| place < n.0) {
                second = next.map_or(second, |n| n.0);
                next = Some((place, edge.id(), other.id, valley));
            } else {
                second = second.min(place);
            }
        }
        // of two at one place none is the first
        if next.is_some_and(|n| second - n.0 <= tol) {
            return Ok(true);
        }
        match next {
            None => return Ok(false),
            Some((.., true)) => return Ok(true),
            Some((place, edge, to, false)) => {
                seen.insert(edge);
                (on, at) = (to, place);
            }
        }
    }
}

/// [`read`], with the way the corner goes past a ridge where a wall moves it there. `None` for any other corner.
fn parts(v: Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Option<(Corner, Option<Path>)> {
    let mut rays = Vec::with_capacity(MOST);
    for e in v.edges().take(MOST) {
        let mut fins = e.fins().map(|f| planes.get(&f.face).copied());
        let (Some(Some(a)), Some(Some(b)), None) = (fins.next(), fins.next(), fins.next()) else {
            return None;
        };
        let far = if e.start().id() == v.id() {
            e.end()
        } else {
            e.start()
        };
        rays.push(Ray {
            id: e.id(),
            to: (far.point() - v.point()).normalized()?.as_vec(),
            beside: [a, b],
        });
    }
    let rays: [Ray; 5] = rays.try_into().ok()?;
    let one = |a: &In, b: &In| {
        (a.n - b.n).max_dimension() <= SAME_DIR
            && (a.h - b.h).abs() <= tol
            && (a.d - b.d).abs() <= tol
    };
    // The fold: two edges of one face in line, across them two pieces of one plane.
    let mut found = None;
    for (i, p) in rays.iter().enumerate() {
        for q in rays.iter().skip(i + 1) {
            if p.to.dot(q.to) > 0.0 || p.to.cross(q.to).length() > FLAT {
                continue;
            }
            for far in p.beside {
                let near = p.across(far.id).zip(q.across(far.id));
                if near.is_some_and(|(a, b)| one(&a, &b)) && found.replace((*p, *q, far)).is_some()
                {
                    return None;
                }
            }
        }
    }
    let (f0, f1, far) = found?;
    let (n0, n1) = (f0.across(far.id)?, f1.across(far.id)?);
    // From each piece over its other edge to a wall, and the edge the two walls share.
    let others: Vec<Ray> = (rays.iter().copied())
        .filter(|r| r.id != f0.id && r.id != f1.id)
        .collect();
    let wall = |near: FaceId| {
        let mut on = others.iter().filter(|r| r.across(near).is_some());
        on.next().copied().filter(|_| on.next().is_none())
    };
    let (r0, r1) = if n0.id == n1.id {
        // (both pieces in one face, joined round elsewhere: told apart by the walls)
        let mut on = others.iter().copied().filter(|r| r.across(n0.id).is_some());
        let (a, b) = (on.next()?, on.next()?);
        // the piece beside `f0` ends at the edge nearer to it
        if a.to.dot(f0.to) > b.to.dot(f0.to) {
            (a, b)
        } else {
            (b, a)
        }
    } else {
        (wall(n0.id)?, wall(n1.id)?)
    };
    let (w0, w1) = (r0.across(n0.id)?, r1.across(n1.id)?);
    let post = others.iter().find(|r| r.id != r0.id && r.id != r1.id)?;
    let ids = [n0.id, far.id, w0.id, w1.id];
    if r0.id == r1.id
        || post.across(w0.id)?.id != w1.id
        || (1..4).any(|i| ids.iter().take(i).any(|a| Some(a) == ids.get(i)))
        || w0.id == n1.id
        || w1.id == n1.id
    {
        return None;
    }
    // Each edge of a wall and a near piece bends the one way, the walls' own the other way.
    let bends = |x: f64| (x.abs() > FLAT).then_some(x < 0.0);
    let out = bends(post.to.dot(n0.n))?;
    let same = [f0.to.dot(w0.n), f1.to.dot(w1.n)];
    let back = [r1.to.dot(w0.n), r0.to.dot(w1.n)];
    if same.iter().any(|&x| bends(x) != Some(out)) || back.iter().any(|&x| bends(x) != Some(!out)) {
        return None;
    }
    // The wedge runs off on the near side of the far face's plane.
    let side = bends(r0.to.dot(far.n))?;
    if bends(r1.to.dot(far.n)) != Some(side) {
        return None;
    }
    let moved = |i: In| (i.n, i.h + i.d);
    let tip = meet3(moved(w0), moved(w1), moved(n0))?;
    let over = far.n.dot(tip) - (far.h + far.d);
    // At a valley the near piece rises over the far face's plane, seen from the side the roof looks to.
    let raised = |i: In| if out { i.d > 0.0 } else { i.d < 0.0 };
    if side != out && over.abs() > tol && [n0, n1, far].into_iter().any(raised) {
        return Some((Corner::Untold, None));
    }
    // The side alone tells, however near the tip is to the fold: taken as gone over it, one drawn back by less than the
    // zone has its two sides cut the fold the wrong way round. On the fold itself both ways put every corner there.
    let drawn_back = over != 0.0 && (over < 0.0) == side;
    // What a wall gives or takes lies between where the walls' corner was and where it comes to. Where that crosses the
    // moved fold there are two bodies: at a valley for any move of a wall, at a ridge for one that goes out.
    let was = meet3((w0.n, w0.h), (w1.n, w1.h), moved(n0))?;
    let past = |x: f64| x.abs() > tol && (x < 0.0) != side;
    let was = past(far.n.dot(was) - (far.h + far.d));
    let two = if side == out {
        was && (raised(w0) || raised(w1))
    } else {
        (was || past(over)) && (w0.d != 0.0 || w1.d != 0.0)
    };
    if two {
        return Some((Corner::Untold, None));
    }
    let path = || {
        let gone = tip - v.point().to_vec();
        let gone = gone - post.to * gone.dot(post.to);
        let reach = gone.length();
        (reach > tol).then(|| Path {
            from: v.point().to_vec(),
            post: post.to,
            way: gone / reach,
            reach,
            first: far.id,
            fold: [f0.id, f1.id],
            walls: [w0.id, w1.id],
            out,
        })
    };
    // How far the walls' corner lies past the fold in plan, seen along the edge they share. However little of that is
    // left square to the near plane, it may come to another fold. Along this fold, and beside it by no more than the
    // zone, it may come to the fold's end, on either side of it.
    let aside = post.to.cross(f0.to).normalized()?.as_vec();
    let aside = aside.dot(tip - v.point().to_vec()) * -aside.dot(r0.to).signum();
    let path = (!drawn_back || aside >= -tol).then(path).flatten();
    let pl = |i: In| {
        let (n, c) = moved(i);
        (Pl { n, c }, i.h)
    };
    let slide = |r: Ray, planes: [(Pl, f64); 3]| Slide { edge: r.id, planes };
    if drawn_back {
        let tip = [pl(w0), pl(w1), pl(n0)];
        let at = f0.to.dot(v.point().to_vec());
        let square = (Pl { n: f0.to, c: at }, at);
        let on = [pl(n0), pl(far), square];
        let parts = Corner::Parts(Box::new(Through {
            ends: [
                slide(r0, tip),
                slide(*post, tip),
                slide(r1, tip),
                slide(f0, on),
                slide(f1, on),
            ],
            far: None,
        }));
        return Some((parts, None));
    }
    let (at0, at1) = ([pl(n0), pl(far), pl(w0)], [pl(n0), pl(far), pl(w1)]);
    let under = [pl(w0), pl(w1), pl(far)];
    let parts = Corner::Parts(Box::new(Through {
        ends: [
            slide(r0, at0),
            slide(f0, at0),
            slide(r1, at1),
            slide(f1, at1),
            slide(*post, under),
        ],
        far: Some((far.id, under)),
    }));
    Some((parts, path))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};

    use super::super::inputs;
    use super::*;

    /// An L with the inside corner (20, 0) of its walls y = 0 and x = 20 under a roof that is level as far as
    /// x + y = 20 and falls more past each of `n` ridges, the last at x + y = 30; the corner, and the faces with the
    /// wall y = 0 moved in by 15, so that the corner goes past all of them.
    fn under_ridges(n: i32) -> (Brep, VertexId, BTreeMap<FaceId, In>) {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let r = 0.5_f64.sqrt();
        let (n, mut z) = (f64::from(n), 60.0);
        let mut side = vec![[-90.0, -90.0], [90.0, -90.0]];
        let mut top = vec![[-90.0, z], [0.0, z]];
        let mut k = 1.0;
        while k < n {
            z -= 0.5 * k / n * 10.0 / n;
            top.push([k * 10.0 / n * r, z]);
            k += 1.0;
        }
        top.push([90.0, z - 0.5 * (90.0 / r - (n - 1.0) * 10.0 / n)]);
        side.extend(top.into_iter().rev());
        let plan = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, -20.0],
            [40.0, -20.0],
            [40.0, 20.0],
            [0.0, 20.0],
        ];
        let mut prism = |pts: &[[f64; 2]], frame: Frame, half: f64| {
            let next = pts.iter().cycle().skip(1);
            let at = |p: &[f64; 2]| Point2::new(p[0], p[1]);
            let sides = pts.iter().zip(next);
            let sides = sides.map(|(p, q)| Segment::line(at(p), at(q))).collect();
            let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
            let [from, to] = [-half, half].map(Length::from_mm);
            let span = scx_make::Span::new(from, to);
            scx_make::extrude(&region, &frame, span, &mut cx)
                .unwrap()
                .body
        };
        let o = Point3::new(0.0, 0.0, 0.0);
        let plan = prism(&plan, Frame::new(o, Vec3::Z, Vec3::X).unwrap(), 160.0);
        let along = Frame::new(
            Point3::new(10.0, 10.0, 0.0),
            Vec3::new(r, -r, 0.0),
            Vec3::new(r, r, 0.0),
        );
        let roof = prism(&side, along.unwrap(), 150.0);
        let body = scx_boolean::boolean(&plan, &roof, scx_boolean::BooleanOp::Intersect, &mut cx);
        let body = body.unwrap().body;
        let corner = Point3::new(20.0, 0.0, 60.0);
        let corner = body
            .vertices()
            .find(|v| (v.point() - corner).length() < 1e-9);
        let corner = corner.unwrap().id();
        let wall = body.faces().find(|f| {
            let flat = f.outward_flat();
            flat.is_some_and(|(p, n)| (n + Vec3::Y).length() < 1e-9 && p.y.abs() < 1e-9)
        });
        let asks = [(wall.unwrap().id(), Length::from_mm(-15.0))];
        let ins = inputs(&body, &asks).unwrap();
        let planes = ins.into_iter().map(|i| (i.id, i)).collect();
        (body, corner, planes)
    }

    /// The reading is paid and the stop heard before anything is read: with the exact grant it is done, with any
    /// smaller one it runs out as itself, and a stop is a stop. Past four times the folds it costs no more than
    /// four times as much.
    #[test]
    fn the_way_of_the_corner_is_paid_and_heard() {
        let mut costs = Vec::new();
        for n in [4, 16] {
            let (body, corner, planes) = under_ridges(n);
            let corner = body.vertex(corner).unwrap();
            let ask = |mut grant: Budget, stop: &Stop| {
                let got = read(&body, corner, &planes, 1e-5, &mut grant, stop);
                (got, grant.used())
            };
            let (all, cost) = ask(Budget::unlimited(), &Stop::new());
            assert!(matches!(all, Ok(Corner::Parts(_))), "{all:?}");
            let (exact, _) = ask(Budget::new(cost), &Stop::new());
            assert!(matches!(exact, Ok(Corner::Parts(_))), "{exact:?}");
            for less in 0..cost {
                let (short, _) = ask(Budget::new(less), &Stop::new());
                assert!(matches!(short, Err(OffsetError::Exhausted)), "{less}");
            }
            let stop = Stop::new();
            stop.set();
            let (stopped, paid) = ask(Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(OffsetError::Stopped)));
            assert_eq!(paid, 0);
            costs.push(cost);
        }
        assert!(costs[1] > costs[0] && costs[1] <= 4 * costs[0], "{costs:?}");
    }
}
