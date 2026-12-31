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
//! - a wall moved so that the corner goes over a valley: what rises beyond stays, or is cut,
//! - a wall moved out where the corner goes over a ridge, by a roof moved with it: the wall's new strip runs on at the
//!   near height, or falls with the roof.
//!
//! A wall moved in over a ridge leaves nothing over either way, and is made.

use scx_brep::{EdgeId, FaceId, Vertex};
use scx_num::vector3d::Vec3;
use std::collections::BTreeMap;

use super::{In, Pl, SAME_DIR, Slide, meet3};

/// The sine under which two directions are not told apart.
const FLAT: f64 = 1e-9;

/// Where the edges at such a corner end in the raw offset.
#[derive(Debug, Clone)]
pub(super) struct Through {
    /// Each edge at the corner, and the meet its end goes to.
    pub ends: [Slide; 5],
    /// The far face, and the corner it gets between those of its two edges.
    pub far: Option<(FaceId, [Pl; 3])>,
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
    pub(super) fn end(&self, edge: EdgeId) -> Option<[Pl; 3]> {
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

/// How the corner `v` parts where a fold runs straight through it (module docs).
pub(super) fn read(v: Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Corner {
    parts(v, planes, tol).unwrap_or(Corner::Other)
}

/// [`read`], and `None` for any other corner.
fn parts(v: Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Option<Corner> {
    let mut rays = Vec::with_capacity(5);
    for e in v.edges().take(6) {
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
        return Some(Corner::Untold);
    }
    let drawn_back = over.abs() > tol && (over < 0.0) == side;
    // The walls' corner has gone over: at a valley by a wall moved at all, at a ridge by one moved out.
    let apart = |w: In| if side == out { raised(w) } else { w.d != 0.0 };
    if over.abs() > tol && !drawn_back && [w0, w1].into_iter().any(apart) {
        return Some(Corner::Untold);
    }
    let pl = |i: In| {
        let (n, c) = moved(i);
        Pl { n, c }
    };
    let slide = |r: Ray, planes: [Pl; 3]| Slide { edge: r.id, planes };
    if drawn_back {
        let tip = [pl(w0), pl(w1), pl(n0)];
        let square = Pl {
            n: f0.to,
            c: f0.to.dot(v.point().to_vec()),
        };
        let on = [pl(n0), pl(far), square];
        return Some(Corner::Parts(Box::new(Through {
            ends: [
                slide(r0, tip),
                slide(*post, tip),
                slide(r1, tip),
                slide(f0, on),
                slide(f1, on),
            ],
            far: None,
        })));
    }
    let (at0, at1) = ([pl(n0), pl(far), pl(w0)], [pl(n0), pl(far), pl(w1)]);
    let under = [pl(w0), pl(w1), pl(far)];
    Some(Corner::Parts(Box::new(Through {
        ends: [
            slide(r0, at0),
            slide(f0, at0),
            slide(r1, at1),
            slide(f1, at1),
            slide(*post, under),
        ],
        far: Some((far.id, under)),
    })))
}
