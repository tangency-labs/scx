// Written for solidcorex. Apache-2.0.
//! The first contact of two bodies along a motion, proved for the whole way ([`first_contact`]).
//!
//! A number of positions can miss a thin obstacle between two of them. Here nothing is sampled: a
//! span of the way is proved clear as a whole, or it is cut.
//!
//! **The search** (`first/search.rs`) cuts the way into spans and each boundary into the parts of
//! [`contact`](super::contact()): nodes of the face tree, cells of faces, pieces of edges. A pair
//! of parts proved farther apart than the clearance at every place of a span is done with for that
//! span; the others are cut, or handed to the span's halves. The spans are taken from the start on,
//! so the way before the one at hand is always proved clear.
//!
//! **The bounds** (`first/apart.rs`) hold over a whole span: a part that moves across a direction
//! loses nothing along it, so a ball that rolls along a wall is proved clear of it over the whole
//! way at once, where steps by the gap would number a hundred thousand.
//!
//! **Where two faces cannot meet first.** Two points inside two faces are the nearest of the
//! bodies, or the first to touch, only where the two normals are parallel, and a point inside a
//! face and one inside an edge only where the edge runs along the face there. A pair of parts where
//! the enclosed derivatives rule that out is replaced by the edges of the one against the other.
//! That holds because the way before the span is proved clear: faces that cross at a slant have met
//! before.
//!
//! **The end.** The bracket ends at a place at which two points of the boundaries are within the
//! clearance (`first/near.rs`), or, for a clearance of 0, where they are proved to meet: two
//! boundaries that are about to touch have a gap above 0 at every place that can be computed, so a
//! root of the equations of the meeting is proved instead, by an interval Newton step
//! (`first/strike.rs`). Where they run through each other already, at the start or past the first
//! contact, the same step proves that at the place as it is (`first/cross.rs`).
//!
//! **The least gap** of a clear way is narrowed by a second walk that takes the span with the least
//! bound first, the two ends of the way before all.
//!
//! **No placement** is stored or made (C14 names a `Placed` operand for this). The search reads
//! each body where it lies and carries directions and boxes over by the motion (`first/travel.rs`).
//!
//! **Interiors.** At the start a point of each solid shell is classified in the other body. While
//! the boundaries stay apart that cannot change, so the way needs no such test.

use std::collections::BTreeSet;

use scx_brep::{Brep, Entity, FaceId, Located};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_surface::{Bracket, Short};

use super::{Aim, BoundaryGap, ContactError, Interiors, Part, Witness, contact, tops};
use crate::error::{BodyqError, BodyqRefusal};
use cross::{crosses, witnessed};
use near::Near;
use search::{Body, End, Goal, MOST_HELD, Search, why};
pub use travel::Travel;

mod apart;
mod cross;
mod near;
mod search;
mod strike;
mod travel;

/// The work the least gap of a clear way may take to narrow, over the work of its proof: this many
/// times as much, and so many units more.
const NARROW: (u64, u64) = (4, 4096);

/// Two points of the two bodies at one place of the way.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Passing {
    /// The place on the way, from 0 to 1.
    pub at: f64,
    /// How far apart the two points are there, rounded up. Where the boundaries are proved to meet
    /// at or just before the place it is the rounding the points are known to.
    pub gap: f64,
    /// The points and the faces, edges or vertices they are on, the second body's where it is then.
    pub points: Witness,
}

/// What a motion meets ([`first_contact`]). Places on the way are numbers from 0, the start, to 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FirstContact {
    /// Proved: the gap stays above the clearance on the whole way.
    Clear {
        /// The least gap on the way.
        gap: Bracket,
        /// Two points as far apart as `gap.upper()`; `None` while that is infinite.
        nearest: Option<Passing>,
    },
    /// The first place at which the bodies are within the clearance lies between two places.
    At {
        /// The way up to here is proved clear.
        from: f64,
        /// Here the bodies are proved within the clearance, or to have met by here.
        to: f64,
        /// Two points that are within the clearance at `to`, or that have met by then.
        nearest: Passing,
    },
    /// The bodies are within the clearance at the start already, or one lies in the other.
    Already {
        /// Two points of the boundaries near each other there, where one was found.
        nearest: Option<Passing>,
    },
    /// The search ended before it had an answer.
    Short {
        /// The way up to here is proved clear.
        clear_to: f64,
        /// Two points near each other at a place the search came to: for
        /// [`Short::Precision`] where the way grazes.
        nearest: Option<Passing>,
        /// Why it ended: the budget, the caller, or a gap that equals the clearance to rounding.
        why: Short,
    },
}

impl Located for Passing {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.points.loci()
    }
}

impl Located for FirstContact {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::At { nearest, .. } => nearest.loci(),
            Self::Clear { nearest, .. }
            | Self::Already { nearest }
            | Self::Short { nearest, .. } => nearest.as_ref().map_or_else(Vec::new, Passing::loci),
        }
    }
}

/// The first place on the way of `b` at which it comes within `clearance` of `a`, proved for the
/// whole way (see the module note for the method). A clearance of 0 asks for the first touch.
///
/// `leave_out` lists pairs of faces, the first of `a` and the second of `b`, that are not asked
/// about, such as a guide and what slides in it. The two faces are left out with their edges, but
/// an edge is an edge of its other face too: where that one comes as near, its pair has to be
/// listed as well. With a pair left out only the boundaries are asked about, and not whether one
/// body lies in the other at the start.
///
/// `aim` is a length: between the two ends of an [`FirstContact::At`] no point of `b` moves farther
/// than that, so inside it the bodies are nearer than `clearance + aim` everywhere. The bracket of
/// the least gap of a [`FirstContact::Clear`] is no wider than it either, unless that takes several
/// times the work of the proof.
///
/// A way that grazes, whose least gap is the clearance to rounding, ends as
/// [`FirstContact::Short`] with [`Short::Precision`] and is never called clear. So does one whose
/// bodies touch at the start, for a clearance of 0, and one whose boundaries meet where that cannot
/// be proved: the sheets of an open body that only touch.
///
/// # Errors
///
/// [`BodyqRefusal::Tolerance`] for a clearance that is negative or not finite and an aim that is
/// not finite and above 0, [`BodyqRefusal::NoEntity`] for a listed face its body does not have,
/// [`BodyqRefusal::EmptyBody`] for a body with no face, and the projections' and classification's
/// own errors. A budget that runs out and a caller's stop are answers, not errors.
#[allow(clippy::too_many_arguments)]
pub fn first_contact(
    a: &Brep,
    b: &Brep,
    way: &Travel,
    clearance: Length,
    leave_out: &[(FaceId, FaceId)],
    aim: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FirstContact, BodyqError> {
    let (clearance, aim) = (clearance.mm(), aim.mm());
    if !(clearance.is_finite() && clearance >= 0.0 && aim.is_finite() && aim > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    for &(fa, fb) in leave_out {
        for (body, face) in [(a, fa), (b, fb)] {
            if body.face(face).is_none() {
                let entity = Entity::Face(face);
                return Err(BodyqError::Refused(BodyqRefusal::NoEntity { entity }));
            }
        }
    }
    let (box_a, box_b) = (whole(a)?, whole(b)?);
    let back = way.reversed();
    let mut search = Search {
        a: Body::new(a),
        b: Body::new(b),
        there: way,
        back: &back,
        out: &leave_out.iter().copied().collect::<BTreeSet<_>>(),
        size: super::scale(&box_a).max(super::scale(&box_b)),
        path: way.path(way.arm(&box_b)),
        aim,
        most: MOST_HELD,
    };
    let goal = Goal::Clear(clearance);
    let start = if leave_out.is_empty() {
        let start = placed(a, b, clearance, budget, stop)?;
        // (`contact` may leave open whether two bodies whose boundaries cross overlap)
        match start {
            Some(FirstContact::Short {
                nearest: Some(n),
                why: Short::Precision,
                ..
            }) if clearance == 0.0 => {
                let near = witnessed(&n.points, [a, b], search.ways(), budget, stop);
                let crossed = near.and_then(|near| {
                    near.map_or(Ok(false), |n| crosses(&n, 0.0, search.ways(), budget))
                });
                match crossed {
                    Ok(true) => Some(FirstContact::Already { nearest: Some(n) }),
                    Ok(false) => start,
                    Err(e) => Some(FirstContact::Short {
                        clear_to: 0.0,
                        nearest: Some(n),
                        why: why(e)?,
                    }),
                }
            }
            _ => start,
        }
    } else {
        match search.walk([0.0, 0.0], goal, None, budget, stop)? {
            End::Clear { .. } => None,
            End::Met { near, .. } => Some(FirstContact::Already {
                nearest: Some(passing(near)),
            }),
            End::Short { near, why, .. } => Some(FirstContact::Short {
                clear_to: 0.0,
                nearest: near.map(passing),
                why,
            }),
        }
    };
    if let Some(answer) = start {
        return Ok(answer);
    }
    // the way
    let used = budget.used();
    Ok(match search.walk([0.0, 1.0], goal, None, budget, stop)? {
        End::Met { from, near } => FirstContact::At {
            from,
            to: near.0,
            nearest: passing(near),
        },
        End::Short { to, near, why, .. } => FirstContact::Short {
            clear_to: to,
            nearest: near.map(passing),
            why,
        },
        End::Clear { least, nearest } => {
            let used = budget.used() - used;
            let (least, nearest) =
                narrowed(&mut search, least, nearest.as_ref(), used, budget, stop)?;
            let nearest = nearest.map(passing);
            match bracket(least, nearest.as_ref()) {
                Some(gap) => FirstContact::Clear { gap, nearest },
                None => FirstContact::Short {
                    clear_to: 1.0,
                    nearest,
                    why: Short::Precision,
                },
            }
        }
    })
}

/// What the two bodies as they lie say, `None` where they are farther apart than `clearance` and
/// neither lies in the other.
fn placed(
    a: &Brep,
    b: &Brep,
    clearance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FirstContact>, BodyqError> {
    let at_start = |c: &BoundaryGap| {
        let points = c.witness?;
        Some(Passing {
            at: 0.0,
            gap: c.gap.upper(),
            points,
        })
    };
    let short = |c: &BoundaryGap, why: Short| {
        Some(FirstContact::Short {
            clear_to: 0.0,
            nearest: at_start(c),
            why,
        })
    };
    let got = match contact(a, b, Aim::Against(clearance), budget, stop) {
        Ok(got) => got,
        Err(ContactError::Short { reached, why }) => return Ok(short(&reached, why)),
        Err(ContactError::Query(e)) => return Err(e),
    };
    let gap = got.closest.gap;
    Ok(match got.interiors {
        Interiors::Disjoint if gap.lower() > clearance => None,
        Interiors::Disjoint | Interiors::Undecided if gap.upper() > clearance => {
            short(&got.closest, Short::Precision)
        }
        _ => Some(FirstContact::Already {
            nearest: at_start(&got.closest),
        }),
    })
}

/// The bracket of the least gap of a clear way cut down to the aim, where that takes no more than a
/// few times the `work` of the proof.
fn narrowed<'a>(
    search: &mut Search<'a, '_>,
    least: f64,
    nearest: Option<&(f64, Near<'a>)>,
    work: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Option<(f64, Near<'a>)>), BodyqError> {
    let width = search.aim;
    if nearest.is_some_and(|(_, n)| n.gap - least <= width) {
        return Ok((least, nearest.copied()));
    }
    let (times, more) = NARROW;
    let limit = work.saturating_mul(times).saturating_add(more);
    let mut own = Budget::new(limit.min(budget.remaining()));
    let goal = Goal::Least {
        floor: least,
        width,
    };
    let end = search.walk([0.0, 1.0], goal, nearest, &mut own, stop);
    budget.record(own.used());
    Ok(match end? {
        End::Clear {
            least: l,
            nearest: n,
        } => (least.max(l), n),
        End::Met { near, .. } => (least, Some(near)),
        End::Short { near, least: l, .. } => (least.max(l), near),
    })
}

/// The box of a whole body.
fn whole(body: &Brep) -> Result<Extent3d, BodyqError> {
    let all = tops(body, None)?
        .iter()
        .map(Part::bx)
        .reduce(Extent3d::union);
    all.ok_or(BodyqError::Refused(BodyqRefusal::EmptyBody))
}

/// The bracket from a proved lower bound to the distance of the nearest two points found.
fn bracket(least: f64, near: Option<&Passing>) -> Option<Bracket> {
    let upper = near.map_or(f64::INFINITY, |n| n.gap);
    let lower = if least.is_finite() {
        least.max(0.0)
    } else {
        0.0
    };
    Bracket::new(lower.min(upper), upper)
}

fn passing((at, near): (f64, Near<'_>)) -> Passing {
    Passing {
        at,
        gap: near.gap,
        points: near.witness(),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::{block, torus};

    /// Fewer pairs than the way needs end the walk as a budget does, with no more proved than with
    /// room for all of them, and never in a clear way.
    #[test]
    fn a_walk_with_no_room_for_its_pairs_ends_short() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let up = Frame::new(Point3::new(-20.0, 0.3, 4.0), Vec3::X, Vec3::Y).unwrap();
        let ring = torus(&up, mm(6.0), mm(1.0), &doc).unwrap().body;
        let bar = Frame::new(Point3::new(0.0, -1.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let bar = block(&bar, [mm(30.0), mm(2.0), mm(2.0)], &doc)
            .unwrap()
            .body;
        let way = Travel::shift(Vec3::X, mm(70.0)).unwrap();
        let back = way.reversed();
        let walk = |most: usize| {
            let size = super::super::scale(&whole(&bar).unwrap().union(whole(&ring).unwrap()));
            let mut search = Search {
                a: Body::new(&bar),
                b: Body::new(&ring),
                there: &way,
                back: &back,
                out: &BTreeSet::new(),
                size,
                path: 70.0,
                aim: 1e-6,
                most,
            };
            let mut budget = Budget::new(200_000);
            let goal = Goal::Clear(0.1);
            let got = search.walk([0.0, 1.0], goal, None, &mut budget, &Stop::new());
            got.unwrap()
        };
        assert!(matches!(walk(MOST_HELD), End::Clear { .. }));
        let mut enough = 1;
        while let End::Short { to, why, .. } = walk(enough) {
            assert!(matches!(why, Short::Exhausted(_)), "{why:?}");
            assert!((0.0..1.0).contains(&to));
            enough += 1;
        }
        // 12 would do if only the pairs of the span at hand counted
        println!("{enough} pairs");
        assert!(enough > 12);
    }
}
