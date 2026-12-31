// Written for solidcorex. Apache-2.0.
//! [`partners`]: which of the faces round an edge run on smoothly into each other there (rows
//! `PF7242`, `PF7243`). Of three or more sheets that meet along a line, two that continue each
//! other as one smooth sheet would, the halves of a floor with a rib standing on their joint, are
//! one sheet to the user.

use scx_brep::FaceId;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_surface::Surface;
use scx_surface::sweep_along::SMOOTH_ANGLE;

use crate::along::Field;
use crate::error::BodyqError;
use crate::form::Form;
use crate::tangent::{Image, Tangency, tangent_between};

/// One use of an edge by a face, as [`partners`] reads it.
#[derive(Debug, Clone, Copy)]
pub struct AtEdge<'a> {
    /// The face, for errors only.
    pub face: FaceId,
    /// Its surface.
    pub surface: &'a Surface,
    /// The edge's image on it, where it has one ([`tangent_between`]).
    pub image: Option<Image<'a>>,
    /// The use's sense: the side of the edge the face is on.
    pub sense: Sense,
}

/// What a face does across an edge ([`partners`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Partner {
    /// It is proved to run on into none of the others.
    None,
    /// It is proved to run on into this use alone, by its place in the list, and that one into
    /// this alone.
    One(usize),
    /// It may run on into more than one, or into one the proof leaves open.
    Unclear,
}

/// What the proof says of two faces at an edge.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RunsOn {
    Proved,
    Refuted,
    Open,
}

/// What a use may run on into, as far as it is read.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Seen {
    /// Nothing yet.
    None,
    /// This use, proved, and no other.
    One(usize),
    /// More than one, or one left open.
    Unclear,
}

/// For each of `uses`, the uses of the edge on `curve` over `interval`, the one it runs on into.
///
/// Two faces run on into each other where they leave the edge to opposite sides and their
/// normals, taken as across a joint of the two alone, are proved within [`SMOOTH_ANGLE`] all along
/// it ([`tangent_between`], the side read from their uses' senses: two sheets tangent to each
/// other on one side of the edge face against each other in that reading). Nothing is sampled. A
/// cross has two pairs.
///
/// Every two uses are read, each pair paid for and `stop` asked before it is: a unit, and what is
/// stored of the edge and of each face's image that the reading starts from.
///
/// The reading has `share` units of `budget`. Where they end, no further pair is read and those left
/// are open: only two uses whose every pair was read before that are still said to run on into each
/// other. No more than the share is then booked on `budget`: the charge that failed may be for more,
/// and nothing was done for it.
///
/// # Errors
///
/// [`BodyqError::Cancelled`] when `stop` is set, before a budget that ran out is told;
/// [`BodyqError::Exhausted`] where `budget` had no more than the reading used up, whatever its share;
/// and [`tangent_between`]'s refusals. A pair whose surfaces it does not support is left open.
pub fn partners(
    curve: &Curve,
    interval: Extent1d,
    uses: &[AtEdge<'_>],
    share: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Partner>, BodyqError> {
    let alone = share < budget.remaining();
    let mut own = Budget::new(share.min(budget.remaining()));
    let found = read_pairs(curve, interval, uses, &mut own, stop);
    budget.record(if alone {
        own.used().min(own.limit())
    } else {
        own.used()
    });
    let (found, whole) = found?;
    if whole || alone {
        Ok(found)
    } else {
        Err(BodyqError::Exhausted {
            limit: budget.limit(),
        })
    }
}

/// What reading two uses of the edge on `curve` costs before anything is read: a unit, and what is
/// stored of the edge and of each face's image that the reading starts from.
pub(crate) fn pair_cost(curve: &Curve, a: &AtEdge<'_>, b: &AtEdge<'_>) -> usize {
    let held = |c: &Curve| match c {
        Curve::Nurbs(n) => n.knots().len(),
        _ => 0,
    };
    let of_edge = held(curve);
    let size = |u: &AtEdge<'_>| {
        if Field::of(u.surface).is_some() {
            return 0;
        }
        let image = match u.image {
            Some((Curve2::Nurbs(n), _)) => n.knots().len(),
            Some((Curve2::OnChart(c), _)) => held(c.curve()),
            _ => 0,
        };
        Form::lines_most(u.surface).saturating_add(image)
    };
    (size(a).saturating_add(size(b)))
        .saturating_add(of_edge)
        .saturating_add(1)
}

/// [`partners`] on `budget`, and whether it reached every pair.
fn read_pairs(
    curve: &Curve,
    interval: Extent1d,
    uses: &[AtEdge<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Partner>, bool), BodyqError> {
    // perf: three readings for a T, six for a cross, one bracket each where two do not run on
    pair_off(uses, |a, b| {
        stop.check()?;
        let cost = pair_cost(curve, a, b) as u64;
        if budget.remaining() < cost {
            return Ok(None);
        }
        budget.charge(cost)?;
        // Across a joint of the two alone, uses in opposite senses face one way. That is how the
        // normals compare; each use's own sense goes with its pcurve, for the side of a knot line
        // its face is on.
        let faces = [
            (a.surface, a.face, false),
            (b.surface, b.face, a.sense == b.sense),
        ];
        let on = [a.image, b.image];
        match tangent_between(curve, interval, faces, on, SMOOTH_ANGLE, budget, stop) {
            Ok(Tangency::Tangent { .. }) => Ok(Some(RunsOn::Proved)),
            Ok(Tangency::NotTangent { .. }) => Ok(Some(RunsOn::Refuted)),
            Ok(Tangency::Undecided { .. }) | Err(BodyqError::Unsupported(_)) => {
                Ok(Some(RunsOn::Open))
            }
            Err(BodyqError::Exhausted { .. }) => Ok(None),
            Err(e) => Err(e),
        }
    })
}

/// [`partners`] of `uses` by what `ask` says of two of them, `None` where it can read no more: it
/// is not asked again, the pairs left are open, and the second answer is `false`. At most one place is
/// kept for each use.
fn pair_off<T, E>(
    uses: &[T],
    mut ask: impl FnMut(&T, &T) -> Result<Option<RunsOn>, E>,
) -> Result<(Vec<Partner>, bool), E> {
    let mut whole = true;
    let mut seen = vec![Seen::None; uses.len()];
    'read: for (i, a) in uses.iter().enumerate() {
        for (j, b) in uses.iter().enumerate().skip(i + 1) {
            let Some(runs) = ask(a, b)? else {
                // Every pair of a use before `i` is read. Of the rest each has one that is not.
                for s in seen.iter_mut().skip(i) {
                    *s = Seen::Unclear;
                }
                whole = false;
                break 'read;
            };
            if runs == RunsOn::Refuted {
                continue;
            }
            for (k, other) in [(i, j), (j, i)] {
                if let Some(s) = seen.get_mut(k) {
                    *s = if *s == Seen::None && runs == RunsOn::Proved {
                        Seen::One(other)
                    } else {
                        Seen::Unclear
                    };
                }
            }
        }
    }
    let one = |i: usize, j: usize| seen.get(j) == Some(&Seen::One(i));
    let found = seen
        .iter()
        .enumerate()
        .map(|(i, s)| match *s {
            Seen::None => Partner::None,
            Seen::One(j) if one(i, j) => Partner::One(j),
            _ => Partner::Unclear,
        })
        .collect();
    Ok((found, whole))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{Circle, Line};
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Plane;

    /// `n` planes about the x axis at even angles over `turn` degrees.
    fn fan(n: usize, turn: f64) -> Vec<Surface> {
        (0..n)
            .map(|k| {
                let a = (turn * k as f64 / n as f64).to_radians();
                let (s, c) = scx_num::fmath::sin_cos(a);
                let on = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
                Surface::Plane(Plane::new(on))
            })
            .collect()
    }

    fn uses<'a>(of: &'a [Surface], senses: &[Sense]) -> Vec<AtEdge<'a>> {
        of.iter()
            .zip(senses.iter().cycle())
            .enumerate()
            .map(|(k, (surface, &sense))| AtEdge {
                face: FaceId::from_raw(k as u32),
                surface,
                image: None,
                sense,
            })
            .collect()
    }

    /// The uses `on` a straight edge read on `share` of `budget`.
    fn read(
        on: &[AtEdge<'_>],
        share: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Partner>, BodyqError> {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        partners(&line, over, on, share, budget, stop)
    }

    /// A thousand sheets on one line are 499,500 pairs. What is granted is what is read: nothing on
    /// no grant, and no more than a share that ends.
    #[test]
    fn a_grant_that_ends_ends_the_search() {
        let planes = fan(1000, 170.0);
        let on = uses(&planes, &[Sense::Forward]);
        for grant in [0, 1, 7, 5000] {
            let mut budget = Budget::unlimited();
            let found = read(&on, grant, &mut budget, &Stop::new()).unwrap();
            assert!(budget.used() <= grant, "{grant}: {}", budget.used());
            assert!(found.iter().skip(5).all(|p| *p == Partner::Unclear));
        }
    }

    /// Two planes are under a half turn apart from one round to the other just where the angle is, down
    /// to a billionth of a degree either way; on the half turn neither is said. From the second round to
    /// the first it is the other way about, and which way each plane faces changes nothing.
    #[test]
    fn two_faces_open_by_less_or_more_than_a_half_turn() {
        use crate::convex_along::opens_under_half_turn;
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for deg in [0.6, 90.0, 179.0, 180.0 - 1e-9, 180.0 + 1e-9, 181.0, 300.0] {
            let of = fan(2, 2.0 * deg);
            for senses in [
                [Sense::Forward; 2],
                [Sense::Reversed; 2],
                [Sense::Forward, Sense::Reversed],
            ] {
                // a use in the other sense is on the other side of its plane
                let turned = senses[0] != senses[1];
                let on = uses(&of, &senses);
                let ask = |a: usize, b: usize| {
                    let mut free = Budget::unlimited();
                    opens_under_half_turn(&line, over, [&on[a], &on[b]], &mut free, &Stop::new())
                        .unwrap()
                };
                let under = (deg < 180.0) != turned;
                assert_eq!(ask(0, 1), Some(under), "{deg} {senses:?}");
                assert_eq!(ask(1, 0), Some(!under), "{deg} {senses:?}");
            }
        }
        let of = fan(2, 180.0);
        let on = uses(&of, &[Sense::Forward, Sense::Forward]);
        let ask = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let said = opens_under_half_turn(&line, over, [&on[0], &on[1]], &mut budget, stop);
            (said, budget.used())
        };
        let (said, spent) = ask(u64::MAX, &Stop::new());
        assert_eq!(said, Ok(Some(true)));
        assert_eq!(ask(spent, &Stop::new()).0, Ok(Some(true)));
        for grant in 0..spent {
            let e = ask(grant, &Stop::new()).0.unwrap_err();
            assert!(matches!(e, BodyqError::Exhausted { .. }), "{grant}: {e:?}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(0, &stop).0, Err(BodyqError::Cancelled));
    }

    #[test]
    fn nothing_is_asked_after_the_end() {
        let many: Vec<usize> = (0..1000).collect();
        for grant in [0, 1, 998, 999, 1000, 2500] {
            let mut asked = 0;
            let (found, whole_read) = pair_off(&many, |_, _| {
                asked += 1;
                Ok::<_, ()>((asked <= grant).then_some(RunsOn::Refuted))
            })
            .unwrap();
            assert_eq!(asked, grant + 1);
            assert!(!whole_read);
            // the uses whose every pair was read run on into none
            let whole = [999, 1997].iter().filter(|&&r| r <= grant).count();
            let none = found.iter().take_while(|p| **p == Partner::None).count();
            assert_eq!(none, whole, "{grant}");
            assert!(found.iter().skip(whole).all(|p| *p == Partner::Unclear));
        }
    }

    /// Two halves of a floor and a rib, the pairs in each order: a pair settled before the end stays
    /// only where neither of the two has a pair unread.
    #[test]
    fn a_pair_is_kept_only_where_it_is_the_only_one() {
        let pairs = |n: usize, says: &dyn Fn(usize, usize) -> RunsOn, grant: usize| {
            let on: Vec<usize> = (0..n).collect();
            let mut asked = 0;
            pair_off(&on, |&a, &b| {
                asked += 1;
                Ok::<_, ()>((asked <= grant).then(|| says(a, b)))
            })
            .unwrap()
            .0
        };
        let two = |x: usize, y: usize| {
            move |a, b| {
                if (a, b) == (x, y) {
                    RunsOn::Proved
                } else {
                    RunsOn::Refuted
                }
            }
        };
        let (one, none, open) = (Partner::One, Partner::None, Partner::Unclear);
        assert_eq!(pairs(3, &two(0, 1), 3), [one(1), one(0), none]);
        assert_eq!(pairs(3, &two(1, 2), 3), [none, one(2), one(1)]);
        // the third pair unread: it is of the second and the third
        assert_eq!(pairs(3, &two(0, 1), 2), [open, open, open]);
        assert_eq!(pairs(3, &two(1, 2), 2), [none, open, open]);
        // four, a pair of the first two, and the last pair unread
        assert_eq!(pairs(4, &two(0, 1), 5), [one(1), one(0), open, open]);
        // one more that may be, on either side of the proved one
        for (x, y, z) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)] {
            for other in [RunsOn::Open, RunsOn::Proved] {
                let says = |a: usize, b: usize| {
                    if (a, b) == (x, y) {
                        RunsOn::Proved
                    } else if (a, b) == (x.min(z), x.max(z)) {
                        other
                    } else {
                        RunsOn::Refuted
                    }
                };
                assert_eq!(pairs(3, &says, 3), [open; 3], "{x}{y}{z}");
            }
        }
    }

    #[test]
    fn a_stop_during_the_search_ends_it() {
        let many: Vec<usize> = (0..1000).collect();
        let stop = Stop::new();
        let mut asked = 0;
        let found = pair_off(&many, |_, _| {
            stop.check()?;
            asked += 1;
            if asked == 1234 {
                stop.set();
            }
            Ok::<_, scx_num::budget::Stopped>(Some(RunsOn::Refuted))
        });
        assert!(found.is_err());
        assert_eq!(asked, 1234);
        // a stop is told even where the grant is nothing, and where every answer is quick
        let same = vec![fan(1, 0.0).remove(0); 40];
        let on = uses(&same, &[Sense::Forward, Sense::Reversed]);
        for grant in [0, u64::MAX] {
            let found = read(&on, grant, &mut Budget::new(grant), &stop);
            assert!(matches!(found, Err(BodyqError::Cancelled)), "{found:?}");
        }
    }

    /// Faces on one plane are answered without a proof, and are paid for all the same.
    #[test]
    fn quick_answers_are_paid_for() {
        let same = vec![fan(1, 0.0).remove(0); 40];
        let on = uses(&same, &[Sense::Forward, Sense::Reversed]);
        let mut budget = Budget::unlimited();
        let found = read(&on, u64::MAX, &mut budget, &Stop::new()).unwrap();
        assert!(budget.used() >= 780, "{}", budget.used());
        assert!(found.iter().all(|p| *p == Partner::Unclear));
        let mut budget = Budget::unlimited();
        read(&on, 100, &mut budget, &Stop::new()).unwrap();
        assert!(budget.used() <= 100, "{}", budget.used());
    }

    /// A round edge's pair costs a unit to begin and two in its proof (review 1381H). A share of two
    /// ends in the proof: two are booked, not three, and the caller goes on with the rest. A caller
    /// with no more than that has run out itself, and a stop is told before either.
    #[test]
    fn a_share_that_ends_in_a_proof_books_no_more_than_the_share() {
        let mm = scx_num::units::Length::from_mm;
        let round = Circle::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let tube = scx_surface::Cylinder::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let of = [
            Surface::Cylinder(tube),
            Surface::Plane(Plane::new(Frame::WORLD)),
        ];
        let on = uses(&of, &[Sense::Forward, Sense::Reversed]);
        let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let ask = |share: u64, had: u64, stop: &Stop| {
            let mut budget = Budget::new(had);
            let found = partners(&Curve::Circle(round), turn, &on, share, &mut budget, stop);
            (found, budget.used())
        };
        let clear = Stop::new();
        let (found, used) = ask(3, 9, &clear);
        assert_eq!((found.unwrap(), used), (vec![Partner::None; 2], 3));
        for had in [3, 5, 1000] {
            let (found, used) = ask(2, had, &clear);
            assert_eq!((found.unwrap(), used), (vec![Partner::Unclear; 2], 2));
        }
        for (share, had) in [(2, 2), (5, 2), (2, 1), (1, 0)] {
            let found = ask(share, had, &clear).0;
            let out = matches!(found, Err(BodyqError::Exhausted { limit }) if limit == had);
            assert!(out, "{share} of {had}: {found:?}");
        }
        let stop = Stop::new();
        stop.set();
        for (share, had) in [(2, 5), (2, 2), (0, 0)] {
            let found = ask(share, had, &stop).0;
            assert!(matches!(found, Err(BodyqError::Cancelled)), "{found:?}");
        }
    }
}
