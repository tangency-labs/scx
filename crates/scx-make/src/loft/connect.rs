// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_sections.rs` (`SectionPoint`,
// `ShownConnector`, `checked_points`, `pinned_loop`, `matched_columns`, `circle_pinned`,
// `section_point`) and `loft_sections/open.rs` (`cut_at`, `connector_order`, `open_shown`).
// Upstream record (verbatim from the first): Upstream: none (not in SMLib). SolidCraft's loft
// section matching (`crates/kernel/src/ build.rs` `loft_numbered_loops`, `loft_pairing.rs`, and
// the circle re-splitting of `numbered.rs`), moved into the kernel so no application builds it.
// Changes: the points are placed, checked and cut on the sections as the loft winds them. The
// order of the points is checked from the first of them, not for every three. A vertex that only
// divides a smooth run is the end of one wherever a connector is at it: the pin leaves it where the
// match without connectors has a vertex on every section there
// (`bug:loft-connector-no-edge-on-soft-column`). A connector at an open section's end on some
// sections only has a refusal of its own (the pin says it coincides with itself). Errors are typed.

//! Connectors: points of a loft's sections its walls must join (task `PF123`).
//!
//! A connector is one [`SectionPoint`] on every section, in loft order. Its points are vertices of
//! the sections, cut there if they were not, and the loft has an edge through them.
//!
//! - **One connector or two.** Points nearer than [`MIN_EDGE`] along the section are one. Two
//!   connectors that meet so on every section are one connector, and any that meet on some only are
//!   refused. So are connectors that come round one section in another order than round the first.
//! - **Between them** the sections are matched as they are without connectors.
//! - **Circles.** A full circle's breaks, which are where the section before it has its vertices,
//!   are turned and spread so that each connector's lands at its point ([`turned_breaks`]).
//! - **Nothing asked.** Connectors that each run along an edge the loft has anyway leave it bit for
//!   bit as it is. Those [`loft_connectors`](super::loft_connectors) and
//!   [`open_connectors`](super::open_connectors) show are such.

use core::f64::consts::TAU;

use scx_brep::op::Cx;
use scx_num::vector2d::Point2;
use scx_nurbs::NurbsCurve;

use super::build::Loft;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::pair::Mark;
use super::rails::crossed;
use super::section::{
    Cut, Holds, MIN_EDGE, MIN_SWEEP, Piece, Placed, Section, Way, area_centroid, cut, cut_marks,
    matched, nearest, on_piece, pieces_in, stations,
};
use crate::error::MakeError;

/// A point of a loft's section as it was given.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionPoint {
    /// Which of the section's segments.
    pub segment: usize,
    /// The fraction of the segment's own parameter, from 0 at its start to 1 at its end: of a
    /// line's or an arc's length, an elliptical arc's angle or a cubic's parameter.
    pub fraction: f64,
}

/// An edge of a loft through its sections: one that was asked for, or one the loft has anyway.
#[derive(Debug, Clone, PartialEq)]
pub struct Connector {
    /// Which of the connectors given it is (the first of any that are one).
    pub given: Option<usize>,
    /// Its point on each section, in loft order.
    pub points: Vec<SectionPoint>,
}

/// A connector's point on a section as the loft runs it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Spot {
    pub(super) piece: usize,
    /// The share of the piece's length.
    share: f64,
    /// How far along the section it is.
    pub(super) along: f64,
    pub(super) point: Point2,
}

/// The edges the [`loft`](super::loft) through `sections` made `how` has across its sections, or
/// [`loft_rails`](super::loft_rails)'s along `rails`, without making it: entry `j` is where its wall
/// `j` starts. Any of them given as connectors leave the loft as it is, so that a caller can show
/// them and have one moved.
///
/// # Errors
///
/// As the loft's, for the sections, the connectors and the rails' crossings of their planes.
pub fn loft_connectors(
    sections: &[Section],
    how: &Loft,
    rails: &[NurbsCurve<3>],
    cx: &mut Cx<'_>,
) -> Result<Vec<Connector>, MakeError> {
    how.rules.check()?;
    let to = Holds {
        unguided: false,
        apex: None,
        connectors: &how.connectors,
        corners: &[],
        motions: &[],
        rails: &crossed(rails),
        way: Way::Step,
        within: 0.0,
        piecewise: false,
        uncapped: false,
        again: false,
        rules: how.rules,
    };
    let zone = cx.doc.resolution().zone().mm();
    let mut budget = cx.budget();
    let made = matched(sections, to, zone, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let made = made?;
    for &owed in &made.owed {
        cx.scratch.owe(owed, None);
    }
    let mut shown: Vec<Connector> = (0..made.placed.first().map_or(0, |p| p.pieces.len()))
        .filter(|&j| made.wall(j))
        .map(|j| Connector {
            given: made.connectors.get(j).copied().flatten(),
            points: Vec::with_capacity(sections.len()),
        })
        .collect();
    for (k, (s, p)) in sections.iter().zip(&made.placed).enumerate() {
        let on = Drawn::new(pieces_in(k, &s.frame, &s.segments, p.a, p.s)?, p)?;
        let (before, _) = stations(&p.pieces);
        let walls = before.iter().enumerate().filter(|&(j, _)| made.wall(j));
        for (c, (_, &along)) in shown.iter_mut().zip(walls) {
            c.points.push(on.point(along)?);
        }
    }
    Ok(shown)
}

/// A closed section as it was drawn, under the one a loft runs.
struct Drawn {
    pieces: Vec<Piece>,
    before: Vec<f64>,
    total: f64,
    /// How far along it the loft starts, and which way it runs.
    start: f64,
    sense: f64,
}

impl Drawn {
    fn new(pieces: Vec<Piece>, loft: &Placed) -> Result<Self, LoftError> {
        let bad = || LoftError::Defect(LoftDefect::Matching);
        let start = loft.pieces.first().ok_or_else(bad)?.start();
        let (before, total) = stations(&pieces);
        Ok(Self {
            start: nearest(&pieces, &before, start, 0.0),
            sense: if area_centroid(&pieces).0 < 0.0 {
                -1.0
            } else {
                1.0
            },
            pieces,
            before,
            total,
        })
    }

    /// The point `along` the loft's section from its start: a vertex within [`MIN_EDGE`] of it.
    fn point(&self, along: f64) -> Result<SectionPoint, LoftError> {
        let at = (self.start + self.sense * along).rem_euclid(self.total);
        let found = on_piece(&self.pieces, &self.before, at).and_then(|(segment, share)| {
            let piece = self.pieces.get(segment)?;
            Some(if share * piece.length() < MIN_EDGE {
                (segment, 0.0)
            } else if (1.0 - share) * piece.length() < MIN_EDGE {
                ((segment + 1) % self.pieces.len(), 0.0)
            } else {
                (segment, piece.fraction_at(share))
            })
        });
        let (segment, fraction) = found.ok_or(LoftError::Defect(LoftDefect::Matching))?;
        Ok(SectionPoint { segment, fraction })
    }
}

/// The points of `connectors` on the sections, each given by its pieces as the loft runs them and
/// whether that is against how they were drawn: by section, then by connector.
pub(super) fn spots<'a>(
    connectors: &[Vec<SectionPoint>],
    sections: impl ExactSizeIterator<Item = (&'a [Piece], bool)>,
) -> Result<Vec<Vec<Spot>>, LoftError> {
    let off = |connector, section| {
        LoftError::Refused(LoftRefusal::ConnectorOffSection { connector, section })
    };
    let count = sections.len();
    if let Some((c, points)) = connectors.iter().enumerate().find(|c| c.1.len() != count) {
        return Err(off(c, points.len().min(count.saturating_sub(1))));
    }
    sections
        .enumerate()
        .map(|(k, (pieces, turned))| {
            let (before, _) = stations(pieces);
            let spot = |c: &Vec<SectionPoint>| {
                let p = c.get(k).filter(|p| (0.0..=1.0).contains(&p.fraction))?;
                let (piece, fraction) = if turned {
                    (
                        pieces.len().checked_sub(1)?.checked_sub(p.segment)?,
                        1.0 - p.fraction,
                    )
                } else {
                    (p.segment, p.fraction)
                };
                let on = pieces.get(piece)?;
                let share = on.share_at(fraction);
                Some(Spot {
                    piece,
                    share,
                    along: before.get(piece)? + share * on.length(),
                    point: on.point(share),
                })
            };
            connectors
                .iter()
                .enumerate()
                .map(|(c, points)| spot(points).ok_or_else(|| off(c, k)))
                .collect()
        })
        .collect()
}

/// For each connector the earlier one it is, if it meets one on every section, where `along[c][k]`
/// is how far round section `k` it is and `total[k]` that section's length (infinite for an open
/// one). Connectors that meet on some sections only are refused.
pub(super) fn one_or_two(
    along: &[Vec<f64>],
    total: &[f64],
) -> Result<Vec<Option<usize>>, LoftError> {
    let mut same: Vec<Option<usize>> = Vec::with_capacity(along.len());
    for (second, b) in along.iter().enumerate() {
        let mut is = None;
        for (first, a) in along.iter().enumerate().take(second) {
            if same.get(first).copied().flatten().is_some() {
                continue;
            }
            let meets = |((x, y), l): ((&f64, &f64), &f64)| near(*x, *y, *l);
            let mut on = a.iter().zip(b).zip(total).map(meets);
            let Some(section) = on.position(|m| m) else {
                continue;
            };
            if section > 0 || on.any(|m| !m) {
                return Err(LoftError::Refused(LoftRefusal::ConnectorsCoincide {
                    first,
                    second,
                    section,
                }));
            }
            is = Some(first);
            break;
        }
        same.push(is);
    }
    Ok(same)
}

/// Whether two places along a loop of length `total` are one.
fn near(a: f64, b: f64, total: f64) -> bool {
    let d = (a - b).abs();
    d.min(total - d) < MIN_EDGE
}

/// What is at a place the loft holds its sections together by.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Label {
    Connector(usize),
    Rail(usize),
}

impl Label {
    /// The refusal of `self` and `other`, which come round `section` in another order than round
    /// the first section.
    pub(super) fn crosses(self, other: Self, section: usize) -> LoftError {
        LoftError::Refused(match (self, other) {
            (Self::Connector(a), Self::Connector(b)) => LoftRefusal::ConnectorsCross {
                first: a.min(b),
                second: a.max(b),
                section,
            },
            (Self::Connector(connector), Self::Rail(rail))
            | (Self::Rail(rail), Self::Connector(connector)) => LoftRefusal::ConnectorCrossesRail {
                connector,
                rail,
                section,
            },
            (Self::Rail(a), Self::Rail(b)) => LoftRefusal::RailsCross {
                first: a.min(b),
                second: a.max(b),
                section,
            },
        })
    }
}

/// The connectors of open sections in the order they come along them, `along[c][k]` how far along
/// section `k` connector `c` is and `total[k]` that section's length: those at the start of every
/// section, those inside and those at the end. Connectors that are another one (`same`) are left
/// out, and any at an end of some sections only, or in another order on one, are refused.
pub(super) fn along_open(
    along: &[Vec<f64>],
    total: &[f64],
    same: &[Option<usize>],
) -> Result<[Vec<usize>; 3], LoftError> {
    let mut out = [const { Vec::new() }; 3];
    for (c, at) in along.iter().enumerate() {
        if same.get(c).copied().flatten().is_some() {
            continue;
        }
        let place = |(&x, &l): (&f64, &f64)| {
            if x < MIN_EDGE {
                0
            } else if l - x < MIN_EDGE {
                2
            } else {
                1
            }
        };
        let places: Vec<usize> = at.iter().zip(total).map(place).collect();
        let first = places.first().copied().unwrap_or(1);
        if places.iter().any(|&p| p != first) {
            let section = places.iter().position(|&p| p != 1).unwrap_or(0);
            return Err(LoftError::Refused(LoftRefusal::ConnectorAtEnd {
                connector: c,
                section,
            }));
        }
        if let Some(out) = out.get_mut(first) {
            out.push(c);
        }
    }
    let on = |c: usize, k: usize| along.get(c).and_then(|a| a.get(k)).copied().unwrap_or(0.0);
    let [_, inside, _] = &mut out;
    inside.sort_by(|&a, &b| on(a, 0).total_cmp(&on(b, 0)));
    for w in inside.windows(2) {
        let &[a, b] = w else { continue };
        if let Some(section) = (0..total.len()).find(|&k| on(a, k) >= on(b, k)) {
            return Err(Label::Connector(a).crosses(Label::Connector(b), section));
        }
    }
    Ok(out)
}

/// Checks that the places come round every section in the order they come round the first:
/// `places[i]` is what the place is and how far along each section it is.
pub(super) fn one_order(places: &[(Label, Vec<f64>)], total: &[f64]) -> Result<(), LoftError> {
    let Some(((head, from), rest)) = places.split_first() else {
        return Ok(());
    };
    // How far round section `k` a place is from the first of them.
    let on = |at: &[f64], k: usize| {
        let (x, x0, l) = (at.get(k)?, from.get(k)?, total.get(k)?);
        Some((x - x0).rem_euclid(*l))
    };
    let order = |k: usize| {
        let mut order: Vec<usize> = (0..rest.len()).collect();
        let key = |i: usize| rest.get(i).and_then(|r| on(&r.1, k)).unwrap_or(0.0);
        order.sort_by(|&a, &b| key(a).total_cmp(&key(b)).then(a.cmp(&b)));
        order
    };
    let first = order(0);
    if (1..total.len()).all(|k| order(k) == first) {
        return Ok(());
    }
    // Places that meet on a section have no order there.
    let before = |a: &[f64], b: &[f64], k: usize| {
        let (x, y, l) = (on(a, k)?, on(b, k)?, *total.get(k)?);
        let apart = !near(x, 0.0, l) && !near(y, 0.0, l) && !near(x, y, l);
        apart.then_some(x < y)
    };
    for (i, (a, at_a)) in rest.iter().enumerate() {
        for (b, at_b) in rest.iter().skip(i + 1) {
            let mut turns = (0..total.len()).filter_map(|k| Some((k, before(at_a, at_b, k)?)));
            let Some((_, first)) = turns.next() else {
                continue;
            };
            if let Some((section, _)) = turns.find(|t| t.1 != first) {
                return Err(match (a, b) {
                    (Label::Rail(_), Label::Rail(_)) => head.crosses(*a, section),
                    _ => a.crosses(*b, section),
                });
            }
        }
    }
    Ok(())
}

/// A section cut at its connectors' points.
pub(super) struct Pinned {
    pub(super) pieces: Vec<Piece>,
    pub(super) marks: Vec<Mark>,
    /// The piece as given each is part of.
    pub(super) from: Vec<usize>,
}

/// The section `pieces`, closed or not, with the `marks` of its vertices, cut at the `spots` of the
/// connectors that are not another one (`same`), each a pinned vertex: the nearest one within
/// [`MIN_EDGE`] along the section, or a cut.
pub(super) fn pinned(
    pieces: &[Piece],
    marks: &[Mark],
    spots: &[Spot],
    same: &[Option<usize>],
    closed: bool,
    section: usize,
) -> Result<Pinned, LoftError> {
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let coincide = |a: usize, b: usize| {
        LoftError::Refused(LoftRefusal::ConnectorsCoincide {
            first: a.min(b),
            second: a.max(b),
            section,
        })
    };
    let n = pieces.len();
    let mut marks = marks.to_vec();
    marks.push(Mark::Kept);
    let mut cuts: Vec<Vec<Cut>> = vec![Vec::new(); n];
    for (c, (spot, same)) in spots.iter().zip(same).enumerate() {
        if same.is_some() {
            continue;
        }
        let length = pieces.get(spot.piece).ok_or_else(bad)?.length();
        let vertex = if spot.share * length < MIN_EDGE {
            spot.piece
        } else if (1.0 - spot.share) * length < MIN_EDGE {
            spot.piece + 1
        } else {
            let mark = Mark::Pinned(c);
            let cuts = cuts.get_mut(spot.piece).ok_or_else(bad)?;
            cuts.push(Cut {
                at: spot.share,
                mark,
            });
            continue;
        };
        let vertex = if closed { vertex % n } else { vertex };
        let mark = marks.get_mut(vertex).ok_or_else(bad)?;
        if let Mark::Pinned(first) = *mark {
            return Err(coincide(first, c));
        }
        *mark = Mark::Pinned(c);
    }
    marks.pop();
    for cuts in &mut cuts {
        cuts.sort_by(|a, b| a.at.total_cmp(&b.at));
    }
    let from = cuts.iter().enumerate();
    Ok(Pinned {
        pieces: cut(pieces, &cuts)?,
        from: from
            .flat_map(|(i, c)| core::iter::repeat_n(i, c.len() + 1))
            .collect(),
        marks: cut_marks(&marks, &cuts),
    })
}

/// A place on the loop a circle follows that the circle has at an angle of its own.
#[derive(Debug, Clone, Copy)]
pub(super) struct Pin {
    /// The place: the number of a vertex, and the fraction of the piece after it.
    pub(super) at: f64,
    /// How far along the loop it is.
    pub(super) along: f64,
    pub(super) angle: f64,
    pub(super) label: Label,
}

/// The `breaks` of circle `section`, increasing angles of one turn, turned and spread so that each
/// pin's place is at its angle: between two pins each break keeps its share of the angle. The loop
/// the circle follows is `total` long.
pub(super) fn turned_breaks(
    breaks: &[f64],
    mut pins: Vec<Pin>,
    radius: f64,
    total: f64,
    section: usize,
) -> Result<Vec<f64>, LoftError> {
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let count = breaks.len() as f64;
    let first = *breaks.first().ok_or_else(bad)?;
    // The angle the breaks have at a place, which may be up to a turn on.
    let angle_at = |at: f64| {
        let (turns, at) = ((at / count).floor(), at.rem_euclid(count));
        let i = at as usize;
        let a = breaks.get(i).copied().unwrap_or(first);
        let b = breaks.get(i + 1).copied().unwrap_or(first + TAU);
        a + (at - i as f64) * (b - a) + TAU * turns
    };
    pins.sort_by(|a, b| a.at.total_cmp(&b.at));
    let mut kept: Vec<Pin> = Vec::with_capacity(pins.len() + 1);
    for p in pins {
        let Some((&head, &last)) = kept.first().zip(kept.last()) else {
            kept.push(p);
            continue;
        };
        let step = (p.angle - last.angle).rem_euclid(TAU);
        let here = |q: &Pin| near(p.along, q.along, total);
        let there = |q: &Pin| {
            near(
                radius * (p.angle - q.angle).rem_euclid(TAU),
                0.0,
                radius * TAU,
            )
        };
        if [head, last].iter().any(|q| here(q) && there(q)) {
            // A rail through a connector's point.
            continue;
        }
        let angle = last.angle + step;
        if here(&last) || there(&last) || angle >= head.angle + TAU - MIN_SWEEP {
            return Err(last.label.crosses(p.label, section));
        }
        kept.push(Pin { angle, ..p });
    }
    let head = *kept.first().ok_or_else(bad)?;
    let tail = *kept.last().ok_or_else(bad)?;
    kept.push(Pin {
        at: head.at + count,
        angle: head.angle + TAU,
        ..head
    });
    let turned = (0..breaks.len())
        .map(|i| {
            // A break before the first pin is a turn on, after the last.
            let i = i as f64;
            let (at, turn) = if i < head.at {
                (i + count, TAU)
            } else {
                (i, 0.0)
            };
            let next = kept.partition_point(|p| p.at <= at).min(kept.len() - 1);
            let (a, b) = (
                kept.get(next.saturating_sub(1)).ok_or_else(bad)?,
                kept.get(next).ok_or_else(bad)?,
            );
            let (from, to) = (angle_at(a.at), angle_at(b.at));
            if to - from <= MIN_SWEEP {
                return Err(a.label.crosses(b.label, section));
            }
            let share = (angle_at(at) - from) / (to - from);
            Ok(a.angle + share * (b.angle - a.angle) - turn)
        })
        .collect::<Result<Vec<f64>, _>>()?;
    let apart = |w: &[f64]| matches!(w, [a, b] if b - a > MIN_SWEEP);
    let round = turned.first().zip(turned.last());
    if !turned.windows(2).all(apart) || round.is_none_or(|(a, b)| b - a >= TAU - MIN_SWEEP) {
        // Pins too close for the breaks between them.
        return Err(head.label.crosses(tail.label, section));
    }
    Ok(turned)
}
