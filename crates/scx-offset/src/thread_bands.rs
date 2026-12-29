// Written for solidcorex. Apache-2.0.
//! A thread whose grown turns run into each other, taken off in bands (row `PF10713`).
//!
//! A thread's groove grown by a wall gets wider along the axis with the wall. From some wall on
//! (0.2157 for an M6x1 bore) it is wider than the pitch: each turn runs into the next, faces and
//! edges of the groove are used up in part, and no move of the faces one by one gives the body.
//! The grown groove is a union all the same, and a union can be taken off a body piece by piece.
//!
//! **The bands.** At a radius `r` the groove grown by `w` reaches over an interval of heights,
//! from the lower flank moved by `w` to the upper one moved by `w`. A band is the same groove with
//! its bore, floor and ends moved by `w` and its flanks by `a` and `b`, neither past `w`, so it lies
//! inside the grown groove. The first band has `a = w`, the last `b = w`, and from each band to
//! the next `a` falls and `b` rises by the same step. So the bands together are the grown groove
//! where, at every radius from the moved bore to the moved floor,
//! - each band is narrower than the pitch, so its own turns stand apart and it is a body the
//!   moves give, and
//! - the lower side of each band's successor lies under the upper side of the band: no gap is
//!   left between them.
//!
//! Both are proved over the whole range of radii, from the screw sweeps themselves
//! ([`scx_surface::ThreadGroove`]). The outermost flanks are the true ones, moved by `w`; every
//! other flank lies inside a neighbour and is gone.
//!
//! **What a made flank may be off by** ([`Flank::allowed`]), each flank for itself: the distance
//! of the body's own net from the sweep it is read as; the fit of the moved line, no more than
//! the body's fitting bound, or the offset is refused; and the new sweep's net's distance from
//! that sweep. The last is the source sweep's own, whose lift between two stations hangs on the
//! pitch and the stations alone and whose rounding grows with the size, taken as much larger as
//! the moved groove reaches out past the line's least radius. Both proofs hold with every flank
//! that far off either way.
//!
//! **Apart** is another matter: it says that the sweeps' turns stand apart, so that the body goes
//! the way of any other. It does not say that stored walls do; the ordinary offset's own checks
//! answer for those.
//!
//! **How many.** With `P` the pitch, `D` how much wider the grown groove is at its widest
//! radius than at its narrowest, and `X` how far its greatest width passes the pitch, `k + 1`
//! bands of equal width share the room `P - D` evenly between the strip left between the turns
//! of one band and the overlap of two when each is `((P - D) k - X) / (2 k + 1)`. The count is
//! the least that gives each a tenth of the room by the widths at the two end radii: fewer bands
//! leave thinner strips, more cost more Booleans, and the body is the same. The tenth is what the
//! plan aims at; proved is that both are there. At most [`BANDS`] are planned, each made when it is
//! asked for.
//!
//! **Where.** Whether the turns meet is read up front ([`Turns`]), never from an offset's
//! refusal. A thread not read (a flank that is no line's sweep, one in pieces, several starts,
//! a groove without a floor, whose room is nought), or whose bands are not proved, goes the way
//! of any other body.
//!
//! The pin refuses such a thread: its section certificate finds that the land between two turns
//! is "replaced by a helical crossing" and asks for other adjacency (`section_order::Band::certify`).

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_surface::one_to_one::Halted;
use scx_surface::{Cylinder, FlankLine, OverRadii, Surface, ThreadGroove, as_screw_within};

use crate::error::OffsetError;

/// The least share of the room each strip and each overlap has (module docs, **How many**).
const SHARE: f64 = 0.1;

/// The most bands a thread is taken off in. One that needs more passes its pitch by over fifty
/// times the room it has (module docs, **How many**).
const BANDS: u32 = 64;

/// The turns of a thread's groove once its faces have moved.
pub(crate) enum Turns {
    /// They stand apart: the move is any other body's.
    Apart,
    /// They run into each other, or are not proved apart: the bands the groove is taken off in.
    Meet {
        /// The groove's two flanks.
        flanks: [FaceId; 2],
        /// The bands, proved.
        bands: Bands,
    },
}

/// The bands of a thread: how far the two flanks of each move out of the groove.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bands {
    wall: f64,
    /// The second flank's move in the first band.
    high: f64,
    /// One less than there are bands.
    steps: u32,
}

impl Bands {
    /// The moves of each band, the first to the last.
    pub(crate) fn moves(self) -> impl Iterator<Item = [f64; 2]> {
        let step = (self.wall - self.high) / f64::from(self.steps);
        (0..=self.steps).map(move |i| {
            // the last flank's move is the wall itself, to the last bit
            if i == self.steps {
                [self.high, self.wall]
            } else {
                let done = step * f64::from(i);
                [self.wall - done, self.high + done]
            }
        })
    }
}

/// What a reading of a body's thread spends, and what stops it.
pub(crate) struct Work<'a> {
    pub(crate) budget: &'a mut Budget,
    pub(crate) stop: &'a Stop,
}

impl Work<'_> {
    pub(crate) fn pay(&mut self, units: u64) -> Result<(), Halted> {
        self.stop.check().map_err(|_| Halted::Stopped)?;
        self.budget.charge(units).map_err(Halted::Exhausted)
    }
}

pub(crate) const fn halted(h: Halted) -> OffsetError {
    match h {
        Halted::Stopped => OffsetError::Stopped,
        Halted::Exhausted(_) => OffsetError::Exhausted,
    }
}

/// Which side of its faces a thread's groove is.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Groove {
    /// The space a body's thread leaves; it grows as the faces move into the body.
    Space,
    /// The material of a tool, which grows as its faces move out.
    Material,
}

/// Whether the solid is on the front of `face`; `None` with solid on both sides or neither.
fn solid_in_front(face: Face<'_>) -> Option<bool> {
    let solid = |side| face.shell(side).region().is_solid();
    let (front, back) = (solid(FaceSide::Front), solid(FaceSide::Back));
    (front != back).then_some(front)
}

/// One flank: its face, its line, which way along the line's normal the groove grows, and how
/// far its nets may stand from the sweeps they are of.
struct Flank {
    face: FaceId,
    line: FlankLine,
    grows: f64,
    gaps: Gaps,
}

/// How far a flank's nets may stand from their sweeps.
#[derive(Clone, Copy, Debug)]
struct Gaps {
    /// The face's own net from the sweep it is read as.
    input: f64,
    /// The net of that sweep from it.
    net: f64,
}

impl Flank {
    /// The flank `face` is, or `None`: a unit for a net or a procedural wall, however long its turn or its
    /// law, and a net pays for its knots and points as they are read ([`as_screw_within`]).
    fn of(face: Face<'_>, groove: Groove, work: &mut Work<'_>) -> Result<Option<Self>, Halted> {
        let read = as_screw_within(face.surface(), work.budget, work.stop)?;
        Ok(read.and_then(|(sweep, input)| Self::swept(face, groove, &sweep, input)))
    }

    /// The flank `face` is, read as the sweep `read` its net stands `input` from.
    fn swept(face: Face<'_>, groove: Groove, read: &Surface, input: Option<f64>) -> Option<Self> {
        // `read` is the sweep, so the net is not built again here
        let line = FlankLine::of(read)?;
        let Surface::Procedural(sweep) = read else {
            return None;
        };
        let net = sweep.bound();
        // Out of the solid is to the front where the solid is behind.
        let front = solid_in_front(face)? == (groove == Groove::Space);
        Some(Self {
            face: face.id(),
            line,
            grows: if front { 1.0 } else { -1.0 },
            gaps: Gaps {
                input: input.unwrap_or(net),
                net,
            },
        })
    }

    /// How far off the flank made of this one, moved out to the radius `far`, may be
    /// (module docs); `fit` is the most the fit of a moved line may be.
    fn allowed(&self, far: f64, fit: f64) -> f64 {
        allowed(&self.line, self.gaps, far, fit)
    }
}

/// [`Flank::allowed`].
fn allowed(line: &FlankLine, gaps: Gaps, far: f64, fit: f64) -> f64 {
    let (origin, axis) = (line.origin, line.axis.as_vec());
    let least = line
        .points
        .iter()
        .map(|&p| {
            let v = p - origin;
            (v - axis * v.dot(axis)).length()
        })
        .fold(f64::INFINITY, f64::min);
    gaps.input + fit + gaps.net * (1.0 + far / least)
}

/// The cylinders beside `face` with their radii about the screw of `line`, each moved as `moved`
/// says a face goes out of the solid, and how far from those a point of the cylinder beside the
/// thread may be: its axis need not be the screw's to the last bit.
fn beside(
    body: &Brep,
    face: Face<'_>,
    line: &FlankLine,
    moved: &impl Fn(FaceId) -> f64,
    zone: f64,
    work: &mut Work<'_>,
) -> Result<(Vec<(FaceId, f64)>, f64), Halted> {
    let mut seen = BTreeSet::new();
    let mut radii = Vec::new();
    let mut off = 0.0_f64;
    for x in face.uses().flat_map(|u| u.edge().fins()) {
        work.pay(1)?;
        if x.face == face.id() || !seen.insert(x.face) {
            continue;
        }
        let Some(other) = body.face(x.face) else {
            continue;
        };
        let Surface::Cylinder(c) = other.surface() else {
            continue;
        };
        let Some(by) = off_axis(line, c, zone) else {
            continue;
        };
        off = off.max(by);
        let out = if crate::features::hollow_round(other) {
            -1.0
        } else {
            1.0
        };
        radii.push((x.face, c.radius().mm() + out * moved(x.face)));
    }
    Ok((radii, off + zone))
}

/// How far from its radius about the screw of `line` a point of `c` beside the thread may be; `None`
/// where the two have not one axis.
fn off_axis(line: &FlankLine, c: &Cylinder, zone: f64) -> Option<f64> {
    let (origin, axis, turn) = (line.origin, line.axis.as_vec(), line.turn);
    let w = c.frame().origin() - origin;
    let (tilt, aside) = (
        // and what the cross of two all but equal directions rounds
        c.frame().z().as_vec().cross(axis).length() + 4.0 * f64::EPSILON,
        (w - axis * w.dot(axis)).length(),
    );
    let rise = line.pitch.abs() * (turn.min().abs().max(turn.max().abs()) / TAU + 1.0);
    let reach = (line.points.iter())
        .map(|&p| (p - c.frame().origin()).length())
        .fold(rise + c.radius().mm(), |a, b| a + b);
    (tilt <= 1.0e-9 && aside <= zone).then_some(aside + 2.0 * tilt * reach)
}

/// The radii of cylinders [`beside`] a flank, the lesser of two within a zone, in order.
fn apart_by(zone: f64, beside: Vec<(FaceId, f64)>) -> Vec<f64> {
    let mut radii: Vec<f64> = beside.into_iter().map(|x| x.1).collect();
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| (*a - *b).abs() <= zone);
    radii
}

/// The turns of the thread in `body` once each face `f` has moved `moved(f)` out of the solid;
/// `None` where `body` has no thread read (module docs, **Where**), or its bands are not proved.
///
/// # Errors
///
/// [`OffsetError::Stopped`], and [`OffsetError::Exhausted`] where `work`'s budget runs out: a unit
/// for each face, each net and each use of a flank's edges, those of a net's reading
/// ([`scx_surface::net_screw_within`]) and of [`ThreadGroove`]'s questions.
pub(crate) fn turns(
    body: &Brep,
    groove: Groove,
    moved: impl Fn(FaceId) -> f64,
    work: &mut Work<'_>,
) -> Result<Option<Turns>, OffsetError> {
    read(body, groove, moved, work).map_err(halted)
}

fn read(
    body: &Brep,
    groove: Groove,
    moved: impl Fn(FaceId) -> f64,
    work: &mut Work<'_>,
) -> Result<Option<Turns>, Halted> {
    let mut flanks: [Option<Flank>; 2] = [None, None];
    for face in body.faces() {
        work.pay(1)?;
        let Some(flank) = Flank::of(face, groove, work)? else {
            continue;
        };
        // a third flank is a thread of several starts, or one in pieces
        let Some(free) = flanks.iter_mut().find(|f| f.is_none()) else {
            return Ok(None);
        };
        *free = Some(flank);
    }
    let [Some(a), Some(b)] = flanks else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let mut near = |x: &Flank| match body.face(x.face) {
        Some(f) => beside(body, f, &x.line, &moved, zone, work),
        None => Ok((Vec::new(), 0.0)),
    };
    let ((of_a, off_a), (of_b, off_b)) = (near(&a)?, near(&b)?);
    let (of_a, of_b) = (apart_by(zone, of_a), apart_by(zone, of_b));
    let ([r0, r1], [s0, s1]) = (of_a.as_slice(), of_b.as_slice()) else {
        return Ok(None);
    };
    let off = off_a.max(off_b);
    let radii = [r0.min(*s0) - off, r1.max(*s1) + off];
    let sign = if groove == Groove::Material {
        1.0
    } else {
        -1.0
    };
    let wall = [sign * moved(a.face), sign * moved(b.face)];
    if radii[0] <= 0.0 || radii[0] >= radii[1] || wall[0] != wall[1] || wall[0] <= 0.0 {
        return Ok(None);
    }
    let Some(read) = ThreadGroove::new([(&a.line, a.grows), (&b.line, b.grows)]) else {
        return Ok(None);
    };
    let thread = Thread {
        groove: read,
        radii,
        wall: wall[0],
        slack: {
            let fit = body.resolution().approx().mm();
            [&a, &b].map(|x| x.allowed(radii[1], fit) + zone)
        },
    };
    // Less than a turn, its ends moved out too, has nothing over it to run into.
    let round = |x: &Flank| x.line.turn.max() - x.line.turn.min();
    let round = round(&a).max(round(&b));
    let ends = 2.0 * fmath::asin((thread.wall / radii[0]).min(1.0));
    if round + ends < TAU * (1.0 - 1.0e-9) {
        return Ok(Some(Turns::Apart));
    }
    thread.turns([a.face, b.face], work)
}

/// A thread read for its bands.
struct Thread {
    groove: ThreadGroove,
    /// The radii of the moved bore and floor, the lesser first.
    radii: [f64; 2],
    wall: f64,
    /// How far off each flank may be once made ([`Flank::allowed`]).
    slack: [f64; 2],
}

impl Thread {
    /// The turns of the thread with the flanks `flanks`; `None` where its bands are not proved.
    fn turns(&self, flanks: [FaceId; 2], work: &mut Work<'_>) -> Result<Option<Turns>, Halted> {
        let (w, pitch) = (self.wall, self.groove.pitch());
        let (budget, stop) = (&mut *work.budget, work.stop);
        // of the sweeps, not of the walls stored for them (module docs, **Apart**)
        if (self.groove).turns_apart([w, w], self.radii, budget, stop)? == OverRadii::Everywhere {
            return Ok(Some(Turns::Apart));
        }
        let Some(bands) = self.planned(pitch, work)? else {
            return Ok(None);
        };
        let (budget, stop) = (&mut *work.budget, work.stop);
        let [sa, sb] = self.slack;
        // The plan is reckoned at the two ends of the radii; here it is proved between them too.
        let mut before: Option<f64> = None;
        for [a, b] in bands.moves() {
            let wide = [a + sa, b + sb];
            if (self.groove).turns_apart(wide, self.radii, budget, stop)? != OverRadii::Everywhere {
                return Ok(None);
            }
            if let Some(over) = before.replace(b) {
                let shared = [a - sa, over - sb];
                if (self.groove).open(shared, self.radii, budget, stop)? != OverRadii::Everywhere {
                    return Ok(None);
                }
            }
        }
        Ok(Some(Turns::Meet { flanks, bands }))
    }

    /// The bands, reckoned from the widths at the two ends of the radii (module docs, **How
    /// many**): numbers alone, no band is made. `None` past [`BANDS`].
    ///
    /// # Errors
    ///
    /// The stop; the budget, also where it has less left than the least the bands' proofs ask.
    fn planned(&self, pitch: f64, work: &mut Work<'_>) -> Result<Option<Bands>, Halted> {
        let w = self.wall;
        let (budget, stop) = (&mut *work.budget, work.stop);
        let mut at = |moves: [f64; 2], r: f64| {
            (self.groove.width(moves, Ivl::from(r), budget, stop)).map(|x| x.map(Ivl::mid))
        };
        let [near, far] = self.radii;
        let (Some(a), Some(b)) = (at([w, w], near)?, at([w, w], far)?) else {
            return Ok(None);
        };
        let (widest, most, least) = if a >= b { (near, a, b) } else { (far, b, a) };
        let (room, over) = (pitch - (most - least), most - pitch);
        if room <= 0.0 {
            return Ok(None);
        }
        let (needed, each) = (over + SHARE * room, room * (1.0 - 2.0 * SHARE));
        // Counted, not divided out: a room of next to nothing asks for more than can be counted.
        let Some(count) = (1..BANDS).find(|&k| each * f64::from(k) >= needed) else {
            return Ok(None);
        };
        let steps = f64::from(count);
        let strip = (room * steps - over) / (2.0 * steps + 1.0);
        // The upper move of the first band, for its width to be the pitch less the strip; the
        // width runs almost evenly with the move, so a few secants give it.
        let want = pitch - strip;
        let (mut from, mut high) = ((w, most), 0.0);
        for _ in 0..4 {
            let Some(got) = at([w, high], widest)? else {
                return Ok(None);
            };
            let rate = (from.1 - got) / (from.0 - high);
            if !(rate.is_finite() && rate > 0.0) {
                break;
            }
            from = (high, got);
            if (want - got).abs() <= 1.0e-9 * pitch {
                break;
            }
            high += (want - got) / rate;
        }
        if !(high.is_finite() && high < w) {
            return Ok(None);
        }
        // Each band asks one question of its own and one with the next.
        let least = 2 * u64::from(count) + 1;
        if work.budget.remaining() < least {
            work.budget.charge(least).map_err(Halted::Exhausted)?;
        }
        Ok(Some(Bands {
            wall: w,
            high,
            steps: count,
        }))
    }
}

/// The moves `asks` of a tool with those of its thread's `flanks` as `band` says: a unit for each,
/// paid before the list is made.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn band_of(
    asks: &[(FaceId, Length)],
    flanks: [FaceId; 2],
    band: [f64; 2],
    work: &mut Work<'_>,
) -> Result<Vec<(FaceId, Length)>, OffsetError> {
    work.pay(asks.len() as u64).map_err(halted)?;
    let moves = asks.iter().map(|&(f, d)| {
        let of = flanks.iter().zip(band).find(|(g, _)| **g == f);
        (f, of.map_or(d, |(_, by)| Length::from_mm(by)))
    });
    Ok(moves.collect())
}

mod meeting;
pub(crate) use meeting::{Land, Meeting, flank_faces, flanks_meet};
mod turned;
pub(crate) use turned::turned_off;

#[cfg(test)]
mod tests;
