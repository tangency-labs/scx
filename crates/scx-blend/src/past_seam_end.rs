// Written for solidcorex. Apache-2.0.
//! A chamfer held from its edge whose foot passes a smooth seam of its wall beyond the seam's end,
//! outside the part (row `PF11877`). Inside the part the foot rolls onto the face across the seam
//! ([`crate::trace`]'s roll-on pieces). Past an open end the wall runs on as the part's walls would:
//! the foot changes to the next face at the seam's line carried on. A piece holds each foot on one
//! surface, so it keeps to the first wall there, and what of those sections is still in the part
//! stands off by as much of the feet's distance as their share of the chord.
//!
//! Such a blend is refused once it stands off by more than the body's zone ([`checked`]), and built
//! where none does as far as it is read. Read on the finished faces: a point on a face's boundary is a
//! station and a share of its chord, and a chord is in the part from the kept foot as far as that
//! boundary. So the farthest any point stands off is on the boundary. The other section is the one of
//! the same blend with the next face for its support, led over the first wall
//! ([`scx_surface::blend::RolledOff`]): both walls' own surfaces are compared, no angle or volume.
//!
//! The boundary is sampled, at the ends of [`PARTS`] parts of each stretch and by halving beside the
//! farthest of them: a shift is a measured one, no bound of the greatest. A chamfer's net held along a
//! wall that is no plane owes [`Owed::ChamferAlong`] already. One that is a plane itself owes nothing
//! until this: its feet run along two lines, so the stations at which one is past a seam's line are an
//! interval, and a stretch of its boundary that keeps out of it, or in it is off by less than the zone by
//! the length left alone, is clear with nothing sampled ([`Sheet::cleared`]). Where the samples decide a
//! stretch, that a foot is past or that none is, the face owes it.
//!
//! The same faces are asked whether a foot runs back against the edge (row `PF11737`): on a wall that
//! bends round the edge it does from the size at which it stands still, and the body then has a cusp
//! along that foot. The march sees it only where a station stands past the bend's tightest place, so a
//! size just past the limit was built. It is too large once past it by more than the zone
//! ([`Sheet::runs_on`]).
//!
//! A foot that passes the seam between its ends and has not rolled on is another fault, row `PF11946`:
//! it is left as it is.
//!
//! Read where the seam is a line. A curved seam has no one way on past its end; there the wall is
//! kept, as before.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;
use std::sync::Arc;

use scx_brep::op::{Cx, Scratch, owe_on_face};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::circle_gap::{conic_range, distance_range};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::expansion::{dot3, sub3, vec3};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, BlendNet, RolledOff, Section, Side, Size, Support};
use scx_surface::{Definition, Surface, SurfaceError};

use crate::insert::{Blended, MadeBlend};
use crate::{InsertError, TraceError};

/// The parts each stretch of a face's boundary is read in.
const PARTS: u32 = 16;

/// The halvings that place the farthest point between two parts.
const HALVINGS: u32 = 12;

/// The halvings that place a station on a stretch of the boundary, down to its doubles.
const PLACED: u32 = 52;

/// The points of a net read between two looks at the stop.
const POLL: usize = 64;

/// How near (mm) to a flat chamfer's foot a boundary stands on it: a thousandth of the zone, and over
/// what the foot itself is settled to.
const ON: f64 = 1e-8;

/// The share of the chord from which a net's boundary runs along the foot. Of a net alone, whose debt is
/// owed whatever it tells: a share says nothing of a distance.
const ON_FOOT: f64 = 1.0 - 1e-9;

/// The mean rate between two parts under which the least one between them may be below zero.
const SLOW: f64 = 0.2;

/// How near (mm) along the edge a station is to one at which the foot stands on the part, to be no other:
/// a square end's own stations, written with their rounding.
const SAME: f64 = 1e-9;

/// The work a section's length read over a wall is paid for as: its station and its quadrature.
const LENGTH_WORK: u64 = 64;

/// The work a conic's range is paid for as: its terms are added exactly.
const CONIC_WORK: u64 = 64;

/// The least square of a run's rate and of a chord that a range is told on. On less, what a product loses
/// below the doubles' normal range might not be far under [`Flat::blur`].
const LEAST: f64 = 1e-20;

/// The residual a foot has settled at, far under any zone.
const SETTLED: f64 = 1e-9;

/// A smooth straight edge of a wall, its line carried on past its ends, and the face across it.
struct Seam {
    edge: EdgeId,
    onto: FaceId,
    /// Along the edge, in the sense of its curve, and into the wall from it.
    line: Line,
    into: Vec3,
    length: f64,
    fin: Sense,
    /// The parameters on the wall of the line's first point.
    seed: Point2,
}

impl Seam {
    /// What the coordinates of its points add up to at most, for their rounding.
    fn size(&self) -> f64 {
        added(self.line.origin() - Point3::ORIGIN) + 2.0 * self.length
    }

    /// How far `q` stands from the line on the wall's side, negative past it.
    fn behind(&self, q: Point3) -> f64 {
        (q - self.line.origin()).dot(self.into)
    }

    /// Whether the section square to `along` at `from` crosses the line beyond the edge's ends. Between
    /// them the foot passes the seam inside the part, which is not read here (row `PF11946`).
    fn beyond(&self, from: Point3, along: Vec3) -> bool {
        let at = (from - self.line.origin()).dot(along) / self.line.direction().dot(along);
        // a section along the line has no one crossing
        at.is_finite() && !(0.0..=self.length).contains(&at)
    }

    /// The length a foot at `foot`, held `along` from `from` over the wall, may at most have left when
    /// its section, square to `run`, comes to the line: the whole length less the straight way to the
    /// line's point in the section, which no way over a wall is shorter than. `None` where the line is
    /// not between the two: the way to that point and on to the foot is then longer than `along`, by more
    /// than `slack`, whatever the wall's shape. A wall that turns less than some 147 degrees in the
    /// section and still comes to the foot some other way is told so; past that one may be taken for a
    /// passed seam, and is then solved.
    fn left(&self, from: Point3, foot: Point3, run: Vec3, along: f64, slack: f64) -> Option<f64> {
        let dir = self.line.direction();
        let at = (from - self.line.origin()).dot(run) / dir.dot(run);
        let x = self.line.origin() + dir * at;
        let left = along + slack - from.distance(x);
        (left >= x.distance(foot)).then_some(left)
    }
}

/// A foot past a seam's line.
#[derive(Debug, Clone, Copy)]
struct Past {
    /// Its station.
    station: f64,
    /// How far past the line it stands.
    by: f64,
    /// The most the face can stand off there: each of the two feet, on the wall carried on and on the
    /// next face, has the same length left from the line on, so they are no farther apart than twice
    /// that. Without bound where the other foot turns with this one ([`Size::Angled`]).
    most: f64,
}

/// `made`, the blend of `body`, where no foot past a seam's end puts it off by more than the zone.
/// The work is charged to what `spent`, the blend's own, left of the operation's budget, and is in
/// the report.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where a foot runs back; [`InsertError::PastSeamEnd`] where one past a seam's end
/// puts it off; [`InsertError::PastSeamEndUndecided`] where the foot on
/// the next face is not found and could stand off by more; a spent budget and a stop.
// perf: PF11877: on every face of a chamfer held from its edge: the walls' smooth straight edges, and
// where a wall has one, some 17 points for each stretch of the face's boundary. Two stations are solved
// only at a point whose foot is past the seam by enough to matter
pub(crate) fn checked(
    body: &Brep,
    mut made: Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let read = each_face(body, &made, &mut budget, cx.stop).and_then(|sampled| {
        owed_on(&mut made, &sampled, cx.scratch, |w| {
            pay(w, &mut budget, cx.stop)
        })
    });
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    read?;
    made.done.report.work += work;
    Ok(made)
}

/// Records on each of the `sampled` faces of `made` that samples decided it, and warns of it. `pay` takes
/// the work before it is done.
fn owed_on(
    made: &mut Blended,
    sampled: &[FaceId],
    scratch: &mut Scratch,
    mut pay: impl FnMut(u64) -> Result<(), InsertError>,
) -> Result<(), InsertError> {
    let done = &mut made.done;
    for &f in sampled {
        let said = owe_on_face(&mut done.body, scratch, f, Owed::ChamferAlong, &mut pay)?;
        done.report.warnings.extend(said);
    }
    if !sampled.is_empty() {
        pay(done.report.warnings.len() as u64)?;
        done.report.warnings.sort();
        done.report.warnings.dedup();
    }
    Ok(())
}

/// A face of the blend, as its points are read.
struct Sheet<'a> {
    face: scx_brep::Face<'a>,
    /// The chamfer held from its edge: of a plane, whatever its size was given as, its feet's distances.
    blend: Cow<'a, Blend>,
    chart: Chart<'a>,
}

/// How a face's parameters tell a station and a share of its chord.
enum Chart<'a> {
    /// The blend's net: `u` along the spine, `v` over the chord, each as it is or turned about.
    Net { net: &'a BlendNet, flip: [bool; 2] },
    /// A plane: the edge is a line and both feet run along it at its own rate.
    Flat(Flat),
}

/// A chamfer that is a plane.
#[derive(Debug, Clone, Copy)]
struct Flat {
    /// The edge's point at station `t`, and its rate.
    t: f64,
    on: Point3,
    run: Vec3,
    /// From the edge to each foot, the same at every station.
    feet: [Vec3; 2],
}

/// A point of the face: its station, the parameter the face's stations run by there, and how far along
/// the chord it is from the first foot.
#[derive(Debug, Clone, Copy)]
struct Spot {
    station: f64,
    run: f64,
    v: f64,
}

/// What a stretch of a flat face's boundary may reach and what it does, with no sampling.
#[derive(Debug, Clone, Copy)]
struct Reach {
    /// The least and the most of the stations and of the shares `v`, rounded outward: none on the stretch
    /// is outside them, and a net's points may be.
    station: [f64; 2],
    v: [f64; 2],
    /// The stations of its two ends, in order: the stretch, being one piece, comes to every one between
    /// them, wherever it turns back.
    ends: [f64; 2],
    /// The vertices it ends at, in the same order.
    at: [Option<VertexId>; 2],
    /// How far the ends' stations may be off by their rounding.
    slack: f64,
    /// The chord's length, and how far (mm) the places the shares are read at may be off by their rounding:
    /// without bound for a kind whose terms are not bounded here.
    chord: f64,
    off: f64,
}

/// What each use of a flat face's boundary reaches, where that is known, and the stations one foot stands
/// on the part at.
type Reached<'r> = (&'r [Option<Reach>], &'r [[f64; 2]]);

/// What [`Sheet::on_wall`] tells: the uses the wall itself is past the seam at, the stations the foot stands
/// at, and whether three places of a use told it to run along a foot.
type OnWall = (Vec<bool>, Vec<[f64; 2]>, bool);

impl Reach {
    /// Whether the whole stretch is shown to run along the foot on support `k`, by its distance.
    fn along(&self, k: usize) -> bool {
        [self.least(k), self.most(k)]
            .iter()
            .all(|share| (1.0 - share).abs() * self.chord + self.off <= ON)
    }

    /// The size of the farthest share from the other foot, which stays: past that foot shares are below
    /// zero, and a point there is moved as well, the other way.
    fn farthest(&self, k: usize) -> f64 {
        self.least(k).abs().max(self.most(k).abs())
    }

    /// The least share of the chord toward support `k`'s foot.
    fn least(&self, k: usize) -> f64 {
        if k == 0 {
            round_down(1.0 - self.v[1])
        } else {
            self.v[0]
        }
    }

    /// The most.
    fn most(&self, k: usize) -> f64 {
        if k == 0 {
            round_up(1.0 - self.v[0])
        } else {
            self.v[1]
        }
    }
}

/// A place on a face's boundary: the edge's use and its parameter.
type Place<'a> = (scx_brep::Use<'a>, f64);

/// Every face of `made` a chamfer held from its edge lies on, read; those a sample decided whose own
/// rails owe nothing.
fn each_face(
    body: &Brep,
    made: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, InsertError> {
    let mut sampled = Vec::new();
    // each wall's, read once however many chamfers stand on it
    let mut known: BTreeMap<FaceId, Vec<Seam>> = BTreeMap::new();
    for m in &made.made {
        let MadeBlend::Rolled(of) = &m.blend else {
            continue;
        };
        let Some(face) = made.done.body.face(m.face) else {
            continue;
        };
        let Some(sheet) = Sheet::of(face, of, budget, stop)? else {
            continue;
        };
        let owes = matches!(sheet.chart, Chart::Net { .. }) && sheet.blend.held_along();
        // the feet of a plane run along the edge at its own rate
        if owes {
            sheet.runs_on(body, m.edge, budget, stop)?;
        }
        let reach = sheet.reaches(budget, stop)?;
        let mut decided = false;
        for k in 0..2 {
            let covered = (reach.as_deref())
                .map(|r| covered_by(r, k, stop))
                .transpose()?;
            // a square end has no station but its foot's own
            if let (Some(r), Some(c)) = (&reach, &covered) {
                let mut all = true;
                for r in r {
                    pay(0, budget, stop)?;
                    all &= r.as_ref().is_some_and(|r| sheet.is_covered(r, k, c));
                }
                if all {
                    continue;
                }
            }
            let wall = sheet.wall(k, budget, stop)?;
            let Some(wall) = wall.filter(|&f| body.face(f).is_some()) else {
                continue;
            };
            let on = match known.entry(wall) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => e.insert(seams(body, wall, budget, stop)?),
            };
            for seam in on.iter() {
                let flat = reach.as_deref().zip(covered.as_deref());
                decided |= sheet.judged(body, (m.edge, wall, k), seam, flat, budget, stop)?;
            }
        }
        if decided && !owes {
            sampled.push(m.face);
        }
    }
    Ok(sampled)
}

/// The stations at which the foot on support `k` stands on the wall's own edge, ends in order: those
/// between the ends of a stretch that runs along the foot, rounded inward, and no others it may reach.
fn covered_by(
    reach: &[Option<Reach>],
    k: usize,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, InsertError> {
    let mut on = Vec::new();
    for r in reach {
        stop.check().map_err(|_| InsertError::Stopped)?;
        on.extend((r.as_ref().filter(|r| r.along(k))).map(|r| Stretch {
            ends: [r.ends[0] + r.slack, r.ends[1] - r.slack],
            slack: r.slack,
            at: r.at,
        }));
    }
    Ok(joined(on))
}

/// Stations a foot stands on the part at.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    /// The first and the last that are sure: its ends, rounded inward by `slack`.
    ends: [f64; 2],
    slack: f64,
    /// The vertex it ends at, at each.
    at: [Option<VertexId>; 2],
}

impl Stretch {
    /// From `a` to `b` in either order, sure as they are and of no known vertex.
    fn plain([a, b]: [f64; 2]) -> Self {
        Self {
            ends: [a.min(b), a.max(b)],
            slack: 0.0,
            at: [None; 2],
        }
    }
}

/// `stretches` in order, one where they overlap, so a station is in the last that starts below it or in
/// none. Two that only may touch, by their ends' rounding, are one where they end at one vertex, which
/// joins them; else what is between them is not covered.
fn joined(mut stretches: Vec<Stretch>) -> Vec<[f64; 2]> {
    stretches.retain(|s| s.ends[0] <= s.ends[1]);
    stretches.sort_by(|a, b| a.ends[0].total_cmp(&b.ends[0]));
    let mut out: Vec<Stretch> = Vec::new();
    for s in stretches {
        let last = out.last_mut().filter(|last| {
            let gap = s.ends[0] - last.ends[1];
            // rounded inward each by its slack, and off by as much again
            let may_touch = gap <= 2.0 * (s.slack + last.slack);
            gap <= 0.0 || (may_touch && s.at[0].is_some() && s.at[0] == last.at[1])
        });
        match last {
            Some(last) => {
                if s.ends[1] > last.ends[1] {
                    last.ends[1] = s.ends[1];
                    last.at[1] = s.at[1];
                    last.slack = s.slack;
                }
            }
            None => out.push(s),
        }
    }
    out.into_iter().map(|s| s.ends).collect()
}

/// The sizes of `v`'s coordinates, added.
fn added(v: Vec3) -> f64 {
    v.x.abs() + v.y.abs() + v.z.abs()
}

impl Flat {
    /// The plane `blend` makes along a line, read at the station of `near`. `None` where the edge is no
    /// line or a foot is not found, and where a foot has rolled off another face.
    fn of(
        blend: &Blend,
        near: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        if !matches!(blend.spine().single(), Some(Curve::Line(_)))
            || matches!(blend.size(), Size::Law(_))
            || blend.supports().iter().any(|s| s.lead().is_some())
        {
            return Ok(None);
        }
        let start = blend.spine().jet::<1>(0.0, Approach::Above);
        let run = start.d[0];
        let t = (near - start.point).dot(run) / run.dot(run);
        let on = start.point + run * t;
        let Some(seeds) = seeds(blend, [on; 2], budget, stop)? else {
            return Ok(None);
        };
        pay(1, budget, stop)?;
        let settled = blend.feet_settled_from(t, seeds).ok();
        Ok(settled.filter(|f| f.residual <= SETTLED).map(|f| Self {
            t,
            on,
            run,
            feet: f.feet.map(|p| p - on),
        }))
    }

    /// `blend` as one held from its edge: between two planes every size is, and on the next face it is the
    /// feet's distances over the walls that stay.
    fn held<'b>(&self, blend: &'b Blend) -> Option<Cow<'b, Blend>> {
        if blend.size().from_edge() {
            return Some(Cow::Borrowed(blend));
        }
        let size = Size::Chords(self.feet.map(|f| Length::from_mm(f.length())));
        let supports = blend.supports().clone();
        Blend::new(supports, blend.spine().clone(), size, blend.section())
            .ok()
            .map(|b| Cow::Owned(b.narrowing_as(blend)))
    }

    /// How far (mm) a place read against the feet may be off by its rounding, no coordinates of it adding
    /// up to more than `size`.
    fn blur(&self, size: f64) -> f64 {
        8.0 * f64::EPSILON * (self.own() + size)
    }

    /// What the coordinates of its own point and feet add up to.
    fn own(&self) -> f64 {
        let own = self.on - Point3::ORIGIN;
        [own, self.feet[0], self.feet[1]].map(added).iter().sum()
    }

    /// The shares of the chord of a piece whose products with the run and with the chord, as the doubles
    /// have it, are in the ranges `along` and `over`, each place off by at most `off` (mm) and at most
    /// `away` from the first foot. The chord is square to the run but for the feet's rounding, and what it
    /// leans by is added up by a long way along: it is taken off. Exact but for the roundings, which are
    /// enclosed; the whole line where one overflows.
    fn shares(&self, [along, over]: [(f64, f64); 2], off: f64, away: f64) -> Ivl {
        let run = vec3(self.run);
        let chord = sub3(&vec3(self.feet[1]), &vec3(self.feet[0]));
        let [rate, wide, lean] =
            [(&run, &run), (&chord, &chord), (&run, &chord)].map(|(a, b)| dot3(a, b).enclosure());
        let within = |by: f64| {
            if by.is_finite() {
                Ivl::new(-by, by)
            } else {
                Ivl::whole()
            }
        };
        let wider = |(lo, hi): (f64, f64), square: Ivl| {
            let by = Ivl::from(off).mul_ulp(square.sqrt_ulp()).hi;
            Ivl::new(lo, hi).add_ulp(within(by))
        };
        // the chord's own rounding, against every place
        let lost: Ivl = sub3(&chord, &vec3(self.feet[1] - self.feet[0]))
            .iter()
            .map(|d| Ivl::from(d.enclosure().mag()))
            .fold(Ivl::from(0.0), Ivl::add_ulp);
        let lost = within(lost.mul_ulp(Ivl::from(away)).hi);
        let drift = wider(along, rate).mul_ulp(lean).div_ulp(rate);
        let over = wider(over, wide).add_ulp(lost);
        over.sub_ulp(drift).div_ulp(wide)
    }

    /// How far the station `s` of such a place may be off.
    fn slack(&self, size: f64, s: f64) -> f64 {
        self.blur(size) / self.run.length() + self.added_to(s)
    }

    /// How far the station `s` may be off by its counting from this one's own, which may be far from zero.
    fn added_to(&self, s: f64) -> f64 {
        8.0 * f64::EPSILON * (self.t.abs() + s.abs())
    }

    /// What the piece `t` of `curve`, between the vertices `at`, reaches of the stations and of the chord:
    /// every rounding on the way goes outward, so that what is read of it may clear a stretch. `None` for a
    /// curve with no range known here.
    fn reach(
        &self,
        (curve, t): (&Curve, Extent1d),
        at: [Option<VertexId>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reach>, InsertError> {
        let across = self.feet[1] - self.feet[0];
        let (rate, wide) = (self.run.dot(self.run), across.dot(across));
        if !(rate >= LEAST && wide >= LEAST && rate.is_finite() && wide.is_finite()) {
            return Ok(None);
        }
        let of = [(self.on, self.run), (self.on + self.feet[0], across)];
        let ends = [t.min(), t.max()].map(|t| curve.point(t));
        let size = |p: Point3| added(p - Point3::ORIGIN);
        let last = t.min().abs().max(t.max().abs());
        // what the terms its points are made of add up to: they may cancel
        let mut far = size(ends[0]).max(size(ends[1]));
        // how far a conic's points are from the place its shares are read at, twice over
        let around = |c: Point3, r: f64| {
            let read = 8.0 * f64::EPSILON * (size(c) + r);
            2.0 * (added(ends[0] - of[1].0) + read + r * (t.max() - t.min()))
        };
        let mut away = None;
        let ranges = match curve {
            Curve::Nurbs(c) => {
                // a net's curve keeps within its points, whose weights are above zero; they may reach
                // farther than it does
                let mut ranges = [(f64::INFINITY, f64::NEG_INFINITY); 2];
                for some in c.points().chunks(POLL) {
                    pay(some.len() as u64, budget, stop)?;
                    for p in some {
                        far = far.max(size(Point3::from(*p)));
                        for (r, (o, n)) in ranges.iter_mut().zip(of) {
                            let d = (Point3::from(*p) - o).dot(n);
                            *r = (r.0.min(d), r.1.max(d));
                        }
                    }
                }
                // its ends are read through as many steps as its degree
                far *= 1.0 + c.degree() as f64;
                ranges.map(Some)
            }
            Curve::Circle(_) | Curve::Ellipse(_) => {
                pay(CONIC_WORK, budget, stop)?;
                // enclosed: a centre and a radius that cancel leave no rounding, and only the feet's is left
                far = 0.0;
                away = match curve {
                    Curve::Circle(c) => Some(around(c.frame().origin(), c.radius().mm())),
                    Curve::Ellipse(e) => {
                        let r = e.semi_x().mm().max(e.semi_y().mm());
                        Some(around(e.frame().origin(), r))
                    }
                    _ => None,
                };
                of.map(|(o, n)| conic_range(curve, t, o, n).map(|r| (r.holds.lo, r.holds.hi)))
            }
            Curve::Line(l) => {
                far += size(l.origin()) + last;
                of.map(|(o, n)| distance_range(curve, t, o, n))
            }
            Curve::Parabola(c) => {
                // the quadratic read is off the exact one by the rounding of its two coefficients, some
                // 3 eps of F L (L + 2) over the piece, L its farthest parameter. An extreme, a turn missed
                // by its rate's rounding too, is off by that twice, once at each one's own place: far under
                // the 64 eps this comes to
                far += size(c.frame().origin()) + 8.0 * c.focal().mm() * last * (last + 2.0);
                of.map(|(o, n)| distance_range(curve, t, o, n))
            }
            _ => [None; 2],
        };
        let [Some((a, b)), Some((v, w))] = ranges else {
            return Ok(None);
        };
        let off = self.blur(far);
        let outward = |s: f64, way: f64| {
            let s = self.t + s / rate;
            s + way * (off / self.run.length() + self.added_to(s))
        };
        let v = self.shares(
            [(a, b), (v, w)],
            off,
            away.unwrap_or_else(|| far + self.own()),
        );
        let [s, e] = ends.map(|p| self.t + (p - self.on).dot(self.run) / rate);
        // a conic is no line
        let straight = matches!(curve, Curve::Line(_) | Curve::Nurbs(_));
        Ok(Some(Reach {
            station: [outward(a, -1.0), outward(b, 1.0)],
            v: [v.lo, v.hi],
            ends: [s.min(e), s.max(e)],
            at: if s <= e { at } else { [at[1], at[0]] },
            slack: self.slack(far, s.abs().max(e.abs())),
            chord: wide.sqrt(),
            off: if straight { off } else { f64::INFINITY },
        }))
    }

    /// The edge's point at `station`.
    fn from(&self, station: f64) -> Point3 {
        self.on + self.run * (station - self.t)
    }
}

impl<'a> Sheet<'a> {
    /// `face`, made by `blend`; `None` where it is neither the net of a chamfer held from its edge nor a
    /// chamfer's plane.
    fn of(
        face: scx_brep::Face<'a>,
        blend: &'a Blend,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let (blend, chart) = match face.surface() {
            Surface::Procedural(p) => {
                let Definition::Blend(b) = p.definition() else {
                    return Ok(None);
                };
                let net = b.base();
                if !blend.size().from_edge() {
                    return Ok(None);
                }
                (
                    Cow::Borrowed(net.blend()),
                    Chart::Net {
                        net,
                        flip: b.flip(),
                    },
                )
            }
            Surface::Plane(_) => {
                if blend.section() != Section::Chord {
                    return Ok(None);
                }
                let Some(first) = face.loops().flat_map(scx_brep::Loop::uses).next() else {
                    return Ok(None);
                };
                let near = first.start().point();
                let Some(flat) = Flat::of(blend, near, budget, stop)? else {
                    return Ok(None);
                };
                let Some(held) = flat.held(blend) else {
                    return Ok(None);
                };
                (held, Chart::Flat(flat))
            }
            _ => return Ok(None),
        };
        Ok(Some(Self { face, blend, chart }))
    }

    /// The point of the boundary at `at`.
    fn spot(&self, (u, t): Place<'a>) -> Spot {
        let uv = u.uv_at(t);
        match &self.chart {
            Chart::Net {
                net,
                flip: [fu, fv],
            } => {
                let run = if *fu { -uv.x } else { uv.x };
                Spot {
                    station: net.leader().t(run),
                    run,
                    v: if *fv { -uv.y } else { uv.y },
                }
            }
            Chart::Flat(f) => {
                let q = self.face.surface().point(uv);
                let station = f.t + (q - f.on).dot(f.run) / f.run.dot(f.run);
                let across = f.feet[1] - f.feet[0];
                let v = (q - (f.from(station) + f.feet[0])).dot(across) / across.dot(across);
                Spot {
                    station,
                    run: station,
                    v,
                }
            }
        }
    }

    /// The station and the share of the chord toward support `k`'s foot at `at`.
    fn read(&self, at: Place<'a>, k: usize) -> (f64, f64) {
        let p = self.spot(at);
        (p.station, if k == 0 { 1.0 - p.v } else { p.v })
    }

    /// Whether the boundary at `at` stands on the foot on support `k`, as near as it is read.
    fn stands(&self, at: Place<'a>, k: usize) -> bool {
        let share = self.read(at, k).1;
        match &self.chart {
            Chart::Net { .. } => share > ON_FOOT,
            Chart::Flat(f) => {
                let q = self.face.surface().point(at.0.uv_at(at.1));
                let chord = (f.feet[1] - f.feet[0]).length();
                (1.0 - share).abs() * chord <= ON + f.blur(added(q - Point3::ORIGIN))
            }
        }
    }

    /// The point where the face's stations are at `run` and `share` of the way to support `k`'s foot.
    fn point(&self, run: f64, share: f64, k: usize) -> Point3 {
        let v = if k == 0 { 1.0 - share } else { share };
        match &self.chart {
            Chart::Net { flip: [fu, fv], .. } => {
                let uv = Point2::new(if *fu { -run } else { run }, if *fv { -v } else { v });
                self.face.surface().point(uv)
            }
            Chart::Flat(f) => f.from(run) + f.feet[0] + (f.feet[1] - f.feet[0]) * v,
        }
    }

    /// Both feet there.
    fn feet(&self, run: f64) -> [Point3; 2] {
        [self.point(run, 1.0, 0), self.point(run, 1.0, 1)]
    }

    /// What each use of a flat face's boundary reaches, in order: `None` for one whose curve has no range
    /// known here. `None` for a net's face.
    fn reaches(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Option<Reach>>>, InsertError> {
        let Chart::Flat(f) = &self.chart else {
            return Ok(None);
        };
        let mut out = Vec::new();
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                out.push(None);
                continue;
            };
            let at = [u.edge().start().id(), u.edge().end().id()].map(Some);
            out.push(f.reach((curve, *interval), at, budget, stop)?);
        }
        Ok(Some(out))
    }

    /// Whether a stretch of a flat face's boundary has nothing to be read of the foot on support `k`: it
    /// runs along a foot, that one on the part and the other's shift nothing, or the foot stands on the
    /// part at each of its stations.
    fn is_covered(&self, r: &Reach, k: usize, covered: &[[f64; 2]]) -> bool {
        let Chart::Flat(f) = &self.chart else {
            return false;
        };
        r.along(k) || r.along(1 - k) || {
            let same = SAME / f.run.length();
            let [a, b] = [r.station[0] + same, r.station[1] - same];
            let i = covered.partition_point(|c| c[0] <= a);
            i.checked_sub(1)
                .and_then(|i| covered.get(i))
                .is_some_and(|c| b <= c[1])
        }
    }

    /// Whether the foot on support `k`, on a flat face, comes to the line of `seam` on the part and on the
    /// seam itself: it has passed the seam inside the part, and keeps to the first wall from there on, past
    /// the seam's end too (row `PF11946`). It is on the part at a station of its own edge, or where the
    /// face's boundary, leaving that edge, comes as near to the crossing itself as [`ON`], a distance in
    /// which both its station and its place on the chord are held.
    fn passes_inside(
        &self,
        (seam, k): (&Seam, usize),
        covered: &[[f64; 2]],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Chart::Flat(f) = &self.chart else {
            return Ok(false);
        };
        let Some(held) = f.feet.get(k) else {
            return Ok(false);
        };
        let rate = -f.run.dot(seam.into);
        // from this one's own point: a station far from zero has no room for a small step
        let step = seam.behind(f.on + *held) / rate;
        let over = f.t + step;
        if !over.is_finite() {
            return Ok(false);
        }
        let crossing = f.on + *held + f.run * step;
        // the crossing's own rounding, more the flatter the foot comes to the line
        let size = added(crossing - Point3::ORIGIN) + seam.size();
        let flat = rate.abs() / f.run.length();
        let off = f.blur(size) * (1.0 + 1.0 / flat);
        // where it is along the seam: read of itself, not of the section it is in, which may run nearly
        // along the line. One not surely between the ends is on no seam here
        let at = (crossing - seam.line.origin()).dot(seam.line.direction());
        let sure = 2.0 * off + SETTLED * (1.0 + 1.0 / flat);
        if !(at >= sure && at <= seam.length - sure) {
            return Ok(false);
        }
        let round = off / f.run.length() + f.added_to(over);
        let i = covered.partition_point(|c| c[0] <= over - round);
        let last = i.checked_sub(1).and_then(|i| covered.get(i));
        if last.is_some_and(|c| over + round <= c[1]) {
            return Ok(true);
        }
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let [mut a, mut b] = [interval.min(), interval.max()];
            // likewise a step from there
            let before = |t: f64| {
                let q = self.face.surface().point(u.uv_at(t));
                (q - f.on).dot(f.run) / f.run.dot(f.run) <= step
            };
            let first = before(a);
            let leaves = self.stands((u, a), k) || self.stands((u, b), k);
            if !leaves || first == before(b) {
                continue;
            }
            pay(u64::from(PLACED), budget, stop)?;
            for _ in 0..PLACED {
                let mid = 0.5 * (a + b);
                if before(mid) == first {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            // the halving bounds the parameter, not how far that is along an uneven curve
            let near = |t: f64| {
                let q = self.face.surface().point(u.uv_at(t));
                q.distance(crossing) + off <= ON
            };
            if near(a) || near(b) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Of each use of a flat face, whether it is clear of standing off for the foot on support `k` past
    /// `seam` with no sampling.
    fn shown(
        &self,
        (reach, covered): Reached<'_>,
        of: (&Seam, usize, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, InsertError> {
        let (seam, k, _) = of;
        let all = self.passes_inside((seam, k), covered, budget, stop)?;
        let mut shown = Vec::with_capacity(reach.len());
        for r in reach {
            pay(1, budget, stop)?;
            shown.push(all || self.cleared(r.as_ref(), of, covered));
        }
        Ok(shown)
    }

    /// Whether no point of a stretch of a flat face's boundary stands off by more than the zone for the
    /// foot on support `k` past `seam`, shown of all of it: the foot's and the edge's places by the line,
    /// and the length left past it, are linear in the station.
    fn cleared(
        &self,
        r: Option<&Reach>,
        (seam, k, zone): (&Seam, usize, f64),
        covered: &[[f64; 2]],
    ) -> bool {
        let Chart::Flat(f) = &self.chart else {
            return false;
        };
        let Some(held) = f.feet.get(k) else {
            return false;
        };
        let dir = seam.line.direction();
        let turn = dir.dot(f.run);
        // how far a place is off by its rounding, and by it the seam's direction
        let blur = f.blur(seam.size());
        let lean = turn.abs() / f.run.length();
        if lean <= blur / seam.length && lean * held.length() <= ON {
            // where it is exactly square to the edge no section comes to the line, however far it is carried
            // on. By no more than the rounding off square, the foot passes the line by no more than `ON`
            return true;
        }
        let at = |t: f64| (f.from(t) - seam.line.origin()).dot(f.run) / turn;
        let Some(r) = r else {
            return false;
        };
        if self.is_covered(r, k, covered) {
            return true;
        }
        // stations so far from zero that they do not tell the places apart, or a line whose way against the
        // run its rounding does not tell: to be measured
        let told = |t: f64| f.added_to(t) * f.run.length() <= ON;
        if !(r.station.into_iter().all(told) && lean > blur / seam.length) {
            return false;
        }
        // how far a place at a station may be off, and its foot
        let off = |t: f64| {
            let size = added(f.from(t) - Point3::ORIGIN);
            blur + f.blur(size) + f.added_to(t) * f.run.length() + SETTLED
        };
        // where the edge is short of the line and the foot past it
        let ends = open_in(r.station, covered);
        let short = above(ends, |t| seam.behind(f.from(t)) + off(t));
        let past = short.and_then(|ends| above(ends, |t| off(t) - seam.behind(f.from(t) + *held)));
        let Some(ends) = past else {
            return true;
        };
        // a section nearly along the line comes to it at no sure place
        let sure = |t: f64| 2.0 * off(t) * (1.0 + 1.0 / lean);
        if (ends.iter()).all(|&t| at(t) >= sure(t) && at(t) <= seam.length - sure(t)) {
            return true;
        }
        let left = |t: f64| {
            let x = seam.line.origin() + dir * at(t);
            held.length() - f.from(t).distance(x) + sure(t)
        };
        // the foot an angle leads to turns with this one, by no length known here
        matches!(self.blend.size(), Size::Chords(_))
            && ends.iter().all(|&t| r.farthest(k) * 2.0 * left(t) <= zone)
    }

    /// The face of the part along the foot on support `k`: the one across the boundary there. A stretch
    /// past the foot, on the chord carried on (a corner's), is not along it.
    fn wall(
        &self,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let on = [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|&t| self.stands((u, t), k));
            if !on {
                continue;
            }
            for f in u.edge().fins() {
                pay(1, budget, stop)?;
                if f.face != self.face.id() {
                    return Ok(Some(f.face));
                }
            }
        }
        Ok(None)
    }

    /// Whether each foot runs along the face the way the edge does. Where it stands still the size is the
    /// limit's own; below that its rate is less than zero by as much as the size is over the limit, for
    /// each unit of the size.
    ///
    /// # Errors
    ///
    /// [`InsertError::TooLarge`] where a size is over by more than the zone, naming none that fits; a
    /// spent budget and a stop.
    fn runs_on(
        &self,
        body: &Brep,
        edge: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        let zone = body.resolution().zone().mm();
        let spine = self.blend.spine();
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            // a use along neither foot is paid for as well
            pay(1, budget, stop)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let part = (interval.max() - interval.min()) / f64::from(PARTS);
            let at = |i: u32| (interval.min() + part * f64::from(i)).min(interval.max());
            let Some(k) = (0..2).find(|&k| {
                [0, PARTS / 2, PARTS]
                    .iter()
                    .all(|&i| self.read((u, at(i)), k).1 > ON_FOOT)
            }) else {
                continue;
            };
            pay(u64::from(PARTS) + 1, budget, stop)?;
            let mut least: Option<(f64, f64)> = None;
            let mut before = None;
            for i in 0..=PARTS {
                let t = at(i);
                let foot = self.face.surface().point(u.uv_at(t));
                let on = spine.point(self.read((u, t), k).0);
                if let Some((foot0, on0)) = before.replace((foot, on)) {
                    let step: Vec3 = on - on0;
                    let rate = (foot - foot0).dot(step) / step.dot(step);
                    if rate < least.map_or(SLOW, |(_, r)| r) {
                        least = Some((t - 0.5 * part, rate));
                    }
                }
            }
            let Some((mut mid, _)) = least else {
                continue;
            };
            let mut over = f64::NEG_INFINITY;
            let mut half = part;
            for _ in 0..HALVINGS {
                for t in [mid, mid - half, mid + half] {
                    let t = t.clamp(interval.min(), interval.max());
                    let there = self.over((u, t), k, budget, stop)?;
                    if let Some(there) = there.filter(|&x| x > over) {
                        (mid, over) = (t, there);
                    }
                }
                half *= 0.5;
            }
            if over > zone {
                return Err(InsertError::too_large(edge, 0.0));
            }
        }
        Ok(())
    }

    /// How far the size is over the one at which the foot on support `k` stands still at `at`: its rate
    /// against the edge's times the size, less than zero short of it. `None` where it is not read.
    fn over(
        &self,
        at: Place<'a>,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let blend = &*self.blend;
        let Spot {
            station: t, run, ..
        } = self.spot(at);
        let Some(seeds) = seeds(blend, self.feet(run), budget, stop)? else {
            return Ok(None);
        };
        budget.charge(1)?;
        let Ok(([a, b, c, d], [da, db, dc, dd])) = blend.feet_jet(t, seeds, Approach::Above) else {
            return Ok(None);
        };
        let [s0, s1] = blend.supports();
        let (s, uv, by) = if k == 0 {
            (s0, Point2::new(a, b), [da, db])
        } else {
            (s1, Point2::new(c, d), [dc, dd])
        };
        let j = s.surface().jet::<1>(uv, [Approach::Above; 2]);
        let (Some(p), Some(pu), Some(pv)) = (j.get(0, 0), j.get(1, 0), j.get(0, 1)) else {
            return Ok(None);
        };
        let on = blend.spine().jet::<1>(t, Approach::Above);
        let run = on.d[0];
        let rate = (pu * by[0] + pv * by[1]).dot(run) / run.dot(run);
        let over = -rate * (p - (on.point - Point3::ORIGIN)).length();
        Ok(over.is_finite().then_some(over))
    }

    /// The foot on support `k` at `at`, where it is past `seam` beyond the seam's end; `None` where it is
    /// not, or its section does not come to the line on the way.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, where the foot is one an angle leads to and its length is read.
    fn past(
        &self,
        at: Place<'a>,
        (seam, k, zone): (&Seam, usize, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Past>, InsertError> {
        let (station, share) = self.read(at, k);
        let along = self.spot(at).run;
        let feet = self.feet(along);
        let foot = if k == 0 { feet[0] } else { feet[1] };
        let own = &*self.blend;
        let on = own.spine().jet::<1>(station, Approach::Above);
        let (from, run) = (on.point, on.d[0]);
        let by = -seam.behind(foot);
        if !(by > 0.0 && seam.behind(from) > 0.0 && seam.beyond(from, run)) {
            return Ok(None);
        }
        // the length the foot is held at over the wall; the foot an angle leads to is held at none, and
        // its own is read
        let along = match own.size() {
            Size::Chords(d) => d.get(k).map(|d| d.mm()),
            Size::Angled { distance, on, .. } if *on == k => Some(distance.mm()),
            _ => {
                pay(LENGTH_WORK, budget, stop)?;
                let room = 1e-6 * (1.0 + station.abs());
                seeds(own, feet, budget, stop)?.and_then(|[a, b]| {
                    let uv = if k == 0 { a } else { b };
                    own.held_to(k, foot, uv, [station; 2], [room; 2])
                })
            }
        };
        let left = match along {
            Some(along) => seam.left(from, foot, run, along, zone),
            None => Some(f64::INFINITY),
        };
        let Some(left) = left else {
            return Ok(None);
        };
        let most = match own.size() {
            Size::Chords(_) => share.abs() * 2.0 * left,
            _ => f64::INFINITY,
        };
        Ok(Some(Past { station, by, most }))
    }

    /// [`Self::past`] where the foot is not on the part: `covered` are the stations it is at.
    fn open(
        &self,
        at: Place<'a>,
        of: (&Seam, usize, f64),
        covered: &[[f64; 2]],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Past>, InsertError> {
        let (station, _) = self.read(at, of.1);
        let after = covered.partition_point(|c| c[0] <= station);
        let last = after.checked_sub(1).and_then(|i| covered.get(i));
        if last.is_some_and(|c| station <= c[1]) {
            return Ok(None);
        }
        self.past(at, of, budget, stop)
    }

    /// The stretches of the face's boundary where what is past `seam` is the wall itself, for the foot on
    /// support `k`: a use, by its place in the boundary, whose opening the wall reaches past the line at.
    /// With them the stations the foot stands on the wall's own edge at, ends in order: there the foot is
    /// on the part, whatever line it has passed.
    ///
    /// An opening is a run of uses along neither foot. It is told by its own corner on this foot and no
    /// other's: a wall cut back in one place and not in another ends at the seam in the first alone.
    ///
    /// Last, whether a use was taken for one along a foot by three of its places alone: with no `flat`, or
    /// where that does not show it.
    fn on_wall(
        &self,
        seam: &Seam,
        k: usize,
        zone: f64,
        flat: Option<Reached<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OnWall, InsertError> {
        let mut clear = Vec::new();
        let mut guessed = false;
        let mut covered: Vec<Stretch> = Vec::new();
        for &c in flat.iter().flat_map(|f| f.1) {
            pay(0, budget, stop)?;
            covered.push(Stretch::plain(c));
        }
        let mut known = flat.iter().flat_map(|f| f.0);
        for l in self.face.loops() {
            // per use, whether it runs along a foot, and what its corners on this foot say
            let mut uses: Vec<(bool, Option<bool>)> = Vec::new();
            for u in l.uses() {
                pay(5, budget, stop)?;
                let reach = known.next().and_then(Option::as_ref);
                if reach.is_some_and(|r| r.along(k) || r.along(1 - k)) {
                    uses.push((true, None));
                    continue;
                }
                let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                    uses.push((false, None));
                    continue;
                };
                let ends = [interval.min(), interval.max()];
                let along = |j: usize| {
                    [ends[0], interval.mid(), ends[1]]
                        .iter()
                        .all(|&t| self.stands((u, t), j))
                };
                if along(k) {
                    covered.push(Stretch::plain(ends.map(|t| self.read((u, t), k).0)));
                    guessed = true;
                    uses.push((true, None));
                } else if along(1 - k) {
                    guessed = true;
                    uses.push((true, None));
                } else {
                    let mut says = None;
                    for t in ends {
                        if self.stands((u, t), k) {
                            // a corner whose station does not tell its place says nothing sure
                            guessed |= match &self.chart {
                                Chart::Net { .. } => false,
                                Chart::Flat(f) => {
                                    let s = self.read((u, t), k).0;
                                    f.added_to(s) * f.run.length() > ON
                                }
                            };
                            let p = self.past((u, t), (seam, k, zone), budget, stop)?;
                            says = both(says, Some(p.is_some_and(|p| p.by > zone)));
                        }
                    }
                    uses.push((false, says));
                }
            }
            clear.extend(openings(&uses));
        }
        Ok((clear, joined(covered), guessed))
    }

    /// Whether samples decided that the face stands off by no more than the zone for a foot on support
    /// `k`, on `wall`, past `seam` where the wall is not: that it is past at one of them, or at none. Not
    /// where every stretch of the boundary is clear without them. `flat` is what each use of a flat face
    /// reaches, and the stations its foot is on the part at.
    ///
    /// # Errors
    ///
    /// As [`checked`].
    fn judged(
        &self,
        body: &Brep,
        (edge, wall, k): (EdgeId, FaceId, usize),
        seam: &Seam,
        flat: Option<Reached<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let zone = body.resolution().zone().mm();
        let of = (seam, k, zone);
        let mut shown = Vec::new();
        if let Some(flat) = flat {
            shown = self.shown(flat, of, budget, stop)?;
            if shown.iter().all(|&x| x) {
                return Ok(false);
            }
        }
        let (clear, covered, guessed) = self.on_wall(seam, k, zone, flat, budget, stop)?;
        let mut found: Vec<(Place<'a>, f64)> = Vec::new();
        // a use three places tell to be along a foot may be what clears another
        let mut decided = guessed;
        let uses = self.face.loops().flat_map(scx_brep::Loop::uses);
        for (i, (u, clear)) in uses.zip(clear).enumerate() {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            if clear || shown.get(i) == Some(&true) {
                continue;
            }
            decided = true;
            let part = (interval.max() - interval.min()) / f64::from(PARTS);
            pay(u64::from(PARTS) + 1, budget, stop)?;
            for i in 0..=PARTS {
                let at = (
                    u,
                    (interval.min() + part * f64::from(i)).min(interval.max()),
                );
                let p = self.open(at, of, &covered, budget, stop)?;
                let Some(p) = p.filter(|_| !self.stands(at, k)) else {
                    continue;
                };
                if p.most > zone {
                    found.push((at, part));
                }
            }
        }
        if found.is_empty() {
            return Ok(decided);
        }
        let undecided = || InsertError::PastSeamEndUndecided {
            edge,
            seam: seam.edge,
        };
        let next = self
            .led_over(body, wall, k, seam, budget, stop)?
            .ok_or_else(undecided)?;
        let mut off_at = |at| match self.open(at, of, &covered, budget, stop)? {
            Some(p) => self.off(at, p, &next, budget, stop)?.ok_or_else(undecided),
            None => Ok(0.0),
        };
        let mut worst: Option<(Place<'a>, f64, f64)> = None;
        for (at, part) in found {
            let off = off_at(at)?;
            if worst.is_none_or(|(_, _, w)| off > w) {
                worst = Some((at, part, off));
            }
        }
        let Some(((u, at), mut part, mut off)) = worst else {
            return Ok(decided);
        };
        // the farthest place is between two of the parts
        let mut at = at;
        let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
            return Ok(decided);
        };
        for _ in 0..HALVINGS {
            part *= 0.5;
            for t in [at - part, at + part] {
                let t = t.clamp(interval.min(), interval.max());
                let there = off_at((u, t))?;
                if there > off {
                    (at, off) = (t, there);
                }
            }
        }
        if off > zone {
            return Err(InsertError::PastSeamEnd {
                edge,
                seam: seam.edge,
                off,
            });
        }
        Ok(decided)
    }

    /// How far the face stands off at `at`, whose foot is `p`, from the one whose foot is on the next
    /// face ([`Self::led_over`]): the two chords' points at one share, both feet of each solved. `None`
    /// where a foot is not found.
    fn off(
        &self,
        at: Place<'a>,
        p: Past,
        next: &Blend,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let Spot { run, v, .. } = self.spot(at);
        let feet = self.feet(run);
        let mut read = |blend: &Blend| -> Result<Option<Point3>, InsertError> {
            let Some(seeds) = seeds(blend, feet, budget, stop)? else {
                return Ok(None);
            };
            pay(1, budget, stop)?;
            let settled = blend.feet_settled_from(p.station, seeds).ok();
            Ok(settled.filter(|f| f.residual <= SETTLED).map(|f| {
                let [first, second] = f.feet;
                first + (second - first) * v
            }))
        };
        let (Some(a), Some(b)) = (read(&self.blend)?, read(next)?) else {
            return Ok(None);
        };
        Ok(Some(a.distance(b)))
    }

    /// The blend with support `k`, on `wall`, taken on over `seam`: the foot is on the next face, its
    /// distance measured over the wall as far as the seam's line and on. `None` where there is none.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, before a net is carried on.
    fn led_over(
        &self,
        body: &Brep,
        wall: FaceId,
        k: usize,
        seam: &Seam,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Blend>, InsertError> {
        let [s0, s1] = self.blend.supports();
        let off = if k == 0 { s0 } else { s1 };
        let onto = body.face(seam.onto).map(scx_brep::Face::surface);
        // each net is copied whole to be carried on
        for s in onto.into_iter().chain([off.surface()]) {
            if let Surface::Nurbs(n) = s {
                pay(n.points().points().len() as u64, budget, stop)?;
            }
        }
        Ok(self.led(body, wall, k, seam))
    }

    /// [`Self::led_over`], paid for.
    fn led(&self, body: &Brep, wall: FaceId, k: usize, seam: &Seam) -> Option<Blend> {
        let own = &*self.blend;
        let next = body.face(seam.onto)?;
        let [s0, s1] = own.supports();
        let off = if k == 0 { s0 } else { s1 };
        let solid = |f: FaceId| {
            body.face(f)
                .map(|x| x.shell(FaceSide::Front).region().is_solid())
        };
        let side = match (off.side(), solid(wall)? == solid(seam.onto)?) {
            (s, true) => s,
            (Side::Front, false) => Side::Back,
            (Side::Back, false) => Side::Front,
        };
        let onto = crate::trace::room::led_from(&Arc::new(next.surface().clone()));
        let lead = RolledOff {
            surface: crate::trace::room::led_from(off.shared()),
            seam: Curve::Line(seam.line),
            span: [0.0, seam.length],
            fin: seam.fin,
            seed: seam.seed,
            on: [None; 2],
            vertex: None,
            before: None,
        };
        let led = Support::new(onto, side, off.rail().clone()).led_over(off, lead);
        let pair = if k == 0 {
            [led, s1.clone()]
        } else {
            [s0.clone(), led]
        };
        Blend::new(pair, own.spine().clone(), own.size().clone(), own.section())
            .ok()
            .map(|b| b.narrowing_as(own))
    }
}

/// `work` units taken from `budget`, before they are done, and the stop asked.
fn pay(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(work).map_err(InsertError::Exhausted)
}

/// Of a loop's uses, each told whether it runs along a foot and what its corners on this foot say of the
/// wall there, those whose opening the wall itself goes on past the line at. An opening is a run of uses
/// along neither foot, from a foot's use on, once round.
fn openings(uses: &[(bool, Option<bool>)]) -> Vec<bool> {
    let n = uses.len();
    let mut clear = vec![false; n];
    let first = uses.iter().position(|u| u.0).unwrap_or(0);
    let mut opening: Vec<usize> = Vec::new();
    let mut says = None;
    for i in (0..n).map(|i| (first + i) % n).chain([first]) {
        let (foot, corner) = uses.get(i).copied().unwrap_or((true, None));
        if foot || (i == first && !opening.is_empty()) {
            for j in opening.drain(..) {
                if let Some(slot) = clear.get_mut(j) {
                    *slot = says == Some(true);
                }
            }
            says = None;
        } else {
            opening.push(i);
            says = both(says, corner);
        }
    }
    clear
}

/// The stations of `[a, b]` left when its ends are taken back out of the `covered` they stand in.
fn open_in([mut a, mut b]: [f64; 2], covered: &[[f64; 2]]) -> [f64; 2] {
    let holds = |t: f64| {
        let i = covered.partition_point(|c| c[0] <= t).checked_sub(1)?;
        covered.get(i).filter(|c| t <= c[1])
    };
    if let Some(c) = holds(a) {
        a = c[1];
    }
    if let Some(c) = holds(b) {
        b = c[0];
    }
    [a, b]
}

/// The part of the stations `[a, b]` at which `of`, linear in them, is above zero.
fn above([a, b]: [f64; 2], of: impl Fn(f64) -> f64) -> Option<[f64; 2]> {
    let (at_a, at_b) = (of(a), of(b));
    let zero = || a + (b - a) * (at_a / (at_a - at_b));
    match (at_a > 0.0, at_b > 0.0) {
        (true, true) => Some([a, b]),
        (true, false) => Some([a, zero()]),
        (false, true) => Some([zero(), b]),
        (false, false) => None,
    }
}

/// What two of an opening's corners say of the wall there: that it goes on past the line only where
/// every one that says anything does.
const fn both(a: Option<bool>, b: Option<bool>) -> Option<bool> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a && b),
        (Some(x), None) | (None, Some(x)) => Some(x),
        (None, None) => None,
    }
}

/// The parameters of `feet` on `blend`'s supports, to start its station from; `None` where one has none.
fn seeds(
    blend: &Blend,
    feet: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, InsertError> {
    let mut seeds = [Point2::ORIGIN; 2];
    for ((slot, s), p) in seeds.iter_mut().zip(blend.supports()).zip(feet) {
        budget.charge(1)?;
        *slot = match s.surface().invert(p, None, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
    }
    Ok(Some(seeds))
}

/// The smooth straight edges of `wall`, each with the one face across it.
fn seams(
    body: &Brep,
    wall: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Seam>, InsertError> {
    let mut out: Vec<Seam> = Vec::new();
    let Some(face) = body.face(wall) else {
        return Ok(out);
    };
    let within = body.resolution().zone().mm();
    // an edge with one fin on the wall is in its loops once, so none is met twice
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        pay(1, budget, stop)?;
        let x = u.edge();
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        // two fins, one on the wall: any other edge is no seam between two faces
        let (2, Some(first), Some(second)) = (x.fins().len(), x.fins().next(), x.fins().nth(1))
        else {
            continue;
        };
        let (own, other) = if first.face == wall {
            (first, second)
        } else {
            (second, first)
        };
        if own.face != wall || other.face == wall {
            continue;
        }
        let fin = own.sense;
        let line = curve.line_within_paid(*interval, within, || {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)
        })?;
        if line.is_none() {
            continue;
        }
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        match crate::chain::smooth_seam(body, x.id(), budget, stop) {
            Ok(true) => {}
            Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            // no smooth seam is read there
            Ok(false) | Err(_) => continue,
        }
        let Some(along) = (b - a).normalized().map(UnitVec3::as_vec) else {
            continue;
        };
        budget.charge(1)?;
        let seed = match face.surface().invert(a, None, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => continue,
        };
        let Some(n) = face.surface().normal(seed, [Approach::Above; 2]) else {
            continue;
        };
        let into = n.as_vec().cross(match fin {
            Sense::Forward => along,
            Sense::Reversed => -along,
        });
        let Ok(line) = Line::new(a, along) else {
            continue;
        };
        out.push(Seam {
            edge: x.id(),
            onto: other.face,
            line,
            into,
            length: a.distance(b),
            fin,
            seed,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
