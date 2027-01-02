// Written for solidcorex. Apache-2.0. A choice of scx's: solidcore's one-rail loft runs its middle evenly
// from section to section, whatever the rail does between them.

//! Sections laid in where the one rail of a loft turns between two of its sections (issue 2607).
//!
//! Between two sections that lean to each other the loft's middle turns evenly ([`rolled`](super::rolled)),
//! and the rail sizes each station by its distance from there. A rail that runs straight, turns a corner
//! and runs straight again is far from that at the corner: a bar 10 wide round 60 degrees, the rail up its
//! outer side, had 2.4 times its volume from a section at either end, and nothing said so. With a section
//! across the corner, or one where the turn begins and one where it ends, the loft is the bar. So where
//! they are not given they are laid in here, and the loft is made as if they had been.
//!
//! **Which spans.** Those where the sections go round with the rail ([`follows`]): turned along with it,
//! the way at the first section and the way from the rail to its middle come nearer to the next section's
//! than they are unturned. Level sections that a rail only sizes do not, nor does the way on to a point.
//!
//! **Whether the rail turns evenly.** Heading against length, the even bend between the two sections is a
//! line, and the rail is held against it ([`Bend::strays`]). It strays where it runs aside of the way
//! that bend gives by more than the tolerance. The chords of a bend are aside of it by themselves,
//! however fine: what the longest stands off is allowed, up to [`COARSE`] tolerances. A rail that keeps to
//! the bend has nothing laid in and the loft it always had. Between two sections given at an angle to the
//! rail that its next joint does not explain the bend is the rail's own, from its way at the one to its way
//! at the other. The tolerance counts up to [`SIZED`] of the rail's distance from the loft's middle: on a bar
//! as small as the tolerance it would hide a flat as long as the bar is wide.
//!
//! **Where**, one after another, each time between the sections there are by then ([`Span::stands`]):
//!
//! 1. at both ends of the longest straight stretch that stands off the bend by more than [`COARSE`]
//!    tolerances. So a bend in chords as coarse as that is mitred at each of its joints;
//! 2. at the largest corner, by [`drawn_corner`]: a step or a round that the tolerance hides is one corner;
//! 3. at both ends of the longest straight stretch that stands off by more than the tolerance;
//! 4. beside a straight stretch or a section laid in, where the rail is farthest aside: a bend that turns
//!    unevenly there is followed in parts that do not. An uneven bend with no straight stretch and no
//!    corner between its two sections stays as it was.
//!
//! **What.** On a corner the section is in the mitre plane, and where a bend begins or ends in the one
//! square to the straight stretch. The section before is carried there along the rail, turned as it
//! turns, and on along it to the plane; the one after is carried back the same way; and the section is
//! between the two by its share of the rail's way ([`Along::laid`]). Two equal sections give the same bar
//! from both sides. If the rail goes round the sections on its way, the two run through it at different places
//! of theirs, and the one between them passes beside it: that one is moved on to it ([`Along::laid_at`]).
//! If it goes round them or along them, as up the side of a bar, they go another way than the rail, and the mitre
//! is between theirs ([`Along::own_ways`]).
//!
//! **Where the rail climbs** and the sections stand upright, they go round with the way it has in the plan
//! ([`Along::upright`]).
//!
//! **How the loft goes through them.** Straight along each straight stretch ([`Rows::legs`]), with one
//! tangent into the bend beside it, and at a corner ([`Along::corners`]) on its own way on either side. One
//! smooth curve through sections that stand close together, as those at the ends of a short bend do, would
//! bow the straight stretches instead, and it did where all of them were given. So the stretches between two
//! sections given are held straight too, where the loft goes round in another span ([`Along::straight_on`]),
//! and a kink there that a smooth loft would bow them by is a corner ([`bows`]). They are too where a section
//! is given so near a mitre that the points on its shorter side go less than [`NEAR`] of what those on the
//! longer go ([`crowded`]).
//!
//! **Refused** by name, [`LoftRefusal::TurnsWithin`]: a turn so tight that a section laid in would cross
//! the next, as where the rail rounds the outside of a bar at a smaller radius than the bar is wide, and two
//! sections given that cross each other, on a straight stretch or round such a bend. If a bend begins at
//! once behind a mitre, the section at its beginning would cross the mitre by a hair: it is put a little on
//! along the bend, as long as the loft hardly shows it ([`Along::put_on`]).

use std::sync::Arc;

use scx_curve::{Curve, Foot};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::bezier::{bezier_spans, bezier_spans_paid, binomial, split};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::guide::{
    CORNER, Drawn, MAX_WIRES, WireAt, breakpoints, drawn_corner, joint_at, pay, read,
    runs_straight, setback, way_by, way_out,
};
use super::held::LAID;
use super::rails::centroid_by;
use super::rolled::{Corner, NONE, Turn, about, then, turned};
use super::space::nearest;

/// The even parts of a curved stretch its headings are read at: none turns by half a turn in one.
const PARTS: u32 = 8;

/// How often each span of two sections is halved to tell how far apart they are along the rail, where a
/// control point of theirs goes back: those then stand out past the curves by a part in 4,000 of what they did.
const FINER: u32 = 6;

/// How often a section is halved to tell whether it reaches the next section's plane.
const HALVINGS: u32 = 16;

/// How many tolerances a straight stretch of the rail may stand off a bend that turns evenly and still be
/// one of the chords it is drawn in. The loft runs smooth through the joints of those, and its size is off
/// by as much there. A stretch further off is what it is: straight, with a section laid in at either end.
pub(super) const COARSE: f64 = 4.0;

/// The most the tolerance counts for here, of how far from the loft's middle the rail is: a rail aside of the
/// loft's bend by some of that makes the loft as much too large or too small.
const SIZED: f64 = 0.01;

/// Where on a bend a section is put that cannot be where the bend begins, for it would cut the one before:
/// after so much of the way to the next.
const ON: [f64; 6] = [0.125, 0.25, 0.375, 0.5, 0.625, 0.75];

/// How far on each point of it is from its own of the one before at least, of how far the rail goes on: a wall
/// that hardly goes on beside one cut aslant bows back over it.
const CLEAR: f64 = 0.15;

/// How far the loft's middle may then be from the way it would have along the rail, of the distance the rail
/// sizes it by. Its size is off by as much.
const ASIDE: f64 = 0.01;

/// The least share of its longer side that the loft may go on its shorter between a section and one aslant, for
/// one curve to run on through both.
const NEAR: f64 = 0.5;

/// Past which turn about the rail, from the section carried on to that carried back, or part of the way round
/// them, the rail does not say which way round it goes: an eighth of a turn from half of one, where both ways
/// are as long.
const HALF_ROUND: f64 = 0.75 * core::f64::consts::PI;

/// How often the sections of a span are laid in by their own ways at most. Each time what these are off by is
/// less by five times or more.
const OWN: usize = 5;

/// The least cosine between the rail and the normal of a plane that a section is carried along it to.
const ALONG: f64 = 1e-3;

/// How a wall runs between its stations, for how near a leg may come to crossing itself
/// ([`Along::winding`]).
#[derive(Clone, Copy, Debug)]
pub(super) enum Walls {
    /// A curve's, fitted through them to this tolerance, the whole of the one asked for.
    Fitted(f64),
    /// An outline's, straight from one to the next.
    Straight,
}

impl Walls {
    /// What a wall has to go on by at the waist of a leg of a tube of `radius`, so as not to fold over by
    /// being off the true one. Stations stand about `sqrt(tol / radius)` of the way round apart, so a fitted
    /// wall within `tol` leaves about `sqrt(tol radius)` off in its slope. An outline's has no stations, and is
    /// off by the same at every tolerance. The factors are measured, on pipes of 5 with bends of 60 to 130
    /// degrees and tolerances of 0.0003 to 0.1: the last fitted wall to fold had 0.92 of that root, the last
    /// outline 1 / 250 of the radius.
    fn room(self, radius: f64) -> f64 {
        match self {
            Self::Fitted(tol) => 1.25 * (tol * radius).sqrt(),
            Self::Straight => radius / 160.0,
        }
    }
}

/// A loft's sections and its one rail.
pub(super) struct Along<'a> {
    /// Whether to follow the chords at a winding pipe's mitre, and then with which walls.
    pub(super) mitre_chords: Option<Walls>,
    pub(super) rail: &'a NurbsCurve<3>,
    /// Where the rail meets each section.
    pub(super) met: &'a [f64],
    /// The normal of each section's plane, either way round; `None` for one in space.
    pub(super) planes: &'a [Option<Vec3>],
    /// The sections. One past those met is the point the loft runs on to.
    pub(super) curves: &'a CompatibleCurves<3>,
    pub(super) tol: f64,
    pub(super) res: f64,
    /// The line (unit) the sections all stand along while the rail climbs ([`Along::upright`]).
    pub(super) up: Option<Vec3>,
}

/// A pipe that one rail winds round over a mitre ([`Along::winding`]).
#[derive(Clone, Debug)]
pub(super) struct Winding {
    /// How far the rail goes round on each leg, in radians.
    pub(super) legs: [f64; 2],
    /// The last section as the first one brought there, for a loft of curves.
    pub(super) last: Option<Paired>,
}

/// A circle drawn again as another one of its size brought onto it, the rail on the one to the rail on the
/// other. Their points at one parameter then stand as far round from the rail on both, wherever the circles
/// start, whichever way they run and however fast their parameters do: the curves alone decide.
#[derive(Clone, Debug)]
pub(super) struct Paired {
    pub(super) curve: NurbsCurve<3>,
    /// Where the rail is on it, as on the other.
    pub(super) on: f64,
    /// How far it is at most from the circle as drawn.
    pub(super) off: f64,
}

/// A section laid in.
#[derive(Clone, Debug)]
pub(super) struct Laid {
    /// The winding pipe whose mitre it is.
    pub(super) winding: Option<Winding>,
    /// The rail's parameter there.
    pub(super) t: f64,
    /// A point of its plane, on the rail or within the tolerance of it, and the plane's normal, on along
    /// the loft.
    pub(super) at: Point3,
    pub(super) normal: Vec3,
    curve: NurbsCurve<3>,
    /// Where the rail is on it.
    on: f64,
    /// How far the first section is turned about the rail to come to the last (radians).
    by: f64,
}

/// The loft's rows, those given and those laid in.
#[derive(Clone, Debug)]
pub(super) struct Rows {
    /// For each row the section given at or before it, and the share of the way to the next: 0 at a
    /// section given.
    at: Vec<(usize, f64)>,
    /// The rows laid in, by their index.
    laid: Vec<(usize, Laid)>,
    /// The corner the rail turns at each row, if it turns one.
    corners: Vec<Option<Drawn>>,
    /// Of each two neighbouring rows, whether the rail runs straight from the one to the other and the loft is
    /// to do so too.
    legs: Vec<bool>,
    /// [`Along::up`].
    up: Option<Vec3>,
}

impl Rows {
    /// The rows laid in, by their index.
    pub(super) fn laid(&self) -> &[(usize, Laid)] {
        &self.laid
    }

    /// The section given at row `k`, if one is.
    pub(super) fn section(&self, k: usize) -> Option<usize> {
        self.at.get(k).filter(|a| a.1 == 0.0).map(|a| a.0)
    }

    /// The corner the rail turns at row `k`.
    pub(super) fn corner(&self, k: usize) -> Option<Drawn> {
        self.corners.get(k).copied().flatten()
    }

    /// The way the sections go round with where the rail goes `way` ([`level`]).
    pub(super) fn round(&self, way: Vec3) -> Vec3 {
        level(way, self.up)
    }

    /// Of each two neighbouring rows, whether the loft runs straight from the one to the other as the rail
    /// does: a leg.
    pub(super) fn legs(&self) -> &[bool] {
        &self.legs
    }

    /// The last section drawn again to pair with the first ([`Winding::last`]).
    pub(super) fn paired(&self) -> Option<&Paired> {
        self.laid.first()?.1.winding.as_ref()?.last.as_ref()
    }

    /// `curves` with the sections laid in, and the last [`Rows::paired`].
    pub(super) fn curves(
        &self,
        curves: &CompatibleCurves<3>,
    ) -> Result<CompatibleCurves<3>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let mut rows = Vec::with_capacity(self.at.len());
        for k in 0..curves.count() {
            rows.push(curves.curve(k).ok_or(bad)?);
        }
        if let (Some(last), Some(paired)) = (rows.last_mut(), self.paired()) {
            *last = paired.curve.clone();
        }
        for (k, laid) in &self.laid {
            if *k > rows.len() {
                return Err(bad);
            }
            rows.insert(*k, laid.curve.clone());
        }
        Ok(CompatibleCurves::from_curves(&rows)?)
    }

    /// `e` of the loft through the rows, naming the sections given.
    pub(super) fn named(&self, mut e: LoftError) -> LoftError {
        let given = |k: usize| self.at.get(k).map_or(k, |a| a.0);
        if let LoftError::Refused(refusal) = &mut e {
            match refusal {
                LoftRefusal::RailCrossing { at, .. } => match at {
                    WireAt::Section(k) => {
                        if let Some(&(section, share)) = self.at.get(*k) {
                            *at = if share == 0.0 {
                                WireAt::Section(section)
                            } else {
                                WireAt::Station {
                                    span: section,
                                    f: share,
                                }
                            };
                        }
                    }
                    WireAt::Station { span, f } => {
                        if let Some(&(section, from)) = self.at.get(*span) {
                            let to = match self.at.get(*span + 1) {
                                Some(&(next, to)) if next == section => to,
                                _ => 1.0,
                            };
                            (*span, *f) = (section, from + (to - from) * *f);
                        }
                    }
                },
                LoftRefusal::OffSection { section, .. }
                | LoftRefusal::RailsMeet { section }
                | LoftRefusal::StepAtCorner { section, .. } => *section = given(*section),
                LoftRefusal::Shrinks { span }
                | LoftRefusal::RailMeetsMiddle { span, .. }
                | LoftRefusal::TurnUndecided { span }
                | LoftRefusal::KeptPlanesLost { span }
                | LoftRefusal::Turning { span }
                | LoftRefusal::WidthLost { span, .. }
                | LoftRefusal::BendPastStationCap { span, .. } => *span = given(*span),
                _ => {}
            }
        }
        e
    }
}

/// A stretch of the rail between two of its knots, as the loft runs along it.
#[derive(Clone)]
struct Stretch {
    /// Its ends: the rail's parameters and points.
    at: [f64; 2],
    ends: [Point3; 2],
    /// The ways the rail goes along it (unit), from the one it leaves by to the one it comes in by, as the
    /// sections go round with them ([`level`]), and those two as they are drawn.
    ways: Vec<Vec3>,
    drawn: [Vec3; 2],
    long: f64,
    straight: bool,
    /// [`Along::up`].
    up: Option<Vec3>,
}

impl Stretch {
    fn leaves(&self) -> Vec3 {
        self.ways.first().copied().unwrap_or(Vec3::ZERO)
    }

    fn comes(&self) -> Vec3 {
        self.ways.last().copied().unwrap_or(Vec3::ZERO)
    }

    /// The way halfway along it.
    fn middle(&self) -> Vec3 {
        let chord = (self.ends[1] - self.ends[0]).normalized();
        let chord = chord.filter(|_| self.straight);
        let chord = chord.map(|way| level(way.as_vec(), self.up));
        let mid = self.ways.get(self.ways.len() / 2).copied();
        chord.or(mid).unwrap_or(Vec3::ZERO)
    }

    /// Whether it goes one way all along.
    fn plain(&self) -> bool {
        self.straight && turn(self.leaves(), self.comes()).length() <= CORNER
    }
}

/// The shortest turn from `a` to `b`, along its axis and as long as its angle (radians); zero where they
/// are opposite.
fn turn(a: Vec3, b: Vec3) -> Vec3 {
    let axis = a.cross(b);
    let long = axis.length();
    if long > 0.0 {
        axis * (fmath::atan2(long, a.dot(b)) / long)
    } else {
        Vec3::ZERO
    }
}

/// The turn `by` as a map.
fn map(by: Vec3) -> Turn {
    by.normalized()
        .map_or(NONE, |axis| about(axis.as_vec(), by.length()))
}

/// The angle (radians) between the planes of normals `a` and `b`.
fn lean(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b).abs())
}

/// A turn carried along the rail through the ways `ways`.
fn along(ways: impl IntoIterator<Item = Vec3>) -> Turn {
    let mut m = NONE;
    let mut last: Option<Vec3> = None;
    for way in ways {
        if let Some(from) = last {
            m = then(&m, &map(turn(from, way)));
        }
        last = Some(way);
    }
    m
}

/// `m` undone.
fn undone(m: &Turn) -> Turn {
    let [a, b, c] = m.map(Vec3::to_array);
    [
        Vec3::new(a[0], b[0], c[0]),
        Vec3::new(a[1], b[1], c[1]),
        Vec3::new(a[2], b[2], c[2]),
    ]
}

/// `way` (unit) without its part along `up`: how sections that stand along `up` go round with a rail that
/// climbs. The way itself where it goes along `up`.
fn level(way: Vec3, up: Option<Vec3>) -> Vec3 {
    let flat = up.map(|up| way - up * way.dot(up));
    let flat = flat.filter(|v| v.length() > ALONG);
    flat.and_then(Vec3::normalized)
        .map_or(way, UnitVec3::as_vec)
}

/// The way (unit) `rail` goes from its point at `t`, `up` or down; `None` where it stands still to its end.
fn heading(
    rail: &NurbsCurve<3>,
    t: f64,
    up: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, LoftError> {
    let knots = rail.knot_vector();
    let (first, last) = knots.ends();
    if t == if up { last } else { first } {
        return Ok(None);
    }
    let full = t == first || t == last || knots.multiplicity(t) >= rail.degree();
    let way = if full {
        way_out(rail, t, up, budget, stop)?.map(|(way, _)| way)
    } else {
        read(budget, stop)?;
        let side = if up { Approach::Above } else { Approach::Below };
        let [_, d] = rail.derivs::<2>(t, side)?;
        let d = Vec3::from_array(d);
        Some(if up { d } else { -d })
    };
    Ok(way.and_then(Vec3::normalized).map(UnitVec3::as_vec))
}

/// The stretch of the rail between its points at `a` and `b`, two knots of it or places between two; `None`
/// where it stands still to an end there and so has no way, and an empty one where it has no length.
fn stretch(
    all: &Along<'_>,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stretch>, LoftError> {
    let rail = all.rail;
    let up = a < b;
    pay(2, budget, stop)?;
    let place = |t: f64| Ok::<_, LoftError>(Point3::from_array(rail.point(t, Approach::Above)?));
    let ends = [place(a)?, place(b)?];
    let chord = ends[0].distance(ends[1]);
    let straight = chord > 0.0 && runs_straight(rail, a, b, all.tol, budget, stop)?;
    let long = if straight {
        chord
    } else {
        way_by(rail, a, b, || pay(GAUSS_8.len(), budget, stop))?
    };
    let mut out = Stretch {
        at: [a, b],
        ends,
        ways: Vec::new(),
        drawn: [Vec3::ZERO; 2],
        long,
        straight,
        up: all.up,
    };
    if long.is_nan() || long <= 0.0 {
        out.long = 0.0;
        return Ok(Some(out));
    }
    let (Some(leaves), Some(back)) = (
        heading(rail, a, up, budget, stop)?,
        heading(rail, b, !up, budget, stop)?,
    ) else {
        return Ok(None);
    };
    out.ways.push(leaves);
    if !straight {
        for i in 1..PARTS {
            let t = a + (b - a) * f64::from(i) / f64::from(PARTS);
            out.ways.extend(heading(rail, t, up, budget, stop)?);
        }
    }
    out.ways.push(-back);
    out.drawn = [leaves, -back];
    for way in &mut out.ways {
        *way = level(*way, all.up);
    }
    Ok(Some(out))
}

/// The stretches of the rail from its point at `from` to the one at `to`, straight ones that go on the
/// same way as one; none where the rail stands still somewhere in between and so has no way there.
fn stretches(
    all: &Along<'_>,
    [from, to]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Stretch>, LoftError> {
    let inside = |x: f64| from.min(to) < x && x < from.max(to);
    let mut out: Vec<Stretch> = Vec::new();
    let mut a = from;
    let ends = breakpoints(all.rail, from, from < to)
        .map(|(x, _)| x)
        .skip_while(|&x| !inside(x))
        .take_while(|&x| inside(x))
        .chain(core::iter::once(to));
    for b in ends {
        let Some(next) = stretch(all, [a, b], budget, stop)? else {
            return Ok(Vec::new());
        };
        a = b;
        if next.long == 0.0 {
            continue;
        }
        if let Some(last) = out.last_mut()
            && last.plain()
            && next.plain()
            && turn(last.leaves(), next.leaves()).length() <= CORNER
            && last.leaves().dot(next.leaves()) > 0.0
        {
            last.at[1] = next.at[1];
            last.ends[1] = next.ends[1];
            last.drawn[1] = next.drawn[1];
            last.long += next.long;
            continue;
        }
        out.push(next);
    }
    Ok(out)
}

/// A section between stretches of the rail, given or to be laid in: it stands on the joints from `first`
/// to `last`, the same but where a step that the tolerance hides is one corner. Joint `j` is where stretch
/// `j` begins, and the last where the last one ends.
#[derive(Clone, Copy, Debug)]
struct Stand {
    first: usize,
    last: usize,
    /// That step, as it was found: the rail may have another beside it that is one too.
    step: Option<Drawn>,
    /// Whether it is on a corner, as it was found between the rail's parameters at the stands beside it.
    asked: Option<([f64; 2], bool)>,
    /// That nothing more is to be laid in up to the next stand, as it was found.
    settled: Option<Settled>,
}

/// What was asked of the rail between two stands that nothing is to be laid in between, but where it is farthest
/// aside.
#[derive(Clone, Copy, Debug)]
struct Settled {
    /// The rail's parameter at the second of the two, and the ways on from the one and into the other.
    to: f64,
    ways: [Vec3; 2],
    /// The stretch it strays the farthest in, counted from the first of the two, and the parts of it up to there.
    split: Option<(usize, u32)>,
}

/// How the rail and a section stand to each other: the way it comes in and the way it goes on, a mitre's
/// lean taken off the plane.
#[derive(Clone, Copy, Debug)]
struct Sides {
    into: Vec3,
    on: Vec3,
}

impl Sides {
    /// These, with a section's `own` ways on the stretches before and after it that have one; where it is on
    /// no `corner`, one way for both sides.
    fn with(self, own: [Option<Vec3>; 2], corner: bool) -> Self {
        let [into, on] = own;
        if corner {
            return Self {
                into: into.unwrap_or(self.into),
                on: on.unwrap_or(self.on),
            };
        }
        let way = match (into, on) {
            (Some(into), Some(on)) => (into + on).normalized().map(UnitVec3::as_vec),
            (one, other) => one.or(other),
        };
        way.map_or(self, |way| Self { into: way, on: way })
    }
}

/// One span between two sections given.
#[derive(Clone)]
struct Span<'a> {
    all: &'a Along<'a>,
    stretches: Vec<Stretch>,
    /// The sections given at its ends, as the span has them.
    ends: [Sides; 2],
}

/// The even bend between two planes, and the rail's stretches held against it.
struct Bend<'s> {
    stretches: &'s [Stretch],
    from: Vec3,
    whole: Vec3,
    long: f64,
    /// All the rail turns there, one way or the other (radians).
    bent: f64,
}

impl<'s> Bend<'s> {
    fn new(stretches: &'s [Stretch], from: Vec3, to: Vec3) -> Self {
        let ways = stretches.iter().flat_map(|s| s.ways.iter().copied());
        let mut last = from;
        let mut bent = 0.0;
        for way in ways.chain(core::iter::once(to)) {
            bent += turn(last, way).length();
            last = way;
        }
        Self {
            stretches,
            from,
            whole: turn(from, to),
            long: stretches.iter().map(|s| s.long).sum(),
            bent,
        }
    }

    /// How far a straight stretch `long` would stand off a bend that turns evenly by all the rail does.
    fn off(&self, long: f64) -> f64 {
        self.bent / self.long * long * long / 8.0
    }

    /// How far aside of a loft that turns evenly from the one end to the other the rail runs, for both to be
    /// where they are at the ends: where each stretch ends, and between the [`PARTS`] of a curved one. With
    /// each the stretch and the parts of it up to there.
    fn off_even(&self) -> Vec<(f64, usize, u32)> {
        let (mut run, mut aside) = (0.0, Vec3::ZERO);
        let mut at = Vec::with_capacity(self.stretches.len());
        let mut on = |way: Vec3, long: f64, place: (usize, u32)| {
            let even = turned(
                &map(self.whole * ((run + 0.5 * long) / self.long)),
                self.from,
            );
            aside += turn(even, way) * long;
            run += long;
            at.push((run / self.long, aside, place));
        };
        for (i, s) in self.stretches.iter().enumerate() {
            if s.straight {
                on(s.middle(), s.long, (i, PARTS));
                continue;
            }
            for (part, w) in (1..).zip(s.ways.windows(2)) {
                let &[a, b] = w else { continue };
                let way = turned(&map(turn(a, b) * 0.5), a);
                on(way, s.long / f64::from(PARTS), (i, part));
            }
        }
        at.iter()
            .map(|&(share, v, (i, part))| ((v - aside * share).length(), i, part))
            .collect()
    }

    /// The most of [`Bend::off_even`].
    fn aside(&self) -> f64 {
        let off = self.off_even();
        off.iter().fold(0.0, |most, &(off, ..)| off.max(most))
    }

    /// Where that is: a stretch, and the parts of it up to there.
    fn farthest(&self) -> Option<(usize, u32)> {
        let off = self.off_even();
        let far = off.iter().max_by(|a, b| a.0.total_cmp(&b.0))?;
        Some((far.1, far.2))
    }

    /// Whether the rail is no even bend within `tol`.
    fn strays(&self, tol: f64) -> bool {
        let legs = self.stretches.iter().filter(|s| s.straight);
        let hidden = legs.map(|s| self.off(s.long)).fold(tol, f64::max);
        self.aside() > hidden.min(COARSE * tol)
    }
}

impl Span<'_> {
    /// Puts a joint into stretch `i` at the rail's parameter `t`; whether that was possible. `stands` are on
    /// the joints as they are then.
    fn cut(
        &mut self,
        stands: &mut [Stand],
        i: usize,
        t: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        let Some(at) = self.stretches.get(i).map(|s| s.at) else {
            return Ok(false);
        };
        let [Some(a), Some(b)] = [
            stretch(self.all, [at[0], t], budget, stop)?,
            stretch(self.all, [t, at[1]], budget, stop)?,
        ] else {
            return Ok(false);
        };
        if a.long == 0.0 || b.long == 0.0 {
            return Ok(false);
        }
        self.stretches.splice(i..=i, [a, b]);
        for stand in stands {
            stand.first += usize::from(stand.first > i);
            stand.last += usize::from(stand.last > i);
        }
        Ok(true)
    }

    /// The rail's parameter at joint `j`.
    fn param(&self, j: usize) -> f64 {
        match (self.stretches.get(j), self.stretches.last()) {
            (Some(s), _) => s.at[0],
            (None, Some(s)) => s.at[1],
            (None, None) => f64::NAN,
        }
    }

    /// The rail's point at joint `j`.
    fn point(&self, j: usize) -> Option<Point3> {
        match (self.stretches.get(j), self.stretches.last()) {
            (Some(s), _) => Some(s.ends[0]),
            (None, last) => last.map(|s| s.ends[1]),
        }
    }

    /// The stretches between two neighbouring stands.
    fn between(&self, a: Stand, b: Stand) -> &[Stretch] {
        self.stretches.get(a.last..b.first).unwrap_or(&[])
    }

    /// The corner the rail turns at joint `j` between the stands `a` and `b`.
    fn corner(
        &self,
        j: usize,
        [a, b]: [Stand; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Drawn>, LoftError> {
        let beside = [self.param(a.last), self.param(b.first)];
        drawn_corner(
            self.all.rail,
            self.param(j),
            beside,
            self.all.tol,
            budget,
            stop,
        )
    }

    /// The stand at joint `j` between `a` and `b`: with the other joints of a step that is one corner.
    fn stand(
        &self,
        j: usize,
        [a, b]: [Stand; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Stand, LoftError> {
        let mut out = Stand {
            first: j,
            last: j,
            step: None,
            asked: None,
            settled: None,
        };
        if let Some(d) = self.corner(j, [a, b], budget, stop)? {
            let on = |j: &usize| (d.from..=d.to).contains(&self.param(*j));
            out.first = (a.last + 1..j).rev().take_while(on).last().unwrap_or(j);
            out.last = (j + 1..b.first).take_while(on).last().unwrap_or(j);
            out.step = (out.first < out.last).then_some(d);
        }
        Ok(out)
    }

    /// Whether the rail is one straight stretch from stand `i` of `stands` to the one before, and to the one
    /// after: a leg.
    fn legs(&self, stands: &[Stand], i: usize) -> [bool; 2] {
        [i.checked_sub(1), Some(i)].map(|from| {
            let pair = from.and_then(|from| stands.get(from..from + 2));
            matches!(pair, Some(&[a, b]) if matches!(self.between(a, b), [one] if one.plain()))
        })
    }

    /// How each of `stands` is stood on.
    // perf: a corner is asked again only where a section has come to stand beside it.
    fn sides(
        &self,
        stands: &mut [Stand],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Sides>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let mut out = vec![self.ends[0]];
        for i in 1..stands.len().saturating_sub(1) {
            let Some(&[a, s, b]) = stands.get(i - 1..i + 2) else {
                return Err(bad);
            };
            let beside = [self.param(a.last), self.param(b.first)];
            let corner = match s.asked {
                Some((then, corner)) if then == beside => corner,
                _ => s.step.is_some() || self.corner(s.first, [a, b], budget, stop)?.is_some(),
            };
            if let Some(s) = stands.get_mut(i) {
                s.asked = Some((beside, corner));
            }
            out.push(self.stood(stands, i, corner).ok_or(bad)?);
        }
        out.push(self.ends[1]);
        Ok(out)
    }

    /// How the section laid in at stand `i` of `stands` is stood on, a `corner` or not.
    fn stood(&self, stands: &[Stand], i: usize, corner: bool) -> Option<Sides> {
        let s = stands.get(i)?;
        let before = s.first.checked_sub(1).and_then(|j| self.stretches.get(j))?;
        let after = self.stretches.get(s.last)?;
        let (into, on) = (before.comes(), after.leaves());
        if corner {
            return Some(Sides { into, on });
        }
        // Where a bend begins or ends, along the leg beside it; and halfway between the two ways on it.
        let way = match self.legs(stands, i) {
            [true, false] => into,
            [false, true] => on,
            _ => (into + on).normalized()?.as_vec(),
        };
        Some(Sides { into: way, on: way })
    }

    /// The joints of the longest straight stretch between `a` and `b` that stands off a bend over them by
    /// more than `tol`, but for those the two stand on; none where there is no such stretch.
    fn straight(&self, bend: &Bend<'_>, a: Stand, b: Stand, tol: f64) -> Vec<usize> {
        let inside = |j: &usize| a.last < *j && *j < b.first;
        let mut best: Option<(f64, usize)> = None;
        for (i, s) in self.between(a, b).iter().enumerate() {
            let j = a.last + i;
            if s.straight
                && bend.off(s.long) > tol
                && [j, j + 1].iter().any(inside)
                && best.is_none_or(|(long, _)| s.long > long)
            {
                best = Some((s.long, j));
            }
        }
        best.map_or(Vec::new(), |(_, j)| {
            [j, j + 1].into_iter().filter(inside).collect()
        })
    }

    /// The joint between `a` and `b` the rail turns the largest corner at.
    fn largest_corner(
        &self,
        a: Stand,
        b: Stand,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, LoftError> {
        let mut best: Option<(f64, usize)> = None;
        for j in a.last + 1..b.first {
            let way = |s: Option<&Stretch>, end: fn(&Stretch) -> Vec3| s.map(end);
            let (Some(into), Some(on)) = (
                way(self.stretches.get(j - 1), Stretch::comes),
                way(self.stretches.get(j), Stretch::leaves),
            ) else {
                continue;
            };
            // (a bend that begins or ends there may be a corner too, one the tolerance hides)
            let round = [j - 1, j].into_iter().filter_map(|i| self.stretches.get(i));
            let round = round.filter(|s| !s.straight).map(|s| {
                let turned = turn(s.leaves(), s.comes()).length();
                if setback(s.long, turned) <= self.all.tol {
                    turned
                } else {
                    0.0
                }
            });
            let here = round.fold(turn(into, on).length(), f64::max);
            if here > CORNER
                && best.is_none_or(|(most, _)| here > most)
                && self.corner(j, [a, b], budget, stop)?.is_some()
            {
                best = Some((here, j));
            }
        }
        Ok(best.map(|(_, j)| j))
    }

    /// Where the span's sections stand, those given at its ends, `stands`, and those to be laid in between.
    /// `beside` it the rail runs straight along to another section.
    // perf: the stretches between two sections once as they come to stand there, with `drawn_corner`'s reads for
    // each joint of them, and a look at each section laid in for every other.
    fn stands(
        &mut self,
        mut stands: Vec<Stand>,
        span: usize,
        beside: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Stand>, LoftError> {
        loop {
            let sides = self.sides(&mut stands, budget, stop)?;
            pay(stands.len(), budget, stop)?;
            let mut settled: Vec<(usize, Settled)> = Vec::new();
            let mut found: Option<(usize, Vec<usize>)> = None;
            let mut split: Option<(usize, usize, u32)> = None;
            for (i, (w, s)) in stands.windows(2).zip(sides.windows(2)).enumerate() {
                let (&[a, b], &[from, to]) = (w, s) else {
                    continue;
                };
                let (end, ways) = (self.param(b.first), [from.on, to.into]);
                if let Some(known) = a.settled.filter(|s| s.to == end && s.ways == ways) {
                    split = split.or_else(|| known.split.map(|(s, part)| (i, a.last + s, part)));
                    continue;
                }
                let parts = self.between(a, b).iter().map(|s| s.ways.len());
                pay(parts.sum(), budget, stop)?;
                let bend = Bend::new(self.between(a, b), from.on, to.into);
                if bend.stretches.len() < 2 {
                    continue;
                }
                let tol = self.all.tol;
                let mut joints = self.straight(&bend, a, b, COARSE * tol);
                let strays = bend.strays(tol);
                // With a section laid in, no corner beside it is left to be bent round.
                if joints.is_empty() && (stands.len() > 2 || strays) {
                    joints.extend(self.largest_corner(a, b, budget, stop)?);
                }
                if joints.is_empty() && strays {
                    joints = self.straight(&bend, a, b, tol);
                }
                if !joints.is_empty() {
                    found = Some((i, joints));
                    break;
                }
                // Beside a straight stretch, or a section laid in, a bend is followed however it bends.
                let far = (strays && (beside || stands.len() > 2)).then(|| bend.farthest());
                let far = far.flatten();
                split = split.or_else(|| far.map(|(s, part)| (i, a.last + s, part)));
                // (with none laid in yet not all was asked)
                if stands.len() > 2 {
                    let (to, split) = (end, far);
                    settled.push((i, Settled { to, ways, split }));
                }
            }
            for (i, known) in settled {
                if let Some(stand) = stands.get_mut(i) {
                    stand.settled = Some(known);
                }
            }
            if found.is_none()
                && let Some((i, s, part)) = split
            {
                found = if part == PARTS {
                    Some((i, vec![s + 1]))
                } else {
                    let at = self.stretches.get(s).map_or([f64::NAN; 2], |s| s.at);
                    let t = at[0] + (at[1] - at[0]) * f64::from(part) / f64::from(PARTS);
                    let cut = self.cut(&mut stands, s, t, budget, stop)?;
                    cut.then(|| (i, vec![s + 1]))
                };
            }
            let Some((i, joints)) = found else {
                return Ok(stands);
            };
            let before = stands.len();
            for j in joints.into_iter().rev() {
                let (Some(&a), Some(&b)) = (stands.get(i), stands.get(i + 1)) else {
                    return Err(LoftError::Defect(LoftDefect::Matching));
                };
                if a.last < j && j < b.first {
                    let stand = self.stand(j, [a, b], budget, stop)?;
                    stands.insert(i + 1, stand);
                }
            }
            if stands.len() == before {
                return Ok(stands);
            }
            if stands.len() > MAX_WIRES {
                return Err(LoftError::Refused(LoftRefusal::BendPastStationCap {
                    span,
                    asked: self.all.tol,
                    wires: MAX_WIRES,
                }));
            }
        }
    }

    /// Where the section to be laid in at `stand` is: the rail's parameter, the point its two legs come to by
    /// `sides`, the rail's ways, and the plane's normal, halfway between the section's `own`; `None` for a
    /// rail that turns straight back.
    fn place(
        &self,
        stand: Stand,
        [sides, own]: [&Sides; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, Point3, Vec3)>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let Some(normal) = (own.into + own.on).normalized().map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        let [a, b] = [stand.first, stand.last].map(|j| self.point(j));
        let (a, b) = (a.ok_or(bad)?, b.ok_or(bad)?);
        let ends = [self.param(stand.first), self.param(stand.last)];
        if stand.first == stand.last {
            return Ok(Some((ends[0], a, normal)));
        }
        // A step across a corner: where the two legs drawn on come nearest, and the rail there.
        // (as they climb, too: where one begins to is where they meet)
        let legs = self.all.up.and_then(|_| {
            let before = stand.first.checked_sub(1)?;
            let [before, after] = [before, stand.last].map(|j| self.stretches.get(j));
            Some((before?.drawn[1], after?.drawn[0]))
        });
        let (u, v) = legs.unwrap_or((sides.into, sides.on));
        let w = b - a;
        let cos = u.dot(v);
        let square = 1.0 - cos * cos;
        if square <= 0.0 {
            return Ok(None);
        }
        let ahead = (w.dot(u) - w.dot(v) * cos) / square;
        let back = (w.dot(u) * cos - w.dot(v)) / square;
        let (p, q) = (a + u * ahead, b + v * back);
        let at = p + (q - p) * 0.5;
        let (mut lo, mut hi) = (ends[0], ends[1]);
        for _ in 0..f64::MANTISSA_DIGITS {
            read(budget, stop)?;
            let mid = lo + 0.5 * (hi - lo);
            let x = Point3::from_array(self.all.rail.point(mid, Approach::Above)?);
            if (x - at).dot(normal) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(Some((hi, at, normal)))
    }
}

/// A section on the way along the rail.
struct Post {
    at: Point3,
    normal: Vec3,
    sides: Sides,
}

/// `points` of the section at `from` carried along the rail to the one at `to`, turned by `by` and then
/// along `way`; `None` where the rail runs along that section's plane.
fn carried(points: &[Point3], from: &Post, to: &Post, by: &Turn, way: Vec3) -> Option<Vec<Point3>> {
    let slope = way.dot(to.normal);
    if slope.abs() <= ALONG {
        return None;
    }
    Some(
        points
            .iter()
            .map(|&x| {
                let x = to.at + turned(by, x - from.at);
                x + way * ((to.at - x).dot(to.normal) / slope)
            })
            .collect(),
    )
}

/// Whether all of `curve` is more than `least` on along `way` from `from`.
fn past(
    curve: &NurbsCurve<3>,
    from: Point3,
    way: Vec3,
    least: f64,
    halvings: u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    pay(curve.points().len(), budget, stop)?;
    let on = |p: &[f64; 3]| (Point3::from_array(*p) - from).dot(way) > least;
    if curve.points().iter().all(on) {
        return Ok(true);
    }
    let ends = [curve.points().first(), curve.points().last()];
    if halvings == 0 || !ends.into_iter().flatten().all(on) {
        return Ok(false);
    }
    let d = curve.domain();
    let (a, b) = curve.split(d.min() + 0.5 * (d.max() - d.min()))?;
    Ok(past(&a, from, way, least, halvings - 1, budget, stop)?
        && past(&b, from, way, least, halvings - 1, budget, stop)?)
}

/// Whether each point of the section at `b` is on from its own of the one at `a`, the way the rail goes from
/// the one to the other, and by `least` of what the rail goes. `curves` are the two, on the same knots.
///
/// Along a straight stretch all points go its way. Round a bend all go parallel to the rail's chord too,
/// each by its distance from the bend's axis, and one past the axis goes back.
fn clear(
    [a, b]: [&Post; 2],
    curves: [&NurbsCurve<3>; 2],
    least: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let Some(way) = (b.at - a.at).normalized() else {
        return Ok(true); // (all the way round)
    };
    let least = res.max(least * a.at.distance(b.at));
    // (a section laid in between two of other weights has some of both: the steps from point to point are
    // then no curve on the weights of either)
    if curves[0].weights() != curves[1].weights() {
        return on_by(curves, way.as_vec(), least, budget, stop);
    }
    let points = curves[0].points().iter().zip(curves[1].points());
    let steps: Vec<[f64; 3]> = points
        .map(|(p, q)| (Point3::from_array(*q) - Point3::from_array(*p)).to_array())
        .collect();
    let knots = curves[0].knot_vector().clone();
    let steps = NurbsCurve::new(knots, steps, curves[0].weights().map(<[f64]>::to_vec))?;
    past(
        &steps,
        Point3::ORIGIN,
        way.as_vec(),
        least,
        HALVINGS,
        budget,
        stop,
    )
}

/// The product of two polynomials of one degree by their Bernstein coefficients.
fn product(a: &[f64], b: &[f64]) -> Option<Vec<f64>> {
    let n = a.len().checked_sub(1)?;
    if b.len() != a.len() {
        return None;
    }
    let mut out = vec![0.0; 2 * n + 1];
    // The share of `a_i b_j` in the coefficient `i + j` is `C(n, i) C(n, j) / C(2 n, i + j)`. Each is told from
    // the one before: past degree 28 the last of the three is no exact double.
    let mut first = 1.0;
    for (i, x) in a.iter().enumerate() {
        let mut share = first;
        for (j, y) in b.iter().enumerate() {
            if j > 0 {
                share *= ((n + 1 - j) * (i + j)) as f64 / (j * (2 * n + 1 - i - j)) as f64;
            }
            *out.get_mut(i + j)? += share * x * y;
        }
        first *= (n - i) as f64 / (2 * n - i).max(1) as f64;
    }
    Some(out)
}

/// Whether the polynomial with these Bernstein coefficients is nowhere below nothing.
fn nowhere_below(
    c: &[[f64; 1]],
    halvings: u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    pay(c.len(), budget, stop)?;
    let on = |c: &[f64; 1]| c[0] >= 0.0;
    if c.iter().all(on) {
        return Ok(true);
    }
    if halvings == 0 || ![c.first(), c.last()].into_iter().flatten().all(on) {
        return Ok(false);
    }
    let (a, b) = split(c, 0.5)?;
    Ok(nowhere_below(&a, halvings - 1, budget, stop)?
        && nowhere_below(&b, halvings - 1, budget, stop)?)
}

/// Whether each point of the second of `curves` is on along the unit `way` from its own of the first, by
/// `least` or more, whatever the weights of the two: told from the curves, not from their control points,
/// which may stand out past them. The two are on the same knots.
///
/// A curve is the same with all its weights scaled: each span's are taken by the largest of them, as the products
/// of two small ones would be nothing.
fn on_by(
    curves: [&NurbsCurve<3>; 2],
    way: Vec3,
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let bad = LoftError::Defect(LoftDefect::Matching);
    pay(curves[0].points().len().saturating_mul(2), budget, stop)?;
    let [Some(a), Some(b)] = curves.map(bezier_spans) else {
        return Err(bad);
    };
    if a.len() != b.len() {
        return Err(bad);
    }
    for (a, b) in a.iter().zip(&b) {
        // each times its weight, so `b / wb - a / wa >= least` is `b wa - a wb - least wa wb >= 0`
        let along = |s: &[([f64; 3], f64)]| -> (Vec<f64>, Vec<f64>) {
            let most = s.iter().fold(0.0_f64, |most, (_, w)| most.max(*w));
            s.iter()
                .map(|&(p, w)| (Vec3::from_array(p).dot(way) / most, w / most))
                .unzip()
        };
        let ((a, wa), (b, wb)) = (along(a), along(b));
        pay(a.len().saturating_mul(a.len()), budget, stop)?;
        let (Some(on), Some(back), Some(whole)) =
            (product(&b, &wa), product(&a, &wb), product(&wa, &wb))
        else {
            return Err(bad);
        };
        let far: Vec<[f64; 1]> = on
            .iter()
            .zip(&back)
            .zip(&whole)
            .map(|((on, back), whole)| [on - back - least * whole])
            .collect();
        if !nowhere_below(&far, HALVINGS, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// [`goes_along`] of the curves themselves where a control point goes back: those stand out past the
/// curves, so each span is halved [`FINER`] times first.
pub(super) fn goes_by(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    way: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, LoftError> {
    let Some([least, most]) = goes_along(a, b, way) else {
        return Ok(None);
    };
    let (Some(way), true) = (way.normalized(), least < 0.0) else {
        return Ok(Some([least, most]));
    };
    let bad = LoftError::Defect(LoftDefect::Matching);
    pay(a.points().len().saturating_mul(2), budget, stop)?;
    let (Some(a), Some(b)) = (bezier_spans(a), bezier_spans(b)) else {
        return Err(bad);
    };
    let mut out = [f64::INFINITY, f64::NEG_INFINITY];
    for (a, b) in a.iter().zip(&b) {
        // (the weights are alike)
        let steps: Vec<[f64; 2]> = (a.iter().zip(b))
            .map(|((p, w), (q, _))| {
                let step = Vec3::from_array(*q) - Vec3::from_array(*p);
                [step.dot(way.as_vec()), *w]
            })
            .collect();
        let mut parts = vec![steps];
        for _ in 0..FINER {
            pay(parts.len().saturating_mul(a.len()), budget, stop)?;
            let mut halves = Vec::with_capacity(2 * parts.len());
            for part in &parts {
                let (low, high) = split(part, 0.5)?;
                halves.extend([low, high]);
            }
            parts = halves;
        }
        for [far, w] in parts.iter().flatten() {
            out = [out[0].min(far / w), out[1].max(far / w)];
        }
    }
    Ok(Some(out))
}

/// How far a loft that runs smooth through a joint bows the longer of the `legs` beside it, where the rail
/// turns by `turn` there, about: as an arc over it does, or a cubic that ends straight over the two, whose
/// second derivative at the joint is `3 turn / (a + b)`, if that is more.
fn bows(turn: f64, legs: [f64; 2]) -> f64 {
    let [a, b] = legs;
    let long = a.max(b);
    turn * long * (0.125_f64).max(long / (a + b) / (3.0 * 3.0_f64.sqrt()))
}

/// A section's parameter on the rail, the rail's point there and the normal of its plane.
type Place = (f64, Point3, Vec3);

/// If every control point of `a` goes the way `way` to its own of `b`, or straight back, to rounding: how far
/// the one goes that goes least, less than nothing for one that goes back, and the one that goes most.
pub(super) fn goes_along(a: &NurbsCurve<3>, b: &NurbsCurve<3>, way: Vec3) -> Option<[f64; 2]> {
    let place = |p: &[f64; 3]| Point3::from_array(*p);
    let steps = || {
        let points = a.points().iter().zip(b.points());
        points.map(|(p, q)| (place(p), place(q)))
    };
    let way = way.normalized()?.as_vec();
    let size = steps().fold(0.0_f64, |m, (p, q)| {
        m.max(p.to_vec().length()).max(q.to_vec().length())
    });
    let alike = match (a.weights(), b.weights()) {
        (None, None) => true,
        (Some(a), Some(b)) => a
            .iter()
            .zip(b)
            .all(|(p, q)| (p - q).abs() <= LAID * p.abs()),
        _ => false,
    };
    (alike && steps().all(|(p, q)| (q - p).cross(way).length() <= LAID * size)).then(|| {
        steps()
            .map(|(p, q)| (q - p).dot(way))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[least, most], far| {
                [least.min(far), most.max(far)]
            })
    })
}

/// Whether a section given on a straight stretch is so near one aslant that on the shorter side the loft
/// goes less than [`NEAR`] of what it goes on the longer: coming there evenly, one curve on through both
/// would run past the one aslant and back.
fn crowded(found: &[Option<Found<'_>>], given: &[Option<Given>], along: &[Option<f64>]) -> bool {
    let pairs = found.windows(2).zip(along.windows(2));
    pairs.zip(given.iter().skip(1)).any(|((f, share), own)| {
        let [Some(a), Some(b)] = f else { return false };
        let (Some(a), Some(b), &[Some(p), Some(q)], Some(own)) = (a.one(), b.one(), share, own)
        else {
            return false;
        };
        own.corner.is_none() && turn(a.leaves(), b.leaves()).length() <= CORNER && p.min(q) < NEAR
    })
}

/// Whether two sections that the loft goes `a` and `b` at, if it goes along the rail, do go round with that,
/// which turns by `by` from the one to the other: turned along with it, the way at the first and the way `out`
/// from the rail to its middle are as near to those of the second as unturned, or nearer.
///
/// Both are asked. A section cut aslant leans without the loft going round, and level sections that grow
/// or shrink along the rail do neither. A way no longer than `tol` says nothing: the rail is at the middle.
/// And where the rail turns about the planes' own axis as far as they do, but for a part of it ([`NEAR`]), the
/// ways need not: they say little along that axis, as from a rail on top of a pipe that bends to the side, and a
/// rail that goes round the pipe turns them by itself.
fn follows([a, b]: [Vec3; 2], out: [Vec3; 2], by: &Turn, tol: f64) -> bool {
    let whole = turned(by, a);
    if by
        .iter()
        .zip(NONE)
        .all(|(v, e)| (*v - e).length() <= CORNER)
    {
        return false;
    }
    let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b));
    let round = angle(a, b);
    let about = a.cross(b).normalized().map(|axis| share_about(by, axis));
    let with = about.is_some_and(|turn| (turn - round).abs() <= NEAR * round);
    with && round > CORNER
        || lean(whole, b) <= lean(a, b) + CORNER
            && (out.iter().any(|v| v.length() <= tol)
                || angle(turned(by, out[0]), out[1]) <= angle(out[0], out[1]) + CORNER)
}

/// The ways of the sections' middle along the rail's `stretches`: the rail's, less what it goes round the
/// sections. From it to the middle it is `out` at the first section and at the last, and between them it is
/// turned from the one to the other by the share of the way.
fn middle_ways(stretches: &[Stretch], out: [Vec3; 2]) -> Vec<Vec3> {
    let whole: f64 = stretches.iter().map(|s| s.long).sum();
    let round = turn(out[0], out[1]);
    let [from, to] = out.map(Vec3::length);
    let at = |share: f64| {
        let way = turned(&map(round * share), out[0]).normalized();
        way.map_or(Vec3::ZERO, |v| v.as_vec() * (from + (to - from) * share))
    };
    let mut ways = Vec::new();
    let mut gone = 0.0;
    for s in stretches {
        let ends = [gone, gone + s.long].map(|far| at(far / whole));
        gone += s.long;
        let own = (ends[1] - ends[0]) / s.long;
        let own = s.ways.iter().filter_map(|&way| (way + own).normalized());
        ways.extend(own.map(UnitVec3::as_vec));
    }
    ways
}

/// How far the turn `by` goes about `axis`: the part of it that is left when that of tilting the axis is taken off.
fn share_about(by: &Turn, axis: UnitVec3) -> f64 {
    let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(|v| turned(by, v));
    // (a turn by `a` about `n` has these as `2 sin a n` and `1 + 2 cos a`)
    let twice = Vec3::new(y.z - z.y, z.x - x.z, x.y - y.x);
    2.0 * fmath::atan2(twice.dot(axis.as_vec()), 1.0 + x.x + y.y + z.z)
}

/// A section given, on the rail.
#[derive(Clone, Copy, Debug)]
struct Given {
    normal: Vec3,
    sides: Sides,
    corner: Option<Drawn>,
}

impl Given {
    /// The way of its plane before it (0) or after (1), without a mitre's lean.
    fn square(&self, side: usize) -> Sides {
        let mut way = self.normal;
        if self.corner.is_some() {
            let corner = Corner {
                into: self.sides.into,
                on: self.sides.on,
                straight: [false; 2],
            };
            way = corner.beside(way).get(side).copied().unwrap_or(way);
        }
        Sides { into: way, on: way }
    }

    /// The way the loft would go along the rail before it (0) or after (1), if it does: a mitre at a joint goes
    /// with both, though the joint may be a bend's.
    fn heading(&self, side: usize) -> Vec3 {
        let Sides { into, on } = self.sides;
        let [a, b] = [turn(into, self.normal), turn(self.normal, on)].map(Vec3::length);
        let mitre = a + b <= turn(into, on).length() + CORNER && a.min(b) * 3.0 > a.max(b);
        if self.corner.is_some() || !mitre {
            self.square(side).on
        } else if side == 0 {
            into
        } else {
            on
        }
    }

    /// The way the loft runs before it (0) or after (1): the rail's. Its plane's at a joint of a bend that the
    /// loft runs through smooth, where that is between the two chords, and at a corner, where the rail may be
    /// at an angle to the loft on one side: then it is halfway between what the plane and the rail say.
    fn way(&self, side: usize) -> Sides {
        let Sides { into, on } = self.sides;
        let between = turn(into, self.normal).length() + turn(self.normal, on).length()
            <= turn(into, on).length() + CORNER;
        if self.corner.is_some() || between {
            return self.square(side);
        }
        let way = if side == 0 { into } else { on };
        Sides { into: way, on: way }
    }
}

/// A span the loft goes round with the rail in, and where the sections stand on it.
#[derive(Clone)]
struct Found<'a> {
    span: Span<'a>,
    stands: Vec<Stand>,
    /// How far from the rail the middle of the nearer of its two sections is.
    size: f64,
}

/// Two curves on the same knots, and what part of its length each has up to each of them.
struct Both<'c> {
    curves: [&'c NurbsCurve<3>; 2],
    knots: Vec<f64>,
    parts: [Vec<f64>; 2],
    /// How long each is.
    whole: [f64; 2],
}

impl<'c> Both<'c> {
    /// `each` is asked before the points of every knot span are read, here and below.
    fn new(
        curves: [&'c NurbsCurve<3>; 2],
        each: &mut impl FnMut() -> Result<(), LoftError>,
    ) -> Result<Self, LoftError> {
        let mut knots = curves[0].knots().to_vec();
        knots.dedup();
        let mut out = Self {
            curves,
            knots,
            parts: [vec![0.0], vec![0.0]],
            whole: [0.0; 2],
        };
        for ((curve, parts), whole) in curves.iter().zip(&mut out.parts).zip(&mut out.whole) {
            for w in out.knots.windows(2) {
                if let &[a, b] = w {
                    *whole += way_by(curve, a, b, &mut *each)?;
                    parts.push(*whole);
                }
            }
            for part in parts {
                *part /= *whole;
            }
        }
        Ok(out)
    }

    /// The length of the longer one.
    fn long(&self) -> f64 {
        self.whole[0].max(self.whole[1])
    }

    /// What part of the length there is up to `t`: the first curve's, and `share` of the way from that to the
    /// second's.
    fn up_to(
        &self,
        t: f64,
        share: f64,
        each: &mut impl FnMut() -> Result<(), LoftError>,
    ) -> Result<f64, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let before = self.knots.partition_point(|&k| k <= t).saturating_sub(1);
        let from = self.knots.get(before).copied().ok_or(bad)?;
        let mut parts = [0.0; 2];
        for (i, part) in parts.iter_mut().enumerate() {
            let known = self.parts.get(i).and_then(|p| p.get(before));
            let (Some(&known), Some(curve), Some(whole)) =
                (known, self.curves.get(i), self.whole.get(i))
            else {
                return Err(bad);
            };
            *part = known + way_by(curve, from, t, &mut *each)? / whole;
        }
        let [a, b] = parts;
        Ok(a + share * (b - a))
    }

    /// The parameter that there is `part` of the length up to ([`Both::up_to`]).
    fn at(
        &self,
        part: f64,
        share: f64,
        each: &mut impl FnMut() -> Result<(), LoftError>,
    ) -> Result<f64, LoftError> {
        let [a, b] = &self.parts;
        let up_to = a.iter().zip(b).map(|(a, b)| a + share * (b - a));
        // (the first knot past it, the last but the first where none is)
        let last = self.knots.len().saturating_sub(1);
        let next = up_to
            .skip(1)
            .position(|p| p >= part)
            .map_or(last, |k| k + 1);
        let ends = [next.checked_sub(1), Some(next)].map(|k| self.knots.get(k?).copied());
        let [Some(mut lo), Some(mut hi)] = ends else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = lo + 0.5 * (hi - lo);
            if self.up_to(mid, share, each)? < part {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(lo + 0.5 * (hi - lo))
    }
}

/// The rail at the two sections given at the ends of a span, and their middles.
struct OnEnds {
    rail: [Point3; 2],
    /// The place of each section nearest to the rail there, and its parameter.
    feet: [Foot; 2],
    middles: [Point3; 2],
    /// Its parameter on each section laid in between them.
    on: Vec<f64>,
    /// Past which turn the sections between these don't say which way they go: [`HALF_ROUND`], and no limit
    /// where [`Along::winding`] has decided it.
    most: f64,
}

/// The sections laid in on a span, each with its share of the way.
enum Run {
    Rows(Vec<(f64, Laid)>),
    /// The one at this stand would cut the next.
    Folds(usize),
}

impl Found<'_> {
    /// How far along the rail its stand `i` is, as a share of the way.
    fn share(&self, i: usize) -> Option<f64> {
        let far = |j: usize| -> Option<f64> {
            Some(self.span.stretches.get(..j)?.iter().map(|s| s.long).sum())
        };
        let stand = self.stands.get(i)?;
        let whole = far(self.span.stretches.len())?;
        Some(0.5 * (far(stand.first)? + far(stand.last)?) / whole)
    }

    /// The one straight stretch the rail is there, if it is one.
    fn one(&self) -> Option<&Stretch> {
        match self.span.stretches.as_slice() {
            [one] if one.plain() => Some(one),
            _ => None,
        }
    }

    /// Stand `k` put `share` of the way on to the next, or back to the one before; `None` where the rail
    /// runs straight there, or the stand is on a corner.
    fn moved(
        &self,
        k: usize,
        on: bool,
        share: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        let next = if on { Some(k + 1) } else { k.checked_sub(1) };
        let (Some(&own), Some(&next)) = (
            self.stands.get(k),
            next.and_then(|next| self.stands.get(next)),
        ) else {
            return Ok(None);
        };
        let run = if on {
            own.last..next.first
        } else {
            next.last..own.first
        };
        let pieces = self.span.stretches.get(run.clone()).unwrap_or(&[]);
        if own.first != own.last || matches!(pieces, [one] if one.straight) {
            return Ok(None);
        }
        let mut left = share * pieces.iter().map(|s| s.long).sum::<f64>();
        let mut order: Vec<usize> = run.collect();
        if !on {
            order.reverse();
        }
        let mut found = self.clone();
        for i in order {
            pay(1, budget, stop)?;
            let Some(s) = self.span.stretches.get(i) else {
                break;
            };
            if left > s.long {
                left -= s.long;
                continue;
            }
            let joint = if s.straight {
                // (at its far end)
                if on { i + 1 } else { i }
            } else {
                let part = if on { left } else { s.long - left } / s.long;
                let t = s.at[0] + (s.at[1] - s.at[0]) * part;
                if !(found.span.cut(&mut found.stands, i, t, budget, stop)?) {
                    return Ok(None);
                }
                i + 1
            };
            // (on the next one there is a section already)
            let taken = |s: &Stand| (s.first..=s.last).contains(&joint);
            if found.stands.iter().any(taken) {
                return Ok(None);
            }
            if let Some(stand) = found.stands.get_mut(k) {
                (stand.first, stand.last) = (joint, joint);
            }
            return Ok(Some(found));
        }
        Ok(None)
    }
}

impl Along<'_> {
    /// Whether the rail's point at `t`, a section's, is on the step of `corner` and still not at the corner:
    /// more than two tolerances from either of the lines the rail comes in and goes on by. A step that the
    /// tolerance hides is that near to both all along where it turns by as much at either end. One that turns
    /// nearly all at the one end is a leg that the next bend begins after, as long as may be, and the section
    /// stands on that leg.
    fn beside_corner(
        &self,
        t: f64,
        corner: Drawn,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        let at = Point3::from_array(self.rail.point(t, Approach::Above)?);
        for (end, up) in [(corner.from, false), (corner.to, true)] {
            let Some(way) = heading(self.rail, end, up, budget, stop)? else {
                continue;
            };
            let on = Point3::from_array(self.rail.point(end, Approach::Above)?);
            if (at - on).cross(way).length() > 2.0 * self.tol {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// How section `k` stands to the rail where that turns `corner` at it, if any.
    fn stood(
        &self,
        k: usize,
        corner: Option<Drawn>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Given>, LoftError> {
        let (Some(&t), Some(Some(n))) = (self.met.get(k), self.planes.get(k)) else {
            return Ok(None);
        };
        let Some(n) = n.normalized().map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        let up = match self.beside(k) {
            [_, Some(next)] => t < next,
            [Some(before), None] => before < t,
            [None, None] => return Ok(None),
        };
        let (first, last) = match corner {
            Some(d) if up => (d.from, d.to),
            Some(d) => (d.to, d.from),
            None => (t, t),
        };
        let back = heading(self.rail, first, !up, budget, stop)?;
        let on = heading(self.rail, last, up, budget, stop)?;
        let (into, on) = match (back, on) {
            (Some(back), Some(on)) => (-back, on),
            (Some(back), None) => (-back, -back),
            (None, Some(on)) => (on, on),
            (None, None) => return Ok(None),
        };
        let [into, on] = [into, on].map(|way| level(way, self.up));
        Ok(Some(Given {
            normal: if n.dot(into + on) < 0.0 { -n } else { n },
            sides: Sides { into, on },
            corner,
        }))
    }

    /// Where the rail meets the sections before and after section `k`; its end is where it meets the point
    /// the loft runs on to.
    fn beside(&self, k: usize) -> [Option<f64>; 2] {
        let before = k.checked_sub(1).and_then(|j| self.met.get(j)).copied();
        let after = self.met.get(k + 1).copied();
        [before, after.or_else(|| self.apex(k))]
    }

    /// The rail's end, where section `k` is the last before the point the loft runs on to.
    fn apex(&self, k: usize) -> Option<f64> {
        (k + 1 == self.met.len() && self.curves.count() > self.met.len())
            .then(|| self.rail.domain().max())
    }

    /// The rows of the loft: the sections given and those laid in between them (the [module](self));
    /// `None` where nothing is to be laid in.
    ///
    /// # Errors
    ///
    /// [`LoftRefusal::TurnsWithin`] for a turn of the rail that a section reaches across, and what paying
    /// `budget` and polling `stop` give.
    pub(super) fn rows(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Rows>, LoftError> {
        let level = self.planes.windows(2).all(|w| match w {
            [Some(a), Some(b)] => lean(*a, *b) <= CORNER,
            _ => true,
        });
        if level {
            return Ok(None);
        }
        let mut size = f64::INFINITY;
        for (k, &t) in self.met.iter().enumerate() {
            let curve = self.curves.curve(k);
            let curve = curve.ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let middle = centroid_by(&curve, k, || pay(GAUSS_8.len(), budget, stop))?;
            let on = Point3::from_array(self.rail.point(t, Approach::Above)?);
            // (at the middle it sizes nothing)
            let far = on.distance(middle);
            if far > self.tol {
                size = size.min(far);
            }
        }
        let tol = self.tol.min((SIZED * size).max(self.res));
        let up = self.upright(budget, stop)?;
        Along { tol, up, ..*self }.rows_to_size(budget, stop)
    }

    /// The line (unit) that all the sections stand along, if their planes turn about one and each of them
    /// faces as the rail goes there but for its climb: upright sections along a rail that climbs. Turned from
    /// one way of the rail to the next, one would lean over in the bend, and stand up again by the next one
    /// given. `None` where a section is at another angle to the rail, or the planes turn about no one line.
    fn upright(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Vec3>, LoftError> {
        pay(self.planes.len(), budget, stop)?;
        let normals = || self.planes.iter().flatten().filter_map(|n| n.normalized());
        let mut pairs = normals().zip(normals().skip(1));
        let up = pairs.find_map(|(a, b)| {
            let [a, b] = [a.as_vec(), b.as_vec()];
            a.cross(b).normalized().filter(|_| lean(a, b) > CORNER)
        });
        let Some(up) = up.map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        if normals().any(|n| n.dot(up).abs() > CORNER) {
            return Ok(None);
        }
        for k in 0..self.met.len() {
            let up = Some(up);
            let Some(own) = Along { up, ..*self }.stood(k, None, budget, stop)? else {
                return Ok(None);
            };
            let Sides { into, on } = own.sides;
            let between = turn(into, own.normal).length() + turn(own.normal, on).length();
            if between > turn(into, on).length() + CORNER {
                return Ok(None);
            }
        }
        Ok(Some(up))
    }

    /// [`Along::rows`] past their size.
    fn rows_to_size(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Rows>, LoftError> {
        let mut given = Vec::with_capacity(self.met.len());
        for (k, &t) in self.met.iter().enumerate() {
            let corner = match self.beside(k) {
                [Some(a), Some(b)] => drawn_corner(self.rail, t, [a, b], self.tol, budget, stop)?,
                _ => None,
            };
            let corner = match corner {
                Some(d) if self.beside_corner(t, d, budget, stop)? => None,
                corner => corner,
            };
            given.push(self.stood(k, corner, budget, stop)?);
        }
        let mut found = Vec::with_capacity(given.len());
        for (span, w) in given.windows(2).enumerate() {
            found.push(match w {
                [Some(a), Some(b)] => self.found(span, [a, b], budget, stop)?,
                _ => None,
            });
        }
        let along = self.straight_on(&found, budget, stop)?;
        // Whether the loft goes round with the rail in any span, or its straight ones are to be held.
        let mut round = false;
        let ones: Vec<bool> = found
            .iter()
            .map(|f| f.as_ref().is_some_and(|f| f.one().is_some()))
            .collect();
        for (span, slot) in found.iter_mut().enumerate() {
            let Some(f) = slot.as_mut().filter(|f| f.one().is_none()) else {
                continue;
            };
            round = true;
            let on = |span: usize| ones.get(span) == Some(&true);
            let beside = span.checked_sub(1).is_some_and(on) || on(span + 1);
            let ends = core::mem::take(&mut f.stands);
            f.stands = f.span.stands(ends, span, beside, budget, stop)?;
        }
        for (span, (f, w)) in found.iter().zip(given.windows(2)).enumerate() {
            let laid = f.as_ref().is_some_and(|f| f.stands.len() > 2);
            if let [Some(a), Some(b)] = w
                && !laid
            {
                self.goes_on(span, [a.normal, b.normal], budget, stop)?;
            }
        }
        round |= crowded(&found, &given, &along);
        if !round && !self.slight(&found) {
            return Ok(None);
        }
        // Each round puts a section on that would cut the next, the first there is: this one was the last.
        let mut put: Option<(usize, usize)> = None;
        loop {
            let (corners, slight) = self.corners(&found, &given, budget, stop)?;
            let mut rows = Rows {
                at: Vec::with_capacity(corners.len()),
                laid: Vec::new(),
                legs: vec![false; corners.len().saturating_sub(1)],
                up: self.up,
                corners,
            };
            let mut other = None;
            for (span, f) in found.iter().enumerate() {
                let first = rows.at.len();
                rows.at.push((span, 0.0));
                let Some(f) = f else { continue };
                let inner = f.stands.len().saturating_sub(2);
                if inner == 0 {
                    continue;
                }
                for (leg, w) in rows.legs.iter_mut().skip(first).zip(f.stands.windows(2)) {
                    let &[a, b] = w else { continue };
                    *leg = matches!(f.span.between(a, b), [one] if one.plain());
                }
                let ends = [(span, first), (span + 1, first + inner + 1)];
                let ends = ends.map(|(k, row)| (k, rows.corner(row)));
                let mut stood = [None; 2];
                for (slot, (k, corner)) in stood.iter_mut().zip(ends) {
                    *slot = self.stood(k, corner, budget, stop)?;
                }
                let [Some(a), Some(b)] = stood else {
                    return Err(LoftError::Defect(LoftDefect::Matching));
                };
                let corners: Vec<bool> = (first..=first + inner + 1)
                    .map(|row| rows.corner(row).is_some())
                    .collect();
                match self.laid(span, f, [a, b], &corners, 0.0, budget, stop)? {
                    Run::Rows(run) => {
                        for (share, laid) in run {
                            rows.laid.push((rows.at.len(), laid));
                            rows.at.push((span, share));
                        }
                    }
                    Run::Folds(at) => {
                        let folds = LoftError::Refused(LoftRefusal::TurnsWithin { span });
                        if put.is_some_and(|before| before >= (span, at)) {
                            return Err(folds);
                        }
                        put = Some((span, at));
                        let on = self.put_on(span, f, at, [a, b], &corners, budget, stop)?;
                        other = Some((span, on.ok_or(folds)?));
                        break;
                    }
                }
            }
            if let Some((span, on)) = other {
                if let Some(slot) = found.get_mut(span) {
                    *slot = Some(on);
                }
                continue;
            }
            // (the last section, and the point after it)
            rows.at
                .extend((found.len()..self.curves.count()).map(|k| (k, 0.0)));
            // One curve through all the sections would bow the straight spans beside one that goes round.
            if round {
                for (leg, &(span, share)) in rows.legs.iter_mut().zip(&rows.at) {
                    *leg |= share == 0.0 && matches!(along.get(span), Some(Some(_)));
                }
            }
            if rows.laid.is_empty() && !slight && !rows.legs.contains(&true) {
                return Ok(None);
            }
            self.leave_legs(&mut rows, budget, stop)?;
            return Ok(Some(rows));
        }
    }

    /// Whether the rail may turn a corner at a section given between two straight stretches of it.
    fn slight(&self, found: &[Option<Found<'_>>]) -> bool {
        found.windows(2).any(|w| {
            let [Some(a), Some(b)] = w else { return false };
            let (Some(a), Some(b)) = (a.one(), b.one()) else {
                return false;
            };
            bows(turn(a.leaves(), b.leaves()).length(), [a.long, b.long]) > COARSE * self.tol
        })
    }

    /// Refuses two sections given with nothing laid in between, `normals` on along the loft, if they cut each
    /// other: the rail goes on from the plane of the one and to that of the other, and a point of the second is
    /// back behind the first, and its own of the first past the second. The loft would fold over itself, as
    /// round a bend whose axis is within the sections. Points are looked at, so a cut may be missed that is
    /// smaller than the way between them; one that is found is there.
    fn goes_on(
        &self,
        span: usize,
        normals: [Vec3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let mut on = [Point3::ORIGIN; 2];
        for (on, k) in on.iter_mut().zip([span, span + 1]) {
            read(budget, stop)?;
            let t = *self.met.get(k).ok_or(bad)?;
            *on = Point3::from_array(self.rail.point(t, Approach::Above)?);
        }
        let far = |step: Vec3| normals.map(|n| step.dot(n));
        if lean(normals[0], normals[1]) <= CORNER || far(on[1] - on[0]).iter().any(|d| *d <= 0.0) {
            return Ok(());
        }
        let [a, b] = [span, span + 1].map(|k| self.curves.curve(k));
        let (a, b) = (a.ok_or(bad)?, b.ok_or(bad)?);
        let mut before = None;
        for (u, _) in a.knot_vector().breakpoints() {
            let first = before.replace(u).unwrap_or(u);
            for i in 1..=PARTS {
                pay(2, budget, stop)?;
                let u = first + (u - first) * f64::from(i) / f64::from(PARTS);
                let [p, q] = [&a, &b].map(|c| c.point(u, Approach::Above));
                let step = Point3::from_array(q?) - Point3::from_array(p?);
                if far(step).iter().all(|d| *d < -self.res) {
                    return Err(LoftError::Refused(LoftRefusal::TurnsWithin { span }));
                }
            }
        }
        Ok(())
    }

    /// Of each span between two sections given, if the rail runs straight along it and the loft too, each
    /// point of the one section going the rail's way to its own of the next, how far the one goes that goes
    /// least, of the one that goes most. Two sections that cut each other there are refused.
    fn straight_on(
        &self,
        found: &[Option<Found<'_>>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Option<f64>>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let mut along = vec![None; found.len()];
        for (span, (f, along)) in found.iter().zip(&mut along).enumerate() {
            let Some(one) = f.as_ref().and_then(Found::one) else {
                continue;
            };
            let [a, b] = [span, span + 1].map(|k| self.curves.curve(k));
            let (a, b) = (a.ok_or(bad)?, b.ok_or(bad)?);
            pay(a.points().len().saturating_mul(2), budget, stop)?;
            let way = one.ends[1] - one.ends[0];
            if let Some([least, most]) = goes_by(&a, &b, way, budget, stop)? {
                if least < -self.res
                    && let Some(way) = way.normalized()
                    && !on_by([&a, &b], way.as_vec(), -self.res, budget, stop)?
                {
                    return Err(LoftError::Refused(LoftRefusal::TurnsWithin { span }));
                }
                *along = Some(least / most);
            }
        }
        Ok(along)
    }

    /// Has the loft leave the legs of `rows` that a section aslant is at the other end of as at a corner: the
    /// points of such a leg have not gone equally far, and going on as they come they would run the bend beside
    /// it askew, by more than [`COARSE`] tolerances.
    fn leave_legs(
        &self,
        rows: &mut Rows,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), LoftError> {
        if !rows.legs.contains(&true) {
            return Ok(());
        }
        // How far the sections given reach from the rail.
        let mut wide: f64 = 0.0;
        for (k, &t) in self.met.iter().enumerate() {
            let Some(curve) = self.curves.curve(k) else {
                continue;
            };
            pay(curve.points().len(), budget, stop)?;
            let at = Point3::from_array(self.rail.point(t, Approach::Above)?);
            let out = curve.points().iter();
            wide = out.fold(wide, |w, &p| w.max(Point3::from_array(p).distance(at)));
        }
        let mut places: Vec<Option<Place>> = Vec::with_capacity(rows.at.len());
        let mut laid = rows.laid.iter().peekable();
        for (k, &(section, _)) in rows.at.iter().enumerate() {
            read(budget, stop)?;
            let (t, normal) = match laid.next_if(|(row, _)| *row == k) {
                Some((_, laid)) => (Some(laid.t), Some(laid.normal)),
                // (a point the loft runs on to is met by no plane)
                None => (
                    self.met.get(section).copied(),
                    self.planes.get(section).copied().flatten(),
                ),
            };
            places.push(match (t, normal) {
                (Some(t), Some(normal)) => {
                    let at = self.rail.point(t, Approach::Above)?;
                    Some((t, Point3::from_array(at), normal))
                }
                _ => None,
            });
        }
        for (k, w) in places.windows(3).enumerate() {
            let &[Some(a), Some(own), Some(b)] = w else {
                continue;
            };
            // How much farther than others the points of `far` farthest from the rail have come here, of the
            // way.
            let askew = |far: Place| fmath::tan(lean(own.2, far.2)) * wide / far.1.distance(own.1);
            let leg = |span: usize| rows.legs.get(span) == Some(&true);
            let split = match (leg(k), leg(k + 1)) {
                (false, false) => false,
                // (a cubic that begins with another slope than it has on the whole is off by 4/27 of that)
                (true, false) => askew(a) * b.1.distance(own.1) * 4.0 / 27.0 > COARSE * self.tol,
                (false, true) => askew(b) * a.1.distance(own.1) * 4.0 / 27.0 > COARSE * self.tol,
                // (and one that ends with more than three times the slope turns back on its way)
                (true, true) => askew(a).max(askew(b)) > NEAR,
            };
            if split && let Some(slot @ None) = rows.corners.get_mut(k + 1) {
                *slot = Some(Drawn::level(own.0, own.2));
            }
        }
        Ok(())
    }

    /// `found`, whose section at stand `at` would cut the next, with one of the two put on along the bend it
    /// begins or ends, by the least of [`ON`] that keeps it clear; `None` where none does, or the bend is
    /// too far from the rail's then ([`ASIDE`]).
    #[allow(clippy::too_many_arguments)] // the span, what stands on it and the run's
    fn put_on<'a>(
        &self,
        span: usize,
        found: &Found<'a>,
        at: usize,
        given: [Given; 2],
        corners: &[bool],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Found<'a>>, LoftError> {
        let last = found.stands.len().saturating_sub(1);
        for (k, on) in [(at + 1, true), (at, false)] {
            if k == 0 || k >= last || corners.get(k) != Some(&false) {
                continue;
            }
            for share in ON {
                let Some(put) = found.moved(k, on, share, budget, stop)? else {
                    break;
                };
                let clear = match self.laid(span, &put, given, corners, CLEAR, budget, stop)? {
                    Run::Rows(_) => true,
                    Run::Folds(next) => next > at,
                };
                if !clear {
                    continue;
                }
                let sides = |k: usize| {
                    put.stands.get(k)?;
                    if k == 0 {
                        Some(given[0].way(1))
                    } else if k == last {
                        Some(given[1].way(0))
                    } else {
                        put.span
                            .stood(&put.stands, k, corners.get(k) == Some(&true))
                    }
                };
                let from = if on { k - 1 } else { k };
                let (Some(&[a, b]), Some(into), Some(out)) =
                    (put.stands.get(from..from + 2), sides(from), sides(from + 1))
                else {
                    return Ok(None);
                };
                let bend = Bend::new(put.span.between(a, b), into.on, out.into);
                return Ok((bend.aside() <= ASIDE * found.size).then_some(put));
            }
        }
        Ok(None)
    }

    /// The corner the rail turns at each row, of the sections given and those of `found`: where it is one
    /// between the rows beside it, and at any joint of two legs, however slight, or of two straight stretches
    /// between sections given that a loft through it smooth [`bows`] by more than [`COARSE`] tolerances. With
    /// them, whether there is one more than there is without this module.
    ///
    /// And where one of those is one and the straight stretch from there does not go the way the loft has
    /// at the row, any joint is: two rows that each go their own way on one chord would bow the leg beside
    /// them.
    fn corners(
        &self,
        found: &[Option<Found<'_>>],
        given: &[Option<Given>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Option<Drawn>>, bool), LoftError> {
        /// A row: the rail's parameter, the way the loft has there if it turns no corner, that of the one
        /// straight stretch to the next row, if there is just the one, whether that is a leg, and the step
        /// it was laid in across.
        struct Row {
            t: f64,
            way: Option<Vec3>,
            next: Option<(Vec3, f64)>,
            leg: bool,
            step: Option<Drawn>,
        }
        let mut rows = Vec::new();
        for (k, &t) in self.met.iter().enumerate() {
            let own = given.get(k).copied().flatten();
            let own = own.map(|g| Given { corner: None, ..g }.way(1).on);
            let f = found.get(k).and_then(Option::as_ref);
            let next = |i: usize| {
                let (f, w) = f.and_then(|f| Some((f, f.stands.get(i..i + 2)?)))?;
                let &[a, b] = w else { return None };
                match f.span.between(a, b) {
                    [one] if one.straight => Some((one.leaves(), one.long)),
                    _ => None,
                }
            };
            let inner = f.map_or(0, |f| f.stands.len().saturating_sub(2));
            rows.push(Row {
                t,
                way: own,
                next: next(0),
                leg: inner > 0 && next(0).is_some(),
                step: None,
            });
            for (i, stand) in f.into_iter().flat_map(|f| &f.stands).enumerate().skip(1) {
                if i <= inner {
                    rows.push(Row {
                        t: f.map_or(f64::NAN, |f| f.span.param(stand.first)),
                        way: f
                            .and_then(|f| f.span.stood(&f.stands, i, false))
                            .map(|sides| sides.on),
                        next: next(i),
                        leg: next(i).is_some(),
                        step: stand.step,
                    });
                }
            }
            rows.extend(self.apex(k).map(|t| Row {
                t,
                way: None,
                next: None,
                leg: false,
                step: None,
            }));
        }
        let mut out = vec![None; rows.len()];
        let mut slight = false;
        for (slot, w) in out.iter_mut().skip(1).zip(rows.windows(3)) {
            let [a, row, b] = w else { continue };
            *slot = match row.step {
                None => drawn_corner(self.rail, row.t, [a.t, b.t], self.tol, budget, stop)?,
                step => step,
            };
            let (Some((into, x)), Some((on, y))) = (a.next, row.next) else {
                continue;
            };
            let bow = bows(turn(into, on).length(), [x, y]);
            if slot.is_none() && (a.leg && row.leg || bow > COARSE * self.tol) {
                *slot = joint_at(self.rail, row.t, self.tol, budget, stop)?;
                slight |= slot.is_some();
            }
        }
        loop {
            pay(rows.len(), budget, stop)?;
            let mut more = None;
            for (k, w) in rows.windows(2).enumerate() {
                let [a, b] = w else { continue };
                let Some((way, _)) = a.next else { continue };
                for (row, on, other) in [(a, k, k + 1), (b, k + 1, k)] {
                    let own = |k: usize| out.get(k).copied().flatten().is_some();
                    let inner = on > 0 && on + 1 < rows.len();
                    if inner
                        && !own(on)
                        && own(other)
                        && row.way.is_some_and(|w| turn(w, way).length() > CORNER)
                        && let Some(joint) = joint_at(self.rail, row.t, self.tol, budget, stop)?
                    {
                        more = Some((on, joint));
                    }
                }
                if more.is_some() {
                    break;
                }
            }
            let Some((k, joint)) = more else {
                return Ok((out, slight));
            };
            slight = true;
            if let Some(slot) = out.get_mut(k) {
                *slot = Some(joint);
            }
        }
    }

    /// The span from section `span` to the next, `given`, and where the sections to be laid in stand on it;
    /// `None` where the loft does not go round with the rail.
    fn found(
        &self,
        span: usize,
        given: [&Given; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Found<'_>>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let (Some(&from), Some(&to)) = (self.met.get(span), self.met.get(span + 1)) else {
            return Err(bad);
        };
        let all = stretches(self, [from, to], budget, stop)?;
        let (Some(head), Some(tail)) = (all.first(), all.last()) else {
            return Ok(None);
        };
        let one = all.len() == 1 && head.plain();
        if all.len() == 1 && head.straight && !one {
            return Ok(None);
        }
        let at = [head.ends[0], tail.ends[1]];
        // A section given stands square to the bend its rail's chords are drawn in: at an angle to the chord there
        // that the next joint explains. One further askew says nothing of how the rail turns.
        let joints = [
            all.get(..2),
            all.len().checked_sub(2).and_then(|k| all.get(k..)),
        ];
        let joints = joints.map(|w| match w {
            Some([a, b]) => turn(a.comes(), b.leaves()).length(),
            _ => 0.0,
        });
        let end = |given: &Given, side: usize, joint: f64| {
            let (plane, way) = (given.square(side), given.way(side));
            if turn(plane.on, way.on).length() <= joint + CORNER {
                plane
            } else {
                way
            }
        };
        let ends = [end(given[0], 1, joints[0]), end(given[1], 0, joints[1])];
        let by = along(all.iter().flat_map(|s| s.ways.iter().copied()));
        let mut out = [Vec3::ZERO; 2];
        let ways = [given[0].heading(1), given[1].heading(0)];
        for ((v, way), (k, x)) in out
            .iter_mut()
            .zip(ways)
            .zip([(span, at[0]), (span + 1, at[1])])
        {
            let curve = self.curves.curve(k).ok_or(bad)?;
            let to = centroid_by(&curve, k, || pay(GAUSS_8.len(), budget, stop))? - x;
            // (square to the way there: in a mitre it is at half the corner to that)
            *v = to - way * to.dot(way);
        }
        // (a rail straight all the way turns nothing round, and asks for nothing)
        // (a rail that goes round the sections turns by itself: less that, they may turn as their planes do)
        if !one && !follows(ways, out, &by, self.tol) {
            pay(all.iter().map(|s| s.ways.len()).sum(), budget, stop)?;
            if !follows(ways, out, &along(middle_ways(&all, out)), self.tol) {
                return Ok(None);
            }
        }
        let here = Span {
            all: self,
            stretches: all,
            ends,
        };
        let count = here.stretches.len();
        // The joints of a corner a section given stands on are its own, and so are those within the
        // tolerance of the rail's point there.
        let own = |j: &usize, x: Point3, corner: Option<Drawn>| {
            here.point(*j).is_some_and(|p| p.distance(x) <= self.tol)
                || corner.is_some_and(|d| (d.from..=d.to).contains(&here.param(*j)))
        };
        let start = (1..count)
            .take_while(|j| own(j, at[0], given[0].corner))
            .last()
            .unwrap_or(0);
        let end = (start + 1..count)
            .rev()
            .take_while(|j| own(j, at[1], given[1].corner))
            .last()
            .unwrap_or(count);
        let ends = [
            Stand {
                first: 0,
                last: start,
                step: None,
                asked: None,
                settled: None,
            },
            Stand {
                first: end,
                last: count,
                step: None,
                asked: None,
                settled: None,
            },
        ];
        let [a, b] = out.map(Vec3::length);
        Ok(Some(Found {
            span: here,
            stands: ends.to_vec(),
            size: a.min(b),
        }))
    }

    /// The section at `post`, `share` of the way from the first of `curves` to the second, of which `rows` are
    /// the points carried there, each with the place on it nearest to the rail, the rail and its middle after
    /// them ([`OnEnds`]). The rail is at `u` on it. With it how far the first is turned about the rail to come
    /// to the second.
    ///
    /// Both run through the rail there, but where the rail goes round them at different sides of theirs, and
    /// what is just halfway between is not: of two circles turned with the rail by `a` it is smaller by
    /// `cos(a / 2)`, and where they are not turned with it, it passes beside the rail by `r (1 - cos(a / 2))`.
    /// So if the sections are turned about the rail as their middles are, both are first turned to where the
    /// one between is; and then that is moved so that its place between the two the rail is at is where
    /// those two are.
    #[allow(clippy::too_many_arguments)] // what stands there and the two sections
    fn laid_at(
        &self,
        span: usize,
        post: &Post,
        curves: [&NurbsCurve<3>; 2],
        rows: [&[Point3]; 2],
        u: f64,
        share: f64,
        most: f64,
    ) -> Result<(NurbsCurve<3>, f64), LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let (Some((_, [foot_a, rail_a, middle_a])), Some((_, [foot_b, rail_b, middle_b]))) = (
            rows[0].split_last_chunk::<3>(),
            rows[1].split_last_chunk::<3>(),
        ) else {
            return Err(bad);
        };
        // Seen along the way there: in a mitre the section is longer across it.
        let across = post.sides.into - post.normal * post.sides.into.dot(post.normal);
        let seen = post.sides.into.dot(post.normal).abs();
        let sized = |v: Vec3, by: f64| match across.normalized().map(UnitVec3::as_vec) {
            Some(w) => v + w * (v.dot(w) * (by - 1.0)),
            None => v,
        };
        // A fold has turned one of them over: nothing is between the two.
        let round = |row: &[Point3], m: Point3| {
            let (mut area, mut long) = (0.0, 0.0);
            for w in row.windows(2) {
                if let [p, q] = w {
                    area += (*p - m).cross(*q - m).dot(post.normal);
                    long += p.distance(*q);
                }
            }
            (area, self.tol * long)
        };
        let width = curves[0].points().len();
        let (Some(on), Some(from)) = (rows[0].get(..width), rows[1].get(..width)) else {
            return Err(bad);
        };
        let ((a, least_a), (b, least_b)) = (round(on, *middle_a), round(from, *middle_b));
        if a.abs() > least_a && b.abs() > least_b && (a > 0.0) != (b > 0.0) {
            return Err(LoftError::Refused(LoftRefusal::TurnsWithin { span }));
        }
        let [out_a, out_b] = [middle_a, middle_b].map(|m| sized(*m - post.at, seen));
        let mut by = 0.0;
        if out_a.length().min(out_b.length()) > self.tol {
            let turn = fmath::atan2(out_a.cross(out_b).dot(post.normal), out_a.dot(out_b));
            let whole = about(post.normal, turn);
            let (mut turned_off, mut off) = (0.0, 0.0);
            for (p, q) in on.iter().zip(from) {
                let (p, q) = (sized(*p - *middle_a, seen), sized(*q - *middle_b, seen));
                turned_off += (turned(&whole, p) - q).length_squared();
                off += (p - q).length_squared();
            }
            if turn.abs() > CORNER && turned_off < off {
                if turn.abs() > most {
                    return Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }));
                }
                by = turn;
            }
        }
        let put = |p: &Point3, by: f64| {
            if by == 0.0 {
                return *p;
            }
            let v = turned(&about(post.normal, by), sized(*p - post.at, seen));
            post.at + sized(v, 1.0 / seen)
        };
        let back = (share - 1.0) * by;
        let (a, b): (Vec<Point3>, Vec<Point3>) = (
            on.iter().map(|p| put(p, share * by)).collect(),
            from.iter().map(|p| put(p, back)).collect(),
        );
        let curve = blended([(curves[0], &a), (curves[1], &b)], share)?;
        // (as far beside the rail as it is on the two)
        let off = |foot: &Point3, rail: &Point3, by: f64| put(foot, by) - put(rail, by);
        let (off_a, off_b) = (off(foot_a, rail_a, share * by), off(foot_b, rail_b, back));
        let aim = post.at + off_a + (off_b - off_a) * share;
        let aside = aim - Point3::from_array(curve.point(u, Approach::Above)?);
        if aside.length() <= self.res {
            return Ok((curve, by));
        }
        let moved = |p: &[f64; 3]| (Point3::from_array(*p) + aside).to_array();
        let curve = NurbsCurve::new(
            curve.knot_vector().clone(),
            curve.points().iter().map(moved).collect(),
            curve.weights().map(<[f64]>::to_vec),
        )?;
        Ok((curve, by))
    }

    /// Where the rail, at `at`, is on the sections `span` and the next, and on those laid in between them at
    /// `shares` of the way.
    fn on_ends(
        &self,
        span: usize,
        at: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OnEnds, LoftError> {
        let mut one = |k: usize, at: Point3| {
            let curve = self
                .curves
                .curve(k)
                .ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let middle = centroid_by(&curve, k, || pay(GAUSS_8.len(), budget, stop))?;
            let foot = nearest(&Curve::Nurbs(Arc::new(curve)), at, budget, stop)?;
            Ok::<_, LoftError>((foot, middle))
        };
        let [(a, m), (b, n)] = [one(span, at[0])?, one(span + 1, at[1])?];
        Ok(OnEnds {
            rail: at,
            most: HALF_ROUND,
            on: Vec::new(),
            feet: [a, b],
            middles: [m, n],
        })
    }

    /// The parameter of the rail on a section laid in at each of `shares` of the way from section `span` to the
    /// next, if it is at `at` on those: as far from the one place to the other as along the way, by length, so
    /// that it lies nowhere else for another seam. Round closed sections it goes the shorter way.
    fn on_way(
        &self,
        span: usize,
        shares: &[f64],
        [from, to]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let (Some(first), Some(last)) = (self.curves.curve(span), self.curves.curve(span + 1))
        else {
            return Err(bad);
        };
        let mut each = || pay(GAUSS_8.len(), budget, stop);
        let both = Both::new([&first, &last], &mut each)?;
        let round = [&first, &last].iter().all(|c| {
            let ends = c.points().first().zip(c.points().last());
            ends.is_some_and(|(p, q)| {
                Point3::from_array(*p).distance(Point3::from_array(*q)) <= self.res
            })
        });
        let mut out = Vec::with_capacity(shares.len());
        for &share in shares {
            let start = both.up_to(from, share, &mut each)?;
            let mut on = both.up_to(to, share, &mut each)? - start;
            if round {
                if on.abs() > 0.5 {
                    on -= 1.0_f64.copysign(on);
                }
                if on.abs() > HALF_ROUND / core::f64::consts::TAU {
                    return Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }));
                }
            }
            out.push(if on.abs() * both.long() <= self.res {
                from
            } else {
                let there = start + share * on;
                let there = if round { there.rem_euclid(1.0) } else { there };
                both.at(there, share, &mut each)?
            });
        }
        Ok(out)
    }

    /// The sections laid in on `found`, the span from section `span` to the next, `given`, each with its
    /// share of the way, if each is [`clear`] of the next by `least`. `corners` says at which of its rows the
    /// rail turns one.
    ///
    /// Where the rail goes along the sections or round them as well, they do not go its way: they are laid in by
    /// the rail's first, that tells their own ([`Along::own_ways`]), and those lay them in again, until the ways
    /// stay.
    #[allow(clippy::too_many_arguments)] // the span, what stands on it and the run's
    fn laid(
        &self,
        span: usize,
        found: &Found<'_>,
        given: [Given; 2],
        corners: &[bool],
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Run, LoftError> {
        let here = &found.span;
        let at = [0, here.stretches.len()].map(|j| here.point(j));
        let [Some(from), Some(to)] = at else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let shares = 1..found.stands.len().saturating_sub(1);
        let shares: Option<Vec<f64>> = shares.map(|i| found.share(i)).collect();
        let shares = shares.ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let mut ends = self.on_ends(span, [from, to], budget, stop)?;
        // Only the station at a known mitre changes. Its plane bisects
        // the two legs of the pipe, not the chords of the rail.
        let normals = given.map(|g| g.normal);
        if let Some(walls) = self.mitre_chords
            && self.curves.count() == 2
            && corners == [false, true, false]
            && let Some(winding) =
                self.winding(span, walls, &here.stretches, normals, &ends, budget, stop)?
        {
            ends.most = f64::INFINITY;
            let ways = normals.map(Some);
            let mut run = if let Some(last) = &winding.last {
                let first = self.curves.curve(span);
                let first = first.ok_or(LoftError::Defect(LoftDefect::Matching))?;
                pay(self.curves.points().len(), budget, stop)?;
                let curves = CompatibleCurves::from_curves(&[first, last.curve.clone()])?;
                let [_, foot] = &mut ends.feet;
                foot.at = last.on;
                ends.on = vec![last.on; shares.len()];
                let along = Along {
                    curves: &curves,
                    ..*self
                };
                along.laid_by(
                    span,
                    found,
                    (given, corners, &ends),
                    &ways,
                    least,
                    budget,
                    stop,
                )?
            } else {
                ends.on = self.on_way(span, &shares, ends.feet.map(|f| f.at), budget, stop)?;
                let to = (given, corners, &ends);
                self.laid_by(span, found, to, &ways, least, budget, stop)?
            };
            if let Run::Rows(rows) = &mut run
                && let Some((_, laid)) = rows.first_mut()
            {
                laid.winding = Some(winding);
            }
            return Ok(run);
        }
        ends.on = self.on_way(span, &shares, ends.feet.map(|f| f.at), budget, stop)?;
        let to = (given, corners, &ends);
        let mut run = self.laid_by(span, found, to, &[], least, budget, stop)?;
        let long: f64 = here.stretches.iter().map(|s| s.long).sum();
        let mut before = vec![None; found.stands.len().saturating_sub(1)];
        for _ in 0..OWN {
            let Run::Rows(rows) = &run else {
                break;
            };
            let ways = self.own_ways(span, found, rows, &ends, budget, stop)?;
            let still = ways.iter().zip(&before).all(|pair| match pair {
                (Some(a), Some(b)) => (*a - *b).length() * long <= self.tol,
                (a, b) => a.is_none() && b.is_none(),
            });
            if still {
                break;
            }
            run = self.laid_by(span, found, to, &ways, least, budget, stop)?;
            before = ways;
        }
        Ok(run)
    }

    /// After finding a corner, check whether the end normals of two equal
    /// circles give the directions of the two legs. Project the rail joint
    /// along each end normal. The two radii must agree when the bend is opened
    /// out, and the rail must have wound by its share of the way on each leg.
    ///
    /// The circles may start anywhere and be written in any way: for a loft of curves the last is taken as
    /// the first brought onto it ([`Paired`]). An outline's points are paired before, by its own rules, and
    /// where they do not stand as far round from the rail on both circles nothing is changed.
    ///
    /// # Errors
    ///
    /// [`LoftRefusal::TurnsWithin`] where the wall that follows the chords would cross itself, or comes too
    /// near to it to be told from one that does, and [`LoftRefusal::TurnUndecided`] where the rail winds by
    /// more than [`HALF_ROUND`] in all.
    #[allow(clippy::too_many_arguments)] // what stands at the corner and the run's
    fn winding(
        &self,
        span: usize,
        walls: Walls,
        stretches: &[Stretch],
        [a, b]: [Vec3; 2],
        ends: &OnEnds,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Winding>, LoftError> {
        let [first, last] = stretches else {
            return Ok(None);
        };
        pay(1, budget, stop)?;
        if !first.plain() || !last.plain() || lean(a, b) <= CORNER {
            return Ok(None);
        }
        let joint = first.ends[1];
        let [x, y] = ends.middles;
        let [left, right] = &ends.feet;
        let (p, q) = (left.point - x, right.point - y);
        let radius = p.length();
        let flat = |d: Vec3, n: Vec3| d - n * d.dot(n);
        let u = flat(joint - x, a);
        let v = flat(joint - y, b);
        let (into, out) = ((joint - x).dot(a), (y - joint).dot(b));
        if radius <= self.tol
            || into <= self.tol
            || out <= self.tol
            || (q.length() - radius).abs() > self.res
            || (u.length() - radius).abs() > self.tol
            || (v.length() - radius).abs() > self.tol
            || (turned(&map(turn(a, b)), u) - v).length() > self.tol
        {
            return Ok(None);
        }
        let before = fmath::atan2(p.cross(u).dot(a), p.dot(u));
        let after = fmath::atan2(v.cross(q).dot(b), v.dot(q));
        // The turn is shared by the advances along the legs. The chord
        // lengths include the turn itself, which matters on unequal legs.
        let share = into / (into + out);
        let whole = before + after;
        if whole.abs() * radius <= self.tol || (before - share * whole).abs() * radius > self.tol {
            return Ok(None);
        }
        // (the rail's foot on the last is there to the last digit, so the curve stays on that circle's radius)
        let by = q.length() / radius;
        let mut circles = Vec::with_capacity(2);
        let mut off = (q.length() - radius).abs();
        for (k, (centre, dir, grown)) in [(x, a, by), (y, b, 1.0)].into_iter().enumerate() {
            pay(self.curves.points().len(), budget, stop)?;
            let curve = self
                .curves
                .curve(k)
                .ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let Some(stray) = off_circle(&curve, centre, dir, radius, self.res, budget, stop)?
            else {
                return Ok(None);
            };
            off += grown * stray;
            circles.push(curve);
        }
        let [one, other] = circles.as_slice() else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        pay(one.points().len(), budget, stop)?;
        let bent = map(turn(a, b));
        let there = turned(&bent, p);
        let round = about(b, fmath::atan2(there.cross(q).dot(b), there.dot(q)));
        let brought = one.points().iter().map(|&c| {
            let out = turned(&round, turned(&bent, Point3::from_array(c) - x));
            (y + out * by).to_array()
        });
        let brought = NurbsCurve::new(
            one.knot_vector().clone(),
            brought.collect(),
            one.weights().map(<[f64]>::to_vec),
        )?;
        let last = match walls {
            Walls::Fitted(_) => Some(Paired {
                curve: brought,
                on: left.at,
                off,
            }),
            Walls::Straight if alike(&brought, other, radius, self.tol) => None,
            Walls::Straight => return Ok(None),
        };
        // Past it the sections alone could as well have gone the other way round, and where the circles start
        // then decided which: some came out at half the pipe's size.
        // The angle is read off the circles as they are written, so just at the limit it has room for what that
        // is off: the resolution, round the pipe.
        if (whole.abs() - HALF_ROUND) * radius > self.res {
            return Err(LoftError::Refused(LoftRefusal::TurnUndecided { span }));
        }
        // Seen along a leg the tube is narrowest halfway, `cos(w / 2)` of its radius for a rail that winds by
        // `w` there, and about that waist it goes on by `L - r tan(bend / 2) / cos(w / 2)` where it goes on
        // least, for a leg `L` long along its axis. From nought down the wall crosses itself there, and with
        // less than its `room` the wall made may, which is off that one.
        if let Some(n) = (a + b).normalized().map(UnitVec3::as_vec) {
            let slope = |d: Vec3| flat(n, d).length() / n.dot(d);
            let leg = |height: f64, foot: Vec3, d: Vec3| height + foot.dot(n) / n.dot(d);
            for (long, d, w) in [(leg(into, u, a), a, before), (leg(out, -v, b), b, after)] {
                if long * fmath::cos(0.5 * w) - radius * slope(d) <= walls.room(radius) {
                    return Err(LoftError::Refused(LoftRefusal::TurnsWithin { span }));
                }
            }
        }
        Ok(Some(Winding {
            legs: [before.abs(), after.abs()],
            last,
        }))
    }

    /// The way the sections `rows` laid in on `found` go themselves on each of its straight stretches, where the
    /// rail goes another: from the one end to the other it is at another place of theirs, or they are turned
    /// about it, and what it goes along them or round them on the way is not theirs. `None` where the two ways
    /// are one within the tolerance, and on a bend.
    ///
    /// A mitre in the plane between the rail's ways would be aslant of a bar that a rail climbs the side of or
    /// of a pipe it goes round, and the section there too long by a part in `cos` of the climb and out of round.
    fn own_ways(
        &self,
        span: usize,
        found: &Found<'_>,
        rows: &[(f64, Laid)],
        ends: &OnEnds,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Option<Vec3>>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let (Some(first), Some(last)) = (self.curves.curve(span), self.curves.curve(span + 1))
        else {
            return Err(bad);
        };
        // Each section's curve, where the rail is on it, the way from there to its middle and how far the first
        // is turned to it.
        let place = |c: &NurbsCurve<3>, u: f64| -> Result<Point3, LoftError> {
            Ok(Point3::from_array(c.point(u, Approach::Above)?))
        };
        let [a, b] = &ends.feet;
        let whole = rows.last().map_or(0.0, |(_, l)| l.by);
        let [out_a, out_b] = [0, 1].map(|k| {
            let (m, f) = (ends.middles.get(k), ends.feet.get(k));
            m.zip(f).map_or(Vec3::ZERO, |(m, f)| *m - f.point)
        });
        let mut all = vec![(&first, a.at, out_a, 0.0)];
        for (share, l) in rows {
            let middle = centroid_by(&l.curve, span, || pay(GAUSS_8.len(), budget, stop))?;
            let out = middle - place(&l.curve, l.on)?;
            all.push((&l.curve, l.on, out, share * l.by));
        }
        all.push((&last, b.at, out_b, whole));
        let mut out = Vec::with_capacity(all.len());
        for (w, on) in found.stands.windows(2).zip(all.windows(2)) {
            let (&[s, e], &[(ca, ua, a, from), (cb, ub, b, to)]) = (w, on) else {
                continue;
            };
            let straight = matches!(found.span.between(s, e), [one] if one.plain());
            let leg = [s.last, e.first].map(|j| found.span.point(j));
            let [Some(start), Some(end)] = leg else {
                return Err(bad);
            };
            let Some(way) = (end - start).normalized().map(UnitVec3::as_vec) else {
                out.push(None);
                continue;
            };
            if !straight {
                out.push(None);
                continue;
            }
            pay(4, budget, stop)?;
            let along = place(ca, ub)? - place(ca, ua)? + (place(cb, ub)? - place(cb, ua)?);
            // How far the middle is turned about the rail, seen along its way: that is first the rail's.
            let round = |way: Vec3| {
                let seen = |v: Vec3| v - way * v.dot(way);
                let (a, b, by) = (seen(a), seen(b), to - from);
                let there = turned(&about(way, by), a) - a;
                there + (b - turned(&about(way, -by), b))
            };
            let first = (round(way) - along) * 0.5;
            let own = (end - start + first).normalized().map(UnitVec3::as_vec);
            let aside = (round(own.unwrap_or(way)) - along) * 0.5;
            let own = (end - start + aside).normalized().map(UnitVec3::as_vec);
            out.push(own.filter(|_| aside.length() > self.tol));
        }
        Ok(out)
    }

    /// [`Along::laid`] where the sections go `ways` of their own on the stretches that have one, and the
    /// rail's on the others.
    #[allow(clippy::too_many_arguments)] // the span, what stands on it and the run's
    fn laid_by(
        &self,
        span: usize,
        found: &Found<'_>,
        (given, corners, ends): ([Given; 2], &[bool], &OnEnds),
        ways: &[Option<Vec3>],
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Run, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let folds = LoftError::Refused(LoftRefusal::TurnsWithin { span });
        let Found {
            span: here, stands, ..
        } = found;
        let (Some(first), Some(last)) = (self.curves.curve(span), self.curves.curve(span + 1))
        else {
            return Err(bad);
        };
        // The section's own ways into stand `i` and on from it.
        let own = |i: usize| {
            let beside = [i.checked_sub(1), Some(i)];
            beside.map(|k| k.and_then(|k| ways.get(k).copied().flatten()))
        };
        let mut posts = Vec::with_capacity(stands.len());
        let mut params = Vec::with_capacity(stands.len());
        for (i, (stand, &corner)) in stands.iter().zip(corners).enumerate() {
            let end = [0, stands.len() - 1].iter().position(|&e| e == i);
            let (t, post) = if let Some((e, g)) = end.and_then(|e| Some((e, given.get(e)?))) {
                let sides = g.way(1 - e);
                (
                    self.met.get(span + e).copied().ok_or(bad)?,
                    Post {
                        at: here.point(if e == 0 { 0 } else { stand.last }).ok_or(bad)?,
                        normal: g.normal,
                        sides: sides.with(own(i), true),
                    },
                )
            } else {
                let rail = here.stood(stands, i, corner).ok_or(bad)?;
                let sides = rail.with(own(i), corner);
                let placed = here.place(*stand, [&rail, &sides], budget, stop)?;
                let (t, at, normal) = placed.ok_or(folds)?;
                (t, Post { at, normal, sides })
            };
            params.push(t);
            posts.push(post);
        }
        let mut turns = Vec::with_capacity(posts.len());
        for (w, p) in stands.windows(2).zip(posts.windows(2)) {
            let ([a, b], [from, to]) = (w, p) else {
                continue;
            };
            let ways = here.between(*a, *b).iter().flat_map(|s| s.ways.iter());
            turns.push(along(
                core::iter::once(from.sides.on)
                    .chain(ways.copied())
                    .chain(core::iter::once(to.sides.into)),
            ));
        }
        // The first section carried on to each, and the last carried back.
        let points = |c: &NurbsCurve<3>, k: usize| -> Vec<Point3> {
            let own = c.points().iter().map(|&p| Point3::from_array(p));
            let more = [
                ends.feet.get(k).map(|f| f.point),
                ends.rail.get(k).copied(),
                ends.middles.get(k).copied(),
            ];
            own.chain(more.into_iter().flatten()).collect()
        };
        let width = first.points().len();
        pay(
            width.saturating_mul(posts.len()).saturating_mul(2),
            budget,
            stop,
        )?;
        let mut on = vec![points(&first, 0)];
        for (p, by) in posts.windows(2).zip(&turns) {
            let ([a, b], Some(row)) = (p, on.last()) else {
                return Err(bad);
            };
            on.push(carried(row, a, b, by, b.sides.into).ok_or(folds)?);
        }
        let mut back = vec![points(&last, 1)];
        for (p, by) in posts.windows(2).zip(&turns).rev() {
            let ([a, b], Some(row)) = (p, back.last()) else {
                return Err(bad);
            };
            back.push(carried(row, b, a, &undone(by), a.sides.on).ok_or(folds)?);
        }
        back.reverse();
        let mut out: Vec<(f64, Laid)> = Vec::with_capacity(posts.len());
        for i in 1..posts.len().saturating_sub(1) {
            let (Some(a), Some(b), Some(&t), Some(post), Some(&on), Some(share)) = (
                on.get(i),
                back.get(i),
                params.get(i),
                posts.get(i),
                ends.on.get(i - 1),
                found.share(i),
            ) else {
                return Err(bad);
            };
            let (curve, by) =
                self.laid_at(span, post, [&first, &last], [a, b], on, share, ends.most)?;
            let (at, normal) = (post.at, post.normal);
            out.push((
                share,
                Laid {
                    winding: None,
                    t,
                    at,
                    normal,
                    curve,
                    on,
                    by,
                },
            ));
        }
        let mut curves = vec![&first];
        curves.extend(out.iter().map(|(_, l)| &l.curve));
        curves.push(&last);
        for (at, (p, c)) in posts.windows(2).zip(curves.windows(2)).enumerate() {
            let ([a, b], &[ca, cb]) = (p, c) else {
                continue;
            };
            if !clear([a, b], [ca, cb], least, self.res, budget, stop)? {
                return Ok(Run::Folds(at));
            }
        }
        Ok(Run::Rows(out))
    }
}

/// Whether two curves on one knot vector, of a size of about `radius`, are at one place at each parameter
/// within about `tol`: their poles are, and their weights are in one proportion.
fn alike(a: &NurbsCurve<3>, b: &NurbsCurve<3>, radius: f64, tol: f64) -> bool {
    let weight = |c: &NurbsCurve<3>, i: usize| c.weights().and_then(|w| w.get(i)).copied();
    let parts = |i: usize| weight(b, i).unwrap_or(1.0) / weight(a, i).unwrap_or(1.0);
    let first = parts(0);
    let (p, q) = (a.points(), b.points());
    p.len() == q.len()
        && p.iter().zip(q).enumerate().all(|(i, (&p, &q))| {
            let apart = Point3::from_array(p).distance(Point3::from_array(q));
            apart + radius * (parts(i) / first - 1.0).abs() <= tol
        })
}

/// How far `curve` is at most from the circle of `radius` about `centre` across `dir`, to rounding, if that
/// is within about `res`, whatever its degree and its weights. With `p` its poles from the centre times their weights `w`, `|p|^2` and `w^2`
/// are polynomials: where each Bernstein coefficient of `|p|^2 - radius^2 w^2` is within `2 radius res` of
/// nought, times that of `w^2`, so is the whole of it. The weights are positive, so the poles hold the curve
/// to its plane.
fn off_circle(
    curve: &NurbsCurve<3>,
    centre: Point3,
    dir: Vec3,
    radius: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, LoftError> {
    let Some(spans) = bezier_spans_paid(curve, &mut |k| pay(k, budget, stop))? else {
        return Ok(None);
    };
    let n = curve.degree();
    let within = 2.0 * radius * res;
    let (mut out, mut aside) = (0.0_f64, 0.0_f64);
    for span in spans {
        pay(span.len().saturating_mul(span.len()), budget, stop)?;
        let mut poles = Vec::with_capacity(span.len());
        for (k, (x, w)) in span.into_iter().enumerate() {
            let p = Vec3::from_array(x) - centre.to_vec() * w;
            let Some(times) = binomial(n, k).filter(|_| w > 0.0 && p.dot(dir).abs() <= res * w)
            else {
                return Ok(None);
            };
            aside = aside.max(p.dot(dir).abs() / w);
            poles.push((p * times, w * times));
        }
        // The coefficients times one binomial each, the same on both sides.
        let mut sums = vec![(0.0, 0.0); 2 * n + 1];
        for (i, &(p, v)) in poles.iter().enumerate() {
            for (sum, &(q, w)) in sums.iter_mut().skip(i).zip(&poles) {
                sum.0 += p.dot(q) - radius * radius * (v * w);
                sum.1 += v * w;
            }
        }
        if !sums.iter().all(|(off, by)| off.abs() <= within * by) {
            return Ok(None);
        }
        out = sums.iter().fold(out, |m, (off, by)| m.max(off.abs() / by));
    }
    // (`||p| - r|` is `||p|^2 - r^2|` over `|p| + r`, and that is not under `r`)
    Ok(Some(out / radius + aside))
}

/// The curve `share` of the way from the first of `rows` to the second, each a curve's knots and weights at
/// other points, as a ruled skin between them has it.
fn blended(
    [(a, on), (b, back)]: [(&NurbsCurve<3>, &[Point3]); 2],
    share: f64,
) -> Result<NurbsCurve<3>, LoftError> {
    let weight = |c: &NurbsCurve<3>, i: usize| c.weights().and_then(|w| w.get(i)).copied();
    let rational = a.is_rational() || b.is_rational();
    let mut points = Vec::with_capacity(on.len());
    let mut weights = Vec::with_capacity(on.len());
    for (i, (&p, &q)) in on.iter().zip(back).enumerate() {
        let (u, v) = (
            (1.0 - share) * weight(a, i).unwrap_or(1.0),
            share * weight(b, i).unwrap_or(1.0),
        );
        let w = u + v;
        // (from `p` on, so that two rows that agree give their own point)
        points.push((p + (q - p) * (v / w)).to_array());
        weights.push(w);
    }
    Ok(NurbsCurve::new(
        a.knot_vector().clone(),
        points,
        rational.then_some(weights),
    )?)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use core::f64::consts::PI;

    use scx_nurbs::{KnotVector, MAX_DEGREE};

    use super::*;

    const TOL: f64 = 4e-3;

    fn line(points: &[[f64; 3]]) -> NurbsCurve<3> {
        let n = points.len() - 1;
        let mut knots = vec![0.0; 2];
        knots.extend((1..n).map(|i| i as f64 / n as f64));
        knots.extend([1.0; 2]);
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
    }

    /// The outline of a bar 10 by 10 about `(x, y, 0)`, square to the way `a` to the left of the y axis, and
    /// that way.
    fn bar([x, y]: [f64; 2], a: f64) -> (NurbsCurve<3>, Vec3) {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let ring = [
            [-5.0, -5.0],
            [5.0, -5.0],
            [5.0, 5.0],
            [-5.0, 5.0],
            [-5.0, -5.0],
        ];
        let points = ring.map(|[u, z]| [x + u * c, y + u * s, z]);
        (line(&points), Vec3::new(-s, c, 0.0))
    }

    /// A quarter circle with its true weights, at degree 2 and raised to 4, and split into uneven parts, is
    /// one. With the end weights far apart its middle alone is within `res` of the circle, and a quarter of
    /// the way it is 0.3 inside or beside it. Nor is it one off its plane, with a weight below nought, or
    /// with a budget for less than all of it.
    #[test]
    fn a_circle_is_one_all_along_whatever_its_weights() {
        let on = |c: &NurbsCurve<3>, budget: &mut Budget, stop: &Stop| {
            let off = off_circle(c, Point3::ORIGIN, Vec3::Z, 5.0, 1e-5, budget, stop);
            off.map(|off| off.is_some())
        };
        let is = |c: &NurbsCurve<3>| on(c, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let arc = |w: [f64; 3], up: f64| {
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[5.0, 0.0, 0.0], [5.0, 5.0, up], [0.0, 5.0, 0.0]],
                Some(w.to_vec()),
            )
            .unwrap()
        };
        let half = 0.5_f64.sqrt();
        let circle = arc([1.0, half, 1.0], 0.0);
        assert!(is(&circle));
        assert!(is(&circle.elevate(2).unwrap()));
        assert!(is(&arc([10.0, half, 0.1], 0.0)), "gone along unevenly");
        assert!(!is(&arc([1e3, 1.0, 1e-3], 0.0)), "only its middle");
        assert!(!is(&arc([1.0, half, 1.0], 1e-3)), "off its plane");
        assert!(!is(&line(&[[5.0, 0.0, 0.0], [0.0, 5.0, 0.0]])), "a chord");
        let halted = |r: Result<bool, LoftError>| {
            matches!(r, Err(LoftError::Exhausted(_) | LoftError::Stopped(_)))
        };
        assert!(halted(on(&circle, &mut Budget::new(3), &Stop::new())));
        let stop = Stop::new();
        stop.set();
        assert!(halted(on(&circle, &mut Budget::unlimited(), &stop)));
    }

    /// Two circles on the same knots, of which only the first is gone round evenly at each quarter: half their
    /// lengths up to a parameter is the angle there, wherever they begin, and the parameter there is the one asked
    /// for. A parameter past the last knot is the last.
    #[test]
    fn a_part_of_the_length_is_a_part_of_the_angle() {
        let w = 0.5_f64.sqrt();
        let knots = [0.0, 0.0, 0.0, 0.1, 0.1, 0.5, 0.5, 0.6, 0.6, 1.0, 1.0, 1.0];
        let circle = |r: f64, seam: f64| {
            let points = (0..9).map(|i| {
                let a = seam + f64::from(i) * PI / 4.0;
                let r = if i % 2 == 1 { r / w } else { r };
                [r * fmath::cos(a), r * fmath::sin(a), 0.0]
            });
            let weights = (0..9).map(|i| if i % 2 == 1 { w } else { 1.0 });
            NurbsCurve::new(
                KnotVector::new(2, knots.to_vec()).unwrap(),
                points.collect(),
                Some(weights.collect()),
            )
            .unwrap()
        };
        let mut read = 0;
        let mut each = || {
            read += 1;
            Ok(())
        };
        for seam in [0.0, 1.0, 4.0] {
            let (one, other) = (circle(5.0, seam), circle(2.0, 0.0));
            let both = Both::new([&one, &other], &mut each).unwrap();
            assert!((both.long() - 10.0 * PI).abs() < 1e-6, "{}", both.long());
            for share in [0.0, 0.3, 1.0] {
                for i in 0..=40 {
                    let part = f64::from(i) / 40.0;
                    let u = both.at(part, share, &mut each).unwrap();
                    let [x, y, _] = other.point(u, Approach::Below).unwrap();
                    let angle = fmath::atan2(y, x).rem_euclid(2.0 * PI) / (2.0 * PI);
                    let off = (angle - part + 0.5).rem_euclid(1.0) - 0.5;
                    assert!(off.abs() < 1e-7, "{seam} {share} {part}: {angle}");
                    let back = both.up_to(u, share, &mut each).unwrap();
                    assert!((back - part).abs() < 1e-12, "{part}: {back}");
                }
            }
            assert!((both.at(1.1, 0.5, &mut each).unwrap() - 1.0).abs() < 1e-12);
            assert!((both.up_to(1.0, 0.5, &mut each).unwrap() - 1.0).abs() < 1e-12);
        }
        assert!(read > 0);
        let stopped = || Err(LoftError::Defect(LoftDefect::Matching));
        let one = circle(5.0, 0.0);
        assert!(Both::new([&one, &one], &mut { stopped }).is_err());
    }

    /// A rail up the middle of the bar's top and the bar at the points `on` of it, each with its way.
    struct Case {
        rail: NurbsCurve<3>,
        met: Vec<f64>,
        planes: Vec<Option<Vec3>>,
        curves: CompatibleCurves<3>,
        chords: Option<Walls>,
    }

    impl Case {
        fn new(points: &[[f64; 2]], on: &[(usize, f64)]) -> Self {
            let rail = line(&points.iter().map(|&[x, y]| [x, y, 5.0]).collect::<Vec<_>>());
            let last = (points.len() - 1) as f64;
            let (curves, ways): (Vec<_>, Vec<_>) =
                on.iter().map(|&(k, a)| bar(points[k], a)).unzip();
            Self {
                rail,
                met: on.iter().map(|&(k, _)| k as f64 / last).collect(),
                planes: ways.into_iter().map(Some).collect(),
                curves: CompatibleCurves::from_curves(&curves).unwrap(),
                chords: None,
            }
        }

        /// A pipe of radius 5 with legs of 10 that turns left by 60 degrees, and a rail from -67 degrees to
        /// over it at the mitre and 67 on. Its second circle starts at `seam`, runs back if `back`, and is
        /// gone along unevenly for a `k` other than 1.
        fn pipe(seam: f64, k: f64, back: bool) -> Self {
            let (s, c) = fmath::sin_cos(PI / 3.0);
            let w = 0.5_f64.sqrt();
            let knots = [
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ];
            let circle = |[x, y]: [f64; 2], [s, c]: [f64; 2], seam: f64, k: f64, back: bool| {
                let way = if back { -0.25 * PI } else { 0.25 * PI };
                let points = (0..9).map(|i| {
                    let a = seam + f64::from(i) * way;
                    let r = if i % 2 == 1 { 5.0 / w } else { 5.0 };
                    let out = r * fmath::cos(a);
                    [x + out * c, y + out * s, r * fmath::sin(a)]
                });
                let uneven = [1.0, k, k * k, k, 1.0, k, k * k, k, 1.0];
                let weights = uneven.iter().enumerate();
                let weights = weights.map(|(i, u)| if i % 2 == 1 { w * u } else { *u });
                let knots = KnotVector::new(2, knots.to_vec()).unwrap();
                NurbsCurve::new(knots, points.collect(), Some(weights.collect())).unwrap()
            };
            let end = [-10.0 * s, 10.0 + 10.0 * c];
            let (up, out) = fmath::sin_cos(67.0 * PI / 180.0);
            let (out, up) = (5.0 * out, 5.0 * up);
            let rail = line(&[
                [out, 0.0, -up],
                [5.0, 10.0 + 5.0 * fmath::tan(PI / 6.0), 0.0],
                [end[0] + out * c, end[1] + out * s, up],
            ]);
            let first = circle([0.0, 0.0], [0.0, 1.0], 0.0, 1.0, false);
            Self {
                rail,
                met: vec![0.0, 1.0],
                planes: vec![Some(Vec3::Y), Some(Vec3::new(-s, c, 0.0))],
                curves: CompatibleCurves::from_curves(&[first, circle(end, [s, c], seam, k, back)])
                    .unwrap(),
                chords: Some(Walls::Fitted(TOL)),
            }
        }

        fn rows(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Rows>, LoftError> {
            let (rail, met, planes, curves) = (&self.rail, &self.met, &self.planes, &self.curves);
            let (tol, res) = (TOL, 1e-5);
            Along {
                mitre_chords: self.chords,
                rail,
                met,
                planes,
                curves,
                tol,
                res,
                up: None,
            }
            .rows(budget, stop)
        }

        fn found(&self) -> Option<Rows> {
            self.rows(&mut Budget::unlimited(), &Stop::new()).unwrap()
        }
    }

    /// 30 on, `a` to the left at each of so many joints 8 apart, and 30 on.
    fn turning(a: f64, joints: u32) -> Vec<[f64; 2]> {
        let mut points = vec![[0.0, -30.0], [0.0, 0.0]];
        for k in 1..=joints {
            let [x, y] = points[points.len() - 1];
            let long = if k == joints { 30.0 } else { 8.0 };
            let way = a * f64::from(k);
            points.push([x - long * fmath::sin(way), y + long * fmath::cos(way)]);
        }
        points
    }

    // A section at each joint, in its mitre plane, and every span between two of them a leg.
    #[test]
    fn a_section_is_laid_in_across_each_corner() {
        for joints in [1, 2, 3] {
            let a = PI / 6.0;
            let points = turning(a, joints);
            let last = points.len() - 1;
            let case = Case::new(&points, &[(0, 0.0), (last, a * f64::from(joints))]);
            let rows = case.found().unwrap();
            assert_eq!(rows.laid().len(), joints as usize);
            for (i, (row, laid)) in (0_u32..).zip(rows.laid()) {
                assert_eq!(*row, i as usize + 1);
                assert!(
                    (laid.t - f64::from(i + 1) / last as f64).abs() < 1e-12,
                    "{}",
                    laid.t
                );
                let way = a * (f64::from(i) + 0.5);
                let mitre = Vec3::new(-fmath::sin(way), fmath::cos(way), 0.0);
                assert!((laid.normal - mitre).length() < 1e-12, "{:?}", laid.normal);
                assert!(rows.corner(*row).is_some() && rows.section(*row).is_none());
                // (the bar is as wide as its mitre)
                let far = laid.curve.points().iter().map(|&p| Point3::from_array(p));
                let on = far
                    .map(|p| (p - laid.at).dot(laid.normal).abs())
                    .fold(0.0, f64::max);
                assert!(on < 1e-9, "{on}");
            }
            assert_eq!(rows.legs(), vec![true; joints as usize + 1]);
            assert_eq!(
                (rows.section(0), rows.section(joints as usize + 1)),
                (Some(0), Some(1))
            );
            assert_eq!(
                rows.curves(&case.curves).unwrap().count(),
                joints as usize + 2
            );
        }
    }

    // Level sections, a straight rail, a bend in chords the tolerance hides, and a mitre where the user put it:
    // nothing to lay in.
    #[test]
    fn nothing_is_laid_in_where_the_loft_goes_with_the_rail() {
        let corner = turning(PI / 6.0, 1);
        assert!(Case::new(&corner, &[(0, 0.0), (2, 0.0)]).found().is_none());
        assert!(
            Case::new(&[[0.0, -30.0], [0.0, 30.0]], &[(0, 0.0), (1, 0.0)])
                .found()
                .is_none()
        );
        let given = Case::new(&corner, &[(0, 0.0), (1, PI / 12.0), (2, PI / 6.0)]);
        assert!(given.found().is_none());
        let round: Vec<[f64; 2]> = (0..=60)
            .map(|i| PI / 180.0 * f64::from(i))
            .map(|a| [40.0 * fmath::cos(a) - 40.0, 40.0 * fmath::sin(a)])
            .collect();
        assert!(
            Case::new(&round, &[(0, 0.0), (60, PI / 3.0)])
                .found()
                .is_none()
        );
    }

    // Every step is paid for before it is done: with any less than all of it, or stopped, it says so, and with
    // it, the same comes out.
    #[test]
    fn laying_in_is_charged_and_polled() {
        for (points, turn) in [
            (turning(PI / 6.0, 3), 0.5 * PI),
            (turning(PI / 180.0, 12), PI / 15.0),
        ] {
            let case = Case::new(&points, &[(0, 0.0), (points.len() - 1, turn)]);
            let mut budget = Budget::new(1 << 30);
            let laid = case
                .rows(&mut budget, &Stop::new())
                .unwrap()
                .unwrap()
                .laid()
                .len();
            let used = budget.used();
            for part in [0, 1, used / 3, used / 2, used - 1] {
                let short = case.rows(&mut Budget::new(part), &Stop::new()).map(|_| ());
                assert!(
                    matches!(short, Err(LoftError::Exhausted(_))),
                    "{part}: {short:?}"
                );
            }
            let whole = case
                .rows(&mut Budget::new(used), &Stop::new())
                .unwrap()
                .unwrap();
            assert_eq!(whole.laid().len(), laid);
            let stop = Stop::new();
            stop.set();
            let stopped = case.rows(&mut Budget::unlimited(), &stop).map(|_| ());
            assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
        }
    }

    /// The section at the mitre of a pipe is where the second circle's start, way round and weights put it
    /// with the first's: at each parameter as far round from the rail as on the first circle, so 5 from the
    /// leg's axis seen along it.
    #[test]
    fn a_mitre_does_not_depend_on_how_its_circles_are_written() {
        let mitre = |case: &Case| {
            let rows = case.found().unwrap();
            let [(1, laid)] = rows.laid() else {
                panic!("{:?}", rows.laid().len())
            };
            assert!(rows.paired().is_some_and(|p| p.off < 1e-12 && p.on < 1.0));
            laid.curve.clone()
        };
        let as_first = mitre(&Case::pipe(67.0 * PI / 90.0, 1.0, false));
        for (seam, k, back) in [
            (0.0, 1.0, false),
            (0.6131, 1.0, false),
            (1.3, 1.0, false),
            (PI, 1.0, false),
            (5.0, 1.0, false),
            (0.0, 1.5, false),
            (1.3, 0.6, false),
            (0.6131, 1.0, true),
        ] {
            let laid = mitre(&Case::pipe(seam, k, back));
            for i in 0..=64 {
                let u = f64::from(i) / 64.0;
                let at =
                    |c: &NurbsCurve<3>| Point3::from_array(c.point(u, Approach::Above).unwrap());
                let (p, q) = (at(&laid), at(&as_first));
                assert!(
                    p.distance(q) < 1e-9,
                    "{seam}, {k}, {back} at {u}: {p:?} {q:?}"
                );
                assert!(
                    (fmath::hypot(p.x, p.z) - 5.0).abs() < 1e-9,
                    "{seam} at {u}: {p:?}"
                );
            }
        }
    }

    /// Bringing the one circle onto the other is paid for too: any less than all of it is named as that.
    #[test]
    fn pairing_two_circles_is_charged_and_polled() {
        let case = Case::pipe(1.3, 1.5, false);
        let mut budget = Budget::new(1 << 30);
        assert!(case.rows(&mut budget, &Stop::new()).unwrap().is_some());
        let used = budget.used();
        for part in (0..used).step_by(7).chain([used - 1]) {
            let short = case.rows(&mut Budget::new(part), &Stop::new()).map(|_| ());
            assert!(
                matches!(short, Err(LoftError::Exhausted(_))),
                "{part}: {short:?}"
            );
        }
        assert!(case.rows(&mut Budget::new(used), &Stop::new()).is_ok());
        let stop = Stop::new();
        stop.set();
        let stopped = case.rows(&mut Budget::unlimited(), &stop).map(|_| ());
        assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
    }

    // A refusal names the sections given: row 2 of a loft with a section laid in between its two is the
    // second of them, and a station between rows 1 and 2 is in the first span, past the share laid in.
    #[test]
    fn a_refusal_names_the_sections_given() {
        let case = Case::new(&turning(PI / 6.0, 1), &[(0, 0.0), (2, PI / 6.0)]);
        let rows = case.found().unwrap();
        let fault = crate::sweep::rail::RailFault::TooNear;
        let named = |at: WireAt| {
            let e = LoftRefusal::RailCrossing { rail: 0, at, fault };
            match rows.named(LoftError::Refused(e)) {
                LoftError::Refused(LoftRefusal::RailCrossing { at, .. }) => at,
                e => panic!("{e:?}"),
            }
        };
        assert_eq!(named(WireAt::Section(2)), WireAt::Section(1));
        for (at, least, most) in [
            (WireAt::Section(1), 0.4, 0.6),
            (WireAt::Station { span: 1, f: 0.5 }, 0.7, 0.8),
        ] {
            let got = named(at);
            let WireAt::Station { span: 0, f } = got else {
                panic!("{got:?}");
            };
            assert!(least < f && f < most, "{f}");
        }
        let folds = rows.named(LoftError::Refused(LoftRefusal::Turning { span: 1 }));
        assert_eq!(folds, LoftError::Refused(LoftRefusal::Turning { span: 0 }));
        let thin = |span| LoftError::Refused(LoftRefusal::WidthLost { span, wires: 9 });
        assert_eq!(rows.named(thin(1)), thin(0));
        // (the row laid in is named by the section before it)
        for (section, given) in [(0, 0), (1, 0), (2, 1)] {
            let off = |section| LoftError::Refused(LoftRefusal::OffSection { rail: 0, section });
            assert_eq!(rows.named(off(section)), off(given), "{section}");
        }
    }

    #[test]
    fn points_go_along_only_with_the_way() {
        let (a, _) = bar([0.0, 0.0], 0.0);
        let way = Vec3::Y;
        let (b, _) = bar([0.0, 7.0], 0.0);
        assert_eq!(goes_along(&a, &b, way), Some([7.0, 7.0]));
        assert_eq!(goes_along(&b, &a, way), Some([-7.0, -7.0]));
        // (aslant by 45 degrees and as wide as the mitre: 2 on one side, 12 on the other)
        let ring = |u: f64, z: f64| [u, 7.0 + u, z];
        let mitre = [
            ring(-5.0, -5.0),
            ring(5.0, -5.0),
            ring(5.0, 5.0),
            ring(-5.0, 5.0),
            ring(-5.0, -5.0),
        ];
        assert_eq!(goes_along(&a, &line(&mitre), way), Some([2.0, 12.0]));
        let (aside, _) = bar([0.1, 7.0], 0.0);
        assert_eq!(goes_along(&a, &aside, way), None);
    }

    /// Two sections of other weights, as a section laid in and one given may be: the one behind is on by 1 at
    /// its ends and by 0.5 at its middle control point, but its own middle is 0.75 behind that of the other.
    #[test]
    fn sections_of_other_weights_are_told_apart_by_their_points() {
        let arch = |z: [f64; 3], w: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.0, z[0]], [1.0, 0.0, z[1]], [2.0, 0.0, z[2]]];
            NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap()
        };
        let post = |z: f64| Post {
            at: Point3::new(0.0, 0.0, z),
            normal: Vec3::Z,
            sides: Sides {
                into: Vec3::Z,
                on: Vec3::Z,
            },
        };
        let told = |a: &NurbsCurve<3>, b: &NurbsCurve<3>| {
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            clear([&post(0.0), &post(1.0)], [a, b], 0.0, 1e-7, budget, &stop).unwrap()
        };
        let a = arch([0.0, 5.0, 0.0], 1.0);
        assert!(!told(&a, &arch([1.0, 5.5, 1.0], 0.2)));
        assert!(told(&a, &arch([1.0, 5.5, 1.0], 1.0)));
        // with that control point at 14 its middle is on by 0.67; and a short budget ends the reading
        let b = arch([1.0, 14.0, 1.0], 0.2);
        assert!(told(&a, &b));
        let stop = Stop::new();
        let spent = on_by([&a, &b], Vec3::Z, 0.0, &mut Budget::new(3), &stop);
        assert!(matches!(spent, Err(LoftError::Exhausted(_))), "{spent:?}");
        // weights as small or as large as their products are no double
        for [s, t] in [[1e-200, 2e-200], [1e200, 2e200], [1e-200, 1e200]] {
            let scaled = |c: &NurbsCurve<3>, by: f64| {
                let weights = c.weights().map(|w| w.iter().map(|w| w * by).collect());
                NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), weights).unwrap()
            };
            let a = scaled(&a, s);
            assert!(!told(&a, &scaled(&arch([1.0, 5.5, 1.0], 0.2), t)));
            assert!(told(&a, &scaled(&b, t)));
        }
    }

    /// `t (1 - t)` by its two factors, of any degree a curve may have.
    #[test]
    fn products_are_told_to_the_highest_degree() {
        for n in 1..=MAX_DEGREE {
            let of = |i: usize| i as f64 / n as f64;
            let up: Vec<f64> = (0..=n).map(of).collect();
            let down: Vec<f64> = up.iter().rev().copied().collect();
            let both = product(&up, &down).unwrap();
            assert_eq!(both.len(), 2 * n + 1);
            for (k, got) in both.iter().enumerate() {
                let right = (k * (2 * n - k)) as f64 / (2 * n * (2 * n - 1)) as f64;
                assert!((got - right).abs() < 1e-13, "{n}, {k}: {got} for {right}");
            }
        }
    }

    /// Two sections of a high degree, of other weights, the one behind 1 on.
    #[test]
    fn sections_of_a_high_degree_are_told_apart() {
        for n in 28..=MAX_DEGREE {
            let row = |z: f64, w: f64| {
                let mut knots = vec![0.0; n + 1];
                knots.resize(2 * n + 2, 1.0);
                let points = (0..=n).map(|i| [i as f64, 0.0, z]).collect();
                let weights = (0..=n).map(|i| if i % 2 == 0 { 1.0 } else { w });
                let knots = KnotVector::new(n, knots).unwrap();
                NurbsCurve::new(knots, points, Some(weights.collect())).unwrap()
            };
            let (a, b) = (row(0.0, 1.0), row(1.0, 0.5));
            for (least, right) in [(0.999, true), (1.001, false)] {
                let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
                let told = on_by([&a, &b], Vec3::Z, least, budget, &stop).unwrap();
                assert_eq!(told, right, "{n}, {least}");
            }
        }
    }

    /// Control points stand out past their curve: a bow whose middle one goes 2 back is still on by 1 at
    /// its middle, where the curve is.
    #[test]
    fn a_section_is_told_by_its_curve_not_its_control_points() {
        let bow = |z: [f64; 3]| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.0, z[0]], [1.0, 0.0, z[1]], [2.0, 0.0, z[2]]];
            NurbsCurve::new(knots, points, None).unwrap()
        };
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (flat, on) = (bow([0.0; 3]), bow([4.0, -2.0, 4.0]));
        assert_eq!(goes_along(&flat, &on, Vec3::Z), Some([-2.0, 4.0]));
        let [least, most] = goes_by(&flat, &on, Vec3::Z, budget, &stop)
            .unwrap()
            .unwrap();
        assert!(
            least <= 1.0 && least > 0.99 && most == 4.0,
            "{least} {most}"
        );
        assert!(on_by([&flat, &on], Vec3::Z, 0.99, budget, &stop).unwrap());
        assert!(!on_by([&flat, &on], Vec3::Z, 1.01, budget, &stop).unwrap());
    }
}
