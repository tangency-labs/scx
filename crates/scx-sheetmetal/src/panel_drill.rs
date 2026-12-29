// Written for solidcorex. Apache-2.0.
//! What a drill along a flat panel meets, and how far it has to go to come out whole
//! ([`drill_path`]): a hole drilled inside the thickness of a sheet, along it.
//!
//! In the panel's plane the drill is a band about its axis, as wide as the drill. The band's
//! material changes only where the panel's outline runs through it, so the lengths along the drill
//! at which the outline stands within the band, its rims, part it into stretches that are all
//! material or all open. At a rim square to the drill the whole width comes out at once. At a
//! slanted or a round one a side of the drill is still in the material after its axis has left it,
//! and a tool that ends with the axis leaves a sliver standing.
//!
//! A straight piece of the outline is cut to the band in closed form. Any other piece is halved,
//! each part enclosed with its direction ([`Segment::enclose_over`]), until it is out of the band,
//! or in it and running one way along the drill, or as short along the drill as the tolerance with a
//! point of it in the band: so no part of an outline is missed between samples, and none that
//! only its enclosure brings near is taken for a rim.

use core::fmt;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_planar::{Place, PlanarError, Region, Segment};

/// A drill along a panel, in the panel's plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PanelDrill {
    /// The point of its axis lengths along it are measured from.
    pub from: Point2,
    /// The way it goes.
    pub along: UnitVec2,
    /// Its radius.
    pub radius: f64,
}

/// What a drill's width meets over a stretch of its axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DrillMeets {
    /// Nothing: no part of the width is in the panel.
    Open,
    /// The panel with its whole width.
    Solid,
    /// The panel's outline: part of the width may be in it and part of it out.
    Rim,
}

/// A stretch of a drill's axis, by its lengths from [`PanelDrill::from`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DrillStretch {
    /// Where it starts.
    pub from: f64,
    /// Where it ends.
    pub to: f64,
    /// What the drill meets over it.
    pub meets: DrillMeets,
}

/// Where a drill that has gone some way ends ([`DrillPath::at`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DrillEnd {
    /// In the open: nothing of the panel is beside its tip.
    Open,
    /// In the material with its whole width.
    Solid {
        /// Where the first of its width would meet a rim.
        leaves: f64,
        /// How far it has to go for its whole width to be out of the material.
        clears: f64,
    },
    /// At a rim, where part of its width may be out and part still in.
    Rim {
        /// How far it has to go for its whole width to be out of the material.
        clears: f64,
    },
}

/// What a drill meets along its whole axis ([`drill_path`]).
#[derive(Debug, Clone, PartialEq)]
pub struct DrillPath {
    stretches: Vec<DrillStretch>,
}

impl DrillPath {
    /// The stretches from the first rim the drill meets to the last, each from where the one before
    /// it ends; before and after them all is open. Empty where the drill meets nothing of the panel.
    #[must_use]
    pub fn stretches(&self) -> &[DrillStretch] {
        &self.stretches
    }

    /// Where a drill ends that has gone to `depth`, and how far it has to go to come out whole: up
    /// to the next stretch that is open over its whole width, through any notch or hole that leaves
    /// part of it in the material. Both ends of a rim are part of it, also of one that has no
    /// length: a drill that goes just as far as `clears` ends on the rim, so go a hair past it for
    /// an end in the open.
    #[must_use]
    pub fn at(&self, depth: f64) -> DrillEnd {
        let holds = |s: &DrillStretch| s.from <= depth && depth <= s.to;
        let rim = |s: &DrillStretch| s.meets == DrillMeets::Rim;
        let all = &self.stretches;
        let here = all.iter().position(|s| holds(s) && rim(s));
        let Some(here) = here.or_else(|| all.iter().position(holds)) else {
            return DrillEnd::Open;
        };
        let mut ahead = all.iter().skip(here).peekable();
        let (leaves, meets) = match ahead.peek() {
            Some(s) => (s.to, s.meets),
            None => return DrillEnd::Open,
        };
        let clears = ahead
            .take_while(|s| s.meets != DrillMeets::Open)
            .last()
            .map_or(leaves, |s| s.to);
        match meets {
            DrillMeets::Open => DrillEnd::Open,
            DrillMeets::Solid => DrillEnd::Solid { leaves, clears },
            DrillMeets::Rim => DrillEnd::Rim { clears },
        }
    }
}

/// Why [`drill_path`] has no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NoDrillPath {
    /// The tolerance is not finite, or below the rounding of the panel's place and the drill's.
    Tolerance {
        /// The smallest for this panel and drill.
        least: f64,
    },
    /// The drill's place is not finite, or its radius not above the size given.
    Drill {
        /// The radius has to be more.
        above: f64,
    },
    /// The outline could not be settled at any of the radii tried within the tolerance: a side of it runs along
    /// the drill's, or a curved piece is not told in from out there. A larger tolerance may settle it.
    Unsettled,
    /// The panel does not tell whether a point of the drill's axis is in it.
    Panel(PlanarError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
}

impl NoDrillPath {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Tolerance { .. } | Self::Drill { .. } => ErrorKind::Refused,
            Self::Unsettled => ErrorKind::Unsupported,
            Self::Panel(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Tolerance { .. } => "drill_tolerance",
            Self::Drill { .. } => "drill_radius",
            Self::Unsettled => "drill_unsettled",
            Self::Panel(e) => e.name(),
            Self::Exhausted(e) => e.name(),
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for NoDrillPath {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Tolerance { least } => write!(f, "the tolerance must be at least {least}"),
            Self::Drill { above } => write!(f, "the drill's radius must be more than {above}"),
            Self::Unsettled => {
                f.write_str("the outline could not be settled at any of the radii tried")
            }
            Self::Panel(e) => e.fmt(f),
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped => Stopped.fmt(f),
        }
    }
}

impl std::error::Error for NoDrillPath {}

/// The smallest tolerance, in roundings (`f64::EPSILON`) of the largest coordinate.
const TOLERANCE_ROUNDINGS: f64 = 64.0;

/// How far across a drill a place may be off, in the same roundings: two differences, their products with
/// the way of the drill and that way itself.
const NOISE_ROUNDINGS: f64 = 8.0;

/// How many radii are tried, from the one given down to the tolerance less.
const RADII: u32 = 8;

/// The band of a drill of one radius, in which all of an outline is read.
struct Band {
    drill: PanelDrill,
    /// The radius of the band: the drill's, or up to `tol` less.
    radius: f64,
    tol: f64,
    /// The outline in the band has to come at least this near to the axis, else another radius is
    /// tried, at which it is beside the drill. Nothing is asked of the last radius.
    deep: Option<f64>,
    /// How far across a place may be off by rounding.
    noise: f64,
}

/// Why an outline is not read in a band.
enum Unread {
    /// Some of it runs along the band's side, or comes into it by less than the tolerance.
    Side,
    No(NoDrillPath),
}

impl From<NoDrillPath> for Unread {
    fn from(e: NoDrillPath) -> Self {
        Self::No(e)
    }
}

impl Band {
    /// The place along the drill and the place across it.
    fn place(&self, x: Ivl, y: Ivl) -> [Ivl; 2] {
        let (f, u) = (self.drill.from, self.drill.along);
        let (dx, dy) = (x - Ivl::from(f.x), y - Ivl::from(f.y));
        let (ux, uy) = (Ivl::from(u.x), Ivl::from(u.y));
        [dx * ux + dy * uy, dy * ux - dx * uy]
    }

    /// The outline comes as near to the axis as `near` where it is in the band.
    fn deep_enough(&self, near: f64) -> Result<(), Unread> {
        if self.deep.is_some_and(|deep| near > deep) {
            return Err(Unread::Side);
        }
        Ok(())
    }

    /// The lengths along the drill at which a straight piece stands in the band.
    fn straight(&self, start: Point2, end: Point2) -> Result<Option<[f64; 2]>, Unread> {
        let place = |p: Point2| self.place(p.x.into(), p.y.into()).map(Ivl::mid);
        let ([x0, y0], [x1, y1]) = (place(start), place(end));
        let r = self.radius;
        let near = Ivl::new(y0.min(y1), y0.max(y1)).mig();
        if (near - r).abs() <= self.noise {
            return Err(Unread::Side);
        }
        if near > r {
            return Ok(None);
        }
        self.deep_enough(near)?;
        let cut = |y: f64, x: f64| {
            // an end in the band as it is, else where the piece crosses its side
            if y.abs() <= r {
                x
            } else {
                x0 + (x1 - x0) * ((r.copysign(y) - y0) / (y1 - y0)).clamp(0.0, 1.0)
            }
        };
        let (a, b) = (cut(y0, x0), cut(y1, x1));
        Ok(Some([a.min(b), a.max(b)]))
    }

    /// The place of the point of `piece` at `t`.
    fn point(&self, piece: &Segment, t: f64) -> [Ivl; 2] {
        let (p, _) = piece.enclose_over(t, t);
        self.place(p.x, p.y)
    }

    /// The lengths along the drill at which any other piece stands in the band, into `out`. A part
    /// of it is out of the band, or in it, or it crosses the band's side no longer than the tolerance
    /// along the drill and a point of it is proved in the band.
    fn curved(
        &self,
        piece: &Segment,
        out: &mut Vec<[f64; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Unread> {
        let u = self.drill.along;
        let r = self.radius;
        let fine = self.noise.max(self.tol / 16.0);
        let mut open = vec![(0.0, 1.0)];
        // how near the axis the run of parts in the band has come
        let mut run: Option<f64> = None;
        while let Some((a, b)) = open.pop() {
            pay(budget, stop, units(piece))?;
            let (p, d) = piece.enclose_over(a, b);
            let [x, y] = self.place(p.x, p.y);
            if y.mig() >= r {
                if let Some(near) = run.take() {
                    self.deep_enough(near)?;
                }
                continue;
            }
            let rate = d.x * Ivl::from(u.x) + d.y * Ivl::from(u.y);
            let whole = y.mag() <= r;
            let short = x.hi - x.lo <= self.tol;
            let reached = if whole && (rate.lo >= 0.0 || rate.hi <= 0.0) {
                // it runs one way: from the place of one end to that of the other
                let [[s, _], [e, _]] = [a, b].map(|t| self.point(piece, t));
                let ends = s.hull(e).narrowed(x);
                Some([ends.lo, ends.hi])
            } else {
                let mid = a + 0.5 * (b - a);
                let held = whole
                    || [a, mid, b]
                        .iter()
                        .any(|t| self.point(piece, *t)[1].mag() <= r);
                if held && short {
                    Some([x.lo, x.hi])
                } else if !(a < mid && mid < b) || !held && y.hi - y.lo <= fine {
                    return Err(Unread::Side);
                } else {
                    open.push((mid, b));
                    open.push((a, mid));
                    None
                }
            };
            if let Some(reached) = reached {
                out.push(reached);
                let here = y.mig();
                run = Some(run.map_or(here, |near| near.min(here)));
            }
        }
        run.map_or(Ok(()), |near| self.deep_enough(near))
    }

    /// The lengths along the drill at which `panel`'s outline stands in the band.
    fn rims(
        &self,
        panel: &Region,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, Unread> {
        let mut rims = Vec::new();
        for piece in outline(panel) {
            pay(budget, stop, 1)?;
            if let Segment::Line { start, end } = piece {
                rims.extend(self.straight(*start, *end)?);
            } else {
                self.curved(piece, &mut rims, budget, stop)?;
            }
        }
        Ok(rims)
    }
}

/// Every piece of a panel's outline, its holes' too.
fn outline(panel: &Region) -> impl Iterator<Item = &Segment> {
    core::iter::once(panel.outer())
        .chain(panel.holes())
        .flat_map(scx_planar::Loop::segments)
}

/// How many straight pieces of the outline are looked at for a point's side for one unit.
const LINES_A_UNIT: u64 = 16;

/// The units one look at a part of `piece` costs: more for a Bezier piece of degree 4 to 9, whose
/// look grows as the square of its points.
const fn units(piece: &Segment) -> u64 {
    match piece {
        Segment::Bezier(_) => 7,
        _ => 1,
    }
}

fn pay(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), NoDrillPath> {
    budget.charge(units).map_err(NoDrillPath::Exhausted)?;
    stop.check().map_err(|_| NoDrillPath::Stopped)
}

/// What `drill` meets of the flat panel `panel` along its whole axis, both ways from where it
/// starts: where it is in the material with its whole width, where a rim runs through its width and
/// where all of it is open. Asked with [`DrillPath::at`] for a depth, it says how far the drill has
/// to go to come out of a slanted or a round rim whole.
///
/// The panel is its outline in its own plane and the drill is taken to run inside its thickness.
/// All lengths are in the panel's unit. The answer is that of a drill of **one** radius for all sides,
/// the one given or up to `tol` less, each length within `tol` of that drill's (along a rim all but
/// parallel to the drill, to the rounding of the coordinates across it). It is the one given unless
/// part of the outline runs along that drill's side or comes into its width by less than `tol`: that
/// part is beside the drill then, if one of nine radii down to `tol` less has it so. Where a rim leans
/// at the angle `a` to the drill, a radius less by `tol` clears it sooner by `tol / tan(a)`; to be sure
/// of a whole width,
/// give a radius larger by `tol`. Two rims nearer to each other than `tol`, or than four times the
/// panel's resolution, are one.
///
/// ```
/// use scx_num::{budget::{Budget, Stop}, units::Resolution, vector2d::{Point2, UnitVec2}};
/// use scx_planar::{Region, Segment};
/// use scx_sheetmetal::{DrillEnd, PanelDrill, drill_path};
///
/// // A panel 20 wide whose far rim runs at 45 degrees, from (30, 0) to (50, 20).
/// let at = [(0.0, 0.0), (30.0, 0.0), (50.0, 20.0), (0.0, 20.0)].map(|(x, y)| Point2::new(x, y));
/// let sides = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4])).collect();
/// let res = Resolution::default();
/// let panel = Region::new(sides, vec![], res).unwrap();
///
/// // A drill of radius 2 up its middle: the axis leaves it at 40, the last of its width at 42.
/// let drill = PanelDrill { from: Point2::new(0.0, 10.0), along: UnitVec2::X, radius: 2.0 };
/// let path = drill_path(&panel, &drill, 1e-7, &mut Budget::new(1_000), &Stop::new()).unwrap();
/// let DrillEnd::Rim { clears } = path.at(40.0) else { panic!("part of it is still in") };
/// assert!((clears - 42.0).abs() < 1e-9);
/// assert_eq!(path.at(42.1), DrillEnd::Open);
/// ```
///
/// # Errors
///
/// [`NoDrillPath`]. The budget pays a unit for each piece of the outline and for each part of a
/// curved one, at each radius tried, and for each stretch between two rims one, one for every 16 straight
/// pieces and one for each other. A Bezier piece of degree 4 or more counts for seven.
pub fn drill_path(
    panel: &Region,
    drill: &PanelDrill,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<DrillPath, NoDrillPath> {
    if !(tol > 0.0 && tol.is_finite()) {
        return Err(NoDrillPath::Tolerance {
            least: f64::MIN_POSITIVE,
        });
    }
    let zone = panel.resolution().zone().mm();
    let join = tol.max(4.0 * zone);
    let above = 2.0 * tol + zone;
    if !(drill.from.is_finite() && drill.radius.is_finite() && drill.radius > above) {
        return Err(NoDrillPath::Drill { above });
    }
    let mut size = drill.from.max_dimension().max(drill.radius);
    let (mut lines, mut curved) = (0_u64, 0_u64);
    for piece in outline(panel) {
        pay(budget, stop, units(piece))?;
        match piece {
            Segment::Line { .. } => lines += 1,
            _ => curved += units(piece),
        }
        let (p, _) = piece.enclose_over(0.0, 1.0);
        size = size.max(p.x.mag()).max(p.y.mag());
    }
    let least = TOLERANCE_ROUNDINGS * f64::EPSILON * size;
    if tol < least {
        return Err(NoDrillPath::Tolerance { least });
    }
    // all of the outline is read in the band of one radius, the largest at which none of it runs
    // along the band's side
    let mut read = None;
    for i in 0..=RADII {
        let band = Band {
            drill: *drill,
            radius: drill.radius - tol * f64::from(i) / f64::from(RADII),
            tol,
            deep: (i < RADII).then_some(drill.radius - tol),
            noise: NOISE_ROUNDINGS * f64::EPSILON * size,
        };
        match band.rims(panel, budget, stop) {
            Ok(rims) => {
                read = Some(rims);
                break;
            }
            Err(Unread::Side) => {}
            Err(Unread::No(e)) => return Err(e),
        }
    }
    let mut rims = read.ok_or(NoDrillPath::Unsettled)?;
    rims.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    let mut whole: Vec<[f64; 2]> = Vec::new();
    for r in rims {
        match whole.last_mut() {
            Some(last) if r[0] <= last[1] + join => last[1] = last[1].max(r[1]),
            _ => whole.push(r),
        }
    }
    let mut stretches: Vec<DrillStretch> = Vec::new();
    for [from, to] in whole {
        if let Some(last) = stretches.last().map(|s| s.to) {
            // the whole outline is read for the side of the point
            pay(budget, stop, 1 + lines / LINES_A_UNIT + curved)?;
            // no outline is in the band here, so the axis tells for the whole width
            let middle = drill.from + *drill.along * (0.5 * last + 0.5 * from);
            let meets = match panel.classify(middle).map_err(NoDrillPath::Panel)? {
                Place::Inside => DrillMeets::Solid,
                Place::Outside => DrillMeets::Open,
                Place::Boundary => DrillMeets::Rim,
            };
            stretches.push(DrillStretch {
                from: last,
                to: from,
                meets,
            });
        }
        stretches.push(DrillStretch {
            from,
            to,
            meets: DrillMeets::Rim,
        });
    }
    Ok(DrillPath { stretches })
}
