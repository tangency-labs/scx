// Written for solidcorex. Apache-2.0.
//! A loft that leaves a chain of a body's edges along the faces beside them, a strip for each
//! edge.
//!
//! One face through the whole chain ([`loft_blend`](super::loft_blend)) cannot be tangent to
//! two faces whose tangent planes differ where they meet: the fit runs over the joint. Here a
//! strip ends at every joint, so each is held by its own face alone, and two neighbours share
//! the edge that leaves the joint. Tangent to both faces, that edge runs in both tangent planes:
//! along the line they meet in, or, where they are one plane, along the mitre of the two edges'
//! own directions ([`scx_make::ChainLine::corner`]). Where the chain runs on straight and the
//! planes turn about it, that line is the chain itself and no strip can leave along it: such a
//! joint is refused by name ([`BridgeError::ChainCorner`]).

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, Located, Locus};
use scx_curve::Curve;
use scx_make::{
    BlendError, BlendRefusal, ChainLine, ChainPoint, CornerLeave, EndOrder, FaceChange, PatchSide,
    SectionLine, SheetBlendError, open_section_turns, section_blend, section_positions,
};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_stitch::Want;
use scx_surface::Bracket;

use super::{
    BETWEEN_STATIONS, BridgeError, BridgeUnsupported, Bridged, ChainSide, MIN_IN_PLANE, chain_line,
    chain_points, corner_leave, lines_gap, middle, point_ok, refined, sewn, shared_out, sheet,
};

/// Why no strip runs to a section ([`BridgeError::Section`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SectionFault {
    /// Its curves are no section: none, one of no length or not finite, or one that does not run
    /// on from the one before.
    Curves(SheetBlendError),
    /// It closes, and the chain does not.
    Closed,
    /// It turns a corner inside a strip, which no smooth strip follows.
    Corner {
        /// The corner.
        at: Point3,
    },
    /// The part of it that stands against an edge of the chain is no longer than the zone.
    Short {
        /// Where that part starts.
        at: Point3,
        /// Its arc length.
        length: Length,
    },
}

impl SectionFault {
    pub(super) fn kind(&self) -> ErrorKind {
        match self {
            Self::Curves(e) => e.kind(),
            Self::Closed | Self::Corner { .. } | Self::Short { .. } => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for SectionFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Curves(e) => write!(f, "its curves: {e}"),
            Self::Closed => f.write_str("it is closed and the chain is open"),
            Self::Corner { at } => write!(
                f,
                "it turns a corner at ({}, {}, {}), inside a strip; it needs a curve for each \
                 edge of the chain, or its corners at the same shares of its length",
                at.x, at.y, at.z
            ),
            Self::Short { at, length } => write!(
                f,
                "its part for one edge of the chain, from ({}, {}, {}), is {} mm long",
                at.x,
                at.y,
                at.z,
                length.mm()
            ),
        }
    }
}

impl Located for SectionFault {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::Curves(e) => e.loci(),
            Self::Closed => Vec::new(),
            Self::Corner { at } | Self::Short { at, .. } => at.loci(),
        }
    }
}

/// One strip of a loft from an edge chain ([`loft_chain`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct LoftStrip {
    /// The sheet and its bounds: the edge at `u = 0`, the last section at `u = 1`, the stations
    /// along `v` the way the chain runs.
    pub blend: Bridged,
    /// The edge of the chain it leaves.
    pub edge: EdgeId,
    /// The face beside that edge that it goes on from.
    pub face: FaceId,
    /// The stations it took: the caller's count shared out by length, or more where the strip
    /// strayed past the zone between them.
    pub stations: usize,
    /// How far it strays from its edge and from its part of each section, both ways (as
    /// [`boundary_gap`](super::boundary_gap)).
    pub gap: Bracket,
}

/// A loft from an edge chain ([`loft_chain`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Loft {
    /// Its strips in the chain's order, one for each edge, each sharing the edge at its `v = 1`
    /// with the next one's at `v = 0`.
    pub strips: Vec<LoftStrip>,
    /// The largest of the strips' gaps, decided within the document's zone.
    pub gap: Bracket,
}

/// Where along a chain the face beside it changes: each joint of its edges where the face a
/// loft would go on from is another, with the angle between the two tangent planes, how far the
/// chain itself turns, and the way a loft leaves both ([`scx_make::ChainLine::face_changes`]).
///
/// Which of the faces beside an edge is meant is read as [`loft_chain`] reads it: by
/// `side.align`, or by `towards`, a point the loft goes to, where there is none. The order asked
/// says how much is read: at G2 the difference in curvature too, at G3 also that of its change.
///
/// # Errors
///
/// [`BridgeError::AlignSeam`] for an `align` or `towards` that is not finite;
/// [`BridgeError::Coincide`] for a `towards` in the chain's middle; the chain's refusals
/// ([`BridgeError::Frames`]).
pub fn face_changes(
    side: &ChainSide<'_>,
    towards: Point3,
    cx: &Cx<'_>,
) -> Result<Vec<FaceChange>, BridgeError> {
    if ![Some(towards), side.align]
        .into_iter()
        .flatten()
        .all(point_ok)
    {
        return Err(BridgeError::AlignSeam);
    }
    let (points, closed) = chain_read(side, *BETWEEN_STATIONS.start())?;
    let own = middle(&points, closed).ok_or(BridgeError::Coincide)?;
    let line = chain_line(side, closed, [own, towards], &mut cx.budget(), cx)?;
    Ok(line.face_changes(MIN_IN_PLANE)?)
}

/// `count` points of even arc length along the whole chain, and whether it closes. What is no
/// chain is refused as its frames are, by name.
fn chain_read(side: &ChainSide<'_>, count: usize) -> Result<(Vec<Point3>, bool), BridgeError> {
    // positions only: the direction is not used
    let frames = section_positions(side.body, side.chain, Vec3::Z, count)?;
    let (_, closed) = chain_points(side.body, side.chain, *BETWEEN_STATIONS.start())?;
    Ok((frames.iter().map(|f| f.p).collect(), closed))
}

/// The sections read by arc length, each run the way the one before it runs, the first the way
/// of the chain from `start` to `end`.
fn section_lines(
    sections: &[Vec<PatchSide>],
    [start, end]: [Point3; 2],
    cx: &Cx<'_>,
) -> Result<Vec<SectionLine>, BridgeError> {
    let refuse = |section: usize, fault: SectionFault| BridgeError::Section { section, fault };
    let res = cx.doc.resolution();
    let mut ends = vec![[start, end]];
    let mut lines = Vec::with_capacity(sections.len());
    for (section, curves) in sections.iter().enumerate() {
        let line =
            SectionLine::new(curves, res).map_err(|e| refuse(section, SectionFault::Curves(e)))?;
        let [a, b] = line.ends();
        if a.distance(b) <= res.zone().mm() {
            return Err(refuse(section, SectionFault::Closed));
        }
        ends.push([a, b]);
        lines.push(line);
    }
    let turns = open_section_turns(&ends, cx.doc)?;
    for (line, turn) in lines.iter_mut().zip(turns.into_iter().skip(1)) {
        if turn {
            *line = line.reversed();
        }
    }
    Ok(lines)
}

/// Where the strips end on a section, by arc length: at its curves' joints where it has a curve
/// for each edge, else at the edges' shares of its length, each on a joint beside it.
fn section_cuts(
    line: &SectionLine,
    joints: &[ChainPoint],
    zone: f64,
) -> Result<Vec<f64>, SectionFault> {
    let cuts: Vec<f64> = if line.starts().len() == joints.len() {
        line.starts().to_vec()
    } else {
        let whole = joints.last().map_or(0.0, ChainPoint::along);
        (joints.iter())
            .map(|j| line.settled(line.length() * (j.along() / whole)))
            .collect()
    };
    for w in cuts.windows(2) {
        if let &[from, to] = w
            && to - from <= zone
        {
            return Err(SectionFault::Short {
                at: line.point(from),
                length: Length::from_mm(to - from),
            });
        }
    }
    let ends_there = |along: f64| cuts.iter().any(|c| (c - along).abs() <= zone);
    match line.corners().iter().find(|c| !ends_there(c.along)) {
        Some(c) => Err(SectionFault::Corner { at: c.at }),
        None => Ok(cuts),
    }
}

/// A smooth loft from a chain of edges through `sections`, a strip for each edge of the chain.
///
/// Each strip leaves its edge as `start` asks, on from the face beside that edge: square to the
/// edge, or towards `start.align`. Neighbours share the edge that leaves the vertex between
/// them, in both faces' tangent planes there, so each strip is tangent to its own face up to
/// that edge. A strip's direction turns to the shared one evenly along the edge. `start.seam`
/// is for closed chains and is not read. `crown` is the crown of the end at the chain
/// ([`loft_blend`](super::loft_blend)).
///
/// The face beside an edge is chosen as [`blend_between`](super::blend_between) chooses it: one
/// face that bounds every edge, where it holds enough of the direction, comes before a face for
/// each. So the front edges of two blocks whose front faces are one face go on from that face,
/// unless `start.align` points straight on from the tops. [`LoftStrip::face`] says which it was,
/// and [`face_changes`] where it changes.
///
/// **Sections** are curves that run on from one another, on no body, and are held in position
/// alone; the last one is the loft's end. Each is run the way of the one before it, end to nearer
/// end. A section with as many curves as the chain has edges gives each strip one; any other is
/// divided at the edges' shares of the length, and may turn corners only there.
///
/// **Stations** are even in arc length along each strip, `samples` shared out over the chain by
/// length with at least five a strip, and refined until the strip is within the zone of its edge
/// and of its part of every section, as [`blend_between`](super::blend_between) refines them.
/// Between two stations on a curved face the strip follows the face's direction as the fit
/// carries it. Two strips are fitted apart, so where the chain and the sections run on smoothly
/// they meet to the fit's accuracy and not exactly smoothly.
///
/// # Errors
///
/// [`BridgeError`]: the stations count and `align`; [`BridgeUnsupported::ClosedLoft`] for a
/// closed chain; [`BridgeError::Section`] for a section no strip runs to; the chain's frames;
/// [`BridgeError::ChainCorner`] for a joint no strip leaves both faces at, or whose curvatures
/// differ where the order holds them; [`BridgeError::GapPastZone`] for a strip still not within
/// the zone at the most stations; the blend's and the sheet's refusals.
pub fn loft_chain(
    start: &ChainSide<'_>,
    sections: &[Vec<PatchSide>],
    crown: f64,
    samples: usize,
    cx: &mut Cx<'_>,
) -> Result<Loft, BridgeError> {
    if !BETWEEN_STATIONS.contains(&samples) {
        return Err(BridgeError::BetweenStations(samples));
    }
    if !start.align.is_none_or(point_ok) {
        return Err(BridgeError::AlignSeam);
    }
    if sections.is_empty() {
        let none = BlendRefusal::Sections { count: 1 };
        return Err(BridgeError::Blend(BlendError::Refused(none)));
    }
    let zone = cx.doc.resolution().zone().mm();
    let (points, closed) = chain_read(start, samples)?;
    if closed {
        return Err(BridgeError::Unsupported(BridgeUnsupported::ClosedLoft));
    }
    let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
        return Err(BridgeError::Coincide);
    };
    let lines = section_lines(sections, [first, last], cx)?;
    let next = lines.first().ok_or(BridgeError::Coincide)?;
    let ahead: Vec<Point3> = (next.frames(0.0, next.length(), samples)?.iter())
        .map(|f| f.p)
        .collect();
    let middles = [
        middle(&points, false).ok_or(BridgeError::Coincide)?,
        middle(&ahead, false).ok_or(BridgeError::Coincide)?,
    ];
    let chain = chain_line(start, false, middles, &mut cx.budget(), cx)?;
    let mut joints = vec![chain.start()?];
    joints.extend(chain.joints()?);
    joints.push(chain.end()?);
    let cuts = lines
        .iter()
        .enumerate()
        .map(|(section, line)| {
            section_cuts(line, &joints, zone)
                .map_err(|fault| BridgeError::Section { section, fault })
        })
        .collect::<Result<Vec<_>, _>>()?;
    // the frame two neighbours share at each joint; a loft held in position takes no direction
    let leaves = joints
        .iter()
        .enumerate()
        .map(|(k, at)| {
            if start.order == EndOrder::G0 || k == 0 || k + 1 == joints.len() {
                return Ok(None);
            }
            let along = cuts.first().and_then(|c| c.get(k)).copied();
            let chord = (at.point()).distance(next.point(along.ok_or(BridgeError::Coincide)?));
            corner_leave(&chain, 0, at, start.order, chord, zone).map(Some)
        })
        .collect::<Result<Vec<Option<CornerLeave>>, BridgeError>>()?;
    let mut strips = Vec::with_capacity(start.chain.len());
    let mut worst = (0.0_f64, 0.0_f64);
    for (k, (&edge, &face)) in start.chain.iter().zip(chain.faces()).enumerate() {
        let (Some(ends), Some([l0, l1])) = (pair(&joints, k), pair(&leaves, k)) else {
            return Err(BridgeError::Coincide);
        };
        let parts = lines
            .iter()
            .zip(&cuts)
            .map(|(line, cuts)| pair(cuts, k).map(|[a, b]| (line, *a, *b)))
            .collect::<Option<Vec<_>>>()
            .ok_or(BridgeError::Coincide)?;
        let run = Run {
            chain: &chain,
            ends,
            leaves: [l0.as_ref(), l1.as_ref()],
            parts,
        };
        let strip = run.strip(edge, face, start.order, crown, samples, cx)?;
        worst = (
            worst.0.max(strip.gap.lower()),
            worst.1.max(strip.gap.upper()),
        );
        strips.push(strip);
    }
    Ok(Loft {
        strips,
        gap: Bracket::new(worst.0, worst.1).ok_or(BridgeError::Coincide)?,
    })
}

/// What one strip runs along: an edge of the chain and its part of each section.
struct Run<'r, 'b> {
    chain: &'r ChainLine<'b>,
    /// The edge's ends, the way the chain runs.
    ends: [&'r ChainPoint; 2],
    /// How the loft leaves those that are joints of the chain.
    leaves: [Option<&'r CornerLeave>; 2],
    /// Each section and the arc lengths on it from which and to which the strip runs.
    parts: Vec<(&'r SectionLine, f64, f64)>,
}

impl Run<'_, '_> {
    /// The strip, its stations refined until it is within the zone of what it runs along.
    fn strip(
        &self,
        edge: EdgeId,
        face: FaceId,
        order: EndOrder,
        crown: f64,
        samples: usize,
        cx: &mut Cx<'_>,
    ) -> Result<LoftStrip, BridgeError> {
        let zone = cx.doc.resolution().zone().mm();
        let [from, to] = self.ends;
        let pieces = self.chain.pieces(from, to, false)?;
        let mut runs: Vec<Vec<(&Curve, Extent1d)>> =
            vec![pieces.iter().map(|&(_, c, over)| (c, over)).collect()];
        runs.extend(self.parts.iter().map(|&(line, a, b)| line.pieces(a, b)));
        let share = (self.parts.iter())
            .map(|&(line, a, b)| (b - a) / line.length())
            .fold((to.along() - from.along()) / self.chain.length(), f64::max);
        let mut stations = shared_out(samples, share);
        loop {
            let mut frames = vec![self.chain.frames(from, to, false, stations, self.leaves)?];
            for &(line, a, b) in &self.parts {
                frames.push(line.frames(a, b, stations)?);
            }
            let blended = section_blend(&frames, [order, EndOrder::G0], [crown, 0.0])?;
            let (lo, hi) = blended.surface.knot_vector(ParamAxis::U).ends();
            #[allow(clippy::cast_precision_loss)] // a count of sections
            let at = |i: usize| lo + (hi - lo) * (i as f64 / (runs.len() - 1) as f64);
            let rows = runs.iter().enumerate().map(|(i, run)| (run, at(i)));
            let gap = lines_gap(rows, &blended.surface, cx)?;
            if gap.exceeds(zone) == Some(false) {
                return Ok(LoftStrip {
                    blend: sheet(blended, cx),
                    edge,
                    face,
                    stations,
                    gap,
                });
            }
            if stations >= *BETWEEN_STATIONS.end() {
                return Err(BridgeError::GapPastZone { gap, stations });
            }
            let p = blended.surface.degree(ParamAxis::V);
            stations = refined(stations, &gap, p, zone);
        }
    }
}

/// The values either side of strip `k` in a list with one for each end of a strip.
fn pair<T>(list: &[T], k: usize) -> Option<[&T; 2]> {
    Some([list.get(k)?, list.get(k + 1)?])
}

/// The loft's strips sewn into one body along the edges they share, and to `body` along the
/// chain where it is given, within the loft's certified gap ([`Loft::gap`]) as
/// [`stitch_blend`](super::stitch_blend) sews a blend.
///
/// # Errors
///
/// [`BridgeError::Make`] where a strip has no sheet; [`BridgeError::Stitch`].
pub fn stitch_loft(
    loft: &Loft,
    body: Option<&Brep>,
    want: Want,
    cx: &mut Cx<'_>,
) -> Result<Brep, BridgeError> {
    let mut bodies: Vec<&Brep> = body.into_iter().collect();
    for s in &loft.strips {
        let made = s.blend.made.as_ref();
        bodies.push(&made.map_err(|e| BridgeError::Make(e.clone()))?.body);
    }
    sewn(&bodies, &loft.gap, want, cx)
}
