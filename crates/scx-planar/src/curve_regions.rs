// Written for solidcorex. Apache-2.0.
//! Regions from loose curve pieces in space ([`region_of_curves`], [`regions_in_frame`]):
//! the planar profile a sheet, an extrusion or a revolution is built from, when a caller has
//! space curves (sketch curves, an edge chain) rather than a checked [`Region`] (PF1634).
//!
//! The pin's ops take a curve list for `planar_faces`, `extrude` and `revolve`
//! (`solidcore_ops::sweep`, through the application's `kernel-api` `Profiles`) and order it
//! inside the kernel: `Surface::create_plane_with_3d_curves` finds the plane and orders the
//! curves into loops (`trimming_tools::order_curves_into_loops`), `find_outer_loops` tells
//! outer loops from the loops inside them, and `create_faces_with_curves` keeps the faces at
//! even nesting depth. Here that is one step before the maker, which takes typed regions:
//!
//! 1. **Plane.** [`scx_curve::plane_of::plane_of`] proves a plane holding every piece within
//!    the resolution's zone (from the pieces' hulls), or the caller's frame is checked the same
//!    way ([`regions_in_frame`]).
//! 2. **Read.** Each piece is read into the plane exactly ([`read_in_plane`]): a line as its
//!    ends' images, a circle about the plane's normal as its arc (a whole turn its circle),
//!    a rational curve proved on a circle as that arc, anything else (an ellipse, a parabola,
//!    a hyperbola, a NURBS curve, a circle seen aslant) as its exact NURBS form moved into the
//!    plane and cut into its Bézier spans ([`nurbs_segments`]). The square projection is
//!    affine, so the image is exact.
//! 3. **Chain.** Ends within the zone are joined ([`join`]); every chain must close. Where
//!    more than two ends (a circle's seam counting two) lie within the zone of one point, a
//!    pinch (PF1656), they are first made one exact vertex: a circle's seam where one is
//!    there (its point is computed, so it is the one that cannot move), else the end of the
//!    least piece; every end must lie within the zone of it. A chain that passes a pinch
//!    more than once is cut there into the loops it is made of, each passing it once: which
//!    of the ends at a pinch [`join`] paired does not matter, since from each end leaving
//!    the pinch the chain runs to the next arrival there.
//! 4. **Nest.** Each closed chain is a loop ([`Region::new`] checks it alone: no crossing, no
//!    touch). Each pair of loops is checked by [`Region::new`] with the larger as outer and
//!    the smaller as hole: a crossing or touch between them refuses, and an answer that
//!    holds says the smaller lies inside the larger. Where the curves have a pinch, the pair
//!    and region checks are [`Region::with_pinches`]', so loops may meet at it. A loop inside an even number of loops
//!    is an outer loop; its holes are the loops directly inside it, as the pin keeps the faces
//!    at even depth.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `create_plane_with_3d_curves` plane (on-plane test at 1000 times the B-rep tolerance) | [`plane_of`](scx_curve::plane_of::plane_of) at the zone, proved from the hulls |
//! | `order_curves_into_loops` (ends met at the B-rep tolerance; `SM_ERR` for an open loop) | [`join`] at the zone; [`CurveRegionsError::Open`] |
//! | `find_outer_loops` (largest loop outer, loops inside it holes, by tessellated areas and point tests) | the pairwise [`Region::new`] nesting, certified |
//! | `join_touching_loops` (WR-405: a hole touching another loop at a vertex joins it into that loop) | the loops kept apart, the vertex a pinch ([`Region::with_pinches`]): proved their only contact, the loops' wedges there proved not to interleave |
//! | `create_faces_with_curves` faces at odd depth deleted | regions at even depth kept |
//! | the curves as edges, one per curve | [`CurveRegion::joins`]: the spans of one curve marked as one wall for `scx_make::extrude_joined` / `revolve_joined` |
//!
//! The pin's on-plane test reads a curve as on the plane within a thousand times the B-rep
//! tolerance; here a piece off the plane by more than the zone is refused, since no planar face
//! can hold it within the resolution.

use core::fmt;

use scx_base::union_find;
use scx_curve::Curve;
use scx_curve::plane_of::{PlaneError, plane_of};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use crate::{
    Chain, JoinError, LooseFault, NurbsSegmentsError, PlanarError, Region, Segment, SketchPiece,
    SketchProjectionError, join, nurbs_segments, read_in_plane,
};

/// One region the curves bound, with the walls its segments make.
#[derive(Debug, Clone)]
pub struct CurveRegion {
    /// The region: its outer loop counter-clockwise, its holes clockwise.
    pub region: Region,
    /// `joins[l][i]`: segment `i` of loop `l` (the outer loop, then the holes) is a later span
    /// of the same input curve as the segment before it, so it goes on that segment's wall
    /// (`scx_make::extrude_joined`, `scx_make::revolve_joined`): each input curve is one wall,
    /// as the pin makes one edge per curve.
    pub joins: Vec<Vec<bool>>,
}

/// What [`region_of_curves`] found: the plane and the regions in it.
#[derive(Debug, Clone)]
pub struct CurveRegions {
    /// The plane, its `z` the normal by the right-hand rule about the loop of the first piece
    /// run the way that piece runs; the regions are in its `x, y` coordinates.
    pub frame: Frame,
    /// The regions, by the least input piece on each outer loop.
    pub regions: Vec<CurveRegion>,
}

/// Why curve pieces bound no regions.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CurveRegionsError {
    /// No pieces were given.
    NoPieces,
    /// The plane could not be sought ([`PlaneError`]: a piece with no hull, a size past the
    /// floating range).
    Plane(PlaneError),
    /// No one plane holds every piece within the zone: they leave every plane, or lie along
    /// one line and bound no area.
    NotPlanar,
    /// A piece lies farther than the zone from the caller's plane ([`regions_in_frame`]).
    OffPlane {
        /// The piece.
        piece: usize,
    },
    /// A piece has no exact reading in the plane (a form that is not finite).
    NotRead {
        /// The piece.
        piece: usize,
    },
    /// The reading of a piece ran out of budget or was stopped.
    Projection {
        /// The piece.
        piece: usize,
        /// Why.
        cause: SketchProjectionError,
    },
    /// A piece's image is no segment (an arc of no radius, a turn past a whole one).
    Piece {
        /// The piece.
        piece: usize,
        /// Why.
        cause: LooseFault,
    },
    /// A piece's image has no Bézier spans a segment holds (rational past degree 2, a degree
    /// past [`crate::MAX_BEZIER_DEGREE`]).
    Spans {
        /// The piece.
        piece: usize,
        /// Why.
        cause: NurbsSegmentsError,
    },
    /// A piece's image has a coordinate that is not finite.
    NotFinite {
        /// The piece.
        piece: usize,
    },
    /// The pieces do not close: this piece is on a chain whose ends meet nothing within the
    /// zone.
    Open {
        /// A piece of the open chain (its least).
        piece: usize,
    },
    /// A loop crosses or touches itself, or is no loop ([`PlanarError`] says how).
    Loop {
        /// A piece of the loop (its least).
        piece: usize,
        /// Why.
        cause: PlanarError,
    },
    /// Two loops cross.
    Crossing {
        /// A piece of one loop (its least).
        a: usize,
        /// A piece of the other.
        b: usize,
    },
    /// Two loops touch (within the zone, without crossing).
    Touching {
        /// A piece of one loop (its least).
        a: usize,
        /// A piece of the other.
        b: usize,
    },
    /// Whether one loop holds another is undecided, or the region of a loop and its holes is
    /// refused ([`PlanarError`] says why).
    Nesting {
        /// A piece of the outer loop (its least).
        piece: usize,
        /// Why.
        cause: PlanarError,
    },
}

impl CurveRegionsError {
    /// [`ErrorKind::Refused`] for the caller's curves; the budget's and the stop's own kinds.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Projection { cause, .. } => cause.kind(),
            Self::Spans { cause, .. } => cause.kind(),
            Self::Plane(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoPieces => "curve_regions_no_pieces",
            Self::Plane(e) => e.name(),
            Self::NotPlanar => "curve_regions_not_planar",
            Self::OffPlane { .. } => "curve_regions_off_plane",
            Self::NotRead { .. } => "curve_regions_not_read",
            Self::Projection { cause, .. } => cause.name(),
            Self::Piece { .. } => "curve_regions_piece",
            Self::Spans { cause, .. } => cause.name(),
            Self::NotFinite { .. } => "curve_regions_not_finite",
            Self::Open { .. } => "curve_regions_open",
            Self::Loop { .. } => "curve_regions_loop",
            Self::Crossing { .. } => "curve_regions_crossing",
            Self::Touching { .. } => "curve_regions_touching",
            Self::Nesting { .. } => "curve_regions_nesting",
        }
    }
}

impl fmt::Display for CurveRegionsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoPieces => f.write_str("no curve pieces were given"),
            Self::Plane(e) => e.fmt(f),
            Self::NotPlanar => f.write_str("no one plane holds the pieces within the zone"),
            Self::OffPlane { piece } => write!(f, "piece {piece} lies off the plane"),
            Self::NotRead { piece } => write!(f, "piece {piece} has no reading in the plane"),
            Self::Projection { piece, cause } => write!(f, "piece {piece}: {cause}"),
            Self::Piece { piece, cause } => match cause {
                LooseFault::NotFinite => write!(f, "piece {piece} has a number that is not finite"),
                LooseFault::Degenerate(_) => write!(f, "piece {piece} is a degenerate segment"),
            },
            Self::Spans { piece, cause } => write!(f, "piece {piece}: {cause}"),
            Self::NotFinite { piece } => write!(f, "piece {piece} is not finite"),
            Self::Open { piece } => write!(f, "the chain of piece {piece} does not close"),
            Self::Loop { piece, cause } => write!(f, "the loop of piece {piece}: {cause}"),
            Self::Crossing { a, b } => write!(f, "the loops of pieces {a} and {b} cross"),
            Self::Touching { a, b } => write!(f, "the loops of pieces {a} and {b} touch"),
            Self::Nesting { piece, cause } => {
                write!(f, "the regions of the loop of piece {piece}: {cause}")
            }
        }
    }
}

impl core::error::Error for CurveRegionsError {}

/// The regions the closed loops of `pieces` bound in the plane they lie in, at `res`.
///
/// Each piece is a curve over an interval; pieces may come in any order and either direction,
/// their ends meeting within the zone. Loops nest to any depth: a loop inside an even number
/// of others is an outer loop, the loops directly inside it its holes (the pin's planar faces
/// from curves). The frame's normal follows the right-hand rule about the loop of the first
/// piece, run as that piece runs.
///
/// Work: each piece's reading is charged to `budget` ([`read_in_plane`]); the loops are
/// checked pairwise, one [`Region::new`] per pair (the square of the loop count;
/// a profile has a handful).
///
/// # Errors
///
/// [`CurveRegionsError`]: [`NotPlanar`](CurveRegionsError::NotPlanar) for pieces in no one
/// plane, [`Open`](CurveRegionsError::Open) for a chain that does not close,
/// [`Crossing`](CurveRegionsError::Crossing) and [`Touching`](CurveRegionsError::Touching)
/// for loops that meet, [`Loop`](CurveRegionsError::Loop) for a loop that meets itself; a
/// piece's own refusal by its index.
pub fn region_of_curves(
    pieces: &[(Curve, Extent1d)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurveRegions, CurveRegionsError> {
    if pieces.is_empty() {
        return Err(CurveRegionsError::NoPieces);
    }
    let zone = res.zone().mm();
    let refs: Vec<(&Curve, Extent1d)> = pieces.iter().map(|(c, e)| (c, *e)).collect();
    let plane = plane_of(&refs, zone)
        .map_err(CurveRegionsError::Plane)?
        .ok_or(CurveRegionsError::NotPlanar)?;
    // x toward the hull point farthest from the plane's origin: from the data alone
    let mut x = Vec3::ZERO;
    for (index, (curve, e)) in pieces.iter().enumerate() {
        let (pts, _) = curve
            .hull_points(e.min(), e.max())
            .ok_or(CurveRegionsError::Plane(PlaneError::NoHull { index }))?;
        for q in pts {
            let d = q - plane.origin;
            if d.length() > x.length() {
                x = d;
            }
        }
    }
    let frame =
        Frame::new(plane.origin, plane.normal.as_vec(), x).ok_or(CurveRegionsError::NotPlanar)?;
    let read = read_all(pieces, &frame, res, budget, stop)?;
    let (read, frame) = if first_runs_clockwise(&read)? {
        // the right-hand rule about the first piece's loop: read again in the frame turned
        // over
        // perf: the pieces are read twice where the first loop runs clockwise (reading
        // is linear in the control points, small beside the pairwise loop checks)
        let over = frame.half_turn_about_x();
        (read_all(pieces, &over, res, budget, stop)?, over)
    } else {
        (read, frame)
    };
    Ok(CurveRegions {
        frame,
        regions: nest(&read, res)?,
    })
}

/// The regions the closed loops of `pieces` bound in the `x, y` plane of `frame`, at `res`:
/// [`region_of_curves`] in the caller's plane (an extrusion's, square to its direction; a
/// revolution's, through its axis), every piece within the zone of it.
///
/// # Errors
///
/// [`CurveRegionsError::OffPlane`] for a piece farther than the zone from the plane, else as
/// [`region_of_curves`].
pub fn regions_in_frame(
    pieces: &[(Curve, Extent1d)],
    frame: &Frame,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveRegion>, CurveRegionsError> {
    if pieces.is_empty() {
        return Err(CurveRegionsError::NoPieces);
    }
    let zone = res.zone().mm();
    let z = frame.z().as_vec();
    let o = frame.origin();
    for (index, (curve, e)) in pieces.iter().enumerate() {
        let (pts, err) = curve
            .hull_points(e.min(), e.max())
            .ok_or(CurveRegionsError::Plane(PlaneError::NoHull { index }))?;
        // the hull holds the piece and the height is affine: every hull point within the
        // zone, each with its rounding and its point's error bound
        for q in pts {
            let w = q - o;
            let bound =
                (w.dot(z).abs() + gamma(4) * w.length() + 3.0_f64.sqrt() * err) * (1.0 + gamma(2));
            if bound.is_nan() || bound > zone {
                return Err(CurveRegionsError::OffPlane { piece: index });
            }
        }
    }
    let read = read_all(pieces, frame, res, budget, stop)?;
    nest(&read, res)
}

/// The pieces read into a plane: the input piece of each segment, the chains, and whether
/// there is a pinch.
struct Read {
    piece_of: Vec<usize>,
    chains: Vec<Chain>,
    pinched: bool,
}

fn read_all(
    pieces: &[(Curve, Extent1d)],
    frame: &Frame,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Read, CurveRegionsError> {
    let zone = res.zone().mm();
    let mut segments = Vec::new();
    let mut piece_of = Vec::new();
    for (piece, (curve, e)) in pieces.iter().enumerate() {
        let read = read_in_plane(curve, *e, frame, zone, budget, stop)
            .map_err(|cause| CurveRegionsError::Projection { piece, cause })?
            .ok_or(CurveRegionsError::NotRead { piece })?;
        for p in read {
            let segs = match p {
                SketchPiece::Seg(s) => vec![
                    Segment::from_loose(&s, res)
                        .map_err(|cause| CurveRegionsError::Piece { piece, cause })?,
                ],
                SketchPiece::Spline(n) => {
                    nurbs_segments(&n).map_err(|cause| CurveRegionsError::Spans { piece, cause })?
                }
            };
            piece_of.extend(core::iter::repeat_n(piece, segs.len()));
            segments.extend(segs);
        }
    }
    let pinches = pinch_vertices(&mut segments, &mut piece_of, zone);
    let joined = join(&segments, res).map_err(|e| match e {
        JoinError::NotFinite { piece } => CurveRegionsError::NotFinite {
            piece: piece_of.get(piece).copied().unwrap_or(piece),
        },
    })?;
    let piece_at = |s: usize| piece_of.get(s).copied().unwrap_or(s);
    for c in &joined.chains {
        if !c.closed {
            let least = c.members.iter().map(|m| piece_at(m.piece)).min();
            return Err(CurveRegionsError::Open {
                piece: least.unwrap_or(0),
            });
        }
    }
    let chains = if pinches.is_empty() {
        joined.chains
    } else {
        joined
            .chains
            .into_iter()
            .flat_map(|c| cut_at(c, &pinches))
            .collect()
    };
    Ok(Read {
        piece_of,
        chains,
        pinched: !pinches.is_empty(),
    })
}

/// One end of a segment for [`pinch_vertices`]: the segment, which end (`tail` true for
/// its end, false for its start, `None` for a circle's seam, which counts as two), and
/// where.
#[derive(Clone, Copy)]
struct End {
    segment: usize,
    tail: Option<bool>,
    p: Point2,
}

/// Makes each pinch one exact vertex: where more than two ends (a circle's seam counting
/// two) lie within `zone` of one another, linked by gaps within it as [`join`] links two,
/// they become one point: a circle's seam where the group has one (its point is computed),
/// else the end of the least segment. A group with two seams, or with an end farther than
/// `zone` from that point, is left as it is (its loops then touch, and refuse). Returns the
/// vertices made, in `(x, y)` order.
///
/// `from` is each segment's source: where a segment has to be split to end at its pinch
/// ([`Segment::moved_to`]) its pieces take its place, each with that source.
pub(crate) fn pinch_vertices(
    segments: &mut Vec<Segment>,
    from: &mut Vec<usize>,
    zone: f64,
) -> Vec<Point2> {
    let mut ends: Vec<End> = Vec::with_capacity(2 * segments.len());
    for (i, s) in segments.iter().enumerate() {
        if matches!(s, Segment::Circle { .. }) {
            ends.push(End {
                segment: i,
                tail: None,
                p: s.start(),
            });
        } else {
            for tail in [false, true] {
                ends.push(End {
                    segment: i,
                    tail: Some(tail),
                    p: if tail { s.end() } else { s.start() },
                });
            }
        }
    }
    // groups by gaps within the zone: the ends sorted by x, each linked to those within
    // the zone after it
    // perf: one sort of the ends and a sweep over x; most ends meet one other
    let mut order: Vec<usize> = (0..ends.len()).collect();
    let x = |k: usize| ends.get(k).map_or(0.0, |e| e.p.x);
    order.sort_by(|&a, &b| x(a).total_cmp(&x(b)).then(a.cmp(&b)));
    let mut parent: Vec<usize> = (0..ends.len()).collect();
    let near = |a: &End, b: &End| scx_num::fmath::hypot(b.p.x - a.p.x, b.p.y - a.p.y) <= zone;
    for (n, &a) in order.iter().enumerate() {
        for &b in order.iter().skip(n + 1) {
            if x(b) - x(a) > zone {
                break;
            }
            let (Some(ea), Some(eb)) = (ends.get(a), ends.get(b)) else {
                continue;
            };
            if near(ea, eb) {
                union_find::join(&mut parent, a, b);
            }
        }
    }
    let mut groups: std::collections::BTreeMap<usize, Vec<End>> =
        std::collections::BTreeMap::default();
    for (k, e) in ends.iter().enumerate() {
        groups
            .entry(union_find::root(&mut parent, k))
            .or_default()
            .push(*e);
    }
    let mut made = Vec::new();
    let mut to: Vec<[Point2; 2]> = segments.iter().map(|s| [s.start(), s.end()]).collect();
    for group in groups.values() {
        let degree: usize = group
            .iter()
            .map(|e| if e.tail.is_none() { 2 } else { 1 })
            .sum();
        if degree <= 2 {
            continue;
        }
        let seams: Vec<&End> = group.iter().filter(|e| e.tail.is_none()).collect();
        let vertex = match seams.as_slice() {
            [one] => one.p,
            [] => match group.iter().min_by_key(|e| (e.segment, e.tail)) {
                Some(e) => e.p,
                None => continue,
            },
            _ => continue,
        };
        let at = End {
            segment: 0,
            tail: None,
            p: vertex,
        };
        if !group.iter().all(|e| near(e, &at)) {
            continue;
        }
        for e in group {
            let Some([start, end]) = to.get_mut(e.segment) else {
                continue;
            };
            match e.tail {
                Some(true) => *end = vertex,
                Some(false) => *start = vertex,
                None => {}
            }
        }
        made.push(vertex);
    }
    if !made.is_empty() {
        let old = core::mem::take(segments)
            .into_iter()
            .zip(core::mem::take(from));
        for ((s, piece), ends) in old.zip(to) {
            let moved = s.moved_to(ends);
            from.extend(moved.segments().iter().map(|_| piece));
            segments.extend_from_slice(moved.segments());
        }
    }
    made.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    made
}

/// Chain `c` cut at each of `pinches` it passes more than once: from each pass to the next
/// is a loop of its own.
fn cut_at(c: Chain, pinches: &[Point2]) -> Vec<Chain> {
    let starts: Vec<_> = c.segments.iter().map(Segment::start).collect();
    let twice = |p: &Point2| starts.iter().filter(|q| *q == p).count() > 1;
    let cuts: Vec<usize> = starts
        .iter()
        .enumerate()
        .filter(|(_, p)| pinches.contains(p) && twice(p))
        .map(|(i, _)| i)
        .collect();
    let n = c.segments.len();
    if cuts.len() < 2 || n == 0 {
        return vec![c];
    }
    let mut out = Vec::with_capacity(cuts.len());
    for (k, &from) in cuts.iter().enumerate() {
        let to = cuts
            .get(k + 1)
            .copied()
            .unwrap_or_else(|| n + cuts.first().copied().unwrap_or(0));
        let take = |i: usize| i % n;
        out.push(Chain {
            segments: (from..to)
                .filter_map(|i| c.segments.get(take(i)).copied())
                .collect(),
            members: (from..to)
                .filter_map(|i| c.members.get(take(i)).copied())
                .collect(),
            closed: true,
        });
    }
    out
}

impl Read {
    /// The least input piece on chain `c`.
    fn least(&self, c: &Chain) -> usize {
        c.members
            .iter()
            .filter_map(|m| self.piece_of.get(m.piece).copied())
            .min()
            .unwrap_or(0)
    }

    /// The input piece of each segment of chain `c`, in the chain's order.
    fn pieces(&self, c: &Chain) -> Vec<usize> {
        c.members
            .iter()
            .map(|m| self.piece_of.get(m.piece).copied().unwrap_or(m.piece))
            .collect()
    }
}

/// Whether the loop of the first piece, run the way that piece runs, turns clockwise.
fn first_runs_clockwise(read: &Read) -> Result<bool, CurveRegionsError> {
    let Some(c) = read.chains.iter().find(|c| {
        c.members
            .iter()
            .any(|m| read.piece_of.get(m.piece) == Some(&0))
    }) else {
        return Ok(false);
    };
    let along = c
        .members
        .iter()
        .find(|m| read.piece_of.get(m.piece) == Some(&0))
        .is_some_and(|m| !m.reversed);
    let ccw = crate::winding::orientation(&c.segments).ok_or(CurveRegionsError::Loop {
        piece: 0,
        cause: PlanarError::Undecided {
            in_loop: crate::LoopId::Outer,
        },
    })?;
    Ok(ccw != along)
}

/// One closed chain checked alone as a region.
struct Lone {
    region: Region,
    /// The input piece of each segment of the region's outer loop.
    pieces: Vec<usize>,
    least: usize,
    area: f64,
}

/// The loops of `read` nested into regions at even depth.
fn nest(read: &Read, res: Resolution) -> Result<Vec<CurveRegion>, CurveRegionsError> {
    // pinched curves let loops meet at their pinches; others are checked as before
    let region = |outer: Vec<Segment>, holes: Vec<Vec<Segment>>| {
        if read.pinched {
            Region::with_pinches(outer, holes, res)
        } else {
            Region::new(outer, holes, res)
        }
    };
    let mut lone = Vec::with_capacity(read.chains.len());
    for c in &read.chains {
        let least = read.least(c);
        let region = Region::new(c.segments.clone(), Vec::new(), res).map_err(|cause| {
            CurveRegionsError::Loop {
                piece: least,
                cause,
            }
        })?;
        let pieces = region.outer().sources().spread(&read.pieces(c));
        let area = region.area();
        lone.push(Lone {
            region,
            pieces,
            least,
            area,
        });
    }
    let n = lone.len();
    // inside[i]: the loops loop i lies inside
    // perf: one Region::new per pair of loops, the square of the loop count (PF1634; a
    // profile has a handful of loops)
    let mut inside: Vec<Vec<usize>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            let (Some(a), Some(b)) = (lone.get(i), lone.get(j)) else {
                continue;
            };
            let (big, small, bi, si) = if a.area >= b.area {
                (a, b, i, j)
            } else {
                (b, a, j, i)
            };
            let hole = small.region.outer().segments().to_vec();
            match region(big.region.outer().segments().to_vec(), vec![hole]) {
                Ok(_) => {
                    if let Some(v) = inside.get_mut(si) {
                        v.push(bi);
                    }
                }
                Err(PlanarError::HoleOutside { .. }) => {}
                Err(PlanarError::Crossing { .. }) => {
                    return Err(CurveRegionsError::Crossing {
                        a: a.least,
                        b: b.least,
                    });
                }
                Err(PlanarError::Touching { .. }) => {
                    return Err(CurveRegionsError::Touching {
                        a: a.least,
                        b: b.least,
                    });
                }
                Err(cause) => {
                    return Err(CurveRegionsError::Nesting {
                        piece: big.least,
                        cause,
                    });
                }
            }
        }
    }
    // the loop directly outside each: the least of those it lies in (inside the others too)
    let parent: Vec<Option<usize>> = inside
        .iter()
        .map(|v| {
            v.iter().copied().min_by(|&p, &q| {
                let area = |k: usize| lone.get(k).map_or(0.0, |l| l.area);
                area(p).total_cmp(&area(q)).then(p.cmp(&q))
            })
        })
        .collect();
    let mut order: Vec<usize> = (0..n)
        .filter(|&i| inside.get(i).is_some_and(|v| v.len() % 2 == 0))
        .collect();
    order.sort_by_key(|&i| lone.get(i).map_or(usize::MAX, |l| l.least));
    let mut out = Vec::with_capacity(order.len());
    for o in order {
        let Some(outer) = lone.get(o) else { continue };
        let holes: Vec<&Lone> = (0..n)
            .filter(|&h| parent.get(h).copied().flatten() == Some(o))
            .filter_map(|h| lone.get(h))
            .collect();
        let region = region(
            outer.region.outer().segments().to_vec(),
            holes
                .iter()
                .map(|h| h.region.outer().segments().to_vec())
                .collect(),
        )
        .map_err(|cause| CurveRegionsError::Nesting {
            piece: outer.least,
            cause,
        })?;
        let own = core::iter::once(region.outer()).chain(region.holes());
        let loops: Vec<Vec<usize>> = own
            .zip(core::iter::once(&outer).chain(&holes))
            .map(|(l, of)| l.sources().spread(&of.pieces))
            .collect();
        let joins = loops.iter().map(|l| joins_of(l)).collect();
        out.push(CurveRegion { region, joins });
    }
    Ok(out)
}

/// For a loop's input pieces in order, whether each segment is a later span of the piece of
/// the segment before it.
fn joins_of(pieces: &[usize]) -> Vec<bool> {
    let n = pieces.len();
    (0..n)
        .map(|i| n > 1 && pieces.get(i) == pieces.get((i + n - 1) % n))
        .collect()
}
