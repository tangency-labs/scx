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
use std::collections::BTreeSet;

use scx_base::union_find;
use scx_curve::plane_of::{PlaneError, plane_of};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::join::join_until;
use crate::pinch::{by_value, in_order, position};
use crate::region::{ENTRIES, Halt, scan};
use crate::{
    Chain, JoinError, LooseFault, NurbsSegmentsError, PlanarError, Region, Segment, SketchPiece,
    SketchProjectionError, nurbs_segments, read_in_plane,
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
    let read = read_all(pieces, &frame, res, false, budget, stop)?;
    let (read, frame) = if first_runs_clockwise(&read)? {
        // the right-hand rule about the first piece's loop: read again in the frame turned
        // over
        // perf: the pieces are read twice where the first loop runs clockwise (reading
        // is linear in the control points, small beside the pairwise loop checks)
        let over = frame.half_turn_about_x();
        (read_all(pieces, &over, res, false, budget, stop)?, over)
    } else {
        (read, frame)
    };
    Ok(CurveRegions {
        frame,
        regions: nest(&read, res, stop, &mut |_| Ok(()))?,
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
    let read = read_in_frame(pieces, frame, res, false, budget, stop)?;
    nest(&read, res, stop, &mut |_| Ok(()))
}

/// [`regions_in_frame`] with every step charged to `budget`, for a caller who only tries whether
/// the pieces bound a region: the regions are the same, or it ends where the budget or `stop` ends
/// it.
///
/// Work: each piece's hull, before it is held against the plane ([`Curve::walk_hull`]), and its
/// reading. Of the pieces' ends, 64 to a unit, each one, and each two that stand near each other:
/// within the zone along x and twice that along y. Then a unit for each two ends that meet, which
/// are as many as the square of the pieces where all start at one point. Then each time a loop is
/// checked, alone and with every other one, a unit for each of its segments, and two for each pair
/// of segments whose boxes meet, which are as many as the square of the segments where long ones
/// run side by side askew. Each step is charged before it is taken, and `stop` is polled with it.
///
/// # Errors
///
/// As [`regions_in_frame`]; [`CurveRegionsError::Projection`] where the budget or the stop ends
/// the checks, at the least piece of the loop being checked.
pub fn regions_in_frame_paid(
    pieces: &[(Curve, Extent1d)],
    frame: &Frame,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveRegion>, CurveRegionsError> {
    let read = read_in_frame(pieces, frame, res, true, budget, stop)?;
    nest(&read, res, stop, &mut |units| {
        stop.check()?;
        Ok(budget.charge(units)?)
    })
}

/// The pieces read into `frame`, each within the zone of its plane.
fn read_in_frame(
    pieces: &[(Curve, Extent1d)],
    frame: &Frame,
    res: Resolution,
    paid: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Read, CurveRegionsError> {
    if pieces.is_empty() {
        return Err(CurveRegionsError::NoPieces);
    }
    let zone = res.zone().mm();
    let z = frame.z().as_vec();
    let o = frame.origin();
    // the hull holds the piece and the height is affine: every hull point within the zone, each
    // with its rounding and its point's error bound
    let farthest = |pts: &[Point3]| {
        pts.iter().fold(0.0_f64, |most, &q| {
            let w = q - o;
            let off = w.dot(z).abs() + gamma(4) * w.length();
            // a height that is not a number stays
            if most.is_nan() || off <= most {
                most
            } else {
                off
            }
        })
    };
    for (index, (curve, e)) in pieces.iter().enumerate() {
        let no_hull = CurveRegionsError::Plane(PlaneError::NoHull { index });
        let (off, err) = if paid {
            let ended = |cause| CurveRegionsError::Projection {
                piece: index,
                cause,
            };
            stop.check().map_err(|why| ended(why.into()))?;
            let (mut off, mut err) = (0.0_f64, 0.0_f64);
            curve
                .walk_hull(e.min(), e.max(), budget, stop, |pts, rounding| {
                    let far = farthest(pts);
                    if !(off.is_nan() || far <= off) {
                        off = far;
                    }
                    err = err.max(rounding);
                    true
                })
                .map_err(|why| match why {
                    CurveError::Exhausted(why) => ended(why.into()),
                    CurveError::Stopped => ended(Stopped.into()),
                    _ => no_hull,
                })?
                .ok_or(no_hull)?;
            (off, err)
        } else {
            let (pts, err) = curve.hull_points(e.min(), e.max()).ok_or(no_hull)?;
            (farthest(&pts), err)
        };
        let bound = (off + 3.0_f64.sqrt() * err) * (1.0 + gamma(2));
        if bound.is_nan() || bound > zone {
            return Err(CurveRegionsError::OffPlane { piece: index });
        }
    }
    read_all(pieces, frame, res, paid, budget, stop)
}

/// The pieces read into a plane: the input piece of each segment, the chains, and whether
/// there is a pinch.
struct Read {
    piece_of: Vec<usize>,
    chains: Vec<Chain>,
    pinched: bool,
}

/// Reads and joins the pieces; the search for pinches and the joining are charged to `budget` where
/// it is `paid`, and poll `stop` either way.
fn read_all(
    pieces: &[(Curve, Extent1d)],
    frame: &Frame,
    res: Resolution,
    paid: bool,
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
    let mut go_on = |units| {
        stop.check()?;
        if paid {
            budget.charge(units)?;
        }
        Ok(())
    };
    let ended = |cause| CurveRegionsError::Projection { piece: 0, cause };
    let pinches = pinch_vertices(&mut segments, &mut piece_of, zone, &mut go_on).map_err(ended)?;
    let joined = join_until(&segments, res, go_on)
        .map_err(ended)?
        .map_err(|e| match e {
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
            .flat_map(|c| cut_at(c, &pinches, || {}))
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

/// A number in the order of [`f64::total_cmp`].
const fn rank(v: f64) -> i64 {
    let bits = v.to_bits().cast_signed();
    bits ^ ((bits >> 63).cast_unsigned() >> 1).cast_signed()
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
///
/// `go_on` is asked for a unit before every [`ENTRIES`] steps, a step being an end taken up or one
/// that it is held against: those before it within the zone along x and no farther than twice that
/// along y. What it gives as an error ends it, with the segments as they were.
pub(crate) fn pinch_vertices<E>(
    segments: &mut Vec<Segment>,
    from: &mut Vec<usize>,
    zone: f64,
    mut go_on: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<Point2>, E> {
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
    // the zone before it
    // perf: one sort of the ends and a sweep over x, those within the zone along it held in the
    // order of y, so an edge that runs along y doesn't hold all its ends against each other; most
    // ends meet one other
    let mut order: Vec<usize> = (0..ends.len()).collect();
    let x = |k: usize| ends.get(k).map_or(0.0, |e| e.p.x);
    order.sort_by(|&a, &b| x(a).total_cmp(&x(b)).then(a.cmp(&b)));
    let mut parent: Vec<usize> = (0..ends.len()).collect();
    let near = |a: &End, b: &End| scx_num::fmath::hypot(b.p.x - a.p.x, b.p.y - a.p.y) <= zone;
    let mut within: BTreeSet<(i64, usize)> = BTreeSet::new();
    let mut oldest = order.iter().copied().peekable();
    let mut granted = 0;
    let mut step = || {
        if granted == 0 {
            go_on(1)?;
            granted = ENTRIES;
        }
        granted -= 1;
        Ok(())
    };
    for &a in &order {
        step()?;
        let Some(ea) = ends.get(a) else {
            continue;
        };
        while let Some(b) = oldest.next_if(|&b| x(a) - x(b) > zone) {
            if let Some(eb) = ends.get(b) {
                within.remove(&(rank(eb.p.y), b));
            }
        }
        // wider than the zone, so that no rounding leaves out an end that `near` takes
        let from = (rank(ea.p.y - 2.0 * zone), 0);
        let to = (rank(ea.p.y + 2.0 * zone), usize::MAX);
        for &(_, b) in within.range(from..=to) {
            step()?;
            if ends.get(b).is_some_and(|eb| near(ea, eb)) {
                union_find::join(&mut parent, a, b);
            }
        }
        within.insert((rank(ea.p.y), a));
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
    made.sort_by(|a, b| in_order(*a, *b));
    Ok(made)
}

/// Chain `c` cut at each of `pinches` it passes more than once: from each pass to the next
/// is a loop of its own. `pinches` are in [`pinch_vertices`]' order. `compared` is told of each
/// two starts held against each other (the tests count them).
fn cut_at(c: Chain, pinches: &[Point2], mut compared: impl FnMut()) -> Vec<Chain> {
    // perf: one sort of the starts, so the passes of a vertex stand together, and one search
    // among the pinches for each vertex passed twice
    let mut starts: Vec<(Point2, usize)> = c.segments.iter().map(Segment::start).zip(0..).collect();
    starts.sort_by(|a, b| {
        compared();
        by_value(a.0, b.0)
    });
    let mut cuts: Vec<usize> = starts
        .chunk_by(|a, b| a.0 == b.0)
        .filter(|at| at.len() > 1)
        .filter(|at| {
            at.first()
                .is_some_and(|&(p, _)| position(pinches, p).is_some())
        })
        .flatten()
        .map(|&(_, i)| i)
        .collect();
    cuts.sort_unstable();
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

/// The loops of `read` nested into regions at even depth. `pay` is asked for the units of each
/// step before it is taken ([`Region::paid`]).
fn nest(
    read: &Read,
    res: Resolution,
    stop: &Stop,
    pay: &mut impl FnMut(u64) -> Result<(), SketchProjectionError>,
) -> Result<Vec<CurveRegion>, CurveRegionsError> {
    let ended = |piece: usize| move |cause| CurveRegionsError::Projection { piece, cause };
    let mut lone = Vec::with_capacity(read.chains.len());
    for c in &read.chains {
        let least = read.least(c);
        pay(scan(c.segments.len())).map_err(ended(least))?;
        let region = Region::paid(c.segments.clone(), Vec::new(), res, false, pay).map_err(
            |halt| match halt {
                Halt::Refused(cause) => CurveRegionsError::Loop {
                    piece: least,
                    cause,
                },
                Halt::Ended(cause) => ended(least)(cause),
            },
        )?;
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
            stop.check().map_err(|why| CurveRegionsError::Projection {
                piece: small.least,
                cause: why.into(),
            })?;
            let (outer, hole) = (
                big.region.outer().segments(),
                small.region.outer().segments(),
            );
            pay(scan(outer.len() + hole.len())).map_err(ended(small.least))?;
            // pinched curves let loops meet at their pinches; others are checked as before
            let (outer, holes) = (outer.to_vec(), vec![hole.to_vec()]);
            let cause = match Region::paid(outer, holes, res, read.pinched, pay) {
                Ok(_) => {
                    if let Some(v) = inside.get_mut(si) {
                        v.push(bi);
                    }
                    continue;
                }
                Err(Halt::Refused(cause)) => cause,
                Err(Halt::Ended(cause)) => return Err(ended(small.least)(cause)),
            };
            let (a, b) = (a.least, b.least);
            match cause {
                PlanarError::HoleOutside { .. } => {}
                PlanarError::Crossing { .. } => return Err(CurveRegionsError::Crossing { a, b }),
                PlanarError::Touching { .. } => return Err(CurveRegionsError::Touching { a, b }),
                cause => {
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
        pay(scan(n)).map_err(ended(outer.least))?;
        let holes: Vec<&Lone> = (0..n)
            .filter(|&h| parent.get(h).copied().flatten() == Some(o))
            .filter_map(|h| lone.get(h))
            .collect();
        let segments = |l: &Lone| l.region.outer().segments().len();
        let all = segments(outer) + holes.iter().map(|h| segments(h)).sum::<usize>();
        pay(scan(all)).map_err(ended(outer.least))?;
        let region = Region::paid(
            outer.region.outer().segments().to_vec(),
            holes
                .iter()
                .map(|h| h.region.outer().segments().to_vec())
                .collect(),
            res,
            read.pinched,
            pay,
        )
        .map_err(|halt| match halt {
            Halt::Refused(cause) => CurveRegionsError::Nesting {
                piece: outer.least,
                cause,
            },
            Halt::Ended(cause) => ended(outer.least)(cause),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::join;
    use scx_curve::Line;

    /// `n` long segments side by side, their ends joined in turn: a simple loop. Every two of
    /// their boxes meet where they run `askew`, and no more than neighbours' where they are level.
    fn long_ones(n: u32, askew: bool) -> Vec<Point2> {
        let l = f64::from(4 * n);
        let mut out = Vec::new();
        for i in 0..n {
            let k = f64::from(i);
            let mut ends = [(k, 2. * k), (l + k, l + 2. * k)];
            if i % 2 == 1 {
                ends.reverse();
            }
            out.extend(ends);
        }
        out.extend([(f64::from(n - 1) - l, 2. * f64::from(n - 1) - l), (-l, -l)]);
        let y = |(x, y)| if askew { y } else { y - x };
        let point = |p: (f64, f64)| Point2::new(p.0, y(p));
        out.into_iter().map(point).collect()
    }

    fn lines(points: &[Point2]) -> Vec<Segment> {
        let next = points.iter().cycle().skip(1);
        let line = |(&start, &end)| Segment::Line { start, end };
        points.iter().zip(next).map(line).collect()
    }

    fn square(x: f64, y: f64, side: f64) -> Vec<Segment> {
        let corners = [(0., 0.), (side, 0.), (side, side), (0., side)];
        lines(&corners.map(|(a, b)| Point2::new(x + a, y + b)))
    }

    /// The loops as the reading gives them.
    fn read_of(loops: &[Vec<Segment>], pinched: bool) -> Read {
        let chains = loops
            .iter()
            .map(|l| join(l, Resolution::default()).unwrap());
        Read {
            piece_of: (0..loops.iter().map(Vec::len).sum()).collect(),
            chains: chains.flat_map(|j| j.chains).collect(),
            pinched,
        }
    }

    /// The pairs of a loop's boxes are paid for as they are found, not once all of them are held:
    /// a grant or a stop that ends among them ends the loop there.
    #[test]
    fn the_pairs_of_a_loop_are_paid_for_as_they_are_found() {
        let res = Resolution::default();
        // On `most` asks: whether there is a region, and how often it was asked.
        let on = |n: u32, askew: bool, most: u64| {
            let mut asked = 0;
            let mut pay = |_| {
                asked += 1;
                if asked > most { Err(()) } else { Ok(()) }
            };
            let outer = lines(&long_ones(n, askew));
            let made = Region::paid(outer, Vec::new(), res, false, &mut pay);
            assert!(!matches!(made, Err(Halt::Refused(_))), "{made:?}");
            (made.is_ok(), asked)
        };
        let mut before = 0;
        for n in [64, 128] {
            let pairs = u64::from(n * (n - 1) / 2);
            let ((made, all), (level, few)) = (on(n, true, u64::MAX), on(n, false, u64::MAX));
            assert!(made && level);
            assert!(all > 2 * pairs && few < pairs, "{n}: {all}, {few}");
            // Before the first is checked every pair is found: these end among those found.
            let own = u64::from(2 * n + 2);
            for most in [own + pairs / 4, own + pairs / 2, pairs] {
                assert_eq!(on(n, true, most), (false, most + 1), "{n}");
            }
            assert!(!on(n, true, all - 1).0 && on(n, true, all).0);
            assert!(before == 0 || all > 3 * before, "{n}: {before}, {all}");
            before = all;
        }
    }

    /// Each time a loop is checked, alone, with every other one and with its holes, is paid for:
    /// it ends at whichever step is not granted, and at a late stop as one that was cancelled.
    #[test]
    fn every_check_of_the_loops_ends_where_it_is_not_paid_for() {
        let res = Resolution::default();
        let far = square(-200., -200., 500.);
        let apart = [
            far.clone(),
            lines(&long_ones(8, true)),
            square(-150., -150., 5.),
        ];
        // The second and the third each meet the first at a corner of theirs on its side.
        let tilted = |y: f64| {
            let corners = [(-200., y), (-190., y - 5.), (-180., y), (-190., y + 5.)];
            lines(&corners.map(|(a, b)| Point2::new(a, b)))
        };
        let mut cut = vec![Point2::new(-200., 60.), Point2::new(-200., 20.)];
        cut.extend(
            [(-200., -200.), (300., -200.), (300., 300.), (-200., 300.)]
                .map(|(a, b)| Point2::new(a, b)),
        );
        let meeting = [lines(&cut), tilted(20.), tilted(60.)];
        for (loops, pinched) in [(&apart, false), (&meeting, true)] {
            let read = read_of(loops, pinched);
            let free = nest(&read, res, &Stop::new(), &mut |_| Ok(())).unwrap();
            assert_eq!(free.len(), 1);
            assert_eq!(free[0].region.pinches().len(), if pinched { 2 } else { 0 });
            // Stopped at ask `at`.
            let until = |at: usize| {
                let (stop, mut asked) = (Stop::new(), 0);
                let made = nest(&read, res, &Stop::new(), &mut |_| {
                    asked += 1;
                    if asked == at {
                        stop.set();
                    }
                    Ok(stop.check()?)
                });
                (made, asked)
            };
            let (made, all) = until(usize::MAX);
            assert_eq!(format!("{made:?}"), format!("{:?}", Ok::<_, ()>(&free)));
            assert!(all > 100, "{all}");
            for at in 1..=all {
                let (made, asked) = until(at);
                assert_eq!(
                    (made.unwrap_err().kind(), asked),
                    (ErrorKind::Cancelled, at)
                );
            }
        }
    }

    /// The caller who pays gets the regions of one who does not, or nothing.
    #[test]
    fn a_paid_region_is_the_same_or_none() {
        let res = Resolution::default();
        let pieces = drawn(&long_ones(32, true));
        let on = |limit: u64, paid: bool| {
            let regions = if paid {
                regions_in_frame_paid
            } else {
                regions_in_frame
            };
            let mut budget = Budget::new(limit);
            let made = regions(&pieces, &Frame::WORLD, res, &mut budget, &Stop::new());
            (made, budget.used())
        };
        let ((free, reading), (made, price)) = (on(u64::MAX, false), on(u64::MAX, true));
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(format!("{made:?}"), format!("{free:?}"));
        let pairs = 32 * 31 / 2;
        assert!(price > reading + 2 * pairs, "{reading}, {price}");
        // The other's price is the reading alone, as before.
        assert!(on(reading, false).0.is_ok() && on(price, true).0.is_ok());
        for limit in [reading, reading + pairs, price - 1] {
            let (made, used) = on(limit, true);
            assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{limit}");
            assert!(used > limit);
        }
    }

    /// Ends that all meet at one point are as many pairs as their square: each is asked for before
    /// it is kept, and the joining ends where one is not granted.
    #[test]
    fn the_ends_at_one_point_are_paid_for_as_they_are_found() {
        let res = Resolution::default();
        let on = |n: u32, most: u64| {
            let mut asked = 0;
            let joined = join_until(&lines(&fan(n)), res, |_| {
                asked += 1;
                if asked > most { Err(()) } else { Ok(()) }
            });
            (joined.map(|j| j.unwrap().joins.len()), asked)
        };
        for n in [50, 100] {
            // Two ends of each of the `n` loops; the two of one piece are never one pair.
            let pairs = u64::from(n * (2 * n - 1));
            let (joined, all) = on(n, u64::MAX);
            assert_eq!(joined, Ok(3 * n as usize), "{n}");
            assert!(
                (pairs..pairs + 60 * u64::from(n)).contains(&all),
                "{n}: {all}"
            );
            for most in [0, pairs / 2, all - 1] {
                assert_eq!(on(n, most), (Err(()), most + 1), "{n}");
            }
        }
    }

    /// A chain is cut at each vertex it passes again, however many there are, without holding
    /// every start against every other.
    #[test]
    fn a_chain_with_many_repeated_joints_is_cut_once_through() {
        let mut before = 0;
        for n in [500_u32, 1_000] {
            // `n` triangles from one vertex, and then `n` vertices that are each passed twice.
            let o = Point2::new(0., 0.);
            let mut fan = Vec::new();
            for i in 0..n {
                let k = f64::from(i) + 1.;
                // The zeros of one vertex may differ in sign.
                let o = if i % 2 == 0 { o } else { Point2::new(-0., 0.) };
                fan.extend([o, Point2::new(k, 1.), Point2::new(k, 2.)]);
            }
            let row = (0..2 * n)
                .map(|i| Point2::new(f64::from(i % n), 7.))
                .collect();
            let row: Vec<Point2> = row;
            for (points, pinches, loops, each) in [
                (fan, vec![o], n, 3),
                (row.clone(), row[..n as usize].to_vec(), 2 * n, 1),
                // Passed twice, yet no pinch.
                (row, Vec::new(), 1, 2 * n),
            ] {
                let segments = lines(&points);
                let members = (0..segments.len())
                    .map(|piece| crate::Member {
                        piece,
                        reversed: false,
                    })
                    .collect();
                let whole = Chain {
                    segments,
                    members,
                    closed: true,
                };
                let mut compared = 0_u64;
                let cut = cut_at(whole.clone(), &pinches, || compared += 1);
                assert_eq!(cut.len(), loops as usize);
                assert!(cut.iter().all(|c| c.segments.len() == each as usize));
                let again: Vec<Segment> = cut.into_iter().flat_map(|c| c.segments).collect();
                assert_eq!(again, whole.segments);
                // A sort's share of the starts, not their square.
                assert!(compared < 20 * points.len() as u64, "{n}: {compared}");
                before += compared;
            }
        }
        assert!(before > 0);
    }

    /// A rectangle whose sides along y, or `turned` ones, are `n` lines each.
    fn split_sides(n: u32, turned: bool) -> Vec<Point2> {
        let up = (0..=n).map(|i| (10., f64::from(i)));
        let down = (0..=n).rev().map(|i| (0., f64::from(i)));
        let at = |(x, y): (f64, f64)| {
            let turned_by = (0.6 * x - 0.8 * y, 0.8 * x + 0.6 * y);
            let (x, y) = if turned { turned_by } else { (x, y) };
            Point2::new(x, y)
        };
        down.chain(up).map(at).collect()
    }

    /// `n` triangles that start at one point.
    fn fan(n: u32) -> Vec<Point2> {
        let corners = (0..n).flat_map(|i| {
            let k = 10. * f64::from(i) + 10.;
            [(0., 0.), (k, 1.), (k, 2.)]
        });
        corners.map(|(x, y)| Point2::new(x, y)).collect()
    }

    /// Each step of the search for pinches is granted before it is taken: the ends in one column
    /// are not held against each other where they stand apart, and those at one point are.
    #[test]
    fn the_ends_in_one_column_are_paid_for_and_only_the_near_ones_compared() {
        // On `most` asks: the pinches, and how often it was asked.
        let on = |points: &[Point2], most: u64| {
            let given = lines(points);
            let mut segments = given.clone();
            let mut from: Vec<usize> = (0..given.len()).collect();
            let mut asked = 0;
            let made = pinch_vertices(&mut segments, &mut from, 1e-5, |units| {
                assert_eq!(units, 1);
                asked += 1;
                if asked > most { Err(()) } else { Ok(()) }
            });
            assert!(made.is_ok() || segments == given);
            (made.map(|m| m.len()), asked)
        };
        let units = |steps: u64| steps.div_ceil(ENTRIES as u64);
        for n in [512, 2_048] {
            // Two ends to a line, and two lines' ends at each corner.
            let lines = u64::from(2 * n + 2);
            for turned in [false, true] {
                assert_eq!(
                    on(&split_sides(n, turned), u64::MAX),
                    (Ok(0), units(3 * lines))
                );
            }
        }
        for n in [64, 128] {
            // Every end but the first is held against those before it at its corner.
            let ends = u64::from(2 * n);
            let all = units(3 * ends + ends * (ends - 1) / 2 + ends);
            assert_eq!(on(&fan(n), u64::MAX), (Ok(1), all));
            for most in [0, 1, all / 2, all - 1] {
                assert_eq!(on(&fan(n), most), (Err(()), most + 1), "{n}");
            }
        }
    }

    fn drawn(points: &[Point2]) -> Vec<(Curve, Extent1d)> {
        let at = |p: Point2| Point3::new(p.x, p.y, 0.);
        let line = |s: &Segment| Line::through(at(s.start()), at(s.end())).unwrap();
        let unit = Extent1d::new(0., 1.).unwrap();
        lines(points)
            .iter()
            .map(|s| (Curve::Line(line(s)), unit))
            .collect()
    }

    /// Whether each of `pieces` is on the plane and what it reads as is all that is paid: what the
    /// search for pinches begins on.
    fn read_price(pieces: &[(Curve, Extent1d)]) -> u64 {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (c, e) in pieces {
            let walked = c.walk_hull(e.min(), e.max(), &mut budget, &stop, |_, _| true);
            assert_eq!(walked.unwrap(), Some(true));
            read_in_plane(c, *e, &Frame::WORLD, 1e-5, &mut budget, &stop).unwrap();
        }
        budget.used()
    }

    /// A budget that is spent by the reading leaves nothing for the search for pinches: it ends at
    /// its first step, and in the middle of it on half of its price.
    #[test]
    fn a_budget_ends_in_the_search_for_pinches() {
        let on = |pieces: &[(Curve, Extent1d)], limit: u64| {
            let (res, mut budget) = (Resolution::default(), Budget::new(limit));
            let made = regions_in_frame_paid(pieces, &Frame::WORLD, res, &mut budget, &Stop::new());
            (made.map(|m| m.len()).map_err(|e| e.kind()), budget.used())
        };
        for turned in [false, true] {
            let pieces = drawn(&split_sides(512, turned));
            let read = read_price(&pieces);
            assert_eq!(on(&pieces, u64::MAX).0, Ok(1));
            for limit in [read, read + 20] {
                assert_eq!(on(&pieces, limit), (Err(ErrorKind::Exhausted), limit + 1));
            }
        }
    }

    /// The plane is asked about piece by piece, each paid for before its hull is made: a piece off
    /// it at the end is not found on nothing, nor once stopped; a long spline ends in its middle.
    #[test]
    fn the_first_check_of_the_plane_is_paid_for() {
        const N: usize = 5_000;
        let mut pieces = drawn(&split_sides(2_048, false));
        let last = pieces.len() - 1;
        let lifted = Line::through(Point3::new(0., 5., 1.), Point3::new(1., 5., 1.)).unwrap();
        pieces[last].0 = Curve::Line(lifted);
        let points = (0..N).map(|i| [i as f64, (i % 7) as f64, 0.]).collect();
        let mut knots = vec![0.; 4];
        knots.extend((1..N - 3).map(|i| i as f64));
        knots.extend([(N - 3) as f64; 4]);
        let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
        let long = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let over = Extent1d::new(0., (N - 3) as f64).unwrap();
        let long = [(Curve::Nurbs(long.into()), over)];
        let on = |pieces: &[(Curve, Extent1d)], limit: u64, stopped: bool| {
            let (stop, mut budget) = (Stop::new(), Budget::new(limit));
            if stopped {
                stop.set();
            }
            let res = Resolution::default();
            let why = regions_in_frame_paid(pieces, &Frame::WORLD, res, &mut budget, &stop);
            (why.unwrap_err(), budget.used())
        };
        for pieces in [&pieces[..], &long] {
            let (why, used) = on(pieces, u64::MAX, true);
            assert_eq!((why.kind(), used), (ErrorKind::Cancelled, 0));
            let (why, used) = on(pieces, 0, false);
            assert_eq!(why.kind(), ErrorKind::Exhausted);
            assert!(matches!(
                why,
                CurveRegionsError::Projection { piece: 0, .. }
            ));
            assert!(used > 0);
        }
        // Three units to a line: one for its piece, two before its ends are listed.
        let all = 3 * pieces.len() as u64;
        let off = CurveRegionsError::OffPlane { piece: last };
        assert_eq!(on(&pieces, all, false), (off, all));
        for piece in [0, 1, last / 2, last] {
            let (why, used) = on(&pieces, 3 * piece as u64 + 2, false);
            assert!(
                matches!(why, CurveRegionsError::Projection { piece: p, .. } if p == piece),
                "{piece}: {why:?}"
            );
            assert_eq!(used, 3 * piece as u64 + 3);
        }
        // The spline's cuts, and then its pieces one by one.
        let (why, used) = on(&long, 5_500, false);
        assert_eq!((why.kind(), used), (ErrorKind::Exhausted, 5_501));
    }
}
