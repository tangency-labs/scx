// Written for solidcorex. Apache-2.0.
//! Sizes (row `BL17`; research 80 §2.7): what an ask names, and the blend definition's
//! [`scx_surface::blend::Size`] it becomes at an edge.
//!
//! An ask's [`Size`] is what the caller means: a ball's radius, a chord's width, or a
//! chamfer's distances back from the edge. The definition keeps what the station solves
//! for: how far the point whose feet are the rails stands off each support. A ball stands
//! off both by its radius ([`scx_surface::blend::Size::Constant`]), and a chamfer of
//! unequal setbacks by two offsets ([`scx_surface::blend::Size::Offsets`], a chord only).
//!
//! **A chamfer's offsets.** In the plane square to the edge the supports meet at the wedge
//! angle `a`, the angle of the wedge the ball sits in. A point `r1` off support 1 and `r2`
//! off support 2 has its feet at the setbacks
//!
//! ```text
//! d1 = (r2 + r1 cos a) / sin a,   d2 = (r1 + r2 cos a) / sin a
//! ```
//!
//! along supports 1 and 2 (the two right triangles of the edge, the point and its feet), so
//! `r1 = (d2 - d1 cos a) / sin a` and `r2 = (d1 - d2 cos a) / sin a`. An offset that is not
//! positive puts the point past a support; a chord needs only its feet, which positive setbacks
//! keep apart on their supports (row `PF1864`), and a conic the tangents there too (row
//! `PF4358`), so only a point on a support folds it ([`SizeError::Folds`]).
//! A distance `d` along support 1 and the chamfer's angle `θ` to it set
//! `d2 = d sin θ / sin(a + θ)` (the triangle of the edge and the two feet, by the law of
//! sines), with `a + θ < π` ([`SizeError::AngleTooLarge`]). Equal setbacks `d` are a ball's
//! chord: the radius `d tan(a/2)` twice.
//!
//! The wedge is read once for the chain, as the pin reads it: at its planar anchor where it
//! has one, else the narrowest at its edges' middles (80 "`BL54` as built"). Where the supports have an
//! analytic class (two planes, a plane square to a cylinder's or cone's axis, coaxial pairs:
//! the definition's `exact()`) it is the same all along, and so are the setbacks: the
//! middle's offsets are the chamfer, and its closed form stays. Elsewhere the wedge varies,
//! and the chamfer still keeps those offsets, the pin's fixed-offset chamfer: its setbacks are
//! the asked ones only where the wedge is the one read, and follow the wedge elsewhere (a
//! mitred elbow's half, row `PF3171`: 2.5 at its middle, falling to nothing at the tangent
//! points, where no chord of a ball holds a setback). Only in the pin's stationwise case (the
//! chain's planar wedges conflict and the setbacks are equal, 80 "`BL54c` as built") does a
//! chamfer of distances hold its setbacks at every station ([`DefSize::Setbacks`], the 80
//! `BL17c` write-up): each foot lies its distance back from the edge along its support's
//! tangent plane, square to the spine, read in the plane of the two feet's normals. A
//! distance and angle is converted at the middle: by the wedge where
//! both supports' sections square to the edge are lines, and beside a curved face by the
//! true chamfer's feet, its line ending on that face (row `BL30`, `crate::angle`). One whose feet
//! stand past those faces is asked by its two distances (row `PF9530`, `crate::angle_feet`).
//!
//! A chamfer is a chord, or a conic tangent to both faces at its feet (row `PF1391`, the
//! pin's two-distance fillet: [`crate::two_distance_conic`]); asked with another section it
//! is refused ([`SizeError::ChamferNeedsChord`]), never quietly rounded.
//!
//! **A chamfer by a radius** (row `PF11637`): [`Size::Radius`] with [`Section::Chord`] has the
//! edges a round of that radius has on the same edges. At every station the ball of radius `r`
//! touches both faces and the chamfer is the straight line between its two feet, so its width
//! follows the wedge as the round's does: `r / tan(a/2)` back from an edge of wedge `a` between
//! two planes, `r` on a square edge. There it is the chamfer of that equal distance; where the
//! wedge changes along the edge it is not, as a [`Chamfer::Equal`] keeps its distance. It is the
//! one ask for such a chamfer: it names no face, every refusal speaks of the radius, and a size
//! one names as fitting is a radius. A [`Size::Law`] of [`Measure::Radius`] with a
//! [`Section::Chord`] means the same with a radius that varies: the chord across the feet of the
//! ball the law gives at each station.
//!
//! **A lead-in by the circle it touches** ([`Size::Touches`]): a lead-in starts farther back than the
//! circular round whose middle it shares, by the factor `1 + 0.91 L` of its length `L`
//! ([`scx_surface::blend::LeadIn::reach`]) at every wedge. So the ball whose feet its rails are is
//! that much larger than the circle, and the ask becomes that ball's ([`Size::Radius`]) where the
//! blend begins (`crate::touching`). No other section shares its middle with a circle of a radius in
//! one ratio to its ball at every wedge, and any other is [`SizeError::TouchesNeedsLeadIn`].
//!
//! **A chamfer by its offsets** ([`Chamfer::Offsets`], row `PF1289`: the pin's constant
//! round with a second radius, the fork's `pOptSecondRadii`, f653ac9): the point whose feet
//! are the rails stands `first` off the face `along` and `second` off the other, at every
//! station ([`DefSize::Offsets`], no wedge conversion and no held setbacks). It takes only a
//! [`Section::Chord`]: the pin builds a second radius soundly only so; its circular section
//! with two radii moves an arc's ends onto the feet (docs/12
//! `constant-round-second-radius-arc-patched`) and its conic is refused, so here any other
//! section is [`SizeError::OffsetsNeedChord`].
//!
//! **A law** ([`EdgeLaw`], the 80 `BL17b` write-up) is a radius or chord width varying along
//! one edge: polynomial pieces in Bernstein form, the first value at the vertex `from` and
//! the last at the edge's other vertex. One piece is [`EdgeLaw::new`]; a B-spline
//! ([`EdgeLaw::bspline`], row `PT200`) has a piece per knot span, each over its share of
//! the edge's length (row `PF5833`; of its parameter where [`EdgeLaw::reads_length`] says so).
//! The blend cuts the edge at the breaks (`crate::law_split`), and
//! on each piece of the edge the law's piece becomes the definition's
//! [`scx_surface::blend::Law`] over the edge's parameter, read through the edge's arc-length
//! map ([`EdgeLaw::on`]), and the station
//! reads it at every point, so every certificate holds the varying size. The trace reaches by
//! the top of the law's certified range over the edge, refuses a law whose range there is
//! not above zero ([`SizeError::LawNotPositive`]), and past an open end marches no further
//! than the law stays, certified, above half its least value on the edge. A law that is zero
//! at an end of its chain ([`EdgeLaw::zero_end`], row `PF535`) is marched to that end, where
//! the rails meet on the vertex and the round closes to a point.

use core::f64::consts::PI;
use core::fmt;
use std::sync::Arc;

use scx_brep::op::LawUnmapped;
use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_surface::blend::{
    ArcLengthMap, Fullness, LAW_RUN_ON, LAW_VALUES, Law, LawError, LawRound, Measure, Section,
    Size as DefSize, Unmapped,
};

/// The size an ask names (module docs).
///
/// A law is shared (`Arc`), so a constant size carries no law storage and cloning a size
/// never copies the pieces.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Size {
    /// A ball of this radius: the round's size, or with [`Section::Chord`] a **chamfer by a
    /// radius**, the chord across the ball's feet, whose edges are the round's (module docs, row
    /// `PF11637`).
    Radius(Length),
    /// The circle of this radius, whose middle a **lead-in** touches
    /// ([`Fullness::LeadIn`](scx_surface::blend::Fullness::LeadIn), the one section it is asked
    /// with): between two flat faces the circular round of that radius on the same edge and the
    /// lead-in pass through one middle, and so they do along the rim of a cylinder or a cone.
    /// Beside a face that bends across the round it is refused
    /// ([`SizeError::LeadInBesideBend`]). The blend and its plan read it as the ball whose feet the
    /// rails are, a larger one ([`LeadIn::ball`](scx_surface::blend::LeadIn::ball)); that one is the
    /// size of the definition the made face keeps. A size a refusal names for an asked edge is the
    /// circle's; for an edge made on the way it is where all the asks have one circle and one
    /// length, and among unlike asks none that fits is named.
    Touches(Length),
    /// The distance between the two feet, the same at every station; the radius follows
    /// from the wedge.
    ChordWidth(Length),
    /// A chamfer's distances back from the edge (a [`Section::Chord`], or a
    /// [`Section::Conic`] tangent to both faces at the feet, row `PF1391`).
    Chamfer(Chamfer),
    /// A radius or chord width varying along the edge (module docs).
    Law(Arc<EdgeLaw>),
}

/// The most control values a B-spline [`EdgeLaw`] takes: the pin's `MAX_LAW_RADII`
/// (`solidcore_ops::blend`, its `law_ok`), so up to 99 polynomial pieces at degree one.
pub const LAW_VALUES_MAX: usize = 100;

/// Two slopes at a break differ, and the law has a corner there, past this share of their
/// size: the pin's `corner_parameters` test, `|dl - dr| > 1e-12 (1 + |dl| + |dr|)`.
const CORNER_SHARE: f64 = 1e-12;

/// A radius or chord width varying along an edge, or a tangent chain of edges, from its
/// vertex `from` to the far end (module docs): one or more polynomial pieces in Bernstein
/// form, each over its own part of the run.
///
/// The pieces, breaks and places are held on the heap, sized to the law (up to
/// [`LAW_VALUES_MAX`] values), so a one-piece law is as small as a long one and
/// [`Size::Law`] shares it behind an `Arc`.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeLaw {
    measure: Measure,
    round: LawRound,
    /// Each piece's Bernstein values, the first `count` of each row used.
    values: Box<[[f64; LAW_VALUES]]>,
    count: usize,
    /// Where the pieces meet, `0` and `1` included: one more than the pieces.
    breaks: Box<[f64]>,
    from: VertexId,
    place: Vec<Place>,
}

/// Where a law is placed on one edge ([`EdgeLaw::placed`]): the edge parameters at which the
/// edge's curve, carried on linearly, would be at fractions `0` and `1` of the law, and the
/// arc-length map the edge reads them through.
#[derive(Debug, Clone, PartialEq)]
struct Place {
    edge: EdgeId,
    at: [f64; 2],
    along: Along,
    /// The law's piece the edge lies on, where the blend's cut decided it.
    piece: Option<usize>,
}

/// The arc-length map a placed edge reads its law through (row `PF5833`).
#[derive(Debug, Clone, PartialEq)]
enum Along {
    /// The edge's own, made from its curve over its own interval when the law is read
    /// ([`EdgeLaw::on`]).
    Own,
    /// The map of the original edge this one was cut from (or `None`, the original
    /// edge's parameter already running with its length): kept across cuts, so a piece
    /// reads its parent's map and is never normalised afresh.
    Kept(Option<Arc<ArcLengthMap>>),
}

impl EdgeLaw {
    /// The law of `measure` asking for `round` ([`LawRound`]), one polynomial piece with
    /// Bernstein values `values` (two to four), the first at vertex `from`.
    ///
    /// # Errors
    ///
    /// [`SizeError::Law`] for values a [`Law`] does not take.
    pub fn new(
        measure: Measure,
        round: LawRound,
        values: &[Length],
        from: VertexId,
    ) -> Result<Self, SizeError> {
        let mm: Vec<f64> = values.iter().map(|l| l.mm()).collect();
        let mut out = Self {
            measure,
            round,
            values: Box::new([[0.0; LAW_VALUES]]),
            count: mm.len(),
            breaks: Box::new([0.0, 1.0]),
            from,
            place: Vec::new(),
        };
        out.put(0, &mm)?;
        Ok(out)
    }

    /// The B-spline law of `measure` asking for `round` ([`LawRound`]): degree `degree` (one
    /// to three), clamped `knots` (nondecreasing, the first and last `degree + 1` each equal,
    /// no interior knot repeated more than `degree` times; an end knot repeated more often goes,
    /// with the control value it leaves without effect) and control values `values`, the
    /// first at vertex `from` and the knots' range mapped onto the edge, or the chain of edges,
    /// evenly along its length (row `PF5833`; along an edge with a corner of the law inside it,
    /// or whose length cannot be measured, evenly in the edge's parameter:
    /// [`EdgeLaw::reads_length`]). Its pieces are its knot spans, each a polynomial in Bernstein form (Bézier
    /// extraction by knot insertion, Boehm); a knot repeated `degree` times is a corner. A
    /// law of one span, or whose pieces lie on one line, is [`EdgeLaw::new`]'s.
    ///
    /// # Errors
    ///
    /// [`SizeError::LawKnots`] for a degree, knot count or knot vector not as above,
    /// [`SizeError::LawValues`] for more than [`LAW_VALUES_MAX`] values, [`SizeError::Law`]
    /// for a piece's values a [`Law`] does not take (one below zero, or a piece of all zeros), and
    /// [`SizeError::LawPinched`] for a zero strictly inside the edge.
    pub fn bspline(
        measure: Measure,
        round: LawRound,
        degree: usize,
        knots: &[f64],
        values: &[Length],
        from: VertexId,
    ) -> Result<Self, SizeError> {
        let p = degree;
        let bad = SizeError::LawKnots {
            degree,
            knots: knots.len(),
            values: values.len(),
        };
        // the degree before anything counts with it
        if !(1..LAW_VALUES).contains(&p) {
            return Err(bad);
        }
        let (knots, values) = without_idle_ends(p, knots, values);
        if knots.len() != values.len() + p + 1 {
            return Err(bad);
        }
        // the pin's count bound, `law_ok`'s `2..=MAX_LAW_RADII` (two or fewer values with
        // the knots above are not clamped, so `LawKnots` already refuses them)
        if values.len() > LAW_VALUES_MAX {
            return Err(SizeError::LawValues {
                values: values.len(),
            });
        }
        let (Some(&u0), Some(&u1)) = (knots.first(), knots.last()) else {
            return Err(bad);
        };
        let clamped = knots.iter().take(p + 1).all(|&k| k == u0)
            && knots.iter().rev().take(p + 1).all(|&k| k == u1);
        let sorted = knots.windows(2).all(|w| matches!(w, [a, b] if a <= b));
        if !(clamped && sorted && u0.is_finite() && u1.is_finite() && u0 < u1) {
            return Err(bad);
        }
        // the distinct interior knots, each with its multiplicity
        let mut interior: Vec<(f64, usize)> = Vec::new();
        for &k in knots.iter().filter(|&&k| k > u0 && k < u1) {
            match interior.last_mut() {
                Some((u, m)) if *u == k => *m += 1,
                _ => interior.push((k, 1)),
            }
        }
        if interior.iter().any(|&(_, m)| m > p) {
            return Err(bad);
        }
        let pieces = interior.len() + 1;
        // each interior knot raised to multiplicity `p`: the control values are then the
        // pieces' Bernstein values, neighbours sharing their end value
        let mut u = knots.to_vec();
        let mut pts: Vec<f64> = values.iter().map(|l| l.mm()).collect();
        for &(k, m) in &interior {
            for _ in m..p {
                insert_knot(&mut u, &mut pts, p, k);
            }
        }
        let breaks: Vec<f64> = std::iter::once(0.0)
            .chain(interior.iter().map(|&(k, _)| (k - u0) / (u1 - u0)))
            .chain(std::iter::once(1.0))
            .collect();
        let mut out = Self {
            measure,
            round,
            values: vec![[0.0; LAW_VALUES]; pieces].into_boxed_slice(),
            count: p + 1,
            breaks: breaks.into_boxed_slice(),
            from,
            place: Vec::new(),
        };
        for j in 0..pieces {
            let piece = pts.get(j * p..=j * p + p).ok_or(bad)?.to_vec();
            out.put(j, &piece)?;
        }
        // zero is a pin's allowed end radius, and a pinch only strictly inside the edge
        if let Some(at) = (1..pieces).find(|&j| out.values(j).first() == Some(&0.0)) {
            return Err(SizeError::LawPinched { at });
        }
        // pieces on one line are the one line: a single piece, so the edge is not cut
        if pieces > 1 && out.is_line() {
            let ends = [pts.first(), pts.last()];
            if let [Some(&a), Some(&b)] = ends {
                return Self::new(
                    measure,
                    round,
                    &[Length::from_mm(a), Length::from_mm(b)],
                    from,
                );
            }
        }
        Ok(out)
    }

    /// Whether every piece is linear and no break is a corner: the law is one line.
    fn is_line(&self) -> bool {
        let straight = |v: &[f64]| match (v.first(), v.last()) {
            (Some(&a), Some(&b)) => {
                let n = v.len().saturating_sub(1).max(1) as f64;
                v.iter().enumerate().all(|(i, &x)| {
                    let on = a + (b - a) * i as f64 / n;
                    (x - on).abs() <= CORNER_SHARE * (1.0 + a.abs() + b.abs())
                })
            }
            _ => false,
        };
        (0..self.pieces()).all(|j| straight(self.values(j)))
            && (1..self.pieces()).all(|j| !self.corner(j))
    }

    /// Sets piece `j`'s values, checked as a [`Law`]'s.
    fn put(&mut self, j: usize, mm: &[f64]) -> Result<(), SizeError> {
        let law = Law::new(self.measure, self.round, mm, 0.0, 1.0)
            .map_err(|cause| SizeError::Law { cause })?;
        if let Some(row) = self.values.get_mut(j) {
            for (slot, x) in row.iter_mut().zip(law.values()) {
                *slot = *x;
            }
        }
        Ok(())
    }

    /// What it measures.
    #[must_use]
    pub const fn measure(&self) -> Measure {
        self.measure
    }

    /// Which round it asks for.
    #[must_use]
    pub const fn round(&self) -> LawRound {
        self.round
    }

    /// How many polynomial pieces it has.
    #[must_use]
    pub fn pieces(&self) -> usize {
        self.values.len()
    }

    /// Piece `j`'s Bernstein values, millimetres (empty past the last piece).
    #[must_use]
    pub fn values(&self, j: usize) -> &[f64] {
        self.values
            .get(j)
            .and_then(|v| v.get(..self.count))
            .unwrap_or(&[])
    }

    /// Where the pieces meet, as fractions of the run from `from` (`0` and `1` at the ends
    /// included): piece `j` runs from `breaks()[j]` to `breaks()[j + 1]`. A fraction is of the
    /// length of the edge, or of the chain of edges; inside an edge whose part of the law does
    /// not read its length ([`EdgeLaw::reads_length`]), of that edge's parameter over its share.
    #[must_use]
    pub fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    /// Piece `j`'s Bernstein values on the stretch `[a, b]` of the law, millimetres, each
    /// enclosed with its rounding; the polynomial is read on where the stretch leaves the piece.
    fn on_stretch(&self, j: usize, [a, b]: [f64; 2]) -> Option<Vec<Ivl>> {
        let (b0, b1) = (*self.breaks.get(j)?, *self.breaks.get(j + 1)?);
        let width = Ivl::from(b1) - Ivl::from(b0);
        let [xa, xb] = [a, b].map(|s| (Ivl::from(s) - Ivl::from(b0)) / width);
        let n = self.values(j).len();
        // value `k` is the blossom at `n - 1 - k` copies of `a` and `k` of `b`
        (0..n)
            .map(|k| {
                let mut row: Vec<Ivl> = self.values(j).iter().map(|&v| Ivl::from(v)).collect();
                for step in 1..n {
                    let x = if step <= k { xb } else { xa };
                    row = row
                        .windows(2)
                        .filter_map(|w| Some((Ivl::from(1.0) - x) * *w.first()? + x * *w.get(1)?))
                        .collect();
                }
                row.first().copied()
            })
            .collect()
    }

    /// Whether piece `j` may stand for the whole law over the shares `[lo, hi]`: past each of
    /// its own ends the stretch is within a rounding of a chain's shares ([`BREAK_SLACK`]), and
    /// everywhere on it `j` read on differs from the law's own piece there by no more than
    /// [`EdgeLaw::snap`]. That is bounded over the whole stretch, not read at its end: by the
    /// Bernstein values of the two polynomials' difference, their rounding included, and against
    /// `j` itself for every piece passed over, so that several short pieces cannot add up. A law
    /// that falls to zero there (within the same allowance) is never passed over: its round
    /// closes to a point.
    fn holds(&self, j: usize, [lo, hi]: [f64; 2]) -> bool {
        let (Some(&b0), Some(&b1)) = (self.breaks.get(j), self.breaks.get(j + 1)) else {
            return false;
        };
        let snap = self.snap();
        (0..self.pieces()).filter(|&i| i != j).all(|i| {
            let (Some(&p), Some(&q)) = (self.breaks.get(i), self.breaks.get(i + 1)) else {
                return false;
            };
            let (a, b) = (p.max(lo), q.min(hi));
            if a >= b {
                return true;
            }
            let near = if i < j { b0 - a } else { b - b1 } <= BREAK_SLACK;
            near && self
                .on_stretch(i, [a, b])
                .zip(self.on_stretch(j, [a, b]))
                .is_some_and(|(own, read)| {
                    own.iter().all(|v| v.lo > snap)
                        && own.iter().zip(&read).all(|(&v, &r)| (v - r).mag() <= snap)
                })
        })
    }

    /// The most a radius may change where a break is taken as an edge's end, millimetres:
    /// [`SNAP_SHARE`] of the law's largest value, and never more than [`SNAP_MM`].
    fn snap(&self) -> f64 {
        (SNAP_SHARE * self.largest()).min(SNAP_MM)
    }

    /// The piece an edge's share `[lo, hi]` of the law starts on, and the inner breaks that lie
    /// inside the share. A break at one of the share's ends is that end, and so is one within a
    /// rounding of it where the piece beyond the break stands for the law up to the end
    /// (`holds`); any other is inside, however near: a short piece that runs to a radius of its
    /// own, or leaves its radius and comes back to it, is never lost.
    pub(crate) fn breaks_in(&self, [lo, hi]: [f64; 2]) -> (usize, core::ops::Range<usize>) {
        let last = self.pieces();
        let b = |j: usize| self.breaks.get(j).copied().unwrap_or(f64::NAN);
        let from = 1 + (1..last).filter(|&j| b(j) <= lo).count();
        let to = 1 + (1..last).filter(|&j| b(j) < hi).count();
        let from = (from..to)
            .rev()
            .find(|&j| b(j) - lo <= BREAK_SLACK && self.holds(j, [lo, b(j)]))
            .map_or(from, |j| j + 1);
        let to = (from..to)
            .find(|&j| hi - b(j) <= BREAK_SLACK && self.holds(j - 1, [b(j), hi]))
            .unwrap_or(to);
        (from - 1, from..to)
    }

    /// Whether the law has a corner at its interior break `j` (from 1): the pieces' slopes
    /// there differ (the pin's `corner_parameters` test, [`CORNER_SHARE`]).
    #[must_use]
    pub fn corner(&self, j: usize) -> bool {
        if j == 0 || j >= self.pieces() {
            return false;
        }
        let (l, r) = (self.values(j - 1), self.values(j));
        let n = self.count.saturating_sub(1) as f64;
        let (Some(&b0), Some(&b1), Some(&b2)) = (
            self.breaks.get(j - 1),
            self.breaks.get(j),
            self.breaks.get(j + 1),
        ) else {
            return false;
        };
        let (Some(&lp), Some(&ll), Some(&r0), Some(&r1)) = (
            l.get(l.len().saturating_sub(2)),
            l.last(),
            r.first(),
            r.get(1),
        ) else {
            return false;
        };
        let dl = n * (ll - lp) / (b1 - b0);
        let dr = n * (r1 - r0) / (b2 - b1);
        (dl - dr).abs() > CORNER_SHARE * (1.0 + dl.abs() + dr.abs())
    }

    /// Whether the law is zero at one of its ends (the pin allows it): the first value of
    /// the first piece, or the last of the last. The round runs out at the vertex there,
    /// its rails meeting on it.
    #[must_use]
    pub fn zero_end(&self) -> bool {
        self.zero_at_end(true) || self.zero_at_end(false)
    }

    /// Whether the law is zero at its first end (`first`, at [`EdgeLaw::from`]), or its last.
    pub(crate) fn zero_at_end(&self, first: bool) -> bool {
        let v = if first {
            self.values(0).first()
        } else {
            self.values(self.pieces().saturating_sub(1)).last()
        };
        v == Some(&0.0)
    }

    /// The law's one value, millimetres, where every Bernstein value of every piece is
    /// that value (a polynomial is constant exactly when its Bernstein values are all
    /// equal), else `None`. Compared exactly: no tolerance.
    #[must_use]
    pub fn constant(&self) -> Option<f64> {
        let first = *self.values(0).first()?;
        (0..self.pieces())
            .flat_map(|j| self.values(j).iter())
            .all(|&v| v == first)
            .then_some(first)
    }

    /// The same law with its first value at the vertex `from` instead, unplaced: a law read
    /// off a body's round and asked again on the edge an edit made in its place (an offset's
    /// moved rim, row `PF4819`).
    #[must_use]
    pub fn starting_at(mut self, from: VertexId) -> Self {
        self.from = from;
        self.place.clear();
        self
    }

    /// The same law run the other way along its edge, unplaced: its last value first, each
    /// piece's Bernstein values in reverse and its breaks mirrored (`b -> 1 - b`), so its value
    /// at share `s` is this law's at `1 - s`. The start vertex is kept; give the other end
    /// with [`EdgeLaw::starting_at`].
    #[must_use]
    pub fn reversed(mut self) -> Self {
        self.values.reverse();
        let n = self.count;
        for row in &mut self.values {
            if let Some(used) = row.get_mut(..n) {
                used.reverse();
            }
        }
        self.breaks.reverse();
        for b in &mut self.breaks {
            *b = 1.0 - *b;
        }
        self.place.clear();
        self
    }

    /// The same law carried onto a copy of its body an edit renumbered (the round into the
    /// walls' part without the walls, row PF5612): its first value at `from`, the vertex at
    /// the old one's place, and each placed edge's place moved onto `edge`'s image, the
    /// edge found again on the same curve, so its place keeps its parameters. `None` where a
    /// placed edge has no image.
    ///
    /// # Errors
    ///
    /// The first `edge` gives.
    pub(crate) fn moved<E>(
        mut self,
        from: VertexId,
        mut edge: impl FnMut(EdgeId) -> Result<Option<EdgeId>, E>,
    ) -> Result<Option<Self>, E> {
        self.from = from;
        for slot in &mut self.place {
            let Some(now) = edge(slot.edge)? else {
                return Ok(None);
            };
            slot.edge = now;
        }
        Ok(Some(self))
    }

    /// How many edges the law is placed on.
    pub(crate) fn places(&self) -> usize {
        self.place.len()
    }

    /// The vertex the first value is at.
    #[must_use]
    pub const fn from(&self) -> VertexId {
        self.from
    }

    /// The largest value: the law's top over the edge.
    #[must_use]
    pub fn largest(&self) -> f64 {
        (0..self.pieces())
            .flat_map(|j| self.values(j).iter().copied())
            .fold(0.0, f64::max)
    }

    /// The law placed on `edge`: `place` is the parameters at which the edge's curve,
    /// carried on linearly, would be at fractions `0` and `1` of the law, which
    /// [`EdgeLaw::on`] then reads in place of the edge's own ends. Set where the blend runs
    /// the law along a tangent chain (each edge its share) or cuts an edge at the law's
    /// breaks (each piece on the same curve). Once placed, the law is on its placed edges
    /// only. Placing an edge again replaces its place.
    #[must_use]
    pub fn placed(self, edge: EdgeId, place: [f64; 2]) -> Self {
        self.placed_on(edge, place, Along::Own, None)
    }

    /// [`EdgeLaw::placed`], the edge reading the law through `map` (its original edge's
    /// arc-length map, kept across cuts; `None` where that edge's parameter runs with its
    /// length, the law does not read the length ([`EdgeLaw::reads_length`]) or no map is made),
    /// on the law's piece `piece`.
    #[must_use]
    pub(crate) fn placed_along(
        self,
        edge: EdgeId,
        place: [f64; 2],
        map: Option<Arc<ArcLengthMap>>,
        piece: usize,
    ) -> Self {
        self.placed_on(edge, place, Along::Kept(map), Some(piece))
    }

    fn placed_on(mut self, edge: EdgeId, at: [f64; 2], along: Along, piece: Option<usize>) -> Self {
        match self.place.iter_mut().find(|p| p.edge == edge) {
            Some(slot) => {
                slot.at = at;
                slot.along = along;
                slot.piece = piece;
            }
            None => self.place.push(Place {
                edge,
                at,
                along,
                piece,
            }),
        }
        self
    }

    /// Whether the law runs along the arc length of an original edge that takes its share
    /// `share` (either order), before any cut (row `PF5833`, the pin's `set_law_arc_length`
    /// and `FilletLaw::along_arc_length`, each on the edge's own part of the law): every part
    /// but a constant one (which reads the same everywhere) and one with a corner inside it
    /// (which keeps that edge's parameter, as the pin's law with corners does: its pieces carry
    /// each side's law on past the corner). A corner at the share's end, on the vertex between
    /// two edges, is inside neither.
    #[must_use]
    pub fn reads_length(&self, share: [f64; 2]) -> bool {
        let (lo, hi) = (share[0].min(share[1]), share[0].max(share[1]));
        let (first, inner) = self.breaks_in([lo, hi]);
        let mut values = (first..=first + inner.len()).flat_map(|j| self.values(j).iter());
        let one = values.next();
        let varies = values.any(|v| Some(v) != one);
        let turns = inner.into_iter().any(|j| self.corner(j));
        varies && !turns
    }

    /// How the law runs along the original edge `edge`, which takes its share `share` and whose
    /// length's map is `made`: along the length where the law reads it there
    /// ([`EdgeLaw::reads_length`]) and the curve's parameter does not run with it.
    ///
    /// # Errors
    ///
    /// [`SizeError::LawLength`] for an interval or a length no law can be placed on.
    pub(crate) fn lengthwise(
        &self,
        edge: EdgeId,
        made: Result<Arc<ArcLengthMap>, Unmapped>,
        share: [f64; 2],
    ) -> Result<Lengthwise, SizeError> {
        if !self.reads_length(share) {
            return Ok(Lengthwise::Own);
        }
        match made {
            Ok(map) => Ok(Lengthwise::Mapped(map)),
            Err(Unmapped::ConstantSpeed) => Ok(Lengthwise::Own),
            Err(Unmapped::NoSpeed) => Ok(Lengthwise::NotMade(LawUnmapped::NoSpeed)),
            Err(Unmapped::NotRefined) => Ok(Lengthwise::NotMade(LawUnmapped::NotRefined)),
            Err(cause) => Err(SizeError::LawLength { edge, cause }),
        }
    }

    /// The definition's law on `edge`, whose parameter runs over `interval` from its vertex
    /// `ends[0]` to `ends[1]`: the piece the edge lies on, mapped onto the edge's parameter.
    /// The law runs from `from` over the edge's own ends, unless the law was
    /// [`EdgeLaw::placed`].
    ///
    /// # Errors
    ///
    /// [`SizeError::LawNotOnEdge`] when the law is placed but not on `edge`, or not placed
    /// and `from` is neither end of the edge (an edge closed on itself at `from` runs the law
    /// from its interval's start, as the pin's tie of its two ends does);
    /// [`SizeError::LawBreaks`] when the edge runs across a break (not cut there);
    /// [`SizeError::Law`] for an interval of no length.
    pub fn on(
        &self,
        edge: EdgeId,
        curve: &Curve,
        interval: [f64; 2],
        ends: [VertexId; 2],
    ) -> Result<Law, SizeError> {
        let [ta, tb] = interval;
        let not_on = SizeError::LawNotOnEdge {
            edge,
            from: self.from,
        };
        let placed = self.place.iter().find(|p| p.edge == edge);
        let [tf, to] = match (placed, ends) {
            (Some(p), _) => p.at,
            (None, _) if !self.place.is_empty() => return Err(not_on),
            (None, [a, _]) if a == self.from => [ta, tb],
            (None, [_, b]) if b == self.from => [tb, ta],
            (None, _) => return Err(not_on),
        };
        // the placement read through the edge's arc length (row PF5833): a cut piece reads
        // the map its original edge kept, an edge never cut its own; the edge's ends are
        // placed in the law by it, so a piece cut at a break's length lies in its piece
        let map = match placed.map(|p| &p.along) {
            Some(Along::Kept(map)) => map.clone(),
            Some(Along::Own) | None => {
                let share = [(ta - tf) / (to - tf), (tb - tf) / (to - tf)];
                if self.reads_length(share) {
                    let made = ArcLengthMap::for_edge(curve, interval, LAW_RUN_ON);
                    self.lengthwise(edge, made.map(Arc::new), share)?.map()
                } else {
                    None
                }
            }
        };
        let u = |t: f64| map.as_ref().map_or(t, |m| m.map(t));
        let length = to - tf;
        let frac = |t: f64| (u(t) - tf) / length;
        let (fa, fb) = (frac(ta), frac(tb));
        let (lo, hi) = (fa.min(fb), fa.max(fb));
        let mid = 0.5 * (lo + hi);
        let breaks = self.breaks();
        // the piece the cut put the edge on, else the one its middle lies on
        let decided = placed.and_then(|p| p.piece);
        let j = decided.unwrap_or_else(|| {
            breaks
                .iter()
                .skip(1)
                .take(self.pieces().saturating_sub(1))
                .take_while(|&&b| b <= mid)
                .count()
        });
        let (Some(&b0), Some(&b1)) = (breaks.get(j), breaks.get(j + 1)) else {
            return Err(SizeError::LawBreaks { edge });
        };
        // the edge lies inside its piece, but for what the piece may stand for past its ends
        if !self.holds(j, [lo, hi]) {
            return Err(SizeError::LawBreaks { edge });
        }
        let origin = tf + b0 * length;
        let scale = 1.0 / ((b1 - b0) * length);
        let law = Law::new(self.measure, self.round, self.values(j), origin, scale)
            .map_err(|cause| SizeError::Law { cause })?;
        Ok(match map {
            Some(map) => law.along(map),
            None => law,
        })
    }

    /// Read-only parameter mapping `([tf, to], arc_length_map)` for `edge` matching [`Self::on`],
    /// used by Tier-3 spatial diagnosis for local law evaluation and sub-interval bounds.
    ///
    /// Returns `None` when the law is placed on other edges, when `edge` belongs to an unplaced
    /// multi-edge chain (`ask_edge_count > 1`) whose per-edge share cannot be resolved locally,
    /// when `from` is neither end of an unplaced edge, or when the interval has zero length.
    #[must_use]
    pub(crate) fn map_for_edge(
        &self,
        edge: EdgeId,
        curve: &Curve,
        interval: [f64; 2],
        ends: [VertexId; 2],
        ask_edge_count: usize,
    ) -> Option<([f64; 2], Option<Arc<ArcLengthMap>>)> {
        let [ta, tb] = interval;
        let placed = self.place.iter().find(|p| p.edge == edge);
        let [tf, to] = match (placed, ends) {
            (Some(p), _) => p.at,
            (None, _) if !self.place.is_empty() || ask_edge_count > 1 => return None,
            (None, [a, _]) if a == self.from => [ta, tb],
            (None, [_, b]) if b == self.from => [tb, ta],
            (None, _) => return None,
        };
        let length = to - tf;
        if !length.is_finite() || length.abs() <= 1.0e-15 {
            return None;
        }
        let map = match placed.map(|p| &p.along) {
            Some(Along::Kept(map)) => map.clone(),
            Some(Along::Own) | None => {
                let share = [(ta - tf) / length, (tb - tf) / length];
                if self.reads_length(share) {
                    let made = ArcLengthMap::for_edge(curve, interval, LAW_RUN_ON);
                    self.lengthwise(edge, made.map(Arc::new), share).ok()?.map()
                } else {
                    None
                }
            }
        };
        Some(([tf, to], map))
    }
}

/// How near a break of a law, in fractions of the law, an edge's end may read as that break
/// (`EdgeLaw::holds`): the rounding of a chain's shares.
const BREAK_SLACK: f64 = 1e-9;

/// The share of a law's largest value its radius may change by where a break is taken as an
/// edge's end (`EdgeLaw::snap`).
const SNAP_SHARE: f64 = 1e-7;

/// The most that may be, millimetres, however large the law: a tenth of the least distance a body
/// of ordinary size tells apart (half its zone, 5e-6), as a round's rails move by more than its
/// radius does where the faces meet sharply.
const SNAP_MM: f64 = 5e-7;

/// How a law runs along an original edge ([`EdgeLaw::lengthwise`]).
#[derive(Debug, Clone)]
pub(crate) enum Lengthwise {
    /// In the edge's own parameter, as it should: that runs with the length, or the law does
    /// not read the length there ([`EdgeLaw::reads_length`]).
    Own,
    /// Along the edge's length, through this map.
    Mapped(Arc<ArcLengthMap>),
    /// In the edge's own parameter because no map could be made: the round is built, not as
    /// asked, and its caller warns of it.
    NotMade(LawUnmapped),
}

impl Lengthwise {
    /// The map the law is read through, if any.
    pub(crate) fn map(self) -> Option<Arc<ArcLengthMap>> {
        match self {
            Self::Mapped(map) => Some(map),
            Self::Own | Self::NotMade(_) => None,
        }
    }
}

/// `knots` and `values` of a law of `degree` without the control values that have no effect: each
/// repeat of an end knot past `degree + 1` carries an outermost value whose basis function has no
/// length to act over, and goes with it (solidcore's `FilletLaw::without_idle_ends`, #38560).
fn without_idle_ends<'a>(
    degree: usize,
    knots: &'a [f64],
    values: &'a [Length],
) -> (&'a [f64], &'a [Length]) {
    let idle = |same: usize| same.saturating_sub(degree + 1);
    let first = idle(
        knots
            .iter()
            .take_while(|&k| Some(k) == knots.first())
            .count(),
    );
    let last = idle(
        knots
            .iter()
            .rev()
            .take_while(|&k| Some(k) == knots.last())
            .count(),
    );
    let kept = (
        knots.get(first..knots.len().saturating_sub(last)),
        values.get(first..values.len().saturating_sub(last)),
    );
    match kept {
        (Some(k), Some(v)) => (k, v),
        _ => (knots, values),
    }
}

/// Inserts knot `u` (inside the knots' range) once into the degree-`p` B-spline of knots
/// `knots` and control values `pts` (Boehm): the curve is unchanged.
fn insert_knot(knots: &mut Vec<f64>, pts: &mut Vec<f64>, p: usize, u: f64) {
    let Some(k) = knots.iter().rposition(|&x| x <= u) else {
        return;
    };
    let mut q = Vec::with_capacity(pts.len() + 1);
    for i in 0..=pts.len() {
        let v = if i + p <= k {
            pts.get(i).copied()
        } else if i > k {
            pts.get(i - 1).copied()
        } else {
            match (knots.get(i), knots.get(i + p), pts.get(i - 1), pts.get(i)) {
                (Some(&ui), Some(&up), Some(&a), Some(&b)) => {
                    let w = (u - ui) / (up - ui);
                    Some((1.0 - w) * a + w * b)
                }
                _ => None,
            }
        };
        q.extend(v);
    }
    knots.insert(k + 1, u);
    *pts = q;
}

/// A chamfer's distances back from the edge along its two faces (module docs).
///
/// **One face on both sides.** A wall drawn as one closed curve with a sharp tip is one face, and
/// it is on both sides of the tip's edge, so there `along` does not say which side is meant. The
/// first size is then along the side the edge runs forward on: that of the face's use of the edge
/// with [`Sense::Forward`](scx_num::frame::Sense), which has the face on the left of the edge
/// seen from the face's front. The other side takes the second size, or lies at the angle's far
/// end. To swap the two, swap the sizes. On a rim of such a wall `along` tells the wall from the
/// cap as on any other edge (rows `PF9583`, `PF9605`).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Chamfer {
    /// The same setback along both faces.
    Equal(Length),
    /// `first` back along `along`, `second` back along the edge's other face.
    Distances {
        /// The setback along `along`.
        first: Length,
        /// The setback along the other face.
        second: Length,
        /// The face the first setback is along; one of each asked edge's two faces. Where one
        /// face is both, see [`Chamfer`].
        along: FaceId,
    },
    /// The point whose feet are the rails `first` off `along` and `second` off the edge's
    /// other face, held at every station (module docs, row `PF1289`): a [`Section::Chord`]
    /// only.
    Offsets {
        /// The offset from `along`.
        first: Length,
        /// The offset from the other face.
        second: Length,
        /// The face the first offset is from; one of each asked edge's two faces. Where one
        /// face is both, see [`Chamfer`].
        along: FaceId,
    },
    /// `distance` back along `along`, the chamfer at `angle` (radians) to that face.
    DistanceAngle {
        /// The setback along `along`.
        distance: Length,
        /// The chamfer's angle to `along`, `0 < angle < π - a` for the wedge angle `a`.
        angle: f64,
        /// The face the setback and angle are measured on. Where one face is on both sides of
        /// the edge, see [`Chamfer`].
        along: FaceId,
    },
}

/// A chamfer's size held from the edge at every station ([`Size::held`]), in the trace's
/// support order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Held {
    /// The setbacks along the two faces: asked, or a distance and angle's at the wedge read.
    pub setbacks: [Length; 2],
    /// The angle asked and the support, 0 or 1, it and its distance are held at.
    pub angle: Option<(f64, usize)>,
}

impl Held {
    /// The definition's size, held from the edge.
    #[must_use]
    pub fn size(&self) -> DefSize {
        let [d0, d1] = self.setbacks;
        match self.angle {
            None => DefSize::Chords(self.setbacks),
            Some((angle, on)) => DefSize::Angled {
                distance: if on == 0 { d0 } else { d1 },
                angle,
                on,
            },
        }
    }

    /// This size with its supports in the other order: the angle stays on its own support.
    pub(crate) fn other_way(self) -> Self {
        let [d0, d1] = self.setbacks;
        Self {
            setbacks: [d1, d0],
            angle: self.angle.map(|(angle, on)| (angle, 1 - on)),
        }
    }
}

impl Chamfer {
    /// The first face the chamfer names, if it does.
    pub(crate) const fn along(self) -> Option<FaceId> {
        match self {
            Self::Equal(_) => None,
            Self::Distances { along, .. }
            | Self::Offsets { along, .. }
            | Self::DistanceAngle { along, .. } => Some(along),
        }
    }

    /// The chamfer with its first face, if it names one, `to` of it.
    pub(crate) fn with_along(self, to: impl FnOnce(FaceId) -> FaceId) -> Self {
        match self {
            Self::Equal(_) => self,
            Self::Distances {
                first,
                second,
                along,
            } => Self::Distances {
                first,
                second,
                along: to(along),
            },
            Self::Offsets {
                first,
                second,
                along,
            } => Self::Offsets {
                first,
                second,
                along: to(along),
            },
            Self::DistanceAngle {
                distance,
                angle,
                along,
            } => Self::DistanceAngle {
                distance,
                angle,
                along: to(along),
            },
        }
    }
}

impl Size {
    /// How many numbers a comparison with another size reads past a few: a law's values, breaks and
    /// places (one asked for is placed later, by the blend). None for the law itself, shared.
    pub(crate) fn numbers_against(&self, other: &Self) -> usize {
        match (self, other) {
            (Self::Law(a), Self::Law(b)) if !Arc::ptr_eq(a, b) => {
                a.values.len() * LAW_VALUES + a.breaks.len() + a.place.len()
            }
            _ => 0,
        }
    }

    /// Whether it is `other`, a law shared by the two not read.
    pub(crate) fn is(&self, other: &Self) -> bool {
        matches!((self, other), (Self::Law(a), Self::Law(b)) if Arc::ptr_eq(a, b)) || self == other
    }

    /// The largest length the size names: the scale the edge reads (smooth or sharp, the
    /// knife-edge rule) are judged at.
    #[must_use]
    pub fn scale(&self) -> Length {
        match *self {
            Self::Law(ref law) => Length::from_mm(law.largest()),
            Self::Radius(l)
            | Self::Touches(l)
            | Self::ChordWidth(l)
            | Self::Chamfer(Chamfer::Equal(l)) => l,
            Self::Chamfer(
                Chamfer::Distances { first, second, .. } | Chamfer::Offsets { first, second, .. },
            ) => {
                if first.mm() >= second.mm() {
                    first
                } else {
                    second
                }
            }
            Self::Chamfer(Chamfer::DistanceAngle { distance, .. }) => distance,
        }
    }

    /// The size a law makes. A radius law whose value does not vary and is above zero is
    /// that radius ([`Size::Radius`], row `PF1244`): the balls of one radius make one round
    /// whichever [`LawRound`] is asked (each station's section through the ball's centre and
    /// its feet is the ball's great circle), so the law takes the radius's routes, its
    /// corners among them. A constant chord-width law, and a constant law at or below zero
    /// (refused as the law's), stay laws.
    #[must_use]
    pub fn law(law: EdgeLaw) -> Self {
        match (law.measure(), law.constant()) {
            (Measure::Radius, Some(r)) if r > 0.0 && r.is_finite() => {
                Self::Radius(Length::from_mm(r))
            }
            _ => Self::Law(Arc::new(law)),
        }
    }

    /// The ball's radius where the size is one, else `None`.
    #[must_use]
    pub const fn radius(&self) -> Option<Length> {
        match *self {
            Self::Radius(r) => Some(r),
            _ => None,
        }
    }

    /// The ball whose feet are the rails of a `section` that touches the circle of radius `circle`.
    pub(crate) fn ball_touching(circle: Length, section: Section) -> Result<Length, SizeError> {
        let Section::Smooth {
            fullness: Fullness::LeadIn(lead_in),
            ..
        } = section
        else {
            return Err(SizeError::TouchesNeedsLeadIn { section });
        };
        if circle.mm().is_finite() && circle.mm() > 0.0 {
            Ok(lead_in.ball(circle))
        } else {
            Err(SizeError::NotPositive { size: circle })
        }
    }

    /// Whether the size on `section` is a chamfer of distances on the chord profile, which
    /// is held at every station: each foot the asked distance from the edge along its face's
    /// section in the plane square to the edge ([`DefSize::Chords`]), on every link of every
    /// chain alike (row `PF1992`, Brett's ruling D70 = B, D59); or a distance and an angle,
    /// held at every station alike ([`DefSize::Angled`], row `PF9077`, the pin's #37347).
    /// Explicit offsets and a two-distance conic keep their wedge's offsets.
    #[must_use]
    pub fn held_law(&self, section: Section) -> bool {
        section == Section::Chord
            && matches!(
                self,
                Self::Chamfer(
                    Chamfer::Equal(_) | Chamfer::Distances { .. } | Chamfer::DistanceAngle { .. }
                )
            )
    }

    /// A chamfer's setbacks in the trace's support order, `faces`, to be held at every
    /// station where the trace holds them ([`DefSize::Setbacks`]; module docs), else `None`: a radius, a chord width,
    /// or a law. A distance and angle on the chord profile ([`Size::held_law`]) gives its
    /// setbacks at the wedge `wedge`, or its distance for both where the angle leaves no room
    /// there: they are its reach, its law is [`Held::size`]. On a conic it is `None`.
    ///
    /// # Errors
    ///
    /// [`SizeError::NotPositive`] for a setback not finite and above zero,
    /// [`SizeError::NotAlong`] for `along` not one of `faces`, [`SizeError::AngleOutOfRange`].
    pub fn held(
        &self,
        edge: EdgeId,
        faces: [FaceId; 2],
        wedge: f64,
        section: Section,
    ) -> Result<Option<Held>, SizeError> {
        let distances = |setbacks| {
            Ok(Some(Held {
                setbacks,
                angle: None,
            }))
        };
        let positive = |l: Length| {
            if l.mm().is_finite() && l.mm() > 0.0 {
                Ok(l)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        match *self {
            Self::Chamfer(Chamfer::Equal(d)) => {
                let d = positive(d)?;
                distances([d, d])
            }
            Self::Chamfer(Chamfer::Distances {
                first,
                second,
                along,
            }) => {
                let d = [positive(first)?, positive(second)?];
                match faces {
                    [f, _] if f == along => distances(d),
                    [_, f] if f == along => distances([d[1], d[0]]),
                    _ => Err(SizeError::NotAlong { edge, face: along }),
                }
            }
            Self::Chamfer(Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            }) if self.held_law(section) => {
                let d = positive(distance)?;
                angle_in_range(angle)?;
                let far = d.mm() * fmath::sin(angle) / fmath::sin(wedge + angle);
                let far = if angle + wedge < PI && far.is_finite() {
                    Length::from_mm(far)
                } else {
                    d
                };
                let (setbacks, on) = match faces {
                    [f, _] if f == along => ([d, far], 0),
                    [_, f] if f == along => ([far, d], 1),
                    _ => return Err(SizeError::NotAlong { edge, face: along }),
                };
                Ok(Some(Held {
                    setbacks,
                    angle: Some((angle, on)),
                }))
            }
            _ => Ok(None),
        }
    }

    /// The definition's size at `edge`, whose faces are `faces` in the trace's support
    /// order, across a wedge of angle `wedge` (radians), for `section` (module docs).
    ///
    /// # Errors
    ///
    /// The [`SizeError`] causes.
    pub fn at_wedge(
        &self,
        edge: EdgeId,
        faces: [FaceId; 2],
        wedge: f64,
        section: Section,
    ) -> Result<AtWedge, SizeError> {
        let positive = |l: Length| -> Result<f64, SizeError> {
            let x = l.mm();
            if x.is_finite() && x > 0.0 {
                Ok(x)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        if !(wedge.is_finite() && wedge > 0.0 && wedge <= PI) {
            return Err(SizeError::NoWedge { edge, wedge });
        }
        let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
        let half_tan = fmath::tan(0.5 * wedge);
        let ball = |r: f64, size: DefSize| AtWedge {
            size,
            offsets: [r; 2],
            setbacks: [r / half_tan; 2],
        };
        let chamfer = match *self {
            Self::Radius(r) => {
                let r = positive(r)?;
                return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
            }
            Self::Touches(circle) => {
                let r = positive(Self::ball_touching(circle, section)?)?;
                return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
            }
            Self::ChordWidth(w) => {
                // feet `w` apart at equal setbacks: `w = 2 d sin(a/2)`, `r = d tan(a/2)`
                let d = chord_setback(w, wedge)?;
                return Ok(ball(d * half_tan, DefSize::ChordWidth(w)));
            }
            Self::Chamfer(chamfer) => chamfer,
            Self::Law(_) => return Err(SizeError::LawNotMapped { edge }),
        };
        if let Chamfer::Offsets {
            first,
            second,
            along,
        } = chamfer
        {
            if section != Section::Chord {
                return Err(SizeError::OffsetsNeedChord { section });
            }
            let r = [positive(first)?, positive(second)?];
            let [r1, r2] = match faces {
                [f, _] if f == along => r,
                [_, f] if f == along => [r[1], r[0]],
                _ => return Err(SizeError::NotAlong { edge, face: along }),
            };
            return Ok(AtWedge {
                size: DefSize::Offsets([Length::from_mm(r1), Length::from_mm(r2)]),
                offsets: [r1, r2],
                setbacks: [(r2 + r1 * c) / s, (r1 + r2 * c) / s],
            });
        }
        if !matches!(section, Section::Chord | Section::Conic(_)) {
            return Err(SizeError::ChamferNeedsChord { section });
        }
        if let Chamfer::Equal(d) = chamfer {
            let r = positive(d)? * half_tan;
            return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
        }
        let [d1, d2] = Self::chamfer_setbacks(chamfer, edge, faces, wedge)?;
        let offsets = [(d2 - d1 * c) / s, (d1 - d2 * c) / s];
        // a chord needs only its feet: both setbacks are positive (read above), so the feet
        // lie apart, each back along its own support, and an offset at or below zero puts
        // only the point they are the feet of outside the wedge or on a support (row
        // `PF1864`, the pin's #25564). A conic between those feet has its apex where the
        // tangents there meet, so the point may lie past a support (the pin's #31223), but not
        // on one, where it gives the foot no normal.
        let apart = offsets.iter().any(|r| *r > 0.0);
        let on_support = matches!(section, Section::Conic(_))
            && !scx_surface::blend::conic_offsets_hold(offsets);
        if !offsets.iter().all(|r| r.is_finite()) || !apart || on_support {
            return Err(SizeError::Folds { edge, offsets });
        }
        let [r1, r2] = offsets;
        Ok(AtWedge {
            size: DefSize::Offsets([Length::from_mm(r1), Length::from_mm(r2)]),
            offsets,
            setbacks: [d1, d2],
        })
    }

    /// A chamfer's or a chord width's setbacks at `edge`, whose faces are `faces` in the
    /// trace's support order, across a wedge of angle `wedge` (radians): the distances given,
    /// an angle's second setback by the law of sines, a chord's `w / (2 sin(a/2))` (module
    /// docs); `None` for a radius or a law. Read before the offsets, which may fold (the pin's
    /// `ChamferDefinition::setbacks`).
    ///
    /// # Errors
    ///
    /// [`SizeError::NotPositive`], [`SizeError::AngleOutOfRange`], [`SizeError::AngleTooLarge`]
    /// and [`SizeError::NotAlong`], as [`Size::at_wedge`].
    pub fn setbacks(
        &self,
        edge: EdgeId,
        faces: [FaceId; 2],
        wedge: f64,
    ) -> Result<Option<[f64; 2]>, SizeError> {
        match *self {
            Self::Radius(_) | Self::Touches(_) | Self::Law(_) => Ok(None),
            Self::ChordWidth(w) => {
                let d = chord_setback(w, wedge)?;
                Ok(Some([d, d]))
            }
            Self::Chamfer(chamfer) => Self::chamfer_setbacks(chamfer, edge, faces, wedge).map(Some),
        }
    }

    /// [`Size::setbacks`] of a chamfer.
    fn chamfer_setbacks(
        chamfer: Chamfer,
        edge: EdgeId,
        faces: [FaceId; 2],
        wedge: f64,
    ) -> Result<[f64; 2], SizeError> {
        let positive = |l: Length| -> Result<f64, SizeError> {
            let x = l.mm();
            if x.is_finite() && x > 0.0 {
                Ok(x)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        // the setbacks along the asked face and the other, then in the support order
        let (d, along) = match chamfer {
            Chamfer::Equal(d) => {
                let d = positive(d)?;
                return Ok([d, d]);
            }
            Chamfer::Distances {
                first,
                second,
                along,
            } => ([positive(first)?, positive(second)?], along),
            // the feet of the point `r_along` off `along` and `r_other` off the other face:
            // `d_along = (r_other + r_along cos a) / sin a` (module docs)
            Chamfer::Offsets {
                first,
                second,
                along,
            } => {
                let (r0, r1) = (positive(first)?, positive(second)?);
                let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
                ([(r1 + r0 * c) / s, (r0 + r1 * c) / s], along)
            }
            Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            } => {
                let d = positive(distance)?;
                angle_in_range(angle)?;
                if angle + wedge >= PI {
                    return Err(SizeError::AngleTooLarge {
                        edge,
                        angle,
                        room: PI - wedge,
                    });
                }
                (
                    [d, d * fmath::sin(angle) / fmath::sin(wedge + angle)],
                    along,
                )
            }
        };
        match faces {
            [f, _] if f == along => Ok(d),
            [_, f] if f == along => Ok([d[1], d[0]]),
            _ => Err(SizeError::NotAlong { edge, face: along }),
        }
    }
}

/// A chamfer's `angle` lies between the face it is asked on and that face's other side, inside
/// `(0, π)`: checked before its sine or cosine is read, which a full turn more leaves as they were
/// (row `PF11621`).
///
/// # Errors
///
/// [`SizeError::AngleOutOfRange`].
pub(crate) fn angle_in_range(angle: f64) -> Result<(), SizeError> {
    if angle > 0.0 && angle < PI {
        Ok(())
    } else {
        Err(SizeError::AngleOutOfRange { angle })
    }
}

/// The equal setbacks of feet `w` apart across a wedge of angle `wedge`: `w = 2 d sin(a/2)`.
///
/// # Errors
///
/// [`SizeError::NotPositive`] for a width not finite and above zero.
fn chord_setback(w: Length, wedge: f64) -> Result<f64, SizeError> {
    let x = w.mm();
    if !(x.is_finite() && x > 0.0) {
        return Err(SizeError::NotPositive { size: w });
    }
    Ok(x / (2.0 * fmath::sin(0.5 * wedge)))
}

/// A law's size at spine parameter `t` across a wedge of angle `wedge` (radians): the
/// definition's [`DefSize::Law`] and the offsets and setbacks of the law's value at `t`
/// (module docs).
///
/// # Errors
///
/// [`SizeError::NoWedge`] for a wedge not inside `(0, π]`, [`SizeError::LawNotPositive`] for
/// a value at `t` not above zero.
pub fn law_at_wedge(law: &Law, edge: EdgeId, t: f64, wedge: f64) -> Result<AtWedge, SizeError> {
    if !(wedge.is_finite() && wedge > 0.0 && wedge <= PI) {
        return Err(SizeError::NoWedge { edge, wedge });
    }
    let v = law.at(t);
    if !(v.is_finite() && v > 0.0) {
        return Err(SizeError::LawNotPositive { edge, low: v });
    }
    let half_tan = fmath::tan(0.5 * wedge);
    let r = match law.measure() {
        Measure::Radius => v,
        Measure::ChordWidth => v / (2.0 * fmath::sin(0.5 * wedge)) * half_tan,
    };
    Ok(AtWedge {
        size: DefSize::Law(law.clone()),
        offsets: [r; 2],
        setbacks: [r / half_tan; 2],
    })
}

/// An ask's size at one edge (module docs): the definition's size, how far its centre
/// stands off each support, and how far back from the edge its feet lie along each, in
/// the trace's support order.
#[derive(Debug, Clone, PartialEq)]
pub struct AtWedge {
    /// The definition's size.
    pub size: DefSize,
    /// The offsets, in millimetres.
    pub offsets: [f64; 2],
    /// The setbacks, in millimetres.
    pub setbacks: [f64; 2],
}

/// Why an ask's size gives no definition at an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SizeError {
    /// A length is not finite and above zero.
    NotPositive {
        /// The length.
        size: Length,
    },
    /// A chamfer's setback, given or computed from its angle or chord at the wedge, is
    /// below the smallest size a round builds, eight of the body's zones: its rail lies on
    /// the edge within the zone, a sliver (the pin's `SizeBelowResolution`, #21004).
    BelowResolution {
        /// The setback.
        size: Length,
        /// The body's zone.
        zone: Length,
    },
    /// A chamfer's angle is not inside `(0, π)`.
    AngleOutOfRange {
        /// The angle, radians.
        angle: f64,
    },
    /// The wedge at the edge is not inside `(0, π]`.
    NoWedge {
        /// The edge.
        edge: EdgeId,
        /// The wedge angle read, radians.
        wedge: f64,
    },
    /// The chamfer's angle and the wedge's sum to `π` or more: the chamfer never meets the
    /// other face.
    AngleTooLarge {
        /// The edge.
        edge: EdgeId,
        /// The angle asked.
        angle: f64,
        /// `π` less the wedge: the angle must be below it.
        room: f64,
    },
    /// The setbacks fold at the wedge: neither offset is above zero. Or a conic's is within a
    /// millionth of the other of zero (a setback the other's times `cos a`): its point lies on
    /// that support and gives the foot there no normal. The conic itself exists; reading the
    /// normal from the face is owed (row `PF6626`).
    Folds {
        /// The edge.
        edge: EdgeId,
        /// The offsets, millimetres.
        offsets: [f64; 2],
    },
    /// The face a chamfer's first distance is along is not one of the edge's.
    NotAlong {
        /// The edge.
        edge: EdgeId,
        /// The face named.
        face: FaceId,
    },
    /// A chamfer was asked with a section other than [`Section::Chord`] or
    /// [`Section::Conic`].
    ChamferNeedsChord {
        /// The section asked.
        section: Section,
    },
    /// A circle to touch ([`Size::Touches`]) was asked with a section that is no lead-in
    /// ([`Fullness::LeadIn`]).
    TouchesNeedsLeadIn {
        /// The section asked.
        section: Section,
    },
    /// A lead-in ([`Fullness::LeadIn`]), whatever its size, beside a face that bends across the
    /// round: its sections square to the edge are not proved straight, at one angle with the other
    /// face's all along it. The section would miss the middle of the circle there and may leave the
    /// part (`crate::touching`). Two flat faces, and the rim of a cylinder or a cone with a flat or
    /// another such face about its axis, are straight.
    LeadInBesideBend {
        /// The edge.
        edge: EdgeId,
    },
    /// The section of a smooth round of this size passes out through the face, beside which it bends: it
    /// would leave material outside the part at an outer edge, or take some inside it at an inner one
    /// (`crate::section_out`). A smaller round, or a circular one, may stay inside.
    SectionLeavesFace {
        /// The edge.
        edge: EdgeId,
        /// The face passed.
        face: FaceId,
        /// By how much at the least, millimetres.
        by: f64,
    },
    /// A round of equal area ([`Fullness::EqualArea`]) beside a face that bends towards the ball takes
    /// an area more than 5 % off the circular round's, as estimated at the sections checked
    /// (`crate::section_out`).
    AreaNotEqual {
        /// The edge.
        edge: EdgeId,
        /// How much more it takes than the circle, as a share of that; below 0 for less.
        more: f64,
    },
    /// A chamfer by its offsets ([`Chamfer::Offsets`], the pin's constant round with a second
    /// radius) was asked with a section other than [`Section::Chord`] (module docs).
    OffsetsNeedChord {
        /// The section asked.
        section: Section,
    },
    /// A law cannot be placed along the edge's length: its interval or its length is none.
    LawLength {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: Unmapped,
    },
    /// A law's values do not make a [`Law`].
    Law {
        /// Why.
        cause: LawError,
    },
    /// A law's vertex `from` is not an end of the edge, or names an edge closed on itself in
    /// a chain of more than one edge.
    LawNotOnEdge {
        /// The edge.
        edge: EdgeId,
        /// The vertex named.
        from: VertexId,
    },
    /// A law was read at a wedge without its edge's map ([`Size::at_wedge`]; the trace maps
    /// it with [`EdgeLaw::on`] and reads it with [`law_at_wedge`]).
    LawNotMapped {
        /// The edge.
        edge: EdgeId,
    },
    /// A law's certified range over its edge is not above zero: `low` is its bottom. A law
    /// zero only at an end of its chain is built, except beside a round of some width at the
    /// vertex there, on a closed chain, and under a [`Section::Smooth`].
    LawNotPositive {
        /// The edge.
        edge: EdgeId,
        /// The range's bottom, millimetres.
        low: f64,
    },
    /// A radius law on an edge closed on itself ends at another radius than it starts at:
    /// the edge's one vertex would need two balls at once, which no round has (the pin's
    /// `BlendRefusal::LawEndsApart`, `blend_refusal::law_ends_apart`). Refused where the
    /// two ends' radii stand apart by at least the body's intersection tolerance
    /// ([`scx_num::units::Resolution::xsect`]) after their rounding.
    LawEndsApart {
        /// The closed edge.
        edge: EdgeId,
        /// The law's radius at the edge's start, millimetres.
        start: f64,
        /// The law's radius at the edge's end, millimetres.
        end: f64,
        /// The body's intersection tolerance they were compared with, millimetres.
        tolerance: f64,
    },
    /// A B-spline law is zero strictly inside its edge, at its `break`th interior break (the
    /// pin's `law_pinches`: a zero is allowed at an end only).
    LawPinched {
        /// The interior break, from 1.
        at: usize,
    },
    /// A B-spline law's degree, knot count or knots are not a clamped law's
    /// ([`EdgeLaw::bspline`]).
    LawKnots {
        /// The degree asked.
        degree: usize,
        /// The knots given.
        knots: usize,
        /// The control values given.
        values: usize,
    },
    /// A B-spline law has more than [`LAW_VALUES_MAX`] control values (the pin's
    /// `MAX_LAW_RADII`).
    LawValues {
        /// The control values given.
        values: usize,
    },
    /// An edge runs across a break of its law: the blend reads a law one piece at a time,
    /// on the edge cut at its breaks.
    LawBreaks {
        /// The edge.
        edge: EdgeId,
    },
    /// A law asked on several edges that are not one open chain from its `from` (the pin's
    /// `chain_of_radii`, #19147), or one whose edge has no speed at an end.
    LawChain {
        /// The edge that does not run on.
        edge: EdgeId,
    },
    /// A chamfer's line would run through a face beside its edge (row `PF4822`, #31445): on a
    /// section that is exactly lines or circles (row `PF2094`, `crate::chamfer_section`),
    /// `face` bends away from the other face into the line's path before the line's foot on
    /// it. Either the sizes have offsets on the faces' curves whose line crosses `face` (the
    /// pin refuses these in its fillet solver), or they have none there and the chamfer of
    /// the straight section (docs/12 `chamfer-section-straight-fallback`) would land on that
    /// face all the same (the pin's `larger_than_face`, `NoRoom(RailLeavesFace)` at the face).
    /// The first refuses a cut only: past the line the chamfer would fill a hollow, where a fill
    /// shaves the face it replaces (Brett's ruling D107, row `PF5108`).
    ChamferThroughFace {
        /// The edge.
        edge: EdgeId,
        /// The face in the way.
        face: FaceId,
        /// A size (the first distance, a second one in the asked proportion) whose line clears the
        /// faces beside every edge of the chain and whose feet stand on them, one a rounding
        /// wider not doing so; the largest that does where one of the two faces is straight in
        /// the section. `None` where the chain's sections are not all exact, a foot of that size is
        /// off its face, or the ask is another.
        fits: Option<Length>,
    },
    /// A distance-and-angle chamfer beside a curved face whose supports have no class that
    /// keeps the section the same along the edge: the true chamfer is not one pair of
    /// offsets, and the per-station definition is not built (row `BL30`; Open).
    AngleNotHeld {
        /// The edge.
        edge: EdgeId,
    },
    /// A two-distance fillet ([`crate::two_distance_conic`], row `PF1391`) at an edge whose
    /// faces hold no one section all along it: not two planes, nor faces about the axis of the
    /// circle they meet in (a plane with a cylinder or a cone, or a sphere with any of these or
    /// another sphere): the pin's "the selected edge does not admit an exact conic blend".
    ConicNotStraight {
        /// The edge.
        edge: EdgeId,
    },
    /// A two-distance fillet at an edge between faces that bend in the section
    /// ([`Section::Conic`], row `PF6515`): its setbacks along the faces' curves fold there, so
    /// no conic tangent to both faces at those feet fills the wedge, or the edge's tangent chain
    /// does not hold one such section. The straight section's conic would be another round (the
    /// pin's #33476, a bored ball's rim asked 3 along the ball and 0.1 down the bore).
    ConicFolds {
        /// The edge.
        edge: EdgeId,
    },
    /// A two-distance fillet ([`crate::two_distance_conic`]) whose setbacks put a rail off the
    /// face it is asked on: the largest size whose rails stay on their faces, the offsets
    /// scaled together (or the ball's radius, for equal setbacks), is less than the size
    /// asked. The pin's `check_conic_room` (`NoRoom(RailLeavesFace)` at the face), at the
    /// setup, before any roll-over or overflow is read. Sampled, as every fit
    /// ([`crate::FIT_BASIS`]).
    ConicNoRoom {
        /// The edge.
        edge: EdgeId,
        /// The face whose boundary the rail reaches.
        face: FaceId,
        /// The largest size that fits, in the ask's scale (a setback scale factor times the
        /// larger setback for unequal setbacks, the ball's radius for equal ones).
        fits: Length,
    },
}

impl SizeError {
    /// The same refusal with the asked edge it names as `to` gives it: the edge of a body made for
    /// the blend as the picked edge it is a piece of.
    #[must_use]
    pub(crate) fn on(mut self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        if let Self::NoWedge { edge, .. }
        | Self::AngleTooLarge { edge, .. }
        | Self::Folds { edge, .. }
        | Self::NotAlong { edge, .. }
        | Self::LawLength { edge, .. }
        | Self::LawNotOnEdge { edge, .. }
        | Self::LawNotMapped { edge, .. }
        | Self::LawNotPositive { edge, .. }
        | Self::LawEndsApart { edge, .. }
        | Self::LawBreaks { edge, .. }
        | Self::LawChain { edge, .. }
        | Self::ChamferThroughFace { edge, .. }
        | Self::AngleNotHeld { edge, .. }
        | Self::LeadInBesideBend { edge }
        | Self::SectionLeavesFace { edge, .. }
        | Self::AreaNotEqual { edge, .. }
        | Self::ConicNotStraight { edge, .. }
        | Self::ConicFolds { edge, .. }
        | Self::ConicNoRoom { edge, .. } = &mut self
        {
            *edge = to(*edge);
        }
        self
    }
}

impl SizeError {
    /// The cause's kind (research 62 §10): every one is a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotPositive { .. } => "size_not_positive",
            Self::BelowResolution { .. } => "size_below_resolution",
            Self::AngleOutOfRange { .. } => "size_angle_out_of_range",
            Self::NoWedge { .. } => "size_no_wedge",
            Self::AngleTooLarge { .. } => "size_angle_too_large",
            Self::Folds { .. } => "size_folds",
            Self::NotAlong { .. } => "size_not_along",
            Self::ChamferNeedsChord { .. } => "size_chamfer_needs_chord",
            Self::OffsetsNeedChord { .. } => "size_offsets_need_chord",
            Self::TouchesNeedsLeadIn { .. } => "size_touches_needs_lead_in",
            Self::LeadInBesideBend { .. } => "size_lead_in_beside_bend",
            Self::SectionLeavesFace { .. } => "size_section_leaves_face",
            Self::AreaNotEqual { .. } => "size_area_not_equal",
            Self::Law { .. } => "size_law",
            Self::LawNotOnEdge { .. } => "size_law_not_on_edge",
            Self::LawNotMapped { .. } => "size_law_not_mapped",
            Self::LawNotPositive { .. } => "size_law_not_positive",
            Self::LawEndsApart { .. } => "size_law_ends_apart",
            Self::LawPinched { .. } => "size_law_pinched",
            Self::LawKnots { .. } => "size_law_knots",
            Self::LawValues { .. } => "size_law_values",
            Self::LawBreaks { .. } => "size_law_breaks",
            Self::LawLength { .. } => "size_law_length",
            Self::LawChain { .. } => "size_law_chain",
            Self::ChamferThroughFace { .. } => "size_chamfer_through_face",
            Self::AngleNotHeld { .. } => "size_angle_not_held",
            Self::ConicNotStraight { .. } => "size_conic_not_straight",
            Self::ConicFolds { .. } => "size_conic_folds",
            Self::ConicNoRoom { .. } => "size_conic_no_room",
        }
    }
}

impl fmt::Display for SizeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositive { size } => {
                write!(f, "the size {} mm is not finite and above zero", size.mm())
            }
            Self::BelowResolution { size, zone } => write!(
                f,
                "the chamfer's setback {} mm is below eight of the body's zones of {} mm",
                size.mm(),
                zone.mm()
            ),
            Self::AngleOutOfRange { angle } => {
                write!(f, "the chamfer's angle {angle} is not inside (0, pi)")
            }
            Self::NoWedge { wedge, .. } => {
                write!(f, "the wedge {wedge} at the edge is not inside (0, pi]")
            }
            Self::AngleTooLarge { angle, room, .. } => write!(
                f,
                "the chamfer's angle {angle} at the edge is not below {room}, pi less \
                 the wedge"
            ),
            Self::Folds { offsets, .. } => write!(
                f,
                "the chamfer's distances ({} mm and {} mm) fold at the edge",
                offsets[0], offsets[1]
            ),
            Self::NotAlong { .. } => {
                write!(f, "the face is not one of the edge's faces")
            }
            Self::ChamferNeedsChord { section } => {
                write!(
                    f,
                    "a chamfer takes a chord or conic section, not a {section} section"
                )
            }
            Self::OffsetsNeedChord { section } => {
                write!(
                    f,
                    "two offsets take a chord section, not a {section} section"
                )
            }
            Self::TouchesNeedsLeadIn { section } => write!(
                f,
                "only a lead-in is asked by the circle it touches, not a {section} section"
            ),
            Self::LeadInBesideBend { .. } => write!(
                f,
                "a lead-in is built between two flat faces or along the rim of a round one, and a \
                 face at the edge bends across the round"
            ),
            Self::SectionLeavesFace { by, .. } => write!(
                f,
                "a smooth round of this size passes out through a face that bends beside it, by {by} mm; \
                 a smaller or a circular one may fit"
            ),
            Self::AreaNotEqual { more, .. } => write!(
                f,
                "a round of equal area of this size would take about {:.0} % {} than the circular one beside a \
                 face that bends, more than the 5 % allowed; a smaller or a circular one may fit",
                100.0 * more.abs(),
                if *more < 0.0 { "less" } else { "more" }
            ),
            Self::Law { cause } => write!(f, "the size law does not build: {cause}"),
            Self::LawNotOnEdge { .. } => write!(
                f,
                "the size law's vertex is not an end of the edge (or the edge \
                 is closed)"
            ),
            Self::LawNotMapped { .. } => {
                write!(
                    f,
                    "the size law at the edge was read without its edge's map"
                )
            }
            Self::LawNotPositive { low, .. } => write!(
                f,
                "the size law at the edge falls to {low} mm, not above zero, on the edge"
            ),
            Self::LawEndsApart {
                start,
                end,
                tolerance,
                ..
            } => write!(
                f,
                "the size law on the closed edge starts at {start} mm and ends at {end} mm, \
                 more than {tolerance} mm apart, at the edge's one vertex"
            ),
            Self::LawKnots {
                degree,
                knots,
                values,
            } => write!(
                f,
                "a B-spline law of degree {degree} with {knots} knots and {values} values is \
                 not a clamped law of degree 1 to 3"
            ),
            Self::LawPinched { at } => {
                write!(f, "the size law is zero at its interior break {at}")
            }
            Self::LawValues { values } => write!(
                f,
                "a B-spline law of {values} control values has more than {LAW_VALUES_MAX}"
            ),
            Self::LawLength { .. } => {
                write!(f, "the edge has no length a size law can run along")
            }
            Self::LawBreaks { .. } => {
                write!(f, "the edge runs across a break of its size law")
            }
            Self::LawChain { .. } => write!(
                f,
                "a size law's chain of edges does not run on through the edge as one \
                 open tangent chain from its start"
            ),
            Self::ChamferThroughFace { fits, .. } => {
                write!(
                    f,
                    "the chamfer's line would run through a face beside its edge: the chamfer is \
                     larger than that face"
                )?;
                match fits {
                    Some(fits) => write!(f, "; a chamfer of {} mm clears it", fits.mm()),
                    None => Ok(()),
                }
            }
            Self::AngleNotHeld { .. } => write!(
                f,
                "the distance-and-angle chamfer at the edge beside a curved face varies \
                 along the edge (no analytic class holds it)"
            ),
            Self::ConicNotStraight { .. } => write!(
                f,
                "the two-distance fillet's faces at the edge are not two planes or two faces \
                 about the axis of the circle they meet in"
            ),
            Self::ConicFolds { .. } => write!(
                f,
                "the two-distance fillet's setbacks at the edge fold along its curved faces: no \
                 round of those distances is tangent to both"
            ),
            Self::ConicNoRoom { fits, .. } => write!(
                f,
                "the two-distance fillet's setbacks at the edge put a rail off its face; it fits \
                 up to {} mm",
                fits.mm()
            ),
        }
    }
}

impl std::error::Error for SizeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Law { cause } => Some(cause),
            _ => None,
        }
    }
}

impl scx_brep::Located for SizeError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoWedge { edge, .. }
            | Self::AngleTooLarge { edge, .. }
            | Self::Folds { edge, .. }
            | Self::LawNotMapped { edge }
            | Self::LawNotPositive { edge, .. }
            | Self::LawEndsApart { edge, .. }
            | Self::LawBreaks { edge }
            | Self::LawLength { edge, .. }
            | Self::LawChain { edge }
            | Self::AngleNotHeld { edge }
            | Self::LeadInBesideBend { edge }
            | Self::AreaNotEqual { edge, .. }
            | Self::ConicNotStraight { edge }
            | Self::ConicFolds { edge } => edge.loci(),
            Self::NotAlong { edge, face }
            | Self::ChamferThroughFace { edge, face, .. }
            | Self::SectionLeavesFace { edge, face, .. }
            | Self::ConicNoRoom { edge, face, .. } => [edge.loci(), face.loci()].concat(),
            Self::LawNotOnEdge { edge, from } => [edge.loci(), from.loci()].concat(),
            Self::NotPositive { .. }
            | Self::BelowResolution { .. }
            | Self::AngleOutOfRange { .. }
            | Self::ChamferNeedsChord { .. }
            | Self::OffsetsNeedChord { .. }
            | Self::TouchesNeedsLeadIn { .. }
            | Self::Law { .. }
            | Self::LawPinched { .. }
            | Self::LawKnots { .. }
            | Self::LawValues { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{DefSize, EdgeLaw, Held, Size};

    /// A size is as small with laws of up to 99 pieces as it was with eight (24 bytes): the
    /// law's pieces are on the heap behind the `Arc` (row PF1526).
    #[test]
    fn a_size_carries_no_law_storage() {
        assert!(size_of::<Size>() <= 24, "{}", size_of::<Size>());
        assert!(size_of::<EdgeLaw>() <= 128, "{}", size_of::<EdgeLaw>());
    }

    /// A distance and angle turned round keeps its distance and its angle on the face they were
    /// asked on, which is then the other support.
    #[test]
    fn a_held_size_turned_round_stays_on_its_own_face() {
        use scx_num::units::Length;
        let mm = Length::from_mm;
        let held = Held {
            setbacks: [mm(2.0), mm(3.0)],
            angle: Some((0.7, 0)),
        };
        let turned = held.other_way();
        assert_eq!(turned.setbacks, [mm(3.0), mm(2.0)]);
        assert!(
            matches!(turned.size(), DefSize::Angled { distance, on: 1, .. } if distance == mm(2.0))
        );
        assert_eq!(turned.other_way(), held);
    }

    /// Which breaks an edge's share keeps: one is left out only where the piece beyond it reads
    /// as the law does up to the share's end, over all of the stretch and in all.
    #[test]
    fn a_break_is_left_out_only_where_the_law_reads_the_same_without_it() {
        use scx_brep::VertexId;
        use scx_num::units::Length;
        use scx_surface::blend::{LawRound, Measure};
        let kept = |degree: usize, inner: &[f64], values: &[f64]| {
            let knots: Vec<f64> = std::iter::repeat_n(0.0, degree + 1)
                .chain(inner.iter().copied())
                .chain(std::iter::repeat_n(1.0, degree + 1))
                .collect();
            let mm: Vec<Length> = values.iter().map(|&v| Length::from_mm(v)).collect();
            let v = VertexId::from_raw(0);
            let law = EdgeLaw::bspline(
                Measure::Radius,
                LawRound::CrossSection,
                degree,
                &knots,
                &mm,
                v,
            )
            .unwrap();
            let kept = law.breaks_in([0.0, 1.0]).1.len();
            let back = law.reversed().breaks_in([0.0, 1.0]).1.len();
            assert_eq!(kept, back, "{inner:?} {values:?}");
            kept
        };
        let b = 1.0 - 1.0 / 2_147_483_648.0;
        // one value at both ends of the short piece, and 0.6 in its middle
        assert_eq!(kept(2, &[b, b], &[0.4, 0.4, 0.4, 0.8, 0.4]), 1);
        // the same piece leaving its radius by less than anything reads
        assert_eq!(kept(2, &[b, b], &[0.4, 0.4, 0.4, 0.4 + 4e-8, 0.4]), 0);
        // three short pieces on one steep line, each rising 3e-8 where 4e-8 is allowed: they are
        // one piece, and the flat one before them does not stand for all three
        let three = [1.0 - 6e-10, 1.0 - 4e-10, 1.0 - 2e-10];
        let steps = [0.4, 0.4, 0.4 + 3e-8, 0.4 + 6e-8, 0.4 + 9e-8];
        assert_eq!(kept(1, &three, &steps), 1);
        // 2e-6 mm is more than is allowed at any size
        assert_eq!(kept(1, &[b], &[100.0, 100.0, 100.0 + 2e-6]), 1);
        assert_eq!(kept(1, &[b], &[100.0, 100.0, 100.0 + 2e-7]), 0);
        // a law that ends in a point keeps its end, however slight the fall
        assert_eq!(kept(1, &[b], &[0.4, 1e-9, 0.0]), 1);
    }

    /// A law run the other way is its own mirror (row `PF4819`): pieces and values reversed,
    /// breaks at `1 - b`, the same corners; twice, the law itself; `starting_at` moves only
    /// the start vertex.
    #[test]
    fn a_reversed_law_is_the_mirror_of_the_law() {
        use scx_brep::VertexId;
        use scx_num::units::Length;
        use scx_surface::blend::{LawRound, Measure};
        let mm = Length::from_mm;
        let (v0, v1) = (VertexId::from_raw(0), VertexId::from_raw(1));
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            1,
            &[0.0, 0.0, 0.25, 1.0, 1.0],
            &[mm(0.1), mm(0.3), mm(0.2)],
            v0,
        )
        .unwrap();
        let back = law.clone().reversed();
        assert_eq!(back.breaks(), &[0.0, 0.75, 1.0]);
        assert_eq!(back.values(0), &[0.2, 0.3]);
        assert_eq!(back.values(1), &[0.3, 0.1]);
        assert_eq!(back.corner(1), law.corner(1));
        assert_eq!(back.from(), v0);
        assert_eq!(back.clone().reversed(), law);
        let moved = back.starting_at(v1);
        assert_eq!((moved.from(), moved.values(1)), (v1, &[0.3, 0.1][..]));
    }
}
