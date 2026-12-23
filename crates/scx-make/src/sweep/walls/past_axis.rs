// Written for solidcorex. Apache-2.0.
//! The walls about a bend whose legs are mitred past its axis ([`mitred`](super::super::mitred),
//! row `PF5371`), written as one boundary.
//!
//! Past the axis nothing is turned: each leg's wall runs to the plane through the axis that
//! halves the turn, where it meets the other leg's. So a profile vertex past the axis takes one
//! place for both of the arc piece's sections, the point where its two rails meet
//! ([`Mitre::place`]), and a segment past it is one edge there, between the two legs' walls.
//!
//! A segment crossing the axis is cut there ([`Bit`]), at the arc piece's two sections only: its
//! leg wall stays one face, with a corner on the axis. Where that corner is within the resolution
//! of the segment's own end, the two are one vertex, at the mitre: the vertex, the edge and its
//! use on the turned wall record how far apart they are.
//!
//! A line that rises along the axis by no more than the resolution turns as a plane, at its middle
//! height, as on every bend ([`super::wall`]), what lies between the two recorded
//! ([`flattened`]); that plane has no pole, and each edge of its
//! face records how far off it runs. Any other line cut at the axis turns as the cone it is, whose
//! apex is the cut, however slight its slant: a cylinder would not reach the axis.
//!
//! A line square to the axis sweeps one plane along the legs and round the bend: one face
//! ([`Build::flat`]), which needs no corner on the axis at all. Where the profile passes the axis by
//! no more than the resolution, it is three faces, as on a bend the profile only touches.

use crate::assembly::runs_off_by;
use crate::flat_side::{flattened, lies_flat, sizes, square_to};

use super::{
    AngleAxis, AngleLine2, Arc, Arc2, Arcs, BTreeMap, Build, Curve, Curve2, Defect, EdgeId,
    EdgeUse, Extent1d, FaceId, Length, Line2, LoopRecord, MakeError, Place, Plane, Point2, Point3,
    Removed, Run, Segment, Sense, Spindle, Surface, TAU, Turning, Unsupported, UseGeom, Vec2, Vec3,
    Verdict, VertexId, Wall, fmath, rail_length, rail_width,
};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;

/// An end of a [`Bit`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Tip {
    /// The outer loop's vertex.
    Vertex(usize),
    /// The segment's own point on the axis, by [`Mitre::axis`].
    Axis(usize),
}

/// A part of an outer segment on one side of a bend's axis, running the segment's way.
#[derive(Debug, Clone)]
pub(super) struct Bit {
    segment: Segment,
    circle: Option<Arc2>,
    far: bool,
    tips: [Tip; 2],
    /// Which ends were made one with a vertex past them.
    joined: [bool; 2],
    /// How far such a vertex stands at most off what is written to end there, and the bit's
    /// edge off the wall it turns ([`Bent::stands_off`]).
    off: f64,
}

/// Bits short of the axis that turn as one wall: one, or a circle's two about its start.
#[derive(Debug, Clone)]
pub(super) struct Sector {
    bits: Vec<usize>,
    circle: Option<Arc2>,
    surface: Surface,
    /// A cone's or a revolution's `v` at the segment's start and end.
    v: Option<[f64; 2]>,
    /// What laying the segment on a plane leaves out or fills ([`flattened`]).
    removed: Option<Removed>,
}

/// An outer segment cut at a bend's axis.
#[derive(Debug, Clone)]
pub(super) struct CutItem {
    bits: Vec<Bit>,
    sectors: Vec<Sector>,
}

/// A bend whose legs are mitred past its axis.
#[derive(Debug, Clone)]
pub(super) struct Mitre {
    /// Where the profile past the axis lies on the plane that halves the turn.
    pub(super) place: Place,
    /// Points of cut segments on the axis.
    axis: Vec<Point3>,
    /// By outer item: whether it lies past the axis whole.
    pub(super) far: Vec<bool>,
    /// By loop and item: whether it is a line square to the axis, one plane with its legs',
    /// where the profile passes the axis by over the resolution.
    pub(super) flat: Vec<Vec<bool>>,
    pub(super) cut: BTreeMap<usize, CutItem>,
}

impl Mitre {
    /// Whether arc piece's wall of item `i` is not the item's own, whole.
    pub(super) fn shapes(&self, i: usize) -> bool {
        self.far.get(i) == Some(&true) || self.is_flat(0, i) || self.cut.contains_key(&i)
    }

    fn is_flat(&self, l: usize, i: usize) -> bool {
        self.flat.get(l).and_then(|f| f.get(i)) == Some(&true)
    }

    /// The vertices made one with a segment's point on the axis, and how far off it they are.
    pub(super) fn stand_off(&self) -> BTreeMap<usize, f64> {
        let mut out = BTreeMap::new();
        for b in self.cut.values().flat_map(|c| &c.bits) {
            for (tip, joined) in b.tips.iter().zip(b.joined) {
                if let Tip::Vertex(j) = *tip
                    && joined
                    && b.off > 0.0
                {
                    let at = out.entry(j).or_insert(0.0_f64);
                    *at = at.max(b.off);
                }
            }
        }
        out
    }
}

/// A mitred arc piece as its walls read it: its run about the axis, the profile's place at its
/// start, the tangent there, the direction to the axis in the profile and the axis' distance.
#[derive(Debug, Clone, Copy)]
pub(super) struct Bent {
    pub(super) piece: usize,
    pub(super) run: Run,
    /// The profile's axes at the path's start, where the turns before the bend are proved to keep
    /// the axis as it stood to them ([`crate::flat_side::level`]).
    pub(super) drawn: Option<[Vec3; 2]>,
    pub(super) start: Place,
    pub(super) tangent: Vec3,
    pub(super) toward: (f64, f64),
    pub(super) radius: f64,
    /// The rounding of a distance from the axis.
    pub(super) pad: f64,
    pub(super) zone: f64,
}

impl Bent {
    fn angle(&self) -> f64 {
        match self.run {
            Run::Arc { angle, .. } => angle.abs(),
            Run::Line => 0.0,
        }
    }

    /// How far past the axis `q` lies, and its place along it.
    fn past(&self, q: Point2) -> (f64, f64) {
        let d = self.toward;
        (q.x * d.0 + q.y * d.1 - self.radius, q.y * d.0 - q.x * d.1)
    }

    /// The profile's place on the plane through the axis that halves the turn: each point moved
    /// along the first leg as far as it lies past the axis times the half turn's tangent, where
    /// the second leg's line through it passes too.
    pub(super) fn mitre(&self) -> Place {
        let back = self.tangent * fmath::tan(0.5 * self.angle());
        let s = &self.start;
        Place {
            at: s.at + back * self.radius,
            ex: s.ex - back * self.toward.0,
            ey: s.ey - back * self.toward.1,
            rigid: false,
        }
    }

    /// Whether the vertex at `q` takes one place for both sections: past the axis, or short of
    /// it so little that its circle round the axis is no longer than the resolution.
    pub(super) fn meets(&self, q: Point2) -> bool {
        if self.past(q).0 > -self.pad {
            return true;
        }
        let from = self.start.point(q);
        // (an arc's length reads its start and its turn alone)
        rail_length(self.run, from, from).above(self.zone) != Verdict::Yes
            || rail_width(self.run, from).is_some_and(|w| w.above(self.zone) != Verdict::Yes)
    }

    fn beside(&self, reach: f64, apart: f64) -> MakeError {
        MakeError::Unsupported(Unsupported::WallsBesideAxis {
            piece: self.piece,
            reach,
            apart,
        })
    }
    fn longer(&self, a: Point3, b: Point3) -> bool {
        rail_length(Run::Line, a, b).above(self.zone) == Verdict::Yes
    }

    /// `q`, a point of the profile on the axis, as the point of the axis it is.
    fn on_axis(&self, q: Point2) -> Point3 {
        let p = self.start.point(q);
        match self.run {
            Run::Arc { foot, axis, .. } => foot + axis * (p - foot).dot(axis),
            Run::Line => p,
        }
    }

    /// Whether `s` is a line square to the axis.
    fn square(&self, s: Option<&Segment>) -> bool {
        matches!(s, Some(s @ Segment::Line { .. })
            if (self.past(s.start()).1 - self.past(s.end()).1).abs() <= self.pad)
    }

    /// Where segment `s` (its circle `circle`) crosses the axis inside itself, in its order.
    fn crossings(&self, s: &Segment, circle: Option<&Arc2>) -> Vec<Point2> {
        let (a, b) = (s.start(), s.end());
        let Some(g) = circle else {
            let (ma, mb) = (self.past(a).0, self.past(b).0);
            if ma.abs() <= self.pad || mb.abs() <= self.pad || (ma > 0.0) == (mb > 0.0) {
                return Vec::new();
            }
            let t = ma / (ma - mb);
            return vec![Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y))];
        };
        let (m, _) = self.past(g.centre);
        let half = ((g.radius - m) * (g.radius + m)).max(0.0).sqrt();
        if half <= self.pad {
            return Vec::new();
        }
        let d = self.toward;
        let mut found: Vec<(f64, Point2)> = [half, -half]
            .into_iter()
            .filter_map(|h| {
                let w = (-m * d.0 - h * d.1, -m * d.1 + h * d.0);
                let on = (fmath::atan2(w.1, w.0) - g.a0).rem_euclid(TAU);
                let at = if g.sense == Sense::Forward {
                    on
                } else {
                    g.sweep - on
                };
                let q = Point2::new(g.centre.x + w.0, g.centre.y + w.1);
                // an end on the axis to rounding is the crossing
                let inside = on < g.sweep
                    && on > 0.0
                    && [a, b]
                        .iter()
                        .all(|&e| self.past(e).0.abs() > self.pad || e.distance(q) > self.zone);
                inside.then_some((at, q))
            })
            .collect();
        found.sort_by(|x, y| x.0.total_cmp(&y.0));
        found.into_iter().map(|(_, q)| q).collect()
    }

    /// The outer loop's items cut at the axis: `items` with their circles, `meets` by vertex
    /// ([`Bent::meets`]), `at` naming an item; the `holes`' segments, `None` for a joined run's,
    /// and the bend's two `sections`.
    ///
    /// # Errors
    ///
    /// [`Unsupported::WallsBesideAxis`] where two points on the axis, or one and a vertex short
    /// of it, are one place to the resolution; the surfaces'.
    pub(super) fn cut(
        &self,
        items: &[(Segment, Option<Arc2>, bool)],
        (holes, sections): (&[Vec<Option<Segment>>], [Place; 2]),
        meets: &[bool],
        at: impl Fn(usize) -> super::SegmentRef,
    ) -> Result<Mitre, MakeError> {
        let place = self.mitre();
        let n = items.len();
        // a joined run's first segment stands for a curve: no line
        let whole: Vec<Option<Segment>> = items
            .iter()
            .map(|&(s, _, run)| (!run).then_some(s))
            .collect();
        // past the axis by no more than the resolution, the faces are those of a bend on it
        let one = items
            .iter()
            .zip(meets)
            .any(|((s, ..), &on)| on && self.past(s.start()).0 > self.zone + self.pad)
            || items.iter().any(|&(s, circle, _)| {
                circle.is_some()
                    && super::reach(core::slice::from_ref(&s), self.toward, self.zone)
                        > self.radius + self.zone + self.pad
            });
        let mut out = Mitre {
            place,
            axis: Vec::new(),
            far: vec![false; n],
            flat: core::iter::once(&whole[..])
                .chain(holes.iter().map(Vec::as_slice))
                .map(|l| l.iter().map(|s| one && self.square(s.as_ref())).collect())
                .collect(),
            cut: BTreeMap::new(),
        };
        let on = |j: usize| meets.get(j) == Some(&true);
        for (i, &(s, circle, run)) in items.iter().enumerate() {
            let next = (i + 1) % n.max(1);
            let line = matches!(s, Segment::Line { .. }) && !run;
            // a line square to the axis stays in its plane, wherever its far end is met
            if line && self.square(Some(&s)) {
                continue;
            }
            // a free curve lies on one side ([`super::super::mitred::mitres`])
            let whole = (line || run || circle.is_none()) && on(i) && on(next);
            if whole {
                if let Some(f) = out.far.get_mut(i) {
                    *f = true;
                }
                continue;
            }
            if run || !(line || circle.is_some()) {
                continue;
            }
            let crossings = self.crossings(&s, circle.as_ref());
            if crossings.is_empty() {
                let middle = self.past(s.point_at(0.5)).0;
                if on(i)
                    && on(next)
                    && middle > 0.0
                    && let Some(f) = out.far.get_mut(i)
                {
                    *f = true;
                }
                continue;
            }
            let mut stops = vec![(s.start(), Tip::Vertex(i))];
            for q in crossings {
                stops.push((q, Tip::Axis(out.axis.len())));
                out.axis.push(self.on_axis(q));
            }
            stops.push((s.end(), Tip::Vertex(next)));
            let mut bits = Vec::new();
            for w in stops.windows(2) {
                let &[(p, from), (q, to)] = w else { continue };
                let (segment, part) = match (s, circle) {
                    (Segment::Arc { .. } | Segment::Circle { .. }, Some(g)) => (
                        Segment::Arc {
                            centre: g.centre,
                            start: p,
                            end: q,
                            sense: g.sense,
                        },
                        Some(Arc2::between(g.centre, [p, q], g.sense, Some(g.radius))),
                    ),
                    _ => (Segment::line(p, q), None),
                };
                let far = self.past(segment.point_at(0.5)).0 > 0.0;
                bits.push(Bit {
                    segment,
                    circle: part,
                    far,
                    tips: [from, to],
                    joined: [false; 2],
                    off: 0.0,
                });
            }
            let point = |t: Tip, q: Point2| match t {
                Tip::Vertex(j) if on(j) => place.point(q),
                Tip::Vertex(_) => self.start.point(q),
                Tip::Axis(_) => self.on_axis(q),
            };
            // an end's bit shorter than the resolution is that end's vertex
            for last in [false, true] {
                let k = if last { bits.len() - 1 } else { 0 };
                let Some(bit) = bits.get(k).cloned() else {
                    continue;
                };
                let ends = [bit.segment.start(), bit.segment.end()];
                let [p, q] = [point(bit.tips[0], ends[0]), point(bit.tips[1], ends[1])];
                let tip = if last { bit.tips[1] } else { bit.tips[0] };
                let Tip::Vertex(j) = tip else { continue };
                if bits.len() < 2 || self.longer(p, q) {
                    continue;
                }
                if !on(j) {
                    return Err(self.beside(
                        self.past(s.end()).0.max(self.past(s.start()).0),
                        p.distance(q),
                    ));
                }
                bits.remove(k);
                let k = if last { bits.len() - 1 } else { 0 };
                if let Some(b) = bits.get_mut(k) {
                    let ([t0, t1], [j0, j1]) = (&mut b.tips, &mut b.joined);
                    let (t, j) = if last { (t1, j1) } else { (t0, j0) };
                    (*t, *j) = (tip, true);
                }
            }
            if bits.iter().all(|b| b.far) {
                if let Some(f) = out.far.get_mut(i) {
                    *f = true;
                }
                continue;
            }
            let sectors = self.sectors(&bits, &s, at(i))?;
            for (j, b) in bits.iter_mut().enumerate() {
                if b.joined.contains(&true) {
                    let wall = sectors.iter().find(|s| s.bits.contains(&j));
                    let tip = |t: Tip, section: &Place, q: Point2| match t {
                        Tip::Vertex(j) if on(j) => Some(place.point(q)),
                        Tip::Vertex(_) => Some(section.point(q)),
                        Tip::Axis(a) => out.axis.get(a).copied(),
                    };
                    // a vertex's own place in the profile, not the cut's
                    let own = |t: Tip, q: Point2| match t {
                        Tip::Vertex(j) => items.get(j).map_or(q, |(s, ..)| s.start()),
                        Tip::Axis(_) => q,
                    };
                    let ends = [
                        (b.tips[0], own(b.tips[0], b.segment.start())),
                        (b.tips[1], own(b.tips[1], b.segment.end())),
                    ];
                    let mut at = Vec::with_capacity(2);
                    for section in &sections {
                        let [a, z] = ends.map(|(t, q)| tip(t, section, q));
                        let (a, z) = a.zip(z).ok_or(MakeError::Defect(Defect::Interval))?;
                        at.push((*section, [a, z]));
                    }
                    b.off = self.stands_off(b, wall, &place, &at)?;
                }
            }
            out.cut.insert(i, CutItem { bits, sectors });
        }
        // no two of the bend's points on its axis are one place
        let vertices: Vec<(Tip, Point3)> = items
            .iter()
            .enumerate()
            .filter(|&(j, _)| on(j))
            .map(|(j, (s, ..))| (Tip::Vertex(j), place.point(s.start())))
            .collect();
        let used: Vec<Tip> = out
            .cut
            .values()
            .flat_map(|c| c.bits.iter().flat_map(|b| b.tips))
            .collect();
        for (a, &p) in out.axis.iter().enumerate() {
            if !used.contains(&Tip::Axis(a)) {
                continue;
            }
            let others = out
                .axis
                .iter()
                .enumerate()
                .filter(|&(b, _)| b > a && used.contains(&Tip::Axis(b)))
                .map(|(_, &q)| q)
                .chain(vertices.iter().map(|&(_, q)| q));
            for q in others {
                if !self.longer(p, q) {
                    return Err(self.beside(0.0, p.distance(q)));
                }
            }
        }
        Ok(out)
    }

    /// An upper bound on how far a vertex made one with a cut's end stands off everything written
    /// to end there, and the edge between a bit's vertices off the wall it turns (`wall`, for a
    /// bit short of the axis): `at` the bend's sections with the bit's vertices there.
    ///
    /// Each point is the one the body holds, a curve's end or the wall's at the use's own
    /// parameters, enclosed in interval arithmetic: the wall's apex is rebuilt from its frame and
    /// slope, so along a tall profile it stands off the cut's point on the axis by the rounding of
    /// the height. A straight edge and the wall's line it lies along are run at one rate, each
    /// affine, so they are farthest apart at an end.
    fn stands_off(
        &self,
        bit: &Bit,
        wall: Option<&Sector>,
        mitre: &Place,
        at: &[(Place, [Point3; 2])],
    ) -> Result<f64, MakeError> {
        let defect = || MakeError::Defect(Defect::Interval);
        let turn = match self.run {
            Run::Arc { angle, .. } => Arcs::turn(1.0).parameter(angle),
            Run::Line => return Err(defect()),
        };
        let ivl = |p: Point3| p.map(Ivl::from);
        let between = |a: Point3<Ivl>, b: Point3<Ivl>| {
            let d = b - a;
            (d.x.square() + d.y.square() + d.z.square()).sqrt().hi
        };
        let mut most = 0.0_f64;
        // a gap that is not a number is no bound, whatever the others are
        let mut apart =
            |gap: f64| most = most.max(if gap.is_finite() { gap } else { f64::INFINITY });
        for (&(ref section, ends), u) in at.iter().zip([0.0, turn]) {
            if let Some(g) = &bit.circle {
                let place = if bit.far { mitre } else { section };
                let (curve, along) = super::arc_curve(place, g, None)?;
                let mut stops = [along.min(), along.max()];
                if g.sense == Sense::Reversed {
                    stops.reverse();
                }
                for ((t, p), joined) in stops.into_iter().zip(ends).zip(bit.joined) {
                    if joined {
                        apart(between(ivl(p), curve.enclose_over(t, t)));
                    }
                }
            } else if !bit.far {
                let line = Curve::Line(scx_curve::Line::new(ends[0], ends[1] - ends[0])?);
                let wall = wall.ok_or_else(defect)?;
                for (i, (t, p)) in [0.0, 1.0].into_iter().zip(ends).enumerate() {
                    let edge = line.enclose_over(t, t);
                    apart(between(ivl(p), edge));
                    if let Surface::Plane(plane) = &wall.surface {
                        // the wall runs to the vertex itself, as far off it as that stands
                        apart(off_plane(plane, edge));
                        apart(off_plane(plane, ivl(p)));
                    } else {
                        let v = *wall.v.as_ref().and_then(|v| v.get(i)).ok_or_else(defect)?;
                        apart(between(
                            edge,
                            over(&wall.surface, (u, u), v).ok_or_else(defect)?,
                        ));
                    }
                }
            }
            // the pole the wall closes to there (a plane has none)
            if let Some(w) = wall.filter(|w| !matches!(w.surface, Surface::Plane(_))) {
                for (i, (p, joined)) in ends.into_iter().zip(bit.joined).enumerate() {
                    let pole = match (&w.surface, w.v) {
                        (_, Some(v)) => {
                            let v = *v.get(i).ok_or_else(defect)?;
                            over(&w.surface, (turn.min(0.0), turn.max(0.0)), v)
                                .ok_or_else(defect)?
                        }
                        (Surface::Sphere(s), None) => {
                            let near = s.poles().map(|q| q.v);
                            let dist = |v: f64| s.point(Point2::new(0.0, v)).distance(p);
                            let v = if dist(near[0]) <= dist(near[1]) {
                                near[0]
                            } else {
                                near[1]
                            };
                            over(&w.surface, (turn.min(0.0), turn.max(0.0)), v)
                                .ok_or_else(defect)?
                        }
                        _ => return Err(defect()),
                    };
                    if joined {
                        apart(between(ivl(p), pole));
                    }
                }
            }
        }
        if most.is_infinite() {
            return Err(defect());
        }
        Ok(most)
    }

    /// The walls the bits short of the axis turn, of the segment `given`.
    fn sectors(
        &self,
        bits: &[Bit],
        given: &Segment,
        at: super::SegmentRef,
    ) -> Result<Vec<Sector>, MakeError> {
        let Run::Arc {
            foot,
            axis,
            u,
            angle,
        } = self.run
        else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let whole = matches!(given, Segment::Circle { .. });
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for (j, b) in bits.iter().enumerate() {
            if !b.far {
                groups.push(vec![j]);
            }
        }
        // a circle's two bits about its start turn as one
        if whole
            && groups.len() > 1
            && let (Some(first), Some(last)) = (bits.first(), bits.last())
            && !first.far
            && !last.far
            && let Some(tail) = groups.pop()
            && let Some(g) = groups.first_mut()
        {
            g.splice(0..0, tail);
        }
        groups
            .into_iter()
            .map(|group| {
                let (Some(a), Some(b)) = (
                    group.first().and_then(|&j| bits.get(j)),
                    group.last().and_then(|&j| bits.get(j)),
                ) else {
                    return Err(MakeError::Defect(Defect::Interval));
                };
                let ends = [a.segment.start(), b.segment.end()];
                let surface;
                let mut v = None;
                let mut removed = None;
                let circle = a
                    .circle
                    .map(|g| Arc2::between(g.centre, ends, g.sense, Some(g.radius)));
                if let Some(g) = circle {
                    let centre = self.start.point(g.centre) - foot;
                    let sphere = centre.dot(u).abs() <= self.pad;
                    surface = if sphere {
                        let frame = super::Frame::new(foot + axis * centre.dot(axis), axis, u)
                            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                        Surface::Sphere(super::Sphere::new(
                            frame,
                            Length::from_mm(g.radius),
                            g.sense,
                        )?)
                    } else {
                        let spindle = Spindle::of(&self.start, &g)?
                            .ok_or(MakeError::Unsupported(Unsupported::SpindleTorus { at }))?;
                        let d = spindle.generator.domain();
                        v = Some([d.max(), d.min()]);
                        super::revolution(spindle.generator, foot, axis)?
                    };
                } else {
                    let on = ends.map(|q| self.past(q).0.abs() <= self.pad);
                    // a plane where the line rises along the axis by no more than the
                    // resolution; else its own cone, whose apex is its end on the axis: no
                    // cylinder, however near the axis its other end
                    let height = |q: Point2| (self.start.point(q) - foot).dot(axis);
                    let flat = lies_flat(height(ends[0]), height(ends[1]), self.zone);
                    surface = super::wall(
                        self.run,
                        (&self.start, false, true),
                        [&self.start, &self.start],
                        self.tangent,
                        (
                            &a.segment,
                            None,
                            None,
                            Turning::InPlace {
                                piece: self.piece,
                                foot: on,
                                ends: on,
                            },
                        ),
                        at,
                        if flat { self.zone } else { self.pad },
                    )?;
                    let square = self
                        .drawn
                        .is_some_and(|axes| square_to([given.start(), given.end()], axes, axis));
                    if flat && !square {
                        let [a, b] = ends.map(|q| self.start.point(q));
                        let turns = (self.piece + 1) as f64;
                        let size = sizes(&[foot, self.start.at, a, b]) * turns;
                        removed = Some(flattened([a, b], (foot, axis), angle, size));
                    }
                    if let Surface::Cone(c) = &surface {
                        let apex = c.pole().v;
                        let o = c.frame().origin();
                        let [a, b] = [(ends[0], on[0]), (ends[1], on[1])].map(|(q, on)| {
                            if on {
                                apex
                            } else {
                                (self.start.point(q) - o).dot(axis)
                            }
                        });
                        v = Some([a, b]);
                    }
                }
                Ok(Sector {
                    bits: group,
                    circle,
                    surface,
                    v,
                    removed,
                })
            })
            .collect()
    }
}

/// The wall `surface` over a stretch of its turn at one `v`, enclosed.
pub(super) fn over(surface: &Surface, (u0, u1): (f64, f64), v: f64) -> Option<Point3<Ivl>> {
    let b = surface.box_over(Extent2d::from_bounds(u0, v, u1, v)?)?;
    let (lo, hi) = (b.min(), b.max());
    Some(Point3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    ))
}

/// An upper bound on how far `d` runs along the normal of `plane`, either way; not finite where
/// there is none.
fn across(plane: &Plane, d: Vec3<Ivl>) -> f64 {
    let n = plane.frame().z().as_vec().map(Ivl::from);
    let length = (n.x.square() + n.y.square() + n.z.square()).sqrt();
    ((d.x * n.x + d.y * n.y + d.z * n.z) / length).mag()
}

/// An upper bound on how far `p` stands off `plane` ([`across`]).
fn off_plane(plane: &Plane, p: Point3<Ivl>) -> f64 {
    across(plane, p - plane.frame().origin().map(Ivl::from))
}

/// An upper bound on how far the edge over `along` of `curve`, a line or a circle, runs off
/// `plane`: a line is farthest off at an end, and a circle by no more than its centre and its
/// radius times the plane's tilt to it.
pub(super) fn runs_off(plane: &Plane, curve: &Curve, along: Extent1d) -> Option<f64> {
    let off = match curve {
        Curve::Line(_) => {
            let [a, b] =
                [along.min(), along.max()].map(|t| off_plane(plane, curve.enclose_over(t, t)));
            if a.is_finite() && b.is_finite() {
                a.max(b)
            } else {
                return None;
            }
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let [x, y] =
                [f.x(), f.y()].map(|d| Ivl::from(across(plane, d.as_vec().map(Ivl::from))));
            let tilt = (x.square() + y.square()).sqrt() * Ivl::from(c.radius().mm());
            (Ivl::from(off_plane(plane, f.origin().map(Ivl::from))) + tilt).mag()
        }
        _ => return None,
    };
    off.is_finite().then_some(off)
}

/// What [`Build`] has made of the mitred bends.
#[derive(Default)]
pub(super) struct Made {
    /// By `(arc piece, axis point)`.
    axis: BTreeMap<(usize, usize), VertexId>,
    /// By `(section, item, bit)`, a far bit's under its arc piece's first section.
    bits: BTreeMap<(usize, usize, usize), (EdgeId, Sense)>,
    /// By `(first piece, loop, item)`.
    flats: BTreeMap<(usize, usize, usize), FaceId>,
}

type Uses = Vec<(EdgeId, Sense)>;

fn backward(uses: Uses) -> Uses {
    uses.into_iter()
        .rev()
        .map(|(e, s)| (e, s.reversed()))
        .collect()
}

impl Build<'_, '_> {
    /// The mitred bend one of whose two sections is `k`, by its arc piece.
    fn mitred_at(&self, k: usize) -> Option<usize> {
        let k = k % self.plan.sections.len().max(1);
        let n = self.plan.runs.len();
        let is = |p: usize| self.plan.mitres.get(p).is_some_and(Option::is_some);
        let before = if k == 0 {
            self.plan.closed.then(|| n.saturating_sub(1))
        } else {
            Some(k - 1)
        };
        Some(k)
            .filter(|&p| is(p))
            .or_else(|| before.filter(|&p| is(p)))
    }

    fn mitre(&self, p: usize) -> Option<&Mitre> {
        self.plan.mitres.get(p).and_then(Option::as_ref)
    }

    /// The outer item `i`'s place in section `k` where it lies past the axis of a mitred bend
    /// there.
    pub(super) fn far_place(&self, k: usize, l: usize, i: usize) -> Option<Place> {
        let m = self.mitre(self.mitred_at(k).filter(|_| l == 0)?)?;
        (m.far.get(i) == Some(&true)).then_some(m.place)
    }

    fn tip(&mut self, k: usize, p: usize, tip: Tip) -> Result<VertexId, MakeError> {
        let a = match tip {
            Tip::Vertex(j) => return self.vertex(k, 0, j),
            Tip::Axis(a) => a,
        };
        if let Some(&v) = self.past.axis.get(&(p, a)) {
            return Ok(v);
        }
        let at = self
            .mitre(p)
            .and_then(|m| m.axis.get(a))
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let v = self.asm.vertex(at)?;
        self.past.axis.insert((p, a), v);
        Ok(v)
    }

    /// Bit `j` of item `i` cut at the axis of arc piece `p`, in section `k`.
    fn bit(
        &mut self,
        k: usize,
        (p, i, j): (usize, usize, usize),
    ) -> Result<(EdgeId, Sense), MakeError> {
        let (bit, mitre) = self
            .mitre(p)
            .and_then(|m| Some((m.cut.get(&i)?.bits.get(j)?.clone(), m.place)))
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let (k, place) = self.section(if bit.far { p } else { k })?;
        if let Some(&e) = self.past.bits.get(&(k, i, j)) {
            return Ok(e);
        }
        let place = if bit.far { mitre } else { place };
        let ends = [self.tip(k, p, bit.tips[0])?, self.tip(k, p, bit.tips[1])?];
        let reach = runs_off_by(bit.off);
        let e = match (&bit.circle, reach) {
            (None, None) => self.asm.line(ends[0], ends[1])?,
            (None, reach) => {
                let [a, b] = [self.asm.point(ends[0])?, self.asm.point(ends[1])?];
                let along = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
                let line = Curve::Line(scx_curve::Line::new(a, b - a)?);
                (
                    self.asm.edge_within(line, along, ends, reach)?,
                    Sense::Forward,
                )
            }
            (Some(g), reach) => {
                let (curve, along) = super::arc_curve(&place, g, None)?;
                let ends = match g.sense {
                    Sense::Forward => ends,
                    Sense::Reversed => [ends[1], ends[0]],
                };
                (self.asm.edge_within(curve, along, ends, reach)?, g.sense)
            }
        };
        self.past.bits.insert((k, i, j), e);
        Ok(e)
    }

    /// Item `i` in section `k`, its edges in its order: more than one where a mitred bend's
    /// axis cuts it there.
    fn chain(&mut self, k: usize, l: usize, i: usize) -> Result<Uses, MakeError> {
        let cut = self.mitred_at(k).filter(|_| l == 0).and_then(|p| {
            let c = self.mitre(p)?.cut.get(&i)?;
            Some((p, c.bits.len()))
        });
        match cut {
            None => Ok(vec![self.rim(k, l, i)?]),
            Some((p, n)) => (0..n).map(|j| self.bit(k, (p, i, j))).collect(),
        }
    }

    /// The wall of loop `l`'s item `i` along piece `p` where a mitred bend shapes it, else
    /// `None`.
    pub(super) fn past_axis(
        &mut self,
        p: usize,
        l: usize,
        i: usize,
    ) -> Result<Option<Wall>, MakeError> {
        if let Some(w) = self.flat(p, l, i)? {
            return Ok(Some(w));
        }
        if l != 0 {
            return Ok(None);
        }
        if let Some(m) = self.mitre(p) {
            if m.far.get(i) == Some(&true) {
                return Ok(Some(Wall::Buried));
            }
            let Some(c) = m.cut.get(&i) else {
                return Ok(None);
            };
            let sectors = c.sectors.clone();
            let mut faces = Vec::with_capacity(sectors.len());
            for s in &sectors {
                let f = self.sector(p, i, s)?;
                if let Some(r) = s.removed {
                    self.leave_out(f, r);
                }
                faces.push(f);
            }
            return Ok(Some(match faces[..] {
                [f] => Wall::Face(f),
                [before, after] => Wall::Split { before, after },
                _ => Wall::Pieces(faces),
            }));
        }
        let cut = [p, p + 1].into_iter().any(|k| {
            self.mitred_at(k)
                .and_then(|b| self.mitre(b))
                .is_some_and(|m| m.cut.contains_key(&i))
        });
        if !cut {
            return Ok(None);
        }
        let surface = self.surface(p, 0, i)?;
        let mut uses = self.chain(p, 0, i)?;
        uses.push(self.rail(p, 0, i + 1)?);
        uses.extend(backward(self.chain(p + 1, 0, i)?));
        uses.extend(backward(vec![self.rail(p, 0, i)?]));
        let sides = self.outer_sides()?;
        Ok(Some(Wall::Face(self.asm.face_between(
            surface,
            &[uses],
            sides,
        )?)))
    }

    fn surface(&self, p: usize, l: usize, i: usize) -> Result<Surface, MakeError> {
        self.plan
            .surfaces
            .get(p)
            .and_then(|w| w.get(l))
            .and_then(|w| w.get(i))
            .cloned()
            .flatten()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn outer_sides(&self) -> Result<[super::ShellId; 2], MakeError> {
        self.sides
            .first()
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    /// The one plane item `i` sweeps along the legs of the mitred bends about piece `p` and
    /// round them; `None` where the item is not square to such a bend's axis there.
    fn flat(&mut self, p: usize, l: usize, i: usize) -> Result<Option<Wall>, MakeError> {
        let n = self.plan.runs.len();
        let bend = |q: usize| self.mitre(q).is_some_and(|m| m.is_flat(l, i));
        let back = |q: usize| match q.checked_sub(1) {
            Some(b) => Some(b),
            None => self.plan.closed.then(|| n - 1),
        };
        let on = |q: usize| {
            Some(q + 1)
                .filter(|&q| q < n)
                .or_else(|| self.plan.closed.then_some(0))
        };
        let joined = |a: Option<usize>, q: usize| a.filter(|&a| bend(a) || bend(q));
        let mut first = p;
        let mut round = false;
        while let Some(b) = joined(back(first), first) {
            first = b;
            if first == p {
                round = true;
                break;
            }
        }
        if round {
            first = 0;
        }
        let mut pieces = vec![first];
        let mut q = first;
        while let Some(b) = joined(on(q), q) {
            if b == first {
                break;
            }
            pieces.push(b);
            q = b;
        }
        if pieces.len() < 2 {
            return Ok(None);
        }
        // all the way round, also where the path starts inside a leg: no edge across it there
        let round = round || (self.plan.closed && pieces.len() == n);
        if let Some(&f) = self.past.flats.get(&(first, l, i)) {
            return Ok(Some(Wall::Face(f)));
        }
        let leg = pieces
            .iter()
            .copied()
            .find(|&q| !bend(q))
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let surface = self.surface(leg, l, i)?;
        let side = |build: &mut Self, j: usize| {
            let mut uses = Vec::with_capacity(pieces.len());
            for &q in &pieces {
                if !build.on_axis(q, l, j) {
                    uses.push(build.rail(q, l, j)?);
                }
            }
            Ok::<_, MakeError>(uses)
        };
        let (up, down) = (side(self, i + 1)?, backward(side(self, i)?));
        let loops = if round {
            // round a closed path a ring each side, the wider first
            let mut rings = vec![up, down];
            let area = |uses: &Uses| self.enclosed(uses, &surface).abs();
            rings.sort_by(|a, b| area(b).total_cmp(&area(a)));
            rings
        } else {
            let mut uses = self.chain(first, l, i)?;
            uses.extend(up);
            uses.extend(backward(self.chain(q + 1, l, i)?));
            uses.extend(down);
            vec![uses]
        };
        let sides = self
            .sides
            .get(l)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let f = self.asm.face_between(surface, &loops, sides)?;
        self.past.flats.insert((first, l, i), f);
        Ok(Some(Wall::Face(f)))
    }

    /// The area a ring of rails in a plane encloses: its chords' polygon and each arc's piece
    /// past its chord.
    fn enclosed(&self, uses: &Uses, plane: &Surface) -> f64 {
        let Surface::Plane(plane) = plane else {
            return 0.0;
        };
        let normal = plane.frame().z().as_vec();
        let mut sum = 0.0;
        let mut from = None;
        for &(e, s) in uses {
            let Some((curve, along)) = self.asm.curve(e) else {
                continue;
            };
            let [a, b] = [along.min(), along.max()].map(|t| curve.point(t));
            let [a, b] = if s == Sense::Forward { [a, b] } else { [b, a] };
            let o: Point3 = *from.get_or_insert(a);
            sum += 0.5 * (a - o).cross(b - o).dot(normal);
            if let Curve::Circle(c) = curve {
                let t = along.max() - along.min();
                let r = c.radius().mm();
                let way = c.frame().z().as_vec().dot(normal).signum() * s.sign();
                sum += way * 0.5 * r * r * (t - fmath::sin(t));
            }
        }
        sum
    }

    /// One turned wall of a cut item ([`Sector`]), its loop as [`Build::wall`]'s.
    fn sector(&mut self, p: usize, i: usize, s: &Sector) -> Result<FaceId, MakeError> {
        let bits: Vec<Bit> = {
            let all = self
                .mitre(p)
                .and_then(|m| m.cut.get(&i))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            s.bits
                .iter()
                .filter_map(|&j| all.bits.get(j).cloned())
                .collect()
        };
        let (Some(a), Some(b)) = (bits.first().cloned(), bits.last().cloned()) else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let row = |build: &mut Self, k: usize| {
            s.bits
                .iter()
                .map(|&j| build.bit(k, (p, i, j)))
                .collect::<Result<Uses, MakeError>>()
        };
        let (bottom, top) = (row(self, p)?, row(self, p + 1)?);
        let pole = !matches!(s.surface, Surface::Plane(_));
        // the side at one end: a rail, or where the end is on the axis a collapsed edge there
        let side = |build: &mut Self, tip: Tip| {
            if let Tip::Vertex(j) = tip
                && !build.on_axis(p, 0, j)
            {
                let (e, sense) = build.rail(p, 0, j)?;
                return Ok::<_, MakeError>(Some((e, Some(sense))));
            }
            // a plane has no pole there
            if !pole {
                return Ok(None);
            }
            let v = build.tip(p, p, tip)?;
            Ok(Some((build.asm.collapsed(v)?, None)))
        };
        let (start, end) = (side(self, a.tips[0])?, side(self, b.tips[1])?);
        let sides = self.outer_sides()?;
        let off = [(&a, a.joined[0]), (&b, b.joined[1])]
            .map(|(bit, joined)| if joined { bit.off } else { 0.0 });
        let by_hand = matches!(s.surface, Surface::Procedural(_))
            || (matches!(s.surface, Surface::Cone(_)) && off != [0.0; 2]);
        if !by_hand {
            let mut uses = bottom;
            let push = |uses: &mut Uses, side: Option<(EdgeId, Option<Sense>)>, way: Sense| {
                if let Some((e, sense)) = side {
                    let sense = sense.unwrap_or(way);
                    uses.push((
                        e,
                        if way == Sense::Forward {
                            sense
                        } else {
                            sense.reversed()
                        },
                    ));
                }
            };
            push(&mut uses, end, Sense::Forward);
            uses.extend(backward(top));
            push(&mut uses, start, Sense::Reversed);
            let Surface::Plane(plane) = &s.surface else {
                return self.asm.face_between(s.surface.clone(), &[uses], sides);
            };
            // the plane stands for a line that is not square to the axis, whatever its own bit
            // rises by: each edge says how far off it runs
            let mut bounds = Vec::with_capacity(uses.len());
            for &(e, _) in &uses {
                let (curve, along) = self
                    .asm
                    .curve(e)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let off =
                    runs_off(plane, curve, along).ok_or(MakeError::Defect(Defect::Interval))?;
                bounds.push(runs_off_by(off));
            }
            return self
                .asm
                .face_within(s.surface.clone(), &[uses], bounds, sides);
        }
        let Some(Run::Arc { angle, .. }) = self.plan.runs.get(p).copied() else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let (_, place) = self.section(p)?;
        let defect = |e| MakeError::Defect(Defect::Curve(e));
        let interval = |a, b| Extent1d::new(a, b).ok_or(MakeError::Defect(Defect::Interval));
        let arcs = Arcs::turn(1.0);
        let end_u = arcs.parameter(angle);
        let spindle = match &s.circle {
            Some(g) => Spindle::of(&place, g)?.map(|sp| (sp, *g)),
            None => None,
        };
        let v = s.v.ok_or(MakeError::Defect(Defect::Interval))?;
        let unit = interval(0.0, 1.0)?;
        let with = |mut u: EdgeUse, off: f64| {
            u.bound = runs_off_by(off).map(Arc::new);
            u
        };
        let rim = |(e, sense): (EdgeId, Sense), bit: &Bit, u: f64, way: Sense| {
            let (curve, over) = if let (Some((sp, whole)), Some(g)) = (&spindle, &bit.circle) {
                // the bit's own angles start this far on along the wall's circle
                let on = (g.a0 - whole.a0).rem_euclid(TAU);
                let on = if TAU - on <= 1e-9 { 0.0 } else { on };
                let line = AngleLine2::new(
                    sp.arcs,
                    AngleAxis::V,
                    sp.sense.sign() * on,
                    sp.sense,
                    u,
                    0.0,
                )
                .map_err(defect)?;
                (Curve2::AngleLine(line), interval(0.0, g.sweep)?)
            } else {
                let [from, to] = if sense == Sense::Forward {
                    v
                } else {
                    [v[1], v[0]]
                };
                let line =
                    Line2::new(Point2::new(u, from), Vec2::new(0.0, to - from)).map_err(defect)?;
                (Curve2::Line(line), unit)
            };
            let sense = if way == Sense::Forward {
                sense
            } else {
                sense.reversed()
            };
            // (an arc's is its circle on the wall, whole)
            let off = if bit.circle.is_some() { 0.0 } else { bit.off };
            Ok::<_, MakeError>(with(
                EdgeUse::new(
                    e,
                    sense,
                    UseGeom::Pcurve {
                        curve,
                        interval: over,
                    },
                ),
                off,
            ))
        };
        let rail = |(e, sense): (EdgeId, Option<Sense>), v: f64, off: f64, way: Sense| {
            let Some(sense) = sense else {
                let (from, d) = match way {
                    Sense::Forward => (0.0, end_u),
                    Sense::Reversed => (end_u, -end_u),
                };
                let line = Line2::new(Point2::new(from, v), Vec2::new(d, 0.0)).map_err(defect)?;
                return Ok(with(
                    EdgeUse::new(
                        e,
                        Sense::Forward,
                        UseGeom::Pcurve {
                            curve: Curve2::Line(line),
                            interval: unit,
                        },
                    ),
                    off,
                ));
            };
            let line =
                AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, v, 0.0).map_err(defect)?;
            Ok::<_, MakeError>(EdgeUse::new(
                e,
                if way == Sense::Forward {
                    sense
                } else {
                    sense.reversed()
                },
                UseGeom::Pcurve {
                    curve: Curve2::AngleLine(line),
                    interval: interval(0.0, angle)?,
                },
            ))
        };
        let mut uses = Vec::with_capacity(6);
        for (&e, bit) in bottom.iter().zip(&bits) {
            uses.push(rim(e, bit, 0.0, Sense::Forward)?);
        }
        uses.push(rail(
            end.ok_or(MakeError::Defect(Defect::Interval))?,
            v[1],
            off[1],
            Sense::Forward,
        )?);
        for (&e, bit) in top.iter().zip(&bits).rev() {
            uses.push(rim(e, bit, end_u, Sense::Reversed)?);
        }
        uses.push(rail(
            start.ok_or(MakeError::Defect(Defect::Interval))?,
            v[0],
            off[0],
            Sense::Reversed,
        )?);
        self.asm
            .face_records_between(s.surface.clone(), vec![LoopRecord::new(uses)], sides)
    }
}
