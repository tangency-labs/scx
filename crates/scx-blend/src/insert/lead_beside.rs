// Written for solidcorex. Apache-2.0.
//! The picks a lead pass of a blend left that no longer are what was picked (row `PF13219`).
//!
//! A pass that goes first can use up the flat between its edge and another picked one. What the next
//! pass would blend there is then an edge nobody picked, or a chamfer that leans over with the round
//! beside it. Each blend belongs to the edge that was picked, so such a pick is blended on the part
//! as it was and the two are intersected.

use scx_num::interval::round_down;

use super::{
    Accuracy, BTreeMap, BlendAsk, Blended, Brep, Budget, Curve, EdgeId, EdgeShape, Extent1d,
    FaceId, InsertError, Ivl, MadeFace, Origin, Point3, Stop, Vec3, round_up,
};

mod bent;

/// The faces a lead pass made, by the faces of the body asked that they were rolled on, for the
/// picks left beside them (row `PF13219`).
pub(super) struct LeadBeside {
    /// Each face of the body asked with the places in the pass's `made` of the blends on it.
    on: BTreeMap<FaceId, Vec<usize>>,
    /// The outward normal of each face read so far, where it is a plane or proved one.
    normals: BTreeMap<FaceId, Option<Vec3>>,
}

impl LeadBeside {
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: a unit a face the pass made
    pub(super) fn of(
        body: &Brep,
        first: &Blended,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
        for (k, m) in first.made.iter().enumerate() {
            crate::flat::pay(1, budget, stop)?;
            for f in crate::flat_corner::two_faces(body, m.edge)
                .into_iter()
                .flatten()
            {
                on.entry(f).or_default().push(k);
            }
        }
        Ok(Self {
            on,
            normals: BTreeMap::new(),
        })
    }

    /// Whether the picked edge `e` of `ask` lives on after the pass `first` only by name, or its
    /// blend would no longer be the one asked of it, so that it is carried whole
    /// ([`super::carry_swallowed`]): the part less what each takes of it alone.
    ///
    /// - A chamfer took a face of `e` whole and ended on `e` itself (as wide as the face to the
    ///   resolution). The edge there now is the chamfer's with the other face.
    /// - `e` is chamfered, and across a flat its foot lies past a round of the pass ([`Strip`], or
    ///   [`bent::Band`] where `e` or its other face is not straight). The rail would run on along that round, and the chamfer's plane
    ///   would lean over with it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: a unit a face of the pass beside `e`; where a chamfer took a face of `e`, one more a
    // face the pass created, once a face of `e`
    pub(super) fn reached(
        &mut self,
        body: &Brep,
        first: &Blended,
        (e, ask): (EdgeId, &BlendAsk),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(faces) = crate::flat_corner::two_faces(body, e) else {
            return Ok(false);
        };
        let chord = |s: scx_surface::blend::Section| s == scx_surface::blend::Section::Chord;
        let Self { on, normals } = self;
        for f in faces {
            let mut by_chamfer = false;
            // what the chamfer of `e` takes of `f`, read at the first round beside it
            let mut strip = None;
            for &k in on.get(&f).map_or(&[][..], Vec::as_slice) {
                crate::flat::pay(1, budget, stop)?;
                let Some(m) = first.made.get(k) else { continue };
                if chord(m.blend.section()) {
                    by_chamfer = true;
                } else if chord(ask.section) && !share_an_end(body, e, m.edge) {
                    if strip.is_none() {
                        strip = Some(Taken::of(normals, body, (e, ask), f, budget, stop)?);
                    }
                    if let Some(Some(strip)) = &strip
                        && strip.holds_a_rail(first, (f, m), budget, stop)?
                    {
                        return Ok(true);
                    }
                }
            }
            if by_chamfer
                && first.done.body.face(f).is_none()
                && !left_a_piece(first, f, budget, stop)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// How many created faces are paid for, and the stop polled, at a time.
const FACES_AT_ONCE: usize = 256;

/// Whether the pass `first` left a piece of `f`, a face it took the name of, under another.
///
/// # Errors
///
/// A spent budget or a stop.
fn left_a_piece(
    first: &Blended,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for some in first.done.changes.faces.created.chunks(FACES_AT_ONCE) {
        crate::flat::pay(some.len() as u64, budget, stop)?;
        if some.iter().any(|(p, _)| piece_of(first, *p, f)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The outward normal of `f` where its surface is a plane, or a net proved one within the
/// resolution. Only read, so whether nets are promoted does not matter.
fn normal(
    normals: &mut BTreeMap<FaceId, Option<Vec3>>,
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    if let Some(n) = normals.get(&f) {
        return Ok(*n);
    }
    let mut n = crate::runout::outward(body, f);
    if n.is_none()
        && let Some(face) = body.face(f)
        && let Some(acc) = Accuracy::new(body.resolution().approx())
    {
        crate::flat::pay_wall(face, budget, stop)?;
        if let Some(p) = crate::flat::proved_plane(body, f, acc, budget, stop)? {
            let z = Vec3::from(p.frame().z());
            n = crate::flat::Flats::seen(&[(f, p.frame().origin(), z)]).facing(body, f);
        }
    }
    normals.insert(f, n);
    Ok(n)
}

/// Whether two edges have an end in common: picks that do meet in a corner, which is the later
/// pass's.
fn share_an_end(body: &Brep, a: EdgeId, b: EdgeId) -> bool {
    let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
    matches!((ends(a), ends(b)), (Some(a), Some(b)) if a.iter().any(|v| b.contains(v)))
}

/// How far the size `size` of a chamfer of `e` sets its foot back on `faces[on]` where the faces are
/// `wedge` apart; under a law no less than anywhere. `None` for a size with no foot there.
fn foot(
    size: &crate::Size,
    e: EdgeId,
    (faces, on): ([FaceId; 2], usize),
    wedge: f64,
) -> Option<f64> {
    let half = 0.5 * wedge;
    let back = match size {
        crate::Size::Law(_) => {
            // the radii or the chord widths of its law
            let most = size.scale().mm();
            let (tan, sin) = (scx_num::fmath::tan(half), scx_num::fmath::sin(half));
            return Some((most / tan).max(0.5 * most / sin));
        }
        crate::Size::Radius(r) => return Some(r.mm() / scx_num::fmath::tan(half)),
        size => size.setbacks(e, faces, wedge).ok().flatten()?,
    };
    back.get(on).copied()
}

/// What a chamfer takes of a flat.
enum Taken<'a> {
    Strip(Strip),
    Band(bent::Band<'a>),
}

impl<'a> Taken<'a> {
    /// What the chamfer `ask` of `e` takes of the flat `f`. `None` where `f` is no flat, or the size
    /// has no foot of its own on it.
    // perf: that of the one it is
    fn of(
        normals: &mut BTreeMap<FaceId, Option<Vec3>>,
        body: &'a Brep,
        (e, ask): (EdgeId, &BlendAsk),
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some(faces) = crate::flat_corner::two_faces(body, e) else {
            return Ok(None);
        };
        if normal(normals, body, f, budget, stop)?.is_none() {
            return Ok(None);
        }
        if let Some(strip) = Strip::of(normals, body, (e, ask), f, budget, stop)? {
            return Ok(Some(Self::Strip(strip)));
        }
        Ok(bent::Band::of(body, (e, ask), (f, faces), budget, stop)?.map(Self::Band))
    }

    /// Whether the edge that the round `m` of the pass `first` left on the flat `f` is somewhere under
    /// the foot, by more than the resolution. That edge may be straight or curved, lean over the picked
    /// one by any angle, or run into it.
    // perf: a unit a use of the round's face, and the pieces read of the edges it left on `f`
    fn holds_a_rail(
        &self,
        first: &Blended,
        (f, m): (FaceId, &MadeFace),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(round) = first.done.body.face(m.face) else {
            return Ok(false);
        };
        for u in round.loops().flat_map(scx_brep::Loop::uses) {
            crate::flat::pay(1, budget, stop)?;
            let rail = u.edge();
            if !rail.fins().any(|x| piece_of(first, x.face, f)) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = rail.shape() else {
                continue;
            };
            let held = match self {
                Self::Strip(s) => s.holds_some_of(curve, *interval, budget, stop)?,
                Self::Band(b) => b.may_hold(curve, *interval, budget, stop)?,
            };
            if held {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The part of a flat that a chamfer of a straight edge takes, square over the edge.
struct Strip {
    from: Point3,
    along: Vec3,
    across: Vec3,
    /// From where to where it goes along the edge, which runs from 0: past an end that the side
    /// beyond leans away from ([`Strip::past`]).
    reach: [f64; 2],
    /// How far into the flat.
    foot: f64,
    tol: f64,
}

impl Strip {
    /// What the chamfer `ask` of `e` takes of the flat `f`. `None` where a face of `e` is no flat, `e`
    /// no line, or the size has no foot of its own on `f`.
    // perf: the poles of `e`; a net's proof once a face; a unit a use of `f`, to find `e` among them
    fn of(
        normals: &mut BTreeMap<FaceId, Option<Vec3>>,
        body: &Brep,
        (e, ask): (EdgeId, &BlendAsk),
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let tol = body.resolution().approx().mm();
        let Some(faces @ [a, b]) = crate::flat_corner::two_faces(body, e) else {
            return Ok(None);
        };
        let (on, other) = if b == f { (1, a) } else { (0, b) };
        let (Some(n), Some(o)) = (
            normal(normals, body, f, budget, stop)?,
            normal(normals, body, other, budget, stop)?,
        ) else {
            return Ok(None);
        };
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let line = curve
            .line_within_paid(*interval, tol, || crate::flat::pay(1, budget, stop))
            .map_err(InsertError::from)?;
        let (p, q) = (edge.start().point(), edge.end().point());
        let Some(d) = line.and_then(|_| (q - p).normalized()).map(Vec3::from) else {
            return Ok(None);
        };
        let Some(across) = n.cross(d).normalized().map(Vec3::from) else {
            return Ok(None);
        };
        // on a convex edge the way into `f` leads away from the other face's outward side
        let across = if across.dot(o) < 0.0 { across } else { -across };
        // the turn of the outward normals over the edge
        let turn = scx_num::fmath::atan2(n.cross(o).length(), n.dot(o));
        let Some(foot) = foot(&ask.size, e, (faces, on), core::f64::consts::PI - turn) else {
            return Ok(None);
        };
        let mut strip = Self {
            from: p,
            along: d,
            across,
            reach: [0.0, (q - p).length()],
            foot,
            tol,
        };
        if let Some(face) = body.face(f) {
            for l in face.loops() {
                crate::flat::pay(1 + l.len() as u64, budget, stop)?;
            }
        }
        if let Some(own) = edge.uses_on(|x| x.id() == f).next() {
            let past = [
                strip.past(own, false, budget, stop)?,
                strip.past(own, true, budget, stop)?,
            ];
            for t in past {
                let [low, high] = strip.reach;
                strip.reach = [low.min(t), high.max(t)];
            }
        }
        Ok(Some(strip))
    }

    /// Where along the edge a point is, and how far into the flat.
    fn place(&self, p: Point3) -> [f64; 2] {
        [self.along, self.across].map(|a| (p - self.from).dot(a))
    }

    /// [`Self::place`] of a box.
    fn hold(&self, b: Point3<Ivl>) -> [Ivl; 2] {
        let o = self.from;
        let v = [
            b.x - Ivl::from(o.x),
            b.y - Ivl::from(o.y),
            b.z - Ivl::from(o.z),
        ];
        [self.along, self.across].map(|a| crate::flat::dot(v, [a.x, a.y, a.z].map(Ivl::from)))
    }

    /// The furthest place along the edge that the flat's boundary comes to from an end of its use `own`,
    /// the one it runs to for `on`, before it is a foot into the flat or back at the edge's line. A
    /// curved side counts by its box, so no less than it takes.
    // perf: a unit a side walked, and an enclosure of each curved one
    fn past(
        &self,
        own: scx_brep::Use<'_>,
        on: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, InsertError> {
        let [low, high] = self.reach;
        let far = |u: scx_brep::Use<'_>| (if on { u.end() } else { u.start() }).point();
        let [mut t0, mut w0] = self.place(far(own));
        let up = t0 > 0.5 * (low + high);
        let further = |a: f64, b: f64| if up { a.max(b) } else { a.min(b) };
        let mut most = if up { high } else { low };
        let mut u = if on { own.next() } else { own.prev() };
        while u.position() != own.position() {
            crate::flat::pay(1, budget, stop)?;
            let [t1, w1] = self.place(far(u));
            match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => {
                    let end = if w1 > self.foot {
                        t0 + (t1 - t0) * ((self.foot - w0) / (w1 - w0))
                    } else if w1 > self.tol {
                        t1
                    } else if w0 > self.tol {
                        // back over the edge's line
                        t0 + (t1 - t0) * (w0 / (w0 - w1.min(0.0)))
                    } else {
                        // along that line or away from the flat
                        t0
                    };
                    most = further(most, end);
                }
                EdgeShape::Curve { curve, interval } => {
                    let units = scx_curve::enclosure_units(curve);
                    let spans = curve.spans_over(interval.min(), interval.max()) as u64;
                    crate::flat::pay(units.saturating_mul(spans), budget, stop)?;
                    let [t, w] = self.hold(curve.enclose_over(interval.min(), interval.max()));
                    if w.hi > self.tol {
                        most = further(most, if up { t.hi } else { t.lo });
                    }
                }
                EdgeShape::Collapsed => {}
            }
            if w1 >= self.foot || w1 <= self.tol {
                break;
            }
            (t0, w0) = (t1, w1);
            u = if on { u.next() } else { u.prev() };
        }
        Ok(most)
    }

    /// Whether `curve` has a point over `over` that lies inside by more than the resolution, or cannot
    /// be told not to: the pick is then carried, which gives the body the two blends alone do.
    ///
    /// Read in the strip's own coordinates, where a side of it is one number. The curve is cut into
    /// Bezier pieces; one of two control points is a segment and is clipped. Of any other, a piece whose
    /// control points are all past one side is out, one with an end inside answers, and what is left is
    /// halved by its control points, not by a parameter, which may have no float between its ends. So a
    /// curve that only touches the strip, or ends on its edge to within rounding on either side, is not in
    /// it. One that comes inside by less than an eighth of the resolution more than that may be read
    /// either way.
    // perf: a unit a hull break, then what an enclosure costs at the curve's degree a piece and a halving
    fn holds_some_of(
        &self,
        curve: &Curve,
        over: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let (a, b) = (over.min(), over.max());
        // the knots there may be inside, or the quarters of a turn
        crate::flat::pay(4 + curve.spans_over(a, b) as u64, budget, stop)?;
        let Some(cuts) = curve.hull_breaks(a, b) else {
            return Ok(true);
        };
        let units = scx_curve::enclosure_units(curve);
        for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
            crate::flat::pay(units, budget, stop)?;
            let Some(piece) = curve.hull_controls(x, y, self.from) else {
                return Ok(true);
            };
            let piece = piece.iter().map(|&(p, w)| {
                let [t, v] = [self.along, self.across]
                    .map(|a| crate::flat::dot(p, [a.x, a.y, a.z].map(Ivl::from)));
                [t, v, w]
            });
            if self.holds_some_of_piece(piece.collect(), units, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// [`Self::holds_some_of`] of one Bezier piece, its control points weighted places
    /// ([`Self::place`]) and weights above zero.
    ///
    /// It ends: the control points of a halved piece close on its end, and once they are all within an
    /// eighth of the resolution of an end that is not inside, they are past the side that end is past.
    fn holds_some_of_piece(
        &self,
        piece: Vec<Placed>,
        units: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if let [p, q] = piece.as_slice() {
            return Ok(self.clips(*p, *q));
        }
        let half = Ivl::from(0.5);
        let mut open = vec![(piece, 0)];
        while let Some((piece, depth)) = open.pop() {
            crate::flat::pay(units, budget, stop)?;
            if self.is_past(&piece) {
                continue;
            }
            let ends = [piece.first(), piece.last()];
            if depth == MOST_HALVINGS || ends.into_iter().flatten().any(|&p| self.is_inside(p)) {
                return Ok(true);
            }
            let halves = scx_num::de_casteljau::split_by(&piece, |&[t, v, w], &[x, y, z]| {
                [(t + x) * half, (v + y) * half, (w + z) * half]
            });
            open.extend(halves.map(|h| (h, depth + 1)));
        }
        Ok(false)
    }

    /// How far inside each of the four sides `p` lies beyond `margin`, times its weight: linear in the
    /// control point, so what holds of a piece's control points on one side holds of the piece.
    fn sides(&self, [t, v, w]: Placed, margin: f64) -> Sides {
        let margin = Ivl::from(margin);
        let [low, high] = self.reach.map(Ivl::from);
        [
            t - (low + margin) * w,
            (high - margin) * w - t,
            v - margin * w,
            (Ivl::from(self.foot) - margin) * w - v,
        ]
    }

    /// How far inside a point may lie and still be read as out: an eighth more than the resolution.
    fn out(&self) -> f64 {
        1.125 * self.tol
    }

    /// Whether all of `piece` lies past one side of the strip, or inside it by at most [`Self::out`].
    fn is_past(&self, piece: &[Placed]) -> bool {
        let mut past = [true; 4];
        for &p in piece {
            for (past, side) in past.iter_mut().zip(self.sides(p, self.out())) {
                *past &= side.hi <= 0.0;
            }
        }
        past.contains(&true)
    }

    /// Whether `p` lies inside by more than the resolution.
    fn is_inside(&self, p: Placed) -> bool {
        self.sides(p, self.tol).iter().all(|side| side.lo > 0.0)
    }

    /// Whether some of the segment from `p` to `q` may lie inside by more than [`Self::out`]: `false`
    /// only where none does. At any weights above zero the piece between two control points is that
    /// segment.
    ///
    /// Its points are `p + r q` for the ratios `r` from 0 up, and each side allows the ratios above one
    /// number or below one. Those are rounded outwards, so the segment is clear only where they leave
    /// nothing. A ratio keeps its relative precision near either end, which a fraction of the segment
    /// does not near 1.
    fn clips(&self, p: Placed, q: Placed) -> bool {
        let (mut above, mut below) = (0.0_f64, f64::INFINITY);
        for (a, b) in (self.sides(p, self.out()).into_iter()).zip(self.sides(q, self.out())) {
            match (a.hi <= 0.0, b.hi <= 0.0) {
                // both ends are past this side
                (true, true) => return false,
                (true, false) => above = above.max(round_down(-a.hi / b.hi)),
                (false, true) => below = below.min(round_up(a.hi / -b.hi)),
                (false, false) => {}
            }
        }
        // false for a NaN as well: in doubt it may
        let clear = above >= below;
        !clear
    }
}

/// A control point in a strip: its place along the edge and into the flat, each times its weight, and
/// the weight.
type Placed = [Ivl; 3];

/// One number for each side of a strip: its two ends along the edge, the edge and the foot.
type Sides = [Ivl; 4];

/// How often a piece is halved before it counts as inside. A piece of ordinary weights takes some
/// twenty; weights that differ by `2^k` take about `k` more.
const MOST_HALVINGS: u32 = 1100;

/// Whether the face `g` of the body the pass `first` made is `f` of the body it was asked on, or
/// a piece of it.
fn piece_of(first: &Blended, g: FaceId, f: FaceId) -> bool {
    first.done.body.face(g).is_some()
        && (g == f
            || (first.done.changes.faces.origins(g)).is_some_and(|os| os.contains(Origin::Face(f))))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::super::blend;
    use super::*;

    /// A 4 mm cube, or its spline copy, with one edge rounded by 3; and the edge across a flat from it.
    fn rounded(nets: bool) -> (Brep, Blended, EdgeId) {
        let doc = Document::default();
        let size = [Length::from_mm(4.0); 3];
        let mut body = made::block(&Frame::WORLD, size, &doc).unwrap().body;
        if nets {
            let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            body = scx_bodyq::nurbs_twin_of(&body, &all).unwrap().body;
        }
        let one = body.edges().next().unwrap();
        let flat = one.fins().next().unwrap().face;
        let across = body
            .face(flat)
            .unwrap()
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
            .find(|x| x.ends().iter().all(|v| !one.ends().contains(v)))
            .unwrap()
            .id();
        let round = BlendAsk {
            edges: vec![one.id()],
            size: crate::Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        };
        let first = blend(&body, &[round], &mut PlainCx::new().cx(&doc)).unwrap();
        (body, first, across)
    }

    fn chamfer(e: EdgeId, mm: f64) -> BlendAsk {
        BlendAsk {
            edges: vec![e],
            size: crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(mm))),
            section: Section::Chord,
        }
    }

    fn ask(
        (body, first, e): &(Brep, Blended, EdgeId),
        mm: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let mut beside = LeadBeside::of(body, first, budget, stop)?;
        beside.reached(body, first, (*e, &chamfer(*e, mm)), budget, stop)
    }

    /// The round leaves 1 mm of the flat. A chamfer that ends there or before is still the one asked;
    /// past it, it is not.
    #[test]
    fn a_chamfer_is_carried_once_its_foot_passes_the_round() {
        for nets in [false, true] {
            let part = rounded(nets);
            for (mm, want) in [
                (0.5, false),
                (1.0, false),
                (1.000_1, true),
                (2.0, true),
                (3.9, true),
            ] {
                let got = ask(&part, mm, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(got, want, "{mm} nets {nets}");
            }
        }
    }

    /// The least grant that answers is what is spent; every shorter one is Exhausted. A stop comes
    /// out as itself.
    #[test]
    fn the_look_is_paid_and_stops() {
        for nets in [false, true] {
            let part = rounded(nets);
            let mut all = Budget::unlimited();
            assert!(ask(&part, 2.0, &mut all, &Stop::new()).unwrap());
            let least = all.used();
            assert!(ask(&part, 2.0, &mut Budget::new(least), &Stop::new()).unwrap());
            for k in (0..least)
                .step_by(1 + least as usize / 64)
                .chain([least - 1])
            {
                let short = ask(&part, 2.0, &mut Budget::new(k), &Stop::new());
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{k} of {least}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&part, 2.0, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
        }
    }

    /// The faces a pass created are paid for before they are read, misses included, and a stop comes out
    /// as itself.
    #[test]
    fn the_scan_of_the_created_faces_is_paid() {
        let (body, first, _) = rounded(false);
        let faces = &first.done.changes.faces;
        // a face the pass kept, so none of the created ones is a piece of it
        let kept = (body.faces().map(scx_brep::Face::id))
            .find(|&f| !faces.created.iter().any(|(p, _)| piece_of(&first, *p, f)))
            .unwrap();
        let n = faces.created.len() as u64;
        assert!(n > 0);
        let mut all = Budget::unlimited();
        assert!(!left_a_piece(&first, kept, &mut all, &Stop::new()).unwrap());
        assert_eq!(all.used(), n);
        assert!(!left_a_piece(&first, kept, &mut Budget::new(n), &Stop::new()).unwrap());
        let short = left_a_piece(&first, kept, &mut Budget::new(n - 1), &Stop::new());
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = left_a_piece(&first, kept, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }

    /// Beside an edge of 30 along x, 1.5 into the flat along y.
    const STRIP: Strip = Strip {
        from: Point3::ORIGIN,
        along: Vec3::new(1.0, 0.0, 0.0),
        across: Vec3::new(0.0, 1.0, 0.0),
        reach: [0.0, 30.0],
        foot: 1.5,
        tol: 1e-5,
    };

    fn holds(curve: &Curve, over: Extent1d) -> bool {
        (STRIP.holds_some_of(curve, over, &mut Budget::unlimited(), &Stop::new())).unwrap()
    }

    /// A curve and its spline copy, which must be read alike.
    fn holds_both(curve: &Curve, over: Extent1d) -> bool {
        let net = Curve::Nurbs(std::sync::Arc::new(curve.nurbs_over(over).unwrap()));
        let got = holds(curve, over);
        assert_eq!(holds(&net, over), got, "{curve:?}");
        got
    }

    fn straight(a: [f64; 2], b: [f64; 2]) -> bool {
        let [p, q] = [a, b].map(|[x, y]| Point3::new(x, y, 0.0));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let [there, back] = [(p, q), (q, p)].map(|(p, q)| {
            let l = scx_curve::Line::new(p, q - p).unwrap();
            holds_both(&Curve::Line(l), over)
        });
        assert_eq!(there, back, "{a:?} {b:?}");
        there
    }

    /// A rail is under the foot where some of it is, whichever side of the edge's line rounding puts
    /// an end on, and at any lean. One wholly on the other side of that line is not.
    #[test]
    fn a_straight_rail_is_under_the_foot_where_some_of_it_is() {
        for (a, b, want) in [
            ([0.0, 6.0], [30.0, 5e-16], true),
            ([0.0, 6.0], [30.0, 0.0], true),
            ([0.0, 6.0], [30.0, -5e-16], true),
            ([0.0, 6.0], [30.0, -4.0], true),
            // the other side, one end on the line to rounding
            ([0.0, -6.0], [30.0, -5e-16], false),
            ([0.0, -6.0], [30.0, 5e-16], false),
            ([0.0, -1.0], [30.0, -1.0], false),
            // at the foot, and past it
            ([0.0, 1.5], [30.0, 1.5], false),
            ([0.0, 1.499_995], [30.0, 1.499_995], false),
            ([0.0, 1.499_98], [30.0, 1.499_98], true),
            ([0.0, 6.0], [30.0, 1.5], false),
            // steeper than 45 degrees, square to the edge, and past its end
            ([29.0, 0.5], [40.0, 25.0], true),
            ([29.5, 1.0], [29.5, 9.0], true),
            ([30.0, 1.0], [30.0, 9.0], false),
            ([31.0, 0.5], [40.0, 25.0], false),
        ] {
            assert_eq!(straight(a, b), want, "{a:?} {b:?}");
        }
    }

    /// The part of the circle about `(15, y)` that is above `y + r cos(half)`, below it for `down`.
    fn arched(y: f64, r: f64, half: f64, down: bool) -> bool {
        let x = Vec3::new(0.0, if down { -1.0 } else { 1.0 }, 0.0);
        let f = Frame::new(Point3::new(15.0, y, 0.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let c = scx_curve::Circle::new(f, Length::from_mm(r), scx_num::frame::Sense::Forward);
        let over = Extent1d::new(-half, half).unwrap();
        holds_both(&Curve::Circle(c.unwrap()), over)
    }

    /// A curved rail is read itself: its ends say neither that it dips under the foot nor that it
    /// does not.
    #[test]
    fn a_curved_rail_is_not_read_by_its_ends() {
        // down to 1.4 between ends at 11.4 and more, and down to 1.6
        assert!(arched(21.4, 20.0, 1.0, true));
        assert!(!arched(21.6, 20.0, 1.0, true));
        // down to the foot exactly
        assert!(!arched(21.5, 20.0, 1.0, true));
        // from one end at 1, past the edge's end, to the other, 6.57 up over the edge's ends
        assert!(!arched(1.0, 16.0, 0.5 * core::f64::consts::PI, false));
        // the same from 1 beside the edge
        assert!(arched(1.0, 14.0, 0.5 * core::f64::consts::PI, false));
    }

    /// A rail of many spans that has to be halved: the work is what is charged, and grows about as the
    /// spans do.
    #[test]
    fn a_rail_of_many_spans_is_paid_for() {
        let used = |n: u32| {
            // down to 1.6 at the edge's end, then under the foot past it
            let pts: Vec<[f64; 3]> = (0..=n)
                .map(|k| {
                    let t = f64::from(k) / f64::from(n);
                    let y = if t < 0.75 { 6.0 - 5.2 * t } else { 0.5 };
                    [48.0 * t, y, 0.0]
                })
                .collect();
            let mut knots = vec![0.0];
            knots.extend((0..=n).map(f64::from));
            knots.push(f64::from(n));
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let net = scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap();
            let (net, over) = (
                Curve::Nurbs(std::sync::Arc::new(net)),
                Extent1d::new(0.0, f64::from(n)).unwrap(),
            );
            let mut all = Budget::unlimited();
            let got = STRIP.holds_some_of(&net, over, &mut all, &Stop::new());
            assert!(!got.unwrap());
            let least = all.used();
            let short = STRIP.holds_some_of(&net, over, &mut Budget::new(least - 1), &Stop::new());
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let exact = STRIP.holds_some_of(&net, over, &mut Budget::new(least), &Stop::new());
            assert!(!exact.unwrap());
            least
        };
        let (one, four) = (used(64), used(256));
        assert!(one > 64 && four < 7 * one, "{one} {four}");
    }

    fn net(
        degree: usize,
        ends: [f64; 2],
        pts: &[[f64; 2]],
        w: Option<Vec<f64>>,
    ) -> (Curve, Extent1d) {
        let knots = ends.iter().flat_map(|&k| vec![k; degree + 1]).collect();
        let knots = scx_nurbs::KnotVector::new(degree, knots).unwrap();
        let pts = pts.iter().map(|&[x, y]| [x, y, 0.0]).collect();
        let net = scx_nurbs::NurbsCurve::new(knots, pts, w).unwrap();
        let over = Extent1d::new(ends[0], ends[1]).unwrap();
        (Curve::Nurbs(std::sync::Arc::new(net)), over)
    }

    /// A spline whose parameter has no float inside is read like any other: 0.55 inside at its middle,
    /// touching the foot there, and clear of it. Both ways round.
    #[test]
    fn a_rail_over_one_step_of_the_floats() {
        let next = f64::next_up;
        for end in [next(1.0), next(next(1.0)), 2.0] {
            for (mid, want) in [(0.0, true), (1.099, true), (1.1, false), (1.3, false)] {
                for flip in [false, true] {
                    let mut pts = [[1.0, 1.9], [15.0, mid], [29.0, 1.9]];
                    if flip {
                        pts.reverse();
                    }
                    let (c, over) = net(2, [1.0, end], &pts, None);
                    assert_eq!(holds(&c, over), want, "{end:?} {mid} {flip}");
                }
            }
        }
    }

    /// One segment under any weights: with its end inside, and with its end on the foot. As a quadratic
    /// too, where the piece is halved, also with only its middle inside.
    #[test]
    fn a_rail_of_very_unlike_weights() {
        for w in [1.0, 1e-12, 1e-16, 1e-17, 1e-18, 1e-19, 1e-100, 1e19] {
            for flip in [false, true] {
                let read = |pts: &[[f64; 2]], w: &[f64]| {
                    let (mut pts, mut w) = (pts.to_vec(), w.to_vec());
                    if flip {
                        pts.reverse();
                        w.reverse();
                    }
                    let (c, over) = net(pts.len() - 1, [0.0, 1.0], &pts, Some(w));
                    holds(&c, over)
                };
                assert!(read(&[[1.0, 1.6], [29.0, 1.0]], &[1.0, w]), "{w} {flip}");
                assert!(!read(&[[1.0, 1.6], [29.0, 1.5]], &[1.0, w]), "{w} {flip}");
                let ends = [1.0, w.sqrt(), w];
                assert!(
                    read(&[[1.0, 1.6], [15.0, 1.3], [29.0, 1.0]], &ends),
                    "{w} {flip}"
                );
                assert!(
                    !read(&[[1.0, 1.6], [15.0, 1.55], [29.0, 1.5]], &ends),
                    "{w} {flip}"
                );
                assert!(
                    read(&[[1.0, 1.9], [15.0, 0.0], [29.0, 1.9]], &ends),
                    "{w} {flip}"
                );
                assert!(
                    !read(&[[1.0, 1.9], [15.0, 1.1], [29.0, 1.9]], &ends),
                    "{w} {flip}"
                );
            }
        }
    }

    /// Segments far longer than the strip, along its middle: with an end just inside, and right through.
    /// Where they enter and leave rounds to one fraction of the segment. Both ways round, at any weights,
    /// and the same beside the strip and past its end, which are clear.
    #[test]
    fn a_segment_far_longer_than_the_strip() {
        for (long, x) in [
            (1e9, 1.2e-5),
            (1e10, 1.2e-5),
            (1e14, 1e-3),
            (1e18, 15.0),
            (1e18, 1e18),
        ] {
            for w in [1.0, 1e-18, 1e18] {
                let read = |y: f64, x: f64| {
                    let ends = [([-long, y], 1.0), ([x, y], w)];
                    let [there, back] = [ends, [ends[1], ends[0]]].map(|e| {
                        let (pts, w) = (e.map(|(p, _)| p), e.map(|(_, w)| w).to_vec());
                        let (c, over) = net(1, [0.0, 1.0], &pts, Some(w));
                        holds(&c, over)
                    });
                    assert_eq!(there, back, "{long} {x} {y} {w}");
                    there
                };
                assert!(read(1.0, x), "{long} {x} {w}");
                assert!(!read(1.5, x) && !read(0.0, x), "{long} {x} {w}");
                assert!(!read(1.0, 0.0) && !read(1.0, -1.0), "{long} {w}");
            }
        }
    }

    /// The strip turned, and moved far off. A rail exactly on the foot costs the same at every length,
    /// a line and its spline copy; so does one just under it.
    #[test]
    fn a_turned_rail_on_the_foot_costs_what_a_straight_one_does() {
        let (along, across) = (Vec3::new(0.8, 0.6, 0.0), Vec3::new(-0.6, 0.8, 0.0));
        for from in [Point3::ORIGIN, Point3::new(700.0, -300.0, 40.0)] {
            for (in_by, want) in [(0.0, false), (1e-5, false), (1.2e-5, true)] {
                let mut costs = std::collections::BTreeSet::new();
                for long in [0.03, 0.12, 0.48, 3.0, 30.0] {
                    let strip = Strip {
                        from,
                        along,
                        across,
                        reach: [0.0, long],
                        ..STRIP
                    };
                    let a = from + across * (1.5 - in_by);
                    let line = scx_curve::Line::through(a, a + along * long).unwrap();
                    let line = Curve::Line(line);
                    let over = Extent1d::new(0.0, 1.0).unwrap();
                    let copy = Curve::Nurbs(std::sync::Arc::new(line.nurbs_over(over).unwrap()));
                    for (kind, rail) in [&line, &copy].into_iter().enumerate() {
                        let mut all = Budget::unlimited();
                        let got = strip.holds_some_of(rail, over, &mut all, &Stop::new());
                        assert_eq!(got.unwrap(), want, "{long} {in_by} {rail:?}");
                        assert!(all.used() < 16, "{long} {in_by}: {}", all.used());
                        costs.insert((kind, all.used()));
                    }
                }
                assert_eq!(costs.len(), 2, "{costs:?}");
            }
        }
    }

    /// A curved rail that touches the foot, turned: the halvings are few and their number hardly grows
    /// with the length. The least grant answers and one unit less does not.
    #[test]
    fn a_turned_curve_that_touches_the_foot_is_cheap() {
        let (along, across) = (Vec3::new(0.8, 0.6, 0.0), Vec3::new(-0.6, 0.8, 0.0));
        for long in [0.03, 0.48, 30.0, 3000.0] {
            let strip = Strip {
                along,
                across,
                reach: [0.0, long],
                ..STRIP
            };
            // a parabola through the foot at its middle
            let at = |t: f64, v: f64| (Point3::ORIGIN + along * (t * long) + across * v).to_array();
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![at(0.0, 1.9), at(0.5, 1.1), at(1.0, 1.9)];
            let c = scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap();
            let c = Curve::Nurbs(std::sync::Arc::new(c));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let read = |b: &mut Budget| strip.holds_some_of(&c, over, b, &Stop::new());
            let mut all = Budget::unlimited();
            assert!(!read(&mut all).unwrap());
            let least = all.used();
            assert!(least < 100, "{long}: {least}");
            assert!(!read(&mut Budget::new(least)).unwrap());
            for k in 0..least {
                let short = read(&mut Budget::new(k));
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{k}: {short:?}"
                );
            }
        }
    }
}
