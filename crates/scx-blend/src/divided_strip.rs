// Written for solidcorex. Apache-2.0.
//! A flat that a line divides, both its long edges blended (row `PF12093`, the pin's
//! `round_strips_without_splits`).
//!
//! An edge between two faces of one plane divides the plane and is no edge of the solid. Where the
//! bands of two asked edges come together on a flat in one piece, the two are read as one corner or
//! as a strip taken whole ([`crate::flat_corner`], [`crate::swallowed`]). Those rules read one face
//! and its edges, so a flat in pieces was refused, or, where the line runs between the two picks,
//! each round was cut as if the other were not there. So the pieces are made one face, and the
//! pieces of each picked edge one edge, before anything reads them.
//!
//! **Where.** The pieces reached from the face beside a picked line edge across edges that are not
//! asked, each on the plane of the one before it and with the same side out: two planes that are one
//! point set to their records' rounding ([`scx_surface::same_surface`]), or nets proved planes whose corners lie
//! on each other's within that rounding. Of the asked edges round them, two whose bands overlap or
//! meet within the approximation tolerance ([`crate::flat_corner::bands_meet`]): what two bands that
//! just meet become is then told on the whole flat, as it is without the line. Where the bands leave
//! some of the flat between them, nothing is done here.
//!
//! **What goes.** The edges between the pieces. Where two asked edges of one line, size and section
//! meet, the vertex too, with any edge there that divides one of the planes beside the flat: a line
//! drawn all round the part. A vertex with any other edge is a corner of the solid and stays.
//!
//! **When not.** Where the line parts an asked edge from one that is not, or two asked at other
//! sizes, the pick says something of the pieces: the body is left as given. So is one with a corner's
//! style, a turn's rule or a setback asked at a vertex that would go.
//!
//! The pieces of one plane are put on one record of it ([`Strips::onto`]), a net on the plane it is
//! proved. With a net among them go the other nets at the ends of the picks ([`Strips::ends`]), the faces
//! that [`crate::flat_corner::nets`] puts on planes on a whole flat: it asks for a net beside a pick, and
//! finds none once the pieces are planes.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

use crate::corner::BlendOptions;
use crate::flat::{Flats, OnPlanes, pay_boundary};
use crate::flat_corner::AskedBeside;
use crate::on_edge::{face_edges, walk};
use crate::plan::BlendAsk;
use crate::{InsertError, flat_corner};

/// The cosine two unit normals have at least that may be one plane's: their planes are compared only
/// then. It sifts, and decides nothing.
const ALIKE: f64 = 1.0 - 1e-9;

/// How many steps of a walk are one unit.
const A_UNIT: u64 = 64;

/// The divided flats two picks' bands come together on.
#[derive(Debug)]
pub(crate) struct Strips {
    /// The edges that divide them and the planes beside them, to be taken out.
    pub(crate) splits: BTreeSet<EdgeId>,
    /// The vertices that go where they are left with two edges.
    pub(crate) at: BTreeSet<VertexId>,
    /// The faces that become one with others, each with the one plane of them all.
    pub(crate) onto: BTreeMap<FaceId, Surface>,
    /// The other nets at the ends of the asked edges that are proved planes, where one of `onto` is a net.
    pub(crate) ends: OnPlanes,
}

/// What goes with the flats read so far.
#[derive(Default)]
struct Gone {
    splits: BTreeSet<EdgeId>,
    at: BTreeSet<VertexId>,
    /// The faces of one plane.
    same: Sets<FaceId>,
}

/// The asked edges, each with the place of its ask.
type Asked = BTreeMap<EdgeId, usize>;

/// The plane a face is, with the side its solid is not on.
type Side = Option<(Plane, Vec3)>;

/// What is read of a body's planes: each once.
struct Read<'a> {
    body: &'a Brep,
    flats: Flats,
    planes: BTreeMap<FaceId, Side>,
    /// The boxes of the faces compared, each read once.
    boxes: BTreeMap<FaceId, Option<Extent3d>>,
    /// Whether two faces are pieces of one plane, the lesser first.
    pairs: BTreeMap<[FaceId; 2], bool>,
    /// The steps taken and not yet paid for, fewer than [`A_UNIT`].
    walked: u64,
}

impl<'a> Read<'a> {
    fn new(body: &'a Brep) -> Self {
        Self {
            body,
            flats: Flats::default(),
            planes: BTreeMap::new(),
            boxes: BTreeMap::new(),
            pairs: BTreeMap::new(),
            walked: 0,
        }
    }

    /// Pays for `n` steps before they are taken, a unit for [`A_UNIT`] over all of them, and asks the stop.
    fn step(&mut self, n: u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
        self.walked += n;
        #[cfg(test)]
        crate::trace::sets_the_stop(cx.stop, budget.used());
        walk(self.walked / A_UNIT, budget, cx.stop)?;
        self.walked %= A_UNIT;
        Ok(())
    }

    /// Pays for a walk of the edge uses of face `f`, before they are walked.
    fn face(&mut self, f: FaceId, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
        for l in self
            .body
            .face(f)
            .into_iter()
            .flat_map(scx_brep::Face::loops)
        {
            self.step(1 + l.uses().len() as u64, budget, cx)?;
        }
        Ok(())
    }

    /// The plane face `f` is, or a net is proved, and its outward normal.
    fn plane(&mut self, f: FaceId, budget: &mut Budget, cx: &Cx<'_>) -> Result<Side, InsertError> {
        if let Some(known) = self.planes.get(&f) {
            return Ok(*known);
        }
        let net = (self.body.face(f)).filter(|x| matches!(x.surface(), Surface::Nurbs(_)));
        if let Some(face) = net {
            pay_boundary(face, budget, cx.stop)?;
        }
        let side = match self.flats.plane(self.body, f, 0, budget, cx)? {
            Some(p) => (self.flats.outward(self.body, f, budget, cx)?).map(|n| (p, n)),
            None => None,
        };
        self.planes.insert(f, side);
        Ok(side)
    }

    /// The box of face `f`.
    fn bounds(
        &mut self,
        f: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Extent3d>, InsertError> {
        if let Some(known) = self.boxes.get(&f) {
            return Ok(*known);
        }
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        pay_boundary(face, budget, cx.stop)?;
        let over = face.bounding_box();
        self.boxes.insert(f, over);
        Ok(over)
    }

    /// Whether every corner of face `f` lies on `p` to `rounding`. It ends at the first that does not: nearly
    /// every face beside another is told by that.
    fn on(
        &mut self,
        f: FaceId,
        p: &Plane,
        rounding: Resolution,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
        for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            self.step(1, budget, cx)?;
            if n.dot(u.start().point() - o).abs() > rounding.zone().mm() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the faces `f` and `g`, which meet at an edge, are pieces of one plane with one side out
    /// (module docs).
    fn one_plane(
        &mut self,
        [f, g]: [FaceId; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let pair = [f.min(g), f.max(g)];
        if let Some(&known) = self.pairs.get(&pair) {
            return Ok(known);
        }
        let one = self.one_plane_read(pair, budget, cx)?;
        self.pairs.insert(pair, one);
        Ok(one)
    }

    /// [`Self::one_plane`], read.
    fn one_plane_read(
        &mut self,
        [f, g]: [FaceId; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let (Some(a), Some(b)) = (self.body.face(f), self.body.face(g)) else {
            return Ok(false);
        };
        let plane = |s: &Surface| matches!(s, Surface::Plane(_));
        let may = |s: &Surface| plane(s) || matches!(s, Surface::Nurbs(_));
        if !may(a.surface()) || !may(b.surface()) {
            return Ok(false);
        }
        if let (Surface::Plane(p), Surface::Plane(q)) = (a.surface(), b.surface()) {
            // the normals first: nearly every edge is told by them
            let out = |f| crate::runout::outward(self.body, f);
            let alike = matches!((out(f), out(g)), (Some(n), Some(m))
                if n.dot(m) >= ALIKE * n.length() * m.length());
            // two records of one plane that face opposite ways are no one face here: neither can be put on
            // the other as it is
            if !alike || !along(p, q) {
                return Ok(false);
            }
            let Some((over, rounding)) = self.rounding([f, g], budget, cx)? else {
                return Ok(false);
            };
            return Ok(scx_surface::same_surface(
                a.surface(),
                b.surface(),
                &over,
                rounding,
            ));
        }
        // the one that is a plane first: the corners of the other tell most nets that are not on it, before a
        // net is asked for its own plane
        let [f, g] = if plane(b.surface()) { [g, f] } else { [f, g] };
        let Some((p, n)) = self.plane(f, budget, cx)? else {
            return Ok(false);
        };
        let Some((_, rounding)) = self.rounding([f, g], budget, cx)? else {
            return Ok(false);
        };
        if !self.on(g, &p, rounding, budget, cx)? {
            return Ok(false);
        }
        let Some((q, m)) = self.plane(g, budget, cx)? else {
            return Ok(false);
        };
        Ok(n.dot(m) > 0.0 && along(&p, &q) && self.on(f, &q, rounding, budget, cx)?)
    }

    /// The box of two faces and the rounding their records' numbers agree within
    /// ([`crate::own_splits::round_off`]).
    fn rounding(
        &mut self,
        [f, g]: [FaceId; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Extent3d, Resolution)>, InsertError> {
        let (Some(a), Some(b)) = (self.bounds(f, budget, cx)?, self.bounds(g, budget, cx)?) else {
            return Ok(None);
        };
        let over = a.union(b);
        Ok(crate::own_splits::rounding(&over).map(|by| (over, by)))
    }

    /// The pieces of the plane of `first` reached across edges that are not asked, and those edges.
    /// The faces looked at are added to `seen`.
    fn pieces(
        &mut self,
        first: FaceId,
        asked: &Asked,
        seen: &mut BTreeSet<FaceId>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(BTreeSet<FaceId>, BTreeSet<EdgeId>), InsertError> {
        let mut pieces = BTreeSet::from([first]);
        let mut splits = BTreeSet::new();
        let mut next = vec![first];
        while let Some(f) = next.pop() {
            seen.insert(f);
            self.face(f, budget, cx)?;
            for e in face_edges(self.body, f) {
                if asked.contains_key(&e) || splits.contains(&e) {
                    continue;
                }
                let Some([a, b]) = flat_corner::two_faces(self.body, e) else {
                    continue;
                };
                let g = if a == f { b } else { a };
                if self.one_plane([f, g], budget, cx)? {
                    splits.insert(e);
                    if pieces.insert(g) {
                        next.push(g);
                    }
                }
            }
        }
        Ok((pieces, splits))
    }

    /// Whether the bands of two of the asked edges round `pieces` come together on them.
    fn used_up(
        &mut self,
        pieces: &BTreeSet<FaceId>,
        asks: &[BlendAsk],
        asked: &Asked,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let tol = cx.doc.resolution().approx().mm();
        let mut round: Vec<AskedBeside> = Vec::new();
        let mut flat = None;
        for &f in pieces {
            self.face(f, budget, cx)?;
            for e in face_edges(self.body, f) {
                let Some(ask) = asked.get(&e).and_then(|&i| asks.get(i)) else {
                    continue;
                };
                let Some([a, b]) = flat_corner::two_faces(self.body, e) else {
                    continue;
                };
                let side = if a == f { b } else { a };
                let n = self.plane(f, budget, cx)?;
                if let (Some((_, n)), Some((_, m))) = (n, self.plane(side, budget, cx)?) {
                    flat = Some(n);
                    let on = (e, m);
                    round.extend(AskedBeside::of(self.body, ask, on, tol, budget, cx.stop)?);
                }
            }
        }
        let Some(n) = flat else {
            return Ok(false);
        };
        for (i, a) in round.iter().enumerate() {
            for b in round.iter().skip(i + 1) {
                walk(1, budget, cx.stop)?;
                if flat_corner::bands_meet(n, [a, b], tol) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Adds to `to` what goes with the pieces of one flat, `splits` between them (module docs); nothing
    /// where the body is to be left as given.
    fn take(
        &mut self,
        (pieces, splits): (&BTreeSet<FaceId>, &BTreeSet<EdgeId>),
        (asks, asked, opts): (&[BlendAsk], &Asked, &BlendOptions),
        to: &mut Gone,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let Some(&first) = pieces.first() else {
            return Ok(());
        };
        let ends: BTreeSet<VertexId> = (splits.iter())
            .filter_map(|&e| self.body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        let (mut beside, mut at) = (BTreeSet::new(), BTreeSet::new());
        let mut same: Vec<[FaceId; 2]> = pieces.iter().map(|&f| [first, f]).collect();
        for &v in &ends {
            let Some(vertex) = self.body.vertex(v) else {
                return Ok(());
            };
            let mut left = Vec::new();
            for e in vertex.edges().map(scx_brep::Edge::id) {
                self.step(1, budget, cx)?;
                if !splits.contains(&e) {
                    left.push(e);
                }
            }
            let named = opts.corner_at.len() + opts.edge_turns.len() + opts.setbacks.len();
            walk((1 + named) as u64, budget, cx.stop)?;
            let (picks, others): (Vec<EdgeId>, Vec<EdgeId>) =
                left.iter().partition(|e| asked.contains_key(e));
            match picks.as_slice() {
                // a line that ends on an edge that is not asked
                [] => {}
                // on one that goes on past it, not asked
                &[e] => {
                    if others
                        .iter()
                        .any(|&x| crate::outline::one_curve(self.body, e, x))
                    {
                        return Ok(());
                    }
                    continue;
                }
                &[e, x] if crate::outline::one_curve(self.body, e, x) => {
                    let ask = |e: EdgeId| asked.get(&e).and_then(|&i| asks.get(i));
                    let alike = matches!((ask(e), ask(x)), (Some(a), Some(b))
                        if a.size == b.size && a.section == b.section);
                    if !alike || names(opts, v, [e, x]) {
                        return Ok(());
                    }
                    let mut corner = false;
                    for &y in &others {
                        let Some(two) = flat_corner::two_faces(self.body, y) else {
                            corner = true;
                            break;
                        };
                        if !self.one_plane(two, budget, cx)? {
                            corner = true;
                            break;
                        }
                        beside.insert(y);
                        same.push(two);
                    }
                    if corner {
                        return Ok(());
                    }
                }
                _ => continue,
            }
            at.insert(v);
        }
        to.splits.extend(splits);
        to.splits.extend(beside);
        to.at.extend(at);
        for [a, b] in same {
            to.same.join(a, b);
        }
        Ok(())
    }
}

/// Whether the normals of two planes' records point one way.
fn along(p: &Plane, q: &Plane) -> bool {
    Vec3::from(p.frame().z()).dot(Vec3::from(q.frame().z())) > 0.0
}

/// Whether `opts` names the vertex `v`, where the asked edges `edges` meet, or sets one of them back
/// at no named end.
fn names(opts: &BlendOptions, v: VertexId, edges: [EdgeId; 2]) -> bool {
    opts.corner_at.iter().any(|c| c.vertex == v)
        || opts.edge_turns.iter().any(|t| t.vertex == Some(v))
        || (opts.setbacks.iter())
            .any(|s| s.vertex == Some(v) || (s.vertex.is_none() && edges.contains(&s.edge)))
}

/// The divided flats of `body` on which the bands of two of `asks` come together (module docs);
/// `None` where there is none.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF12093: for two picks or more, the edges of the faces beside them, each by its faces' normals
// or by the first corner off the plane, a unit for 64; each face's plane and box are read once, and paid for
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Strips>, InsertError> {
    let edges =
        || (asks.iter().enumerate()).flat_map(|(i, a)| a.edges.iter().map(move |&e| (e, i)));
    if edges().nth(1).is_none() {
        return Ok(None);
    }
    walk(0, budget, cx.stop)?;
    let mut read = Read::new(body);
    let mut asked = Asked::new();
    for (e, i) in edges() {
        read.step(1, budget, cx)?;
        asked.insert(e, i);
    }
    if asked.len() < 2 {
        return Ok(None);
    }
    let mut seen = BTreeSet::new();
    let mut gone = Gone::default();
    for &e in asked.keys() {
        for f in flat_corner::two_faces(body, e).into_iter().flatten() {
            if seen.contains(&f) {
                continue;
            }
            let (pieces, splits) = read.pieces(f, &asked, &mut seen, budget, cx)?;
            if splits.is_empty() || !read.used_up(&pieces, asks, &asked, budget, cx)? {
                continue;
            }
            read.take(
                (&pieces, &splits),
                (asks, &asked, opts),
                &mut gone,
                budget,
                cx,
            )?;
        }
    }
    if gone.splits.is_empty() {
        return Ok(None);
    }
    let mut groups: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for f in gone.same.keys() {
        groups.entry(gone.same.root(f)).or_default().push(f);
    }
    let mut onto = BTreeMap::new();
    for group in groups.values() {
        // a plane's own record where one of them has it, else the first net's
        let own = |f: &&FaceId| {
            body.face(**f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        let Some(&one) = group.iter().find(own).or_else(|| group.first()) else {
            continue;
        };
        let Some(plane) = read.plane(one, budget, cx)?.map(|(p, _)| p) else {
            return Ok(None);
        };
        onto.extend(group.iter().map(|&f| (f, Surface::Plane(plane))));
    }
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let mut ends = OnPlanes::new();
    if onto.keys().any(net) {
        let all = asked.keys().copied().collect();
        ends = read.flats.round_edges(body, &all, budget, cx)?;
        ends.retain(|(f, _)| !onto.contains_key(f));
    }
    Ok(Some(Strips {
        splits: gone.splits,
        at: gone.at,
        onto,
        ends,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use scx_boolean::{Tool, split_faces};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::*;
    use crate::Size;

    /// The block 40 by 20 with a bevel 6 back, `4 (n + 1)` long, its bevel divided by `n` lines 4 apart,
    /// and both long edges of the bevel, in pieces, asked at `r`.
    fn divided(n: u32, r: f64) -> (Brep, [BlendAsk; 1]) {
        let doc = Document::default();
        let at = [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 20.0],
            [6.0, 20.0],
            [0.0, 14.0],
        ];
        let p = |i: usize| {
            let [x, y] = *at.get(i % 5).unwrap();
            Point2::new(x, y)
        };
        let sides = (0..5).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let long = Length::from_mm(4.0 * f64::from(n + 1));
        let span = Span::new(Length::from_mm(0.0), long);
        let b = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let slant = |f: &scx_brep::Face<'_>| {
            crate::runout::outward(&b, f.id()).is_some_and(|n| n.x < -0.1 && n.y > 0.1)
        };
        let bevel = b.faces().find(slant).unwrap().id();
        let planes: Vec<Surface> = (1..=n)
            .map(|i| {
                let at = Point3::new(0.0, 0.0, 4.0 * f64::from(i));
                Surface::Plane(Plane::new(Frame::new(at, Vec3::Z, Vec3::X).unwrap()))
            })
            .collect();
        let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
        let b = split_faces(&b, &[bevel], &tools, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let long = |e: &scx_brep::Edge<'_>| {
            let on = |p: Point3| {
                (p.x - 6.0).abs() + (p.y - 20.0).abs() < 1e-9
                    || p.x.abs() + (p.y - 14.0).abs() < 1e-9
            };
            let [p, q] = [e.start().point(), e.end().point()];
            on(p) && on(q) && (p.x - q.x).abs() < 1e-9
        };
        let edges: Vec<EdgeId> = b.edges().filter(long).map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 2 * (n as usize + 1));
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        (b, asks)
    }

    /// What a reading of the flats takes is enough, one unit less is not, and a stop is heard before
    /// anything is read; with bands that leave some of the bevel every pair of pieces is one unit, and all
    /// but the pairs grows as the pieces do. The same of the joining.
    #[test]
    fn the_reading_and_the_joining_are_paid_for() {
        let doc = Document::default();
        for r in [1.0, 12.0] {
            let rest = [7_u32, 31].map(|n| {
                let (b, asks) = divided(n, r);
                let opts = BlendOptions::default();
                let run = |limit: u64, stop: &Stop| {
                    let (mut budget, mut plain) = (Budget::new(limit), PlainCx::new());
                    let got = find(
                        &b,
                        &asks,
                        &opts,
                        &mut budget,
                        &plain.cx_stopping(&doc, stop),
                    );
                    (got, budget.used())
                };
                let (got, all) = run(u64::MAX, &Stop::new());
                let found = got.unwrap();
                assert_eq!(found.is_some(), r > 2.0, "{n} {r}");
                assert!(run(all, &Stop::new()).0.is_ok(), "{n} {r}");
                let (short, _) = run(all - 1, &Stop::new());
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{n} {r}");
                let stop = Stop::new();
                stop.set();
                let (stopped, used) = run(u64::MAX, &stop);
                assert!(matches!(stopped, Err(InsertError::Stopped)) && used <= 1);
                let Some(found) = found else {
                    let picks = 2 * u64::from(n + 1);
                    return all - picks * (picks - 1) / 2;
                };
                assert_eq!(found.splits.len(), n as usize);
                assert_eq!(found.at.len(), 2 * n as usize);
                let join = |limit: u64, stop: &Stop| {
                    let (mut budget, mut plain) = (Budget::new(limit), PlainCx::new());
                    let cx = plain.cx_stopping(&doc, stop);
                    let got =
                        crate::own_splits::strips_whole(&b, &asks, &opts, &found, &mut budget, &cx);
                    (got.map(|c| c.map(|c| c.body.edges().len())), budget.used())
                };
                let (got, joining) = join(u64::MAX, &Stop::new());
                assert_eq!(got.unwrap(), Some(15), "{n}");
                assert!(join(joining, &Stop::new()).0.is_ok());
                let (short, _) = join(joining - 1, &Stop::new());
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{n}");
                let (stopped, _) = join(u64::MAX, &stop);
                assert!(matches!(stopped, Err(InsertError::Stopped)), "{n}");
                all
            });
            assert!(rest[1] <= 5 * rest[0], "{r}: {rest:?}");
        }
    }

    /// A prism over the regular polygon of `n` sides, its top a spline copy of the plane, and two edges of
    /// the top asked.
    fn spline_cap(n: u32) -> (Brep, [BlendAsk; 1]) {
        let doc = Document::default();
        let p = |i: u32| {
            let t = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            Point2::new(
                100.0 * scx_num::fmath::cos(t),
                100.0 * scx_num::fmath::sin(t),
            )
        };
        let sides = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
        let b = (made::extrude(&region, &Frame::WORLD, span, &doc).unwrap()).body;
        let up =
            |f: &scx_brep::Face<'_>| crate::runout::outward(&b, f.id()).is_some_and(|n| n.z > 0.5);
        let top = b.faces().find(up).unwrap();
        let (top, net) = (top.id(), top.surface().to_nurbs(&top.uv_box().unwrap()));
        let edges: Vec<EdgeId> = face_edges(&b, top);
        let mut draft = b.into_draft();
        draft.face_mut(top).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net.unwrap()));
        let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let asks = [BlendAsk {
            edges: vec![edges[0], edges[n as usize / 2]],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        (b, asks)
    }

    /// A spline top with many sides and no line on it: each neighbour is told off by the first corner that is
    /// off its plane, so four times the sides take four times the work. Any less than that runs out, and a
    /// stop is heard on the way.
    #[test]
    fn the_neighbours_of_a_spline_top_take_work_as_they_are_many() {
        let doc = Document::default();
        let work = [64, 256, 1024].map(|n| {
            let (b, asks) = spline_cap(n);
            let run = |limit: u64, stop: &Stop| {
                let (mut budget, mut plain) = (Budget::new(limit), PlainCx::new());
                let cx = plain.cx_stopping(&doc, stop);
                let got = find(&b, &asks, &BlendOptions::default(), &mut budget, &cx);
                (got.map(|x| x.is_some()), budget.used())
            };
            let (got, all) = run(u64::MAX, &Stop::new());
            assert!(!got.unwrap(), "{n}");
            assert!(run(all, &Stop::new()).0.is_ok(), "{n}");
            for short in [all - 1, all / 2, all / 4] {
                let got = run(short, &Stop::new()).0;
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{n} {short}");
            }
            for at in [all / 4, all / 2, all - all / 8] {
                let (got, used) = crate::trace::stops_after(at, |stop| run(u64::MAX, stop));
                assert!(matches!(got, Err(InsertError::Stopped)), "{n} {at}");
                assert!(used < all, "{n} {at}: {used} {all}");
            }
            all
        });
        assert!(work[1] <= 5 * work[0], "{work:?}");
        assert!(work[2] <= 5 * work[1], "{work:?}");
        // a few units for each side, not a unit for each pair
        assert!(work[2] < 16 * 1024, "{work:?}");
    }

    /// A pyramid over a regular polygon of `n` corners, its base two pieces that are spline copies of one
    /// plane; every edge at the apex is asked, and two sides of the base whose bands meet on it.
    fn pyramid(n: usize) -> (Brep, [BlendAsk; 1]) {
        let doc = Document::default();
        let mut at: Vec<Point3> = (0..n)
            .map(|i| {
                let [i, n] = [i, n].map(|k| f64::from(u32::try_from(k).unwrap()));
                let t = core::f64::consts::TAU * i / n;
                Point3::new(
                    10.0 * scx_num::fmath::cos(t),
                    10.0 * scx_num::fmath::sin(t),
                    0.0,
                )
            })
            .collect();
        at.push(Point3::new(0.0, 0.0, 12.0));
        let mut rings: Vec<Vec<usize>> = (0..n).map(|i| vec![i, (i + 1) % n, n]).collect();
        rings.push((0..=n / 2).rev().collect());
        rings.push((n / 2..=n).rev().map(|i| i % n).collect());
        let b = scx_make::polyhedron(&at, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let base: Vec<FaceId> = (b.faces().map(scx_brep::Face::id))
            .filter(|&f| crate::runout::outward(&b, f).is_some_and(|n| n.z < -0.9 * n.length()))
            .collect();
        assert_eq!(base.len(), 2);
        let middle = |e: &scx_brep::Edge<'_>| {
            let [p, q] = [e.start().point(), e.end().point()];
            p + (q - p) * 0.5
        };
        let of = |want: &dyn Fn(Point3) -> bool| -> Vec<EdgeId> {
            (b.edges().filter(|e| want(middle(e))))
                .map(scx_brep::Edge::id)
                .collect()
        };
        let mut edges = of(&|p| p.z > 1.0);
        assert_eq!(edges.len(), n);
        // the sides of the base just past the two corners farthest along Y
        for side in [1.0, -1.0] {
            let near = |p: Point3| p.z.abs() < 1e-9 && p.y * side > 9.0 && p.x * side < 0.0;
            edges.extend(of(&near).first());
        }
        assert_eq!(edges.len(), n + 2);
        let nets: Vec<_> = (base.iter())
            .map(|&f| {
                let face = b.face(f).unwrap();
                (f, face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap())
            })
            .collect();
        let mut draft = b.into_draft();
        for (f, net) in nets {
            draft.face_mut(f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        }
        let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(30.0)),
            section: Section::Circle,
        }];
        (b, asks)
    }

    /// The nets at the ends of many picks that meet at one vertex: the vertex is walked once, so the fins read
    /// grow as the picks do; they are paid for, and a stop is heard while they are gathered.
    #[test]
    fn the_ends_of_picks_that_meet_at_one_vertex_are_walked_once() {
        use crate::flat::tests::fins_at_ends;
        for n in [16_usize, 64, 256] {
            let (b, asks) = pyramid(n);
            let doc = Document::default();
            let (got, fins) = fins_at_ends(&Stop::new(), |stop| {
                let (mut budget, mut plain) = (Budget::unlimited(), PlainCx::new());
                let cx = plain.cx_stopping(&doc, stop);
                find(&b, &asks, &BlendOptions::default(), &mut budget, &cx).unwrap()
            });
            assert!(got.is_some_and(|s| s.splits.len() == 1), "{n}");
            // two at each of the apex's edges, and at most four edges at each corner of the base
            assert!(fins > 0 && fins <= 10 * n as u64, "{n}: {fins}");

            // the gathering alone, before any net is read
            let all: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.clone()).collect();
            let run = |limit: u64, stop: &Stop| {
                fins_at_ends(stop, |stop| {
                    let (mut budget, mut plain) = (Budget::new(limit), PlainCx::new());
                    let cx = plain.cx_stopping(&doc, stop);
                    let got = Flats::default().round_edges(&b, &all, &mut budget, &cx);
                    got.map(|x| x.len())
                })
            };
            assert_eq!(run(u64::MAX, &Stop::new()).0.unwrap(), 2, "{n}");
            if n < 64 {
                continue;
            }
            let (short, read) = run(1, &Stop::new());
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{n}");
            assert!(read < fins, "{n}: {read} {fins}");
            // past the reading of the picks, a unit for 64, among the fins
            let at = n as u64 / 64 + 2;
            let (stopped, read) = crate::trace::stops_after(at, |stop| run(u64::MAX, stop));
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{n}");
            assert!(read > 0 && read < fins, "{n}: {read} {fins}");
        }
    }
}
