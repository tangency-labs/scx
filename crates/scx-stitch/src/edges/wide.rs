// Written for solidcorex. Apache-2.0.
//! Which of the cuts that only the caller's gap allows are made. Such a cut is WIDE: its vertex lies
//! farther from the edge than either's record. The pin cuts at every one, in the order it meets them
//! (`heal/stitch/p2.rs`, `split_edges_with_vertices`), and moves the vertex; here
//!
//! - a cut is made only for a piece to join ([`Wide::matched`]), and an edge that another sheet's may
//!   join whole is kept whole, even where a cut of it would join too;
//! - of cuts that shut each other out the nearer is made, and where none is nearer by more than the
//!   coincidence none is, and the edges are told as [`Left::Ambiguous`] ([`choose`]).
//!
//! All work is paid by the entry, and the stop polled, before it is done.

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::{Entity, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use super::{Cut, Piece, SheetEdge, Test, UNIT, mm, proved_test, share};
use crate::error::{StitchDefect, StitchError};
use crate::report::Left;

/// The budget and the stop, asked together before each step.
pub(super) struct Meter<'b> {
    budget: &'b mut Budget,
    stop: &'b Stop,
    /// The charge, counted down from here, at which the stop is set.
    #[cfg(test)]
    halt: Option<usize>,
}

impl<'b> Meter<'b> {
    pub(super) const fn new(budget: &'b mut Budget, stop: &'b Stop) -> Self {
        Self {
            budget,
            stop,
            #[cfg(test)]
            halt: None,
        }
    }

    /// Pays for `n` entries.
    fn pay(&mut self, n: usize) -> Result<(), StitchError> {
        #[cfg(test)]
        if let Some(left) = &mut self.halt {
            *left = left.saturating_sub(1);
            if *left == 0 {
                self.stop.set();
            }
        }
        self.budget.charge(UNIT.saturating_mul(n as u64))?;
        self.stop.check()?;
        Ok(())
    }

    /// Pays for sorting `n` entries, or for a tree of them.
    fn pay_sorted(&mut self, n: usize) -> Result<(), StitchError> {
        self.pay(n.saturating_mul(n.max(2).ilog2() as usize))
    }
}

/// A cut that only the gap allows.
pub(super) struct WideCut {
    /// The edge, by its place.
    pub(super) edge: usize,
    pub(super) cut: Cut,
    /// The point of the edge there.
    pub(super) foot: Point3,
    /// How far the vertex is from it.
    pub(super) away: f64,
}

/// Whether another sheet's edge joins an edge from end to end as it is.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Mate {
    /// One does, by itself: whether it is joined depends on the others there too.
    Whole,
    /// None is known to, and for one it is open.
    Open,
    /// None does.
    None,
}

/// The vertices on each edge, and the edges at each vertex that cuts.
struct Shared {
    on: Vec<BTreeSet<VertexId>>,
    at: BTreeMap<VertexId, Vec<usize>>,
}

/// The edges asked for their mates, each once.
pub(super) struct Wide<'e, 'a> {
    edges: &'e [SheetEdge<'a>],
    by_ends: BTreeMap<[VertexId; 2], Vec<usize>>,
    /// The share of the budget each edge asked gets.
    each: u64,
    known: BTreeMap<usize, Mate>,
    /// The pairs of edges left open, by their places, the lower first.
    open: BTreeMap<[usize; 2], Left>,
}

fn draft() -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

impl<'e, 'a> Wide<'e, 'a> {
    /// For `n` cuts.
    pub(super) fn new(
        edges: &'e [SheetEdge<'a>],
        n: usize,
        m: &mut Meter<'_>,
    ) -> Result<Self, StitchError> {
        let mut by_ends: BTreeMap<[VertexId; 2], Vec<usize>> = BTreeMap::new();
        for (k, e) in edges.iter().enumerate() {
            m.pay(1)?;
            let [a, b] = e.ends;
            by_ends.entry([a.min(b), a.max(b)]).or_default().push(k);
        }
        Ok(Self {
            edges,
            by_ends,
            each: share(m.budget, n.saturating_mul(4)),
            known: BTreeMap::new(),
            open: BTreeMap::new(),
        })
    }

    /// The pairs of edges whose being one is open, and which kept a cut back.
    pub(super) fn into_open(self) -> BTreeMap<[usize; 2], Left> {
        self.open
    }

    /// Whether another sheet's edge joins edge `k` whole. One that does is enough; a pair left open
    /// is kept, and is no leave to cut.
    fn mate(&mut self, k: usize, m: &mut Meter<'_>) -> Result<Mate, StitchError> {
        if let Some(&known) = self.known.get(&k) {
            return Ok(known);
        }
        let whole = |k: usize, e: &SheetEdge<'_>| Piece {
            edge: k,
            interval: e.interval,
            ends: e.ends,
            at: e.at,
        };
        let e = self.edges.get(k).ok_or_else(draft)?;
        let [a, b] = e.ends;
        let mut mine = Budget::new(self.each);
        let mut found = Mate::None;
        for &i in self
            .by_ends
            .get(&[a.min(b), a.max(b)])
            .into_iter()
            .flatten()
        {
            m.pay(1)?;
            let f = self.edges.get(i).ok_or_else(draft)?;
            if f.sheet == e.sheet || f.fins == 0 {
                continue;
            }
            let (pe, pf) = (whole(k, e), whole(i, f));
            let by = e.reach.max(f.reach);
            match proved_test((e, &pe), (f, &pf), by, &mut mine, m.budget, m.stop)? {
                Test::Within(_) => {
                    found = Mate::Whole;
                    break;
                }
                Test::Beyond => {}
                Test::Open(lower, upper, spent) => {
                    found = Mate::Open;
                    self.open
                        .entry([k.min(i), k.max(i)])
                        .or_insert_with(|| Left::Undecided {
                            edge: e.at.min(f.at),
                            with: Entity::Edge(e.at.max(f.at)),
                            lower: mm(lower),
                            upper: mm(upper),
                            allowance: mm(by),
                            spent,
                        });
                }
            }
        }
        self.known.insert(k, found);
        Ok(found)
    }

    /// Of `cuts` and `wide` together.
    fn shared(
        &self,
        cuts: &[Vec<Cut>],
        wide: &[WideCut],
        m: &mut Meter<'_>,
    ) -> Result<Shared, StitchError> {
        let mut on: Vec<BTreeSet<VertexId>> = Vec::with_capacity(self.edges.len());
        for (e, cs) in self.edges.iter().zip(cuts) {
            m.pay(1)?;
            let mut vs = BTreeSet::from(e.ends);
            for c in cs {
                m.pay(1)?;
                vs.insert(c.vertex);
            }
            on.push(vs);
        }
        let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for w in wide {
            m.pay(1)?;
            let vs = on.get_mut(w.edge).ok_or_else(draft)?;
            vs.insert(w.cut.vertex);
            at.entry(w.cut.vertex).or_default();
        }
        for (k, vs) in on.iter().enumerate() {
            for v in vs {
                m.pay(1)?;
                if let Some(ks) = at.get_mut(v) {
                    ks.push(k);
                }
            }
        }
        Ok(Shared { on, at })
    }

    /// The edges a piece of `w`'s could join once it is cut: open ones of another sheet at the vertex,
    /// with a second vertex in common, that nothing joins whole. The first alone, or `all`.
    fn partners(
        &mut self,
        w: &WideCut,
        s: &Shared,
        all: bool,
        m: &mut Meter<'_>,
    ) -> Result<Vec<usize>, StitchError> {
        let edges = self.edges;
        let e = edges.get(w.edge).ok_or_else(draft)?;
        let mine = s.on.get(w.edge).ok_or_else(draft)?;
        let mut found = Vec::new();
        for &i in s.at.get(&w.cut.vertex).into_iter().flatten() {
            m.pay(1)?;
            let (Some(f), Some(theirs)) = (edges.get(i), s.on.get(i)) else {
                return Err(draft());
            };
            if f.sheet == e.sheet || f.fins != 1 {
                continue;
            }
            let mut common = 0;
            for v in theirs {
                m.pay(1)?;
                common += usize::from(mine.contains(v));
                if common == 2 {
                    break;
                }
            }
            if common == 2 && self.mate(i, m)? == Mate::None {
                found.push(i);
                if !all {
                    break;
                }
            }
        }
        Ok(found)
    }

    /// Those of the cuts `wide` that can end a joined piece. Any other would only tie two sheets
    /// together at a point, or take an edge apart that is, or may be, closed already, as where two
    /// bodies stand side by side within the gap. Each pass but the last drops one or more.
    pub(super) fn matched(
        &mut self,
        cuts: &[Vec<Cut>],
        mut wide: Vec<WideCut>,
        m: &mut Meter<'_>,
    ) -> Result<Vec<WideCut>, StitchError> {
        loop {
            if wide.is_empty() {
                return Ok(wide);
            }
            let shared = self.shared(cuts, &wide, m)?;
            let before = wide.len();
            let mut kept = Vec::with_capacity(before);
            for w in wide {
                if !self.partners(&w, &shared, false, m)?.is_empty()
                    && self.mate(w.edge, m)? == Mate::None
                {
                    kept.push(w);
                }
            }
            wide = kept;
            if wide.len() == before {
                return Ok(wide);
            }
        }
    }

    /// What the cuts `tied` ([`choose`]), among all of `wide`, leave open: each edge with the two or
    /// more it could join a piece of.
    pub(super) fn ambiguous(
        &mut self,
        cuts: &[Vec<Cut>],
        wide: &[WideCut],
        tied: &[usize],
        m: &mut Meter<'_>,
    ) -> Result<Vec<Left>, StitchError> {
        if tied.is_empty() {
            return Ok(Vec::new());
        }
        let shared = self.shared(cuts, wide, m)?;
        let mut pairs: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for w in tied.iter().filter_map(|&i| wide.get(i)) {
            for i in self.partners(w, &shared, true, m)? {
                m.pay(1)?;
                pairs.entry(w.edge).or_default().insert(i);
                pairs.entry(i).or_default().insert(w.edge);
            }
        }
        let at = |k: &usize| self.edges.get(*k).map(|e| e.at);
        let mut left = Vec::new();
        for (k, with) in &pairs {
            m.pay(with.len())?;
            if with.len() > 1 {
                let mut partners: Vec<_> = with.iter().filter_map(at).collect();
                partners.sort_unstable();
                let edge = at(k).ok_or_else(draft)?;
                left.push(Left::Ambiguous { edge, partners });
            }
        }
        Ok(left)
    }
}

/// Which of `wide` are made, by their places, and which are not because another is as near.
#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct Choice {
    pub(super) made: Vec<usize>,
    pub(super) tied: Vec<usize>,
}

/// Chooses between cuts that shut each other out: at one vertex on two edges of a sheet, for that
/// would pinch its faces there, as beside a spike's tip; and on one edge with feet no farther apart
/// than its reach, wherever along it they are, for the piece between them could be shorter than the
/// gap. A cut in `cuts`, within the records, stands before any wide one; `held` has its vertex and
/// sheet.
///
/// A cut is made where its vertex is nearer than that of every other it shuts out by more than
/// `zone`, those aside that a cut made shuts out. Where that is so of none, none is made: neither the
/// sheets' order, nor their ids, nor the axes say which.
pub(super) fn choose(
    edges: &[SheetEdge<'_>],
    cuts: &[Vec<Cut>],
    wide: &[WideCut],
    held: &BTreeSet<(VertexId, usize)>,
    zone: f64,
    m: &mut Meter<'_>,
) -> Result<Choice, StitchError> {
    // The feet of the wide cuts, then those of the other cuts of the same edges.
    let mut feet: Vec<(usize, Point3)> = Vec::with_capacity(wide.len());
    let mut asked: BTreeSet<usize> = BTreeSet::new();
    let mut at: BTreeMap<(VertexId, usize), Vec<usize>> = BTreeMap::new();
    for (i, w) in wide.iter().enumerate() {
        m.pay(1)?;
        feet.push((w.edge, w.foot));
        asked.insert(w.edge);
        let e = edges.get(w.edge).ok_or_else(draft)?;
        at.entry((w.cut.vertex, e.sheet)).or_default().push(i);
    }
    for &k in &asked {
        let (Some(e), Some(own)) = (edges.get(k), cuts.get(k)) else {
            return Err(draft());
        };
        for c in own {
            m.pay(1)?;
            feet.push((k, e.curve.point(c.at)));
        }
    }
    m.pay_sorted(feet.len())?;
    let boxed = |&(_, p): &(usize, Point3)| Extent3d::from_point(p).ok_or_else(draft);
    let boxes = feet.iter().map(boxed).collect::<Result<Vec<_>, _>>()?;
    let tree = BoxTree::new(&boxes);
    m.pay_sorted(wide.len())?;
    let mut order: Vec<usize> = (0..wide.len()).collect();
    let away = |i: usize| wide.get(i).map_or(f64::INFINITY, |w| w.away);
    order.sort_by(|&i, &j| away(i).total_cmp(&away(j)));

    // What the cuts within the records shut out.
    let mut space = Overlaps::new();
    let mut shut = Vec::with_capacity(wide.len());
    for w in wide {
        m.pay(1)?;
        let e = edges.get(w.edge).ok_or_else(draft)?;
        shut.push(held.contains(&(w.cut.vertex, e.sheet)));
    }
    for (&(k, p), q) in feet.iter().zip(&boxes).skip(wide.len()) {
        m.pay(1)?;
        let e = edges.get(k).ok_or_else(draft)?;
        for &j in tree.overlapping_in(q, e.reach, &mut space) {
            m.pay(1)?;
            let (Some(s), Some(&(l, foot))) = (shut.get_mut(j), feet.get(j)) else {
                continue;
            };
            *s |= l == k && foot.distance(p) <= e.reach;
        }
    }

    let mut out = Choice::default();
    let mut others = Vec::new();
    // Nearest first: when a cut is read, every nearer one is made, shut out or tied. The order of
    // cuts as near does not matter: they shut each other out only where neither is made.
    for i in order {
        m.pay(1)?;
        let (Some(w), Some(q)) = (wide.get(i), boxes.get(i)) else {
            return Err(draft());
        };
        if shut.get(i) == Some(&true) {
            continue;
        }
        let e = edges.get(w.edge).ok_or_else(draft)?;
        others.clear();
        for &j in at.get(&(w.cut.vertex, e.sheet)).into_iter().flatten() {
            m.pay(1)?;
            if j != i {
                others.push(j);
            }
        }
        for &j in tree.overlapping_in(q, e.reach, &mut space) {
            m.pay(1)?;
            let &(k, p) = feet.get(j).ok_or_else(draft)?;
            if j != i && j < wide.len() && k == w.edge && p.distance(w.foot) <= e.reach {
                others.push(j);
            }
        }
        m.pay(others.len())?;
        let rival = |j: &usize| shut.get(*j) == Some(&false) && away(*j) <= w.away + zone;
        if others.iter().any(rival) {
            out.tied.push(i);
            continue;
        }
        for &j in &others {
            if let Some(s) = shut.get_mut(j) {
                *s = true;
            }
        }
        out.made.push(i);
    }
    out.made.sort_unstable();
    out.tied.sort_unstable();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use scx_brep::EdgeId;
    use scx_curve::{Circle, Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;

    use super::*;

    const ZONE: f64 = 1e-5;
    const ROWS: [usize; 3] = [64, 2048, 8192];

    fn v(i: usize) -> VertexId {
        VertexId::from_raw(u32::try_from(i).unwrap())
    }

    /// An open edge of the sheet `sheet`, given `reach`, along all of `curve` from 0 to `to`.
    fn edge(
        sheet: usize,
        i: u32,
        curve: &Curve,
        to: f64,
        ends: [usize; 2],
        reach: f64,
    ) -> SheetEdge<'_> {
        SheetEdge {
            sheet,
            id: EdgeId::from_raw(i),
            at: EdgeId::from_raw(i),
            curve,
            interval: Extent1d::new(0.0, to).unwrap(),
            record: ZONE,
            reach,
            ends: ends.map(v),
            fins: 1,
            bx: Extent3d::from_point(Point3::ORIGIN).unwrap(),
        }
    }

    fn cut_at(e: &SheetEdge<'_>, edge: usize, at: f64, vertex: usize, away: f64) -> WideCut {
        let cut = Cut {
            at,
            vertex: v(vertex),
            gap: away,
            far: away,
        };
        WideCut {
            edge,
            cut,
            foot: e.curve.point(at),
            away,
        }
    }

    fn x_axis(length: f64) -> Curve {
        Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(length, 0.0, 0.0)).unwrap())
    }

    /// What `f` pays, once it has been run with exactly that, with less, and with the stop set at
    /// charges from the first to the last.
    fn paid<T>(f: impl Fn(&mut Meter<'_>) -> Result<T, StitchError>) -> u64 {
        let run = |limit: u64, halt: Option<usize>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut m = Meter {
                budget: &mut budget,
                stop: &stop,
                halt,
            };
            let got = f(&mut m);
            let left = m.halt;
            (got, budget.used(), left)
        };
        let (got, work, left) = run(u64::MAX, Some(usize::MAX));
        let charges = usize::MAX - left.unwrap();
        assert!(got.is_ok() && charges > 4);
        assert!(run(work, None).0.is_ok());
        for limit in [0, work / 2, work - 1] {
            let got = run(limit, None).0;
            assert!(matches!(got, Err(StitchError::Exhausted { .. })), "{limit}");
        }
        for halt in [1, charges / 2, charges] {
            assert!(matches!(
                run(u64::MAX, Some(halt)).0,
                Err(StitchError::Cancelled)
            ));
        }
        work
    }

    /// Cuts well apart on one edge, the farthest along it the nearest to it, so that each is chosen
    /// before all those it follows on the edge: the work grows as `n log n`, and it is paid.
    #[test]
    fn a_long_row_of_cuts_is_chosen_from_in_step_with_its_length() {
        let line = x_axis(1.0);
        let edges = [edge(0, 0, &line, 1.0, [0, 1], 1e-6)];
        for n in ROWS {
            let row = |i: usize| {
                let at = 1.0 - (i + 1) as f64 / (n + 2) as f64;
                cut_at(&edges[0], 0, at, i + 2, 1e-3 + 1e-4 * i as f64)
            };
            let wide: Vec<_> = (0..n).map(row).collect();
            let none = BTreeSet::new();
            let pick = |m: &mut Meter<'_>| choose(&edges, &[vec![]], &wide, &none, ZONE, m);
            let work = paid(pick);
            let most = 12 * n as u64 * u64::from(n.ilog2());
            assert!((n as u64..most).contains(&work), "{n}: {work}");
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            let got = pick(&mut Meter::new(&mut all, &stop)).unwrap();
            assert_eq!((got.made.len(), got.tied.len()), (n, 0));
        }
    }

    /// The same row, each corner that of a short edge beside the long one whose other end cuts it
    /// too: all are kept, and every entry copied is paid for.
    #[test]
    fn a_long_row_of_cuts_is_matched_in_step_with_its_length() {
        let line = x_axis(1.0);
        for n in ROWS {
            let mut edges = vec![edge(0, 0, &line, 1.0, [0, 1], 1e-6)];
            for i in 0..n / 2 {
                let ends = [2 * i + 2, 2 * i + 3];
                edges.push(edge(i + 1, i as u32 + 1, &line, 1.0, ends, 1e-6));
            }
            let cuts: Vec<Vec<Cut>> = edges.iter().map(|_| vec![]).collect();
            let row = |m: &mut Meter<'_>| {
                let at = |i: usize| (i + 1) as f64 / (n + 2) as f64;
                let wide = (0..n).map(|i| cut_at(&edges[0], 0, at(i), i + 2, 1e-3));
                Wide::new(&edges, n, m)?.matched(&cuts, wide.collect(), m)
            };
            let work = paid(row);
            assert!((3 * n as u64..20 * n as u64).contains(&work), "{n}: {work}");
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            assert_eq!(row(&mut Meter::new(&mut all, &stop)).unwrap().len(), n);
        }
    }

    /// Feet are apart in space, not only along the edge: on a hairpin whose legs are `g` apart, the
    /// last of three cuts is beside the first, though the second lies between them along it.
    #[test]
    fn a_curve_that_comes_back_is_not_cut_twice_in_one_place() {
        let g = 1e-3;
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, g, 0.0],
            [0.0, g, 0.0],
        ];
        let pin = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let edges = [edge(0, 0, &pin, 3.0, [0, 1], 2.0 * g)];
        let row = [(0.5, 1.0), (1.0, 1.2), (2.5, 1.4)];
        let at = |(i, &(at, by)): (usize, &(f64, f64))| cut_at(&edges[0], 0, at, i + 2, by * g);
        let wide: Vec<_> = row.iter().enumerate().map(at).collect();
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let m = &mut Meter::new(&mut all, &stop);
        let got = choose(&edges, &[vec![]], &wide, &BTreeSet::new(), ZONE, m).unwrap();
        assert_eq!(
            got,
            Choice {
                made: vec![0, 1],
                tied: vec![]
            }
        );
    }

    /// Two arcs with the same ends, all but the allowance apart, are one only on enough budget. With
    /// a share cut small by cuts elsewhere the pair is open, never told apart, and the pair is kept
    /// to be told.
    #[test]
    fn a_whole_partner_no_share_decides_is_open() {
        let by = 1e-3;
        let arc = |r: f64| {
            let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let (one, two, far) = (arc(1.0), arc(1.0 + 0.9 * by), arc(1.0 + 3.0 * by));
        let ask = |other: &Curve, elsewhere: usize| {
            let edges = [
                edge(0, 0, &one, 3.0, [0, 1], by),
                edge(1, 1, other, 3.0, [0, 1], by),
            ];
            let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
            let m = &mut Meter::new(&mut budget, &stop);
            let mut w = Wide::new(&edges, 1 + elsewhere, m).unwrap();
            let got = [w.mate(0, m).unwrap(), w.mate(1, m).unwrap()];
            (got, w.into_open())
        };
        assert_eq!(ask(&two, 0), ([Mate::Whole; 2], BTreeMap::new()));
        assert_eq!(ask(&far, 0), ([Mate::None; 2], BTreeMap::new()));
        let (got, open) = ask(&two, 50_000);
        assert_eq!(got, [Mate::Open; 2]);
        assert_eq!(open.len(), 1);
        let told = open.get(&[0, 1]).unwrap();
        let Left::Undecided {
            edge,
            with,
            lower,
            upper,
            allowance,
            spent,
        } = told
        else {
            panic!("{told:?}")
        };
        assert_eq!(
            (*edge, *with),
            (EdgeId::from_raw(0), Entity::Edge(EdgeId::from_raw(1)))
        );
        assert!(
            lower <= allowance && allowance < upper && spent.is_some(),
            "{told:?}"
        );
    }
}
