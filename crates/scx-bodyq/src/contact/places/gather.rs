// Written for solidcorex. Apache-2.0.
//! The least places of single pairs of faces, edges and vertices made into the places of the two
//! boundaries.
//!
//! One place is found many times: the nearest pair on the line where a cylinder is cut in two is
//! one of each half and one of the line, and the area of a pin in a bore cut in two is two areas.
//! Those that touch are one. Two that touch have boxes that do, so only those are compared.

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_brep::Entity;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_surface::Bracket;

use super::super::{Foot, Witness};
use super::area::Strip;
use super::parts::{Find, Form};
use super::rate::{Tied, Track, Way};
use super::tie::Tie;
use super::{Place, Run, RunSide, Spread};
use crate::error::BodyqError;

/// The entities of each face searched, with itself.
type Closures = BTreeMap<Entity, BTreeSet<Entity>>;

/// The places `finds` make up, the nearest first. `closures` are those of the two sides, whose edges
/// and vertices may stand `off` their faces; two points within `near` are one. `go_on` is asked
/// before each step and for each two that are compared.
pub(super) fn gather(
    finds: Vec<Find>,
    closures: &[Closures; 2],
    near: f64,
    off: f64,
    mut go_on: impl FnMut() -> Result<(), BodyqError>,
) -> Result<Vec<Place>, BodyqError> {
    let mut group: Vec<usize> = (0..finds.len()).collect();
    let boxes: Vec<Extent3d> = finds.iter().map(first_box).collect();
    for (i, j) in BoxTree::new(&boxes).self_pairs_until(near + off, &mut go_on)? {
        let (a, b) = (root(&mut group, i), root(&mut group, j));
        if a != b
            && let (Some(f), Some(g)) = (finds.get(i), finds.get(j))
            && touch(f, g, closures, near)
            && let Some(x) = group.get_mut(a.max(b))
        {
            *x = a.min(b);
        }
    }
    let mut members: BTreeMap<usize, Vec<Find>> = BTreeMap::new();
    for (i, f) in finds.into_iter().enumerate() {
        members.entry(root(&mut group, i)).or_default().push(f);
    }
    let mut places = Vec::new();
    for m in members.into_values() {
        places.extend(place(m, closures, near, &mut go_on)?);
    }
    in_order(&mut places);
    Ok(places)
}

/// Each of `finds` as a place of its own.
pub(super) fn single(finds: Vec<Find>, near: f64) -> Vec<Place> {
    let one = |f| {
        place(
            vec![f],
            &[Closures::new(), Closures::new()],
            near,
            &mut || Ok(()),
        )
        .ok()
        .flatten()
    };
    let mut places: Vec<Place> = finds.into_iter().filter_map(one).collect();
    in_order(&mut places);
    places
}

/// The box of the points of a find on the first body.
fn first_box(f: &Find) -> Extent3d {
    let of = |r: &Run| match &r.a {
        RunSide::Point(p) => Extent3d::from_point(*p),
        RunSide::Curve(c) => {
            let on = c.point_over(Ivl::new(r.from.min(r.to), r.from.max(r.to)));
            let low = Point3::new(on.x.lo, on.y.lo, on.z.lo);
            Extent3d::from_corners(low, Point3::new(on.x.hi, on.y.hi, on.z.hi))
        }
    };
    let made = match &f.form {
        Form::Pair => {
            let [p, _] = f.witness;
            Extent3d::from_point(p)
        }
        Form::Run(runs) => {
            let boxes: Option<Vec<Extent3d>> = runs.iter().map(of).collect();
            boxes.and_then(|b| b.into_iter().reduce(Extent3d::union))
        }
        Form::Area(_) => None,
    };
    made.unwrap_or(f.bx)
}

/// The nearest first.
fn in_order(places: &mut [Place]) {
    places.sort_by(|p, q| {
        p.gap
            .upper()
            .total_cmp(&q.gap.upper())
            .then_with(|| p.on.cmp(&q.on))
    });
}

/// The first member of the group of `i`, the way there cut short.
fn root(group: &mut [usize], mut i: usize) -> usize {
    while let Some(&up) = group.get(i) {
        if up == i {
            break;
        }
        let next = group.get(up).copied().unwrap_or(up);
        if let Some(x) = group.get_mut(i) {
            *x = next;
        }
        i = next;
    }
    i
}

/// Whether two finds have a pair of points in common, or, for areas, an edge they join at.
fn touch(f: &Find, g: &Find, closures: &[Closures; 2], near: f64) -> bool {
    if f.gap.lo > g.gap.hi + near || g.gap.lo > f.gap.hi + near {
        return false;
    }
    match (&f.form, &g.form) {
        (Form::Area(s), Form::Area(t)) => {
            let key = |x: &Strip| (x.side, x.entity);
            let mut of: BTreeMap<_, Vec<&Strip>> = BTreeMap::new();
            for y in t {
                of.entry(key(y)).or_default().push(y);
            }
            let same = |x: &Strip| of.get(&key(x)).into_iter().flatten();
            s.iter().any(|x| same(x).any(|y| joins(x, y)))
        }
        (Form::Area(_), _) => holds(f, g, closures),
        (_, Form::Area(_)) => holds(g, f, closures),
        (Form::Pair, Form::Pair) => same(f.witness, g.witness, near),
        (Form::Run(r), Form::Pair) => r.iter().any(|r| on_run(r, g.witness, near)),
        (Form::Pair, Form::Run(r)) => r.iter().any(|r| on_run(r, f.witness, near)),
        (Form::Run(r), Form::Run(s)) => r
            .iter()
            .any(|x| s.iter().any(|y| crosses(x, y, near) || crosses(y, x, near))),
    }
}

/// Whether two strips are stretches of one edge that meet.
fn joins(x: &Strip, y: &Strip) -> bool {
    x.side == y.side
        && x.entity == y.entity
        && matches!(x.entity, Entity::Edge(_))
        && x.from <= y.to
        && y.from <= x.to
}

/// Whether `low`, at the distance the area `area` keeps, is one of its pairs of points: its
/// entities belong to the area's.
fn holds(area: &Find, low: &Find, closures: &[Closures; 2]) -> bool {
    let [a, b] = area.on;
    let [p, q] = low.on;
    let [ca, cb] = closures;
    let within = |c: &Closures, face: Entity, e: Entity| {
        face == e || c.get(&face).is_some_and(|own| own.contains(&e))
    };
    within(ca, a, p) && within(cb, b, q)
}

fn same([p, q]: [Point3; 2], [r, s]: [Point3; 2], near: f64) -> bool {
    p.distance(r) <= near && q.distance(s) <= near
}

/// Whether an end or the middle of the run `y` is on the run `x`.
fn crosses(x: &Run, y: &Run, near: f64) -> bool {
    [y.from, 0.5 * (y.from + y.to), y.to]
        .iter()
        .any(|&t| on_run(x, [y.a.point(t), y.b.point(t)], near))
}

/// Whether the pair of points `w` is one of the run.
fn on_run(r: &Run, w: [Point3; 2], near: f64) -> bool {
    let [p, q] = w;
    let at = match (r.a.parameter(p, [r.from, r.to]), &r.a) {
        (Some(t), _) => t,
        (None, RunSide::Point(_)) => match r.b.parameter(q, [r.from, r.to]) {
            Some(t) => t,
            None => return false,
        },
        _ => return false,
    };
    same([r.a.point(at), r.b.point(at)], w, near)
}

/// How many dimensions the parts of a find have: 4 for two faces.
fn rank(on: &[Entity; 2]) -> usize {
    on.iter()
        .map(|e| match e {
            Entity::Face(_) => 2,
            Entity::Edge(_) => 1,
            _ => 0,
        })
        .sum()
}

/// The place some finds that touch make up.
fn place(
    mut finds: Vec<Find>,
    closures: &[Closures; 2],
    near: f64,
    go_on: &mut impl FnMut() -> Result<(), BodyqError>,
) -> Result<Option<Place>, BodyqError> {
    let form = |f: &Find| match f.form {
        Form::Area(_) => 2,
        Form::Run(_) => 1,
        Form::Pair => 0,
    };
    let least = finds.iter().map(|f| f.gap.hi).fold(f64::INFINITY, f64::min);
    let lower = finds.iter().map(|f| f.gap.lo).fold(f64::INFINITY, f64::min);
    // the witness is one of the widest, the longest and the highest parts, as near as any
    let long = |f: &Find| match &f.form {
        Form::Run(r) => r.iter().map(Run::length).sum(),
        _ => 0.0,
    };
    finds.sort_by(|f, g| {
        let far = |f: &Find| f.gap.lo > least;
        far(f)
            .cmp(&far(g))
            .then_with(|| form(g).cmp(&form(f)))
            .then_with(|| rank(&g.on).cmp(&rank(&f.on)))
            .then_with(|| long(g).total_cmp(&long(f)))
            .then_with(|| f.on.cmp(&g.on))
    });
    let mut areas: Vec<[Entity; 2]> = Vec::new();
    let mut runs: Vec<Run> = Vec::new();
    let mut on: Vec<[Entity; 2]> = Vec::new();
    let mut seen = BTreeSet::new();
    let mut tracks: Vec<Track> = Vec::new();
    let mut bare: Vec<Track> = Vec::new();
    // an area proved level, whose edges and corners are as far apart as the rest of it
    let level: Vec<(usize, &Find)> = finds
        .iter()
        .enumerate()
        .filter(|(_, f)| matches!(f.form, Form::Area(_)) && f.tie != Tie::Loose)
        .collect();
    let touching = |f: &Find| f.tracks.iter().all(|t| matches!(t.way, Way::Bare { .. }));
    for (i, f) in finds.iter().enumerate() {
        if seen.insert(f.on) {
            on.push(f.on);
        }
        match &f.form {
            Form::Area(_) => areas.push(f.on),
            Form::Run(r) => runs.extend(r.iter().cloned()),
            Form::Pair => {}
        }
        // only those as near as the place are its nearest pairs
        if f.gap.lo <= least {
            let of = level.iter().find(|(_, area)| holds(area, f, closures));
            let tie = match of.copied().unwrap_or((i, f)) {
                (k, area) if k != i && !touching(area) => Some(Tied::Held),
                (_, f) if f.tie == Tie::Loose => None,
                (k, area) => Some(match area.tie {
                    Tie::Gap(d) => Tied::Gap(d),
                    _ => Tied::Of(k),
                }),
            };
            for t in &f.tracks {
                let t = Track { tie, ..t.clone() };
                if matches!(t.way, Way::Bare { .. }) {
                    bare.push(t);
                } else {
                    tracks.push(t);
                }
            }
        }
    }
    let Some(first) = finds.first() else {
        return Ok(None);
    };
    let [p, q] = first.witness;
    let [a, b] = first.on;
    if let Some(rest) = on.get_mut(1..) {
        rest.sort_by(|x, y| rank(y).cmp(&rank(x)).then_with(|| x.cmp(y)));
    }
    // a touch at an edge that lies in a face's or an area's own touch has its normal
    if tracks.is_empty() {
        tracks = bare;
    }
    let spread = if !areas.is_empty() {
        areas.sort_unstable();
        areas.dedup();
        Spread::Area(areas)
    } else if runs.is_empty() {
        Spread::Pair
    } else {
        Spread::Run(joined(runs, near, go_on)?)
    };
    Ok(Bracket::new(lower.min(least), least).map(|gap| Place {
        gap,
        spread,
        witness: Witness {
            a: Foot {
                entity: a,
                point: p,
            },
            b: Foot {
                entity: b,
                point: q,
            },
        },
        on,
        tracks,
    }))
}

/// The runs with those along one pair of curves that meet made one.
fn joined(
    runs: Vec<Run>,
    near: f64,
    go_on: &mut impl FnMut() -> Result<(), BodyqError>,
) -> Result<Vec<Run>, BodyqError> {
    let mut out: Vec<Run> = Vec::new();
    for r in runs {
        let mut r = r;
        // as long as one of those kept meets it, take that in
        let mut i = 0;
        while let Some(k) = out.get(i) {
            go_on()?;
            if let Some([from, to]) = along(k, &r, near) {
                let k = out.swap_remove(i);
                r = Run {
                    from: k.from.min(from),
                    to: k.to.max(to),
                    ..k
                };
                i = 0;
            } else {
                i += 1;
            }
        }
        out.push(r);
    }
    out.sort_by(|x, y| y.length().total_cmp(&x.length()));
    Ok(out)
}

/// The stretch of the run `k`'s curves that `r` covers, where `r` runs along them and meets `k`.
fn along(k: &Run, r: &Run, near: f64) -> Option<[f64; 2]> {
    let ends = [r.from, r.to].map(|t| [r.a.point(t), r.b.point(t)]);
    let mid = 0.5 * (r.from + r.to);
    let mid = [r.a.point(mid), r.b.point(mid)];
    let long = r.length().max(k.length());
    let speed = k.length() / (k.to - k.from);
    let [s, e] = ends.map(|[p, q]| k.unbounded(p, q));
    let (s, e, m) = (s?, e?, k.unbounded(mid[0], mid[1])?);
    let on = |t: f64, w: [Point3; 2]| same([k.a.point(t), k.b.point(t)], w, near);
    let [first, last] = ends;
    if !(on(s, first) && on(e, last) && on(m, mid)) || long <= 0.0 {
        return None;
    }
    if k.is_round() {
        // the turns of a circle: laid beside `k`, on the side it meets
        let turn = core::f64::consts::TAU;
        let half = 0.5 * r.length() / speed;
        let back = ((k.from - m) / turn).round();
        let options = [back - 1.0, back, back + 1.0].map(|n| {
            let m = m + n * turn;
            [m - half, m + half]
        });
        return options
            .into_iter()
            .find(|[s, e]| *s <= k.to + near / speed && *e >= k.from - near / speed)
            .map(|[s, e]| {
                let whole = (e.max(k.to) - s.min(k.from)).min(turn);
                [s, e.min(s.min(k.from) + whole).max(s)]
            });
    }
    let over = [s.min(e), s.max(e)];
    (over[0] <= k.to + near / speed && over[1] >= k.from - near / speed).then_some(over)
}

impl Run {
    /// How long it is, on the longer of its curves.
    fn length(&self) -> f64 {
        self.a
            .length([self.from, self.to])
            .max(self.b.length([self.from, self.to]))
    }

    fn is_round(&self) -> bool {
        [&self.a, &self.b]
            .iter()
            .any(|p| matches!(p, RunSide::Curve(scx_curve::Curve::Circle(_))))
    }

    /// The parameter of the points `p` and `q` on the whole curves.
    fn unbounded(&self, p: Point3, q: Point3) -> Option<f64> {
        let over = [f64::NEG_INFINITY, f64::INFINITY];
        self.a
            .parameter(p, over)
            .or_else(|| self.b.parameter(q, over))
    }
}
