// Written for solidcorex. Apache-2.0.
//! [`RimCorner::Ball`](crate::RimCorner::Ball): which corners of a rim the ball rolls round, and the
//! blend of an ask where it does not fit at each.

use super::{
    BTreeMap, BTreeSet, BlendAsk, BlendOptions, Blended, Brep, Curve, Cx, EdgeId, EdgeShape,
    FaceId, InsertError, Length, Section, Size, Surface, across, bends_in, local, one,
    rolled_after,
};
use crate::flat::{Flats, OnPlanes};
use crate::opening::pay;
use scx_base::union_find::Sets;
use scx_brep::{
    Entity, RegionId, VertexId,
    op::{Mm, Warning, WarningKind},
};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Vec3,
};
use scx_surface::Cylinder;
use std::collections::VecDeque;

/// The sine up to which two directions of a part are square or parallel: a turned or moved part's are off
/// by the rounding of its places over their distance.
pub(super) const SQUARE: f64 = 1e-10;

/// How a ball stands to the seam of two of a rim's rounds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Fit {
    /// It rolls along the seam.
    Rolls,
    /// Its face would fold over itself, or it is larger than the rounds it lies in. The largest that
    /// rolls, in mm, which rolls itself; 0 where none does.
    TooLarge(f64),
    /// A face of its own lies between the two rounds: there is no sharp seam to roll along.
    NoSeam,
}

/// Every seam an ask picks with an upright, by its edge.
pub(super) type Fits = BTreeMap<EdgeId, Fit>;

/// A round beside the seam: its axis along the rim, and the way from that axis to the seam, level with
/// the flat face.
struct Side {
    radius: f64,
    out: Vec3,
    /// How far up the round the seam starts: the sine of the angle over the axis' level.
    lift: f64,
    hollow: bool,
}

/// The surfaces of a body's faces, a net's by the form it is proved where it was asked for.
#[derive(Clone, Copy)]
struct Seen<'a> {
    body: &'a Brep,
    forms: &'a BTreeMap<FaceId, Surface>,
}

impl<'a> Seen<'a> {
    fn surface(self, id: FaceId) -> Option<&'a Surface> {
        match self.forms.get(&id) {
            Some(form) => Some(form),
            None => self.body.face(id).map(scx_brep::Face::surface),
        }
    }
}

/// How a ball of radius `big` fits along `arc`, picked with the upright `line` that ends on it.
/// `None` where the two are no corner of a rim.
fn fit(
    seen: Seen<'_>,
    [line, arc]: [EdgeId; 2],
    big: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Fit>, InsertError> {
    let b = seen.body;
    let Some((e, walls)) = b.edge(arc).zip(across(b, line)) else {
        return Ok(None);
    };
    let Some(rounds) = across(b, arc) else {
        return Ok(None);
    };
    let on_line = |v: &VertexId| b.edge(line).is_some_and(|l| l.ends().contains(v));
    let Some(far) = one(e.ends().into_iter().filter(|v| !on_line(v))) else {
        return Ok(None);
    };
    // the flat face the seam comes out on
    let mut flats = BTreeSet::new();
    for g in b.vertex(far).into_iter().flat_map(scx_brep::Vertex::edges) {
        pay(budget, stop)?;
        flats.extend(
            g.fins().map(|f| f.face).filter(|f| {
                !walls.contains(f) && matches!(seen.surface(*f), Some(Surface::Plane(_)))
            }),
        );
    }
    let Some(cap) = one(flats.into_iter()) else {
        return Ok(None);
    };
    Ok(along(seen, [line, arc], far, &rounds, cap, big))
}

fn along(
    seen: Seen<'_>,
    [line, arc]: [EdgeId; 2],
    far: VertexId,
    rounds: &BTreeSet<FaceId>,
    cap: FaceId,
    big: f64,
) -> Option<Fit> {
    let b = seen.body;
    let zone = b.resolution().zone().mm();
    let near = one(b.edge(arc)?.ends().into_iter().filter(|v| *v != far))?;
    let foot = b.vertex(near)?.point();
    let Surface::Plane(plane) = seen.surface(cap)? else {
        return None;
    };
    let mut sides = Vec::new();
    for &g in rounds {
        let c = match seen.surface(g)? {
            Surface::Cylinder(c) => c,
            Surface::Torus(_) => return Some(Fit::NoSeam),
            _ => return None,
        };
        let (axis, r) = (c.frame().z().as_vec(), c.radius().mm());
        // up is towards the flat face, which every round of its rim touches
        let n = plane.frame().z().as_vec();
        let off = (plane.frame().origin() - c.frame().origin()).dot(n);
        let up = if off < 0. { -n } else { n };
        if axis.dot(up).abs() > SQUARE || (off.abs() - r).abs() > zone {
            return None;
        }
        let from = foot - c.frame().origin();
        let level = up.cross(axis);
        let out = if from.dot(level) < 0. { -level } else { level };
        sides.push(Side {
            radius: r,
            out,
            lift: from.dot(up) / r,
            hollow: bends_in(b, g, c)?,
        });
    }
    let [a, c]: [Side; 2] = sides.try_into().ok()?;
    if a.radius != c.radius || a.hollow != c.hollow {
        return None;
    }
    let small = a.radius;
    let concave = match scx_bodyq::convex_mid(b, line, 1e-6).ok()? {
        scx_bodyq::Convexity::Convex => false,
        scx_bodyq::Convexity::Concave => true,
        _ => return None,
    };
    if concave == a.hollow {
        return Some(if big <= small {
            Fit::Rolls
        } else {
            Fit::TooLarge(small)
        });
    }
    // the ellipse's least radius of curvature on the ball's way, over R + r
    // (module docs of `rim_corner`)
    let s = 0.5 * (a.out + c.out).length();
    let t = a.lift.min(c.lift).clamp(0., 1.);
    let w = 1. + t * t * (1. / (s * s) - 1.);
    let bend = s * w * w.sqrt();
    if !bend.is_finite() {
        return None;
    }
    let fits = largest(small, bend, zone);
    Some(if big <= fits {
        Fit::Rolls
    } else {
        Fit::TooLarge(fits)
    })
}

/// The largest ball that rolls outside rounds of radius `small`, `bend` the least radius of curvature of
/// its centre's way over `R + r`: what is compared with the size asked and what is named are this one number.
///
/// What stays of the ball's face at its tightest place, on its inner side, is a piece of the part's surface
/// like any other, and one thinner than the resolution `zone` is none. 0 where no ball leaves that much.
fn largest(small: f64, bend: f64, zone: f64) -> f64 {
    let room = small * bend - zone;
    if bend >= 1. {
        f64::INFINITY
    } else if room > 0. {
        room / (1. - bend)
    } else {
        0.
    }
}

/// A picked edge and a face beside it.
type Pick = (EdgeId, FaceId);

/// An ask whose ball does not fit at one corner or more.
struct Parts {
    fits: Fits,
    /// The picks of the corners it does roll round, and those of no corner.
    rest: Vec<Pick>,
    /// The others, those that hang together in one.
    tight: Vec<Vec<Pick>>,
}

/// How a part of the picks is made.
#[derive(PartialEq)]
enum Way {
    /// The ball rolls round every corner of it.
    Ball,
    /// The rim after, at the corners of all these parts in one.
    Together(Vec<Vec<Pick>>),
    /// The rim after, at the one part.
    Alone,
}

/// `None` where the ball fits at every corner picked, or there is none.
fn parts(
    b: &Brep,
    forms: &BTreeMap<FaceId, Surface>,
    ask: &BlendAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Parts>, InsertError> {
    let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
        return Ok(None);
    };
    let mut at = BTreeMap::<VertexId, Vec<EdgeId>>::new();
    let mut curved = BTreeSet::new();
    let mut whole = BTreeMap::new();
    let mut sets = Sets::default();
    for &id in &ask.edges {
        pay(budget, stop)?;
        if whole.contains_key(&id) {
            continue;
        }
        let Some(e) = b.edge(id) else {
            return Ok(None);
        };
        let [p, q] = e.ends();
        let Some(beside) = e.fins().map(|f| f.face).min() else {
            return Ok(None);
        };
        sets.join(p, q);
        whole.insert(id, (p, beside));
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {
                for v in [p, q] {
                    at.entry(v).or_default().push(id);
                }
            }
            EdgeShape::Curve { .. } => {
                curved.insert(id);
            }
            EdgeShape::Collapsed => return Ok(None),
        }
    }
    let mut fits = Fits::new();
    let mut tight = BTreeSet::new();
    for arc in curved {
        pay(budget, stop)?;
        let ends = b.edge(arc).into_iter().flat_map(scx_brep::Edge::ends);
        let Some(line) = one(ends.flat_map(|v| at.get(&v).into_iter().flatten().copied())) else {
            continue;
        };
        let seen = Seen { body: b, forms };
        if let Some(fit) = fit(seen, [line, arc], big.mm(), budget, stop)? {
            fits.insert(arc, fit);
            if let (true, Some(&(v, _))) = (fit != Fit::Rolls, whole.get(&arc)) {
                tight.insert(sets.root(v));
            }
        }
    }
    if tight.is_empty() {
        return Ok(None);
    }
    let mut rest = Vec::new();
    let mut groups = BTreeMap::<VertexId, Vec<Pick>>::new();
    for (id, (v, beside)) in whole {
        pay(budget, stop)?;
        let root = sets.root(v);
        if tight.contains(&root) {
            groups.entry(root).or_default().push((id, beside));
        } else {
            rest.push((id, beside));
        }
    }
    Ok(Some(Parts {
        fits,
        rest,
        tight: groups.into_values().collect(),
    }))
}

/// The nets at the corners `ask` picks, each with the plane or cylinder it is proved, where the ball does
/// not fit at one of them: the rim is made again on those, as on the faces themselves. `None` where it
/// fits everywhere, and with no net there.
///
/// # Errors
///
/// A spent budget or a stop.
pub(in crate::insert) fn on_forms(
    b: &Brep,
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(VertexId, OnPlanes)>, InsertError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let mut lines = BTreeSet::new();
    let mut arcs = Vec::new();
    for &id in &ask.edges {
        pay(budget, cx.stop)?;
        let Some(e) = b.edge(id) else {
            return Ok(None);
        };
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => lines.extend(e.ends()),
            EdgeShape::Curve { .. } => arcs.push(id),
            EdgeShape::Collapsed => return Ok(None),
        }
    }
    let mut at = BTreeSet::new();
    let mut read = BTreeSet::new();
    let mut forms = BTreeMap::new();
    let mut flats = Flats::default();
    // both ends of an upright, and the seams' ends on the rims' flats
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for id in arcs {
        pay(budget, cx.stop)?;
        let two = b.edge(id).into_iter().flat_map(scx_brep::Edge::ends);
        if two.clone().any(|v| lines.contains(&v)) {
            ends.extend(two);
        }
    }
    if ends.is_empty() {
        return Ok(None);
    }
    ends.extend(lines);
    for v in ends {
        for e in b.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            for f in e.fins() {
                pay(budget, cx.stop)?;
                if read.insert(f.face)
                    && let Some(form) = flats.rim_form(b, f.face, budget, cx)?
                {
                    at.insert(v);
                    forms.insert(f.face, form);
                }
            }
        }
    }
    let Some(&vertex) = at.first() else {
        return Ok(None);
    };
    one_radius(&mut forms);
    let tight = parts(b, &forms, ask, budget, cx.stop)?.is_some();
    Ok(tight.then(|| (vertex, forms.into_iter().collect())))
}

/// Puts the cylinders of `forms` that have one radius within rounding on the same: each is read off its own
/// net. The least of each is taken, whatever the faces' order.
fn one_radius(forms: &mut BTreeMap<FaceId, Surface>) {
    let radius = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(c.radius().mm()),
        _ => None,
    };
    let mut all: Vec<f64> = forms.values().filter_map(radius).collect();
    all.sort_by(f64::total_cmp);
    for s in forms.values_mut() {
        let Surface::Cylinder(c) = s else {
            continue;
        };
        let r = c.radius().mm();
        let first = all.partition_point(|&x| x < r * (1. - SQUARE));
        if let Some(&least) = all.get(first)
            && let Ok(same) = Cylinder::new(*c.frame(), Length::from_mm(least), c.sense())
        {
            *s = Surface::Cylinder(same);
        }
    }
}

/// The refusal where the ball does not fit and the rim cannot be made again either: the seam with the
/// least that fits.
pub(super) fn refused(fits: &Fits) -> Option<InsertError> {
    fits.iter()
        .filter_map(|(&arc, fit)| match fit {
            Fit::TooLarge(fits) => Some((arc, *fits)),
            Fit::Rolls | Fit::NoSeam => None,
        })
        .min_by(|a, c| a.1.total_cmp(&c.1).then(a.0.cmp(&c.0)))
        .map(|(arc, fits)| InsertError::too_large(arc, fits))
}

/// Blends `ask`: the corners the ball rolls round in one blend, then each of the others with the rim
/// made about it again, on what the ones before left. `None` where the ball fits everywhere.
///
/// # Errors
///
/// A part's, a spent budget or a stop.
pub(super) fn over(
    b: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mut budget = cx.budget();
    let found = parts(b, &BTreeMap::new(), ask, &mut budget, cx.stop)?;
    // what is read here, over the parts' own work
    let mut read = budget.used();
    cx.scratch.note_charged(read);
    let Some(Parts { fits, rest, tight }) = found else {
        let mut made = cx.metered(&mut budget, |cx| {
            super::super::ordinary(b, std::slice::from_ref(ask), opts, cx)
        })?;
        made.done.report = made.done.report.plus_work(read);
        return Ok(Some(made));
    };
    let mut all: Option<Blended> = None;
    // The corners the ball does not fit at are made in one, as the rim's whole round allows, else one
    // after another. Which is read off the rim before either is built.
    // perf: a blend for each corner then: they are few, and each is as large as its corner.
    let mut queue = VecDeque::from([(rest, Way::Ball)]);
    if tight.len() > 1 {
        queue.push_back((tight.concat(), Way::Together(tight)));
    } else {
        queue.extend(tight.into_iter().map(|part| (part, Way::Alone)));
    }
    while let Some((edges, way)) = queue.pop_front() {
        if edges.is_empty() {
            continue;
        }
        cx.stop.check()?;
        let at = all.as_ref().map_or(b, |m| &m.done.body);
        // each pick as it is on `at`, and what it was
        let before = budget.used();
        let mut was = BTreeMap::new();
        for &(id, face) in &edges {
            pay(&mut budget, cx.stop)?;
            let now = match &all {
                None => Some(id),
                Some(m) => one(m.done.changes.edges.kept(id).into_iter()),
            };
            let Some(now) = now else {
                return Err(InsertError::RimTopology { face });
            };
            was.insert(now, id);
        }
        let carried = budget.used() - before;
        cx.scratch.note_charged(carried);
        read = read.saturating_add(carried);
        let part = BlendAsk {
            edges: was.keys().copied().collect(),
            ..ask.clone()
        };
        let here: Fits = was
            .iter()
            .filter_map(|(&now, id)| Some((now, *fits.get(id)?)))
            .collect();
        let made = local::counted(&mut budget, cx, |cx| {
            if way != Way::Ball
                && let Some(made) = rolled_after(at, &part, opts, Some(&here), cx)?
            {
                return Ok(Some(made));
            }
            match refused(&here) {
                Some(_) if matches!(way, Way::Together(_)) => Ok(None),
                Some(e) => Err(e),
                None => super::super::ordinary(at, std::slice::from_ref(&part), opts, cx).map(Some),
            }
        })?;
        let Some(mut made) = made else {
            if let Way::Together(each) = way {
                queue.extend(each.into_iter().map(|part| (part, Way::Alone)));
            }
            continue;
        };
        said(&mut made, &here, ask);
        for m in &mut made.made {
            m.edge = was.get(&m.edge).copied().unwrap_or(m.edge);
        }
        all = Some(match all {
            None => made,
            Some(first) => then(first, made),
        });
    }
    if let Some(m) = &mut all {
        m.done.report.work = m.done.report.work.saturating_add(read);
    }
    Ok(all)
}

/// Says of each seam of `here` the ball did not fit along how large a one does, on the face made there.
fn said(made: &mut Blended, here: &Fits, ask: &BlendAsk) {
    let Size::Radius(asked) = &ask.size else {
        return;
    };
    for (arc, fit) in here {
        let Fit::TooLarge(fits) = fit else {
            continue;
        };
        let face = made.made.iter().find(|m| m.edge == *arc).map(|m| m.face);
        made.done.report.warnings.push(Warning {
            entity: face.map_or(Entity::Region(RegionId::OUTSIDE), Entity::Face),
            kind: WarningKind::RimBallTooLarge {
                asked: Mm::new(asked.mm()),
                fits: Mm::new(*fits),
            },
        });
    }
    made.done.report.warnings.sort();
}

/// The blend `first` with `last`, made on its body, as one.
fn then(mut first: Blended, last: Blended) -> Blended {
    let during = &last.done.changes;
    let mut notes = local::followed(&first.done.report.warnings, during, &last.done.body);
    first.made = first
        .made
        .into_iter()
        .flat_map(|m| {
            let now = during.faces.kept(m.face).into_iter();
            now.map(|face| super::super::MadeFace { face, ..m.clone() })
                .collect::<Vec<_>>()
        })
        .chain(last.made)
        .collect();
    first.corners = crate::made_corner::joined(
        first.corners,
        last.corners,
        &first.done.changes,
        during,
        &last.done.body,
    );
    notes.extend_from_slice(&last.done.report.warnings);
    notes.sort();
    notes.dedup();
    first.done = first.done.then(last.done);
    first.done.report.warnings = notes;
    first
}

#[cfg(test)]
mod tests {
    use super::largest;

    #[test]
    fn no_ball_rolls_outside_rounds_too_small_to_leave_a_face() {
        for small in [1e-6, 1e-5, 2e-5] {
            assert_eq!(largest(small, 0.5, 1e-5).to_bits(), 0f64.to_bits());
        }
        assert!(largest(3e-5, 0.5, 1e-5) > 0.);
        assert!(largest(1e-6, 1., 1e-5).is_infinite());
    }
}
