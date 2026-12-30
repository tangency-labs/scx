// Written for solidcorex. Apache-2.0.
//! Forecast a cut along a shared chord between two NURBS patches.
//!
//! Use both initial chart triangulations, including their interior samples.
//! A one-sided test near an acute corner cannot distinguish a bad chord
//! from a true knife edge. A forecast only requests midpoint samples on
//! the original wire. The usual refinement, fold checks and triangle
//! accounting still run on the resulting mesh. Any unavailable proof or
//! unsupported input falls back to the regular path, with no wire edit.
use scx_nurbs::Approach;
use std::collections::BTreeSet;

use super::{
    BTreeMap, Budget, Face, FaceId, Grid, Lines, Mesh, Point2, Points, Split, Stop, Surface, Vec3,
    Work, flipped, folds, gather, grid_face, side_key,
};
struct Side<'a> {
    face: Face<'a>,
    uv: [Point2; 3],
    normal: Vec3,
    direction: bool,
    turned: bool,
    sided: bool,
}
impl Side<'_> {
    fn leaning(&self, across: Vec3) -> Option<bool> {
        // Reject true knife edges: the adjacent triangle folds back
        // against the analytic surface itself even without the chord.
        let n = self.normal;
        let orientation = if flipped(self.face) { -1. } else { 1. };

        let m = crate::curved::middle(self.uv, [false; 3]);
        let normal = |p: Point2| {
            // At a crease read each corner from the triangle's own
            // side, just as the final mesh does.
            let side = |u, v| {
                if self.sided && v < u {
                    Approach::Below
                } else {
                    Approach::Above
                }
            };
            self.face
                .surface()
                .normal(p, [side(p.x, m.x), side(p.y, m.y)])
                .map(|n| n.as_vec() * orientation)
        };
        let at = normal(m)?;
        if folds(across, at) {
            return Some(false);
        }
        if crate::curved::leans(n.dot(at), n) {
            return Some(true);
        }
        for p in self.uv {
            if crate::curved::leans(n.dot(normal(p)?), n) {
                return Some(true);
            }
        }
        Some(false)
    }
}

struct Boundary<'a> {
    keys: Vec<([u32; 2], Side<'a>)>,
    unresolved: Vec<[[u64; 3]; 2]>,
}

fn read<'a>(
    f: Face<'a>,
    grid: &Grid,
    thin: &BTreeMap<[u32; 2], Vec3>,
    shared: &BTreeSet<[u32; 2]>,
    mesh: &Mesh,
    lines: &Lines<'_>,
    vertices: usize,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Boundary<'a>> {
    stop.check().ok()?;
    let mut s = Points::default();
    s.vertices = vertices;
    s.tol = tol;
    s.cut_folds = true;
    gather(
        mesh,
        lines,
        f,
        &mut s,
        grid.zone,
        &|a, b| grid.pole_steps(a, b),
        budget,
        stop,
    )
    .ok()?;
    let unresolved = crate::curved::unresolved(&s);
    let surface = f.surface();
    let chart = grid.chart(surface);
    grid.lattice(surface, &mut s, budget).ok()?;
    grid.constrain(surface, &mut s).ok()?;
    s.xy.extend(s.uv.iter().map(|p| chart.xy(*p)));
    let cdt = s.initial(budget).ok()?;
    let tris = s.chart_triangles(&cdt).ok()?;
    let collect = |s: &Points, tris: &[[u32; 3]]| {
        let rim = crate::curved::boundary_sides(s);
        let mut keys = vec![];
        for &tri in tris {
            let [a, b, c] = tri.map(|k| k as usize);
            // A pole may require its limiting normal. Leave it to the
            // ordinary triangulation and its full pole treatment.
            if *s.pole.get(a)? || *s.pole.get(b)? || *s.pole.get(c)? {
                continue;
            }
            for (i, j) in [(a, b), (b, c), (c, a)] {
                let (Some(p), Some(q)) = (*s.mesh.get(i)?, *s.mesh.get(j)?) else {
                    continue;
                };
                let key = [p.min(q), p.max(q)];
                if !shared.contains(&key) {
                    continue;
                }
                if rim
                    .binary_search(&[i.min(j) as u32, i.max(j) as u32])
                    .is_err()
                {
                    continue;
                }
                if crate::shape::cuttable(s, i as u32, j as u32, grid.zone) != Some(key) {
                    continue;
                }
                let n = (*s.at.get(b)? - *s.at.get(a)?).cross(*s.at.get(c)? - *s.at.get(a)?);
                let z = Side {
                    face: f,
                    uv: [*s.uv.get(a)?, *s.uv.get(b)?, *s.uv.get(c)?],
                    normal: if flipped(f) { -n } else { n },
                    direction: (p < q) != flipped(f),
                    turned: false,
                    sided: s.sided,
                };
                keys.push((key, z));
            }
        }
        Some(keys)
    };
    let mut keys = collect(&s, &tris)?;
    let aligned = keys.iter().any(|(key, q)| {
        thin.get(key)
            .is_some_and(|&n| folds(-n, q.normal) && q.leaning(n) == Some(true))
    });
    let paired = keys
        .iter()
        .any(|(key, q)| thin.get(key).is_some_and(|&n| folds(n, q.normal)));
    // Both sides may initially be nearly edge-on pointing in the
    // same direction. Repairing a fold inside the larger chart can
    // turn its first triangle around the shared chord.
    if aligned && !paired && s.uv.len() <= 512 {
        let revised =
            crate::curved::forecast_mend(&mut s, tris, &chart, surface, grid.zone, budget, stop)?;
        let previous = keys;
        keys = collect(&s, &revised)?;
        for (key, t) in &mut keys {
            t.turned = previous
                .iter()
                .any(|(id, u)| id == key && u.normal.dot(t.normal) < 0.);
        }
    }
    Some(Boundary { keys, unresolved })
}

pub(super) fn initial(
    jobs: &[(Face<'_>, Work<'_>)],
    keep: &[bool],
    narrow: &[FaceId],
    mesh: &Mesh,
    lines: &Lines<'_>,
    points: &Points,
    budget: &mut Budget,
    stop: &Stop,
    exec: Option<&dyn scx_algo::executor::Executor>,
) -> Option<Vec<Split>> {
    const MAX_PATCHES: usize = 32;
    if narrow.is_empty() {
        return None;
    }
    // Bound speculative work. Large collections still get the normal
    // fold check, as do shaped faces.

    if narrow.len() > MAX_PATCHES {
        return None;
    }
    let mut selected = vec![];
    let mut shared = BTreeSet::new();
    let mut adjacent = BTreeSet::new();
    for &(f, ref job) in jobs {
        if keep.get(f.id().index()) != Some(&true) {
            continue;
        }
        let Work::Grid(grid, None) = job else {
            continue;
        };
        if grid.creases.is_empty() || !matches!(f.surface(), Surface::Nurbs(_)) {
            continue;
        }
        let mut candidate = false;
        for u in f.uses() {
            let edge = u.edge();
            let mut uses = edge.uses();
            let (Some(a), Some(b), None) = (uses.next(), uses.next(), uses.next()) else {
                continue;
            };
            let other = if a.face().id() == f.id() {
                b.face().id()
            } else {
                a.face().id()
            };
            if other == f.id() || !narrow.contains(&other) {
                continue;
            }
            let line = mesh.edges.get(*lines.line_of.get(edge.id().index())?)?;
            for pair in line.points.windows(2) {
                let [a, b] = *pair else { return None };
                if a == b || !shared.insert([a.min(b), a.max(b)]) {
                    return None;
                }
            }
            adjacent.insert(other);
            candidate = true;
        }
        if candidate {
            selected.push((f, *grid, false));
        }
        if selected.len() + adjacent.len() > MAX_PATCHES {
            return None;
        }
    }
    let primary = adjacent.len();
    if primary == 0 {
        return None;
    }
    for &(f, ref job) in jobs {
        if adjacent.contains(&f.id())
            && let Work::Grid(grid, None) = job
        {
            selected.push((f, *grid, true));
        }
    }
    selected.sort_by_key(|v| !v.2);
    let n = selected.len();
    if n <= primary || n > MAX_PATCHES {
        return None;
    }
    let out = (0..n)
        .map(|_| std::sync::OnceLock::new())
        .collect::<Vec<_>>();
    let (vertices, tol) = (points.vertices, points.tol);
    let limit = budget.remaining();
    let run = |i: usize, thin: &BTreeMap<[u32; 2], Vec3>| {
        if let Some(slot) = out.get(i) {
            slot.get_or_init(|| {
                let Some(&(f, grid, _)) = selected.get(i) else {
                    return (0, None);
                };
                let mut paid = Budget::new(limit);
                let result = read(
                    f, grid, thin, &shared, mesh, lines, vertices, tol, &mut paid, stop,
                );
                (paid.used(), result)
            });
        }
    };
    let mut plausible = false;
    let mut thin = BTreeMap::new();
    for i in 0..primary {
        run(i, &thin);
        let (used, boundary) = out.get(i)?.get()?;
        budget.record(*used);
        for (key, t) in &boundary.as_ref()?.keys {
            thin.insert(*key, t.normal);
        }
        if plausible {
            continue;
        }
        for (_, a) in &boundary.as_ref()?.keys {
            let at = a.uv[0];
            let beside = a.face.surface().normal(at, [Approach::Above; 2])?.as_vec();
            // The strongest opposition in the tangent plane is the
            // negative projection onto it. This only selects candidates.
            let across = beside * a.normal.dot(beside) - a.normal;
            if folds(across, a.normal) {
                plausible = true;
                break;
            }
        }
    }
    if !plausible {
        return Some(vec![]);
    }
    if let Some(e) = exec {
        e.scope(n - primary, &|j| {
            if j < n - primary {
                run(primary + j, &thin);
            }
        });
    }
    for i in primary..n {
        run(i, &thin);
    }
    let mut edges = BTreeMap::new();
    let mut protected = points.unresolved.clone();
    // Even if a worker fails, charge every completed trial before
    // falling back to the ordinary triangulation.
    for slot in out.get(primary..)? {
        budget.record(slot.get()?.0);
    }
    for (i, slot) in out.into_iter().enumerate() {
        let boundary = slot.into_inner()?.1?;
        protected.extend(boundary.unresolved);
        for (ends, z) in boundary.keys {
            edges
                .entry(ends)
                .or_insert_with(Vec::new)
                .push((z, selected.get(i)?.2));
        }
    }
    // A geometrically different edge with the same two sample IDs
    // must not inherit a midpoint request from this pair.
    let mut hits = vec![];
    let mut refined = BTreeMap::new();
    for (key, sides) in edges {
        let [(a, p), (b, q)] = sides.as_slice() else {
            continue;
        };
        if p == q || a.direction == b.direction {
            continue;
        }
        let [i, j] = key;
        let [u, v] = [
            *mesh.positions.get(i as usize)?,
            *mesh.positions.get(j as usize)?,
        ];
        if protected.contains(&side_key(u, v)) {
            continue;
        }
        let yes = if folds(a.normal, b.normal) {
            a.leaning(b.normal) == Some(true) && b.leaning(a.normal) == Some(true)
        } else if (a.turned || b.turned)
            && a.normal.dot(b.normal) < 0.
            && a.leaning(b.normal) == Some(true)
            && b.leaning(a.normal) == Some(true)
            && mesh.positions.len() <= 32768
        {
            // The panel reversed during the rehearsal. Use the actual
            // strip triangle if its initial direction was inconclusive.
            // No relaxed angular limit or extrapolated normal.
            let (thin, panel) = if *p { (a, b) } else { (b, a) };
            let (_, grid, _) = selected.iter().find(|x| x.0.id() == thin.face.id())?;
            let sides = refined.entry(thin.face.id()).or_insert_with(|| {
                let mut scratch = mesh.clone();
                let mut state = Points::default();
                state.vertices = vertices;
                state.tol = tol;
                state.cut_folds = true;
                state.unresolved.clone_from(&points.unresolved);
                if grid_face(
                    &mut scratch,
                    lines,
                    thin.face,
                    grid,
                    None,
                    &mut state,
                    budget,
                    stop,
                )
                .is_err()
                    || !state.splits.is_empty()
                    || !state.stations.is_empty()
                    || !state.awaiting.is_empty()
                {
                    return Vec::new();
                }
                state.beside
            });
            sides.iter().any(|side| {
                side.side == key
                    && side.up != panel.direction
                    && folds(side.normal, panel.normal)
                    && side
                        .surface
                        .is_some_and(|normal| !folds(normal, panel.normal))
                    && panel.leaning(side.normal) == Some(true)
            })
        } else {
            false
        };
        if yes {
            hits.push(Split { ends: key, at: 0.5 });
        }
    }
    if !hits.is_empty() {
        let mut seen = BTreeSet::new();
        for line in &mesh.edges {
            for pair in line.points.windows(2) {
                let [a, b] = *pair else { return None };
                let id = [a.min(b), a.max(b)];
                if hits.binary_search_by_key(&id, |x| x.ends).is_ok() && !seen.insert(id) {
                    return None;
                }
            }
        }
    }
    Some(hits)
}
