// Written for solidcorex. Apache-2.0.
//! [`Changes::then`] over random chains of edits (86 §2.4's chain truth): following a name
//! through the fold of any run of edits reaches what walking them one by one reaches, and back
//! the same; the fold of the whole chain is the chain's events made as one edit; and the fold
//! is associative.
//!
//! The edits are bookkeeping on a strip with loose edges and vertices beside it (finished by
//! [`done`], references only): faces merged, cut (a new face derived from one, or from an
//! edge), removed or made free; loose edges and vertices merged, cut and removed. Loose
//! edges and vertices are never in a loop or at an edge's end, so every edit is valid.

use std::collections::BTreeSet;

use proptest::prelude::*;

use super::*;

/// What the chain can still name.
#[derive(Clone)]
struct Pools {
    shell: ShellId,
    faces: Vec<FaceId>,
    /// Loose edges with their ends.
    edges: Vec<(EdgeId, [VertexId; 2])>,
    /// Loose vertices, at no edge's end.
    vertices: Vec<VertexId>,
}

/// The start body and what its edits may name.
fn start() -> (Brep, Pools) {
    let s = strip(3);
    let mut d = s.draft;
    let at = |d: &mut Draft, x: f64, y: f64| {
        d.add_vertex(VertexRecord::new(Point3::new(x, y, 1.0)))
            .unwrap()
    };
    let edges = (0..3)
        .map(|i| {
            let x = f64::from(i);
            let ends = [at(&mut d, x, 0.0), at(&mut d, x, 1.0)];
            (segment(&mut d, ends), ends)
        })
        .collect();
    let vertices = (0..3).map(|i| at(&mut d, f64::from(i), 2.0)).collect();
    let (body, _) = done(d);
    let pools = Pools {
        shell: s.shell,
        faces: s.faces,
        edges,
        vertices,
    };
    (body, pools)
}

/// One event: what it does, and two picks from the pools.
type Op = (u8, u8, u8);

fn pick<T: Copy>(pool: &[T], k: u8) -> Option<(usize, T)> {
    let i = usize::from(k) % pool.len().max(1);
    pool.get(i).map(|&x| (i, x))
}

fn two<T: Copy>(pool: &[T], a: u8, b: u8) -> Option<(usize, T, T)> {
    let (i, x) = pick(pool, a)?;
    let (j, y) = pick(pool, b)?;
    (i != j).then_some((i, x, y))
}

/// Applies `op` to `d`, keeping `p` current. An op the pools cannot serve does nothing.
fn apply(d: &mut Draft, p: &mut Pools, (what, a, b): Op) {
    let loose_face = |d: &mut Draft, p: &Pools| {
        d.add_face(FaceRecord::new(plane(0.0), [p.shell, p.shell], Vec::new()))
            .unwrap()
    };
    match what % 11 {
        0 => {
            if let Some((i, x, y)) = two(&p.faces, a, b) {
                d.merge_face(x, y).unwrap();
                p.faces.remove(i);
            }
        }
        1 => {
            if let Some((_, f)) = pick(&p.faces, a) {
                let g = loose_face(d, p);
                d.derive(g, Origin::Face(f)).unwrap();
                p.faces.push(g);
            }
        }
        2 => {
            if let Some((i, f)) = pick(&p.faces, a) {
                d.remove_face(f).unwrap();
                p.faces.remove(i);
            }
        }
        3 => {
            if let Some((_, (e, _))) = pick(&p.edges, a) {
                let g = loose_face(d, p);
                d.derive(g, Origin::Edge(e)).unwrap();
                p.faces.push(g);
            }
        }
        4 => {
            let g = loose_face(d, p);
            d.derive(g, Origin::Free).unwrap();
            p.faces.push(g);
        }
        5 => {
            if let Some((i, (x, _), (y, _))) = two(&p.edges, a, b) {
                d.merge_edge(x, y).unwrap();
                p.edges.remove(i);
            }
        }
        6 => {
            if let Some((_, (e, ends))) = pick(&p.edges, a) {
                let n = segment(d, ends);
                d.derive(n, Origin::Edge(e)).unwrap();
                p.edges.push((n, ends));
            }
        }
        7 => {
            if let Some((i, (e, _))) = pick(&p.edges, a) {
                d.remove_edge(e).unwrap();
                p.edges.remove(i);
            }
        }
        8 => {
            if let Some((i, x, y)) = two(&p.vertices, a, b) {
                d.merge_vertex(x, y).unwrap();
                p.vertices.remove(i);
            }
        }
        9 => {
            if let Some((_, v)) = pick(&p.vertices, a) {
                let at = d.vertex(v).unwrap().point();
                let n = d.add_vertex(VertexRecord::new(at)).unwrap();
                d.derive(n, Origin::Vertex(v)).unwrap();
                p.vertices.push(n);
            }
        }
        _ => {
            if let Some((i, v)) = pick(&p.vertices, a) {
                d.remove_vertex(v).unwrap();
                p.vertices.remove(i);
            }
        }
    }
}

/// Where each entity an edit started with went, within its kind, as a step of a history
/// reads it: the pieces of its split, the survivor that absorbed it, the new entities of
/// its kind made from it, and itself unless gone. Entities not listed stay themselves.
fn heirs(c: &Changes) -> BTreeMap<Entity, BTreeSet<Entity>> {
    fn kind<I: Tracked>(k: &EntityChanges<I>, out: &mut BTreeMap<Entity, BTreeSet<Entity>>) {
        let mut named: BTreeMap<I, BTreeSet<I>> = BTreeMap::new();
        let mut gone: BTreeSet<I> = k.removed.iter().copied().collect();
        for &r in &k.removed {
            named.entry(r).or_default();
        }
        let of = |o: &Origin| I::of(o.part_of()?);
        for m in &k.merged {
            for &a in &m.absorbed {
                named.entry(a).or_default().insert(m.survivor);
                gone.insert(a);
            }
            for x in m.taken.iter().filter_map(of) {
                named.entry(x).or_default().insert(m.survivor);
            }
        }
        for (y, o) in &k.created {
            for x in o.iter().filter_map(of) {
                named.entry(x).or_default().insert(*y);
            }
        }
        for (x, mut to) in named {
            if !gone.contains(&x) {
                to.insert(x);
            }
            out.insert(x.into(), to.into_iter().map(Into::into).collect());
        }
    }
    let mut out = BTreeMap::new();
    kind(&c.faces, &mut out);
    kind(&c.edges, &mut out);
    kind(&c.vertices, &mut out);
    out
}

/// `e` followed through `steps` one by one.
fn follow(steps: &[&Changes], e: Entity) -> BTreeSet<Entity> {
    let mut now = BTreeSet::from([e]);
    for c in steps {
        let h = heirs(c);
        now = now
            .iter()
            .flat_map(|x| h.get(x).cloned().unwrap_or_else(|| BTreeSet::from([*x])))
            .collect();
    }
    now
}

/// The entities of the first body `e`, an entity of the last, came from through `steps`,
/// one by one back: a new entity stands for its origins, a kept one for itself, what it
/// absorbed and what it took in. Operands and free origins are left out.
fn back(steps: &[&Changes], e: Entity) -> BTreeSet<Entity> {
    fn kind<I: Tracked>(k: &EntityChanges<I>, id: I) -> Vec<Origin> {
        if let Some(o) = k.origins(id) {
            return o.as_slice().to_vec();
        }
        let mut own = vec![id.origin()];
        if let Some(m) = k.merged.iter().find(|m| m.survivor == id) {
            own.extend(m.absorbed.iter().map(|a| a.origin()));
            own.extend(m.taken.iter().copied());
        }
        own
    }
    let mut now = BTreeSet::from([e]);
    for c in steps.iter().rev() {
        now = now
            .iter()
            .flat_map(|&x| match x {
                Entity::Face(f) => kind(&c.faces, f),
                Entity::Edge(g) => kind(&c.edges, g),
                Entity::Vertex(v) => kind(&c.vertices, v),
                Entity::Region(_) | Entity::Shell(_) => Vec::new(),
            })
            .filter_map(|o| match o {
                Origin::Face(_) | Origin::Edge(_) | Origin::Vertex(_) => o.part_of(),
                _ => None,
            })
            .collect();
    }
    now
}

/// [`EntityChanges::kept`] of `e`, each entity named once.
fn kept(c: &Changes, e: Entity) -> BTreeSet<Entity> {
    fn kind<I: Tracked>(k: &EntityChanges<I>, id: I) -> BTreeSet<Entity> {
        let to = k.kept(id);
        let set: BTreeSet<Entity> = to.iter().map(|&x| x.into()).collect();
        assert_eq!(set.len(), to.len(), "{id:?} went to {to:?}");
        set
    }
    match e {
        Entity::Face(f) => kind(&c.faces, f),
        Entity::Edge(g) => kind(&c.edges, g),
        Entity::Vertex(v) => kind(&c.vertices, v),
        Entity::Region(_) | Entity::Shell(_) => BTreeSet::new(),
    }
}

fn live(b: &Brep) -> Vec<Entity> {
    let mut all: Vec<Entity> = b.faces().map(|f| f.id().into()).collect();
    all.extend(b.edges().map(|e| Entity::from(e.id())));
    all.extend(b.vertices().map(|v| Entity::from(v.id())));
    all
}

/// Edits `bodies[i..j]` folded by `then`.
fn fold(bodies: &[Brep], changes: &[Changes], i: usize, j: usize) -> Changes {
    let mut f = changes[i].clone();
    for k in i + 1..j {
        f = f.then(changes[k].clone(), &bodies[k + 1], |o| o);
    }
    f
}

/// Check the actual lists before `canonical` can drop a piece or a whole split.
fn check_splits(c: &Changes, result: &Brep) {
    fn kind<I: Tracked>(changes: &EntityChanges<I>, held: &BTreeSet<Entity>) {
        for split in &changes.split {
            let pieces: BTreeSet<I> = split.pieces.iter().copied().collect();
            assert!(pieces.len() >= 2, "{split:?}");
            assert_eq!(pieces.len(), split.pieces.len(), "{split:?}");
            assert!(
                pieces.iter().all(|&id| held.contains(&id.into())),
                "{split:?}"
            );
            if held.contains(&split.from.into()) {
                assert!(pieces.contains(&split.from), "{split:?}");
            }
        }
    }
    let held = live(result).into_iter().collect();
    kind(&c.faces, &held);
    kind(&c.edges, &held);
    kind(&c.vertices, &held);
}

fn check(chain: &[Vec<Op>]) {
    let (body, pools) = start();
    let mut once = body.edit();
    let mut once_pools = pools.clone();
    let mut bodies = vec![body];
    let mut changes = Vec::new();
    let mut p = pools;
    for edit in chain {
        let mut d = bodies.last().unwrap().edit();
        for &op in edit {
            apply(&mut d, &mut p, op);
            apply(&mut once, &mut once_pools, op);
        }
        let (b, c) = done(d);
        bodies.push(b);
        changes.push(c);
    }
    let n = changes.len();
    for i in 0..n {
        for j in i + 1..=n {
            let f = fold(&bodies, &changes, i, j);
            check_splits(&f, &bodies[j]);
            let steps: Vec<&Changes> = changes[i..j].iter().collect();
            for x in live(&bodies[i]) {
                // `kept` names what the walk reaches, over one edit and over a fold
                assert_eq!(kept(&f, x), follow(&steps, x), "kept {x:?} over {i}..{j}");
                assert_eq!(
                    follow(&[&f], x),
                    follow(&steps, x),
                    "follow {x:?} over {i}..{j}"
                );
            }
            for y in live(&bodies[j]) {
                assert_eq!(back(&[&f], y), back(&steps, y), "back {y:?} over {i}..{j}");
            }
            if j >= i + 3 {
                let right =
                    changes[i]
                        .clone()
                        .then(fold(&bodies, &changes, i + 1, j), &bodies[j], |o| o);
                check_splits(&right, &bodies[j]);
                assert_eq!(canonical(f), canonical(right), "associative over {i}..{j}");
            }
        }
    }
    let (result, once) = done(once);
    check_splits(&once, &result);
    assert_eq!(
        canonical(fold(&bodies, &changes, 0, n)),
        canonical(once),
        "the chain as one edit"
    );
}

/// `c` with its one ambiguity read one way. An entity merged into a new one is listed
/// removed and is an origin of it, as is one removed with a new one derived from it, so a
/// composition cannot tell them apart; when an edit then merges that new entity into a kept
/// survivor, the old entity is in the survivor's `taken` and listed removed after one
/// association, and absorbed by it after another (or in one edit, which remembers the
/// merge). Both say the same of every name (`follow` and `back` agree, checked above);
/// here such an entity reads as absorbed, and the survivor is no piece of its split.
fn canonical(mut c: Changes) -> Changes {
    fn kind<I: Tracked>(k: &mut EntityChanges<I>) {
        for m in &mut k.merged {
            let into: Vec<I> = k
                .removed
                .iter()
                .copied()
                .filter(|x| m.taken.contains(&x.origin()))
                .collect();
            m.taken.retain(|o| !into.iter().any(|x| x.origin() == *o));
            m.absorbed.extend(&into);
            m.absorbed.sort_unstable();
            k.removed.retain(|x| !into.contains(x));
            // The survivor was a piece of its split only through `taken`.
            for sp in k.split.iter_mut().filter(|sp| into.contains(&sp.from)) {
                sp.pieces.retain(|&p| p != m.survivor);
            }
            k.split.retain(|sp| sp.pieces.len() > 1);
        }
    }
    kind(&mut c.faces);
    kind(&mut c.edges);
    kind(&mut c.vertices);
    c
}

proptest! {
    // A fixed seed and no persisted failures: the same chains every run (04 §1, deterministic).
    #![proptest_config(ProptestConfig {
        cases: 1024,
        rng_seed: proptest::test_runner::RngSeed::Fixed(0x86_0204),
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    #[test]
    fn a_fold_follows_as_the_walk_does(
        chain in prop::collection::vec(
            prop::collection::vec((any::<u8>(), any::<u8>(), any::<u8>()), 1..5),
            2..6,
        )
    ) {
        check(&chain);
    }
}

/// FA1's chain in small: a cut, a merge back, an empty edit, a cut of the survivor.
#[test]
fn a_merge_an_empty_edit_and_a_cut_of_the_survivor_fold_as_walked() {
    check(&[vec![(1, 0, 0)], vec![(0, 3, 0)], vec![], vec![(1, 0, 0)]]);
}
