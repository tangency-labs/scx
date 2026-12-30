// Written for solidcorex. Apache-2.0.
// Within a run, a short chart can ask for repeated cuts while the
// opposite side of the same wire dominates the cost of each round.
// Build a bounded sequence of predicted wires from the asking faces.
// Run their neighbours independently. Consume only parts whose input
// wire, pending constraints and local work are validated again.
use super::{
    Again, Brep, Budget, Face, FaceId, FaceScratch, Lines, Mesh, Parts, Points, Stop, TessSpec,
    Wire, Work, cut_edges, drop_unresolved, face_id, flipped, halves, mesh_face,
};
use crate::parts::Prepared;
use std::collections::VecDeque;
use std::sync::{Arc, Mutex, mpsc};
type Unresolved = [[u64; 3]; 2];

struct Frame {
    wire: Arc<Wire>,
    jobs: Vec<(FaceId, Prepared)>,
}
#[derive(Default)]
pub(super) struct Sequence {
    requested: Vec<FaceId>,
    frames: VecDeque<Frame>,
    unresolved: Vec<Unresolved>,
    attempted: bool,
}
impl Sequence {
    pub(super) fn note(&mut self, p: &Points) {
        if !self.attempted && p.awaiting.len() <= 4 {
            self.requested.clone_from(&p.awaiting);
        }
    }
    pub(super) fn get(
        &mut self,
        body: &Brep,
        spec: &TessSpec,
        mesh: &Mesh,
        lines: &Lines<'_>,
        points: &Points,
        jobs: &[(Face<'_>, Work<'_>)],
        parts: &mut Parts,
        cache: &mut crate::DisplayCache,
        keep: &[bool],
        exec: &dyn scx_algo::executor::Executor,
        stop: &Stop,
    ) {
        if !points.cut_folds || !mesh.triangles.is_empty() || stop.is_set() {
            return;
        }
        if !self.attempted && !self.requested.is_empty() {
            self.attempted = true;
            self.unresolved.clone_from(&points.unresolved);
            self.build(
                body, spec, mesh, lines, points, jobs, parts, keep, exec, stop,
            );
        }
        let Some(frame) = self.frames.pop_front() else {
            return;
        };
        let same = self.unresolved == points.unresolved
            && frame.wire.0.edges == mesh.edges
            && frame.wire.0.positions.len() == mesh.positions.len()
            && frame
                .wire
                .0
                .positions
                .iter()
                .zip(&mesh.positions)
                .all(|(p, q)| p.to_array().map(f64::to_bits) == q.to_array().map(f64::to_bits))
            && frame.wire.1.len() == lines.params.len()
            && frame.wire.1.iter().zip(lines.params).all(|(a, b)| {
                a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
            });
        if !same {
            self.frames.clear();
            return;
        }
        for (f, item) in frame.jobs {
            if !parts.ready(f) && keep.get(f.index()) == Some(&true) {
                parts.adopt(item, cache);
            }
        }
    }

    fn build(
        &mut self,
        body: &Brep,
        spec: &TessSpec,
        mesh: &Mesh,
        lines: &Lines<'_>,
        points: &Points,
        jobs: &[(Face<'_>, Work<'_>)],
        parts: &Parts,
        keep: &[bool],
        exec: &dyn scx_algo::executor::Executor,
        stop: &Stop,
    ) {
        if self.requested.len() > 4
            || mesh.positions.len() > 4096
            || mesh.edges.len() > 2048
            || self.unresolved.len() > 256
        {
            return;
        }
        let pending: Vec<_> = jobs
            .iter()
            .filter(|(face, work)| {
                !parts.ready(face.id())
                    && keep.get(face.id().index()) == Some(&true)
                    && matches!(work, Work::Grid(_, None))
            })
            .collect();
        if !(2..=5).contains(&pending.len()) {
            return;
        }
        let (small, other): (Vec<_>, Vec<_>) = pending
            .into_iter()
            .partition(|(face, _)| self.requested.contains(&face.id()));
        if small.is_empty()
            || !other.iter().any(|(face, work)| {
                matches!(work,Work::Grid(grid,None) if grid.lattice_sites()>=128)
                    || face
                        .surface()
                        .exact_net()
                        .is_some_and(|n| n.points().points().len() >= 512)
            })
        {
            return;
        }
        let job =
            |wire_data: &Wire, face: Face<'_>, work: &Work<'_>| -> Option<(Prepared, Points)> {
                if stop.is_set() {
                    return None;
                }
                let mut wire = wire_data.0.clone();
                let lines = Lines {
                    line_of: lines.line_of,
                    params: &wire_data.1,
                };
                let mut costs = Budget::unlimited();
                let mut p = Points::default();
                p.walk.clone_from(&points.walk);
                p.unresolved.clone_from(&points.unresolved);
                p.fan = spec.pole_angle();
                p.cut_folds = true;
                p.tol = spec.chord().mm();
                p.vertices = body.vertices().len();
                let mut local = Parts::default();
                local
                    .face(&mut wire, &mut p, face.id(), &mut costs, |m, p, c| {
                        mesh_face(
                            m,
                            &lines,
                            face,
                            work,
                            &mut FaceScratch::default(),
                            p,
                            spec,
                            c,
                            stop,
                        )
                    })
                    .ok()?;
                // Only boundary cuts are transferable to a wire-only
                // prediction. Bound retained memory independently of the
                // number of internal refinements used by an individual job.
                let boundary = wire_data.0.positions.len();
                if p.unresolved != points.unresolved
                    || wire.positions.len() > boundary + 1024
                    || wire.triangles.len() > 2048
                    || p.splits.len() + p.stations.len() > 8
                    || p.splits
                        .iter()
                        .chain(&p.stations)
                        .any(|s| s.ends.iter().any(|&i| i as usize >= boundary))
                {
                    return None;
                }
                Some((local.on_wire(&wire, &p, true)?, p))
            };
        // A single producer executes small faces in wire order. Each
        // neighbour job owns a reference to an immutable cut wire.
        // Whoever starts first takes the sender, needs no workers and
        // always closes the queue. A serial or partial executor is valid.
        let (sender, receiver) = mpsc::channel::<(usize, usize, Arc<Wire>)>();
        let token = Mutex::new(Some(sender));
        let queue = Mutex::new(receiver);
        let frames = Mutex::new(VecDeque::new());
        let output = Mutex::new(Vec::new());
        exec.scope(8, &|_| {
            let leader = token
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .take();
            if let Some(tx) = leader {
                let mut next = (mesh.clone(), lines.params.to_vec());
                let mut rows = VecDeque::new();
                for index in 0..10 {
                    if stop.is_set() || next.0.positions.len() > 4096 {
                        break;
                    }
                    let mut frame = Frame {
                        wire: Arc::new(next),
                        jobs: Vec::new(),
                    };
                    for item in 0..other.len() {
                        if tx.send((index, item, Arc::clone(&frame.wire))).is_err() {
                            return;
                        }
                    }
                    let mut predicted = Points::default();
                    predicted.unresolved.clone_from(&self.unresolved);
                    for (face, work) in &small {
                        let Some((built, mut p)) = job(&frame.wire, *face, work) else {
                            break;
                        };
                        predicted.splits.append(&mut p.splits);
                        predicted.stations.append(&mut p.stations);
                        frame.jobs.push((face.id(), built));
                    }
                    drop_unresolved(&frame.wire.0, &mut predicted);
                    let cuts = halves(
                        &frame.wire.0,
                        &mut predicted.splits,
                        &mut predicted.stations,
                    );
                    rows.push_back(frame);
                    if cuts.is_empty() || cuts.len() > 8 {
                        break;
                    }
                    let Some(row) = rows.back() else {
                        break;
                    };
                    next = (*row.wire).clone();
                    if cut_edges(body, &mut next.0, &mut next.1, &cuts).is_err() {
                        break;
                    }
                }
                *frames
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner) = rows;
                drop(tx);
            }
            loop {
                let claim = queue
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .recv();
                let Ok((index, item, wire)) = claim else {
                    break;
                };
                let Some(&(face, work)) = other.get(item) else {
                    continue;
                };
                if let Some((built, _)) = job(&wire, *face, work) {
                    output
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .push((index, face.id(), built));
                }
            }
        });
        self.frames = frames
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        for (i, id, p) in output
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
        {
            if let Some(frame) = self.frames.get_mut(i) {
                frame.jobs.push((id, p));
            }
        }
        for f in &mut self.frames {
            f.jobs.sort_by_key(|p| p.0.index());
        }
    }
}
pub(super) type Mender<'a> = (&'a dyn scx_algo::executor::Executor, &'a Mutex<Sequence>);

// The final inter-face check can ask multiple faces to move their
// interior vertices. Each request owns its chord and opposite normal.
// Prepare their independent meshes on the common boundary. The original
// ordered replacement still performs all topology and fold checks.
pub(super) fn repairs(
    body: &Brep,
    spec: &TessSpec,
    again: &[Again],
    jobs: &[(Face<'_>, Work<'_>)],
    lines: &Lines<'_>,
    mesh: &Mesh,
    wire: usize,
    points: &Points,
    ready: &mut Parts,
    exec: &dyn scx_algo::executor::Executor,
    stop: &Stop,
    future: &mut Sequence,
) {
    if wire > 4096
        || mesh.edges.len() > 2048
        || points.unresolved.len() > 256
        || points.interior.allowance != 0
        || points.interior.prior.is_some()
        || points.interior.previous.is_some()
    {
        return;
    }
    let mut tasks: Vec<_> = again
        .chunk_by(|a, b| a.face == b.face)
        .filter_map(|group| {
            let first = group.first()?;
            let (face, work) = jobs.iter().find(|(f, _)| f.id() == first.face)?;
            if !matches!(work, Work::Grid(_, None))
                || !group
                    .iter()
                    .all(|a| a.side.iter().all(|&x| (x as usize) < wire))
            {
                return None;
            }
            Some((group, *face, work))
        })
        .take(9)
        .collect();
    if !(2..=8).contains(&tasks.len()) {
        return;
    }
    // Small adjacent patches often ask for a boundary cut during
    // repair. Finish these first and use their actual cuts to prepare
    // the large neighbours for both possible outcomes. The next
    // round consumes a part only on an identical wire.
    let count = tasks.len();
    let mut light = Vec::new();
    let mut heavy = Vec::new();
    if mesh.face_of.len() <= 32768 && body.face_slots() <= 256 {
        let mut size = [0usize; 256];
        for &idx in &mesh.face_of {
            let Some(n) = size.get_mut(face_id(idx).index()) else {
                return;
            };
            *n += 1;
        }
        for (i, (_, face, _)) in tasks.iter().enumerate() {
            let Some(slot) = size.get_mut(face.id().index()) else {
                return;
            };
            if *slot < 128 {
                light.push(i);
            } else {
                heavy.push(i);
            }
            *slot = 0;
        }
        // A cut after the inter-face check starts a full round. Fill unused
        // worker slots with the other largest faces on that same wire.
        if !heavy.is_empty() && !light.is_empty() && heavy.len() < 4 {
            let mut candidates: Vec<_> = jobs
                .iter()
                .filter(|(face, work)| {
                    size.get(face.id().index()).is_some_and(|&n| n >= 128)
                        && !matches!(work, Work::Grid(_, Some(_)))
                })
                .collect();
            candidates
                .sort_by_key(|(face, _)| std::cmp::Reverse(size.get(face.id().index()).copied()));
            for (face, work) in candidates.into_iter().take(8 - 2 * heavy.len()) {
                tasks.push((&[], *face, work));
            }
        }
    }
    let slots: Vec<_> = (0..count + tasks.len())
        .map(|_| std::sync::OnceLock::new())
        .collect();
    let requests: Vec<_> = (0..count).map(|_| std::sync::OnceLock::new()).collect();
    let work_on = |i: usize, next: Option<&Wire>| {
        if stop.is_set() {
            return;
        }
        let Some(&(group, face, work)) = tasks.get(if i < count { i } else { i - count }) else {
            return;
        };
        let mut m = Mesh::default();
        let later;
        let (lines, wire, group) = if let Some((new, params)) = next {
            m = new.clone();
            later = Lines {
                line_of: lines.line_of,
                params,
            };
            (&later, m.positions.len(), &[] as &[Again])
        } else {
            m.edges.clone_from(&mesh.edges);
            let Some(prefix) = mesh.positions.get(..wire) else {
                return;
            };
            m.positions.extend_from_slice(prefix);
            (lines, wire, group)
        };
        let mut p = Points::default();
        p.walk.clone_from(&points.walk);
        p.unresolved.clone_from(&points.unresolved);
        p.fan = points.fan;
        p.cut_folds = true;
        p.vertices = body.vertices().len();
        p.tol = spec.chord().mm();
        let flip = flipped(face);
        for &Again {
            side,
            place,
            across,
            ..
        } in group
        {
            match across {
                None => p.apart.push(place),
                Some(n) => p.across.push((side, if flip { -n } else { n })),
            }
        }
        let mut local = Parts::default();
        let mut costs = Budget::unlimited();
        if local
            .face(&mut m, &mut p, face.id(), &mut costs, |m, p, c| {
                mesh_face(
                    m,
                    lines,
                    face,
                    work,
                    &mut FaceScratch::default(),
                    p,
                    spec,
                    c,
                    stop,
                )
            })
            .is_err()
            || p.folded
            || m.positions.len() > wire + 1024
            || m.triangles.len() > 2048
            || p.unresolved != points.unresolved
            || p.splits
                .iter()
                .chain(&p.stations)
                .any(|s| s.ends.iter().any(|&i| i as usize >= wire))
        {
            return;
        }
        if let Some(item) = local.on_wire(&m, &p, true) {
            if let Some(slot) = slots.get(i) {
                slot.set(item).ok();
            }
            if i < count
                && let Some(slot) = requests.get(i)
            {
                slot.set((p.splits, p.stations)).ok();
            }
        }
    };
    if heavy.is_empty() || light.is_empty() {
        exec.scope(count, &|i| work_on(i, None));
    } else {
        exec.scope(light.len(), &|i| {
            if let Some(&j) = light.get(i) {
                work_on(j, None);
            }
        });
    }
    let predict = || {
        if heavy.is_empty() || light.is_empty() || stop.is_set() {
            return None;
        }
        let mut next = Mesh::default();
        next.edges.clone_from(&mesh.edges);
        next.positions
            .extend_from_slice(mesh.positions.get(..wire)?);
        let mut params = lines.params.to_vec();
        let mut probe = Points::default();
        probe.unresolved.clone_from(&points.unresolved);
        for &i in light.iter().rev() {
            let (splits, stations) = requests.get(i)?.get()?;
            probe.splits.extend_from_slice(splits);
            probe.stations.extend_from_slice(stations);
        }
        drop_unresolved(&next, &mut probe);
        let cuts = halves(&next, &mut probe.splits, &mut probe.stations);
        if cuts.is_empty() || cuts.len() > 8 {
            return None;
        }
        let put = cut_edges(body, &mut next, &mut params, &cuts).ok()?;
        (put.any && next.positions.len() <= 4096).then_some((next, params))
    };
    let next = predict();
    if !heavy.is_empty() && !light.is_empty() {
        let jobs = if next.is_some() {
            2 * heavy.len() + tasks.len() - count
        } else {
            heavy.len()
        };
        exec.scope(jobs, &|i| {
            if i < heavy.len() {
                if let Some(&j) = heavy.get(i) {
                    work_on(j, None);
                }
            } else if i < 2 * heavy.len() {
                if let Some(&j) = heavy.get(i - heavy.len()) {
                    work_on(count + j, next.as_ref());
                }
            } else {
                work_on(2 * count + i - 2 * heavy.len(), next.as_ref());
            }
        });
    }
    let mut scratch = crate::DisplayCache::default();
    let mut predicted = Vec::new();
    for (i, slot) in slots.into_iter().enumerate() {
        let Some(item) = slot.into_inner() else {
            continue;
        };
        if i < count {
            ready.adopt(item, &mut scratch);
        } else if let Some(t) = tasks.get(i - count) {
            predicted.push((t.1.id(), item));
        }
    }
    if let Some(wire) = next
        && !predicted.is_empty()
    {
        future.attempted = true;
        future.unresolved.clone_from(&points.unresolved);
        future.frames.clear();
        future.frames.push_back(Frame {
            wire: Arc::new(wire),
            jobs: predicted,
        });
    }
}
