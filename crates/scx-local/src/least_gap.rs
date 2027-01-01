// Written for solidcorex. Apache-2.0.
//! The least gap that stays between two places of one body (D190, row PF11531).
//!
//! A gap exactly the resolution wide stays, and drawn in doubles it is a rounding over or under it. The
//! rule is in one place, [`scx_planar::loops_hold`]: what is short by no more than the rounding of the body's own
//! places counts as at the resolution. How large those places are is read here, once a body, when a gap first
//! asks it.

use scx_brep::{Brep, Face, VertexId};
use scx_planar::{PlanarError, Region, Segment, loops_hold};

use crate::error::LocalError;
use crate::loops::plane_frame;
use crate::runs_on::Meter;

/// How many slots of the vertex table are read between two looks at the stop.
const BLOCK: usize = 64;

/// The largest `|x|`, `|y|` and `|z|` of `body`'s vertices. The table is walked slot by slot, the empty ones
/// of deleted vertices too, a unit each, paid for a [`BLOCK`] at a time before it is read.
///
/// # Errors
///
/// What `pay` answers.
pub(crate) fn largest_places<E>(
    body: &Brep,
    pay: &mut dyn FnMut(u64) -> Result<(), E>,
) -> Result<[f64; 3], E> {
    let mut at = [0.0_f64; 3];
    let slots = body.vertex_slots();
    for from in (0..slots).step_by(BLOCK) {
        let block = from..slots.min(from + BLOCK);
        pay(block.len() as u64)?;
        for slot in block {
            let id = u32::try_from(slot).ok().map(VertexId::from_raw);
            let Some(v) = id.and_then(|id| body.vertex(id)) else {
                continue;
            };
            for (a, c) in at.iter_mut().zip(v.point().to_array()) {
                *a = a.max(c.abs());
            }
        }
    }
    Ok(at)
}

/// Reads whether the loops of one body's plane faces bound a region, with the gaps that stay in it.
#[derive(Debug)]
pub struct LeastGap<'b> {
    body: &'b Brep,
    places: Option<[f64; 3]>,
    /// How many faces hold only by the least gap.
    kept: u64,
}

impl<'b> LeastGap<'b> {
    /// Nothing of `body` is read yet.
    #[must_use]
    pub const fn new(body: &'b Brep) -> Self {
        Self {
            body,
            places: None,
            kept: 0,
        }
    }

    /// Whether `outer` and `holes`, loops of `face` in its plane's own coordinates, bound a region
    /// ([`scx_planar::loops_hold`]). The body's vertices are read for the first two places so near of any of its
    /// faces, a unit a slot, and not again. Every step is paid for before it is taken.
    ///
    /// # Errors
    ///
    /// The meter's: the stop, or its budget's exhaustion. What is wrong with the loops is the answer.
    pub fn bounds(
        &mut self,
        face: Face<'_>,
        loops: (Vec<Segment>, Vec<Vec<Segment>>),
        meter: &mut Meter<'_>,
    ) -> Result<Result<(), PlanarError>, LocalError> {
        self.bounds_by(face, loops, |units| meter.pay(units))
    }

    /// [`Self::bounds`], paid for by `pay`.
    pub(crate) fn bounds_by<E>(
        &mut self,
        face: Face<'_>,
        (outer, holes): (Vec<Segment>, Vec<Vec<Segment>>),
        pay: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Result<(), PlanarError>, E> {
        let res = self.body.resolution();
        let Some(frame) = plane_frame(face) else {
            return Ok(Region::new(outer, holes, res).map(drop));
        };
        let loops = core::iter::once(outer).chain(holes).collect();
        let (body, known) = (self.body, &mut self.places);
        let places = |pay: &mut dyn FnMut(u64) -> Result<(), E>| match *known {
            Some(at) => Ok(at),
            None => Ok(*known.insert(largest_places(body, pay)?)),
        };
        let read = loops_hold(loops, res, frame, places, pay)?;
        self.kept += u64::from(read.as_ref().is_ok_and(|&by_rounding| by_rounding > 0));
        Ok(read.map(drop))
    }

    /// How many faces read so far hold only by the rounding of their places: something in them is exactly the
    /// resolution.
    #[must_use]
    pub(crate) const fn kept(&self) -> u64 {
        self.kept
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Document, Draft, EdgeGeom, EdgeShape, EdgeUse, EntityKind, FaceId, FaceRecord, LoopRecord,
        RegionId, ShellRecord, UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::*;
    use crate::replace::{loops_hold, loops_hold_read};

    /// A flat face `z` up, bounded by the polygons `loops`.
    fn add(d: &mut Draft, z: f64, loops: &[Vec<[f64; 2]>]) {
        add_from(d, Point3::new(0.0, 0.0, z), loops);
    }

    /// [`add`], the plane's origin at `o`.
    fn add_from(d: &mut Draft, o: Point3, loops: &[Vec<[f64; 2]>]) {
        let z = o.z;
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut records = Vec::new();
        for corners in loops {
            let at: Vec<Point3> = corners.iter().map(|c| Point3::new(c[0], c[1], z)).collect();
            let ids: Vec<_> = (at.iter())
                .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
                .collect();
            let mut uses = Vec::new();
            for i in 0..at.len() {
                let j = (i + 1) % at.len();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::through(at[i], at[j]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [ids[i], ids[j]])).unwrap();
                let flat = |p: Point3| Point2::new(p.x - o.x, p.y - o.y);
                let image = UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::through(flat(at[i]), flat(at[j])).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                uses.push(EdgeUse::new(e, Sense::Forward, image));
            }
            records.push(LoopRecord::new(uses));
        }
        let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        d.add_face(FaceRecord::new(plane, [shell, shell], records))
            .unwrap();
    }

    /// `n` squares, each with a hole whose corner stands `gap` off a side, and last a triangle that
    /// reaches out to `far`, which is the body's last vertex.
    fn sheets(n: u32, gap: f64, far: f64) -> Brep {
        let mut d = Draft::new();
        for i in 0..n {
            let square = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
            let hole = vec![[20.0 - gap, 10.0], [12.0, 5.0], [12.0, 15.0]];
            add(&mut d, f64::from(i), &[square, hole]);
        }
        add(&mut d, -1.0, &[vec![[0.0, far], [0.0, 0.0], [far, 0.0]]]);
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    /// Whether every face of `body` holds, and the work charged.
    fn held(body: &Brep, grant: u64, stop: &Stop) -> (Result<(), LocalError>, u64) {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let faces = body.faces().map(Face::id).collect();
        let read = loops_hold(body, body, &faces, &mut cx);
        (read, scratch.charged())
    }

    /// The units the reading of `n` sheets of [`sheets`] takes besides the walk over the vertices: as many for
    /// each, and three for the last face, a triangle.
    fn steps(n: u32, gap: f64) -> u64 {
        let body = sheets(1, gap, 1.0);
        let walk = if gap < 1e-4 {
            body.vertices().count() as u64
        } else {
            0
        };
        let one = held(&body, u64::MAX, &Stop::new()).1 - walk - 3;
        assert!(one > 0);
        u64::from(n) * one + 3
    }

    /// The vertices are read once for all the faces that ask, a unit each.
    #[test]
    fn the_places_are_read_once_a_body() {
        for n in [1, 4, 8, 16] {
            let body = sheets(n, 1e-5, 1.0);
            let all = body.vertices().count() as u64;
            assert_eq!(all, u64::from(n) * 7 + 3);
            let paid = all + steps(n, 1e-5);
            assert_eq!(held(&body, u64::MAX, &Stop::new()), (Ok(()), paid));
        }
        // No corner is near: no vertex is read.
        let clear = sheets(4, 1e-3, 1.0);
        let paid = steps(4, 1e-3);
        assert_eq!(held(&clear, u64::MAX, &Stop::new()), (Ok(()), paid));
    }

    /// A gap short by less than the last vertex's rounding stays, and without that vertex does not.
    #[test]
    fn the_last_vertex_counts() {
        let short = 1e-5 - 3e-8;
        let near = held(&sheets(2, short, 1.0), u64::MAX, &Stop::new()).0;
        assert_eq!(near.unwrap_err().kind(), ErrorKind::Refused);
        let far = sheets(2, short, 1e7);
        let last = far.vertices().last().unwrap().point();
        assert_eq!(last.x, 1e7);
        assert_eq!(held(&far, u64::MAX, &Stop::new()).0, Ok(()));
    }

    /// A gap of `k 2^-28` under a hole, on a plane whose origin lies 2^24 off or on the face: the gap 9.0e-8 short is
    /// refused from both, as the full check finds its edges to overlap, and one no shorter than the resolution holds.
    /// Every coordinate is exact.
    #[test]
    fn how_far_the_planes_origin_lies_excuses_no_gap() {
        for o in [0.0, f64::from(1 << 24)] {
            for (k, stays) in [(2600, false), (2660, false), (2670, false), (2685, true)] {
                let g = f64::from(k) / f64::from(1 << 28);
                let square = vec![[0.0, 0.0], [32.0, 0.0], [32.0, 32.0], [0.0, 32.0]];
                let hole = vec![[8.0, g], [8.0, 16.0], [16.0, 16.0], [16.0, g]];
                let mut d = Draft::new();
                add_from(&mut d, Point3::new(0.0, o, 0.0), &[square, hole]);
                let body = d.finish_unoriented(&Document::default()).unwrap().0;
                let read = held(&body, u64::MAX, &Stop::new()).0;
                assert_eq!(read.is_ok(), stays, "{o} {k}: {read:?}");
                let face = body.faces().next().unwrap();
                let frame = plane_frame(face).unwrap();
                let mut loops = crate::loops::plane_region_spans(face).unwrap();
                let outer = loops.remove(0);
                let region = crate::loops::face_region(frame, outer, loops, body.resolution());
                assert_eq!(region.is_ok(), stays, "{o} {k}: {region:?}");
                let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert_eq!(full.list.is_empty(), stays, "{o} {k}: {full:?}");
            }
        }
    }

    /// The faces of `body` that hold only by the least gap, as the check of its loops finds them, and the
    /// work charged.
    fn least(body: &Brep, grant: u64, stop: &Stop) -> (Result<Vec<usize>, LocalError>, u64) {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let faces = body.faces().map(Face::id).collect();
        let read = loops_hold_read(
            body,
            body,
            &faces,
            (&BTreeMap::new(), &BTreeMap::new()),
            &mut cx,
        );
        let told = read.map(|f| f.into_iter().map(FaceId::index).collect());
        (told, scratch.charged())
    }

    /// A sheet 5000 by 10 with `n` holes 1 by 2 in a row, all clear, and past it one with a hole `gap` off
    /// its side.
    fn holed(n: u32, gap: f64) -> Brep {
        let mut d = Draft::new();
        let mut loops = vec![vec![[0.0, 0.0], [5000.0, 0.0], [5000.0, 10.0], [0.0, 10.0]]];
        loops.extend((0..n).map(|i| {
            let x = 2.0 + 3.0 * f64::from(i);
            vec![[x, 2.0], [x, 4.0], [x + 1.0, 4.0], [x + 1.0, 2.0]]
        }));
        add(&mut d, 0.0, &loops);
        let square = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        let hole = vec![[20.0 - gap, 10.0], [12.0, 5.0], [12.0, 15.0]];
        add(&mut d, 1.0, &[square, hole]);
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    /// The check of the loops names the faces that hold only by the least gap. One with many holes, all
    /// clear, is not named, and the vertices are not walked for it; one that is near costs that walk besides, in
    /// proportion to them. Every hole's box is paid for against those before it. A stop or a short grant that comes with the last face is the answer.
    #[test]
    fn the_check_of_the_loops_names_the_faces_that_hold_by_the_least_gap() {
        let free = Stop::new();
        let mut region = None;
        for n in [8, 128, 1024] {
            let (clear, loops) = least(&holed(n, 1e-3), u64::MAX, &free);
            assert_eq!(clear, Ok(vec![]));
            let holes = u64::from(n);
            assert!(loops >= 4 * holes + holes * (holes - 1) / 2 / 64, "{loops}");
            let near = holed(n, 1e-5);
            let all = least(&near, u64::MAX, &free).1;
            // the walk, and what the one near face's region takes, whatever stands on the other
            let more = all - loops - (holes * 4 + 4 + 7);
            assert_eq!(*region.get_or_insert(more), more, "{n} holes");
            assert_eq!(least(&near, all, &free), (Ok(vec![1]), all));
            for grant in [0, all / 2, all - 1] {
                let short = least(&near, grant, &free).0.unwrap_err();
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{n} holes, {grant}");
            }
            // The clear face before it is read, and the stop is seen at the near one.
            let stop = Stop::new();
            stop.set();
            assert_eq!(least(&near, u64::MAX, &stop), (Err(LocalError::Stopped), 0));
        }
        // One that does not hold is refused, and no gap kept.
        let short = least(&holed(8, 0.99e-5), u64::MAX, &free).0;
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Refused);
    }

    /// The empty slots of deleted vertices are paid for too, and a grant or a stop ends the walk in them.
    #[test]
    fn the_empty_slots_are_paid_for_and_polled() {
        let dense = sheets(1, 1e-5, 1.0);
        let mut d = dense.edit();
        let empty = 1000;
        d.skip(EntityKind::Vertex, empty).unwrap();
        add(&mut d, -2.0, &[vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1e7]]]);
        let body = d.finish_unoriented(&Document::default()).unwrap().0;
        let slots = body.vertex_slots() as u64;
        assert_eq!(slots, 10 + u64::from(empty) + 3);
        let walk = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let read = largest_places(&body, &mut |n| Meter::new(&mut budget, stop).pay(n));
            (read, budget.used())
        };
        // The last vertex, past the empty slots, counts.
        assert_eq!(walk(slots, &Stop::new()), (Ok([20.0, 1e7, 2.0]), slots));
        let paid = slots + steps(1, 1e-5) + 3;
        assert_eq!(held(&body, u64::MAX, &Stop::new()), (Ok(()), paid));
        for grant in [64, 500, slots - 1] {
            let (read, _) = walk(grant, &Stop::new());
            assert_eq!(read.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(walk(slots, &stop), (Err(LocalError::Stopped), 0));
    }

    /// A grant one unit short and a stop end the reading as what they are, never as a gap.
    #[test]
    fn a_short_grant_and_a_stop_end_it() {
        let body = sheets(2, 1e-5, 1.0);
        let all = body.vertices().count() as u64 + steps(2, 1e-5);
        assert_eq!(held(&body, all, &Stop::new()), (Ok(()), all));
        let (short, _) = held(&body, all - 1, &Stop::new());
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
        let stop = Stop::new();
        stop.set();
        let (stopped, work) = held(&body, u64::MAX, &stop);
        assert_eq!(stopped, Err(LocalError::Stopped));
        assert_eq!(work, 0);
    }
}
