// Written for solidcorex. Apache-2.0.
//! An extrusion or revolution in a CSG shape representation (issue 705).
//! AP242 takes a swept face here, even when the input swept an area.

mod digits;

use std::sync::Arc;

use scx_num::budget::Budget;

use super::{Body, Cx, Exchange, Header, Instance, LengthUnit, Param, Solid, WriteError, Writer};
use super::{nets, p42, r, s, topology};
use crate::{Resolved, SourceSolid, solids};
use digits::Digits;

/// A sweep and the file that supplies its profile. Keep one shared exchange
/// for all the bodies read from the same file.
#[derive(Clone, Debug, PartialEq)]
pub struct Sweep {
    /// The original construction from [`crate::Built::source_solid`].
    pub source: SourceSolid,
    /// Where its profile and trims are defined. As it was read: where sections were added or
    /// changed since and nothing was looked up yet, the sweep is not tried
    /// ([`SweepCause::Unverified`]), as that would first go through the whole file.
    pub exchange: Arc<Exchange>,
    /// The representation's units and uncertainty ([`crate::ImportedBody::context`]).
    pub context: Resolved,
}

/// Why the writer did not replace a body's faces with a sweep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepCause {
    /// There is no such part or body.
    NotABody,
    /// The source is not an extrusion or revolution of a planar area or face.
    NotSweep,
    /// A primitive was requested for the same body in the options as well.
    PrimitiveRequested,
    /// Other records can refer to the body's boundary.
    BoundaryNeeded,
    /// The profile or the proposed records could not be verified.
    Unverified,
    /// Rebuilding the records gave a different body, for example after an edit: one with a point that fixes
    /// a curve or a surface farther off than the last digits of the written numbers can move it, or
    /// farther than the resolution ([`WriteOptions::with_sweep`](super::WriteOptions::with_sweep)).
    Mismatch,
}

/// The record of the sweep `source` of the file `from`, which `context` is of, on what is left of
/// `work`: the profile as a face, in mm and radians, and the solid named `name`.
pub(super) fn record(
    w: &mut Writer,
    name: &str,
    source: SourceSolid,
    (from, context): (&Exchange, &Resolved),
    uncertainty: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<u64, SweepCause> {
    use SweepCause::Unverified;

    let (kind, along, size) = match source.solid {
        Solid::Extruded {
            direction, depth, ..
        } => {
            let depth = w.length(depth);
            ("EXTRUDED_FACE_SOLID", p42::direction(w, direction), depth)
        }
        // Not the angle the source has written: a whole turn from a rounded degree is a hair
        // off, and a reader could take that for a slit.
        Solid::Revolved { axis, angle, .. } => ("REVOLVED_FACE_SOLID", p42::axis1(w, &axis), angle),
        _ => return Err(SweepCause::NotSweep),
    };
    let along = along.map_err(|_| Unverified)?;
    let sheet = solids::sweep_profile(from, source, context, cx, work).ok_or(Unverified)?;
    let stopped = || cx.stop.is_set();
    let face = topology::profile(w, &sheet, uncertainty, work, cx.stop, &stopped);
    let face = face.ok_or(Unverified)?;
    let item = Instance::simple(kind, vec![s(name), r(face), r(along), Param::Real(size)]);
    w.add_distinct(item).map_err(|_| Unverified)
}

/// Try the entire construction in a fresh section. Only records made here
/// are candidates for the output, never entity numbers or text from the input.
fn trial(
    name: &str,
    sweep: &Sweep,
    uncertainty: f64,
    cx: &mut Cx<'_>,
) -> Result<(Exchange, u64, (super::Brep, solids::Swung)), SweepCause> {
    let mut w = Writer::new();
    let mut work = cx.budget();
    let from = (&*sweep.exchange, &sweep.context);
    let id = record(&mut w, name, sweep.source, from, uncertainty, cx, &mut work)?;
    let ex = Exchange::new(Header::default(), w.finish(None));
    let made = solids::rebuild_sweep(&ex, id, uncertainty, cx, &mut work);
    Ok((ex, id, made.ok_or(SweepCause::Unverified)?))
}

/// The `checked` records with their root, which are in millimetres, as they go into `w`: themselves,
/// or where its lengths are in another unit what `again` makes in that one. Each is then the record
/// that was checked, with its lengths divided by the unit. `None` where `again` makes none.
pub(super) fn in_unit_of(
    w: &Writer,
    checked: (Exchange, u64),
    cx: &mut Cx<'_>,
    again: impl FnOnce(&mut Writer, &mut Cx<'_>, &mut Budget) -> Option<u64>,
) -> Result<Option<(Exchange, u64)>, WriteError> {
    if w.length_unit() == LengthUnit::Millimetre {
        return Ok(Some(checked));
    }
    let (mut own, mut work) = (Writer::in_unit(w.length_unit()), cx.budget());
    let id = again(&mut own, cx, &mut work);
    super::scan::go_on(&|| cx.stop.is_set())?;
    Ok(id.map(|id| (Exchange::new(Header::default(), own.finish(None)), id)))
}

/// Commit exactly the records of `ex`, shifting only their local references: the number of
/// its `#id` in the output.
pub(super) fn commit(
    w: &mut Writer,
    ex: &Exchange,
    id: u64,
    cx: &Cx<'_>,
) -> Result<u64, WriteError> {
    let offset = w.len() as u64;
    for (_, e) in ex.instances() {
        super::scan::go_on(&|| cx.stop.is_set())?;
        w.add_distinct(nets::shifted(e, offset)?)?;
    }
    Ok(offset + id)
}

/// The sweep in place of the faces of `body`, where it is that body, to the bit or but for the last
/// digits of the numbers written ([`digits`]).
/// In particular no trial changes the numbering of a fallback file.
pub(super) fn checked(
    w: &mut Writer,
    body: &Body<'_>,
    sweep: &Sweep,
    uncertainty: f64,
    needs_boundary: bool,
    cx: &mut Cx<'_>,
) -> Result<Result<u64, SweepCause>, WriteError> {
    if needs_boundary {
        return Ok(Err(SweepCause::BoundaryNeeded));
    }
    let stopped = || cx.stop.is_set();
    super::scan::go_on(&stopped)?;
    let zone = cx.doc.resolution().zone().mm();
    let candidate = trial(body.name, sweep, uncertainty, cx);
    if cx.stop.is_set() {
        return Err(WriteError::Cancelled);
    }
    let (ex, id, (made, by)) = match candidate {
        Ok(done) => done,
        Err(cause) => return Ok(Err(cause)),
    };
    // The work is that of the sweep, however dense the caller's body is.
    let same = || made.same_content(body.body) || Digits::new(by, zone).same(&made, body.body);
    if !same() {
        return Ok(Err(SweepCause::Mismatch));
    }
    let from = (&*sweep.exchange, &sweep.context);
    let again = |own: &mut Writer, cx: &mut Cx<'_>, work: &mut _| {
        record(own, body.name, sweep.source, from, uncertainty, cx, work).ok()
    };
    match in_unit_of(w, (ex, id), cx, again)? {
        Some((ex, id)) => commit(w, &ex, id, cx).map(Ok),
        None => Ok(Err(SweepCause::Unverified)),
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::TAU;
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Brep, Document};
    use scx_curve::Curve;
    use scx_num::budget::Stop;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_p21::part42::read::Reader;
    use scx_p21::units::Units;

    use super::*;
    use crate::write::{Omitted, WriteOptions, geometry, write_bodies};

    /// An extrusion of the face with the one bound `#20`, and `more`.
    fn file(more: &str) -> Exchange {
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');
FILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#5=PLANE('',#4);
#6=FACE_SURFACE('',(#7),#5,.T.);\n#7=FACE_BOUND('',#20,.T.);
#8=EXTRUDED_FACE_SOLID('',#6,#2,5.);\n{more}\nENDSEC;\nEND-ISO-10303-21;\n"
        );
        scx_p21::parse(&text).unwrap().exchange
    }

    /// The profile of `#8` on `limit` units, and those used.
    fn profile_of(ex: &Exchange, limit: u64) -> (Option<Brep>, u64) {
        let context = crate::units::resolve(ex, None, Some(Units::default())).unwrap();
        let solid = Reader::new(ex, context.units).solid(8).unwrap();
        let source = SourceSolid { entity: 8, solid };
        let (doc, mut work) = (Document::default(), Budget::new(limit));
        let made = solids::sweep_profile(
            ex,
            source,
            &context,
            &mut PlainCx::new().cx(&doc),
            &mut work,
        );
        (made, work.used())
    }

    /// A regular polygon of `n` corners: a `POLY_LOOP`, which is one curve.
    fn polygon(n: u32) -> Exchange {
        let list: Vec<String> = (0..n).map(|i| format!("#{}", 100 + i)).collect();
        file(&format!(
            "#20=POLY_LOOP('',({}));\n{}",
            list.join(","),
            corners(n)
        ))
    }

    /// The same of `n` edges on polylines of their own.
    fn lines(n: u32) -> Exchange {
        let uses: Vec<String> = (0..n).map(|i| format!("#{}", 1_000 + i)).collect();
        let edge = |i: u32| {
            let (use_of, vertex, edge, line) = (1_000 + i, 2_000 + i, 3_000 + i, 4_000 + i);
            let (from, next) = (100 + i, (i + 1) % n);
            let (to, end) = (100 + next, 2_000 + next);
            format!(
                "#{use_of}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n#{vertex}=VERTEX_POINT('',#{from});
#{edge}=EDGE_CURVE('',#{vertex},#{end},#{line},.T.);\n#{line}=POLYLINE('',(#{from},#{to}));\n"
            )
        };
        let edges: String = (0..n).map(edge).collect();
        file(&format!(
            "#20=EDGE_LOOP('',({}));\n{edges}{}",
            uses.join(","),
            corners(n)
        ))
    }

    fn corners(n: u32) -> String {
        let corner = |i: u32| {
            let (y, x) = scx_num::fmath::sin_cos(TAU * f64::from(i) / f64::from(n));
            format!(
                "#{}=CARTESIAN_POINT('',({:?},{:?},0.));\n",
                100 + i,
                50. * x,
                50. * y
            )
        };
        (0..n).map(corner).collect()
    }

    /// A long list or curve is paid for before it is read, also where its last entry is missing.
    #[test]
    fn a_long_source_is_paid_for_before_it_is_read() {
        const N: usize = 100_000;
        let list = vec!["#1"; N].join(",");
        let edge = "#20=EDGE_LOOP('',(#21));\n#21=ORIENTED_EDGE('',*,*,#22,.T.);
#22=EDGE_CURVE('',#23,#23,#24,.T.);\n#23=VERTEX_POINT('',#1);\n";
        for (what, more) in [
            ("loop", format!("#20=POLY_LOOP('',({list},#99));")),
            ("polyline", format!("{edge}#24=POLYLINE('',({list},#99));")),
            (
                "spline",
                format!(
                    "{edge}#24=B_SPLINE_CURVE_WITH_KNOTS('',1,({list},#99),.UNSPECIFIED.,.F.,.F.,\
                     (2,2),(0.,1.),.UNSPECIFIED.);"
                ),
            ),
        ] {
            let ex = file(&more);
            let whole = (N / solids::ENTRIES) as u64;
            for limit in [0, 1, 5, whole / 2, whole - 1] {
                let (made, used) = profile_of(&ex, limit);
                assert!(made.is_none() && used > limit, "{what} on {limit}: {used}");
            }
            let (made, used) = profile_of(&ex, u64::MAX);
            assert!(made.is_none() && used >= whole, "{what}: {used}");

            // What is looked at is no more than what was granted.
            let (mut granted, mut asked) = (0, 0);
            let mut each = |entries: usize| {
                asked += 1;
                if granted + entries > 3_000 {
                    let limit = 3_000;
                    let id = 8;
                    return Err(scx_p21::error::Limit::TooManyInstances { id, limit }.into());
                }
                granted += entries;
                Ok(())
            };
            assert!(solids::ahead(&ex, 6, &mut each).is_err());
            assert!(
                granted <= 3_000 && asked < 60,
                "{what}: {granted} in {asked}"
            );
        }
    }

    /// The whole price of a profile is asked for: any less makes none.
    #[test]
    fn a_profile_is_made_on_its_price_and_no_less() {
        let ex = polygon(500);
        let (made, price) = profile_of(&ex, u64::MAX);
        assert!(made.is_some());
        assert!(profile_of(&ex, price).0.is_some());
        for limit in [0, 1, price / 4, price / 2, price - 1] {
            let (made, used) = profile_of(&ex, limit);
            assert!(made.is_none() && used > limit, "{limit} of {price}: {used}");
        }
    }

    /// The face is written use by use, and a long curve point by point: it ends part way where the
    /// grant or the caller ends it.
    #[test]
    fn a_face_that_is_tried_ends_part_way() {
        for (what, ex, uses) in [("lines", lines(500), 500), ("one curve", polygon(500), 1)] {
            let sheet = profile_of(&ex, u64::MAX).0.unwrap();
            // On `limit` units, stopped at the `at`th time it is asked: whether there is a face,
            // the records written, how often it was asked and what was used.
            let tried = |limit: u64, at: u64| {
                let (mut w, mut work, asked) =
                    (Writer::new(), Budget::new(limit), AtomicU64::new(0));
                let stopped = || asked.fetch_add(1, Relaxed) + 1 >= at;
                let stop = Stop::new();
                let face = topology::profile(&mut w, &sheet, 1e-5, &mut work, &stop, &stopped);
                (face.is_some(), w.len(), asked.into_inner(), work.used())
            };
            let (done, all, asked, price) = tried(u64::MAX, u64::MAX);
            assert!(done, "{what}");
            assert!(asked > 500 && price >= asked, "{what}: {asked}, {price}");
            assert!(tried(price, u64::MAX).0, "{what}");
            // The plane alone, until the uses are collected.
            let plane = tried(0, u64::MAX).1;
            assert!(plane < 10, "{what}: {plane}");
            for k in [1, uses] {
                assert_eq!(tried(u64::MAX, k), (false, plane, k, k - 1), "{what}");
                assert_eq!(tried(k - 1, u64::MAX), (false, plane, k, k), "{what}");
            }
            let mut last = plane;
            for k in [asked / 2 + uses / 2, asked - 1, asked] {
                let (done, written, asked, _) = tried(u64::MAX, k);
                assert!(!done && asked == k, "{what} at {k}: {asked}");
                assert!(
                    last < written && written < all,
                    "{what} at {k}: {written} of {all}"
                );
                last = written;
            }
            for limit in [price / 2, price - 1] {
                let (done, written, _, used) = tried(limit, u64::MAX);
                assert!(
                    !done && used > limit && written < all,
                    "{what} on {limit}: {used}"
                );
            }
            if uses == 1 {
                // The one use takes two units. Then its curve is prepared: the knots, the points
                // and their measures are each paid for whole before the first is read. On two
                // units the knots are refused, and nothing comes after them.
                let poles = asked - 5;
                let block = |entries: u64| entries.div_ceil(solids::ENTRIES as u64);
                let (knots, points) = (block(poles + 2), block(poles));
                assert!(knots > 1 && price == 2 + knots + 2 * points + poles);
                assert_eq!(tried(2, u64::MAX), (false, plane + 2, 3, 2 + knots));
                // Stopped there, and at each ask up to the first point: a vertex and its own
                // point are written, no more.
                for (k, used) in [(3, 2), (4, 2 + knots), (5, 2 + knots + points)] {
                    assert_eq!(tried(u64::MAX, k), (false, plane + 2, k, used));
                }
                assert_eq!(tried(u64::MAX, 6), (false, plane + 2, 6, price - poles));
            }
        }
    }

    /// A spline is prepared in blocks, each asked for before it is gone through, and comes out as
    /// one that nobody pays for.
    #[test]
    fn a_spline_is_paid_for_as_it_is_prepared() {
        const N: usize = 5_000;
        let points: Vec<[f64; 3]> = (0..N).map(|i| [i as f64, (i % 7) as f64, 0.0]).collect();
        let inner = (1..N - 3).map(|i| i as f64);
        let mut knots = vec![0.0; 4];
        knots.extend(inner);
        knots.extend([(N - 3) as f64; 4]);
        let knots = KnotVector::new(3, knots).unwrap();
        let ones = vec![1.0; N].into_iter().enumerate();
        let uneven = ones.map(|(i, w)| w + (i % 3) as f64).collect();
        for weights in [None, Some(uneven)] {
            let n = NurbsCurve::new(knots.clone(), points.clone(), weights).unwrap();
            // With the first `most` asks granted: what is made, and the entries of each ask.
            let prepared = |most: usize| {
                let mut asked = Vec::new();
                let mut pay = |entries| {
                    asked.push(entries);
                    asked.len() <= most
                };
                let made = geometry::spline(&n, &mut pay);
                (made, asked)
            };
            let (made, all) = prepared(usize::MAX);
            let made = made.unwrap().unwrap();
            let same = geometry::curve(&Curve::Nurbs(n.clone().into())).unwrap();
            assert_eq!(scx_p21::part42::geom::Curve::BSpline(made.into()), same);
            // The knots, the points and their two measures; the weights and the whole once more.
            let rational = n.weights().is_some();
            let least = N * if rational { 10 } else { 3 };
            assert!(all.iter().sum::<usize>() >= least, "{all:?}");
            let blocks = &all[usize::from(rational)..];
            assert!(blocks.iter().all(|&entries| entries <= 1_024), "{all:?}");
            for most in 0..all.len() {
                let (made, asked) = prepared(most);
                assert!(made.is_none() && asked == all[..=most], "{most}");
            }
        }
    }

    /// A file whose next look-up would index all of it is not tried: nothing is looked up.
    #[test]
    fn a_file_without_its_index_is_not_gone_through() {
        let mut ex = polygon(8);
        let price = profile_of(&ex, u64::MAX).1;
        let context = crate::units::resolve(&ex, None, Some(Units::default())).unwrap();
        let solid = Reader::new(&ex, context.units).solid(8).unwrap();
        let more = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');
FILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;\nDATA;\n#9000=DIRECTION('',(0.,0.,1.));\nENDSEC;\nEND-ISO-10303-21;\n";
        let other = scx_p21::parse(more).unwrap().exchange;
        ex.sections.push(other.sections[0].clone());
        assert!(!ex.sections.is_indexed());
        let doc = Document::default();
        let tried = |entity: u64| {
            let (source, mut work) = (SourceSolid { entity, solid }, Budget::unlimited());
            let mut own = PlainCx::new();
            let made = solids::sweep_profile(&ex, source, &context, &mut own.cx(&doc), &mut work);
            (made.is_some(), work.used())
        };
        // Neither the sweep nor one that is not there.
        assert_eq!([tried(8), tried(77)], [(false, 0); 2]);
        assert!(!ex.sections.is_indexed());
        // Once something was looked up it is as in one section.
        assert!(ex.get(9_000).is_some() && ex.sections.is_indexed());
        assert_eq!(tried(8), (true, price));
    }

    /// One loop of `n` long lines side by side whose boxes all meet where they run `askew`.
    fn long_ones(n: u32, askew: bool) -> Exchange {
        let l = f64::from(4 * n);
        let mut at = Vec::new();
        for i in 0..n {
            let k = f64::from(i);
            let mut ends = [(k, 2. * k), (l + k, l + 2. * k)];
            if i % 2 == 1 {
                ends.reverse();
            }
            at.extend(ends);
        }
        let k = f64::from(n - 1);
        at.extend([(k - l, 2. * k - l), (-l, -l)]);
        let (mut points, mut list) = (Vec::new(), Vec::new());
        for (i, (x, y)) in at.into_iter().enumerate() {
            let y = if askew { y } else { y - x };
            points.push(format!(
                "#{}=CARTESIAN_POINT('',({x:?},{y:?},0.));\n",
                100 + i
            ));
            list.push(format!("#{}", 100 + i));
        }
        file(&format!(
            "#20=POLY_LOOP('',({}));\n{}",
            list.join(","),
            points.concat()
        ))
    }

    /// One simple loop can have as many pairs of boxes that meet as the square of its lines. Each
    /// is paid for as it is found, so a grant that ends among them ends the trial there: the
    /// ordinary file, to the byte, and why.
    #[test]
    fn the_pairs_of_one_loop_are_paid_for_as_they_are_found() {
        let doc = Document::default();
        let small = polygon(8);
        let mut own = PlainCx::new();
        let mut work = Budget::unlimited();
        let body = solids::rebuild_sweep(&small, 8, 1e-5, &mut own.cx(&doc), &mut work)
            .unwrap()
            .0;
        let mut before = 0;
        for n in [128, 256] {
            let pairs = u64::from(n * (n - 1) / 2);
            let (level, ex) = (long_ones(n, false), long_ones(n, true));
            let ((made, least), (askew, price)) =
                (profile_of(&level, u64::MAX), profile_of(&ex, u64::MAX));
            assert!(made.is_some() && askew.is_some());
            // The loop is checked alone and as the region's: each time a pair is found and checked.
            let more = price - least;
            assert!(
                (4 * pairs..12 * pairs).contains(&more),
                "{n}: {least}, {more}"
            );
            assert!(before == 0 || more > 3 * before, "{n}: {before}, {more}");
            before = more;
            if n == 128 {
                continue;
            }

            // Enough for all that comes before the pairs, not for finding each of them once.
            let limit = 3 * pairs / 4;
            assert!(least < limit, "{least}, {limit}");
            let (made, used) = profile_of(&ex, limit);
            assert_eq!((made.is_some(), used), (false, limit + 1), "{n}");

            let context = crate::units::resolve(&ex, None, Some(Units::default())).unwrap();
            let solid = Reader::new(&ex, context.units).solid(8).unwrap();
            let sweep = Sweep {
                source: SourceSolid { entity: 8, solid },
                exchange: Arc::new(ex),
                context,
            };
            let out = |opts: &WriteOptions| {
                let (stop, mut scratch) = (Stop::new(), Scratch::default());
                let settings = Settings::new().with_budget(limit);
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                write_bodies("part", &[Body::new("body", &body)], opts, &mut cx).unwrap()
            };
            let plain = WriteOptions::default().without_validation();
            let got = out(&plain.clone().with_sweep(0, 0, sweep));
            let cause = SweepCause::Unverified;
            assert_eq!(got.omitted, [(0, Omitted::Sweep { body: 0, cause })]);
            assert_eq!(got.into_parts().0.text, out(&plain).into_parts().0.text);
        }
    }
}
