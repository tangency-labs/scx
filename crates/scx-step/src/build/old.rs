// Written for solidcorex. Apache-2.0.
//! The faces 0.8.0 kept of a body it did not build as this version does, for
//! [`Numbering::V0_8`]. 0.8.0 refused some bodies that are read now: an edge with a wide gap, a
//! cone written from past its apex, a `FACE` of polygons, a polygon's side no longer than the stated
//! accuracy, a face of no area beside a chain, an edge
//! over the gap of an open rim, a short edge at the joint of one, a wall of no width along a closed spline, a
//! spline ring whose ends do not quite meet both ways, closed shells of one model
//! that touch, open shells of one model that share edges. Read as surfaces, such a body was the sheet of
//! those of its faces that build alone, and they had the numbers 0, 1, 2 and so on. Which ones these are only a
//! build says. Other surfaces it read as another kind, and a small rim as a point, as far as the
//! file's stated accuracy went, and which faces that left only a build says too. So the body is built
//! a second time by the reader's rules of 0.8.0
//! ([`BodySource::as_in_0_8`](crate::BodySource)), and each face it then has is found again by its
//! place in the file. The body given out is the first one: of the second only the places are kept.
//!
//! That is asked for each body one of the later rules had a part in, and for each that is
//! surfaces: which rule refused a face, and so which others were left out with it, may have changed.
//!
//! The rules are those of the reader. What the kernel below it makes of them is today's.
//!
//! **A new rule of the reader** that changes which bodies are read, or which faces, edges or
//! vertices they have, needs three things here:
//!
//! 1. It is off where the body is built by the rules of 0.8.0
//!    ([`BodySource::is_as_in_0_8`](crate::BodySource), in the assembler `Rules::Of0_8`), also
//!    where it only takes back what an older rule did.
//! 2. Where it has a part in a body it says so (`Assembler::read_since_0_8`), unless 0.8.0 read
//!    the body with the same faces, or with more, each of which leaves its number unused, as those
//!    of a void outside its solid do.
//! 3. A file of its own in `tests/numbers_of_0_8.rs`, with the faces 0.8.0 was seen to give.
//!
//! The test `each_note_is_placed_before_or_after_0_8` asks this of each new
//! [`Note`](crate::Note). A rule without one of its own has only this list.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, Event};
use scx_brep::{Brep, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_p21::error::Limit;
use scx_p21::{Exchange, P21Error};
use scx_surface::Surface;

use super::{Result, as_asked, as_surfaces, healed, on_one_budget};
use crate::import::{BuildError, Built};
use crate::places::{Made, Numbering, OldFace, OldFaces, Unresolved};
use crate::{ImportedBody, ReadOptions, ShellPlan, solids};

/// The phase of the build by the rules of 0.8.0.
const REPLAY: &str = "old.replay";
/// The phase of the build as surfaces, by those rules, of a body they refuse.
const SHEET: &str = "old.sheet";
/// The phase of the search for the faces that build gave.
const MATCH: &str = "old.match";

/// How many items of a list are paid for and copied or walked between two looks at the stop.
const BLOCK: usize = 256;

/// How many control points are compared for one unit of the budget.
const POINTS_A_UNIT: usize = 64;

/// `made`, built of `body` under `opts`, with the faces 0.8.0 gave ([`number`]).
///
/// # Errors
///
/// [`BuildError::Cancelled`].
pub(super) fn numbered(
    ex: &Exchange,
    body: &ImportedBody,
    opts: &ReadOptions,
    mut made: Built,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    if made.read_since_0_8 || made.met_nesting_limit || made.surfaces.is_some() {
        number(ex, body, opts, &mut [&mut made], cx)?;
    }
    Ok(made)
}

/// Gives each of the bodies `made` of `body` under `opts` the faces 0.8.0 had in the one body it
/// gave for `body` ([`Built::face_of_0_8`]). A body it refused is taken as surfaces, whether `opts`
/// ask for that or not: only so had it numbers.
///
/// Work that runs out leaves the numbers unresolved, never a body unbuilt. The copy of the plan, each of
/// the up to two builds and the search in each body have a budget each, beside that of the body.
///
/// # Errors
///
/// [`BuildError::Cancelled`]: then none of them has any.
// perf: a build by the rules of 0.8.0 on a budget of its own, and where that refuses the body, one as
// surfaces on another, as 0.8.0 did. Only under `Numbering::V0_8`, and only for a body that is
// surfaces, or that a later rule had a part in.
pub(super) fn number(
    ex: &Exchange,
    body: &ImportedBody,
    opts: &ReadOptions,
    made: &mut [&mut Built],
    cx: &mut Cx<'_>,
) -> Result<()> {
    if body.source.numbering() != Numbering::V0_8
        || made.is_empty()
        || solids::is_constructed(ex, body.entity)
    {
        return Ok(());
    }
    let mark = cx.scratch.owed_mark();
    cx.trace.event(Event::Phase(REPLAY));
    let given = given(ex, body, opts, cx);
    // Nothing of that build is in the body.
    drop(cx.scratch.take_owed(mark));
    cx.stop.check().map_err(|_| BuildError::Cancelled)?;
    cx.trace.event(Event::Phase(MATCH));
    let given = given.and_then(|old| {
        let had = cx.counted(|cx| {
            let mut work = cx.budget();
            let had = Shares::of(&old, &mut work, cx.stop);
            (had, work.used().min(work.limit()))
        });
        had.map(|had| (old, had)).map_err(unknown)
    });
    let mut each = Vec::new();
    for b in made.iter() {
        let faces = match &given {
            Err(why) => Err(why.clone()),
            Ok((old, had)) => cx
                .counted(|cx| {
                    let mut work = cx.budget();
                    let found = found((&old.body, had), b, &mut work, cx.stop);
                    (found, work.used().min(work.limit()))
                })
                .map_err(unknown),
        };
        cx.stop.check().map_err(|_| BuildError::Cancelled)?;
        each.push(match faces {
            Ok(faces) => faces,
            Err(why) => OldFaces::Unknown(why),
        });
    }
    // Asked again before any is given out.
    cx.stop.check().map_err(|_| BuildError::Cancelled)?;
    for (b, faces) in made.iter_mut().zip(each) {
        b.old_faces = faces;
    }
    Ok(())
}

/// Why no number is known where the search for them ended so. A stop is asked for by the caller.
fn unknown(why: BuildError) -> Unresolved {
    match why {
        BuildError::Exhausted(e) => Unresolved::OutOfBudget(e),
        why => Unresolved::Refused(Box::new(why)),
    }
}

/// The body 0.8.0 gave for `body`. A build that ran out of budget says nothing of it, and neither does
/// one with a curve or surface nested past the reader's limit: 0.8.0 read some of those, by the order
/// they were met in.
fn given(
    ex: &Exchange,
    body: &ImportedBody,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> core::result::Result<Built, Unresolved> {
    let limit = cx.budget().limit();
    let ran_out = Unresolved::OutOfBudget(Exhausted { limit });
    let copy = cx.counted(|cx| {
        let mut work = cx.budget();
        let copy = copied(body, &mut work, cx.stop);
        (copy, work.used().min(work.limit()))
    });
    let old = copy.map_err(unknown)?;
    let first = on_one_budget(cx, |cx, work| as_asked(ex, &old, opts, cx, work, None));
    let made = match first {
        Ok(b) => b,
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(unknown(e)),
        Err(e) if ran_short(&e) => return Err(ran_out),
        Err(refused) => {
            let mut short = false;
            cx.trace.event(Event::Phase(SHEET));
            let sheet = on_one_budget(cx, |cx, work| {
                let sheet = as_surfaces(ex, &old, refused, cx, work, &mut short);
                // No face is begun on a spent grant, and that is no refusal of its own.
                short |= sheet.is_err() && work.remaining() == 0;
                sheet
            });
            // Then not every face was judged.
            if short {
                return Err(ran_out);
            }
            sheet.map_err(|why| {
                if too_deep(&why) {
                    Unresolved::TooDeep
                } else {
                    Unresolved::Refused(Box::new(why))
                }
            })?
        }
    };
    let deep = made.met_nesting_limit
        || (made.surfaces.as_ref())
            .is_some_and(|s| too_deep(&s.refused) || s.left_out.iter().any(|u| too_deep(&u.why)));
    if deep {
        return Err(Unresolved::TooDeep);
    }
    Ok(healed(made, opts, cx))
}

/// Whether `why` is work that ran out: with more there may be another answer. A limit on what a file may
/// hold is none, whatever the grant.
pub(super) fn ran_short(why: &BuildError) -> bool {
    why.kind() == ErrorKind::Exhausted && !matches!(why, BuildError::Malformed(_))
}

/// Whether `why` is a curve or surface nested past the reader's limit.
fn too_deep(why: &BuildError) -> bool {
    matches!(why, BuildError::Malformed(e)
        if matches!(e.innermost(), P21Error::Exhausted(Limit::TooDeep { .. })))
}

/// The plan of `body` with the rules of 0.8.0, a unit for each shell and each face: paid for, and the
/// stop looked at, before each block is copied.
pub(super) fn copied(body: &ImportedBody, work: &mut Budget, stop: &Stop) -> Result<ImportedBody> {
    let mut shells = Vec::new();
    for s in &body.shells {
        pay(1, work, stop)?;
        let mut faces = Vec::new();
        for block in s.faces.chunks(BLOCK) {
            pay(block.len(), work, stop)?;
            faces.extend_from_slice(block);
        }
        shells.push(ShellPlan {
            entity: s.entity,
            role: s.role,
            closed: s.closed,
            reversed: s.reversed,
            faces,
            place: s.place,
        });
    }
    Ok(ImportedBody {
        entity: body.entity,
        number: body.number,
        name: String::new(),
        kind: body.kind,
        representation: body.representation,
        context: body.context,
        shells,
        proved_to: body.proved_to,
        source: Arc::new(body.source.as_in_0_8()),
    })
}

/// Charges `n` units, after a look at the stop.
fn pay(n: usize, work: &mut Budget, stop: &Stop) -> Result<()> {
    stop.check().map_err(|_| BuildError::Cancelled)?;
    work.charge(n as u64).map_err(BuildError::Exhausted)
}

/// Which faces of a body came of which of the file's.
struct Shares {
    /// The body's faces that came of the file's face at a place, the walls added beside it apart.
    of_place: BTreeMap<(usize, bool), Vec<(FaceId, Made)>>,
    /// Of how many faces of the file each face is a share.
    of_face: BTreeMap<FaceId, usize>,
    /// The place of each face in the body's list.
    listed: BTreeMap<FaceId, usize>,
}

impl Shares {
    /// Those of `b`: a unit for each face and each share of one, paid for block by block.
    fn of(b: &Built, work: &mut Budget, stop: &Stop) -> Result<Self> {
        pay(0, work, stop)?;
        let mut shares = Self {
            of_place: BTreeMap::new(),
            of_face: BTreeMap::new(),
            listed: BTreeMap::new(),
        };
        for block in b.origins.chunks(BLOCK) {
            pay(block.len(), work, stop)?;
            for o in block {
                let of = (o.place, o.made == Made::Wall);
                shares
                    .of_place
                    .entry(of)
                    .or_default()
                    .push((o.face, o.made));
                *shares.of_face.entry(o.face).or_default() += 1;
            }
        }
        for (k, face) in b.body.faces().enumerate() {
            if k % BLOCK == 0 {
                pay((b.body.faces().len() - k).min(BLOCK), work, stop)?;
            }
            shares.listed.insert(face.id(), k);
        }
        Ok(shares)
    }

    /// Whether `face` is a share of one face of the file alone.
    fn is_of_one(&self, face: FaceId) -> bool {
        self.of_face.get(&face) == Some(&1)
    }
}

/// For each face of the body `old` 0.8.0 gave, with its shares `had`, that came of a face of the file
/// `made` has a share of: the face of `made` that is the same one. That is the one face of the file, whole
/// in both, or the one piece of it with the same surface and boundary ([`same_shape`]). Every
/// face, share and comparison is paid for first.
fn found(
    (old, had): (&Brep, &Shares),
    made: &Built,
    work: &mut Budget,
    stop: &Stop,
) -> Result<OldFaces> {
    let has = Shares::of(made, work, stop)?;
    let mut faces = BTreeMap::new();
    for (of, now) in &has.of_place {
        pay(1, work, stop)?;
        let Some(was) = had.of_place.get(of) else {
            continue;
        };
        let whole = |list: &[(FaceId, Made)], shares: &Shares| match list {
            &[(face, Made::Itself)] if shares.is_of_one(face) => Some(face),
            _ => None,
        };
        if let (Some(_), Some(face)) = (whole(was, had), whole(now, &has)) {
            for number in was.iter().filter_map(|(f, _)| had.listed.get(f)) {
                faces.insert(*number, OldFace::Face(face));
            }
            continue;
        }
        // The pairs of pieces of one shape: one that has two is none.
        let mut pairs: Vec<(FaceId, FaceId)> = Vec::new();
        let mut taken: BTreeMap<FaceId, usize> = BTreeMap::new();
        for &(a, _) in was.iter().filter(|(a, _)| had.is_of_one(*a)) {
            let (mut same, mut others) = (None, false);
            for &(b, _) in now.iter().filter(|(b, _)| has.is_of_one(*b)) {
                pay(1, work, stop)?;
                let (Some(x), Some(y)) = (old.face(a), made.body.face(b)) else {
                    continue;
                };
                if same_shape(x, y, work, stop)? {
                    *taken.entry(b).or_default() += 1;
                    others |= same.replace(b).is_some();
                }
            }
            pairs.extend(same.filter(|_| !others).map(|b| (a, b)));
        }
        let mut sure: BTreeMap<FaceId, FaceId> = BTreeMap::new();
        for (k, (a, b)) in pairs.into_iter().enumerate() {
            if k % BLOCK == 0 {
                pay(0, work, stop)?;
            }
            if taken.get(&b) == Some(&1) {
                sure.insert(a, b);
            }
        }
        for (k, (a, _)) in was.iter().enumerate() {
            if k % BLOCK == 0 {
                pay(0, work, stop)?;
            }
            if let Some(&number) = had.listed.get(a) {
                let now = sure.get(a).map(|&b| OldFace::Face(b));
                faces.insert(number, now.unwrap_or(OldFace::Unresolved(Unresolved::Cut)));
            }
        }
    }
    Ok(OldFaces::Given {
        count: old.faces().len(),
        faces,
    })
}

/// Whether two surfaces are equal, number by number: none is allowed to differ by a little, and 0 and
/// -0 are one number. What is compared is paid for first.
pub(super) fn same_surface(
    a: &Surface,
    b: &Surface,
    work: &mut Budget,
    stop: &Stop,
) -> Result<bool> {
    let points = match a {
        Surface::Nurbs(n) => n.points().points().len(),
        Surface::Procedural(p) => p.net().points().points().len(),
        _ => 0,
    };
    pay(1 + points.div_ceil(POINTS_A_UNIT), work, stop)?;
    Ok(a == b)
}

/// Whether two faces have the same surface and the same loops, edge by edge, as [`same_surface`]
/// compares. What is compared is paid for first.
fn same_shape(a: Face<'_>, b: Face<'_>, work: &mut Budget, stop: &Stop) -> Result<bool> {
    if !same_surface(a.surface(), b.surface(), work, stop)? || a.loops().len() != b.loops().len() {
        return Ok(false);
    }
    for (a, b) in a.loops().zip(b.loops()) {
        if a.uses().len() != b.uses().len() {
            return Ok(false);
        }
        for (a, b) in a.uses().zip(b.uses()) {
            let (x, y) = (a.edge().shape(), b.edge().shape());
            let points = match x {
                EdgeShape::Curve {
                    curve: Curve::Nurbs(n),
                    ..
                } => n.points().len(),
                _ => 0,
            };
            pay(1 + points.div_ceil(POINTS_A_UNIT), work, stop)?;
            if x != y || a.sense() != b.sense() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings, Trace};

    use super::*;
    use crate::build::built;
    use crate::{FaceOrigin, Note, read};

    /// A rod of radius 3 and height 7, listed as wall, floor and top. The wall and the top stand 0.09
    /// off the rims.
    const ROD: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
        FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
        #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
        #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
        #3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n\
        #4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#1,'','');\n\
        #5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4))\
        GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))REPRESENTATION_CONTEXT('',''));\n\
        #6=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#7),#5);\n#7=MANIFOLD_SOLID_BREP('',#8);\n\
        #8=CLOSED_SHELL('',(#41,#42,#43));\n#9=DIRECTION('',(0.,0.,1.));\n\
        #10=DIRECTION('',(0.,0.,-1.));\n#11=DIRECTION('',(1.,0.,0.));\n\
        #12=CARTESIAN_POINT('',(0.,0.,0.));\n#13=CARTESIAN_POINT('',(0.,0.,7.));\n\
        #14=CARTESIAN_POINT('',(0.,0.,7.09));\n#15=CARTESIAN_POINT('',(3.,0.,0.));\n\
        #16=CARTESIAN_POINT('',(3.,0.,7.));\n#17=AXIS2_PLACEMENT_3D('',#12,#9,#11);\n\
        #18=AXIS2_PLACEMENT_3D('',#13,#9,#11);\n#19=AXIS2_PLACEMENT_3D('',#14,#9,#11);\n\
        #20=AXIS2_PLACEMENT_3D('',#12,#10,#11);\n#21=VERTEX_POINT('',#15);\n#22=VERTEX_POINT('',#16);\n\
        #23=CIRCLE('',#17,3.);\n#24=CIRCLE('',#18,3.);\n#25=VECTOR('',#9,1.);\n#26=LINE('',#15,#25);\n\
        #27=EDGE_CURVE('',#21,#21,#23,.T.);\n#28=EDGE_CURVE('',#22,#22,#24,.T.);\n\
        #29=EDGE_CURVE('',#21,#22,#26,.T.);\n#30=ORIENTED_EDGE('',*,*,#27,.T.);\n\
        #31=ORIENTED_EDGE('',*,*,#29,.T.);\n#32=ORIENTED_EDGE('',*,*,#28,.F.);\n\
        #33=ORIENTED_EDGE('',*,*,#29,.F.);\n#34=ORIENTED_EDGE('',*,*,#27,.F.);\n\
        #35=ORIENTED_EDGE('',*,*,#28,.T.);\n#36=EDGE_LOOP('',(#30,#31,#32,#33));\n\
        #37=EDGE_LOOP('',(#34));\n#38=EDGE_LOOP('',(#35));\n#39=FACE_OUTER_BOUND('',#36,.T.);\n\
        #40=CYLINDRICAL_SURFACE('',#17,3.09);\n#41=ADVANCED_FACE('',(#39),#40,.T.);\n\
        #42=ADVANCED_FACE('',(#44),#45,.T.);\n#43=ADVANCED_FACE('',(#46),#47,.T.);\n\
        #44=FACE_OUTER_BOUND('',#37,.T.);\n#45=PLANE('',#20);\n#46=FACE_OUTER_BOUND('',#38,.T.);\n\
        #47=PLANE('',#19);\nENDSEC;\nEND-ISO-10303-21;\n";

    fn with<T>(
        f: impl FnOnce(&Exchange, &ImportedBody, &ReadOptions, &mut Cx<'_>, &Stop) -> T,
    ) -> T {
        let ex = scx_p21::parse(ROD).unwrap().exchange;
        let opts = ReadOptions::default().numbering_by(Numbering::V0_8);
        let body = read(&ex, &opts).unwrap().bodies.remove(0);
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        f(&ex, &body, &opts, &mut cx, &stop)
    }

    /// A stop set once the body is built ends the search for its old numbers as stopped.
    #[test]
    fn a_stop_after_the_build_is_heard() {
        with(|ex, body, opts, cx, stop| {
            let made = on_one_budget(cx, |cx, work| built(ex, body, cx, work, None)).unwrap();
            assert!(made.read_since_0_8);
            stop.set();
            let got = numbered(ex, body, opts, made, cx);
            assert!(matches!(got, Err(BuildError::Cancelled)));
        });
    }

    /// The search on every grant up to what it takes, and past it: the numbers are out of budget, all
    /// of them, or they are the right ones, and those once they are known on less. The body stands.
    #[test]
    fn a_short_grant_leaves_the_numbers_out_of_budget() {
        with(|ex, body, opts, cx, stop| {
            let made = on_one_budget(cx, |cx, work| built(ex, body, cx, work, None)).unwrap();
            let floor = made.origins.iter().find(|o| o.place == 1).unwrap().face;
            let doc = Document::default();
            let on = |limit| {
                let settings = Settings::new().with_budget(limit);
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let b = numbered(ex, body, opts, made.clone(), &mut cx).unwrap();
                (b, scratch.charged())
            };
            let took = on(u64::MAX).1;
            let (mut short, mut known) = (0, 0);
            let step = (took / 500).max(1);
            for limit in (0..60)
                .chain((60..took).step_by(step as usize))
                .chain([took])
            {
                let b = on(limit).0;
                match b.face_of_0_8(0).unwrap() {
                    OldFace::Face(face) => {
                        assert_eq!(face, floor, "{limit}");
                        // The floor was the only face of the sheet.
                        assert_eq!(b.face_of_0_8(1), Some(OldFace::None));
                        known += 1;
                    }
                    OldFace::Unresolved(Unresolved::OutOfBudget(_)) => {
                        assert_eq!(known, 0, "{limit}");
                        assert!(b.face_numbers().iter().all(|&n| n >= 1 << 30));
                        short += 1;
                    }
                    other => panic!("{limit}: {other:?}"),
                }
            }
            assert!(short > 0 && known > 0, "{short} {known}");
        });
    }

    /// Each old face is found by its place, and only where it is one whole face on both sides, or the
    /// one piece of the same shape. The search takes a unit for each face, share, place and comparison:
    /// one less ends it as spent.
    #[test]
    fn an_old_face_is_found_whole_or_by_its_shape_or_not_at_all() {
        with(|ex, body, opts, cx, stop| {
            let made = on_one_budget(cx, |cx, work| built(ex, body, cx, work, None)).unwrap();
            let old = given(ex, body, opts, cx).unwrap();
            assert_eq!(old.origins.iter().map(|o| o.place).collect::<Vec<_>>(), [1]);
            let find = |old: &Built, made: &Built, limit: u64| {
                let mut work = Budget::new(limit);
                let had = Shares::of(old, &mut Budget::unlimited(), stop)?;
                let found = found((&old.body, &had), made, &mut work, stop)?;
                let OldFaces::Given { count: 1, faces } = found else {
                    panic!("{found:?}");
                };
                let face = faces.get(&0).cloned();
                Ok::<_, BuildError>((face, work.used()))
            };
            let all = u64::MAX;
            let floor = made.origins.iter().find(|o| o.place == 1).unwrap().face;
            let known = Some(OldFace::Face(floor));
            let (face, took) = find(&old, &made, all).unwrap();
            assert_eq!(face, known);
            // Three shares, three faces and three places.
            assert_eq!(took, 9);
            assert_eq!(find(&old, &made, took).unwrap().0, known);
            let short = find(&old, &made, took - 1);
            assert!(matches!(short, Err(BuildError::Exhausted(_))));
            // Listed in another order, it is the same.
            let mut turned = made.clone();
            turned.origins.reverse();
            assert_eq!(find(&old, &turned, took).unwrap().0, known);

            let other = made.origins.iter().find(|o| o.place == 0).unwrap().face;
            let share = |place, kind, face| {
                let mut b = made.clone();
                b.origins.push(FaceOrigin {
                    place,
                    made: kind,
                    face,
                });
                find(&old, &b, all).unwrap().0
            };
            // In two pieces, or one with another face of the file.
            let cut = Some(OldFace::Unresolved(Unresolved::Cut));
            assert_eq!(share(0, Made::Itself, floor), cut);
            // In two pieces, one of them the old face to the bit; two such would be none.
            assert_eq!(share(1, Made::Piece, other), known);
            assert_eq!(
                share(1, Made::Piece, FaceId::from_raw(99)),
                known,
                "a face the body has not"
            );
            // A wall beside it takes nothing from it.
            assert_eq!(share(1, Made::Wall, other), known);
            let mut gone = made.clone();
            gone.origins.retain(|o| o.place != 1);
            assert_eq!(find(&old, &gone, all).unwrap().0, None);
            // A piece in both is found by its shape, a wall as a wall, and neither as the other.
            let as_a = |b: &Built, kind| {
                let mut b = b.clone();
                for o in b.origins.iter_mut().filter(|o| o.place == 1) {
                    o.made = kind;
                }
                b
            };
            let (piece, wall) = (Made::Piece, Made::Wall);
            for (a, b, want) in [
                (piece, piece, &known),
                (wall, wall, &known),
                (piece, Made::Itself, &known),
                (piece, wall, &None),
                (wall, piece, &None),
            ] {
                let got = find(&as_a(&old, a), &as_a(&made, b), all).unwrap().0;
                assert_eq!(got, *want, "{a:?} {b:?}");
            }
            // The floor is not the top, though both are discs of one size.
            let top = made.origins.iter().find(|o| o.place == 2).unwrap().face;
            let mut swapped = as_a(&made, piece);
            for o in &mut swapped.origins {
                if o.place == 1 {
                    o.face = top;
                }
            }
            swapped.origins.retain(|o| o.place != 2);
            assert_eq!(find(&as_a(&old, piece), &swapped, all).unwrap().0, cut);
        });
    }

    /// The copy of the plan takes a unit for each shell, one without a face too, and one for each face.
    /// The unit that is not there and the stop end it before what they would pay for is copied.
    #[test]
    fn the_copy_of_the_plan_is_paid_for_shell_by_shell() {
        with(|_, body, _, _, stop| {
            let shell = |faces: usize| {
                let mut s = body.shells[0].clone();
                s.faces = vec![s.faces[0].clone(); faces];
                s
            };
            for n in [1, 4] {
                let sizes = [0, 3, 0, 2 * BLOCK + 1, 0].map(|k| k * n);
                let plan = ImportedBody {
                    shells: sizes.map(shell).to_vec(),
                    ..body.clone()
                };
                let whole = (sizes.len() + sizes.iter().sum::<usize>()) as u64;
                let mut work = Budget::new(whole);
                let copy = copied(&plan, &mut work, stop).unwrap();
                assert_eq!(work.used(), whole);
                assert_eq!(copy.shells, plan.shells);
                assert!(copy.source.is_as_in_0_8());
                let short = copied(&plan, &mut Budget::new(whole - 1), stop);
                assert!(matches!(short, Err(BuildError::Exhausted(_))));
            }
            let mut work = Budget::unlimited();
            let set = Stop::new();
            set.set();
            assert!(matches!(
                copied(body, &mut work, &set),
                Err(BuildError::Cancelled)
            ));
            assert_eq!(work.used(), 0);
        });
    }

    /// Sets the stop at one event after the build by the rules of 0.8.0 has begun.
    struct StopAt<'a> {
        stop: &'a Stop,
        at: usize,
        seen: AtomicUsize,
        begun: AtomicBool,
    }

    impl Trace for StopAt<'_> {
        fn event(&self, event: Event) {
            if matches!(event, Event::Phase(p) if p == REPLAY) {
                self.begun.store(true, Ordering::SeqCst);
            }
            if self.begun.load(Ordering::SeqCst)
                && self.seen.fetch_add(1, Ordering::SeqCst) == self.at
            {
                self.stop.set();
            }
        }
    }

    /// A stop as the second build begins, as it goes on to the sheet, or as the search for the faces
    /// begins ends the body as stopped, with no number given out.
    #[test]
    fn a_stop_in_the_middle_of_the_second_build_is_heard() {
        with(|ex, body, opts, _, _| {
            let on = |at: usize| {
                let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
                let trace = StopAt {
                    stop: &stop,
                    at,
                    seen: AtomicUsize::new(0),
                    begun: AtomicBool::new(false),
                };
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
                let made = crate::build_body(ex, body, opts, &mut cx);
                (made, trace.seen.load(Ordering::SeqCst))
            };
            let (whole, steps) = on(usize::MAX);
            assert!(whole.is_ok());
            assert_eq!(steps, 3, "one for each phase");
            for at in 0..steps {
                let made = on(at).0;
                assert!(
                    matches!(made, Err(BuildError::Cancelled)),
                    "{at} of {steps}"
                );
            }
        });
    }

    /// What a reader's note says of the numbers of 0.8.0.
    #[derive(Debug, PartialEq)]
    enum Since {
        /// 0.8.0 gave the note too. What it is given for may be more now.
        Before,
        /// 0.8.0 read the body otherwise: it is built again by its rules.
        Again,
        /// 0.8.0 had more faces in the body, and their numbers stay unused.
        Unused,
        /// The body is the same as in 0.8.0. The note is new.
        Told,
    }

    /// No wildcard: a new note doesn't compile here before it has its place, and then the three
    /// things in the module's documentation are to be done for its rule.
    fn since(note: &Note) -> Since {
        match note {
            // A void listed again with faces of its own is `Unused`, as one in another void is.
            Note::WideGap { .. }
            | Note::RepeatedVoidLeftOut { .. }
            | Note::EndsKeptApart { .. }
            | Note::ShellsStayOpen { .. } => Since::Again,
            Note::OutsideVoidLeftOut { .. } | Note::VoidInVoidLeftOut { .. } => Since::Unused,
            Note::VoidNotInside { .. }
            | Note::VoidsNotPlaced { .. }
            | Note::VoidsNotApart { .. }
            | Note::VoidsNotHeld { .. }
            | Note::HollowOnWall { .. }
            | Note::NotSewn { .. }
            | Note::OpenEdgesMeet { .. }
            | Note::MayLieTogether { .. }
            | Note::ClosedNotSolid { .. } => Since::Told,
            Note::LocalRefinementLost { .. }
            | Note::CurveRefinementLost { .. }
            | Note::TurnedFace { .. }
            | Note::NarrowerLune { .. }
            | Note::TurnedEdge { .. }
            | Note::TrimsDisagree { .. }
            | Note::TrimsUnread { .. }
            | Note::SegmentBetweenVertices { .. }
            | Note::TurnedShell { .. }
            | Note::ClosedShellWithin { .. }
            | Note::FaceAndShellTurned { .. }
            | Note::RestUnsettled { .. }
            | Note::SideInDoubt { .. }
            | Note::LoopsJoined { .. }
            | Note::CopiesJoined { .. }
            | Note::SheetEdgeCopied { .. }
            | Note::SheetSplit { .. }
            | Note::ClosedShellOpen { .. }
            | Note::PatchContinued { .. }
            | Note::ProvedFinerThanStated { .. }
            | Note::KnotsJoined { .. }
            | Note::Recognized { .. }
            | Note::Projected { .. }
            | Note::Fitted { .. }
            | Note::OntoSeam { .. }
            | Note::UnusedControlPoints { .. }
            | Note::AssociatedUnread { .. }
            | Note::EndsJoined { .. }
            | Note::JoinedAtPole { .. }
            | Note::EdgeCollapsed { .. }
            | Note::CollapsedWithinAccuracy { .. }
            | Note::AxisIntoPlane { .. }
            | Note::TurnClosed { .. }
            | Note::PinchedOnAxis { .. }
            | Note::OperandUndecided { .. }
            | Note::DirectrixMoved { .. }
            | Note::SliverDropped { .. }
            | Note::LensDropped { .. }
            | Note::SlitDropped { .. }
            | Note::SeamMarkLeft { .. }
            | Note::HairpinDropped { .. }
            | Note::HairpinCapDropped { .. }
            | Note::CurveFromFaces { .. }
            | Note::BandsSplit { .. }
            | Note::RimTurned { .. }
            | Note::InnerLoopTurned { .. }
            | Note::WallsRebuilt { .. }
            | Note::FlatVoidLeftOut { .. }
            | Note::ExteriorVoidsKept { .. }
            | Note::ImportedAsSurfaces { .. }
            | Note::PastRatio { .. }
            | Note::Healed { .. }
            | Note::CuspsHealed { .. } => Since::Before,
        }
    }

    /// Each note has its place, and the one of a rule that came since 0.8.0 goes with a body that is
    /// built again.
    #[test]
    fn each_note_is_placed_before_or_after_0_8() {
        with(|ex, body, opts, cx, _| {
            let made = crate::build_body(ex, body, opts, cx).unwrap();
            let again = |n: &Note| since(n) == Since::Again;
            assert!(made.notes.iter().any(again), "{:?}", made.notes);
            assert!(made.read_since_0_8);
        });
    }
}
