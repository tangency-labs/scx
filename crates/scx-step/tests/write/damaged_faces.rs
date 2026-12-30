// Written for solidcorex. Apache-2.0.
//! Faces that cannot be read cost a solid themselves alone (row PF12146). The files are those
//! this crate writes, each edge's curve made a surface curve with a pcurve on both faces beside
//! it, as most programs write them; then surfaces are spoiled.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Proofs;
use scx_mass::face_area;
use scx_num::budget::Budget;
use scx_step::{BuildError, Built, Note, SolidOrSheet};

use super::*;

/// A file's text to change by entity.
struct File {
    text: String,
    next: u64,
}

impl File {
    fn add(&mut self, body: &str) -> u64 {
        self.next += 1;
        let end = self.text.rfind("ENDSEC;").unwrap();
        self.text
            .insert_str(end, &format!("#{}={body};\n", self.next));
        self.next
    }

    /// What `#id` is, up to its semicolon. No text in these files holds one.
    fn place(&self, id: u64) -> std::ops::Range<usize> {
        let key = format!("\n#{id}=");
        let from = self.text.find(&key).unwrap() + key.len();
        from..from + self.text[from..].find(';').unwrap()
    }

    fn set(&mut self, id: u64, body: &str) {
        let at = self.place(id);
        self.text.replace_range(at, body);
    }

    fn swap(&mut self, id: u64, from: u64, to: u64) {
        let at = self.place(id);
        let old = &self.text[at.clone()];
        let new = old.replace(&format!("#{from},"), &format!("#{to},"));
        assert_ne!(old, new);
        self.text.replace_range(at, &new);
    }
}

/// A solid in a file whose edges name both faces' surfaces.
struct Solid {
    file: File,
    /// Each face and its surface.
    faces: Vec<(u64, u64)>,
    /// Each edge, its curve in space, and the faces it bounds.
    edges: Vec<(u64, u64, BTreeSet<u64>)>,
    /// Each edge's two pcurves, the lower number first.
    pcurves: Vec<[u64; 2]>,
    /// The 2D representation of every pcurve.
    flat: u64,
}

fn solid(body: &Brep) -> Solid {
    let text = written(body, "part").into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let last = ex.instances().map(|(id, _)| id).max().unwrap();
    let mut faces = Vec::new();
    let mut uses: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
    for (face, e) in ex.instances() {
        let Some([_, bounds, surface, _]) = e.record("ADVANCED_FACE") else {
            continue;
        };
        faces.push((face, rid(surface)));
        for bound in bounds.as_list().unwrap() {
            let round = get(&ex, rid(&get(&ex, rid(bound)).params()[1]));
            for oriented in round.record("EDGE_LOOP").unwrap()[1].as_list().unwrap() {
                let edge = rid(&get(&ex, rid(oriented)).params()[3]);
                uses.entry(edge).or_default().push((face, rid(surface)));
            }
        }
    }
    let mut file = File { text, next: last };
    let point = file.add("CARTESIAN_POINT('',(0.,0.))");
    let way = file.add("DIRECTION('',(1.,0.))");
    let vector = file.add(&format!("VECTOR('',#{way},1.)"));
    let line = file.add(&format!("LINE('',#{point},#{vector})"));
    let context = file.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
         REPRESENTATION_CONTEXT('2D SPACE',''))",
    );
    // Not where the edges run: the curve in space alone says that.
    let flat = file.add(&format!(
        "DEFINITIONAL_REPRESENTATION('',(#{line}),#{context})"
    ));
    let (mut edges, mut pcurves) = (Vec::new(), Vec::new());
    for (edge, on) in uses {
        let curve = rid(&get(&ex, edge).params()[3]);
        let [(a, first), (b, second)] = on[..] else {
            panic!("#{edge}: {on:?}")
        };
        let [p, q] = [first, second].map(|s| file.add(&format!("PCURVE('',#{s},#{flat})")));
        let kind = if a == b {
            "SEAM_CURVE"
        } else {
            "SURFACE_CURVE"
        };
        let wrapped = file.add(&format!("{kind}('',#{curve},(#{p},#{q}),.PCURVE_S1.)"));
        file.swap(edge, curve, wrapped);
        edges.push((edge, curve, [a, b].into()));
        pcurves.push([p, q]);
    }
    Solid {
        file,
        faces,
        edges,
        pcurves,
        flat,
    }
}

fn read_in(text: &str, opts: &ReadOptions, proofs: Proofs) -> Import {
    let ex = parse(text).unwrap().exchange;
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(&ex, opts, &mut cx).unwrap()
}

/// Each face's area by its number in the file.
fn areas(b: &Built) -> BTreeMap<u64, f64> {
    let one = |id: FaceId| {
        face_area(
            b.body.face(id).unwrap(),
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    b.faces.iter().map(|&(e, id)| (e, one(id))).collect()
}

/// The items of the edges' associated geometry that the import says it could not read.
fn unread(b: &Built) -> Vec<u64> {
    let of = |n: &Note| match n {
        Note::AssociatedUnread { entity } => Some(*entity),
        _ => None,
    };
    b.notes.iter().filter_map(of).collect()
}

/// The coarsest accuracy recorded on an edge or a vertex, in millimetres.
fn coarsest(b: &Brep) -> f64 {
    let of = |r: Option<&Recorded>| r.map_or(0., |r| r.acc.length().mm());
    let edges = b.edges().map(|e| of(e.accuracy()));
    edges
        .chain(b.vertices().map(|v| of(v.accuracy())))
        .fold(0., f64::max)
}

/// [`all_but_as`], the bad faces listed by their own numbers.
#[track_caller]
fn all_but(text: &str, whole: &Built, bad: &BTreeSet<u64>, opts: &ReadOptions, proofs: Proofs) {
    all_but_as(text, whole, (bad, bad), opts, proofs);
}

/// `text` comes in as a sheet of the faces of `whole` but `lost`, which are named as `bad`: each
/// kept face with its area, and nothing less accurate than in the whole body.
#[track_caller]
fn all_but_as(
    text: &str,
    whole: &Built,
    (lost, bad): (&BTreeSet<u64>, &BTreeSet<u64>),
    opts: &ReadOptions,
    proofs: Proofs,
) {
    let r = read_in(text, opts, proofs);
    assert!(r.unbuilt.is_empty(), "{bad:?}: {:?}", r.unbuilt);
    let [b] = &r.built[..] else {
        panic!("{}", r.built.len())
    };
    let surfaces = b.surfaces.as_ref().unwrap();
    let named: Vec<u64> = surfaces.left_out.iter().map(|u| u.entity).collect();
    assert_eq!(named.len(), bad.len(), "{:?}", surfaces.left_out);
    assert_eq!(&named.into_iter().collect::<BTreeSet<_>>(), bad);
    assert_eq!(surfaces.retries, 0);
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    let mut want = areas(whole);
    want.retain(|face, _| !lost.contains(face));
    let got = areas(b);
    assert!(got.keys().eq(want.keys()), "{got:?} for {want:?}");
    assert_eq!(b.body.faces().len(), want.len());
    for (face, area) in &got {
        close(*area, want[face], 1e-9);
    }
    assert!(coarsest(&b.body) <= coarsest(&whole.body));
    let found = run(|cx| scx_check::check(&b.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{bad:?}: {found:?}"
    );
}

const BAD: &str = "QUASI_UNIFORM_SURFACE('',1,1,((#999999,#999999),(#999999,#999999)),\
                   .UNSPECIFIED.,.F.,.F.,.F.)";

fn kept() -> ReadOptions {
    ReadOptions::default().keeping_refused_as_surfaces()
}

/// The solid read whole, and what comes in for every choice of bad faces.
fn every_choice(body: &Brep, volume: f64) {
    let s = solid(body);
    let r = read_in(&s.file.text, &ReadOptions::default(), Proofs::Prove);
    assert!(r.unbuilt.is_empty(), "{:?}", r.unbuilt);
    let whole = &r.built[0];
    assert_eq!(whole.kind, SolidOrSheet::Solid);
    close(measure(&whole.body).0, volume, 1e-9);
    let n = s.faces.len();
    for choice in 1_u32..1 << n {
        let mut file = File {
            text: s.file.text.clone(),
            next: s.file.next,
        };
        let mut bad = BTreeSet::new();
        for (k, &(face, surface)) in s.faces.iter().enumerate() {
            if choice >> k & 1 == 1 {
                file.set(surface, BAD);
                bad.insert(face);
            }
        }
        // Not asked for as surfaces, the solid is refused at a face that is bad.
        let r = read_in(&file.text, &ReadOptions::default(), Proofs::Sample);
        let [refused] = &r.unbuilt[..] else {
            panic!("{:?}", r.unbuilt)
        };
        let why = refused.why.to_string();
        assert!(bad.iter().any(|f| why.contains(&format!("#{f}"))), "{why}");
        if bad.len() == n {
            let r = read_in(&file.text, &kept(), Proofs::Sample);
            assert!(r.built.is_empty());
            assert_eq!(r.unbuilt.len(), 1);
            continue;
        }
        all_but(&file.text, whole, &bad, &kept(), Proofs::Sample);
        if bad.len() == 1 {
            let closing = kept().closing_gaps();
            all_but(&file.text, whole, &bad, &kept(), Proofs::Prove);
            all_but(&file.text, whole, &bad, &closing, Proofs::Prove);
            all_but(&file.text, whole, &bad, &closing, Proofs::Sample);
        }
    }
}

#[test]
fn a_box_keeps_every_face_that_reads() {
    every_choice(&block([0.; 3], [2., 3., 5.]), 30.);
}

/// A hole's wall with its seam, and the two flat faces that have a hole in them.
#[test]
fn a_plate_with_a_hole_keeps_every_face_that_reads() {
    let plate = block_less_cylinder([40., 30., 20.], [12., 15., -1.], 5., 22.);
    every_choice(&plate, 24_000. - PI * 25. * 20.);
}

#[test]
fn a_cone_keeps_every_face_that_reads() {
    let cone = scx_make::cone(
        &at([0.; 3]),
        [mm(6.), mm(3.)],
        mm(8.),
        &mut PlainCx::new().cx(&doc()),
    );
    every_choice(&cone.unwrap().body, PI * 8. * (36. + 18. + 9.) / 3.);
}

/// A solid with a cavity that loses faces of one shell comes in as a sheet of all the others,
/// also where the other shell is whole and closed: that shell alone is not the solid of the file.
/// The outer one would have the cavity filled, and the cavity's bounds no material.
#[test]
fn a_solid_with_a_cavity_that_loses_faces_is_a_sheet() {
    let (outer, cavity) = (block([0.; 3], [8.; 3]), block([2.; 3], [4.; 3]));
    let body = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let s = solid(&body);
    let r = read_in(&s.file.text, &ReadOptions::default(), Proofs::Prove);
    let whole = &r.built[0];
    close(measure(&whole.body).0, 512. - 64., 1e-9);
    let size = areas(whole);
    // The cavity's faces are 4 by 4, the outer ones 8 by 8.
    let (inner, outer): (Vec<_>, Vec<_>) =
        s.faces.iter().copied().partition(|(f, _)| size[f] < 40.);
    assert_eq!((inner.len(), outer.len()), (6, 6));
    for lost in [&inner[..], &outer[..], &inner[..1], &outer[..1]] {
        let mut file = File {
            text: s.file.text.clone(),
            next: s.file.next,
        };
        for &(_, surface) in lost {
            file.set(surface, BAD);
        }
        let bad = lost.iter().map(|&(face, _)| face).collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            all_but(&file.text, whole, &bad, &kept(), proofs);
        }
    }
}

/// However a surface is bad, its face alone is lost.
#[test]
fn every_kind_of_bad_surface_costs_its_face_alone() {
    let s = solid(&block([0.; 3], [2., 3., 5.]));
    let r = read_in(&s.file.text, &ReadOptions::default(), Proofs::Prove);
    let (face, surface) = s.faces[0];
    for bad in [
        "PLANE('',#999999)",
        "PLANE('',$)",
        "NO_SURFACE('')",
        "SPHERICAL_SURFACE('',$,-1.)",
        "DIRECTION('',(1.,0.,0.))",
    ] {
        let mut file = File {
            text: s.file.text.clone(),
            next: s.file.next,
        };
        file.set(surface, bad);
        all_but(
            &file.text,
            &r.built[0],
            &[face].into(),
            &kept(),
            Proofs::Sample,
        );
    }
    // The surface is not in the file at all.
    let gone = s.file.text.replace(&format!("#{surface},"), "#999999,");
    assert_ne!(gone, s.file.text);
    all_but(&gone, &r.built[0], &[face].into(), &kept(), Proofs::Sample);
}

/// A shell that lists what is no face, or is not in the file, or a face whose own records do not
/// read, loses that face alone (row PF12200). It is named by the number the shell lists.
#[test]
fn a_listed_face_that_does_not_read_costs_itself_alone() {
    let plate = block_less_cylinder([40., 30., 20.], [12., 15., -1.], 5., 22.);
    for body in [block([0.; 3], [2., 3., 5.]), plate] {
        let s = solid(&body);
        let r = read_in(&s.file.text, &ReadOptions::default(), Proofs::Prove);
        let whole = &r.built[0];
        for &(face, surface) in &s.faces {
            let copy = || File {
                text: s.file.text.clone(),
                next: s.file.next,
            };
            let at = s.file.place(face);
            let own = &s.file.text[at];
            let head = &own[..own.find(",(").unwrap()];
            let mut cases = Vec::new();
            // What the shell lists in its place, by the number it has then.
            for wrapped in [
                "ORIENTED_FACE('',*,$,.T.)",
                "ORIENTED_FACE('',*,#999999,.T.)",
            ] {
                let mut file = copy();
                let to = file.add(wrapped);
                cases.push((file, to));
            }
            let mut file = copy();
            let to = file.add(&format!("ORIENTED_FACE('',*,#{face},$)"));
            cases.push((file, to));
            cases.push((copy(), 999_999));
            // Its surface, and that of a face the shell lists too.
            cases.push((copy(), surface));
            let other = s.faces.iter().find(|(f, _)| *f != face).unwrap();
            cases.push((copy(), other.1));
            for (file, to) in &mut cases {
                let shell = file.text.find("=CLOSED_SHELL(").unwrap();
                let end = shell + file.text[shell..].find(';').unwrap();
                let list = file.text[shell..end].to_owned();
                let mut new = list.replace(&format!("#{face},"), &format!("#{to},"));
                new = new.replace(&format!("#{face})"), &format!("#{to})"));
                assert_ne!(new, list);
                file.text.replace_range(shell..end, &new);
            }
            // The face itself without a surface, a sense, or a list of bounds.
            for bad in [
                own.replace(&format!("#{surface},"), "$,"),
                format!("{}$)", &own[..own.rfind(',').unwrap() + 1]),
                format!("{head},$,#{surface},.T.)"),
            ] {
                let mut file = copy();
                assert_ne!(bad, own);
                file.set(face, &bad);
                cases.push((file, face));
            }
            for (file, named) in &cases {
                let r = read_in(&file.text, &ReadOptions::default(), Proofs::Sample);
                let [refused] = &r.unbuilt[..] else {
                    panic!("{:?}", r.unbuilt)
                };
                let why = refused.why.to_string();
                assert!(why.contains(&format!("#{named}")), "{why}");
                let both = (&[face].into(), &[*named].into());
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    all_but_as(&file.text, whole, both, &kept(), proofs);
                }
                let closing = kept().closing_gaps();
                all_but_as(&file.text, whole, both, &closing, Proofs::Sample);
            }
        }
    }
}

/// A shell that also lists a hundred oriented faces of one instance that is no face, with a long
/// name: each is named by its own number, the six faces are kept, and the name is not held whole.
#[test]
fn many_wrappers_of_what_is_no_face_cost_themselves_alone() {
    let mut s = solid(&block([0.; 3], [2., 3., 5.]));
    let r = read_in(&s.file.text, &ReadOptions::default(), Proofs::Prove);
    let none = s.file.add(&format!("{}('')", "A".repeat(4_096)));
    let bad: BTreeSet<u64> = (0..100)
        .map(|_| s.file.add(&format!("ORIENTED_FACE('',*,#{none},.T.)")))
        .collect();
    let list: String = bad.iter().map(|id| format!("#{id},")).collect();
    let (head, first) = ("=CLOSED_SHELL('',(", s.file.text.find("=CLOSED_SHELL('',("));
    s.file.text.insert_str(first.unwrap() + head.len(), &list);
    all_but_as(
        &s.file.text,
        &r.built[0],
        (&BTreeSet::new(), &bad),
        &kept(),
        Proofs::Prove,
    );
    let read = read_in(&s.file.text, &kept(), Proofs::Prove);
    let surfaces = read.built[0].surfaces.as_ref().unwrap();
    for u in &surfaces.left_out {
        let BuildError::Malformed(e) = &u.why else {
            panic!("{:?}", u.why)
        };
        let why = e.innermost().to_string();
        assert!(
            why.contains(&format!("#{none}")) && why.len() < 500,
            "{why}"
        );
    }
}

/// With every face good, a pcurve that does not read, or one on a surface no face has, costs
/// nothing: the curve in space says where the edge runs. The import names each such pcurve once.
#[test]
fn a_bad_pcurve_beside_good_faces_costs_nothing() {
    for (body, volume) in [
        (block([0.; 3], [2., 3., 5.]), 30.),
        (
            block_less_cylinder([40., 30., 20.], [12., 15., -1.], 5., 22.),
            24_000. - PI * 25. * 20.,
        ),
    ] {
        let s = solid(&body);
        let no_curve = s.file.text.replace(&format!("#{});", s.flat), "#999999);");
        let mut stray = s.file.text.clone();
        for &(_, surface) in &s.faces {
            stray = stray.replace(&format!("PCURVE('',#{surface},"), "PCURVE('',#999998,");
        }
        // The first pcurve of one edge alone, which is the one its curve prefers.
        let one = s.pcurves[0][0];
        let mut single = File {
            text: s.file.text.clone(),
            next: s.file.next,
        };
        single.set(one, &format!("PCURVE('',#999998,#{})", s.flat));
        let all = s.pcurves.concat();
        // The list itself: not there, or longer than there are sides; an empty one loses nothing. The curve is named.
        let curves: Vec<u64> = s.pcurves.iter().map(|p| p[1] + 1).collect();
        let list = |of: &dyn Fn([u64; 2]) -> String| {
            let mut text = s.file.text.clone();
            for &[p, q] in &s.pcurves {
                text = text.replace(&format!("(#{p},#{q})"), &of([p, q]));
            }
            text
        };
        let (unset, empty, long) = (
            list(&|_| "$".to_owned()),
            list(&|_| "()".to_owned()),
            list(&|[p, q]| format!("(#{p},#{q},#{p})")),
        );
        for (text, named) in [
            (s.file.text.clone(), vec![]),
            (no_curve, all.clone()),
            (stray, all),
            (single.text, vec![one]),
            (unset, curves.clone()),
            (empty, vec![]),
            (long, curves),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let r = read_in(&text, &ReadOptions::default(), proofs);
                assert!(r.unbuilt.is_empty(), "{:?}", r.unbuilt);
                let b = &r.built[0];
                assert_eq!(b.kind, SolidOrSheet::Solid);
                assert_eq!(unread(b), named);
                assert_eq!(b.body.faces().len(), s.faces.len());
                close(measure(&b.body).0, volume, 1e-9);
            }
        }
    }
}

/// The curve in space is what an edge is: without it both faces beside the edge are lost, and
/// named, and the others come in. A seam's is its one face's.
#[test]
fn an_edge_without_its_curve_in_space_costs_the_faces_beside_it() {
    for body in [
        block([0.; 3], [2., 3., 5.]),
        block_less_cylinder([40., 30., 20.], [12., 15., -1.], 5., 22.),
    ] {
        let s = solid(&body);
        let r = read_in(&s.file.text, &ReadOptions::default(), Proofs::Prove);
        for (_, curve, beside) in &s.edges {
            let mut file = File {
                text: s.file.text.clone(),
                next: s.file.next,
            };
            file.set(*curve, "LINE('',#999999,#999999)");
            all_but(&file.text, &r.built[0], beside, &kept(), Proofs::Sample);
        }
    }
}
