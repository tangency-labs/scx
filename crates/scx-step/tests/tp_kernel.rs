// Written for solidcorex. Apache-2.0.
//! The STEP import on cases the pin's kernel-level import tests pose, judged against closed
//! forms and the standard (research 81 §38, TP-kernel-a): a whole torus however its seams are
//! listed, and with its seams written as SEAM_EDGE uses (ISO 10303-42, a subtype of
//! oriented_edge); a plane face with a slit for an inner bound; a file under an AP242 edition
//! not known here; several named bodies; a solid mapped several times in one part; a face
//! listing its bound past reason; and conic edges spoilt at each parameter. The helpers are
//! those of `tp_step.rs` (research 81 §27).

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    dead_code
)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_mass::{MassError, MassUnsupported, RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::protocol::Doubt;
use scx_p21::{Exchange, parse};
use scx_step::{
    BuildError, Built, Import, ImportWarning, ReadOptions, World, build, build_body, import, read,
};

type V = [f64; 3];

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn sub3(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn neg(a: V) -> V {
    [-a[0], -a[1], -a[2]]
}

fn b(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

fn list(ids: &[u64]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// Writes a STEP data section one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn pt(&mut self, p: V) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }
    fn dir(&mut self, d: V) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(d[0]),
            real(d[1]),
            real(d[2])
        ))
    }
    fn axis(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (self.pt(o), self.dir(z), self.dir(x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: V) -> u64 {
        let p = self.pt(p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    /// A line edge from `a` to `b`; with `same_sense` false its LINE runs from b to a.
    fn line_edge(&mut self, (va, pa): (u64, V), (vb, pb): (u64, V), same_sense: bool) -> u64 {
        let (o, d) = if same_sense {
            (pa, sub3(pb, pa))
        } else {
            (pb, sub3(pa, pb))
        };
        let (o, d) = (self.pt(o), self.dir(d));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},{})", b(same_sense)))
    }
    fn circle(&mut self, c: V, z: V, x: V, r: f64) -> u64 {
        let a = self.axis(c, z, x);
        self.add(format!("CIRCLE('',#{a},{})", real(r)))
    }
    fn oe(&mut self, edge: u64, orientation: bool) -> u64 {
        self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{})", b(orientation)))
    }
    fn bound(&mut self, oes: &[u64], outer: bool, orientation: bool) -> u64 {
        let l = self.add(format!("EDGE_LOOP('',({}))", list(oes)));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{l},{})", b(orientation)))
    }
    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let a = self.axis(o, z, x);
        self.add(format!("PLANE('',#{a})"))
    }
    fn face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) -> u64 {
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            list(bounds),
            b(same_sense)
        ))
    }
    /// The file: millimetres, radians, an uncertainty of 1e-7 mm, every item in one
    /// representation.
    fn file(self, items: &[u64]) -> Exchange {
        self.file_in(items, 1e-7, false)
    }

    /// [`W::file`] with the file's uncertainty (in the file's unit) and its length unit the
    /// inch when `inch`.
    fn file_in(mut self, items: &[u64], uncertainty: f64, inch: bool) -> Exchange {
        self.rep(items, uncertainty, inch);
        exchange(&self.s)
    }

    /// [`W::file`] with the representation the shape of one part.
    fn part(mut self, items: &[u64]) -> Exchange {
        let rep = self.rep(items, 1e-7, false);
        let app = self.add("APPLICATION_CONTEXT('')");
        let ctx = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let product = self.add("PRODUCT('p','p','',())");
        let formation = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let pd = self.add(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{ctx})"
        ));
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
        exchange(&self.s)
    }

    /// The shape representation of `items`, with its context; its id.
    fn rep(&mut self, items: &[u64], uncertainty: f64, inch: bool) -> u64 {
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let l = if inch {
            let m = self.add(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm})"
            ));
            let d = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
            self.add(format!(
                "(CONVERSION_BASED_UNIT('INCH',#{m})LENGTH_UNIT()NAMED_UNIT(#{d}))"
            ))
        } else {
            mm
        };
        let a = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{l},'distance_accuracy_value','')",
            real(uncertainty)
        ));
        let c = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list(items)
        ))
    }
}

fn exchange(data: &str) -> Exchange {
    exchange_under("AUTOMOTIVE_DESIGN", data)
}

/// The file under the schema name `schema`.
fn exchange_under(schema: &str, data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('{schema}'));ENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// How a box is written.
#[derive(Clone, Copy, Default)]
struct BoxStyle {
    /// Every other face on a plane facing into the box, with same_sense .F.
    flip_faces: bool,
    /// Every other edge with same_sense .F. (its line running from its end to its start).
    flip_edges: bool,
    /// Every face's bound written the other way round with orientation .F.
    flip_bounds: bool,
    /// One face's same_sense written wrong (its plane facing in, same_sense .T.).
    wrong_face: bool,
    /// One edge's same_sense written wrong (its line running from start to end, same_sense .F.).
    wrong_edge: bool,
    /// The first edge starts at a second VERTEX_POINT at its first corner's point moved by
    /// the given distance along x (0 for the same point).
    dup_vertex: Option<f64>,
    /// Corner 0's VERTEX_POINT written the given distance along x off the corner its edges'
    /// lines run through.
    off_vertex: Option<f64>,
}

/// The box from `lo` to `hi`: its faces (outward normals), with the extra inner bounds of
/// its top and bottom faces written by `inner` (given the face's axis sign).
fn box_faces(
    w: &mut W,
    lo: V,
    hi: V,
    style: BoxStyle,
    inner: &mut dyn FnMut(&mut W, f64) -> Vec<u64>,
) -> Vec<u64> {
    let corner = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    let vs: Vec<(u64, V)> = (0..8)
        .map(|i| {
            let mut at = corner(i);
            if i == 0 {
                at[0] += style.off_vertex.unwrap_or(0.0);
            }
            (w.vertex(at), corner(i))
        })
        .collect();
    let mut edges: std::collections::BTreeMap<(usize, usize), u64> = Default::default();
    let mut faces = Vec::new();
    let mut count = 0;
    for a in 0..3 {
        for side in [false, true] {
            let (bx, cx) = ((a + 1) % 3, (a + 2) % 3);
            let bit = |axis: usize| 1usize << axis;
            let base = if side { bit(a) } else { 0 };
            let mut ring = [
                base,
                base | bit(bx),
                base | bit(bx) | bit(cx),
                base | bit(cx),
            ];
            if !side {
                ring.reverse();
            }
            let mut oes = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let key = (p.min(q), p.max(q));
                let e = if let Some(e) = edges.get(&key) {
                    *e
                } else {
                    let n = edges.len();
                    let flip = style.flip_edges && n % 2 == 1;
                    let e = if style.wrong_edge && n == 3 {
                        // Its line runs from start to end, but it says it runs against it.
                        let (va, pa) = vs[key.0];
                        let (vb, pb) = vs[key.1];
                        let (o, d) = (w.pt(pa), w.dir(sub3(pb, pa)));
                        let v = w.add(format!("VECTOR('',#{d},1.)"));
                        let l = w.add(format!("LINE('',#{o},#{v})"));
                        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.F.)"))
                    } else if let Some(off) = style.dup_vertex.filter(|_| n == 0) {
                        let at = [vs[key.0].1[0] + off, vs[key.0].1[1], vs[key.0].1[2]];
                        let twin = (w.vertex(at), at);
                        w.line_edge(twin, vs[key.1], !flip)
                    } else {
                        w.line_edge(vs[key.0], vs[key.1], !flip)
                    };
                    edges.insert(key, e);
                    e
                };
                oes.push(w.oe(e, p == key.0));
            }
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let mut center = [
                0.5 * (lo[0] + hi[0]),
                0.5 * (lo[1] + hi[1]),
                0.5 * (lo[2] + hi[2]),
            ];
            center[a] = if side { hi[a] } else { lo[a] };
            let mut bounds = if style.flip_bounds {
                let rev: Vec<u64> = oes
                    .iter()
                    .rev()
                    .map(|&oe| {
                        // The same edges, the other way round.
                        let line =
                            w.s.lines()
                                .find(|l| l.starts_with(&format!("#{oe}=")))
                                .unwrap()
                                .to_string();
                        let flipped = if line.ends_with(".T.);") {
                            line.replace(".T.);", ".F.);")
                        } else {
                            line.replace(".F.);", ".T.);")
                        };
                        let body = flipped.split_once('=').unwrap().1.trim_end_matches(';');
                        w.add(body)
                    })
                    .collect();
                vec![w.bound(&rev, true, false)]
            } else {
                vec![w.bound(&oes, true, true)]
            };
            if a == 2 {
                bounds.extend(inner(w, normal[2]));
            }
            let flip = style.flip_faces && count % 2 == 1;
            let wrong = style.wrong_face && count == 4;
            let plane = w.plane(center, if flip || wrong { neg(normal) } else { normal }, x);
            faces.push(w.face(&bounds, plane, !flip));
            count += 1;
        }
    }
    faces
}

fn closed_shell(w: &mut W, faces: &[u64]) -> u64 {
    w.add(format!("CLOSED_SHELL('',({}))", list(faces)))
}

fn cube(style: BoxStyle) -> Exchange {
    let mut w = W::default();
    let faces = box_faces(&mut w, [0.0; 3], [10.0, 20.0, 30.0], style, &mut |_, _| {
        Vec::new()
    });
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    w.file(&[solid])
}

/// The file's one body, built in a document at the default resolution.
fn try_built(ex: &Exchange) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// The file's one body, built, with no findings and nothing raised.
#[track_caller]
fn built(ex: &Exchange) -> Built {
    let b = try_built(ex).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    b
}

/// [regions, shells, faces, edges, vertices]. A solid's closed shell is two shells, one
/// each side: the outside's and the material's (a void's, the cavity's and the lining).
fn counts(b: &Built) -> [usize; 5] {
    let body = &b.body;
    [
        body.regions().len(),
        body.shells().len(),
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// The solid regions' volume; `volume` refuses a body set inside out, so a value is also
/// the proof every shell faces away from its material.
fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sheet_area(b: &Built) -> f64 {
    area(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{got} against {want}"
    );
}

/// Every body of the file, built in one import at the default resolution.
fn imported(ex: &Exchange) -> Import {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(ex, &ReadOptions::default(), &mut cx).unwrap()
}

/// The whole torus about +z, major radius 10, minor 2, as one face bounded by its two seam
/// circles from their one shared vertex: the equator `eu` and the meridian `ev`. `uses`
/// writes the loop's four uses from the two edges; the result is the solid.
fn torus(w: &mut W, uses: &mut dyn FnMut(&mut W, u64, u64) -> Vec<u64>) -> u64 {
    let v = w.vertex([12.0, 0.0, 0.0]);
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    let ring = uses(w, eu, ev);
    let bound = w.bound(&ring, true, true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("TOROIDAL_SURFACE('',#{a},10.,2.)"));
    let face = w.face(&[bound], surface, true);
    let shell = closed_shell(w, &[face]);
    w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"))
}

/// Pappus: the tube's disk, pi r^2, swept round the circle of its centre, 2 pi R.
const TORUS_VOLUME: f64 = 2.0 * PI * PI * 10.0 * 4.0;

/// A loop round the two seams of a torus is the same loop from whichever use it is listed:
/// meridian first or equator first, at each of its four rotations, the ring is whole.
#[test]
fn a_torus_loop_round_its_seams_is_whole_from_any_first_use() {
    for start in 0..4 {
        for meridian_first in [false, true] {
            let mut w = W::default();
            let solid = torus(&mut w, &mut |w, eu, ev| {
                // Counter-clockwise in (u, v) about the outward normal.
                let mut ring = vec![
                    w.oe(eu, true),
                    w.oe(ev, true),
                    w.oe(eu, false),
                    w.oe(ev, false),
                ];
                if meridian_first {
                    // The same cycle read from the meridian's reversed use: v down, u, v up, u back.
                    ring.rotate_left(3);
                }
                ring.rotate_left(start);
                ring
            });
            let s = built(&w.file(&[solid]));
            assert_eq!(counts(&s), [2, 2, 1, 2, 1], "{start} {meridian_first}");
            near(vol(&s), TORUS_VOLUME);
        }
    }
}

/// ISO 10303-42 makes SEAM_EDGE a subtype of oriented_edge that adds the pcurve the use runs
/// along: a torus whose two seams are each used once as an ORIENTED_EDGE and once as a
/// SEAM_EDGE is the same whole ring.
#[test]
fn a_torus_bounded_by_seam_edge_uses_is_a_whole_ring() {
    let mut w = W::default();
    let solid = torus(&mut w, &mut |w, eu, ev| {
        // A pcurve of the parameter plane; the reader takes the edge's own curve.
        let ctx = w.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
             REPRESENTATION_CONTEXT('',''))",
        );
        let o = w.add("CARTESIAN_POINT('',(0.,0.))");
        let d = w.add("DIRECTION('',(1.,0.))");
        let vec = w.add(format!("VECTOR('',#{d},1.)"));
        let line = w.add(format!("LINE('',#{o},#{vec})"));
        let rep = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{line}),#{ctx})"));
        let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let surface = w.add(format!("TOROIDAL_SURFACE('',#{ax},10.,2.)"));
        let pcurve = w.add(format!("PCURVE('',#{surface},#{rep})"));
        let back_u = w.add(format!("SEAM_EDGE('',*,*,#{eu},.F.,#{pcurve})"));
        let back_v = w.add(format!("SEAM_EDGE('',*,*,#{ev},.F.,#{pcurve})"));
        vec![w.oe(eu, true), w.oe(ev, true), back_u, back_v]
    });
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    near(vol(&s), TORUS_VOLUME);
}

/// A plane face whose inner bound is a slit, one line edge used both ways, cuts nothing from
/// the solid: the slit is left out with its ends (the pin's `drop_inner_slits`), either way
/// round, and the cube is the plain one.
#[test]
fn a_plane_face_with_a_slit_for_an_inner_bound_keeps_the_solid_closed() {
    for orientation in [true, false] {
        let mut w = W::default();
        let faces = box_faces(
            &mut w,
            [0.0; 3],
            [1.0; 3],
            BoxStyle::default(),
            &mut |w, sign| {
                if sign < 0.0 {
                    return Vec::new();
                }
                let (p, q) = ([0.3, 0.5, 1.0], [0.7, 0.5, 1.0]);
                let (vp, vq) = (w.vertex(p), w.vertex(q));
                let e = w.line_edge((vp, p), (vq, q), true);
                let uses = [w.oe(e, true), w.oe(e, false)];
                vec![w.bound(&uses, false, orientation)]
            },
        );
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('slit',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert_eq!(counts(&s)[2..], [6, 12, 8], "{orientation}");
        near(vol(&s), 1.0);
    }
}

/// The 10 x 20 x 30 box's faces, in their own closed shell, named.
fn named_box(w: &mut W, name: &str, lo: V, hi: V) -> u64 {
    let faces = box_faces(w, lo, hi, BoxStyle::default(), &mut |_, _| Vec::new());
    let shell = closed_shell(w, &faces);
    w.add(format!("MANIFOLD_SOLID_BREP('{name}',#{shell})"))
}

/// An unknown module or two identifiers in one schema string give one warning
/// and leave the body usable. A single Edition 4 identifier gives no warning.
#[test]
fn an_unknown_ap242_edition_is_read_with_a_warning() {
    const AP242: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";
    for (tail, doubt) in [
        (
            "{ 1 0 10303 442 9 1 4 }",
            Some(Doubt::UnknownEdition("1 0 10303 442 9 1 4".into())),
        ),
        (
            "{ 1 0 10303 442 7 1 4 } { 1 0 10303 442 9 1 4 }",
            Some(Doubt::TextAfterIdentifier("{ 1 0 10303 442 9 1 4 }".into())),
        ),
        ("{ 1 0 10303 442 7 1 4 }", None),
    ] {
        let mut w = W::default();
        let solid = named_box(&mut w, "box", [0.0; 3], [10.0, 20.0, 30.0]);
        w.rep(&[solid], 1e-7, false);
        let i = imported(&exchange_under(&format!("{AP242} {tail}"), &w.s));
        assert_eq!(i.read.report.declared.doubt, doubt, "{tail}");
        let want: Vec<_> = doubt.into_iter().map(ImportWarning::Protocol).collect();
        assert_eq!(i.read.report.warnings, want, "{tail}");
        assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
        assert_eq!(i.built.len(), 1);
        near(vol(&i.built[0]), 6000.0);
    }
}

/// Two solids in one representation are two bodies, each keeping its own name and volume.
#[test]
fn several_bodies_keep_their_names_and_volumes() {
    let mut w = W::default();
    let left = named_box(&mut w, "left", [0.0; 3], [1.0, 2.0, 3.0]);
    let right = named_box(&mut w, "right", [5.0, 0.0, 0.0], [9.0, 5.0, 6.0]);
    let i = imported(&w.file(&[left, right]));
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    let got: Vec<(&str, u64)> = i
        .built
        .iter()
        .map(|b| (b.name.as_str(), b.entity))
        .collect();
    assert_eq!(got, vec![("left", left), ("right", right)]);
    near(vol(&i.built[0]), 6.0);
    near(vol(&i.built[1]), 120.0);
}

/// `build_body` on each body is the per-body step of `import`: under each option set it gives
/// the same bodies, names, entity lists, raises, notes and volumes as the one import of the file.
#[test]
fn build_body_on_each_body_equals_the_import_of_the_file() {
    let mut w = W::default();
    let left = named_box(&mut w, "left", [0.0; 3], [1.0, 2.0, 3.0]);
    let right = named_box(&mut w, "right", [5.0, 0.0, 0.0], [9.0, 5.0, 6.0]);
    let ex = w.file(&[left, right]);
    let opts_list = [
        ReadOptions::default(),
        ReadOptions::default().healing(),
        ReadOptions::default()
            .closing_gaps()
            .healing()
            .keeping_refused_as_surfaces(),
    ];
    for opts in &opts_list {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let whole = import(&ex, opts, &mut cx).unwrap();
        assert!(whole.unbuilt.is_empty(), "{:?}", whole.unbuilt);
        let read = read(&ex, opts).unwrap();
        assert_eq!(read.bodies.len(), whole.built.len());
        for (body, want) in read.bodies.iter().zip(&whole.built) {
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = build_body(&ex, body, opts, &mut cx).unwrap();
            assert_eq!(got.entity, want.entity);
            assert_eq!(got.name, want.name);
            assert_eq!(got.kind, want.kind);
            assert_eq!(got.faces, want.faces);
            assert_eq!(got.edges, want.edges);
            assert_eq!(got.vertices, want.vertices);
            assert_eq!(got.raised, want.raised);
            assert_eq!(got.notes, want.notes);
            assert_eq!(got.findings.list.len(), want.findings.list.len());
            near(vol(&got), vol(want));
        }
    }
}

/// One part's shape maps one cube representation at x = 0, 30 and 60 and lists a spare solid
/// of its own: the cube is built once and placed three times, translated by each target
/// (ISO 10303-43, mapped_item: the map's origin onto the target), and the spare once, where
/// it is.
#[test]
fn a_solid_mapped_three_times_in_a_part_is_placed_at_each_target() {
    let mut w = W::default();
    let cube = named_box(&mut w, "cube", [0.0; 3], [10.0, 10.0, 10.0]);
    let spare = named_box(&mut w, "spare", [0.0, 50.0, 0.0], [1.0, 51.0, 1.0]);
    let origin = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let source = w.rep(&[cube, origin], 1e-7, false);
    let map = w.add(format!("REPRESENTATION_MAP(#{origin},#{source})"));
    let mut items = vec![spare];
    for x in [0.0, 30.0, 60.0] {
        let target = w.axis([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        items.push(w.add(format!("MAPPED_ITEM('',#{map},#{target})")));
    }
    let ex = w.part(&items);
    let i = imported(&ex);
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    assert_eq!(i.built.len(), 2, "each body built once");
    let tree = &i.read.products;
    let mut xs: Vec<f64> = tree
        .placements_of(cube)
        .map(|p| match &p.world {
            World::Placed(a) => {
                let t = a.translation_part();
                assert!(t.y.abs() < 1e-12 && t.z.abs() < 1e-12, "{t:?}");
                t.x
            }
            World::Unplaced(u) => panic!("unplaced: {u:?}"),
        })
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs, vec![0.0, 30.0, 60.0]);
    let spares: Vec<_> = tree.placements_of(spare).collect();
    assert_eq!(spares.len(), 1);
    match &spares[0].world {
        World::Placed(a) => assert!(a.translation_part().x.abs() < 1e-12),
        World::Unplaced(u) => panic!("unplaced: {u:?}"),
    }
}

/// A face listing one bound thousands of times uses each of its edges thousands of times:
/// the import answers with a typed refusal, never a panic and never a body.
#[test]
fn a_face_listing_its_bound_past_reason_is_refused() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [1.0; 3],
        BoxStyle::default(),
        &mut |w, sign| {
            if sign < 0.0 {
                return Vec::new();
            }
            let (p, q, r) = ([0.2, 0.2, 1.0], [0.8, 0.2, 1.0], [0.5, 0.8, 1.0]);
            let (vp, vq, vr) = (w.vertex(p), w.vertex(q), w.vertex(r));
            let e1 = w.line_edge((vp, p), (vq, q), true);
            let e2 = w.line_edge((vq, q), (vr, r), true);
            let e3 = w.line_edge((vr, r), (vp, p), true);
            let uses = [w.oe(e1, false), w.oe(e3, false), w.oe(e2, false)];
            let hole = w.bound(&uses, false, true);
            vec![hole; 5000]
        },
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('many',#{shell})"));
    let ex = w.file(&[solid]);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match import(&ex, &ReadOptions::default(), &mut cx) {
        Err(e) => assert!(!e.name().is_empty()),
        Ok(i) => {
            assert!(
                i.built.is_empty(),
                "built a face with 5000 copies of one hole"
            );
            assert_eq!(i.unbuilt.len() + i.read.skipped.len(), 1);
        }
    }
}

/// A plane sheet bounded by a hyperbola arc and its chord, with the conic written as given.
fn conic_sheet(conic: &str, p1: V, p2: V, same_vertex: bool) -> Exchange {
    let mut w = W::default();
    let v1 = w.vertex(p1);
    let v2 = if same_vertex { v1 } else { w.vertex(p2) };
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let curve = w.add(conic.replace("{a}", &a.to_string()));
    let e1 = w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{curve},.T.)"));
    let e2 = w.line_edge((v2, p2), (v1, p1), true);
    let (o1, o2) = (w.oe(e1, true), w.oe(e2, true));
    let bound = w.bound(&[o1, o2], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    w.file(&[model])
}

/// Conic edges spoilt at each parameter (a zero, negative, missing, huge or tiny semi-axis, a
/// parabola of no focal distance, ends that are not on the conic, both ends one vertex): each
/// file is a typed answer, never a panic, and never a body built in silence over a conic its
/// ends are not on.
#[test]
fn spoilt_conic_edges_are_typed_answers_never_a_panic() {
    let (c, s) = (fmath::cosh(1.5), fmath::sinh(1.5));
    let (p1, p2) = ([c, -s, 0.0], [c, s, 0.0]);
    let cases = [
        "HYPERBOLA('',#{a},0.,1.)",
        "HYPERBOLA('',#{a},1.,0.)",
        "HYPERBOLA('',#{a},-1.,1.)",
        "HYPERBOLA('',#{a},1.,$)",
        "HYPERBOLA('',#{a},1.E300,1.)",
        "HYPERBOLA('',#{a},1.E-300,1.)",
        "HYPERBOLA('',#{a},5.,4.)",
        "PARABOLA('',#{a},0.)",
        "PARABOLA('',#{a},1.)",
    ];
    for conic in cases {
        for same_vertex in [false, true] {
            let ex = conic_sheet(conic, p1, p2, same_vertex);
            let Ok(r) = read(&ex, &ReadOptions::default()) else {
                continue;
            };
            for body in &r.bodies {
                let doc = Document::default();
                let (settings, stop) = (Settings::new(), Stop::new());
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                if let Ok(b) = build(&ex, body, &mut cx) {
                    // Built: the ends off the conic were raised or noted, never passed over.
                    assert!(
                        !b.raised.is_empty() || !b.notes.is_empty() || !b.findings.list.is_empty(),
                        "{conic} {same_vertex}: built in silence"
                    );
                }
            }
        }
    }
    // The control: the true hyperbola through those ends is built clean.
    let ex = conic_sheet("HYPERBOLA('',#{a},1.,1.)", p1, p2, false);
    let r = read(&ex, &ReadOptions::default()).unwrap();
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = build(&ex, &r.bodies[0], &mut cx).unwrap();
    assert!(b.raised.is_empty() && b.notes.is_empty());
}

/// The 10 x 20 x 30 cube's file, its top face left out of its closed shell when `open`, and
/// each face of `unsupported` (by index in `box_faces`' order) on a `CURVE_BOUNDED_SURFACE`
/// over its plane, a surface the build does not take yet: as the pin's kernel tests
/// `an_open_shell_the_sewing_leaves_open_is_read_as_a_sheet_with_all_its_faces` and
/// `unsupported_face_is_left_out_and_reported` write it.
fn cube_spoilt(open: bool, unsupported: &[usize]) -> (Exchange, Vec<u64>) {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    for &i in unsupported {
        let head = format!("#{}=ADVANCED_FACE(", faces[i]);
        let line =
            w.s.lines()
                .find(|l| l.starts_with(&head))
                .unwrap()
                .to_string();
        let (front, back) = line.rsplit_once(",#").unwrap();
        let (plane, tail) = back.split_once(',').unwrap();
        let curved = w.add(format!("CURVE_BOUNDED_SURFACE('',#{plane},(),.F.)"));
        w.s = w.s.replace(&line, &format!("{front},#{curved},{tail}"));
    }
    let shell_faces = if open { &faces[..5] } else { &faces[..] };
    let shell = closed_shell(&mut w, shell_faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    (w.file(&[solid]), faces)
}

/// Every body of the file, built in one import at the default resolution, a refused body
/// built as a sheet of its faces (PF1642).
fn imported_as_surfaces(ex: &Exchange) -> Import {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(
        ex,
        &ReadOptions::default().keeping_refused_as_surfaces(),
        &mut cx,
    )
    .unwrap()
}

/// The pin's `an_open_shell_the_sewing_leaves_open_is_read_as_a_sheet_with_all_its_faces`
/// (PF1642): a solid whose closed shell the file writes without its top face is refused as a
/// solid, and comes in as a sheet of all five faces, sewn where they meet, the top's four
/// edges open, saying why the solid was refused and leaving no face out.
#[test]
fn a_solid_left_open_comes_in_as_a_sheet_of_all_its_faces() {
    let (ex, _) = cube_spoilt(true, &[]);
    let plain = imported(&ex);
    assert!(plain.built.is_empty());
    let why = plain.unbuilt[0].why.clone();
    let imp = imported_as_surfaces(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let b = &imp.built[0];
    assert_eq!(b.kind, scx_step::SolidOrSheet::Sheet);
    let s = b.surfaces.as_ref().unwrap();
    assert_eq!(s.refused, why);
    assert!(s.left_out.is_empty(), "{:?}", s.left_out);
    assert!(
        b.notes
            .iter()
            .any(|n| matches!(n, scx_step::Note::ImportedAsSurfaces { left_out: 0, .. }))
    );
    // Five faces, their eight edges between them shared, the top's four open: 12 edges, 8
    // corners.
    assert_eq!(b.body.faces().len(), 5);
    assert_eq!(b.body.edges().len(), 12);
    assert_eq!(b.body.vertices().len(), 8);
    assert_eq!(scx_stitch::open_edges(&b.body).len(), 4);
    near(sheet_area(b), 2.0 * 600.0 + 2.0 * 300.0 + 200.0);
}

/// The pin's `unsupported_face_is_left_out_and_reported` (PF1642): a face on a surface the
/// build does not take yet refuses the solid; the other five come in as a sheet, the face
/// left out and named with its own cause, and the solid's refusal kept.
#[test]
fn a_face_the_build_refuses_is_left_out_of_the_sheet_and_named() {
    let (ex, faces) = cube_spoilt(false, &[5]);
    let plain = imported(&ex);
    assert!(plain.built.is_empty());
    let why = plain.unbuilt[0].why.clone();
    let imp = imported_as_surfaces(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let b = &imp.built[0];
    assert_eq!(b.kind, scx_step::SolidOrSheet::Sheet);
    let s = b.surfaces.as_ref().unwrap();
    assert_eq!(s.refused, why);
    assert_eq!(s.left_out.len(), 1, "{:?}", s.left_out);
    assert_eq!(s.left_out[0].entity, faces[5]);
    assert_eq!(s.left_out[0].why.kind(), why.kind(), "{:?}", s.left_out);
    assert_eq!(b.faces.len(), 5);
    assert!(b.faces.iter().all(|(e, _)| *e != faces[5]));
    assert_eq!(scx_stitch::open_edges(&b.body).len(), 4);
    near(sheet_area(b), 2.0 * 600.0 + 2.0 * 300.0 + 200.0);
}

/// A refused solid none of whose faces builds alone stays refused, with the reason it was
/// (the pin's `surface_part` with no face to import); a solid that builds is untouched by
/// the option.
#[test]
fn a_refused_solid_with_no_face_to_import_stays_refused() {
    let (ex, _) = cube_spoilt(false, &[0, 1, 2, 3, 4, 5]);
    let plain = imported(&ex);
    let imp = imported_as_surfaces(&ex);
    assert!(imp.built.is_empty());
    assert_eq!(imp.unbuilt, plain.unbuilt);
    let (whole, _) = cube_spoilt(false, &[]);
    let imp = imported_as_surfaces(&whole);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built[0].kind, scx_step::SolidOrSheet::Solid);
    assert!(imp.built[0].surfaces.is_none());
    near(vol(&imp.built[0]), 6000.0);
}

/// The pin's kernel-test can (`can_with_its_lid_at`): radius 5, height 10, its bottom (on a
/// plane facing up, the face against it), its wall, and its lid on the plane `lid_z` (10
/// where the lid's rim lies on it), under this file's context.
fn can_with_its_lid_at(lid_z: f64) -> Exchange {
    can_within(lid_z, 1e-7)
}

/// [`can_with_its_lid_at`] in a context that states `uncertainty` mm.
fn can_within(lid_z: f64, uncertainty: f64) -> Exchange {
    exchange(&can_data(lid_z, uncertainty))
}

/// The data section of [`can_within`].
fn can_data(lid_z: f64, uncertainty: f64) -> String {
    let mut w = W {
        s: format!(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#5=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#7=CARTESIAN_POINT('',(5.,0.,0.));
#8=VERTEX_POINT('',#7);
#9=CIRCLE('',#5,5.);
#10=EDGE_CURVE('',#8,#8,#9,.T.);
#11=ORIENTED_EDGE('',*,*,#10,.F.);
#12=EDGE_LOOP('',(#11));
#13=FACE_OUTER_BOUND('',#12,.T.);
#14=PLANE('',#5);
#15=ADVANCED_FACE('Bottom',(#13),#14,.F.);
#16=ORIENTED_EDGE('',*,*,#10,.T.);
#17=EDGE_LOOP('',(#16));
#18=FACE_BOUND('',#17,.T.);
#19=CYLINDRICAL_SURFACE('',#5,5.);
#20=ADVANCED_FACE('Wall',(#18,#37),#19,.T.);
#30=CARTESIAN_POINT('',(0.,0.,10.));
#31=AXIS2_PLACEMENT_3D('',#30,#2,#3);
#32=CARTESIAN_POINT('',(5.,0.,10.));
#33=VERTEX_POINT('',#32);
#34=CIRCLE('',#31,5.);
#35=EDGE_CURVE('',#33,#33,#34,.T.);
#36=ORIENTED_EDGE('',*,*,#35,.F.);
#37=FACE_BOUND('',#38,.T.);
#38=EDGE_LOOP('',(#36));
#39=ORIENTED_EDGE('',*,*,#35,.T.);
#40=EDGE_LOOP('',(#39));
#41=FACE_OUTER_BOUND('',#40,.T.);
#42=CARTESIAN_POINT('',(0.,0.,{lid_z:?}));
#43=AXIS2_PLACEMENT_3D('',#42,#2,#3);
#44=PLANE('',#43);
#45=ADVANCED_FACE('Lid',(#41),#44,.T.);
#21=CLOSED_SHELL('',(#15,#20,#45));
#22=MANIFOLD_SOLID_BREP('Can',#21);
"
        ),
        n: 100,
    };
    w.rep(&[22], uncertainty, false);
    w.s
}

/// The can of [`can_with_its_lid_at`] with a cavity, a 1 mm ball at its middle (a sphere of
/// one face about +z, its seam a half meridian used both ways), written as a
/// `BREP_WITH_VOIDS` whose void is used through an `ORIENTED_CLOSED_SHELL` `.F.` (the pin's
/// `hollow_can_with_its_lid_at`).
fn hollow_can_with_its_lid_at(lid_z: f64) -> Exchange {
    let mut w = W {
        s: format!(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#5=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#7=CARTESIAN_POINT('',(5.,0.,0.));
#8=VERTEX_POINT('',#7);
#9=CIRCLE('',#5,5.);
#10=EDGE_CURVE('',#8,#8,#9,.T.);
#11=ORIENTED_EDGE('',*,*,#10,.F.);
#12=EDGE_LOOP('',(#11));
#13=FACE_OUTER_BOUND('',#12,.T.);
#14=PLANE('',#5);
#15=ADVANCED_FACE('Bottom',(#13),#14,.F.);
#16=ORIENTED_EDGE('',*,*,#10,.T.);
#17=EDGE_LOOP('',(#16));
#18=FACE_BOUND('',#17,.T.);
#19=CYLINDRICAL_SURFACE('',#5,5.);
#20=ADVANCED_FACE('Wall',(#18,#37),#19,.T.);
#30=CARTESIAN_POINT('',(0.,0.,10.));
#31=AXIS2_PLACEMENT_3D('',#30,#2,#3);
#32=CARTESIAN_POINT('',(5.,0.,10.));
#33=VERTEX_POINT('',#32);
#34=CIRCLE('',#31,5.);
#35=EDGE_CURVE('',#33,#33,#34,.T.);
#36=ORIENTED_EDGE('',*,*,#35,.F.);
#37=FACE_BOUND('',#38,.T.);
#38=EDGE_LOOP('',(#36));
#39=ORIENTED_EDGE('',*,*,#35,.T.);
#40=EDGE_LOOP('',(#39));
#41=FACE_OUTER_BOUND('',#40,.T.);
#42=CARTESIAN_POINT('',(0.,0.,{lid_z:?}));
#43=AXIS2_PLACEMENT_3D('',#42,#2,#3);
#44=PLANE('',#43);
#45=ADVANCED_FACE('Lid',(#41),#44,.T.);
#21=CLOSED_SHELL('',(#15,#20,#45));
#1001=CARTESIAN_POINT('',(0.,0.,5.));
#1004=AXIS2_PLACEMENT_3D('',#1001,#2,#3);
#1005=SPHERICAL_SURFACE('',#1004,1.);
#1006=CARTESIAN_POINT('',(0.,0.,6.));
#1007=VERTEX_POINT('',#1006);
#1008=CARTESIAN_POINT('',(0.,0.,4.));
#1009=VERTEX_POINT('',#1008);
#1010=DIRECTION('',(0.,1.,0.));
#1011=AXIS2_PLACEMENT_3D('',#1001,#1010,#1012);
#1012=DIRECTION('',(1.,0.,0.));
#1013=CIRCLE('',#1011,1.);
#1016=EDGE_CURVE('',#1007,#1009,#1013,.T.);
#1014=ORIENTED_EDGE('',*,*,#1016,.T.);
#1015=ORIENTED_EDGE('',*,*,#1016,.F.);
#1017=EDGE_LOOP('',(#1014,#1015));
#1018=FACE_OUTER_BOUND('',#1017,.T.);
#1019=ADVANCED_FACE('',(#1018),#1005,.T.);
#1020=CLOSED_SHELL('',(#1019));
#1200=ORIENTED_CLOSED_SHELL('',*,#1020,.F.);
#22=BREP_WITH_VOIDS('Can',#21,(#1200));
"
        ),
        n: 2000,
    };
    w.rep(&[22], 1e-7, false);
    exchange(&w.s)
}

/// The pin's `a_refused_solid_comes_in_as_a_surface_body_of_the_faces_that_read` (PF1642,
/// PF1659): the can whose lid lies 1.5 mm off its rim is refused as a solid, its rim edge
/// past what a body its size carries as accuracy (a raise there would cover a band the faces
/// leave open: the solid's volume would be 250 pi or 287.5 pi by how it is measured). With
/// the option it comes in as its bottom and wall, the lid left out and named, their area
/// exact; the existing patch closes the can again at the rim, a solid of the can's volume.
/// Row PF2029: the size limit on an edge's gap (`GapPastBody`, PF1659) holds a raise, not
/// the file's own accuracy. The can's lid 0.4 mm above its rim is past what a can 17.32 mm
/// across carries as a raise (a fiftieth of it, 0.346 mm: #3236), and is refused where the file
/// states 1e-7 mm; where the file states 0.5 mm, every entity is asserted only to that, the gap
/// is within it, no raise is made, and the can is built (as the pin builds it): the rim records
/// the gap as its accuracy, and the volume lies between the two readings of the lid. A lid
/// 0.05 mm above it is within the raise too: a solid with the raise and its warning where the
/// file states 1e-7 mm, and with neither where it states 0.1 mm.
#[test]
fn a_gap_within_the_files_uncertainty_is_not_held_to_the_bodys_size() {
    let fine = imported(&can_within(10.4, 1e-7));
    assert!(
        matches!(
            fine.unbuilt.first().map(|u| &u.why),
            Some(BuildError::GapPastBody { entity: 35, .. })
        ),
        "{:?}",
        fine.unbuilt
    );
    // 25 pi x 10 at the rim, 25 pi x `lid` at the lid's plane.
    let between = |b: &Built, lid: f64| {
        let v = vol(b);
        let (rim, top) = (250.0 * PI - 1e-6, 25.0 * PI * lid + 1e-6);
        assert!((rim..=top).contains(&v), "volume {v}");
    };
    for (lid, stated) in [(10.4, 0.5), (10.05, 0.1)] {
        let coarse = imported(&can_within(lid, stated));
        assert!(coarse.unbuilt.is_empty(), "{:?}", coarse.unbuilt);
        let b = &coarse.built[0];
        assert!(b.raised.is_empty(), "{:?}", b.raised);
        assert!(!warned(b), "{:?}", b.notes);
        between(b, lid);
    }
    let near = imported(&can_within(10.05, 1e-7));
    assert!(near.unbuilt.is_empty(), "{:?}", near.unbuilt);
    let b = &near.built[0];
    assert!(b.raised.iter().any(|r| r.entity == 35), "{:?}", b.raised);
    assert!(warned(b), "{:?}", b.notes);
    between(b, 10.05);
}

/// Whether `b`'s notes name the rim at the can's lid as an edge with a wide gap (#3236).
fn warned(b: &Built) -> bool {
    let rim = |n: &scx_step::Note| matches!(n, scx_step::Note::WideGap { edge: 35, .. });
    b.notes.iter().any(rim)
}

/// Row PF2870: a face built alone for a refused body's sheet is held to the body's size,
/// not its own. The tall can's bottom is on a surface the build does not take yet, so the
/// solid is refused and its faces are built alone; its lid lies 0.009 mm above its rim, past
/// what the lid alone (a disk 8.5 mm across its box) carries as accuracy (0.009 x 1000 > 8.5)
/// but within what the can (13.1 mm across) carries. The lid is kept, its rim's gap a raise,
/// as the solid's own build would have kept it; only the bottom is left out.
#[test]
fn a_face_built_alone_is_held_to_its_bodys_size() {
    let imp = imported_as_surfaces(&exchange(&tall_can_data(LIFT, false)));
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let b = &imp.built[0];
    let s = b.surfaces.as_ref().unwrap();
    let out: Vec<u64> = s.left_out.iter().map(|u| u.entity).collect();
    assert_eq!(out, [15], "{:?}", s.left_out);
    let mut kept: Vec<u64> = b.faces.iter().map(|(e, _)| *e).collect();
    kept.sort_unstable();
    assert_eq!(kept, [20, 45, 72]);
    assert!(b.raised.iter().any(|r| r.entity == 55), "{:?}", b.raised);
    full_clean(b);
}

/// Each finding of the Full check on `b`'s body; asserts there is none.
fn full_clean(b: &Built) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(&b.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{:?}", full.list);
}

/// The lid's height over the tall can's rim: past what the lid alone (8.5 mm across) or with
/// the upper wall (8.54 mm) carries, within the can's 13.1 mm, and short of the Full check's
/// 1000 zones (0.01 mm) at the default resolution.
const LIFT: f64 = 0.009;

/// A can 10 mm tall and 6 across, its wall split at z = 9 (`#20` below, `#72` above), its
/// bottom on a surface the build does not take yet (and its lower wall too with `lower`), its
/// lid `lift` above its rim.
fn tall_can_data(lift: f64, lower: bool) -> String {
    let lid_z = 10.0 + lift;
    let wall = if lower {
        "#19=CURVE_BOUNDED_SURFACE('',#47,(),.F.);"
    } else {
        "#19=CYLINDRICAL_SURFACE('',#5,3.);"
    };
    let mut w = W {
        s: format!(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#5=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#7=CARTESIAN_POINT('',(3.,0.,0.));
#8=VERTEX_POINT('',#7);
#9=CIRCLE('',#5,3.);
#10=EDGE_CURVE('',#8,#8,#9,.T.);
#11=ORIENTED_EDGE('',*,*,#10,.F.);
#12=EDGE_LOOP('',(#11));
#13=FACE_OUTER_BOUND('',#12,.T.);
#14=CURVE_BOUNDED_SURFACE('',#46,(),.F.);
#46=PLANE('',#5);
#15=ADVANCED_FACE('Bottom',(#13),#14,.F.);
#16=ORIENTED_EDGE('',*,*,#10,.T.);
#17=EDGE_LOOP('',(#16));
#18=FACE_BOUND('',#17,.T.);
{wall}
#47=CYLINDRICAL_SURFACE('',#5,3.);
#20=ADVANCED_FACE('Lower',(#18,#37),#19,.T.);
#30=CARTESIAN_POINT('',(0.,0.,9.));
#31=AXIS2_PLACEMENT_3D('',#30,#2,#3);
#32=CARTESIAN_POINT('',(3.,0.,9.));
#33=VERTEX_POINT('',#32);
#34=CIRCLE('',#31,3.);
#35=EDGE_CURVE('',#33,#33,#34,.T.);
#36=ORIENTED_EDGE('',*,*,#35,.F.);
#37=FACE_BOUND('',#38,.T.);
#38=EDGE_LOOP('',(#36));
#60=ORIENTED_EDGE('',*,*,#35,.T.);
#61=EDGE_LOOP('',(#60));
#62=FACE_BOUND('',#61,.T.);
#50=CARTESIAN_POINT('',(0.,0.,10.));
#51=AXIS2_PLACEMENT_3D('',#50,#2,#3);
#52=CARTESIAN_POINT('',(3.,0.,10.));
#53=VERTEX_POINT('',#52);
#54=CIRCLE('',#51,3.);
#55=EDGE_CURVE('',#53,#53,#54,.T.);
#56=ORIENTED_EDGE('',*,*,#55,.F.);
#57=EDGE_LOOP('',(#56));
#58=FACE_BOUND('',#57,.T.);
#71=CYLINDRICAL_SURFACE('',#5,3.);
#72=ADVANCED_FACE('Upper',(#62,#58),#71,.T.);
#39=ORIENTED_EDGE('',*,*,#55,.T.);
#40=EDGE_LOOP('',(#39));
#41=FACE_OUTER_BOUND('',#40,.T.);
#42=CARTESIAN_POINT('',(0.,0.,{lid_z:?}));
#43=AXIS2_PLACEMENT_3D('',#42,#2,#3);
#44=PLANE('',#43);
#45=ADVANCED_FACE('Lid',(#41),#44,.T.);
#21=CLOSED_SHELL('',(#15,#20,#72,#45));
#22=MANIFOLD_SOLID_BREP('Can',#21);
"
        ),
        n: 100,
    };
    w.rep(&[22], 1e-7, false);
    w.s
}

/// Row PF2870: the kept faces of a refused body are built together, and sewn, held to the
/// body's size as each was alone. The tall can's bottom and lower wall are on a surface the
/// build does not take yet, and its lid lies 0.009 mm above its rim: past what the lid alone
/// (8.5 mm across its box) or with the upper wall (8.54 mm) carries as accuracy (0.009 x
/// 1000 = 9), within what the can (13.1 mm) carries. The bottom and lower wall are left
/// out; the upper wall and the lid are kept, the rim's gap a raise. Before the sheet was
/// held to the body's size too, the lid kept alone made the sheet refuse `GapPastBody` on
/// the rim and the whole body came in as nothing.
#[test]
fn the_kept_faces_together_are_held_to_their_bodys_size() {
    let imp = imported_as_surfaces(&exchange(&tall_can_data(LIFT, true)));
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let b = &imp.built[0];
    let s = b.surfaces.as_ref().unwrap();
    let mut out: Vec<u64> = s.left_out.iter().map(|u| u.entity).collect();
    out.sort_unstable();
    assert_eq!(out, [15, 20], "{:?}", s.left_out);
    let mut kept: Vec<u64> = b.faces.iter().map(|(e, _)| *e).collect();
    kept.sort_unstable();
    assert_eq!(kept, [45, 72]);
    assert!(b.raised.iter().any(|r| r.entity == 55), "{:?}", b.raised);
    full_clean(b);
}

/// Row PF2870: a vertex written off its curves never makes the body larger than its edges.
/// The can's lid lies 0.03 mm above its rim, past what the can (17.3 mm across) carries; its
/// bottom's vertex is written 50 mm below its circle, which would make a box of the vertices
/// 60 mm across. The lid is still left out for its rim's gap.
#[test]
fn a_vertex_off_its_curves_does_not_widen_the_body() {
    let mut text = can_data(10.03, 1e-7);
    let plane = "#14=PLANE('',#5);";
    text = text.replace(
        plane,
        "#14=CURVE_BOUNDED_SURFACE('',#46,(),.F.);\n#46=PLANE('',#5);",
    );
    let vertex = "#7=CARTESIAN_POINT('',(5.,0.,0.));";
    assert_eq!(text.matches(vertex).count(), 1);
    text = text.replace(vertex, "#7=CARTESIAN_POINT('',(5.,0.,-50.));");
    let imp = imported_as_surfaces(&exchange(&text));
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let s = imp.built[0].surfaces.as_ref().unwrap();
    let lid = s.left_out.iter().find(|u| u.entity == 45);
    assert!(
        matches!(
            lid.map(|u| &u.why),
            Some(BuildError::GapPastBody { entity: 35, .. })
        ),
        "{:?}",
        s.left_out
    );
}

/// SolidCraft `faces_with_too_many_bounds_are_refused` (row PF5012): a face listing its one
/// loop 100001 times is refused before any bound is read (the pin's `MAX_BOUNDS`), and left out
/// of the solid read as surfaces; the can's faces come in. So is one that lists it 100000 times: a
/// face may have that many bounds, but the file lists far fewer edges than they would take.
#[test]
fn a_face_with_too_many_bounds_is_left_out() {
    for times in [scx_step::MAX_BOUNDS, scx_step::MAX_BOUNDS + 1] {
        let bounds = vec!["#900001"; times].join(",");
        let extra = format!(
            "#900000=ADVANCED_FACE('',({bounds}),#900010,.T.);\n#900001=FACE_OUTER_BOUND('',#900002,.T.);\n\
         #900002=EDGE_LOOP('',(#900003));\n#900003=ORIENTED_EDGE('',*,*,#900004,.T.);\n\
         #900004=EDGE_CURVE('',#900005,#900005,#900007,.T.);\n#900005=VERTEX_POINT('',#900006);\n\
         #900006=CARTESIAN_POINT('',(0.,0.,0.));\n#900007=LINE('',#900006,#900008);\n\
         #900008=VECTOR('',#900009,1.);\n#900009=DIRECTION('',(1.,0.,0.));\n\
         #900010=PLANE('',#900011);\n#900011=AXIS2_PLACEMENT_3D('',#900006,#900012,#900009);\n\
         #900012=DIRECTION('',(0.,0.,1.));\n"
        );
        let shell = "#21=CLOSED_SHELL('',(#15,#20,#45));";
        let text = can_data(10.0, 1e-7);
        assert_eq!(text.matches(shell).count(), 1);
        let text = text.replace(shell, "#21=CLOSED_SHELL('',(#900000,#15,#20,#45));") + &extra;
        let imp = imported_as_surfaces(&exchange(&text));
        assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
        let s = imp.built[0].surfaces.as_ref().unwrap();
        assert_eq!(s.left_out.len(), 1, "{:?}", s.left_out);
        assert_eq!(s.left_out[0].entity, 900_000);
        let scx_p21::P21Error::Exhausted(scx_p21::Limit::TooManyItems {
            id, what, count, ..
        }) = (match &s.left_out[0].why {
            BuildError::Malformed(why) => &**why,
            why => panic!("{why}"),
        })
        else {
            panic!("{}", s.left_out[0].why);
        };
        assert_eq!(*count, times);
        if times > scx_step::MAX_BOUNDS {
            assert_eq!((*id, *what), (900_000, scx_p21::error::Counted::Bounds));
        } else {
            assert_eq!(*what, scx_p21::error::Counted::Uses);
        }
        assert_eq!(imp.built[0].faces.len(), 3);
    }
}

/// A block 0.08 by 0.06 by 0.005 mm in a file that states 0.01 mm, each face's plane
/// written `lift` outward of the edges, which stay on the block.
fn thin_block_with_its_faces_lifted(lift: f64) -> Exchange {
    let (lo, hi) = ([0.0; 3], [0.08, 0.06, 0.005]);
    let mut w = W::default();
    let faces = box_faces(&mut w, lo, hi, BoxStyle::default(), &mut |_, _| Vec::new());
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    let point = |p: V| {
        format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        )
    };
    for a in 0..3 {
        for (side, sign) in [(lo[a], -1.0), (hi[a], 1.0)] {
            let mut c = [
                0.5 * (lo[0] + hi[0]),
                0.5 * (lo[1] + hi[1]),
                0.5 * (lo[2] + hi[2]),
            ];
            c[a] = side;
            let was = point(c);
            assert_eq!(w.s.matches(&was).count(), 1, "{was}");
            c[a] = side + sign * lift;
            w.s = w.s.replace(&was, &point(c));
        }
    }
    w.file_in(&[solid], 0.01, false)
}

/// Row PF2063: a gap kept within the file's stated uncertainty though past the body's size
/// (row PF2029) holds only while the body's own edges stay apart at the accuracies the gaps
/// give them. The block is 0.005 mm thick in a file that states 0.01 mm. Its faces lifted
/// 0.002 off its edges, each edge records 0.002 and the block is built clean. Lifted
/// 0.006, more than the block is thick, its 0.005 edges across the thickness are no longer
/// than their accuracy and collapse (row PF2030), so its top and bottom edges share their
/// vertices and lie within their accuracies of each other: at the file's uncertainty the
/// block has no thickness. It is refused `GapPastBody`, as before PF2029, never given as a
/// body with that finding.
#[test]
fn a_body_thinner_than_its_kept_gaps_is_refused() {
    let b = built(&thin_block_with_its_faces_lifted(0.002));
    assert_eq!(counts(&b)[2], 6);
    let lifted = try_built(&thin_block_with_its_faces_lifted(0.006));
    assert!(
        matches!(lifted, Err(BuildError::GapPastBody { .. })),
        "{:?}",
        lifted.as_ref().map(|b| &b.findings.list)
    );
}

#[test]
fn a_refused_solid_comes_in_as_a_surface_body_of_the_faces_that_read() {
    let whole = imported_as_surfaces(&can_with_its_lid_at(10.0));
    assert!(whole.unbuilt.is_empty(), "{:?}", whole.unbuilt);
    assert!(whole.built[0].surfaces.is_none());
    near(vol(&whole.built[0]), 250.0 * PI);

    let ex = can_with_its_lid_at(11.5);
    let plain = imported(&ex);
    assert!(plain.built.is_empty());
    let why = plain.unbuilt[0].why.clone();
    match why {
        BuildError::GapPastBody {
            entity, gap, size, ..
        } => {
            assert_eq!(entity, 35);
            assert!((gap - 1.5).abs() <= 1e-9, "{gap}");
            assert!(gap * scx_num::consts::MAX_ACCURACY_RATIO > size, "{size}");
        }
        ref e => panic!("{e:?}"),
    }
    assert_eq!(why.name(), "step_gap_past_body");

    let imp = imported_as_surfaces(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let can = &imp.built[0];
    assert_eq!(can.kind, scx_step::SolidOrSheet::Sheet);
    let s = can.surfaces.as_ref().unwrap();
    assert_eq!(s.refused, why);
    assert_eq!(s.left_out.len(), 1, "{:?}", s.left_out);
    assert_eq!(s.left_out[0].entity, 45);
    let mut kept: Vec<u64> = can.faces.iter().map(|(e, _)| *e).collect();
    kept.sort_unstable();
    assert_eq!(kept, [15, 20]);
    assert!(
        can.notes
            .iter()
            .any(|n| matches!(n, scx_step::Note::ImportedAsSurfaces { left_out: 1, .. }))
    );
    // Exact: the bottom's disk and the wall's 10 mm of cylinder, sharing the bottom rim.
    near(sheet_area(can), 125.0 * PI);
    assert_eq!(scx_stitch::open_edges(&can.body).len(), 1);
    // Closed again at the rim with the existing patch: the can of the file's edges.
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let rim = scx_stitch::open_edges(&can.body);
    let back = scx_repair::patch_loop(
        &can.body,
        &rim,
        scx_repair::Continuity::G0,
        &[],
        0.0,
        &mut cx,
    )
    .unwrap();
    let v = volume(
        &back.done.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    near(v, 250.0 * PI);
}

/// The pin's `a_refused_solid_with_a_cavity_comes_in_as_surfaces` (PF1642, PF1659): the
/// hollow can whose lid lies 1.5 mm off its rim is refused as a solid as the plain can is,
/// and with the option comes in as its bottom, wall and cavity, the lid left out and named;
/// with its lid on its rim it is the solid, the can less the ball.
#[test]
fn a_refused_solid_with_a_cavity_comes_in_as_surfaces() {
    let whole = imported_as_surfaces(&hollow_can_with_its_lid_at(10.0));
    assert!(whole.unbuilt.is_empty(), "{:?}", whole.unbuilt);
    assert_eq!(whole.built[0].kind, scx_step::SolidOrSheet::Solid);
    assert!(whole.built[0].surfaces.is_none());
    let want = 250.0 * PI - 4.0 / 3.0 * PI;
    near(vol(&whole.built[0]), want);

    let ex = hollow_can_with_its_lid_at(11.5);
    let plain = imported(&ex);
    assert!(plain.built.is_empty());
    assert!(
        matches!(
            plain.unbuilt[0].why,
            BuildError::GapPastBody { entity: 35, .. }
        ),
        "{:?}",
        plain.unbuilt
    );
    let imp = imported_as_surfaces(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let can = &imp.built[0];
    assert_eq!(can.kind, scx_step::SolidOrSheet::Sheet);
    let s = can.surfaces.as_ref().unwrap();
    assert_eq!(s.refused, plain.unbuilt[0].why);
    assert_eq!(s.left_out.len(), 1, "{:?}", s.left_out);
    assert_eq!(s.left_out[0].entity, 45);
    let mut kept: Vec<u64> = can.faces.iter().map(|(e, _)| *e).collect();
    kept.sort_unstable();
    assert_eq!(kept, [15, 20, 1019]);
    // The bottom's disk, the wall's 10 mm and the ball.
    near(sheet_area(can), 125.0 * PI + 4.0 * PI);
}

/// Committed STEP fixtures of the pin cases, each imported with and without
/// [`ReadOptions::keeping_refused_as_surfaces`] (PF1642): a body built without it is the same
/// body with it; a refused one is either still refused with the same cause (no face builds
/// alone, or they cannot be sewn) or a sheet that keeps that cause, whose faces and faces left
/// out are the body's faces, each once. At this commit `rod_doubled_edge` comes in as a sheet
/// of 4 faces (3 refused alone and left out) and `closed-spline-cylinder` as a sheet of 3 (the
/// face its refusal names left out, the pin's first round, though it builds alone), with no
/// retry round. `rounded-cube-conic-corners` (13 faces left out) comes in as a sheet too, but
/// takes longer, so it is not run here; `ruled-spline-patch-reparametrised` builds as its solid
/// (row PF2027), as the pin builds it.
#[test]
fn refused_fixture_bodies_come_in_as_sheets_of_their_faces() {
    let mut sheets = 0;
    for name in [
        "rod_doubled_edge.step",
        "closed-spline-cylinder.step",
        "tetra_disk.stp",
        "assembly_extract.stp",
        "stepped_tapered_hole.step",
    ] {
        let p = format!("../scx-difftest/tests/data/pin-cases/step-fixtures/{name}");
        {
            let ex = parse(&std::fs::read_to_string(&p).unwrap())
                .unwrap()
                .exchange;
            let plain = imported(&ex);
            let imp = imported_as_surfaces(&ex);
            assert_eq!(imp.read.bodies.len(), plain.read.bodies.len(), "{p:?}");
            for body in &imp.read.bodies {
                let was = plain.unbuilt.iter().find(|u| u.entity == body.entity);
                let now = imp.built.iter().find(|b| b.entity == body.entity);
                let Some(was) = was else {
                    let a = plain
                        .built
                        .iter()
                        .find(|b| b.entity == body.entity)
                        .unwrap();
                    let b = now.unwrap();
                    assert!(b.surfaces.is_none(), "{p:?}");
                    assert_eq!(counts(a), counts(b), "{p:?}");
                    continue;
                };
                let Some(now) = now else {
                    let still = imp.unbuilt.iter().find(|u| u.entity == body.entity);
                    assert_eq!(still, Some(was), "{p:?}");
                    continue;
                };
                sheets += 1;
                assert_eq!(now.kind, scx_step::SolidOrSheet::Sheet, "{p:?}");
                let s = now.surfaces.as_ref().unwrap();
                assert_eq!(s.refused, was.why, "{p:?}");
                assert_eq!(s.retries, 0, "{p:?}");
                let mut file: Vec<u64> = body
                    .shells
                    .iter()
                    .flat_map(|sh| sh.faces.iter().map(|f| f.entity))
                    .collect();
                file.sort_unstable();
                file.dedup();
                let mut got: Vec<u64> = now
                    .faces
                    .iter()
                    .map(|(e, _)| *e)
                    .chain(s.left_out.iter().map(|u| u.entity))
                    .collect();
                got.sort_unstable();
                assert_eq!(got, file, "{p:?}");
                assert!(!now.faces.is_empty(), "{p:?}");
                assert!(sheet_area(now) > 0.0, "{p:?}");
            }
        }
    }
    assert!(
        sheets > 0,
        "no fixture is refused any more: pick a refused one"
    );
}

/// The pin's first left-out round (PF1642 slice 2, `surface_part`): the face a solid's
/// refusal names is left out with that refusal as its cause, and the rest come in as one sheet,
/// with no retry round. `rod_doubled_edge`'s solid is refused for a face that waits on its
/// seam; that face is left out with that cause, and the faces that build alone come in. (This
/// test read `closed-spline-cylinder`, whose named face built alone, then
/// `ruled-spline-patch-reparametrised`, one face left out; both fixtures now build as their
/// solids, as the pin builds them (row PF2027 for the second), so no committed fixture shows a
/// named face that builds alone: coord test-gaps.)
#[test]
fn the_face_a_solids_refusal_names_is_left_out_with_that_refusal() {
    let p = "../scx-difftest/tests/data/pin-cases/step-fixtures/rod_doubled_edge.step";
    let ex = parse(&std::fs::read_to_string(p).unwrap())
        .unwrap()
        .exchange;
    let plain = imported(&ex);
    let why = plain.unbuilt[0].why.clone();
    let BuildError::Pending { entity, .. } = why else {
        panic!("{why:?}")
    };
    let imp = imported_as_surfaces(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let s = imp.built[0].surfaces.as_ref().unwrap();
    assert_eq!(s.retries, 0);
    let face = imp.read.bodies[0]
        .shells
        .iter()
        .flat_map(|sh| &sh.faces)
        .find(|f| f.entity == entity || f.surface == entity)
        .unwrap()
        .entity;
    let named = s.left_out.iter().find(|u| u.entity == face);
    assert_eq!(named.map(|u| &u.why), Some(&why), "{:?}", s.left_out);
    assert!(!imp.built[0].faces.is_empty());
}

/// `closed-spline-cylinder`: a cylinder of radius 1 and height 2 whose two walls are the halves
/// of a closed rational B-spline circle at each end (bounded, not periodic), the second half of
/// each running from its parameter 3 across the curve's joint to 1. The sliver pass read that
/// half as the one interval between its feet, [1, 3], the first half, so each disc's two edges
/// lay on one arc and the disc was taken for a sliver; the walls then wound round with no seam
/// and the solid was refused. An edge across a closed curve's joint is not read as a sliver's
/// side: the solid, 2π mm³, as the pin builds it.
#[test]
fn the_closed_spline_cylinder_is_its_cylinder() {
    let p = "../scx-difftest/tests/data/pin-cases/step-fixtures/closed-spline-cylinder.step";
    let ex = parse(&std::fs::read_to_string(p).unwrap())
        .unwrap()
        .exchange;
    let imp = imported(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let [b] = imp.built.as_slice() else {
        panic!("{} bodies", imp.built.len())
    };
    assert_eq!(b.kind, scx_step::SolidOrSheet::Solid);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert_eq!(counts(b), [2, 2, 4, 6, 4]);
    let v = volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 2.0 * PI).abs() < 1e-9, "{v}");
}

/// `ruled-spline-patch-reparametrised`: a 40 x 10 block whose top is ruled (degree 1 across)
/// between two cubic splines at y = 0 and y = 10 with the same x control points, on a plane
/// floor at z = 0 and four plane walls. It builds as its solid, as the pin builds it (it was
/// refused at its edge gap at the zone, which ran on to the budget: row PF2027). Its volume is
/// the top's integral `10 * int (z0(v) + z1(v)) / 2 * x'(v) dv`, per knot span a polynomial
/// of degree 5, so 5-point Gauss on each span is exact: 3200.2015873820897.
#[test]
fn the_ruled_spline_patch_block_is_its_solid() {
    let p =
        "../scx-difftest/tests/data/pin-cases/step-fixtures/ruled-spline-patch-reparametrised.step";
    let ex = parse(&std::fs::read_to_string(p).unwrap())
        .unwrap()
        .exchange;
    let imp = imported(&ex);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let [b] = imp.built.as_slice() else {
        panic!("{} bodies", imp.built.len())
    };
    assert_eq!(b.kind, scx_step::SolidOrSheet::Solid);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert_eq!(b.body.faces().len(), 6);
    let v = vol(b);
    assert!((v - 3_200.201_587_382_09).abs() < 1e-7, "{v}");
}

/// The file's one body built from `text`, with no findings ([`built`]).
fn built_text(text: &str) -> Built {
    built(&parse(text).unwrap().exchange)
}

/// The pin's `pin_end`: the volume and area of a spindle torus's pin end (major `R`, minor
/// `r`) over z >= 0 (the tube meets the axis at z = c = sqrt(r^2 - R^2)). With
/// s = sqrt(r^2 - z^2) and S(a) = (a sqrt(r^2 - a^2) + r^2 asin(a / r)) / 2:
/// V = pi (R^2 c + r^2 c - c^3 / 3 + 2 R S(c)) + 4 pi R (S(r) - S(c));
/// area 2 pi r (R acos(-R / r) + c).
fn pin_end(major: f64, r: f64) -> (f64, f64) {
    let c = (r * r - major * major).sqrt();
    let s = |a: f64| 0.5 * (a * (r * r - a * a).max(0.0).sqrt() + r * r * fmath::asin(a / r));
    let volume = PI * (major * major * c + r * r * c - c * c * c / 3.0 + 2.0 * major * s(c))
        + 4.0 * PI * major * (s(r) - s(c));
    (volume, 2.0 * PI * r * (major * fmath::acos(-major / r) + c))
}

/// Row `PF1776`, the pin's `nearly_round_spindle_torus_pin_end_in_halves_imports_whole`
/// (SolidCraft's `step_spindle_torus_pin_end`): a spindle torus pin end (major 0.005, minor
/// 0.345) on a cylinder of radius 0.35 from z = -2, its apple's part in two halves between the
/// meridians at u = 0 and pi, which meet at an apex vertex written at the tube's top,
/// z = 0.345: 3.6e-5 mm above the pole, in a file of uncertainty 1e-5 mm. One closed body;
/// volume and area as [`pin_end`] with the cylinder and its disc.
#[test]
fn a_nearly_round_spindle_pin_end_in_halves_imports_whole() {
    let b = built_text(include_str!("data/spindle_pin_end_in_halves.step"));
    let (major, minor) = (0.005, 0.345);
    let outer = major + minor;
    let (v, a) = pin_end(major, minor);
    let (v, a) = (
        v + 2.0 * PI * outer * outer,
        a + 4.0 * PI * outer + PI * outer * outer,
    );
    assert_eq!(b.body.regions().len(), 2);
    near(vol(&b), v);
    near(sheet_area(&b), a);
}

/// The work a file's import takes, and what it gives.
fn worked(text: &str) -> (Import, u64) {
    let ex = parse(text).unwrap().exchange;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let got = import(&ex, &ReadOptions::default(), &mut plain.cx(&doc)).unwrap();
    (got, plain.charged())
}

/// The one body of the file `broken` is refused, its shell's sign undecided, for at most `times` the
/// work of the file `whole`, which builds.
fn undecided_in_little_work(whole: &str, broken: &str, times: u64) {
    let (got, sound) = worked(whole);
    assert_eq!(got.built.len(), 1);
    let (got, spent) = worked(broken);
    assert!(got.built.is_empty());
    let [unbuilt] = &got.unbuilt[..] else {
        panic!("one body, refused: {:?}", got.unbuilt);
    };
    assert!(
        matches!(
            unbuilt.why,
            BuildError::Mass {
                cause: MassError::Unsupported(MassUnsupported::SignUndecided { .. }),
                ..
            }
        ),
        "{:?}",
        unbuilt.why
    );
    assert!(spent <= times * sound, "{spent} against {sound}");
}

/// [`a_nearly_round_spindle_pin_end_in_halves_imports_whole`]'s file with one number changed, as
/// a fuzz run changed it: a vertex pi mm off its edges, on a pin 0.35 mm in radius. The gap there
/// may hold more than the pin's whole volume, so no refinement decides the shell's sign, and
/// the import says so at once (it refined to the cap of 131,072 cells: 21.7 million units, 25 s).
#[test]
fn a_vertex_far_off_its_edges_leaves_the_sign_undecided_in_little_work() {
    let whole = include_str!("data/spindle_pin_end_in_halves.step");
    let vertex = "(0.3500000000000000,0.,0.)";
    assert_eq!(whole.matches(vertex).count(), 1);
    let moved = whole.replace(vertex, "(0.3500000000000000,3.141592653589793,0.)");
    undecided_in_little_work(whole, &moved, 3);
}

/// The two sheets of [`bowed_sheets`] laid on one another: they bound nothing. The enclosure closes in
/// on zero and never leaves it; the import stops once it is thinner than the resolution, not at the
/// cell cap. (A torus patch and the rest of the torus stood here, one number changed, while both faces
/// were read as the patch: row PF9043.)
#[test]
fn a_shell_folded_onto_itself_leaves_the_sign_undecided_in_little_work() {
    undecided_in_little_work(&bowed_sheets(1e-5), &bowed_sheets(0.0), 1);
}

/// Row PF9165: under Sample too that shell is refused by name, its sign undecided, where it came in
/// as a solid of no volume with nothing found; so are two flat nets on each other. The same two sheets
/// stood apart are built with their volume, `2 h (10 / 3)^2`, thinner than the resolution or not, the
/// file's shell facing in or out, and a solid 0.01 mm thick at its middle is as good as any.
#[test]
fn two_sheets_on_each_other_are_no_solid_under_sample() {
    use scx_num::cert::Proofs;
    let under = |text: &str, proofs| {
        let ex = parse(text).unwrap().exchange;
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        import(&ex, &ReadOptions::default(), &mut cx).unwrap()
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let got = under(&bowed_sheets(0.0), proofs);
        assert!(got.built.is_empty(), "{proofs:?}");
        assert!(
            matches!(
                &got.unbuilt[..],
                [scx_step::Unbuilt {
                    why: BuildError::Mass {
                        cause: MassError::Unsupported(MassUnsupported::SignUndecided { .. }),
                        ..
                    },
                    ..
                }]
            ),
            "{proofs:?}: {:?}",
            got.unbuilt
        );
        for h in [2e-6, 1e-5, 5e-3, -2e-6, -1e-5, -5e-3] {
            let got = under(&bowed_sheets(h), proofs);
            assert!(got.unbuilt.is_empty(), "{h} {proofs:?}: {:?}", got.unbuilt);
            let (v, got) = (
                2.0 * h.abs() * (SQUARE / 3.0) * (SQUARE / 3.0),
                vol(&got.built[0]),
            );
            assert!(
                (got - v).abs() <= 1e-6 * v,
                "{h} {proofs:?}: {got} against {v}"
            );
        }
    }
}

/// Two bowed sheets over one square of side [`SQUARE`], `2 h` apart at their middle control point: the
/// torus file's header, product and representation, its two faces replaced by them.
fn bowed_sheets(h: f64) -> String {
    let (l, dome) = (SQUARE, 1.5);
    let corners = [(0.0, 0.0), (l, 0.0), (l, l), (0.0, l)];
    let mut t = String::new();
    for (i, (x, y)) in corners.into_iter().enumerate() {
        let (dx, dy) = [(1., 0.), (0., 1.), (-1., 0.), (0., -1.)][i];
        writeln!(
            t,
            "#{}=CARTESIAN_POINT('',({},{},0.));#{}=VERTEX_POINT('',#{});\
             #{}=DIRECTION('',({},{},0.));#{}=VECTOR('',#{},1.);#{}=LINE('',#{},#{});\
             #{}=EDGE_CURVE('',#{},#{},#{},.T.);",
            100 + i,
            real(x),
            real(y),
            110 + i,
            100 + i,
            120 + i,
            real(dx),
            real(dy),
            130 + i,
            120 + i,
            140 + i,
            100 + i,
            130 + i,
            150 + i,
            110 + i,
            110 + (i + 1) % 4,
            140 + i,
        )
        .unwrap();
    }
    for (up, at) in [(true, 200), (false, 300)] {
        for (i, x) in [0.0, l / 2.0, l].into_iter().enumerate() {
            for (j, y) in [0.0, l / 2.0, l].into_iter().enumerate() {
                let z = match (i, j) {
                    (1, 1) if up => dome + h,
                    (1, 1) => dome - h,
                    _ => 0.0,
                };
                let id = at + 3 * i + j;
                let p = [x, y, z].map(real).join(",");
                writeln!(t, "#{id}=CARTESIAN_POINT('',({p}));").unwrap();
            }
        }
        let net = [0, 3, 6]
            .map(|k| format!("(#{},#{},#{})", at + k, at + k + 1, at + k + 2))
            .join(",");
        for k in 0..4 {
            let edge = if up { 150 + k } else { 153 - k };
            let id = at + 20 + k;
            writeln!(t, "#{id}=ORIENTED_EDGE('',*,*,#{edge},{});", b(up)).unwrap();
        }
        writeln!(
            t,
            "#{}=B_SPLINE_SURFACE_WITH_KNOTS('',2,2,({net}),.UNSPECIFIED.,.F.,.F.,.F.,\
             (3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.);\
             #{}=EDGE_LOOP('',(#{},#{},#{},#{}));#{}=FACE_BOUND('',#{},.T.);\
             #{}=ADVANCED_FACE('',(#{}),#{},{});",
            at + 30,
            at + 31,
            at + 20,
            at + 21,
            at + 22,
            at + 23,
            at + 32,
            at + 31,
            at + 33,
            at + 32,
            at + 30,
            b(up),
        )
        .unwrap();
    }
    let whole = include_str!("data/b19_torus_patch_and_rest.step");
    let (head, rest) = whole.split_once("#20=").unwrap();
    let (_, tail) = rest.split_once("#78=").unwrap();
    let tail = tail.replacen("(#77,#66)", "(#233,#333)", 1);
    format!("{head}{t}#78={tail}")
}

/// The side of [`bowed_sheets`]' square, mm.
const SQUARE: f64 = 10.0;

/// The other side of [`a_shell_folded_onto_itself_leaves_the_sign_undecided_in_little_work`]: two
/// bowed sheets over one 10 mm square, `2 h` apart at their middle control point, bound a true
/// solid of `2 h (10 / 3)^2` mm3. At these heights that is less than the resolution times a sixth
/// of the area, 3.3e-4, and the enclosure still decides its sign: it is built, not refused as thin.
#[test]
fn a_true_solid_thinner_than_the_resolution_is_built() {
    for h in [2e-6, 5e-6, 1e-5] {
        let body = built_text(&bowed_sheets(h));
        let v = 2.0 * h * (SQUARE / 3.0) * (SQUARE / 3.0);
        assert!(v < 1e-5 * sheet_area(&body) / 6.0, "thin: {v}");
        let got = vol(&body);
        assert!((got - v).abs() <= 1e-6 * v, "{got} against {v}");
    }
}
