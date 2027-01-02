// Written for solidcorex. Apache-2.0.
//! PF9043: a ring written as a patch and the rest round it, the edges they share a little off it.
//! The rest is the outside of its loops. Read as the patch turned over, the solid had both faces on
//! the patch and next to no volume. A body here is the whole ring (`2 pi^2 R r^2`), or it is refused
//! by name. Every file is written here from plain numbers: each edge is the circle through its
//! two corners, which lie on the surface, and a middle point set off it by the gap.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_step::write::{Body as WriteBody, WriteOptions, write_bodies};
use scx_step::{
    Blocked, BuildError, GapKind, Import, Note, ReadOptions, SolidOrSheet, Waits, import,
};

const FIXTURE: &str = include_str!("data/b19_torus_patch_and_rest.step");

/// The `(u, v)` box of a patch, in degrees: `[u0, u1, v0, v1]`.
type Patch = [f64; 4];

/// A patch clear of both seams of its surface.
const CLEAR: Patch = [20.0, 80.0, 20.0, 80.0];

/// The entities of a STEP file, its lengths written in `unit` millimetres.
struct File {
    data: String,
    last: usize,
    unit: f64,
    /// The uncertainty it states, mm.
    uncertainty: f64,
    /// The angle every point and direction written is turned by, about an axis askew to all three.
    lean: f64,
    /// Added to every point written, once turned.
    shift: Vec3,
}

/// An edge's entity, and whether a loop runs it the way it is written.
type Use = (usize, bool);

impl File {
    fn new(unit: f64) -> Self {
        Self {
            data: String::new(),
            last: 100,
            unit,
            uncertainty: 1e-6,
            lean: 0.0,
            shift: Vec3::new(0.0, 0.0, 0.0),
        }
    }

    /// `v` turned by the file's lean.
    fn leant(&self, v: Vec3) -> Vec3 {
        if self.lean == 0.0 {
            return v;
        }
        let (s, c) = fmath::sin_cos(self.lean);
        let k = Vec3::new(1.0, 2.0, 3.0) * (1.0 / 14.0_f64.sqrt());
        v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    }

    fn add(&mut self, entity: &str) -> usize {
        self.last += 1;
        writeln!(self.data, "#{}={entity};", self.last).unwrap();
        self.last
    }

    fn point(&mut self, p: Vec3) -> usize {
        let p = (self.leant(p) + self.shift) * (1.0 / self.unit);
        self.add(&format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p.x, p.y, p.z
        ))
    }

    /// A length as the file writes it.
    fn length(&self, mm: f64) -> String {
        format!("{:?}", mm / self.unit)
    }

    fn axes(&mut self, at: Vec3, z: Vec3, x: Vec3) -> usize {
        let at = self.point(at);
        let [z, x] = [z, x]
            .map(|d| self.leant(d))
            .map(|d| self.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z)));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{at},#{z},#{x})"))
    }

    /// The edge from `a` to `b` on the circle through `a`, `m` and `b`, between the vertices `ends`.
    fn edge(&mut self, ends: [usize; 2], [a, m, b]: [Vec3; 3]) -> usize {
        let (u, v) = (m - a, b - a);
        let n = u.cross(v);
        let to_centre = (n.cross(u) * v.dot(v) + v.cross(n) * u.dot(u)) * (1.0 / (2.0 * n.dot(n)));
        let radius = to_centre.length();
        let axes = self.axes(
            a + to_centre,
            n * (1.0 / n.length()),
            to_centre * (-1.0 / radius),
        );
        let radius = self.length(radius);
        let circle = self.add(&format!("CIRCLE('',#{axes},{radius})"));
        self.add(&format!(
            "EDGE_CURVE('',#{},#{},#{circle},.T.)",
            ends[0], ends[1]
        ))
    }

    /// A bound that runs `uses`, or written backwards with the bound's flag turned.
    fn bound(&mut self, uses: &[Use], backwards: bool) -> usize {
        let uses = if backwards {
            turned(uses)
        } else {
            uses.to_vec()
        };
        let run: Vec<usize> = uses
            .iter()
            .map(|&(e, way)| self.add(&format!("ORIENTED_EDGE('',*,*,#{e},{})", flag(way))))
            .collect();
        let l = self.add(&format!("EDGE_LOOP('',{})", list(&run)));
        self.add(&format!("FACE_OUTER_BOUND('',#{l},{})", flag(!backwards)))
    }

    /// A face on `surface`, looking the way its normal does or, where not `same`, the other.
    fn face(&mut self, bounds: &[usize], surface: usize, same: bool) -> usize {
        self.add(&format!(
            "ADVANCED_FACE('',{},#{surface},{})",
            list(bounds),
            flag(same)
        ))
    }

    /// The circle of `radius` round the axis at height `h`, from the x axis round to it again.
    fn rim(&mut self, radius: f64, h: f64) -> usize {
        self.rim_from(radius, h).0
    }

    /// [`Self::rim`], and the vertex it starts at.
    fn rim_from(&mut self, radius: f64, h: f64) -> (usize, usize) {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let at = self.axes(z * h, z, x);
        let p = self.point(x * radius + z * h);
        let v = self.add(&format!("VERTEX_POINT('',#{p})"));
        let radius = self.length(radius);
        let circle = self.add(&format!("CIRCLE('',#{at},{radius})"));
        let edge = self.add(&format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"));
        (edge, v)
    }

    /// The layer over height 0 between a round surface `h` above it and the same one `h` below,
    /// `kind` their entity after its name and axes. Each of `rims` is a circle both go through, and
    /// the way the upper face runs it.
    fn layer(mut self, h: f64, kind: [&str; 2], rims: &[(f64, bool)]) -> String {
        let rims: Vec<Use> = rims
            .iter()
            .map(|&(r, way)| (self.rim(r, 0.0), way))
            .collect();
        let faces = [(h, true), (-h, false)].map(|(z, up)| {
            let z = Vec3::new(0.0, 0.0, z);
            let at = self.axes(z, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let [name, radii] = kind;
            let surface = self.add(&format!("{name}('',#{at},{radii})"));
            let bounds: Vec<usize> = rims
                .iter()
                .map(|&(e, way)| {
                    let l = self.add(&format!("ORIENTED_EDGE('',*,*,#{e},{})", flag(way == up)));
                    let l = self.add(&format!("EDGE_LOOP('',(#{l}))"));
                    self.add(&format!("FACE_BOUND('',#{l},.T.)"))
                })
                .collect();
            self.add(&format!(
                "ADVANCED_FACE('',{},#{surface},{})",
                list(&bounds),
                flag(up)
            ))
        });
        self.solid(&faces)
    }

    /// The edges of `patch` on the surface `on` (its point and its unit normal at two angles),
    /// anticlockwise, each `off` it in the middle.
    fn patch(&mut self, on: &dyn Fn(f64, f64) -> (Vec3, Vec3), patch: Patch, off: f64) -> Vec<Use> {
        let [u0, u1, v0, v1] = patch.map(f64::to_radians);
        let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)].map(|(u, v)| on(u, v).0);
        let middles = [(u, v0), (u1, v), (u, v1), (u0, v)].map(|(u, v)| {
            let (p, n) = on(u, v);
            p + n * off
        });
        let at = corners.map(|p| {
            let p = self.point(p);
            self.add(&format!("VERTEX_POINT('',#{p})"))
        });
        (0..4)
            .map(|i| {
                let j = (i + 1) % 4;
                let through = [corners[i], middles[i], corners[j]];
                (self.edge([at[i], at[j]], through), true)
            })
            .collect()
    }

    /// The file, its one solid bounded by `faces`.
    fn solid(self, faces: &[usize]) -> String {
        self.hollow(faces, None)
    }

    /// The solid of `faces` with the hollow of other faces in it, their shell used as written or the
    /// other way round.
    fn hollow(mut self, faces: &[usize], hollow: Option<(&[usize], bool)>) -> String {
        let shell = self.add(&format!("CLOSED_SHELL('',{})", list(faces)));
        let solid = if let Some((faces, way)) = hollow {
            let inner = self.add(&format!("CLOSED_SHELL('',{})", list(faces)));
            let way = flag(way);
            let inner = self.add(&format!("ORIENTED_CLOSED_SHELL('',*,#{inner},{way})"));
            self.add(&format!("BREP_WITH_VOIDS('T',#{shell},(#{inner}))"))
        } else {
            self.add(&format!("MANIFOLD_SOLID_BREP('T',#{shell})"))
        };
        let unit = if self.unit == 1.0 {
            "#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));".to_owned()
        } else {
            format!(
                "#5=(CONVERSION_BASED_UNIT('INCH',#90)LENGTH_UNIT()NAMED_UNIT(#91));
#90=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({:?}),#92);
#91=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#92=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));",
                self.unit
            )
        };
        format!(
            "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP214E3'));
ENDSEC;
DATA;
#1=APPLICATION_CONTEXT('mechanical design');
#2=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1);
#3=PRODUCT_CONTEXT('',#1,'mechanical');
#4=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
{unit}
#6=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#7=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#8=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#5,'distance_accuracy_value','');
#9=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8))GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6,#7))REPRESENTATION_CONTEXT('',''));
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=DIRECTION('',(0.,0.,1.));
#12=DIRECTION('',(1.,0.,0.));
#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);
#14=PRODUCT('part','part','',(#3));
#15=PRODUCT_DEFINITION_FORMATION('','',#14);
#16=PRODUCT_DEFINITION('design','',#15,#4);
#17=PRODUCT_DEFINITION_SHAPE('','',#16);
#18=ADVANCED_BREP_SHAPE_REPRESENTATION('part',(#{solid},#13),#9);
#19=SHAPE_DEFINITION_REPRESENTATION(#17,#18);
{}ENDSEC;
END-ISO-10303-21;
",
            self.length(self.uncertainty),
            self.data
        )
    }
}

fn flag(on: bool) -> &'static str {
    if on { ".T." } else { ".F." }
}

fn list(ids: &[usize]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    format!("({})", ids.join(","))
}

fn turned(uses: &[Use]) -> Vec<Use> {
    uses.iter().rev().map(|&(e, way)| (e, !way)).collect()
}

/// A direction square to the axis at angle `u`.
fn about(u: f64) -> Vec3 {
    let (s, c) = fmath::sin_cos(u);
    Vec3::new(c, s, 0.0)
}

/// A ring as patches and the rest round them.
struct Ring<'a> {
    major: f64,
    minor: f64,
    patches: &'a [Patch],
    /// How far each edge's middle lies off the ring, outwards.
    off: f64,
    /// The angle the patches' own torus starts at; the rest's starts at 0.
    starts: f64,
    /// Whether every loop is written backwards, its bound's flag turned.
    backwards: bool,
    /// The file's unit in millimetres.
    unit: f64,
    /// Whether each face lies on a rational spline of the ring.
    spline: bool,
    /// Whether the faces look against their torus's normal: a spindle torus's lemon, which that points
    /// into.
    against: bool,
    /// The angle the whole file is turned by ([`File::lean`]).
    lean: f64,
    /// Added to every point written.
    shift: Vec3,
}

const RING: Ring<'static> = Ring {
    major: 12.0,
    minor: 2.0,
    patches: &[CLEAR],
    off: 1e-3,
    starts: 0.0,
    backwards: false,
    unit: 1.0,
    spline: false,
    against: false,
    lean: 0.0,
    shift: Vec3::new(0.0, 0.0, 0.0),
};

impl Ring<'_> {
    fn volume(&self) -> f64 {
        2.0 * PI * PI * self.major * self.minor * self.minor
    }

    /// The ring's point at the angles `u` and `v`, and its unit normal there.
    fn on(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (s, c) = fmath::sin_cos(v);
        let n = about(u) * c + Vec3::new(0.0, 0.0, s);
        (about(u) * self.major + n * self.minor, n)
    }

    fn surface(&self, file: &mut File, start: f64) -> usize {
        let start = start.to_radians();
        if !self.spline {
            let at = file.axes(
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                about(start),
            );
            let [major, minor] = [self.major, self.minor].map(|r| file.length(r));
            return file.add(&format!("TOROIDAL_SURFACE('',#{at},{major},{minor})"));
        }
        // Nine points round each circle: its quarter points and the corners of its square.
        let round: Vec<(Vec3, f64)> = (0..9)
            .map(|k| {
                let (reach, weight) = if k % 2 == 0 {
                    (1.0, 1.0)
                } else {
                    (2.0_f64.sqrt(), FRAC_1_SQRT_2)
                };
                (about(f64::from(k % 8) * TAU / 8.0) * reach, weight)
            })
            .collect();
        let (x, y) = (about(start), about(start + 0.5 * PI));
        let (mut rows, mut weights) = (Vec::new(), Vec::new());
        for (a, wa) in &round {
            let out = x * a.x + y * a.y;
            let row: Vec<usize> = round
                .iter()
                .map(|(t, _)| {
                    let up = Vec3::new(0.0, 0.0, self.minor * t.y);
                    file.point(out * (self.major + self.minor * t.x) + up)
                })
                .collect();
            rows.push(list(&row));
            let row: Vec<String> = round.iter().map(|(_, w)| format!("{:?}", wa * w)).collect();
            weights.push(format!("({})", row.join(",")));
        }
        let knots = "(3,2,2,2,3),(3,2,2,2,3),(0.,1.,2.,3.,4.),(0.,1.,2.,3.,4.),.UNSPECIFIED.";
        file.add(&format!(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.T.,.T.,.F.)B_SPLINE_SURFACE_WITH_KNOTS({knots})GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
            rows.join(","),
            weights.join(",")
        ))
    }

    fn text(&self) -> String {
        let mut file = File {
            lean: self.lean,
            shift: self.shift,
            ..File::new(self.unit)
        };
        let on = |u: f64, v: f64| self.on(u, v);
        let (own, rest) = (
            self.surface(&mut file, self.starts),
            self.surface(&mut file, 0.0),
        );
        let (mut faces, mut holes) = (Vec::new(), Vec::new());
        for &p in self.patches {
            let edges = file.patch(&on, p, self.off);
            let (patch, hole) = if self.against {
                (turned(&edges), edges)
            } else {
                (edges.clone(), turned(&edges))
            };
            let bound = file.bound(&patch, self.backwards);
            faces.push(file.face(&[bound], own, !self.against));
            holes.push(file.bound(&hole, self.backwards));
        }
        faces.push(file.face(&holes, rest, !self.against));
        file.solid(&faces)
    }
}

fn read(text: &str, proofs: Proofs) -> Import {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ex = scx_p21::parse(text).unwrap().exchange;
    import(&ex, &ReadOptions::default(), &mut cx).unwrap()
}

/// `text` reads to one sound solid of `faces` faces and `truth` mm3, in either mode.
fn whole(what: &str, text: &str, faces: usize, truth: f64) {
    for (proofs, open) in read_right(what, text, faces, truth, 1e-6 * truth) {
        assert!(open.is_empty(), "{what} {proofs:?}: {open:?}");
    }
}

/// [`whole`] with the volume within `slack` mm3, and what the check leaves undecided in each mode.
fn read_right(
    what: &str,
    text: &str,
    faces: usize,
    truth: f64,
    slack: f64,
) -> Vec<(Proofs, Vec<Undecided>)> {
    let mut left = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let imp = read(text, proofs);
        assert!(
            imp.unbuilt.is_empty(),
            "{what} {proofs:?}: {}",
            imp.unbuilt[0].why
        );
        let [b] = &imp.built[..] else {
            panic!("{what} {proofs:?}: {} bodies", imp.built.len());
        };
        assert_eq!(b.kind, SolidOrSheet::Solid, "{what} {proofs:?}");
        assert_eq!(b.body.faces().len(), faces, "{what} {proofs:?}");
        let found = &b.findings.list;
        assert!(found.is_empty(), "{what} {proofs:?}: {found:?}");
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let check = scx_check::check(&b.body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(check.list.is_empty(), "{what} {proofs:?}: {check:?}");
        left.push((proofs, check.undecided));
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        let mut budget = cx.budget();
        let v = volume(&b.body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
        // Both faces lie on one surface and part it along one curve, so where that curve lies takes
        // nothing from the volume.
        assert!(
            (v.value - truth).abs() <= slack,
            "{what} {proofs:?}: {} for {truth}",
            v.value
        );
    }
    left
}

#[test]
fn a_patch_and_the_rest_are_the_whole_ring_however_far_their_edges_lie_off_it() {
    for off in [0.0, 1e-6, 1e-4, 1e-3, -1e-3, 5e-3] {
        let ring = Ring { off, ..RING };
        whole(&format!("{off} off"), &ring.text(), 2, ring.volume());
    }
}

/// Over the seam round the axis, the one round the tube and both, on the hole's side, and two
/// patches with the rest round them both.
#[test]
fn the_rest_of_a_ring_is_read_wherever_the_patches_lie() {
    let places: [(&str, &[Patch]); 5] = [
        ("over u = 0", &[[-30.0, 40.0, 20.0, 80.0]]),
        ("over v = 0", &[[20.0, 80.0, -40.0, 50.0]]),
        ("over both", &[[-30.0, 40.0, -40.0, 50.0]]),
        ("in the hole", &[[100.0, 190.0, 130.0, 230.0]]),
        (
            "two",
            &[[-30.0, 40.0, 20.0, 80.0], [100.0, 200.0, -40.0, 60.0]],
        ),
    ];
    for (what, patches) in places {
        let ring = Ring { patches, ..RING };
        whole(what, &ring.text(), patches.len() + 1, ring.volume());
    }
}

/// Loops written backwards under a turned flag, the patch's torus started elsewhere than the
/// rest's, a file in inches, a ring with next to no hole, and the ring as a rational spline.
#[test]
fn the_rest_of_a_ring_is_read_however_it_is_written() {
    let written = [
        (
            "backwards",
            Ring {
                backwards: true,
                ..RING
            },
        ),
        (
            "started apart",
            Ring {
                starts: 50.0,
                ..RING
            },
        ),
        ("in inches", Ring { unit: 25.4, ..RING }),
        (
            "fat",
            Ring {
                minor: 11.9,
                ..RING
            },
        ),
        (
            "a spline",
            Ring {
                spline: true,
                ..RING
            },
        ),
    ];
    for (what, ring) in written {
        whole(what, &ring.text(), 2, ring.volume());
    }
}

/// A ball in the same two faces: its rest is found another way (`sphere_outside`).
#[test]
fn a_patch_and_the_rest_of_a_ball_are_the_whole_ball() {
    let on = |u: f64, v: f64| {
        let (s, c) = fmath::sin_cos(v);
        let n = about(u) * c + Vec3::new(0.0, 0.0, s);
        (n * 5.0, n)
    };
    for (what, patch) in [("clear", CLEAR), ("over u = 0", [-30.0, 40.0, -20.0, 50.0])] {
        let mut file = File::new(1.0);
        let at = file.axes(
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            about(0.0),
        );
        let ball = file.add(&format!("SPHERICAL_SURFACE('',#{at},5.)"));
        let edges = file.patch(&on, patch, 1e-3);
        let [own, rest] = [edges.clone(), turned(&edges)].map(|l| {
            let bound = file.bound(&l, false);
            file.face(&[bound], ball, true)
        });
        whole(what, &file.solid(&[own, rest]), 2, 500.0 * PI / 3.0);
    }
}

/// The committed file with one number changed, each of which came in as a solid of 1e-4 mm3 or
/// less, or with its shell's sign undecided: a point of the edge #44 0.1 off the edge's plane, and
/// one of #34's 1e-4 off.
#[test]
fn a_ring_with_a_damaged_edge_is_still_the_whole_ring() {
    let changes = [
        ("(14.099182298059022,0.0,", "(14.099182298059022,0.1,"),
        (
            "#24=CARTESIAN_POINT('',(10.169122840865345,",
            "#24=CARTESIAN_POINT('',(10.169222840865345,",
        ),
    ];
    for (from, to) in changes {
        assert_eq!(FIXTURE.matches(from).count(), 1);
        whole(to, &FIXTURE.replace(from, to), 2, RING.volume());
    }
}

/// The rest with its `same_sense` turned is the patch again, looking the other way: the two faces
/// lie on each other. Refused by the edge they share, in either mode; under Sample it came in as
/// a solid of 2e-13 mm3.
#[test]
fn a_ring_whose_rest_is_the_patch_again_is_refused_by_name() {
    let (from, to) = ("(#76),#70,.T.)", "(#76),#70,.F.)");
    assert_eq!(FIXTURE.matches(from).count(), 1);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let imp = read(&FIXTURE.replace(from, to), proofs);
        assert!(imp.built.is_empty(), "{proofs:?}");
        assert_eq!(imp.unbuilt[0].why.name(), "step_folded_faces", "{proofs:?}");
    }
}

/// The volume of a spindle torus's apple, or of its lemon: discs of radius `s + R` or `s - R` between
/// the poles, `s = sqrt(r^2 - z^2)`, and past them, on the apple, the rings between `R - s` and
/// `R + s`.
fn spindle_volume(major: f64, minor: f64, lemon: bool) -> f64 {
    let (rr, tt) = (major * major, minor * minor);
    let c = (tt - rr).sqrt();
    // The integral of s from 0 to a.
    let under =
        |a: f64| 0.5 * (a * (tt - a * a).max(0.0).sqrt() + tt * fmath::asin((a / minor).min(1.0)));
    let side = if lemon { -major } else { major };
    let discs = 2.0 * PI * (rr * c + tt * c - c * c * c / 3.0 + 2.0 * side * under(c));
    if lemon {
        discs
    } else {
        discs + 8.0 * PI * major * (under(minor) - under(c))
    }
}

/// A patch of the lemon of a spindle torus of radii 3 and 5.
const INNER: Patch = [20.0, 80.0, 150.0, 200.0];

/// A spindle torus of radii 3 and 5 as a patch and the rest of its apple.
const SPINDLE: Ring<'static> = Ring {
    major: 3.0,
    minor: 5.0,
    patches: &[[20.0, 80.0, -20.0, 50.0]],
    off: 0.0,
    ..RING
};

/// On a spindle torus, its tube wider than its ring, the rest round a patch is the rest of the apple
/// or the lemon the patch is on: exact edges or not, over the seam or most of the way round, whatever
/// the radii, and where the two faces' own tori start apart. It was refused as folded.
#[test]
fn a_spindle_torus_as_a_patch_and_the_rest_is_the_whole_apple_or_lemon() {
    let seam: &[Patch] = &[[-30.0, 40.0, -20.0, 50.0]];
    let wide: &[Patch] = &[[10.0, 340.0, -100.0, 100.0]];
    for (major, minor, off, patches, against) in [
        (3.0, 5.0, 0.0, SPINDLE.patches, false),
        (3.0, 5.0, 1e-3, SPINDLE.patches, false),
        (2.7, 4.3, 0.0, SPINDLE.patches, false),
        (1.1, 7.9, 0.0, SPINDLE.patches, false),
        (3.0, 5.0, 0.0, seam, false),
        (3.0, 5.0, 0.0, wide, false),
        (3.0, 5.0, 0.0, &[INNER], true),
    ] {
        let spindle = Ring {
            major,
            minor,
            off,
            patches,
            against,
            ..RING
        };
        let truth = spindle_volume(major, minor, against);
        let what = format!("{major} {minor} {off} {patches:?}");
        whole(&what, &spindle.text(), 2, truth);
    }
    let apart = Ring {
        starts: 37.0,
        ..SPINDLE
    };
    // Prove leaves the crossings of two splines of one apple undecided.
    read_right(
        "apart",
        &apart.text(),
        2,
        spindle_volume(3.0, 5.0, false),
        1e-3,
    );
}

/// The same apple and lemon 1,000 and 100,000 mm out, across the axis, along it, and turned askew.
/// Sample built a solid of no volume from the first and said nothing; Prove refused it. The splines'
/// poles are one point each at every distance: written as they round out there, they were rings of
/// 1e-11 mm, no pole for the reader and a flaw for the check.
#[test]
fn a_spindle_torus_is_whole_however_far_from_the_origin() {
    for far in [1e3, 1e5] {
        for (shift, lean) in [
            (Vec3::new(far, 0.0, 0.0), 0.0),
            (Vec3::new(0.0, 0.0, far), 0.0),
            (Vec3::new(0.0, 0.0, far), 0.7),
            (Vec3::new(far, 0.0, 0.0), 0.7),
        ] {
            for against in [false, true] {
                let spindle = Ring {
                    patches: if against { &[INNER] } else { SPINDLE.patches },
                    against,
                    lean,
                    shift,
                    ..SPINDLE
                };
                let what = format!("{shift:?} {lean} {against}");
                whole(&what, &spindle.text(), 2, spindle_volume(3.0, 5.0, against));
            }
        }
    }
}

/// The apple's rest written the patch's way round: the two faces say they are the same side of their
/// edges, and the shell is refused by name in either mode wherever it lies, the same torus started at
/// another angle or not.
#[test]
fn a_spindle_torus_whose_rest_is_the_patch_again_is_refused_wherever_it_lies() {
    for far in [0.0, 1e3, 1e5] {
        for starts in [0.0, 37.0] {
            let spindle = Ring {
                shift: Vec3::new(far, 0.0, 0.0),
                starts,
                ..SPINDLE
            };
            let mut file = File {
                shift: spindle.shift,
                ..File::new(1.0)
            };
            let [own, rest] = [starts, 0.0].map(|t| spindle.surface(&mut file, t));
            let on = |u: f64, v: f64| spindle.on(u, v);
            let edges = file.patch(&on, spindle.patches[0], 0.0);
            let faces = [own, rest].map(|s| {
                let bound = file.bound(&edges, false);
                file.face(&[bound], s, true)
            });
            let text = file.solid(&faces);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let imp = read(&text, proofs);
                assert!(imp.built.is_empty(), "{far} {starts} {proofs:?}");
                let why = &imp.unbuilt[0].why;
                assert_eq!(why.name(), "step_folded_faces", "{far} {starts} {proofs:?}");
            }
        }
    }
}

/// Half the gap between two equal surfaces, and the uncertainty the file states: wider than the gap,
/// or as fine as any.
const LAYERS: [(f64, f64); 4] = [(0.01, 0.021), (0.01, 1e-6), (0.0005, 0.0011), (0.05, 0.101)];

/// The upper half of a ring less the same ring a little lower: two faces on one side of both their
/// edges, on two tori the file's uncertainty does not tell apart. They bound a thin sound layer. Its
/// section is the strip of the tube within `h` of its middle, `8 asin(h / 2) + 2 h sqrt(4 - h^2)`, turned
/// about an axis 12 from its own.
#[test]
fn a_thin_layer_between_two_rings_is_built_whatever_the_file_states() {
    for (h, uncertainty) in LAYERS {
        let file = File {
            uncertainty,
            ..File::new(1.0)
        };
        let tube = (4.0 - h * h).sqrt();
        let rims = [(12.0 + tube, true), (12.0 - tube, false)];
        let text = file.layer(h, ["TOROIDAL_SURFACE", "12.,2."], &rims);
        let section = 8.0 * fmath::asin(0.5 * h) + 2.0 * h * tube;
        whole(
            &format!("{h} at {uncertainty}"),
            &text,
            2,
            24.0 * PI * section,
        );
    }
}

/// The same between two balls of radius 5: the slab of the ball within `h` of its middle.
#[test]
fn a_thin_layer_between_two_balls_is_built_whatever_the_file_states() {
    for (h, uncertainty) in LAYERS {
        let file = File {
            uncertainty,
            ..File::new(1.0)
        };
        let rims = [((25.0 - h * h).sqrt(), true)];
        let text = file.layer(h, ["SPHERICAL_SURFACE", "5."], &rims);
        let truth = 2.0 * PI * h * (25.0 - h * h / 3.0);
        whole(&format!("{h} at {uncertainty}"), &text, 2, truth);
    }
}

/// Both layers a few millionths of a millimetre thick and 960,000,000 mm from the origin, where a
/// number's last digit is 2^-23: the gap between the two surfaces is over a hundred of those, more than
/// the resolution, and no distance from the origin makes the two one. Lifted along the axis, a height on
/// either face is known to half a digit, and the volume to that over the plan of both. The check leaves open whether the
/// ring layer's rims are apart, nothing else.
#[test]
fn a_thin_layer_far_from_the_origin_is_still_two_surfaces() {
    let digit = 1.0 / 8_388_608.0;
    let far = 960_000_000.0;
    for (h, shift) in [
        (57.0 * digit, Vec3::new(far, 0.0, 0.0)),
        (54.0 * digit, Vec3::new(0.0, 0.0, far)),
    ] {
        let layer = |kind, rims: &[(f64, bool)]| {
            let file = File {
                shift,
                ..File::new(1.0)
            };
            file.layer(h, kind, rims)
        };
        let tube = (4.0 - h * h).sqrt();
        let ring = layer(
            ["TOROIDAL_SURFACE", "12.,2."],
            &[(12.0 + tube, true), (12.0 - tube, false)],
        );
        let ball = layer(
            ["SPHERICAL_SURFACE", "5."],
            &[((25.0 - h * h).sqrt(), true)],
        );
        let section = 8.0 * fmath::asin(0.5 * h) + 2.0 * h * tube;
        let slab = 2.0 * PI * h * (25.0 - h * h / 3.0);
        for (what, text, truth, plan) in [
            ("ring", ring, 24.0 * PI * section, 48.0 * PI * tube),
            ("ball", ball, slab, 25.0 * PI),
        ] {
            let lifted = if shift.z == 0.0 { 0.0 } else { digit * plan };
            let slack = lifted.max(1e-6 * truth);
            let what = format!("{what} {shift:?}");
            for (proofs, open) in read_right(&what, &text, 2, truth, slack) {
                assert!(
                    open.iter()
                        .all(|u| matches!(u, Undecided::EdgesWithinCoincidence { .. })),
                    "{what} {proofs:?}: {open:?}"
                );
            }
        }
    }
}

/// A ring too small for its edges' gap by the body's size (a thousandth of 3.4 mm at most).
const SMALL: Ring<'static> = Ring {
    major: 1.0,
    minor: 0.2,
    ..RING
};

/// The one body `text` reads to in `proofs`, with its volume. A full check finds nothing in it but
/// edges, and vertices off with them, wide against the resolution, which these are.
fn wide(what: &str, text: &str, proofs: Proofs) -> (Brep, f64) {
    let mut imp = read(text, proofs);
    assert!(imp.unbuilt.is_empty(), "{what}: {}", imp.unbuilt[0].why);
    let body = imp.built.remove(0).body;
    let (doc, stop) = (Document::default(), Stop::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let check = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    let other = |f: &&Finding| !matches!(f, Finding::WideEdge { .. } | Finding::WideVertex { .. });
    assert_eq!(check.list.iter().find(other), None, "{what}");
    let mut budget = cx.budget();
    let v = volume(
        &body,
        RelAccuracy::new(1e-9).unwrap(),
        cx.scratch,
        &mut budget,
        cx.stop,
    )
    .unwrap();
    (body, v.value)
}

/// PF9173: the faces round these edges are on one ring, so they meet however far the edges lie off
/// it and whatever the ring's size. It was refused `step_gap_past_body` from 3.4e-3 on; the pin
/// builds it (0.789568 mm3). The report says how far off each edge is, and the file written of the body
/// reads back to the same.
#[test]
fn a_small_ring_is_the_whole_ring_however_far_its_edges_lie_off_it() {
    for (starts, off) in [
        (0.0, 5e-3),
        (0.0, -5e-3),
        (50.0, 5e-3),
        (0.0, 0.05),
        (0.0, -0.05),
    ] {
        let ring = Ring {
            starts,
            off,
            ..SMALL
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{off} off, from {starts}, {proofs:?}");
            let (body, v) = wide(&what, &ring.text(), proofs);
            let truth = ring.volume();
            assert!((v - truth).abs() <= 1e-6 * truth, "{what}: {v}");
            // The file's four edges, each named with its gap; the ring's own seams are exact. They bound
            // no material and are laid on the ring (PF13126), so nothing in the body stands off.
            let imp = read(&ring.text(), proofs);
            let stated: BTreeMap<u64, f64> = imp.built[0]
                .raised
                .iter()
                .filter(|r| r.gap == GapKind::EdgeToFace)
                .map(|r| (r.entity, r.after))
                .collect();
            assert_eq!(stated.len(), 4, "{what}: {stated:?}");
            assert!(body.edges().all(|e| e.accuracy().is_none()), "{what}");
            let gap = off.abs();
            for a in stated.into_values() {
                assert!((gap..gap + 1e-4).contains(&a), "{what}: {a}");
            }
            let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let bodies = [WriteBody::new("ring", &body)];
            let file = write_bodies("ring", &bodies, &WriteOptions::default(), &mut cx).unwrap();
            let (_, back) = wide(&what, &file.into_parts().0.text, proofs);
            assert!((back - truth).abs() <= 1e-6 * truth, "{what}: back {back}");
        }
    }
}

/// `text` is refused for an edge's gap, in either mode.
fn too_far(what: &str, text: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let imp = read(text, proofs);
        assert!(imp.built.is_empty(), "{what} {proofs:?}");
        let why = &imp.unbuilt[0].why;
        assert_eq!(why.name(), "step_gap_past_body", "{what} {proofs:?}: {why}");
    }
}

/// [`SMALL`]'s patch and rest with the ring they are on written `off` thinner or thicker than the one
/// the edges and their ends lie on: the file, and the volume of the ring it names.
fn floating(patches: &[Patch], off: f64) -> (String, f64) {
    let ring = Ring {
        patches,
        off: 0.0,
        ..SMALL
    };
    let minor = ring.minor - off;
    let text = ring.text();
    assert_eq!(text.matches(",1.0,0.2)").count(), 2);
    let on = Ring { minor, ..ring };
    (
        text.replace(",1.0,0.2)", &format!(",1.0,{minor:?})")),
        on.volume(),
    )
}

/// Edges off the ring as a whole, their ends with them: the faces meet on the ring all the same.
#[test]
fn a_ring_whose_edges_and_corners_lie_off_it_is_the_whole_ring() {
    let small: &[Patch] = &[[20.0, 23.0, 20.0, 35.0]];
    for (patches, off) in [(&[CLEAR][..], 5e-3), (&[CLEAR], -5e-3), (small, 0.02)] {
        let (text, truth) = floating(patches, off);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{off} off {proofs:?}");
            let (_, v) = wide(&what, &text, proofs);
            assert!((v - truth).abs() <= 1e-6 * truth, "{what}: {v} for {truth}");
        }
    }
}

/// A ball of radius `r` as a cap and the rest, parted by the circle of radius 0.1 that lies `off`
/// inside it: the circle's own box is 0.2 mm wide.
/// The rest is on a ball `apart` thicker, its centre as much higher.
fn capped_ball(r: f64, off: f64, apart: f64) -> String {
    let mut file = File::new(1.0);
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let balls = [0.0, apart].map(|d| {
        let at = file.axes(z * d, z, x);
        file.add(&format!("SPHERICAL_SURFACE('',#{at},{:?})", r + d))
    });
    let inside = r - off;
    file.shift = z * (inside * inside - 0.01).sqrt();
    let rim = file.rim(0.1, 0.0);
    let faces = [(true, balls[0]), (false, balls[1])].map(|(way, ball)| {
        let bound = file.bound(&[(rim, way)], false);
        file.face(&[bound], ball, true)
    });
    file.solid(&faces)
}

/// An edge farther off its faces' one surface than its own box says nothing of where they part.
#[test]
fn an_edge_farther_off_than_its_own_box_is_refused() {
    let truth = 500.0 * PI / 3.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (_, v) = wide("0.15 off", &capped_ball(5.0, 0.15, 0.0), proofs);
        assert!((v - truth).abs() <= 1e-6 * truth, "{proofs:?}: {v}");
    }
    for off in [0.25, 0.35] {
        too_far(&format!("{off} off"), &capped_ball(5.0, off, 0.0));
    }
}

/// Two rings apart are not one surface, 5e-3 or less than the resolution: their faces leave a band
/// open at the edge, and the small ring keeps its refusal.
#[test]
fn a_patch_on_another_ring_keeps_the_limit_of_the_bodys_size() {
    let patch = ",1.0,0.2)";
    let text = Ring { off: 0.0, ..SMALL }.text();
    assert_eq!(text.matches(patch).count(), 2);
    too_far("0.005 wider", &text.replacen(patch, ",1.0,0.205)", 1));
    // Both radii apart by less than the zone, which puts the faces 1.6e-5 apart, over it.
    let text = Ring { off: 5e-3, ..SMALL }.text();
    for d in [8e-6, 1.1e-5] {
        let wider = format!(",{:?},{:?})", 1.0 + d, 0.2 + d);
        too_far(&format!("{d} wider"), &text.replacen(patch, &wider, 1));
    }
}

/// A cap and the rest of a ball on two balls: with the centre and the radius both apart by less than
/// the zone the faces stand 1.6e-5 apart at the rim, over it, and the limit stays.
#[test]
fn a_cap_on_another_ball_keeps_the_limit_of_the_bodys_size() {
    for d in [8e-6, 1.1e-5] {
        too_far(&format!("{d} apart"), &capped_ball(5.0, 0.15, d));
    }
}

/// Edges so far off that their gaps run into each other: the check finds it, and the file is
/// refused for it, both edges and their gaps named. The pin's own check refuses its body.
#[test]
fn edges_whose_gaps_run_into_each_other_are_refused_with_both_named() {
    let ring = Ring {
        patches: &[[20.0, 23.0, 20.0, 35.0]],
        off: 0.03,
        ..SMALL
    };
    let text = ring.text();
    too_far("0.03 off", &text);
    let why = &read(&text, Proofs::Sample).unbuilt[0].why;
    let BuildError::GapPastBody {
        entity,
        gap,
        blocked:
            Some(Blocked::RunsInto {
                entity: other,
                gap: off,
            }),
        ..
    } = why
    else {
        panic!("{why:?}");
    };
    assert_ne!(entity, other);
    for (e, g) in [(entity, gap), (other, off)] {
        assert!(text.contains(&format!("#{e}=EDGE_CURVE(")), "{why}");
        assert!((0.03..0.0301).contains(g), "{why}");
    }
}

/// What a corner of a round body is cut from, by its tube's radius `minor` and the distance `major`
/// of the tube's centre from the axis: a ball with none, a ring, the apple of a spindle torus, or its
/// lemon.
#[derive(Clone, Copy, Debug)]
struct Round {
    major: f64,
    minor: f64,
    lemon: bool,
}

/// Which body of [`Round::corner`]'s five faces a file has, and which of their flags are wrong.
#[derive(Clone, Copy, Debug)]
struct Body {
    /// Whether it is all the round body but the corner.
    less: bool,
    /// Whether the round face's flag is turned.
    face: bool,
    /// Whether every face is written inside out, its loop and its flag, before that.
    shell: bool,
    /// The radius of a wider piece under the corner and how deep it is, where there is one.
    foot: Option<(f64, f64)>,
    /// The round cup on whose floor the corner stands, where there is one.
    cup: Option<Cup>,
    /// Where it is not a body but the hollow of a round block: whether its shell is used as written,
    /// its faces looking into the hollow, or the other way round.
    hollow: Option<bool>,
}

/// A cup: its radius inside, how thick its floor and wall are, how high it stands, and its form.
#[derive(Clone, Copy, Debug)]
struct Cup {
    radius: f64,
    thick: f64,
    high: f64,
    form: Form,
}

/// What a cup's wall is.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Form {
    /// Round inside and outside.
    Round,
    /// Part of a ball inside, bounded by its two rims.
    Ball,
    /// The same with a seam between them, all in one loop.
    Seamed,
    /// The same in two halves, each a face of one loop.
    Split,
    /// Round inside, and all of its outside, its foot too, one cap of a ball twice as deep.
    Bowl,
}

impl Cup {
    fn volume(self) -> f64 {
        let (r, up) = (self.radius, self.high - HEIGHTS[0]);
        let outer = r + self.thick;
        let bulge = match self.form {
            Form::Round => 0.0,
            Form::Ball | Form::Seamed | Form::Split => PI * up * up * up / 6.0,
            Form::Bowl => {
                let deep = 2.0 * up;
                let cap = PI * deep * (3.0 * outer * outer + deep * deep) / 6.0;
                return cap - PI * r * r * up;
            }
        };
        PI * outer * outer * (up + self.thick) - PI * r * r * up - bulge
    }
}

const CORNER: Body = Body {
    less: false,
    face: false,
    shell: false,
    foot: None,
    cup: None,
    hollow: None,
};

/// The heights a corner lies between.
const HEIGHTS: [f64; 2] = [-1.0, 1.5];

impl Round {
    /// The distance of the round face from the axis at height `z`.
    fn reach(self, z: f64) -> f64 {
        let side = if self.lemon { -self.major } else { self.major };
        side + (self.minor * self.minor - z * z).sqrt()
    }

    /// The integral of [`Self::reach`]'s square from 0 to `z`.
    fn squared(self, z: f64) -> f64 {
        let (rr, tt) = (self.major * self.major, self.minor * self.minor);
        let side = if self.lemon { -self.major } else { self.major };
        let under = 0.5 * (z * (tt - z * z).sqrt() + tt * fmath::asin(z / self.minor));
        (rr + tt) * z - z * z * z / 3.0 + 2.0 * side * under
    }

    fn spindle(self) -> bool {
        0.0 < self.major && self.major < self.minor
    }

    fn all(self) -> f64 {
        if self.major == 0.0 {
            4.0 / 3.0 * PI * fmath::powi(self.minor, 3)
        } else if self.major > self.minor {
            2.0 * PI * PI * self.major * self.minor * self.minor
        } else {
            spindle_volume(self.major, self.minor, self.lemon)
        }
    }

    /// The quarter turn about the axis from the x axis, between [`HEIGHTS`].
    fn volume(self, body: Body) -> f64 {
        let [low, high] = HEIGHTS;
        let foot = body
            .foot
            .map_or(0.0, |(wide, deep)| 0.25 * PI * wide * wide * deep);
        let corner = 0.25 * PI * (self.squared(high) - self.squared(low));
        let own = if body.less {
            self.all() - corner
        } else {
            corner + foot + body.cup.map_or(0.0, Cup::volume)
        };
        if body.hollow.is_some() {
            2.0 * PI * fmath::powi(self.block(), 3) - own
        } else {
            own
        }
    }

    /// The radius and half the height of the block with a hollow.
    fn block(self) -> f64 {
        self.major + self.minor + 4.0
    }

    fn text(self, body: Body, mut file: File) -> String {
        let [low, high] = HEIGHTS;
        let (x, y, up) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let deep = body.foot.map_or(0.0, |(_, deep)| deep);
        let between = (x + y) * FRAC_1_SQRT_2;
        let mut vertex = |p: Vec3| {
            let at = file.point(p);
            (p, file.add(&format!("VERTEX_POINT('',#{at})")))
        };
        let (bottom, top) = (vertex(up * (low - deep)), vertex(up * high));
        let ring = |r: f64, z: f64| [x, y].map(|e| e * r + up * z);
        let lower = ring(self.reach(low), low).map(&mut vertex);
        let upper = ring(self.reach(high), high).map(&mut vertex);
        let foot = body.foot.map(|(wide, deep)| {
            let [a, b] = [low - deep, low].map(|z| ring(wide, z).map(&mut vertex));
            (wide, a, b)
        });
        let line = |file: &mut File, a: (Vec3, usize), b: (Vec3, usize)| {
            let d = b.0 - a.0;
            let d = file.leant(d * (1.0 / d.length()));
            let at = file.point(a.0);
            let d = file.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z));
            let v = file.add(&format!("VECTOR('',#{d},1.)"));
            let l = file.add(&format!("LINE('',#{at},#{v})"));
            file.add(&format!("EDGE_CURVE('',#{},#{},#{l},.T.)", a.1, b.1))
        };
        let round = |file: &mut File, [a, b]: [(Vec3, usize); 2], r: f64| {
            let m = between * r + up * a.0.z;
            file.edge([a.1, b.1], [a.0, m, b.0])
        };
        let mid = 0.5 * (low + high);
        let axis = line(&mut file, bottom, top);
        let lo = round(&mut file, lower, self.reach(low));
        let hi = round(&mut file, upper, self.reach(high));
        let sides = [x, y].map(|e| e * self.reach(mid) + up * mid);
        let sides = [0, 1].map(|k| {
            let ends = [lower[k].1, upper[k].1];
            file.edge(ends, [lower[k].0, sides[k], upper[k].0])
        });
        let over = upper.map(|v| line(&mut file, top, v));
        // Each face by its loops about the way it looks out (`Sided`).
        let origin = Vec3::new(0.0, 0.0, 0.0);
        let at = file.axes(origin, up, x);
        let [major, minor] = [self.major, self.minor].map(|r| file.length(r));
        let surface = file.add(&if self.major == 0.0 {
            format!("SPHERICAL_SURFACE('',#{at},{minor})")
        } else {
            format!("TOROIDAL_SURFACE('',#{at},{major},{minor})")
        });
        let mut faces: Vec<Sided> = vec![(
            vec![vec![
                (lo, true),
                (sides[1], true),
                (hi, false),
                (sides[0], false),
            ]],
            surface,
            // A lemon's own normal looks into it.
            !self.lemon,
            true,
        )];
        let mut flat = |file: &mut File, uses: Vec<Use>, on: Vec3, out: Vec3, along: Vec3| {
            let at = file.axes(on, out, along);
            faces.push((
                vec![uses],
                file.add(&format!("PLANE('',#{at})")),
                true,
                false,
            ));
        };
        let cap = vec![(over[0], true), (hi, true), (over[1], false)];
        flat(&mut file, cap, top.0, up, x);
        let mut walls = [
            vec![(sides[0], true), (over[0], false), (axis, false)],
            vec![(axis, true), (over[1], true), (sides[1], false)],
        ];
        let (floor, rim) = if let Some((wide, a, b)) = foot {
            let under = round(&mut file, a, wide);
            let above = round(&mut file, b, wide);
            let posts = [0, 1].map(|k| line(&mut file, a[k], b[k]));
            let steps = [0, 1].map(|k| line(&mut file, lower[k], b[k]));
            let step = vec![
                (steps[0], true),
                (above, true),
                (steps[1], false),
                (lo, false),
            ];
            flat(&mut file, step, lower[0].0, up, x);
            walls[0].splice(0..0, [(posts[0], true), (steps[0], false)]);
            walls[1].extend([(steps[1], true), (posts[1], false)]);
            let at = file.axes(origin, up, x);
            let wide = file.length(wide);
            let bend = file.add(&format!("CYLINDRICAL_SURFACE('',#{at},{wide})"));
            let bend = (
                vec![
                    (under, true),
                    (posts[1], true),
                    (above, false),
                    (posts[0], false),
                ],
                bend,
            );
            (
                [0, 1].map(|k| line(&mut file, bottom, a[k])),
                (under, Some(bend)),
            )
        } else {
            (lower.map(|v| line(&mut file, bottom, v)), (lo, None))
        };
        let (rim, bend) = rim;
        walls[0].insert(0, (floor[0], true));
        walls[1].push((floor[1], false));
        let [first, second] = walls;
        let under = vec![(floor[1], true), (rim, false), (floor[0], false)];
        let mut flat = |file: &mut File, uses: Vec<Use>, on: Vec3, out: Vec3, along: Vec3| {
            let at = file.axes(on, out, along);
            faces.push((
                vec![uses],
                file.add(&format!("PLANE('',#{at})")),
                true,
                false,
            ));
        };
        flat(&mut file, first, bottom.0, y * -1.0, x);
        flat(&mut file, second, bottom.0, x * -1.0, y);
        if let Some(cup) = body.cup {
            let (outer, floor) = (cup.radius + cup.thick, low - cup.thick);
            let mid = 0.5 * (low + cup.high);
            let at = file.axes(up * mid, up, x);
            let ball = matches!(cup.form, Form::Ball | Form::Seamed | Form::Split);
            let r = if ball {
                (cup.radius * cup.radius + (mid - low) * (mid - low)).sqrt()
            } else {
                cup.radius
            };
            let (kind, length) = (
                ["CYLINDRICAL", "SPHERICAL"][usize::from(ball)],
                file.length(r),
            );
            let wall = file.add(&format!("{kind}_SURFACE('',#{at},{length})"));
            // Each rim's edges, and the loops of each face of the wall.
            let spots = |z: f64| [x, x * -1.0].map(|e| e * cup.radius + up * z);
            let meridian = |file: &mut File, ends: [usize; 2], k: usize| {
                let [a, b] = [low, cup.high].map(|z| spots(z)[k]);
                let e = [x, x * -1.0][k];
                file.edge(ends, [a, e * r + up * mid, b])
            };
            let (inner, sides) = if cup.form == Form::Split {
                let halves = [low, cup.high].map(|z| {
                    let ends = spots(z).map(|p| {
                        let at = file.point(p);
                        file.add(&format!("VERTEX_POINT('',#{at})"))
                    });
                    let [a, b] = spots(z);
                    let far = y * cup.radius + up * z;
                    let back = y * -cup.radius + up * z;
                    let there = file.edge(ends, [a, far, b]);
                    (ends, [there, file.edge([ends[1], ends[0]], [b, back, a])])
                });
                let [(under, lo), (over, hi)] = halves;
                let posts = [0, 1].map(|k| meridian(&mut file, [under[k], over[k]], k));
                let half = |k: usize| {
                    vec![vec![
                        (posts[k], true),
                        (hi[k], true),
                        (posts[1 - k], false),
                        (lo[k], false),
                    ]]
                };
                (
                    [lo, hi].map(|e| e.map(|e| (e, true)).to_vec()),
                    vec![half(0), half(1)],
                )
            } else {
                let rims = [low, cup.high].map(|z| file.rim_from(cup.radius, z));
                let [lo, hi] = rims.map(|(e, _)| e);
                let side = if cup.form == Form::Seamed {
                    let seam = meridian(&mut file, rims.map(|(_, v)| v), 0);
                    vec![vec![(lo, false), (seam, true), (hi, true), (seam, false)]]
                } else {
                    vec![vec![(lo, false)], vec![(hi, true)]]
                };
                ([lo, hi].map(|e| vec![(e, true)]), vec![side])
            };
            let [lower, upper] = inner;
            faces.extend(sides.into_iter().map(|l| (l, wall, false, false)));
            let at = file.axes(up * low, up, x);
            let at = file.add(&format!("PLANE('',#{at})"));
            faces.push((vec![lower, under], at, true, false));
            let at = file.axes(up * cup.high, up, x);
            let at = file.add(&format!("PLANE('',#{at})"));
            let edge = file.rim(outer, cup.high);
            let brim = vec![vec![(edge, true)], turned(&upper)];
            faces.push((brim, at, true, false));
            if cup.form == Form::Bowl {
                let deep = 2.0 * (cup.high - low);
                let r = (outer * outer + deep * deep) / (2.0 * deep);
                let at = file.axes(up * (cup.high - deep + r), up, x);
                let r = file.length(r);
                let under = file.add(&format!("SPHERICAL_SURFACE('',#{at},{r})"));
                faces.push((vec![vec![(edge, false)]], under, true, false));
            } else {
                let foot = file.rim(outer, floor);
                faces.extend(barrel(&mut file, [foot, edge], [floor, outer]));
            }
        } else {
            let at = file.axes(bottom.0, up * -1.0, x);
            let at = file.add(&format!("PLANE('',#{at})"));
            faces.push((vec![under], at, true, false));
        }
        faces.extend(bend.map(|(uses, on)| (vec![uses], on, true, false)));
        // Written inside out, loops and flags: the rest's faces, a hollow's.
        let into = body.less ^ body.shell ^ (body.hollow == Some(true));
        let own = written(&mut file, faces, into, body.face ^ body.less);
        let Some(way) = body.hollow else {
            return file.solid(&own);
        };
        let b = self.block();
        let rims = [-b, b].map(|z| file.rim(b, z));
        let mut block = barrel(&mut file, rims, [-b, b]);
        let at = file.axes(up * b, up, x);
        let at = file.add(&format!("PLANE('',#{at})"));
        block.push((vec![vec![(rims[1], true)]], at, true, false));
        let block = written(&mut file, block, false, false);
        file.hollow(&block, Some((&own, way)))
    }
}

/// A face by its loops, its surface, whether that looks out, and whether it is the round one.
type Sided = (Vec<Vec<Use>>, usize, bool, bool);

/// `faces` written, all inside out or not, the round one's flag turned or not.
fn written(file: &mut File, faces: Vec<Sided>, into: bool, round: bool) -> Vec<usize> {
    let mut ids = Vec::new();
    for (loops, on, out, is_round) in faces {
        let bounds: Vec<usize> = loops
            .iter()
            .map(|l| {
                let l = if into { turned(l) } else { l.clone() };
                file.bound(&l, false)
            })
            .collect();
        ids.push(file.face(&bounds, on, out ^ into ^ (is_round && round)));
    }
    ids
}

/// The outer wall between two rims, the lower first, and the flat under it, at a height, of a radius.
fn barrel(file: &mut File, rims: [usize; 2], [floor, radius]: [f64; 2]) -> Vec<Sided> {
    let (x, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let at = file.axes(up * floor, up, x);
    let radius = file.length(radius);
    let wall = file.add(&format!("CYLINDRICAL_SURFACE('',#{at},{radius})"));
    let at = file.axes(up * floor, up * -1.0, x);
    let under = file.add(&format!("PLANE('',#{at})"));
    let side = vec![vec![(rims[0], true)], vec![(rims[1], false)]];
    vec![
        (side, wall, true, false),
        (vec![vec![(rims[0], false)]], under, true, false),
    ]
}

/// Two lemons, two apples, a ring and a ball.
const ROUNDS: [Round; 6] = [
    round(3.0, 8.0, true),
    round(1.1, 7.9, true),
    round(3.0, 8.0, false),
    round(6.0, 7.0, false),
    round(12.0, 2.0, false),
    round(0.0, 5.0, false),
];

const fn round(major: f64, minor: f64, lemon: bool) -> Round {
    Round {
        major,
        minor,
        lemon,
    }
}

/// `body` of `round` reads to its volume, and the file is said to have as many faces and shells
/// turned as `turned`, none unsettled.
fn corner(round: Round, body: Body, file: File, turned: [usize; 2]) {
    let what = format!("{round:?} {body:?}");
    let faces = 5
        + if body.foot.is_some() { 2 } else { 0 }
        + match body.cup.map(|c| c.form) {
            None => 0,
            Some(Form::Bowl) => 3,
            Some(Form::Split) => 5,
            Some(_) => 4,
        }
        + if body.hollow.is_some() { 3 } else { 0 };
    let text = round.text(body, file);
    whole(&what, &text, faces, round.volume(body));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let notes = &read(&text, proofs).built[0].notes;
        let said = [
            notes
                .iter()
                .filter(|n| matches!(n, Note::TurnedFace { .. }))
                .count(),
            notes
                .iter()
                .filter(|n| matches!(n, Note::TurnedShell { .. }))
                .count(),
        ];
        assert_eq!(said, turned, "{what} {proofs:?}: {notes:?}");
        let settled = |n: &Note| !matches!(n, Note::RestUnsettled { .. });
        assert!(notes.iter().all(settled), "{what} {proofs:?}: {notes:?}");
    }
}

/// A quarter of a round body between two heights is that, its flags right, and so is a quarter of a
/// lemon or an apple with its round face's flag turned. Turned, the file says entity for entity that
/// the face is all the rest of its surface and looks into it: a lemon of radii 3 and 8 came in as all
/// of it but the quarter. The one face is turned, and that is said.
#[test]
fn a_corner_of_a_spindle_torus_with_its_round_face_turned_is_still_the_corner() {
    for round in ROUNDS {
        corner(round, CORNER, File::new(1.0), [0, 0]);
        if !round.spindle() {
            continue;
        }
        let face = Body {
            face: true,
            ..CORNER
        };
        corner(round, face, File::new(1.0), [1, 0]);
        let far = File {
            lean: 0.7,
            shift: Vec3::new(1e4, -3e3, 2e3),
            ..File::new(25.4)
        };
        corner(round, face, far, [1, 0]);
    }
}

/// The same corners on a wider foot, which reaches past the round face's surface on some sides and
/// not on others. With every face inside out but the round one, whose flag alone then says the
/// shell is right, the face is turned and then the shell.
#[test]
fn a_turned_round_face_is_told_beside_faces_further_out() {
    for round in ROUNDS {
        let wide = round.reach(0.0) + 2.0;
        for foot in [(wide, 20.0), (wide + 30.0, 40.0)] {
            let body = Body {
                foot: Some(foot),
                ..CORNER
            };
            corner(round, body, File::new(1.0), [0, 0]);
            let shell = Body {
                shell: true,
                ..body
            };
            corner(round, shell, File::new(1.0), [0, 1]);
            if !round.spindle() {
                continue;
            }
            let face = Body { face: true, ..body };
            corner(round, face, File::new(1.0), [1, 0]);
            let both = Body {
                shell: true,
                ..face
            };
            corner(round, both, File::new(1.0), [1, 1]);
        }
    }
}

/// All of a lemon, an apple or a ball but the corner is that, its flags right: the face that is the
/// rest of its surface looks out of it. Not of a ring: the corner reaches the axis, through its hole.
#[test]
fn a_round_body_less_a_corner_is_still_the_rest() {
    for round in ROUNDS.into_iter().filter(|r| r.major < r.minor) {
        let less = Body {
            less: true,
            ..CORNER
        };
        corner(round, less, File::new(1.0), [0, 0]);
        // The corner wholly inside out with its round face's flag turned is this same file.
        let same = Body {
            face: true,
            shell: true,
            ..CORNER
        };
        let text = round.text(same, File::new(1.0));
        assert_eq!(text, round.text(less, File::new(1.0)));
    }
}

/// All of `round` and a quarter of a collar round it between [`HEIGHTS`], out to the radii `wide` at
/// them, a cylinder's or a cone's wall, written inside out or not: the round face is all of its surface
/// but the patch the collar covers. Or its wall is a ball's, about the middle, with a [`BORE`] in it. The
/// wall's flag alone is turned, or all of the wall is backwards, as `wall` says.
fn collar(round: Round, bend: Bend, into: bool, wall: Wall) -> String {
    let wide = match bend {
        Bend::Straight(wide) => wide,
        Bend::Bored(ball) => HEIGHTS.map(|z| (ball * ball - z * z).sqrt()),
    };
    let mut file = File::new(1.0);
    let (x, y, up) = (Vec3::X, Vec3::Y, Vec3::Z);
    let between = (x + y) * FRAC_1_SQRT_2;
    // The corners and the arcs of a ring of radius `r` at each height.
    let mut ring = |r: [f64; 2]| {
        let mut one = |r: f64, z: f64| {
            let ends = [x, y].map(|e| e * r + up * z);
            let ids = ends.map(|p| {
                let at = file.point(p);
                file.add(&format!("VERTEX_POINT('',#{at})"))
            });
            let arc = file.edge(ids, [ends[0], between * r + up * z, ends[1]]);
            (ends, ids, arc)
        };
        [one(r[0], HEIGHTS[0]), one(r[1], HEIGHTS[1])]
    };
    let own = ring(HEIGHTS.map(|z| round.reach(z)));
    let out = ring(wide);
    let mid = 0.5 * (HEIGHTS[0] + HEIGHTS[1]);
    let line = |file: &mut File, a: (Vec3, usize), b: (Vec3, usize)| {
        let d = (b.0 - a.0) * (1.0 / (b.0 - a.0).length());
        let at = file.point(a.0);
        let d = file.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z));
        let v = file.add(&format!("VECTOR('',#{d},1.)"));
        let l = file.add(&format!("LINE('',#{at},#{v})"));
        file.add(&format!("EDGE_CURVE('',#{},#{},#{l},.T.)", a.1, b.1))
    };
    let sides = [(0, x), (1, y)].map(|(k, e)| {
        let ends = own.map(|(p, ids, _)| (p[k], ids[k]));
        let m = e * round.reach(mid) + up * mid;
        file.edge(ends.map(|v| v.1), [ends[0].0, m, ends[1].0])
    });
    let posts = [0, 1].map(|k| {
        let ends = out.map(|(p, ids, _)| (p[k], ids[k]));
        if let Bend::Bored(ball) = bend {
            let m = [x, y][k] * (ball * ball - mid * mid).sqrt() + up * mid;
            return file.edge(ends.map(|v| v.1), [ends[0].0, m, ends[1].0]);
        }
        line(&mut file, ends[0], ends[1])
    });
    let steps = [0, 1].map(|h: usize| {
        [0, 1].map(|k| {
            let (a, b) = (own[h], out[h]);
            line(&mut file, (a.0[k], a.1[k]), (b.0[k], b.1[k]))
        })
    });
    let at = file.axes(up * 0.0, up, x);
    let [major, minor] = [round.major, round.minor].map(|r| file.length(r));
    let torus = file.add(&format!("TOROIDAL_SURFACE('',#{at},{major},{minor})"));
    let bent = if let Bend::Bored(ball) = bend {
        let r = file.length(ball);
        file.add(&format!("SPHERICAL_SURFACE('',#{at},{r})"))
    } else if wide[0] == wide[1] {
        let r = file.length(wide[0]);
        file.add(&format!("CYLINDRICAL_SURFACE('',#{at},{r})"))
    } else {
        let lean = (wide[1] - wide[0]) / (HEIGHTS[1] - HEIGHTS[0]);
        let r = file.length(wide[0] - lean * HEIGHTS[0]);
        let lean = fmath::atan(lean);
        file.add(&format!("CONICAL_SURFACE('',#{at},{r},{lean:?})"))
    };
    let (lo, hi) = (own[0].2, own[1].2);
    let patch = vec![(lo, true), (sides[1], true), (hi, false), (sides[0], false)];
    let mut side = vec![vec![
        (out[0].2, true),
        (posts[1], true),
        (out[1].2, false),
        (posts[0], false),
    ]];
    // The bore's wall and its bottom, their circles anticlockwise about the way out of it.
    let mut hole: Vec<Sided> = Vec::new();
    if let Bend::Bored(ball) = bend {
        let [wide, deep] = BORE;
        let [bottom, mouth] = [ball - deep, (ball * ball - wide * wide).sqrt()].map(|h| {
            let at = file.axes(between * h, between, up);
            let p = file.point(between * h + up * wide);
            let v = file.add(&format!("VERTEX_POINT('',#{p})"));
            let r = file.length(wide);
            let circle = file.add(&format!("CIRCLE('',#{at},{r})"));
            file.add(&format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"))
        });
        side.push(vec![(mouth, false)]);
        let at = file.axes(between * (ball - deep), between, up);
        let r = file.length(wide);
        let around = file.add(&format!("CYLINDRICAL_SURFACE('',#{at},{r})"));
        let end = file.add(&format!("PLANE('',#{at})"));
        let rims = vec![vec![(bottom, false)], vec![(mouth, true)]];
        hole.push((rims, around, false, false));
        hole.push((vec![vec![(bottom, true)]], end, true, false));
    }
    let mut faces: Vec<Sided> = vec![
        (vec![turned(&patch)], torus, !round.lemon, true),
        (side, bent, true, false),
    ];
    let mut flat = |uses: Vec<Use>, on: Vec3, normal: Vec3, along: Vec3| {
        let at = file.axes(on, normal, along);
        let at = file.add(&format!("PLANE('',#{at})"));
        faces.push((vec![uses], at, true, false));
    };
    let top = vec![
        (steps[1][0], true),
        (out[1].2, true),
        (steps[1][1], false),
        (hi, false),
    ];
    flat(top, up * HEIGHTS[1], up, x);
    let under = vec![
        (steps[0][1], true),
        (out[0].2, false),
        (steps[0][0], false),
        (lo, true),
    ];
    flat(under, up * HEIGHTS[0], up * -1.0, x);
    let first = vec![
        (steps[0][0], true),
        (posts[0], true),
        (steps[1][0], false),
        (sides[0], false),
    ];
    flat(first, up * 0.0, y * -1.0, x);
    let second = vec![
        (sides[1], true),
        (steps[1][1], true),
        (posts[1], false),
        (steps[0][1], false),
    ];
    flat(second, up * 0.0, x * -1.0, y);
    faces.extend(hole);
    let mut ids = Vec::new();
    for (k, face) in faces.into_iter().enumerate() {
        let (mut face, mut into) = (face, into);
        if k == 1 {
            face.2 ^= wall == Wall::Flag;
            into ^= wall == Wall::All;
        }
        ids.extend(written(&mut file, vec![face], into, false));
    }
    file.solid(&ids)
}

/// The wall of a [`collar`].
#[derive(Clone, Copy, Debug)]
enum Bend {
    /// A cylinder's or a cone's, of these radii at [`HEIGHTS`].
    Straight([f64; 2]),
    /// A ball's of this radius, with a [`BORE`].
    Bored(f64),
}

/// The radius of the hole bored in a [`Bend::Bored`], towards the middle, and how far below the ball it
/// ends.
const BORE: [f64; 2] = [0.5, 1.0];

/// What is wrong with the wall of a [`collar`].
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wall {
    Right,
    Flag,
    All,
}

/// The volume of [`collar`].
fn collared(round: Round, [a, b]: [f64; 2]) -> f64 {
    let sector = 0.25 * PI * (a * a + a * b + b * b) / 3.0 * (HEIGHTS[1] - HEIGHTS[0]);
    round.all() + sector - round.volume(CORNER)
}

/// The same with a wall of a ball of radius `ball`, bored: the bore is a cylinder up to its mouth and a cap
/// of the ball over that.
fn bored(round: Round, ball: f64) -> f64 {
    let ([low, high], [wide, deep]) = (HEIGHTS, BORE);
    let under = |z: f64| ball * ball * z - z * z * z / 3.0;
    let mouth = (ball * ball - wide * wide).sqrt();
    let cap = ball - mouth;
    let bore = PI * wide * wide * (mouth - ball + deep) + PI * cap * cap * (3.0 * ball - cap) / 3.0;
    round.all() + 0.25 * PI * (under(high) - under(low)) - round.volume(CORNER) - bore
}

/// A lemon and an apple with a quarter of a collar round them, wide and a thousandth, its wall a
/// cylinder's or a cone's: the round face is the rest of its surface, its flag right, though its flag
/// turned would make the collar alone. Written wholly inside out the collar's wall says so, and it is
/// still the round body and its collar; and so it is with the wall's own flag turned, which is not what
/// says how the wall looks.
#[test]
fn a_round_body_with_a_collar_is_not_the_collar_alone() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        let most = round.reach(0.0);
        for more in [[4.0; 2], [0.001; 2], [0.001, 0.002], [3.0, 1.0]] {
            let wide = more.map(|m| most + m);
            for into in [false, true] {
                for wall in [Wall::Right, Wall::Flag] {
                    let text = collar(round, Bend::Straight(wide), into, wall);
                    let what = format!("{round:?} {more:?} {into} {wall:?}");
                    whole(&what, &text, 6, collared(round, wide));
                    assert_eq!(unsettled(&text), [0, 0], "{what}");
                }
            }
        }
    }
}

/// The same with the collar's wall wholly backwards: it says the shell is inside out and the others that
/// it is not. The file contradicts itself, and is refused by the round face's name.
#[test]
fn a_collar_with_a_backward_wall_is_refused_by_name() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        for more in [4.0, 0.001] {
            for into in [false, true] {
                let wide = [round.reach(0.0) + more; 2];
                let text = collar(round, Bend::Straight(wide), into, Wall::All);
                refused(&format!("{round:?} {more} {into}"), &text);
            }
        }
    }
}

/// How often a round face is said to be read as written for want of anything to tell, in each mode.
fn unsettled(text: &str) -> [usize; 2] {
    [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let notes = &read(text, proofs).built[0].notes;
        let mut told = 0;
        for n in notes {
            if let Note::RestUnsettled { face } = n {
                on_torus(text, *face);
                told += 1;
            }
        }
        told
    })
}

/// The corners on the floor of a cup, high and low, so that lines out of the round face's surface cross
/// the cup's wall twice, once each way, or miss it; its walls thick, so that the shell's volume has the
/// right sign whichever way the round face is read, and thin. Turned, a wide thick cup came in without
/// its corner and with a hollow of the rest.
#[test]
fn a_turned_round_face_is_told_in_a_cup() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        for (thick, high) in [
            (9.0, 10.0),
            (0.1, 10.0),
            (9.0, 90.0),
            (0.1, 60.0),
            (9.0, 0.5),
        ] {
            let body = Body {
                cup: Some(Cup {
                    radius: round.major + round.minor + 6.0,
                    thick,
                    high,
                    form: Form::Round,
                }),
                ..CORNER
            };
            corner(round, body, File::new(1.0), [0, 0]);
            let face = Body { face: true, ..body };
            corner(round, face, File::new(1.0), [1, 0]);
        }
    }
}

/// Hollows of a round block: the corner, its round face's flag right and turned, and all of the round
/// body but the corner, its faces looking into the hollow, or out of it and their shell turned.
#[test]
fn a_corner_and_the_rest_are_told_as_hollows() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        for way in [true, false] {
            let hollow = Body {
                hollow: Some(way),
                ..CORNER
            };
            corner(round, hollow, File::new(1.0), [0, 0]);
            let less = Body {
                less: true,
                ..hollow
            };
            corner(round, less, File::new(1.0), [0, 0]);
            let face = Body {
                face: true,
                ..hollow
            };
            corner(round, face, File::new(1.0), [1, 0]);
        }
    }
}

/// `round`'s corner on the floor of a cup.
fn in_cup(round: Round, form: Form, [thick, high]: [f64; 2]) -> Body {
    Body {
        cup: Some(Cup {
            radius: round.major + round.minor + 6.0,
            thick,
            high,
            form,
        }),
        ..CORNER
    }
}

/// In the tall one a lemon's corner came in as all of the lemon but the corner, and nothing was said:
/// only lines below the ball counted.
#[test]
fn a_turned_round_face_is_told_in_a_tall_cup_with_a_balls_wall() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        let body = Body {
            face: true,
            ..in_cup(round, Form::Ball, [60.0, 60.0])
        };
        corner(round, body, File::new(1.0), [1, 0]);
    }
}

/// In a cup whose wall is part of a ball, between two rims, or with a seam in it: wherever the cup
/// stands, in millimetres and in inches, and with every face inside out but the round one.
#[test]
fn a_turned_round_face_is_told_in_a_cup_with_a_balls_wall() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        let turn = |body| Body { face: true, ..body };
        for form in [Form::Ball, Form::Seamed] {
            let body = in_cup(round, form, [18.0, 14.0]);
            corner(round, body, File::new(1.0), [0, 0]);
            corner(round, turn(body), File::new(1.0), [1, 0]);
            let far = File {
                lean: 0.7,
                shift: Vec3::new(1e5, -3e4, 2e4),
                ..File::new(25.4)
            };
            corner(round, turn(body), far, [1, 0]);
            let shell = Body {
                shell: true,
                ..body
            };
            corner(round, shell, File::new(1.0), [0, 1]);
            corner(round, turn(shell), File::new(1.0), [1, 1]);
        }
    }
}

/// One loop does not say which part of a ball a face is, so none is crossed in a cup whose outside is one
/// cap of a ball, nor in one whose ball's wall is in two halves. With its flag right the corner is the
/// corner. With it turned the round face is read as the file has it, the rest of its surface, and that is
/// said; so too in a tall cup, where lines below the ball agree with the file and nothing was said.
#[test]
fn a_round_face_no_line_settles_is_read_as_written_and_told() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        for (form, size) in [
            (Form::Bowl, [18.0, 14.0]),
            (Form::Split, [18.0, 14.0]),
            (Form::Split, [60.0, 60.0]),
        ] {
            let body = in_cup(round, form, size);
            corner(round, body, File::new(1.0), [0, 0]);
            let turned = Body { face: true, ..body };
            let text = round.text(turned, File::new(1.0));
            assert_eq!(unsettled(&text), [1, 1], "{round:?} {form:?} {size:?}");
        }
    }
}

/// A quarter of a collar whose wall is part of a ball with a blind hole bored in it, all of the wall
/// backwards: only lines that met the ball say the shell is inside out, and nothing else contradicts the
/// file. It is read as written, and told, not refused.
#[test]
fn a_collar_with_a_backward_balls_wall_is_read_as_written_and_told() {
    for round in ROUNDS.into_iter().filter(|r| r.spindle()) {
        let ball = fmath::hypot(round.reach(0.0), HEIGHTS[1]) + 3.0;
        for (wall, told) in [(Wall::Right, 0), (Wall::All, 1)] {
            let text = collar(round, Bend::Bored(ball), false, wall);
            let what = format!("{round:?} {wall:?}");
            whole(&what, &text, 8, bored(round, ball));
            assert_eq!(unsettled(&text), [told; 2], "{what}");
        }
    }
}

/// `text` is refused in either mode by the name of its round face.
fn refused(what: &str, text: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let imp = read(text, proofs);
        assert!(imp.built.is_empty(), "{what} {proofs:?}");
        let why = &imp.unbuilt[0].why;
        let BuildError::Pending {
            entity,
            waits: Waits::Contradicted { beside: None },
        } = why
        else {
            panic!("{what} {proofs:?}: {why}");
        };
        on_torus(text, *entity);
    }
}

/// `face` of `text` is an `ADVANCED_FACE` on a torus.
fn on_torus(text: &str, face: u64) {
    let line = |id: &str| {
        let start = format!("#{id}=");
        text.lines().find(|l| l.starts_with(&start)).unwrap()
    };
    let face = line(&face.to_string());
    assert!(face.contains("ADVANCED_FACE"), "{face}");
    let on = face.rsplit('#').next().unwrap().split(',').next().unwrap();
    assert!(line(on).contains("TOROIDAL_SURFACE"), "{face}");
}
