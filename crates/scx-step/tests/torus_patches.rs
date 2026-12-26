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

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Undecided;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_step::{Import, ReadOptions, SolidOrSheet, import};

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

    /// The circle of `radius` round the axis at height 0, from the x axis round to it again.
    fn rim(&mut self, radius: f64) -> usize {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let at = self.axes(Vec3::new(0.0, 0.0, 0.0), z, x);
        let p = self.point(x * radius);
        let v = self.add(&format!("VERTEX_POINT('',#{p})"));
        let radius = self.length(radius);
        let circle = self.add(&format!("CIRCLE('',#{at},{radius})"));
        self.add(&format!("EDGE_CURVE('',#{v},#{v},#{circle},.T.)"))
    }

    /// The layer over height 0 between a round surface `h` above it and the same one `h` below,
    /// `kind` their entity after its name and axes. Each of `rims` is a circle both go through, and
    /// the way the upper face runs it.
    fn layer(mut self, h: f64, kind: [&str; 2], rims: &[(f64, bool)]) -> String {
        let rims: Vec<Use> = rims.iter().map(|&(r, way)| (self.rim(r), way)).collect();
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
    fn solid(mut self, faces: &[usize]) -> String {
        let shell = self.add(&format!("CLOSED_SHELL('',{})", list(faces)));
        let solid = self.add(&format!("MANIFOLD_SOLID_BREP('T',#{shell})"));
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
