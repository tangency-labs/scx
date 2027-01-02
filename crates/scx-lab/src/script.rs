// Written for solidcorex. Apache-2.0.
//! The Rhai host: the functions a case script may call, and [`load`], which runs a script at
//! a point and returns the [`Case`] it declared.
//!
//! A script reaches nothing but what is registered here: no file modules, no clock, no
//! platform maths. The trigonometry is `scx_num::fmath`'s, so a script gives the same numbers
//! on every platform, the browser included. The engine's operation, depth and size limits
//! stop a runaway script with an error, not a hang.
//!
//! The functions (lengths in mm, angles in degrees where the name says `deg`):
//! - `describe(name, about)` (`case` is a word Rhai keeps);
//! - `param(name, default, #{min, max, unit})` gives a number, `choice(name, default,
//!   [options])` a string: the point's value, else the default;
//! - `frame(origin, z)` and `frame(origin, z, x)`, each an array of three numbers;
//! - `cylinder(frame, radius, height)`, `sphere(frame, radius)` (poles on the frame's z, seam
//!   through its x), `torus(frame, major, minor)` (about the frame's z, seams through its x),
//!   `box(frame, sx, sy, sz)`;
//! - `union(a, b)`, `subtract(a, b)`, `intersect(a, b)`, `imprint(a, b)` (`b`'s sections cut into
//!   `a`'s faces, nothing added or removed);
//! - `revolved(frame, profile)`, a profile turned the whole way round the frame's z, its points
//!   `[distance from the axis, height along it]` ([`crate::revolved`], PF7134);
//! - `extruded(frame, profile, height)`, a profile (or `bezier_loop([[x, y], ...])`, one Bezier
//!   curve back to its start, PF9589) pulled straight up, and `raised(shape, point,
//!   normal, height)`, the outline of `shape`'s one flat face in that plane, read back from its
//!   edges, pulled up from it ([`crate::extruded`], PF7661);
//! - `chord_round(body, edges, width)`, a round sized by its chord, and `curvature_round(body,
//!   edges, radius)`, a curvature-continuous one (PF7661), with `round`'s options but a law;
//! - `turned(shape, point, axis, deg)`, a copy of a shape turned about the line through `point`
//!   along `axis`, right-handed ([`crate::revolved::Turned`], PF7134);
//! - `mirrored(shape, point, normal)`, `moved(shape, [x, y, z])` and `scaled(shape, point,
//!   factor)`, copies of a shape; `screw(frame, profile, pitch, turns)`, a profile as `revolved`
//!   takes it, rising `pitch` a turn; `bodies([a, b, ...])`, several shapes as one result, nothing
//!   joined, each checked by itself ([`crate::moved`], PF9590);
//! - `push(shape, faces, d)` and `offset_faces(shape, faces, d)`, the faces `face(primitive, name)`
//!   names, or an array of them, moved `d` along their outward normals (into the material where
//!   negative) by the direct move or the face offset ([`crate::push`], PF7643); a round or chamfer
//!   beside a named face is not asked with it, unless nothing else is left of that face (PF14414);
//! - `sheet(frame, path, width)`, a `line` or `arc_path` (as `swept` takes) pulled `width` along
//!   the frame's `+y` into an open sheet; `trim(sheet, tool, [[x, y, z], ...])`, the regions of
//!   `sheet` nearest the points, cut where the sheet `tool` crosses it; `split(body, tool,
//!   [x, y, z])`, the piece of a sheet or a solid at the point, cut by the sheet `tool`
//!   ([`crate::sheet`], PF6665);
//! - `between(a, b)`: the edges between faces descended from `a` and faces descended from
//!   `b`, chosen by origin when the blend runs, never by index; either side may be
//!   `face(primitive, name)`, the faces descended from one named face of a box (`"-x"`,
//!   `"+x"`, `"-y"`, `"+y"`, `"-z"`, `"+z"`: its outward normal in the box's frame) or a
//!   cylinder (`"-z"`, `"+z"`, `"side"`);
//! - `in_plane(a, point, normal)`: the edges of the plane faces descended from `a` that lie
//!   in the plane through `point` square to `normal` (PF5895: a box's top edges);
//! - `meeting(a, point_a, normal_a, point_b, normal_b)`: the edges between a plane face of
//!   `a`'s descendants in plane `a` and one in plane `b` (PF5990: one wall's top edge);
//! - `convex(a)`, `concave(a)`: the edges of faces descended from `a` whose faces meet at less
//!   (convex) or more (concave) than 180 degrees inside the material, read at each edge's
//!   parameter midpoint only (an edge whose bend changes along it is taken by its midpoint's
//!   side); tangent edges are neither, and an edge whose side is not proved refuses the blend
//!   (`lab_bend_undecided`);
//! - `on_side(edges, point, normal)`: the edges a selection picks that read on the side of the
//!   plane through `point` that `normal` points to (PF6361: one rim of a groove, one of two
//!   junction circles). Each edge is read at its ends and seven parameters between, and all
//!   nine readings must pass; a crossing between two readings is not seen, so the case must
//!   keep its edges separated by the plane;
//! - `edges_at([[x, y, z], ...])`: the edges of the blended body at the points,
//!   `outline_at([[x, y, z], ...])`: those of the outer boundary of the faces at the points, and
//!   `shell(body, [[x, y, z], ...], wall)`, `body` hollowed with the faces at the points open,
//!   and `draft(body, [[x, y, z], ...], frame, deg)`, the faces at the points drafted about the
//!   frame's `x, y` plane ([`crate::hollow`], PF7686);
//! - `loft(frame_a, profile_a, frame_b, profile_b[, #{ leave: [a0, a1], strength: [s0, s1],
//!   limit_swell: true, hold: "points", through: [[frame, profile], ...], rules: "saved" }])`,
//!   the solid loft between two profiles leaving each end at an angle (degrees, `()` for none),
//!   and `loft_seams(shape)`, the edges a loft of `shape`'s made at its first section's corners
//!   ([`crate::loft`], PF6126);
//! - `rail_loft([frames], [profiles], [rails][, #{ fit: "scale", wires: "pieces" }])`, the solid
//!   loft through the profiles held to guide rails, each the points of a polyline
//!   ([`crate::railed`], PF7396);
//! - `swept(frame, profile, path[, #{ twist: deg, scale: s }])`, a profile (or `holed(outer,
//!   [inner, ...])`) swept along `line(length)`, `arc_path(radius, deg)`, `helix_path(radius,
//!   pitch, turns)` or `spline_path([[x, y, z], ...])` in the frame's coordinates, twisted and
//!   scaled along it; `sweep_edges(shape, "along" | "start" | "end")` the edges it made, kept to the
//!   profile's corners at a distance from the path by `near_path(edges, lo, hi)` and to one
//!   corner by `at_corner(edges, [x, y])` ([`crate::swept`], PF6366);
//! - `round(body, edges, radius)`, `chamfer(body, edges, distance)`, the edges `between`,
//!   `in_plane`, `meeting`, `convex`, `concave`, `loft_seams` or `sweep_edges`, or an array of them (one blend
//!   of all their edges, for which `round` also takes an array of radii, one a selection), and an optional
//!   fourth argument, the options map `#{ overflow: "keep_edges" | "roll_past" }` (what a round
//!   larger than a face beside its edge does at that face's far edge; each kernel's default,
//!   `keep_edges` on both, when not given) or `#{ wall_foot: "stop" | "cut_under" }` (what it does
//!   where a wall stands on its face inside its band: scx's option, `stop` when not given; the
//!   pin's rounds stop and its chamfers cut under, whatever is asked) or `#{ surface: "tangent" | "follow" }` (how a
//!   round ends where the curved face its edge ends on stops at the wall: scx's option, `tangent`
//!   when not given; the pin always follows); a chamfer's may give
//!   `one_plane: true` (both edges of a flat chamfered wider than it: one plane in the flat's place,
//!   scx's option, where both kernels leave a ridge when not given) and `size: "distance" |
//!   "radius"` (what its size is: how far back it reaches, or the radius of the round whose edges
//!   it has, scx's option, PF11637; `distance` when not given); a round's options may also
//!   give it a radius law, `#{ law: [[t, r], ..], smooth: bool, start: [x, y, z], along: bool,
//!   each: bool | [#{ radius, law, start }, ..] }`, `radius` then its
//!   radius at the start, `along` one law round edges that meet at sharp corners, `each` the
//!   whole law on every tangent chain of the edges by itself, from its own end nearest the
//!   start, all in one blend; as a list, one law per selection of `edges`, any key left out
//!   as the round gives it ([`crate::law`], PF6354, PF8126); and `setback: d` (without a law) sets every corner where
//!   three or more of the edges meet `d` back along each of them, the corner then filled
//!   (each kernel's own default when not given), and `corner: "setback"` sets back and fills the
//!   corners where two of them meet beside an edge that stays sharp too (each kernel's default
//!   when not given: a mitre);
//! - `expect(shape, #{check: "clean", faces, edges, vertices, solids, volume, apart, overlaps, seams, rails, smooth, reduced})`, `show(shape)`,
//!   `solids` how many solids the body is, `volume: [v, tol]` its volume and how closely that is known (mm³), derived outside both kernels,
//!   `apart: [other, d, tol]` that it is clear of the shape `other` by `d` mm, `overlaps: other` that the two share material, asked of both kernels ([`crate::apart`]),
//!   `seams` how many curve edges are proved G2 with no crease above 1e-9 rad witnessed, every other one a crease ([`crate::case::Expect::seams`]),
//!   `rails` a variable round's gate `#{ path: [#{ line: [a, b] } | #{ arc: [centre, axis,
//!   from, sweep] }, ..], angle, tol }` ([`crate::law`]), `smooth` a free corner's tangency gate
//!   `#{ near: [x, y, z], within: mm, angle: degrees }` ([`crate::case::SmoothNear`]), `reduced` why the shape is held to
//!   less than the case's full gate (words the report shows);
//! - `law_most(radius, law, smooth)`, the largest radius of a round's law, inside its spans too;
//! - `sweep(name, #{param: [values]})`, `steps(lo, hi, n)`, `gate(#{param: value})`;
//! - `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, `hypot`, `sin_deg`,
//!   `cos_deg`, `pi()`.
//!
//! Every case also has the standard parameter `nurbs` ([`crate::case::NURBS`]), declared by
//! the lab after the script runs: a script never declares or reads it.
use std::collections::BTreeMap;
use std::fmt;
use std::rc::Rc;
use std::sync::{Mutex, PoisonError};

use rhai::packages::{
    BasicArrayPackage, BasicMapPackage, CorePackage, LogicPackage, MoreStringPackage, Package,
};
use rhai::{Array, Dynamic, Engine, EvalAltResult, ImmutableString, Map, Position};
use scx_num::fmath;

use crate::apart::{Apart, Stand};
use crate::case::{
    Bend, BlendKind, Case, Edges, Expect, Extension, FaceName, Foot, NURBS, Node, Op, Overflow,
    Param, Pick, Place, Point, Range, SmoothNear, Sweep, Value,
};
use crate::extruded::{BezierLoop, Drawn};
use crate::law::{Law, Piece, Rails};

/// The most operations one script run may take.
const MAX_OPERATIONS: u64 = 5_000_000;

/// The most points a sweep may hold: a host limit on the work a script can ask of the
/// runner, checked from the axes' lengths before any point is made.
pub const MAX_SWEEP_POINTS: usize = 1 << 16;

/// A shape of the recipe, as a script holds it.
#[derive(Debug, Clone, Copy)]
struct Shape(usize);

/// The edges a blend takes, as a script holds them (`between`, `in_plane`, `meeting`, `convex`,
/// `concave`, `loft_seams`, `on_side`).
#[derive(Debug, Clone)]
struct Joint(Edges);

/// Why a script did not declare a case.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScriptError {
    /// What went wrong.
    pub message: String,
    /// The line, from 1, when known.
    pub line: Option<usize>,
    /// The column, from 1, when known.
    pub column: Option<usize>,
}

impl fmt::Display for ScriptError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.line, self.column) {
            (Some(l), Some(c)) => write!(f, "{l}:{c}: {}", self.message),
            (Some(l), None) => write!(f, "{l}: {}", self.message),
            _ => f.write_str(&self.message),
        }
    }
}

impl std::error::Error for ScriptError {}

impl ScriptError {
    fn at(message: String, pos: Position) -> Self {
        Self {
            message,
            line: pos.line(),
            column: pos.position(),
        }
    }

    fn plain(message: String) -> Self {
        Self {
            message,
            line: None,
            column: None,
        }
    }
}

type Fallible<T> = Result<T, Box<EvalAltResult>>;

fn fail<T>(message: String) -> Fallible<T> {
    Err(message.into())
}

/// A number from a script value: a float, or an integer taken as one.
fn num(d: &Dynamic, what: &str) -> Fallible<f64> {
    if let Ok(x) = d.as_float() {
        Ok(x)
    } else if let Ok(i) = d.as_int() {
        Ok(i as f64)
    } else {
        fail(format!("{what}: not a number ({})", d.type_name()))
    }
}

fn finite(x: f64, what: &str) -> Fallible<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        fail(format!("{what}: not finite"))
    }
}

/// `bezier_loop`'s curve from its control points and the parameters it is cut at.
fn bezier_loop(control: &Array, cuts: &Array) -> Fallible<BezierLoop> {
    const WHAT: &str = "bezier_loop point";
    let control = control
        .iter()
        .map(
            |c| match c.read_lock::<Array>().as_deref().map(Vec::as_slice) {
                Some([x, y]) => Ok([finite(num(x, WHAT)?, WHAT)?, finite(num(y, WHAT)?, WHAT)?]),
                _ => fail(format!("{WHAT}: not [x, y]")),
            },
        )
        .collect::<Fallible<Vec<_>>>()?;
    let cuts = cuts
        .iter()
        .map(|t| num(t, "bezier_loop cut"))
        .collect::<Fallible<Vec<_>>>()?;
    match BezierLoop::new(control, cuts) {
        Some(b) => Ok(b),
        None => fail(format!(
            "bezier_loop: 4 to {} points, the last the first again, and cuts that rise between \
                 0 and 1",
            scx_profile::MAX_BEZIER_CTRL
        )),
    }
}

/// A loft's ends and swell from its options map (`#{ leave: [a0, a1], strength: [s0, s1],
/// limit_swell: true, hold: "points", through: [[frame, profile]], rules: "saved" }`, any key left out for its default: no angle, strength 1,
/// `false`, `"all"`, no section between, `"new"`; `()` for
/// an end's angle 0), any other key refused.
fn loft_of(
    at: [Place; 2],
    profiles: [crate::taper::Profile; 2],
    how: &Map,
) -> Fallible<crate::loft::Loft> {
    let known = [
        "leave",
        "strength",
        "limit_swell",
        "hold",
        "through",
        "rules",
    ];
    if let Some(k) = how.keys().find(|k| !known.contains(&k.as_str())) {
        return fail(format!("loft: unknown option {k}"));
    }
    let pair = |key: &str, default: f64| -> Fallible<[f64; 2]> {
        let Some(d) = how.get(key) else {
            return Ok([default; 2]);
        };
        let a = d
            .read_lock::<Array>()
            .ok_or_else(|| -> Box<EvalAltResult> {
                format!("loft {key}: not [first, last]").into()
            })?;
        let one = |d: &Dynamic| {
            if d.is_unit() {
                Ok(default)
            } else {
                finite(num(d, key)?, key)
            }
        };
        match a.as_slice() {
            [x, y] => Ok([one(x)?, one(y)?]),
            _ => fail(format!("loft {key}: not [first, last]")),
        }
    };
    let limited = match how.get("limit_swell").map(Dynamic::as_bool) {
        None => false,
        Some(Ok(on)) => on,
        Some(Err(_)) => return fail("loft limit_swell: not true or false".to_string()),
    };
    let at_points = match how.get("hold").map(|d| d.clone().into_string()) {
        None => false,
        Some(Ok(hold)) if hold == "all" => false,
        Some(Ok(hold)) if hold == "points" => true,
        Some(_) => return fail("loft hold: not \"all\" or \"points\"".to_string()),
    };
    let saved = match how.get("rules").map(|d| d.clone().into_string()) {
        None => false,
        Some(Ok(rules)) if rules == "new" => false,
        Some(Ok(rules)) if rules == "saved" => true,
        Some(_) => return fail("loft rules: not \"new\" or \"saved\"".to_string()),
    };
    let through = match how.get("through") {
        None => Vec::new(),
        Some(d) => {
            let bad =
                || -> Box<EvalAltResult> { "loft through: not [[frame, profile], ...]".into() };
            let all = d.read_lock::<Array>().ok_or_else(bad)?;
            all.iter()
                .map(|s| {
                    let s = s.read_lock::<Array>().ok_or_else(bad)?;
                    let [f, p] = s.as_slice() else {
                        return Err(bad());
                    };
                    let f = f.clone().try_cast::<Place>().ok_or_else(bad)?;
                    let p = p.clone().try_cast::<crate::taper::Profile>();
                    Ok((f, p.ok_or_else(bad)?))
                })
                .collect::<Fallible<Vec<_>>>()?
        }
    };
    Ok(crate::loft::Loft {
        at,
        profiles,
        through,
        saved,
        leave: pair("leave", 0.0)?,
        strength: pair("strength", 1.0)?,
        limited,
        at_points,
    })
}

/// A railed loft from its script arguments ([`crate::railed`]): as many frames as profiles, each
/// rail an array of points; `fit` (`"scale"` or `"stretch"`) and `wires` (`"pieces"` or
/// `"nurbs"`), any other key refused.
fn railed_of(
    frames: &Array,
    profiles: &Array,
    rails: &Array,
    how: &Map,
) -> Fallible<crate::railed::Railed> {
    if let Some(k) = how.keys().find(|k| !["fit", "wires"].contains(&k.as_str())) {
        return fail(format!("rail_loft: unknown option {k}"));
    }
    let either = |key: &str, [no, yes]: [&str; 2]| match how.get(key) {
        None => Ok(false),
        Some(d) => match d.clone().into_string() {
            Ok(s) if s == no => Ok(false),
            Ok(s) if s == yes => Ok(true),
            _ => fail(format!("rail_loft {key}: not {no} or {yes}")),
        },
    };
    if frames.len() != profiles.len() {
        return fail("rail_loft: not one frame per profile".to_string());
    }
    let sections = frames
        .iter()
        .zip(profiles)
        .map(|(f, p)| {
            match (
                f.clone().try_cast::<Place>(),
                p.clone().try_cast::<crate::taper::Profile>(),
            ) {
                (Some(f), Some(p)) => Ok((f, p)),
                _ => fail("rail_loft: a section is a frame and a profile".to_string()),
            }
        })
        .collect::<Fallible<Vec<_>>>()?;
    let rails = rails
        .iter()
        .map(|r| {
            let r = r
                .read_lock::<Array>()
                .ok_or_else(|| -> Box<EvalAltResult> { "rail_loft: a rail is points".into() })?;
            r.iter()
                .map(|p| {
                    let p = p
                        .read_lock::<Array>()
                        .ok_or_else(|| -> Box<EvalAltResult> {
                            "rail_loft: a rail's point is [x, y, z]".into()
                        })?;
                    vec3(&p, "rail_loft: a rail's point")
                })
                .collect::<Fallible<Vec<_>>>()
        })
        .collect::<Fallible<Vec<_>>>()?;
    Ok(crate::railed::Railed {
        sections,
        rails,
        stretch: either("fit", ["scale", "stretch"])?,
        nurbs: either("wires", ["pieces", "nurbs"])?,
    })
}

fn vec3(a: &Array, what: &str) -> Fallible<[f64; 3]> {
    match a.as_slice() {
        [x, y, z] => Ok([
            finite(num(x, what)?, what)?,
            finite(num(y, what)?, what)?,
            finite(num(z, what)?, what)?,
        ]),
        _ => fail(format!("{what}: not three numbers")),
    }
}

/// A point's value from a script value.
fn value(d: &Dynamic, what: &str) -> Fallible<Value> {
    if d.is_string() {
        Ok(Value::Text(d.to_string()))
    } else {
        Ok(Value::Num(finite(num(d, what)?, what)?))
    }
}

/// A frame's x hint when the script gives none: the world x axis, or y where z is near x.
fn hint(z: [f64; 3]) -> [f64; 3] {
    let len = fmath::hypot(fmath::hypot(z[0], z[1]), z[2]);
    if len > 0.0 && (z[0] / len).abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    }
}

/// What a script run builds up.
#[derive(Default)]
struct State {
    case: Case,
    /// The point asked for.
    asked: Point,
}

impl State {
    fn push(&mut self, node: Node) -> Shape {
        self.case.nodes.push(node);
        Shape(self.case.nodes.len() - 1)
    }

    fn known(&self, s: Shape) -> Fallible<usize> {
        if s.0 < self.case.nodes.len() {
            Ok(s.0)
        } else {
            fail(format!("shape {} is not of this case", s.0))
        }
    }

    fn declare(&mut self, p: Param) -> Fallible<Value> {
        if self.case.params.iter().any(|q| q.name == p.name) {
            return fail(format!("param {}: declared twice", p.name));
        }
        if !p.admits(&p.default) {
            return fail(format!(
                "param {}: default {} outside its range",
                p.name,
                p.default.text()
            ));
        }
        let v = self
            .asked
            .get(&p.name)
            .cloned()
            .unwrap_or_else(|| p.default.clone());
        if !p.admits(&v) {
            return fail(format!(
                "param {} = {}: outside its range",
                p.name,
                v.text()
            ));
        }
        self.case.point.insert(p.name.clone(), v.clone());
        self.case.params.push(p);
        Ok(v)
    }
}

/// `expect`'s `volume: [v, tol]`: a volume and an allowance above 0.
fn volume_of(v: &Dynamic) -> Fallible<(f64, f64)> {
    let Some(a) = v.read_lock::<Array>() else {
        return fail("expect volume: not [v, tol]".to_string());
    };
    let [volume, tol] = a.as_slice() else {
        return fail("expect volume: not [v, tol]".to_string());
    };
    let volume = finite(num(volume, "expect volume")?, "expect volume")?;
    let tol = finite(num(tol, "expect volume tol")?, "expect volume tol")?;
    if tol <= 0.0 {
        return fail(format!("expect volume tol: {tol} is not above 0"));
    }
    Ok((volume, tol))
}

/// The other shape an expectation names, by its node.
fn other_shape(v: &Dynamic, what: &str) -> Fallible<usize> {
    match v.clone().try_cast::<Shape>() {
        Some(s) => Ok(s.0),
        None => fail(format!("{what}: not a shape")),
    }
}

/// `expect`'s `apart: [shape, distance, tol]`: the distance and its allowance, both above 0.
fn apart_of(v: &Dynamic) -> Fallible<Apart> {
    let Some(a) = v.read_lock::<Array>() else {
        return fail("expect apart: not [shape, distance, tol]".to_string());
    };
    let [to, distance, tol] = a.as_slice() else {
        return fail("expect apart: not [shape, distance, tol]".to_string());
    };
    let to = other_shape(to, "expect apart")?;
    let above_0 = |v: &Dynamic, what: &str| -> Fallible<f64> {
        let x = finite(num(v, what)?, what)?;
        if x > 0.0 {
            Ok(x)
        } else {
            fail(format!("{what}: {x} is not above 0"))
        }
    };
    Ok(Apart {
        to,
        stand: Stand::Clear {
            distance: above_0(distance, "expect apart distance")?,
            tol: above_0(tol, "expect apart tol")?,
        },
    })
}

fn expect_of(node: usize, m: &Map) -> Fallible<Expect> {
    let mut e = Expect {
        node,
        ..Expect::default()
    };
    for (k, v) in m {
        match k.as_str() {
            "check" => match v.to_string().as_str() {
                "clean" => e.clean = true,
                other => return fail(format!("expect check: {other} is not \"clean\"")),
            },
            "faces" | "edges" | "vertices" | "solids" | "seams" => {
                let n = v
                    .as_int()
                    .ok()
                    .and_then(|i| usize::try_from(i).ok())
                    .ok_or_else(|| format!("expect {k}: not a count"))?;
                match k.as_str() {
                    "faces" => e.faces = Some(n),
                    "edges" => e.edges = Some(n),
                    "solids" => e.solids = Some(n),
                    "seams" => e.seams = Some(n),
                    _ => e.vertices = Some(n),
                }
            }
            "volume" => e.volume = Some(volume_of(v)?),
            "apart" | "overlaps" => {
                if e.apart.is_some() {
                    return fail("expect: apart and overlaps together".to_string());
                }
                e.apart = Some(if k == "apart" {
                    apart_of(v)?
                } else {
                    Apart {
                        to: other_shape(v, "expect overlaps")?,
                        stand: Stand::Overlap,
                    }
                });
            }
            "rails" => {
                let Some(r) = v.read_lock::<Map>() else {
                    return fail("expect rails: not a map of path, angle and tol".to_string());
                };
                e.rails = Some(rails_of(&r)?);
            }
            "smooth" => {
                let Some(r) = v.read_lock::<Map>() else {
                    return fail("expect smooth: not a map of near, within and angle".to_string());
                };
                e.smooth = Some(smooth_of(&r)?);
            }
            "reduced" => {
                e.reduced = Some(
                    v.clone()
                        .into_string()
                        .ok()
                        .filter(|why| !why.is_empty())
                        .ok_or("expect reduced: no reason given")?,
                );
            }
            other => return fail(format!("expect: no key {other}")),
        }
    }
    Ok(e)
}

/// A point given as `[x, y, z]`.
pub(crate) fn point3(d: &Dynamic, what: &str) -> Fallible<[f64; 3]> {
    let Some(a) = d.read_lock::<Array>() else {
        return fail(format!("{what}: not a point"));
    };
    vec3(&a, what)
}

/// A tangency gate ([`SmoothNear`]): `#{ near: [x, y, z], within: mm, angle: degrees }`.
fn smooth_of(m: &Map) -> Fallible<SmoothNear> {
    let (mut near, mut within, mut angle) = (None, None, None);
    for (k, v) in m {
        let above_0 = || -> Fallible<f64> {
            num(v, &format!("expect smooth {k}")).and_then(|x| {
                if x.is_finite() && x > 0.0 {
                    Ok(x)
                } else {
                    fail(format!("expect smooth {k}: not a number above 0"))
                }
            })
        };
        match k.as_str() {
            "near" => near = Some(point3(v, "expect smooth near")?),
            "within" => within = Some(above_0()?),
            "angle" => angle = Some(above_0()?),
            other => return fail(format!("expect smooth: no key {other}")),
        }
    }
    let (Some(near), Some(within), Some(angle)) = (near, within, angle) else {
        return fail("expect smooth: near, within and angle are all needed".to_string());
    };
    Ok(SmoothNear {
        near,
        within,
        angle,
    })
}

/// A rails gate ([`crate::law`]): `#{ path: [..], angle: degrees, tol: mm }`, each piece of
/// the path `#{ line: [a, b] }` or `#{ arc: [centre, axis, from, sweep] }`.
fn rails_of(m: &Map) -> Fallible<Rails> {
    let (mut path, mut angle, mut tol) = (None, None, None);
    for (k, v) in m {
        match k.as_str() {
            "path" => {
                let Some(a) = v.read_lock::<Array>() else {
                    return fail("expect rails path: not a list".to_string());
                };
                let mut pieces = Vec::new();
                for p in a.iter() {
                    let Some(p) = p.read_lock::<Map>() else {
                        return fail("expect rails path: a piece is not a map".to_string());
                    };
                    let piece = match (p.get("line"), p.get("arc"), p.len()) {
                        (Some(l), None, 1) => {
                            match l.read_lock::<Array>().as_deref().map(Vec::as_slice) {
                                Some([a, b]) => {
                                    Piece::Line(point3(a, "rails line")?, point3(b, "rails line")?)
                                }
                                _ => return fail("expect rails line: not [a, b]".to_string()),
                            }
                        }
                        (None, Some(c), 1) => {
                            match c.read_lock::<Array>().as_deref().map(Vec::as_slice) {
                                Some([c, n, f, w]) => Piece::Arc {
                                    centre: point3(c, "rails arc centre")?,
                                    axis: point3(n, "rails arc axis")?,
                                    from: point3(f, "rails arc from")?,
                                    sweep: num(w, "rails arc sweep")?,
                                },
                                _ => {
                                    return fail(
                                        "expect rails arc: not [centre, axis, from, sweep]"
                                            .to_string(),
                                    );
                                }
                            }
                        }
                        _ => {
                            return fail(
                                "expect rails path: a piece is not #{ line } or #{ arc }"
                                    .to_string(),
                            );
                        }
                    };
                    piece.check()?;
                    pieces.push(piece);
                }
                path = Some(pieces);
            }
            "angle" => angle = Some(num(v, "expect rails angle")?),
            "tol" => tol = Some(num(v, "expect rails tol")?),
            other => return fail(format!("expect rails: no key {other}")),
        }
    }
    let (Some(path), Some(angle), Some(tol)) = (path, angle, tol) else {
        return fail("expect rails: path, angle and tol are all needed".to_string());
    };
    if path.is_empty() {
        return fail("expect rails: an empty path".to_string());
    }
    if !(angle > 0.0 && angle < 180.0) {
        return fail(format!("expect rails angle: {angle} is not in (0, 180)"));
    }
    if !(tol.is_finite() && tol > 0.0) {
        return fail(format!("expect rails tol: {tol} is not above 0"));
    }
    Ok(Rails { path, angle, tol })
}

fn values(d: &Dynamic, what: &str) -> Fallible<Vec<Value>> {
    let Some(a) = d.read_lock::<Array>() else {
        return fail(format!("{what}: not a list"));
    };
    a.iter().map(|v| value(v, what)).collect()
}

fn point_of(m: &Map) -> Fallible<Point> {
    m.iter()
        .map(|(k, v)| Ok((k.to_string(), value(v, k)?)))
        .collect()
}

/// The joints a blend's second argument gives: one selection (`between(..)`, `in_plane(..)`,
/// `meeting(..)`, `convex(..)`, `concave(..)`), or a non-empty array of them.
fn joints_of(name: &str, d: &Dynamic) -> Fallible<Vec<Edges>> {
    if let Some(j) = d.clone().try_cast::<Joint>() {
        return Ok(vec![j.0]);
    }
    let Some(a) = d.read_lock::<Array>() else {
        return fail(format!(
            "{name}: the edges are between(..), in_plane(..), meeting(..), convex(..), concave(..), loft_seams(..), on_side(..) or an array of them, not {}",
            d.type_name()
        ));
    };
    if a.is_empty() {
        return fail(format!("{name}: an empty array of joints"));
    }
    a.iter()
        .map(|x| {
            x.clone().try_cast::<Joint>().map(|j| j.0).ok_or_else(|| {
                format!(
                    "{name}: the array holds {}, not a selection such as between(..)",
                    x.type_name()
                )
                .into()
            })
        })
        .collect()
}

/// The `[t, r]` pairs of a round law's `law` option.
fn stations_of(name: &str, d: &Dynamic) -> Fallible<Vec<[f64; 2]>> {
    let Some(a) = d.read_lock::<Array>() else {
        return fail(format!("{name} law: not a list of [t, r] stations"));
    };
    a.iter()
        .map(|s| {
            let Some(p) = s.read_lock::<Array>() else {
                return fail(format!("{name} law: a station is not [t, r]"));
            };
            match p.as_slice() {
                [t, r] => Ok([
                    finite(num(t, "law station t")?, "law station t")?,
                    num(r, "law station r")?,
                ]),
                _ => fail(format!("{name} law: a station is not [t, r]")),
            }
        })
        .collect()
}

/// What a blend's options map asks for: the overflow law, if any, and a round's radius law
/// (`law`, `smooth`, `start`, `along`, `each`; [`crate::law`]) from `size`, its radius at the start, and
/// the setback of its corners.
#[derive(Default)]
struct Options {
    overflow: Option<Overflow>,
    wall_foot: Option<Foot>,
    extension: Option<Extension>,
    one_plane: bool,
    by_radius: bool,
    law: Option<Law>,
    setback: Option<f64>,
    turns_set_back: bool,
}

/// One selection's own law in a round's `each` list: a map of `radius`, `law` and `start`, any
/// left out as the round `name` itself gives it (its `size` and `law`).
fn own_law(name: &str, own: &Dynamic, size: f64, law: &Law) -> Fallible<Law> {
    let Some(m) = own.read_lock::<Map>() else {
        return fail(format!("{name} each: a law is not a map"));
    };
    let (mut r0, mut rest, mut start): (f64, Vec<[f64; 2]>, _) = (
        size,
        law.stations.iter().skip(1).copied().collect(),
        law.start,
    );
    for (k, v) in m.iter() {
        match k.as_str() {
            "radius" => r0 = finite(num(v, "each radius")?, "each radius")?,
            "law" => rest = stations_of(name, v)?,
            "start" => {
                let Some(a) = v.read_lock::<Array>() else {
                    return fail(format!("{name} each start: not a point"));
                };
                start = vec3(&a, "start")?;
            }
            other => return fail(format!("{name} each: no key {other}")),
        }
    }
    Law::new(r0, &rest, law.smooth, start).map_err(|e| format!("{name} each: {e}").into())
}

/// The [`Options`] of the map `m`, given to the blend `name` of size `size`.
fn options_of(name: &str, kind: BlendKind, m: &Map, size: f64) -> Fallible<Options> {
    let (mut overflow, mut wall_foot, mut extension, mut setback) = (None, None, None, None);
    let mut turns_set_back = false;
    let (mut one_plane, mut by_radius) = (false, false);
    let (mut stations, mut smooth, mut start) = (None, None, None);
    let (mut along, mut each, mut laws) = (None, None, None);
    for (k, v) in m {
        match k.as_str() {
            "overflow" => {
                let law = v.to_string();
                overflow = Some(Overflow::named(&law).ok_or_else(|| {
                    format!("{name} overflow: {law} is not \"keep_edges\" or \"roll_past\"")
                })?);
            }
            "wall_foot" => {
                let foot = v.to_string();
                wall_foot = Some(Foot::named(&foot).ok_or_else(|| {
                    format!("{name} wall_foot: {foot} is not \"stop\" or \"cut_under\"")
                })?);
            }
            "surface" => {
                let law = v.to_string();
                extension = Some(Extension::named(&law).ok_or_else(|| {
                    format!("{name} surface: {law} is not \"tangent\" or \"follow\"")
                })?);
            }
            "one_plane" => {
                one_plane = v
                    .as_bool()
                    .map_err(|_| format!("{name} one_plane: not true or false"))?;
                if one_plane && kind != BlendKind::Chamfer {
                    return fail(format!("{name}: one_plane is a chamfer's"));
                }
            }
            "size" => {
                if kind != BlendKind::Chamfer {
                    return fail(format!("{name}: size is a chamfer's"));
                }
                let how = v.to_string();
                by_radius = match how.as_str() {
                    "distance" => false,
                    "radius" => true,
                    _ => {
                        return fail(format!(
                            "{name} size: {how} is not \"distance\" or \"radius\""
                        ));
                    }
                };
            }
            "law" => stations = Some(stations_of(name, v)?),
            "setback" => {
                let d = finite(num(v, "setback")?, "setback")?;
                if d <= 0.0 {
                    return fail(format!("{name} setback: {d} is not above 0"));
                }
                setback = Some(d);
            }
            "corner" => {
                let corner = v.to_string();
                if corner != "setback" {
                    return fail(format!("{name} corner: {corner} is not \"setback\""));
                }
                turns_set_back = true;
            }
            "smooth" => {
                smooth = Some(
                    v.as_bool()
                        .map_err(|_| format!("{name} smooth: not true or false"))?,
                );
            }
            "along" => {
                along = Some(
                    v.as_bool()
                        .map_err(|_| format!("{name} along: not true or false"))?,
                );
            }
            "each" => {
                (each, laws) = if let Some(list) = v.read_lock::<Array>() {
                    if list.is_empty() {
                        return fail(format!("{name} each: no laws"));
                    }
                    (Some(true), Some(list.clone()))
                } else {
                    let on = v
                        .as_bool()
                        .map_err(|_| format!("{name} each: not true, false or a list of laws"))?;
                    (Some(on), None)
                };
            }
            "start" => {
                let Some(a) = v.read_lock::<Array>() else {
                    return fail(format!("{name} start: not a point"));
                };
                start = Some(vec3(&a, "start")?);
            }
            other => return fail(format!("{name} options: no key {other}")),
        }
    }
    if (along.is_some() || each.is_some()) && stations.is_none() {
        return fail(format!("{name}: along and each go with a law"));
    }
    if along == Some(true) && each == Some(true) {
        return fail(format!(
            "{name}: along and each are two ways to give one law"
        ));
    }
    let law = match (stations, smooth, start) {
        (None, None, None) => None,
        (Some(rest), smooth, Some(start)) => {
            if kind != BlendKind::Round {
                return fail(format!("{name}: a radius law is a round's"));
            }
            let mut law = Law::new(size, &rest, smooth.unwrap_or(false), start)
                .map_err(|e| format!("{name}: {e}"))?;
            law.along = along.unwrap_or(false);
            law.each = each.unwrap_or(false);
            for own in laws.iter().flatten() {
                law.laws.push(own_law(name, own, size, &law)?);
            }
            Some(law)
        }
        (None, _, _) => return fail(format!("{name}: smooth and start go with a law")),
        (Some(_), _, None) => return fail(format!("{name} law: no start point")),
    };
    if law.is_some() && setback.is_some() {
        return fail(format!("{name}: a setback does not go with a radius law"));
    }
    Ok(Options {
        overflow,
        wall_foot,
        extension,
        one_plane,
        by_radius,
        law,
        setback,
        turns_set_back,
    })
}

/// A height above 0.
fn height_of(d: &Dynamic, what: &str) -> Fallible<f64> {
    let h = finite(num(d, what)?, what)?;
    if h > 0.0 {
        Ok(h)
    } else {
        fail(format!("{what}: {h} is not above 0"))
    }
}

/// Declares a blend node: `round` or `chamfer` of `body` over the joints given, with the
/// options map's overflow law, a round's radius law and its corners' setback if given.
fn blend(
    state: &Rc<Mutex<State>>,
    name: &str,
    kind: BlendKind,
    body: Shape,
    joints: &Dynamic,
    size: &Dynamic,
    opts: Option<&Map>,
) -> Fallible<Shape> {
    let joints = joints_of(name, joints)?;
    let sizes: Vec<f64> = match size.read_lock::<Array>() {
        Some(own) => own
            .iter()
            .map(|r| finite(num(r, "blend size")?, "blend size"))
            .collect::<Fallible<_>>()?,
        None => Vec::new(),
    };
    let size = match sizes.first() {
        Some(&first) => first,
        None => finite(num(size, "blend size")?, "blend size")?,
    };
    if !sizes.is_empty() && (kind != BlendKind::Round || opts.is_some()) {
        return fail(format!(
            "{name}: a size for each selection is a plain round's"
        ));
    }
    if !sizes.is_empty() && sizes.len() != joints.len() {
        return fail(format!(
            "{name}: {} sizes for {} selections",
            sizes.len(),
            joints.len()
        ));
    }
    let Options {
        overflow,
        wall_foot,
        extension,
        one_plane,
        by_radius,
        law,
        setback,
        turns_set_back,
    } = match opts {
        Some(m) => options_of(name, kind, m, size)?,
        None => Options::default(),
    };
    if let Some(l) = &law
        && !l.laws.is_empty()
        && l.laws.len() != joints.len()
    {
        return fail(format!(
            "{name} each: {} laws for {} selections",
            l.laws.len(),
            joints.len()
        ));
    }
    let kind = if by_radius {
        BlendKind::ChamferByRadius
    } else {
        kind
    };
    let mut st = state.lock().unwrap_or_else(PoisonError::into_inner);
    let body = st.known(body)?;
    for j in &joints {
        for n in j.shapes() {
            st.known(Shape(n))?;
        }
    }
    Ok(st.push(Node::Blend {
        body,
        from: joints,
        kind,
        size,
        sizes,
        overflow,
        wall_foot,
        extension,
        one_plane,
        law,
        setback,
        turns_set_back,
    }))
}

#[expect(clippy::too_many_lines, reason = "the list of what a script can call")]
fn engine(state: &Rc<Mutex<State>>) -> Engine {
    let mut e = Engine::new_raw();
    for module in [
        CorePackage::new().as_shared_module(),
        LogicPackage::new().as_shared_module(),
        BasicArrayPackage::new().as_shared_module(),
        BasicMapPackage::new().as_shared_module(),
        MoreStringPackage::new().as_shared_module(),
    ] {
        e.register_global_module(module);
    }
    e.set_max_operations(MAX_OPERATIONS)
        .set_max_call_levels(64)
        .set_max_expr_depths(64, 32)
        .set_max_string_size(1 << 16)
        .set_max_array_size(1 << 16)
        .set_max_map_size(1 << 12);
    e.on_print(|_| {});
    e.on_debug(|_, _, _| {});
    e.register_type_with_name::<Shape>("Shape")
        .register_type_with_name::<Joint>("Joint")
        .register_type_with_name::<Pick>("Face")
        .register_type_with_name::<Place>("Frame");
    crate::taper::register(&mut e);
    crate::swept::register(&mut e);

    // Maths: scx's own, the same bits on every platform.
    e.register_fn("sin", fmath::sin)
        .register_fn("cos", fmath::cos)
        .register_fn("tan", fmath::tan)
        .register_fn("asin", fmath::asin)
        .register_fn("acos", fmath::acos)
        .register_fn("atan", fmath::atan)
        .register_fn("atan2", fmath::atan2)
        .register_fn("hypot", fmath::hypot)
        .register_fn("sqrt", f64::sqrt)
        .register_fn("sin_deg", |d: f64| fmath::sin(d.to_radians()))
        .register_fn("cos_deg", |d: f64| fmath::cos(d.to_radians()))
        .register_fn("pi", || core::f64::consts::PI)
        .register_fn("steps", |lo: f64, hi: f64, n: i64| -> Fallible<Array> {
            match n {
                1 => Ok(vec![Dynamic::from_float(lo)]),
                2..=10_000 => {
                    let k = (n - 1) as f64;
                    Ok((0..n)
                        .map(|i| Dynamic::from_float(lo + (hi - lo) * (i as f64) / k))
                        .collect())
                }
                _ => fail(format!("steps: {n} steps")),
            }
        });

    let s = Rc::clone(state);
    e.register_fn(
        "describe",
        move |name: ImmutableString, about: ImmutableString| {
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            st.case.name = name.to_string();
            st.case.about = about.to_string();
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "param",
        move |name: ImmutableString, default: Dynamic, opts: Map| -> Fallible<f64> {
            let get = |k: &str| opts.get(k).map(|d| num(d, k)).transpose();
            let (Some(min), Some(max)) = (get("min")?, get("max")?) else {
                return fail(format!("param {name}: needs min and max"));
            };
            let unit = opts
                .get("unit")
                .map_or_else(String::new, ToString::to_string);
            let p = Param {
                name: name.to_string(),
                default: Value::Num(num(&default, &name)?),
                range: Range::Number { min, max, unit },
            };
            match s
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .declare(p)?
            {
                Value::Num(x) => Ok(x),
                Value::Text(t) => fail(format!("param {name}: {t} is not a number")),
            }
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "choice",
        move |name: ImmutableString,
              default: ImmutableString,
              options: Array|
              -> Fallible<ImmutableString> {
            let options: Vec<String> = options.iter().map(ToString::to_string).collect();
            let p = Param {
                name: name.to_string(),
                default: Value::Text(default.to_string()),
                range: Range::Choice(options),
            };
            match s
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .declare(p)?
            {
                Value::Text(t) => Ok(t.into()),
                Value::Num(x) => fail(format!("choice {name}: {x} is not an option")),
            }
        },
    );

    e.register_fn("frame", |o: Array, z: Array| -> Fallible<Place> {
        let z = vec3(&z, "frame z")?;
        Ok(Place {
            origin: vec3(&o, "frame origin")?,
            z,
            x: hint(z),
        })
    });
    e.register_fn("frame", |o: Array, z: Array, x: Array| -> Fallible<Place> {
        Ok(Place {
            origin: vec3(&o, "frame origin")?,
            z: vec3(&z, "frame z")?,
            x: vec3(&x, "frame x")?,
        })
    });

    let s = Rc::clone(state);
    e.register_fn(
        "cylinder",
        move |at: Place, radius: Dynamic, height: Dynamic| -> Fallible<Shape> {
            let node = Node::Cylinder {
                at,
                radius: finite(num(&radius, "radius")?, "radius")?,
                height: finite(num(&height, "height")?, "height")?,
            };
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "sphere",
        move |at: Place, radius: Dynamic| -> Fallible<Shape> {
            let node = Node::Sphere {
                at,
                radius: finite(num(&radius, "radius")?, "radius")?,
            };
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "torus",
        move |at: Place, major: Dynamic, minor: Dynamic| -> Fallible<Shape> {
            let node = Node::Torus {
                at,
                major: finite(num(&major, "major radius")?, "major radius")?,
                minor: finite(num(&minor, "minor radius")?, "minor radius")?,
            };
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "box",
        move |at: Place, x: Dynamic, y: Dynamic, z: Dynamic| -> Fallible<Shape> {
            let size = [
                finite(num(&x, "box x")?, "box x")?,
                finite(num(&y, "box y")?, "box y")?,
                finite(num(&z, "box z")?, "box z")?,
            ];
            Ok(s.lock()
                .unwrap_or_else(PoisonError::into_inner)
                .push(Node::Block { at, size }))
        },
    );
    let s = Rc::clone(state);
    let make = move |at: Place,
                     profile: crate::taper::Profile,
                     height: &Dynamic,
                     draft: &Dynamic,
                     corner: crate::taper::CornerRule|
          -> Fallible<Shape> {
        let node = Node::Tapered(crate::taper::Tapered {
            at,
            profile,
            height: finite(num(height, "height")?, "height")?,
            draft: finite(num(draft, "draft")?, "draft")?,
            corner,
        });
        Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
    };
    let plain = make.clone();
    e.register_fn(
        "tapered",
        move |at: Place, profile: crate::taper::Profile, height: Dynamic, draft: Dynamic| {
            plain(
                at,
                profile,
                &height,
                &draft,
                crate::taper::CornerRule::Extend,
            )
        },
    );
    e.register_fn(
        "tapered",
        move |at: Place,
              profile: crate::taper::Profile,
              height: Dynamic,
              draft: Dynamic,
              corner: ImmutableString|
              -> Fallible<Shape> {
            let corner = match corner.as_str() {
                "extend" => crate::taper::CornerRule::Extend,
                "tangent" => crate::taper::CornerRule::Tangent,
                other => return fail(format!("corner: {other} is neither extend nor tangent")),
            };
            make(at, profile, &height, &draft, corner)
        },
    );
    for with_ends in [false, true] {
        let s = Rc::clone(state);
        let make = move |a: Place,
                         pa: crate::taper::Profile,
                         b: Place,
                         pb: crate::taper::Profile,
                         how: &Map|
              -> Fallible<Shape> {
            let node = Node::Loft(loft_of([a, b], [pa, pb], how)?);
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        };
        if with_ends {
            e.register_fn(
                "loft",
                move |a: Place,
                      pa: crate::taper::Profile,
                      b: Place,
                      pb: crate::taper::Profile,
                      how: Map| make(a, pa, b, pb, &how),
            );
        } else {
            e.register_fn(
                "loft",
                move |a: Place, pa: crate::taper::Profile, b: Place, pb: crate::taper::Profile| {
                    make(a, pa, b, pb, &Map::new())
                },
            );
        }
    }
    let s = Rc::clone(state);
    let make = move |f: &Array, p: &Array, r: &Array, how: &Map| -> Fallible<Shape> {
        let node = Node::Railed(railed_of(f, p, r, how)?);
        Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
    };
    let plain = make.clone();
    e.register_fn("rail_loft", move |f: Array, p: Array, r: Array| {
        plain(&f, &p, &r, &Map::new())
    });
    e.register_fn(
        "rail_loft",
        move |f: Array, p: Array, r: Array, how: Map| make(&f, &p, &r, &how),
    );
    for (name, op) in [
        ("union", Op::Union),
        ("subtract", Op::Subtract),
        ("intersect", Op::Intersect),
        ("imprint", Op::Imprint),
    ] {
        let s = Rc::clone(state);
        e.register_fn(name, move |a: Shape, b: Shape| -> Fallible<Shape> {
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let (a, b) = (st.known(a)?, st.known(b)?);
            Ok(st.push(Node::Boolean { op, a, b }))
        });
    }
    let s = Rc::clone(state);
    e.register_fn(
        "revolved",
        move |at: Place, profile: crate::taper::Profile| -> Shape {
            s.lock()
                .unwrap_or_else(PoisonError::into_inner)
                .push(Node::Revolved(crate::revolved::Revolved { at, profile }))
        },
    );
    let s = Rc::clone(state);
    let pull = move |at: Place, profile: Drawn, height: &Dynamic| -> Fallible<Shape> {
        let height = height_of(height, "extruded height")?;
        Ok(s.lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push(Node::Extruded(crate::extruded::Extruded {
                at,
                profile,
                height,
            })))
    };
    let pull_loop = pull.clone();
    e.register_fn(
        "extruded",
        move |at: Place, profile: crate::taper::Profile, height: Dynamic| {
            pull(at, Drawn::Profile(profile), &height)
        },
    );
    e.register_type_with_name::<BezierLoop>("BezierLoop");
    e.register_fn(
        "extruded",
        move |at: Place, profile: BezierLoop, height: Dynamic| {
            pull_loop(at, Drawn::BezierLoop(profile), &height)
        },
    );
    e.register_fn("bezier_loop", |control: Array| {
        bezier_loop(&control, &Array::new())
    })
    .register_fn("bezier_loop", |control: Array, cuts: Array| {
        bezier_loop(&control, &cuts)
    });
    let s = Rc::clone(state);
    e.register_fn(
        "raised",
        move |body: Shape, point: Array, normal: Array, height: Dynamic| -> Fallible<Shape> {
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let node = Node::Raised(crate::extruded::Raised {
                body: st.known(body)?,
                point: vec3(&point, "raised point")?,
                normal: vec3(&normal, "raised normal")?,
                height: height_of(&height, "raised height")?,
            });
            Ok(st.push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "turned",
        move |body: Shape, point: Array, axis: Array, angle: Dynamic| -> Fallible<Shape> {
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let node = Node::Turned(crate::revolved::Turned {
                body: st.known(body)?,
                point: vec3(&point, "turned point")?,
                axis: vec3(&axis, "turned axis")?,
                angle: finite(num(&angle, "turned angle")?, "turned angle")?,
            });
            Ok(st.push(node))
        },
    );
    let s = Rc::clone(state);
    let placed = move |body: Shape, how: crate::moved::How| -> Fallible<Shape> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        let body = st.known(body)?;
        Ok(st.push(Node::Moved(crate::moved::Moved { body, how })))
    };
    let place = placed.clone();
    e.register_fn(
        "mirrored",
        move |body: Shape, point: Array, normal: Array| -> Fallible<Shape> {
            let how = crate::moved::How::Mirrored {
                point: vec3(&point, "mirrored point")?,
                normal: vec3(&normal, "mirrored normal")?,
            };
            place(body, how)
        },
    );
    let place = placed.clone();
    e.register_fn("moved", move |body: Shape, by: Array| -> Fallible<Shape> {
        let by = vec3(&by, "moved by")?;
        place(body, crate::moved::How::Shifted { by })
    });
    e.register_fn(
        "scaled",
        move |body: Shape, point: Array, factor: Dynamic| -> Fallible<Shape> {
            let point = vec3(&point, "scaled point")?;
            let factor = finite(num(&factor, "scaled factor")?, "scaled factor")?;
            if factor <= 0.0 {
                return fail("scaled: the factor is above 0".to_string());
            }
            placed(body, crate::moved::How::Scaled { point, factor })
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "screw",
        move |at: Place,
              profile: crate::taper::Profile,
              pitch: Dynamic,
              turns: Dynamic|
              -> Fallible<Shape> {
            let node = Node::Threaded(crate::moved::Threaded {
                section: crate::revolved::Revolved { at, profile },
                pitch: finite(num(&pitch, "screw pitch")?, "screw pitch")?,
                turns: finite(num(&turns, "screw turns")?, "screw turns")?,
            });
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn("bodies", move |all: Array| -> Fallible<Shape> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        let mut parts = Vec::with_capacity(all.len());
        for shape in all {
            let Some(shape) = shape.try_cast::<Shape>() else {
                return fail("bodies: a list of shapes".to_string());
            };
            let node = st.known(shape)?;
            if parts.contains(&node) || st.case.parts(node).is_some() {
                return fail(format!(
                    "bodies: shape {node} twice, or itself several bodies"
                ));
            }
            parts.push(node);
        }
        if parts.len() < 2 {
            return fail("bodies: two shapes or more".to_string());
        }
        Ok(st.push(Node::Bodies(parts)))
    });
    for way in [crate::push::Way::Push, crate::push::Way::Offset] {
        let s = Rc::clone(state);
        e.register_fn(
            way.name(),
            move |body: Shape, faces: Dynamic, by: Dynamic| -> Fallible<Shape> {
                let what = way.name();
                let list = match faces.clone().try_cast::<Array>() {
                    Some(list) => list,
                    None => vec![faces],
                };
                let faces = list
                    .into_iter()
                    .map(|f| match f.try_cast::<Pick>() {
                        Some(f @ Pick::Face(..)) => Ok(f),
                        _ => fail(format!("{what}: the faces are face(primitive, name)")),
                    })
                    .collect::<Fallible<Vec<Pick>>>()?;
                if faces.is_empty() {
                    return fail(format!("{what}: no face given"));
                }
                let by = finite(num(&by, what)?, what)?;
                let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
                let body = st.known(body)?;
                Ok(st.push(Node::Pushed(crate::push::Pushed {
                    body,
                    faces,
                    by,
                    way,
                })))
            },
        );
    }
    let s = Rc::clone(state);
    e.register_fn(
        "sheet",
        move |at: Place, path: crate::swept::Path, width: Dynamic| -> Fallible<Shape> {
            let width = finite(num(&width, "sheet width")?, "sheet width")?;
            let sheet = crate::sheet::Sheet { at, path, width };
            if sheet.piece().is_none() {
                return fail(
                    "sheet: the path is line(..) or arc_path(..) of less than 360 degrees, the width above 0"
                        .to_string(),
                );
            }
            Ok(s.lock()
                .unwrap_or_else(PoisonError::into_inner)
                .push(Node::Sheet(sheet)))
        },
    );
    let s = Rc::clone(state);
    e.register_fn("stitch", move |all: Array| -> Fallible<Shape> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        let mut parts = Vec::with_capacity(all.len());
        for shape in all {
            let Some(shape) = shape.try_cast::<Shape>() else {
                return fail("stitch: a list of sheets".to_string());
            };
            parts.push(st.known(shape)?);
        }
        if parts.len() < 2 {
            return fail("stitch: two sheets or more".to_string());
        }
        Ok(st.push(Node::Stitched(parts)))
    });
    let s = Rc::clone(state);
    e.register_fn(
        "thicken",
        move |body: Shape, out: Dynamic, inside: Dynamic| -> Fallible<Shape> {
            let out = finite(num(&out, "thicken out")?, "thicken out")?;
            let inside = finite(num(&inside, "thicken inside")?, "thicken inside")?;
            if out < 0.0 || inside < 0.0 || out + inside <= 0.0 {
                return fail("thicken: two walls, neither below 0 nor both 0".to_string());
            }
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let body = st.known(body)?;
            Ok(st.push(Node::Thickened(crate::sheet::Thick { body, out, inside })))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "trim",
        move |body: Shape, tool: Shape, keep: Array| -> Fallible<Shape> {
            let keep = keep
                .iter()
                .map(|p| point3(p, "trim point"))
                .collect::<Fallible<Vec<_>>>()?;
            if keep.is_empty() {
                return fail("trim: no point to keep a region by".to_string());
            }
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let (body, tool) = (st.known(body)?, st.known(tool)?);
            Ok(st.push(Node::Trim { body, tool, keep }))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "split",
        move |body: Shape, tool: Shape, at: Array| -> Fallible<Shape> {
            let at = vec3(&at, "split point")?;
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let (body, tool) = (st.known(body)?, st.known(tool)?);
            Ok(st.push(Node::Split { body, tool, at }))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "face",
        move |shape: Shape, name: ImmutableString| -> Fallible<Pick> {
            let st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let node = st.known(shape)?;
            let names = st.case.face_names(node);
            match FaceName::named(&name) {
                Some(f) if names.contains(&f) => Ok(Pick::Face(node, f)),
                _ if names.is_empty() => fail(format!(
                    "face: shape {node} is not a box or a cylinder (no named faces)"
                )),
                _ => fail(format!(
                    "face: shape {node} has no face {name:?} (it has {})",
                    names
                        .iter()
                        .map(|f| f.name())
                        .collect::<Vec<_>>()
                        .join(", ")
                )),
            }
        },
    );
    e.register_fn("between", |a: Shape, b: Shape| {
        Joint(Edges::Between(Pick::Shape(a.0), Pick::Shape(b.0)))
    })
    .register_fn("between", |a: Pick, b: Shape| {
        Joint(Edges::Between(a, Pick::Shape(b.0)))
    })
    .register_fn("between", |a: Shape, b: Pick| {
        Joint(Edges::Between(Pick::Shape(a.0), b))
    })
    .register_fn("between", |a: Pick, b: Pick| Joint(Edges::Between(a, b)));
    e.register_fn("convex", |of: Shape| {
        Joint(Edges::Bent {
            of: of.0,
            bend: Bend::Convex,
        })
    })
    .register_fn("concave", |of: Shape| {
        Joint(Edges::Bent {
            of: of.0,
            bend: Bend::Concave,
        })
    });
    e.register_fn(
        "in_plane",
        |of: Shape, point: Array, normal: Array| -> Fallible<Joint> {
            let point = vec3(&point, "in_plane point")?;
            let normal = vec3(&normal, "in_plane normal")?;
            if normal.iter().all(|c| *c == 0.0) {
                return fail("in_plane: the normal is zero".to_string());
            }
            Ok(Joint(Edges::InPlane {
                of: of.0,
                point,
                normal,
            }))
        },
    );
    e.register_fn(
        "on_side",
        |of: Joint, point: Array, normal: Array| -> Fallible<Joint> {
            let point = vec3(&point, "on_side point")?;
            let normal = vec3(&normal, "on_side normal")?;
            if normal.iter().all(|c| *c == 0.0) {
                return fail("on_side: the normal is zero".to_string());
            }
            Ok(Joint(Edges::Side {
                of: Box::new(of.0),
                point,
                normal,
            }))
        },
    );
    for with_how in [false, true] {
        for holed in [false, true] {
            let s = Rc::clone(state);
            let make = move |at: Place,
                             section: crate::swept::Holed,
                             path: crate::swept::Path,
                             how: &Map|
                  -> Fallible<Shape> {
                let (mut twist, mut scale) = (0.0, 1.0);
                for (k, v) in how {
                    match k.as_str() {
                        "twist" => twist = finite(num(v, "swept twist")?, "swept twist")?,
                        "scale" => scale = finite(num(v, "swept scale")?, "swept scale")?,
                        other => return fail(format!("swept: no option {other:?} (twist, scale)")),
                    }
                }
                if scale <= 0.0 {
                    return fail(format!("swept: scale {scale} is not above 0"));
                }
                let node = Node::Swept(crate::swept::Swept {
                    at,
                    section,
                    path,
                    twist,
                    scale,
                });
                Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
            };
            let plain = |p: crate::taper::Profile| crate::swept::Holed {
                outer: p,
                holes: Vec::new(),
            };
            match (with_how, holed) {
                (false, false) => {
                    e.register_fn(
                        "swept",
                        move |at: Place, p: crate::taper::Profile, path: crate::swept::Path| {
                            make(at, plain(p), path, &Map::new())
                        },
                    );
                }
                (false, true) => {
                    e.register_fn(
                        "swept",
                        move |at: Place, h: crate::swept::Holed, path: crate::swept::Path| {
                            make(at, h, path, &Map::new())
                        },
                    );
                }
                (true, false) => {
                    e.register_fn(
                        "swept",
                        move |at: Place,
                              p: crate::taper::Profile,
                              path: crate::swept::Path,
                              how: Map| make(at, plain(p), path, &how),
                    );
                }
                (true, true) => {
                    e.register_fn(
                        "swept",
                        move |at: Place,
                              h: crate::swept::Holed,
                              path: crate::swept::Path,
                              how: Map| make(at, h, path, &how),
                    );
                }
            }
        }
    }
    e.register_fn(
        "sweep_edges",
        |of: Shape, part: ImmutableString| -> Fallible<Joint> {
            let Some(part) = crate::swept::Part::named(&part) else {
                return fail(format!("sweep_edges: no part {part:?} (along, start, end)"));
            };
            Ok(Joint(Edges::Swept {
                of: of.0,
                part,
                at: crate::swept::Where::default(),
            }))
        },
    );
    e.register_fn(
        "near_path",
        |j: Joint, lo: Dynamic, hi: Dynamic| -> Fallible<Joint> {
            let (lo, hi) = (
                finite(num(&lo, "near_path lo")?, "near_path lo")?,
                finite(num(&hi, "near_path hi")?, "near_path hi")?,
            );
            let mut j = j.0;
            match &mut j {
                Edges::Swept {
                    part: crate::swept::Part::Along,
                    at,
                    ..
                } if at.path.is_none() && lo <= hi => {
                    at.path = Some([lo, hi]);
                }
                _ => {
                    return fail(
                        "near_path: a sweep_edges(.., \"along\") selection, lo <= hi".to_string(),
                    );
                }
            }
            Ok(Joint(j))
        },
    );
    e.register_fn("at_corner", |j: Joint, corner: Array| -> Fallible<Joint> {
        let [x, y] = corner.as_slice() else {
            return fail("at_corner: a corner is [x, y] in the profile".to_string());
        };
        let c = [
            finite(num(x, "at_corner x")?, "at_corner x")?,
            finite(num(y, "at_corner y")?, "at_corner y")?,
        ];
        let mut j = j.0;
        match &mut j {
            Edges::Swept { at, .. } if at.corner.is_none() => at.corner = Some(c),
            _ => return fail("at_corner: a sweep_edges(..) selection and a corner".to_string()),
        }
        Ok(Joint(j))
    });
    e.register_fn("edges_at", |points: Array| -> Fallible<Joint> {
        let points = crate::hollow::points_of(&points, "edges_at point")?;
        if points.is_empty() {
            return fail("edges_at: no point".to_string());
        }
        Ok(Joint(Edges::At { points }))
    });
    e.register_fn("outline_at", |points: Array| -> Fallible<Joint> {
        let points = crate::hollow::points_of(&points, "outline_at point")?;
        if points.is_empty() {
            return fail("outline_at: no point".to_string());
        }
        Ok(Joint(Edges::Outline { points }))
    });
    let s = Rc::clone(state);
    e.register_fn(
        "shell",
        move |body: Shape, open: Array, wall: Dynamic| -> Fallible<Shape> {
            let wall = finite(num(&wall, "shell wall")?, "shell wall")?;
            if wall <= 0.0 {
                return fail(format!("shell: a wall of {wall} is not above 0"));
            }
            let open = crate::hollow::points_of(&open, "shell open face")?;
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let body = st.known(body)?;
            Ok(st.push(Node::Shell(crate::hollow::Shell { body, open, wall })))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "draft",
        move |body: Shape, faces: Array, at: Place, angle: Dynamic| -> Fallible<Shape> {
            let angle = finite(num(&angle, "draft angle")?, "draft angle")?;
            let faces = crate::hollow::points_of(&faces, "draft face")?;
            if faces.is_empty() || angle.abs() >= 90.0 {
                return fail("draft: a face's point and an angle within 90 degrees".to_string());
            }
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let body = st.known(body)?;
            Ok(st.push(Node::Draft(crate::hollow::Draft {
                body,
                faces,
                at,
                angle,
            })))
        },
    );
    e.register_fn("loft_seams", |of: Shape| {
        Joint(Edges::LoftSeams { of: of.0 })
    });
    e.register_fn(
        "meeting",
        |of: Shape, pa: Array, na: Array, pb: Array, nb: Array| -> Fallible<Joint> {
            let plane = |p: &Array, n: &Array| -> Fallible<([f64; 3], [f64; 3])> {
                let n = vec3(n, "meeting normal")?;
                if n.iter().all(|c| *c == 0.0) {
                    return fail("meeting: a normal is zero".to_string());
                }
                Ok((vec3(p, "meeting point")?, n))
            };
            Ok(Joint(Edges::Meeting {
                of: of.0,
                planes: [plane(&pa, &na)?, plane(&pb, &nb)?],
            }))
        },
    );
    for (name, kind) in [
        ("round", BlendKind::Round),
        ("chamfer", BlendKind::Chamfer),
        ("chord_round", BlendKind::Chord),
        ("curvature_round", BlendKind::Curvature),
    ] {
        let s = Rc::clone(state);
        e.register_fn(
            name,
            move |body: Shape, edges: Dynamic, size: Dynamic| -> Fallible<Shape> {
                blend(&s, name, kind, body, &edges, &size, None)
            },
        );
        let s = Rc::clone(state);
        e.register_fn(
            name,
            move |body: Shape, edges: Dynamic, size: Dynamic, opts: Map| -> Fallible<Shape> {
                blend(&s, name, kind, body, &edges, &size, Some(&opts))
            },
        );
    }

    let s = Rc::clone(state);
    e.register_fn(
        "law_most",
        |r0: Dynamic, law: Dynamic, smooth: bool| -> Fallible<f64> {
            let r0 = finite(num(&r0, "law_most radius")?, "law_most radius")?;
            let rest = stations_of("law_most", &law)?;
            Ok(Law::new(r0, &rest, smooth, [0.0; 3])?.most())
        },
    );
    e.register_fn("expect", move |shape: Shape, m: Map| -> Fallible<()> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        let node = st.known(shape)?;
        let ex = expect_of(node, &m)?;
        if let Some(a) = &ex.apart
            && st.known(Shape(a.to))? == node
        {
            return fail(format!("expect: shape {node} measured to itself"));
        }
        if ex.rails.is_some()
            && !matches!(
                st.case.nodes.get(node),
                Some(Node::Blend { law: Some(_), .. })
            )
        {
            return fail(format!(
                "expect rails: shape {node} is not a round with a law"
            ));
        }
        st.case.expects.push(ex);
        Ok(())
    });
    let s = Rc::clone(state);
    e.register_fn("show", move |shape: Shape| -> Fallible<()> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        st.case.show = Some(st.known(shape)?);
        Ok(())
    });
    let s = Rc::clone(state);
    e.register_fn(
        "sweep",
        move |name: ImmutableString, m: Map| -> Fallible<()> {
            let axes = m
                .iter()
                .map(|(k, v)| Ok((k.to_string(), values(v, k)?)))
                .collect::<Fallible<BTreeMap<_, _>>>()?;
            s.lock()
                .unwrap_or_else(PoisonError::into_inner)
                .case
                .sweeps
                .push(Sweep {
                    name: name.to_string(),
                    axes,
                });
            Ok(())
        },
    );
    let s = Rc::clone(state);
    e.register_fn("gate", move |m: Map| -> Fallible<()> {
        let p = point_of(&m)?;
        s.lock()
            .unwrap_or_else(PoisonError::into_inner)
            .case
            .gates
            .push(p);
        Ok(())
    });
    e
}

/// Runs `source` at `point` and returns the case it declares: its parameters (with the values
/// used), recipe, expectations, sweeps and gates. No kernel work is done.
///
/// # Errors
///
/// A [`ScriptError`] for a script that does not parse, fails or runs past its limits, a
/// value outside a parameter's range, or a point naming a parameter the script does not
/// declare. Sweep and gate points are checked the same way.
pub fn load(source: &str, point: &Point) -> Result<Case, ScriptError> {
    let state = Rc::new(Mutex::new(State {
        asked: point.clone(),
        ..State::default()
    }));
    let engine = engine(&state);
    let ast = engine
        .compile(source)
        .map_err(|e| ScriptError::at(e.err_type().to_string(), e.position()))?;
    engine
        .run_ast(&ast)
        .map_err(|e| ScriptError::at(e.unwrap_inner().to_string(), e.position()))?;
    drop(engine);
    // the standard parameter, last (a script that declares it itself is refused: twice)
    state
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .declare(Param {
            name: NURBS.to_string(),
            default: Value::Text("off".to_string()),
            range: Range::Choice(vec!["off".to_string(), "on".to_string()]),
        })
        .map_err(|e| ScriptError::plain(e.to_string()))?;
    let case = Rc::try_unwrap(state)
        .map_err(|_| ScriptError::plain("the script's state is still held".to_string()))?
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner)
        .case;
    let unknown = |p: &Point| {
        p.keys()
            .find(|k| !case.params.iter().any(|q| &q.name == *k))
            .cloned()
    };
    if let Some(k) = unknown(point) {
        return Err(ScriptError::plain(format!("no parameter {k}")));
    }
    // Gate points one by one; a sweep axis by axis, its values checked where they are
    // declared, and its size (the product of its axes' lengths) checked before any point
    // is made: a sweep is streamed later, never expanded here.
    let check = |k: &str, v: &Value| -> Result<(), ScriptError> {
        match case.params.iter().find(|q| q.name == k) {
            None => Err(ScriptError::plain(format!(
                "a sweep or gate names no parameter {k}"
            ))),
            Some(p) if !p.admits(v) => Err(ScriptError::plain(format!(
                "a sweep or gate point {k} = {}: outside its range",
                v.text()
            ))),
            Some(_) => Ok(()),
        }
    };
    for g in &case.gates {
        for (k, v) in g {
            check(k, v)?;
        }
    }
    // Each key is checked before its values (an undeclared name with no values would
    // otherwise pass unseen), and a sweep with no axes or an empty axis is refused: it
    // would run no point, or only the base point, and read as a pass (t2 1218zzDJ).
    for s in &case.sweeps {
        if s.axes.is_empty() {
            return Err(ScriptError::plain(format!("sweep {}: no axes", s.name)));
        }
        for (k, values) in &s.axes {
            if !case.params.iter().any(|q| &q.name == k) {
                return Err(ScriptError::plain(format!(
                    "a sweep or gate names no parameter {k}"
                )));
            }
            if values.is_empty() {
                return Err(ScriptError::plain(format!(
                    "sweep {}: axis {k} has no values",
                    s.name
                )));
            }
            for v in values {
                check(k, v)?;
            }
        }
        if s.size().is_none_or(|n| n > MAX_SWEEP_POINTS) {
            return Err(ScriptError::plain(format!(
                "sweep {}: more than {MAX_SWEEP_POINTS} points",
                s.name
            )));
        }
    }
    if case.name.is_empty() {
        return Err(ScriptError::plain("no describe(name, about)".to_string()));
    }
    Ok(case)
}
