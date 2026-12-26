// Written for solidcorex. Apache-2.0.
//! A corner's tangency gate ([`SmoothNear`], PF7097), judged on the body a blend made.
//!
//! Three things are held, each named on its own when it fails:
//!
//! - **the neighbourhood**: every edge with any point within reach of the corner is proved
//!   tangent along the whole of its curve. Reach is measured to the nearest point of the
//!   edge, so an edge left sharp at the corner is held however long it is and wherever it is
//!   split;
//! - **each round asked for** that comes within reach, found from the case's own selection on
//!   the blend's input and not from what the blend says it did: nothing of the edge is left
//!   between its two faces, a face of the blend joins those two, its rails on both are proved
//!   tangent from end to end, and it has the radius asked. Where the edge ends at the corner,
//!   that face also runs into another face of the blend there;
//! - **the patch**: every edge of a blend face that is no round's and comes within reach.
//!
//! A gate with nothing to hold fails.

use std::collections::BTreeSet;

use scx_bodyq::Tangency;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::blend::{Section, Size};
use scx_surface::{Definition, Surface};

use super::{Made, blend_edges};
use crate::case::{BlendKind, Case, Node, SmoothNear};

/// How near two places are the same one here (mm), beside the edges' own accuracies: above
/// the rounding of a script's own arithmetic, far below any size a case asks for.
const SAME_PLACE: f64 = 1e-6;

/// How far apart a round's radius and the one asked for may be, as a share of it.
const SAME_RADIUS: f64 = 1e-9;

/// The gate `s` of the blend node `node` on the body `made` it made of `input`: what fails,
/// or nothing.
pub(super) fn unmet(
    case: &Case,
    node: usize,
    input: Option<&Made>,
    made: &Made,
    s: &SmoothNear,
    stop: &Stop,
) -> Vec<String> {
    let gate = Gate {
        body: &made.body,
        s,
        near: Point3::new(s.near[0], s.near[1], s.near[2]),
        stop,
    };
    let rounds = gate
        .rounds(case, node, input, made)
        .unwrap_or_else(|why| vec![why]);
    gate.neighbourhood()
        .into_iter()
        .chain(rounds)
        .map(|why| format!("smooth: {why}"))
        .collect()
}

struct Gate<'a> {
    body: &'a Brep,
    s: &'a SmoothNear,
    near: Point3,
    stop: &'a Stop,
}

fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect())
}

/// The curve edges of `body` that `keep` takes by their faces.
fn edges_between(body: &Brep, keep: impl Fn(&[FaceId]) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .map(scx_brep::Edge::id)
        .filter(|&e| keep(&faces_of(body, e)))
        .collect()
}

/// The faces of the result that carry on each of the two faces of the input's edge `e`.
fn sides(input: &Made, made: &Made, e: EdgeId) -> Option<[BTreeSet<FaceId>; 2]> {
    let faces = faces_of(&input.body, e);
    let [a, b] = faces.as_slice() else {
        return None;
    };
    let carried = |f: &FaceId| {
        let from = input.tags.get(f)?;
        Some(
            made.tags
                .iter()
                .filter(|(g, t)| *t == from && !made.rounds.contains(*g))
                .map(|(g, _)| *g)
                .collect::<BTreeSet<_>>(),
        )
    };
    (a != b).then_some([carried(a)?, carried(b)?])
}

fn place(p: Point3) -> String {
    format!("({:.3}, {:.3}, {:.3})", p.x, p.y, p.z)
}

impl Gate<'_> {
    /// Whether the edge `e` of `body` comes within `reach` of `p`; an edge whose distance
    /// cannot be read does, so that it is held rather than passed over.
    fn comes_near(&self, body: &Brep, e: EdgeId, p: Point3, reach: f64) -> bool {
        scx_bodyq::edge_distance(body, e, p, &mut Budget::unlimited(), self.stop)
            .map_or(true, |d| d.mm() <= reach)
    }

    fn in_reach(&self, body: &Brep, e: EdgeId) -> bool {
        self.comes_near(body, e, self.near, self.s.within)
    }

    /// Why the edge `e` is not proved tangent all along, or none.
    fn parts(&self, e: EdgeId) -> Option<String> {
        let edge = self.body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let found = scx_bodyq::tangent_all_along(
            self.body,
            e,
            self.s.angle.to_radians(),
            &mut Budget::unlimited(),
            self.stop,
        );
        let (what, at) = match found {
            Ok(Tangency::Tangent { .. }) => return None,
            Ok(Tangency::NotTangent { at, angle }) => (
                format!("part by {:.4} degrees", angle.mid().to_degrees()),
                at,
            ),
            Ok(Tangency::Undecided { at, .. }) => {
                ("are not proved within the angle".to_string(), at)
            }
            Err(e) => (format!("could not be read ({e})"), interval.min()),
        };
        Some(format!(
            "the faces at {} {what} (allowed {} degrees)",
            place(curve.point(at)),
            self.s.angle
        ))
    }

    fn neighbourhood(&self) -> Option<String> {
        let near: Vec<EdgeId> = edges_between(self.body, |_| true)
            .into_iter()
            .filter(|&e| self.in_reach(self.body, e))
            .collect();
        if near.is_empty() {
            return Some(format!("no edge within {} mm of the corner", self.s.within));
        }
        near.into_iter().find_map(|e| self.parts(e))
    }

    /// What fails of each round asked for within reach, and of the patch between them.
    fn rounds(
        &self,
        case: &Case,
        node: usize,
        input: Option<&Made>,
        made: &Made,
    ) -> Result<Vec<String>, String> {
        let Some(Node::Blend {
            from,
            kind: BlendKind::Round,
            size,
            law,
            ..
        }) = case.nodes.get(node)
        else {
            return Err("the shape is not a round".to_string());
        };
        let input = input.ok_or("the round's input is not made")?;
        let asked = blend_edges(case, node, input, from)
            .map_err(|e| format!("the edges asked for could not be picked ({})", e.name))?;
        // a law's radius has its own gate, `rails`
        let radius = law.is_none().then_some(*size);
        let mut out = Vec::new();
        let mut rounds = BTreeSet::new();
        let mut held = false;
        for &e in &asked {
            let sides = sides(input, made, e);
            let own: BTreeSet<FaceId> = sides
                .iter()
                .flat_map(|sides| self.joining(&made.rounds, sides))
                .collect();
            if self.in_reach(&input.body, e) {
                held = true;
                let why = match &sides {
                    None => Some("its two faces are not known".to_string()),
                    Some(sides) => self.round(&input.body, e, sides, &own, &made.rounds, radius),
                };
                if let Some(why) = why {
                    out.push(format!(
                        "the round of the edge {}: {why}",
                        ends(&input.body, e)
                    ));
                }
            }
            rounds.extend(own);
        }
        if !held {
            out.push(format!(
                "no edge asked for within {} mm of the corner",
                self.s.within
            ));
        }
        out.extend(self.patch(&made.rounds, &rounds));
        Ok(out)
    }

    /// The faces the blend made that share an edge with each of the two `sides`.
    fn joining(&self, blend: &BTreeSet<FaceId>, sides: &[BTreeSet<FaceId>; 2]) -> Vec<FaceId> {
        let meets = |f: FaceId, side: &BTreeSet<FaceId>| {
            !edges_between(self.body, |on| {
                on.contains(&f) && on.iter().any(|g| side.contains(g))
            })
            .is_empty()
        };
        blend
            .iter()
            .copied()
            .filter(|&f| sides.iter().all(|side| meets(f, side)))
            .collect()
    }

    /// Why the round of the input's edge `e`, between `sides`, does not hold, or none: `own`
    /// its faces among all the blend's, `blend`.
    fn round(
        &self,
        input: &Brep,
        e: EdgeId,
        sides: &[BTreeSet<FaceId>; 2],
        own: &BTreeSet<FaceId>,
        blend: &BTreeSet<FaceId>,
        radius: Option<f64>,
    ) -> Option<String> {
        let [a, b] = sides;
        let left = edges_between(self.body, |on| {
            on.iter().any(|f| a.contains(f)) && on.iter().any(|f| b.contains(f))
        })
        .into_iter()
        .find(|&o| self.lies_on(o, input, e));
        if let Some(o) = left {
            return Some(format!("the edge {} is left of it", ends(self.body, o)));
        }
        if own.is_empty() {
            return Some("no face joins its two sides".to_string());
        }
        for &f in own {
            if let Some(why) = radius.and_then(|r| self.radius_off(f, r)) {
                return Some(why);
            }
        }
        let rails = edges_between(self.body, |on| {
            on.iter().any(|f| own.contains(f)) && on.iter().any(|f| a.contains(f) || b.contains(f))
        });
        if let Some(why) = rails.into_iter().find_map(|r| self.parts(r)) {
            return Some(why);
        }
        if !self.ends_at_corner(input, e) {
            return None;
        }
        let joins: Vec<EdgeId> = edges_between(self.body, |on| {
            on.iter().any(|f| own.contains(f))
                && on.iter().any(|f| blend.contains(f) && !own.contains(f))
        })
        .into_iter()
        .filter(|&j| self.in_reach(self.body, j))
        .collect();
        if joins.is_empty() {
            return Some("it runs into no other face of the blend at the corner".to_string());
        }
        joins.into_iter().find_map(|j| self.parts(j))
    }

    /// Whether the result's edge `o` lies on the input's edge `e`: both ends and the middle.
    fn lies_on(&self, o: EdgeId, input: &Brep, e: EdgeId) -> bool {
        let Some(edge) = self.body.edge(o) else {
            return false;
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return false;
        };
        let accuracy = |e: Option<scx_brep::Edge<'_>>| {
            e.and_then(scx_brep::Edge::accuracy)
                .map_or(0.0, |r| r.acc.length().mm())
        };
        let same = SAME_PLACE + accuracy(Some(edge)) + accuracy(input.edge(e));
        [
            interval.min(),
            0.5 * (interval.min() + interval.max()),
            interval.max(),
        ]
        .into_iter()
        .all(|t| self.comes_near(input, e, curve.point(t), same))
    }

    fn ends_at_corner(&self, input: &Brep, e: EdgeId) -> bool {
        input.edge(e).is_some_and(|e| {
            [e.start().point(), e.end().point()]
                .into_iter()
                .any(|p| p.distance(self.near) <= SAME_PLACE)
        })
    }

    /// Why the round's face `f` has not the radius `r`, or none. A rolling ball's surface has
    /// the radius it is defined by, which its net is proved to. A surface whose radius is not read
    /// here fails: it is not taken for the round asked.
    fn radius_off(&self, f: FaceId, r: f64) -> Option<String> {
        let surface = self.body.face(f)?.surface();
        let got = match surface {
            Surface::Cylinder(c) => c.radius().mm(),
            Surface::Torus(t) => t.minor().mm(),
            s => match ball(s) {
                Some(r) => r,
                None => {
                    return Some(format!(
                        "the radius of its {} face is not read",
                        super::surface_kind(s)
                    ));
                }
            },
        };
        ((got - r).abs() > SAME_RADIUS * r).then(|| format!("its radius is {got}, not {r}"))
    }

    /// Why the blend's faces within reach that are no round's do not run on, or none.
    fn patch(&self, blend: &BTreeSet<FaceId>, rounds: &BTreeSet<FaceId>) -> Option<String> {
        let patch: BTreeSet<FaceId> = blend
            .difference(rounds)
            .copied()
            .filter(|f| {
                edges_between(self.body, |on| on.contains(f))
                    .into_iter()
                    .any(|e| self.in_reach(self.body, e))
            })
            .collect();
        edges_between(self.body, |on| on.iter().any(|f| patch.contains(f)))
            .into_iter()
            .find_map(|e| self.parts(e))
            .map(|why| format!("the patch: {why}"))
    }
}

/// The radius of the ball that `s` is defined by, one radius all along and its section the
/// ball's own circle; none for any other surface.
fn ball(s: &Surface) -> Option<f64> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    match (b.base().blend().size(), b.base().blend().section()) {
        (Size::Constant(r), Section::Circle) => Some(b.scale()? * r.mm()),
        _ => None,
    }
}

/// An edge by its two ends.
fn ends(body: &Brep, e: EdgeId) -> String {
    body.edge(e).map_or_else(
        || e.to_string(),
        |e| format!("{} to {}", place(e.start().point()), place(e.end().point())),
    )
}

#[cfg(test)]
mod tests {
    use scx_brep::{Document, EdgeId, EdgeShape};
    use scx_num::budget::Stop;
    use scx_num::vector3d::Point3;

    use super::super::{Made, Mode, Scratch, build_all};
    use super::{ends, unmet};
    use crate::case::{Case, NURBS, Node, SmoothNear, Value};
    use crate::{Point, load};

    fn case(source: &str) -> Case {
        load(source, &Point::new()).unwrap_or_else(|e| unreachable!("{e}"))
    }

    /// The blend node of `case`, its input and what it made.
    fn made(case: &Case) -> (usize, Made, Made) {
        let node = case.shown().unwrap_or_default();
        let Some(Node::Blend { body, .. }) = case.nodes.get(node) else {
            unreachable!("not a blend")
        };
        let (mut built, _) = build_all(case, Mode::Sample, &mut Scratch::new(), &Stop::new());
        let mut take = |i: usize| match built.get_mut(i).and_then(Option::take) {
            Some(Ok(m)) => m,
            other => unreachable!("node {i}: {other:?}"),
        };
        (node, take(*body), take(node))
    }

    /// A plate 15 x 15 x 4, its upright edge at (15, 15) rounded 5. At (10, 15, 4) the round's
    /// upright rail, 4 long and smooth, meets the plate's top edge, 10 long and sharp.
    const PLATE: &str = "describe(\"plate\", \"one edge rounded\");\n\
        let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 15.0, 15.0, 4.0);\n\
        show(round(b, between(face(b, \"+x\"), face(b, \"+y\")), 5.0));\n";

    #[test]
    fn a_sharp_edge_from_the_corner_is_held_however_long_and_wherever_split() {
        let case = case(PLATE);
        let (node, input, whole) = made(&case);
        let s = SmoothNear {
            near: [10.0, 15.0, 4.0],
            within: 3.5,
            angle: 0.5,
        };
        let near = Point3::new(10.0, 15.0, 4.0);
        // the edges at the corner, by how far their middles are from it
        let at_corner = |m: &Made| -> Vec<(EdgeId, f64)> {
            m.body
                .edges()
                .filter(|e| {
                    [e.start().point(), e.end().point()]
                        .iter()
                        .any(|p| p.distance(near) < 1e-9)
                })
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        Some((e.id(), curve.point(interval.mid()).distance(near)))
                    }
                    EdgeShape::Collapsed => None,
                })
                .collect()
        };
        let mut middles: Vec<f64> = at_corner(&whole).iter().map(|e| e.1).collect();
        middles.sort_by(f64::total_cmp);
        // the smooth rail's middle is in reach; the round's own arc's and the sharp edge's not
        let arc = 10.0 * scx_num::fmath::sin(std::f64::consts::PI / 8.0);
        assert_eq!(middles.len(), 3, "{middles:?}");
        for (got, want) in middles.iter().zip([2.0, arc, 5.0]) {
            assert!((got - want).abs() < 1e-9, "{middles:?}");
        }
        let sharp = |m: &Made| {
            let why = unmet(&case, node, Some(&input), m, &s, &Stop::new());
            assert!(
                why.iter().any(|w| w.contains("part by 90.0000 degrees")),
                "{why:?}"
            );
        };
        sharp(&whole);
        let long = at_corner(&whole)
            .into_iter()
            .find(|e| (e.1 - 5.0).abs() < 1e-9)
            .map(|e| e.0);
        let long = long.unwrap_or_else(|| unreachable!("no edge 10 long"));
        for share in [0.1, 0.5, 0.9] {
            let mut d = whole.body.edit();
            let Some(EdgeShape::Curve { interval, .. }) =
                whole.body.edge(long).map(scx_brep::Edge::shape)
            else {
                unreachable!()
            };
            let t = interval.min() + share * (interval.max() - interval.min());
            d.split_edge(long, t)
                .unwrap_or_else(|e| unreachable!("{e}"));
            let (body, _) = d
                .finish(&Document::default())
                .unwrap_or_else(|e| unreachable!("{e:?}"));
            assert_eq!(body.edges().len(), whole.body.edges().len() + 1);
            sharp(&Made {
                body,
                ..whole.clone()
            });
        }
    }

    /// A cube of 10 with the edges `picks` at its corner (10, 10, 10) rounded `r`.
    fn cube(picks: &[&str], r: f64) -> Case {
        case(&format!(
            "describe(\"cube\", \"edges at a corner rounded\");\n\
             let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 10.0, 10.0, 10.0);\n\
             show(round(b, [{}], {r:?}));\n",
            picks.join(", ")
        ))
    }

    /// Row `PF6552`: on NURBS faces a round is a rolling ball's surface, and it is held to the
    /// radius asked like a cylinder: 2 is met, 1.9 is named.
    #[test]
    fn a_round_on_nurbs_faces_is_held_to_its_radius() {
        let on = |r: f64| {
            let source = format!(
                "describe(\"cube\", \"one edge rounded\");\n\
                 let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 10.0, 10.0, 10.0);\n\
                 show(round(b, between(face(b, \"+x\"), face(b, \"+y\")), {r:?}));\n"
            );
            let nets = Point::from([(NURBS.to_string(), Value::Text("on".to_string()))]);
            load(&source, &nets).unwrap_or_else(|e| unreachable!("{e}"))
        };
        let asked = on(2.0);
        let (node, input, whole) = made(&asked);
        let radii = |m: &Made| -> Vec<Option<f64>> {
            let round = |f: scx_brep::Face<'_>| m.rounds.contains(&f.id());
            let faces = m.body.faces().filter(|f| round(*f));
            faces.map(|f| super::ball(f.surface())).collect()
        };
        assert_eq!(radii(&whole), [Some(2.0)]);
        let s = SmoothNear {
            near: [10.0, 10.0, 5.0],
            within: 3.0,
            angle: 0.5,
        };
        let why = |m: &Made| unmet(&asked, node, Some(&input), m, &s, &Stop::new());
        assert_eq!(why(&whole), Vec::<String>::new());
        let got = why(&made(&on(1.9)).2);
        assert!(
            got.iter().any(|w| w.contains("its radius is 1.9, not 2")),
            "{got:?}"
        );
    }

    #[test]
    fn each_round_asked_for_is_held_on_its_own() {
        const X_Y: &str = "between(face(b, \"+x\"), face(b, \"+y\"))";
        const X_Z: &str = "between(face(b, \"+x\"), face(b, \"+z\"))";
        const Y_Z: &str = "between(face(b, \"+y\"), face(b, \"+z\"))";
        let all = cube(&[X_Y, X_Z, Y_Z], 2.0);
        let (node, input, whole) = made(&all);
        let s = SmoothNear {
            near: [10.0, 10.0, 10.0],
            within: 3.0,
            angle: 0.5,
        };
        let why = |m: &Made| unmet(&all, node, Some(&input), m, &s, &Stop::new());
        assert_eq!(why(&whole), Vec::<String>::new());

        // the same three asked, one of them not rounded in the body judged
        for (two, missing) in [([X_Z, Y_Z], X_Y), ([X_Y, Y_Z], X_Z), ([X_Y, X_Z], Y_Z)] {
            let one = cube(&[missing], 2.0);
            let Some(Node::Blend { from, .. }) = one.nodes.get(node) else {
                unreachable!()
            };
            let edge = super::blend_edges(&one, node, &input, from)
                .unwrap_or_else(|e| unreachable!("{e:?}"));
            let [edge] = edge.as_slice() else {
                unreachable!("{edge:?}")
            };
            let named = format!("the round of the edge {}: ", ends(&input.body, *edge));
            let got = why(&made(&cube(&two, 2.0)).2);
            assert!(
                got.iter()
                    .any(|w| w.contains(&named) && w.contains("is left of it")),
                "{missing}: {got:?}"
            );
        }

        // three tangent rounds of another radius
        let got = why(&made(&cube(&[X_Y, X_Z, Y_Z], 1.9)).2);
        assert_eq!(
            got.iter()
                .filter(|w| w.contains("its radius is 1.9, not 2"))
                .count(),
            3,
            "{got:?}"
        );
    }
}
