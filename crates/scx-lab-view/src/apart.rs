// Written for solidcorex. Apache-2.0.
//! What is known of an edge the side-by-side comparison marks, in words (PF7153, Brett 12-22:
//! "Edge e47 in this case shows in orange instead of black, can you look into why that is?").
//!
//! The comparison ([`scx_lab::pin::compare`]) reports each edge it could not pair with its
//! nearest edge of the other body (by samples), how far they are proved apart, and how far each
//! of the two stands off its own faces' surfaces ([`scx_lab::own`]). [`Marks`] keeps, per body,
//! which edges to mark and the lines the details say of each ([`crate::scene::EdgeInfo::why`]).
//!
//! The lines give the measures and blame neither edge: one that stands off its faces need not
//! be why the two are apart. Both stay marked.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId};
use scx_lab::json::Json;

/// A length as the lines write it (`2.267e-5 mm`).
fn mm(x: f64) -> String {
    format!("{x:.3e} mm")
}

fn id(j: Option<&Json>) -> Option<String> {
    let n = u32::try_from(j?.count()?).ok()?;
    Some(EdgeId::from_raw(n).to_string())
}

/// One body's edges as the comparison found them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Marks {
    /// Edges with no partner on the other body: drawn in [`crate::scene::DIFFERS`]'s colour.
    pub apart: Vec<String>,
    /// Edges neither paired nor proved apart: drawn in [`crate::scene::UNRESOLVED`]'s colour.
    pub unresolved: Vec<String>,
    /// Of these, the ones proved to stand past their body's resolution off their own faces'
    /// surfaces.
    pub off: Vec<String>,
    /// What the details say of each of these edges, by id.
    pub why: BTreeMap<String, Vec<String>>,
}

impl Marks {
    /// scx's edges in a comparison's `diff`.
    #[must_use]
    pub fn of_scx(diff: Option<&Json>) -> Self {
        Self::of(diff, "moved", ["scx", "solidcore"])
    }

    /// solidcore's edges (its body as read into scx) in a comparison's `diff`.
    #[must_use]
    pub fn of_pin(diff: Option<&Json>) -> Self {
        Self::of(diff, "extra", ["solidcore", "scx"])
    }

    /// The edges with no partner in `list`, and, of scx's, those not resolved, of `[the edges'
    /// kernel, the other]`.
    fn of(diff: Option<&Json>, list: &str, sides: [&str; 2]) -> Self {
        let mut m = Self::default();
        let reach = reach(diff);
        let unresolved = if list == "moved" {
            items(diff, "unresolved")
        } else {
            &[]
        };
        for (entries, marked, proved) in [
            (items(diff, list), &mut m.apart, true),
            (unresolved, &mut m.unresolved, false),
        ] {
            for d in entries {
                let Some(e) = id(d.get("edge")) else { continue };
                m.why.insert(e.clone(), lines(d, &e, sides, reach, proved));
                if off_own_face(d) {
                    m.off.push(e.clone());
                }
                marked.push(e);
            }
        }
        m
    }

    /// What is said of `edges`, one after another, each under its id.
    #[must_use]
    pub fn said(&self, edges: &[String]) -> String {
        edges
            .iter()
            .filter_map(|e| Some(format!("{e}\n{}", self.why.get(e)?.join("\n"))))
            .collect::<Vec<_>>()
            .join("\n\n")
    }
}

/// The allowance the comparison pairs edges within: the two bodies' resolutions summed (mm).
#[must_use]
pub fn reach(diff: Option<&Json>) -> Option<f64> {
    diff?.get("reach")?.num()
}

fn items<'a>(diff: Option<&'a Json>, list: &str) -> &'a [Json] {
    diff.and_then(|d| d.get(list)).map_or(&[][..], Json::items)
}

fn off<'a>(d: &'a Json, key: &str) -> Option<&'a Json> {
    d.get("off")?.get(key)
}

/// The edge's own proof can stand even when its nearest is undecided, so
/// `which` alone need not say it. Match [`scx_lab::own::Own::off`].
fn off_own_face(d: &Json) -> bool {
    if let Some(edge) = off(d, "edge")
        && let Some(least) = edge.get("at_least").and_then(Json::num)
        && let Some(resolution) = edge.get("resolution").and_then(Json::num)
    {
        return least > resolution;
    }
    matches!(off(d, "which").and_then(Json::text), Some("edge" | "both"))
}

/// What is said of the edge `e` of `[its kernel, the other]`: its nearest edge there and how
/// far, then how far each of the two stands off its own faces' surfaces.
fn lines(
    d: &Json,
    e: &str,
    [own, other]: [&str; 2],
    reach: Option<f64>,
    proved: bool,
) -> Vec<String> {
    let nearest = id(d.get("nearest"));
    let sampled = d
        .get("sampled_distance")
        .and_then(Json::num)
        .filter(|x| x.is_finite());
    let at_least = d
        .get("apart")
        .and_then(|a| a.get("at_least"))
        .and_then(Json::num);
    let far = match (at_least, sampled) {
        (Some(a), _) => format!("at least {} away", mm(a)),
        (None, Some(s)) => format!("about {} away (sampled)", mm(s)),
        (None, None) => "not of its kind".to_string(),
    };
    let allowed = reach.map_or_else(String::new, |r| format!("; {} is allowed", mm(r)));
    let mut summary = match (&nearest, proved) {
        (Some(n), true) => {
            format!(
                "no partner on {other}'s body: its nearest edge there (by samples), {n}, is {far}{allowed}"
            )
        }
        (Some(n), false) => {
            format!("neither paired with {other}'s {n} nor proved apart: {n} is {far}{allowed}")
        }
        (None, _) => format!("no partner on {other}'s body, which has no edge"),
    };
    let own_line = off(d, "edge").and_then(|o| stands(o, &format!("{own}'s {e}")));
    let nearest_line = nearest
        .as_ref()
        .and_then(|n| off(d, "nearest").and_then(|o| stands(o, &format!("{other}'s {n}"))));
    if own_line.is_some()
        || nearest_line.is_some()
        || (nearest.is_some() && (at_least.is_some() || sampled.is_some() || reach.is_some()))
    {
        summary.push_str(" (distances rounded)");
    }
    let mut out = vec![summary];
    out.extend(own_line);
    out.extend(nearest_line);
    // A missing partner doesn't invalidate the edge's own measurement.
    let (Some(_), Some(which)) = (nearest, off(d, "which").and_then(Json::text)) else {
        return out;
    };
    out.push(
        match which {
            "neither" => {
                "each is on its own faces' surfaces: they may end at different places, or the \
                 faces be others"
            }
            "undecided" => "whether each is on its own faces' surfaces is not decided",
            _ => "this alone does not say why the two are apart",
        }
        .to_string(),
    );
    out
}

/// How far the edge `name` stands off its own faces' surfaces, by its measure `o`
/// ([`scx_lab::own::Own::json`]): the bracket, against its body's resolution and, past that,
/// the accuracy its body states for it.
fn stands(o: &Json, name: &str) -> Option<String> {
    let at = |key: &str| o.get(key)?.num();
    let (least, resolution) = (at("at_least")?, at("resolution")?);
    let most = at("at_most");
    let built = mm(resolution);
    if let Some(m) = most.filter(|m| *m <= resolution) {
        return Some(format!(
            "{name} is on its own faces' surfaces, within {} (its body is built to {built})",
            mm(m)
        ));
    }
    let face = o
        .get("face")
        .and_then(Json::count)
        .and_then(|f| u32::try_from(f).ok())
        .map_or_else(String::new, |f| format!(" {}", FaceId::from_raw(f)));
    let by = most.map_or_else(
        || format!("at least {}", mm(least)),
        |m| format!("between {} and {}", mm(least), mm(m)),
    );
    let past = if least <= resolution {
        format!("not decided against the {built} its body is built to")
    } else {
        format!("past the {built} its body is built to")
    };
    let states = at("stated")
        .filter(|s| least > resolution && *s > resolution)
        .map_or_else(String::new, |s| {
            let states = mm(s);
            match most {
                Some(m) if m <= s => format!(", within the {states} it states for this edge"),
                _ if least > s => format!(", and past the {states} it states for this edge"),
                _ => format!("; it states {states} for this edge"),
            }
        });
    Some(format!(
        "{name} stands {by} off its own face{face}'s surface: {past}{states}"
    ))
}

#[cfg(test)]
mod tests {
    use super::Marks;
    use scx_lab::json::Json;

    /// The report's own case (`angled_corner_block`, both rounds 15), figures as compared,
    /// solidcore's bracket and stated accuracy as given.
    fn diff(which: &str, [lo, hi]: [f64; 2], stated: &str) -> Json {
        let own = r#"{"at_least":0.0,"at_most":4e-8,"face":19,"stated":null,"resolution":1e-5}"#;
        let bad = format!(
            r#"{{"at_least":{lo:e},"at_most":{hi:e},"face":1,"stated":{stated},"resolution":1e-5}}"#
        );
        let one = |e: u32, n: u32, which: &str, a: &str, b: &str| {
            format!(
                r#"[{{"edge":{e},"nearest":{n},"sampled_distance":2.4453e-5,"apart":{{"at_least":2.2667e-5}},"off":{{"which":"{which}","edge":{a},"nearest":{b}}}}}]"#
            )
        };
        let other = match which {
            "nearest" => "edge",
            "edge" => "nearest",
            w => w,
        };
        Json::parse(&format!(
            r#"{{"reach":2e-5,"moved":{},"extra":{},"unresolved":[]}}"#,
            one(47, 5, which, own, &bad),
            one(5, 47, other, &bad, own),
        ))
        .expect("json")
    }

    #[test]
    fn both_edges_stay_marked_and_the_lines_give_the_measures() {
        let d = diff("nearest", [2.388e-5, 2.395e-5], "4.9077e-5");
        let (scx, pin) = (Marks::of_scx(Some(&d)), Marks::of_pin(Some(&d)));
        assert_eq!(
            (scx.apart.as_slice(), pin.apart.as_slice()),
            (&["e47".to_string()][..], &["e5".to_string()][..])
        );
        assert!(scx.off.is_empty());
        assert_eq!(pin.off, ["e5"]);
        // the same measures from either side
        let on = "scx's e47 is on its own faces' surfaces, within 4.000e-8 mm (its body is built to 1.000e-5 mm)";
        let past = "solidcore's e5 stands between 2.388e-5 mm and 2.395e-5 mm off its own face f1's surface: past the 1.000e-5 mm its body is built to, within the 4.908e-5 mm it states for this edge";
        assert_eq!(scx.why["e47"][1..3], [on, past]);
        assert_eq!(pin.why["e5"][1..3], [past, on]);
        for part in [
            "e5",
            "by samples",
            "at least 2.267e-5 mm",
            "2.000e-5 mm is allowed",
            "distances rounded",
        ] {
            assert!(scx.why["e47"][0].contains(part), "{part}");
        }
    }

    /// The edges may be shifted along each other besides (scx-lab `tests/own.rs`), end elsewhere
    /// on the same surfaces, or lie on others: no line says one edge is why they are apart.
    #[test]
    fn no_line_blames_an_edge_or_says_the_faces_differ() {
        for which in ["nearest", "edge", "both", "neither", "undecided"] {
            let d = diff(which, [2.4e-5, 2.5e-5], "null");
            for m in [Marks::of_scx(Some(&d)), Marks::of_pin(Some(&d))] {
                assert_eq!(m.apart.len(), 1, "{which}");
                let all = m.why[&m.apart[0]].join("\n");
                assert!(
                    !all.contains("the one off") && !all.contains("not marked"),
                    "{all}"
                );
                assert!(!all.contains("faces differ"), "{all}");
                let last = match which {
                    "neither" => "may end at different places, or the faces be others",
                    "undecided" => "not decided",
                    _ => "does not say why the two are apart",
                };
                assert!(m.why[&m.apart[0]].last().unwrap().contains(last), "{all}");
            }
        }
    }

    #[test]
    fn a_stated_accuracy_is_told_from_the_resolution() {
        let said = |b: [f64; 2], stated: &str| {
            Marks::of_pin(Some(&diff("nearest", b, stated))).why["e5"][1].clone()
        };
        assert!(
            said([2e-5, 3e-5], "1.5e-5")
                .ends_with("and past the 1.500e-5 mm it states for this edge")
        );
        assert!(said([2e-5, 3e-5], "2.5e-5").ends_with("; it states 2.500e-5 mm for this edge"));
        assert!(said([2e-5, 3e-5], "null").ends_with("past the 1.000e-5 mm its body is built to"));
        assert!(said([0.9e-5, 1.1e-5], "4e-5").contains("not decided against the 1.000e-5 mm"));
    }

    #[test]
    fn an_unresolved_edge_can_still_be_off_its_own_face() {
        let d = Json::parse(
            r#"{"moved":[{"edge":3,"nearest":null,"off":{"which":"undecided","edge":{"at_least":3e-5,"resolution":1e-5}}}],
            "unresolved":[
                {"edge":4,"nearest":6,"off":{"which":"edge","edge":{"at_least":2.2667e-5,"resolution":1e-5}}},
                {"edge":5,"nearest":7,"off":{"which":"nearest"}},
                {"edge":8,"nearest":9,"off":{"which":"both"}},
                {"edge":10,"nearest":11,"off":{"which":"undecided","edge":{"at_least":2e-5,"resolution":1e-5}}},
                {"edge":12,"nearest":13,"off":{"which":"undecided","edge":{"at_least":1e-5,"resolution":1e-5}}}
            ]}"#,
        )
        .expect("json");
        let m = Marks::of_scx(Some(&d));
        assert_eq!(m.apart, ["e3"]);
        assert_eq!(m.unresolved, ["e4", "e5", "e8", "e10", "e12"]);
        assert_eq!(m.off, ["e3", "e4", "e8", "e10"]);
        assert!(m.why["e3"][1].contains("stands at least 3.000e-5 mm"));
        assert!(m.why["e4"][0].contains("distances rounded"));
        assert!(m.why["e4"][1].contains("stands at least 2.267e-5 mm"));
        assert_eq!(Marks::of_pin(Some(&d)), Marks::default());
    }

    #[test]
    fn an_unresolved_edge_and_an_older_line_say_what_they_know() {
        let d = Json::parse(
            r#"{"reach":2e-5,"moved":[{"edge":3,"nearest":5}],"extra":[],"unresolved":[{"edge":4,"nearest":6,"sampled_distance":1.9e-5}]}"#,
        )
        .expect("json");
        let m = Marks::of_scx(Some(&d));
        assert_eq!(
            (m.apart, m.unresolved),
            (vec!["e3".into()], vec!["e4".into()])
        );
        assert_eq!(m.why["e3"].len(), 1);
        assert!(m.why["e4"][0].contains("neither paired with solidcore's e6"));
        assert_eq!(Marks::of_scx(None), Marks::default());
    }
}
