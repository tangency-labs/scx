// Written for solidcorex. Apache-2.0.
//! The NURBS switch's report (PF5895): with the standard parameter `nurbs` on
//! ([`crate::case::NURBS`]), every input body of the case's final operation is converted to its
//! NURBS form just before it, and the run says what each conversion did, face by face, so no
//! surface is approximated, or left as it was, without the report saying so.
//!
//! Each kernel converts with its own existing conversion; the lab adds none:
//! - scx: [`scx_bodyq::nurbs_twin`], each analytic or procedural face's surface rewritten as
//!   its exact NURBS image over the face's uv box, a face a turn or more long over one whole
//!   turn with its period recorded, ids kept. It rewrites surfaces only: the
//!   edge curves stay in their own form (lines, circles), counted in
//!   [`Converted::curves_left`]. A face it keeps (a sweep with no exact net, no bounded uv
//!   box) is listed in [`Converted::inexact`] with why.
//! - the pin: `SmApiTurnToNurbs` (`solidcore::topology::api_files::turn_to_nurbs`), surfaces
//!   and edge curves. Analytic surfaces and lines and conics become their exact NURBS forms;
//!   a procedural blend or ball patch takes its fitted net, an offset surface and a curve
//!   with no B-spline form (an intersection curve) an approximation: each such face is listed
//!   in [`Converted::inexact`], and such curves counted in [`Converted::curves_left`]
//!   (scx-lab-pin).
//!
//! The final operation then runs on scx with geometry promotion disabled requested (PF6194,
//! [`scx_brep::op::Settings::disable_geometry_promotion`]): at the sites gated so far an
//! operation does not prove a converted face a plane, or a curve a line, mid-operation and
//! take the analytic route. The audit is not complete (research 112), so a twin may still
//! promote at a site not yet gated. The pin has no such switch: its operations recognise as
//! they always do. [`Conversion::promotion`] is the setting requested.
//!
//! The same JSON on both sides: `nurbs: {node, exact, error, promotion, inputs: [...]}`.

use crate::json::Json;

/// What the conversion did to one input body.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Converted {
    /// The input's node.
    pub node: usize,
    /// Its faces.
    pub faces: usize,
    /// Faces whose surface is now its exact NURBS form.
    pub exact: usize,
    /// Faces whose surface was NURBS already (each is its own form).
    pub already: usize,
    /// Faces not converted exactly, each by id (the kernel's own) with why: left in their
    /// own form, or (the pin) given an approximate NURBS.
    pub inexact: Vec<(String, String)>,
    /// Its edges.
    pub edges: usize,
    /// Edges whose curve is not an exact NURBS form of the curve after the conversion: left
    /// in its own form (scx) or approximated (the pin).
    pub curves_left: usize,
}

impl Converted {
    /// The input's report as JSON.
    #[must_use]
    pub fn json(&self) -> Json {
        let inexact: Vec<Json> = self
            .inexact
            .iter()
            .map(|(f, why)| {
                Json::obj()
                    .with("face", f.as_str())
                    .with("why", why.as_str())
            })
            .collect();
        Json::obj()
            .with("node", self.node)
            .with("faces", self.faces)
            .with("exact", self.exact)
            .with("already", self.already)
            .with("inexact", inexact)
            .with("edges", self.edges)
            .with("curves_left", self.curves_left)
    }
}

/// What the switch did before the final operation.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Conversion {
    /// The final operation's node.
    pub node: usize,
    /// Each input converted, in the operation's order.
    pub inputs: Vec<Converted>,
    /// Why the conversion failed, where it did (the final operation is then not made).
    pub error: Option<String>,
    /// The geometry promotion setting the final operation was run with (its mid-operation
    /// recognition of NURBS geometry as analytic): `false` on scx, which requests it disabled
    /// for the twin (PF6194; only the sites gated so far honour it); `true` on the pin, which
    /// has no switch. JSON `promotion`: the requested setting, `"on"` or `"disabled"`.
    pub promotion: bool,
}

impl Conversion {
    /// Whether every face of every input now carries the exact NURBS form of its surface:
    /// no error and no face left or approximated. Edge curves are reported apart
    /// ([`Converted::curves_left`]).
    #[must_use]
    pub fn exact(&self) -> bool {
        self.error.is_none() && self.inputs.iter().all(|c| c.inexact.is_empty())
    }

    /// The report as JSON (module docs).
    #[must_use]
    pub fn json(&self) -> Json {
        let inputs: Vec<Json> = self.inputs.iter().map(Converted::json).collect();
        Json::obj()
            .with("node", self.node)
            .with("exact", self.exact())
            .with("error", self.error.clone())
            .with("promotion", if self.promotion { "on" } else { "disabled" })
            .with("inputs", inputs)
    }
}

/// What a face of the final operation's result is, by its surface's kind, with the switch on
/// (PF5997): a **non-NURBS result face**. The switch converts the operation's *inputs* only,
/// so such a face is the operation's own (a Boolean or a blend that recognises a NURBS plane
/// or cylinder as one, or a new face such as a blend's) only where every input face was
/// converted ([`Conversion::exact`], `inputs_exact`); where one was kept in its own form (a
/// procedural surface with no exact net, among others) the face may be that input surviving
/// unchanged, and the note says so rather than naming either. `None` for a NURBS face, and
/// with the switch off.
#[must_use]
pub fn face_note(kind: &str, switch_on: bool, inputs_exact: bool) -> Option<&'static str> {
    if !switch_on {
        return None;
    }
    match kind {
        "nurbs" => None,
        _ if inputs_exact => Some(
            "non-NURBS result face: every input face was converted, so the operation made it in this form",
        ),
        _ => Some(
            "non-NURBS result face: the operation's, or an input face the switch kept in its own form",
        ),
    }
}

/// The non-NURBS faces of a result, given by surface kind ([`face_note`]).
#[must_use]
pub fn non_nurbs_faces(surfaces: &std::collections::BTreeMap<String, usize>) -> usize {
    surfaces
        .iter()
        .filter(|(k, _)| k.as_str() != "nurbs")
        .map(|(_, n)| n)
        .sum()
}
