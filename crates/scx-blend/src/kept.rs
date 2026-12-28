// Written for solidcorex. Apache-2.0.
//! A held chamfer's kept definition, read off its made face (row `PF5146`, the pin's
//! `fillet_exact::keep_circle_chord` and its surface's `set_exact_round`).
//!
//! A chamfer whose setbacks are held at every station ([`scx_surface::blend::Size::Setbacks`])
//! on two supports whose sections are lines has a closed form, the chamfer of the lines' own
//! wedge ([`scx_surface::blend::Blend::kept`]): a hole's rim on a plane chamfered so is a cone
//! (row `PF4993`). As the pin's, the blend is built, met and cut as its net: the made face's
//! surface stays its procedural net, every intersection, check and boolean runs on the net,
//! and the closed form is only the definition the net keeps
//! ([`scx_surface::BlendSurface::kept`]). Put on the face as its surface instead, a
//! neighbour's net meets the cone nearly tangent at a mitre, where the net's fit ripple is as
//! large as the crossing angle, and the check leaves the pair undecided where the pin's
//! net-to-net reading decides it (a creased island's chamfer mitre).
//!
//! **Proved where read.** The pin keeps the definition only after `ExactRound::recertify`
//! proves the net on it, and refuses the fillet where that fails. scx derives the definition
//! from the blend the net was built from, so nothing is stored that an edit must carry, and
//! [`kept`] proves the face's net within the approximation tolerance of it, the same side out
//! ([`scx_bodyq::spline_on_analytic`]), on each read. Where the proof fails the face has no kept
//! form and keeps its net: the same shape either way (route trade-off, 12-17).

pub use scx_bodyq::kept_chamfer as kept;
