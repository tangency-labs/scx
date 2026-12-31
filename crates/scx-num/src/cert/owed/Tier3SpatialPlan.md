The Tier-3 spatial and offset-medial overflow planner (`scx_blend::tier3`) built or trimmed a blend
face, smooth-sliver roll-over, Mode B cliff hold-line, swallowtail crease, or colliding-rib ridge
using sampled Newton contact refinement or uncertified surface fitting while the exact interval
certification of those constructions is deferred. Recorded on the body via `Basis::Sampled` so
callers running under `Proofs::Prove` receive the geometry with an explicit owed-proof warning.
The pin has no Tier-3 spatial planner, so the pin method is `none`.
Arms: pending (Prove reads it too, with the sampled warning).
Owed: certify the Tier-3 contact-rail deviation, procedural hold-line surface bound, and colliding-rib
SSI ridge trim gap by interval arithmetic rather than sampled Newton residuals.
