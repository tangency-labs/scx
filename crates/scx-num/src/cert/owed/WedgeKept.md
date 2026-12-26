A chamfer held from the edge whose wedge is not proved to keep its side (row `PF1992`), along the
edge itself (`scx_blend` wedge's `keeps_side`) or past its ends (`PastEnd`, row `PF6216`): the
proof ran out of pieces, or a face gives no enclosure of its normals (a wrapped pocket's
procedural wall gives none at any width). A wedge proved to turn over is refused; one not proved
either way is not lost to that: each station reads the side its sections leave the edge to
(`scx_surface` `Blend::opening`), and the faces built from the run owe this kind in place of
`ChamferAlong`, which they owe as well (every held chamfer does). A chamfer whose wedge is proved
does not carry it. The pin asks no such question, so the pin method is `none`.
Arms: pending (Prove runs the sampled arm too, with the sampled warning).
Owed: the sign of `(n_0 x n_1) . T` over the edge and past its ends on every surface kind, a
procedural face's normals enclosed, tier L.
