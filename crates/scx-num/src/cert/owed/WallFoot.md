Whether the band a convex blend lays on a face its rail is off holds a wall's foot, a concave
edge of that face, that is not read in closed form: a face that is no plane as the operation
reads it, or a foot along a curve (row `PF6951`; the pin's
`rails_fit_their_faces_judged_with_ops`; `scx_blend::off_judge::foot_in_band`). The foot is read
at 33 even points, each against the blend's section at the station of the asked edge nearest it:
in the band where it lies between that edge and the section's foot on the face, more than the
approximation tolerance from either. Where a point's station or section is not solved, and none
is found in the band, it is not decided. A part of the foot in the band that lies between two of the points
is not seen, and the blend may then run under the wall there. Apart from
`OffChainOverflowJudged`: that reads the blend's own rails at stations of the asked edge, which
may step over a short wall this reads.
A decision site (class `decision`): in the band, the blend goes into the wall or is refused as
into the material (`InsertError::IntoMaterial`); not decided, it goes into the wall or is
refused as not supported (`RollWhy::WallFoot`); recorded `Basis::Decided`, settled only by a
re-run under Prove.
Certified arm: a foot is passed where its boxes prove it outside the band itself, by the section's
own setback on a plane face along a straight edge or about a rim, or farther from the whole asked
edge than the section reaches, where both faces are exactly planes, or the other one a cylinder, an
extrusion or a cone standing square on the face (a net only where its points say so exactly); any other is not decided.
Owed: the foot proved clear of the rail, or within it, along its whole length.
Twin: scx-blend::net_wall_foot::a_curved_net_wall_is_never_cut_under
