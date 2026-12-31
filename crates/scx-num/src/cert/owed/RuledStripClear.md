That a ruled strip off a body's edge chain does not meet itself (row `PF10352`,
`scx_surfacing::ruled`). A detected fold or overlap is refused. A flat strip is proved clear by the
signs of its rows' areas and by its outline; where those stay undecided it is built and owes this,
with no search. A strip along one direction is proved clear by its edge seen along that direction.
Where that stays undecided, and for any other strip off its plane, the strip is searched by samples
(`NurbsSurface::crosses_itself_anywhere`), its two ends against each other too: a crossing found is
proved, one missed is not known. The search looks for sheets that cross, so two parts of a strip that
lie on each other in one plane can remain (`PF11437`). The pin asks the same by the
crossings of the loop of a flat strip's face alone.
Owed: a proof that no two places of the strip are one point in space.
