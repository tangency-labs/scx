Which way round its sections the rails of a loft along two or more rails are guided, where one goes
half round them or more, or where samples said which (`scx_make::loft` rails, `Railed::way_round`,
row PF12938). The rails' ends say where round the sections each arrives, not which way it went.
Where the turn that keeps the rails from passing each other sends one half round or more, scx takes the ways by which the rails turn, against each other, about the straight
line between the two sections' middles, whole turns counted by control points and not at places
(`Railed::wound`). Where a rail or an outline runs through that line, or the outlines do not lie
round it, the way whose guided points lie nearer the rail at 17 even places is taken. solidcore has
no such choice: it always takes the shorter way by its count of pieces and refuses two rails that
then pass each other (`scale_rails_pass`). Owed: that the loft's own sections between the two lie
round that line, or another line they do lie round, so that a rail's turn about it is its way round
them; and for the places read, a bound on the distances between them.
