# alnbase query files used by hich

Copied from the alnbase repository (`query/extract/pairs.toml`,
`query/strand/directional.toml`, `unconverted.toml`) on 2026-10-20, from the
working tree after commit `fdf9abf`. `pairs.toml` was not yet committed in
alnbase at the time. `bwameth.toml` was removed on 2026-11-17, when minibwa
replaced bwameth ([decision 0007](../../../docs/decisions/0007-minibwa.md)).

They are copied, not referenced, so a hich run does not depend on where an
alnbase checkout is. When alnbase changes them, copy them again and note the
commit here.
