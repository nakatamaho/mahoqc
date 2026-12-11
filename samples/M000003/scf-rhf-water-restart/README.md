# RHF water restart

From a copy of this directory, with `mahoqc-scf` and `jq` on `PATH`:

```sh
mahoqc-scf input.json > first-result.json
jq '.method.guess = {kind:"restart",file:"first-result.json"} |
    .output.prefix = "restart"' input.json > restart-input.json
mahoqc-scf restart-input.json > restart-result.json
```

Keep each result with its side-cars. The first run uses the core guess and
writes files with the prefix `input`. The restarted run uses a different
prefix and archives the starting coefficients independently of the first run.
To repeat the restart without the first archive, extract the echoed input and
run it next to the restart side-cars. Do not change the echoed prefix: the
record points to the archived starting coefficients under that prefix.

```sh
jq '.input' restart-result.json > replay-input.json
mahoqc-scf replay-input.json > replay-result.json
```

Replay writes to the restart prefix again. Copy the restart archive first
if you want to preserve its files unchanged.
