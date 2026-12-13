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
run it next to the restart side-cars. The record names the archived starting
coefficients by file name, so the replay can use its own prefix and leave the
restart files unchanged:

```sh
jq '.input | .output.prefix = "replay"' restart-result.json > replay-input.json
mahoqc-scf replay-input.json > replay-result.json
```

With the echoed prefix `restart` the replay would write to the restart side-cars
again.
