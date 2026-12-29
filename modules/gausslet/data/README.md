# Line data of the gausslets

Complete sets of numbers from which `receive` and `assemble` of [`gausslet`](..) make a line without MPFR
([what they need](../../../docs/design/gausslet-integrals.md#without-mpfr), [form and use](../../../docs/design/gausslet-executable.md#line-data)).
They are computed by MahoQC with the MPFR program of G0; no number comes from a publication or another program.

| File | For |
| --- | --- |
| [`w652-1-p53.json`](w652-1-p53.json) | binary32 and binary64 |
| [`w652-1-p113.json`](w652-1-p113.json) | binary128 |
| [`w652-1-p256.json`](w652-1-p256.json) | MPFR with 256 bits |
| [`w652-1.provenance.json`](w652-1.provenance.json) | commands, revision, software, SHA-256 of each file |

`w652-1` is the filter W652 in one stage with unit width. A number `-1a3p-7` is $-\mathrm{1a3}_{16}\times2^{-7}$, exactly.
[`check-gausslet-line.py`](../../../tools/check-gausslet-line.py) compares digests and form;
[`convert-gausslet-line.py`](../../../tools/convert-gausslet-line.py) writes a file from a new preparation or compares one with it.
Never edit a file by hand: make it again with the commands of the record and write the new digests there.
