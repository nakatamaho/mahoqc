# Verification

Verification separates three questions:

1. **Source fidelity**: the definition in the permitted source was read and
   mapped into MahoQC notation correctly.
2. **Mathematical correctness**: the derivation from that definition is sound.
3. **Implementation correctness**: the code evaluates the formulation correctly,
   checked against an oracle that does not reproduce its implementation path.

Evidence is recorded here, one record per module. Regression reference
values under [`../../regression/`](../../regression/README.md) detect unintended
changes; they are not verification evidence by themselves.

| Record | Scope |
| --- | --- |
| [`linalg.md`](linalg.md) | Oracles and tolerances of the `linalg` tests |
