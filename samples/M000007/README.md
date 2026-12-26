# M7: configuration interaction

Copy one directory and follow its README with the programs on `PATH`.
All seven examples use spherical STO-3G and binary64. See the
[CI controls](../../docs/manual/mahoqc-ci.md) and
[export format](../../docs/manual/mahoqc-fcidump.md).

- [Water CISD](ci-cisd-water/README.md): freeze the lowest pair.
- [Water CIS](ci-cis-water/README.md): search every label.
- [Water CASCI](ci-casci-water/README.md): specify four electrons and four orbitals.
- [Water full CI](ci-fci-water/README.md): correlate all electrons.
- [OH ROHF CISD](ci-ohrohf-cisd/README.md): inspect the class-sector space.
- [Oxygen full CI](ci-fci-o2-singlet/README.md): preserve the linear group with whole-level occupations.
- [Convert a water Hamiltonian](ci-fcidump/README.md): write a separate FCIDUMP file.
