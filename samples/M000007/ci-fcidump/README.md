# Export water CASCI(4,4)

Keep the CI output beside its integral files. Export to a new file named `FCIDUMP`; do not redirect the JSON report to this file.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-ci input.json > run.json
echo '{"source":"run.json","file":"FCIDUMP"}' | mahoqc-fcidump - > conversion.json
```

See the [manual](../../../docs/manual/mahoqc-fcidump.md).
