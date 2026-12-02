# Contributing

Use a new environment and run `python -m pytest` and the synthetic example.
Keep tests small, deterministic and independent of private model archives.
Do not commit credentials, institutional data without redistribution rights,
WRF/GSI executables, coefficient files or multi-gigabyte outputs.

For a new product adapter, document wavelength, units, QC, grid resolution,
missing-data provenance, time representation and the source of uncertainty.
Preserve errors rather than supplying arbitrary defaults. Add rejection tests
and a source-value/sigma round-trip test. A successful schema conversion is not
proof that the uncertainty model is suitable for assimilation.

For a new GSI/CRTM version, use a separate pinned integration manifest; do not
weaken hash gates or silently alter the reference configuration. Test forward
and derivative paths, source neutrality, invalid metadata, aerosol-only restart
handoff and the absence of changes to unaffected observation types.

If reporting scientific skill, identify training/validation overlap, background
and observation covariance choices, product coverage differences and sample
sizes. Keep forecast verification separate from in-sample departure fitting.
Do not describe a diagnostic residual decomposition as causal impact.

Changes to numerical behavior or the observation schema require explicit
version notes. Preserve upstream attribution and the project's licensing
boundary. Development used AI-assisted coding; tests and review, not that
assistance, establish the stated validation scope.
