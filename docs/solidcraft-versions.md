# Supported SolidCraft versions

As of 31 Dec 2026. Subshape supports SolidCraft 0.68, 0.75 and 0.79 (0.62 left the 3-week window on 28 Dec).

Subshape keeps the same version policy as [Shipshape](https://github.com/loganrf/shipshape/blob/main/docs/solidcraft-versions.md),
because both use the same host layer from [marinekit](https://github.com/loganrf/marinekit):

1. At least one SolidCraft version from each of the last 3 weeks, and at most 3 versions at a time.
2. One plugin package for each version in each release.
3. The README has a note near the top that names the supported versions.

`plugin/hosts.json` lists the versions. `plugin/hosts.py` reads and checks it (`check`, `list`,
`matrix`, `weeks`, `features`, `nearest`). `tests/test_hosts.py` checks that the file keeps the
rules and agrees with `pyproject.toml`, `plugin.json`, the plugin crate and the README.


The code of `plugin/hosts.py`, `plugin/build.sh`, `plugin/package.sh`, `plugin/workshop.py` and the
release jobs is in marinekit (`marinekit.tools` and the reusable workflow `plugin-release.yml`,
since Shipshape 0.8.0). The files here call it with the same commands; they need the marinekit
package (`pip install -e '.[test]'` installs it).

## Add a SolidCraft version

1. Add it to `plugin/hosts.json` (oldest first). If a supported version falls out of the 3-week
   window, take it out.
2. Change the `solidcraft` pin in `pyproject.toml` and the README note.
3. If code needs a version feature, add it to `[features]` in `plugin/subshape-src/Cargo.toml`
   and list it in `hosts.json`. No version needs one now. `host-0-65` (marinekit's whole-hull cuts
   in `stab`, for SolidCraft 0.65 and newer) is gone: all packages cut the whole hull.
4. CI runs the plugin test cases and `solidcraft plugin check` for each version.

## Test results

| Date | SolidCraft | Plugin test cases | `plugin check` |
| --- | --- | --- | --- |
| 16 Dec 2026 | 0.65 | 1 of 1 pass | no problems |
| 17 Dec 2026 | 0.66 | 24 of 24 pass; pytest 113 pass | no problems (7 icon warnings: <rect>) |
| 31 Dec 2026 | 0.75 | 25 of 25 pass; pytest 122 pass | CI |
| 31 Dec 2026 | 0.79 | 25 of 25 pass; pytest 122 pass | CI |
