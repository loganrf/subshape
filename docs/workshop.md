# The SolidCraft Workshop listing

As of 21 Dec 2026 (Subshape 0.2.0). Subshape is listed on the
[SolidCraft Workshop](https://workshop.solidcraft.io) from release 0.2.0 (Logan, 18 Dec 2026; this
replaces decision D-32 of the Subshape specification).

The files and the checks are the same as in Shipshape (see
[Shipshape docs/workshop.md](https://github.com/loganrf/shipshape/blob/main/docs/workshop.md)
for the Workshop rules):

| File | What it is |
|---|---|
| [`solidcraft-workshop.json`](../solidcraft-workshop.json) | The listing. The Workshop reads it on the default branch, and the files at the release tag. |
| [`WORKSHOP.md`](../WORKSHOP.md) | The long description on the item page. |
| [`docs/img/workshop-cover.png`](img/workshop-cover.png) | The cover, 1600 x 1200 (4:3). `python docs/img/make_workshop_cover.py` makes it. |
| [`ATTRIBUTION.md`](../ATTRIBUTION.md) | Author, source and licence of each non-code file. |
| [`plugin/workshop.py`](../plugin/workshop.py) | `apply` writes the fields that come from other files; `check` checks the Workshop's rules and the agreement with the repository. |
| [`tests/test_workshop.py`](../tests/test_workshop.py) | Runs the checks in CI. |

Each release has `subshape-<version>.zip`, a copy of the package for the newest supported
SolidCraft. The listing names this file. SolidCraft's update check uses the same name
(`"updates": {"github": "loganrf/subshape"}` in `plugin.json`).

## List Subshape (once, from 0.2.0)

This needs a person: the Workshop has no token API, and only the owner or an admin of the
repository can list it.

1. Make a release whose tag has `solidcraft-workshop.json`, `WORKSHOP.md` and the cover, and
   whose assets have `subshape-<version>.zip`. Push only the tag `v<version>`: the release
   workflow makes the GitHub release with its files. If you make the release by hand on GitHub,
   the Workshop can read it before the workflow adds the package (the warning "not an asset").
   Then click **Refresh from GitHub** on the item page.
2. On <https://workshop.solidcraft.io/publish>, sign in with GitHub (as `loganrf`).
3. Under **List from GitHub**, enter `loganrf/subshape` and click **Check repository**.
4. If the check passes, agree to the Terms, confirm that you may share the work, and list it.

After the listing, the Workshop reads the newest release again about every 30 minutes. A new
listing shows as "Unverified".

## After each version change

Run `python plugin/workshop.py apply`. It sets the version, the newest SolidCraft version, the
package asset and the permissions. `tests/test_workshop.py` fails when the listing is not current.
Also keep `WORKSHOP.md` current: the number of entries, the table of entries and the limits.
