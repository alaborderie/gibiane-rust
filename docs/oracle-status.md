# Cast3M oracle status

**Status: BLOCKED** (checked 2026-12-24 on Linux, Ubuntu 26.04.1, x86_64)

No Cast3M is installed, and Linux has no authorized way to download it. A person
has to obtain the archive from CEA and accept its licence. No real Cast3M run has
happened, so there is no version, SHA256 or smoke-test proof yet.

## What you need to do

1. From your own browser, open <https://www-cast3m.cea.fr/index.php?page=dlcastem>.
2. Check that you are eligible for the free "Éducation & Recherche" licence.
   Commercial use needs a paid licence. Read the licence, fill in the form
   yourself, and download the Linux 64-bit archive (2026, version 26.0).
3. Copy the archive to Linux, outside this repository.
4. On Linux, run:

   ```bash
   scripts/install_cast3m.sh --tarball ~/Downloads/<archive>
   ```

   If it reports `no castemNN launcher`, the archive holds a vendor installer.
   The script keeps the extracted files under
   `~/.local/share/gibiane-benchmark/oracle/` and prints the path. Run the
   installer yourself, then:

   ```bash
   scripts/install_cast3m.sh --existing <installed dir>
   ```

If the CEA site refuses your browser too, ask the Cast3M team for access through
their official contact.

## Channels checked

| Channel | Result |
| --- | --- |
| Installed copy: `PATH`, `/opt`, `/usr/local`, home, filesystem name search | None found |
| `https://www-cast3m.cea.fr/` | HTTP 403 |
| `https://www-cast3m.cea.fr/robots.txt` | HTTP 403 |
| `…/index.php?page=dlcastem` | HTTP 403 |
| `…/index.php?xml=download1` | HTTP 403 |
| `…/index.php?xml=nouvelleversioncast3m` | HTTP 403 |
| `…/html/faq/Documentation_Utilisateur.pdf` | HTTP 403 |
| apt (Ubuntu repositories), snap, Homebrew | No package (flatpak is not installed) |
| Docker Hub (`cast3m`, `castem`) | No Cast3M image |
| Anaconda.org search (`cast3m`, `castem`) | Empty result; `conda-forge/cast3m` HTTP 404 |
| AUR (`cast3m`, `castem`) | 0 results |
| PyPI `cast3m` | HTTP 404 |
| Spack built-in package `cast3m` | HTTP 404 |

The 403 responses were not worked around: no spoofed client, proxy or mirror.

### Third-party material seen and not used

- `github.com/cast3m/cast3m` is a personal-type account, last pushed in 2019. Its
  contents were not opened, to avoid reading CEA source.
- `github.com/Funz/plugin-Cast3m` publishes `Funz-Cast3m.zip` release assets.
  They were not downloaded: a third party is not an authorized Cast3M source.
- `github.com/Tutanka01/cast3em-AI`, `docker/castem/Dockerfile`, was read as
  text only. Its comments say CEA forbids redistribution and requires
  registration, and it expects a user-supplied archive. Nothing was executed.

A web search summary of the CEA licence says redistribution to third parties is
not allowed. The licence itself could not be fetched (same site), so read it
before accepting.

## Scripts

- `scripts/install_cast3m.sh` registers an archive, an existing directory or a
  cea.fr link, under `flock`. It writes `oracle-manifest.json` with `VERIFIED`
  only after a real smoke run. It never accepts a licence or runs a vendor
  installer.
- `scripts/run_cast3m_oracle.sh INPUT.dgibi OUTPUT_DIR` runs one case in a fresh
  directory under `runs-rust/` and writes `result.json`. Without a verified
  oracle it returns `status: "blocked"` and exit code 77.

The shared manifest at
`~/.local/share/gibiane-benchmark/oracle-manifest.json` currently says
`BLOCKED`.

## Checks run

- `bash -n` and `shellcheck` pass on all three scripts.
- `tests/oracle/test_oracle_scripts.sh` passes. It uses a **fake** shell
  `castem99`, so it proves the scripts' plumbing only.
- The real installer exits 77 and records `BLOCKED`. The real runner, given the
  `ORACLE_OK` smoke file, returns `blocked` and exit 77.

## To confirm on the first real install

These rest on assumptions that only a real Cast3M can settle:

- The launcher is named `castemNN` and takes the `.dgibi` file as its argument.
- Error lines look like `***** ERREUR n *****` or `ARRET ANORMAL`. A line that
  only mentions `ERREUR` mid-sentence is listed in `error_mentions` and does not
  fail the run.
- A `MESS` of a quantity named `ERREUR` prints as
  `ERREUR 2.66454E-15 FLUX 1.00000E+00`. On stdout, a line made only of
  `ERREUR`, such a real (decimal point and exponent) and optional `LABEL real`
  pairs is listed in `error_mentions` instead. Every other line starting with
  `ERREUR`, including a bare integer and anything on stderr, stays an error.
- A headless run needs no X display. The runner unsets `DISPLAY`.
- The install tolerates a private `HOME`, which the runner sets for each run.
- Only the input file is copied into the run directory. Cases that read
  companion files are not supported yet.
