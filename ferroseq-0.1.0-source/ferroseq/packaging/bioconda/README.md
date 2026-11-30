# Getting ferroseq onto Bioconda

`ferroseq/meta.yaml` + `ferroseq/build.sh` are a ready-to-submit recipe, modelled on Bioconda's
polars-bio recipe (also a Rust/maturin Polars extension). A local copy of this recipe passed
`bioconda-utils lint` and was built with `bioconda-utils build` (Bioconda's own tooling, v5.3.0).

## 0. Prerequisites

- ferroseq is **released on PyPI with an sdist** (the release workflow uploads one). Bioconda builds from
  source; the recipe downloads the sdist from PyPI.
- A GitHub account. You do not need to be a Bioconda member.

## 1. Fill in the placeholders

In `ferroseq/meta.yaml`:

| Placeholder | Replace with |
|---|---|
| `REPLACE_WITH_SDIST_SHA256` | `curl -sL https://pypi.org/packages/source/f/ferroseq/ferroseq-0.1.0.tar.gz \| sha256sum` |
| `OWNER` (3×) | your GitHub user/org that hosts ferroseq |
| `YOUR_GITHUB_HANDLE` | your GitHub handle (you become the recipe maintainer and get pinged on updates) |

## 2. Fork and add the recipe

```bash
# fork https://github.com/bioconda/bioconda-recipes on GitHub first, then:
git clone --depth 1 --filter=blob:none --sparse https://github.com/<you>/bioconda-recipes
cd bioconda-recipes
git sparse-checkout set --no-cone /config.yml /build-fail-blacklist '/recipes/ferroseq/*'
git checkout -b add-ferroseq
mkdir -p recipes/ferroseq
cp /path/to/ferroseq/packaging/bioconda/ferroseq/{meta.yaml,build.sh} recipes/ferroseq/
```

## 3. Lint and build locally (recommended; CI will do it anyway)

```bash
conda create -n bioconda -c conda-forge -c bioconda bioconda-utils    # or mamba / pixi
conda activate bioconda
bioconda-utils lint  recipes config.yml --packages ferroseq
bioconda-utils build recipes config.yml --packages ferroseq            # add --docker --mulled-test
                                                                        # to run the container test too
```

The test section deliberately runs the compiled kernels and the Rust FASTQ parser, not just
`import ferroseq`, and avoids square brackets in test commands (they can be mangled when the command
is re-run inside the minimal "mulled" container).

## 4. Open the pull request

```bash
git add recipes/ferroseq
git commit -m "Add ferroseq 0.1.0"
git push -u origin add-ferroseq
```

Open a PR against `bioconda/bioconda-recipes` titled **"Add ferroseq"**. CI builds linux-64 and osx-64,
plus linux-aarch64 and osx-arm64 (requested under `extra: additional-platforms`), and runs the tests in a
minimal container.

When CI is green, comment:

```
@BiocondaBot please add label
```

That adds the "please review & merge" label; a Bioconda member reviews and merges. Useful extra:
`@BiocondaBot please fetch artifacts` posts links to the CI-built packages so you can test them.

## 5. After the merge

- `conda install -c conda-forge -c bioconda ferroseq` works once the package is uploaded.
- A Docker/Singularity image appears automatically on BioContainers (`quay.io/biocontainers/ferroseq`),
  which is what nf-core and Galaxy tool wrappers consume.
- **Future releases are automatic**: Bioconda's autobump bot watches PyPI, opens an "Update ferroseq to X"
  PR with the new version and hash, and you (as maintainer) are notified. If tests pass and nobody objects,
  it is merged.
- Optional: register ferroseq on [bio.tools](https://bio.tools) and add `identifiers: - biotools:ferroseq`
  (and a `doi:` once you have a JOSS/Zenodo DOI) under `extra:` in a later update.

## If the build fails

- `pip check` fails → a run dependency is missing from `requirements: run`.
- Rust compile errors on a new platform → drop that platform from `additional-platforms` and note it
  in the PR; Bioconda maintainers can help (ping `@bioconda/core` in the PR).
- Licence lint errors → make sure `cargo-bundle-licenses` ran (it writes `THIRDPARTY.yml`) and both
  files are listed under `about: license_file`.
