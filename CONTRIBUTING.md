# Contributing to senri

senri started as a C++ rewrite of VarDictJava 1.8.3. Version 0.1.0 reproduces its output
exactly (see `docs/release-notes/v0.1.0.md`). Later versions improve on it, so differences from
VarDictJava are expected. What must not happen is an *unintended* change, and the regression
tests below exist to catch those. A deliberate change is recorded by updating the expected
output in the same commit.

## Requirements

- CMake ≥ 3.25, Ninja
- One of: GCC ≥ 14; Clang ≥ 18 with libstdc++ 14; Clang ≥ 20 with libc++ 20
- zlib, libbz2, liblzma (libdeflate optional). htslib 1.22.1 is downloaded (pinned by SHA-256) and
  built automatically; `-DSENRI_HTSLIB_TARBALL=<file>` builds offline.
- jemalloc 5.4.0, only with `-DSENRI_JEMALLOC=ON`: downloaded (pinned by SHA-256) and built
  automatically; `-DSENRI_JEMALLOC_TARBALL=<file>` builds offline. The static release build turns
  it on. It is off by default elsewhere, and cannot be combined with `SENRI_SANITIZE`, because
  the sanitizers need their own allocator.
- Optional: bcftools (the regression tests also check that every VCF parses);
  [aardvark](https://github.com/PacificBiosciences/aardvark) for truth-set benchmarks;
  `clang-format-20` and `clang-tidy-20` for lint.

CMake options: `SENRI_STATIC`, `SENRI_BUILD_TESTS` (on), `SENRI_WERROR`,
`SENRI_SANITIZE` (ASan + UBSan), `SENRI_LIBDEFLATE` (on), `SENRI_JEMALLOC`,
`SENRI_HTSLIB_TARBALL`, `SENRI_JEMALLOC_TARBALL`,
`SENRI_DOWNLOAD_CACHE` (default `~/.cache/senri/downloads`).

## Build and test

```
# debug build with warnings as errors
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug -DCMAKE_C_COMPILER=gcc-14 -DCMAKE_CXX_COMPILER=g++-14 -DSENRI_WERROR=ON
cmake --build build
# unit, CLI, regression and invariant tests
ctest --test-dir build --output-on-failure -j 8

# Clang + libc++ with ASan and UBSan (also catches standard-library portability issues)
cmake -S . -B build-asan -G Ninja -DCMAKE_BUILD_TYPE=Debug -DCMAKE_C_COMPILER=clang-20 -DCMAKE_CXX_COMPILER=clang++-20 \
      -DCMAKE_CXX_FLAGS=-stdlib=libc++ -DSENRI_SANITIZE=ON
cmake --build build-asan && ctest --test-dir build-asan --output-on-failure -j 8

# static Linux binary, as released (Debian trixie, glibc): writes out/senri
docker build -f docker/debian-static.Dockerfile --target export --output type=local,dest=out .
# the same with glibc's allocator instead of jemalloc
docker build -f docker/debian-static.Dockerfile --build-arg SENRI_JEMALLOC=OFF --target export --output type=local,dest=out-glibc .
```

Unit tests use doctest (`tests/third_party/doctest.h`) in `tests/unit/`, with their data in
`tests/unit/data/`; add new test files to `tests/unit/CMakeLists.txt`. Every new behaviour needs
a unit or regression test.

## Regression tests

All test tooling is C++: `tests/testkit/`, built as `build/tests/testkit/senri-testkit`
(`senri-testkit --help`). The repository has no Python.

`tests/regression/` holds 90 cases (single sample and tumour/normal: SNVs, indels, complex
variants, SVs, soft-clips, splicing, `-p`), with their BAMs and reference slices, which come
from the VarDictJava test suite:

- `cases/<case>.txt`: line 1 is the case (mode, reference, BAM, region, options); the rest is
  senri's expected `--tsv` output.
- `vcf/<case>.vcf`: the expected VCF of the same case.
- `synthetic/`: crafted TSV rows (many contigs, SVs, clusters, edge values) and the VCF that
  `senri --dev-tsv-to-vcf` writes for them with each set of VCF options.

```
TK=build/tests/testkit/senri-testkit
# compare with the expected output; --diff N shows differing rows, -k selects cases by name
$TK regress --binary build/senri [--part tsv,vcf,synthetic] [--mode Simple|Somatic] [-k substr] --diff 5
# after a deliberate change of output: rewrite the expectations, review, commit them with the change
$TK regress --binary build/senri --update && git diff --stat tests/regression
# invariants: -th N writes exactly what -th 1 writes; -p never changes the calls
$TK threads --binary build/senri -th 4
$TK reject-invariant --binary build/senri
```

## Benchmarks

```
# truth-set benchmark with aardvark: recall per variant type, optional call snapshot
$TK bench --binary build/senri --reference ref.fa --bed targets.bed -b sample.bam -N sample \
    --truth truth.vcf.gz [--snapshot FILE [--update-snapshot]] [--min-recall 1] -th 16 -- -f 0.01
# tumour/normal: score an existing VCF (PASS, STATUS Somatic, AF >= X)
$TK bench --vcf calls.vcf --reference ref.fa --bed eval.bed --truth truth.vcf.gz --somatic --min-af 0.05
```

CI runs the Oncospan benchmark: every truth variant must be recalled, and the call set must
equal `tests/validation/oncospan_snapshot.tsv` (update it with `--update-snapshot` when the
calls change on purpose).

## Code rules

- C++23 without compiler extensions, building with every compiler listed above. Allowed: all of
  C++20, plus `std::expected`, `std::print`/`std::println`, `std::ranges::to`,
  `string::contains`, `std::to_underlying`, `std::unreachable`, `std::byteswap`. Not yet:
  `std::mdspan`, `std::flat_map`, `std::generator`, modules, deducing `this`, `std::stacktrace`.
- No `std::regex` (use `util/regex_engine`), no floating-point `std::from_chars` (use
  `util::parse_double`). Numbers that appear in output go through `util/num_format`, which
  defines how they are written.
- Runtime dependencies: htslib and its compression libraries, and jemalloc as the allocator of
  the release binary. Nothing else. The code must not call jemalloc's own API, so that every
  build also works without it.
- No global mutable state: an immutable `Config` is passed by const reference.
- Formatting: `.clang-format`. Static analysis: `.clang-tidy`, every enabled check clean.

```
git ls-files 'src/*.[ch]pp' 'tests/unit/*.cpp' 'tests/testkit/*.[ch]pp' | xargs clang-format-20 --dry-run --Werror   # fix: -i
cmake -S . -B build-lint -G Ninja -DCMAKE_C_COMPILER=clang-19 -DCMAKE_CXX_COMPILER=clang++-19 && cmake --build build-lint --target htslib_ext
run-clang-tidy-20 -p build-lint -quiet "$PWD/(src|tests/testkit)/"
```

## Branches and CI

Changes go from a feature branch to `test`, then to `main`. `main` only receives commits that
passed CI on `test`; never commit to it directly.

CI (`.github/workflows/ci.yml`) runs on the maintainer's self-hosted runner and takes about 7
minutes. It starts when `test` is pushed, which needs write access. Pushes to feature branches or
`main`, and pull requests, do not start it: contributors without write access should run the tests
above locally and open a pull request, and a maintainer takes the change through CI. Jobs run in
this order:

1. **lint**: no Python, clang-format, clang-tidy.
2. **static**: the Docker static build, which runs all the tests inside, a check that the
   binary is static and uses jemalloc, then the Oncospan accuracy gate.
3. **sanitizers**: ASan + UBSan, and TSan, on the tests and a subset of the panel. Their output
   must match the static binary's byte for byte.

### Merging a change (maintainers)

1. Commit on a feature branch, with the tests passing locally. If users will notice the change, add
   it to `docs/release-notes/unreleased.md` (see [Release notes](#release-notes)).
2. Merge it into `test` and push, which starts CI:

   ```
   git switch test && git pull --ff-only
   git merge --ff-only my-feature      # if this fails, rebase my-feature onto test first
   git push origin test
   gh run watch                        # or follow it on the Actions page
   ```

   If CI fails, fix it on the feature branch and repeat this step.
3. When CI has passed, move `main` to the same commit:

   ```
   git push origin test:main
   ```

   GitHub rejects the push if the CI checks have not passed on that commit.

## Releases (maintainers)

The tests, packaging and draft notes are automated (`.github/workflows/release.yml`). Preparing the
version, pushing the tag and publishing the draft are done by hand. For example, for v0.2.0:

1. **Prepare the version** on a feature branch:
   - set `VERSION` in `project(senri …)` in `CMakeLists.txt` to `0.2.0`; the tag must match it;
   - update the archive names in the Install section of `README.md`;
   - create a `docs/release-notes/unreleased.md` for the release notes and add/update as necessary. When final, rename it to the desired version (example below) and commit the file along with other changes in the feature/fix/develpoment branch prior to merge to test and main and publishing the release. 
   - rename the notes: `git mv docs/release-notes/unreleased.md docs/release-notes/v0.2.0.md`.
2. **Merge it** through `test` into `main`, as above.
3. **Tag** the commit that is now on `main`:

   ```
   git switch main && git pull --ff-only
   git tag -a v0.2.0 -m "senri 0.2.0"
   git push origin v0.2.0
   ```

   The workflow checks the tag against the version, runs the whole CI again with the Clang static
   analyzer, packages the static binary with the licences, README and `SHA256SUMS`, and creates a
   **draft** GitHub release.
4. **Review and publish** the draft on the Releases page: delete the line "Draft generated by the
   release workflow…", check the notes, then publish. Nothing is public until then.

If the workflow fails for a temporary reason, re-run it from the Actions page; a re-run also updates
an existing draft. If the code needs a fix, take the fix through `test` and `main`, then move the tag
to the new commit. Do that only while the release is unpublished: never move a published tag, release
a new version instead.

### Release notes

`docs/release-notes/` has one file per version, named exactly like its tag (`v0.2.0.md`).

- Write only the highlights: what changed for users, and why. The workflow adds the downloads,
  checksums, commit list and Oncospan results.
- Between releases, collect the notes in `unreleased.md` (create it if it does not exist). The
  workflow ignores that name, so rename the file before tagging.
- The file must be in the tagged commit. If it is missing or misnamed, the release still succeeds,
  without the highlights and without a warning.
- Leave the files of published versions as they are.
