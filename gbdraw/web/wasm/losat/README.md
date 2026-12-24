The LOSAT WebAssembly modules of the Web app, each stored gzip-compressed
(`losat.wasm.gz`, `losat-threaded.wasm.gz`) so that every served file stays
under the 25 MiB limit of a hosted file. The app fetches the stored file,
expands it, and compiles the module:

- `losat.wasm`: serial WASI reactor with the direct `losat_web_*` API (LOSAT
  `docs/web/abi_v1.md`). The host calls `_initialize` once after instantiation.
- `losat-threaded.wasm`: threaded WASI command for cross-origin-isolated
  browsers, built as LOSAT's release builds its `wasm32-wasip1-threads` asset
  (features `wasm-threads,no-web-abi-v1`: the threaded Worker runs the command
  and calls no `losat_web_*`). It exports `_start` and `wasi_thread_start`, imports shared memory
  from `env.memory`, and imports `wasi.thread-spawn`. LOSAT's shared-memory guard
  has rewritten its memory operations (its record is the custom section
  `losat.shared_memory_guard`); the Web app compiles the file as it is.

`losat-build.json` records their build: the LOSAT commit, the build commands,
the toolchain, each module's sha256 and size, the name, sha256 and size of its
stored gzip file, the page limits of the memory the
threaded file imports, its guard record, and the guard that wrote it (LOSAT's
`tests/wasi_shared_memory.js`, copied byte for byte to
`tools/losat/wasi_shared_memory.js`). `tests/test_losat_wasm_build.py` fails when
a stored file or the module it expands to does not match it, or when that guard's `verify` refuses the threaded
file or counts other guarded instructions than the record. The Web app
(`js/services/losat-build.generated.js`) records the build's `version` with each
search, expands a fetched file to at most the recorded size and compiles the
module only when its sha256 is the recorded one, sends
the `version` with each message to its LOSAT workers, which refuse another
build's, and sizes each threaded job's shared memory from those limits. A page
that stayed open while the server was updated reports this and asks for a
reload instead of running another build's files or workers.

## Rebuild

From a clean checkout of `https://github.com/satoshikawato/LOSAT` at the chosen
commit (its `rust-toolchain.toml` selects the toolchain and both Wasm targets):

```bash
cd "$LOSAT_SRC/LOSAT"
export CARGO_TARGET_DIR="$TARGET_DIR"
cargo build --release --locked --lib --target wasm32-wasip1 --no-default-features
cargo build --release --locked --bin losat --target wasm32-wasip1-threads --features wasm-threads,no-web-abi-v1
cd "$GBDRAW_SRC"
python tools/record_losat_wasm_build.py --losat-src "$LOSAT_SRC" --target-dir "$TARGET_DIR"
```

The tool takes `wasm32-wasip1/release/losat.wasm` as `losat.wasm`, writes
`wasm32-wasip1-threads/release/losat.wasm` through LOSAT's
`tests/wasi_shared_memory.js guard` as `losat-threaded.wasm` (cargo's output is
not guarded, and the tool stops when the guard is older than version 4 or guarded
nothing), stores each module as gzip (level 9, no timestamp, so the same module
gives the same file with the same zlib; `losat-build.json` records the stored
file's sha256), deletes any uncompressed module left in this folder,
copies that guard to `tools/losat/`, and rewrites `losat-build.json` and the
generated module.

Then qualify the frozen browser LOSAT evidence of the tutorial data again with
the new serial file, and check the result:

```bash
python tools/qualify_lambda_de3_comparison_fixture.py --write
python tools/qualify_lambda_de3_comparison_fixture.py
python tools/record_losat_wasm_build.py --check
```

`--write` runs each search in Chromium (Python Playwright) and writes each TSV
under `tutorial-data/lambda-de3-comparison/` together with its entry in
`tutorial-data/manifest.json` (bytes, rows, and the LOSAT version and sha256
that produced it). When a TSV changes, check every figure that draws it (the
tutorials and captures that name `lambda-de3`) before committing it.

Panic messages in the files hold the absolute paths of the build (the Cargo
registry and LOSAT's `src/cli.rs`), so bytes depend on where it ran. For the same
bytes as LOSAT's release asset `LOSAT-<version>-wasm32-wasip1-threads.tar.gz`,
build with `CARGO_HOME=/home/runner/.cargo` (a fresh registry) in a checkout at
`/home/runner/work/LOSAT/LOSAT`, for example by binding both paths with
`bwrap`; `--remap-path-prefix` is not enough, because it changes the file name
in the module's name section. The shipped `losat-threaded.wasm` of the build
`losat-build.json` records (its `commit` and `cargoVersion`) was built this way:
before the guard its sha256 is the release's `unguarded_sha256`, and after it
the module is the release asset's `losat.wasm` byte for byte, with the same
guard record.

Notes:

- The Web app keeps `losat.wasm` as the serial fallback. It is a local build:
  the release's `LOSAT-<version>-wasm32-wasip1.tar.gz` holds the command shape
  (`_start`), not this reactor with its `losat_web_*` exports, so there is
  nothing to compare it with. It reproduces from a fresh clone at CI's paths.
- Threaded browser execution needs COOP/COEP response headers so that
  `SharedArrayBuffer` is available.
- For threaded LOSAT, `-num_threads N` is N compute threads. The browser
  wrapper runs the main job worker plus `N - 1` WASI thread workers.
- Both files read LOSAT's NCBI option spelling (`-task`, `-max_target_seqs`).
  The Web keeps the raw-cache spelling (`--task`) in its args and spells them
  with `LOSAT_SEARCH_FLAGS` (generated from `gbdraw/comparisons/losat_runtime.py`).
