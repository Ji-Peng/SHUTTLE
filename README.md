# SHUTTLE

SHUTTLE is a lattice-based digital signature scheme: a Module-LWE Fiat-Shamir-with-aborts construction whose distinguishing feature is a *rejection-free inner masking loop* (the Iterated Rejection Sampler, IRS). Where a classic FSwA signer redraws the masking vector and restarts the whole signature on a rejected response, SHUTTLE walks the response toward an accepted lattice point one challenge-bit at a time, so the inner loop never aborts; only the outer norm gate and the entropy-coder support check can trigger a restart. The scheme is strongly unforgeable (SUF-CMA).

This repository ships three byte-exact implementations of SHUTTLE -- a pure-C99 scalar reference, an AVX2 build, and an AVX-512 build -- across three security levels, SHUTTLE-128, SHUTTLE-256, and SHUTTLE-512. Every level is available with either of two interchangeable symmetric (hash/XOF) backends: the SM3-based backend used as the default competition interface, and a SHAKE backend for apples-to-apples comparison against NIST lattice schemes. Within a fixed security level and symmetric backend, the reference, AVX2, and AVX-512 builds produce identical keys, signatures, and known-answer transcripts down to the byte.

## What it is

- Signature family: Module-LWE Fiat-Shamir-with-aborts, strongly unforgeable (SUF-CMA), with a rejection-free inner masking transition (IRS / a uniform-sampler `SamplerU` / a base-2 `ApproxLog` test) replacing the conventional outer-loop response rejection.
- Three security levels: SHUTTLE-128, SHUTTLE-256, SHUTTLE-512 (targeting roughly 128-, 256-, and 512-bit security). Each level is a separate build; there is no runtime level dispatch.
- Three implementations: `ref/` (portable scalar C99, also the reference oracle), `avx2/`, and `avx512/`. All three are byte-exact for a given level and symmetric backend.
- Two symmetric backends, selected at build time:
  - The default backend is built on an SM3 hash-DRBG and is the competition interface.
  - A SHAKE (Keccak) backend is selectable for direct comparison against NIST/SUPERCOP-style schemes.
  The two backends are genuinely distinct primitives and therefore define two distinct known-answer-test (KAT) sets; the reference and the two vectorized builds must agree byte-for-byte within each backend.
- Integer-only constant-time discipline: no floating point, no secret-dependent branches, no secret-dependent division or table-gather anywhere on the secret path. All `exp`/`log` evaluations needed by the samplers are fixed-point polynomial kernels with audited precision.

## Parameter sets

| Level | Ring degree $n$ | Modulus $q$ | NTT layout | Public key | Secret key | Signature (`CRYPTO_BYTES`) |
| --- | --- | --- | --- | --- | --- | --- |
| SHUTTLE-128 | 256 | 15361 | signed int16 | 1184 B | 2208 B | 1169 B |
| SHUTTLE-256 | 512 | 61441 | unsigned uint16 (valley) | 1856 B | 3584 B | 2371 B |
| SHUTTLE-512 | 1024 | 59393 | unsigned uint16 (valley) | 3712 B | 7168 B | 4784 B |

The module rank is fixed at $\ell = 3$ secret components across all levels; the error-vector component count and the challenge Hamming weight grow with the level. Public-key and secret-key sizes are exact and pinned by compile-time assertions. The signature is entropy-coded; `CRYPTO_BYTES` is the fixed capacity returned by the interface (`sig_get_sn_len_bytes`), and shorter encodings are zero-padded to it. Every value in this table is reproduced by the build (see Reproducible constants).

## Directory structure

```
ref/         pure C99 scalar: the reference implementation and the KAT oracle
avx2/        AVX2 build; symlinks the shared scalar files from ref/, forks only vectorized files
avx512/      AVX-512 build; same sharing model, forks the AVX-512 kernels
test/        cross-backend audit drivers (differential fuzz, fault injection, parser corpus)
tools/       constant generators with their logs (tools/log/), the Python reference model
             (tools/pyref/), and audit/bench helpers
docs/        constant-time methodology (docs/constant-time.md) and review notes
             (docs/design-notes/)
*.sh         the audit harness (run_tests.sh and the audit matrices) and packaging scripts
BUILD.md     backend layout, exact compile flags, and NGCC submission mapping
```

Key modules (each lives under `ref/` and is reused or forked by the vectorized backends):

- XOF / symmetric layer (`xof.h`, `symmetric.{c,h}`, `sm3xof.{c,h}`, `drng.{c,h}`, `fips202.{c,h}`): one unified XOF interface that resolves at build time to either the SM3 Hash-DRBG or SHAKE. Every randomness draw in keygen/sign/verify flows through it.
- NTT (`poly_ntt.{c,h}`, `ntt/<config>/`): per-modulus number-theoretic transform; one signed layout for SHUTTLE-128 and two unsigned valley layouts for the larger levels, hidden behind a uniform shim.
- Base sampler (`sampler.{c,h}`): constant-time reverse-CDT discrete-Gaussian sampler with a 96-bit (three 32-bit limb) cumulative-distribution comparison.
- Masking / accept sampler (`sampler_u.{c,h}`, `approx_exp.{c,h}`, `approx_log.{c,h}`): the wide masking-vector sampler and the integer-only fixed-point `exp` / base-2 `log` kernels that drive the accept tests.
- IRS (`irs.{c,h}`): the rejection-free inner masking transition that maps the masking sample to the signed response, running exactly $\tau$ (the challenge Hamming weight) transitions per signature.
- rANS codec (`rans.{c,h}`): a static range-asymmetric-numeral-system entropy coder that compresses the signature into the on-wire packet; it operates only on public post-signing data.
- Packing / rounding (`packing.{c,h}`, `rounding.{c,h}`, `poly.{c,h}`, `polyvec.{c,h}`): serialization, high/low-bit decomposition, and polynomial-vector arithmetic.
- Sign driver (`sign.{c,h}`): top-level KeyGen / Sign / Verify control flow.
- Interfaces (`SIG_AlgorithmInstance.{c,h}` and `api.h`): the competition `sig_*` interface adapter, and an in-tree NIST/SUPERCOP-style API used by the test drivers.

## Build and test

Builds are driven by `make` in each backend directory. The security level is a compile-time choice injected per binary via `SHUTTLE_MODE` (128, 256, or 512); the `MODES` make-variable selects which levels to build. Each binary is exactly one parameter set.

```sh
# Reference backend: build and run every test for every level
make -C ref check

# Build/test a single level
make -C ref check MODES=256

# AVX2 and AVX-512 backends (their KAT equals the reference KAT)
make -C avx2   check
make -C avx512 check

# Reference warning gate: the reference build must be warning-clean
make -C ref check-warn
```

`make -C ref check` builds the full per-level test suite (parameters, XOF, reduction, NTT, packing, samplers, IRS, rounding, rANS, end-to-end sign, and the KAT) and asserts a zero exit for each. Each backend builds its per-level test binaries under `<backend>/out/<test>_<level>` (for example `avx2/out/test_kat_256`). The exact compiler flags of each backend are listed in [BUILD.md](BUILD.md).

The competition interface is the four `sig_*` functions declared in `ref/SIG_AlgorithmInstance.h`:

```c
int sig_keygen(unsigned char *pk, unsigned long long *pk_len,
               unsigned char *sk, unsigned long long *sk_len);
int sig_sign  (unsigned char *sk, unsigned long long sk_len,
               unsigned char *m,  unsigned long long m_len,
               unsigned char *sn, unsigned long long *sn_len);
int sig_verify(unsigned char *pk, unsigned long long pk_len,
               unsigned char *sn, unsigned long long sn_len,
               unsigned char *m,  unsigned long long m_len);
```

`sig_keygen` / `sig_sign` return 0 on success and a negative error code otherwise; `sig_verify` returns 0 for a valid signature and -1 for an invalid one. The companion `sig_get_pk_len_bytes` / `sig_get_sk_len_bytes` / `sig_get_sn_len_bytes` report the byte lengths. An in-tree NIST-style API (`crypto_sign_keypair` / `crypto_sign_signature` / `crypto_sign_verify` and the FIPS 204-style `*_ctx` context-string variants, in `api.h`) is used by the test drivers.

## Switching the symmetric backend

The symmetric backend is a second, orthogonal build-time axis controlled by the `MODE` make-variable. The default (no extra flag, also selected by `MODE=NGCC`) is the SM3 Hash-DRBG competition interface; `MODE=SHA3` selects the SHAKE backend.

```sh
# Default (SM3 Hash-DRBG) backend
make -C ref check
make -C ref check-kat

# SHAKE backend
make -C ref MODE=SHA3 check
make -C ref MODE=SHA3 check-kat
```

The two backends are distinct primitives and therefore define two distinct KAT sets. Each `check-kat` invocation replays the byte protocol, hashes the public-key / secret-key / signature transcript, and asserts the result equals the recorded value (and that the signature verifies and that a tampered signature is rejected). The recorded hashes are:

| Level | Default (SM3) backend | SHAKE backend |
| --- | --- | --- |
| SHUTTLE-128 | 9297495366871494277 | 16905913742428011778 |
| SHUTTLE-256 | 3947022357257745279 | 2032405741605869172 |
| SHUTTLE-512 | 5362406529154431198 | 15415870389028824815 |

The `KAT_<level>_<MODE>` pins in `ref/Makefile` (mirrored in `avx2/Makefile` and `avx512/Makefile`) are authoritative. A change that alters any output re-records the pins in all three Makefiles and this table in the same commit.

## Reproducible constants

Every runtime constant in the scheme is derivable from the parameter set by an in-repository generator. Each generated value lives in a delimited `@@AUTOGEN:<name>@@ BEGIN/END` region inside a committed header, emitted by a Python generator under `tools/` together with a derivation log in `tools/log/`.

```sh
# Regenerate every generated table from tools/*.py
make -C ref tables

# Drift gate: re-run every generator and prove the committed bytes are unchanged
make -C ref check-consts
```

`make tables` regenerates the derived parameter and bound constants, the NTT roots and constant tables, the sampler distribution tables, the fixed-point exp/log polynomial kernels, the IRS test constant, the rounding constants, and the rANS frequency/reciprocal tables, and then runs the `check-rans-canon` gate, which proves that decoding is the exact inverse of encoding on accepted rANS containers across the full state range. `make check-consts` re-runs each generator into a scratch copy and byte-compares against the committed header, failing on any drift; it also re-runs the quad-precision verifiers that prove the exp and log kernels meet their precision targets, and the `check-rans-canon` gate. `gen_params.py` (derived NTT/mask/size constants) and `gen_bounds.py` (integer squared-norm thresholds) both write `params.h`. The bulk-preset counts of the vectorized Gaussian samplers are derived by `tools/gen_bulk_k.sh` (log in `tools/gen_bulk_k/bulk_k.log`).

## Security audit

The single entry point is the gate-of-gates:

```sh
./run_tests.sh
```

It runs, fail-fast, the full functional suite, the recorded-KAT lock, the reproducible-constants drift gate (`make -C ref check-consts` and the per-backend NTT checks), cross-backend byte-equality, the Python reference replay, the constant-time scan, and the three audit matrices below (including the ASan/LSan leak audit). A failing gate is fatal; only the dudect runs and the opt-in TIMECOP check stay outside it.

The audit harness has two defense families.

- Variable-latency / secret-division defense (the "KyberSlash" class): source-level constant-time is not sufficient, because a compiler can re-emit a hardware divide for a divide-by-constant at low optimization levels. The mandatory static machine-code scan descends to disassembly:

  ```sh
  ./ct_scan_matrix.sh        # -> tools/ct_scan.py
  ```

  It compiles every secret-handling object across the full matrix of backend x level x compiler (gcc and clang) x optimization level (`-O2`, `-O3` and `-Os`) x symmetric backend, disassembles each, and flags any forbidden mnemonic (division, gather/scatter, square root, float conversion) unless it is explicitly allowlisted as operating on public data or a public-length count. Every allowlist entry cites a section of `SECRET_PUBLIC_AUDIT.md`. It also flags any conditional jump inside code promised branch-free (`ct.h` and source lines marked `ct: no branch`). A second stage (`tools/ct_taint.py`) runs keygen, sign and verify under Valgrind Memcheck with the secrets marked undefined (ref and avx2 backends) and fails on any secret-dependent branch or memory address outside a reviewed allowlist of public decisions; `CT_TAINT=0` skips it. This is complemented by a statistical timing-leakage test (the dudect methodology, `./run_dudect_all.sh` and `./run_dudect_components.sh`) and an opt-in patched-Valgrind variable-latency check (`TIMECOP=1 ./run_tests.sh`, see `docs/design-notes/TIMECOP.md`). The methodology and per-kernel constructions are described in [docs/constant-time.md](docs/constant-time.md).

- Correctness/leakage bugs that pass functional tests: defended by the independent Python reference model (`tools/pyref/`), whose end-to-end `pk`/`sk`/`sig` byte-exactness against the C reference is part of `./run_tests.sh` (`python3 tools/pyref/run_pyref.py --sign`; skip it in a quick loop with `SKIP_PYREF=1`), the deterministic recorded KAT, byte-for-byte cross-backend equality, plus three matrices:

  ```sh
  ./integration_audit_matrix.sh   # cross-backend differential fuzz
  ./security_audit_matrix.sh      # fault injection + negative-parser corpus
  ./leak_audit.sh                 # ASan/LSan over keygen -> sign -> verify
  ```

  The differential fuzz drives many random cases through each backend and asserts identical transcripts. The security matrix asserts that every tampered key or faulted input is handled deterministically (no crash, no accept of a corrupted signature, no cross-message forge) and that every malformed signature (wrong length, bad challenge seed, entropy-decode failure, out-of-range hint) is a deterministic public reject. The leak audit runs the same keygen/sign/verify path under AddressSanitizer and LeakSanitizer on every backend, level and symmetric backend.

The governing policy is: no floating point, no secret-dependent branch, and no secret-dependent division anywhere on the secret path. The secret/public classification baseline (which bytes are secret, which are public, which are public-length, and which are deliberately declassified) is documented in `SECRET_PUBLIC_AUDIT.md`, and every constant-time-scanner exemption cites it. Changes to signing, verification, sampling, packing, parsing, generated constants or vector code answer the checklist in [docs/design-notes/PERF_PATCH_REVIEW.md](docs/design-notes/PERF_PATCH_REVIEW.md). Memory-footprint helpers (`tools/static_mem.sh`, `tools/peak_mem.sh`) report the deployable library's static and peak-runtime memory.

## Performance

Each backend has an end-to-end benchmark (median rdtsc cycles for keygen, sign and verify, plus sign throughput) and a per-component profile. Both run the SM3 backend and then the SHAKE backend:

```sh
make -C avx2 speed MODES="128 256 512"           # print to stdout
make -C avx2 speed_txt                           # write avx2/test/speed.txt
make -C avx2 profile_txt                         # write avx2/test/profiling.txt
# shrink a run for a quick read:
make -C avx2 speed SPEED_EXTRA="-DBENCH_SIGN_RUNS=2000 -DNGCC_ITERS=200"
```

Measure on a pinned core with Turbo Boost and hyper-threading disabled; keygen and sign have a wide latency distribution because of their rejection loops. The symmetric primitive is a dominant cost: the SM3 Hash-DRBG emits 32 bytes per compression, so the XOF-bound steps (matrix expansion, masking-vector sampling, challenge) cost more under the SM3 backend than under SHAKE.

## License and provenance

SHUTTLE is developed as a submission to the Next-generation Commercial Cryptographic Algorithms (NGCC) program of the Institute of Commercial Cryptography Standards (ICCS); the `sig_*` interface contract and its accompanying notice originate from that program. The SHAKE backend uses a vendored public-domain Keccak (FIPS 202) implementation. The repository upstream is `https://github.com/Ji-Peng/SHUTTLE`. Refer to the repository for the authoritative license terms.
