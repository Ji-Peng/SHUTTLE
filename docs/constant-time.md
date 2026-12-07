# SHUTTLE Constant-Time Implementation and Audit

This document records the low-level constant-time implementation rules, the per-kernel data-oblivious constructions, and the verification matrix of the SHUTTLE implementation (it follows Section 4.4 of the specification).

## 1. Backend Implementation Rules

Three implementation rules apply to all backends (`ref`, `avx2`, `avx512`):

1. **Barrier-protected masked selects:** Every secret-dependent selection (output signs, conditional negation, table-row selection) is written as masked arithmetic, and the mask passes through a value barrier, an empty inline-assembly statement that hides its value from the compiler, so that no optimization level can turn the select back into a branch or a secret-addressed load.
2. **Branch-free, division-free modular arithmetic:** Modular addition, subtraction and reduction in the NTT and in the reduction helpers are branch-free and division-free: a conditional subtraction uses a barrier-protected mask, and reductions use Barrett or Montgomery multiplication with precomputed constants.
3. **Full-length counter increments:** The big-number counter increments of the SM3 `Hash_DRBG` and of the IRS stream run a full carry chain over all bytes instead of stopping at the first byte that does not wrap.

Three classes of branch are public by design and are allowlisted after review:
- The signing and key-generation restart decisions, whose count is public.
- The placement of an accepted candidate in the samplers, where rejection sampling makes the accepted values independent of the rejection pattern.
- The parsing and encoding of public data (`ExpandA`, `SampleC`, the key and signature decoders, and the rANS encoder on the final response).

## 2. Data-Oblivious Kernels

### Discrete-Gaussian Sampling (`SampleY` / `SampleDGauss`)
- The wide coefficient is formed by the straight-line convolution `z = k*x + y` (a fixed multiply-add, no branch).
- Acceptance is a branchless unsigned compare `ct_lt(u, p_hat)` between the 63-bit Bernoulli draw `u = (u_h << 55) | w_T` (an 8-bit prefix concatenated with a 55-bit pool tail on ambiguity) and the Q63 threshold `p_hat` (`shuttle_exp63_thr`), implemented with borrow arithmetic in `ref`, MSB-to-LSB bias-`0x80` byte-plane compares in `avx2`, and native unsigned 64-bit mask compares (`vpcmpuqq`) in `avx512` rather than a compare-and-jump.
- The `z = 0` half-mass correction is folded with an independent candidate bit `f` as `keep = accept & (1 ^ (z0 & f))`, where `z0 = [[z == 0]]` is computed by a branchless zero test on the full magnitude `z`, and the output sign is applied separately by the barrier-protected masked select `ct_sel(sign, -z, z)`.
- Each mini-batch consumes a fixed amount of random material regardless of how many candidates are accepted.
- The pool-ambiguity tests are equality tests against public constants, and a pool word is selected by a masked OR over all words, so no secret index addresses memory; the pool counters and the flag `e` stay secret until the restart decision.
- Retry-count independence: The rejection-timing observable considered here is the accept count of the current mini-batch, which is a function solely of fresh sampler coins and public thresholds (not of the secret key or any secret-dependent memory access). In the independent-uniform-coins/XOF model, the magnitude and fold candidates are i.i.d., and their acceptance flags are independent of the output sign bit. Let `alpha > 0` be the per-candidate acceptance probability, `T` the first accepted attempt, `M` its magnitude, and `Q` the law of a single candidate magnitude conditioned on acceptance. For any set `A` and `r >= 1`:
  ```
  Pr[T = r, M in A] = (1 - alpha)^(r - 1) * alpha * Q(A).
  ```
  This factorization proves that the retry count is independent of the accepted magnitude. The independent output sign preserves this independence for the signed value, even though it is held fixed across retries. The candidate arithmetic is checked by the taint gate; the placement of an accepted candidate branches on the accept bit, which is allowlisted as public by design.

### Base Sampler (96-bit RCDT Scan)
- The cumulative-distribution table is never indexed by the sample. Instead the kernel performs a full-table linear scan over all public rows with no value-dependent early exit, so its timing depends only on the public table length.
- Each row is compared against the secret 96-bit draw `v = (v0, v1, v2)` by a single-compare borrow-fold chain:
  ```
  b0 = ct_lt(v0, Z0)
  b1 = ct_lt(v1, Z1 + b0)
  b2 = ct_lt(v2, Z2 + b1)
  ```
  with the borrow folded into the public threshold limb (never into `v`, which would underflow).
- **Limb invariant (`0xFFFFFFFF`):** A table invariant guaranteeing that no middle/high limb equals `0xFFFFFFFF` makes the single-compare form bit-exact to the textbook less-or-equal-with-borrow comparison; the invariant constrains only the public table and is asserted offline.
- The output index is accumulated by the unconditional add of a `{0, 1}` value.
- **SIMD comparison tricks:** The AVX2 fork maps the unsigned order onto the signed comparator `vpcmpgtd` by a monotone bit-63 flip and a flip-commute identity, and the AVX-512 fork uses the native `vpcmplt_epu32` mask; both read the identical limb layout and are byte-exact to the scalar oracle.
- This is the precise countermeasure to the *Flush, Gauss, and Reload* cache attack on the BLISS CDT sampler, whose binary search touched a cache line determined by the secret sample.

### Bernoulli Evaluation (`ApproxExp`)
- SHUTTLE is integer-only. `ApproxExp` (`shuttle_exp63_thr`) uses no branch, no division, and no floating point. It splits the exponent by a fixed-point reciprocal multiply into a power of two `2^-n`, a table index `j` and a residual; fetches `T[j] = round(2^63 * 2^(-j/16))` from the 16-entry table by a masked full scan (or in-register `vpermd`/`vpermq` permutes on the SIMD backends); evaluates a degree-6 polynomial in the residual with 32x32->64 partial products; and applies `2^-n` by a shift to emit the Q63 threshold. The certified worst-case relative error over all 9472 reachable inputs is `2^-56.57`.
- Because the table fetch reads every entry and there is no compare-jump, the acceptance threshold is computed by the identical instruction stream and memory trace for every `(x, y)`.

### IRS Transition Test (`ApproxLog` / `SamplerU` / `RejectSample`)
- The IRS is rejection-free: `RejectSample` applies exactly `tau` R-transitions per call and never aborts, so there is no secret-dependent loop count and `SamplerU` consumes a fixed `18 * tau` pseudorandom bytes drawn in a single bulk squeeze.
- `ApproxLog` is a full-table segmented `log2` evaluation: its row fetch ORs every one of the `4 x 14` table entries under a barrier-protected arithmetic equality mask:
  ```c
  z = a ^ b;
  nz = (z | (~z + 1)) >> 63;
  mask = nz - 1;
  ```
  so the load address is data-independent, followed by a branch-free Q62 Horner with rounded high-half multiplies.
- `SamplerU` extracts an 80-bit leading-zero exponent by a branchless arithmetic binary search over MSB-first limbs (`ct_clz80_msb_first` in `ref` and `avx512`) or an in-register `vpshufb` nibble LUT (`irs_clz80_x2` in `avx2`), mapping an all-zero 80-bit coin deterministically to `e = 80`; no hardware `lzcnt`/`bsr` or integer-to-float conversion is emitted.
- Inside `RejectSample`, sign normalization is a two's-complement mask flip `(t - 1) >> 63`; the 15-pair interval test evaluates all 30 boundaries unconditionally (by OR-accumulation of pair indicators in `ref` and by XOR-parity across the 30 descending thresholds in `avx2`/`avx512`); and the polynomial update `z_i -= f * v_i` with `f in {-1, +1}` is unconditional.
- The one permitted data-dependent branch is the ascending-`j` test `c_j == 1` on the challenge support, which the verifier recomputes from `seed_c` and is therefore public.
- No division or modulo appears; the rate constant is applied by a fixed-point reciprocal multiply.

### Response and NTT Arithmetic
- The secret residues of `s`, `y`, `z`, and the commitment pass through a straight-line `uint16` Montgomery NTT with data-oblivious butterflies.
- The freeze operation is a division-free Barrett reduction with a compile-time reciprocal followed by a single masked conditional subtraction `r - (ge & q)`, where `ge = 0 - [r >= q]` is a barrier-protected sign mask; this is bit-identical to `a mod q` and uses no runtime divide and no branch.
- The same holds for the modular additions and subtractions of the scalar NTT and of the reduction helpers, and for the scalar NTT multiplication, which uses a Barrett reduction checked exhaustively against `mod q` over all `2^32` inputs.
- SIMD kernels use only fixed permutations, so backend-native slot order is an internal representation, never a declassification.

### rANS Encoder and Signature Packing
- The rANS codec and `pack_sig` operate only on public, post-signing data: by the time the symbol stream is serialized, the secret mask `y` has been consumed and the emitted `z` is about to become the signature. Consequently the data-dependent renormalization `while` loops and cursor bounds are not a leak.
- The sole timing adjacency to secret behavior is the out-of-support or reserve-overflow restart counter, which equals the already-public Fiat-Shamir-with-aborts attempt count and reveals nothing about the key.
- One hard rule is nonetheless enforced because rANS renormalization is a division acting on the symbol stream (the KyberSlash class): it must be a precomputed-reciprocal multiply, and the object-code scanner forbids *every* division mnemonic in the rANS translation unit with no allowlist exception.
- Hint decoding range-checks each value into `[0, H_h)` and rejects out-of-range hints (never reduces `mod H_h`, which would forge a hint), accumulating the per-coefficient reject bits and branching once at the end.

## 3. Multi-Tool Audit Matrix

Build matrix: `{ref, avx2, avx512} x {128, 256, 512} x {gcc, clang} x {-O2, -O3, -Os} x {ngcc, sha3}`.

| Method | Tool / Harness | Leakage Class | Coverage | Result |
| --- | --- | --- | --- | --- |
| Taint gate *(authoritative)* | Valgrind Memcheck run of KeyGen, Sign and Verify with the key-generation seed, the secret-key part and `rnd` marked secret; no suppression file; deduplicated by `(kind, full stack IPs)` | Secret-dependent conditional branch or memory address | `ref`, `avx2`; all modes; `{gcc,clang} x {-O2,-O3,-Os} x {ngcc,sha3}` across default (`-fwrapv`) and `--submission-flags` (`-flto -fomit-frame-pointer`) (`144` cells) | All cells pass; the only reports are the reviewed public-by-design branches. AVX-512 is not run under Valgrind (no EVEX decoder) and is covered by the static, statistical, and equivalence gates below. |
| Object-code scan *(authoritative)* | KyberSlash-style disassembly of compiled secret-handling objects (`--strict-build`, default + `-flto`) | Variable-latency divide, secret gather/scatter, `sqrt`, int<->float convert/compare; conditional jumps in barrier-protected select code | Full matrix, all three backends (`216` cells) | Zero flagged instructions in every secret object and LTO binary; rANS unit division-free with *no* allowlist; only public-length divisions and function-scoped public-lane SHAKE gathers allowlisted. |
| Statistical timing | `dudect` Welch t-test, per-kernel + full-sign (pre-generated key pool, fresh `rnd` in both classes) | First-order timing dependence on secret input | backend x mode; `N = 512` / `2e5` | Per-kernel and pre-generated full-sign cells PASS once inputs are pre-generated outside the timed window and both classes draw fresh `rnd`. |
| Cross-backend KAT + diff. fuzz | Known-answer vectors + randomized fuzzing | SIMD-vs-scalar divergence on the CT paths | backend x mode x `{ngcc,sha3}` | `ref == avx2 == avx512` byte-identical; SIMD kernels run the same straight-line logic as the scalar oracle. |
| Boundary + fault + parser | Boundary doc, fault harness, malformed-sig corpus | Misclassified declassification, parser nondeterminism | backend x mode | Every exception cites a boundary entry; every malformed signature is a deterministic reject; no fault forges. |
| Memory safety | ASan/LSan over `keygen -> sign -> verify` | Heap errors / leaks in the Gaussian path | backend x mode x `{ngcc,sha3}` | All cells PASS, no leak. |

### Valgrind Taint Gate Details
- Executes `KeyGen`, `Sign`, and `Verify` under Valgrind Memcheck with every secret input marked as undefined data (`VALGRIND_MAKE_MEM_UNDEFINED`), with no suppression file.
- Memcheck reports each conditional branch and each memory address that depends on a secret.
- Reports are deduplicated by `(kind, full call-stack IPs)` rather than innermost source line alone so caller-scoped public subtrees (`ExpandA`, `SampleC`, `pack_sig`) and `line=0` / inlined frames never mask distinct instruction sites; every unique report fails the gate unless it matches the reviewed allowlist of public-by-design branches.
- Covers `ref` and `avx2` across 72 default (`-fwrapv`) build cells and 72 `--submission-flags` (`-flto -fomit-frame-pointer`) build cells (`2 backends x 3 modes x 2 compilers x 3 opt levels x 2 hash modes`).
- `avx512` cannot execute under Valgrind because Valgrind lacks an EVEX/AVX-512 instruction decoder, and `avx512` implements dedicated AVX-512 kernels (16-lane unsigned-mask RCDT prescan/resolve, 16-lane Q63 Bernoulli/zero-fold/`vpcompressd` compaction, `_kxor_mask8` IRS boundary parity, 32-way bit-unpack, and 9-way hybrid SHAKE signing) that do not share the `avx2` kernel structure. Instead, `avx512` is covered by three complementary gates: (1) `tools/ct_scan.py --strict-build` across all default and `-flto` build cells (`gcc`/`clang` x `-O2`/`-O3`/`-Os` x `ngcc`/`sha3`), checking forbidden variable-latency/FP/gather mnemonics (with `vpgather*` scoped strictly to named `fips202x8.c` lane-load helpers) plus `ct.h` and `/* ct: no branch */` jump checks; (2) native `dudect` Welch `t`-tests (`dudect_components` and `dudect_sign`); and (3) cross-backend byte-exact KATs and differential fuzzing against the Valgrind-tainted `ref` and `avx2` backends.

### Object-Code Disassembly Scan
- Source-level constant-time code is insufficient because `gcc -Os` re-emits a genuine hardware `idiv` for a divide-by-constant that `-O3` would lower to a reciprocal multiply.
- The object-code forbidden-mnemonic scanner compiles every secret-handling translation unit (the samplers, the IRS, the rANS and packing code, the NTT and reduction layer, and the active XOF backend) across the entire matrix, disassembles them, and flags any instruction in:
  - variable-latency divide (`div`, `idiv`),
  - secret gather/scatter,
  - `sqrt`,
  - integer<->float convert/compare (`cvtsi2sd`, `comisd`, etc. — included because SHUTTLE is integer-only, so any float instruction betrays a hidden floating-point path).
- Only two classes of exception are allowlisted, each citing the boundary document:
  1. Divisions on *public-length* block counts inside named DRBG/XOF/Gaussian-length functions.
  2. Public-lane pointer gathers scoped strictly to named 4- and 8-way SHAKE lane-load helpers (`fips202x4.c` / `fips202x8.c`: `load4_u64`, `load8_u64`, `extract_hi4_bytes`).
- The rANS translation unit (the single most dangerous division site) carries **no exception at all**.
- Additionally, the scan fails on any conditional jump compiled from a barrier-protected select or from a source line marked as branch-free, on all three backends.
- Result: zero flagged instructions in every secret object across the entire matrix. Because the branch check covers only marked code, discovery of new secret branches relies on the dynamic taint gate.

### `dudect` Harness
- The `dudect` harness applies Welch's `t`-test online over fixed-versus-random secret inputs, with a cropped-percentile family to suppress tail outliers.
- All inputs are pre-generated outside the timed loop. Class-correlated work before the timing window otherwise produces spurious `|t|` values on the SIMD kernels: a buffer write triggers store-to-load-forwarding and 4K-aliasing penalties on wide loads, and constant-folded fixed-class literals race a modulo operation on the random class. With pre-generated inputs every per-kernel cell passes (worst `|t| ~= 2.5`).
- `dudect` is treated as a smoke test on a shared host; the taint gate and the object-code scan, not the `t`-statistic, are the authoritative gates.

### Cross-Backend Equivalence, Faults, Negative Parser, and Memory Safety
- Cross-backend KATs and differential fuzzing establish that `ref`, `avx2`, and `avx512` are byte-identical on every input and parameter set, validating functional correctness and pinning that the vectorized constant-time kernels execute the same oblivious logic as the scalar reference.
- The boundary, fault, and negative-parser matrix verifies that every declassification is documented, every malformed signature (wrong length, bad challenge seed, rANS decode failure, out-of-range hint) is a deterministic public reject, and injected faults never produce a forged acceptance.
- ASan/LSan certifies memory safety (zero heap errors or leaks) across `keygen -> sign -> verify`, including the bulk-preset Gaussian allocation path.
