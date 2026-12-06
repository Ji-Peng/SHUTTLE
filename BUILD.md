# SHUTTLE build notes

Build-system conventions, exact compile flags, and the NGCC submission mapping for the reference, AVX2 and AVX-512 implementations. Build and test commands, the KAT table and the reproducible-constants gates are in [README.md](README.md).

## Three backends, one source of truth

`ref/` is pure C99 scalar and is the single source of truth (the KAT oracle). `avx2/` and `avx512/` relative-symlink every shared scalar file from `ref/` (`tools/mklinks.sh` materializes the links and refuses to overwrite a real fork) and fork only the files that carry vector code: `config.h`, `polyvec.c`, `poly.c`, `poly_ntt.c`, `sampler.c`, `irs.c`, `rounding.c`, `packing.c`, `sign.c`, plus the SIMD XOF, SM3 and NTT kernels (`avx512/` additionally forks `fips202.c` and `rans.c`). `params.h`, `namespace.h` and `api.h` are backend-independent symlinks; `config.h` carries the `_ref` / `_avx2` / `_avx512` namespace tail so that all three levels times three backends co-link without symbol clash.

## MODE axes

`SHUTTLE_MODE` (128/256/512) is `-D`-injected per built binary (`out/<test>_<mode>`); there is no runtime mode dispatch. Orthogonally, the XOF `MODE` is a second build-time axis: `make MODE=SHA3 ...` injects `-DSHA3_MODE` (SHAKE backend); the default (`MODE=NGCC` or unset) is the SM3 Hash-DRBG backend. The two axes multiply into six KAT sets; each is byte-exact across ref/avx2/avx512.

## Exact compile flags per backend

- Reference (`ref/`): `gcc -std=c99 -Wpedantic -Wall -Wextra -O2`. Pure ISO C99, no asm/intrinsics/extensions, warning-clean (`make -C ref check-warn` adds `-Werror`).
- Optimized (`avx2/`): `gcc -O3 -march=x86-64 -mavx2 -mtune=native -flto -fomit-frame-pointer -std=c99 -Wpedantic -Wall -Wextra -mbmi2 -mpopcnt -mno-avx512f`. `-mno-avx512f` disables every AVX-512 subset while keeping AVX2/BMI2/POPCNT; `make -C avx2 check-no-avx512` proves the objects contain no EVEX instruction.
- Additional (`avx512/`): the Optimized flags minus `-mno-avx512f`, plus `-mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx512vbmi2 -mavx512vnni`. VBMI2 is required by the SM3 N-way code and the sampler compress stores; VNNI (present on every VBMI2 CPU) lets the IRS inner products use `vpdpwssd`.

The pedantic warnings on the two vectorized builds (intrinsics and inline assembly are not ISO C99) are tolerated because the NGCC flag set is fixed; only the reference build is held to the warning-clean bar. Where a single intrinsic translation unit emits a noisy warning, it is silenced locally with `#pragma GCC diagnostic push/ignored "-Wpedantic"` around the intrinsic include, never with a global `-Wno-pedantic`.

## NGCC submission folder mapping

`./pack_ngcc.sh` assembles the submission tree under `dist/` and `./gen_kat.sh` writes the KAT vectors (`--sha3` for the SHAKE set):

- `ref/` maps to `Implementations/Reference_Implementation/SHUTTLE-<set>/`
- `avx2/` maps to `Implementations/Optimized_Implementation/SHUTTLE-<set>/`
- `avx512/` maps to `Implementations/Additional_Implementation/SHUTTLE-<set>/`
- `Test_Vectors/KAT_SIG_SHUTTLE-<set>.txt`, one per set.

The AVX-512 build steps outside the fixed Optimized flag string (it adds the `-mavx512*` subsets), so it ships as the Additional category. Each implementation folder is self-contained: symlinks are dereferenced, the generated constant headers are copied in, and a folder-local Makefile builds the ICCS KAT driver with the backend's flags.

## Size constants

- `CRYPTO_SECRETKEYBYTES` is the realized `skEncode` layout (`SEEDBYTES + 2*CHALLENGESEEDBYTES + ELL*POLYS + EM*POLYE + EM*POLYPK`), compile-time asserted and reproduced by the KAT.
- `CRYPTO_BYTES` is `SIG_PACKED_BYTES` (1169/2371/4784); its rANS reserve `RANS_RESERVED_BYTES` is derived by `tools/rans_model.py` and `tools/SigSize.py` and re-emitted by the generator, never hand-edited.
