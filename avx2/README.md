# 8-way AVX2 SM3 / KDF-SM3 (pseudoXOF)

This note covers the SM3 kernels of the AVX2 backend; the backend as a whole is described in `../README.md` and `../BUILD.md`.

`auxfunc_avx2.{c,h}` are vectorized companions of the scalar auxiliary functions in `../ref/auxfunc.c`. Each call evaluates **8 independent SM3 instances at once** by packing one 32-bit SM3 word per lane of a 256-bit register. SM3's state and message words are 32 bit and AVX2 holds eight 32-bit lanes per `__m256i`, so 8 is the natural width. The output is **byte-identical** to running the scalar reference 8 times, so the signature KAT does not depend on the lane width.

## API

```c
int pseudoXOF_avx2(unsigned long long output_len_bits,
                   const unsigned char *const msg[8],
                   unsigned long long msg_len_bits,
                   unsigned char *const output[8]);

int sm3hash_avx2(const unsigned char *const msg[8],
                 unsigned long long msg_len_bits,
                 unsigned char *const digest[8]);   /* 32-byte digests */
```

`output_len_bits` and `msg_len_bits` are **shared** across the 8 lanes; `msg[]` and `output[]` are **per-lane** pointers. This matches the interface contract: in `pseudoXOF_avx2` the two lengths are unified for all 8 lanes while the messages and outputs are 8 separate buffers. `pseudoXOF` follows GB/T 32918.4-2016 §5.4.3 (KDF-SM3): output block $i$ is $\mathrm{SM3}(\text{msg} \parallel ct)$ with the 32-bit counter $ct = i+1$ appended MSB-first.

## 8-way SM3 Hash_DRBG XOF

`drng_avx2.{c,h}` implements the 8-way companion to `../ref/sm3xof.c`:

```c
void sm3xof_avx2_init(sm3xof_ctx_avx2 *ctx,
                      const uint8_t *const seed[8],
                      size_t seed_len);
void sm3xof_avx2_squeeze(sm3xof_ctx_avx2 *ctx,
                         uint8_t *const out[8],
                         size_t out_len);
```

`seed_len` and `out_len` are **shared** across the 8 lanes; `seed[]` / `out[]` are **per-lane**. `sm3xof_ctx_avx2` holds 8 independent `(V, C, ctr)` states. Output and internal state are byte-identical to running the scalar `sm3xof_init` / `sm3xof_squeeze` once per lane.

## How it works

- **Load + transpose.** A 64-byte block of each of the 8 messages is loaded as two 256-bit vectors and turned into the 16 message words $W[0..15]$ by an 8×8 dword transpose (`unpacklo/hi` + `permute2x128`) followed by a per-dword byte swap, because SM3 reads words big-endian.
- **Rounds.** Message expansion and all 64 rounds are a direct lane-wise translation of the reference; rotations are synthesised as `slli | srli`.
- **Constant-prefix precompute.** Because `msg` is identical across the $ct$ iterations, the complete 512-bit blocks that consist purely of message bits are compressed **once** into a cached state; only the trailing block(s) carrying $ct$ + padding are rebuilt per counter value. For a short seed (single block) this is a no-op; for multi-block messages it removes the reference's redundant re-hashing of the message prefix.
- **Trailing block.** The counter insertion, `normalize`, the `0x80` padding bit and the 64-bit length field are reproduced with the **exact** byte arithmetic of `../ref/auxfunc.c` (including its length-encoding split), so the result is bit-for-bit equal even for non-byte-aligned message lengths.

## Build & test

```sh
make sm3-test                      # XOF (vs ../ref/auxfunc.c) + DRBG XOF (vs ../ref/sm3xof.c)
python3 gen_sm3_const.py --check   # re-derive SM3_T[]/SM3_IV[] and diff sm3_const.h
```

`make sm3-test` builds and runs two checkers. `test_avx2` compares `pseudoXOF_avx2` / `sm3hash_avx2` against the scalar reference across a sweep of message lengths (empty, sub-byte, byte-aligned, block-boundary, multi-block, and the two-final-block window where $\text{msg\_tail\_bits} > 415$) and output lengths, then prints cycle counts. `test_drng_avx2` drives 8 reference DRBG XOF contexts and the 8-way context through the same instantiate + sequences of generate calls and checks both output and internal state.

## Auditable constants

Every constant lives in `sm3_const.h` and is reproduced by `gen_sm3_const.py`:

- `SM3_IV[8]` — the GB/T 32905-2016 initial value.
- `SM3_T[64]` — per-round constants $T_j = \mathrm{ROTL32}(T_{\text{base}}, i \bmod 32)$, with $T_{\text{base}} = \mathtt{0x79CC4519}$ for rounds 0–15 and $\mathtt{0x7A879D8A}$ for 16–63. These are precomputed only so the vector round can broadcast `SM3_T[i]`; the reference computes the identical value on the fly. Run `python3 gen_sm3_const.py --check` to verify.
