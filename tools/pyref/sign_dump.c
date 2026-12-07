/*
 * sign_dump.c -- end-to-end C oracle dumper for the SHUTTLE Python
 * cross-check.  Calls the reference KeyGen / Sign / Verify on a FIXED
 * (xi, msg, rnd) and prints pk / sk / sig as hex, plus the verify result.
 * The Python side (xcheck_sign.py) reproduces these BYTE-FOR-BYTE.
 *
 * Build (per mode, DISABLE_NAMESPACE, default rANS sig path):
 *   gcc -O2 -std=c99 -DSHUTTLE_MODE=<m> -DDISABLE_NAMESPACE=1
 * [-DSHA3_MODE] -I../../ref -I../../tools -I../../ref/ntt/<qset>
 *       sign_dump.c <scheme .c files> -o sign_dump_<m>
 * (add -DSIG_RAW to exercise the fixed-length raw path.)
 */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "api.h"
#include "params.h"
#include "rans.h" /* SIG_RAW_PACKED_BYTES / SIG_PACKED_BYTES */

int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES]);

#if defined(SIG_RAW)
#    define SIG_BYTES SIG_RAW_PACKED_BYTES
#else
#    define SIG_BYTES SIG_PACKED_BYTES
#endif

static void puthex(const char *tag, const uint8_t *b, size_t n)
{
    printf("%s ", tag);
    for (size_t i = 0; i < n; ++i)
        printf("%02x", b[i]);
    printf("\n");
}

int main(void)
{
    uint8_t pk[CRYPTO_PUBLICKEYBYTES];
    uint8_t sk[CRYPTO_SECRETKEYBYTES];
    uint8_t sig[SIG_BYTES];
    uint8_t sig_ctx[SIG_BYTES];
    size_t siglen = 0;
    size_t siglen_ctx = 0;

    /* fixed deterministic inputs (must match the Python driver). */
    uint8_t xi[SECRETSEEDBYTES];
    uint8_t rnd[RNDBYTES];
    uint8_t msg[33];
    uint8_t ctx[19];
    int i;

    for (i = 0; i < (int)SECRETSEEDBYTES; ++i)
        xi[i] = (uint8_t)(0x10 + i);
    for (i = 0; i < (int)RNDBYTES; ++i)
        rnd[i] = (uint8_t)(0xA0 + i);
    for (i = 0; i < 33; ++i)
        msg[i] = (uint8_t)(0x30 + i);
    for (i = 0; i < 19; ++i)
        ctx[i] = (uint8_t)(0x70 + i);

    printf("MODE %d\n", (int)SHUTTLE_MODE);

    if (crypto_sign_keypair_xi(pk, sk, xi) != 0) {
        printf("ERR keygen\n");
        return 1;
    }
    puthex("PK", pk, CRYPTO_PUBLICKEYBYTES);
    puthex("SK", sk, CRYPTO_SECRETKEYBYTES);

    if (crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg, sk,
                                  rnd) != 0) {
        printf("ERR sign\n");
        return 1;
    }
    printf("SIGLEN %zu\n", siglen);
    puthex("SIG", sig, siglen);

    if (crypto_sign_signature_ctx_rnd(sig_ctx, &siglen_ctx, msg,
                                      sizeof msg, ctx, sizeof ctx, sk,
                                      rnd) != 0) {
        printf("ERR sign_ctx\n");
        return 1;
    }
    puthex("SIG_CTX", sig_ctx, siglen_ctx);

    {
        int rc = crypto_sign_verify(sig, siglen, msg, sizeof msg, pk);
        int rc_ctx = crypto_sign_verify_ctx(
            sig_ctx, siglen_ctx, msg, sizeof msg, ctx, sizeof ctx, pk);
        int rc_x1 =
            crypto_sign_verify(sig_ctx, siglen_ctx, msg, sizeof msg, pk);
        int rc_x2 = crypto_sign_verify_ctx(sig, siglen, msg, sizeof msg,
                                           ctx, sizeof ctx, pk);
        printf("VERIFY %d\n", rc);
        printf("VERIFY_CTX %d\n", rc_ctx);
        printf("CROSS_REJECT %d\n", (rc_x1 != 0 && rc_x2 != 0) ? 1 : 0);
    }
    return 0;
}
