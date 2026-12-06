/*
 * test_colink.c -- co-link verification across all 9 static SHUTTLE
 * libraries (ref / avx2 / avx512 x 128 / 256 / 512) in a single
 * executable.
 *
 * Linked with --whole-archive across all 9 archives so any un-namespaced
 * external symbol causes an immediate linker error.  Exercises keypair,
 * crypto_sign, crypto_sign_open, and cross-backend verification.
 */
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DECL_API(name)                                                   \
    int name##_keypair(uint8_t *pk, uint8_t *sk);                        \
    int name##_signature(uint8_t *sig, size_t *siglen, const uint8_t *m, \
                         size_t mlen, const uint8_t *sk);                \
    int name##_verify(const uint8_t *sig, size_t siglen,                 \
                      const uint8_t *m, size_t mlen, const uint8_t *pk); \
    int name##_sign(uint8_t *sm, size_t *smlen, const uint8_t *m,        \
                    size_t mlen, const uint8_t *sk);                     \
    int name##_open(uint8_t *m, size_t *mlen, const uint8_t *sm,         \
                    size_t smlen, const uint8_t *pk)

DECL_API(shuttle128_ref);
DECL_API(shuttle128_avx2);
DECL_API(shuttle128_avx512);
DECL_API(shuttle256_ref);
DECL_API(shuttle256_avx2);
DECL_API(shuttle256_avx512);
DECL_API(shuttle512_ref);
DECL_API(shuttle512_avx2);
DECL_API(shuttle512_avx512);

typedef int (*kp_fn)(uint8_t *, uint8_t *);
typedef int (*sign_fn)(uint8_t *, size_t *, const uint8_t *, size_t,
                       const uint8_t *);
typedef int (*open_fn)(uint8_t *, size_t *, const uint8_t *, size_t,
                       const uint8_t *);

struct backend_ops {
    const char *label;
    kp_fn keypair;
    sign_fn sign;
    open_fn open;
};

static int test_mode(const char *mname, size_t pk_bytes, size_t sk_bytes,
                     size_t sig_bytes, const struct backend_ops ops[3])
{
    static const uint8_t msg[37] = "SHUTTLE 9-library co-link smoke test";
    uint8_t *pk = (uint8_t *)malloc(pk_bytes);
    uint8_t *sk = (uint8_t *)malloc(sk_bytes);
    uint8_t *sm = (uint8_t *)malloc(sig_bytes + sizeof msg);
    uint8_t *opened = (uint8_t *)malloc(sizeof msg);
    int fails = 0;

    if (!pk || !sk || !sm || !opened) {
        fprintf(stderr, "OOM\n");
        return 1;
    }

    for (int i = 0; i < 3; ++i) {
        size_t smlen = 0;
        if (ops[i].keypair(pk, sk) != 0) {
            fprintf(stderr, "FAIL %s %s keypair\n", mname, ops[i].label);
            fails++;
            continue;
        }
        if (ops[i].sign(sm, &smlen, msg, sizeof msg, sk) != 0 ||
            smlen != sig_bytes + sizeof msg) {
            fprintf(stderr, "FAIL %s %s sign\n", mname, ops[i].label);
            fails++;
            continue;
        }
        for (int j = 0; j < 3; ++j) {
            size_t omlen = 0;
            memset(opened, 0, sizeof msg);
            if (ops[j].open(opened, &omlen, sm, smlen, pk) != 0 ||
                omlen != sizeof msg ||
                memcmp(opened, msg, sizeof msg) != 0) {
                fprintf(stderr, "FAIL %s %s->%s open\n", mname,
                        ops[i].label, ops[j].label);
                fails++;
            }
        }
    }

    free(pk);
    free(sk);
    free(sm);
    free(opened);
    return fails;
}

int main(void)
{
    const struct backend_ops m128[3] = {
        {"ref", shuttle128_ref_keypair, shuttle128_ref_sign,
         shuttle128_ref_open},
        {"avx2", shuttle128_avx2_keypair, shuttle128_avx2_sign,
         shuttle128_avx2_open},
        {"avx512", shuttle128_avx512_keypair, shuttle128_avx512_sign,
         shuttle128_avx512_open},
    };
    const struct backend_ops m256[3] = {
        {"ref", shuttle256_ref_keypair, shuttle256_ref_sign,
         shuttle256_ref_open},
        {"avx2", shuttle256_avx2_keypair, shuttle256_avx2_sign,
         shuttle256_avx2_open},
        {"avx512", shuttle256_avx512_keypair, shuttle256_avx512_sign,
         shuttle256_avx512_open},
    };
    const struct backend_ops m512[3] = {
        {"ref", shuttle512_ref_keypair, shuttle512_ref_sign,
         shuttle512_ref_open},
        {"avx2", shuttle512_avx2_keypair, shuttle512_avx2_sign,
         shuttle512_avx2_open},
        {"avx512", shuttle512_avx512_keypair, shuttle512_avx512_sign,
         shuttle512_avx512_open},
    };

    int fails = 0;
    fails += test_mode("SHUTTLE-128", 1168, 2192, 1169, m128);
    fails += test_mode("SHUTTLE-256", 1824, 3552, 2371, m256);
    fails += test_mode("SHUTTLE-512", 3648, 7104, 4784, m512);

    if (fails != 0) {
        printf("test_colink: FAIL (%d)\n", fails);
        return 1;
    }
    printf("test_colink (9 static libs, --whole-archive): PASS\n");
    return 0;
}
