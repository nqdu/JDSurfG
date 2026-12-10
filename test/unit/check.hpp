#ifndef JDSURFG_TEST_CHECK_H_
#define JDSURFG_TEST_CHECK_H_

// minimal self-checking test helpers: each failed CHECK prints a message,
// and test_result() returns a non-zero exit code if anything failed.
#include <cstdio>
#include <cmath>

static int g_nfail = 0, g_ncheck = 0;

#define CHECK(cond, ...)                                                     \
    do {                                                                     \
        g_ncheck++;                                                          \
        if (!(cond)) {                                                       \
            g_nfail++;                                                       \
            printf("FAIL %s:%d: %s -- ", __FILE__, __LINE__, #cond);         \
            printf(__VA_ARGS__);                                             \
            printf("\n");                                                    \
        }                                                                    \
    } while (0)

// relative difference, safe for b == 0
static inline double reldiff(double a, double b) {
    return std::fabs(a - b) / std::fmax(std::fabs(b), 1e-30);
}

static inline int test_result(const char *name) {
    printf("%s: %d checks, %d failed\n", name, g_ncheck, g_nfail);
    return g_nfail == 0 ? 0 : 1;
}

#endif
