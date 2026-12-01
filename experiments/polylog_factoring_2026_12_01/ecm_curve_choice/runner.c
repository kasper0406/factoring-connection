/* One public Montgomery curve with both GMP-ECM stages. LP64 Linux. */
#include <gmp.h>
#include <ecm.h>
#include <stdio.h>

int run_curve(const char *modulus, const char *a, const char *x,
              unsigned long bound, char *result) {
    mpz_t n, f;
    ecm_params params;
    mpz_inits(n, f, NULL);
    ecm_init(params);
    if (mpz_set_str(n, modulus, 10) || mpz_set_str(params->sigma, a, 10)
        || mpz_set_str(params->x, x, 10)) {
        ecm_clear(params);
        mpz_clears(n, f, NULL);
        return -1;
    }
    params->param = 0;
    params->sigma_is_A = 1;
    params->verbose = 0;
    gmp_randseed_ui(params->rng, 17);
    mpz_set_ui(params->B2, 10*bound);
    int status = ecm_factor(f, n, (double)bound, params);
    if (status > 0) mpz_get_str(result, 10, f);
    else snprintf(result, 2, "1");
    ecm_clear(params);
    mpz_clears(n, f, NULL);
    return status;
}
