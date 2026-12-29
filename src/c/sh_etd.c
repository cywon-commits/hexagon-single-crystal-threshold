/* ETD1 steps of du/dt = L u + eps(x) u + g u^2 - u^3 on an N x N periodic grid, single precision (-DDBL: double; Ex, Phi are computed in double
   precision by the caller).  FFTW is taken from the pyfftw wheel at run time.  gcc -O3 -march=native -ffast-math -shared -fPIC -ldl */
#include <dlfcn.h>
#ifdef DBL
#define float double
#define F(n) "fftw_" n
#else
#define F(n) "fftwf_" n
#endif
#include <string.h>
typedef float cf[2]; typedef void *plan;
static plan (*r2c)(int, int, float *, cf *, unsigned); static plan (*c2r)(int, int, cf *, float *, unsigned); static void (*ex)(plan); static void *(*mal)(size_t);
int sh_init(const char *lib) {
    void *h = dlopen(lib, RTLD_NOW); if (!h) return 1;
    *(void **)&r2c = dlsym(h, F("plan_dft_r2c_2d")); *(void **)&c2r = dlsym(h, F("plan_dft_c2r_2d")); *(void **)&ex = dlsym(h, F("execute")); *(void **)&mal = dlsym(h, F("malloc"));
    return !(r2c && c2r && ex && mal);
}
void sh_run(int N, float *u_, const float *Ex, const float *Phi, const float *eps, float g, long steps) {
    static int M = 0; static float *u, *nl; static cf *uk, *nk; static plan pf, pb, p0; long n2 = (long)N * N, nc = (long)N * (N / 2 + 1);
    if (M != N) { u = mal(sizeof(float) * n2); nl = mal(sizeof(float) * n2); uk = mal(sizeof(cf) * nc); nk = mal(sizeof(cf) * nc); p0 = r2c(N, N, u, uk, 0); pf = r2c(N, N, nl, nk, 0); pb = c2r(N, N, nk, u, 0); M = N; }
    memcpy(u, u_, sizeof(float) * n2); ex(p0); float s = (float)1 / n2;
    for (long t = 0; t < steps; t++) {
        for (long i = 0; i < n2; i++) nl[i] = u[i] * (eps[i] + u[i] * (g - u[i]));
        ex(pf);
        for (long i = 0; i < nc; i++) { uk[i][0] = Ex[i] * uk[i][0] + Phi[i] * nk[i][0]; uk[i][1] = Ex[i] * uk[i][1] + Phi[i] * nk[i][1]; nk[i][0] = s * uk[i][0]; nk[i][1] = s * uk[i][1]; }
        ex(pb);
    }
    memcpy(u_, u, sizeof(float) * n2);
}
