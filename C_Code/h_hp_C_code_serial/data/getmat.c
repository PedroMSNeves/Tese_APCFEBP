#include <stdio.h>
#include <math.h>

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "getmat.h"

double smooth_step(double x, double edge0, double edge1) {
    double t = (x - edge0) / (edge1 - edge0);
    t = (t < 0.0) ? 0.0 : ((t > 1.0) ? 1.0 : t);
    return t * t * (3 - 2 * t);  // cubic smoothstep
}
static inline double sech2(double x) {
    double c = cosh(x);
    return 1.0 / (c * c);
}

void getmat0(double X, double *Za_coef, double *Zda_coef, double *Zb_coef, double *Zc_coef)
{
    *Za_coef = 1.0;
    *Zda_coef = ZERO;
    *Zb_coef = 2.0;
    *Zc_coef = 3.0;
}

// L2/L2s or L12
void big4c(double X, double *Za_coef, double *Zda_coef, double *Zb_coef, double *Zc_coef)
{
    // BIG 4 corrected (zda_coef was not really derivative) (very bad for testing)
    // Chaotic behavior in Za_coef: high-frequency + non-smooth transition + sharp peak
    *Za_coef = 2.0
             + 0.5 * sin(30000.0 * X + sin(10000.0 * X))
             + exp(-20000.0 * pow(X - 0.55, 2))
             + 0.25 * tanh(100.0 * (X - 0.7));  // near-step behavior    // Derivative
    *Zda_coef = 25.0 / pow(cosh(100.0 * (X - 0.7)), 2) 
    + 0.5 * cos(30000.0 * X + sin(10000.0 * X))* (30000.0 + 10000.0 * cos(10000.0 * X))
    - 40000.0 * (X - 0.55) * exp(-20000.0 * pow(X - 0.55, 2));    // Zb_coef: sharp exponential edges + sudden step + highly localized bump
    *Zb_coef = 1.0
             + 4.0 * smooth_step(X, 0.3, 0.305)  // narrower transition
             + 8.0 * exp(-70.0 * X)
             + 0.8 * exp(-80.0 * (1.0 - X))
             + 1.0 / (1.0 + 1e4 * pow(X - 0.77, 4));  // nearly discontinuous spike    // Zc_coef: product of high-freq terms, with envelope
    *Zc_coef = 5.0
             + 7.0 * fabs(sin(5000.0 * X) * sin(400.0 * X))
             + 0.5 * sin(30.0 * X) * exp(-100.0 * pow(X - 0.5, 2));
    return;
}

// L2b
void getmat_hard(double X, double *Za,double *Zda,double *Zb,double *Zc){
    double x=X;
    double Aphi = 6000.0*x + sin(2000.0*x);
    double a  = 1.4 + 0.35*sin(Aphi)
              + exp(-15000.0*(x-0.55)*(x-0.55))
              + 0.25*tanh(150.0*(x-0.28)) - 0.20*tanh(180.0*(x-0.82));
    double dA = 6000.0 + 2000.0*cos(2000.0*x);
    double da = 0.35*cos(Aphi)*dA
              - 30000.0*(x-0.55)*exp(-15000.0*(x-0.55)*(x-0.55))
              + 0.25*150.0/pow(cosh(150.0*(x-0.28)),2)
              - 0.20*180.0/pow(cosh(180.0*(x-0.82)),2);

    double b  = 2.0 + 4.0*exp(-70.0*x) + 0.8*exp(-80.0*(1.0-x))
                      + 1.0/(1.0 + 1e5*pow(x-0.77,4.0));
    double c  = 4.0 + 1.2*fabs(sin(1500.0*x)*sin(200.0*x))
                    + 0.4*sin(40.0*x)*exp(-120.0*(x-0.5)*(x-0.5));

    *Za=a; *Zda=da; *Zb=b; *Zc=c;
}

/* getmat: Smooth, high-frequency. Elliptic & coercive. */
void getmat_p1(double X, double *Zc, double *Zdc, double *Zd, double *Zg)
{
    /* c(x) baseline + modulated HF + Gaussian + step (tanh) */
    double phiC      = 14000.0*X
                     + 0.75 * sin(7000.0*X)
                     + 0.08 * sin(400.0*X*X);
    double phiC_p    = 14000.0
                     + 0.75*7000.0 * cos(7000.0*X)
                     + 0.08 * (800.0*X) * cos(400.0*X*X);

    double c_base    = 2.0;
    double c_sin     = 0.35 * sin(phiC);
    double c_gauss   = exp(-15000.0 * (X - 0.35) * (X - 0.35));
    double c_tanh    = 0.20 * tanh(150.0 * (X - 0.82));

    *Zc  = c_base + c_sin + c_gauss + c_tanh;

    /* c'(x) */
    double dc_sin   = 0.35 * cos(phiC) * phiC_p;
    double dc_gauss = -30000.0 * (X - 0.35) * c_gauss;
    double dc_tanh  = 0.20 * 150.0 * sech2(150.0 * (X - 0.82));
    *Zdc = dc_sin + dc_gauss + dc_tanh;

    /* d(x): envelopes + moderate oscillation (all smooth) */
    double d_expL   = 0.5 * exp(-50.0 * X);
    double d_expR   = 0.5 * exp(-70.0 * (1.0 - X));
    double d_l1     = 0.6 * exp(-300.0 * (X - 0.20) * (X - 0.20))
                    * sin(2200.0*X + 0.5*sin(600.0*X));
    double d_l2     = 0.6 * exp(-300.0 * (X - 0.80) * (X - 0.80))
                    * cos(2200.0*X + 0.5*sin(600.0*X));
    *Zd = 2.0 + d_expL + d_expR + d_l1 + d_l2;

    /* g(x): coercive, smooth HF via sin^2 + localized ripple */
    double g0       = 4.0;
    double g_hf     = 1.2 * (sin(2600.0*X) * sin(2600.0*X));      /* >= 0 */
    double g_bump   = 0.3 * exp(-120.0 * (X - 0.50) * (X - 0.50)) * cos(120.0 * X);
    *Zg = g0 + g_hf + g_bump;
}

void getmat_l14(double X,
                             double *Za, double *Zda,
                             double *Zb, double *Zc)
{
    /* ---------- a(x): baseline + 2 HF modulations + Gaussian + double step ---------- */
    double a0 = 2.2;

    /* ΦA = Ω1 x + η sin(Ω2 x) + γ x^2 */
    double Om1=20000.0, eta=0.65, Om2=7000.0, gam=1800.0;
    double PhiA   = Om1*X + eta*sin(Om2*X) + gam*X*X;
    double PhiA_p = Om1   + eta*Om2*cos(Om2*X) + 2.0*gam*X;

    /* ΨA = Λ1 x + κ x^2 + ρ sin(σ x^2)  (note: sin(x^2) modulation) */
    double Lam1=11000.0, kap=2600.0, rho=0.40, sig=3000.0;
    double PsiA   = Lam1*X + kap*X*X + rho*sin(sig*X*X);
    double PsiA_p = Lam1   + 2.0*kap*X + rho*(2.0*sig*X)*cos(sig*X*X);

    /* pieces */
    double a_sin   = 0.32 * sin(PhiA);
    double a_cos   = 0.24 * cos(PsiA);
    double a_gauss = 0.22 * exp(-22000.0 * (X - 0.50)*(X - 0.50));
    /* smooth “plateau”: 0.18*(tanh(…)-tanh(…)) */
    double kstep=180.0;
    double a_step = 0.18 * (tanh(kstep*(X-0.33)) - tanh(kstep*(X-0.67)));

    *Za = a0 + a_sin + a_cos + a_gauss + a_step;    /* >= 2.2 - 0.32 - 0.24 - 0.18 ≈ 1.46 > 0 */

    /* a'(x) */
    double da_sin   = 0.32 * cos(PhiA) * PhiA_p;
    double da_cos   = -0.24 * sin(PsiA) * PsiA_p;
    double da_gauss = 0.22 * (-2.0*22000.0*(X - 0.50))
                    * exp(-22000.0 * (X - 0.50)*(X - 0.50));
    double da_step  = 0.18 * kstep * (sech2(kstep*(X-0.33)) - sech2(kstep*(X-0.67)));

    *Zda = da_sin + da_cos + da_gauss + da_step;

    /* ---------- b(x): smooth localized convection, both sides ---------- */
    double bL_env = exp(-80.0 * (X - 0.18)*(X - 0.18));
    double bR_env = exp(-80.0 * (X - 0.82)*(X - 0.82));
    double bHF1   = sin(2400.0*X + 0.7*sin(700.0*X));
    double bHF2   = cos(2400.0*X + 0.6*sin(700.0*X));
    double b_edge = 0.7*exp(-40.0*X) + 0.7*exp(-55.0*(1.0 - X));
    *Zb = 2.0 + b_edge + 0.9*bL_env*bHF1 + 0.9*bR_env*bHF2;  /* smooth, bounded */

    /* ---------- c(x): coercive + HF background + narrow ripple ---------- */
    double c0 = 3.8;
    double cHF = 1.4 * (sin(3200.0*X)*sin(3200.0*X));         /* >= 0 */
    double cB  = 0.35 * exp(-160.0*(X-0.5)*(X-0.5)) * cos(150.0*X + 90.0*X*X);
    *Zc = c0 + cHF + cB;                                      /* >= ~3.45 */
}

/* Window W(x) = 0.5*(tanh(k(x-a)) - tanh(k(x-b))), with W', W'' */
static inline void window_pack_getmat(double x, double k, double a, double b,
                               double *W, double *W1, double *W2){
    double u = k * (x - a);
    double v = k * (x - b);
    double th_u = tanh(u), th_v = tanh(v);
    double s2u = sech2(u),  s2v = sech2(v);

    *W  = 0.5 * (th_u - th_v);
    *W1 = 0.5 * k * (s2u - s2v);
    *W2 = 0.5 * k*k * (-2.0*th_u*s2u + 2.0*th_v*s2v);
}

/* ===== COEFFICIENTS: getmat_l15 (smooth, very hard) =====
   a(x)>0, c(x)>=c0, all smooth; provide analytic a'(x).
*/
void getmat_l15(double X, double *Za, double *Zda, double *Zb, double *Zc)
{
    /* a(x) = a0 + sin(PhiA) + cos(PsiA) + 2 gaussians + triple step (all small amps) */
    double a0 = 2.6;

    /* PhiA = Ω1 X + η sin(Ω2 X) + γ X^2 + ρ sin(σ X^2) */
    double Om1=26000.0, eta=0.60, Om2=9000.0, gam=2200.0, rho=0.25, sig=3200.0;
    double PhiA   = Om1*X + eta*sin(Om2*X) + gam*X*X + rho*sin(sig*X*X);
    double PhiA_p = Om1   + eta*Om2*cos(Om2*X) + 2.0*gam*X + rho*(2.0*sig*X)*cos(sig*X*X);

    /* PsiA = Λ1 X + κ X^2 + μ sin(ν X) + τ sin(ξ X^2) */
    double Lam1=21000.0, kap=2400.0, mu=0.55, nu=7500.0, tau=0.22, xi=2800.0;
    double PsiA   = Lam1*X + kap*X*X + mu*sin(nu*X) + tau*sin(xi*X*X);
    double PsiA_p = Lam1   + 2.0*kap*X + mu*nu*cos(nu*X) + tau*(2.0*xi*X)*cos(xi*X*X);

    double a_sin   = 0.34 * sin(PhiA);
    double a_cos   = 0.28 * cos(PsiA);
    double a_g1    = 0.20 * exp(-26000.0*(X-0.30)*(X-0.30));
    double a_g2    = 0.20 * exp(-26000.0*(X-0.70)*(X-0.70));
    double kS=220.0;
    double a_step  = 0.16*(tanh(kS*(X-0.25)) - tanh(kS*(X-0.50)))
                   + 0.14*(tanh(kS*(X-0.68)) - tanh(kS*(X-0.85)));

    *Za = a0 + a_sin + a_cos + a_g1 + a_g2 + a_step;
    /* lower bound: 2.6 - (0.34+0.28+0.16+0.14) ≈ 1.68  > 0 */

    /* a'(x) */
    double da_sin  = 0.34 * cos(PhiA) * PhiA_p;
    double da_cos  = -0.28 * sin(PsiA) * PsiA_p;
    double da_g1   = 0.20 * (-2.0*26000.0*(X-0.30)) * exp(-26000.0*(X-0.30)*(X-0.30));
    double da_g2   = 0.20 * (-2.0*26000.0*(X-0.70)) * exp(-26000.0*(X-0.70)*(X-0.70));
    double da_step = 0.16*kS*(sech2(kS*(X-0.25)) - sech2(kS*(X-0.50)))
                   + 0.14*kS*(sech2(kS*(X-0.68)) - sech2(kS*(X-0.85)));
    *Zda = da_sin + da_cos + da_g1 + da_g2 + da_step;

    /* b(x): smooth, bounded, windowed HF convection in 3 regions + edge layers */
    double b_edge = 0.8*exp(-50.0*X) + 0.8*exp(-60.0*(1.0 - X));
    double wL=2600.0, wM=3000.0, wR=2800.0;
    double WL,WL1,WL2, WM,WM1,WM2, WR,WR1,WR2;
    window_pack_getmat(X, 180.0, 0.08, 0.22, &WL,&WL1,&WL2);
    window_pack_getmat(X, 200.0, 0.40, 0.60, &WM,&WM1,&WM2);
    window_pack_getmat(X, 180.0, 0.78, 0.92, &WR,&WR1,&WR2);
    double bL = 0.9 * WL * sin(2400.0*X + 0.7*sin(700.0*X));
    double bM = 0.9 * WM * cos(2600.0*X + 0.6*sin(900.0*X));
    double bR = 0.9 * WR * sin(2200.0*X + 0.5*sin(800.0*X));
    *Zb = 2.2 + b_edge + bL + bM + bR; /* ≥ about 1.2, but sign OK; only a>0 & c≥0 matter for coercivity */

    /* c(x): coercive background + HF sin^2 + narrow ripple (all smooth) */
    double c0  = 4.2;
    double cHF = 1.6 * (sin(3600.0*X)*sin(3600.0*X)); /* ≥ 0 */
    double cRp = 0.35 * exp(-200.0*(X-0.52)*(X-0.52)) * cos(180.0*X + 120.0*X*X);
    *Zc = c0 + cHF + cRp; /* ≥ ~3.85 */
}

void getmat_p3(double X,
                double *Za,  double *Zda,
                double *Zb,  double *Zc)
{
    /* === a(x): baseline + 2 smooth HF modulations + 2 Gaussians + smooth plateau ===
       Design: keep a(x) > 0 with strong, smooth variability across [0,1].
    */
    const double a0 = 2.6;

    /* ΦA = Ω1 X + η sin(Ω2 X) + γ X^2 + ρ sin(σ X^2) */
    double Om1=19000.0, eta=0.65, Om2=8000.0, gam=1500.0, rho=0.22, sig=2800.0;
    double PhiA   = Om1*X + eta*sin(Om2*X) + gam*X*X + rho*sin(sig*X*X);
    double PhiA_p = Om1   + eta*Om2*cos(Om2*X) + 2.0*gam*X + rho*(2.0*sig*X)*cos(sig*X*X);

    /* ΨA = Λ1 X + κ X^2 + μ sin(ν X) + τ sin(ξ X^2) */
    double Lam1=14000.0, kap=2100.0, mu=0.55, nu=7000.0, tau=0.18, xi=2600.0;
    double PsiA   = Lam1*X + kap*X*X + mu*sin(nu*X) + tau*sin(xi*X*X);
    double PsiA_p = Lam1   + 2.0*kap*X + mu*nu*cos(nu*X) + tau*(2.0*xi*X)*cos(xi*X*X);

    /* small positive bumps keep a(x) away from its min, plateau spreads activity */
    double a_g1  = 0.14 * exp(-26000.0*(X-0.45)*(X-0.45));
    double a_g2  = 0.14 * exp(-26000.0*(X-0.55)*(X-0.55));
    double kS    = 220.0;
    double a_step= 0.18*(tanh(kS*(X-0.20)) - tanh(kS*(X-0.80)));

    double a_sin = 0.28 * sin(PhiA);
    double a_cos = 0.24 * cos(PsiA);

    *Za = a0 + a_sin + a_cos + a_g1 + a_g2 + a_step;
    /* Worst-case lower bound ≳ 2.6 - (0.28+0.24+0.36) ≈ 1.72  > 0  ==> uniformly elliptic */

    /* a'(x) (analytic) */
    double da_sin  = 0.28 * cos(PhiA) * PhiA_p;
    double da_cos  = -0.24 * sin(PsiA) * PsiA_p;
    double da_g1   = 0.14 * (-2.0*26000.0*(X-0.45)) * exp(-26000.0*(X-0.45)*(X-0.45));
    double da_g2   = 0.14 * (-2.0*26000.0*(X-0.55)) * exp(-26000.0*(X-0.55)*(X-0.55));
    double da_step = 0.18 * kS * (sech2(kS*(X-0.20)) - sech2(kS*(X-0.80)));
    *Zda = da_sin + da_cos + da_g1 + da_g2 + da_step;

    /* === b(x): smooth, bounded, oscillatory everywhere (no dead zones) === */
    double b_edge = 0.8*exp(-50.0*X) + 0.8*exp(-60.0*(1.0 - X));  /* boundary layers */
    double env1   = 0.6 + 0.4*sin(2.0*M_PI*3.0*X);                /* never zero */
    double env2   = 0.5 + 0.5*sin(2.0*M_PI*2.0*X + 0.7);          /* >= 0 */
    double b1 = env1 * sin(2500.0*X + 0.6*sin(800.0*X) + 300.0*X*X);
    double b2 = env2 * cos(2000.0*X*X + 2300.0*X + 0.5*sin(600.0*X));
    *Zb = 2.2 + b_edge + 0.9*b1 + 0.8*b2;   /* smooth & bounded (sign of b not critical) */

    /* === c(x): coercive + HF background + two smooth ripples (still ≥ c0) === */
    double c0  = 4.5;
    double cHF = 1.5 * (sin(3400.0*X + 0.3*sin(500.0*X))
                        * sin(3400.0*X + 0.3*sin(500.0*X)));  /* ≥ 0 */
    double cR1 = 0.35 * exp(-180.0*(X-0.25)*(X-0.25)) * cos(150.0*X + 110.0*X*X);
    double cR2 = 0.35 * exp(-180.0*(X-0.75)*(X-0.75)) * sin(130.0*X +  90.0*X*X);
    *Zc = c0 + cHF + cR1 + cR2;  /* ≥ ~3.8, so coercive */
}

void getmat_p2(double X,
               double *Zc,  double *Zdc,
               double *Zd,  double *Zg)
{
    /* ---- c(x): baseline + HF phase mods + 2 broad Gaussians + smooth plateau ----
       Choose amplitudes so c(x) > 0 uniformly.
    */
    const double c0 = 2.4;

    /* PhiC = Ω1 X + η sin(Ω2 X) + γ X^2 + ρ sin(σ X^2) */
    double Om1=15000.0, eta=0.60, Om2=5000.0, gam=1800.0, rho=0.20, sig=2200.0;
    double PhiC   = Om1*X + eta*sin(Om2*X) + gam*X*X + rho*sin(sig*X*X);
    double PhiC_p = Om1   + eta*Om2*cos(Om2*X) + 2.0*gam*X + rho*(2.0*sig*X)*cos(sig*X*X);

    /* PsiC = Λ1 X + κ X^2 + μ sin(ν X) + τ sin(ξ X^2) */
    double Lam1=13000.0, kap=1600.0, mu=0.55, nu=4200.0, tau=0.18, xi=2100.0;
    double PsiC   = Lam1*X + kap*X*X + mu*sin(nu*X) + tau*sin(xi*X*X);
    double PsiC_p = Lam1   + 2.0*kap*X + mu*nu*cos(nu*X) + tau*(2.0*xi*X)*cos(xi*X*X);

    /* components */
    double c_sin   = 0.28 * sin(PhiC);
    double c_cos   = 0.22 * cos(PsiC);
    double c_g1    = 0.18 * exp(-6000.0*(X-0.35)*(X-0.35)); /* broad */
    double c_g2    = 0.18 * exp(-6000.0*(X-0.65)*(X-0.65)); /* broad */
    double kS      = 160.0;
    double c_step  = 0.14 * (tanh(kS*(X-0.25)) - tanh(kS*(X-0.75)));

    *Zc = c0 + c_sin + c_cos + c_g1 + c_g2 + c_step;
    /* lower bound ≳ 2.4 - (0.28+0.22+0.18+0.18+0.14) = 1.4 > 0 */

    /* c'(x) */
    double dc_sin  = 0.28 * cos(PhiC) * PhiC_p;
    double dc_cos  = -0.22 * sin(PsiC) * PsiC_p;
    double dc_g1   = 0.18 * (-2.0*6000.0*(X-0.35)) * exp(-6000.0*(X-0.35)*(X-0.35));
    double dc_g2   = 0.18 * (-2.0*6000.0*(X-0.65)) * exp(-6000.0*(X-0.65)*(X-0.65));
    double dc_step = 0.14 * kS * (sech2(kS*(X-0.25)) - sech2(kS*(X-0.75)));

    *Zdc = dc_sin + dc_cos + dc_g1 + dc_g2 + dc_step;

    /* ---- d(x): smooth oscillatory convection everywhere (bounded) ---- */
    double env1 = 0.55 + 0.35*sin(2.0*M_PI*2.5*X); /* never zero */
    double env2 = 0.50 + 0.40*cos(2.0*M_PI*1.5*X + 0.6);
    double d1 = env1 * sin(2200.0*X + 0.5*sin(700.0*X) + 300.0*X*X);
    double d2 = env2 * cos(1800.0*X + 0.4*sin(500.0*X) + 500.0*X*X);
    double d_edge = 0.7*exp(-40.0*X) + 0.7*exp(-45.0*(1.0 - X));

    *Zd = 2.0 + d_edge + 0.9*d1 + 0.8*d2;

    /* ---- g(x): coercive baseline + HF sin^2 + gentle ripple (smooth) ---- */
    double g0 = 3.9;
    double gHF = 1.2 * (sin(2600.0*X + 200.0*X*X) * sin(2600.0*X + 200.0*X*X)); /* >=0 */
    double gRp = 0.30 * exp(-140.0*(X-0.5)*(X-0.5)) * cos(140.0*X + 90.0*X*X);

    *Zg = g0 + gHF + gRp; /* >= ~3.6 */
}

/* Operator model:  L[u] = -(c(x) u')' + d(x) u' + g(x) u
   We keep:  c(x) ≥ ~1.84,   g(x) ≥ ~3.6,   d(x) smooth & bounded.
*/
void getmat_p4(double X,
               double *Zc,  double *Zdc,
               double *Zd,  double *Zg)
{
    /* === c(x): baseline + HF sin/cos + two Gaussians + smooth plateau === */
    const double c0 = 2.8;

    /* ΦC = Ω1 X + η sin(Ω2 X) + γ X^2 + ρ sin(σ X^2) */
    double Om1=21000.0, eta=0.62, Om2=7200.0, gam=1700.0, rho=0.21, sig=2400.0;
    double PhiC   = Om1*X + eta*sin(Om2*X) + gam*X*X + rho*sin(sig*X*X);
    double PhiC_p = Om1   + eta*Om2*cos(Om2*X) + 2.0*gam*X + rho*(2.0*sig*X)*cos(sig*X*X);

    /* ΨC = Λ1 X + κ X^2 + μ sin(ν X) + τ sin(ξ X^2) */
    double Lam1=15000.0, kap=2400.0, mu=0.58, nu=6500.0, tau=0.20, xi=2600.0;
    double PsiC   = Lam1*X + kap*X*X + mu*sin(nu*X) + tau*sin(xi*X*X);
    double PsiC_p = Lam1   + 2.0*kap*X + mu*nu*cos(nu*X) + tau*(2.0*xi*X)*cos(xi*X*X);

    double c_sin = 0.28 * sin(PhiC);
    double c_cos = 0.24 * cos(PsiC);

    double c_g1  = 0.12 * exp(-22000.0*(X-0.40)*(X-0.40));
    double c_g2  = 0.12 * exp(-22000.0*(X-0.60)*(X-0.60));

    double kS    = 200.0;
    double c_step= 0.20 * (tanh(kS*(X-0.22)) - tanh(kS*(X-0.78)));

    *Zc = c0 + c_sin + c_cos + c_g1 + c_g2 + c_step;
    /* Lower bound ≳ 2.8 - (0.28+0.24+0.12+0.12+0.20) = 1.84 > 0 */

    /* c'(x) */
    double dc_sin  = 0.28 * cos(PhiC) * PhiC_p;                                            /* chain rule */
    double dc_cos  = -0.24 * sin(PsiC) * PsiC_p;                                           /* chain rule */
    double dc_g1   = 0.12 * (-2.0*22000.0*(X-0.40)) * exp(-22000.0*(X-0.40)*(X-0.40));    /* Gaussian' */
    double dc_g2   = 0.12 * (-2.0*22000.0*(X-0.60)) * exp(-22000.0*(X-0.60)*(X-0.60));    /* Gaussian' */
    double dc_step = 0.20 * kS * (sech2(kS*(X-0.22)) - sech2(kS*(X-0.78)));               /* (tanh)'=sech^2 */

    *Zdc = dc_sin + dc_cos + dc_g1 + dc_g2 + dc_step;

    /* === d(x): smooth, bounded convection with edge layers === */
    double d_edge = 0.7*exp(-42.0*X) + 0.7*exp(-47.0*(1.0 - X));
    double env1   = 0.55 + 0.35*sin(2.0*M_PI*2.7*X);             /* in [0.20, 0.90] */
    double env2   = 0.55 + 0.35*cos(2.0*M_PI*1.8*X + 0.4);       /* in [0.20, 0.90] */
    double p1     = 2300.0*X + 0.55*sin(600.0*X) + 420.0*X*X;
    double p2     = 1900.0*X + 0.35*sin(500.0*X) + 580.0*X*X + 300.0*X*X*X;

    *Zd = 1.6 + d_edge + 0.9*env1 * sin(p1) + 0.8*env2 * cos(p2);

    /* === g(x): coercive baseline + HF sin^2 + two ripples === */
    double g0  = 4.2;
    double gHF = 1.3 * (sin(3000.0*X + 260.0*X*X + 0.3*sin(500.0*X))
                       * sin(3000.0*X + 260.0*X*X + 0.3*sin(500.0*X)));  /* ≥ 0 */
    double gR1 = 0.30 * exp(-150.0*(X-0.30)*(X-0.30)) * cos(120.0*X + 100.0*X*X);
    double gR2 = 0.30 * exp(-150.0*(X-0.70)*(X-0.70)) * sin(110.0*X +  90.0*X*X);

    *Zg = g0 + gHF + gR1 + gR2;   /* ≥ ~3.6 */
}

void getmat(double X, double *Za_coef, double *Zda_coef, double *Zb_coef, double *Zc_coef) {
    getmat_p1(X, Za_coef, Zda_coef, Zb_coef, Zc_coef);
    return;
    // BIG 4
    // Chaotic behavior in Za_coef: high-frequency + non-smooth transition + sharp peak
    *Za_coef = 2.0
             + 0.5 * sin(30000.0 * X + sin(10000.0 * X))
             + exp(-20000.0 * pow(X - 0.55, 2))
             + 0.25 * tanh(100.0 * (X - 0.7));  // near-step behavior

    // Derivative-like: absolute + oscillatory + localized rapid variation
    *Zda_coef = 10000.0 * fabs(cos(30000.0 * X + sin(10000.0 * X)))
              + 7000.0 * fabs(X - 0.55) * exp(-20000.0 * pow(X - 0.55, 2))
              + 250.0 * fabs(tanh(100.0 * (X - 0.7)))
              + 3.0;

    // Zb_coef: sharp exponential edges + sudden step + highly localized bump
    *Zb_coef = 1.0
             + 4.0 * smooth_step(X, 0.3, 0.305)  // narrower transition
             + 8.0 * exp(-70.0 * X)
             + 0.8 * exp(-80.0 * (1.0 - X))
             + 1.0 / (1.0 + 1e4 * pow(X - 0.77, 4));  // nearly discontinuous spike

    // Zc_coef: product of high-freq terms, with envelope
    *Zc_coef = 5.0
             + 7.0 * fabs(sin(5000.0 * X) * sin(400.0 * X))
             + 0.5 * sin(30.0 * X) * exp(-100.0 * pow(X - 0.5, 2));
    return;
    // BIG 3
    *Za_coef = 1.5 + 0.4 * sin(20000 * X * X + sin(3000 * X))  + 0.1 * cos(2313 * X * X) + exp(-15000.0 * pow(X - 0.6, 2)); // nested high-freq // ultra-narrow layer
    *Zda_coef = 7000.0 * fabs(cos(20000 * X + sin(3000 * X))) + 3000.0 * fabs(X - 0.6) * exp(-15000.0 * pow(X - 0.6, 2)) + 2.0;
    *Zb_coef = 1.0 + 3.0 * smooth_step(X, 0.3, 0.31) + 6.0 * exp(-50 * X) + 0.5 * exp(-50 * (1 - X));
    *Zc_coef = 5.0 + 5.0 * fabs(sin(4000 * X) * sin(300 * X));
    return;
    // BIG 2
    *Za_coef = 1.5 + 0.4 * sin(20000 * X + sin(3000 * X)) + exp(-15000.0 * pow(X - 0.6, 2)); // nested high-freq // ultra-narrow layer
    *Zda_coef = 7000.0 * fabs(cos(20000 * X + sin(3000 * X))) + 3000.0 * fabs(X - 0.6) * exp(-15000.0 * pow(X - 0.6, 2)) + 2.0;
    *Zb_coef = 1.0 + 3.0 * smooth_step(X, 0.3, 0.31) + 6.0 * exp(-50 * X) + 0.5 * exp(-50 * (1 - X));
    *Zc_coef = 5.0 + 5.0 * fabs(sin(4000 * X) * sin(300 * X));
    return;
    // BIG 1
    *Za_coef  = 2.0 + 0.5 * sin(10000 * X) + exp(-1000.0 * (X - 0.8) * (X - 0.8));
    *Zda_coef = 5000.0 * cos(10000 * X) + 2000.0 * fabs(X - 0.8) * exp(-1000.0 * (X - 0.8) * (X - 0.8)) + 1.0;
    *Zb_coef  = 1.0 + 9.0 * smooth_step(X, 0.4, 0.45);  // see below
    *Zc_coef  = 5.0 + 5.0 * fabs(sin(1000 * X));
    return;
    // Default values
    *Za_coef = 2 + sin(1000*X); //2+20000*X+sin(10000*X);//2+sin(10000*X); //1.1 + sin(1/(X+0.001) + sin(10000*X)); // atan(X)
    *Zda_coef = ZERO; //20000+10000*cos(10000*X);
    *Zb_coef = 2.0;
    *Zc_coef = 3.0;
    return;
    // Default values
    *Za_coef =  1.0;
    *Zda_coef = ZERO;
    *Zb_coef = 2.0;
    *Zc_coef = 3.0;
    return;
    *Za_coef = 1.0;
    *Zda_coef = ZERO;
    *Zb_coef = ZERO;
    *Zc_coef = ZERO;
    return;
    *Za_coef = X*X*X;
    *Zda_coef = ZERO;
    *Zb_coef = 2.0;
    *Zc_coef = 3.0;
}