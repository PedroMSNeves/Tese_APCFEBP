#include <math.h>
#include <stdio.h>
#include "../commons/syscom.h"
#include "../commons/cdata.h"
#include "../commons/cinout.h"

#include "exact.h"

void l1(double Xp, double *Zval, double *Zdval1, double *Zdval2) {
    double x0 = 1.0 / 3.14159265358979323846;
    double x = Xp;
    double rz = ALPHA * (x - x0);
    *Zval = atan(rz);
    *Zdval1 = 1.0 / (1.0 + rz * rz) * ALPHA;
    //*Zdval2 = -2.0 * rz / pow(1.0 + pow(rz, 2), 2) * pow(ALPHA, 2);
    *Zdval2 = -2.0 * rz / ((1.0 + rz * rz) * (1.0 + rz * rz)) * ALPHA * ALPHA;

    return;
}

void l2(double Xp, double *Zval, double *Zdval1, double *Zdval2) {
    double factor = 1.0;
    double  x = Xp;
    double ee = 0.6;
    // ee = 2.0 / 3.0;

    if (x >= 0.0) {
        *Zval = pow(x, ee) * factor;
    }

    if (x > 0.0) {
        *Zdval1 = ee * pow(x, ee - 1.0) * factor;
        *Zdval2 = ee * (ee - 1.0) * pow(x, ee - 2.0) * factor;
    } else {
        *Zdval1 = 0;
        *Zdval2 = 0;
        //printf("exact: WARNING !! x = 0.0\n");
    }
}

void l2s(double Xp, double *Zval, double *Zdval1, double *Zdval2) {
    double factor = 1.0;
    double  x = Xp;
    double ee = 0.6;
    // ee = 2.0 / 3.0;

    if (x >= 0.0) {
        *Zval = pow(x, ee) * factor;
    }

    if (x > 1e-3) {
        *Zdval1 = ee * pow(x, ee - 1.0) * factor;
        *Zdval2 = ee * (ee - 1.0) * pow(x, ee - 2.0) * factor;
    } else {
        *Zdval1 = 0;
        *Zdval2 = 0;
        //printf("exact: WARNING !! x = 0.0\n");
    }
}

void l2b(double Xp, double *Zval, double *Zdval1, double *Zdval2)
{
    const double x   = Xp;
    const double ee  = 0.6;     // same exponent as your l2
    const double eps = 0.05;    // tiny wobble
    const double w   = 300.0;   // moderate frequency
    const double k   = 50.0;    // mild phase modulation

    double v     = pow(fmax(x,0.0), ee);                 // x^ee
    double phi   = w*x + sin(k*x);
    double sphi  = sin(phi), cphi = cos(phi);
    double g     = 1.0 + eps * sphi;

    *Zval = v * g;

    if (x > 0.0) {
        double vp   = ee * pow(x, ee - 1.0);
        double vpp  = ee * (ee - 1.0) * pow(x, ee - 2.0);
        double phip = w + k * cos(k*x);
        double phipp= -k*k * sin(k*x);
        double gp   = eps * cphi * phip;
        double gpp  = eps * (-sphi * phip * phip + cphi * phipp);

        *Zdval1 = vp * g + v * gp;                      // u' = v' g + v g'
        *Zdval2 = vpp * g + 2.0 * vp * gp + v * gpp;    // u'' = v'' g + 2 v' g' + v g''
    } else {
        *Zdval1 = 0.0;
        *Zdval2 = 0.0;
    }
}

void l3(double Xp, double *Zval, double *Zdval1, double *Zdval2) {
    double x = Xp;
    double twopi = 4.0 * asin(1.0);  // Calculates 2*pi

    //printf("exact: twopi = %f\n", twopi);

    // Dereferencing pointers to store results
    *Zval = sin(twopi * x);
    *Zdval1 = twopi * cos(twopi * x);
    *Zdval2 = -(twopi*twopi) * sin(twopi * x);
}

void l4(double Xp, double *Zval, double *Zdval1, double *Zdval2) { // Not working
    double x = Xp;
    double fourpi = 8.0 * asin(1.0);  // Calculates 4*pi

    //printf("exact: fourpi = %f\n", fourpi);

    // Dereferencing pointers to store results
    *Zval = tan(fourpi * x);
    *Zdval1 = fourpi / (cos(fourpi * x) * cos(fourpi * x));
    *Zdval2 = 2 * fourpi * fourpi * tan(fourpi * x) / (cos(fourpi * x) * cos(fourpi * x));
}
void l5(double Xp, double *Zval, double *Zdval1, double *Zdval2) {
    double x = Xp;

    // Function without singularity, but its derivatives will have singularities at x = 0 and x = 1
    *Zval = sin(sqrt(x));
    if (x > 0){
        *Zdval1 = 0.5 * cos(sqrt(x)) / sqrt(x);
        *Zdval2 = -0.25 * (sin(sqrt(x)) / x + cos(sqrt(x)) / (x * sqrt(x)));
    } else
    {
        *Zdval1 = 0;
        *Zdval2 = 0;
    }
    
}

// AUX
static inline double sech2(double x) {
    double c = cosh(x);
    return 1.0 / (c * c);
}

double absurd_derivative(double x) {
    double sum = 0.0;
    /*for (int k = 1; k <= 6; ++k) {
        double ak = pow(10.0, k);
        sum += (1.0 / k) * ak * cos(ak * x);
    }*/

    double gauss = -2e6 * (x - 0.5) * exp(-1e6 * pow(x - 0.5, 2));
    double tanh_term = 500.0 * sech2(500.0 * (x - 0.6));
    
    double eps = 1e-8;
    double delta = fabs(x - 0.33) + eps;
    double f = 1.0 / delta;
    double sgn = (x >= 0.33) ? 1.0 : -1.0;
    double singular = -cos(f) * sgn / (delta * delta);

    return sum + gauss + tanh_term + singular;
}

double absurd_second_derivative(double x) {
    double sum = 0.0;
    /*for (int k = 1; k <= 6; ++k) {
        double ak = pow(10.0, k);
        sum += (1.0 / k) * ak * ak * (-sin(ak * x));
    }*/

    double x_shift = x - 0.5;
    double gauss = (-2e6 + 4e12 * x_shift * x_shift) * exp(-1e6 * x_shift * x_shift);
    
    double sech_sq = sech2(500.0 * (x - 0.6));
    double tanh_val = tanh(500.0 * (x - 0.6));
    double tanh_second = -2.0 * 500.0 * 500.0 * tanh_val * sech_sq;

    double eps = 1e-8;
    double delta = fabs(x - 0.33) + eps;
    double f = 1.0 / delta;
    double sgn = (x >= 0.33) ? 1.0 : -1.0;
    double singular = (2.0 * cos(f)) / pow(delta, 3) - sin(f) / pow(delta, 4);

    return sum + gauss + tanh_second + singular;
}

void l12(double x, double *Zval, double *Zdval1, double *Zdval2) {
    double sum = 0.0;
    /*for (int k = 1; k <= 6; ++k) {
        sum += (1.0 / k) * sin(pow(10.0, k) * x);
    }*/
    *Zval = sum + exp(-1e6 * pow(x - 0.5, 2)) 
        + tanh(500.0 * (x - 0.6)) 
        + sin(1.0 / (fabs(x - 0.33) + 1e-8));

    if (fabs(x - 0.33) < 1e-3) {
        *Zdval1 = 0.0;
        *Zdval2 = 0.0;
    } else {
        *Zdval1 = absurd_derivative(x);
        *Zdval2 = absurd_second_derivative(x);
    }
}

// L13 and L14
/* E(x) = exp(-alpha*(x-c)^2), with E', E'' */
static inline void gauss_pack(double x, double alpha, double xc,
                              double *E, double *E1, double *E2){
    double d = x - xc;
    double e = exp(-alpha * d * d);
    *E  = e;
    *E1 = -2.0 * alpha * d * e;
    *E2 = (-2.0*alpha + 4.0*alpha*alpha*d*d) * e;
}

/* Window W(x) = 0.5*(tanh(k(x-a)) - tanh(k(x-b))), with W', W'' */
static inline void window_pack(double x, double k, double a, double b,
                               double *W, double *W1, double *W2){
    double u = k * (x - a);
    double v = k * (x - b);
    double th_u = tanh(u), th_v = tanh(v);
    double s2u = sech2(u),  s2v = sech2(v);

    *W  = 0.5 * (th_u - th_v);
    *W1 = 0.5 * k * (s2u - s2v);
    *W2 = 0.5 * k*k * (-2.0*th_u*s2u + 2.0*th_v*s2v);
}

/* Phase phi(x) = w*x + beta*x^2 + mu*sin(nu*x); phi', phi'' */
static inline void phase_pack_p1(double x, double w, double beta, double mu, double nu,
                              double *ph, double *ph1, double *ph2){
    *ph  = w*x + beta*x*x + mu * sin(nu*x);
    *ph1 = w   + 2.0*beta*x + mu * nu * cos(nu*x);
    *ph2 = 2.0*beta         - mu * nu*nu * sin(nu*x);
}

// Exact 1: u(x) = E1(x) * sin(phi1(x)) + 0.6 * E2(x) * cos(phi2(x)) + W(x) * sin(psi(x))
void exact_1(double x, double *Zval, double *Zdval1, double *Zdval2){
    /* Component A: Gaussian-chirp around 0.28 */
    double E1, E1p, E1pp;                  /* envelope and its derivs */
    gauss_pack(x, 8000.0, 0.28, &E1, &E1p, &E1pp);
    double phi1, phi1p, phi1pp;
    phase_pack_p1(x, 2400.0, 700.0, 0.6, 1100.0, &phi1, &phi1p, &phi1pp);

    double uA   = E1 * sin(phi1);
    double uA1  = E1p * sin(phi1) + E1 * cos(phi1) * phi1p;
    double uA2  = E1pp*sin(phi1) + 2.0*E1p*cos(phi1)*phi1p
                + E1*(-sin(phi1)*(phi1p*phi1p) + cos(phi1)*phi1pp);

    /* Component B: Gaussian-chirp around 0.73 (cos instead of sin) */
    double E2, E2p, E2pp;
    gauss_pack(x, 12000.0, 0.73, &E2, &E2p, &E2pp);
    double phi2, phi2p, phi2pp;
    phase_pack_p1(x, 3500.0, -900.0, 0.4, 900.0, &phi2, &phi2p, &phi2pp);

    double uB   = 0.6 * (E2 * cos(phi2));
    double uB1  = 0.6 * (E2p * cos(phi2) - E2 * sin(phi2) * phi2p);
    double uB2  = 0.6 * (E2pp*cos(phi2) - 2.0*E2p*sin(phi2)*phi2p
                + E2*(-cos(phi2)*(phi2p*phi2p) - sin(phi2)*phi2pp));

    /* Component C: Windowed packet around (a,b) ≈ (0.42, 0.58) */
    double W, Wp, Wpp;
    window_pack(x, 160.0, 0.42, 0.58, &W, &Wp, &Wpp);
    /* psi(x) = w3*x + gamma*x^2 (no inner sin term here) */
    double psi   = 5000.0*x + 2200.0*x*x;
    double psip  = 5000.0   + 4400.0*x;
    double psipp = 4400.0;

    double uC   = W * sin(psi);
    double uC1  = Wp * sin(psi) + W * cos(psi) * psip;
    double uC2  = Wpp*sin(psi) + 2.0*Wp*cos(psi)*psip
                + W*(-sin(psi)*(psip*psip) + cos(psi)*psipp);

    *Zval   = uA   + uB   + uC;
    *Zdval1 = uA1  + uB1  + uC1;
    *Zdval2 = uA2  + uB2  + uC2;
}

void l14(double x, double *Zval, double *Zdval1, double *Zdval2)
{
    /* ---------- Component A: super-chirped narrow packet ---------- */
    double E1,E1p,E1pp;
    gauss_pack(x, 22000.0, 0.22, &E1,&E1p,&E1pp);        /* very narrow */

    /* phi1 = w1 x + b1 x^2 + m1 sin(n1 x) + r1 sin(s1 x^2) */
    double w1=26000.0, b1=6500.0, m1=0.8, n1=4200.0, r1=0.35, s1=2600.0;
    double phi1 = w1*x + b1*x*x + m1*sin(n1*x) + r1*sin(s1*x*x);
    double phi1p  = w1 + 2.0*b1*x + m1*n1*cos(n1*x) + r1*(2.0*s1*x)*cos(s1*x*x);
    double phi1pp = 2.0*b1 - m1*n1*n1*sin(n1*x)
                  + r1*( 2.0*s1*cos(s1*x*x) - (2.0*s1*x)*(2.0*s1*x)*sin(s1*x*x) );

    double uA   = E1 * sin(phi1);
    double uA1  = E1p * sin(phi1) + E1 * cos(phi1) * phi1p;
    double uA2  = E1pp*sin(phi1) + 2.0*E1p*cos(phi1)*phi1p
                + E1*(-sin(phi1)*(phi1p*phi1p) + cos(phi1)*phi1pp);

    /* ---------- Component B: opposing chirp, other side, cos ---------- */
    double E2,E2p,E2pp;
    gauss_pack(x, 26000.0, 0.78, &E2,&E2p,&E2pp);
    double w2=30000.0, b2=-8000.0, m2=0.6, n2=3800.0, r2=0.30, s2=2400.0;
    double phi2   = w2*x + b2*x*x - m2*sin(n2*x) + r2*sin(s2*x*x);
    double phi2p  = w2 + 2.0*b2*x - m2*n2*cos(n2*x) + r2*(2.0*s2*x)*cos(s2*x*x);
    double phi2pp = 2.0*b2 + m2*n2*n2*sin(n2*x)
                  + r2*( 2.0*s2*cos(s2*x*x) - (2.0*s2*x)*(2.0*s2*x)*sin(s2*x*x) );

    double uB   = 0.7 * (E2 * cos(phi2));
    double uB1  = 0.7 * (E2p*cos(phi2) - E2*sin(phi2)*phi2p);
    double uB2  = 0.7 * (E2pp*cos(phi2) - 2.0*E2p*sin(phi2)*phi2p
                + E2*(-cos(phi2)*(phi2p*phi2p) - sin(phi2)*phi2pp));

    /* ---------- Component C: windowed high-freq with cubic phase ---------- */
    double W,Wp,Wpp; window_pack(x, 220.0, 0.37, 0.63, &W,&Wp,&Wpp);
    /* psi = w3 x + g3 x^2 + z x^3  (cubic makes local freq ~ quadratic) */
    double w3=5200.0, g3=2600.0, z3=1200.0;
    double psi   = w3*x + g3*x*x + z3*x*x*x;
    double psip  = w3   + 2.0*g3*x + 3.0*z3*x*x;
    double psipp = 2.0*g3 + 6.0*z3*x;

    double uC   = W * sin(psi);
    double uC1  = Wp*sin(psi) + W*cos(psi)*psip;
    double uC2  = Wpp*sin(psi) + 2.0*Wp*cos(psi)*psip
                + W*(-sin(psi)*(psip*psip) + cos(psi)*psipp);

    *Zval   = uA + uB + uC;
    *Zdval1 = uA1 + uB1 + uC1;
    *Zdval2 = uA2 + uB2 + uC2;
}
#if 0
/* phase φ = w x + b x^2 + m sin(n x) + r sin(s x^2), with φ', φ'' */
static inline void phase_pack_l15(double x,double w,double b,double m,double n,double r,double s,
                              double *ph,double *ph1,double *ph2){
    double sx2 = s*x*x;
    *ph  = w*x + b*x*x + m*sin(n*x) + r*sin(sx2);
    *ph1 = w   + 2.0*b*x + m*n*cos(n*x) + r*(2.0*s*x)*cos(sx2);
    *ph2 = 2.0*b          - m*n*n*sin(n*x)
         + r*( 2.0*s*cos(sx2) - (2.0*s*x)*(2.0*s*x)*sin(sx2) );
}

/* ===== EXACT: l15 (super hard, smooth) =====
   Sum of 10 ultra-narrow Gaussian–chirp packets + one windowed cubic-phase packet.
*/

void l15(double x, double *Zval, double *Zdval1, double *Zdval2){
    /* packet parameters (centers spread across [0,1]) */
    const int P = 10;
    const double xc[P] = {0.07,0.15,0.23,0.31,0.39,0.51,0.63,0.74,0.84,0.93};
    const double al[P] = {52000,60000,58000,64000,70000,72000,68000,61000,56000,52000}; /* widths ~1/sqrt(al) ≈ 0.003–0.0045 */
    const double amp[P]= {0.45,0.35,0.40,0.30,0.42,0.38,0.34,0.36,0.33,0.31}; /* keep u bounded */
    const double w [P]= {25000,29000,31000,27000,33000,35000,30000,34000,36000,28000};
    const double b [P]= { 6000, 9000,-8000, 7000,-9000,11000,-7000, 8500,-9500, 6500};
    const double m [P]= {0.7,0.6,0.5,0.7,0.6,0.5,0.6,0.7,0.6,0.5};
    const double n [P]= {4200,3800,4600,4100,3900,4300,4500,4000,4700,4400};
    const double r [P]= {0.30,0.35,0.28,0.32,0.34,0.27,0.31,0.29,0.33,0.26};
    const double s [P]= {2600,2400,2800,2500,2700,2900,2550,2650,2750,2850};

    double u=0.0, u1=0.0, u2=0.0;

    for(int k=0;k<P;++k){
        double E,Ep,Epp; gauss_pack(x, al[k], xc[k], &E,&Ep,&Epp);
        double ph,ph1,ph2; phase_pack_l15(x, w[k], b[k], m[k], n[k], r[k], s[k], &ph,&ph1,&ph2);

        /* alternate sin/cos to reduce cancellation bias */
        double signcos = (k&1)? 1.0 : 0.0; /* use cos when k odd, sin when k even via formulas below */
        double uk   = amp[k] * ( (k&1) ? E * cos(ph) : E * sin(ph) );
        double uk1  = amp[k] * ( (k&1) ? (Ep*cos(ph) - E*sin(ph)*ph1)
                                       : (Ep*sin(ph) + E*cos(ph)*ph1) );
        double uk2  = amp[k] * ( (k&1)
                     ? (Epp*cos(ph) - 2.0*Ep*sin(ph)*ph1 + E*(-cos(ph)*(ph1*ph1) - sin(ph)*ph2))
                     : (Epp*sin(ph) + 2.0*Ep*cos(ph)*ph1 + E*(-sin(ph)*(ph1*ph1) + cos(ph)*ph2)) );

        u  += uk;  u1 += uk1;  u2 += uk2;
    }

    /* add a wide windowed high-freq packet with cubic phase */
    double W,Wp,Wpp; window_pack(x, 260.0, 0.36, 0.64, &W,&Wp,&Wpp);
    double w3=6400.0, g3=3600.0, z3=1800.0;
    double psi   = w3*x + g3*x*x + z3*x*x*x;
    double psip  = w3   + 2.0*g3*x + 3.0*z3*x*x;
    double psipp = 2.0*g3 + 6.0*z3*x;

    double uC   = 0.40 * (W * sin(psi));
    double uC1  = 0.40 * (Wp*sin(psi) + W*cos(psi)*psip);
    double uC2  = 0.40 * (Wpp*sin(psi) + 2.0*Wp*cos(psi)*psip
                        + W*(-sin(psi)*(psip*psip) + cos(psi)*psipp));

    *Zval   = u  + uC;
    *Zdval1 = u1 + uC1;
    *Zdval2 = u2 + uC2;
}
#endif

// Exact_3: u(x) = E1(x) * sin(phi1(x)) + 0.6 * cos(psi(x)) + env(x) * sin(theta(x))
void exact_3(double x, double *Zval, double *Zdval1, double *Zdval2)
{
    /* ---------- Component A: broad Gaussian with chirp ---------- */
    double E1,E1p,E1pp;
    gauss_pack(x, 1200.0, 0.5, &E1,&E1p,&E1pp);   // wide, covers most of [0,1]

    double phi1   = 18000.0*x + 4000.0*x*x + 0.7*sin(3500.0*x) + 0.25*sin(2000.0*x*x);
    double phi1p  = 18000.0 + 8000.0*x + 0.7*3500.0*cos(3500.0*x) + 0.25*(4000.0*x)*cos(2000.0*x*x);
    double phi1pp = 8000.0 - 0.7*3500.0*3500.0*sin(3500.0*x)
                  + 0.25*(4000.0*cos(2000.0*x*x) - (4000.0*x)*(2000.0*x)*sin(2000.0*x*x));

    double uA   = E1 * sin(phi1);
    double uA1  = E1p*sin(phi1) + E1*cos(phi1)*phi1p;
    double uA2  = E1pp*sin(phi1) + 2.0*E1p*cos(phi1)*phi1p
                + E1*(-sin(phi1)*phi1p*phi1p + cos(phi1)*phi1pp);

    /* ---------- Component B: polynomial-phase cosine ---------- */
    double psi   = 15000.0*x + 5000.0*x*x + 800.0*x*x*x;
    double psip  = 15000.0 + 10000.0*x + 2400.0*x*x;
    double psipp = 10000.0 + 4800.0*x;

    double uB   = 0.6*cos(psi);
    double uB1  = -0.6*sin(psi)*psip;
    double uB2  = -0.6*(cos(psi)*psip*psip + sin(psi)*psipp);

    /* ---------- Component C: global HF with slow sinusoidal envelope ---------- */
    double env   = 0.3 + 0.25*sin(6.0*M_PI*x);  // envelope never vanishes
    double envp  = 0.25*6.0*M_PI*cos(6.0*M_PI*x);
    double envpp = -0.25*(6.0*M_PI)*(6.0*M_PI)*sin(6.0*M_PI*x);

    double theta   = 22000.0*x + 1800.0*sin(900.0*x);
    double thetap  = 22000.0 + 1800.0*900.0*cos(900.0*x);
    double thetapp = -1800.0*900.0*900.0*sin(900.0*x);

    double uC   = env * sin(theta);
    double uC1  = envp*sin(theta) + env*cos(theta)*thetap;
    double uC2  = envpp*sin(theta) + 2.0*envp*cos(theta)*thetap
                + env*(-sin(theta)*thetap*thetap + cos(theta)*thetapp);

    /* ---------- Final assembly ---------- */
    *Zval   = uA + uB + uC;
    *Zdval1 = uA1 + uB1 + uC1;
    *Zdval2 = uA2 + uB2 + uC2;
}

/* Exact_2: u(x) = env(x) * [ sin(phi1) + 0.5*cos(phi2) ] */
void exact_2(double x, double *Zval, double *Zdval1, double *Zdval2)
{
    /* ---- envelope: non-vanishing over [0,1] ---- */
    const double two_pi = 2.0*M_PI;
    double env   = 0.50 + 0.25*sin(4.0*two_pi*x) + 0.20*cos(1.0*two_pi*x);
    double envp  = 0.25*(4.0*two_pi)*cos(4.0*two_pi*x) - 0.20*(two_pi)*sin(two_pi*x);
    double envpp = -0.25*(4.0*two_pi)*(4.0*two_pi)*sin(4.0*two_pi*x)
                   -0.20*(two_pi)*(two_pi)*cos(two_pi*x);
    /* min(env) >= 0.50 - 0.25 - 0.20 = 0.05 > 0 */

    /* ---- phase 1 (harder than before) ---- */
    double phi1   = 20000.0*x + 4500.0*x*x + 1200.0*x*x*x
                  + 0.60*sin(2200.0*x) + 0.35*sin(1600.0*x*x);
    double phi1p  = 20000.0 + 9000.0*x + 3600.0*x*x
                  + 0.60*2200.0*cos(2200.0*x)
                  + 0.35*(2.0*1600.0*x)*cos(1600.0*x*x);
    double phi1pp = 9000.0 + 7200.0*x
                  - 0.60*2200.0*2200.0*sin(2200.0*x)
                  + 0.35*( 2.0*1600.0*cos(1600.0*x*x)
                          - (2.0*1600.0*x)*(2.0*1600.0*x)*sin(1600.0*x*x) );

    /* ---- phase 2 (different structure to avoid locking) ---- */
    double phi2   = 17000.0*x + 3800.0*x*x + 900.0*x*x*x
                  + 0.50*sin(2000.0*x) - 0.30*sin(1400.0*x*x);
    double phi2p  = 17000.0 + 7600.0*x + 2700.0*x*x
                  + 0.50*2000.0*cos(2000.0*x)
                  - 0.30*(2.0*1400.0*x)*cos(1400.0*x*x);
    double phi2pp = 7600.0 + 5400.0*x
                  - 0.50*2000.0*2000.0*sin(2000.0*x)
                  - 0.30*( 2.0*1400.0*cos(1400.0*x*x)
                          - (2.0*1400.0*x)*(2.0*1400.0*x)*sin(1400.0*x*x) );

    /* abbreviations */
    double s1 = sin(phi1), c1 = cos(phi1);
    double s2 = sin(phi2), c2 = cos(phi2);

    /* u, u', u'' */
    double core    = s1 + 0.5*c2;
    double core_p  = c1*phi1p - 0.5*s2*phi2p;
    double core_pp = (-s1*phi1p*phi1p + c1*phi1pp)
                   + 0.5*(-c2*phi2p*phi2p - s2*phi2pp);

    *Zval   = env * core;
    *Zdval1 = envp * core + env * core_p;
    *Zdval2 = envpp * core + 2.0*envp * core_p + env * core_pp;
}

/* exact_4: u(x) =  Aenv(x) * [ 0.6*sin(s1(x)) + 0.4*sin(s2(x)) ]     (two-phase interference)
         + G2(x) * sin(phi2(x))                              (packet #1)
         + 0.45 * G3(x) * cos(psi2(x))                       (packet #2)
         + 0.35 * Ebl(x) * sin(theta(x))                     (right boundary-layer carrier)
*/
void exact_4(double x, double *Zval, double *Zdval1, double *Zdval2)
{
    /* ----- Component A: envelope * [0.6 sin(s1) + 0.4 sin(s2)]  ----- */
    /* Phases alpha, beta → s1=alpha+beta, s2=alpha-beta */
    double alpha   = 21000.0*x + 4200.0*x*x
                   + 0.55*sin(3200.0*x) + 0.35*sin(1800.0*x*x);
    double alphap  = 21000.0 + 8400.0*x
                   + 0.55*3200.0*cos(3200.0*x)
                   + 0.35*(2.0*1800.0*x)*cos(1800.0*x*x);
    double alphapp = 8400.0
                   - 0.55*3200.0*3200.0*sin(3200.0*x)
                   + 0.35*( 2.0*1800.0*cos(1800.0*x*x)
                          - (2.0*1800.0*x)*(2.0*1800.0*x)*sin(1800.0*x*x) );

    double beta    = 16000.0*x + 3000.0*x*x
                   + 0.45*sin(2600.0*x) - 0.30*sin(1600.0*x*x);
    double betap   = 16000.0 + 6000.0*x
                   + 0.45*2600.0*cos(2600.0*x)
                   - 0.30*(2.0*1600.0*x)*cos(1600.0*x*x);
    double betapp  = 6000.0
                   - 0.45*2600.0*2600.0*sin(2600.0*x)
                   - 0.30*( 2.0*1600.0*cos(1600.0*x*x)
                          - (2.0*1600.0*x)*(2.0*1600.0*x)*sin(1600.0*x*x) );

    double s1   = alpha + beta,  s1p  = alphap + betap,  s1pp = alphapp + betapp;
    double s2   = alpha - beta,  s2p  = alphap - betap,  s2pp = alphapp - betapp;

    /* Smooth nonvanishing envelope */
    double kE = 160.0;
    double E0 = 0.30;
    double Eg   = 0.28 * exp(-85.0*(x-0.50)*(x-0.50));
    double Egp  = 0.28 * (-2.0*85.0*(x-0.50)) * exp(-85.0*(x-0.50)*(x-0.50));
    double Egpp = 0.28 * (4.0*85.0*85.0*(x-0.50)*(x-0.50) - 2.0*85.0)
                            * exp(-85.0*(x-0.50)*(x-0.50));
    double Estep   = 0.10*(tanh(kE*(x-0.25)) - tanh(kE*(x-0.75)));
    double Estepp  = 0.10*kE*(sech2(kE*(x-0.25)) - sech2(kE*(x-0.75)));
    double Esteppp = 0.10*( -2.0*kE*kE*(tanh(kE*(x-0.25))*sech2(kE*(x-0.25))
                                       - tanh(kE*(x-0.75))*sech2(kE*(x-0.75))) );
    double Aenv   = E0 + Eg + Estep;
    double Aenvp  = Egp + Estepp;
    double Aenvpp = Egpp + Esteppp;

    double coreA    = 0.6*sin(s1) + 0.4*sin(s2);
    double coreAp   = 0.6*cos(s1)*s1p + 0.4*cos(s2)*s2p;
    double coreApp  = 0.6*(-sin(s1)*s1p*s1p + cos(s1)*s1pp)
                    + 0.4*(-sin(s2)*s2p*s2p + cos(s2)*s2pp);

    double uA   = Aenv * coreA;
    double uA1  = Aenvp * coreA + Aenv * coreAp;
    double uA2  = Aenvpp * coreA + 2.0*Aenvp * coreAp + Aenv * coreApp;

    /* ----- Component B: two localized chirped packets ----- */
    double G2,G2p,G2pp, G3,G3p,G3pp;
    gauss_pack(x, 14000.0, 0.32, &G2,&G2p,&G2pp);
    gauss_pack(x, 20000.0, 0.74, &G3,&G3p,&G3pp);

    double phi2   = 20000.0*x + 3800.0*x*x + 0.40*sin(2800.0*x) + 0.20*sin(1400.0*x*x);
    double phi2p  = 20000.0 + 7600.0*x + 0.40*2800.0*cos(2800.0*x)
                   + 0.20*(2.0*1400.0*x)*cos(1400.0*x*x);
    double phi2pp = 7600.0 - 0.40*2800.0*2800.0*sin(2800.0*x)
                   + 0.20*( 2.0*1400.0*cos(1400.0*x*x)
                           - (2.0*1400.0*x)*(2.0*1400.0*x)*sin(1400.0*x*x) );

    double psi2   = 17000.0*x + 2600.0*x*x + 0.25*sin(2400.0*x) - 0.25*sin(1300.0*x*x);
    double psi2p  = 17000.0 + 5200.0*x + 0.25*2400.0*cos(2400.0*x)
                   - 0.25*(2.0*1300.0*x)*cos(1300.0*x*x);
    double psi2pp = 5200.0 - 0.25*2400.0*2400.0*sin(2400.0*x)
                   - 0.25*( 2.0*1300.0*cos(1300.0*x*x)
                           - (2.0*1300.0*x)*(2.0*1300.0*x)*sin(1300.0*x*x) );

    double uB   = G2*sin(phi2) + 0.45*G3*cos(psi2);
    double uB1  = G2p*sin(phi2) + G2*cos(phi2)*phi2p
                + 0.45*( G3p*cos(psi2) - G3*sin(psi2)*psi2p );
    double uB2  = G2pp*sin(phi2) + 2.0*G2p*cos(phi2)*phi2p
                + G2*(-sin(phi2)*phi2p*phi2p + cos(phi2)*phi2pp)
                + 0.45*( G3pp*cos(psi2) - 2.0*G3p*sin(psi2)*psi2p
                       - G3*(cos(psi2)*psi2p*psi2p + sin(psi2)*psi2pp) );

    /* ----- Component C: right boundary-layer carrier ----- */
    double kBL = 120.0;
    double Ebl   = exp(-kBL*(1.0 - x));
    double Eblp  = kBL * Ebl;
    double Eblpp = kBL*kBL * Ebl;

    double theta   = 26000.0*x + 800.0*x*x + 500.0*sin(700.0*x);
    double thetap  = 26000.0 + 1600.0*x + 500.0*700.0*cos(700.0*x);
    double thetapp = 1600.0 - 500.0*700.0*700.0*sin(700.0*x);

    double uC   = 0.35 * Ebl * sin(theta);
    double uC1  = 0.35 * (Eblp*sin(theta) + Ebl*cos(theta)*thetap);
    double uC2  = 0.35 * (Eblpp*sin(theta) + 2.0*Eblp*cos(theta)*thetap
                        + Ebl*(-sin(theta)*thetap*thetap + cos(theta)*thetapp));

    *Zval   = uA + uB + uC;
    *Zdval1 = uA1 + uB1 + uC1;
    *Zdval2 = uA2 + uB2 + uC2;
}


void exact(double Xp, double *Zval, double *Zdval1, double *Zdval2) {
    exact_1(Xp, Zval, Zdval1, Zdval2);
    return;
}