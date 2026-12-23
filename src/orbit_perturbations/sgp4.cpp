// SGP4 and SDP4 after Vallado, Crawford, Hujsak and Kelso (AIAA 2006-6753), ported from
// python-sgp4 2.27 (MIT licence, Brandon Rhodes). The names follow their code so that the two can
// be read side by side.
// @author Olumuyiwa Oluwasanmi

module nimblecas.orbit_perturbations;

import std;
import nimblecas.core;
import nimblecas.astrodynamics;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kZns = 1.19459e-5;
constexpr double kZes = 0.01675;
constexpr double kZnl = 1.5835218e-4;
constexpr double kZel = 0.05490;
constexpr double kRotation = 4.37526908801129966e-3;  // of the Earth, rad/min

// The geometry of one disturbing body (the sun or the moon).
struct Terms {
    double s1, s2, s3, s4, s5, s6, s7;
    double z1, z2, z3, z11, z12, z13, z21, z22, z23, z31, z32, z33;
};

// The coefficients of its long-period periodics.
struct Periodic {
    double e2 = 0, e3 = 0, i2 = 0, i3 = 0, l2 = 0, l3 = 0, l4 = 0;
    double gh2 = 0, gh3 = 0, gh4 = 0, h2 = 0, h3 = 0;
    double zm0 = 0;
};

struct Delta {
    double e = 0, i = 0, l = 0, gh = 0, h = 0;
};

}  // namespace

namespace detail {

struct Sgp4Record {
    double radius = 0, xke = 0, j2 = 0, j3oj2 = 0;
    Sgp4Mode mode = Sgp4Mode::improved;
    bool deep = false;
    bool simple = false;
    double bstar = 0, ecco = 0, argpo = 0, inclo = 0, mo = 0, no = 0, nodeo = 0, gsto = 0;
    double con41 = 0, x1mth2 = 0, x7thm1 = 0, cc1 = 0, cc4 = 0, cc5 = 0, d2 = 0, d3 = 0, d4 = 0;
    double mdot = 0, argpdot = 0, nodedot = 0, nodecf = 0, omgcof = 0, xmcof = 0, delmo = 0;
    double eta = 0, sinmao = 0, t2cof = 0, t3cof = 0, t4cof = 0, t5cof = 0, xlcof = 0, aycof = 0;
    Periodic solar;
    Periodic lunar;
    // Deep space: secular rates and resonance.
    int irez = 0;
    double dedt = 0, didt = 0, dmdt = 0, dnodt = 0, domdt = 0, xfact = 0, xlamo = 0;
    double del1 = 0, del2 = 0, del3 = 0;
    double d2201 = 0, d2211 = 0, d3210 = 0, d3222 = 0, d4410 = 0, d4422 = 0;
    double d5220 = 0, d5232 = 0, d5421 = 0, d5433 = 0;
};

}  // namespace detail

namespace {

using Record = detail::Sgp4Record;

struct Orientation {
    double zcosg, zsing, zcosi, zsini, zcosh, zsinh, cc;
};

struct Shape {
    double sinim, cosim, sinomm, cosomm, em, nm;
};

auto body_terms(const Orientation& o, const Shape& s) -> Terms {
    const double emsq = s.em * s.em;
    const double betasq = 1.0 - emsq;
    const double rtemsq = std::sqrt(betasq);
    const double a1 = o.zcosg * o.zcosh + o.zsing * o.zcosi * o.zsinh;
    const double a3 = -o.zsing * o.zcosh + o.zcosg * o.zcosi * o.zsinh;
    const double a7 = -o.zcosg * o.zsinh + o.zsing * o.zcosi * o.zcosh;
    const double a8 = o.zsing * o.zsini;
    const double a9 = o.zsing * o.zsinh + o.zcosg * o.zcosi * o.zcosh;
    const double a10 = o.zcosg * o.zsini;
    const double a2 = s.cosim * a7 + s.sinim * a8;
    const double a4 = s.cosim * a9 + s.sinim * a10;
    const double a5 = -s.sinim * a7 + s.cosim * a8;
    const double a6 = -s.sinim * a9 + s.cosim * a10;
    const double x1 = a1 * s.cosomm + a2 * s.sinomm;
    const double x2 = a3 * s.cosomm + a4 * s.sinomm;
    const double x3 = -a1 * s.sinomm + a2 * s.cosomm;
    const double x4 = -a3 * s.sinomm + a4 * s.cosomm;
    const double x5 = a5 * s.sinomm;
    const double x6 = a6 * s.sinomm;
    const double x7 = a5 * s.cosomm;
    const double x8 = a6 * s.cosomm;
    Terms t{};
    t.z31 = 12.0 * x1 * x1 - 3.0 * x3 * x3;
    t.z32 = 24.0 * x1 * x2 - 6.0 * x3 * x4;
    t.z33 = 12.0 * x2 * x2 - 3.0 * x4 * x4;
    t.z1 = 3.0 * (a1 * a1 + a2 * a2) + t.z31 * emsq;
    t.z2 = 6.0 * (a1 * a3 + a2 * a4) + t.z32 * emsq;
    t.z3 = 3.0 * (a3 * a3 + a4 * a4) + t.z33 * emsq;
    t.z11 = -6.0 * a1 * a5 + emsq * (-24.0 * x1 * x7 - 6.0 * x3 * x5);
    t.z12 = -6.0 * (a1 * a6 + a3 * a5) + emsq * (-24.0 * (x2 * x7 + x1 * x8) - 6.0 * (x3 * x6 + x4 * x5));
    t.z13 = -6.0 * a3 * a6 + emsq * (-24.0 * x2 * x8 - 6.0 * x4 * x6);
    t.z21 = 6.0 * a2 * a5 + emsq * (24.0 * x1 * x5 - 6.0 * x3 * x7);
    t.z22 = 6.0 * (a4 * a5 + a2 * a6) + emsq * (24.0 * (x2 * x5 + x1 * x6) - 6.0 * (x4 * x7 + x3 * x8));
    t.z23 = 6.0 * a4 * a6 + emsq * (24.0 * x2 * x6 - 6.0 * x4 * x8);
    t.z1 = t.z1 + t.z1 + betasq * t.z31;
    t.z2 = t.z2 + t.z2 + betasq * t.z32;
    t.z3 = t.z3 + t.z3 + betasq * t.z33;
    t.s3 = o.cc / s.nm;
    t.s2 = -0.5 * t.s3 / rtemsq;
    t.s4 = t.s3 * rtemsq;
    t.s1 = -15.0 * s.em * t.s4;
    t.s5 = x1 * x3 + x2 * x4;
    t.s6 = x2 * x3 + x1 * x4;
    t.s7 = x2 * x4 - x1 * x3;
    return t;
}

auto periodic(const Terms& t, double emsq, double ze, double zm0) -> Periodic {
    Periodic p;
    p.e2 = 2.0 * t.s1 * t.s6;
    p.e3 = 2.0 * t.s1 * t.s7;
    p.i2 = 2.0 * t.s2 * t.z12;
    p.i3 = 2.0 * t.s2 * (t.z13 - t.z11);
    p.l2 = -2.0 * t.s3 * t.z2;
    p.l3 = -2.0 * t.s3 * (t.z3 - t.z1);
    p.l4 = -2.0 * t.s3 * (-21.0 - 9.0 * emsq) * ze;
    p.gh2 = 2.0 * t.s4 * t.z32;
    p.gh3 = 2.0 * t.s4 * (t.z33 - t.z31);
    p.gh4 = -18.0 * t.s4 * ze;
    p.h2 = -2.0 * t.s2 * t.z22;
    p.h3 = -2.0 * t.s2 * (t.z23 - t.z21);
    p.zm0 = zm0;
    return p;
}

auto evaluate(const Periodic& p, double rate, double ze, double t) -> Delta {
    const double zm = p.zm0 + rate * t;
    const double zf = zm + 2.0 * ze * std::sin(zm);
    const double sinzf = std::sin(zf);
    const double f2 = 0.5 * sinzf * sinzf - 0.25;
    const double f3 = -0.5 * sinzf * std::cos(zf);
    return {p.e2 * f2 + p.e3 * f3, p.i2 * f2 + p.i3 * f3, p.l2 * f2 + p.l3 * f3 + p.l4 * sinzf,
            p.gh2 * f2 + p.gh3 * f3 + p.gh4 * sinzf, p.h2 * f2 + p.h3 * f3};
}

struct Angles {
    double e, i, node, argp, m;
};

// Lunar-solar periodics, with Lyddane's variables near zero inclination.
auto add_periodics(const Record& r, double t, Angles a) -> Angles {
    const Delta s = evaluate(r.solar, kZns, kZes, t);
    const Delta l = evaluate(r.lunar, kZnl, kZel, t);
    const double pinc = s.i + l.i;
    const double pl = s.l + l.l;
    double pgh = s.gh + l.gh;
    double ph = s.h + l.h;
    a.i += pinc;
    a.e += s.e + l.e;
    const double sinip = std::sin(a.i);
    const double cosip = std::cos(a.i);
    if (a.i >= 0.2) {
        ph /= sinip;
        pgh -= cosip * ph;
        a.argp += pgh;
        a.node += ph;
        a.m += pl;
        return a;
    }
    const double sinop = std::sin(a.node);
    const double cosop = std::cos(a.node);
    const double alfdp = sinip * sinop + ph * cosop + pinc * cosip * sinop;
    const double betdp = sinip * cosop - ph * sinop + pinc * cosip * cosop;
    a.node = std::fmod(a.node, kTwoPi);
    if (a.node < 0.0 && r.mode == Sgp4Mode::afspc) {
        a.node += kTwoPi;
    }
    const double xls = a.m + a.argp + pl + pgh + (cosip - pinc * sinip) * a.node;
    const double xnoh = a.node;
    a.node = std::atan2(alfdp, betdp);
    if (a.node < 0.0 && r.mode == Sgp4Mode::afspc) {
        a.node += kTwoPi;
    }
    if (std::abs(xnoh - a.node) > kPi) {
        a.node += a.node < xnoh ? kTwoPi : -kTwoPi;
    }
    a.m += pl;
    a.argp = xls - a.m - cosip * a.node;
    return a;
}

auto greenwich(double jd) -> double {
    const double tut1 = (jd - 2451545.0) / 36525.0;
    double temp = -6.2e-6 * tut1 * tut1 * tut1 + 0.093104 * tut1 * tut1 +
                  (876600.0 * 3600 + 8640184.812866) * tut1 + 67310.54841;
    temp = std::fmod(temp * (kPi / 180.0) / 240.0, kTwoPi);
    return temp < 0.0 ? temp + kTwoPi : temp;
}

auto sidereal(double epoch, Sgp4Mode mode) -> double {
    if (mode == Sgp4Mode::improved) {
        return greenwich(epoch + 2433281.5);
    }
    const double ts70 = epoch - 7305.0;
    const double ds70 = std::floor(ts70 + 1.0e-8);
    const double c1 = 1.72027916940703639e-2;
    const double out = std::fmod(1.7321343856509374 + c1 * ds70 + (c1 + kTwoPi) * (ts70 - ds70) +
                                     ts70 * ts70 * 5.07551419432269442e-15,
                                 kTwoPi);
    return out < 0.0 ? out + kTwoPi : out;
}

struct Resonance {
    double eccsq, xpidot;
};

// Secular rates from the sun and the moon, and the coefficients of the resonant terms.
auto deep_space_rates(Record& r, const Terms& s, const Terms& l, const Shape& shape, const Resonance& in)
    -> void {
    const double sinim = shape.sinim;
    const double cosim = shape.cosim;
    const double nm = r.no;
    double em = r.ecco;
    double emsq = em * em;
    if (0.0034906585 < nm && nm < 0.0052359877) {
        r.irez = 1;
    }
    if (8.26e-3 <= nm && nm <= 9.24e-3 && em >= 0.5) {
        r.irez = 2;
    }
    const bool equatorial = r.inclo < 5.2359877e-2 || r.inclo > kPi - 5.2359877e-2;
    const double ses = s.s1 * kZns * s.s5;
    const double sis = s.s2 * kZns * (s.z11 + s.z13);
    const double sls = -kZns * s.s3 * (s.z1 + s.z3 - 14.0 - 6.0 * emsq);
    const double sghs = s.s4 * kZns * (s.z31 + s.z33 - 6.0);
    double shs = equatorial ? 0.0 : -kZns * s.s2 * (s.z21 + s.z23);
    if (sinim != 0.0) {
        shs /= sinim;
    }
    const double sgs = sghs - cosim * shs;
    r.dedt = ses + l.s1 * kZnl * l.s5;
    r.didt = sis + l.s2 * kZnl * (l.z11 + l.z13);
    r.dmdt = sls - kZnl * l.s3 * (l.z1 + l.z3 - 14.0 - 6.0 * emsq);
    const double sghl = l.s4 * kZnl * (l.z31 + l.z33 - 6.0);
    const double shll = equatorial ? 0.0 : -kZnl * l.s2 * (l.z21 + l.z23);
    r.domdt = sgs + sghl;
    r.dnodt = shs;
    if (sinim != 0.0) {
        r.domdt -= cosim / sinim * shll;
        r.dnodt += shll / sinim;
    }
    if (r.irez == 0) {
        return;
    }
    const double theta = std::fmod(r.gsto, kTwoPi);
    const double aonv = std::pow(nm / r.xke, 2.0 / 3.0);
    if (r.irez == 2) {
        const double cosisq = cosim * cosim;
        emsq = in.eccsq;
        const double eoc = em * emsq;
        const auto poly = [&](double c0, double c1, double c2, double c3) {
            return c0 + c1 * em + c2 * emsq + c3 * eoc;
        };
        const double g201 = -0.306 - (em - 0.64) * 0.440;
        double g211 = 0, g310 = 0, g322 = 0, g410 = 0, g422 = 0, g520 = 0, g533 = 0, g521 = 0, g532 = 0;
        if (em <= 0.65) {
            g211 = poly(3.616, -13.2470, 16.2900, 0.0);
            g310 = poly(-19.302, 117.3900, -228.4190, 156.5910);
            g322 = poly(-18.9068, 109.7927, -214.6334, 146.5816);
            g410 = poly(-41.122, 242.6940, -471.0940, 313.9530);
            g422 = poly(-146.407, 841.8800, -1629.014, 1083.4350);
            g520 = poly(-532.114, 3017.977, -5740.032, 3708.2760);
        } else {
            g211 = poly(-72.099, 331.819, -508.738, 266.724);
            g310 = poly(-346.844, 1582.851, -2415.925, 1246.113);
            g322 = poly(-342.585, 1554.908, -2366.899, 1215.972);
            g410 = poly(-1052.797, 4758.686, -7193.992, 3651.957);
            g422 = poly(-3581.690, 16178.110, -24462.770, 12422.520);
            g520 = em > 0.715 ? poly(-5149.66, 29936.92, -54087.36, 31324.56)
                              : poly(1464.74, -4664.75, 3763.64, 0.0);
        }
        if (em < 0.7) {
            g533 = poly(-919.22770, 4988.6100, -9064.7700, 5542.21);
            g521 = poly(-822.71072, 4568.6173, -8491.4146, 5337.524);
            g532 = poly(-853.66600, 4690.2500, -8624.7700, 5341.4);
        } else {
            g533 = poly(-37995.780, 161616.52, -229838.20, 109377.94);
            g521 = poly(-51752.104, 218913.95, -309468.16, 146349.42);
            g532 = poly(-40023.880, 170470.89, -242699.48, 115605.82);
        }
        const double sini2 = sinim * sinim;
        const double f220 = 0.75 * (1.0 + 2.0 * cosim + cosisq);
        const double f221 = 1.5 * sini2;
        const double f321 = 1.875 * sinim * (1.0 - 2.0 * cosim - 3.0 * cosisq);
        const double f322 = -1.875 * sinim * (1.0 + 2.0 * cosim - 3.0 * cosisq);
        const double f441 = 35.0 * sini2 * f220;
        const double f442 = 39.3750 * sini2 * sini2;
        const double f522 = 9.84375 * sinim *
                            (sini2 * (1.0 - 2.0 * cosim - 5.0 * cosisq) +
                             0.33333333 * (-2.0 + 4.0 * cosim + 6.0 * cosisq));
        const double f523 = sinim * (4.92187512 * sini2 * (-2.0 - 4.0 * cosim + 10.0 * cosisq) +
                                     6.56250012 * (1.0 + 2.0 * cosim - 3.0 * cosisq));
        const double f542 = 29.53125 * sinim *
                            (2.0 - 8.0 * cosim + cosisq * (-12.0 + 8.0 * cosim + 10.0 * cosisq));
        const double f543 = 29.53125 * sinim *
                            (-2.0 - 8.0 * cosim + cosisq * (12.0 + 8.0 * cosim - 10.0 * cosisq));
        double temp1 = 3.0 * nm * nm * aonv * aonv;
        double temp = temp1 * 1.7891679e-6;  // root22
        r.d2201 = temp * f220 * g201;
        r.d2211 = temp * f221 * g211;
        temp1 *= aonv;
        temp = temp1 * 3.7393792e-7;  // root32
        r.d3210 = temp * f321 * g310;
        r.d3222 = temp * f322 * g322;
        temp1 *= aonv;
        temp = 2.0 * temp1 * 7.3636953e-9;  // root44
        r.d4410 = temp * f441 * g410;
        r.d4422 = temp * f442 * g422;
        temp1 *= aonv;
        temp = temp1 * 1.1428639e-7;  // root52
        r.d5220 = temp * f522 * g520;
        r.d5232 = temp * f523 * g532;
        temp = 2.0 * temp1 * 2.1765803e-9;  // root54
        r.d5421 = temp * f542 * g521;
        r.d5433 = temp * f543 * g533;
        r.xlamo = std::fmod(r.mo + r.nodeo + r.nodeo - theta - theta, kTwoPi);
        r.xfact = r.mdot + r.dmdt + 2.0 * (r.nodedot + r.dnodt - kRotation) - r.no;
    } else {
        const double g200 = 1.0 + emsq * (-2.5 + 0.8125 * emsq);
        const double g310 = 1.0 + 2.0 * emsq;
        const double g300 = 1.0 + emsq * (-6.0 + 6.60937 * emsq);
        const double f220 = 0.75 * (1.0 + cosim) * (1.0 + cosim);
        const double f311 = 0.9375 * sinim * sinim * (1.0 + 3.0 * cosim) - 0.75 * (1.0 + cosim);
        const double f330 = 1.875 * (1.0 + cosim) * (1.0 + cosim) * (1.0 + cosim);
        const double del1 = 3.0 * nm * nm * aonv * aonv;
        r.del2 = 2.0 * del1 * f220 * g200 * 1.7891679e-6;               // q22
        r.del3 = 3.0 * del1 * f330 * g300 * 2.2123015e-7 * aonv;        // q33
        r.del1 = del1 * f311 * g310 * 2.1460748e-6 * aonv;              // q31
        r.xlamo = std::fmod(r.mo + r.nodeo + r.argpo - theta, kTwoPi);
        r.xfact = r.mdot + in.xpidot - kRotation + r.dmdt + r.domdt + r.dnodt - r.no;
    }
}

struct Mean {
    double e, argp, i, m, node, n;
};

// The secular lunar-solar terms and, for resonant orbits, the integration of the mean longitude in
// steps of 720 minutes.
auto deep_space(const Record& r, double t, Mean a) -> Mean {
    const double theta = std::fmod(r.gsto + t * kRotation, kTwoPi);
    a.e += r.dedt * t;
    a.i += r.didt * t;
    a.argp += r.domdt * t;
    a.node += r.dnodt * t;
    a.m += r.dmdt * t;
    if (r.irez == 0) {
        return a;
    }
    constexpr double kStep = 720.0;
    constexpr double kHalfSquare = 259200.0;
    const double delt = t > 0.0 ? kStep : -kStep;
    double atime = 0.0;
    double xni = r.no;
    double xli = r.xlamo;
    double xndt = 0.0;
    double xldot = 0.0;
    double xnddt = 0.0;
    for (;;) {
        if (r.irez != 2) {
            constexpr double fasx2 = 0.13130908;
            constexpr double fasx4 = 2.8843198;
            constexpr double fasx6 = 0.37448087;
            xndt = r.del1 * std::sin(xli - fasx2) + r.del2 * std::sin(2.0 * (xli - fasx4)) +
                   r.del3 * std::sin(3.0 * (xli - fasx6));
            xldot = xni + r.xfact;
            xnddt = (r.del1 * std::cos(xli - fasx2) + 2.0 * r.del2 * std::cos(2.0 * (xli - fasx4)) +
                     3.0 * r.del3 * std::cos(3.0 * (xli - fasx6))) *
                    xldot;
        } else {
            constexpr double g22 = 5.7686396;
            constexpr double g32 = 0.95240898;
            constexpr double g44 = 1.8014998;
            constexpr double g52 = 1.0508330;
            constexpr double g54 = 4.4108898;
            const double xomi = r.argpo + r.argpdot * atime;
            const double x2omi = xomi + xomi;
            const double x2li = xli + xli;
            xndt = r.d2201 * std::sin(x2omi + xli - g22) + r.d2211 * std::sin(xli - g22) +
                   r.d3210 * std::sin(xomi + xli - g32) + r.d3222 * std::sin(-xomi + xli - g32) +
                   r.d4410 * std::sin(x2omi + x2li - g44) + r.d4422 * std::sin(x2li - g44) +
                   r.d5220 * std::sin(xomi + xli - g52) + r.d5232 * std::sin(-xomi + xli - g52) +
                   r.d5421 * std::sin(xomi + x2li - g54) + r.d5433 * std::sin(-xomi + x2li - g54);
            xldot = xni + r.xfact;
            xnddt = (r.d2201 * std::cos(x2omi + xli - g22) + r.d2211 * std::cos(xli - g22) +
                     r.d3210 * std::cos(xomi + xli - g32) + r.d3222 * std::cos(-xomi + xli - g32) +
                     r.d5220 * std::cos(xomi + xli - g52) + r.d5232 * std::cos(-xomi + xli - g52) +
                     2.0 * (r.d4410 * std::cos(x2omi + x2li - g44) + r.d4422 * std::cos(x2li - g44) +
                            r.d5421 * std::cos(xomi + x2li - g54) + r.d5433 * std::cos(-xomi + x2li - g54))) *
                    xldot;
        }
        if (!(std::abs(t - atime) >= kStep)) {
            break;
        }
        xli += xldot * delt + xndt * kHalfSquare;
        xni += xndt * delt + xnddt * kHalfSquare;
        atime += delt;
    }
    const double ft = t - atime;
    a.n = xni + xndt * ft + xnddt * ft * ft * 0.5;
    const double xl = xli + xldot * ft + xndt * ft * ft * 0.5;
    a.m = r.irez != 1 ? xl - 2.0 * a.node + 2.0 * theta : xl - a.node - a.argp + theta;
    return a;
}

// Lunar-solar geometry at the epoch, in days since 1949 December 31 0h.
auto initialize_deep(Record& r, double epoch, const Resonance& in) -> void {
    const Shape shape{std::sin(r.inclo), std::cos(r.inclo), std::sin(r.argpo), std::cos(r.argpo), r.ecco, r.no};
    const double snodm = std::sin(r.nodeo);
    const double cnodm = std::cos(r.nodeo);
    const double day = epoch + 18261.5;
    const double xnodce = std::fmod(4.5236020 - 9.2422029e-4 * day, kTwoPi);
    const double stem = std::sin(xnodce);
    const double ctem = std::cos(xnodce);
    const double zcosil = 0.91375164 - 0.03568096 * ctem;
    const double zsinil = std::sqrt(1.0 - zcosil * zcosil);
    const double zsinhl = 0.089683511 * stem / zsinil;
    const double zcoshl = std::sqrt(1.0 - zsinhl * zsinhl);
    const double gam = 5.8351514 + 0.0019443680 * day;
    double zx = std::atan2(0.39785416 * stem / zsinil, zcoshl * ctem + 0.91744867 * zsinhl * stem);
    zx = gam + zx - xnodce;
    const Terms solar = body_terms({0.1945905, -0.98088458, 0.91744867, 0.39785416, cnodm, snodm, 2.9864797e-6}, shape);
    const Terms lunar = body_terms({std::cos(zx), std::sin(zx), zcosil, zsinil, zcoshl * cnodm + zsinhl * snodm,
                                    snodm * zcoshl - cnodm * zsinhl, 4.7968065e-7},
                                   shape);
    const double emsq = r.ecco * r.ecco;
    r.lunar = periodic(lunar, emsq, kZel, std::fmod(4.7199672 + 0.22997150 * day - gam, kTwoPi));
    r.solar = periodic(solar, emsq, kZes, std::fmod(6.2565837 + 0.017201977 * day, kTwoPi));
    deep_space_rates(r, solar, lunar, shape, in);
}

struct Constants {
    double mu, radius, j2, j3, j4, xke;
};

auto constants(Sgp4Gravity g) -> Constants {
    if (g == Sgp4Gravity::wgs72_old) {
        return {398600.79964, 6378.135, 0.001082616, -0.00000253881, -0.00000165597, 0.0743669161};
    }
    Constants c = g == Sgp4Gravity::wgs72
                      ? Constants{398600.8, 6378.135, 0.001082616, -0.00000253881, -0.00000165597, 0.0}
                      : Constants{398600.5, 6378.137, 0.00108262998905, -0.00000253215306, -0.00000161098761, 0.0};
    c.xke = 60.0 / std::sqrt(c.radius * c.radius * c.radius / c.mu);
    return c;
}

auto trimmed(std::string_view s) -> std::string_view {
    while (!s.empty() && s.front() == ' ') {
        s.remove_prefix(1);
    }
    while (!s.empty() && s.back() == ' ') {
        s.remove_suffix(1);
    }
    return s;
}

auto number(std::string_view s) -> std::optional<double> {
    s = trimmed(s);
    double sign = 1.0;
    if (!s.empty() && (s.front() == '+' || s.front() == '-')) {
        sign = s.front() == '-' ? -1.0 : 1.0;
        s.remove_prefix(1);
    }
    // At most 15 digits and their power of ten are exact doubles, so the quotient is rounded once.
    double value = 0.0;
    double scale = 1.0;
    int digits = 0;
    bool point = false;
    for (const char c : s) {
        if (c == '.' && !point) {
            point = true;
        } else if (c >= '0' && c <= '9' && digits < 15) {
            value = 10.0 * value + (c - '0');
            scale *= point ? 10.0 : 1.0;
            ++digits;
        } else {
            return std::nullopt;
        }
    }
    if (digits == 0) {
        return std::nullopt;
    }
    return sign * value / scale;
}

// "-11606-4" stands for -0.11606e-4.
auto implied(std::string_view field) -> std::optional<double> {
    const auto mantissa = number("0." + std::string{field.substr(1, 5)});
    const auto exponent = number(field.substr(6, 2));
    if (!mantissa || !exponent) {
        return std::nullopt;
    }
    return (field.front() == '-' ? -*mantissa : *mantissa) * std::pow(10.0, *exponent);
}

auto checksum_holds(std::string_view line) -> bool {
    if (line.size() < 69 || line.at(68) == ' ') {
        return true;
    }
    int sum = 0;
    for (const char c : line.substr(0, 68)) {
        if (c >= '0' && c <= '9') {
            sum += c - '0';
        } else if (c == '-') {
            ++sum;
        }
    }
    return line.at(68) == static_cast<char>('0' + sum % 10);
}

}  // namespace

auto parse_tle(std::string_view line1, std::string_view line2) -> Result<Tle> {
    const auto bad = make_error<Tle>(MathError::domain_error);
    if (line1.size() < 68 || line2.size() < 68 || line1.substr(0, 2) != "1 " || line2.substr(0, 2) != "2 " ||
        line1.substr(2, 5) != line2.substr(2, 5) || !checksum_holds(line1) || !checksum_holds(line2)) {
        return bad;
    }
    const auto year = number(line1.substr(18, 2));
    const auto day = number(line1.substr(20, 12));
    const auto ndot = number(line1.substr(33, 10));
    const auto nddot = implied(line1.substr(44, 8));
    const auto bstar = implied(line1.substr(53, 8));
    const auto inclination = number(line2.substr(8, 8));
    const auto raan = number(line2.substr(17, 8));
    const auto eccentricity = number("0." + std::string{line2.substr(26, 7)});
    const auto argp = number(line2.substr(34, 8));
    const auto anomaly = number(line2.substr(43, 8));
    const auto motion = number(line2.substr(52, 11));
    if (!year || !day || !ndot || !nddot || !bstar || !inclination || !raan || !eccentricity || !argp ||
        !anomaly || !motion || *day < 0.0 || *day >= 367.0 || *motion <= 0.0) {
        return bad;
    }
    constexpr double kDegree = kPi / 180.0;
    const int two = static_cast<int>(*year);
    return Tle{.number = std::string{trimmed(line1.substr(2, 5))},
               .epoch_year = two < 57 ? 2000 + two : 1900 + two,
               .epoch_day = *day,
               .ndot = *ndot,
               .nddot = *nddot,
               .bstar = *bstar,
               .inclination = *inclination * kDegree,
               .raan = *raan * kDegree,
               .eccentricity = *eccentricity,
               .argp = *argp * kDegree,
               .mean_anomaly = *anomaly * kDegree,
               .mean_motion = *motion / (1440.0 / kTwoPi)};
}

auto sgp4_initialize(const Tle& el, Sgp4Gravity gravity, Sgp4Mode mode) -> Result<Sgp4> {
    const std::array values{el.epoch_day, el.bstar, el.inclination, el.raan, el.eccentricity, el.argp,
                            el.mean_anomaly, el.mean_motion};
    if (!std::ranges::all_of(values, [](double x) { return std::isfinite(x); }) || el.epoch_year < 1950 ||
        el.epoch_year > 2099 || !(el.epoch_day >= 0.0) || !(el.epoch_day < 367.0) || !(el.eccentricity >= 0.0) ||
        !(el.eccentricity < 1.0) || !(el.mean_motion >= 4.0e-5) ||
        !(el.mean_motion < 1.0) ||
        !(el.inclination >= 0.0) || !(el.inclination <= kPi + 1e-12) || !(std::abs(el.bstar) <= 100.0) ||
        !(std::abs(el.raan) <= 100.0) || !(std::abs(el.argp) <= 100.0) || !(std::abs(el.mean_anomaly) <= 100.0)) {
        return make_error<Sgp4>(MathError::domain_error);
    }
    // A mean motion below 4e-5 rad/min puts the orbit outside the Earth's sphere of influence,
    // where the model returns numbers that mean nothing.
    const Constants c = constants(gravity);
    Record r;
    r.radius = c.radius;
    r.xke = c.xke;
    r.j2 = c.j2;
    r.j3oj2 = c.j3 / c.j2;
    r.mode = mode;
    r.bstar = el.bstar;
    r.ecco = el.eccentricity;
    r.argpo = el.argp;
    r.inclo = el.inclination;
    r.mo = el.mean_anomaly;
    r.nodeo = el.raan;
    // Days since 1949 December 31 0h.
    const double epoch = (el.epoch_year - 1950) * 365.0 + (el.epoch_year - 1949) / 4 + el.epoch_day;

    // Recover the Brouwer mean motion from the Kozai one.
    const double eccsq = r.ecco * r.ecco;
    const double omeosq = 1.0 - eccsq;
    const double rteosq = std::sqrt(omeosq);
    const double cosio = std::cos(r.inclo);
    const double cosio2 = cosio * cosio;
    const double sinio = std::sin(r.inclo);
    const double d1 = 0.75 * r.j2 * (3.0 * cosio2 - 1.0) / (rteosq * omeosq);
    const double ak = std::pow(r.xke / el.mean_motion, 2.0 / 3.0);
    double del = d1 / (ak * ak);
    const double adel = ak * (1.0 - del * del - del * (1.0 / 3.0 + 134.0 * del * del / 81.0));
    del = d1 / (adel * adel);
    r.no = el.mean_motion / (1.0 + del);
    if (!(r.no > 0.0) || !std::isfinite(r.no)) {
        return make_error<Sgp4>(MathError::undefined_value);
    }
    const double ao = std::pow(r.xke / r.no, 2.0 / 3.0);
    const double po = ao * omeosq;
    const double con42 = 1.0 - 5.0 * cosio2;
    r.con41 = -con42 - cosio2 - cosio2;
    const double posq = po * po;
    const double rp = ao * (1.0 - r.ecco);
    r.gsto = sidereal(epoch, mode);

    r.simple = rp < 220.0 / r.radius + 1.0;
    double sfour = 78.0 / r.radius + 1.0;
    double qzms24 = std::pow((120.0 - 78.0) / r.radius, 4.0);
    const double perige = (rp - 1.0) * r.radius;
    if (perige < 156.0) {
        sfour = perige < 98.0 ? 20.0 : perige - 78.0;
        qzms24 = std::pow((120.0 - sfour) / r.radius, 4.0);
        sfour = sfour / r.radius + 1.0;
    }
    const double pinvsq = 1.0 / posq;
    const double tsi = 1.0 / (ao - sfour);
    r.eta = ao * r.ecco * tsi;
    const double etasq = r.eta * r.eta;
    const double eeta = r.ecco * r.eta;
    const double psisq = std::abs(1.0 - etasq);
    const double coef = qzms24 * std::pow(tsi, 4.0);
    const double coef1 = coef / std::pow(psisq, 3.5);
    const double cc2 = coef1 * r.no *
                       (ao * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq)) +
                        0.375 * r.j2 * tsi / psisq * r.con41 * (8.0 + 3.0 * etasq * (8.0 + etasq)));
    r.cc1 = r.bstar * cc2;
    double cc3 = 0.0;
    if (r.ecco > 1.0e-4) {
        cc3 = -2.0 * coef * tsi * r.j3oj2 * r.no * sinio / r.ecco;
    }
    r.x1mth2 = 1.0 - cosio2;
    r.cc4 = 2.0 * r.no * coef1 * ao * omeosq *
            (r.eta * (2.0 + 0.5 * etasq) + r.ecco * (0.5 + 2.0 * etasq) -
             r.j2 * tsi / (ao * psisq) *
                 (-3.0 * r.con41 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta)) +
                  0.75 * r.x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) * std::cos(2.0 * r.argpo)));
    r.cc5 = 2.0 * coef1 * ao * omeosq * (1.0 + 2.75 * (etasq + eeta) + eeta * etasq);
    const double cosio4 = cosio2 * cosio2;
    const double temp1 = 1.5 * r.j2 * pinvsq * r.no;
    const double temp2 = 0.5 * temp1 * r.j2 * pinvsq;
    const double temp3 = -0.46875 * c.j4 * pinvsq * pinvsq * r.no;
    r.mdot = r.no + 0.5 * temp1 * rteosq * r.con41 +
             0.0625 * temp2 * rteosq * (13.0 - 78.0 * cosio2 + 137.0 * cosio4);
    r.argpdot = -0.5 * temp1 * con42 + 0.0625 * temp2 * (7.0 - 114.0 * cosio2 + 395.0 * cosio4) +
                temp3 * (3.0 - 36.0 * cosio2 + 49.0 * cosio4);
    const double xhdot1 = -temp1 * cosio;
    r.nodedot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * cosio2) + 2.0 * temp3 * (3.0 - 7.0 * cosio2)) * cosio;
    r.omgcof = r.bstar * cc3 * std::cos(r.argpo);
    if (r.ecco > 1.0e-4) {
        r.xmcof = -(2.0 / 3.0) * coef * r.bstar / eeta;
    }
    r.nodecf = 3.5 * omeosq * xhdot1 * r.cc1;
    r.t2cof = 1.5 * r.cc1;
    const double denominator = std::abs(cosio + 1.0) > 1.5e-12 ? 1.0 + cosio : 1.5e-12;
    r.xlcof = -0.25 * r.j3oj2 * sinio * (3.0 + 5.0 * cosio) / denominator;
    r.aycof = -0.5 * r.j3oj2 * sinio;
    const double delmotemp = 1.0 + r.eta * std::cos(r.mo);
    r.delmo = delmotemp * delmotemp * delmotemp;
    r.sinmao = std::sin(r.mo);
    r.x7thm1 = 7.0 * cosio2 - 1.0;

    if (kTwoPi / r.no >= 225.0) {
        r.deep = true;
        r.simple = true;
        initialize_deep(r, epoch, {eccsq, r.argpdot + r.nodedot});
    }
    if (!r.simple) {
        const double cc1sq = r.cc1 * r.cc1;
        r.d2 = 4.0 * ao * tsi * cc1sq;
        const double temp = r.d2 * tsi * r.cc1 / 3.0;
        r.d3 = (17.0 * ao + sfour) * temp;
        r.d4 = 0.5 * temp * ao * tsi * (221.0 * ao + 31.0 * sfour) * r.cc1;
        r.t3cof = r.d2 + 2.0 * cc1sq;
        r.t4cof = 0.25 * (3.0 * r.d3 + r.cc1 * (12.0 * r.d2 + 10.0 * cc1sq));
        r.t5cof = 0.2 * (3.0 * r.d4 + 12.0 * r.cc1 * r.d3 + 6.0 * r.d2 * r.d2 +
                         15.0 * cc1sq * (2.0 * r.d2 + cc1sq));
    }
    const bool deep = r.deep;
    return Sgp4{std::make_shared<const Record>(r), deep};
}

auto sgp4(const Sgp4& satellite, double t) -> Result<State> {
    if (!satellite.record || !(std::abs(t) <= 5.3e7)) {
        return make_error<State>(MathError::domain_error);
    }
    const Record& r = *satellite.record;
    const auto none = make_error<State>(MathError::undefined_value);

    const double xmdf = r.mo + r.mdot * t;
    const double argpdf = r.argpo + r.argpdot * t;
    const double t2 = t * t;
    Mean a{r.ecco, argpdf, r.inclo, xmdf, r.nodeo + r.nodedot * t + r.nodecf * t2, r.no};
    double tempa = 1.0 - r.cc1 * t;
    double tempe = r.bstar * r.cc4 * t;
    double templ = r.t2cof * t2;
    if (!r.simple) {
        const double delmtemp = 1.0 + r.eta * std::cos(xmdf);
        const double temp = r.omgcof * t + r.xmcof * (delmtemp * delmtemp * delmtemp - r.delmo);
        a.m = xmdf + temp;
        a.argp = argpdf - temp;
        const double t3 = t2 * t;
        const double t4 = t3 * t;
        tempa -= r.d2 * t2 + r.d3 * t3 + r.d4 * t4;
        tempe += r.bstar * r.cc5 * (std::sin(a.m) - r.sinmao);
        templ += r.t3cof * t3 + t4 * (r.t4cof + t * r.t5cof);
    }
    if (r.deep) {
        a = deep_space(r, t, a);
    }
    if (!(a.n > 0.0)) {
        return none;
    }
    const double am = std::pow(r.xke / a.n, 2.0 / 3.0) * tempa * tempa;
    const double nm = r.xke / std::pow(am, 1.5);
    double em = a.e - tempe;
    if (!(em < 1.0) || !(em >= -0.001) || !(am > 0.0)) {
        return none;
    }
    em = std::max(em, 1.0e-6);
    const double mm = a.m + r.no * templ;
    const double node = std::fmod(a.node, kTwoPi);
    const double argp = std::fmod(a.argp, kTwoPi);
    const double xlm = std::fmod(mm + a.argp + a.node, kTwoPi);

    Angles p{em, a.i, node, argp, std::fmod(xlm - argp - node, kTwoPi)};
    double aycof = r.aycof;
    double xlcof = r.xlcof;
    double con41 = r.con41;
    double x1mth2 = r.x1mth2;
    double x7thm1 = r.x7thm1;
    if (r.deep) {
        p = add_periodics(r, t, p);
        if (p.i < 0.0) {
            p.i = -p.i;
            p.node += kPi;
            p.argp -= kPi;
        }
        if (!(p.e >= 0.0) || !(p.e <= 1.0)) {
            return none;
        }
    }
    const double sinip = std::sin(p.i);
    const double cosip = std::cos(p.i);
    if (r.deep) {
        aycof = -0.5 * r.j3oj2 * sinip;
        const double denominator = std::abs(cosip + 1.0) > 1.5e-12 ? 1.0 + cosip : 1.5e-12;
        xlcof = -0.25 * r.j3oj2 * sinip * (3.0 + 5.0 * cosip) / denominator;
        const double cosisq = cosip * cosip;
        con41 = 3.0 * cosisq - 1.0;
        x1mth2 = 1.0 - cosisq;
        x7thm1 = 7.0 * cosisq - 1.0;
    }
    // Long-period periodics and Kepler's equation in the nonsingular variables.
    const double axnl = p.e * std::cos(p.argp);
    double temp = 1.0 / (am * (1.0 - p.e * p.e));
    const double aynl = p.e * std::sin(p.argp) + temp * aycof;
    const double xl = p.m + p.argp + p.node + temp * xlcof * axnl;
    const double u = std::fmod(xl - p.node, kTwoPi);
    double eo1 = u;
    double tem5 = 9999.9;
    double sineo1 = 0.0;
    double coseo1 = 0.0;
    for (int k = 1; std::abs(tem5) >= 1.0e-12 && k <= 10; ++k) {
        sineo1 = std::sin(eo1);
        coseo1 = std::cos(eo1);
        tem5 = 1.0 - coseo1 * axnl - sineo1 * aynl;
        tem5 = (u - aynl * coseo1 + axnl * sineo1 - eo1) / tem5;
        tem5 = std::clamp(tem5, -0.95, 0.95);
        eo1 += tem5;
    }
    // Short-period periodics.
    const double ecose = axnl * coseo1 + aynl * sineo1;
    const double esine = axnl * sineo1 - aynl * coseo1;
    const double el2 = axnl * axnl + aynl * aynl;
    const double pl = am * (1.0 - el2);
    if (!(pl >= 0.0)) {
        return none;
    }
    const double rl = am * (1.0 - ecose);
    const double rdotl = std::sqrt(am) * esine / rl;
    const double rvdotl = std::sqrt(pl) / rl;
    const double betal = std::sqrt(1.0 - el2);
    temp = esine / (1.0 + betal);
    const double sinu = am / rl * (sineo1 - aynl - axnl * temp);
    const double cosu = am / rl * (coseo1 - axnl + aynl * temp);
    double su = std::atan2(sinu, cosu);
    const double sin2u = (cosu + cosu) * sinu;
    const double cos2u = 1.0 - 2.0 * sinu * sinu;
    const double temp1 = 0.5 * r.j2 / pl;
    const double temp2 = temp1 / pl;
    const double mrt = rl * (1.0 - 1.5 * temp2 * betal * con41) + 0.5 * temp1 * x1mth2 * cos2u;
    if (!(mrt >= 1.0)) {
        return none;  // decayed
    }
    su -= 0.25 * temp2 * x7thm1 * sin2u;
    const double xnode = p.node + 1.5 * temp2 * cosip * sin2u;
    const double xinc = p.i + 1.5 * temp2 * cosip * sinip * cos2u;
    const double mvt = rdotl - nm * temp1 * x1mth2 * sin2u / r.xke;
    const double rvdot = rvdotl + nm * temp1 * (x1mth2 * cos2u + 1.5 * con41) / r.xke;

    const double sinsu = std::sin(su);
    const double cossu = std::cos(su);
    const double snod = std::sin(xnode);
    const double cnod = std::cos(xnode);
    const double sini = std::sin(xinc);
    const double cosi = std::cos(xinc);
    const double xmx = -snod * cosi;
    const double xmy = cnod * cosi;
    const Vec3 along{xmx * sinsu + cnod * cossu, xmy * sinsu + snod * cossu, sini * sinsu};
    const Vec3 across{xmx * cossu - cnod * sinsu, xmy * cossu - snod * sinsu, sini * cossu};
    const double length = mrt * r.radius;
    const double speed = r.radius * r.xke / 60.0;
    State out;
    for (std::size_t i = 0; i < 3; ++i) {
        out.r.at(i) = length * along.at(i);
        out.v.at(i) = speed * (mvt * along.at(i) + rvdot * across.at(i));
        if (!std::isfinite(out.r.at(i)) || !std::isfinite(out.v.at(i))) {
            return make_error<State>(MathError::overflow);
        }
    }
    return out;
}

}  // namespace nimblecas::astro
