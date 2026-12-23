// NimbleCAS units of measurement: the rows of the standard table.
//
// Every row is defined by rows above it, with the exact numbers of the sources named in the interface. A definition that is a measured
// constant is found under the name of that constant (R_inf, alpha, A_e, A_p, A_n, G_N).
// @author Olumuyiwa Oluwasanmi

module nimblecas.units;

import std;

namespace nimblecas::units {
namespace {

using enum UnitGroup;
constexpr auto kNone = UnitPrefixes::none;
constexpr auto kTen = UnitPrefixes::decimal;
constexpr auto kData = UnitPrefixes::data;

constexpr std::array kPrefixRows{
    PrefixRow{"q", 10, -30, false, false}, PrefixRow{"r", 10, -27, false, false}, PrefixRow{"y", 10, -24, false, false}, PrefixRow{"z", 10, -21, false, false},
    PrefixRow{"a", 10, -18, false, false}, PrefixRow{"f", 10, -15, false, false}, PrefixRow{"p", 10, -12, false, false}, PrefixRow{"n", 10, -9, false, false},
    PrefixRow{"u", 10, -6, false, false},  PrefixRow{"m", 10, -3, false, false},  PrefixRow{"c", 10, -2, false, false},  PrefixRow{"da", 10, 1, false, false},
    PrefixRow{"d", 10, -1, false, false},  PrefixRow{"h", 10, 2, false, false},   PrefixRow{"k", 10, 3, true, false},    PrefixRow{"M", 10, 6, true, false},
    PrefixRow{"G", 10, 9, true, false},    PrefixRow{"T", 10, 12, true, false},   PrefixRow{"P", 10, 15, true, false},   PrefixRow{"E", 10, 18, true, false},
    PrefixRow{"Z", 10, 21, true, false},   PrefixRow{"Y", 10, 24, true, false},   PrefixRow{"R", 10, 27, true, false},   PrefixRow{"Q", 10, 30, true, false},
    PrefixRow{"Ki", 1024, 1, true, true},  PrefixRow{"Mi", 1024, 2, true, true},  PrefixRow{"Gi", 1024, 3, true, true},  PrefixRow{"Ti", 1024, 4, true, true},
    PrefixRow{"Pi", 1024, 5, true, true},  PrefixRow{"Ei", 1024, 6, true, true},  PrefixRow{"Zi", 1024, 7, true, true},  PrefixRow{"Yi", 1024, 8, true, true},
};

constexpr std::array kRows{
    // Pure numbers.
    UnitRow{"percent", "1/100", kNone, ratio}, UnitRow{"permille", "1/1000", kNone, ratio}, UnitRow{"ppm", "1e-6", kNone, ratio}, UnitRow{"ppb", "1e-9", kNone, ratio}, UnitRow{"ppt", "1e-12", kNone, ratio},

    // The SI: g is a thousandth of the base unit kg, the other base units are made by the table itself.
    UnitRow{"rad", "1", kTen, si}, UnitRow{"sr", "1", kTen, si}, UnitRow{"Hz", "s^-1", kTen, si}, UnitRow{"N", "kg m s^-2", kTen, si}, UnitRow{"Pa", "N m^-2", kTen, si}, UnitRow{"J", "N m", kTen, si},
    UnitRow{"W", "J s^-1", kTen, si}, UnitRow{"C", "A s", kTen, si}, UnitRow{"V", "W A^-1", kTen, si}, UnitRow{"F", "C V^-1", kTen, si}, UnitRow{"ohm", "V A^-1", kTen, si}, UnitRow{"S", "A V^-1", kTen, si},
    UnitRow{"Wb", "V s", kTen, si}, UnitRow{"T", "Wb m^-2", kTen, si}, UnitRow{"H", "Wb A^-1", kTen, si}, UnitRow{"lm", "cd sr", kTen, si}, UnitRow{"lx", "lm m^-2", kTen, si}, UnitRow{"Bq", "s^-1", kTen, si},
    UnitRow{"Gy", "J kg^-1", kTen, si}, UnitRow{"Sv", "J kg^-1", kTen, si}, UnitRow{"kat", "mol s^-1", kTen, si},

    // Accepted for use with the SI.
    UnitRow{"L", "1e-3 m^3", kTen, accepted}, UnitRow{"l", "1e-3 m^3", kTen, accepted}, UnitRow{"t", "1000 kg", kTen, accepted}, UnitRow{"bar", "1e5 Pa", kTen, accepted}, UnitRow{"eV", "1.602176634e-19 J", kTen, accepted},
    UnitRow{"min", "60 s", kNone, accepted}, UnitRow{"h", "60 min", kNone, accepted}, UnitRow{"d", "24 h", kNone, accepted}, UnitRow{"wk", "7 d", kNone, accepted}, UnitRow{"au", "149597870700 m", kNone, accepted},
    UnitRow{"are", "100 m^2", kNone, accepted}, UnitRow{"ha", "1e4 m^2", kNone, accepted}, UnitRow{"deg", "1/180 pi", kNone, accepted}, UnitRow{"arcmin", "1/60 deg", kNone, accepted},
    UnitRow{"arcsec", "1/60 arcmin", kTen, accepted},

    // Temperatures.
    UnitRow{"degC", "1 K", kNone, temperature, "273.15"}, UnitRow{"degF", "5/9 K", kNone, temperature, "45967/180"}, UnitRow{"degRe", "5/4 K", kNone, temperature, "273.15"}, UnitRow{"degR", "5/9 K", kNone, temperature},
    UnitRow{"deltaC", "1 K", kNone, temperature}, UnitRow{"deltaF", "5/9 K", kNone, temperature},

    // Constants with exact values, and those that follow from the measured ones.
    UnitRow{"c_light", "299792458 m s^-1", kNone, constant}, UnitRow{"h_P", "6.62607015e-34 J s", kNone, constant}, UnitRow{"h_bar", "1/2 h_P pi^-1", kNone, constant}, UnitRow{"q_e", "1.602176634e-19 C", kNone, constant},
    UnitRow{"k_B", "1.380649e-23 J K^-1", kNone, constant}, UnitRow{"N_A", "6.02214076e23 mol^-1", kNone, constant}, UnitRow{"K_cd", "683 lm W^-1", kNone, constant}, UnitRow{"g_n", "9.80665 m s^-2", kNone, constant},
    UnitRow{"R_gas", "N_A k_B", kNone, constant}, UnitRow{"F_far", "N_A q_e", kNone, constant}, UnitRow{"sigma_SB", "2/15 pi^5 k_B^4 h_P^-3 c_light^-2", kNone, constant},
    UnitRow{"eps_vac", "1/2 q_e^2 alpha^-1 h_P^-1 c_light^-1", kNone, constant}, UnitRow{"mu_vac", "2 alpha h_P q_e^-2 c_light^-1", kNone, constant},
    UnitRow{"m_e", "2 h_P R_inf c_light^-1 alpha^-2", kNone, atomic}, UnitRow{"m_u", "m_e A_e^-1", kNone, atomic}, UnitRow{"m_p", "A_p m_u", kNone, atomic}, UnitRow{"m_n", "A_n m_u", kNone, atomic},
    UnitRow{"Da", "m_u", kTen, accepted}, UnitRow{"mu_B", "1/2 q_e h_bar m_e^-1", kNone, atomic}, UnitRow{"mu_N", "1/2 q_e h_bar m_p^-1", kNone, atomic},

    // Hartree's atomic units.
    UnitRow{"bohr", "1/4 alpha pi^-1 R_inf^-1", kNone, atomic}, UnitRow{"hartree", "2 h_P c_light R_inf", kNone, atomic}, UnitRow{"rydberg", "h_P c_light R_inf", kNone, atomic}, UnitRow{"t_au", "h_bar hartree^-1", kNone, atomic},

    // Planck's units.
    UnitRow{"l_P", "h_bar^(1/2) G_N^(1/2) c_light^(-3/2)", kNone, natural}, UnitRow{"t_P", "l_P c_light^-1", kNone, natural}, UnitRow{"m_P", "h_bar^(1/2) c_light^(1/2) G_N^(-1/2)", kNone, natural},
    UnitRow{"T_P", "m_P c_light^2 k_B^-1", kNone, natural}, UnitRow{"q_P", "q_e alpha^(-1/2)", kNone, natural},

    // Centimetre, gram, second.
    UnitRow{"dyn", "1e-5 N", kNone, cgs}, UnitRow{"erg", "1e-7 J", kNone, cgs}, UnitRow{"Ba", "0.1 Pa", kNone, cgs}, UnitRow{"P", "0.1 Pa s", kTen, cgs}, UnitRow{"St", "1e-4 m^2 s^-1", kTen, cgs},
    UnitRow{"Gal", "0.01 m s^-2", kTen, cgs}, UnitRow{"kayser", "100 m^-1", kNone, cgs}, UnitRow{"G", "1e-4 T", kTen, cgs}, UnitRow{"Mx", "1e-8 Wb", kNone, cgs}, UnitRow{"Oe", "250 pi^-1 A m^-1", kTen, cgs},
    UnitRow{"gilbert", "5/2 pi^-1 A", kNone, cgs}, UnitRow{"phot", "1e4 lx", kNone, cgs}, UnitRow{"stilb", "1e4 cd m^-2", kNone, cgs}, UnitRow{"lambert", "1e4 pi^-1 cd m^-2", kNone, cgs},
    UnitRow{"nit", "cd m^-2", kNone, cgs}, UnitRow{"apostilb", "pi^-1 cd m^-2", kNone, cgs}, UnitRow{"abA", "10 A", kNone, cgs}, UnitRow{"biot", "10 A", kNone, cgs}, UnitRow{"abC", "10 C", kNone, cgs},
    UnitRow{"abV", "1e-8 V", kNone, cgs}, UnitRow{"abohm", "1e-9 ohm", kNone, cgs}, UnitRow{"abF", "1e9 F", kNone, cgs}, UnitRow{"abH", "1e-9 H", kNone, cgs},
    UnitRow{"statC", "1/2997924580 C", kNone, cgs}, UnitRow{"franklin", "statC", kNone, cgs}, UnitRow{"statA", "statC s^-1", kNone, cgs}, UnitRow{"statV", "299.792458 V", kNone, cgs},
    UnitRow{"statohm", "statV statA^-1", kNone, cgs}, UnitRow{"statF", "statC statV^-1", kNone, cgs}, UnitRow{"statH", "statV s statA^-1", kNone, cgs}, UnitRow{"D", "1e-20 statC m", kNone, cgs},
    UnitRow{"Ci", "3.7e10 Bq", kTen, cgs}, UnitRow{"R", "2.58e-4 C kg^-1", kTen, cgs}, UnitRow{"rd", "0.01 Gy", kNone, cgs}, UnitRow{"rem", "0.01 Sv", kTen, cgs}, UnitRow{"langley", "41840 J m^-2", kNone, cgs},

    // Technical, and others outside of the SI.
    UnitRow{"angstrom", "1e-10 m", kNone, technical}, UnitRow{"fermi", "1e-15 m", kNone, technical}, UnitRow{"micron", "1e-6 m", kNone, technical}, UnitRow{"barn", "1e-28 m^2", kTen, technical},
    UnitRow{"kgf", "9.80665 N", kNone, technical}, UnitRow{"atm", "101325 Pa", kNone, technical}, UnitRow{"torr", "1/760 atm", kTen, technical}, UnitRow{"mmHg", "133.322387415 Pa", kNone, technical},
    UnitRow{"mmAq", "9.80665 Pa", kNone, technical}, UnitRow{"cal", "4.184 J", kTen, technical}, UnitRow{"calIT", "4.1868 J", kTen, technical}, UnitRow{"Wh", "3600 J", kTen, technical}, UnitRow{"Ah", "3600 C", kTen, technical},
    UnitRow{"ton_TNT", "4.184e9 J", kNone, technical}, UnitRow{"hp_metric", "75 kgf m s^-1", kNone, technical}, UnitRow{"hp_electric", "746 W", kNone, technical}, UnitRow{"carat", "0.2 g", kNone, technical},
    UnitRow{"quintal", "100 kg", kNone, technical}, UnitRow{"tex", "1e-6 kg m^-1", kTen, technical}, UnitRow{"denier", "1/9 tex", kNone, technical}, UnitRow{"darcy", "0.01 P cm^2 atm^-1 s^-1", kTen, technical},
    UnitRow{"sverdrup", "1e6 m^3 s^-1", kNone, technical}, UnitRow{"shake", "1e-8 s", kNone, technical}, UnitRow{"fortnight", "14 d", kNone, technical},
    UnitRow{"turn", "2 pi", kNone, technical}, UnitRow{"rev", "2 pi", kNone, technical}, UnitRow{"rpm", "rev min^-1", kNone, technical}, UnitRow{"gon", "1/200 pi", kNone, technical},
    UnitRow{"mil_NATO", "1/3200 pi", kNone, technical}, UnitRow{"sqdeg", "deg^2", kNone, technical}, UnitRow{"nmi", "1852 m", kNone, technical}, UnitRow{"knot", "nmi h^-1", kNone, technical}, UnitRow{"kn", "nmi h^-1", kNone, technical},

    // Common to the United States and the United Kingdom.
    UnitRow{"in", "0.0254 m", kNone, customary}, UnitRow{"mil", "1/1000 in", kNone, customary}, UnitRow{"point", "1/72 in", kNone, customary}, UnitRow{"pica", "1/6 in", kNone, customary},
    UnitRow{"hand", "4 in", kNone, customary}, UnitRow{"ft", "12 in", kNone, customary}, UnitRow{"yd", "3 ft", kNone, customary}, UnitRow{"fathom", "6 ft", kNone, customary}, UnitRow{"link", "0.66 ft", kNone, customary},
    UnitRow{"rod", "16.5 ft", kNone, customary}, UnitRow{"chain", "66 ft", kNone, customary}, UnitRow{"furlong", "660 ft", kNone, customary}, UnitRow{"mi", "5280 ft", kNone, customary},
    UnitRow{"league", "3 mi", kNone, customary}, UnitRow{"acre", "43560 ft^2", kNone, customary}, UnitRow{"mph", "mi h^-1", kNone, customary},
    UnitRow{"lb", "0.45359237 kg", kNone, customary}, UnitRow{"oz", "1/16 lb", kNone, customary}, UnitRow{"dram", "1/256 lb", kNone, customary}, UnitRow{"gr", "1/7000 lb", kNone, customary},
    UnitRow{"stone", "14 lb", kNone, customary}, UnitRow{"ozt", "480 gr", kNone, customary}, UnitRow{"lbt", "5760 gr", kNone, customary}, UnitRow{"dwt", "24 gr", kNone, customary},
    UnitRow{"lbf", "lb g_n", kNone, customary}, UnitRow{"ozf", "1/16 lbf", kNone, customary}, UnitRow{"kip", "1000 lbf", kNone, customary}, UnitRow{"pdl", "lb ft s^-2", kNone, customary},
    UnitRow{"slug", "lbf s^2 ft^-1", kNone, customary}, UnitRow{"psi", "lbf in^-2", kNone, customary}, UnitRow{"ksi", "1000 psi", kNone, customary}, UnitRow{"inHg", "25.4 mmHg", kNone, customary},
    UnitRow{"inAq", "25.4 mmAq", kNone, customary}, UnitRow{"BTU", "1055.05585262 J", kNone, customary}, UnitRow{"BTU_th", "4184 J kg^-1 K^-1 lb degR", kNone, customary}, UnitRow{"therm", "1e5 BTU", kNone, customary},
    UnitRow{"quad", "1e15 BTU", kNone, customary}, UnitRow{"hp", "550 ft lbf s^-1", kNone, customary}, UnitRow{"ton_ref", "12000 BTU h^-1", kNone, customary},

    // The United States: liquid and dry measures, the short ton, the foot of the survey.
    UnitRow{"gal", "231 in^3", kNone, us}, UnitRow{"quart", "1/4 gal", kNone, us}, UnitRow{"pint", "1/8 gal", kNone, us}, UnitRow{"cup", "1/16 gal", kNone, us}, UnitRow{"gill", "1/32 gal", kNone, us},
    UnitRow{"floz", "1/128 gal", kNone, us}, UnitRow{"tbsp", "1/2 floz", kNone, us}, UnitRow{"tsp", "1/6 floz", kNone, us}, UnitRow{"fldr", "1/8 floz", kNone, us}, UnitRow{"minim", "1/480 floz", kNone, us},
    UnitRow{"bbl", "42 gal", kNone, us}, UnitRow{"bushel", "2150.42 in^3", kNone, us}, UnitRow{"peck", "1/4 bushel", kNone, us}, UnitRow{"dry_quart", "1/32 bushel", kNone, us}, UnitRow{"dry_pint", "1/64 bushel", kNone, us},
    UnitRow{"cwt", "100 lb", kNone, us}, UnitRow{"ton", "2000 lb", kNone, us}, UnitRow{"ft_US", "1200/3937 m", kNone, us}, UnitRow{"mi_US", "5280 ft_US", kNone, us}, UnitRow{"acre_ft", "acre ft", kNone, us},

    // Imperial: the gallon of 1985, the long ton.
    UnitRow{"gal_UK", "4.54609 L", kNone, imperial}, UnitRow{"quart_UK", "1/4 gal_UK", kNone, imperial}, UnitRow{"pint_UK", "1/8 gal_UK", kNone, imperial}, UnitRow{"gill_UK", "1/32 gal_UK", kNone, imperial},
    UnitRow{"floz_UK", "1/160 gal_UK", kNone, imperial}, UnitRow{"bushel_UK", "8 gal_UK", kNone, imperial}, UnitRow{"cwt_UK", "112 lb", kNone, imperial}, UnitRow{"ton_UK", "2240 lb", kNone, imperial},

    // Astronomy: the Julian year, the nominal values of the IAU.
    UnitRow{"yr", "365.25 d", kTen, astronomical}, UnitRow{"century", "36525 d", kNone, astronomical}, UnitRow{"ly", "c_light yr", kTen, astronomical}, UnitRow{"pc", "648000 pi^-1 au", kTen, astronomical},
    UnitRow{"Jy", "1e-26 W m^-2 Hz^-1", kTen, astronomical}, UnitRow{"GM_sun", "1.3271244e20 m^3 s^-2", kNone, astronomical}, UnitRow{"GM_earth", "3.986004e14 m^3 s^-2", kNone, astronomical},
    UnitRow{"GM_jup", "1.2668653e17 m^3 s^-2", kNone, astronomical}, UnitRow{"M_sun", "GM_sun G_N^-1", kNone, astronomical}, UnitRow{"M_earth", "GM_earth G_N^-1", kNone, astronomical},
    UnitRow{"M_jup", "GM_jup G_N^-1", kNone, astronomical}, UnitRow{"R_sun", "6.957e8 m", kNone, astronomical}, UnitRow{"R_earth", "6.3781e6 m", kNone, astronomical}, UnitRow{"R_jup", "7.1492e7 m", kNone, astronomical},
    UnitRow{"L_sun", "3.828e26 W", kNone, astronomical}, UnitRow{"S_sun", "1361 W m^-2", kNone, astronomical}, UnitRow{"T_sun", "5772 K", kNone, astronomical},

    // Data.
    UnitRow{"byte", "8 bit", kData, information}, UnitRow{"B", "8 bit", kData, information},
};

constexpr auto kCodes = std::to_array<std::string_view>({
    "AED", "AFN", "ALL", "AMD", "AOA", "ARS", "AUD", "AWG", "AZN", "BAM", "BBD", "BDT", "BHD", "BIF", "BMD", "BND", "BOB", "BRL", "BSD", "BTN", "BWP", "BYN", "BZD", "CAD", "CDF", "CHF",
    "CLP", "CNY", "COP", "CRC", "CUP", "CVE", "CZK", "DJF", "DKK", "DOP", "DZD", "EGP", "ERN", "ETB", "EUR", "FJD", "FKP", "GBP", "GEL", "GHS", "GIP", "GMD", "GNF", "GTQ", "GYD", "HKD",
    "HNL", "HTG", "HUF", "IDR", "ILS", "INR", "IQD", "IRR", "ISK", "JMD", "JOD", "JPY", "KES", "KGS", "KHR", "KMF", "KPW", "KRW", "KWD", "KYD", "KZT", "LAK", "LBP", "LKR", "LRD", "LSL",
    "LYD", "MAD", "MDL", "MGA", "MKD", "MMK", "MNT", "MOP", "MRU", "MUR", "MVR", "MWK", "MXN", "MYR", "MZN", "NAD", "NGN", "NIO", "NOK", "NPR", "NZD", "OMR", "PAB", "PEN", "PGK", "PHP",
    "PKR", "PLN", "PYG", "QAR", "RON", "RSD", "RUB", "RWF", "SAR", "SBD", "SCR", "SDG", "SEK", "SGD", "SHP", "SLE", "SOS", "SRD", "SSP", "STN", "SYP", "SZL", "THB", "TJS", "TMT", "TND",
    "TOP", "TRY", "TTD", "TWD", "TZS", "UAH", "UGX", "USD", "UYU", "UZS", "VED", "VES", "VND", "VUV", "WST", "XAF", "XCD", "XCG", "XOF", "XPF", "YER", "ZAR", "ZMW", "ZWG", "SVC",
});

}  // namespace

auto standard_rows() -> std::span<const UnitRow> { return kRows; }
auto currency_codes() -> std::span<const std::string_view> { return kCodes; }
auto prefix_rows() -> std::span<const PrefixRow> { return kPrefixRows; }

}  // namespace nimblecas::units
