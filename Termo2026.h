#pragma once
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <functional>
#include <string>
#include <utility>
#include <tuple>



namespace thermo {

    static constexpr long double RbarL = 0.08314462618L; // bar*L/(mol*K)

    static constexpr long double PI = 3.141592653589793238462643383279502884L;


    enum class EOSKind { SRK, PR };
    enum class Phase { Liquid, Vapor };
    enum class RootSelectMode {
        ByPhaseZ,
        GibbsFallback,
        ByGibbs,
        ByQ,
        QFallback
    };


    inline long double sqr(long double x) { return x * x; }

    struct FlashOptions {
        int max_outer_iter = 100;
        int max_inner_iter = 60;
        long double tolK = 1e-10L;   // max |ln(Knew/Kold)|
        long double tolRR = 1e-14L;   // RR residual
        long double damp_lnK = 0.5L;   // damping em lnK (0..1)
    };

    struct PhaseState {
        long double Z = std::numeric_limits<long double>::quiet_NaN();
        std::vector<long double> phi; // fugacity coefficients
    };

    struct FlashResult {
        bool twoPhase = false;
        long double beta = 0.0L;               // fração vapor (0..1)
        std::vector<long double> x, y;         // composições L e V
        PhaseState L, V;
    };

    // ---------- estruturas do usuário (forward) ----------
    struct CritParamsA { long double Tfp, Tb, Tc, Pc, Vc, Zc, omega; };
    struct FormParamsD { long double dHf0, dGf0; };
    struct CpParamsC { long double a0, a1, a2, a3, a4, Tmin, Tmax; };

    struct ComponentPoling {
        std::string name;
        std::string formula;
        CritParamsA A;
        FormParamsD D;
        CpParamsC   C;
    };

    inline const std::vector<ComponentPoling>& defaultComponents()
    {
        static const std::vector<ComponentPoling> comps = {
            // ---------------------------------------------------------------------
            // // Tfp, Tb são opcionais para EOS, mas mantidos no padrão Poling
            //double Tfp;   // K  - ponto de fusão
            //double Tb;    // K  - ponto de ebulição normal
            //double Tc;    // K  - temperatura crítica
            //double Pc;    // bar - pressão crítica
            //double Vc;    // cm^3/mol - volume crítico
            //double Zc;    // - fator crítico
            //double omega; // - fator acêntrico

            // CH4 - methane
            // A (tabela crítica) linha 26:
            // Tc=190.56 K, Pc=45.99 bar, Vc=98.60 cm3/mol, Zc=0.286, ω=0.011
            // D (tabela de formação):
            // ΔHf° = -74.52 kJ/mol, ΔGf° = -50.45 kJ/mol
            // C (Cp/R, tabela C, 50-1000 K):
            // 4.568  -8.975  3.631  -3.407  1.091
            {
                "methane", "CH4",
                { 90.69, 111.66, 190.56, 45.99, 98.60, 0.286, 0.011 }, // A
                { -74.52, -50.45 },                                    // D
                { 4.568,
                 -8.975e-3,
                  3.631e-5,
                 -3.407e-8,
                  1.091e-11,
                  50.0, 1000.0 }                                      // C
            },

            // ---------------------------------------------------------------------
            // CO2 - carbon dioxide
            // A (linha 31): Tc=304.12 K, Pc=73.74 bar, Vc=94.07 cm3/mol, Zc=0.274, ω=0.225
            // D: ΔHf°=-393.51, ΔGf°=-394.38 kJ/mol
            // C (50-1000 K): 3.259  1.356  1.502  -2.374  1.056
            {
                "carbon dioxide", "CO2",
                { 216.58, 304.12, 304.12, 73.74, 94.07, 0.274, 0.225 },
                { -393.51, -394.38 },
                { 3.259,
                  1.356e-3,
                  1.502e-5,
                 -2.374e-8,
                  1.056e-11,
                  50.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // H2S - hydrogen sulfide
            // A (linha 441): Tc=373.40 K, Pc=89.63 bar, Vc=98.00 cm3/mol, Zc=0.283, ω=0.090
            // D: ΔHf°=-20.63, ΔGf°=-33.43 kJ/mol
            // C (50-1000 K): 4.266  -3.438  1.319  -1.331  0.488
            {
                "hydrogen sulfide", "H2S",
                { 187.62, 212.84, 373.40, 89.63, 98.00, 0.283, 0.090 },
                { -20.63, -33.43 },
                { 4.266,
                 -3.438e-3,
                  1.319e-5,
                 -1.331e-8,
                  0.488e-11,
                  50.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // H2O - water
            // A (linha 440): Tc=647.14 K, Pc=220.64 bar, Vc=55.95 cm3/mol, Zc=0.229, ω=0.344
            // D: ΔHf°=-241.81, ΔGf°=-228.42 kJ/mol
            // C (50-1000 K): 4.395  -4.186  1.405  -1.564  0.632
            {
                "water", "H2O",
                { 273.15, 373.15, 647.14, 220.64, 55.95, 0.229, 0.344 },
                { -241.81, -228.42 },
                { 4.395,
                 -4.186e-3,
                  1.405e-5,
                 -1.564e-8,
                  0.632e-11,
                  50.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // H2 - hydrogen
            // A (linha 438): Tc=32.98 K, Pc=12.93 bar, Vc=64.20 cm3/mol, Zc=0.303, ω≈-0.217 (na tabela colada)
            // D: ΔHf°=0, ΔGf°=0 (estado padrão do elemento)
            // C (50-1000 K): 2.883  3.681  -0.772  0.692  -0.213
            {
                "hydrogen", "H2",
                { 13.83, 20.27, 32.98, 12.93, 64.20, 0.303, -0.217 },
                { 0.0, 0.0 },
                { 2.883,
                  3.681e-3,
                 -0.772e-5,
                  0.692e-8,
                 -0.213e-11,
                  50.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // C2H6 - ethane
            // A (linha 65): Tc=305.32 K, Pc=48.72 bar, Vc=145.50 cm3/mol, Zc=0.279, ω=0.099
            // D: ΔHf°=-83.82, ΔGf°=-31.86 kJ/mol
            // C (50-1000 K): 4.178  -4.427  5.660  -6.651  2.487
            {
                "ethane", "C2H6",
                { 90.35, 184.55, 305.32, 48.72, 145.50, 0.279, 0.099 },
                { -83.82, -31.86 },
                { 4.178,
                 -4.427e-3,
                  5.660e-5,
                 -6.651e-8,
                  2.487e-11,
                  50.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // C3H8 - propane
            // A (linha 95): Tc=369.83 K, Pc=42.48 bar, Vc=200.0 cm3/mol, Zc=0.276, ω=0.152
            // D: ΔHf°=-104.68, ΔGf°=-24.29 kJ/mol
            // C (50-1000 K): 3.847  5.131  6.011  -7.893  3.079
            {
                "propane", "C3H8",
                { 91.45, 231.02, 369.83, 42.48, 200.0, 0.276, 0.152 },
                { -104.68, -24.29 },
                { 3.847,
                  5.131e-3,
                  6.011e-5,
                 -7.893e-8,
                  3.079e-11,
                  50.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-butane (C4H10) - linha 127
            // A: Tc=425.12 K, Pc=37.96 bar, Vc=255 cm3/mol, Zc=0.274, ω=0.200
            // D: ΔHf°=-125.79, ΔGf°=-16.57 kJ/mol
            // C (200-1000 K): 5.547  5.536  8.057  -10.571  4.134
            {
                "n-butane", "C4H10",
                { 134.79, 272.66, 425.12, 37.96, 255.0, 0.274, 0.200 },
                { -125.79, -16.57 },
                { 5.547,
                  5.536e-3,
                  8.057e-5,
                 -10.571e-8,
                  4.134e-11,
                  200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-pentane (C5H12) - linha 166
            // A: Tc=469.70 K, Pc=33.70 bar, Vc=311 cm3/mol, Zc=0.268, ω=0.252
            // D: ΔHf°=-146.76, ΔGf°=-8.65 kJ/mol
            // C (200-1000 K): 7.554  -0.368  11.846  -14.939  5.753
            {
                "n-pentane", "C5H12",
                { 143.43, 309.22, 469.70, 33.70, 311.0, 0.268, 0.252 },
                { -146.76, -8.65 },
                { 7.554,
                 -0.368e-3,
                  11.846e-5,
                 -14.939e-8,
                  5.753e-11,
                  200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-hexane (C6H14) - linha 216
            {
                "n-hexane", "C6H14",
                { 177.83, 341.88, 507.6, 30.25, 371.0, 0.266, 0.301 }, // Tc/Pc/Vc/Zc/ω típicos do Poling
                { -166.92, 0.15 }, // D (da sua tabela)
                { 8.831,
                 -0.166e-3,
                  14.302e-5,
                 -18.314e-8,
                  7.124e-11,
                  200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-heptane (C7H16) - linha 259
            {
                "n-heptane", "C7H16",
                { 182.59, 371.57, 540.20, 27.40, 428.0, 0.261, 0.350 },
                { -187.80, 8.20 },
                { 9.634,
                  4.156e-3,
                  15.494e-5,
                 -20.066e-8,
                  7.770e-11,
                  200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-octane (C8H18) - linha 296
            {
                "n-octane", "C8H18",
                { 216.39, 398.82, 568.70, 24.90, 492.0, 0.259, 0.399 },
                { -208.75, 16.27 },
                { 10.824,
                   4.983e-3,
                   17.751e-5,
                  -23.137e-8,
                   8.980e-11,
                   200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-nonane (C9H20) - linha 334 (D com sinais corrompidos, então MARCO como NaN)
            {
                "n-nonane", "C9H20",
                { 219.66, 423.97, 594.60, 22.90, 555.0, 0.257, 0.445 },
                { std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::quiet_NaN() },
                { 12.152,
                   4.575e-3,
                   20.416e-5,
                  -26.777e-8,
                   10.465e-11,
                   200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // n-decane (C10H22) - linha 360 (mesmo problema de sinais em D)
            {
                "n-decane", "C10H22",
                { 249.53, 447.25, 617.70, 21.30, 617.0, 0.247, 0.490 }, // Tc, Pc etc padrão Poling
                { std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::quiet_NaN() },
                { 13.467,
                   4.139e-3,
                   23.127e-5,
                  -30.477e-8,
                   11.970e-11,
                   200.0, 1000.0 }
            },

            // ---------------------------------------------------------------------
            // N2 - nitrogen (não apareceu completo na tabela colada, uso o padrão Poling)
            {
                "nitrogen", "N2",
                // valores típicos: Tc=126.19 K, Pc=33.98 bar, Vc~89.2, Zc~0.289, ω~0.037
                { 63.15, 77.35, 126.19, 33.98, 89.2, 0.289, 0.037 },
                { 0.0, 0.0 }, // elemento na forma padrão
                // Tabela C: 3.539  -0.261  0.007  0.157  -0.099
                { 3.539,
                 -0.261e-3,
                  0.007e-5,
                  0.157e-8,
                 -0.099e-11,
                  50.0, 1000.0 }
            }
        };

        return comps;
    }


    class ComponentLibrary {
    public:
        ComponentLibrary()
            : all_(defaultComponents()) // copia o "bancão" de componentes padrão
        {
        }

        // Procura índice por nome OU fórmula (ex: "ethane" ou "C2H6")
        int findIndex(const std::string& key) const {
            for (std::size_t i = 0; i < all_.size(); ++i) {
                if (all_[i].name == key || all_[i].formula == key) {
                    return static_cast<int>(i);
                }
            }
            return -1;
        }

        // Retorna uma referência para o componente (ou lança exceção se não achar)
        const ComponentPoling& get(const std::string& key) const {
            int idx = findIndex(key);
            if (idx < 0) {
                throw std::runtime_error(
                    "ComponentLibrary::get: componente nao encontrado: " + key
                );
            }
            return all_[static_cast<std::size_t>(idx)];
        }

        // Monta vetor de componentes a partir de lista de nomes/fórmulas
        std::vector<ComponentPoling>
            subset(const std::vector<std::string>& keys) const {
            std::vector<ComponentPoling> v;
            v.reserve(keys.size());
            for (const auto& k : keys) {
                v.push_back(get(k));
            }
            return v;
        }

        // Versão com initializer_list para usar { "C2H6", "C3H8" }
        std::vector<ComponentPoling>
            subset(std::initializer_list<std::string> keys) const {
            std::vector<std::string> tmp(keys.begin(), keys.end());
            return subset(tmp);
        }

        const std::vector<ComponentPoling>& all() const { return all_; }

    private:
        std::vector<ComponentPoling> all_;
    };

    // =====================================================
    // 1) Solver de cúbica (raízes reais) p/ Z
    // =====================================================
    inline std::vector<long double> solveCubicReal(long double a2, long double a1, long double a0)
    {
        // Z^3 + a2 Z^2 + a1 Z + a0 = 0
        // Depressed: z = y - a2/3 => y^3 + p y + q = 0
        const long double one3 = 1.0L / 3.0L;
        const long double a2_3 = a2 * one3;

        const long double p = a1 - a2 * a2 * one3;
        const long double q = 2.0L * a2 * a2 * a2 / 27.0L - a2 * a1 * one3 + a0;

        const long double disc = (q * q) / 4.0L + (p * p * p) / 27.0L;

        std::vector<long double> roots;
        roots.reserve(3);

        auto cbrt_ld = [](long double x)->long double {
            if (x >= 0) return std::powl(x, 1.0L / 3.0L);
            return -std::powl(-x, 1.0L / 3.0L);
            };

        const long double eps = 1e-18L;

        if (disc > eps) {
            // 1 raiz real
            const long double s = std::sqrt(disc);
            const long double u = cbrt_ld(-q / 2.0L + s);
            const long double v = cbrt_ld(-q / 2.0L - s);
            const long double y = u + v;
            roots.push_back(y - a2_3);
        }
        else {
            // 3 reais (ou múltiplas)
            const long double r = std::sqrt(std::max(0.0L, -p * p * p / 27.0L));
            // se p ~ 0, cai em y^3 + q = 0
            if (std::fabsl(p) < 1e-20L) {
                const long double y = cbrt_ld(-q);
                roots.push_back(y - a2_3);
            }
            else {
                long double cosphi = (-q / 2.0L) / std::sqrt(-(p * p * p) / 27.0L);
                cosphi = std::max(-1.0L, std::min(1.0L, cosphi));
                const long double phi = std::acos(cosphi);
                const long double t = 2.0L * std::sqrt(-p / 3.0L);
                const long double y1 = t * std::cos(phi / 3.0L);
                const long double y2 = t * std::cos((phi + 2.0L * PI) / 3.0L);
                const long double y3 = t * std::cos((phi + 4.0L * PI) / 3.0L);
                roots.push_back(y1 - a2_3);
                roots.push_back(y2 - a2_3);
                roots.push_back(y3 - a2_3);
            }
        }

        std::sort(roots.begin(), roots.end());
        // remove quase-duplicadas
        std::vector<long double> uniq;
        for (auto z : roots) {
            if (uniq.empty() || std::fabsl(z - uniq.back()) > 1e-12L) uniq.push_back(z);
        }
        return uniq;
    }

    // =====================================================
    // 2) EOS cúbica SRK / PR (mistura + kij) + phi
    // =====================================================
    class CubicEOS {
    public:
        explicit CubicEOS(EOSKind k) : kind_(k) {}

        EOSKind kind() const { return kind_; }

        // Constantes de forma do EOS: P = RT/(V-b) - a/(V^2 + u b V + w b^2)
        long double u() const { return (kind_ == EOSKind::PR) ? 2.0L : 1.0L; }
        long double w() const { return (kind_ == EOSKind::PR) ? -1.0L : 0.0L; }

        // Parâmetros puros a,b e alpha(T)
        void pure_ab_alpha(const ComponentPoling& c, long double T,
            long double& a, long double& b,
            long double& alpha, long double& dalpha_dT) const
        {
            const long double Tc = c.A.Tc;
            const long double Pc = c.A.Pc;
            const long double om = c.A.omega;

            if (Tc <= 0 || Pc <= 0) throw std::runtime_error("Tc/Pc inválidos.");

            long double m = 0.0L;
            if (kind_ == EOSKind::SRK) {
                a = 0.42747L * sqr(RbarL) * sqr(Tc) / Pc;
                b = 0.08664L * RbarL * Tc / Pc;
                m = 0.480L + 1.574L * om - 0.176L * om * om;
            }
            else { // PR
                a = 0.45724L * sqr(RbarL) * sqr(Tc) / Pc;
                b = 0.07780L * RbarL * Tc / Pc;
                m = 0.37464L + 1.54226L * om - 0.26992L * om * om;
            }

            const long double Tr = T / Tc;
            const long double sqrtTr = std::sqrt(Tr);
            const long double s = 1.0L + m * (1.0L - sqrtTr);

            alpha = s * s;

            // d(s)/dT = -m/(2 Tc sqrtTr)
            // d(alpha)/dT = 2 s ds/dT = -(s*m)/(Tc*sqrtTr)
            dalpha_dT = -(s * m) / (Tc * sqrtTr);
        }


        // calcula Z e phi para mistura
        PhaseState calc_phi(long double T, long double Pbar,
            const std::vector<ComponentPoling>& comps,
            const std::vector<long double>& x,
            const std::vector<std::vector<long double>>& kij,
            Phase phase,
            RootSelectMode mode = RootSelectMode::QFallback) const
        {
            const std::size_t n = comps.size();
            if (x.size() != n) throw std::runtime_error("x size mismatch.");
            if (!kij.empty() && (kij.size() != n || kij[0].size() != n))
                throw std::runtime_error("kij must be n x n (or empty).");

            // puros + derivadas de alpha
            std::vector<long double> ai(n), bi(n), alpha(n), dalpha(n), aiT(n), daiT(n);
            for (std::size_t i = 0; i < n; ++i) {
                pure_ab_alpha(comps[i], T, ai[i], bi[i], alpha[i], dalpha[i]);
                aiT[i] = ai[i] * alpha[i];           // a_i(T)
                daiT[i] = ai[i] * dalpha[i];          // da_i(T)/dT
            }

            long double b_mix = 0.0L;
            for (std::size_t i = 0; i < n; ++i) b_mix += x[i] * bi[i];

            std::vector<long double> sum_aij(n, 0.0L);
            std::vector<long double> sum_daij(n, 0.0L);
            long double a_mix = 0.0L;
            long double aT_mix = 0.0L;

            // mistura: a_ij e da_ij/dT
            for (std::size_t i = 0; i < n; ++i) {
                long double s = 0.0L;
                long double sd = 0.0L;
                for (std::size_t j = 0; j < n; ++j) {
                    const long double kij_ij = kij.empty() ? 0.0L : kij[i][j];

                    const long double prod = aiT[i] * aiT[j];
                    const long double sij = std::sqrt(prod);
                    const long double aij = (1.0L - kij_ij) * sij;

                    // d(sqrt(aiT_i aiT_j))/dT = 0.5/sqrt(prod) * (daiT_i aiT_j + aiT_i daiT_j)
                    long double dsij = 0.0L;
                    if (sij > 0.0L) {
                        dsij = 0.5L / sij * (daiT[i] * aiT[j] + aiT[i] * daiT[j]);
                    }
                    const long double daij = (1.0L - kij_ij) * dsij;

                    s += x[j] * aij;
                    sd += x[j] * daij;
                }
                sum_aij[i] = s;
                sum_daij[i] = sd;

                a_mix += x[i] * s;
                aT_mix += x[i] * sd;
            }

            const long double A = a_mix * Pbar / (sqr(RbarL) * sqr(T));
            const long double B = b_mix * Pbar / (RbarL * T);

            // cúbica do Z (forma geral)
            const long double u_ = u();
            const long double w_ = w();
            const long double c2 = ((u_ - 1.0L) * B - 1.0L);
            const long double c1 = (A + (w_ - u_) * B * B - u_ * B);
            const long double c0 = (-w_ * (B * B * B + B * B) - A * B);

            auto roots = solveCubicReal(c2, c1, c0);

            // raízes físicas Z > B
            const long double epsZ = 1e-14L;
            std::vector<long double> phys;
            for (auto z : roots) if (z > B + epsZ) phys.push_back(z);
            if (phys.empty()) throw std::runtime_error("Nenhuma raiz física Z > B.");

            // constantes para ln(phi)
            const long double sqrtD = std::sqrt(std::max(0.0L, u_ * u_ - 4.0L * w_));
            const long double p1 = 0.5L * (u_ + sqrtD);
            const long double p2 = 0.5L * (u_ - sqrtD);

            // helper: calcula phi e gR/RT para um Z
            auto eval_gRT_at_Z = [&](long double Z, std::vector<long double>* phi_out)->long double {
                const long double ZmB = Z - B;
                if (ZmB <= 0.0L) return std::numeric_limits<long double>::infinity();

                const long double d1 = (Z + p1 * B);
                const long double d2 = (Z + p2 * B);
                if (d1 <= 0.0L || d2 <= 0.0L) return std::numeric_limits<long double>::infinity();

                const long double lnarg = std::log(d1 / d2);

                long double gRT = 0.0L;
                if (phi_out) phi_out->assign(n, 1.0L);

                for (std::size_t i = 0; i < n; ++i) {
                    const long double bi_over_b = bi[i] / b_mix;

                    const long double term1 = bi_over_b * (Z - 1.0L) - std::log(ZmB);
                    const long double term2 = -(A / (B * sqrtD)) * ((2.0L * sum_aij[i] / a_mix) - bi_over_b) * lnarg;
                    const long double lnphi = term1 + term2;

                    gRT += x[i] * lnphi;
                    if (phi_out) (*phi_out)[i] = std::expl(lnphi);
                }
                return gRT;
                };

            // helper: calcula Q para um Z (usa V, a_mix, aT_mix, b_mix)
            auto calc_Q_at_Z = [&](long double Z)->long double {
                // V [L/mol]
                const long double V = Z * RbarL * T / Pbar;
                const long double b = b_mix;

                if (!(V > b)) return std::numeric_limits<long double>::quiet_NaN();

                const long double D = V * V + u_ * b * V + w_ * b * b;
                if (D <= 0.0L) return std::numeric_limits<long double>::quiet_NaN();

                const long double G = (2.0L * V + u_ * b);

                const long double dPdV = -RbarL * T / ((V - b) * (V - b)) + a_mix * G / (D * D);

                const long double d2PdV2 = 2.0L * RbarL * T / ((V - b) * (V - b) * (V - b))
                    + a_mix * (2.0L / (D * D) - 2.0L * (G * G) / (D * D * D));

                const long double dPdT_V = RbarL / (V - b) - aT_mix / D;

                const long double d2PdVdT = -RbarL / ((V - b) * (V - b)) + aT_mix * G / (D * D);

                const long double tiny = 1e-24L;
                if (std::fabsl(dPdT_V) < tiny || std::fabsl(dPdV) < tiny)
                    return std::numeric_limits<long double>::quiet_NaN();

                return V * ((d2PdVdT / dPdT_V) - (d2PdV2 / dPdV));
                };

            auto roots_are_close = [&]()->bool {
                if (phys.size() < 2) return false;
                const long double span = phys.back() - phys.front();
                return (span < 5e-7L);
                };

            auto select_by_phaseZ = [&]()->long double {
                if (phys.size() == 1) return phys[0];
                return (phase == Phase::Vapor) ? phys.back() : phys.front();
                };

            auto select_by_gibbs = [&]()->long double {
                long double bestZ = phys[0];
                long double bestg = std::numeric_limits<long double>::infinity();
                for (auto Z : phys) {
                    long double g = eval_gRT_at_Z(Z, nullptr);
                    if (g < bestg) { bestg = g; bestZ = Z; }
                }
                return bestZ;
                };

            auto select_by_Q = [&]()->long double {
                const long double qtol = 1e-6L;

                bool found = false;
                long double bestZ = select_by_phaseZ();
                long double bestg = std::numeric_limits<long double>::infinity();

                for (auto Z : phys) {
                    const long double Q = calc_Q_at_Z(Z);
                    if (!std::isfinite((double)Q)) continue;

                    const bool isV = (Q < 1.0L - qtol);
                    const bool isL = (Q > 1.0L + qtol);
                    const bool ok = (phase == Phase::Vapor) ? isV : isL;

                    if (!ok) continue;

                    found = true;
                    const long double g = eval_gRT_at_Z(Z, nullptr); // desempate robusto
                    if (g < bestg) { bestg = g; bestZ = Z; }
                }

                // se não achou nada por Q, volta ao padrão por Z
                return bestZ;
                };

            // ---------- seleção final ----------
            long double Zsel = 0.0L;

            if (mode == RootSelectMode::ByPhaseZ) {
                Zsel = select_by_phaseZ();
            }
            else if (mode == RootSelectMode::ByGibbs) {
                Zsel = select_by_gibbs();
            }
            else if (mode == RootSelectMode::GibbsFallback) {
                Zsel = select_by_phaseZ();
                if (roots_are_close()) Zsel = select_by_gibbs();
            }
            else if (mode == RootSelectMode::ByQ) {
                Zsel = select_by_Q();
            }
            else { // QFallback
                Zsel = select_by_phaseZ();
                if (roots_are_close()) {
                    Zsel = select_by_Q();
                    // se continuar ambíguo (Q ~ 1 em tudo), cai em Gibbs
                    // (heurística simples: se ByQ devolveu a mesma raiz e ainda colado, tenta Gibbs)
                    if (roots_are_close()) Zsel = select_by_gibbs();
                }
            }

            PhaseState st;
            st.Z = Zsel;
            st.phi.assign(n, 1.0L);
            (void)eval_gRT_at_Z(Zsel, &st.phi);
            return st;
        }

        long double calc_Q(long double T, long double Pbar,
            const std::vector<ComponentPoling>& comps,
            const std::vector<long double>& x,
            const std::vector<std::vector<long double>>& kij,
            long double Z) const
        {
            const std::size_t n = comps.size();
            if (x.size() != n) throw std::runtime_error("calc_Q: x size mismatch.");
            if (!kij.empty() && (kij.size() != n || kij[0].size() != n))
                throw std::runtime_error("calc_Q: kij must be n x n (or empty).");

            std::vector<long double> ai(n), bi(n), alpha(n), dalpha(n), aiT(n), daiT(n);
            for (std::size_t i = 0; i < n; ++i) {
                pure_ab_alpha(comps[i], T, ai[i], bi[i], alpha[i], dalpha[i]);
                aiT[i] = ai[i] * alpha[i];
                daiT[i] = ai[i] * dalpha[i];
            }

            long double b_mix = 0.0L;
            for (std::size_t i = 0; i < n; ++i) b_mix += x[i] * bi[i];

            long double a_mix = 0.0L;
            long double da_mix_dT = 0.0L;

            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    const long double kij_ij = kij.empty() ? 0.0L : kij[i][j];
                    const long double sij = std::sqrt(aiT[i] * aiT[j]);
                    const long double aij = (1.0L - kij_ij) * sij;

                    long double dsij = 0.0L;
                    if (sij > 0.0L) dsij = 0.5L / sij * (daiT[i] * aiT[j] + aiT[i] * daiT[j]);
                    const long double daij = (1.0L - kij_ij) * dsij;

                    a_mix += x[i] * x[j] * aij;
                    da_mix_dT += x[i] * x[j] * daij;
                }
            }

            const long double u_ = u();
            const long double w_ = w();

            const long double V = Z * RbarL * T / Pbar; // L/mol
            const long double b = b_mix;

            if (!(V > b)) return std::numeric_limits<long double>::quiet_NaN();

            const long double D = V * V + u_ * b * V + w_ * b * b;
            if (D <= 0.0L) return std::numeric_limits<long double>::quiet_NaN();

            const long double G = (2.0L * V + u_ * b);

            const long double dPdV = -RbarL * T / ((V - b) * (V - b)) + a_mix * G / (D * D);
            const long double d2PdV2 = 2.0L * RbarL * T / ((V - b) * (V - b) * (V - b))
                + a_mix * (2.0L / (D * D) - 2.0L * (G * G) / (D * D * D));

            const long double dPdT_V = RbarL / (V - b) - da_mix_dT / D;
            const long double d2PdVdT = -RbarL / ((V - b) * (V - b)) + da_mix_dT * G / (D * D);

            const long double tiny = 1e-24L;
            if (std::fabsl(dPdT_V) < tiny || std::fabsl(dPdV) < tiny)
                return std::numeric_limits<long double>::quiet_NaN();

            return V * ((d2PdVdT / dPdT_V) - (d2PdV2 / dPdV));
        }


    private:
        EOSKind kind_;
    };

    // =====================================================
    // 3) Pacote termodinâmico: flash / bubble / dew
    // =====================================================
    class ThermoPackage {
    public:
        ThermoPackage(EOSKind eos,
            std::vector<ComponentPoling> comps,
            std::vector<std::vector<long double>> kij = {})
            : eos_(eos), comps_(std::move(comps)), kij_(std::move(kij))
        {
            const std::size_t n = comps_.size();
            if (!kij_.empty() && (kij_.size() != n || kij_[0].size() != n))
                throw std::runtime_error("kij must be n x n (or empty).");
        }

        std::size_t ncomp() const { return comps_.size(); }

        // Wilson K para chute inicial
        std::vector<long double> wilsonK(long double T, long double Pbar) const {
            const std::size_t n = comps_.size();
            std::vector<long double> K(n, 1.0L);
            for (std::size_t i = 0; i < n; ++i) {
                const auto& c = comps_[i];
                const long double Tc = c.A.Tc;
                const long double Pc = c.A.Pc;
                const long double om = c.A.omega;
                const long double expo = 5.37L * (1.0L + om) * (1.0L - Tc / T);
                K[i] = (Pc / Pbar) * std::expl(expo);
                if (!(K[i] > 0)) K[i] = 1.0L;
            }
            return K;
        }

        
        // Normaliza vetor
        static void normalize(std::vector<long double>& v) {
            long double s = 0.0L;
            for (auto x : v) s += x;
            if (s <= 0) throw std::runtime_error("normalize: soma <= 0");
            for (auto& x : v) x /= s;
        }

        // ---------- Flash TP ----------
    public:
        FlashResult flashTP(long double T, long double Pbar,
            const std::vector<long double>& z_in,
            const FlashOptions& opt = FlashOptions{}) const
        {
            const std::size_t n = comps_.size();
            if (z_in.size() != n) throw std::runtime_error("flashTP: z size mismatch");

            std::vector<long double> z = z_in;
            normalize(z);

            // 1) Escolhe fase de referência por mínimo g^R/RT em z (comparando raízes L e V)
            bool haveL = false, haveV = false;
            PhaseState stL, stV;
            long double gL = 0.0L, gV = 0.0L;

            try {
                stL = eos_.calc_phi(T, Pbar, comps_, z, kij_, Phase::Liquid, RootSelectMode::ByPhaseZ);
                gL = gibbsRT(z, stL.phi);
                haveL = true;
            }
            catch (...) {}

            try {
                stV = eos_.calc_phi(T, Pbar, comps_, z, kij_, Phase::Vapor, RootSelectMode::ByPhaseZ);
                gV = gibbsRT(z, stV.phi);
                haveV = true;
            }
            catch (...) {}

            // Se só uma existe, assume ela
            Phase refPhase = Phase::Vapor;
            if (haveL && haveV) {
                const long double dz = std::fabsl(stL.Z - stV.Z);

                if (dz < 1e-10L) {
                    // Uma única raiz: classifica pelo Q (vapor-like vs liquid-like)
                    const long double Qz = eos_.calc_Q(T, Pbar, comps_, z, kij_, stV.Z);
                    refPhase = (Qz < 1.0L) ? Phase::Vapor : Phase::Liquid;
                }
                else {
                    // Duas raízes distintas: usa Gibbs residual para escolher o "melhor" root single-phase
                    refPhase = (gL <= gV) ? Phase::Liquid : Phase::Vapor;
                }
            }
            else if (haveL)     refPhase = Phase::Liquid;
            else if (haveV)     refPhase = Phase::Vapor;
            else throw std::runtime_error("flashTP: não consegui calcular estado em z.");

            // 2) Michelsen stability (TPD): se estável => 1 fase
            auto Kseed = wilsonK(T, Pbar);

            // Testa formação de uma fase líquida e de uma fase vapor
            bool unstable = false;

            auto starts0 = buildKStarts(T, Pbar);

            // Vamos guardar o "melhor" modo instável (tpd mais negativo)
            /*
            struct BestUnst {
                bool ok = false;
                long double tpd = 1e300L;
                Phase trial = Phase::Vapor;
                std::vector<long double> w;
            } bestUnst;
            */

            // testa poucas sementes (já resolve a maioria): 0..3
            const int nseed = (int)std::min<std::size_t>(4, starts0.size());


            bool liquid_status_unstable = false;
            bool vapor_status_unstable = false;

            std::vector<long double> liquid_status_w;
            std::vector<long double> vapor_status_w;

            //b = std::move(a);  

            for (int s = 0; s < nseed; ++s) {
                auto tL = stabilityTPD(T, Pbar, z, refPhase, Phase::Liquid, starts0[s]);
                auto tV = stabilityTPD(T, Pbar, z, refPhase, Phase::Vapor, starts0[s]);
                if (tL.unstable || tV.unstable) {

                    if (tL.unstable) liquid_status_unstable = true;
                    if (tL.unstable) liquid_status_w = std::move(tL.w);

                    if (tV.unstable) vapor_status_unstable = true;
                    if (tV.unstable) vapor_status_w = std::move(tV.w);

                    unstable = true; break; }
            }
            /*
            for (int s = 0; s < nseed; ++s) {
                StabilityTPD tL = stabilityTPD(T, Pbar, z, refPhase, Phase::Liquid, starts0[s]);
                StabilityTPD tV = stabilityTPD(T, Pbar, z, refPhase, Phase::Vapor, starts0[s]);

                if (tL.unstable) {
                    unstable = true;
                    if (tL.tpd < bestUnst.tpd && !tL.w.empty()) {
                        bestUnst.ok = true; bestUnst.tpd = tL.tpd;
                        bestUnst.trial = Phase::Liquid; bestUnst.w = std::move(tL.w);
                    }
                }
                if (tV.unstable) {
                    unstable = true;
                    if (tV.tpd < bestUnst.tpd && !tV.w.empty()) {
                        bestUnst.ok = true; bestUnst.tpd = tV.tpd;
                        bestUnst.trial = Phase::Vapor; bestUnst.w = std::move(tV.w);
                    }
                }
            }
            */

            if (!unstable) {
                FlashResult fr;
                fr.twoPhase = false;

                if (refPhase == Phase::Vapor) {
                    fr.beta = 1.0L;
                    fr.y = z; fr.x.assign(n, 0.0L);
                    fr.V = haveV ? stV : eos_.calc_phi(T, Pbar, comps_, fr.y, kij_, Phase::Vapor, RootSelectMode::ByPhaseZ);
                }
                else {
                    fr.beta = 0.0L;
                    fr.x = z; fr.y.assign(n, 0.0L);
                    fr.L = haveL ? stL : eos_.calc_phi(T, Pbar, comps_, fr.x, kij_, Phase::Liquid, RootSelectMode::ByPhaseZ);
                }
                return fr;
            }



            // 3) Instável: primeiro tenta flash com seed derivada da estabilidade (melhor que Wilson)
            /*
            if (bestUnst.ok) {

                // garante estados em z para L e V (vamos precisar de lnphi em z)
                if (!haveL) stL = eos_.calc_phi(T, Pbar, comps_, z, kij_, Phase::Liquid, RootSelectMode::ByPhaseZ), haveL = true;
                if (!haveV) stV = eos_.calc_phi(T, Pbar, comps_, z, kij_, Phase::Vapor, RootSelectMode::ByPhaseZ), haveV = true;

                // calcula phi na composição w, na fase trial que a estabilidade encontrou
                PhaseState stW = eos_.calc_phi(T, Pbar, comps_, bestUnst.w, kij_, bestUnst.trial, RootSelectMode::ByPhaseZ);

                // Monta K = y/x = exp( lnφL - lnφV )
                std::vector<long double> Kstab(n, 1.0L);

                if (bestUnst.trial == Phase::Vapor) {
                    // w é vapor-like => φV em w, φL em z
                    for (std::size_t i = 0; i < n; ++i) {
                        long double lnphiL = std::log(std::max(1e-300L, stL.phi[i]));
                        long double lnphiV = std::log(std::max(1e-300L, stW.phi[i]));
                        Kstab[i] = std::expl(lnphiL - lnphiV);
                        Kstab[i] = std::max(1e-12L, std::min(1e12L, Kstab[i]));
                    }
                }
                else {
                    // w é liquid-like => φL em w, φV em z
                    for (std::size_t i = 0; i < n; ++i) {
                        long double lnphiL = std::log(std::max(1e-300L, stW.phi[i]));
                        long double lnphiV = std::log(std::max(1e-300L, stV.phi[i]));
                        Kstab[i] = std::expl(lnphiL - lnphiV);
                        Kstab[i] = std::max(1e-12L, std::min(1e12L, Kstab[i]));
                    }
                }

                auto cand0 = runFlashSS(T, Pbar, z, Kstab, opt);
                if (cand0.ok) return cand0.fr;
            }
            */
            // 3b) Se não convergir, cai no seu multi-start Wilson (como já está)


            // 3) Instável: roda flash 2-fases (Michelsen SS) com multi-start de K (Wilson)
            auto starts = buildKStarts(T, Pbar);

            

            auto K0 = estimateK(refPhase, z, liquid_status_unstable, liquid_status_w,
                                vapor_status_unstable, vapor_status_w);


            // starts.push_back(std::move(K));
            //std::vector<double> K0 = estimateK(refPhase, z, tL.unstable, tL.w, tV.unstable, tV.w);
            // converte double -> long double e adiciona como mais um "start"
            //starts.emplace_back(K0.begin(), K0.end());

            FlashCandidate best;
            best.ok = false;

            for (auto& K0 : starts) {
                auto cand = runFlashSS(T, Pbar, z, K0, opt);
                if (!cand.ok) continue;

                if (!best.ok || cand.gmixRT < best.gmixRT) {
                    best = std::move(cand);
                }
            }

            if (best.ok) return best.fr;

            // 4) fallback (muito raro): devolve 1 fase com base em refPhase
            FlashResult fr;
            fr.twoPhase = false;

            if (refPhase == Phase::Vapor) {
                fr.beta = 1.0L;
                fr.y = z; fr.x.assign(n, 0.0L);
                fr.V = haveV ? stV : eos_.calc_phi(T, Pbar, comps_, fr.y, kij_, Phase::Vapor, RootSelectMode::ByPhaseZ);
            }
            else {
                fr.beta = 0.0L;
                fr.x = z; fr.y.assign(n, 0.0L);
                fr.L = haveL ? stL : eos_.calc_phi(T, Pbar, comps_, fr.x, kij_, Phase::Liquid, RootSelectMode::ByPhaseZ);
            }
            return fr;
        }


        // ---------- Bubble pressure em T fixa (x = comp. líquida) ----------
        long double bubblePressure_T(long double T,
            const std::vector<long double>& xL,
            const FlashOptions& opt = FlashOptions{}) const
        {
            const std::size_t n = comps_.size();
            if (xL.size() != n) throw std::runtime_error("xL size mismatch");
            std::vector<long double> x = xL;
            normalize(x);

            // chute Wilson analítico (da eq Σ x_i K_i = 1 com K_wilson ~ Pc/P * exp(Ai))
            long double P0 = 0.0L;
            for (std::size_t i = 0; i < n; ++i) {
                const auto& c = comps_[i];
                const long double Tc = c.A.Tc, Pc = c.A.Pc, om = c.A.omega;
                const long double Ai = 5.37L * (1.0L + om) * (1.0L - Tc / T);
                P0 += x[i] * Pc * std::expl(Ai);
            }
            P0 = std::max(1e-6L, P0);

            auto g = [&](long double P)->long double {
                std::vector<long double> K = wilsonK(T, P);

                for (int it = 0; it < opt.max_inner_iter; ++it) {
                    std::vector<long double> y(n);
                    for (std::size_t i = 0; i < n; ++i) y[i] = K[i] * x[i];
                    normalize(y);

                    auto L = eos_.calc_phi(T, P, comps_, x, kij_, Phase::Liquid);
                    auto V = eos_.calc_phi(T, P, comps_, y, kij_, Phase::Vapor);

                    long double max_dlnK = 0.0L;
                    for (std::size_t i = 0; i < n; ++i) {
                        const long double Knew = L.phi[i] / V.phi[i];
                        const long double lnKo = std::log(K[i]);
                        const long double lnKn = std::log(Knew);
                        const long double lnKu = lnKo + opt.damp_lnK * (lnKn - lnKo);
                        max_dlnK = std::max(max_dlnK, std::fabsl(lnKu - lnKo));
                        K[i] = std::max(1e-30L, std::expl(lnKu));
                    }
                    if (max_dlnK < opt.tolK) break;
                }

                long double s = 0.0L;
                for (std::size_t i = 0; i < n; ++i) s += x[i] * K[i];
                return s - 1.0L; // bubble: Σ xK = 1
                };

            // bracket em logP
            long double Pl = P0 * 0.05L, Ph = P0 * 20.0L;
            Pl = std::max(1e-8L, Pl);

            long double gl = g(Pl), gh = g(Ph);
            for (int k = 0; k < 40 && gl * gh>0.0L; ++k) {
                // bubble: g(P) geralmente decresce com P; queremos gl>0 e gh<0
                Pl *= 0.5L; if (Pl < 1e-12L) Pl = 1e-12L;
                Ph *= 2.0L;
                gl = g(Pl); gh = g(Ph);
            }
            if (gl * gh > 0.0L) throw std::runtime_error("bubblePressure_T: falha em bracket");

            // bisseção em lnP
            long double al = std::log(Pl), ah = std::log(Ph);
            for (int it = 0; it < 120; ++it) {
                const long double am = 0.5L * (al + ah);
                const long double Pm = std::expl(am);
                const long double gm = g(Pm);

                if (std::fabsl(gm) < 1e-10L) return Pm;
                if (gl * gm <= 0.0L) { ah = am; gh = gm; }
                else { al = am; gl = gm; }
            }
            return std::expl(0.5L * (al + ah));
        }

        // ---------- Dew pressure em T fixa (y = comp. vapor) ----------
        long double dewPressure_T(long double T,
            const std::vector<long double>& yV,
            const FlashOptions& opt = FlashOptions{}) const
        {
            const std::size_t n = comps_.size();
            if (yV.size() != n) throw std::runtime_error("yV size mismatch");
            std::vector<long double> y = yV;
            normalize(y);

            // chute Wilson analítico da eq Σ y_i / K_i = 1
            long double invP0 = 0.0L;
            for (std::size_t i = 0; i < n; ++i) {
                const auto& c = comps_[i];
                const long double Tc = c.A.Tc, Pc = c.A.Pc, om = c.A.omega;
                const long double Ai = 5.37L * (1.0L + om) * (1.0L - Tc / T);
                const long double denom = Pc * std::expl(Ai);
                invP0 += y[i] / denom;
            }
            long double P0 = std::max(1e-6L, 1.0L / std::max(1e-30L, invP0));

            auto g = [&](long double P)->long double {
                std::vector<long double> K = wilsonK(T, P);

                for (int it = 0; it < opt.max_inner_iter; ++it) {
                    std::vector<long double> x(n);
                    for (std::size_t i = 0; i < n; ++i) x[i] = y[i] / K[i];
                    normalize(x);

                    auto L = eos_.calc_phi(T, P, comps_, x, kij_, Phase::Liquid);
                    auto V = eos_.calc_phi(T, P, comps_, y, kij_, Phase::Vapor);

                    long double max_dlnK = 0.0L;
                    for (std::size_t i = 0; i < n; ++i) {
                        const long double Knew = L.phi[i] / V.phi[i];
                        const long double lnKo = std::log(K[i]);
                        const long double lnKn = std::log(Knew);
                        const long double lnKu = lnKo + opt.damp_lnK * (lnKn - lnKo);
                        max_dlnK = std::max(max_dlnK, std::fabsl(lnKu - lnKo));
                        K[i] = std::max(1e-30L, std::expl(lnKu));
                    }
                    if (max_dlnK < opt.tolK) break;
                }

                long double s = 0.0L;
                for (std::size_t i = 0; i < n; ++i) s += y[i] / K[i];
                return s - 1.0L; // dew: Σ y/K = 1
                };

            // bracket em logP
            long double Pl = P0 * 0.05L, Ph = P0 * 20.0L;
            Pl = std::max(1e-8L, Pl);

            long double gl = g(Pl), gh = g(Ph);
            for (int k = 0; k < 40 && gl * gh>0.0L; ++k) {
                Pl *= 0.5L; if (Pl < 1e-12L) Pl = 1e-12L;
                Ph *= 2.0L;
                gl = g(Pl); gh = g(Ph);
            }
            if (gl * gh > 0.0L) throw std::runtime_error("dewPressure_T: falha em bracket");

            long double al = std::log(Pl), ah = std::log(Ph);
            for (int it = 0; it < 120; ++it) {
                const long double am = 0.5L * (al + ah);
                const long double Pm = std::expl(am);
                const long double gm = g(Pm);

                if (std::fabsl(gm) < 1e-10L) return Pm;
                if (gl * gm <= 0.0L) { ah = am; gh = gm; }
                else { al = am; gl = gm; }
            }
            return std::expl(0.5L * (al + ah));
        }

    private:
        CubicEOS eos_;
        std::vector<ComponentPoling> comps_;
        std::vector<std::vector<long double>> kij_;


       
            
            static long double gibbsRT(const std::vector<long double>& x,
                const std::vector<long double>& phi)
            {
                long double g = 0.0L;
                for (std::size_t i = 0; i < x.size(); ++i) {
                    g += x[i] * std::log(phi[i]); // g^R/RT = Σ x lnφ
                }
                return g;
            }

            // RR "safe": restringe beta para não cruzar polos 1+beta(K-1)=0
            static long double rachfordRiceBetaSafe(const std::vector<long double>& z,
                const std::vector<long double>& K,
                long double tol, int itmax,
                bool& hasRoot)
            {
                const std::size_t n = z.size();

                long double betaL = 0.0L;
                long double betaU = 1.0L;
                const long double epsPole = 1e-12L;

                for (std::size_t i = 0; i < n; ++i) {
                    const long double Ki = K[i];
                    if (!(Ki > 0.0L)) { hasRoot = false; return 0.0L; }

                    if (Ki < 1.0L) {
                        const long double pole = 1.0L / (1.0L - Ki); // den=0
                        betaU = std::min(betaU, pole - epsPole);
                    }
                }

                if (betaU <= betaL) { hasRoot = false; return 0.0L; }

                auto f = [&](long double beta) {
                    long double s = 0.0L;
                    for (std::size_t i = 0; i < n; ++i) {
                        const long double den = 1.0L + beta * (K[i] - 1.0L);
                        s += z[i] * (K[i] - 1.0L) / den;
                    }
                    return s;
                    };

                long double fL = f(betaL);
                long double fU = f(betaU);

                if (fL * fU > 0.0L) {
                    hasRoot = false;
                    return (fL < 0.0L) ? betaL : betaU; // tendência
                }

                hasRoot = true;

                for (int it = 0; it < itmax; ++it) {
                    const long double betaM = 0.5L * (betaL + betaU);
                    const long double fM = f(betaM);
                    if (std::fabsl(fM) < tol) return betaM;

                    if (fL * fM <= 0.0L) { betaU = betaM; fU = fM; }
                    else { betaL = betaM; fL = fM; }
                }
                return 0.5L * (betaL + betaU);
            }

            struct StabilityTPD {
                bool unstable = false;
                long double tpd = 0.0L;
                std::vector<long double> w;
            };

            // Michelsen TPD stability test:
            // d_i = ln(z_i) + ln(phi_ref_i)
            // iterate w_i ∝ exp(d_i - ln(phi_trial_i(w)))
            StabilityTPD stabilityTPD(long double T, long double Pbar,
                const std::vector<long double>& z,
                Phase refPhase,
                Phase trialPhase,
                const std::vector<long double>& Kseed,
                int itmax = 100,
                long double tol = 1e-8L) const
            {
                const std::size_t n = comps_.size();

                auto ref = eos_.calc_phi(T, Pbar, comps_, z, kij_, refPhase, RootSelectMode::ByPhaseZ);
                

                std::vector<long double> d(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const long double zi = std::max(1e-30L, z[i]);
                    d[i] = std::log(zi) + std::log(ref.phi[i]);
                }

                std::vector<long double> w(n, 0.0L);
                // seed típico: vapor-trial => w ~ z*K ; liquid-trial => w ~ z/K
                if (trialPhase == Phase::Vapor) {
                    for (std::size_t i = 0; i < n; ++i) w[i] = z[i] * std::max(1e-30L, Kseed[i]);
                }
                else {
                    for (std::size_t i = 0; i < n; ++i) w[i] = z[i] / std::max(1e-30L, Kseed[i]);
                }
                normalize(w);

                for (int it = 0; it < itmax; ++it) {
                    auto tr = eos_.calc_phi(T, Pbar, comps_, w, kij_, trialPhase, RootSelectMode::ByPhaseZ);

                    std::vector<long double> wnew(n);
                    for (std::size_t i = 0; i < n; ++i) {
                        const long double val = std::expl(d[i]) / std::max(1e-30L, tr.phi[i]);
                        wnew[i] = val;
                    }
                    normalize(wnew);

                    // convergência em norma-infinito de ln(w)
                    long double maxd = 0.0L;
                    for (std::size_t i = 0; i < n; ++i) {
                        const long double a = std::log(std::max(1e-30L, wnew[i]));
                        const long double b = std::log(std::max(1e-30L, w[i]));
                        maxd = std::max(maxd, std::fabsl(a - b));
                    }
                    w = std::move(wnew);
                    if (maxd < tol) break;
                }

                auto tr = eos_.calc_phi(T, Pbar, comps_, w, kij_, trialPhase, RootSelectMode::ByPhaseZ);

                long double tpd = 0.0L;
                for (std::size_t i = 0; i < n; ++i) {
                    tpd += w[i] * (std::log(std::max(1e-30L, w[i])) + std::log(tr.phi[i]) - d[i]);
                }

               // std::cout << "tpd: " << tpd << "\n";

                StabilityTPD out;
                out.w = w;
                out.tpd = tpd;
                //out.unstable = (tpd < -1e-10L);
                out.unstable = (tpd < 0.0L);
               
                return out;
            }

            struct FlashCandidate {
                FlashResult fr;
                long double gmixRT = std::numeric_limits<long double>::infinity();
                bool ok = false;
            };

            // Michelsen SS flash (2-fases) a partir de um K inicial
            FlashCandidate runFlashSS(long double T, long double Pbar,
                const std::vector<long double>& z,
                std::vector<long double> K,
                const FlashOptions& opt) const
            {
                const std::size_t n = comps_.size();
                FlashCandidate cand;
                cand.fr.x.assign(n, 0.0L);
                cand.fr.y.assign(n, 0.0L);

                const long double Kmin = 1e-12L;
                const long double Kmax = 1e+12L;

                for (int outer = 0; outer < opt.max_outer_iter; ++outer) {
                    bool hasRoot = false;
                    long double beta = rachfordRiceBetaSafe(z, K, opt.tolRR, 300, hasRoot);
                    if (!hasRoot) { cand.ok = false; return cand; }

                    cand.fr.twoPhase = true;
                    cand.fr.beta = beta;

                    for (std::size_t i = 0; i < n; ++i) {
                        const long double den = 1.0L + beta * (K[i] - 1.0L);
                        cand.fr.x[i] = z[i] / den;
                        cand.fr.y[i] = K[i] * cand.fr.x[i];
                    }
                    normalize(cand.fr.x);
                    normalize(cand.fr.y);

                    // IMPORTANT: durante iteração, fixe raiz por fase (evita "pular" no crítico)
                    cand.fr.L = eos_.calc_phi(T, Pbar, comps_, cand.fr.x, kij_, Phase::Liquid, RootSelectMode::ByPhaseZ);
                    cand.fr.V = eos_.calc_phi(T, Pbar, comps_, cand.fr.y, kij_, Phase::Vapor, RootSelectMode::ByPhaseZ);

                    long double max_dln = 0.0L;
                    std::vector<long double> lnKtar(n), lnKold(n);
                    for (std::size_t i = 0; i < n; ++i) {
                        lnKold[i] = std::log(std::max(Kmin, std::min(Kmax, K[i])));
                        lnKtar[i] = std::log(std::max(Kmin, std::min(Kmax, cand.fr.L.phi[i] / cand.fr.V.phi[i])));
                        max_dln = std::max(max_dln, std::fabsl(lnKtar[i] - lnKold[i]));
                    }

                    if (max_dln < opt.tolK) {

                        // Canoniza (evita solução "espelhada" x<->y e beta<->1-beta)
                        canonicalizeLV(cand.fr);

                        // Recalcula Gibbs total com a convenção correta
                        const long double b = cand.fr.beta;
                        cand.gmixRT = (1.0L - b) * gibbsRT(cand.fr.x, cand.fr.L.phi) + b * gibbsRT(cand.fr.y, cand.fr.V.phi);

                        cand.ok = true;
                        return cand;
                    }


                    // damping adaptativo em lnK (Michelsen-style SS com relaxação)
                    long double damp = opt.damp_lnK;
                    if (max_dln > 2.0L) damp = std::min(damp, 0.2L);
                    if (max_dln > 5.0L) damp = std::min(damp, 0.1L);

                    for (std::size_t i = 0; i < n; ++i) {
                        const long double lnKu = lnKold[i] + damp * (lnKtar[i] - lnKold[i]);
                        K[i] = std::expl(lnKu);
                        K[i] = std::min(Kmax, std::max(Kmin, K[i]));
                    }
                }

                cand.ok = false;
                return cand;
            }

            // gera multi-start em torno do Wilson: vapor-like e liquid-like + perturbações
            std::vector<std::vector<long double>>
                buildKStarts(long double T, long double Pbar) const
            {
                const std::size_t n = comps_.size();
                std::vector<std::vector<long double>> starts;

                const auto Kw = wilsonK(T, Pbar);

                auto clamp_inplace = [&](std::vector<long double>& K) {
                    for (auto& v : K) {
                        v = std::max(1e-12L, std::min(1e12L, v));
                    }
                    };

                auto push_clamped = [&](std::vector<long double> K) {
                    clamp_inplace(K);
                    starts.push_back(std::move(K));
                    };

                auto invK = [&](const std::vector<long double>& K) {
                    std::vector<long double> r = K;
                    for (auto& v : r) v = 1.0L / std::max(1e-30L, v);
                    return r;
                    };

                auto powK = [&](const std::vector<long double>& K, long double p) {
                    std::vector<long double> r = K;
                    for (auto& v : r) v = std::powl(std::max(1e-30L, v), p);
                    return r;
                    };

                // --- Seeds base: Wilson e inverso (somente Kiw e 1/Kiw) ---
                push_clamped(Kw);
                push_clamped(invK(Kw));

                // --- Extras direcionais (se você realmente quiser manter o ^(1/3)) ---
              //  push_clamped(powK(Kw, 1.0L / 3.0L));
               // push_clamped(powK(invK(Kw), 1.0L / 3.0L));

                return starts;
            }



    static void swapLV(FlashResult& fr)
    {
        std::swap(fr.L, fr.V);
        std::swap(fr.x, fr.y);
        fr.beta = 1.0L - fr.beta;
    }

    static void canonicalizeLV(FlashResult& fr)
    {
        if (!fr.twoPhase) return;

        // Convenção: LIQUID = menor Z ; VAPOR = maior Z
        if (fr.L.Z > fr.V.Z) {
            swapLV(fr);
        }

        // Clamps por segurança numérica
        if (fr.beta < 0.0L) fr.beta = 0.0L;
        if (fr.beta > 1.0L) fr.beta = 1.0L;
    }

    std::vector<long double> estimateK(
        Phase refPhase,
        const std::vector<long double>& z,
        bool unstableL, const std::vector<long double>& wL, 
        bool unstableV, const std::vector<long double>& wV  
    ) {
        const long double eps = 1e-20L;
        const long double Kmin = 1e-12L, Kmax = 1e12L;

        int n = (int)z.size();
        std::vector<long double> K(n, 1.0);

        auto clamp = [&](long double v) {
            if (v < Kmin) return Kmin;
            if (v > Kmax) return Kmax;
            return v;
            };

        // Melhor caso: ambos instáveis -> K = y/x ~ wL/wV
        if (unstableL && unstableV) {
            for (int i = 0; i < n; i++) {
                long double num = wL[i] + eps; // y
                long double den = wV[i] + eps; // x
                K[i] = clamp(num / den);
            }
            return K;
        }

        // Caso dependente da fase de referência
        if (refPhase == Phase::Liquid && unstableL) {
            for (int i = 0; i < n; i++) {
                double num = wL[i] + eps; // y
                double den = z[i] + eps; // x
                K[i] = clamp(num / den);
            }
            return K;
        }

        if (refPhase == Phase::Vapor && unstableV) {
            for (int i = 0; i < n; i++) {
                double num = z[i] + eps; // y
                double den = wV[i] + eps; // x
                K[i] = clamp(num / den);
            }
            return K;
        }

        // Se não houver instabilidade detectada aqui, caia para Wilson/1.0/etc.
        return K;
    }


    };

} // namespace thermo
