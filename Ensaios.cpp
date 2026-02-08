// main.cpp
#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>

// inclua seus headers:
#include "Termo2026.h"      // onde estão ThermoPackage, CubicEOS, etc




static std::vector<std::vector<long double>> kij_zero(std::size_t n) {
    return std::vector<std::vector<long double>>(n, std::vector<long double>(n, 0.0L));
}

static void normalize(std::vector<long double>& v) {
    long double s = 0.0L;
    for (auto xi : v) s += xi;
    if (s <= 0.0L) throw std::runtime_error("normalize: soma <= 0");
    for (auto& xi : v) xi /= s;
}

static const char* q_class(long double Q) {
    if (!std::isfinite((double)Q)) return "Q=NaN";
    if (Q > 1.0L) return "liquid-like (Q>1)";
    if (Q < 1.0L) return "vapor-like  (Q<1)";
    return "ambiguous  (Q~1)";
}

static void print_comp(const std::vector<std::string>& names,
    const std::vector<long double>& v,
    const char* tag)
{
    std::cout << tag << ": ";
    for (std::size_t i = 0; i < v.size(); ++i) {
        std::cout << names[i] << "=" << std::setw(10) << std::setprecision(6) << std::fixed
            << (double)v[i] << "  ";
    }
    std::cout << "\n";
}

struct CaseTP { long double T, P; };

static void run_case(const std::string& label,
    thermo::EOSKind kind,
    const std::vector<thermo::ComponentPoling>& comps,
    const std::vector<std::vector<long double>>& kij,
    const std::vector<std::string>& names,
    const std::vector<long double>& z,
    long double T, long double P)
{
    using namespace thermo;

    ThermoPackage pk(kind, comps, kij);
    CubicEOS eos(kind);

    std::cout << "\n[" << label << "]  T=" << (double)T << " K  P=" << (double)P << " bar\n";

    auto fr = pk.flashTP(T, P, z);

    if (fr.twoPhase) {
        // Q para cada fase usando o Z selecionado
        const long double QL = eos.calc_Q(T, P, comps, fr.x, kij, fr.L.Z);
        const long double QV = eos.calc_Q(T, P, comps, fr.y, kij, fr.V.Z);

        std::cout << "twoPhase=YES   beta=" << std::setprecision(8) << (double)fr.beta
            << "   ZL=" << std::setprecision(10) << (double)fr.L.Z
            << "   ZV=" << std::setprecision(10) << (double)fr.V.Z << "\n";

        std::cout << "QL=" << std::setprecision(8) << (double)QL << "  -> " << q_class(QL) << "\n";
        std::cout << "QV=" << std::setprecision(8) << (double)QV << "  -> " << q_class(QV) << "\n";

        print_comp(names, fr.x, "x (L)");
        print_comp(names, fr.y, "y (V)");

    }
    else {
        // 1 fase: o flashTP retorna só L ou só V, conforme beta definido internamente
        const bool vapor = (fr.beta >= 0.5L);

        if (vapor) {
            std::vector<long double> y = z; normalize(y);
            const long double Q = eos.calc_Q(T, P, comps, y, kij, fr.V.Z);

            std::cout << "twoPhase=NO    phase=VAPOR\n";
            std::cout << "Z=" << std::setprecision(10) << (double)fr.V.Z << "\n";
            std::cout << "Q=" << std::setprecision(8) << (double)Q << "  -> " << q_class(Q) << "\n";
            print_comp(names, y, "y");

        }
        else {
            std::vector<long double> x = z; normalize(x);
            const long double Q = eos.calc_Q(T, P, comps, x, kij, fr.L.Z);

            std::cout << "twoPhase=NO    phase=LIQUID\n";
            std::cout << "Z=" << std::setprecision(10) << (double)fr.L.Z << "\n";
            std::cout << "Q=" << std::setprecision(8) << (double)Q << "  -> " << q_class(Q) << "\n";
            print_comp(names, x, "x");
        }
    }

    // Opcional: bubble/dew em T fixa (usando z como composição de referência)
    try {
        const long double Pbub = pk.bubblePressure_T(T, z);
        const long double Pdew = pk.dewPressure_T(T, z);
        std::cout << "Pbubble(T,z)=" << std::setprecision(6) << (double)Pbub
            << " bar   Pdew(T,z)=" << (double)Pdew << " bar\n";
    }
    catch (...) {
        std::cout << "Pbubble/Pdew: (falhou ou não bracketou nessa condição)\n";
    }
}

int main()


{
    try {
        // 1) Componentes
        thermo::ComponentLibrary lib;
        

        auto comps = lib.subset({ "N2","CH4","C2H6","C3H8","C4H10","C5H12","n-hexane","n-heptane" });
        std::vector<std::string> names = { "N2","CH4","C2H6","C3H8","C4H10","C5H12","nC6","nC7" };



        // 2) Mistura (z)
        // z em fração molar (valores em % / 100)
        std::vector<long double> z = {
            0.54L / 100.0L,
            72.80L / 100.0L,
            5.46L / 100.0L,
            3.02L / 100.0L,
            3.07L / 100.0L,
            6.88L / 100.0L,
            4.36L / 100.0L,
            3.75L / 100.0L
        };
        normalize(z);

        // 3) kij (zero por enquanto)
        auto kij = kij_zero(z.size());

        // 4) Casos TP
       
        std::vector<CaseTP> cases = {

            // P em atm -> convertido para bar: Pbar = Patm * 1.01325
            {100.00L,  1.00L * 1.01325L},
            {180.00L,  1.00L * 1.01325L},
            {260.00L,  1.00L * 1.01325L},
            {340.00L,  1.00L * 1.01325L},

            {140.00L,  8.00L * 1.01325L},
            {220.00L,  8.00L * 1.01325L},
            {300.00L,  8.00L * 1.01325L},
            {380.00L,  8.00L * 1.01325L},

            {180.00L, 32.00L * 1.01325L},
            {260.00L, 32.00L * 1.01325L},
            {340.00L, 32.00L * 1.01325L},
            {400.00L, 32.00L * 1.01325L},

            {250.00L,128.00L * 1.01325L},
            {280.00L,128.00L * 1.01325L},
            {320.00L,128.00L * 1.01325L},
            {360.00L,128.00L * 1.01325L},
            {400.00L,128.00L * 1.01325L},

            {280.00L,160.00L * 1.01325L},
            {300.00L,160.00L * 1.01325L},
            {320.00L,160.00L * 1.01325L},
            {340.00L,160.00L * 1.01325L},
            {360.00L,160.00L * 1.01325L},
            {380.00L,160.00L * 1.01325L},

            {300.00L,172.00L * 1.01325L},
            {320.00L,172.00L * 1.01325L},
            {340.00L,172.00L * 1.01325L},
            {360.00L,172.00L * 1.01325L}
        };




        std::cout << std::setprecision(10);

        for (auto c : cases) {
            run_case("PR ", thermo::EOSKind::PR, comps, kij, names, z, c.T, c.P);
            run_case("SRK", thermo::EOSKind::SRK, comps, kij, names, z, c.T, c.P);
            std::cout << "\n------------------------------------------------------------\n";
        }

        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "ERRO: " << e.what() << "\n";
        return 1;
    }
}
