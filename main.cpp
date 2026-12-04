// Outbreak Lab - Disease Spread Simulator and Contact Tracing System (backend)
// Interactive menu by default; command-line flags for batch use (see --help).
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include "Graph.hpp"
#include "IO.hpp"
#include "Simulator.hpp"

namespace {

std::string readLine(const std::string& prompt) {
    std::cout << prompt << std::flush;
    std::string s;
    if (!std::getline(std::cin, s)) { std::cout << "\n"; std::exit(0); }
    return s;
}
int readInt(const std::string& prompt, int lo, int hi) {
    for (;;) {
        std::string s = readLine(prompt + " [" + std::to_string(lo) + "-" + std::to_string(hi) + "]: ");
        try {
            size_t pos; int v = std::stoi(s, &pos);
            if (s.find_first_not_of(" \t\r", pos) == std::string::npos && v >= lo && v <= hi) return v;
        } catch (...) {}
        std::cout << "  Please enter a whole number from " << lo << " to " << hi << ".\n";
    }
}
double readDouble(const std::string& prompt, double lo, double hi) {
    for (;;) {
        std::string s = readLine(prompt + " [" + std::to_string(lo).substr(0, 4) + "-" + std::to_string(hi).substr(0, 4) + "]: ");
        try {
            size_t pos; double v = std::stod(s, &pos);
            if (s.find_first_not_of(" \t\r", pos) == std::string::npos && v >= lo && v <= hi) return v;
        } catch (...) {}
        std::cout << "  Please enter a number from " << lo << " to " << hi << ".\n";
    }
}
std::vector<int> readIds(const std::string& prompt) {
    std::istringstream ss(readLine(prompt));
    std::vector<int> v; std::string tok;
    while (ss >> tok) { try { v.push_back(std::stoi(tok)); } catch (...) { std::cout << "  Ignored '" << tok << "'\n"; } }
    return v;
}

struct App {
    Graph g;
    Config cfg;
    Outcome last;
    bool hasRun = false;
    unsigned seed = std::random_device{}();
};

bool needNetwork(const App& a) {
    if (a.g.size() == 0) { std::cout << "  No network yet. Use option 1 or 2 first.\n"; return false; }
    return true;
}
bool needZero(const App& a) {
    if (!needNetwork(a)) return false;
    if (!a.cfg.hasZero) { std::cout << "  Choose patient zero first (option 4).\n"; return false; }
    return true;
}
int pickPerson(const App& a, const std::string& prompt) {
    for (;;) {
        std::string s = readLine(prompt + ": ");
        try { size_t pos; int id = std::stoi(s, &pos);
              if (s.find_first_not_of(" \t\r", pos) == std::string::npos) {
                  if (a.g.has(id)) return id;
                  std::cout << "  No person with ID " << id << ".\n"; continue; } } catch (...) {}
        std::cout << "  Please enter a person ID (a whole number).\n";
    }
}

void summary(const App& a) {
    const Graph& g = a.g;
    double avg = g.size() ? 2.0 * g.edgeCount() / g.size() : 0;
    std::cout << "\n  People: " << g.size() << "   Contacts: " << g.edgeCount() << "   Avg contacts: " << std::fixed << std::setprecision(2) << avg
              << "\n  Transmission: " << a.cfg.p << "   Vaccine efficacy: " << a.cfg.efficacy
              << "\n  Patient zero: " << (a.cfg.hasZero ? std::to_string(a.cfg.zeroId) : "not set")
              << "   Quarantined: " << g.count(Status::Quarantined) << "   Vaccinated: " << g.count(Status::Vaccinated)
              << "\n  Clusters (DFS): " << g.components().size() << " (" << g.components(true).size() << " ignoring protected people)\n";
}

void report(const App& a, const Outcome& o) {
    const Graph& g = a.g;
    auto daily = o.daily();
    int mx = 1; for (int d : daily) mx = std::max(mx, d);
    std::cout << "\n  Day | New cases | Total so far\n  ----+-----------+-------------\n";
    int cum = 0;
    for (size_t d = 0; d < daily.size(); ++d) {
        cum += daily[d];
        std::cout << "  " << std::setw(3) << d << " | " << std::setw(9) << daily[d] << " | " << std::setw(5) << cum << "  "
                  << std::string(std::max(1, daily[d] * 30 / mx), '#') << "\n";
    }
    std::cout << "\n  Total infected: " << o.total << " of " << g.size() << " (" << std::fixed << std::setprecision(1)
              << 100.0 * o.total / g.size() << "%)\n  Outbreak lasted " << o.days << " day(s); peak day: "
              << (o.peakDay ? std::to_string(o.peakDay) : "none (no spread)") << "\n  Top super-spreaders (by contacts):\n";
    auto rank = g.rankByDegree();
    for (int k = 0; k < 5 && k < static_cast<int>(rank.size()); ++k) {
        int i = rank[k];
        std::cout << "    " << k + 1 << ". Person " << g.idOf(i) << " - " << g.degree(i) << " contacts - " << statusName(o.finalState[i]) << "\n";
    }
}

void runSimulation(App& a) {
    if (!needZero(a)) return;
    int z = a.g.indexOf(a.cfg.zeroId);
    if (a.g.status(z) == Status::Quarantined) { a.g.setStatus(z, Status::Healthy); std::cout << "  (Patient zero was quarantined; released.)\n"; }
    a.g.clearHealth();
    Simulator sim(a.g, a.cfg.p, a.cfg.efficacy, a.seed++);
    a.last = sim.run(z, sim.currentBase());
    a.hasRun = true;
    for (int i = 0; i < static_cast<int>(a.g.size()); ++i)
        if (a.g.status(i) == Status::Healthy && a.last.finalState[i] == Status::Recovered) a.g.setStatus(i, Status::Recovered);
    report(a, a.last);
}

void contactTrace(const App& a) {
    if (!needNetwork(a)) return;
    int id = pickPerson(a, "  Person ID to trace");
    int depth = readInt("  How many contact levels", 1, 6);
    auto res = a.g.trace(a.g.indexOf(id), depth);
    std::vector<std::vector<int>> by(depth + 1);
    for (auto& [i, lv] : res) by[lv].push_back(a.g.idOf(i));
    std::cout << "\n  Possibly exposed through person " << id << ": " << res.size() << " people\n";
    for (int lv = 1; lv <= depth; ++lv) {
        std::sort(by[lv].begin(), by[lv].end());
        std::cout << "   Level " << lv << " (" << by[lv].size() << "):";
        for (int x : by[lv]) std::cout << ' ' << x;
        std::cout << "\n";
    }
}

void spreaders(const App& a) {
    if (!needNetwork(a)) return;
    int k = readInt("  How many to list", 1, static_cast<int>(a.g.size()));
    auto rank = a.g.rankByDegree();
    std::cout << "\n  Rank | Person | Contacts | Status\n";
    for (int r = 0; r < k; ++r)
        std::cout << "  " << std::setw(4) << r + 1 << " | " << std::setw(6) << a.g.idOf(rank[r]) << " | " << std::setw(8) << a.g.degree(rank[r])
                  << " | " << statusName(a.g.status(rank[r])) << "\n";
}

void interventions(App& a) {
    if (!needNetwork(a)) return;
    std::cout << "\n   1) Quarantine specific people      2) Vaccinate specific people\n"
                 "   3) Quarantine top-K by contacts    4) Vaccinate top-K by contacts\n"
                 "   5) Vaccinate top-K by risk priority (needs patient zero)\n"
                 "   6) Vaccinate K random people       7) Remove all protections\n";
    int c = readInt("  Choice", 1, 7);
    int zero = a.cfg.hasZero ? a.g.indexOf(a.cfg.zeroId) : -1;
    auto base = Simulator(a.g, 0, 0, 1).currentBase();
    std::vector<int> who; Status s = Status::Quarantined;
    if (c == 7) { a.g.clearProtection(); std::cout << "  All protections removed.\n"; return; }
    if (c == 1 || c == 2) {
        for (int id : readIds("  Person IDs (space separated): "))
            if (a.g.has(id)) who.push_back(a.g.indexOf(id)); else std::cout << "  No person " << id << ", skipped.\n";
        s = (c == 1) ? Status::Quarantined : Status::Vaccinated;
    } else {
        int k = readInt("  K (how many people)", 1, static_cast<int>(a.g.size()));
        if (c == 5 && !needZero(a)) return;
        if (c == 3) who = pickTopDegree(a.g, k, zero, base);
        if (c == 4) who = pickTopDegree(a.g, k, zero, base);
        if (c == 5) who = pickByRisk(a.g, k, zero, base);
        if (c == 6) { std::mt19937 r(a.seed++); who = pickRandom(a.g, k, zero, base, r); }
        s = (c == 3) ? Status::Quarantined : Status::Vaccinated;
    }
    for (int i : who) if (i != zero) a.g.setStatus(i, s);
    std::cout << "  " << statusName(s) << ":";
    for (int i : who) std::cout << ' ' << a.g.idOf(i);
    std::cout << "\n";
}

void compare(App& a, int k, int runs) {
    if (!needZero(a)) return;
    Simulator sim(a.g, a.cfg.p, a.cfg.efficacy, a.seed++);
    auto res = compareStrategies(sim, a.g, a.g.indexOf(a.cfg.zeroId), k, runs);
    double base = std::max(1e-9, res[0].stats.avgTotal);
    std::cout << "\n  " << runs << " simulated outbreaks per strategy, from patient zero " << a.cfg.zeroId << ":\n\n  "
              << std::left << std::setw(32) << "Strategy" << std::right << std::setw(10) << "Avg inf." << std::setw(9) << "% pop."
              << std::setw(9) << "Avg days" << std::setw(11) << "Reduction" << "\n";
    for (auto& r : res)
        std::cout << "  " << std::left << std::setw(32) << r.name << std::right << std::fixed << std::setprecision(1) << std::setw(10) << r.stats.avgTotal
                  << std::setw(8) << 100.0 * r.stats.avgTotal / a.g.size() << "%" << std::setw(9) << r.stats.avgDays
                  << std::setw(10) << 100.0 * (1 - r.stats.avgTotal / base) << "%\n";
    auto best = std::min_element(res.begin(), res.end(), [](auto& x, auto& y) { return x.stats.avgTotal < y.stats.avgTotal; });
    std::cout << "\n  Most effective: " << best->name << "\n";
}

void generate(App& a, int n, int avg) {
    a.g.generateRandom(n, avg, a.seed);
    a.cfg.hasZero = false; a.hasRun = false;
}

void exportJson(App& a, const std::string& path) {
    if (!a.hasRun) { std::cout << "  Run a simulation first (option 5).\n"; return; }
    writeResultJson(path, a.g, a.cfg, a.last);
    std::cout << "  Wrote " << path << " (open with visualize.py or load it in the web front end).\n";
}

void help() {
    std::cout << "Usage: outbreak [options]\n"
                 "  (no options)        interactive menu\n"
                 "  --file F            load a network file        --gen N AVG   random network of N people\n"
                 "  --seed S            random seed                --p P         transmission chance 0-1\n"
                 "  --eff E             vaccine efficacy 0-1       --zero ID     patient zero\n"
                 "  --run               run one outbreak           --compare K R compare strategies (K people, R runs)\n"
                 "  --export F.json     write results JSON         --save F      write network file\n"
                 "  --menu              open the menu after loading\n";
}

void menu(App& a) {
    for (;;) {
        std::cout << "\n==== Outbreak Lab ====\n"
                     " 1  Generate random network        8  Quarantine / vaccinate\n"
                     " 2  Load network from file         9  Compare strategies\n"
                     " 3  Set transmission / vaccine     10 Find clusters (DFS)\n"
                     " 4  Choose patient zero            11 Save network to file\n"
                     " 5  Run outbreak simulation        12 Export results JSON\n"
                     " 6  Contact tracing                13 Show summary\n"
                     " 7  Super-spreader ranking         0  Exit\n";
        int c = readInt("Choice", 0, 13);
        try {
            switch (c) {
                case 0: return;
                case 1: { int n = readInt("  Number of people", 2, 5000); int d = readInt("  Average contacts per person", 1, 20);
                          a.seed = std::random_device{}(); generate(a, n, d); summary(a); break; }
                case 2: { loadNetwork(readLine("  File path: "), a.g, a.cfg); a.hasRun = false; summary(a); break; }
                case 3: { a.cfg.p = readDouble("  Transmission chance", 0, 1); a.cfg.efficacy = readDouble("  Vaccine efficacy", 0, 1); break; }
                case 4: { if (!needNetwork(a)) break; a.cfg.zeroId = pickPerson(a, "  Patient zero ID"); a.cfg.hasZero = true; break; }
                case 5: runSimulation(a); break;
                case 6: contactTrace(a); break;
                case 7: spreaders(a); break;
                case 8: interventions(a); break;
                case 9: { if (!needZero(a)) break; int k = readInt("  People to protect (K)", 1, static_cast<int>(a.g.size()));
                          int r = readInt("  Simulated outbreaks per strategy", 10, 5000); compare(a, k, r); break; }
                case 10: { if (!needNetwork(a)) break; auto cs = a.g.components(); size_t big = 0; for (auto& x : cs) big = std::max(big, x.size());
                           std::cout << "  " << cs.size() << " cluster(s); largest has " << big << " people.\n";
                           auto live = a.g.components(true); big = 0; for (auto& x : live) big = std::max(big, x.size());
                           std::cout << "  Ignoring quarantined/vaccinated people: " << live.size() << " cluster(s); largest " << big << ".\n"; break; }
                case 11: { if (!needNetwork(a)) break; saveNetwork(readLine("  Save as: "), a.g, a.cfg); std::cout << "  Saved.\n"; break; }
                case 12: exportJson(a, readLine("  Output file (e.g. result.json): ")); break;
                case 13: if (needNetwork(a)) summary(a); break;
            }
        } catch (const std::exception& e) { std::cout << "  Error: " << e.what() << "\n"; }
    }
}


// ---- API mode used by server.py: network text on stdin, one JSON document on stdout ----
//   outbreak --api run | compare K RUNS | trace ID DEPTH
int apiMain(int argc, char** argv) {
    try {
        std::string cmd = argv[2];
        Graph g; Config cfg;
        loadNetworkStream(std::cin, g, cfg);
        unsigned seed = std::random_device{}();
        if (cmd == "run") {
            if (!cfg.hasZero) throw std::runtime_error("Choose patient zero first");
            Simulator sim(g, cfg.p, cfg.efficacy, seed);
            Outcome o = sim.run(g.indexOf(cfg.zeroId), sim.currentBase());
            writeResultStream(std::cout, g, cfg, o);
        } else if (cmd == "compare") {
            if (argc < 5) throw std::runtime_error("compare needs K and RUNS");
            if (!cfg.hasZero) throw std::runtime_error("Choose patient zero first");
            int k = std::max(1, std::stoi(argv[3])), runs = std::min(5000, std::max(10, std::stoi(argv[4])));
            Simulator sim(g, cfg.p, cfg.efficacy, seed);
            auto res = compareStrategies(sim, g, g.indexOf(cfg.zeroId), k, runs);
            double base = std::max(1e-9, res[0].stats.avgTotal);
            auto best = std::min_element(res.begin(), res.end(), [](auto& x, auto& y) { return x.stats.avgTotal < y.stats.avgTotal; });
            std::cout << "{\"best\":\"" << best->name << "\",\"runs\":" << runs << ",\"strategies\":[";
            for (size_t i = 0; i < res.size(); ++i)
                std::cout << (i ? "," : "") << "{\"name\":\"" << res[i].name << "\",\"avg_total\":" << res[i].stats.avgTotal
                          << ",\"avg_days\":" << res[i].stats.avgDays << ",\"reduction\":" << 100.0 * (1 - res[i].stats.avgTotal / base) << "}";
            std::cout << "]}\n";
        } else if (cmd == "trace") {
            if (argc < 5) throw std::runtime_error("trace needs ID and DEPTH");
            int depth = std::max(1, std::min(6, std::stoi(argv[4])));
            auto res = g.trace(g.indexOf(std::stoi(argv[3])), depth);
            std::vector<std::vector<int>> by(depth + 1);
            for (auto& [i, lv] : res) by[lv].push_back(g.idOf(i));
            std::cout << "{\"levels\":[";
            for (int lv = 1; lv <= depth; ++lv) {
                std::sort(by[lv].begin(), by[lv].end());
                std::cout << (lv > 1 ? "," : "") << '[';
                for (size_t k = 0; k < by[lv].size(); ++k) std::cout << (k ? "," : "") << by[lv][k];
                std::cout << ']';
            }
            std::cout << "]}\n";
        } else throw std::runtime_error("Unknown API command " + cmd);
        return 0;
    } catch (const std::exception& e) {
        std::cout << "{\"error\":\"" << jsonEscape(e.what()) << "\"}\n";
        return 1;
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc >= 3 && std::string(argv[1]) == "--api") return apiMain(argc, argv);
    App app;
    std::string file, exportPath, savePath;
    int genN = 0, genAvg = 4, cmpK = 0, cmpRuns = 300, zero = -1;
    bool run = false, openMenu = false, batch = false, haveP = false, haveEff = false;
    double p = 0, eff = 1;
    try {
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto next = [&]() -> std::string { if (i + 1 >= argc) throw std::runtime_error("Missing value after " + a); return argv[++i]; };
            if (a == "--help" || a == "-h") { help(); return 0; }
            else if (a == "--file") { file = next(); batch = true; }
            else if (a == "--gen") { genN = std::stoi(next()); genAvg = std::stoi(next()); batch = true; }
            else if (a == "--seed") app.seed = static_cast<unsigned>(std::stoul(next()));
            else if (a == "--p") { p = std::stod(next()); haveP = true; }
            else if (a == "--eff") { eff = std::stod(next()); haveEff = true; }
            else if (a == "--zero") { zero = std::stoi(next()); batch = true; }
            else if (a == "--run") { run = true; batch = true; }
            else if (a == "--compare") { cmpK = std::stoi(next()); cmpRuns = std::stoi(next()); batch = true; }
            else if (a == "--export") { exportPath = next(); batch = true; }
            else if (a == "--save") { savePath = next(); batch = true; }
            else if (a == "--menu") openMenu = true;
            else throw std::runtime_error("Unknown option " + a + " (try --help)");
        }
        if (!batch) { menu(app); return 0; }
        if (!file.empty()) loadNetwork(file, app.g, app.cfg);
        else if (genN > 1) generate(app, genN, genAvg);
        if (haveP) { if (p < 0 || p > 1) throw std::runtime_error("--p must be 0 to 1"); app.cfg.p = p; }
        if (haveEff) { if (eff < 0 || eff > 1) throw std::runtime_error("--eff must be 0 to 1"); app.cfg.efficacy = eff; }
        if (zero >= 0) { app.g.indexOf(zero); app.cfg.zeroId = zero; app.cfg.hasZero = true; }
        if (app.g.size() == 0) throw std::runtime_error("Give --file or --gen N AVG");
        summary(app);
        if (run || !exportPath.empty()) runSimulation(app);
        if (cmpK > 0) compare(app, cmpK, cmpRuns);
        if (!exportPath.empty()) exportJson(app, exportPath);
        if (!savePath.empty()) { saveNetwork(savePath, app.g, app.cfg); std::cout << "  Saved network to " << savePath << "\n"; }
        if (openMenu) menu(app);
    } catch (const std::exception& e) { std::cerr << "Error: " << e.what() << "\n"; return 1; }
    return 0;
}
