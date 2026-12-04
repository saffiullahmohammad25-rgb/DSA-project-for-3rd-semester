// IO.hpp - network file format shared with the web front end, and JSON export.
//
//   # comment             N 120          create people 0..119
//   I 5 9 12              create people with these IDs (isolated people)
//   E 3 7  (or just "3 7")  contact between 3 and 7
//   P 0.6   transmission chance      F 1.0   vaccine efficacy
//   Z 4     patient zero             Q 1 2   quarantined      V 8 9   vaccinated
#pragma once
#include <cctype>
#include <cstdio>
#include <string>
#include <fstream>
#include <iomanip>
#include <sstream>
#include "Graph.hpp"
#include "Simulator.hpp"

// Escape text so it can sit inside a JSON string (quotes, backslashes and control characters).
inline std::string jsonEscape(const std::string& s) {
    std::string out;
    for (unsigned char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) { char buf[8]; std::snprintf(buf, sizeof buf, "\\u%04x", c); out += buf; }
                else out += static_cast<char>(c);
        }
    }
    return out;
}

struct Config {
    double p = 0.5;
    double efficacy = 1.0;
    bool hasZero = false;
    int zeroId = -1;
};

inline void loadNetworkStream(std::istream& in, Graph& g, Config& cfg) {
    Graph tmp; Config c = cfg; std::vector<int> Q, V;
    std::string line; int ln = 0;
    while (std::getline(in, line)) {
        ++ln;
        auto h = line.find('#'); if (h != std::string::npos) line.erase(h);
        std::istringstream ss(line); std::string key;
        if (!(ss >> key)) continue;
        auto fail = [&](const std::string& m) { throw std::runtime_error("Line " + std::to_string(ln) + ": " + m); };
        std::string up = key; for (char& ch : up) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        if (up == "N") { int n; if (!(ss >> n) || n < 0 || n > 100000) fail("N needs a count from 0 to 100000"); for (int i = 0; i < n; ++i) tmp.addPerson(i); }
        else if (up == "I") { int x; while (ss >> x) tmp.addPerson(x); }
        else if (up == "P") { if (!(ss >> c.p) || c.p < 0 || c.p > 1) fail("P must be a number from 0 to 1"); }
        else if (up == "F") { if (!(ss >> c.efficacy) || c.efficacy < 0 || c.efficacy > 1) fail("F must be a number from 0 to 1"); }
        else if (up == "Z") { if (!(ss >> c.zeroId)) fail("Z needs a person ID"); c.hasZero = true; }
        else if (up == "Q" || up == "V") { int x; while (ss >> x) (up == "Q" ? Q : V).push_back(x); }
        else {
            int a, b;
            if (up == "E") { if (!(ss >> a >> b)) fail("E needs two person IDs"); }
            else { std::istringstream k(key); if (!(k >> a) || !(ss >> b)) fail("unrecognised line '" + key + "'"); }
            tmp.addContact(a, b);
        }
    }
    if (tmp.size() < 2) throw std::runtime_error("The network needs at least 2 people");
    for (int x : Q) tmp.setStatus(tmp.indexOf(x), Status::Quarantined);
    for (int x : V) tmp.setStatus(tmp.indexOf(x), Status::Vaccinated);
    if (c.hasZero) tmp.indexOf(c.zeroId);  // throws if unknown
    g = std::move(tmp); cfg = c;
}

inline void loadNetwork(const std::string& path, Graph& g, Config& cfg) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open file: " + path);
    loadNetworkStream(in, g, cfg);
}

inline void saveNetwork(const std::string& path, const Graph& g, const Config& cfg) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write file: " + path);
    out << std::setprecision(10);
    out << "# Outbreak Lab network\nP " << cfg.p << "\nF " << cfg.efficacy << "\n";
    if (cfg.hasZero) out << "Z " << cfg.zeroId << "\n";
    out << "I"; for (size_t i = 0; i < g.size(); ++i) out << ' ' << g.idOf(static_cast<int>(i)); out << "\n";
    std::ostringstream q, v;
    for (size_t i = 0; i < g.size(); ++i) {
        Status s = g.status(static_cast<int>(i));
        if (s == Status::Quarantined) q << ' ' << g.idOf(static_cast<int>(i));
        if (s == Status::Vaccinated) v << ' ' << g.idOf(static_cast<int>(i));
    }
    if (!q.str().empty()) out << "Q" << q.str() << "\n";
    if (!v.str().empty()) out << "V" << v.str() << "\n";
    for (size_t i = 0; i < g.size(); ++i)
        for (int j : g.contacts(static_cast<int>(i)))
            if (j > static_cast<int>(i)) out << "E " << g.idOf(static_cast<int>(i)) << ' ' << g.idOf(j) << "\n";
}

// JSON read by visualize.py and by the web front end (replays the outbreak day by day).
inline void writeResultStream(std::ostream& out, const Graph& g, const Config& cfg, const Outcome& o) {
    std::streamsize oldPrecision = out.precision(10);
    struct Restore { std::ostream& s; std::streamsize p; ~Restore() { s.precision(p); } } restore{out, oldPrecision};
    auto list = [&](const std::vector<int>& idx) {
        out << '[';
        for (size_t k = 0; k < idx.size(); ++k) out << (k ? "," : "") << g.idOf(idx[k]);
        out << ']';
    };
    std::vector<int> all, qs, vs;
    for (int i = 0; i < static_cast<int>(g.size()); ++i) {
        all.push_back(i);
        if (g.status(i) == Status::Quarantined) qs.push_back(i);
        if (g.status(i) == Status::Vaccinated) vs.push_back(i);
    }
    out << "{\n\"nodes\":"; list(all);
    out << ",\n\"edges\":[";
    bool first = true;
    for (int i = 0; i < static_cast<int>(g.size()); ++i)
        for (int j : g.contacts(i)) if (j > i) { out << (first ? "" : ",") << '[' << g.idOf(i) << ',' << g.idOf(j) << ']'; first = false; }
    out << "],\n\"patient_zero\":" << cfg.zeroId << ",\n\"transmission\":" << cfg.p
        << ",\n\"vaccine_efficacy\":" << cfg.efficacy;
    out << ",\n\"quarantined\":"; list(qs);
    out << ",\n\"vaccinated\":"; list(vs);
    out << ",\n\"waves\":[";
    for (size_t d = 0; d < o.waves.size(); ++d) { out << (d ? "," : ""); list(o.waves[d]); }
    out << "],\n\"summary\":{\"total\":" << o.total << ",\"days\":" << o.days << ",\"peak_day\":" << o.peakDay << ",\"daily\":[";
    auto daily = o.daily();
    for (size_t d = 0; d < daily.size(); ++d) out << (d ? "," : "") << daily[d];
    out << "]},\n\"super_spreaders\":[";
    auto rank = g.rankByDegree();
    for (size_t k = 0; k < std::min<size_t>(10, rank.size()); ++k)
        out << (k ? "," : "") << "{\"id\":" << g.idOf(rank[k]) << ",\"degree\":" << g.degree(rank[k]) << '}';
    out << "]\n}\n";
}

inline void writeResultJson(const std::string& path, const Graph& g, const Config& cfg, const Outcome& o) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write file: " + path);
    writeResultStream(out, g, cfg, o);
}
