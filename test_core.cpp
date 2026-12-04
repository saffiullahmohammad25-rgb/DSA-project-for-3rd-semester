#include <cmath>
#include <cstdio>
#include <fstream>
#include "../src/Graph.hpp"
#include "../src/IO.hpp"
#include "../src/Simulator.hpp"
static int fails = 0;
#define CHECK(c) do { if (!(c)) { std::printf("FAIL line %d: %s\n", __LINE__, #c); ++fails; } } while (0)

static Graph path5() { Graph g; for (int i = 0; i < 4; ++i) g.addContact(i, i + 1); return g; }

int main() {
    { // BFS levels on a path: one new person per day
        Graph g = path5(); Simulator s(g, 1.0, 1.0, 1);
        Outcome o = s.run(g.indexOf(0), s.currentBase());
        CHECK(o.total == 5); CHECK(o.days == 4); CHECK(o.waves.size() == 5); CHECK(o.peakDay == 1);
    }
    { // quarantine cuts the path
        Graph g = path5(); g.setStatus(g.indexOf(2), Status::Quarantined);
        Simulator s(g, 1.0, 1.0, 1); Outcome o = s.run(g.indexOf(0), s.currentBase());
        CHECK(o.total == 2);
    }
    { // star: patient zero is a leaf, hub infects the rest on day 2
        Graph g; for (int i = 1; i <= 5; ++i) g.addContact(0, i);
        Simulator s(g, 1.0, 1.0, 1); Outcome o = s.run(g.indexOf(1), s.currentBase());
        CHECK(o.total == 6); CHECK(o.waves[2].size() == 4); CHECK(o.peakDay == 2);
    }
    { // p = 0: nobody else infected
        Graph g = path5(); Simulator s(g, 0.0, 1.0, 1);
        CHECK(s.run(0, s.currentBase()).total == 1);
    }
    { // vaccine efficacy
        Graph g = path5(); g.setStatus(g.indexOf(1), Status::Vaccinated);
        Simulator full(g, 1.0, 1.0, 1), none(g, 1.0, 0.0, 1);
        CHECK(full.run(0, full.currentBase()).total == 1);
        CHECK(none.run(0, none.currentBase()).total == 5);
    }
    { // depth-limited trace
        Graph g = path5(); auto t = g.trace(g.indexOf(0), 2);
        CHECK(t.size() == 2); CHECK(t[0].second == 1); CHECK(t[1].second == 2);
    }
    { // DFS clusters
        Graph g; g.addContact(1, 2); g.addContact(3, 4); g.addPerson(9);
        CHECK(g.components().size() == 3);
    }
    { // hash-map lookup with non-contiguous IDs
        Graph g; g.addContact(100, 205);
        CHECK(g.has(100) && g.has(205) && !g.has(7)); CHECK(g.degree(g.indexOf(100)) == 1);
        bool threw = false; try { g.indexOf(7); } catch (const std::out_of_range&) { threw = true; } CHECK(threw);
    }
    { // duplicate and self contacts ignored
        Graph g; CHECK(g.addContact(1, 2)); CHECK(!g.addContact(2, 1)); CHECK(!g.addContact(3, 3)); CHECK(g.edgeCount() == 1);
    }
    { // sorting: highest degree first
        Graph g; for (int i = 1; i <= 4; ++i) g.addContact(0, i); g.addContact(1, 2);
        CHECK(g.idOf(g.rankByDegree()[0]) == 0);
    }
    { // risk priority picks the hub next to patient zero, not a far hub
        Graph g; g.addContact(0, 1); for (int i = 10; i < 14; ++i) g.addContact(1, i);
        g.addContact(1, 2); g.addContact(2, 3); g.addContact(3, 4); for (int i = 20; i < 24; ++i) g.addContact(4, i);
        Simulator s(g, 1, 1, 1); auto r = pickByRisk(g, 1, g.indexOf(0), s.currentBase());
        CHECK(r.size() == 1 && g.idOf(r[0]) == 1);
    }
    { // file round trip and error handling
        std::ofstream("t.txt") << "# demo\nN 4\nP 0.7\nZ 0\nQ 3\n0 1\nE 1 2\n";
        Graph g; Config c; loadNetwork("t.txt", g, c);
        CHECK(g.size() == 4 && g.edgeCount() == 2 && c.p == 0.7 && c.zeroId == 0 && g.status(g.indexOf(3)) == Status::Quarantined);
        saveNetwork("t2.txt", g, c); Graph g2; Config c2; loadNetwork("t2.txt", g2, c2);
        CHECK(g2.size() == 4 && g2.edgeCount() == 2 && c2.zeroId == 0);
        std::ofstream("bad.txt") << "N 3\nP 7\n";
        bool threw = false; try { loadNetwork("bad.txt", g, c); } catch (const std::runtime_error&) { threw = true; } CHECK(threw);
        threw = false; try { loadNetwork("missing.txt", g, c); } catch (const std::runtime_error&) { threw = true; } CHECK(threw);
        std::remove("t.txt"); std::remove("t2.txt"); std::remove("bad.txt");
    }
    { // hubs matter: protecting top hubs beats doing nothing on a generated network
        Graph g; g.generateRandom(120, 4, 42); Simulator s(g, 0.6, 1.0, 7);
        auto res = compareStrategies(s, g, 0, 8, 200);
        CHECK(res[3].stats.avgTotal < res[0].stats.avgTotal);
        CHECK(res[3].stats.avgTotal <= res[1].stats.avgTotal + 1e-9);
    }
    { // partial vaccine efficacy: a vaccinated middle person is infected about half the time (efficacy 0.5, p 1)
        Graph g; g.addContact(0, 1); g.addContact(1, 2); g.setStatus(g.indexOf(1), Status::Vaccinated);
        Simulator s(g, 1.0, 0.5, 2024); int hit = 0; const int T = 4000;
        for (int r = 0; r < T; ++r) if (s.run(0, s.currentBase()).total == 3) ++hit;
        double f = static_cast<double>(hit) / T;
        CHECK(f > 0.45 && f < 0.55);
    }
    { // risk priority always returns k people when enough exist, even ones in other clusters
        Graph g; g.addContact(0, 1); g.addContact(1, 2);
        for (int i = 10; i < 15; ++i) g.addContact(i, i + 1);
        Simulator s(g, 1, 1, 1);
        auto r = pickByRisk(g, 4, g.indexOf(0), s.currentBase());
        CHECK(r.size() == 4);
        CHECK(g.idOf(r[0]) == 1);  // still the closest, best-connected person first
    }
    { // probabilities survive a save and reload with full precision
        Graph g; g.addContact(0, 1); Config c; c.p = 0.1234567891; c.efficacy = 0.3333333333; c.hasZero = true; c.zeroId = 0;
        saveNetwork("prec.txt", g, c); Graph g2; Config c2; loadNetwork("prec.txt", g2, c2);
        CHECK(std::fabs(c2.p - c.p) < 1e-9); CHECK(std::fabs(c2.efficacy - c.efficacy) < 1e-9);
        std::remove("prec.txt");
    }
    { // JSON escaping for error messages
        CHECK(jsonEscape("say \"hi\"") == "say \\\"hi\\\"");
        CHECK(jsonEscape("a\\b\nc") == "a\\\\b\\nc");
        CHECK(jsonEscape("plain text 123") == "plain text 123");
    }
    if (!fails) std::printf("All tests passed\n");
    return fails ? 1 : 0;
}
